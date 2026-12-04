# =============================================================================
# Atlanta_Home_Ranges.R
#
#   Estimate autocorrelated kernel density (AKDE) home ranges with ctmm,
#   record DOF(area) for each individual, and apply the DOF >= 15 inclusion
#   criterion used throughout the paper.
#
# Study area    : Atlanta
# Pipeline stage: 2. Home ranges  (see README.md for run order)
#
# Data are archived separately; see README.md for the Dryad DOI and
# Expected_Data_Layout.md for the directory structure these paths assume.
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(amt)
library(sf)
library(dplyr)
library(lubridate)
library(tidyverse)
library(ctmm)
library(readr)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# =============================================================================
# AKDE 95% Home Range Estimation — amt + ctmm
# Species: Atlanta Coyotes
# =============================================================================


# -----------------------------------------------------------------------------
# CONFIGURATION
# -----------------------------------------------------------------------------

data_path  <- file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_Coyote_GPS_Data_Cleaned.csv")
output_dir <- file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_Homeranges")

# CRS settings
input_crs  <- 4326   # WGS84 — standard decimal-degree GPS data
utm_crs    <- 32616  # UTM Zone 16N — Atlanta, Georgia

# DOF threshold — animals below this will still be reported but flagged
dof_threshold <- 15

# -----------------------------------------------------------------------------
# SETUP
# -----------------------------------------------------------------------------

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  message("Created output directory: ", output_dir)
}

# -----------------------------------------------------------------------------
# LOAD & PREPARE DATA
# -----------------------------------------------------------------------------

message("Loading data from:\n  ", data_path)
raw <- read.csv(data_path, stringsAsFactors = FALSE)

message("Columns found: ", paste(names(raw), collapse = ", "))
message("Total rows: ", nrow(raw))

# Confirm required columns exist
required_cols <- c("id", "longitude", "latitude", "datetime")
missing_cols  <- setdiff(required_cols, names(raw))
if (length(missing_cols) > 0) {
  stop("Missing required column(s): ", paste(missing_cols, collapse = ", "))
}

# Parse timestamps
raw$datetime <- parse_date_time(
  raw$datetime,
  orders = c("ymd HMS", "ymd HM", "mdy HMS", "mdy HM", "ymd")
)

if (all(is.na(raw$datetime))) {
  stop("Timestamp column 'datetime' could not be parsed. Check the format in your CSV.")
}

# Add 1 minute to any timestamps recorded at exactly midnight (00:00:00)
midnight   <- format(raw$datetime, "%H:%M:%S") == "00:00:00"
n_midnight <- sum(midnight, na.rm = TRUE)
if (n_midnight > 0) {
  raw$datetime[midnight] <- raw$datetime[midnight] + 60
  message("Adjusted ", n_midnight, " midnight timestamp(s) from 00:00 to 00:01.")
}

# Drop rows with missing location or time
n_before <- nrow(raw)
raw <- raw %>% filter(!is.na(longitude), !is.na(latitude), !is.na(datetime))
n_dropped <- n_before - nrow(raw)
if (n_dropped > 0) message("Dropped ", n_dropped, " rows with missing coordinates or timestamps.")

animal_ids <- sort(unique(raw$id))
message("\nFound ", length(animal_ids), " individual(s): ", paste(animal_ids, collapse = ", "))

# -----------------------------------------------------------------------------
# LOOP — AKDE 95% HOME RANGE PER INDIVIDUAL
# -----------------------------------------------------------------------------

results_list <- lapply(seq_along(animal_ids), function(i) {
  
  aid <- animal_ids[i]
  message("\n--- Processing: ", aid, " (", i, " of ", length(animal_ids), ") ---")
  
  tryCatch({
    
    ind_data <- raw %>%
      filter(id == aid) %>%
      arrange(datetime)
    
    n_fixes       <- nrow(ind_data)
    duration_days <- as.numeric(difftime(max(ind_data$datetime),
                                         min(ind_data$datetime),
                                         units = "days"))
    
    message("  Fixes: ", n_fixes, " | Duration: ", round(duration_days, 1), " days")
    
    if (n_fixes < 20) {
      message("  SKIPPED: fewer than 20 fixes.")
      return(list(
        summary = data.frame(
          id             = as.character(aid),
          model_selected = NA_character_,
          n_fixes        = n_fixes,
          duration_days  = round(duration_days, 1),
          tau_pos_months = NA_real_,
          dof_area       = NA_real_,
          area_low_km2   = NA_real_,
          area_est_km2   = NA_real_,
          area_high_km2  = NA_real_,
          dof_flag       = NA_character_,
          shapefile      = NA_character_,
          status         = "SKIPPED — too few fixes",
          stringsAsFactors = FALSE
        ),
        akde = NULL
      ))
    }
    
    # Build amt track in WGS84, reproject to UTM Zone 16N
    trk <- make_track(
      ind_data,
      .x  = longitude,
      .y  = latitude,
      .t  = datetime,
      crs = input_crs
    ) %>%
      transform_coords(crs_to = utm_crs)
    
    # ── Fit ctmm model with automatic selection ───────────────────────────────
    message("  Fitting ctmm model (this may take a moment)...")
    tel   <- as_telemetry(trk)
    guess <- ctmm.guess(tel, interactive = FALSE)
    m     <- ctmm.select(tel, guess, verbose = FALSE)
    model_name <- summary(m)$name
    
    # Extract tau[position] safely — IID models have no tau
    tau_pos_months <- tryCatch({
      tau_val <- m$tau
      if (length(tau_val) == 0) NA_real_
      else as.numeric(tau_val[1]) / (60 * 60 * 24 * 30.44)
    }, error = function(e) NA_real_)
    
    # ── Compute 95% AKDE ─────────────────────────────────────────────────────
    message("  Computing 95% AKDE...")
    akde_hr <- hr_akde(trk, model = m, level_ud = 0.95)
    
    # ── Extract isopleth (estimate only) ─────────────────────────────────────
    hr_poly <- hr_isopleths(akde_hr) %>%
      filter(what == "estimate") %>%
      st_set_crs(utm_crs)
    
    area_km2 <- as.numeric(st_area(hr_poly)) / 1e6
    
    # ── Extract DOF and CI from ctmm AKDE object ──────────────────────────────
    ctmm_summary  <- summary(akde_hr$akde)
    dof_area      <- round(as.numeric(ctmm_summary$DOF["area"]), 2)
    area_ci       <- ctmm_summary$CI[grep("area", rownames(ctmm_summary$CI),
                                          ignore.case = TRUE), , drop = FALSE]
    area_low_km2  <- round(area_ci[1, "low"]  / 1e6, 4)
    area_est_km2  <- round(area_ci[1, "est"]  / 1e6, 4)
    area_high_km2 <- round(area_ci[1, "high"] / 1e6, 4)
    
    # ── DOF flag ──────────────────────────────────────────────────────────────
    dof_flag <- ifelse(is.na(dof_area) || dof_area < dof_threshold,
                       paste0("LOW DOF (<", dof_threshold, ")"),
                       "OK")
    
    message("  Model: ", model_name,
            " | DOF(area): ", dof_area, " [", dof_flag, "]",
            " | tau[position]: ", ifelse(is.na(tau_pos_months), "N/A",
                                         paste0(round(tau_pos_months, 2), " months")))
    message("  95% AKDE area: ", round(area_est_km2, 3), " km²",
            " [", area_low_km2, " – ", area_high_km2, "]")
    
    # ── Add metadata and save shapefile (estimate only) ───────────────────────
    hr_poly$id             <- as.character(aid)
    hr_poly$level          <- 0.95
    hr_poly$n_fixes        <- n_fixes
    hr_poly$model_selected <- model_name
    hr_poly$dof_area       <- dof_area
    hr_poly$area_km2       <- round(area_est_km2, 4)
    hr_poly$dof_flag       <- dof_flag
    
    hr_poly <- hr_poly %>%
      select(id, level, n_fixes, model_selected, dof_area, area_km2, dof_flag, geometry)
    
    safe_id <- gsub("[^A-Za-z0-9_-]", "_", as.character(aid))
    out_shp <- file.path(output_dir, paste0("akde_95_", safe_id, ".shp"))
    st_write(hr_poly, dsn = out_shp, delete_dsn = TRUE, quiet = TRUE)
    message("  Saved shapefile: ", out_shp)
    
    list(
      summary = data.frame(
        id             = as.character(aid),
        model_selected = model_name,
        n_fixes        = n_fixes,
        duration_days  = round(duration_days, 1),
        tau_pos_months = round(tau_pos_months, 2),
        dof_area       = dof_area,
        area_low_km2   = area_low_km2,
        area_est_km2   = area_est_km2,
        area_high_km2  = area_high_km2,
        dof_flag       = dof_flag,
        shapefile      = basename(out_shp),
        status         = "OK",
        stringsAsFactors = FALSE
      ),
      akde = akde_hr
    )
    
  }, error = function(e) {
    message("  ERROR: ", conditionMessage(e))
    list(
      summary = data.frame(
        id             = as.character(aid),
        model_selected = NA_character_,
        n_fixes        = NA_integer_,
        duration_days  = NA_real_,
        tau_pos_months = NA_real_,
        dof_area       = NA_real_,
        area_low_km2   = NA_real_,
        area_est_km2   = NA_real_,
        area_high_km2  = NA_real_,
        dof_flag       = NA_character_,
        shapefile      = NA_character_,
        status         = paste0("ERROR — ", conditionMessage(e)),
        stringsAsFactors = FALSE
      ),
      akde = NULL
    )
  })
})

# -----------------------------------------------------------------------------
# SAVE OUTPUTS
# -----------------------------------------------------------------------------

# 1. Summary CSV
results_df <- bind_rows(lapply(results_list, `[[`, "summary")) %>%
  arrange(id)

summary_csv <- file.path(output_dir, "Atlanta_AKDE_Homerange_Summary.csv")
write_csv(results_df, summary_csv)
message("\nSummary CSV saved to:\n  ", summary_csv)

# 2. Single RDS file with all AKDE objects
akde_objects <- setNames(
  lapply(results_list, `[[`, "akde"),
  results_df$id
)
akde_objects <- Filter(Negate(is.null), akde_objects)

rds_file <- file.path(output_dir, "Atlanta_All_Akdes.rds")
saveRDS(akde_objects, rds_file)
message("All AKDE objects saved to:\n  ", rds_file)
message(sprintf("  %d animals saved: %s",
                length(akde_objects),
                paste(names(akde_objects), collapse = ", ")))

# 3. Rewrite all shapefiles to confirm estimate-only polygons are saved
message("\nVerifying estimate-only shapefiles...")
shapefiles <- list.files(output_dir, pattern = "\\.shp$", full.names = TRUE)
for (f in shapefiles) {
  shp <- st_read(f, quiet = TRUE)
  if ("what" %in% names(shp)) {
    shp <- shp %>% filter(what == "estimate")
    st_write(shp, f, delete_layer = TRUE, quiet = TRUE)
    message("  Updated (estimate only): ", basename(f))
  } else {
    message("  Confirmed (estimate only): ", basename(f))
  }
}

# -----------------------------------------------------------------------------
# CONSOLE SUMMARY
# -----------------------------------------------------------------------------

message("\n========== PROCESSING COMPLETE ==========")
print(results_df, n = Inf)

# Flag any animals with low DOF
low_dof <- results_df %>% filter(dof_flag == paste0("LOW DOF (<", dof_threshold, ")"))
if (nrow(low_dof) > 0) {
  message("\nAnimals with DOF < ", dof_threshold, " (still included in all outputs):")
  print(low_dof %>% select(id, model_selected, n_fixes, dof_area, area_est_km2, status), n = Inf)
} else {
  message("\nAll animals passed the DOF >= ", dof_threshold, " threshold.")
}

message("\nAll done. Files written to:\n  ", output_dir)
message("  - One shapefile per animal  (akde_95_<id>.shp)")
message("  - Summary CSV               (Atlanta_AKDE_Homerange_Summary.csv)")
message("  - All AKDE R objects        (Atlanta_All_Akdes.rds)")

# -----------------------------------------------------------------------------
# HOW TO RELOAD AND USE Atlanta_All_Akdes.rds LATER
# -----------------------------------------------------------------------------
#
#   akde_objects <- readRDS("path/to/Atlanta_All_Akdes.rds")
#
#   # Access a single animal
#   akde_objects[["A01"]]
#
#   # Loop over all animals
#   for (animal_id in names(akde_objects)) {
#     akde <- akde_objects[[animal_id]]
#     ...
#   }
#
#   # Re-extract summary info from saved objects
#   for (animal_id in names(akde_objects)) {
#     akde         <- akde_objects[[animal_id]]
#     ctmm_summary <- summary(akde$akde)
#     dof_area     <- ctmm_summary$DOF["area"]
#     area_ci      <- ctmm_summary$CI
#     ...
#   }


# --- DOF inclusion criterion --------------------------------------------------
# Individuals whose AKDE area estimate has DOF(area) below `dof_threshold` are
# excluded from all downstream analyses (RSF datasets, models, figures). The
# full summary is written first, so the exclusion remains auditable.
#
# This criterion is applied identically in all eight study areas.
dof_threshold <- 15

results_df_included <- results_df %>%
  dplyr::filter(!is.na(dof_area), dof_area >= dof_threshold)
results_df_excluded <- results_df %>%
  dplyr::filter(is.na(dof_area) | dof_area < dof_threshold)

message("DOF >= ", dof_threshold, ": ", nrow(results_df_included), " individuals retained")
message("DOF <  ", dof_threshold, ": ", nrow(results_df_excluded), " individuals excluded")
if (nrow(results_df_excluded) > 0) print(results_df_excluded[, c("id", "dof_area")])

readr::write_csv(results_df_included, sub("[.]csv$", "DOF15_Included.csv", summary_csv))
readr::write_csv(results_df_excluded, sub("[.]csv$", "DOF15_Excluded.csv", summary_csv))
