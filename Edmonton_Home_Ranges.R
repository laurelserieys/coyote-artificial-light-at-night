# =============================================================================
# Edmonton_Home_Ranges.R
#
#   Estimate autocorrelated kernel density (AKDE) home ranges with ctmm,
#   record DOF(area) for each individual, and apply the DOF >= 15 inclusion
#   criterion used throughout the paper.
#
# Study area    : Edmonton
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
# Species: Edmonton Coyotes
# Coordinates: input lon/lat WGS84 (EPSG 4326) passed to ctmm as-is;
#              output shapefiles reprojected to UTM Zone 12N WGS84 (EPSG 32612)
# Timestamps:  datetime_local parsed in America/Edmonton local time
# No water body clipping required
# =============================================================================


# -----------------------------------------------------------------------------
# CONFIGURATION
# -----------------------------------------------------------------------------

data_path  <- file.path(data_root, "Edmonton_Coyote_Data", "Edmonton_GPSfixes_Cleaned.csv")
output_dir <- file.path(data_root, "Edmonton_Coyote_Data", "Edmonton_Homeranges")

utm_crs       <- 32612  # Output CRS: UTM Zone 12N WGS84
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

message("\nLoading data from:\n  ", data_path)
raw <- read.csv(data_path, stringsAsFactors = FALSE)

message("Columns found: ", paste(names(raw), collapse = ", "))
message("Total rows: ", nrow(raw))

raw$datetime <- parse_date_time(
  raw$datetime_local,
  orders = c("ymd HMS", "ymd HM"),
  tz     = "America/Edmonton"
)

n_failed <- sum(is.na(raw$datetime))
if (n_failed > 0) message("WARNING: ", n_failed, " timestamp(s) failed to parse and will be dropped.")

midnight   <- format(raw$datetime, "%H:%M:%S") == "00:00:00"
n_midnight <- sum(midnight, na.rm = TRUE)
if (n_midnight > 0) {
  raw$datetime[midnight] <- raw$datetime[midnight] + 60
  message("Adjusted ", n_midnight, " midnight timestamp(s) from 00:00 to 00:01.")
}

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
    
    # Track in lon/lat — ctmm handles projection internally
    trk <- make_track(
      ind_data,
      .x  = longitude,
      .y  = latitude,
      .t  = datetime,
      crs = 4326
    )
    
    # ── Fit ctmm model ────────────────────────────────────────────────────────
    message("  Fitting ctmm model (this may take a moment)...")
    tel   <- as_telemetry(trk)
    guess <- ctmm.guess(tel, interactive = FALSE)
    m     <- ctmm.select(tel, guess, verbose = FALSE)
    model_name <- summary(m)$name
    
    tau_pos_months <- tryCatch({
      tau_val <- m$tau
      if (length(tau_val) == 0) NA_real_
      else as.numeric(tau_val[1]) / (60 * 60 * 24 * 30.44)
    }, error = function(e) NA_real_)
    
    # ── Compute 95% AKDE ─────────────────────────────────────────────────────
    message("  Computing 95% AKDE...")
    akde_hr <- hr_akde(trk, model = m, level_ud = 0.95)
    
    # ── Extract isopleth and reproject to UTM ─────────────────────────────────
    hr_poly <- hr_isopleths(akde_hr) %>%
      filter(what == "estimate") %>%
      st_make_valid() %>%
      st_transform(utm_crs)
    
    # ── Extract DOF and CI ────────────────────────────────────────────────────
    # CI values are already in km² (row: "area (square kilometers)")
    ctmm_summary <- summary(akde_hr$akde)
    dof_area     <- round(as.numeric(ctmm_summary$DOF["area"]), 2)
    
    area_row <- grep("area", rownames(ctmm_summary$CI), ignore.case = TRUE)
    
    if (length(area_row) == 0) {
      message("  WARNING: Could not find area row in CI — setting CI to NA.")
      area_low_km2  <- NA_real_
      area_est_km2  <- round(as.numeric(st_area(hr_poly)) / 1e6, 4)
      area_high_km2 <- NA_real_
    } else {
      area_ci       <- ctmm_summary$CI[area_row[1], , drop = FALSE]
      area_low_km2  <- round(area_ci[1, "low"],  4)
      area_est_km2  <- round(area_ci[1, "est"],  4)
      area_high_km2 <- round(area_ci[1, "high"], 4)
    }
    
    dof_flag <- ifelse(is.na(dof_area) || dof_area < dof_threshold,
                       paste0("LOW DOF (<", dof_threshold, ")"), "OK")
    
    message("  Model: ", model_name,
            " | DOF(area): ", dof_area, " [", dof_flag, "]",
            " | tau[position]: ", ifelse(is.na(tau_pos_months), "N/A",
                                         paste0(round(tau_pos_months, 2), " months")))
    message("  95% AKDE area: ", area_est_km2, " km²",
            " [", area_low_km2, " – ", area_high_km2, "]")
    
    # ── Save shapefile ────────────────────────────────────────────────────────
    hr_poly$id             <- as.character(aid)
    hr_poly$level          <- 0.95
    hr_poly$n_fixes        <- n_fixes
    hr_poly$model_selected <- model_name
    hr_poly$dof_area       <- dof_area
    hr_poly$area_est_km2   <- area_est_km2
    hr_poly$dof_flag       <- dof_flag
    
    hr_poly <- hr_poly %>%
      select(id, level, n_fixes, model_selected, dof_area, area_est_km2, dof_flag, geometry)
    
    safe_id <- gsub("[^A-Za-z0-9_-]", "_", as.character(aid))
    out_shp <- file.path(output_dir, paste0("akde_95_", safe_id, ".shp"))
    st_write(hr_poly, dsn = out_shp, delete_dsn = TRUE, quiet = TRUE)
    message("  Saved shapefile: ", basename(out_shp))
    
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

results_df <- bind_rows(lapply(results_list, `[[`, "summary")) %>%
  arrange(id)

summary_csv <- file.path(output_dir, "Edmonton_AKDE_Homerange_Summary.csv")
write_csv(results_df, summary_csv)
message("\nSummary CSV saved to:\n  ", summary_csv)

akde_objects <- setNames(
  lapply(results_list, `[[`, "akde"),
  results_df$id
)
akde_objects <- Filter(Negate(is.null), akde_objects)

rds_file <- file.path(output_dir, "Edmonton_All_Akdes.rds")
saveRDS(akde_objects, rds_file)
message("All AKDE objects saved to:\n  ", rds_file)
message(sprintf("  %d animals saved: %s",
                length(akde_objects),
                paste(names(akde_objects), collapse = ", ")))

# -----------------------------------------------------------------------------
# CONSOLE SUMMARY
# -----------------------------------------------------------------------------

message("\n========== PROCESSING COMPLETE ==========")
print(results_df, n = Inf)

low_dof <- results_df %>% filter(dof_flag == paste0("LOW DOF (<", dof_threshold, ")"))
if (nrow(low_dof) > 0) {
  message("\nAnimals with DOF < ", dof_threshold, ":")
  print(low_dof %>% select(id, model_selected, n_fixes, dof_area, area_est_km2, status), n = Inf)
} else {
  message("\nAll animals passed the DOF >= ", dof_threshold, " threshold.")
}

message("\nAll done. Files written to:\n  ", output_dir)
message("  - One shapefile per animal  (akde_95_<id>.shp)  [EPSG 32612]")
message("  - Summary CSV               (Edmonton_AKDE_Homerange_Summary.csv)")
message("  - All AKDE R objects        (Edmonton_All_Akdes.rds)")


###### Fix for one animal


data_path  <- file.path(data_root, "Edmonton_Coyote_Data", "Edmonton_GPSfixes_Cleaned.csv")
output_dir <- file.path(data_root, "Edmonton_Coyote_Data", "Edmonton_Homeranges")
utm_crs    <- 32612

raw <- read.csv(data_path, stringsAsFactors = FALSE)
raw$datetime <- parse_date_time(raw$datetime_local, orders = c("ymd HMS", "ymd HM"),
                                tz = "America/Edmonton")

ind <- raw %>% filter(id == 21) %>% arrange(datetime)
cat("Fixes:", nrow(ind), "\n")

trk <- make_track(ind, .x = longitude, .y = latitude, .t = datetime, crs = 4326)

message("Fitting ctmm model...")
tel   <- as_telemetry(trk)
guess <- ctmm.guess(tel, interactive = FALSE)
m     <- ctmm.select(tel, guess, verbose = FALSE)
model_name <- summary(m)$name
cat("Model:", model_name, "\n")

message("Computing 95% AKDE...")
akde_hr <- hr_akde(trk, model = m, level_ud = 0.95)

hr_poly <- hr_isopleths(akde_hr) %>%
  filter(what == "estimate") %>%
  st_make_valid() %>%
  st_transform(utm_crs)

# Robust CI extraction — print full structure first so we can see what's there
ctmm_summary <- summary(akde_hr$akde)
cat("DOF:\n"); print(ctmm_summary$DOF)
cat("CI rownames:", rownames(ctmm_summary$CI), "\n")
cat("CI:\n"); print(ctmm_summary$CI)

dof_area  <- round(as.numeric(ctmm_summary$DOF["area"]), 2)
area_row  <- grep("area", rownames(ctmm_summary$CI), ignore.case = TRUE)

if (length(area_row) == 0) {
  cat("WARNING: no 'area' row in CI — falling back to st_area()\n")
  area_low_km2  <- NA_real_
  area_est_km2  <- round(as.numeric(st_area(hr_poly)) / 1e6, 4)
  area_high_km2 <- NA_real_
} else {
  area_ci       <- ctmm_summary$CI[area_row[1], , drop = FALSE]
  area_low_km2  <- round(area_ci[1, "low"],  4)
  area_est_km2  <- round(area_ci[1, "est"],  4)
  area_high_km2 <- round(area_ci[1, "high"], 4)
}

dof_flag <- ifelse(is.na(dof_area) || dof_area < 15, "LOW DOF (<15)", "OK")

cat(sprintf("Model: %s | DOF(area): %s [%s]\n", model_name, dof_area, dof_flag))
cat(sprintf("95%% AKDE area: %s km² [%s – %s]\n", area_est_km2, area_low_km2, area_high_km2))

hr_poly$id             <- "21"
hr_poly$level          <- 0.95
hr_poly$n_fixes        <- nrow(ind)
hr_poly$model_selected <- model_name
hr_poly$dof_area       <- dof_area
hr_poly$area_est_km2   <- area_est_km2
hr_poly$dof_flag       <- dof_flag

hr_poly <- hr_poly %>%
  select(id, level, n_fixes, model_selected, dof_area, area_est_km2, dof_flag, geometry)

out_shp <- file.path(output_dir, "akde_95_21.shp")
st_write(hr_poly, dsn = out_shp, delete_dsn = TRUE, quiet = TRUE)
cat("Saved:", out_shp, "\n")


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
