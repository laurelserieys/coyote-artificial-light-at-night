# =============================================================================
# Denver_Home_Ranges.R
#
#   Estimate autocorrelated kernel density (AKDE) home ranges with ctmm,
#   record DOF(area) for each individual, and apply the DOF >= 15 inclusion
#   criterion used throughout the paper.
#
# Study area    : Denver
# Pipeline stage: 2. Home ranges  (see README.md for run order)
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(amt)
library(dplyr)
library(lubridate)
library(readr)
library(sf)
library(ctmm)
library(tidyverse)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# ── 1. Load data ──────────────────────────────────────────────────────────────

# Quality-controlled GPS fixes. Home ranges are estimated from the CLEANED
# data (see Data_Cleaning_Quality_Control.R), not the raw collar download.
data_path <- file.path(data_root, "Denver_Coyote_Data", "Denver_GPS_Data_Cleaned.csv")

df <- read.csv(data_path, stringsAsFactors = FALSE)

# Parse datetime — kept in local Denver time throughout
df$datetime <- as.POSIXct(df$datetime, tz = "America/Denver")

# Add 1 minute to any timestamps recorded at exactly midnight (00:00:00),
# in case any slipped through pre-processing
midnight   <- format(df$datetime, "%H:%M:%S") == "00:00:00"
n_midnight <- sum(midnight, na.rm = TRUE)
if (n_midnight > 0) {
  df$datetime[midnight] <- df$datetime[midnight] + 60
  message("Adjusted ", n_midnight, " midnight timestamp(s) from 00:00 to 00:01.")
}

# Drop rows with missing coordinates or timestamps
n_before <- nrow(df)
df <- df %>% filter(!is.na(longitude), !is.na(latitude), !is.na(datetime))
n_dropped <- n_before - nrow(df)
if (n_dropped > 0) message("Dropped ", n_dropped, " rows with missing coordinates or timestamps.")

# ── 2. Create output directory ────────────────────────────────────────────────

output_dir <- file.path(data_root, "Denver_Coyote_Data", "Denver_Homeranges")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ── 3. Split animals into a list ─────────────────────────────────────────────

animal_list <- df %>%
  group_by(id) %>%
  group_split()

n_total <- length(animal_list)
message(n_total, " individuals found: ",
        paste(sapply(animal_list, function(x) unique(x$id)), collapse = ", "))

# ── 4. Calculate 95% AKDE per animal ─────────────────────────────────────────

results_list <- lapply(seq_along(animal_list), function(i) {
  
  animal_df <- animal_list[[i]]
  animal_id <- unique(animal_df$id)
  
  n_fixes       <- nrow(animal_df)
  duration_days <- as.numeric(difftime(max(animal_df$datetime),
                                       min(animal_df$datetime),
                                       units = "days"))
  
  message("\nProcessing: ", animal_id, " (", i, " of ", n_total, ")",
          " | fixes: ", n_fixes,
          " | duration: ", round(duration_days, 1), " days")
  
  # Build amt track in WGS84, reproject to UTM Zone 13N for Denver (metres)
  trk <- make_track(animal_df,
                    .x = longitude,
                    .y = latitude,
                    .t = datetime,
                    crs = 4326) %>%
    transform_coords(crs_to = 32613)   # UTM Zone 13N — Denver, Colorado
  
  tryCatch({
    
    # -- Fit ctmm model with automatic selection ------------------------------
    tel   <- as_telemetry(trk)
    guess <- ctmm.guess(tel, interactive = FALSE)
    m     <- ctmm.select(tel, guess, verbose = FALSE)
    model_name <- summary(m)$name
    
    # Safely extract tau[position] — IID models have no tau so return NA
    tau_pos_months <- tryCatch({
      tau_val <- m$tau
      if (length(tau_val) == 0) NA_real_
      else as.numeric(tau_val[1]) / (60 * 60 * 24 * 30.44)
    }, error = function(e) NA_real_)
    
    # -- Compute 95% AKDE -----------------------------------------------------
    akde <- hr_akde(trk, model = m, level_ud = 0.95)
    
    # -- Extract isopleth, impose EPSG 32613, and save as shapefile -----------
    akde_sf <- hr_isopleths(akde) %>%
      filter(what == "estimate") %>%
      st_transform(32613)
    
    out_file <- file.path(output_dir, paste0("akde_95_", animal_id, ".shp"))
    st_write(akde_sf, out_file, delete_layer = TRUE, quiet = TRUE)
    
    # -- Extract area (km²) from the estimate isopleth ------------------------
    area_km2 <- round(as.numeric(st_area(akde_sf)) / 1e6, 4)
    
    # -- Extract DOF and confidence intervals from the ctmm AKDE object ------
    ctmm_summary  <- summary(akde$akde)
    dof_area      <- round(as.numeric(ctmm_summary$DOF["area"]), 2)
    area_ci       <- ctmm_summary$CI[grep("area", rownames(ctmm_summary$CI),
                                          ignore.case = TRUE), , drop = FALSE]
    area_low_km2  <- round(area_ci[1, "low"]  / 1e6, 4)
    area_est_km2  <- round(area_ci[1, "est"]  / 1e6, 4)
    area_high_km2 <- round(area_ci[1, "high"] / 1e6, 4)
    
    message("  Model: ", model_name,
            " | DOF(area): ", dof_area,
            " | tau[position]: ", ifelse(is.na(tau_pos_months), "N/A",
                                         paste0(round(tau_pos_months, 2), " months")))
    message("  Saved: ", basename(out_file),
            " | 95% AKDE area: ", area_km2, " km²",
            " [", area_low_km2, " – ", area_high_km2, "]")
    
    # -- Return summary row AND akde object -----------------------------------
    list(
      summary = data.frame(
        id             = animal_id,
        model_selected = model_name,
        n_fixes        = n_fixes,
        duration_days  = round(duration_days, 1),
        tau_pos_months = round(tau_pos_months, 2),
        dof_area       = dof_area,
        area_low_km2   = area_low_km2,
        area_est_km2   = area_est_km2,
        area_high_km2  = area_high_km2,
        shapefile      = basename(out_file),
        status         = "success",
        stringsAsFactors = FALSE
      ),
      akde = akde
    )
    
  }, error = function(e) {
    message("  ERROR for ", animal_id, ": ", e$message)
    
    list(
      summary = data.frame(
        id             = animal_id,
        model_selected = NA_character_,
        n_fixes        = n_fixes,
        duration_days  = round(duration_days, 1),
        tau_pos_months = NA_real_,
        dof_area       = NA_real_,
        area_low_km2   = NA_real_,
        area_est_km2   = NA_real_,
        area_high_km2  = NA_real_,
        shapefile      = NA_character_,
        status         = paste("ERROR:", e$message),
        stringsAsFactors = FALSE
      ),
      akde = NULL
    )
  })
})

# ── 5. Separate summary rows from akde objects ────────────────────────────────

results_df <- bind_rows(lapply(results_list, `[[`, "summary")) %>%
  arrange(id)

# Named list of akde objects (NULL entries for any failed animals are dropped)
akde_objects <- setNames(
  lapply(results_list, `[[`, "akde"),
  results_df$id
)
akde_objects <- Filter(Negate(is.null), akde_objects)

# ── 6. Save summary CSV ───────────────────────────────────────────────────────

summary_file <- file.path(output_dir, "Denver_AKDE_Homerange_Summary.csv")
write_csv(results_df, summary_file)

message("\n\n══ SUMMARY ══════════════════════════════════════════")
View(results_df)
message("\nSummary table saved to:\n  ", summary_file)

# ── 7. Save all AKDE objects in a single RDS file ────────────────────────────

rds_file <- file.path(output_dir, "Denver_All_Akdes.rds")
saveRDS(akde_objects, rds_file)

message("\nAll AKDE objects saved to:\n  ", rds_file)
message(sprintf("  %d animals saved: %s",
                length(akde_objects),
                paste(names(akde_objects), collapse = ", ")))

# ── 8. Filter saved shapefiles to estimate only ───────────────────────────────

shapefiles <- list.files(output_dir, pattern = "\\.shp$", full.names = TRUE)
for (f in shapefiles) {
  shp <- st_read(f, quiet = TRUE) %>%
    filter(what == "estimate")
  st_write(shp, f, delete_layer = TRUE, quiet = TRUE)
  message("Updated (estimate only): ", basename(f))
}

message("\nAll done. Files written to:\n  ", output_dir)
message("  - One shapefile per animal  (akde_95_<id>.shp)")
message("  - Summary CSV               (Denver_AKDE_Homerange_Summary.csv)")
message("  - All AKDE R objects        (Denver_All_Akdes.rds)")

# ── HOW TO RELOAD AND USE Denver_All_Akdes.rds LATER ─────────────────────────
#
#   akde_objects <- readRDS("path/to/Denver_All_Akdes.rds")
#
#   # Access a single animal
#   akde_objects[["01M"]]
#
#   # Loop over all animals
#   for (animal_id in names(akde_objects)) {
#     akde <- akde_objects[[animal_id]]
#     ...
#   }
#
#   # Re-extract summary info from the saved objects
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

readr::write_csv(results_df_included, sub("[.]csv$", "DOF15_Included.csv", summary_file))
readr::write_csv(results_df_excluded, sub("[.]csv$", "DOF15_Excluded.csv", summary_file))
