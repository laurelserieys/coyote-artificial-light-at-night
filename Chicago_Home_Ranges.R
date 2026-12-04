# =============================================================================
# Chicago_Home_Ranges.R
#
#   Estimate autocorrelated kernel density (AKDE) home ranges with ctmm,
#   record DOF(area) for each individual, and apply the DOF >= 15 inclusion
#   criterion used throughout the paper.
#
# Study area    : Chicago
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
library(terra)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# =============================================================================
# AKDE 95% Home Range Estimation — amt + ctmm
# Species: Chicago Coyotes
# Note: Home ranges clipped to exclude Lake Michigan
# Coordinates: input data in UTM Zone 16N NAD27 (EPSG 26716); analysis and
#              outputs use the same CRS, so no datum change is applied. This
#              matches the CRS the RSF dataset script expects for the home
#              range shapefiles.
# Timestamps:  parsed in UTC to handle DST gaps, then converted to
#              America/Chicago local time
# ID merging:  _p (pup) records combined with matching _s (subadult) records
#              and relabeled as _s before home range estimation
# =============================================================================


# -----------------------------------------------------------------------------
# CONFIGURATION
# -----------------------------------------------------------------------------

#data_path      <- file.path(data_root, "Chicago_Coyote_Data", "Chicago_Original_Spatial_data", "All_GPS_VHF_Min100locs.csv")

data_path<- file.path(location_root, "GPS_VHF_Locations.csv") #new data as of Sept. 2026, redoing all homeranges mixing VHF data with GPS data for individuals with both types of data. Every individual has a suffix now
output_dir     <- file.path(data_root, "Chicago_Coyote_Data", "Chicago_Homeranges")
lake_mask_path <- file.path(coyote_gis, "Chicago_Coyotes", "lake_michigan_mask.tif")

# CRS settings
input_crs <- 26716  # Input data: UTM Zone 16N NAD27
utm_crs   <- 26716  # Working/output CRS: UTM Zone 16N NAD27 (same as input)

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
# LOAD & PREPARE LAKE MICHIGAN MASK
# -----------------------------------------------------------------------------

message("Loading Lake Michigan mask from:\n  ", lake_mask_path)
lake_rast <- rast(lake_mask_path)

lake_rast_proj <- project(lake_rast, paste0("EPSG:", utm_crs))

lake_poly <- as.polygons(lake_rast_proj == 1, dissolve = TRUE) %>%
  st_as_sf() %>%
  filter(.[[1]] == 1) %>%
  st_union() %>%
  st_make_valid()

message("Lake Michigan mask loaded and converted to polygon.")
message("  Lake polygon CRS: ", st_crs(lake_poly)$epsg)

# -----------------------------------------------------------------------------
# LOAD & PREPARE DATA
# -----------------------------------------------------------------------------

message("\nLoading data from:\n  ", data_path)
raw <- read.csv(data_path, stringsAsFactors = FALSE)

message("Columns found: ", paste(names(raw), collapse = ", "))
message("Total rows: ", nrow(raw))

# Rename timestamp -> datetime, easting and northing for consistency with the rest of the script
raw <- raw %>% rename(x = easting, y = northing)


# Confirm required columns exist
required_cols <- c("id", "x", "y", "datetime")
missing_cols  <- setdiff(required_cols, names(raw))
if (length(missing_cols) > 0) {
  stop("Missing required column(s): ", paste(missing_cols, collapse = ", "))
}


# Timestamps are already in local Chicago time. Parse directly into
# America/Chicago. Any times that fall in the DST spring-forward gap
# (e.g. 2:00 AM on spring-forward nights) will become NA and are dropped
# below with other missing data.
raw$datetime <- parse_date_time(
  raw$datetime,
  orders = c("ymd HMS", "ymd HM", "mdy HMS", "mdy HM", "ymd"),
  tz     = "America/Chicago"
)

if (all(is.na(raw$datetime))) {
  stop("Timestamp column 'timestamp' could not be parsed. Check the format in your CSV.")
}

n_failed <- sum(is.na(raw$datetime))
if (n_failed > 0) message("WARNING: ", n_failed, " timestamp(s) failed to parse (likely DST gap) and will be dropped.")

message("Timestamps parsed as America/Chicago local time.")

# Add 1 minute to any timestamps recorded at exactly midnight (00:00:00)
midnight   <- format(raw$datetime, "%H:%M:%S") == "00:00:00"
n_midnight <- sum(midnight, na.rm = TRUE)
if (n_midnight > 0) {
  raw$datetime[midnight] <- raw$datetime[midnight] + 60
  message("Adjusted ", n_midnight, " midnight timestamp(s) from 00:00 to 00:01.")
}

# Drop rows with missing location or time
n_before <- nrow(raw)
raw <- raw %>% filter(!is.na(x), !is.na(y), !is.na(datetime))
n_dropped <- n_before - nrow(raw)
if (n_dropped > 0) message("Dropped ", n_dropped, " rows with missing coordinates or timestamps.")

# -----------------------------------------------------------------------------
# COMBINE _p (PUP) AND _s (SUBADULT) RECORDS FOR MATCHING INDIVIDUALS
# For any animal that has both an id_p and id_s entry, the _p rows are
# relabeled as _s so all fixes are pooled under a single id_s identity.
# -----------------------------------------------------------------------------

#all_ids   <- unique(raw$id)
#pup_ids   <- all_ids[grepl("_p$", all_ids)]
#sub_ids   <- all_ids[grepl("_s$", all_ids)]
#pup_base  <- sub("_p$", "", pup_ids)
#sub_base  <- sub("_s$", "", sub_ids)
#
#matching_base <- intersect(pup_base, sub_base)
#
#if (length(matching_base) == 0) {
#  message("\nNo animals found with both _p and _s records — no ID merging needed.")
#} else {
#  message("\nMerging _p and _s records for ", length(matching_base), " animal(s):")
#  for (base in matching_base) {
#    id_p <- paste0(base, "_p")
#    id_s <- paste0(base, "_s")
#    n_p  <- sum(raw$id == id_p)
#    n_s  <- sum(raw$id == id_s)
#    raw$id[raw$id == id_p] <- id_s
#    message("  ", id_p, " (", n_p, " fixes) + ", id_s, " (", n_s, " fixes)",
#            " → combined as ", id_s, " (", n_p + n_s, " fixes)")
#  }
#}

# ── Set x/y CRS (input and working CRS are both EPSG 26716) ─────────────────
message("\nCoordinate CRS: EPSG ", input_crs, " (working CRS EPSG ", utm_crs, ")")

pts_raw <- st_as_sf(raw, coords = c("x", "y"), crs = input_crs)
pts_proj <- st_transform(pts_raw, crs = utm_crs)

raw$x <- st_coordinates(pts_proj)[, 1]
raw$y <- st_coordinates(pts_proj)[, 2]

message("  Reprojection complete.")
message("  Sample reprojected coordinates (first 3 rows):")
message("    x: ", paste(round(head(raw$x, 3), 1), collapse = ", "))
message("    y: ", paste(round(head(raw$y, 3), 1), collapse = ", "))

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
          id               = as.character(aid),
          model_selected   = NA_character_,
          n_fixes          = n_fixes,
          duration_days    = round(duration_days, 1),
          tau_pos_months   = NA_real_,
          dof_area         = NA_real_,
          area_low_km2     = NA_real_,
          area_est_km2     = NA_real_,
          area_high_km2    = NA_real_,
          area_clipped_km2 = NA_real_,
          dof_flag         = NA_character_,
          shapefile        = NA_character_,
          status           = "SKIPPED — too few fixes",
          stringsAsFactors = FALSE
        ),
        akde = NULL
      ))
    }
    
    # Build amt track — data is in UTM Zone 16N NAD27 (EPSG 26716)
    trk <- make_track(
      ind_data,
      .x  = x,
      .y  = y,
      .t  = datetime,
      crs = utm_crs
    )
    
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
      st_set_crs(utm_crs) %>%
      st_make_valid()
    
    area_km2 <- round(as.numeric(st_area(hr_poly)) / 1e6, 4)
    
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
    message("  95% AKDE area (pre-clip): ", area_est_km2, " km²",
            " [", area_low_km2, " – ", area_high_km2, "]")
    
    # ── Clip home range to exclude Lake Michigan ──────────────────────────────
    hr_clipped <- tryCatch({
      clipped <- st_difference(hr_poly, lake_poly) %>%
        st_make_valid()
      message("  Lake Michigan clipping applied successfully.")
      clipped
    }, error = function(e) {
      message("  WARNING: Lake clipping failed (", e$message, ") — using unclipped polygon.")
      hr_poly
    })
    
    area_clipped_km2 <- round(as.numeric(st_area(hr_clipped)) / 1e6, 4)
    message("  95% AKDE area (post-clip): ", area_clipped_km2, " km²")
    
    # ── Add metadata and save shapefile (estimate only, clipped) ─────────────
    hr_clipped$id               <- as.character(aid)
    hr_clipped$level            <- 0.95
    hr_clipped$n_fixes          <- n_fixes
    hr_clipped$model_selected   <- model_name
    hr_clipped$dof_area         <- dof_area
    hr_clipped$area_est_km2     <- area_est_km2
    hr_clipped$area_clipped_km2 <- area_clipped_km2
    hr_clipped$dof_flag         <- dof_flag
    
    hr_clipped <- hr_clipped %>%
      select(id, level, n_fixes, model_selected, dof_area,
             area_est_km2, area_clipped_km2, dof_flag, geometry)
    
    safe_id <- gsub("[^A-Za-z0-9_-]", "_", as.character(aid))
    out_shp <- file.path(output_dir, paste0("akde_95_", safe_id, ".shp"))
    st_write(hr_clipped, dsn = out_shp, delete_dsn = TRUE, quiet = TRUE)
    message("  Saved shapefile: ", basename(out_shp))
    
    list(
      summary = data.frame(
        id               = as.character(aid),
        model_selected   = model_name,
        n_fixes          = n_fixes,
        duration_days    = round(duration_days, 1),
        tau_pos_months   = round(tau_pos_months, 2),
        dof_area         = dof_area,
        area_low_km2     = area_low_km2,
        area_est_km2     = area_est_km2,
        area_high_km2    = area_high_km2,
        area_clipped_km2 = area_clipped_km2,
        dof_flag         = dof_flag,
        shapefile        = basename(out_shp),
        status           = "OK",
        stringsAsFactors = FALSE
      ),
      akde = akde_hr
    )
    
  }, error = function(e) {
    message("  ERROR: ", conditionMessage(e))
    list(
      summary = data.frame(
        id               = as.character(aid),
        model_selected   = NA_character_,
        n_fixes          = NA_integer_,
        duration_days    = NA_real_,
        tau_pos_months   = NA_real_,
        dof_area         = NA_real_,
        area_low_km2     = NA_real_,
        area_est_km2     = NA_real_,
        area_high_km2    = NA_real_,
        area_clipped_km2 = NA_real_,
        dof_flag         = NA_character_,
        shapefile        = NA_character_,
        status           = paste0("ERROR — ", conditionMessage(e)),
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

summary_csv <- file.path(output_dir, "Chicago_AKDE_Homerange_Summary.csv")
write_csv(results_df, summary_csv)
message("\nSummary CSV saved to:\n  ", summary_csv)

# 2. Single RDS file with all AKDE objects
akde_objects <- setNames(
  lapply(results_list, `[[`, "akde"),
  results_df$id
)
akde_objects <- Filter(Negate(is.null), akde_objects)

rds_file <- file.path(output_dir, "Chicago_All_Akdes.rds")
saveRDS(akde_objects, rds_file)
message("All AKDE objects saved to:\n  ", rds_file)
message(sprintf("  %d animals saved: %s",
                length(akde_objects),
                paste(names(akde_objects), collapse = ", ")))

# 3. Verify shapefiles are estimate-only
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

low_dof <- results_df %>% filter(dof_flag == paste0("LOW DOF (<", dof_threshold, ")"))
if (nrow(low_dof) > 0) {
  message("\nAnimals with DOF < ", dof_threshold, " (still included in all outputs):")
  print(low_dof %>% select(id, model_selected, n_fixes, dof_area,
                           area_est_km2, area_clipped_km2, status), n = Inf)
} else {
  message("\nAll animals passed the DOF >= ", dof_threshold, " threshold.")
}

message("\nAll done. Files written to:\n  ", output_dir)
message("  - One shapefile per animal  (akde_95_<id>.shp)  [clipped to exclude Lake Michigan, EPSG 26716]")
message("  - Summary CSV               (Chicago_AKDE_homerange_summary.csv)")
message("  - All AKDE R objects        (Chicago_all_akdes.rds)")

# -----------------------------------------------------------------------------
# HOW TO RELOAD AND USE Chicago_all_akdes.rds LATER
# -----------------------------------------------------------------------------
#
#   akde_objects <- readRDS("path/to/Chicago_all_akdes.rds")
#
#   # Access a single animal
#   akde_objects[["1073_a"]]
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
