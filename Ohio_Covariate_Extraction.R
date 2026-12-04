# =============================================================================
# Ohio_Covariate_Extraction.R
#
#   Extract all spatial covariates for this study area at used and available
#   points: VIIRS night-light radiance, NALCMS land cover distances, NDVI,
#   distance to roads, elevation and slope, and zenith sky brightness.
#
# Study area    : Ohio
# Pipeline stage: 3. Covariate extraction  (see README.md for run order)
#
# Data are archived separately; see README.md for the Dryad DOI and
# Expected_Data_Layout.md for the directory structure these paths assume.
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(terra)
library(dplyr)
library(lubridate)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
source("Coyote_Functions.R")


# =============================================================================
# COVARIATES OTHER THAN NALCMS LAND COVER
# =============================================================================
# =============================================================================
# Ohio Coyote RSF — Bulk Covariate Extraction
# =============================================================================
# Covariates extracted:
#   elevation, zenith_brightness, avg_radiance, ndvi (band matched to year),
#   dist_road,
#   dist_forest, dist_shrub, dist_grassland, dist_wetland,
#   dist_agriculture, dist_developed, dist_water
#
# Requirements: terra, dplyr, lubridate
# install.packages(c("terra", "dplyr", "lubridate"))
# =============================================================================


# =============================================================================
# USER SETTINGS — adjust column names to match your CSV
# =============================================================================

datetime_col <- "datetime"    # column holding datetime (POSIXct or parseable string)
lon_col      <- "longitude"  # longitude column
lat_col      <- "latitude"   # latitude column
input_crs    <- "EPSG:4326"  # CRS of your x/y coordinates (WGS84 = EPSG:4326)

# Projected CRS used for distance calculations (UTM Zone 17N covers Ohio)
proj_crs <- "EPSG:32617"

# =============================================================================
# FILE PATHS
# =============================================================================

rsf_path    <- file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "Ohio_RSF_Night_Data.csv")
ndvi_path   <- file.path(coyote_gis, "Ohio_Coyotes", "Ohio_NDVI_2024_2025.tif")
elev_path   <- file.path(coyote_gis, "Ohio_Coyotes", "Ohio_Elevation_SRTM30m.tif")
zenith_path <- file.path(coyote_gis, "Ohio_Coyotes", "Ohio_World_Atlas_zenith_brightness.tif")
roads_path  <- file.path(coyote_gis, "Ohio_Coyotes", "Ohio_TIGER_Roads_Raster.tif")
nalcms_path <- file.path(coyote_gis, "Ohio_Coyotes", "Ohio_NALCMS_2020.tif")

out_path    <- file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "Ohio_RSF_Night_Data.csv")

# =============================================================================
# 1. Load RSF data
# =============================================================================

message("Loading RSF data...")
rsf <- read.csv(rsf_path)

# Parse datetime and extract year
rsf$datetime_parsed <- parse_date_time(rsf[[datetime_col]],
                                       orders = c("ymd_HMS", "ymd_HM", "ymd",
                                                  "mdy_HMS", "mdy"))
rsf$year <- year(rsf$datetime_parsed)

cat(sprintf("  %d rows loaded | years present: %s\n",
            nrow(rsf), paste(sort(unique(rsf$year)), collapse = ", ")))

# =============================================================================
# 2. Load rasters
# =============================================================================

message("Loading rasters...")
ndvi_r   <- rast(ndvi_path)    # 2 bands: band 1 = 2024, band 2 = 2025
elev_r   <- rast(elev_path)
zenith_r <- rast(zenith_path)
roads_r  <- rast(roads_path)
nalcms_r <- rast(nalcms_path)

ndvi_2024 <- ndvi_r[[1]]
ndvi_2025 <- ndvi_r[[2]]

# =============================================================================
# 3. Build spatial points (WGS84)
# =============================================================================

pts <- vect(rsf, geom = c(lon_col, lat_col), crs = input_crs)

# =============================================================================
# 4. Helper functions
# =============================================================================

# Extract values from any single-band raster at point locations
# (reprojects points to raster CRS automatically)
# extract_vals() now lives in Coyote_Functions.R

# Compute distance (meters) from each point to nearest pixel of target class(es).
# Uses app() with base-R %in% — the most reliable way to create a binary mask
# across terra versions. Also guards against the all-NA case: terra's distance()
# returns 0 everywhere when the mask is entirely NA, which silently hides a
# class-code mismatch. The guard converts that to a warning + NA column instead.
# raster_proj must already be in a projected CRS.
# dist_from_class() now lives in Coyote_Functions.R

# =============================================================================
# 5. Simple raster extractions
# =============================================================================

message("Extracting elevation...")
rsf$elevation <- extract_vals(elev_r, pts)

message("Extracting zenith_brightness...")
rsf$zenith_brightness <- extract_vals(zenith_r, pts)


# =============================================================================
# 6. NDVI — band matched to year
#    2024       → band 1
#    2025, 2026 → band 2
# =============================================================================

message("Extracting NDVI (band matched to year)...")
rsf$ndvi <- NA_real_

idx_2024     <- which(rsf$year == 2024)
idx_2025plus <- which(rsf$year %in% c(2025, 2026))
other_idx    <- which(!rsf$year %in% c(2024, 2025, 2026))

if (length(idx_2024) > 0) {
  rsf$ndvi[idx_2024] <- extract_vals(ndvi_2024, pts[idx_2024])
  cat(sprintf("  2024 (band 1): %d points\n", length(idx_2024)))
}

if (length(idx_2025plus) > 0) {
  rsf$ndvi[idx_2025plus] <- extract_vals(ndvi_2025, pts[idx_2025plus])
  cat(sprintf("  2025/2026 (band 2): %d points\n", length(idx_2025plus)))
}

if (length(other_idx) > 0) {
  warning(sprintf(
    "%d points have unexpected years (%s) — NDVI will be NA for these rows.",
    length(other_idx),
    paste(unique(rsf$year[other_idx]), collapse = ", ")
  ))
}

# =============================================================================
# 7. Roads — distance to nearest road pixel
# =============================================================================

message("Computing dist_road...")

# Reproject roads raster to projected CRS once
if (is.lonlat(roads_r)) {
  roads_proj <- project(roads_r, proj_crs)
} else {
  roads_proj <- roads_r
}

# Non-zero pixels = road presence
roads_mask <- ifel(roads_proj > 0, 1, NA)
roads_dist <- distance(roads_mask)

pts_roads <- project(pts, crs(roads_dist))
rsf$dist_road <- extract(roads_dist, pts_roads)[, 2]


# =============================================================================
# 9. Drop helper columns and save
# =============================================================================

rsf$datetime_parsed <- NULL   # remove internal parse column; keep original

write.csv(rsf, out_path, row.names = FALSE)

message("\n=== Extraction complete ===")
message("Output: ", out_path)

new_cols <- c("elevation", "zenith_brightness", "ndvi", "dist_road")

cat("\nSummary of extracted covariates:\n")
print(summary(rsf[, new_cols]))



# =============================================================================
# NALCMS LAND COVER DISTANCES
# =============================================================================
# =============================================================================
# NALCMS Distance Extraction — disk-backed processing for large rasters
# Run this in your existing R session where rsf and pts already exist,
# OR run from scratch — the script rebuilds any missing objects automatically.
# =============================================================================


# =============================================================================
# TEMP DIRECTORY & TERRA OPTIONS
# =============================================================================

temp_dir <- file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "temp_nalcms")
dir.create(temp_dir, showWarnings = FALSE, recursive = TRUE)

terraOptions(memfrac  = 0.8,     # use up to 80% of available RAM
             tempdir  = temp_dir, # write temp files here
             progress = 10)       # show progress every 10%

message("Temp directory: ", temp_dir)

# =============================================================================
# REBUILD OBJECTS IF NOT IN SESSION
# =============================================================================

nalcms_path <- file.path(coyote_gis, "Ohio_Coyotes", "Ohio_NALCMS_2020.tif")
rsf_path    <- file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "Ohio_RSF_Night_Data.csv")

if (!exists("nalcms_proj")) {
  message("Loading and reprojecting NALCMS raster...")
  nalcms_r <- rast(nalcms_path)
  if (is.lonlat(nalcms_r)) {
    nalcms_proj <- project(nalcms_r, "EPSG:32617", method = "near")
  } else {
    nalcms_proj <- nalcms_r
  }
  message("  NALCMS CRS: ", crs(nalcms_proj, describe = TRUE)$code)
}

if (!exists("pts_nalcms")) {
  if (!exists("pts")) {
    message("Loading RSF data and building spatial points...")
    rsf <- read.csv(rsf_path)
    pts <- vect(rsf, geom = c("longitude", "latitude"), crs = "EPSG:4326")
  }
  pts_nalcms <- project(pts, crs(nalcms_proj))
  message("  Points reprojected: ", nrow(pts_nalcms))
}

# =============================================================================
# FUNCTION — disk-backed distance calculation
# Writes binary mask and distance raster to disk to avoid memory overflow.
# =============================================================================

# dist_from_class_disk() now lives in Coyote_Functions.R

# =============================================================================
# NALCMS DISTANCE EXTRACTIONS
# =============================================================================

message("\n=================================================================")
message("CALCULATING NALCMS DISTANCES")
message("=================================================================")
start_time <- Sys.time()

rsf$dist_forest      <- dist_from_class_disk(nalcms_proj, c(1, 2, 3, 4, 5, 6), pts_nalcms, "dist_forest")
rsf$dist_shrub       <- dist_from_class_disk(nalcms_proj, c(7, 8, 11),          pts_nalcms, "dist_shrub")
rsf$dist_grassland   <- dist_from_class_disk(nalcms_proj, c(9, 10, 12),         pts_nalcms, "dist_grassland")
rsf$dist_wetland     <- dist_from_class_disk(nalcms_proj, 14,                   pts_nalcms, "dist_wetland")
rsf$dist_agriculture <- dist_from_class_disk(nalcms_proj, 15,                   pts_nalcms, "dist_agriculture")
rsf$dist_developed   <- dist_from_class_disk(nalcms_proj, 17,                   pts_nalcms, "dist_developed")
rsf$dist_water       <- dist_from_class_disk(nalcms_proj, 18,                   pts_nalcms, "dist_water")
rsf$dist_natural     <- dist_from_class_disk(nalcms_proj, c(1:12, 14),          pts_nalcms, "dist_natural")

elapsed <- difftime(Sys.time(), start_time, units = "mins")
message("\nTotal processing time: ", round(elapsed, 1), " minutes")

# =============================================================================
# SUMMARY & SAVE
# =============================================================================

nalcms_cols <- c("dist_forest", "dist_shrub", "dist_grassland", "dist_wetland",
                 "dist_agriculture", "dist_developed", "dist_water")

print(summary(rsf[, nalcms_cols]))

all_zero <- all(rsf$dist_forest == 0, na.rm = TRUE)
if (all_zero) {
  message("\n!!! Still getting zeros. Check intermediate rasters in: ", temp_dir)
} else {
  message("\nSuccess! Distances look valid.")
}

out_path <- file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "Ohio_RSF_Night_Data.csv")

rsf$datetime_parsed <- NULL
write.csv(rsf, out_path, row.names = FALSE)
message("Saved to: ", out_path)



# =============================================================================
# ELEVATION AND SLOPE
# =============================================================================
# ── Load Data ────────────────────────────────────────────────────
rsf_data_all <- read.csv(file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "Ohio_RSF_Night_Data.csv"))

# ── Load Rasters ─────────────────────────────────────────────────
slope_rast     <- rast(file.path(coyote_gis, "Ohio_Coyotes", "Ohio_Slope_SRTM30m.tif"))
elevation_rast <- rast(file.path(coyote_gis, "Ohio_Coyotes", "Ohio_Elevation_SRTM30m.tif"))

# ── Convert Points to SpatVector (EPSG:32617) ────────────────────
pts <- vect(rsf_data_all,
            geom = c("longitude", "latitude"),
            crs  = "EPSG:4326")

pts <- project(pts, "EPSG:32617")

# ── Reproject Points to Match Raster CRS (if needed) ─────────────
# The GEE exports were in EPSG:4326, so we reproject points to match
pts_reproj <- project(pts, crs(slope_rast))

# ── Extract Slope ─────────────────────────────────────────────────
slope_vals <- extract(slope_rast, pts_reproj)
rsf_data_all$slope <- slope_vals[, 2]

# ── Extract Elevation ─────────────────────────────────────────────
elev_vals <- extract(elevation_rast, pts_reproj)
rsf_data_all$elevation <- elev_vals[, 2]

# ── Quick Check ───────────────────────────────────────────────────
cat("Summary of extracted slope:\n")
print(summary(rsf_data_all$slope))

cat("\nSummary of extracted elevation:\n")
print(summary(rsf_data_all$elevation))

cat("\nNAs in slope:    ", sum(is.na(rsf_data_all$slope)))
cat("\nNAs in elevation:", sum(is.na(rsf_data_all$elevation)), "\n")

# ── Save Output ───────────────────────────────────────────────────
write.csv(rsf_data_all, 
          file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "Ohio_RSF_Night_Data.csv"),
          row.names = FALSE)

cat("\nDone! File saved as Ohio_RSF_Night_Data.csv\n")




# =============================================================================
# VIIRS NIGHT-LIGHT RADIANCE
# =============================================================================
# Runs after the sections above on the same night dataset.
rsf_data_all <- read.csv(file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "Ohio_RSF_Night_Data.csv"), header = TRUE, stringsAsFactors = FALSE)

viirs <- rast(file.path(coyote_gis, "Ohio_Coyotes", "Ohio_VIIRS_Annual_AvgRad.tif"))

# build points in WGS84 (lon/lat) so terra can reproject to the raster's UTM CRS
pts <- vect(rsf_data_all, geom = c("longitude", "latitude"), crs = "EPSG:4326")

# extract all bands at once
extracted <- extract(viirs, pts)

# match each row's year to the correct band; the raster only has bands for 2024-2025,
# so 2026 rows (no composite available yet) are clamped to the 2025 band
band_years <- as.integer(sub("VIIRS_", "", names(viirs)))
row_years <- pmin(pmax(rsf_data_all$year, min(band_years)), max(band_years))
col_idx <- match(row_years, band_years) + 1  # +1 because column 1 of `extracted` is the point ID

rsf_data_all$avg_radiance <- extracted[cbind(seq_len(nrow(extracted)), col_idx)]

# scale (z-score), matching how avg_radiance_scl is computed elsewhere in these datasets
rsf_data_all$avg_radiance_scl <- as.numeric(scale(rsf_data_all$avg_radiance))
write.csv(rsf_data_all, file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "Ohio_RSF_Night_Data.csv"), row.names = FALSE)


# =============================================================================
# LOG TRANSFORM AND SCALE
# =============================================================================
# Must run last: adds the _log_scl and _scl columns for every covariate.
# Values are the constants added to each distance before taking the log.
night_path <- file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "Ohio_RSF_Night_Data.csv")

rsf_model <- read.csv(night_path)
rsf_model <- add_model_covariates(
  rsf_model,
  log_offset = c(
    dist_natural     = 1,
    dist_forest      = 1,
    dist_shrub       = 1,
    dist_grassland   = 1,
    dist_wetland     = 1,
    dist_agriculture = 1,
    dist_developed   = 1,
    dist_water       = 1,
    dist_road        = 1
  ),
  scale_vars = c("avg_radiance", "ndvi", "elevation", "slope", "zenith_brightness")
)

write.csv(rsf_model, night_path, row.names = FALSE)
