# =============================================================================
# Los_Angeles_Covariate_Extraction.R
#
#   Extract all spatial covariates for this study area at used and available
#   points: VIIRS night-light radiance, NALCMS land cover distances, NDVI,
#   distance to roads, elevation and slope, and zenith sky brightness.
#
# Study area    : LosAngeles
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
library(lubridate)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
source("Coyote_Functions.R")


# =============================================================================
# BULK COVARIATE EXTRACTION
# =============================================================================
# =============================================================================
# Los Angeles Coyote RSF — Bulk Covariate Extraction
# =============================================================================
# Covariates extracted:
#   ndvi              (band matched to datetime year, 2012-2025)
#   elevation, slope  (static, 2-band raster)
#   avg_radiance      (extracted in the VIIRS section below)
#   dist_road         (static)
#   zenith_brightness (static, World Atlas 2015)
#   dist_natural      (NALCMS forest + shrub + grassland + wetland combined)
#   dist_forest, dist_shrub, dist_grassland, dist_wetland,
#   dist_agriculture, dist_developed, dist_water
#                     (NALCMS, band matched to datetime year: 2010/2015/2020)
#
# Log-transformed and scaled columns are added in the last section.
#
# Requirements: terra, lubridate
# =============================================================================


# =============================================================================
# PATHS
# =============================================================================

rsf_path       <- file.path(data_root, "Los_Angeles_Coyote_Data", "LA_RSF_data", "Los_Angeles_RSF_Night.csv")
ndvi_path      <- file.path(coyote_gis, "Los_Angeles_Coyotes", "LA_NDVI_annual_2012_2025.tif")
elevslope_path <- file.path(coyote_gis, "Los_Angeles_Coyotes", "LA_Elevation_Slope.tif")
roads_path     <- file.path(coyote_gis, "Los_Angeles_Coyotes", "LA_TIGER_Roads_raster.tif")
zenith_path    <- file.path(coyote_gis, "Los_Angeles_Coyotes", "LA_World_Atlas_2015.tif")
nalcms_path    <- file.path(coyote_gis, "Los_Angeles_Coyotes", "LA_NALCMS_2010_2015_2020.tif")

out_path       <- file.path(data_root, "Los_Angeles_Coyote_Data", "LA_RSF_data", "Los_Angeles_RSF_Night.csv")
temp_dir       <- file.path(data_root, "Los_Angeles_Coyote_Data", "LA_RSF_data", "temp_la_covariates")
dir.create(temp_dir, showWarnings = FALSE, recursive = TRUE)

# LA is in UTM Zone 11N
proj_crs <- "EPSG:32611"

terraOptions(memfrac = 0.8, tempdir = temp_dir, progress = 10)

# =============================================================================
# 1. Load RSF data and parse datetime
# =============================================================================

message("Loading RSF data...")
rsf <- read.csv(rsf_path)

rsf$datetime_parsed <- parse_date_time(rsf$datetime,
                                       orders = c("ymd_HMS", "ymd_HM", "ymd",
                                                  "mdy_HMS", "mdy"))
rsf$year <- year(rsf$datetime_parsed)

cat(sprintf("  %d rows | years present: %d - %d\n",
            nrow(rsf), min(rsf$year), max(rsf$year)))

# =============================================================================
# 2. Helpers
# =============================================================================

# closest_band_index() now lives in Coyote_Functions.R

# Build spatial points (WGS84) once
pts <- vect(rsf, geom = c("longitude", "latitude"), crs = "EPSG:4326")

# Extract a single-band raster at point locations
# extract_vals() now lives in Coyote_Functions.R

# Extract from a multi-band raster, matching each point to the band whose
# year is closest to that point's datetime year.
extract_by_closest_year <- function(raster_multi, available_years, pts_in, var_name) {
  pts_proj <- project(pts_in, crs(raster_multi))
  result   <- rep(NA_real_, nrow(rsf))
  
  for (y in sort(unique(rsf$year))) {
    band_idx <- closest_band_index(y, available_years)
    idx      <- which(rsf$year == y)
    cat(sprintf("    year %d -> band %d (%d)  [%d points]\n",
                y, band_idx, available_years[band_idx], length(idx)))
    result[idx] <- terra::extract(raster_multi[[band_idx]], pts_proj[idx])[, 2]
  }
  result
}

# =============================================================================
# 3. NDVI — band matched to year (2012-2025)
# =============================================================================

message("\nExtracting NDVI...")
ndvi_r <- rast(ndvi_path)
ndvi_years <- 2012:2025

if (nlyr(ndvi_r) != length(ndvi_years)) {
  warning(sprintf("NDVI raster has %d bands but expected %d (years %d-%d). Verify band order.",
                  nlyr(ndvi_r), length(ndvi_years), min(ndvi_years), max(ndvi_years)))
}

rsf$ndvi <- extract_by_closest_year(ndvi_r, ndvi_years, pts, "ndvi")

# =============================================================================
# 4. Elevation + Slope — static 2-band raster
# =============================================================================

message("\nExtracting elevation and slope...")
elevslope_r <- rast(elevslope_path)
cat("  Band names found in raster: ", paste(names(elevslope_r), collapse = ", "), "\n")
cat("  ASSUMING band 1 = elevation, band 2 = slope. Verify against names above.\n")

rsf$elevation <- extract_vals(elevslope_r[[1]], pts)
rsf$slope     <- extract_vals(elevslope_r[[2]], pts)

# =============================================================================
# 6. Roads — distance to nearest road (disk-backed)
# =============================================================================

message("\nComputing dist_road...")
roads_r <- rast(roads_path)

if (is.lonlat(roads_r)) {
  roads_proj <- project(roads_r, proj_crs)
} else {
  roads_proj <- roads_r
}

roads_mask <- ifel(roads_proj > 0, 1, NA,
                   filename = file.path(temp_dir, "roads_mask.tif"), overwrite = TRUE)
roads_dist <- distance(roads_mask,
                       filename = file.path(temp_dir, "roads_dist.tif"), overwrite = TRUE)

pts_roads     <- project(pts, crs(roads_dist))
rsf$dist_road <- terra::extract(roads_dist, pts_roads)[, 2]

# =============================================================================
# 7. Zenith brightness — static (World Atlas 2015)
# =============================================================================

message("\nExtracting zenith_brightness...")
zenith_r <- rast(zenith_path)
rsf$zenith_brightness <- extract_vals(zenith_r, pts)

# =============================================================================
# 8. NALCMS — distance from habitat classes, band matched to year
#    Bands: 2010, 2015, 2020
# =============================================================================

message("\nComputing NALCMS distance covariates (band matched to year)...")
nalcms_r <- rast(nalcms_path)
nalcms_years <- c(2010, 2015, 2020)

if (nlyr(nalcms_r) != length(nalcms_years)) {
  warning(sprintf("NALCMS raster has %d bands but expected %d (years %s). Verify band order.",
                  nlyr(nalcms_r), length(nalcms_years), paste(nalcms_years, collapse = ", ")))
}

if (is.lonlat(nalcms_r)) {
  nalcms_proj <- project(nalcms_r, proj_crs, method = "near")
} else {
  nalcms_proj <- nalcms_r
}

pts_nalcms <- project(pts, crs(nalcms_proj))

# Diagnostic: confirm class codes match raster contents (band 1 shown as example)
message("NALCMS band 1 value frequencies (check class codes):")
print(freq(nalcms_proj[[1]]))

# Determine which band each row should use
rsf$nalcms_band <- sapply(rsf$year, closest_band_index, available_years = nalcms_years)
cat("Rows per NALCMS band:\n")
print(table(nalcms_years[rsf$nalcms_band]))

classes_list <- list(
  dist_natural     = c(1, 2, 3, 4, 5, 6,   # forest
                       7, 8, 11,           # shrub
                       9, 10, 12,          # grassland
                       14),                # wetland
  dist_forest      = c(1, 2, 3, 4, 5, 6),
  dist_shrub       = c(7, 8, 11),
  dist_grassland   = c(9, 10, 12),
  dist_wetland     = 14,
  dist_agriculture = 15,
  dist_developed   = 17,
  dist_water       = 18
)

# Initialize output columns
for (cls_name in names(classes_list)) {
  rsf[[cls_name]] <- NA_real_
}

# For each NALCMS band, compute all distance rasters once, then extract
# for the subset of points assigned to that band.
for (b in seq_along(nalcms_years)) {
  
  idx_b <- which(rsf$nalcms_band == b)
  if (length(idx_b) == 0) next
  
  message(sprintf("\n--- NALCMS band %d (year %d) — %d points ---",
                  b, nalcms_years[b], length(idx_b)))
  
  band_r <- nalcms_proj[[b]]
  dist_layers <- list()
  
  for (cls_name in names(classes_list)) {
    codes <- classes_list[[cls_name]]
    message("  ", cls_name, " (codes: ", paste(codes, collapse = ", "), ")...")
    
    rcl_matrix    <- cbind(codes, rep(1, length(codes)))
    binary_raster <- classify(band_r, rcl_matrix, others = NA)
    
    n_target <- global(binary_raster, "sum", na.rm = TRUE)[[1]]
    if (is.na(n_target) || n_target == 0) {
      warning("    Mask empty for ", cls_name, " in band ", b, ". Will be NA.")
      next
    }
    
    dist_layers[[cls_name]] <- distance(binary_raster)
  }
  
  if (length(dist_layers) == 0) next
  
  dist_stack <- rast(dist_layers)
  names(dist_stack) <- names(dist_layers)
  
  vals <- terra::extract(dist_stack, pts_nalcms[idx_b], ID = FALSE)
  for (cls_name in names(dist_layers)) {
    rsf[[cls_name]][idx_b] <- vals[[cls_name]]
  }
}

rsf$nalcms_band <- NULL

# =============================================================================
# 9. Save output
# =============================================================================

rsf$datetime_parsed <- NULL

write.csv(rsf, out_path, row.names = FALSE)

message("\n=== Extraction complete ===")
message("Output: ", out_path)
message("Temp rasters in: ", temp_dir, " (delete after verifying results)")

cat("\nSummary of extracted covariates:\n")
print(summary(rsf[, c(names(classes_list), "dist_road",
                       "ndvi", "elevation", "slope", "zenith_brightness")]))


# =============================================================================
# VIIRS NIGHT-LIGHT RADIANCE
# =============================================================================
# Runs after the sections above on the same night dataset.
rsf_data_all <- read.csv(file.path(data_root, "Los_Angeles_Coyote_Data", "LA_RSF_data", "Los_Angeles_RSF_Night.csv"), header = TRUE, stringsAsFactors = FALSE)

viirs <- rast(file.path(coyote_gis, "Los_Angeles_Coyotes", "LosAngeles_VIIRS_Annual_AvgRad.tif"))

# build points in WGS84 (lon/lat) so terra can reproject to the raster's UTM CRS
pts <- vect(rsf_data_all, geom = c("longitude", "latitude"), crs = "EPSG:4326")

# extract all bands at once
extracted <- extract(viirs, pts)

# match each row's year to the correct band; years before 2013 (the raster's earliest band)
# are clamped to the 2013 band, since VIIRS nighttime-lights data doesn't exist earlier
band_years <- as.integer(sub("VIIRS_", "", names(viirs)))
row_years <- pmax(rsf_data_all$year, min(band_years))
col_idx <- match(row_years, band_years) + 1  # +1 because column 1 of `extracted` is the point ID

rsf_data_all$avg_radiance <- extracted[cbind(seq_len(nrow(extracted)), col_idx)]

# scale (z-score), matching how avg_radiance_scl is computed elsewhere in these datasets
rsf_data_all$avg_radiance_scl <- as.numeric(scale(rsf_data_all$avg_radiance))

write.csv(rsf_data_all, file.path(data_root, "Los_Angeles_Coyote_Data", "LA_RSF_data", "Los_Angeles_RSF_Night.csv"), row.names = FALSE)


# =============================================================================
# LOG TRANSFORM AND SCALE
# =============================================================================
# Must run last: adds the _log_scl and _scl columns for every covariate.
# Values are the constants added to each distance before taking the log.
night_path <- file.path(data_root, "Los_Angeles_Coyote_Data", "LA_RSF_data", "Los_Angeles_RSF_Night.csv")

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
