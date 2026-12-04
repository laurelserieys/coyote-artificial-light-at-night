# =============================================================================
# Atlanta_Covariate_Extraction.R
#
#   Extract all spatial covariates for this study area at used and available
#   points: VIIRS night-light radiance, NALCMS land cover distances, NDVI,
#   distance to roads, elevation and slope, and zenith sky brightness.
#
# Study area    : Atlanta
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

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
source("Coyote_Functions.R")


# =============================================================================
# VIIRS NIGHT-LIGHT RADIANCE
# =============================================================================
# ============================================================
# Atlanta: re-extract ALAN (VIIRS annual average radiance)
# and re-scale the ALAN covariates
#
# Raster: Atlanta_VIIRS_Annual_AvgRad.tif
#   bands VIIRS_2022 ... VIIRS_2025, EPSG:32616, ~463.83 m
#   Source: VIIRS VNL V2.2 annual composites, 'average' band
# Points: x / y columns in EPSG:32616 (UTM 16N)
#
# Recomputes (same methods as the original columns):
#   avg_radiance          raw radiance for the matching year
#   avg_radiance_scl      z-score across the full dataset
# ============================================================

# ----- 1. LOAD DATA ---------------------------------------------
rsf_data_all <- read.csv(file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv"))

rsf_data_all$year <- as.integer(substr(rsf_data_all$datetime, 1, 4))

viirs <- rast(file.path(coyote_gis, "Atlanta_Coyotes", "Atlanta_VIIRS_Annual_AvgRad.tif"))
print(names(viirs))   # should be VIIRS_2022 VIIRS_2023 VIIRS_2024 VIIRS_2025
print(crs(viirs, describe = TRUE)$code)   # should be 32616

# ----- 2. MATCH EACH POINT TO ITS YEAR'S BAND -------------------
viirs_years <- as.integer(sub("VIIRS_", "", names(viirs)))

# Nearest available year (all Atlanta years 2022–2025 have a band,
# so this only matters if a year falls outside the raster's range)
rsf_data_all$viirs_year <- pmin(pmax(rsf_data_all$year, min(viirs_years)),
                                max(viirs_years))

# ----- 3. EXTRACT -------------------------------------------------
pts <- vect(rsf_data_all, geom = c("x", "y"), crs = "EPSG:32616")
ext <- terra::extract(viirs, pts, ID = FALSE)

col_idx <- match(paste0("VIIRS_", rsf_data_all$viirs_year), names(ext))
rsf_data_all$avg_radiance <- ext[cbind(seq_len(nrow(ext)), col_idx)]

# ----- 4. CHECKS --------------------------------------------------
cat("Rows:                    ", nrow(rsf_data_all), "\n")
cat("Points reassigned year:  ", sum(rsf_data_all$year != rsf_data_all$viirs_year), "\n")
cat("NA radiance (outside raster):", sum(is.na(rsf_data_all$avg_radiance)), "\n")
print(summary(rsf_data_all$avg_radiance))
print(tapply(rsf_data_all$avg_radiance, rsf_data_all$year, mean, na.rm = TRUE))

# ----- 5. TRANSFORM AND SCALE ------------------------------------
# z-scores computed across the full dataset (all individuals and age classes),
# matching how the original columns were scaled
rsf_data_all <- rsf_data_all %>%
  mutate(
    avg_radiance_scl = as.numeric(scale(avg_radiance))
  ) %>%
  select(-viirs_year)

# Confirm scaling (means ~0, SDs ~1)
print(c(mean = mean(rsf_data_all$avg_radiance_scl, na.rm = TRUE),
        sd   = sd(rsf_data_all$avg_radiance_scl,   na.rm = TRUE)))

# ----- 6. SAVE (new file — original left untouched) --------------
write.csv(rsf_data_all,
          file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv"),
          row.names = FALSE)



# =============================================================================
# ELEVATION AND SLOPE
# =============================================================================
# ============================================================
# Extract Elevation and Slope for RSF GPS Dataset
# Band 1: elevation_m | Band 2: slope_deg
# ============================================================

# --- Load Libraries ---

# --- Load Data ---
rsf_data_all <- read.csv(file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv"))

topo <- rast(file.path(coyote_gis, "Atlanta_Coyotes", "Atlanta_Elevation_Slope.tif"))

# Confirm band names and count
cat("Number of bands:", nlyr(topo), "\n")
cat("Band names:", names(topo), "\n")

# --- Convert Longitude/Latitude to UTM x/y (EPSG:32616) ---
pts_ll <- vect(rsf_data_all,
               geom = c("longitude", "latitude"),
               crs = "EPSG:4326")

pts_utm <- project(pts_ll, "EPSG:32616")

# Add x/y columns back to dataframe so they are saved in output
rsf_data_all$x <- crds(pts_utm)[, 1]
rsf_data_all$y <- crds(pts_utm)[, 2]

# --- Select Elevation and Slope Bands ---
elev  <- topo[[1]]   # elevation_m
slope <- topo[[2]]   # slope_deg

# --- Extract Elevation ---
elev_extracted <- terra::extract(elev, pts_utm, method = "bilinear")
rsf_data_all$elevation <- elev_extracted[, 2]   # <-- updated

# --- Extract Slope ---
slope_extracted <- terra::extract(slope, pts_utm, method = "bilinear")
rsf_data_all$slope <- slope_extracted[, 2]   # <-- updated

# --- Preview & Summary ---
head(rsf_data_all)
cat("\nSummary of extracted variables:\n")
print(rsf_data_all %>%
        summarise(mean_elev  = round(mean(elevation, na.rm = TRUE), 2),   # <-- updated
                  min_elev   = round(min(elevation,  na.rm = TRUE), 2),   # <-- updated
                  max_elev   = round(max(elevation,  na.rm = TRUE), 2),   # <-- updated
                  mean_slope = round(mean(slope,     na.rm = TRUE), 2),   # <-- updated
                  min_slope  = round(min(slope,      na.rm = TRUE), 2),   # <-- updated
                  max_slope  = round(max(slope,      na.rm = TRUE), 2),   # <-- updated
                  n_NA_elev  = sum(is.na(elevation)),                     # <-- updated
                  n_NA_slope = sum(is.na(slope))))                        # <-- updated

# --- Save (all original columns + x, y, elevation, slope) ---
write.csv(rsf_data_all,
          file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv"),
          row.names = FALSE)

cat("\nDone! File saved to Atlanta_RSF_data folder.\n")



# =============================================================================
# NALCMS LAND COVER DISTANCES
# =============================================================================
# =============================================================================
# Atlanta Coyote RSF — NALCMS Distance Extraction
# Disk-backed processing for large rasters
# =============================================================================


# =============================================================================
# PATHS
# =============================================================================

rsf_path    <- file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv")
nalcms_path <- file.path(coyote_gis, "Atlanta_Coyotes", "Atlanta_NALCMS_2020.tif")
out_path    <- file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv")
temp_dir    <- file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "temp_nalcms")

dir.create(temp_dir, showWarnings = FALSE, recursive = TRUE)

# Projected CRS for Atlanta — UTM Zone 16N
proj_crs <- "EPSG:32616"

# =============================================================================
# TERRA OPTIONS — disk-backed processing to avoid memory overflow
# =============================================================================

terraOptions(memfrac  = 0.8,
             tempdir  = temp_dir,
             progress = 10)

message("Temp directory: ", temp_dir)

# =============================================================================
# LOAD DATA
# =============================================================================

message("Loading RSF data...")
rsf <- read.csv(rsf_path)
message("  Rows: ", nrow(rsf))

message("Loading NALCMS raster...")
nalcms_r <- rast(nalcms_path)
message("  CRS: ", crs(nalcms_r, describe = TRUE)$code)
message("  Dimensions: ", nrow(nalcms_r), " x ", ncol(nalcms_r))
message("  Total pixels: ", format(ncell(nalcms_r), big.mark = ","))

# Reproject NALCMS to UTM Zone 16N if needed
if (is.lonlat(nalcms_r)) {
  message("Reprojecting NALCMS to UTM Zone 16N...")
  nalcms_proj <- project(nalcms_r, proj_crs, method = "near")
} else {
  nalcms_proj <- nalcms_r
}

# Build spatial points from WGS84 lon/lat, then project to NALCMS CRS
message("Creating spatial points...")
pts      <- vect(rsf, geom = c("longitude", "latitude"), crs = "EPSG:4326")
pts_proj <- project(pts, crs(nalcms_proj))
message("  Points: ", nrow(pts_proj))

# Diagnostic: confirm class codes exist in raster
message("\nNALCMS value frequencies:")
print(freq(nalcms_proj))

# =============================================================================
# FUNCTION — disk-backed distance calculation
# =============================================================================

# dist_from_class_disk() now lives in Coyote_Functions.R

# =============================================================================
# RUN EXTRACTIONS
# =============================================================================

message("\n=================================================================")
message("CALCULATING NALCMS DISTANCES")
message("=================================================================")
start_time <- Sys.time()

rsf$dist_forest      <- dist_from_class_disk(nalcms_proj, c(1, 2, 3, 4, 5, 6), pts_proj, "dist_forest")
rsf$dist_shrub       <- dist_from_class_disk(nalcms_proj, c(7, 8, 11),          pts_proj, "dist_shrub")
rsf$dist_grassland   <- dist_from_class_disk(nalcms_proj, c(9, 10, 12),         pts_proj, "dist_grassland")
rsf$dist_wetland     <- dist_from_class_disk(nalcms_proj, 14,                   pts_proj, "dist_wetland")
rsf$dist_agriculture <- dist_from_class_disk(nalcms_proj, 15,                   pts_proj, "dist_agriculture")
rsf$dist_developed   <- dist_from_class_disk(nalcms_proj, 17,                   pts_proj, "dist_developed")
rsf$dist_water       <- dist_from_class_disk(nalcms_proj, 18,                   pts_proj, "dist_water")
rsf$dist_natural     <- dist_from_class_disk(nalcms_proj, c(1:12, 14),          pts_proj, "dist_natural")

elapsed <- difftime(Sys.time(), start_time, units = "mins")
message("\nTotal processing time: ", round(elapsed, 1), " minutes")

# =============================================================================
# SUMMARY & SAVE
# =============================================================================

nalcms_cols <- c("dist_forest", "dist_shrub", "dist_grassland", "dist_wetland",
                 "dist_agriculture", "dist_developed", "dist_water")

message("\nSummary of extracted distances:")
print(summary(rsf[, nalcms_cols]))

all_zero <- all(rsf$dist_forest == 0, na.rm = TRUE)
if (all_zero) {
  message("\n!!! Still getting zeros. Check intermediate rasters in: ", temp_dir)
} else {
  message("\nSuccess! Distances look valid.")
}

write.csv(rsf, out_path, row.names = FALSE)
message("Saved to: ", out_path)
message("\nTemp rasters in: ", temp_dir)
message("You can delete this folder after verifying results.")



# =============================================================================
# DISTANCE TO ROADS
# =============================================================================
# ============================================================
# Extract Distance from Roads for RSF GPS Dataset
# Roads raster is a road-type classification (0 = no road, 1-13 = road)
# We compute distance from each point to the nearest road cell
# ============================================================

# --- Load Libraries ---

# --- Load Data ---
rsf_data_all <- read.csv(file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv"))

roads <- rast(file.path(coyote_gis, "Atlanta_Coyotes", "Atlanta_TIGER_Roads.tif"))

# Confirm band info
cat("Number of bands:", nlyr(roads), "\n")
cat("Band names:", names(roads), "\n")
cat("CRS:", crs(roads, describe = TRUE)$name, "\n")

# --- Create Binary Road Presence Raster ---
# 1 = road present (any road type > 0), NA = no road
roads_binary <- ifel(roads[[1]] > 0, 1, NA)

# --- Compute Distance to Nearest Road Cell (in meters) ---
cat("Computing distance raster (this may take a moment)...\n")
dist_raster <- distance(roads_binary)

# --- Convert GPS Points to SpatVector ---
# No reprojection needed — x/y are already EPSG:32616
pts <- vect(rsf_data_all,
            geom = c("x", "y"),
            crs = "EPSG:32616")

# --- Extract Distance from Roads ---
dist_extracted <- terra::extract(dist_raster, pts, method = "bilinear")
rsf_data_all$dist_road <- dist_extracted[, 2]

# --- Preview & Summary ---
head(rsf_data_all)
cat("\nSummary of distance from roads (m):\n")
print(rsf_data_all %>%
        summarise(mean_dist = round(mean(dist_road, na.rm = TRUE), 2),
                  min_dist  = round(min(dist_road,  na.rm = TRUE), 2),
                  max_dist  = round(max(dist_road,  na.rm = TRUE), 2),
                  n_NA      = sum(is.na(dist_road))))

# --- Save (all original columns + dist_roads) ---
write.csv(rsf_data_all,
          file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv"),
          row.names = FALSE)

cat("\nDone! File saved to Atlanta_RSF_data folder.\n")



# =============================================================================
# ZENITH SKY BRIGHTNESS
# =============================================================================
# ============================================================
# Extract Zenith Brightness for RSF GPS Dataset
# World Atlas 2015
# ============================================================

# --- Load Libraries ---

# --- Load Data ---
rsf_data_all <- read.csv(file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv"))

zenith <- rast(file.path(coyote_gis, "Atlanta_Coyotes", "Atlanta_ZenithBrightness.tif"))

# Confirm band info
cat("Number of bands:", nlyr(zenith), "\n")
cat("Band names:", names(zenith), "\n")
cat("CRS:", crs(zenith, describe = TRUE)$name, "\n")

# --- Convert GPS Points to SpatVector ---
# x/y already in EPSG:32616
pts <- vect(rsf_data_all,
            geom = c("x", "y"),
            crs = "EPSG:32616")

# --- Reproject Points to Match Raster CRS if Needed ---
pts_proj <- project(pts, crs(zenith))

# --- Extract Zenith Brightness ---
zenith_extracted <- terra::extract(zenith[[1]], pts_proj, method = "bilinear")
rsf_data_all$zenith_brightness <- zenith_extracted[, 2]

# --- Preview & Summary ---
head(rsf_data_all)
cat("\nSummary of extracted zenith brightness:\n")
print(rsf_data_all %>%
        summarise(mean_zenith = round(mean(zenith_brightness, na.rm = TRUE), 4),
                  min_zenith  = round(min(zenith_brightness,  na.rm = TRUE), 4),
                  max_zenith  = round(max(zenith_brightness,  na.rm = TRUE), 4),
                  n_NA        = sum(is.na(zenith_brightness))))

# --- Save (all original columns + zenith_brightness) ---
write.csv(rsf_data_all,
          file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv"),
          row.names = FALSE)

cat("\nDone! File saved to Atlanta_RSF_data folder.\n")


# =============================================================================
# NDVI
# =============================================================================
# Annual mean NDVI, matched to the year of each point (bands 2022-2025)
night_path <- file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv")

rsf_data_all <- read.csv(night_path)
ndvi_r       <- rast(file.path(coyote_gis, "Atlanta_Coyotes", "Atlanta_NDVI_Annual_Mean_2022_2025.tif"))
ndvi_years   <- as.integer(sub("NDVI_", "", names(ndvi_r)))

pts       <- vect(rsf_data_all, geom = c("x", "y"), crs = "EPSG:32616")
ndvi_vals <- terra::extract(ndvi_r, pts, method = "bilinear", ID = FALSE)
ndvi_band <- sapply(rsf_data_all$year, closest_band_index, available_years = ndvi_years)
rsf_data_all$ndvi <- as.matrix(ndvi_vals)[cbind(seq_len(nrow(ndvi_vals)), ndvi_band)]

write.csv(rsf_data_all, night_path, row.names = FALSE)


# =============================================================================
# LOG TRANSFORM AND SCALE
# =============================================================================
# Must run last: adds the _log_scl and _scl columns for every covariate.
# Values are the constants added to each distance before taking the log.
night_path <- file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv")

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
