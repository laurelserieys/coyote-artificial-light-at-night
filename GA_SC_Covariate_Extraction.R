# =============================================================================
# GA_SC_Covariate_Extraction.R
#
#   Extract all spatial covariates for this study area at used and available
#   points: VIIRS night-light radiance, NALCMS land cover distances, NDVI,
#   distance to roads, elevation and slope, and zenith sky brightness.
#
# Study area    : GA-SC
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
# ── Load libraries ────────────────────────────────────────────────────────────

# ── 1. Read in the RSF data ───────────────────────────────────────────────────
rsf_data <- read.csv(file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv"),
                     header = TRUE, stringsAsFactors = FALSE)

# ── 2. Load the VIIRS raster ──────────────────────────────────────────────────
viirs <- rast(file.path(coyote_gis, "GA_SC_coyotes", "GA_SC_VIIRS_2015_2016_2017.tif"))  # update path as needed

# Confirm band names
print(names(viirs))  # should show VIIRS_2015 and VIIRS_2016

# ── 3. Parse year from datetime column ───────────────────────────────────────
rsf_data <- rsf_data %>%
  mutate(year = as.integer(format(as.POSIXct(datetime, format = "%Y-%m-%d %H:%M"), "%Y")))

# Quick check
table(rsf_data$year)

# ── 4. Convert to SpatVector using UTM x/y (EPSG:32617 matches raster CRS) ───
pts <- vect(rsf_data,
            geom = c("x", "y"),
            crs  = "EPSG:32617")

# ── 5. Extract both bands for all points ──────────────────────────────────────
extracted <- terra::extract(viirs, pts)
# extracted has columns: ID, VIIRS_2015, VIIRS_2016

# ── 6. Assign the correct band value based on year ───────────────────────────
rsf_data <- rsf_data %>%
  mutate(
    VIIRS_2015_val = extracted$VIIRS_2015,
    VIIRS_2016_val = extracted$VIIRS_2016,
    VIIRS_2017_val = extracted$VIIRS_2017,
    avg_radiance   = case_when(
      year == 2015 ~ VIIRS_2015_val,
      year == 2016 ~ VIIRS_2016_val,
      year == 2017 ~ VIIRS_2017_val,
      TRUE         ~ NA_real_
    )
  ) %>%
  select(-VIIRS_2015_val, -VIIRS_2016_val, -VIIRS_2017_val)  # drop intermediate columns

# ── 7. Check results ──────────────────────────────────────────────────────────
head(rsf_data)
summary(rsf_data$avg_radiance)

# How many NAs? (points outside raster extent or years outside 2015-2016)
sum(is.na(rsf_data$avg_radiance))

# ── 8. Save updated CSV ───────────────────────────────────────────────────────
write.csv(rsf_data,
          file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv"),
          row.names = FALSE)

message("VIIRS avg_radiance extracted and saved successfully.")



# =============================================================================
# ELEVATION AND SLOPE
# =============================================================================
# ── Load libraries ────────────────────────────────────────────────────────────

# ── 1. Load data ──────────────────────────────────────────────────────────────
rsf_data <- read.csv(file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv"),
                     header = TRUE, stringsAsFactors = FALSE)

elev_slope <- rast(file.path(coyote_gis, "GA_SC_coyotes", "GA_SC_elevation_slope.tif"))

# ── 2. Confirm band names and structure ───────────────────────────────────────
print(names(elev_slope))   # confirm which band is elevation vs slope
print(nlyr(elev_slope))    # should be 2
print(crs(elev_slope))     # confirm CRS

# ── 3. Pull bands by name (update names below if they differ from print above)
elevation <- elev_slope[["elevation"]]  # update if named differently e.g. "Band_1"
slope     <- elev_slope[["slope"]]      # update if named differently e.g. "Band_2"

# ── 4. Convert points to SpatVector using UTM x/y ────────────────────────────
pts <- vect(rsf_data,
            geom = c("x", "y"),
            crs  = "EPSG:32617")

# ── 5. Extract elevation and slope ────────────────────────────────────────────
elev_extracted  <- terra::extract(elevation, pts)
slope_extracted <- terra::extract(slope, pts)

# ── 6. Add to rsf_data ────────────────────────────────────────────────────────
rsf_data <- rsf_data %>%
  mutate(
    elevation = elev_extracted[, 2],
    slope     = slope_extracted[, 2]
  )

# ── 7. Check results ──────────────────────────────────────────────────────────
head(rsf_data)
summary(rsf_data[, c("elevation", "slope")])

# Check for NAs — would indicate points outside raster extent
cat("NA elevation:", sum(is.na(rsf_data$elevation)), "\n")
cat("NA slope:",     sum(is.na(rsf_data$slope)),     "\n")

# ── 8. Save updated CSV ───────────────────────────────────────────────────────
write.csv(rsf_data,
          file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv"),
          row.names = FALSE)

message("Elevation and slope extracted and saved.")



# =============================================================================
# NALCMS LAND COVER DISTANCES
# =============================================================================
# =============================================================================
# GA/SC Coyote RSF — NALCMS Distance Extraction
# =============================================================================


# =============================================================================
# PATHS
# =============================================================================

rsf_path    <- file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv")
nalcms_path <- file.path(coyote_gis, "GA_SC_coyotes", "GA_SC_NALCMS_2015.tif")
out_path    <- file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv")

# UTM Zone 17N covers Georgia and South Carolina
proj_crs <- "EPSG:32617"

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

# Reproject NALCMS to UTM if needed
if (is.lonlat(nalcms_r)) {
  message("Reprojecting NALCMS to UTM Zone 17N...")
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
# FUNCTION — in-memory distance calculation
# =============================================================================

# dist_from_class() now lives in Coyote_Functions.R

# =============================================================================
# RUN EXTRACTIONS
# =============================================================================

message("\n=================================================================")
message("CALCULATING NALCMS DISTANCES")
message("=================================================================")
start_time <- Sys.time()

rsf$dist_forest      <- dist_from_class(nalcms_proj, c(1, 2, 3, 4, 5, 6), pts_proj, "dist_forest")
rsf$dist_shrub       <- dist_from_class(nalcms_proj, c(7, 8, 11),          pts_proj, "dist_shrub")
rsf$dist_grassland   <- dist_from_class(nalcms_proj, c(9, 10, 12),         pts_proj, "dist_grassland")
rsf$dist_wetland     <- dist_from_class(nalcms_proj, 14,                   pts_proj, "dist_wetland")
rsf$dist_agriculture <- dist_from_class(nalcms_proj, 15,                   pts_proj, "dist_agriculture")
rsf$dist_developed   <- dist_from_class(nalcms_proj, 17,                   pts_proj, "dist_developed")
rsf$dist_water       <- dist_from_class(nalcms_proj, 18,                   pts_proj, "dist_water")
rsf$dist_natural     <- dist_from_class(nalcms_proj, c(1:12, 14),          pts_proj, "dist_natural")

elapsed <- difftime(Sys.time(), start_time, units = "mins")
message("\nTotal processing time: ", round(elapsed, 1), " minutes")

# =============================================================================
# SUMMARY & SAVE
# =============================================================================

nalcms_cols <- c("dist_forest", "dist_shrub", "dist_grassland", "dist_wetland",
                 "dist_agriculture", "dist_developed", "dist_water")

message("\nSummary of extracted distances:")
print(summary(rsf[, nalcms_cols]))

write.csv(rsf, out_path, row.names = FALSE)
message("Saved to: ", out_path)



# =============================================================================
# NDVI
# =============================================================================
# ── Load libraries ────────────────────────────────────────────────────────────

# ── 1. Load data ──────────────────────────────────────────────────────────────
rsf_data <- read.csv(file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv"),
                     header = TRUE, stringsAsFactors = FALSE)

ndvi <- rast(file.path(coyote_gis, "GA_SC_coyotes", "GA_SC_NDVI_2015_2016_2017.tif"))

# ── 2. Confirm band names ─────────────────────────────────────────────────────
print(names(ndvi))   # should show NDVI_2015, NDVI_2016, NDVI_2017
print(crs(ndvi))     # confirm CRS

# ── 3. Parse year from datetime ───────────────────────────────────────────────
rsf_data <- rsf_data %>%
  mutate(year = as.integer(format(as.POSIXct(datetime, format = "%Y-%m-%d %H:%M"), "%Y")))

table(rsf_data$year)  # confirm year distribution

# ── 4. Convert points to SpatVector using UTM x/y ────────────────────────────
pts <- vect(rsf_data,
            geom = c("x", "y"),
            crs  = "EPSG:32617")

# ── 5. Extract all three NDVI bands for all points ───────────────────────────
extracted <- terra::extract(ndvi, pts)
# extracted will have columns: ID, NDVI_2015, NDVI_2016, NDVI_2017

# ── 6. Assign correct band value based on year ───────────────────────────────
rsf_data <- rsf_data %>%
  mutate(
    NDVI_2015 = extracted$NDVI_2015,
    NDVI_2016 = extracted$NDVI_2016,
    NDVI_2017 = extracted$NDVI_2017,
    ndvi = case_when(
      year == 2015 ~ NDVI_2015,
      year == 2016 ~ NDVI_2016,
      year == 2017 ~ NDVI_2017,
      TRUE         ~ NA_real_
    )
  ) %>%
  select(-NDVI_2015, -NDVI_2016, -NDVI_2017)  # drop intermediate columns

# ── 7. Check results ──────────────────────────────────────────────────────────
head(rsf_data)
summary(rsf_data$ndvi)

# Check for NAs
cat("NA ndvi:", sum(is.na(rsf_data$ndvi)), "\n")

# ── 8. Save updated CSV ───────────────────────────────────────────────────────
write.csv(rsf_data,
          file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv"),
          row.names = FALSE)

message("NDVI extracted and saved successfully.")



# =============================================================================
# DISTANCE TO ROADS
# =============================================================================
# ── Load libraries ────────────────────────────────────────────────────────────

# ── 1. Load data ──────────────────────────────────────────────────────────────
rsf_data <- read.csv(file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv"),
                     header = TRUE, stringsAsFactors = FALSE)

roads <- rast(file.path(coyote_gis, "GA_SC_coyotes", "GA_SC_TIGER_2016_Roads.tif"))

# ── 2. Confirm raster structure ───────────────────────────────────────────────
print(names(roads))
print(nlyr(roads))
print(crs(roads))
print(minmax(roads))   # check value range — roads are typically 1, background 0 or NA

# ── 3. Prepare binary roads raster ───────────────────────────────────────────
# Set road pixels to 1, everything else to NA so distance() measures
# distance to nearest road cell
# ** If roads are already coded as 1/NA you can skip this step **
roads_binary <- ifel(roads > 0, 1, NA)

# ── 4. Compute distance raster ────────────────────────────────────────────────
# Distance is measured in meters since CRS is projected (EPSG:32617)
message("Computing distance to roads raster — this may take a minute...")
dist_roads <- distance(roads_binary)
message("Done.")

# ── 5. Convert points to SpatVector using UTM x/y ────────────────────────────
pts <- vect(rsf_data,
            geom = c("x", "y"),
            crs  = "EPSG:32617")

# ── 6. Extract distance to roads at each point ───────────────────────────────
extracted <- terra::extract(dist_roads, pts)

rsf_data <- rsf_data %>%
  mutate(dist_road = extracted[, 2])

# ── 7. Check results ──────────────────────────────────────────────────────────
head(rsf_data)
summary(rsf_data$dist_road)

cat("NA dist_road:", sum(is.na(rsf_data$dist_road)), "\n")

# ── 8. Save updated CSV ───────────────────────────────────────────────────────
write.csv(rsf_data,
          file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv"),
          row.names = FALSE)

message("Distance to roads extracted and saved.")



# =============================================================================
# ZENITH SKY BRIGHTNESS
# =============================================================================
# ── Load libraries ────────────────────────────────────────────────────────────

# ── 1. Load data ──────────────────────────────────────────────────────────────
rsf_data <- read.csv(file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv"),
                     header = TRUE, stringsAsFactors = FALSE)

world_atlas <- rast(file.path(coyote_gis, "GA_SC_coyotes", "GA_SC_World_Atlas_2015.tif"))

# ── 2. Confirm raster structure ───────────────────────────────────────────────
print(names(world_atlas))    # confirm band name
print(nlyr(world_atlas))     # confirm number of bands
print(crs(world_atlas))      # confirm CRS

# ── 3. Convert points to SpatVector using UTM x/y ────────────────────────────
pts <- vect(rsf_data,
            geom = c("x", "y"),
            crs  = "EPSG:32617")

# ── 4. Reproject points if CRS does not match raster ─────────────────────────
# World Atlas layers are sometimes in WGS84 rather than UTM
# This step handles that automatically
if (!same.crs(pts, world_atlas)) {
  message("CRS mismatch detected — reprojecting points to match raster...")
  pts <- project(pts, crs(world_atlas))
}

# ── 5. Extract zenith brightness ──────────────────────────────────────────────
extracted <- terra::extract(world_atlas, pts)

rsf_data <- rsf_data %>%
  mutate(zenith_brightness = extracted[, 2])

# ── 6. Check results ──────────────────────────────────────────────────────────
head(rsf_data)
summary(rsf_data$zenith_brightness)

cat("NA zenith_brightness:", sum(is.na(rsf_data$zenith_brightness)), "\n")

# ── 7. Save updated CSV ───────────────────────────────────────────────────────
write.csv(rsf_data,
          file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv"),
          row.names = FALSE)

message("Zenith brightness extracted and saved.")


# =============================================================================
# LOG TRANSFORM AND SCALE
# =============================================================================
# Must run last: adds the _log_scl and _scl columns for every covariate.
# Values are the constants added to each distance before taking the log.
night_path <- file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv")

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
