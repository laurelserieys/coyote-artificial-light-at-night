# =============================================================================
# Denver_Covariate_Extraction.R
#
#   Extract all spatial covariates for this study area at used and available
#   points: VIIRS night-light radiance, NALCMS land cover distances, NDVI,
#   distance to roads, elevation and slope, and zenith sky brightness.
#
# Study area    : Denver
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
library(sf)
library(lubridate)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
source("Coyote_Functions.R")


# =============================================================================
# ELEVATION AND SLOPE
# =============================================================================
##### EXTRACTING SLOPE AND ELEVATION (SLOPE UP TOP, ELEVATION DOWN BELOW)   ###########


# Load required libraries

########SLOPE ##############

# ── 1. Load data ──────────────────────────────────────────────────────────────
rsf_data_all <- read.csv(file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv"))

slope_raster <- rast(file.path(coyote_gis, "Denver_Coyotes", "Denver_Slope_10m.tif"))

# ── 2. Convert RSF data to spatial points ─────────────────────────────────────
# Assumes your data has columns named "x" and "y"
# Update column names below if yours differ
rsf_points <- vect(rsf_data_all,
                   geom = c("x", "y"),
                   crs = "EPSG:32613")

# ── 3. Reproject points to match raster CRS ───────────────────────────────────
cat("Raster CRS:", crs(slope_raster, describe = TRUE)$code, "\n")
cat("Points CRS:", crs(rsf_points,  describe = TRUE)$code, "\n")

rsf_points_proj <- project(rsf_points, crs(slope_raster))

# ── 4. Extract slope values ───────────────────────────────────────────────────
slope_values <- extract(slope_raster, rsf_points_proj)

# ── 5. Bind extracted values back to original dataframe ──────────────────────
rsf_data_all$slope <- slope_values[, 2]   # column 1 = ID, column 2 = raster value

# Quick check
cat("Summary of extracted slope values:\n")
print(summary(rsf_data_all$slope))
cat("NAs introduced:", sum(is.na(rsf_data_all$slope)), "\n")

# ── 6. Save updated dataset ───────────────────────────────────────────────────
write.csv(rsf_data_all,
          file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv"),
          row.names = FALSE)

cat("Done! Slope column added and file saved.\n")


###### ELEVATION  ########

# Load required libraries

# ── 1. Load data ──────────────────────────────────────────────────────────────
rsf_data_all <- read.csv(file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv"))

elevation_raster <- rast(file.path(coyote_gis, "Denver_Coyotes", "Denver_Elevation_10m.tif"))

# ── 2. Convert RSF data to spatial points ─────────────────────────────────────
# Assumes your data has columns named "x" and "y"
# Update column names below if yours differ
rsf_points <- vect(rsf_data_all,
                   geom = c("x", "y"),
                   crs = "EPSG:32613")

# ── 3. Reproject points to match raster CRS ───────────────────────────────────
cat("Raster CRS:", crs(elevation_raster, describe = TRUE)$code, "\n")
cat("Points CRS:", crs(rsf_points,       describe = TRUE)$code, "\n")

rsf_points_proj <- project(rsf_points, crs(elevation_raster))

# ── 4. Extract elevation values ───────────────────────────────────────────────
elevation_values <- extract(elevation_raster, rsf_points_proj)

# ── 5. Bind extracted values back to original dataframe ──────────────────────
rsf_data_all$elevation <- elevation_values[, 2]   # column 1 = ID, column 2 = raster value

# Quick check
cat("Summary of extracted elevation values:\n")
print(summary(rsf_data_all$elevation))
cat("NAs introduced:", sum(is.na(rsf_data_all$elevation)), "\n")

# ── 6. Save updated dataset ───────────────────────────────────────────────────
write.csv(rsf_data_all,
          file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv"),
          row.names = FALSE)

cat("Done! Elevation column added and file saved.\n")



# =============================================================================
# NALCMS LAND COVER DISTANCES
# =============================================================================
# ── Load data ──────────────────────────────────────────────────────────────────
rsf <- read.csv(file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv"))

nalcms <- rast(file.path(coyote_gis, "Denver_Coyotes", "Denver_NALCMS_2010_2015.tif"))

# ── Build projected points ─────────────────────────────────────────────────────
# Denver study area → UTM Zone 13N (EPSG:32613)
# Adjust EPSG if your x/y columns use a different projected CRS
pts_proj <- vect(rsf, geom = c("x", "y"), crs = "EPSG:32613")

# ── Reproject raster to match points (if needed) ───────────────────────────────
if (!same.crs(nalcms, pts_proj)) {
  nalcms_proj <- project(nalcms, crs(pts_proj), method = "near")
} else {
  nalcms_proj <- nalcms
}

# ── Distance function (all in memory, no temp files) ──────────────────────────
# Creates a binary raster (target classes = 1, all else = NA),
# computes per-cell distance to nearest target cell (meters), then extracts at points.
# dist_from_class() now lives in Coyote_Functions.R

# ── Extract distances ──────────────────────────────────────────────────────────
# The raster has one band per NALCMS year. Each point uses the nearest year, except
# for forest, shrub, grassland and wetland, which use the 2010 band for all points,
# as in the dataset the Denver models were fitted to.
nalcms_years <- c(2010, 2015)
nalcms_band  <- sapply(as.integer(substr(rsf$datetime, 1, 4)),
                       closest_band_index, available_years = nalcms_years)

nalcms_classes <- list(
  dist_natural     = c(1:12, 14),
  dist_forest      = c(1, 2, 3, 4, 5, 6),
  dist_shrub       = c(7, 8, 11),
  dist_grassland   = c(9, 10, 12),
  dist_wetland     = 14,
  dist_agriculture = 15,
  dist_developed   = 17,
  dist_water       = 18
)

use_2010 <- c("dist_forest", "dist_shrub", "dist_grassland", "dist_wetland")

for (v in names(nalcms_classes)) {
  band_v   <- if (v %in% use_2010) rep(1L, nrow(rsf)) else nalcms_band
  rsf[[v]] <- NA_real_
  for (b in unique(band_v)) {
    idx <- which(band_v == b)
    rsf[[v]][idx] <- dist_from_class(nalcms_proj[[b]], nalcms_classes[[v]], pts_proj[idx], v)
  }
}

write.csv(rsf,
          file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv"),
          row.names = FALSE)



# =============================================================================
# NDVI
# =============================================================================
# ============================================================
# NDVI Extraction by Year-Matched Raster Band
# Bands: 1 = 2012, 2 = 2013, 3 = 2014
# ============================================================


# --- Load data ---
rsf_data <- read.csv(file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv"))

ndvi_raster <- rast(file.path(coyote_gis, "Denver_Coyotes", "Denver_NDVI_2012_2013_2014.tif"))

# --- Parse year from datetime column ---
# Adjust format string if your datetime looks different (e.g. "2012-05-01 13:00:00")
rsf_data <- rsf_data %>%
  mutate(year = as.integer(format(as.POSIXct(datetime, format = "%Y-%m-%d %H:%M:%S"), "%Y")))

# --- Map year to band number ---
year_to_band <- c("2012" = 1, "2013" = 2, "2014" = 3)

rsf_data <- rsf_data %>%
  mutate(band = year_to_band[as.character(year)])

# Flag any rows with years outside 2012-2014
out_of_range <- rsf_data %>% filter(is.na(band))
if (nrow(out_of_range) > 0) {
  warning(paste(nrow(out_of_range), "rows have years outside 2012-2014 and will get NA for NDVI."))
}

# --- Extract NDVI per row using the matched band ---
# Convert coordinates to SpatVector for extraction
coords <- vect(rsf_data, geom = c("x", "y"), crs = crs(ndvi_raster))
# NOTE: Replace "x" and "y" above with your actual coordinate column names

# Extract all 3 bands at once
ndvi_extracted <- extract(ndvi_raster, coords)
# ndvi_extracted columns: ID, band1_name, band2_name, band3_name

# Rename extracted band columns for clarity
names(ndvi_extracted) <- c("ID", "ndvi_2012", "ndvi_2013", "ndvi_2014")

# Bind extracted values back to rsf_data
rsf_data <- bind_cols(rsf_data, ndvi_extracted %>% select(-ID))

# --- Pick the NDVI value from the year-matched band ---
rsf_data <- rsf_data %>%
  mutate(ndvi = case_when(
    year == 2012 ~ ndvi_2012,
    year == 2013 ~ ndvi_2013,
    year == 2014 ~ ndvi_2014,
    TRUE ~ NA_real_
  )) %>%
  select(-ndvi_2012, -ndvi_2013, -ndvi_2014, -band)  # clean up intermediate columns

# --- Preview and save ---
head(rsf_data)

write.csv(rsf_data, 
          file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv"),
          row.names = FALSE)

message("Done! NDVI values extracted and saved.")



# =============================================================================
# DISTANCE TO ROADS
# =============================================================================
# =============================================================================
# Extract Distance to Roads for RSF Dataset
# Uses Denver TIGER Roads Raster to calculate dist_road for each GPS point
# =============================================================================


# --- 1. Load Data -------------------------------------------------------------

rsf_data <- read.csv(file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv"))

roads_raster <- rast(file.path(coyote_gis, "Denver_Coyotes", "Denver_TIGER_Roads_Raster.tif"))

cat("Roads raster CRS:", crs(roads_raster, describe = TRUE)$code, "\n")
cat("Roads raster resolution:", res(roads_raster), "\n")
cat("Unique raster values (sample):", head(unique(values(roads_raster)), 10), "\n")

# --- 2. Create Binary Road Raster (road = 1, no road = NA) -------------------
# Assumes road pixels have value > 0; adjust threshold if needed

road_binary <- roads_raster
road_binary[road_binary == 0] <- NA  # mask non-road cells

# --- 3. Compute Distance to Nearest Road -------------------------------------

cat("Computing distance to nearest road (this may take a moment)...\n")
dist_road_raster <- distance(road_binary)  # distance in map units (meters if CRS is projected)

# --- 4. Convert GPS Points to SpatVector & Reproject to Match Raster ---------

pts <- vect(rsf_data, geom = c("x", "y"), crs = crs(roads_raster))

# If your GPS points are in WGS84 (lat/lon), uncomment and use this instead:
# pts <- vect(rsf_data, geom = c("x", "y"), crs = "EPSG:4326")
# pts <- project(pts, crs(roads_raster))

# --- 5. Extract dist_road Values at Each Point --------------------------------

rsf_data$dist_road <- extract(dist_road_raster, pts)[, 2]

cat("Summary of dist_road (meters):\n")
print(summary(rsf_data$dist_road))
cat("Points with NA dist_road:", sum(is.na(rsf_data$dist_road)), "\n")

# --- 6. Save Updated Dataset --------------------------------------------------

output_path <- file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv")
write.csv(rsf_data, output_path, row.names = FALSE)

cat("\nDone! Updated dataset saved to:\n", output_path, "\n")



# =============================================================================
# VIIRS NIGHT-LIGHT RADIANCE
# =============================================================================
# ============================================================
# Extract VIIRS Night Lights (avg_radiance) for RSF dataset
# - Band 1 = avg_rad_2013, Band 2 = avg_rad_2014, Band 3 = avg_rad_2015
# - Year of datetime determines which band is used per point
# - Years before 2013 (e.g. 2003, 2012) use the 2013 band (earliest
#   available); years after 2015 use the 2015 band (latest available)
# - avg_radiance is then scaled (mean 0, SD 1) -> avg_radiance_scl
# ============================================================

# ============================================================
# 1. LOAD DATA
# ============================================================
data_dir <- file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset")

rsf_data <- read.csv(file.path(data_dir, "Denver_RSF_Data_Night.csv")) %>%
  mutate(datetime = ymd_hms(datetime))

# Stop if any datetimes failed to parse (they would silently get no year)
if (any(is.na(rsf_data$datetime)))
  stop(sum(is.na(rsf_data$datetime)), " datetime values could not be parsed.")

# VIIRS raster: band 1 = 2013, band 2 = 2014, band 3 = 2015; CRS = EPSG:32613
viirs <- rast(file.path(coyote_gis, "Denver_Coyotes", "Denver_VIIRS_Annual_2013_2015.tif"))

if (nlyr(viirs) != 3)
  stop("Expected 3 bands in the VIIRS raster, found ", nlyr(viirs), ".")

# Name bands explicitly for clarity
names(viirs) <- c("avg_rad_2013", "avg_rad_2014", "avg_rad_2015")

# ============================================================
# 2. EXTRACT AVG_RADIANCE MATCHED BY YEAR
#
# Points are built in EPSG:32613 (UTM Zone 13N) and reprojected
# to the raster CRS if the raster turns out to be different.
# Each point gets the band for its year:
#   year <= 2013 -> 2013 band (includes 2003 and 2012)
#   year == 2014 -> 2014 band
#   year >= 2015 -> 2015 band
# ============================================================
rsf_sf <- rsf_data %>%
  st_as_sf(coords = c("x", "y"), crs = 32613)

if (!same.crs(viirs, "EPSG:32613")) {
  message("Raster CRS differs from EPSG:32613; reprojecting points to match.")
  rsf_sf <- st_transform(rsf_sf, crs(viirs))
}

rsf_data$year <- year(rsf_data$datetime)

# Which band each point uses
rsf_data$viirs_band_year <- case_when(
  rsf_data$year <= 2013 ~ 2013,
  rsf_data$year == 2014 ~ 2014,
  rsf_data$year >= 2015 ~ 2015
)

# Report any years that are borrowing a band from a different year
borrowed <- rsf_data %>%
  filter(year != viirs_band_year) %>%
  distinct(year, viirs_band_year)
if (nrow(borrowed) > 0) {
  message("These years have no exact VIIRS band and use the nearest one:")
  print(borrowed)
}

# Extract values from all three bands for all points (rows stay in order)
extracted <- terra::extract(viirs, vect(rsf_sf))

# Select the correct band value per point
rsf_data$avg_radiance <- case_when(
  rsf_data$viirs_band_year == 2013 ~ extracted$avg_rad_2013,
  rsf_data$viirs_band_year == 2014 ~ extracted$avg_rad_2014,
  rsf_data$viirs_band_year == 2015 ~ extracted$avg_rad_2015,
  TRUE                             ~ NA_real_
)

# Points per year and band, as a check
print(count(rsf_data, year, viirs_band_year))

# ============================================================
# 3. SCALE AVG_RADIANCE
#
# Centred and scaled across ALL points (used + available).
# The mean and SD are saved so you can back-transform for
# effect plots or scale new data the same way.
# ============================================================
rad_mean <- mean(rsf_data$avg_radiance, na.rm = TRUE)
rad_sd   <- sd(rsf_data$avg_radiance,   na.rm = TRUE)

rsf_data$avg_radiance_scl <- (rsf_data$avg_radiance - rad_mean) / rad_sd

# Drop the temporary columns
rsf_data <- rsf_data %>% select(-year, -viirs_band_year)

# ============================================================
# 4. SAVE OUTPUT
# ============================================================
# Saved back to the night dataset that the Denver models read
output_path <- file.path(data_dir, "Denver_RSF_Data_Night.csv")
write.csv(rsf_data, output_path, row.names = FALSE)



# =============================================================================
# ZENITH SKY BRIGHTNESS
# =============================================================================
# ============================================================
# Extract WorldAtlas 2015 Raster Values for RSF Dataset
# EPSG: 32613 (UTM Zone 13N)
# ============================================================


# ── 1. Load Data ─────────────────────────────────────────────

rsf_data <- read.csv(file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv"))

worldatlas <- rast(file.path(coyote_gis, "Denver_Coyotes", "Denver_WorldAtlas_2015.tif"))

cat("Raster CRS:    ", as.character(crs(worldatlas)), "\n")
cat("Raster Extent: ", as.character(ext(worldatlas)), "\n")
cat("Raster Res:    ", res(worldatlas), "\n")
cat("GPS rows:      ", nrow(rsf_data), "\n")
cat("GPS columns:   ", names(rsf_data), "\n\n")

# ── 2. Build Spatial Points from UTM Coordinates ─────────────
# Adjust "x" and "y" below if your column names differ

x_col <- "x"   # <-- change if needed
y_col <- "y"   # <-- change if needed

pts <- vect(
  rsf_data,
  geom  = c(x_col, y_col),
  crs   = "EPSG:32613"
)

# ── 3. Reproject Points to Match Raster CRS (if needed) ──────

raster_crs <- crs(worldatlas)
pts_crs    <- crs(pts)

if (!identical(raster_crs, pts_crs)) {
  cat("CRS mismatch detected — reprojecting points to match raster...\n")
  pts_proj <- project(pts, worldatlas)
} else {
  cat("CRS match confirmed — no reprojection needed.\n")
  pts_proj <- pts
}

# ── 4. Extract Raster Values ──────────────────────────────────

extracted <- extract(worldatlas, pts_proj, bind = FALSE)

# Rename extracted columns for clarity
# terra returns a data frame with ID + one column per raster layer
n_layers <- nlyr(worldatlas)

if (n_layers == 1) {
  names(extracted)[2] <- "zenith_brightness"
} else {
  names(extracted)[2:(n_layers + 1)] <- paste0("worldatlas_layer", 1:n_layers)
}

# ── 5. Bind Back to Original Dataset ─────────────────────────

rsf_final <- bind_cols(rsf_data, extracted[, -1, drop = FALSE])  # drop the ID column

# Quick summary
cat("\nExtraction complete.\n")
cat("Rows with NA (points outside raster extent): ",
    sum(is.na(rsf_final$worldatlas_value)), "\n\n")

print(head(rsf_final))

# ── 6. Save Output ────────────────────────────────────────────

out_path <- file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv")

write.csv(rsf_final, out_path, row.names = FALSE)

cat("\nSaved to:", out_path, "\n")


# =============================================================================
# LOG TRANSFORM AND SCALE
# =============================================================================
# Must run last: adds the _log_scl and _scl columns for every covariate.
# Values are the constants added to each distance before taking the log.
night_path <- file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_dataset", "Denver_RSF_Data_Night.csv")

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
