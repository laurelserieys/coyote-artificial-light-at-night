# =============================================================================
# Chicago_Covariate_Extraction.R
#
#   Extract all spatial covariates for this study area at used and available
#   points: VIIRS night-light radiance, NALCMS land cover distances, NDVI,
#   distance to roads, elevation and slope, and zenith sky brightness.
#
# Study area    : Chicago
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
library(sf)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
source("Coyote_Functions.R")


# =============================================================================
# NALCMS LAND COVER DISTANCES
# =============================================================================
# ============================================================
# Chicago NALCMS Covariate Extraction
# Bands: 2005, 2010, 2015, 2020 — matched to nearest year
# ============================================================


# ---- Paths -------------------------------------------------
csv_path    <- file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv")
nalcms_path <- file.path(coyote_gis, "Chicago_Coyotes", "Chicago_NALCMS_2005_2010_2015_2020.tif")

# ---- Column names ------------------------------------------
datetime_col <- "datetime"  # <-- datetime column in your CSV
x_col        <- "x"         # <-- longitude column (change if needed)
y_col        <- "y"         # <-- latitude column (change if needed)

# ---- Load data ---------------------------------------------
dat <- read.csv(csv_path)
dat$year <- as.integer(format(as.POSIXct(dat[[datetime_col]]), "%Y"))

# ---- Load NALCMS raster ------------------------------------
nalcms <- rast(nalcms_path)

cat("NALCMS band names:\n"); print(names(nalcms))
cat("Number of bands:", nlyr(nalcms), "\n")
cat("NALCMS CRS:", as.character(crs(nalcms, describe = TRUE)[, "code"]), "\n")

# Parse years from band names; fall back to 2005/2010/2015/2020 if needed
nalcms_years <- as.integer(regmatches(names(nalcms),
                                      regexpr("[0-9]{4}", names(nalcms))))
if (length(nalcms_years) != nlyr(nalcms) || any(is.na(nalcms_years))) {
  cat("Could not parse years from band names — assuming 2005, 2010, 2015, 2020.\n")
  nalcms_years <- c(2005, 2010, 2015, 2020)
}
cat("Year-to-band mapping:", paste(nalcms_years, seq_len(nlyr(nalcms)), sep = "->band"), "\n")

# ---- Match each row to nearest NALCMS year -----------------
nearest_year <- function(yr, available) {
  available[which.min(abs(available - yr))]
}
dat$nalcms_year_used <- sapply(dat$year, nearest_year, available = nalcms_years)
cat("\nNALCMS year assignment counts:\n")
print(table(dat$nalcms_year_used))

# ---- Create points (EPSG:26716 → EPSG:32616) ---------------
pts <- vect(dat, geom = c(x_col, y_col), crs = "EPSG:26716")
pts <- project(pts, crs(nalcms))  # reprojects to EPSG:32616

# ---- Helper: distance from NALCMS class(es) ----------------
# dist_from_class() now lives in Coyote_Functions.R

# ---- Compute distance layers per NALCMS year ---------------
cat("\nComputing distance layers for each NALCMS year (this may take several minutes)...\n")

dist_layers <- list()
for (yr in nalcms_years) {
  cat("  Processing year", yr, "...\n")
  band <- nalcms[[which(nalcms_years == yr)]]
  dist_layers[[as.character(yr)]] <- list(
    natural     = dist_from_class(band, c(1:12, 14)),
    forest      = dist_from_class(band, c(1, 2, 3, 4, 5, 6)),
    shrub       = dist_from_class(band, c(7, 8, 11)),
    grassland   = dist_from_class(band, c(9, 10, 12)),
    wetland     = dist_from_class(band, 14),
    agriculture = dist_from_class(band, 15),
    developed   = dist_from_class(band, 17),
    water       = dist_from_class(band, 18)
  )
}

# ---- Extract values (matched to nearest NALCMS year) -------
cat("Extracting values at points...\n")

covars <- c("dist_natural", "dist_forest", "dist_shrub", "dist_grassland",
            "dist_wetland", "dist_agriculture", "dist_developed", "dist_water")
for (cv in covars) dat[[cv]] <- NA_real_

for (yr in nalcms_years) {
  idx <- which(dat$nalcms_year_used == yr)
  if (length(idx) == 0) next
  pts_yr  <- pts[idx, ]
  dl      <- dist_layers[[as.character(yr)]]
  dat$dist_forest[idx]      <- extract(dl$forest,      pts_yr)[, 2]
  dat$dist_shrub[idx]       <- extract(dl$shrub,        pts_yr)[, 2]
  dat$dist_grassland[idx]   <- extract(dl$grassland,    pts_yr)[, 2]
  dat$dist_wetland[idx]     <- extract(dl$wetland,      pts_yr)[, 2]
  dat$dist_agriculture[idx] <- extract(dl$agriculture,  pts_yr)[, 2]
  dat$dist_developed[idx]   <- extract(dl$developed,    pts_yr)[, 2]
  dat$dist_water[idx]       <- extract(dl$water,        pts_yr)[, 2]
  dat$dist_natural[idx]     <- extract(dl$natural,      pts_yr)[, 2]
}

# ---- Save output -------------------------------------------
write.csv(dat, file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv"), row.names = FALSE)


# ---- Quick summary -----------------------------------------
cat("\nCovariate summary:\n")
print(summary(dat[, covars]))



# =============================================================================
# NDVI
# =============================================================================
#!/usr/bin/env Rscript

# ============================================================================
# FILE PATHS
# ============================================================================

data_path   <- file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv")
raster_path <- file.path(coyote_gis, "Chicago_Coyotes", "Chicago_NDVI_2000_2024_Annual.tif")
output_path <- file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv")

# ============================================================================
# LOAD LIBRARIES
# ============================================================================


# ============================================================================
# FUNCTION DEFINITION
# ============================================================================

extract_ndvi_by_year <- function(rsf_data,
                                 raster_path,
                                 coords_cols   = c("x", "y"),
                                 timestamp_col = "datetime",
                                 crs           = NULL) {
  
  # --- Input validation ------------------------------------------------------
  if (!file.exists(raster_path))
    stop("Raster file not found: ", raster_path)
  
  if (!all(coords_cols %in% names(rsf_data)))
    stop("Coordinate columns not found: ", paste(coords_cols, collapse = ", "))
  
  if (!timestamp_col %in% names(rsf_data))
    stop("Timestamp column not found: ", timestamp_col)
  
  # --- Load raster ------------------------------------------------------------
  message("Loading NDVI raster...")
  rast <- rast(raster_path)
  
  band_names <- names(rast)
  message("Found ", nlyr(rast), " bands: ", paste(band_names, collapse = ", "))
  
  # Extract years from band names
  band_years <- as.integer(gsub(".*_(\\d{4}).*", "\\1", band_names))
  if (any(is.na(band_years)))
    band_years <- as.integer(gsub(".*?(\\d{4}).*", "\\1", band_names))
  if (any(is.na(band_years))) {
    message("Could not extract years from band names. Assuming sequential from 2000...")
    band_years <- 2000:(2000 + nlyr(rast) - 1)
  }
  message("Band years: ", min(band_years), " to ", max(band_years))
  
  # --- Parse timestamps using the timestamp_col argument ---------------------
  message("Processing timestamps...")
  
  rsf_data$parsed_timestamp <- force_tz(
    ymd_hms(rsf_data[[timestamp_col]]),   # use [[timestamp_col]], not $datetime
    tzone = "America/Chicago",
    roll  = TRUE   # handles DST gap (2am spring-forward times)
  )
  
  # Check for parsing failures
  n_fail <- sum(is.na(rsf_data$parsed_timestamp))
  if (n_fail > 0)
    warning(n_fail, " timestamps could not be parsed. Check format.")
  
  rsf_data$year <- year(rsf_data$parsed_timestamp)
  
  # --- Match each row to the closest band year --------------------------------
  rsf_data$band_index <- sapply(rsf_data$year, function(y) {
    if (is.na(y)) return(NA_integer_)
    which.min(abs(band_years - y))
  })
  
  message("\nYear-to-band matching summary:")
  print(table(paste0("Data: ", rsf_data$year,
                     " -> Band: ", band_names[rsf_data$band_index])))
  
  # --- Build spatial points --------------------------------------------------
  message("\nExtracting NDVI values...")
  coords <- rsf_data[, coords_cols, drop = FALSE]   # coords_cols is now in scope
  
  if (!is.null(crs)) {
    pts <- vect(coords, geom = coords_cols, crs = crs)
    if (crs(pts) != crs(rast)) {
      message("Reprojecting coordinates to match raster CRS...")
      pts <- project(pts, crs(rast))
    }
  } else {
    pts <- vect(coords, geom = coords_cols, crs = crs(rast))
  }
  
  # --- Extract NDVI per band -------------------------------------------------
  rsf_data$ndvi      <- NA_real_
  rsf_data$ndvi_year <- NA_integer_
  
  unique_bands <- unique(rsf_data$band_index[!is.na(rsf_data$band_index)])
  
  for (band_idx in unique_bands) {
    rows <- which(rsf_data$band_index == band_idx)
    if (length(rows) > 0) {
      vals <- terra::extract(rast[[band_idx]], pts[rows], method = "simple")
      rsf_data$ndvi[rows]      <- vals[, 2]
      rsf_data$ndvi_year[rows] <- band_years[band_idx]
      message("Band ", band_idx, " (", band_names[band_idx], ", ",
              band_years[band_idx], "): ", length(rows), " points extracted")
    }
  }
  
  # Report missing
  n_missing <- sum(is.na(rsf_data$ndvi))
  if (n_missing > 0)
    warning(n_missing, " observations have missing NDVI values (outside extent or NoData).")
  
  # Clean up temporary columns
  rsf_data$parsed_timestamp <- NULL
  rsf_data$band_index       <- NULL
  
  message("\nExtraction complete!")
  print(summary(rsf_data$ndvi))
  
  return(rsf_data)
}

# ============================================================================
# MAIN EXECUTION
# ============================================================================

message("Loading RSF data...")
rsf_data <- read.csv(data_path, stringsAsFactors = FALSE)

# Remove unwanted individuals
remove_ids <- c("437_s", "1154", "1386", "1092", "157_p", "297",
                "1288", "289_s", "312", "1455_s", "350_p", "444_a")
rsf_data <- rsf_data[!rsf_data$id %in% remove_ids, ]
message("Rows after individual removal: ", nrow(rsf_data))

# Extract NDVI
rsf_data_with_ndvi <- extract_ndvi_by_year(
  rsf_data     = rsf_data,
  raster_path  = raster_path,
  coords_cols  = c("x", "y"),
  timestamp_col = "datetime"    # matches your actual column name
)

# Save
write.csv(rsf_data_with_ndvi, output_path, row.names = FALSE)
message("Results saved to: ", output_path)

# QC
message("\nFirst few rows:")
print(head(rsf_data_with_ndvi[, c("datetime", "year", "ndvi_year", "ndvi")]))

year_diff <- rsf_data_with_ndvi$year - rsf_data_with_ndvi$ndvi_year
if (any(!is.na(year_diff) & year_diff != 0)) {
  message("Note: some observations used nearest available band (expected for edge years).")
  print(table(year_diff, useNA = "ifany"))
} else {
  message("All observations matched to their exact year band.")
}



# =============================================================================
# DISTANCE TO ROADS
# =============================================================================
# Load required libraries

# Define the centering function
center_fn <- function(x){(x - mean(x)) / (2 * sd(x))}

# Load the RSF data
rsf_data_all <- read.csv(file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv"))

# Load the TIGER roads raster
roads_raster <- rast(file.path(coyote_gis, "Chicago_Coyotes", "Chicago_TIGER_roads_raster.tif"))

# Check the raster properties
print(roads_raster)
print(crs(roads_raster))

# Create a distance raster (distance to nearest road pixel)
# This calculates distance from each cell to the nearest cell with value = 1 (roads)
distance_raster <- distance(roads_raster, target = 1)

# Visualize the distance raster (optional)
plot(distance_raster, main = "Distance to Roads (meters)")

# Assuming rsf_data_all has columns named 'x' and 'y' in EPSG:26716
# Convert your data points to a spatial object
rsf_points <- vect(rsf_data_all, geom = c("x", "y"), crs = "EPSG:26716")

# Extract distance values at each point location
rsf_data_all$dist_road <- extract(distance_raster, rsf_points)[, 2]

# Create log-transformed distance to road
# Adding 1 to avoid log(0) if any points are exactly on a road
rsf_data_all$dist_road_log <- log(rsf_data_all$dist_road + 1)

# Scale both covariates using the center function
rsf_data_all$dist_road_scl <- center_fn(rsf_data_all$dist_road)
rsf_data_all$dist_road_log_scl <- center_fn(rsf_data_all$dist_road_log)

# View summary of all road distance variables
cat("\n=== Distance to Road ===\n")
summary(rsf_data_all$dist_road)

cat("\n=== Log Distance to Road ===\n")
summary(rsf_data_all$dist_road_log)

cat("\n=== Scaled Distance to Road ===\n")
summary(rsf_data_all$dist_road_scl)

cat("\n=== Scaled Log Distance to Road ===\n")
summary(rsf_data_all$dist_road_log_scl)

# Check for any NA values
cat("\n=== NA Check ===\n")
cat("NAs in dist_road:", sum(is.na(rsf_data_all$dist_road)), "\n")
cat("NAs in dist_road_log:", sum(is.na(rsf_data_all$dist_road_log)), "\n")

# View the first few rows of all road-related variables
head(rsf_data_all[, c("x", "y", "dist_road", "dist_road_log", 
                      "dist_road_scl", "dist_road_log_scl")])

# Optional: Save the updated dataset
write.csv(rsf_data_all, 
          file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv"),
          row.names = FALSE)



# =============================================================================
# ZENITH SKY BRIGHTNESS
# =============================================================================
# Load required packages
library(terra)      # For raster operations
library(readr)      # For reading CSV
library(dplyr)      # For data manipulation
library(sf)         # For spatial operations


# 1. Load the zenith brightness raster
# The raster is in EPSG:26716 (NAD27 / UTM zone 16N) with 30m resolution
# Zenith brightness values range from 0.05 to 19.23
zenith_raster <- rast(file.path(coyote_gis, "Chicago_Coyotes", "Chicago_zenith_brightness_export.tif"))

# Check raster properties
print("Raster properties:")
print(zenith_raster)
print(paste("CRS:", crs(zenith_raster)))
print(paste("Resolution:", res(zenith_raster)))

# 2. Load RSF data
rsf_data <- read_csv(file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv"))

# Check the data structure
print(paste("Number of rows:", nrow(rsf_data)))
print("First few column names:")
print(head(names(rsf_data), 20))
print("\nFirst few rows:")
print(head(rsf_data))

# 3. Create spatial points from RSF data
# IMPORTANT: Replace 'x' and 'y' with your actual coordinate column names
# Common names: 'x', 'y', 'lon', 'lat', 'easting', 'northing', 'X', 'Y', 'utm_x', 'utm_y'
rsf_sf <- st_as_sf(rsf_data, 
                   coords = c("x", "y"),  # <<<< ADJUST THESE COLUMN NAMES
                   crs = 26716,  # EPSG:26716 (NAD27 / UTM zone 16N)
                   remove = FALSE)  # Keep original coordinate columns

# If your coordinates are in lat/lon (WGS84), use crs = 4326 instead

# 4. Extract zenith brightness values at point locations
# Using bilinear interpolation for more accurate values
zenith_values <- extract(zenith_raster, vect(rsf_sf), method = "bilinear")

# 5. Add extracted values to original dataframe
rsf_data$zenith_brightness <- zenith_values[, 2]  # Second column has the values

# Check extraction results
print("\n========== EXTRACTION RESULTS ==========")
print(paste("Total points:", nrow(rsf_data)))
print(paste("Points with valid zenith brightness:", sum(!is.na(rsf_data$zenith_brightness))))
print(paste("Points with NA values:", sum(is.na(rsf_data$zenith_brightness))))

# Summary statistics
print("\nZenith brightness summary:")
summary(rsf_data$zenith_brightness)

# 6. Check if any points fall outside the raster extent
if(sum(is.na(rsf_data$zenith_brightness)) > 0) {
  print("\nWARNING: Some points have NA values.")
  print("This likely means they fall outside the raster extent.")
  print("Checking point extent vs raster extent...")
  
  point_extent <- st_bbox(rsf_sf)
  print("Point extent:")
  print(point_extent)
  print("Raster extent:")
  print(ext(zenith_raster))
}

# 7. Save the updated dataset
output_file <- file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv")
write_csv(rsf_data, output_file)

print(paste("\nExtraction complete! Data saved to:", output_file))

# 8. Create visualization
par(mfrow = c(1, 2))

# Histogram
hist(rsf_data$zenith_brightness, 
     main = "Distribution of Zenith Brightness",
     xlab = "Zenith Brightness (mag/arcsec²)",
     col = "lightblue",
     breaks = 30)

# Boxplot
boxplot(rsf_data$zenith_brightness,
        main = "Zenith Brightness",
        ylab = "Brightness (mag/arcsec²)",
        col = "lightgreen")

# Reset plot window
par(mfrow = c(1, 1))



# =============================================================================
# VIIRS NIGHT-LIGHT RADIANCE
# =============================================================================
# ============================================================
# Chicago: re-extract ALAN (VIIRS annual average radiance)
# and re-scale the ALAN covariates
#
# Raster: Chicago_VIIRS_Annual_AvgRad.tif
#   bands VIIRS_2013 ... VIIRS_2025, EPSG:26716, ~463.83 m
#   Source: VIIRS VNL V2.1 (2013–2021) and V2.2 (2022–2025),
#           annual 'average' band
# Points: x / y columns in EPSG:26716 (NAD27 / UTM 16N)
#
# Each point gets the band for its 'year'; years outside
# 2013–2025 get the nearest available year (2000–2012 -> 2013).
#
# Recomputes (same methods as the original columns):
#   avg_radiance          raw radiance for the matching year
#   avg_radiance_scl      z-score across the full dataset
# ============================================================

# ----- 1. LOAD DATA ---------------------------------------------
rsf_data_all <- read.csv(file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv"))

# Drop the row-number column written by a previous write.csv (if present)
rsf_data_all <- rsf_data_all %>% select(-any_of("X"))

viirs <- rast(file.path(coyote_gis, "Chicago_Coyotes", "Chicago_VIIRS_Annual_AvgRad.tif"))
print(names(viirs))                          # VIIRS_2013 ... VIIRS_2025
print(crs(viirs, describe = TRUE)$code)      # should be 26716

# ----- 2. MATCH EACH POINT TO THE NEAREST YEAR'S BAND -----------
viirs_years <- as.integer(sub("VIIRS_", "", names(viirs)))

rsf_data_all$viirs_year <- pmin(pmax(rsf_data_all$year, min(viirs_years)),
                                max(viirs_years))

# ----- 3. EXTRACT -------------------------------------------------
pts <- vect(rsf_data_all, geom = c("x", "y"), crs = "EPSG:26716")
ext <- terra::extract(viirs, pts, ID = FALSE)

col_idx <- match(paste0("VIIRS_", rsf_data_all$viirs_year), names(ext))
rsf_data_all$avg_radiance <- ext[cbind(seq_len(nrow(ext)), col_idx)]

# ----- 4. CHECKS --------------------------------------------------
cat("Rows:                          ", nrow(rsf_data_all), "\n")
cat("Points assigned a nearest year:", sum(rsf_data_all$year != rsf_data_all$viirs_year), "\n")
print(table(GPS_year = rsf_data_all$year, VIIRS_year = rsf_data_all$viirs_year)[, 1:2])
cat("NA radiance (outside raster):  ", sum(is.na(rsf_data_all$avg_radiance)), "\n")
print(summary(rsf_data_all$avg_radiance))

# ----- 5. TRANSFORM AND SCALE ------------------------------------
# z-scores across the full dataset (all individuals and age classes),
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
          file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv"),
          row.names = FALSE)


# =============================================================================
# LOG TRANSFORM AND SCALE
# =============================================================================
# Must run last: adds the _log_scl and _scl columns for every covariate.
# Values are the constants added to each distance before taking the log.
night_path <- file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv")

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
  scale_vars = c("avg_radiance", "ndvi", "zenith_brightness")
)

write.csv(rsf_model, night_path, row.names = FALSE)
