# =============================================================================
# Denver_RSF_Dataset.R
#
#   Build the resource selection function dataset: pair used GPS fixes with
#   available points sampled within each individual's home range.
#
# Study area    : Denver
# Pipeline stage: 4. RSF dataset  (see README.md for run order)
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(amt)
library(terra)
library(sf)
library(dplyr)
library(lubridate)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# ============================================================
# RSF Dataset Creation using amt
# - 10 random (available) points per used point
# - Random points constrained to individual AKDE 95% home ranges
# - Random points falling on JRC water pixels (value = 1) are excluded
# - Coordinates stored as both latitude/longitude (WGS84) AND x/y (UTM Zone 13N)
# - Used and random points retain: id, datetime, age_class, time_period
# ============================================================


# ============================================================
# 1. LOAD DATA
# ============================================================

# Quality-controlled GPS fixes - the same file the home ranges were
# estimated from (see Denver_Home_Ranges.R).
data_path <- file.path(data_root, "Denver_Coyote_Data", "Denver_GPS_Data_Cleaned.csv")

gps_data <- read.csv(data_path)

# Parse datetime
gps_data <- gps_data %>%
  mutate(datetime = ymd_hms(datetime))

# JRC water binary raster (band 1: 0 = land, 1 = water; EPSG:32613 UTM Zone 13N)
jrc_water <- rast(file.path(coyote_gis, "Denver_Coyotes", "Denver_JRC_Water_Binary_2012_2013.tif"))
jrc_water <- jrc_water[[1]]  # band 1 only

# Home range directory
hr_dir <- file.path(data_root, "Denver_Coyote_Data", "Denver_Homeranges")

# Target CRS: UTM Zone 13N (matches JRC raster)
utm_crs <- 32613

# ============================================================
# 2. CONVERT GPS DATA TO UTM (adds x, y columns; retains lat/lon)
# ============================================================

gps_sf <- gps_data %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326) %>%
  st_transform(crs = utm_crs)

utm_coords       <- st_coordinates(gps_sf)
gps_data$x       <- utm_coords[, 1]   # UTM easting
gps_data$y       <- utm_coords[, 2]   # UTM northing
# latitude and longitude columns already present in gps_data from the CSV

# ============================================================
# 3. HELPER: GENERATE RANDOM POINTS EXCLUDING WATER
#
# - Generates candidate points inside the HR polygon in UTM space
# - Discards any landing on JRC water pixels (value = 1)
# - Repeats in batches until exactly n_pts valid land points are collected
# - Returns a data frame with columns: x, y, longitude, latitude
# ============================================================

random_points_no_water <- function(used_row, hr_polygon, jrc_raster,
                                   n_pts = 10, max_attempts = 50) {
  
  # Ensure HR is in UTM for sampling
  hr_proj <- st_transform(hr_polygon, crs = utm_crs)
  
  collected   <- list()
  total_valid <- 0
  attempt     <- 0
  
  while (total_valid < n_pts && attempt < max_attempts) {
    attempt    <- attempt + 1
    batch_size <- (n_pts - total_valid) * 5  # oversample to offset water rejections
    
    cand_sf <- st_sample(hr_proj, size = batch_size, type = "random") %>%
      st_as_sf()
    
    if (nrow(cand_sf) == 0) next
    
    # Extract JRC value at each candidate point
    cand_sv  <- vect(cand_sf)
    jrc_vals <- terra::extract(jrc_raster, cand_sv)[, 2]
    
    # Keep land points only (0 = land; NA = outside raster extent, treated as land)
    keep <- which(is.na(jrc_vals) | jrc_vals == 0)
    if (length(keep) == 0) next
    
    needed               <- n_pts - total_valid
    keep                 <- keep[seq_len(min(length(keep), needed))]
    collected[[attempt]] <- cand_sf[keep, ]
    total_valid          <- total_valid + length(keep)
  }
  
  if (total_valid < n_pts) {
    warning("Could only generate ", total_valid, " non-water random points ",
            "(needed ", n_pts, ") for used point row ", used_row,
            " after ", max_attempts, " attempts.")
  }
  
  # Combine valid points; store UTM coords, then back-project to WGS84 for lat/lon
  valid_sf     <- bind_rows(collected)
  utm_xy       <- st_coordinates(valid_sf)
  
  wgs84_sf     <- st_transform(valid_sf, crs = 4326)
  wgs84_xy     <- st_coordinates(wgs84_sf)
  
  data.frame(
    x         = utm_xy[, 1],    # UTM easting
    y         = utm_xy[, 2],    # UTM northing
    longitude = wgs84_xy[, 1],  # WGS84 longitude
    latitude  = wgs84_xy[, 2]   # WGS84 latitude
  )
}

# ============================================================
# 4. PER-ANIMAL RSF FUNCTION
# ============================================================

create_rsf_for_animal <- function(animal_id, gps_df, hr_directory, jrc_raster) {
  
  message("Processing animal: ", animal_id)
  
  animal_data <- gps_df %>%
    filter(id == animal_id) %>%
    select(id, datetime, age_class, time_period,
           latitude, longitude, x, y)
  
  if (nrow(animal_data) < 5) {
    warning("Too few points for animal ", animal_id, " — skipping.")
    return(NULL)
  }
  
  # --- Load home range polygon ---
  hr_filename <- paste0("akde_95_", animal_id)
  hr_path     <- NULL
  
  for (ext in c(".shp", ".gpkg", ".geojson")) {
    candidate <- file.path(hr_directory, paste0(hr_filename, ext))
    if (file.exists(candidate)) {
      hr_path <- candidate
      break
    }
  }
  
  if (is.null(hr_path)) {
    warning("No home range file found for animal ", animal_id, " — skipping.")
    return(NULL)
  }
  
  hr_polygon <- st_read(hr_path, quiet = TRUE)
  
  # -------------------------------------------------------
  # Build used-point rows (used = TRUE)
  # -------------------------------------------------------
  used_pts <- animal_data %>%
    mutate(use = 1L) %>%
    select(id, datetime, age_class, time_period,
           latitude, longitude, x, y, use)
  
  # -------------------------------------------------------
  # Generate 10 non-water random points per used point,
  # inheriting that used point's metadata
  # -------------------------------------------------------
  avail_list <- vector("list", nrow(animal_data))
  
  for (i in seq_len(nrow(animal_data))) {
    
    rand_coords <- random_points_no_water(
      used_row   = i,
      hr_polygon = hr_polygon,
      jrc_raster = jrc_raster,
      n_pts      = 10
    )
    
    if (nrow(rand_coords) == 0) next
    
    avail_list[[i]] <- data.frame(
      id          = animal_data$id[i],
      datetime    = animal_data$datetime[i],
      age_class   = animal_data$age_class[i],
      time_period = animal_data$time_period[i],
      latitude    = rand_coords$latitude,
      longitude   = rand_coords$longitude,
      x           = rand_coords$x,
      y           = rand_coords$y,
      use         = 0L
    )
  }
  
  avail_pts <- bind_rows(avail_list)
  
  animal_rsf <- bind_rows(used_pts, avail_pts) %>%
    arrange(id, datetime)
  
  return(animal_rsf)
}

# ============================================================
# 5. RUN FOR ALL ANIMALS
# ============================================================

animal_ids <- unique(gps_data$id)

rsf_list <- list()
for (aid in animal_ids) {
  animal_rsf <- tryCatch(
    create_rsf_for_animal(aid, gps_data, hr_dir, jrc_water),
    error = function(e) {
      message("ERROR for animal ", aid, ": ", e$message)
      NULL
    }
  )
  # animals that errored contribute nothing, as before
  if (!is.null(animal_rsf)) rsf_list[[length(rsf_list) + 1]] <- animal_rsf
}

rsf_combined <- bind_rows(rsf_list)

# ============================================================
# 6. SAVE OUTPUT
# ============================================================

output_path <- file.path(data_root, "Denver_Coyote_Data", "Denver_RSF_Dataset.csv")

write.csv(rsf_combined, output_path, row.names = FALSE)

message("\nDone! RSF dataset saved to: ", output_path)
message("Total rows:        ", nrow(rsf_combined))
message("Used points:       ", sum(rsf_combined$use == 1))
message("Available points:  ", sum(rsf_combined$use == 0))
message("\nColumn order: id, datetime, age_class, time_period, latitude, longitude, x (UTM easting), y (UTM northing), use (1 = used, 0 = available)")
