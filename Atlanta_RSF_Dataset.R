# =============================================================================
# Atlanta_RSF_Dataset.R
#
#   Build the resource selection function dataset: pair used GPS fixes with
#   available points sampled within each individual's home range.
#
# Study area    : Atlanta
# Pipeline stage: 4. RSF dataset  (see README.md for run order)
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
library(terra)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# ============================================================
# RSF Dataset Creation for Atlanta Coyotes
# Uses: amt for random point generation within AKDE polygons
# Output columns: id, age_class, datetime, latitude, longitude, x, y, use
# ============================================================

# --- Load Libraries ---

# ============================================================
# 1. DEFINE PATHS
# ============================================================

gps_path   <- file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_Coyote_GPS_Data_Cleaned.csv")
akde_dir   <- file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_Homeranges")
output_dir <- file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data")

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

n_random <- 10    # Random points per used location
utm_crs  <- 32616 # UTM Zone 16N (EPSG) — covers Atlanta; adjust if needed

# ============================================================
# 2. LOAD AND PREPARE GPS DATA
# ============================================================

cat("Loading GPS data...\n")
gps_raw <- read.csv(gps_path, stringsAsFactors = FALSE)

cat("Columns found:", paste(names(gps_raw), collapse = ", "), "\n")
cat("Rows:", nrow(gps_raw), "\n")

# --- Step 1: Fix midnight timestamps ---
#   - Date-only strings like "2021-05-14"        → "2021-05-14 00:01"
#   - "YYYY-MM-DD 00:00" (midnight with HH:MM)   → "YYYY-MM-DD 00:01"
gps_raw <- gps_raw %>%
  mutate(
    datetime_fixed = case_when(
      grepl("^\\d{4}-\\d{2}-\\d{2}$", datetime) ~
        paste0(datetime, " 00:01"),
      grepl("^\\d{4}-\\d{2}-\\d{2} 00:00$", datetime) ~
        sub("00:00$", "00:01", datetime),
      TRUE ~ datetime
    )
  )

# --- Step 2: Parse in UTC first to avoid DST gap failures ---
# Timestamps are HH:MM format (no seconds), so use parse_date_time()
# with multiple orders to handle HH:MM, HH:MM:SS, and date-only
gps_raw <- gps_raw %>%
  mutate(
    datetime_utc = parse_date_time(
      datetime_fixed,
      orders = c("Ymd HM", "Ymd HMS", "Ymd"),
      tz = "UTC"
    )
  )

# Confirm UTC parsing succeeded for all rows
n_failed_utc <- sum(is.na(gps_raw$datetime_utc))
if (n_failed_utc > 0) {
  warning(paste(n_failed_utc, "rows failed UTC parsing — check raw datetime format."))
  print(gps_raw %>% filter(is.na(datetime_utc)) %>% select(id, datetime, datetime_fixed))
} else {
  cat("UTC parsing successful — 0 failures.\n")
}

# --- Step 3: Convert UTC to Eastern time ---
# DST spring-forward gap timestamps (e.g., 2:00–2:59 AM on DST change dates)
# will return NA from force_tzs(); fix by shifting them forward 1 hour
gps_raw <- gps_raw %>%
  mutate(
    datetime_posix = force_tzs(
      datetime_utc,
      tzones = "America/New_York",
      tzone_out = "America/New_York"
    ),
    # Push any DST gap timestamps (NA after force_tzs) forward by 1 hour
    datetime_posix = case_when(
      is.na(datetime_posix) ~ force_tz(
        datetime_utc + hours(1),
        tzone = "America/New_York"
      ),
      TRUE ~ datetime_posix
    )
  )

# Confirm final parsing succeeded for all rows
n_failed_final <- sum(is.na(gps_raw$datetime_posix))
if (n_failed_final > 0) {
  warning(paste(n_failed_final, "rows still failed after DST fix — inspect below:"))
  print(gps_raw %>% filter(is.na(datetime_posix)) %>% select(id, datetime, datetime_fixed, datetime_utc))
} else {
  cat("Datetime parsing complete — 0 failures.\n\n")
}

# ============================================================
# 3. AUTO-DETECT COORDINATE COLUMNS
# ============================================================

coord_cols <- names(gps_raw)
lon_col <- coord_cols[grep("^[Ll]on(g(itude)?)?$|^[Xx]$", coord_cols)][1]
lat_col <- coord_cols[grep("^[Ll]at(itude)?$|^[Yy]$",     coord_cols)][1]

if (is.na(lon_col) || is.na(lat_col)) {
  stop("Could not auto-detect longitude/latitude columns. Set 'lon_col' and 'lat_col' manually.")
}
cat("Using coordinate columns:", lon_col, "(lon) and", lat_col, "(lat)\n\n")

# ============================================================
# 4. HELPER: Convert WGS84 lat/lon to UTM x/y
# ============================================================

add_utm <- function(df, lon_col, lat_col, utm_epsg) {
  pts_wgs84 <- st_as_sf(df, coords = c(lon_col, lat_col), crs = 4326)
  pts_utm   <- st_transform(pts_wgs84, crs = utm_epsg)
  coords    <- st_coordinates(pts_utm)
  df$x      <- coords[, 1]
  df$y      <- coords[, 2]
  df
}

# ============================================================
# 5. CHECK WHICH ANIMALS HAVE MATCHING AKDE SHAPEFILES
# ============================================================

animal_ids <- unique(gps_raw$id)
cat("Animals found in GPS data:", paste(animal_ids, collapse = ", "), "\n\n")

has_akde  <- file.exists(file.path(akde_dir, paste0("akde_95_", animal_ids, ".shp")))

cat("Animals WITH a matching AKDE shapefile:\n")
print(animal_ids[has_akde])
cat("\nAnimals WITHOUT a matching AKDE shapefile (will be skipped):\n")
print(animal_ids[!has_akde])
cat("\n")

# ============================================================
# 6. LOOP OVER EACH ANIMAL
# ============================================================

rsf_list <- list()

for (aid in animal_ids) {
  
  cat("Processing animal:", aid, "\n")
  
  # --- 6a. Load matching AKDE shapefile ---
  akde_file <- file.path(akde_dir, paste0("akde_95_", aid, ".shp"))
  
  if (!file.exists(akde_file)) {
    warning(paste("  AKDE shapefile not found for id:", aid, "— skipping."))
    next
  }
  
  # Read shapefile directly as sf object
  akde_sf <- st_read(akde_file, quiet = TRUE)
  
  # Ensure AKDE is in WGS84, then dissolve to single polygon
  akde_sf    <- st_transform(akde_sf, crs = 4326)
  akde_union <- st_union(akde_sf)
  
  # --- 6b. Subset GPS data for this animal ---
  animal_df <- gps_raw %>%
    filter(id == aid,
           !is.na(datetime_posix),
           !is.na(.data[[lon_col]]),
           !is.na(.data[[lat_col]]))
  
  cat("  Used locations:", nrow(animal_df), "\n")
  
  if (nrow(animal_df) == 0) {
    warning(paste("  No valid GPS points for animal:", aid, "— skipping."))
    next
  }
  
  # --- 6c. Build amt track (requires x/y in a projected CRS) ---
  animal_utm <- animal_df %>%
    add_utm(lon_col, lat_col, utm_crs) %>%
    rename(latitude = all_of(lat_col),
           longitude = all_of(lon_col))
  
  trk <- make_track(
    animal_utm,
    .x        = x,
    .y        = y,
    .t        = datetime_posix,
    crs       = utm_crs,
    id        = id,
    age_class = age_class,
    latitude  = latitude,
    longitude = longitude
  )
  
  # --- 6d. Build used-point data frame ---
  used_df <- trk %>%
    as.data.frame() %>%
    rename(x = x_, y = y_, datetime = t_) %>%
    mutate(use = 1L) %>%
    select(id, age_class, datetime, latitude, longitude, x, y, use)
  
  # --- 6e. Generate random points within AKDE using st_sample ---
  akde_utm <- st_transform(akde_union, crs = utm_crs)
  
  set.seed(42)
  total_random <- nrow(used_df) * n_random
  
  # Sample random points within the AKDE polygon
  rand_sf <- st_sample(akde_utm, size = total_random, type = "random") %>%
    st_as_sf()
  
  # If we got fewer points than needed (can happen with complex polygons), top up
  while (nrow(rand_sf) < total_random) {
    extra <- st_sample(akde_utm, size = (total_random - nrow(rand_sf)) * 2, type = "random") %>%
      st_as_sf()
    rand_sf <- bind_rows(rand_sf, extra)
  }
  rand_sf <- rand_sf[1:total_random, ]
  
  # Extract UTM coordinates
  rand_coords_utm <- st_coordinates(rand_sf)
  
  # Build random points data frame with paired metadata
  rand_df <- data.frame(
    id        = aid,
    age_class = rep(used_df$age_class, each = n_random),
    datetime  = rep(used_df$datetime,  each = n_random),
    x         = rand_coords_utm[, 1],
    y         = rand_coords_utm[, 2],
    use       = 0L
  )
  
  # Back-convert UTM random points to WGS84 lat/lon
  rand_sf_wgs <- st_transform(rand_sf, crs = 4326)
  rand_coords_wgs <- st_coordinates(rand_sf_wgs)
  
  rand_df$longitude <- rand_coords_wgs[, 1]
  rand_df$latitude  <- rand_coords_wgs[, 2]
  
  rand_df <- rand_df %>%
    select(id, age_class, datetime, latitude, longitude, x, y, use)
  
  cat("  Random points generated:", nrow(rand_df), "\n")
  
  
  # --- 6f. Combine used and random for this animal ---
  animal_rsf <- bind_rows(used_df, rand_df) %>%
    arrange(datetime, desc(use))
  
  rsf_list[[as.character(aid)]] <- animal_rsf
  cat("  Done.\n\n")
}

# ============================================================
# 7. COMBINE ALL ANIMALS AND SAVE
# ============================================================

if (length(rsf_list) == 0) stop("No animals were processed successfully.")

rsf_all <- bind_rows(rsf_list) %>%
  select(id, age_class, datetime, latitude, longitude, x, y, use)

cat("---------------------------------------------\n")
cat("Final RSF dataset:", nrow(rsf_all), "rows x", ncol(rsf_all), "cols\n")
cat("Used points:  ", sum(rsf_all$use == 1), "\n")
cat("Random points:", sum(rsf_all$use == 0), "\n")
cat("---------------------------------------------\n")

# Format datetime as Eastern time string before saving
# (write.csv converts POSIXct to UTC automatically — this prevents that)
rsf_all <- rsf_all %>%
  mutate(datetime = format(datetime, tz = "America/New_York", usetz = TRUE))

# Save combined dataset
out_file <- file.path(output_dir, "Atlanta_Coyote_RSF_Dataset.csv")
write.csv(rsf_all, out_file, row.names = FALSE)
cat("Saved combined RSF dataset to:\n ", out_file, "\n")

# ============================================================
# Export RSF points as shapefile for QGIS verification
# ============================================================


# Output path for shapefile
shp_output_dir <- file.path(coyote_gis, "Atlanta_Coyotes")
if (!dir.exists(shp_output_dir)) dir.create(shp_output_dir, recursive = TRUE)

# Convert rsf_all to sf object using lat/lon (WGS84)
# Note: datetime is now a character string so no timezone issues
rsf_sf <- st_as_sf(
  rsf_all,
  coords = c("longitude", "latitude"),
  crs    = 4326,
  remove = FALSE  # keep lat/lon columns in the attribute table
)

# Add a label column so used vs random points are easy to distinguish in QGIS
rsf_sf <- rsf_sf %>%
  mutate(use_label = ifelse(use == 1, "used", "random"))

# Save as GeoPackage instead of shapefile (more reliable, single file)
gpkg_file <- file.path(shp_output_dir, "Atlanta_coyote_RSF_points.gpkg")

# Remove existing file manually if it exists before writing
if (file.exists(gpkg_file)) file.remove(gpkg_file)

st_write(rsf_sf, gpkg_file, layer = "RSF_points", delete_dsn = TRUE)

cat("GeoPackage saved to:\n ", gpkg_file, "\n")
cat("Total points:", nrow(rsf_sf), "\n")
cat("Used points:  ", sum(rsf_sf$use == 1), "\n")
cat("Random points:", sum(rsf_sf$use == 0), "\n")
