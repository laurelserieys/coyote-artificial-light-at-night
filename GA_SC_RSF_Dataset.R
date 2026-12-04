# =============================================================================
# GA_SC_RSF_Dataset.R
#
#   Build the resource selection function dataset: pair used GPS fixes with
#   available points sampled within each individual's home range.
#
# Study area    : GA-SC
# Pipeline stage: 4. RSF dataset  (see README.md for run order)
#
# Data are archived separately; see README.md for the Dryad DOI and
# Expected_Data_Layout.md for the directory structure these paths assume.
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(sf)
library(dplyr)
library(lubridate)
library(purrr)
library(tidyr)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# generate_rsf_dataset.R

# try to load amt if available; fallback to sf::st_sample
use_amt <- requireNamespace("amt", quietly = TRUE)

# paths
data_path <- file.path(data_root, "GA_SC_rural_Coyote_Data", "GA_SC_GPS_Data.csv")
hr_dir <- file.path(data_root, "GA_SC_rural_Coyote_Data", "GA_SC_homeranges")
output_path <- file.path(data_root, "GA_SC_rural_Coyote_Data", "GA_SC_RSF_Dataset.csv")

# specify projected CRS (EPSG)
proj_epsg <- 32617  # user provided

set.seed(42)

# read GPS CSV
gps <- read.csv(data_path, stringsAsFactors = FALSE)

# Ensure columns id and datetime present
if(!all(c("id", "datetime") %in% names(gps))) {
  stop("CSV must contain at least columns named 'id' and 'datetime'.")
}

# Fix timestamps with 00:00 -> 00:01
gps$datetime <- gsub(" 00:00$", " 00:01", gps$datetime)

# Parse datetime from MM/DD/YYYY HH:MM (local timezone)
gps$datetime_posix <- mdy_hm(gps$datetime, tz = Sys.timezone())
gps$datetime_fmt <- format(gps$datetime_posix, "%Y-%m-%d %H:%M")

# Create sf points for used locations. Prefer x/y (projected) if present, else use lon/lat
has_latlon <- all(c("latitude", "longitude") %in% names(gps))

if(all(c("x","y") %in% names(gps))) {
  used_sf <- st_as_sf(gps, coords = c("x","y"), crs = proj_epsg, remove = FALSE)
} else if(has_latlon) {
  used_sf <- st_as_sf(gps, coords = c("longitude","latitude"), crs = 4326, remove = FALSE)
  # transform to projected CRS to match home ranges
  used_sf <- st_transform(used_sf, proj_epsg)
} else {
  stop("CSV must contain either x & y (projected coordinates) or latitude & longitude.")
}

# Read home-range files (names like akde_95_<id>.*)
hr_files <- list.files(hr_dir, pattern = "akde_95_.*\\.(shp|gpkg|geojson|rds)$", full.names = TRUE, ignore.case = TRUE)
if(length(hr_files) == 0) stop("No home range files found matching pattern akde_95_ in the homerange folder.")

read_hr <- function(f) {
  if(tolower(tools::file_ext(f)) == "rds") {
    hr <- readRDS(f)
  } else {
    hr <- st_read(f, quiet = TRUE)
  }
  fn <- basename(f)
  id_part <- sub("^akde_95_", "", fn)
  id_part <- sub("\\..*$", "", id_part)
  # ensure hr is in project CRS
  if(is.na(st_crs(hr))) stop(paste("Home range file", f, "has no CRS."))
  if(st_crs(hr)$epsg != proj_epsg) hr <- st_transform(hr, proj_epsg)
  list(id = id_part, hr = hr)
}

hr_list <- map(hr_files, read_hr)
hr_by_id <- set_names(map(hr_list, "hr"), map_chr(hr_list, "id"))
# ensure single geometry per HR
hr_by_id <- map(hr_by_id, function(x) st_union(st_geometry(x)))

n_random_per_used <- 10
random_rows <- list()
used_rows <- list()

for(i in seq_len(nrow(used_sf))) {
  row <- used_sf[i, , drop = FALSE]
  animal_id <- as.character(row$id)
  hr_geom <- hr_by_id[[animal_id]]
  if(is.null(hr_geom)) {
    warning(sprintf("No home range found for id '%s' (row %d). Skipping random points for this used location.", animal_id, i))
    next
  }
  # generate random points within hr_geom
  pts_sfc <- NULL
  if(use_amt) {
    try({
      pts_sfc <- amt::random_points(hr_geom, n = n_random_per_used)
      pts_sfc <- st_geometry(pts_sfc)
    }, silent = TRUE)
  }
  if(is.null(pts_sfc)) {
    pts_sfc <- st_sample(hr_geom, size = n_random_per_used, type = "random")
  }
  pts_sf <- st_sf(geometry = pts_sfc)
  st_crs(pts_sf) <- st_crs(hr_geom)
  coords <- st_coordinates(pts_sf)
  pts_sf <- pts_sf %>% mutate(x = coords[,1], y = coords[,2])
  # compute lat/lon (EPSG:4326)
  pts_latlon <- st_transform(pts_sf, 4326)
  latlon_coords <- st_coordinates(pts_latlon)
  pts_sf$longitude <- latlon_coords[,1]
  pts_sf$latitude <- latlon_coords[,2]
  used_age_class <- if("age_class" %in% names(row)) row$age_class else NA
  pts_sf <- pts_sf %>%
    mutate(
      id = animal_id,
      age_class = used_age_class,
      datetime = row$datetime_fmt,
      datetime_posix = row$datetime_posix,
      use = 0
    )
  used_point <- row %>%
    mutate(
      id = as.character(id),
      age_class = if("age_class" %in% names(row)) row$age_class else NA,
      datetime = row$datetime_fmt,
      datetime_posix = row$datetime_posix,
      use = 1
    )
  # ensure used_point x/y are in projected CRS
  used_coords <- st_coordinates(st_transform(used_point, proj_epsg))
  used_point$x <- used_coords[,1]
  used_point$y <- used_coords[,2]
  used_ll <- st_coordinates(st_transform(used_point, 4326))
  used_point$longitude <- used_ll[,1]
  used_point$latitude <- used_ll[,2]
  
  random_rows[[length(random_rows) + 1]] <- pts_sf
  used_rows[[length(used_rows) + 1]] <- used_point
}

random_all <- if(length(random_rows) > 0) bind_rows(random_rows) else NULL
used_all <- if(length(used_rows) > 0) bind_rows(used_rows) else NULL

format_rows <- function(df) {
  if(is.null(df)) return(NULL)
  df <- df %>%
    st_set_geometry(NULL) %>%
    mutate(
      datetime = as.character(datetime),
      id = as.character(id),
      age_class = if("age_class" %in% names(df)) age_class else NA
    ) %>%
    select(age_class, datetime, id, latitude, longitude, x, y, use)
  df
}

used_final <- format_rows(used_all)
random_final <- format_rows(random_all)

final_df <- bind_rows(used_final, random_final) %>% arrange(id, datetime)

write.csv(final_df, output_path, row.names = FALSE)
message("RSF dataset written to: ", output_path)
