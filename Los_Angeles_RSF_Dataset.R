# =============================================================================
# Los_Angeles_RSF_Dataset.R
#
#   Build the resource selection function dataset: pair used GPS fixes with
#   available points sampled within each individual's home range.
#
# Study area    : LosAngeles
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
library(readr)
library(lubridate)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# =============================================================================
# RSF Dataset Builder — Coyote GPS Collar Data
# -----------------------------------------------------------------------------
# For each used GPS location, generates 10 random "available" points sampled
# uniformly within the animal's AKDE 95% home range polygon.
# Random points inherit the timestamp of their paired used location.
#
# Output columns (added to your existing columns):
#   used        : 1 = used location, 0 = available (random) point
#   rsf_pair_id : links each used location to its 10 random points
#
# Required packages: sf, dplyr, readr, lubridate
# =============================================================================


# ── 0. User-defined paths ─────────────────────────────────────────────────────

#gps_path   <- file.path(data_root, "Los_Angeles_Coyote_Data", "Los_Angeles_Coyote_Data_QC.csv")
gps_path<- file.path(data_root, "Los_Angeles_Coyote_Data", "Interim_data", "All_LA_Coyote_Data_QC_Subsample_2hr_Age_Class_Final.csv")
hr_folder  <- file.path(data_root, "Los_Angeles_Coyote_Data", "LA_Home_ranges")
output_dir <- file.path(data_root, "Los_Angeles_Coyote_Data", "LA_RSF_data")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

n_random   <- 10   # random points per used location
set.seed(2026)
# ── 1. Load GPS data ──────────────────────────────────────────────────────────

message("Loading GPS data...")

gps <- read_csv(gps_path, show_col_types = FALSE) %>%
  mutate(
    datetime_gmt = ymd_hms(datetime_gmt, quiet = TRUE),
    # Locations collected at midnight parse as date-only (time = 00:00:00).
    # Replace those with 00:01:00 so the time component is always present.
    datetime_gmt = if_else(
      format(datetime_gmt, "%H:%M:%S") == "00:00:00",
      datetime_gmt + seconds(60),
      datetime_gmt
    )
  )

# Confirm required columns exist
stopifnot("id" %in% names(gps), "datetime_gmt" %in% names(gps))

# Detect coordinate column names (handles common naming conventions)
lon_col <- names(gps)[tolower(names(gps)) %in% c("longitude", "lon", "long", "x")][ 1 ]
lat_col <- names(gps)[tolower(names(gps)) %in% c("latitude",  "lat",        "y")][ 1 ]

if (is.na(lon_col) | is.na(lat_col)) {
  stop(
    "Could not detect longitude/latitude columns. ",
    "Please rename them to 'longitude'/'latitude' (or 'lon'/'lat') and re-run."
  )
}

message(sprintf("  Coordinate columns detected: '%s' (lon), '%s' (lat)", lon_col, lat_col))

# Convert to sf (WGS 84)
gps_sf <- st_as_sf(gps, coords = c(lon_col, lat_col), crs = 4326, remove = FALSE)

animal_ids <- unique(gps_sf$id)
message(sprintf("  %d animals found: %s", length(animal_ids), paste(animal_ids, collapse = ", ")))

# ── 2. Helper: sample n random points inside a polygon ───────────────────────

sample_in_polygon <- function(polygon, n, max_tries = 50) {
  # st_sample can return fewer than n points if the geometry is complex.
  # We loop until we have enough, up to max_tries attempts.
  collected <- vector("list", max_tries)
  total     <- 0
  
  for (i in seq_len(max_tries)) {
    pts <- st_sample(polygon, size = ceiling(n * 1.5), type = "random")
    pts <- pts[st_within(pts, polygon, sparse = FALSE)[ , 1]]
    collected[[i]] <- pts
    total <- total + length(pts)
    if (total >= n) break
  }
  
  all_pts <- do.call(c, collected[!sapply(collected, is.null)])
  all_pts[seq_len(min(n, length(all_pts)))]
}

# ── 3. Build RSF dataset for each animal ─────────────────────────────────────

rsf_list <- vector("list", length(animal_ids))

for (i in seq_along(animal_ids)) {
  
  aid <- animal_ids[i]
  message(sprintf("\nProcessing animal: %s  (%d / %d)", aid, i, length(animal_ids)))
  
  # ── 3a. Load home range shapefile ----------------------------------------
  hr_name <- paste0("akde_95_", aid)
  hr_path <- file.path(hr_folder, hr_name)
  
  # Accept either a folder (layer inside) or a direct .shp path
  if (dir.exists(hr_path)) {
    hr <- st_read(hr_path, quiet = TRUE)
  } else if (file.exists(paste0(hr_path, ".shp"))) {
    hr <- st_read(paste0(hr_path, ".shp"), quiet = TRUE)
  } else {
    warning(sprintf("  Home range not found for %s — skipping.", aid))
    next
  }
  
  # Dissolve to a single polygon (in case of multi-feature files)
  hr <- st_union(hr)
  
  # ── 3b. Force CRS to EPSG:32611, then reproject to match GPS CRS ---------
  # st_set_crs assigns the CRS without reprojecting (overrides missing/wrong CRS)
  hr <- st_set_crs(hr, 32611)
  hr <- st_transform(hr, crs = st_crs(gps_sf))
  
  # ── 3c. Extract this animal's used locations ------------------------------
  used <- gps_sf %>%
    filter(id == aid) %>%
    mutate(
      use         = 1L,
      rsf_pair_id = row_number()   # unique ID per used fix
    )
  
  message(sprintf("  %d used locations", nrow(used)))
  
  # ── 3d. Generate random available points for each used location -----------
  avail_list <- vector("list", nrow(used))
  
  for (j in seq_len(nrow(used))) {
    
    rand_pts <- sample_in_polygon(hr, n = n_random)
    
    if (length(rand_pts) < n_random) {
      warning(sprintf(
        "  Only %d / %d random points generated for animal %s, fix %d.",
        length(rand_pts), n_random, aid, j
      ))
    }
    
    if (length(rand_pts) == 0) next
    
    # Build a data frame mirroring the used-location row, minus geometry
    used_row <- st_drop_geometry(used[j, ])
    
    avail_df <- used_row[rep(1, length(rand_pts)), ] %>%
      mutate(
        use         = 0L,
        rsf_pair_id = used_row$rsf_pair_id   # same pair ID as used fix
        # datetime_gmt is already carried over from used_row
      )
    
    # Overwrite coordinates with the random points
    avail_sf <- st_sf(avail_df, geometry = rand_pts, crs = st_crs(gps_sf))
    
    # Extract lon/lat back into columns so the output is flat
    coords         <- st_coordinates(avail_sf)
    avail_sf[[lon_col]] <- coords[, 1]
    avail_sf[[lat_col]] <- coords[, 2]
    
    avail_list[[j]] <- avail_sf
  }
  
  # ── 3e. Also update lon/lat columns on used points -----------------------
  used_coords          <- st_coordinates(used)
  used[[lon_col]]      <- used_coords[, 1]
  used[[lat_col]]      <- used_coords[, 2]
  
  # ── 3f. Combine used + available for this animal -------------------------
  avail_all  <- bind_rows(avail_list)
  animal_rsf <- bind_rows(used, avail_all) %>%
    arrange(rsf_pair_id, desc(use))   # used fix first, then its randoms
  
  rsf_list[[i]] <- animal_rsf
  message(sprintf("  %d total rows (used + available)", nrow(animal_rsf)))
}

# ── 4. Combine all animals ────────────────────────────────────────────────────

message("\nCombining all animals...")
rsf_full <- bind_rows(rsf_list)

# Make rsf_pair_id globally unique (prefix with animal id)
rsf_full <- rsf_full %>%
  mutate(rsf_pair_id = paste0(id, "_", rsf_pair_id))

message(sprintf("  Final RSF dataset: %d rows, %d columns", nrow(rsf_full), ncol(rsf_full)))
message(sprintf("  Used locations : %d", sum(rsf_full$use == 1)))
message(sprintf("  Random points  : %d", sum(rsf_full$use == 0)))

# ── 5. Save outputs ───────────────────────────────────────────────────────────

# Drop sf geometry for the flat CSV (lon/lat are already in columns)
rsf_flat <- st_drop_geometry(rsf_full)

csv_out <- file.path(output_dir, "Los_Angeles_RSF_Dataset.csv")
write_csv(rsf_flat, csv_out)
message(sprintf("\nCSV saved: %s", csv_out))

message("\nDone!")

LA_RSF_dataset <- LA_RSF_dataset %>%
  filter(!id %in% c("C146", "C166", "C174", "C175", "C179", "C182"))
