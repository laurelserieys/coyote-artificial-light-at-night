# =============================================================================
# Ohio_RSF_Dataset.R
#
#   Build the resource selection function dataset: pair used GPS fixes with
#   available points sampled within each individual's home range.
#
# Study area    : Ohio
# Pipeline stage: 4. RSF dataset  (see README.md for run order)
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(sf)
library(dplyr)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# RSF Dataset Creation Script — Ohio Coyotes
# --------------------------------------------
# For each used GPS location, generates 10 random available points
# within the animal's 95% AKDE home range polygon.
#
# Output columns: id, datetime (from datetime_local), longitude, latitude,
#                 age_class, use
#   - use = 1 for used locations
#   - use = 0 for random available locations
#   - datetime and age_class copied from used point to its paired random
#     points so temporal filtering (e.g. nocturnal-only) works on all rows.
#
# NOTE: The Ohio dataset has no day_night column. To filter nocturnal
# locations in your RSF, derive it from the datetime column after running
# this script, e.g.:
#   rsf$hour <- as.integer(format(as.POSIXct(rsf$datetime), "%H"))
#   rsf_night <- rsf %>% filter(hour >= 20 | hour < 6)


# Disable S2 spherical geometry to avoid self-intersection errors in AKDE polygons
sf_use_s2(FALSE)

# ── Settings ───────────────────────────────────────────────────────────────
# Quality-controlled GPS fixes, subsampled to one fix per 2 hours for the
# used points. Home ranges use the full cleaned track - see Ohio_Home_Ranges.R.
used_pts_path <- file.path(data_root, "Ohio_Coyote_Data", "Ohio_GPS_Data_Cleaned_Subsample2hr.csv")
hr_folder     <- file.path(data_root, "Ohio_Coyote_Data", "Ohio_Homeranges")
output_csv    <- file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "Ohio_RSF_Dataset.csv")
n_random      <- 10
set.seed(42)

# Animals to exclude
exclude_ids <- c("CALA014", "CALA026", "CALA003", "CALA024",
                 "CALA010", "CALA005", "CALA004")

# ── Load and filter used points ─────────────────────────────────────────────
raw <- read.csv(used_pts_path)

excluded_found <- unique(raw$id[raw$id %in% exclude_ids])
if (length(excluded_found) > 0) {
  cat(sprintf("Excluded animals found and removed: %s\n", paste(excluded_found, collapse = ", ")))
} else {
  cat("None of the excluded animal IDs were found in the dataset.\n")
}

use <- raw %>%
  filter(!id %in% exclude_ids) %>%
  select(id, datetime_local, longitude, latitude, age_class) %>%
  rename(datetime = datetime_local) %>%
  mutate(use = 1)

cat(sprintf("Loaded %d used locations for %d animals.\n", nrow(use), n_distinct(use$id)))

# ── Function: sample n random points within a polygon ──────────────────────
sample_points_in_polygon <- function(polygon, n, max_attempts = 100000) {
  bbox <- st_bbox(polygon)
  pts  <- list()
  attempts <- 0
  
  while (length(pts) < n && attempts < max_attempts) {
    batch <- n * 20
    xs <- runif(batch, bbox["xmin"], bbox["xmax"])
    ys <- runif(batch, bbox["ymin"], bbox["ymax"])
    candidates <- st_as_sf(data.frame(x = xs, y = ys),
                           coords = c("x", "y"), crs = st_crs(polygon))
    inside <- st_within(candidates, polygon, sparse = FALSE)[, 1]
    new_pts <- candidates[inside, ]
    needed  <- n - length(pts)
    if (nrow(new_pts) > 0) {
      pts <- c(pts, lapply(seq_len(min(nrow(new_pts), needed)), function(i) {
        st_coordinates(new_pts[i, ])
      }))
    }
    attempts <- attempts + batch
  }
  
  if (length(pts) < n) {
    warning(sprintf("Only generated %d/%d random points after %d attempts.",
                    length(pts), n, attempts))
  }
  
  coords <- do.call(rbind, pts)
  
  # Back-transform from UTM (EPSG:32617) to WGS84 for lon/lat
  pts_utm <- st_as_sf(data.frame(x = coords[, 1], y = coords[, 2]),
                      coords = c("x", "y"), crs = st_crs(polygon))
  pts_wgs <- st_transform(pts_utm, 4326)
  wgs_coords <- st_coordinates(pts_wgs)
  
  data.frame(
    longitude = round(wgs_coords[, 1], 7),
    latitude  = round(wgs_coords[, 2], 7)
  )
}

# ── Generate random available points ───────────────────────────────────────
random_rows <- list()
skipped     <- character(0)
ids         <- unique(use$id)

for (idx in seq_along(ids)) {
  id <- ids[idx]
  cat(sprintf("\n[%d/%d] Processing %s ...\n", idx, length(ids), id))
  
  shp_path <- file.path(hr_folder, paste0("akde_95_", id, ".shp"))
  
  if (!file.exists(shp_path)) {
    cat(sprintf("  No home range shapefile — skipping.\n"))
    skipped <- c(skipped, id)
    next
  }
  
  tryCatch({
    hr <- st_read(shp_path, quiet = TRUE)
    
    # Force CRS to EPSG:32617 (WGS 84 / UTM Zone 17N) on all shapefiles
    hr <- st_set_crs(hr, 32617)
    
    # Fix any invalid geometries (e.g. self-intersecting polygons from AKDE output)
    polygon <- st_union(hr)
    polygon <- st_make_valid(polygon)
    
    group     <- use[use$id == id, ]
    age_class <- group$age_class[1]
    n_used    <- nrow(group)
    
    cat(sprintf("  Found %d used locations — generating %d random points each ...\n",
                n_used, n_random))
    
    for (i in seq_len(n_used)) {
      if (i %% 50 == 0 || i == n_used)
        cat(sprintf("    Location %d / %d\n", i, n_used))
      pts <- sample_points_in_polygon(polygon, n_random)
      pts$id        <- id
      pts$datetime  <- group$datetime[i]
      pts$age_class <- age_class
      pts$use       <- 0
      random_rows[[length(random_rows) + 1]] <- pts
    }
    
    cat(sprintf("  Done: %d used pts → %d random pts generated.\n",
                n_used, n_used * n_random))
    
  }, error = function(e) {
    cat(sprintf("  ERROR — skipping. Message: %s\n", conditionMessage(e)))
    skipped <<- c(skipped, id)
  })
}

# ── Combine and save ────────────────────────────────────────────────────────
random_df <- bind_rows(random_rows) %>%
  select(id, datetime, longitude, latitude, age_class, use)

rsf <- bind_rows(use, random_df) %>%
  arrange(id, datetime)

dir.create(dirname(output_csv), showWarnings = FALSE, recursive = TRUE)
write.csv(rsf, output_csv, row.names = FALSE)

cat(sprintf("\nDone.\n"))
cat(sprintf("  Used points:   %d\n", sum(rsf$use == 1)))
cat(sprintf("  Random points: %d\n", sum(rsf$use == 0)))
cat(sprintf("  Total rows:    %d\n", nrow(rsf)))
if (length(skipped) > 0) cat(sprintf("  Skipped: %s\n", paste(skipped, collapse = ", ")))
cat(sprintf("  Output saved to: %s\n", output_csv))
