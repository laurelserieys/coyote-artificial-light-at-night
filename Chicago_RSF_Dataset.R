# =============================================================================
# Chicago_RSF_Dataset.R
#
#   Build the resource selection function dataset: pair used GPS fixes with
#   available points sampled within each individual's home range.
#
# Study area    : Chicago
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

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# RSF Dataset Creation Script — Chicago Coyotes
# ------------------------------------------------
# For each used GPS location, generates 10 random available points
# within the animal's 95% AKDE home range polygon.
#
# Output columns: id, datetime, x, y, longitude, latitude,
#                 age_class, time_period, use
#   - use = 1 for used locations
#   - use = 0 for random available locations
#   - datetime, time_period, age_class copied from used point to its
#     paired random points so temporal filtering works on all rows.


# Disable S2 spherical geometry to avoid self-intersection errors in AKDE polygons
sf_use_s2(FALSE)

# ── Settings ───────────────────────────────────────────────────────────────
used_pts_path <- file.path(data_root, "Chicago_Coyote_Data", "All_GPS_VHF_Subsample2hours_50nightlocs.csv")
hr_folder     <- file.path(data_root, "Chicago_Coyote_Data", "Chicago_Homeranges")
output_csv    <- file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Data.csv")
n_random      <- 10
set.seed(42)

# Animals to exclude
exclude_ids <- c("1092", "1154", "1158_a", "1288", "1386", "1455_s",
                 "157_p", "297", "312", "350_p", "437_s", "444_a")

# ── Load and filter used points ─────────────────────────────────────────────
used <- read.csv(used_pts_path) %>%
  rename(time_period = day_night) %>%
  select(id, datetime, x, y, longitude, latitude, age_class, time_period) %>%
  filter(!id %in% exclude_ids) %>%
  mutate(use = 1)

excluded_check <- read.csv(used_pts_path) %>% filter(id %in% exclude_ids) %>% pull(id) %>% unique()
if (length(excluded_check) > 0) {
  cat(sprintf("Excluded animals found and removed: %s\n", paste(excluded_check, collapse = ", ")))
} else {
  cat("No excluded animals found in dataset.\n")
}

cat(sprintf("Loaded %d used locations for %d animals.\n", nrow(used), n_distinct(used$id)))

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
  
  # Return both projected (EPSG:26716) and geographic (WGS84) coordinates
  pts_utm <- st_as_sf(data.frame(x = coords[, 1], y = coords[, 2]),
                      coords = c("x", "y"), crs = st_crs(polygon))
  pts_wgs <- st_transform(pts_utm, 4326)
  wgs_coords <- st_coordinates(pts_wgs)
  
  data.frame(
    x         = round(coords[, 1], 2),
    y         = round(coords[, 2], 2),
    longitude = round(wgs_coords[, 1], 7),
    latitude  = round(wgs_coords[, 2], 7)
  )
}

# ── Generate random available points ───────────────────────────────────────
random_rows <- list()
skipped     <- character(0)
animal_ids  <- unique(used$id)

for (idx in seq_along(animal_ids)) {
  animal_id <- animal_ids[idx]
  cat(sprintf("\n[%d/%d] Processing %s ...\n", idx, length(animal_ids), animal_id))
  
  shp_path <- file.path(hr_folder, paste0("akde_95_", animal_id, ".shp"))
  
  if (!file.exists(shp_path)) {
    cat(sprintf("  No home range shapefile — skipping.\n"))
    skipped <- c(skipped, animal_id)
    next
  }
  
  tryCatch({
    hr <- st_read(shp_path, quiet = TRUE)
    
    # Home range shapefiles are written in EPSG:26716 (NAD27 / UTM Zone 16N)
    # by Chicago_Home_Ranges.R. Set it explicitly in case the .prj is absent;
    # this is a relabel, not a reprojection, so the two must agree.
    hr <- st_set_crs(hr, 26716)
    
    # Fix any invalid geometries (e.g. self-intersecting polygons from AKDE output)
    polygon <- st_union(hr)
    polygon <- st_make_valid(polygon)
    
    group     <- filter(used, id == animal_id)
    age_class <- group$age_class[1]
    n_used    <- nrow(group)
    cat(sprintf("  Found %d used locations — generating %d random points each ...\n",
                n_used, n_random))
    
    for (i in seq_len(n_used)) {
      if (i %% 50 == 0 || i == n_used)
        cat(sprintf("    Location %d / %d\n", i, n_used))
      pts <- sample_points_in_polygon(polygon, n_random)
      pts$id          <- animal_id
      pts$datetime    <- group$datetime[i]
      pts$age_class   <- age_class
      pts$time_period <- group$time_period[i]
      pts$use         <- 0
      random_rows[[length(random_rows) + 1]] <- pts
    }
    
    cat(sprintf("  Done: %d used pts → %d random pts generated.\n",
                n_used, n_used * n_random))
    
  }, error = function(e) {
    cat(sprintf("  ERROR — skipping. Message: %s\n", conditionMessage(e)))
    skipped <<- c(skipped, animal_id)
  })
}

# ── Combine and save ────────────────────────────────────────────────────────
random_df <- bind_rows(random_rows) %>%
  select(id, datetime, x, y, longitude, latitude, age_class, time_period, use)

rsf <- bind_rows(used, random_df) %>%
  arrange(id, datetime)

dir.create(dirname(output_csv), showWarnings = FALSE, recursive = TRUE)
write.csv(rsf, output_csv, row.names = FALSE)

cat(sprintf("\nDone.\n"))
cat(sprintf("  Used points:   %d\n", sum(rsf$use == 1)))
cat(sprintf("  Random points: %d\n", sum(rsf$use == 0)))
cat(sprintf("  Total rows:    %d\n", nrow(rsf)))
if (length(skipped) > 0) cat(sprintf("  Skipped: %s\n", paste(skipped, collapse = ", ")))
cat(sprintf("  Output saved to: %s\n", output_csv))
