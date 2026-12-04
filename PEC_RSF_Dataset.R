# =============================================================================
# PEC_RSF_Dataset.R
#
#   Build the resource selection function dataset: pair used GPS fixes with
#   available points sampled within each individual's home range.
#
# Study area    : PEC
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
library(tidyverse)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# RSF Dataset Creation Script
# -----------------------------
# For each used GPS location, generates 10 random available points
# within the animal's 95% AKDE home range polygon.
#
# Output columns: id, datetime, datetime_gmt, longitude, latitude, age_class, use
#   - use = 1 for used locations
#   - use = 0 for random available locations
#   - datetime     : local Toronto time (from datetime_local)
#   - datetime_gmt : UTC time (from timestamp_gmt)


sf_use_s2(FALSE)

# ── Paths ──────────────────────────────────────────────────────────────────
used_pts_path <- file.path(data_root, "Prince_Edward_Data", "PEC_Data_Cleaned_Filtered.csv")
hr_folder     <- file.path(data_root, "Prince_Edward_Data", "PrinceEdward_Homeranges")
output_csv    <- file.path(data_root, "Prince_Edward_Data", "PEC_RSF_data", "PEC_RSF_Data.csv")
n_random      <- 10
set.seed(42)

# ── Load used points ────────────────────────────────────────────────────────
fix_midnight <- function(x) {
  # Date-only strings (nchar == 10, e.g. "2010-06-29") are midnight records;
  # append 00:01 so they parse correctly with %Y-%m-%d %H:%M
  ifelse(nchar(trimws(x)) == 10, paste(trimws(x), "00:01"), x)
}

used <- read.csv(used_pts_path) %>%
  mutate(
    datetime     = format(as.POSIXct(fix_midnight(datetime_local), format = "%Y-%m-%d %H:%M",
                                     tz = "America/Toronto"),
                          "%Y-%m-%d %H:%M:%S", tz = "America/Toronto"),
    datetime_gmt = format(as.POSIXct(fix_midnight(timestamp_gmt), format = "%Y-%m-%d %H:%M",
                                     tz = "UTC"),
                          "%Y-%m-%d %H:%M:%S", tz = "UTC")
  ) %>%
  select(id, datetime, datetime_gmt, longitude, latitude, age_class) %>%
  mutate(use = 1)

cat(sprintf("Loaded %d used locations for %d animals.\n", nrow(used), n_distinct(used$id)))

# ── Datetime validation (runs before the slow loop) ────────────────────────
cat("\nValidating datetime columns...\n")

dt_check <- used %>%
  mutate(
    dt_parsed  = as.POSIXct(datetime,     format = "%Y-%m-%d %H:%M:%S", tz = "America/Toronto"),
    gmt_parsed = as.POSIXct(datetime_gmt, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
  )

n_dt_na  <- sum(is.na(dt_check$dt_parsed))
n_gmt_na <- sum(is.na(dt_check$gmt_parsed))
errors   <- character(0)

if (n_dt_na  > 0) errors <- c(errors, sprintf("datetime     : %d NAs after parsing", n_dt_na))
if (n_gmt_na > 0) errors <- c(errors, sprintf("datetime_gmt : %d NAs after parsing", n_gmt_na))

if (length(errors) == 0) {
  cat(sprintf("  datetime     : OK  (range %s to %s)\n",
              min(dt_check$dt_parsed), max(dt_check$dt_parsed)))
  cat(sprintf("  datetime_gmt : OK  (range %s to %s)\n",
              min(dt_check$gmt_parsed), max(dt_check$gmt_parsed)))
  cat("Datetime validation passed. Starting RSF generation...\n\n")
} else {
  cat("DATETIME VALIDATION FAILED — stopping before RSF generation.\n")
  for (e in errors) cat(sprintf("  x %s\n", e))
  stop("Fix datetime parsing errors before re-running.")
}

rm(dt_check)

# ── Function: sample n random points within a polygon ──────────────────────
sample_points_in_polygon <- function(polygon, n, max_attempts = 100000) {
  bbox <- st_bbox(polygon)
  pts  <- list()
  attempts <- 0
  
  while (length(pts) < n && attempts < max_attempts) {
    batch      <- n * 20
    xs         <- runif(batch, bbox["xmin"], bbox["xmax"])
    ys         <- runif(batch, bbox["ymin"], bbox["ymax"])
    candidates <- st_as_sf(data.frame(x = xs, y = ys),
                           coords = c("x", "y"), crs = st_crs(polygon))
    inside  <- st_within(candidates, polygon, sparse = FALSE)[, 1]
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
  data.frame(longitude = round(coords[, 1], 7),
             latitude  = round(coords[, 2], 7))
}

# ── Generate random available points ───────────────────────────────────────
random_rows <- list()
skipped     <- character(0)
animal_ids  <- unique(used$id)

for (animal_id in animal_ids) {
  cat(sprintf("Processing %s ...\n", animal_id))
  shp_path <- file.path(hr_folder, paste0("akde_95_", animal_id, ".shp"))
  
  if (!file.exists(shp_path)) {
    cat(sprintf("  No home range shapefile for %s — skipping.\n", animal_id))
    skipped <- c(skipped, animal_id)
    next
  }
  
  tryCatch({
    hr      <- st_read(shp_path, quiet = TRUE)
    hr      <- st_set_crs(hr, 32618)
    hr      <- st_transform(hr, 4326)
    polygon <- suppressWarnings(st_union(hr))
    polygon <- st_make_valid(polygon)
    
    group     <- dplyr::filter(used, id == animal_id)
    age_class <- group$age_class[1]
    n_used    <- nrow(group)
    
    for (i in seq_len(n_used)) {
      pts <- sample_points_in_polygon(polygon, n_random)
      pts$id           <- animal_id
      pts$datetime     <- group$datetime[i]
      pts$datetime_gmt <- group$datetime_gmt[i]
      pts$age_class    <- age_class
      pts$use          <- 0
      random_rows[[length(random_rows) + 1]] <- pts
    }
    
    cat(sprintf("  Done: %d used pts -> %d random pts generated.\n",
                n_used, n_used * n_random))
    
  }, error = function(e) {
    cat(sprintf("  ERROR processing %s — skipping. Message: %s\n",
                animal_id, conditionMessage(e)))
    skipped <<- c(skipped, animal_id)
  })
}

# ── Combine and save ────────────────────────────────────────────────────────
random_df <- bind_rows(random_rows) %>%
  select(id, datetime, datetime_gmt, longitude, latitude, age_class, use)

rsf <- bind_rows(used, random_df) %>%
  mutate(
    datetime     = as.POSIXct(datetime,     format = "%Y-%m-%d %H:%M:%S", tz = "America/Toronto"),
    datetime_gmt = as.POSIXct(datetime_gmt, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
  ) %>%
  arrange(id, datetime)

# ── Remove animals problematic based on homerange DOF ──────────────────────
ids_to_remove <- c("PEC004", "PEC039", "PEC093", "PEC129", "PEC007", "PEC005", "PEC024")

rsf <- rsf %>%
  dplyr::filter(!id %in% ids_to_remove)

cat("Remaining animals:", n_distinct(rsf$id), "\n")
cat("Remaining rows:", nrow(rsf), "\n")

dir.create(dirname(output_csv), showWarnings = FALSE, recursive = TRUE)
write.csv(rsf, output_csv, row.names = FALSE)

cat(sprintf("\nDone.\n"))
cat(sprintf("  Used points:   %d\n", sum(rsf$use == 1)))
cat(sprintf("  Random points: %d\n", sum(rsf$use == 0)))
cat(sprintf("  Total rows:    %d\n", nrow(rsf)))
if (length(skipped) > 0) cat(sprintf("  Skipped (no HR shapefile): %s\n",
                                     paste(skipped, collapse = ", ")))
cat(sprintf("  Output saved to: %s\n", output_csv))
