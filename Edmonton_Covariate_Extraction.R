# =============================================================================
# Edmonton_Covariate_Extraction.R
#
#   Extract all spatial covariates for this study area at used and available
#   points: VIIRS night-light radiance, NALCMS land cover distances, NDVI,
#   distance to roads, elevation and slope, and zenith sky brightness.
#
# Study area    : Edmonton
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
# BULK COVARIATE EXTRACTION
# =============================================================================
# ── Paths ──────────────────────────────────────────────────────────────────────
rsf_path    <- file.path(data_root, "Edmonton_Coyote_Data", "Edmonton_RSF_data", "Edmonton_RSF_Night_Data.csv")
ndvi_path   <- file.path(coyote_gis, "Edmonton_Coyotes", "Edmonton_Annual_Mean_NDVI_2009_2013.tif")
elev_path   <- file.path(coyote_gis, "Edmonton_Coyotes", "Edmonton_Elevation_Slope.tif")
watlas_path <- file.path(coyote_gis, "Edmonton_Coyotes", "Edmonton_WorldAtlas_2015.tif")
roads_path  <- file.path(coyote_gis, "Edmonton_Coyotes", "Edmonton_Canada_Roads.tif")
nalcms_path <- file.path(coyote_gis, "Edmonton_Coyotes", "Edmonton_NALCMS_2010_2015.tif")

proj_crs <- "EPSG:32612"  # UTM Zone 12N — appropriate for Edmonton

# ── Load CSV and parse year ────────────────────────────────────────────────────
dat <- read.csv(rsf_path)
dat$year <- as.integer(substr(dat$datetime, 1, 4))

pts_wgs84 <- vect(dat, geom = c("longitude", "latitude"), crs = "EPSG:4326")

# closest_band_index() now lives in Coyote_Functions.R

# ── 1. NDVI — bands 1–5 = years 2009–2013 ─────────────────────────────────────
message("Extracting NDVI...")
ndvi_r     <- rast(ndvi_path)
ndvi_years <- 2009:2013
pts_ndvi   <- project(pts_wgs84, crs(ndvi_r))

dat$ndvi_band <- sapply(dat$year, closest_band_index, available_years = ndvi_years)

ndvi_vals <- numeric(nrow(dat))
for (b in seq_along(ndvi_years)) {
  idx <- which(dat$ndvi_band == b)
  if (length(idx) == 0) next
  ndvi_vals[idx] <- extract(ndvi_r[[b]], pts_ndvi[idx, ])[, 2]
}
dat$ndvi      <- ndvi_vals
dat$ndvi_band <- NULL

# ── 2. Elevation & Slope — band 1 = elevation, band 2 = slope ─────────────────
message("Extracting elevation and slope...")
elev_r   <- rast(elev_path)
pts_elev <- project(pts_wgs84, crs(elev_r))
ex_elev  <- extract(elev_r, pts_elev)
dat$elevation <- ex_elev[, 2]
dat$slope     <- ex_elev[, 3]

# ── 3. World Atlas — zenith_brightness ────────────────────────────────────────
message("Extracting zenith_brightness...")
watlas_r   <- rast(watlas_path)
pts_watlas <- project(pts_wgs84, crs(watlas_r))
dat$zenith_brightness <- extract(watlas_r[[1]], pts_watlas)[, 2]

# ── 5. Distance to roads ───────────────────────────────────────────────────────
# Edmonton_Canada_Roads.tif marks road cells with values > 0. dist_road is the
# distance from each point to the nearest road cell, in metres, matching how
# dist_road is defined in every other study area. road_presence keeps the raw
# on-road indicator for reference only; it does not enter the models.
message("Extracting dist_road...")
roads_r   <- rast(roads_path)
pts_roads <- project(pts_wgs84, crs(roads_r))

road_mask    <- ifel(roads_r[[1]] > 0, 1, NA)
n_road_cells <- global(road_mask, "sum", na.rm = TRUE)[[1]]
if (is.na(n_road_cells) || n_road_cells == 0) {
  stop("No road cells found in ", basename(roads_path),
       " - check the raster's values before extracting distances.")
}
message("  Road cells in raster: ", format(n_road_cells, big.mark = ","))

dist_road_r <- distance(road_mask)

dat$road_presence <- extract(roads_r[[1]], pts_roads)[, 2]
dat$dist_road     <- extract(dist_road_r,  pts_roads)[, 2]

message(sprintf("  dist_road (m): min %.1f | median %.1f | max %.1f | NA %d",
                min(dat$dist_road,    na.rm = TRUE),
                median(dat$dist_road, na.rm = TRUE),
                max(dat$dist_road,    na.rm = TRUE),
                sum(is.na(dat$dist_road))))
message(sprintf("  points on a road (dist_road == 0): %d",
                sum(dat$dist_road == 0, na.rm = TRUE)))

# ── 6. NALCMS land-cover distances — band 1 = 2010, band 2 = 2015 ─────────────
message("\nComputing NALCMS distance covariates (band matched to year)...")
nalcms_r     <- rast(nalcms_path)
nalcms_years <- c(2010, 2015)

if (nlyr(nalcms_r) != length(nalcms_years)) {
  warning(sprintf("NALCMS raster has %d bands but expected %d (years %s). Verify band order.",
                  nlyr(nalcms_r), length(nalcms_years), paste(nalcms_years, collapse = ", ")))
}

if (is.lonlat(nalcms_r)) {
  nalcms_proj <- project(nalcms_r, proj_crs, method = "near")
} else {
  nalcms_proj <- nalcms_r
}

pts_nalcms <- project(pts_wgs84, crs(nalcms_proj))

message("NALCMS band 1 value frequencies (check class codes):")
print(freq(nalcms_proj[[1]]))

dat$nalcms_band <- sapply(dat$year, closest_band_index, available_years = nalcms_years)
cat("Rows per NALCMS band:\n")
print(table(nalcms_years[dat$nalcms_band]))

classes_list <- list(
  natural     = c(1:12, 14),
  forest      = c(1, 2, 3, 4, 5, 6),
  shrub       = c(7, 8, 11),
  grassland   = c(9, 10, 12),
  wetland     = 14,
  agriculture = 15,
  developed   = 17,
  water       = 18
)

for (cls_name in names(classes_list)) dat[[cls_name]] <- NA_real_

for (b in seq_along(nalcms_years)) {
  idx_b <- which(dat$nalcms_band == b)
  if (length(idx_b) == 0) next
  
  message(sprintf("\n--- NALCMS band %d (year %d) — %d points ---",
                  b, nalcms_years[b], length(idx_b)))
  
  band_r      <- nalcms_proj[[b]]
  dist_layers <- list()
  
  for (cls_name in names(classes_list)) {
    codes <- classes_list[[cls_name]]
    message("  ", cls_name, " (codes: ", paste(codes, collapse = ", "), ")...")
    
    rcl_matrix    <- cbind(codes, rep(1, length(codes)))
    binary_raster <- classify(band_r, rcl_matrix, others = NA)
    
    n_target <- global(binary_raster, "sum", na.rm = TRUE)[[1]]
    if (is.na(n_target) || n_target == 0) {
      warning("    Mask empty for ", cls_name, " in band ", b, ". Will be NA.")
      next
    }
    
    dist_layers[[cls_name]] <- distance(binary_raster)
  }
  
  if (length(dist_layers) == 0) next
  
  dist_stack <- rast(dist_layers)
  names(dist_stack) <- names(dist_layers)
  
  vals <- extract(dist_stack, pts_nalcms[idx_b], ID = FALSE)
  for (cls_name in names(dist_layers)) {
    dat[[cls_name]][idx_b] <- vals[[cls_name]]
  }
}

dat$nalcms_band <- NULL

names(dat)[names(dat) %in% c("natural","forest","shrub","grassland","wetland","agriculture","developed","water")] <-
       c("dist_natural","dist_forest","dist_shrub","dist_grassland","dist_wetland","dist_agriculture","dist_developed","dist_water")

dat<- na.omit(dat)
# ── Save ───────────────────────────────────────────────────────────────────────
out_path <- rsf_path
write.csv(dat, out_path, row.names = FALSE)
cat("Done! Output written to:\n", out_path, "\n")


# =============================================================================
# VIIRS NIGHT-LIGHT RADIANCE
# =============================================================================
# Runs after the sections above on the same night dataset.
data_dir <- file.path(data_root, "Edmonton_Coyote_Data", "Edmonton_RSF_data")
rsf_data_all <- read.csv(file.path(data_dir, "Edmonton_RSF_Night_Data.csv"))

viirs <- rast(file.path(coyote_gis, "Edmonton_Coyotes", "Edmonton_VIIRS_Annual_2013.tif"))

# Build points with the correct CRS (lon/lat are WGS84) so terra can reproject to the raster's UTM CRS
pts <- vect(rsf_data_all, geom = c("longitude", "latitude"), crs = "EPSG:4326")

extracted <- extract(viirs, pts)
rsf_data_all$avg_radiance <- extracted[, 2]  # column 1 is the extract ID, column 2 is the VIIRS value

# scale (z-score), matching how avg_radiance_scl is already computed elsewhere in this dataset
rsf_data_all$avg_radiance_scl <- as.numeric(scale(rsf_data_all$avg_radiance))
summary(rsf_data_all)
write.csv(rsf_data_all,file.path(data_root, "Edmonton_Coyote_Data", "Edmonton_RSF_data", "Edmonton_RSF_Night_Data.csv"), row.names = FALSE)


# =============================================================================
# LOG TRANSFORM AND SCALE
# =============================================================================
# Must run last: adds the _log_scl and _scl columns for every covariate.
# Values are the constants added to each distance before taking the log.
night_path <- file.path(data_root, "Edmonton_Coyote_Data", "Edmonton_RSF_data", "Edmonton_RSF_Night_Data.csv")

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
