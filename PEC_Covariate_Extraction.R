# =============================================================================
# PEC_Covariate_Extraction.R
#
#   Extract all spatial covariates for this study area at used and available
#   points: VIIRS night-light radiance, NALCMS land cover distances, NDVI,
#   distance to roads, elevation and slope, and zenith sky brightness.
#
# Study area    : PEC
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
# VIIRS NIGHT-LIGHT RADIANCE
# =============================================================================
rsf_data_all <- read.csv(file.path(data_root, "Prince_Edward_Data", "PEC_RSF_data", "PEC_RSF_Night_Data.csv"), header = TRUE, stringsAsFactors = FALSE)

viirs <- rast(file.path(coyote_gis, "Prince_Edward_Coyotes", "PEC_VIIRS_Annual_AvgRad_2013.tif"))

# build points in WGS84 (lon/lat) so terra can reproject to the raster's UTM CRS
pts <- vect(rsf_data_all, geom = c("longitude", "latitude"), crs = "EPSG:4326")

# only one band (2013) exists, so every row uses it regardless of year
extracted <- extract(viirs, pts)
rsf_data_all$avg_radiance <- extracted[, 2]

# scale (z-score), matching how avg_radiance_scl is computed elsewhere in these datasets
rsf_data_all$avg_radiance_scl <- as.numeric(scale(rsf_data_all$avg_radiance))
write.csv(rsf_data_all, file.path(data_root, "Prince_Edward_Data", "PEC_RSF_data", "PEC_RSF_Night_Data.csv"), row.names = FALSE)



# =============================================================================
# COVARIATE EXTRACTION
# =============================================================================
# ============================================================
# PEC Covariate Extraction Script
# Covariates: NALCMS land cover distances, road distance,
#             NDVI (year-matched), elevation, slope
# ============================================================


# ---- Paths -------------------------------------------------
csv_path    <- file.path(data_root, "Prince_Edward_Data", "PEC_RSF_data", "PEC_RSF_Night_Data.csv")
nalcms_path <- file.path(coyote_gis, "Prince_Edward_Coyotes", "PEC_NALCMS_2010.tif")
roads_path  <- file.path(coyote_gis, "Prince_Edward_Coyotes", "PEC_Roads_Raster_32618.tif")
ndvi_path   <- file.path(coyote_gis, "Prince_Edward_Coyotes", "PEC_NDVI_2010_2013.tif")
elev_path   <- file.path(coyote_gis, "Prince_Edward_Coyotes", "PrinceEdward_Elevation_Slope.tif")
atlas_path  <- file.path(coyote_gis, "Prince_Edward_Coyotes", "PEC_WorldAtlas.tif")

# ---- Load data ---------------------------------------------
dat <- read.csv(csv_path)

# Check your column names and adjust if needed
datetime_col <- "datetime"   # <-- change to your datetime column name
x_col <- "longitude"
y_col <- "latitude"

# Parse datetime and extract year
dat$year <- as.integer(format(as.POSIXct(dat[[datetime_col]]), "%Y"))

# ---- Load rasters ------------------------------------------
nalcms   <- rast(nalcms_path)
roads_r  <- rast(roads_path)
ndvi_r   <- rast(ndvi_path)
elev_r   <- rast(elev_path)
atlas_r  <- rast(atlas_path)

cat("NALCMS CRS:      ", as.character(crs(nalcms,  describe = TRUE)[,"code"]), "\n")
cat("Roads CRS:       ", as.character(crs(roads_r, describe = TRUE)[,"code"]), "\n")
cat("NDVI CRS:        ", as.character(crs(ndvi_r,  describe = TRUE)[,"code"]), "\n")
cat("Elevation CRS:   ", as.character(crs(elev_r,  describe = TRUE)[,"code"]), "\n")
cat("World Atlas CRS: ", as.character(crs(atlas_r, describe = TRUE)[,"code"]), "\n")
cat("NDVI bands:      ", nlyr(ndvi_r), "\n")

# ---- NDVI band-to-year mapping -----------------------------
# Print actual band names from the file so you can verify the mapping
cat("NDVI band names in file:\n")
print(names(ndvi_r))
cat("Number of NDVI bands:", nlyr(ndvi_r), "\n")

# Map band names to years.
# The script extracts the 4-digit year from each band name automatically.
# If band names don't contain years, set ndvi_band_years manually, e.g.:
#   ndvi_band_years <- c(2010, 2011, 2012, 2013)
ndvi_band_years <- as.integer(regmatches(names(ndvi_r),
                                         regexpr("[0-9]{4}", names(ndvi_r))))

if (any(is.na(ndvi_band_years))) {
  # Fallback: assume bands are in order 2010, 2011, 2012, 2013
  cat("Could not parse years from band names — assuming 2010:2013 order.\n")
  ndvi_band_years <- 2010:(2010 + nlyr(ndvi_r) - 1)
}
cat("NDVI year mapping:", paste(seq_len(nlyr(ndvi_r)), ndvi_band_years, sep = "->"), "\n")

# ---- Create points SpatVector ------------------------------
# Coordinates are lat/lon (WGS84); rasters are EPSG:32618
pts <- vect(dat, geom = c(x_col, y_col), crs = "EPSG:4326")
pts <- project(pts, "EPSG:32618")

# ---- Helper: compute distance from binary raster -----------
# dist_from_class() now lives in Coyote_Functions.R

# ---- NALCMS distance covariates ----------------------------
cat("Computing NALCMS distance layers (this may take a few minutes)...\n")

dist_forest      <- dist_from_class(nalcms, c(1, 2, 3, 4, 5, 6))
dist_shrub       <- dist_from_class(nalcms, c(7, 8, 11))
dist_grassland   <- dist_from_class(nalcms, c(9, 10, 12))
dist_wetland     <- dist_from_class(nalcms, 14)
dist_agriculture <- dist_from_class(nalcms, 15)
dist_developed   <- dist_from_class(nalcms, 17)
dist_water       <- dist_from_class(nalcms, 18)
dist_natural     <- dist_from_class(nalcms, c(1:12, 14))

# ---- Distance from roads -----------------------------------
cat("Computing distance from roads...\n")
# Roads raster: 1 = road; 0 or NA = non-road. Keep only cells == 1.
roads_bin  <- ifel(roads_r == 1, 1, NA)
dist_roads <- distance(roads_bin)

# ---- Reproject pts to match each raster if needed ----------
# (all operations below reproject pts on-the-fly via terra::extract)
reproject_pts <- function(pts, target_rast) {
  if (!same.crs(pts, target_rast)) project(pts, crs(target_rast)) else pts
}

# ---- Extract NALCMS distances ------------------------------
cat("Extracting NALCMS distance values at points...\n")
pts_nalcms <- reproject_pts(pts, nalcms)

dat$dist_forest      <- extract(dist_forest,      pts_nalcms)[, 2]
dat$dist_shrub       <- extract(dist_shrub,        pts_nalcms)[, 2]
dat$dist_grassland   <- extract(dist_grassland,    pts_nalcms)[, 2]
dat$dist_wetland     <- extract(dist_wetland,      pts_nalcms)[, 2]
dat$dist_agriculture <- extract(dist_agriculture,  pts_nalcms)[, 2]
dat$dist_developed   <- extract(dist_developed,    pts_nalcms)[, 2]
dat$dist_water       <- extract(dist_water,        pts_nalcms)[, 2]
dat$dist_natural     <- extract(dist_natural,      pts_nalcms)[, 2]

# ---- Extract road distance ---------------------------------
cat("Extracting road distance values at points...\n")
pts_roads  <- reproject_pts(pts, roads_r)
dat$dist_road <- extract(dist_roads, pts_roads)[, 2]

# ---- Extract NDVI (year-matched) ---------------------------
cat("Extracting year-matched NDVI...\n")
pts_ndvi <- reproject_pts(pts, ndvi_r)

dat$ndvi <- NA_real_
for (i in seq_len(nlyr(ndvi_r))) {
  yr  <- ndvi_band_years[i]
  idx <- which(dat$year == yr)
  if (length(idx) > 0) {
    vals          <- extract(ndvi_r[[i]], pts_ndvi[idx, ])[, 2]
    dat$ndvi[idx] <- vals
  }
}

# Warn about points outside the NDVI year range
n_missing <- sum(is.na(dat$ndvi))
if (n_missing > 0) {
  cat("Warning:", n_missing, "points have no NDVI value (year outside 2010-2013 or NA in raster).\n")
}

# ---- Extract elevation and slope ---------------------------
cat("Extracting elevation and slope...\n")
pts_elev    <- reproject_pts(pts, elev_r)
elev_vals   <- extract(elev_r[[1]], pts_elev)[, 2]
slope_vals  <- extract(elev_r[[2]], pts_elev)[, 2]

dat$elevation <- elev_vals
dat$slope     <- slope_vals

# ---- Extract World Atlas zenith brightness -----------------
cat("Extracting World Atlas zenith brightness...\n")
pts_atlas          <- reproject_pts(pts, atlas_r)
dat$zenith_brightness <- extract(atlas_r[[1]], pts_atlas)[, 2]

# ---- Save output -------------------------------------------
out_path <- csv_path
write.csv(dat, out_path, row.names = FALSE)
cat("Done! Output saved to:\n", out_path, "\n")

# ---- Quick summary -----------------------------------------
cat("\nCovariate summary:\n")
print(summary(dat[, c("dist_forest", "dist_shrub", "dist_grassland",
                      "dist_wetland", "dist_agriculture", "dist_developed",
                      "dist_water", "dist_road", "ndvi",
                      "elevation", "slope", "zenith_brightness")]))


# =============================================================================
# LOG TRANSFORM AND SCALE
# =============================================================================
# Must run last: adds the _log_scl and _scl columns for every covariate.
# Values are the constants added to each distance before taking the log.
night_path <- file.path(data_root, "Prince_Edward_Data", "PEC_RSF_data", "PEC_RSF_Night_Data.csv")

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
