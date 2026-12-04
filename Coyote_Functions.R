# =============================================================================
# Coyote_Functions.R
#
# Shared helper functions for the coyote artificial light at night (ALAN)
# resource selection analysis.
#
# Source this file at the top of any analysis script:
#     source("Coyote_Functions.R")
#
# Only helpers that were verified to be behaviourally identical across the
# scripts that defined them are collected here. Helpers that differ between
# study areas (get_coefs, sample_points_in_polygon) remain in the scripts that
# use them, by design - see function_audit.md for the comparison that
# established this.
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

library(terra)
library(glmmTMB)


# -----------------------------------------------------------------------------
# compute_logRSS()
#
# Log relative selection strength of each row of `seq_dat` against the single
# reference row in `ref_dat`, with a delta-method standard error.
#
# Arguments
#   model    a fitted glmmTMB object (conditional model used)
#   seq_dat  data frame of covariate values to evaluate
#   ref_dat  single-row data frame giving the reference conditions
#
# Value
#   list(logRSS = numeric, se = numeric), both length nrow(seq_dat)
#
# Unified from 8 byte-identical definitions, one per study area's
# *_ALAN_logRSS_ref6.R script.
# -----------------------------------------------------------------------------
compute_logRSS <- function(model, seq_dat, ref_dat) {
  cf <- fixef(model)$cond
  V  <- as.matrix(vcov(model)$cond)

  tt <- model$modelInfo$terms$cond$fixed
  if (is.null(tt)) tt <- terms(model)
  Terms <- delete.response(tt)

  X_seq <- model.matrix(Terms, model.frame(Terms, seq_dat))
  X_ref <- model.matrix(Terms, model.frame(Terms, ref_dat))

  if (!identical(colnames(X_seq), names(cf)) || !identical(colnames(X_ref), names(cf))) {
    stop("Design matrix does not match the model coefficients.\n",
         "Model: ", paste(names(cf), collapse = ", "), "\n",
         "Built: ", paste(colnames(X_seq), collapse = ", "))
  }

  C <- X_seq - matrix(X_ref[1, ], nrow = nrow(X_seq), ncol = ncol(X_seq), byrow = TRUE)

  logRSS <- as.vector(C %*% cf)
  se     <- sqrt(rowSums((C %*% V) * C))   # diag(C %*% V %*% t(C)), efficient form

  list(logRSS = logRSS, se = se)
}


# -----------------------------------------------------------------------------
# dist_from_class()
#
# Distance to the nearest raster cell belonging to a set of land cover classes.
#
# Arguments
#   lc_raster  SpatRaster of land cover codes, already in the target CRS
#   lc_codes   numeric vector of class codes treated as the target
#   pts        SpatVector of points, or NULL
#   lc_name    label used in messages
#   verbose    print mask size and distance range
#
# Value
#   If `pts` is NULL, the distance SpatRaster. Otherwise a numeric vector of
#   distances (metres) at `pts`.
#
# Generalized from 5 definitions that computed the same quantity but differed
# in return type: Chicago and PEC returned the raster, while Denver, GA-SC and
# Ohio returned extracted values. The empty-mask guard, present in only the
# GA-SC and Ohio versions, is always applied here - without it terra::distance()
# returns 0 everywhere for an empty mask, which is silently wrong rather than
# missing. See function_audit.md.
# -----------------------------------------------------------------------------
dist_from_class <- function(lc_raster, lc_codes, pts = NULL,
                            lc_name = "", verbose = TRUE) {

  bin <- terra::ifel(lc_raster %in% lc_codes, 1, NA)

  n_target <- terra::global(bin, "sum", na.rm = TRUE)[[1]]
  if (is.na(n_target) || n_target == 0) {
    warning("No cells matched classes [", paste(lc_codes, collapse = ", "),
            "] for ", lc_name, ". Returning NA. ",
            "Run terra::freq(lc_raster) to inspect the actual class values.")
    if (is.null(pts)) return(bin)
    return(rep(NA_real_, nrow(pts)))
  }
  if (verbose) {
    message("Processing: ", lc_name, " (codes: ",
            paste(lc_codes, collapse = ", "), ")")
    message("  Target cells: ", format(n_target, big.mark = ","))
  }

  dist_r <- terra::distance(bin)

  if (is.null(pts)) return(dist_r)

  distances <- terra::extract(dist_r, pts, ID = FALSE)[, 1]
  if (verbose) {
    rng <- range(distances, na.rm = TRUE)
    message("  Distance range: ", round(rng[1], 1), " to ", round(rng[2], 1), " m")
  }
  distances
}


# -----------------------------------------------------------------------------
# dist_from_class_disk()
#
# Disk-backed variant of dist_from_class() for rasters too large to hold in
# memory: the binary mask and distance surface are written to `temp_dir` as
# they are computed.
#
# Unified from the Atlanta and Ohio definitions. The Ohio version is used
# because it sanitizes spaces in `lc_name` before building temp filenames; the
# Atlanta version produces a broken path for any label containing a space.
# `temp_dir` was an implicit global in both and is now an explicit argument.
# -----------------------------------------------------------------------------
dist_from_class_disk <- function(nalcms_proj, lc_codes, pts, lc_name = "",
                                 temp_dir = get0("temp_dir", envir = globalenv(),
                                                 ifnotfound = tempdir())) {
  
  message("\n", paste(rep("-", 60), collapse = ""))
  message("Processing: ", lc_name, " (codes: ", paste(lc_codes, collapse = ", "), ")")
  message(paste(rep("-", 60), collapse = ""))
  
  binary_file <- file.path(temp_dir, paste0("binary_", gsub(" ", "_", lc_name), ".tif"))
  dist_file   <- file.path(temp_dir, paste0("dist_",   gsub(" ", "_", lc_name), ".tif"))
  
  # Step 1: Binary mask — written to disk immediately
  message("Step 1: Creating binary mask...")
  rcl_matrix    <- cbind(lc_codes, rep(1, length(lc_codes)))
  binary_raster <- classify(nalcms_proj, rcl_matrix, others = NA,
                            filename  = binary_file,
                            overwrite = TRUE,
                            wopt      = list(datatype = "INT1U"))
  message("  Written to disk: ", basename(binary_file))
  
  # Verify mask has non-NA cells
  n_target <- global(binary_raster, "sum", na.rm = TRUE)[[1]]
  message("  Non-NA (target) cells: ", format(n_target, big.mark = ","))
  if (is.na(n_target) || n_target == 0) {
    warning("Mask is empty for ", lc_name, ". Returning NA.")
    return(rep(NA_real_, nrow(pts)))
  }
  
  # Step 2: Distance raster — written to disk immediately
  message("Step 2: Calculating distance (writing to disk)...")
  dist_raster <- distance(binary_raster,
                          filename  = dist_file,
                          overwrite = TRUE,
                          wopt      = list(datatype = "FLT4S"))
  message("  Written to disk: ", basename(dist_file))
  
  dist_check <- global(dist_raster, "range", na.rm = TRUE)
  message("  Distance range: ", round(dist_check[1, 1], 1),
          " to ", round(dist_check[1, 2], 1), " meters")
  
  if (dist_check[1, 2] == 0) {
    warning("Max distance is 0 for ", lc_name, " — check intermediate raster in temp_dir")
  }
  
  # Step 3: Extract at points
  message("Step 3: Extracting at point locations...")
  distances <- extract(dist_raster, pts, ID = FALSE)[, 1]
  message("  Min: ",  round(min(distances,  na.rm = TRUE), 1),
          " | Max: ", round(max(distances,  na.rm = TRUE), 1),
          " | Mean: ", round(mean(distances, na.rm = TRUE), 1),
          " | Zeros: ", sum(distances == 0, na.rm = TRUE))
  
  return(distances)
}


# -----------------------------------------------------------------------------
# extract_vals()
#
# Extract raster values at points, reprojecting the points to the raster CRS.
#
# Unified from 2 definitions differing only in whether terra::extract() was
# namespaced. The namespaced form is used here: tidyr also exports extract(),
# and several analysis scripts attach tidyr, so a bare call can dispatch to the
# wrong function depending on attach order.
# -----------------------------------------------------------------------------
extract_vals <- function(r, pts_in) {
  pts_proj <- terra::project(pts_in, terra::crs(r))
  terra::extract(r, pts_proj)[, 2]
}


# -----------------------------------------------------------------------------
# closest_band_index()
#
# Index of the layer whose year is nearest `target_year`, used to pick the
# annual VIIRS or NDVI band matching each GPS fix.
#
# Unified from 2 definitions differing only in the first argument's name and a
# no-op as.integer() wrapper.
# -----------------------------------------------------------------------------
closest_band_index <- function(target_year, available_years) {
  as.integer(which.min(abs(available_years - target_year)))
}


# -----------------------------------------------------------------------------
# add_model_covariates()
#
# Add the log-transformed and scaled columns that the RSF models use.
#
# Arguments
#   rsf         data frame of used and available points with raw covariates
#   log_offset  named vector: distance covariate = constant added before the log
#   scale_vars  covariates that are scaled without a log transform
#
# Value
#   `rsf` with <var>_log, <var>_scl and <var>_log_scl for each distance
#   covariate, and <var>_scl for each of `scale_vars`. Scaling is a z-score
#   (mean 0, SD 1) across all rows of `rsf`.
#
# The offsets differ between study areas and covariates (1 or 0.01). They were
# recovered from the datasets used in the analysis; changing them changes the
# value given to points at distance 0, and therefore the model estimates.
# -----------------------------------------------------------------------------
add_model_covariates <- function(rsf, log_offset, scale_vars) {
  missing_cols <- setdiff(c(names(log_offset), scale_vars), names(rsf))
  if (length(missing_cols) > 0) {
    stop("Covariates not yet extracted: ", paste(missing_cols, collapse = ", "))
  }

  z <- function(x) as.numeric(scale(x))

  for (v in names(log_offset)) {
    logged <- log(rsf[[v]] + log_offset[[v]])
    rsf[[paste0(v, "_log")]]     <- logged
    rsf[[paste0(v, "_scl")]]     <- z(rsf[[v]])
    rsf[[paste0(v, "_log_scl")]] <- z(logged)
  }
  for (v in scale_vars) rsf[[paste0(v, "_scl")]] <- z(rsf[[v]])

  rsf
}
