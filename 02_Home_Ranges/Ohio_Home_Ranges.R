# =============================================================================
# Ohio_Home_Ranges.R
#
#   Estimate autocorrelated kernel density (AKDE) home ranges with ctmm,
#   record DOF(area) for each individual, and apply the DOF >= 15 inclusion
#   criterion used throughout the paper.
#
# Study area    : Ohio
# Pipeline stage: 2. Home ranges  (see README.md for run order)
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(amt)
library(dplyr)
library(lubridate)
library(readr)
library(sf)
library(ctmm)
library(tidyverse)
library(terra)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# ── 1. Load data ──────────────────────────────────────────────────────────────
# Quality-controlled GPS fixes. Home ranges are estimated from the CLEANED
# data (see Data_Cleaning_Quality_Control.R), not the raw collar download.
data_path <- file.path(data_root, "Ohio_Coyote_Data", "Ohio_GPS_Data_Cleaned.csv")

df <- read_csv(data_path)

#add one minute (which should have been done during cleaning) to midnight points so the dates parse
df <- df %>%
  mutate(
    datetime_local = parse_date_time(datetime_local, 
                                     orders = c("ymd HM", "ymd HMS", "ymd")),
    datetime_local = if_else(
      format(datetime_local, "%H:%M:%S") == "00:00:00",
      datetime_local + minutes(1),
      datetime_local
    )
  )

df <- df %>%
  mutate(datetime_local = parse_date_time(datetime_local, orders = c("ymd HM", "ymd HMS")))

# ── 2. Create output directory ────────────────────────────────────────────────
output_dir <- file.path(data_root, "Ohio_Coyote_Data", "Ohio_Homeranges")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ── 3. Load Lake Erie mask ────────────────────────────────────────────────────
# Raster should have lake pixels = 1 (or any non-NA/non-zero value) and land = NA or 0.
# Adjust the condition in classify() below if your raster uses different values.
lake_rast <- rast(file.path(coyote_gis, "Ohio_Coyotes", "Ohio_LakeErie_Raster.tif"))

# Convert lake pixels to a single dissolved polygon in UTM 17N
lake_poly <- lake_rast %>%
  as.polygons(dissolve = TRUE) %>%   # vectorize & dissolve in one step
  st_as_sf() %>%
  filter(.data[[names(.)[1]]] == 1) %>%  # keep lake pixels only
  st_union() %>%
  st_transform(32617) %>%
  st_make_valid()

message("Lake Erie mask loaded: ",
        round(as.numeric(st_area(lake_poly)) / 1e6, 1), " km²")

# ── 4. Split animals into a list ─────────────────────────────────────────────
animal_list <- df %>%
  group_by(id) %>%
  group_split()

n_total <- length(animal_list)
message(n_total, " individuals found")

# ── 5. Calculate 95% AKDE per animal ─────────────────────────────────────────
all_summaries    <- list()
all_akdes        <- list()
results_list     <- list()
checkpoint_every <- 5

for (i in seq_along(animal_list)) {
  
  animal_df <- animal_list[[i]] %>%
    filter(!is.na(datetime_local), !is.na(longitude), !is.na(latitude))
  animal_id <- unique(animal_df$id)
  
  n_fixes       <- nrow(animal_df)
  duration_days <- as.numeric(difftime(max(animal_df$datetime_local),
                                       min(animal_df$datetime_local),
                                       units = "days"))
  
  message("\nProcessing: ", animal_id, " (", i, " of ", n_total, ")",
          " | fixes: ", n_fixes,
          " | duration: ", round(duration_days, 1), " days")
  
  # Ohio is UTM zone 17N (EPSG: 32617)
  trk <- make_track(animal_df,
                    .x = longitude,
                    .y = latitude,
                    .t = datetime_local,
                    crs = 4326) %>%
    transform_coords(crs_to = 32617)
  
  result <- tryCatch({
    
    tel   <- as_telemetry(trk)
    guess <- ctmm.guess(tel, interactive = FALSE)
    m     <- ctmm.select(tel, guess, verbose = FALSE)
    model_name <- summary(m)$name
    
    tau_pos_months <- tryCatch({
      tau_val <- m$tau
      if (length(tau_val) == 0) NA_real_
      else as.numeric(tau_val[1]) / (60 * 60 * 24 * 30.44)
    }, error = function(e) NA_real_)
    
    # weights = TRUE handles irregular sampling intervals
    akde <- hr_akde(trk, model = m, level_ud = 0.95, weights = TRUE)
    
    akde_sf <- hr_isopleths(akde) %>%
      filter(what == "estimate") %>%
      st_transform(32617) %>%
      st_make_valid()
    
    # ── Clip Lake Erie ────────────────────────────────────────────────────────
    overlaps_lake <- tryCatch(
      st_intersects(akde_sf, lake_poly, sparse = FALSE)[1, 1],
      error = function(e) FALSE
    )
    
    if (overlaps_lake) {
      akde_sf_clipped <- tryCatch({
        clipped <- st_difference(akde_sf, lake_poly) %>% st_make_valid()
        message("  Lake Erie clipped from home range.")
        clipped
      }, error = function(e) {
        message("  WARNING: Lake Erie clip failed (", e$message, ") — saving unclipped.")
        akde_sf
      })
    } else {
      akde_sf_clipped <- akde_sf
    }
    
    out_file <- file.path(output_dir, paste0("akde_95_", animal_id, ".shp"))
    st_write(akde_sf_clipped, out_file, delete_layer = TRUE, quiet = TRUE)
    
    # Report the clipped area for the shapefile; CI comes from ctmm (unclipped)
    area_km2     <- round(as.numeric(st_area(akde_sf_clipped)) / 1e6, 4)
    ctmm_summary <- summary(akde$akde)
    dof_area     <- round(as.numeric(ctmm_summary$DOF["area"]), 2)
    area_ci      <- ctmm_summary$CI[grep("area", rownames(ctmm_summary$CI),
                                         ignore.case = TRUE), , drop = FALSE]
    area_low_km2  <- round(area_ci[1, "low"]  / 1e6, 4)
    area_est_km2  <- round(area_ci[1, "est"]  / 1e6, 4)
    area_high_km2 <- round(area_ci[1, "high"] / 1e6, 4)
    
    message("  Model: ", model_name,
            " | DOF(area): ", dof_area,
            " | tau[position]: ", ifelse(is.na(tau_pos_months), "N/A",
                                         paste0(round(tau_pos_months, 2), " months")))
    message("  Saved: ", basename(out_file),
            " | 95% AKDE area (clipped): ", area_km2, " km²",
            " | CI [", area_low_km2, " – ", area_high_km2, "] (unclipped, from ctmm)")
    
    list(
      summary = data.frame(
        id              = animal_id,
        model_selected  = model_name,
        n_fixes         = n_fixes,
        duration_days   = round(duration_days, 1),
        tau_pos_months  = round(tau_pos_months, 2),
        dof_area        = dof_area,
        area_low_km2    = area_low_km2,
        area_est_km2    = area_est_km2,
        area_high_km2   = area_high_km2,
        area_clipped_km2 = area_km2,
        lake_clipped    = overlaps_lake,
        shapefile       = basename(out_file),
        status          = "success",
        stringsAsFactors = FALSE
      ),
      akde = akde
    )
    
  }, error = function(e) {
    message("  ERROR for ", animal_id, ": ", e$message)
    list(
      summary = data.frame(
        id              = animal_id,
        model_selected  = NA_character_,
        n_fixes         = n_fixes,
        duration_days   = round(duration_days, 1),
        tau_pos_months  = NA_real_,
        dof_area        = NA_real_,
        area_low_km2    = NA_real_,
        area_est_km2    = NA_real_,
        area_high_km2   = NA_real_,
        area_clipped_km2 = NA_real_,
        lake_clipped    = NA,
        shapefile       = NA_character_,
        status          = paste("ERROR:", e$message),
        stringsAsFactors = FALSE
      ),
      akde = NULL
    )
  })
  
  # Accumulate results
  results_list[[i]]        <- result
  all_summaries[[i]]       <- result$summary
  if (!is.null(result$akde)) {
    all_akdes[[animal_id]] <- result$akde
  }
  
  # Checkpoint save
  if (i %% checkpoint_every == 0 || i == n_total) {
    checkpoint_df  <- bind_rows(all_summaries)
    checkpoint_csv <- file.path(output_dir, "Ohio_AKDE_Homerange_Summary.csv")
    write_csv(checkpoint_df, checkpoint_csv)
    
    rds_tmp  <- file.path(output_dir, ".Ohio_all_akdes_tmp.rds")
    rds_file <- file.path(output_dir, "Ohio_All_Akdes.rds")
    saveRDS(all_akdes, rds_tmp)
    file.rename(rds_tmp, rds_file)
    
    message(sprintf("  ── Checkpoint saved: %d/%d animals ──", i, n_total))
  }
}

# ── 6. Assemble final results ─────────────────────────────────────────────────
results_df <- bind_rows(lapply(results_list, `[[`, "summary")) %>%
  arrange(id)

akde_objects <- Filter(Negate(is.null),
                       setNames(
                         lapply(results_list, `[[`, "akde"),
                         sapply(results_list, function(r) r$summary$id)
                       ))

# ── 7. Save final CSV ─────────────────────────────────────────────────────────
summary_file <- file.path(output_dir, "Ohio_AKDE_Homerange_Summary.csv")
write_csv(results_df, summary_file)

message("\n\n══ SUMMARY ══════════════════════════════════════════")
print(results_df, n = Inf)
message("\nSummary table saved to:\n  ", summary_file)

# ── 8. Save final RDS via temp file (prevents corruption) ─────────────────────
rds_tmp  <- file.path(output_dir, ".Ohio_all_akdes_tmp.rds")
rds_file <- file.path(output_dir, "Ohio_All_Akdes.rds")
saveRDS(akde_objects, rds_tmp)

verify <- tryCatch(readRDS(rds_tmp), error = function(e) NULL)
if (is.null(verify)) {
  stop("RDS verification failed — temp file unreadable. ",
       "Check disk space and Dropbox sync status. Original file untouched.")
} else {
  file.rename(rds_tmp, rds_file)
  message("\nAll AKDE objects saved and verified:\n  ", rds_file)
  message(sprintf("  %d animals: %s",
                  length(akde_objects),
                  paste(names(akde_objects), collapse = ", ")))
}

# ── 9. Filter saved shapefiles to estimate only ───────────────────────────────
# NOTE: shapefiles already contain only the estimate polygon (filtered above),
# but this pass guards against any residual multi-row files.
shapefiles <- list.files(output_dir, pattern = "\\.shp$", full.names = TRUE)

for (f in shapefiles) {
  shp <- st_read(f, quiet = TRUE)
  
  what_col <- if ("what" %in% names(shp)) "what" else names(shp)[1]
  shp_filtered <- shp %>%
    filter(grepl("^esti", .data[[what_col]]))
  
  if (nrow(shp_filtered) > 0) {
    st_write(shp_filtered, f, delete_layer = TRUE, quiet = TRUE)
    message("Updated (estimate only): ", basename(f))
  } else {
    message("WARNING — no estimate row found in: ", basename(f))
  }
}

message("\nAll done. Files written to:\n  ", output_dir)
message("  - One shapefile per animal  (akde_95_<id>.shp)  [Lake Erie clipped]")
message("  - Summary CSV               (Ohio_AKDE_Homerange_Summary.csv)")
message("  - All AKDE R objects        (Ohio_All_Akdes.rds)")
message("\nColumns in summary CSV:")
message("  area_est_km2    = ctmm point estimate (unclipped, for CI reporting)")
message("  area_clipped_km2 = actual shapefile area after Lake Erie removed")
message("  lake_clipped    = TRUE if home range overlapped Lake Erie")

# ── HOW TO RELOAD ─────────────────────────────────────────────────────────────
#
#   akde_objects <- readRDS("path/to/Ohio_All_Akdes.rds")
#   akde_objects[["YOUR_ANIMAL_ID"]]


# --- DOF inclusion criterion --------------------------------------------------
# Individuals whose AKDE area estimate has DOF(area) below `dof_threshold` are
# excluded from all downstream analyses (RSF datasets, models, figures). The
# full summary is written first, so the exclusion remains auditable.
#
# This criterion is applied identically in all eight study areas.
dof_threshold <- 15

results_df_included <- results_df %>%
  dplyr::filter(!is.na(dof_area), dof_area >= dof_threshold)
results_df_excluded <- results_df %>%
  dplyr::filter(is.na(dof_area) | dof_area < dof_threshold)

message("DOF >= ", dof_threshold, ": ", nrow(results_df_included), " individuals retained")
message("DOF <  ", dof_threshold, ": ", nrow(results_df_excluded), " individuals excluded")
if (nrow(results_df_excluded) > 0) print(results_df_excluded[, c("id", "dof_area")])

readr::write_csv(results_df_included, sub("[.]csv$", "DOF15_Included.csv", summary_file))
readr::write_csv(results_df_excluded, sub("[.]csv$", "DOF15_Excluded.csv", summary_file))
