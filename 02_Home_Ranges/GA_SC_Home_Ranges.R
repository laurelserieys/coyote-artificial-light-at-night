# =============================================================================
# GA_SC_Home_Ranges.R
#
#   Estimate autocorrelated kernel density (AKDE) home ranges with ctmm,
#   record DOF(area) for each individual, and apply the DOF >= 15 inclusion
#   criterion used throughout the paper.
#
# Study area    : GA-SC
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
library(callr)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# ── 1. Load data ──────────────────────────────────────────────────────────────
# Quality-controlled GPS fixes. Home ranges are estimated from the CLEANED
# data (see Data_Cleaning_Quality_Control.R), not the raw collar download.
data_path <- file.path(data_root, "GA_SC_rural_Coyote_Data", "GA_SC_GPS_Data_Cleaned.csv")

df <- read_csv(data_path, col_types = cols(datetime = col_character())) %>%
  mutate(
    # Explicit format — unambiguous for M/D/YYYY H:MM data
    datetime = as.POSIXct(datetime, format = "%m/%d/%Y %H:%M", tz = "UTC"),
    datetime = if_else(
      format(datetime, "%H:%M:%S") == "00:00:00",
      datetime + minutes(1),
      datetime
    ),
    # Convert to character for safe callr serialization; re-parsed inside subprocess
    datetime_chr = format(datetime, "%Y-%m-%d %H:%M:%S")
  ) %>%
  filter(!is.na(datetime), !is.na(longitude), !is.na(latitude))

# ── 2. Create output directory ────────────────────────────────────────────────
output_dir <- file.path(data_root, "GA_SC_rural_Coyote_Data", "GA_SC_homeranges")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ── 3. Split animals into a list ─────────────────────────────────────────────
animal_list <- df %>%
  group_by(id) %>%
  group_split()

n_total <- length(animal_list)
message(n_total, " individuals found")

# ── 4. Calculate 95% AKDE per animal ─────────────────────────────────────────
# GA/SC: UTM zone 17N (32617) covers eastern GA + SC.
# Change to 32616 if animals are concentrated in western Georgia.
utm_crs          <- 32617
all_summaries    <- list()
all_akdes        <- list()
results_list     <- list()
checkpoint_every <- 5

for (i in seq_along(animal_list)) {
  
  animal_df <- animal_list[[i]]
  animal_id <- unique(animal_df$id)
  n_fixes   <- nrow(animal_df)
  duration_days <- as.numeric(difftime(max(animal_df$datetime),
                                       min(animal_df$datetime),
                                       units = "days"))
  
  message("\nProcessing: ", animal_id, " (", i, " of ", n_total, ")",
          " | fixes: ", n_fixes,
          " | duration: ", round(duration_days, 1), " days")
  
  # Pass datetime as character string — POSIXct doesn't survive callr serialization
  animal_df_pass <- animal_df %>%
    select(id, longitude, latitude, datetime_chr) %>%
    rename(datetime = datetime_chr)
  
  result <- tryCatch({
    callr::r(
      func = function(animal_df, animal_id, n_fixes, duration_days,
                      output_dir, utm_crs) {
        
        library(amt); library(ctmm); library(sf); library(dplyr); library(lubridate)
        
        # Re-parse datetime inside subprocess
        animal_df$datetime <- as.POSIXct(animal_df$datetime,
                                         format = "%Y-%m-%d %H:%M:%S",
                                         tz = "UTC")
        
        trk <- amt::make_track(animal_df,
                               .x = longitude, .y = latitude, .t = datetime,
                               crs = 4326) %>%
          amt::transform_coords(crs_to = utm_crs)
        
        tel   <- amt::as_telemetry(trk)
        guess <- ctmm::ctmm.guess(tel, interactive = FALSE)
        m     <- ctmm::ctmm.select(tel, guess, verbose = FALSE, method = "pREML")
        
        model_name <- summary(m)$name
        
        tau_pos_months <- tryCatch({
          tau_val <- m$tau
          if (length(tau_val) == 0) NA_real_
          else as.numeric(tau_val[1]) / (60 * 60 * 24 * 30.44)
        }, error = function(e) NA_real_)
        
        akde    <- amt::hr_akde(trk, model = m, level_ud = 0.95, weights = TRUE)
        akde_sf <- amt::hr_isopleths(akde) %>%
          dplyr::filter(what == "estimate") %>%
          sf::st_transform(utm_crs)
        
        out_file <- file.path(output_dir, paste0("akde_95_", animal_id, ".shp"))
        sf::st_write(akde_sf, out_file, delete_layer = TRUE, quiet = TRUE)
        
        area_km2     <- round(as.numeric(sf::st_area(akde_sf)) / 1e6, 4)
        ctmm_summary <- summary(akde$akde)
        dof_area     <- round(as.numeric(ctmm_summary$DOF["area"]), 2)
        area_ci      <- ctmm_summary$CI[grep("area", rownames(ctmm_summary$CI),
                                             ignore.case = TRUE), , drop = FALSE]
        
        list(
          summary = data.frame(
            id             = animal_id,
            model_selected = model_name,
            n_fixes        = n_fixes,
            duration_days  = round(duration_days, 1),
            tau_pos_months = round(tau_pos_months, 2),
            dof_area       = dof_area,
            area_low_km2   = round(area_ci[1, "low"]  / 1e6, 4),
            area_est_km2   = round(area_ci[1, "est"]  / 1e6, 4),
            area_high_km2  = round(area_ci[1, "high"] / 1e6, 4),
            shapefile      = basename(out_file),
            status         = "success",
            stringsAsFactors = FALSE
          ),
          akde = akde
        )
      },
      args    = list(animal_df_pass, animal_id, n_fixes, duration_days,
                     output_dir, utm_crs),
      timeout = 3600   # 1 hour max per animal
    )
  }, error = function(e) {
    # Extract the actual subprocess error message if available
    real_msg <- tryCatch(e$parent$message, error = function(e2) e$message)
    message("  FAILED for ", animal_id, ": ", real_msg)
    list(
      summary = data.frame(
        id             = animal_id,
        model_selected = NA_character_,
        n_fixes        = n_fixes,
        duration_days  = round(duration_days, 1),
        tau_pos_months = NA_real_,
        dof_area       = NA_real_,
        area_low_km2   = NA_real_,
        area_est_km2   = NA_real_,
        area_high_km2  = NA_real_,
        shapefile      = NA_character_,
        status         = paste("FAILED:", real_msg),
        stringsAsFactors = FALSE
      ),
      akde = NULL
    )
  })
  
  message("  Model: ", result$summary$model_selected,
          " | DOF(area): ", result$summary$dof_area,
          " | tau[position]: ", ifelse(is.na(result$summary$tau_pos_months), "N/A",
                                       paste0(result$summary$tau_pos_months, " months")))
  message("  Status: ", result$summary$status)
  
  results_list[[i]]  <- result
  all_summaries[[i]] <- result$summary
  if (!is.null(result$akde)) all_akdes[[animal_id]] <- result$akde
  gc()
  
  if (i %% checkpoint_every == 0 || i == n_total) {
    checkpoint_df <- dplyr::bind_rows(all_summaries)
    write_csv(checkpoint_df, file.path(output_dir, "GA_SC_AKDE_Homerange_Summary.csv"))
    rds_tmp  <- file.path(output_dir, ".GA_SC_all_akdes_tmp.rds")
    rds_file <- file.path(output_dir, "GA_SC_All_Akdes.rds")
    saveRDS(all_akdes, rds_tmp)
    file.rename(rds_tmp, rds_file)
    message(sprintf("  ── Checkpoint saved: %d/%d animals ──", i, n_total))
  }
}

# ── 5. Assemble final results ─────────────────────────────────────────────────
results_df <- bind_rows(lapply(results_list, `[[`, "summary")) %>%
  arrange(id)

akde_objects <- Filter(Negate(is.null),
                       setNames(
                         lapply(results_list, `[[`, "akde"),
                         sapply(results_list, function(r) r$summary$id)
                       ))

# ── 6. Save final CSV ─────────────────────────────────────────────────────────
summary_file <- file.path(output_dir, "GA_SC_AKDE_Homerange_Summary.csv")
write_csv(results_df, summary_file)

message("\n\n══ SUMMARY ══════════════════════════════════════════")
print(results_df, n = Inf)
message("\nSummary table saved to:\n  ", summary_file)

# ── 7. Save final RDS via temp file (prevents corruption) ─────────────────────
rds_tmp  <- file.path(output_dir, ".GA_SC_all_akdes_tmp.rds")
rds_file <- file.path(output_dir, "GA_SC_All_Akdes.rds")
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

# ── 8. Filter saved shapefiles to estimate only ───────────────────────────────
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
message("  - One shapefile per animal   (akde_95_<id>.shp)")
message("  - Summary CSV                (GA_SC_AKDE_Homerange_Summary.csv)")
message("  - All AKDE R objects         (GA_SC_All_Akdes.rds)")

# ── HOW TO RELOAD ─────────────────────────────────────────────────────────────
#
#   akde_objects <- readRDS("path/to/GA_SC_All_Akdes.rds")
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
