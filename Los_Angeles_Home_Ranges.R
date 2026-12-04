# =============================================================================
# Los_Angeles_Home_Ranges.R
#
#   Estimate autocorrelated kernel density (AKDE) home ranges with ctmm,
#   record DOF(area) for each individual, and apply the DOF >= 15 inclusion
#   criterion used throughout the paper.
#
# Study area    : LosAngeles
# Pipeline stage: 2. Home ranges  (see README.md for run order)
#
# Data are archived separately; see README.md for the Dryad DOI and
# Expected_Data_Layout.md for the directory structure these paths assume.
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

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# ── 1. Load data ──────────────────────────────────────────────────────────────

#df <- read_csv(file.path(data_root, "Los_Angeles_Coyote_Data", "Los_Angeles_Coyote_Data_QC.csv"))
df<- read.csv(file.path(data_root, "Los_Angeles_Coyote_Data", "Raw_Data_KML", "Wilkinson_LA_Data_QC.csv"))

df <- df %>%
  mutate(datetime_gmt = ymd_hms(datetime_gmt))

# ── 2. Create output directory ────────────────────────────────────────────────

output_dir <- file.path(data_root, "Los_Angeles_Coyote_Data", "LA_Home_ranges")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ── 3. Split animals into a list ─────────────────────────────────────────────

animal_list <- df %>%
  group_by(id) %>%
  group_split()

n_total <- length(animal_list)
message(n_total, " individuals found")

# ── 4. Calculate 95% AKDE per animal ─────────────────────────────────────────


all_summaries    <- list()
all_akdes        <- list()
results_list     <- list()
checkpoint_every <- 5

for (i in seq_along(animal_list)) {
  
  animal_df <- animal_list[[i]]
  animal_id <- unique(animal_df$id)
  
  n_fixes       <- nrow(animal_df)
  duration_days <- as.numeric(difftime(max(animal_df$datetime_gmt),
                                       min(animal_df$datetime_gmt),
                                       units = "days"))
  
  message("\nProcessing: ", animal_id, " (", i, " of ", n_total, ")",
          " | fixes: ", n_fixes,
          " | duration: ", round(duration_days, 1), " days")
  
  trk <- make_track(animal_df,
                    .x = longitude,
                    .y = latitude,
                    .t = datetime_gmt,
                    crs = 4326) %>%
    transform_coords(crs_to = 32611)
  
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
    
    akde <- hr_akde(trk, model = m, level_ud = 0.95)
    
    akde_sf <- hr_isopleths(akde) %>%
      filter(what == "estimate") %>%
      st_transform(32611)
    
    out_file <- file.path(output_dir, paste0("akde_95_", animal_id, ".shp"))
    st_write(akde_sf, out_file, delete_layer = TRUE, quiet = TRUE)
    
    area_km2     <- round(as.numeric(st_area(akde_sf)) / 1e6, 4)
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
            " | 95% AKDE area: ", area_km2, " km²",
            " [", area_low_km2, " – ", area_high_km2, "]")
    
    list(
      summary = data.frame(
        id             = animal_id,
        model_selected = model_name,
        n_fixes        = n_fixes,
        duration_days  = round(duration_days, 1),
        tau_pos_months = round(tau_pos_months, 2),
        dof_area       = dof_area,
        area_low_km2   = area_low_km2,
        area_est_km2   = area_est_km2,
        area_high_km2  = area_high_km2,
        shapefile      = basename(out_file),
        status         = "success",
        stringsAsFactors = FALSE
      ),
      akde = akde
    )
    
  }, error = function(e) {
    message("  ERROR for ", animal_id, ": ", e$message)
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
        status         = paste("ERROR:", e$message),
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
    checkpoint_csv <- file.path(output_dir, "LosAngeles_AKDE_Homerange_Summary_Wilkinson.csv")
    write_csv(checkpoint_df, checkpoint_csv)
    
    rds_tmp <- file.path(output_dir, ".LosAngeles_all_akdes_tmp_Wilkinson.rds")
    rds_file <- file.path(output_dir, "LosAngeles_All_Akdes_Wilkinson.rds")
    saveRDS(all_akdes, rds_tmp)
    file.rename(rds_tmp, rds_file)
    
    message(sprintf("  ── Checkpoint saved: %d/%d animals ──", i, n_total))
  }
}

# ── 5. Assemble final results ─────────────────────────────────────────────────
# Use animal_id from each result directly (avoids sort/index mismatch)

results_df <- bind_rows(lapply(results_list, `[[`, "summary")) %>%
  arrange(id)

akde_objects <- Filter(Negate(is.null),
                       setNames(
                         lapply(results_list, `[[`, "akde"),
                         sapply(results_list, function(r) r$summary$id)
                       ))

# ── 6. Save final CSV ─────────────────────────────────────────────────────────

summary_file <- file.path(output_dir, "LosAngeles_AKDE_Homerange_Summary_Wilkinson.csv")
write_csv(results_df, summary_file)

message("\n\n══ SUMMARY ══════════════════════════════════════════")
print(results_df, n = Inf)
message("\nSummary table saved to:\n  ", summary_file)

# ── 7. Save final RDS via temp file (prevents corruption) ─────────────────────

rds_tmp  <- file.path(output_dir, ".LosAngeles_all_akdes_tmp_Wilkinson.rds")
rds_file <- file.path(output_dir, "LosAngeles_All_Akdes_Wilkinson.rds")

saveRDS(akde_objects, rds_tmp)

# Verify the file is readable before replacing the real one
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
# NOTE: shapefile format truncates column names to 10 chars,
#       so "what" stays "what" but values like "estimate" become "esti"

shapefiles <- list.files(output_dir, pattern = "\\.shp$", full.names = TRUE)
for (f in shapefiles) {
  shp <- st_read(f, quiet = TRUE)
  
  # Handle both full ("estimate") and truncated ("esti") column values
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
message("  - One shapefile per animal  (akde_95_<id>.shp)")
message("  - Summary CSV               (LosAngeles_AKDE_Homerange_Summary_Wilkinson.csv)")
message("  - All AKDE R objects        (LosAngeles_All_Akdes_Wilkinson.rds)")

# ── HOW TO RELOAD ─────────────────────────────────────────────────────────────
#
#   akde_objects <- readRDS("path/to/LosAngeles_all_akdes.rds")
#   akde_objects[["B09"]]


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
