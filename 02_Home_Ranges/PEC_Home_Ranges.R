# =============================================================================
# PEC_Home_Ranges.R
#
#   Estimate autocorrelated kernel density (AKDE) home ranges with ctmm,
#   record DOF(area) for each individual, and apply the DOF >= 15 inclusion
#   criterion used throughout the paper.
#
# Study area    : PEC
# Pipeline stage: 2. Home ranges  (see README.md for run order)
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(amt)
library(ctmm)
library(dplyr)
library(lubridate)
library(readr)
library(sf)
library(terra)
library(rnaturalearth)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# ── 1. Load and filter data ───────────────────────────────────────────────────
# Quality-controlled GPS fixes. Home ranges are estimated from the CLEANED
# data (see Data_Cleaning_Quality_Control.R), not the raw collar download.
data_path <- file.path(data_root, "Prince_Edward_Data", "PEC_GPS_Data_Cleaned.csv")

df <- read_csv(data_path)

df <- df %>%
  rename(datetime_gmt = timestamp_gmt)

df <- df %>%
  mutate(datetime_gmt = if_else(
    format(datetime_gmt, "%H:%M:%S") == "00:00:00",
    datetime_gmt + minutes(1),
    datetime_gmt
  ))

df <- df %>%
  filter(!id %in% c("PEC008", "PEC022", "PEC036", "PEC071", "PEC102", "PEC140", "PEC147")) %>%
  mutate(datetime_gmt = ymd_hms(datetime_gmt)) %>%
  filter(!is.na(longitude), !is.na(latitude), !is.na(datetime_gmt))

# ── 2. Create output directory ────────────────────────────────────────────────
# Home ranges are written where PEC_RSF_Dataset.R reads them from.
output_dir <- file.path(data_root, "Prince_Edward_Data", "PrinceEdward_Homeranges")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ── 3. Set DOF threshold ──────────────────────────────────────────────────────
dof_threshold <- 5

# ── 4. Build PEC raster mask (land only) ─────────────────────────────────────
pec_poly <- ne_states(country = "Canada", returnclass = "sf") %>%
  filter(name == "Prince Edward Island") %>%
  st_transform(32618)

r_template <- rast(vect(pec_poly), resolution = 25, crs = "EPSG:32618")
pec_rast   <- rasterize(vect(pec_poly), r_template, field = 1, background = NA)

# ── 5. Build track in UTM Zone 18N ───────────────────────────────────────────
raw_clean <- df %>%
  filter(!is.na(longitude), !is.na(latitude), !is.na(datetime_gmt))

track_geo <- make_track(raw_clean,
                        .x = longitude,
                        .y = latitude,
                        .t = datetime_gmt,
                        id = id,
                        crs = 4326)

track_utm <- track_geo %>%
  st_as_sf(coords = c("x_", "y_"), crs = 4326) %>%
  st_transform(crs = 32618) %>%
  mutate(
    x_ = st_coordinates(geometry)[, 1],
    y_ = st_coordinates(geometry)[, 2]
  ) %>%
  st_drop_geometry() %>%
  make_track(.x = x_, .y = y_, .t = t_, id = id, crs = 32618)

# ── 6. Split by individual and filter low-fix animals ────────────────────────
animal_list <- track_utm %>%
  group_by(id) %>%
  group_split()

# Remove individuals with fewer than 30 fixes
animal_list <- Filter(function(x) nrow(x) >= 30, animal_list)
n_total     <- length(animal_list)
message(n_total, " individuals retained after fix filter")

# ── 7. Calculate 95% AKDE per animal ─────────────────────────────────────────
results_summary <- list()

lapply(seq_along(animal_list), function(i) {
  
  animal_df <- animal_list[[i]]
  animal_id <- unique(animal_df$id)
  
  n_fixes       <- nrow(animal_df)
  duration_days <- as.numeric(difftime(max(animal_df$t_), min(animal_df$t_), units = "days"))
  
  message("\nProcessing: ", animal_id, " (", i, " of ", n_total, ")",
          " | fixes: ", n_fixes,
          " | duration: ", round(duration_days, 1), " days")
  
  tryCatch({
    
    # -- Fit model --------------------------------------------------------------
    tel   <- as_telemetry(animal_df)
    guess <- ctmm.guess(tel, interactive = FALSE)
    m     <- ctmm.select(tel, guess, verbose = FALSE)
    
    model_name <- summary(m)$name
    dof_area   <- summary(m)$DOF["area"]
    
    # Safely extract tau[position] — IID models have no tau so return NA
    tau_pos_months <- tryCatch({
      tau_val <- m$tau
      if (length(tau_val) == 0) NA_real_
      else as.numeric(tau_val[1]) / (60 * 60 * 24 * 30.44)
    }, error = function(e) NA_real_)
    
    message("  Model: ", model_name,
            " | DOF(area): ", round(dof_area, 2),
            " | tau[position]: ", ifelse(is.na(tau_pos_months), "N/A",
                                         paste0(round(tau_pos_months, 2), " months")))
    
    # -- DOF check --------------------------------------------------------------
    if (dof_area < dof_threshold) {
      message("  SKIPPED: DOF(area) = ", round(dof_area, 2),
              " is below threshold of ", dof_threshold)
      results_summary[[animal_id]] <<- data.frame(
        id            = animal_id,
        n_fixes       = n_fixes,
        duration_days = round(duration_days, 1),
        model         = model_name,
        dof_area      = round(dof_area, 2),
        tau_pos_months = round(tau_pos_months, 2),
        area_km2      = NA_real_,
        status        = paste0("skipped: DOF = ", round(dof_area, 2))
      )
      return(NULL)
    }
    
    # -- Compute 95% AKDE (land-masked) ----------------------------------------
    akde <- hr_akde(animal_df, model = m, trast = pec_rast, level_UD = 0.95)
    
    # -- Extract isopleth, impose EPSG 32618, and save shapefile ---------------
    akde_sf <- hr_isopleths(akde, level = 0.95) %>%
      filter(what == "estimate") %>%
      st_transform(32618)
    
    out_file <- file.path(output_dir, paste0("akde_95_", animal_id, ".shp"))
    st_write(akde_sf, out_file, delete_layer = TRUE, quiet = TRUE)
    
    area_km2 <- round(as.numeric(st_area(akde_sf)) / 1e6, 2)
    message("  Saved: ", basename(out_file),
            " | 95% AKDE area: ", area_km2, " km²")
    
    results_summary[[animal_id]] <<- data.frame(
      id             = animal_id,
      n_fixes        = n_fixes,
      duration_days  = round(duration_days, 1),
      model          = model_name,
      dof_area       = round(dof_area, 2),
      tau_pos_months = round(tau_pos_months, 2),
      area_km2       = area_km2,
      status         = "completed"
    )
    
  }, error = function(e) {
    message("  ERROR for ", animal_id, ": ", e$message)
    results_summary[[animal_id]] <<- data.frame(
      id             = animal_id,
      n_fixes        = n_fixes,
      duration_days  = round(duration_days, 1),
      model          = NA_character_,
      dof_area       = NA_real_,
      tau_pos_months = NA_real_,
      area_km2       = NA_real_,
      status         = paste0("error: ", e$message)
    )
  })
})

# ── 8. Print and save summary table ──────────────────────────────────────────
summary_df <- bind_rows(results_summary) %>%
  arrange(status, id)

message("\n\n══ SUMMARY ══════════════════════════════════════════")
print(summary_df, n = Inf)

write_csv(summary_df, file.path(output_dir, "AKDE_Summary.csv"))
message("\nAll done. Results written to:\n", output_dir)


##### For PEC027 with two different age classes ####

# ── 1. Load and filter data ───────────────────────────────────────────────────
df <- read_csv(data_path)

df <- df %>%
  rename(datetime_gmt = timestamp_gmt)

df <- df %>%
  mutate(datetime_gmt = if_else(
    format(datetime_gmt, "%H:%M:%S") == "00:00:00",
    datetime_gmt + minutes(1),
    datetime_gmt
  ))

df <- df %>%
  filter(!id %in% c("PEC008", "PEC022", "PEC036", "PEC071", "PEC102", "PEC140", "PEC147")) %>%
  mutate(datetime_gmt = ymd_hms(datetime_gmt)) %>%
  filter(!is.na(longitude), !is.na(latitude), !is.na(datetime_gmt))

# ── 2. Split PEC027 into PEC027_s (subadult) and PEC027_a (adult) ─────────────
pec027_gap <- df %>%
  filter(id == "PEC027") %>%
  arrange(datetime_gmt) %>%
  mutate(gap_hours = as.numeric(difftime(datetime_gmt, lag(datetime_gmt), units = "hours")))

split_dt <- pec027_gap %>%
  filter(gap_hours > 3000) %>%
  slice(1) %>%
  pull(datetime_gmt)

message("PEC027 split point: ", split_dt)

df <- df %>%
  mutate(id = case_when(
    id == "PEC027" & datetime_gmt <  split_dt ~ "PEC027_s",
    id == "PEC027" & datetime_gmt >= split_dt ~ "PEC027_a",
    TRUE ~ id
  ))

# ── 3. Keep only PEC027_s and PEC027_a ───────────────────────────────────────
df <- df %>% filter(id %in% c("PEC027_s", "PEC027_a"))

message("PEC027_s fixes: ", sum(df$id == "PEC027_s"))
message("PEC027_a fixes: ", sum(df$id == "PEC027_a"))

# ── 4. Create output directory ────────────────────────────────────────────────
# Home ranges are written where PEC_RSF_Dataset.R reads them from.
output_dir <- file.path(data_root, "Prince_Edward_Data", "PrinceEdward_Homeranges")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ── 5. Set DOF threshold ──────────────────────────────────────────────────────
dof_threshold <- 15

# ── 6. Build PEC raster mask (land only) ─────────────────────────────────────
pec_poly <- ne_states(country = "Canada", returnclass = "sf") %>%
  filter(name == "Prince Edward Island") %>%
  st_transform(32618)

r_template <- rast(vect(pec_poly), resolution = 25, crs = "EPSG:32618")
pec_rast   <- rasterize(vect(pec_poly), r_template, field = 1, background = NA)

# ── 7. Build track in UTM Zone 18N ───────────────────────────────────────────
track_geo <- make_track(df,
                        .x = longitude,
                        .y = latitude,
                        .t = datetime_gmt,
                        id = id,
                        crs = 4326)

track_utm <- track_geo %>%
  st_as_sf(coords = c("x_", "y_"), crs = 4326) %>%
  st_transform(crs = 32618) %>%
  mutate(
    x_ = st_coordinates(geometry)[, 1],
    y_ = st_coordinates(geometry)[, 2]
  ) %>%
  st_drop_geometry() %>%
  make_track(.x = x_, .y = y_, .t = t_, id = id, crs = 32618)

# ── 8. Split by individual ────────────────────────────────────────────────────
animal_list <- track_utm %>%
  group_by(id) %>%
  group_split()

animal_list <- Filter(function(x) nrow(x) >= 30, animal_list)
n_total     <- length(animal_list)
message(n_total, " individuals retained after fix filter")

# ── 9. Calculate 95% AKDE per animal ─────────────────────────────────────────
results_summary <- list()

lapply(seq_along(animal_list), function(i) {
  
  animal_df <- animal_list[[i]]
  animal_id <- unique(animal_df$id)
  
  n_fixes       <- nrow(animal_df)
  duration_days <- as.numeric(difftime(max(animal_df$t_), min(animal_df$t_), units = "days"))
  
  message("\nProcessing: ", animal_id, " (", i, " of ", n_total, ")",
          " | fixes: ", n_fixes,
          " | duration: ", round(duration_days, 1), " days")
  
  tryCatch({
    
    tel   <- as_telemetry(animal_df)
    guess <- ctmm.guess(tel, interactive = FALSE)
    m     <- ctmm.select(tel, guess, verbose = FALSE)
    
    model_name <- summary(m)$name
    dof_area   <- summary(m)$DOF["area"]
    
    tau_pos_months <- tryCatch({
      tau_val <- m$tau
      if (length(tau_val) == 0) NA_real_
      else as.numeric(tau_val[1]) / (60 * 60 * 24 * 30.44)
    }, error = function(e) NA_real_)
    
    message("  Model: ", model_name,
            " | DOF(area): ", round(dof_area, 2),
            " | tau[position]: ", ifelse(is.na(tau_pos_months), "N/A",
                                         paste0(round(tau_pos_months, 2), " months")))
    
    if (dof_area < dof_threshold) {
      message("  SKIPPED: DOF(area) = ", round(dof_area, 2),
              " is below threshold of ", dof_threshold)
      results_summary[[animal_id]] <<- data.frame(
        id             = animal_id,
        n_fixes        = n_fixes,
        duration_days  = round(duration_days, 1),
        model          = model_name,
        dof_area       = round(dof_area, 2),
        tau_pos_months = round(tau_pos_months, 2),
        area_km2       = NA_real_,
        status         = paste0("skipped: DOF = ", round(dof_area, 2))
      )
      return(NULL)
    }
    
    akde    <- hr_akde(animal_df, model = m, trast = pec_rast, level_UD = 0.95)
    akde_sf <- hr_isopleths(akde, level = 0.95) %>%
      filter(what == "estimate") %>%
      st_transform(32618)
    
    out_file <- file.path(output_dir, paste0("akde_95_", animal_id, ".shp"))
    st_write(akde_sf, out_file, delete_layer = TRUE, quiet = TRUE)
    
    area_km2 <- round(as.numeric(st_area(akde_sf)) / 1e6, 2)
    message("  Saved: ", basename(out_file),
            " | 95% AKDE area: ", area_km2, " km²")
    
    results_summary[[animal_id]] <<- data.frame(
      id             = animal_id,
      n_fixes        = n_fixes,
      duration_days  = round(duration_days, 1),
      model          = model_name,
      dof_area       = round(dof_area, 2),
      tau_pos_months = round(tau_pos_months, 2),
      area_km2       = area_km2,
      status         = "completed"
    )
    
  }, error = function(e) {
    message("  ERROR for ", animal_id, ": ", e$message)
    results_summary[[animal_id]] <<- data.frame(
      id             = animal_id,
      n_fixes        = n_fixes,
      duration_days  = round(duration_days, 1),
      model          = NA_character_,
      dof_area       = NA_real_,
      tau_pos_months = NA_real_,
      area_km2       = NA_real_,
      status         = paste0("error: ", e$message)
    )
  })
})

# ── 10. Print and save summary table ──────────────────────────────────────────
summary_df <- bind_rows(results_summary) %>% arrange(id)

message("\n\n══ PEC027 DOF SUMMARY ═══════════════════════════════")
print(summary_df, n = Inf)

write_csv(summary_df, file.path(output_dir, "AKDE_Summary_PEC027.csv"))
message("\nDone. Results written to:\n", output_dir)


# --- DOF inclusion criterion --------------------------------------------------
# Individuals whose AKDE area estimate has DOF(area) below `dof_threshold` are
# excluded from all downstream analyses (RSF datasets, models, figures). The
# full summary is written first, so the exclusion remains auditable.
#
# This criterion is applied identically in all eight study areas.
dof_threshold <- 15

summary_df_included <- summary_df %>%
  dplyr::filter(!is.na(dof_area), dof_area >= dof_threshold)
summary_df_excluded <- summary_df %>%
  dplyr::filter(is.na(dof_area) | dof_area < dof_threshold)

message("DOF >= ", dof_threshold, ": ", nrow(summary_df_included), " individuals retained")
message("DOF <  ", dof_threshold, ": ", nrow(summary_df_excluded), " individuals excluded")
if (nrow(summary_df_excluded) > 0) print(summary_df_excluded[, c("id", "dof_area")])

readr::write_csv(summary_df_included, sub("[.]csv$", "DOF15_Included.csv", file.path(output_dir, "AKDE_Summary.csv")))
readr::write_csv(summary_df_excluded, sub("[.]csv$", "DOF15_Excluded.csv", file.path(output_dir, "AKDE_Summary.csv")))
