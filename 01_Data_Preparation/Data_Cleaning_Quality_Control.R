# =============================================================================
# Data_Cleaning_Quality_Control.R
#
#   Clean and quality-control the raw GPS data.
#
# Pipeline stage: 1. Data cleaning  (see README.md for run order)
#
# ---------------------------------------------------------------------------
# HOW THIS SCRIPT RELATES TO THE REST OF THE PIPELINE
#
#   This script is run ONCE PER STUDY AREA. Set AREA, AREA_DIR, raw_gps_file
#   and CRS_PROJECTED in the CONFIGURATION section below, then run it. It
#   writes <Area>_GPS_Data_Cleaned.csv into that area's folder, which is
#   exactly the file <Area>_Home_Ranges.R and <Area>_RSF_Dataset.R read.
#
#     - There is no combined, all-areas output. Each run cleans one area, so
#       no study_area column is needed and none is written.
#
#     - One gap remains between this script and stage 2: the timestamp column.
#       This script writes datetime_gmt. Atlanta, Denver and GA-SC expect a
#       column named datetime; Edmonton and Ohio expect datetime_local; and
#       Chicago expects projected easting/northing rather than lon/lat. Rename
#       the timestamp column, and for Chicago add projected coordinates,
#       before running stage 2.
#
#     - Run this script to reproduce or inspect the QC filtering itself. Coyote 
#       location data are considered sensitive and are not made publicly available.
# ---------------------------------------------------------------------------
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(amt)
library(dplyr)
library(lubridate)
library(readr)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# =============================================================================
# Coyote GPS Data Quality Control
# Purpose:
#   Quality-control filtering of coyote GPS telemetry fixes before home-range
#   and movement analyses. For each animal, fixes are screened with three
#   filters applied in sequence:
#     1. DOP filter: removes fixes with dilution of precision (DOP) of
#        MAX_DOP or greater, or with missing DOP.
#     2. Iterative speed filter: removes both fixes bounding any step whose
#        implied travel speed exceeds MAX_SPEED_KMH, repeating until no such
#        steps remain.
#     3. Fast round-trip (spike) filter: removes a fix when the animal appears
#        to move at least MIN_DISPLACEMENT_M away and then return to within
#        MIN_DISPLACEMENT_M of its starting point, all within
#        ROUNDTRIP_WINDOW_H hours (a typical signature of a location error).
#   Distances are calculated in a projected CRS (UTM); cleaned fixes are
#   returned in WGS84 latitude/longitude.
#
# Input (path set in CONFIGURATION below):
#   CSV with one row per GPS fix and the columns:
#     id         - animal identifier
#     datetime   - fix time as day/month/year hour:minute
#                  (e.g. "16/12/2020 18:00" or "5/1/2021 9:00")
#     latitude   - WGS84 latitude (decimal degrees)
#     longitude  - WGS84 longitude (decimal degrees)
#     dop        - dilution of precision reported by the GPS collar
#
# Outputs (written to that study area's folder under data_root):
#   <Area>_GPS_Data_Cleaned.csv  - cleaned fixes, read by <Area>_Home_Ranges.R
#                                  and <Area>_RSF_Dataset.R
#   <Area>_GPS_QC_Summary.csv    - fixes removed by each filter, per animal
#
#   NOTE ON COLUMNS: this script writes id, datetime_gmt, latitude, longitude.
#   The home-range scripts do not all expect that schema - Atlanta, Denver and
#   GA-SC require a column named datetime, Edmonton and Ohio datetime_local,
#   and Chicago requires projected easting/northing rather than lon/lat. Rename
#   or add the timestamp column each area expects before running stage 2.
#
# Requirements:
#   R (>= 4.1), amt, dplyr, lubridate, readr
#
# Author:  Laurel Serieys
# Note:    Code was refactored and documented with assistance from
#          Claude (Anthropic), an AI assistant. All analytical decisions,
#          parameter values, and validation are the author's.
# =============================================================================


# ---- 1. SETUP ---------------------------------------------------------------



# This script is run once per study area. Set AREA and AREA_DIR for the area
# being cleaned, point raw_gps_file at that area's raw fixes, and uncomment the
# matching CRS_PROJECTED below.
AREA     <- "Los_Angeles"
AREA_DIR <- "Los_Angeles_Coyote_Data"

# Raw GPS fixes for this area. SET THIS to the name of your raw collar export.
raw_gps_file <- "RAW_GPS_FIXES.csv"

gps_data   <- file.path(data_root, AREA_DIR, raw_gps_file)
OUTPUT_DIR <- file.path(data_root, AREA_DIR)

# The cleaned file is named so that <Area>_Home_Ranges.R and
# <Area>_RSF_Dataset.R read it directly without any renaming step.
clean_file <- file.path(OUTPUT_DIR, paste0(AREA, "_GPS_Data_Cleaned.csv"))
qc_file    <- file.path(OUTPUT_DIR, paste0(AREA, "_GPS_QC_Summary.csv"))

# Time zone of the datetime column in the input file.

INPUT_TZ <- "UTC"

# Coordinate reference systems.
#
# This script applies to every study area. CRS_GEOGRAPHIC is the CRS of the
# input longitude/latitude columns and does not change. CRS_PROJECTED is only
# used to put coordinates into metres so the speed and displacement filters
# below work in sensible units -- set it to the UTM zone for the study area
# being cleaned. Uncomment the line you need and comment out the rest.
CRS_GEOGRAPHIC <- 4326   # WGS84 longitude/latitude (input coordinates)

# CRS_PROJECTED <- 32616  # Atlanta      -- WGS84 / UTM zone 16N
# CRS_PROJECTED <- 32616  # Chicago      -- WGS84 / UTM zone 16N
# CRS_PROJECTED <- 32613  # Denver       -- WGS84 / UTM zone 13N
# CRS_PROJECTED <- 32612  # Edmonton     -- WGS84 / UTM zone 12N
# CRS_PROJECTED <- 32617  # GA-SC        -- WGS84 / UTM zone 17N
CRS_PROJECTED   <- 32611  # Los Angeles  -- WGS84 / UTM zone 11N
# CRS_PROJECTED <- 32617  # Ohio         -- WGS84 / UTM zone 17N
# CRS_PROJECTED <- 32618  # PEC          -- WGS84 / UTM zone 18N

# Note: the Chicago RSF coordinate columns are stored in EPSG:26716
# (NAD27 / UTM zone 16N), but the Chicago home ranges are built in 32616.
# Either is metric and fine for the filters here.

# Filter thresholds.
MAX_DOP            <- 10   # fixes are retained only if DOP < MAX_DOP
MAX_SPEED_KMH      <- 40   # maximum plausible coyote travel speed (km/h)
ROUNDTRIP_WINDOW_H <- 3    # max time span (h) of an out-and-back spike
MIN_DISPLACEMENT_M <- 500  # min distance (m) defining an out-and-back spike

MIN_FIXES <- 3  # animals with fewer valid fixes than this are skipped

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)


# ---- 2. FILTER FUNCTIONS ----------------------------------------------------

#' Iterative speed filter.
#' Removes both fixes bounding any step faster than max_speed_kmh, then
#' recalculates speeds and repeats until no fast steps remain.
filter_speed_iterative <- function(trk, max_speed_kmh) {
  if (nrow(trk) < 2) return(trk)
  
  repeat {
    n_before <- nrow(trk)
    
    step_m <- step_lengths(trk)
    dt_hr  <- as.numeric(difftime(lead(trk$t_), trk$t_, units = "hours"))
    speed  <- (step_m / 1000) / dt_hr
    
    too_fast <- (!is.na(speed)      & speed      > max_speed_kmh) |
      (!is.na(lag(speed)) & lag(speed) > max_speed_kmh)
    
    trk <- trk[!too_fast, ]
    if (nrow(trk) == n_before) break
  }
  
  trk
}

#' Fast round-trip (spike) filter.
#' Flags fix i when, within window_h hours from fix i-1 to fix i+1, the animal
#' moves at least min_disp_m away from fix i-1 and then returns to within
#' min_disp_m of it. Requires projected coordinates (meters).
flag_roundtrips <- function(trk, window_h, min_disp_m) {
  n <- nrow(trk)
  flagged <- rep(FALSE, n)
  
  if (n >= 3) {
    for (i in seq(2, n - 1)) {
      dt_window <- as.numeric(difftime(trk$t_[i + 1], trk$t_[i - 1], units = "hours"))
      if (dt_window > window_h) next
      
      d_out <- sqrt((trk$x_[i]     - trk$x_[i - 1])^2 + (trk$y_[i]     - trk$y_[i - 1])^2)
      d_net <- sqrt((trk$x_[i + 1] - trk$x_[i - 1])^2 + (trk$y_[i + 1] - trk$y_[i - 1])^2)
      
      if (d_out >= min_disp_m && d_net < min_disp_m) flagged[i] <- TRUE
    }
  }
  
  trk %>% mutate(fast_roundtrip_ = flagged)
}


# ---- 3. READ AND PREPARE DATA -----------------------------------------------

if (!file.exists(gps_data)) stop("Input file not found: ", gps_data)

df <- read_csv(
  gps_data,
  col_types = cols(
    id        = col_character(),
    datetime  = col_character(),  # parsed below
    latitude  = col_double(),
    longitude = col_double(),
    dop       = col_double()
  )
)

# Parse day/month/year hour:minute timestamps (handles 1- or 2-digit fields).
df <- df %>%
  mutate(datetime_gmt = dmy_hm(datetime, tz = INPUT_TZ))

message("Datetimes that failed to parse: ", sum(is.na(df$datetime_gmt)))

n_input <- nrow(df)

df <- df %>%
  select(-datetime) %>%
  filter(!is.na(longitude), !is.na(latitude), !is.na(datetime_gmt)) %>%
  arrange(id, datetime_gmt)  # fixes must be in time order for all filters

message(n_input - nrow(df), " of ", n_input,
        " fixes dropped for missing coordinates or timestamps.")


# ---- 4. QUALITY CONTROL PER ANIMAL ------------------------------------------

qc_results <- df %>%
  group_by(id) %>%
  group_split() %>%
  lapply(function(animal_df) {
    
    animal_id <- unique(animal_df$id)
    n_raw     <- nrow(animal_df)
    
    # Filter 1: DOP (fixes with missing DOP are also removed).
    animal_df <- animal_df %>% filter(!is.na(dop), dop < MAX_DOP)
    n_after_dop <- nrow(animal_df)
    
    if (n_after_dop < MIN_FIXES) {
      message(animal_id, ": skipped (fewer than ", MIN_FIXES,
              " fixes after DOP filter)")
      return(NULL)
    }
    
    # Build a track in projected coordinates so distances are in meters.
    trk <- make_track(animal_df,
                      .x = longitude, .y = latitude, .t = datetime_gmt,
                      crs = CRS_GEOGRAPHIC) %>%
      transform_coords(crs_to = CRS_PROJECTED)
    
    # Filter 2: speed.
    trk <- filter_speed_iterative(trk, max_speed_kmh = MAX_SPEED_KMH)
    n_after_speed <- nrow(trk)
    
    # Filter 3: fast round trips.
    trk <- flag_roundtrips(trk,
                           window_h   = ROUNDTRIP_WINDOW_H,
                           min_disp_m = MIN_DISPLACEMENT_M) %>%
      filter(!fast_roundtrip_) %>%
      select(-fast_roundtrip_)
    n_after_rt <- nrow(trk)
    
    message(sprintf(
      "%s: raw = %d | after DOP = %d (-%d) | after speed = %d (-%d) | after round-trip = %d (-%d)",
      animal_id, n_raw,
      n_after_dop,   n_raw - n_after_dop,
      n_after_speed, n_after_dop - n_after_speed,
      n_after_rt,    n_after_speed - n_after_rt))
    
    list(
      track = trk %>%
        transform_coords(crs_to = CRS_GEOGRAPHIC) %>%
        mutate(id = animal_id),
      summary = data.frame(
        id                  = animal_id,
        n_raw               = n_raw,
        n_removed_dop       = n_raw - n_after_dop,
        n_removed_speed     = n_after_dop - n_after_speed,
        n_removed_roundtrip = n_after_speed - n_after_rt,
        n_retained          = n_after_rt
      )
    )
  })

qc_results <- Filter(Negate(is.null), qc_results)  # drop skipped animals


# ---- 5. COMBINE AND SAVE ----------------------------------------------------

clean_df <- bind_rows(lapply(qc_results, `[[`, "track")) %>%
  rename(longitude = x_, latitude = y_, datetime_gmt = t_) %>%
  select(id, datetime_gmt, latitude, longitude)

qc_summary <- bind_rows(lapply(qc_results, `[[`, "summary"))

write_csv(clean_df,   clean_file)
write_csv(qc_summary, qc_file)

message("Done. ", nrow(clean_df), " fixes from ", nrow(qc_summary),
        " animals written to ", OUTPUT_DIR)
