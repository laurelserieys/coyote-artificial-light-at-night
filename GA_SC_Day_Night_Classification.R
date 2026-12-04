# =============================================================================
# GA_SC_Day_Night_Classification.R
#
#   Classify fixes as day or night from solar position, then write a
#   night-only subset for the nocturnal RSF analysis.
#
#   A fix is "day" when its UTC timestamp falls between sunrise and sunset at
#   its own coordinates on that local date, and "night" otherwise. Sunrise and
#   sunset come from suncalc::getSunlightTimes(); comparisons are done in UTC
#   so the result is independent of the local time zone.
#
# Study area    : GA-SC   (local time zone America/New_York; set by location, not stated in the original scripts)
# Pipeline stage: 1. Data cleaning  (see README.md for run order)
#
# Inputs : GA_SC_RSF_Dataset.csv
# Outputs: GA_SC_RSF_Dataset.csv  (same file, with a time_period column added)
#          GA_SC_RSF_Data_Night.csv  (night fixes only)
#
# Data are archived separately; see README.md for the Dryad DOI and
# Expected_Data_Layout.md for the directory structure these paths assume.
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(dplyr)
library(lubridate)
library(readr)
library(suncalc)

# --- Project configuration ----------------------------------------------------
source("Coyote_Config.R")

local_tz     <- "America/New_York"
input_path   <- file.path(data_root, "GA_SC_rural_Coyote_Data", "GA_SC_RSF_Dataset.csv")
output_path  <- input_path                                   # classified, all fixes
night_path   <- file.path(data_root, "GA_SC_rural_Coyote_Data", "RSF_dataset", "GA_SC_RSF_Data_Night.csv")   # night fixes only

df <- read_csv(input_path, show_col_types = FALSE)
cat(sprintf("Loaded %d rows.\n", nrow(df)))

# Local time drives which day's sunrise/sunset applies; UTC drives the comparison
df <- df %>%
  mutate(datetime = as.POSIXct(datetime, format = "%Y-%m-%d %H:%M:%S", tz = local_tz))

if (!"datetime_gmt" %in% names(df)) {
  df <- df %>% mutate(datetime_gmt = with_tz(datetime, "UTC"))
} else {
  df <- df %>%
    mutate(datetime_gmt = as.POSIXct(datetime_gmt, format = "%Y-%m-%d %H:%M:%S", tz = "UTC"))
}

df <- df %>% mutate(local_date = as.Date(datetime, tz = local_tz))

# One sunrise/sunset lookup per unique date and location
sun_input <- df %>%
  select(date = local_date, lat = latitude, lon = longitude) %>%
  distinct()

cat(sprintf("Looking up sunrise/sunset for %d unique date-location combinations...\n",
            nrow(sun_input)))

sun_times <- getSunlightTimes(data = sun_input,
                              keep = c("sunrise", "sunset"),
                              tz   = "UTC")

df <- df %>%
  left_join(sun_times, by = c("local_date" = "date",
                              "latitude"   = "lat",
                              "longitude"  = "lon")) %>%
  mutate(
    time_period = case_when(
      is.na(sunrise) | is.na(sunset)                  ~ NA_character_,
      datetime_gmt >= sunrise & datetime_gmt < sunset ~ "day",
      TRUE                                            ~ "night"
    )
  ) %>%
  select(-local_date, -sunrise, -sunset)

cat("\ntime_period classification:\n")
print(table(df$time_period, useNA = "ifany"))

# Sanity check: night fixes should cluster away from the middle of the day
cat("\nFixes by local hour and time_period:\n")
df %>%
  mutate(hour_local = as.integer(format(datetime, "%H"))) %>%
  count(hour_local, time_period) %>%
  arrange(hour_local) %>%
  print(n = Inf)

# Write datetime as character so it is not silently converted to UTC on save
df <- df %>% mutate(datetime = format(datetime, "%Y-%m-%d %H:%M:%S"))
write_csv(df, output_path)
cat(sprintf("\n%d classified rows written to:\n  %s\n", nrow(df), output_path))

# --- Night-only subset --------------------------------------------------------
df_night <- df %>% filter(time_period == "night")

cat(sprintf("\n%d night fixes (%.1f%% of all fixes) written to:\n  %s\n",
            nrow(df_night), 100 * nrow(df_night) / nrow(df), night_path))
dir.create(dirname(night_path), showWarnings = FALSE, recursive = TRUE)
write_csv(df_night, night_path)
