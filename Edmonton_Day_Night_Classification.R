# =============================================================================
# Edmonton_Day_Night_Classification.R
#
#   Classify fixes as day or night using solar position.
#
# Study area    : Edmonton
# Pipeline stage: 1. Data cleaning  (see README.md for run order)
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

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
input_path  <- file.path(data_root, "Edmonton_Coyote_Data", "Edmonton_RSF_data", "Edmonton_RSF_Data.csv")
output_path <- input_path

df <- read_csv(input_path, show_col_types = FALSE) %>%
  mutate(
    datetime_gmt = as.POSIXct(datetime_gmt, format = "%Y-%m-%d %H:%M:%S", tz = "UTC"),
    datetime     = as.POSIXct(datetime,     format = "%Y-%m-%d %H:%M:%S", tz = "America/Edmonton")
  )

cat(sprintf("Loaded %d rows.\n", nrow(df)))

# Local date drives which day's sunrise/sunset to look up
df <- df %>%
  mutate(local_date = as.Date(datetime, tz = "America/Edmonton"))

# Get sunrise/sunset in UTC for every unique date + location combination
# Using UTC throughout so the comparison is timezone-safe
sun_input <- df %>%
  select(date = local_date, lat = latitude, lon = longitude) %>%
  distinct()

cat(sprintf("Looking up sunrise/sunset for %d unique date-location combinations...\n",
            nrow(sun_input)))

sun_times <- getSunlightTimes(
  data = sun_input,
  keep = c("sunrise", "sunset"),
  tz   = "UTC"
)

# Join sunrise/sunset back and classify using UTC datetime for comparison
df <- df %>%
  left_join(sun_times, by = c("local_date" = "date",
                              "latitude"   = "lat",
                              "longitude"  = "lon")) %>%
  mutate(
    time_period = case_when(
      is.na(sunrise) | is.na(sunset)                          ~ NA_character_,
      datetime_gmt >= sunrise & datetime_gmt < sunset         ~ "day",
      TRUE                                                     ~ "night"
    )
  ) %>%
  select(-local_date, -sunrise, -sunset)

cat("\ntime_period classification:\n")
print(table(df$time_period, useNA = "ifany"))

# Sanity check by local hour
cat("\nMean lux-equivalent check by local hour:\n")
df %>%
  mutate(hour_local = as.integer(format(datetime, "%H"))) %>%
  group_by(hour_local, time_period) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(hour_local) %>%
  print(n = Inf)

# Save — write datetime as character to prevent UTC conversion
df <- df %>%
  mutate(datetime = format(datetime, "%Y-%m-%d %H:%M:%S"))

write_csv(df, output_path)

df_night<- df %>% filter(time_period == "night")
cat(sprintf("\nDone. %d rows saved to:\n  %s\n", nrow(df), output_path))

write_csv(df_night, file.path(data_root, "Edmonton_Coyote_Data", "Edmonton_RSF_data", "Edmonton_RSF_Night_Data.csv"))
