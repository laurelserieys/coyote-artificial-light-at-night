# =============================================================================
# Chicago_Reassign_Age_Class.R
#
#   Assigns an age class to every VHF location from the age class recorded at
#   first capture, advancing each individual at successive 1 May boundaries:
#
#     captured as pup       -> pup until the first 1 May after capture,
#                              subadult for the following year,
#                              adult thereafter
#     captured as subadult  -> subadult until the first 1 May after capture,
#                              adult thereafter
#
#   The first 1 May after capture is 1 May of the capture year when the animal
#   was caught before May, and 1 May of the following year otherwise.
#   Individuals first recorded as adults are left unchanged.
#
#   Because age class can change within an individual's tracking history, a
#   suffix is appended to the identifier (_p pup, _s subadult, _a adult) so
#   each animal-by-age-class combination is analysed as its own unit.
#
# Study area    : Chicago
# Pipeline stage: 1. Data cleaning  (see README.md for run order)
#
# Inputs : Coyote_VHF_UTMS_Min100locs.csv   (VHF locations)
#          Coyote_CaptureForm.csv          (capture records)
# Outputs: Coyote_VHF_UTMS_Min100locs_AGED.csv
#          Coyote_VHF_UTMS_Min100locs_AGED_Suffixed.csv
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

# --- Project configuration ----------------------------------------------------
source("Coyote_Config.R")

vhf_in_path     <- file.path(location_root, "Coyote_VHF_UTMS_Min100locs.csv")
capture_path    <- file.path(project_root,  "Coyote_CaptureForm.csv")
vhf_out_path    <- file.path(location_root, "Coyote_VHF_UTMS_Min100locs_AGED.csv")
suffix_out_path <- file.path(location_root, "Coyote_VHF_UTMS_Min100locs_AGED_Suffixed.csv")

# --- Load ---------------------------------------------------------------------
vhf     <- read.csv(vhf_in_path)  %>% rename(coyote_id = id)
capture <- read.csv(capture_path) %>% rename(coyote_id = id)

vhf$vhf_date  <- as.Date(vhf$vhf_date)
capture$date  <- ymd(capture$date)          # capture dates are ISO (YYYY-MM-DD)
original_age  <- vhf$age_class

# Unmarked animals share id == 0 and would otherwise be pooled into one individual
n_id0 <- sum(capture$coyote_id == 0, na.rm = TRUE)
if (n_id0 > 0) warning(n_id0, " capture rows have id == 0; exclude or correct them first.")

# --- Age class and 1 May boundaries at first capture --------------------------
first_capture <- capture %>%
  group_by(coyote_id) %>%
  summarise(first_capture_date = min(date, na.rm = TRUE),
            first_age          = tolower(age_class[which.min(date)]),
            .groups = "drop") %>%
  filter(first_age %in% c("pup", "subadult"), !is.na(first_capture_date)) %>%
  mutate(first_may1  = ymd(paste0(year(first_capture_date) +
                                    if_else(month(first_capture_date) < 5, 0, 1), "-05-01")),
         second_may1 = first_may1 + years(1))

# --- Reassign -----------------------------------------------------------------
vhf <- vhf %>%
  left_join(first_capture, by = "coyote_id") %>%
  mutate(
    reassigned = case_when(
      is.na(vhf_date) | is.na(first_may1)                 ~ NA_character_,
      first_age == "pup"      & vhf_date <  first_may1    ~ "pup",
      first_age == "pup"      & vhf_date <  second_may1   ~ "subadult",
      first_age == "pup"                                  ~ "adult",
      first_age == "subadult" & vhf_date <  first_may1    ~ "subadult",
      first_age == "subadult"                             ~ "adult",
      TRUE                                                ~ NA_character_),
    age_class = tolower(coalesce(reassigned, age_class))) %>%
  select(-reassigned, -first_capture_date, -first_age, -first_may1, -second_may1)

# --- Append age class suffix to the identifier --------------------------------
vhf <- vhf %>%
  mutate(age_suffix     = recode(age_class, pup = "_p", subadult = "_s", adult = "_a",
                                 .default = ""),
         id_with_suffix = paste0(coyote_id, age_suffix))

# --- Report and write ---------------------------------------------------------
cat("Age class before reassignment:\n"); print(table(original_age,  useNA = "ifany"))
cat("\nAge class after reassignment:\n"); print(table(vhf$age_class, useNA = "ifany"))
cat("\nIndividuals:", length(unique(vhf$coyote_id)),
    "| individual-by-age-class units:", length(unique(vhf$id_with_suffix)), "\n")

write.csv(vhf %>% select(-age_suffix, -id_with_suffix), vhf_out_path,    row.names = FALSE)
write.csv(vhf,                                          suffix_out_path, row.names = FALSE)
