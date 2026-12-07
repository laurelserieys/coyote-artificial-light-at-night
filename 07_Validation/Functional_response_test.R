# =============================================================================
# Functional_response_test.R
#
#   Tests whether coyote selection for artificial light at night varies with
#   the light available to each population (a functional response in habitat
#   selection).
#
#   Two complementary approaches, each run for adults and subadults:
#     1. Single-stage: one pooled mixed model across all eight study areas,
#        with an avg_radiance_scl x mean_radiance_scl interaction. A non-zero
#        interaction indicates the strength of selection for radiance depends
#        on how much radiance is available.
#     2. Two-stage: extract each study area's radiance slope from its own
#        selected RSF model, then regress those eight slopes on mean available
#        radiance, weighted by the precision of each slope (1 / SE^2).
#
# Pipeline stage: post hoc test, run after the <Area>_Models_*.R scripts
#   (see README.md for run order)
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(tidyverse)
library(glmmTMB)
library(emmeans)
library(ggrepel)

# --- Project configuration ----------------------------------------------------
source("Coyote_Config.R")


# =============================================================================
# Data
# =============================================================================
# The merged dataset stacks the eight study-area night RSF datasets into one
# table. It is night-only; study_area is coded Atlanta, Chicago, Denver,
# Edmonton, GA_SC, LA, Ohio, PEC and age_class is adult or subadult.
#
# Columns used here:
#   avg_radiance        raw VIIRS radiance at the point (nW/cm2/sr)
#   avg_radiance_scl    radiance centred and scaled WITHIN study area
#   mean_radiance_scl   study-area mean radiance, scaled ACROSS study areas
#                        (the availability term in the interaction)

dat <- read.csv(file.path(data_root, "RSF_Data_Files_Directory",
                          "Coyote_ALAN_merged_dataset.csv"))

# Used/available weighting, matching the per-area RSF models
dat$weight <- ifelse(dat$use == 1, 1, 5000)

dat_adult <- dat %>% filter(age_class == "adult")
dat_sub   <- dat %>% filter(age_class == "subadult")


# =============================================================================
# APPROACH 1: single-stage pooled model
# =============================================================================
# NOTE: these two models are fitted UNWEIGHTED, as in the original analysis.
# To weight them as the per-area RSFs are weighted, uncomment the weights
# argument in each call below.

fr_pooled_adult <- glmmTMB(
  use ~ avg_radiance_scl * mean_radiance_scl +
    dist_developed_log_scl +
    dist_water_log_scl +
    ndvi_scl +
    (1 | study_area) + (1 + avg_radiance_scl || study_area:id),
  family = binomial,
  data   = dat_adult
  # , weights = weight
)

fr_pooled_subadult <- glmmTMB(
  use ~ avg_radiance_scl * mean_radiance_scl +
    dist_developed_log_scl +
    dist_water_log_scl +
    ndvi_scl +
    (1 | study_area) + (1 + avg_radiance_scl || study_area:id),
  family = binomial,
  data   = dat_sub
  # , weights = weight
)

summary(fr_pooled_adult)
summary(fr_pooled_subadult)


# =============================================================================
# APPROACH 2: two-stage slope regression
# =============================================================================

# --- Load the selected model for each study area and age class ----------------
# These are the models written by the <Area>_Models_Adult.R and
# <Area>_Models_Subadult.R scripts. The hypothesis number differs by area
# because model selection (BIC) chose different models.

rdata_dir <- file.path(data_root, "Coyote_RSF_Rdata_Files")

load(file.path(rdata_dir, "Atlanta",    "Atlanta_Adult_Hyp3.rdata"))
load(file.path(rdata_dir, "Chicago",    "Chicago_Adult_Hyp3.rdata"))
load(file.path(rdata_dir, "Denver",     "Denver_Adult_Hyp3.rdata"))
load(file.path(rdata_dir, "Edmonton",   "Edmonton_Adult_Hyp3.rdata"))
load(file.path(rdata_dir, "GA_SC",      "GA_SC_Adult_Hyp3.rdata"))
load(file.path(rdata_dir, "LosAngeles", "Los_Angeles_Adult_Hyp3.rdata"))
load(file.path(rdata_dir, "Ohio",       "Ohio_Adult_Hyp1.rdata"))
load(file.path(rdata_dir, "PEC",        "PEC_Adult_Hyp3.2.rdata"))

load(file.path(rdata_dir, "Atlanta",    "Atlanta_Subadult_Hyp3.rdata"))
load(file.path(rdata_dir, "Chicago",    "Chicago_Subadult_Hyp2.rdata"))
load(file.path(rdata_dir, "Denver",     "Denver_Subadult_Hyp3.rdata"))
load(file.path(rdata_dir, "Edmonton",   "Edmonton_Subadult_Hyp3.rdata"))
load(file.path(rdata_dir, "GA_SC",      "GA_SC_Subadult_Hyp3.rdata"))
load(file.path(rdata_dir, "LosAngeles", "Los_Angeles_Subadult_Hyp2.rdata"))
load(file.path(rdata_dir, "Ohio",       "Ohio_Subadult_Hyp3.2.rdata"))
load(file.path(rdata_dir, "PEC",        "PEC_Subadult_Hyp3.rdata"))


# --- Study area naming --------------------------------------------------------
# Model objects use short site prefixes; the dataset uses longer study_area
# codes. These two maps translate between them and give plot labels.

site_code_map <- c(                    # study_area in the data -> model prefix
  "Atlanta"  = "Atl",
  "Chicago"  = "Chicago",
  "Denver"   = "Denv",
  "Edmonton" = "Ed",
  "GA_SC"    = "GA_SC",
  "LA"       = "LA",
  "Ohio"     = "OH",
  "PEC"      = "PEC"
)

site_labels <- c(                      # model prefix -> label for plots
  Atl     = "Atlanta",
  Chicago = "Chicago",
  Denv    = "Denver",
  Ed      = "Edmonton",
  GA_SC   = "GA-SC",
  LA      = "Los Angeles",
  OH      = "Ohio",
  PEC     = "Prince Edward County"
)


#' Two-stage functional response test for one age class
#'
#' Step 1 pulls each study area's slope for avg_radiance_scl out of that area's
#' own selected RSF model, evaluated at the area's mean available radiance.
#' Step 2 regresses those eight slopes on mean available radiance (raw, then
#' scaled across areas), weighted by slope precision.
#'
#' avg_radiance_scl is centred WITHIN study area, so it carries no between-area
#' signal and cannot serve as the availability predictor. The raw avg_radiance
#' column is used for that instead.
#'
#' NOTE ON SPLINE MODELS: all the selected models except Ohio adult (hyp1) fit
#' radiance as a natural spline, so emtrends returns the LOCAL slope of the
#' response curve at ref_scl, not a single global slope. That local slope is
#' the quantity of interest here - selection strength at the light level the
#' animals actually encounter - but it does depend on where ref_scl falls, and
#' it is not comparable to a linear coefficient without that caveat.
#'
#' @param dat_age   rows of the merged dataset for one age class
#' @param model_names character vector of the eight fitted model object names
#' @param age_label  "Adult" or "Subadult", used in the plot title
#' @return list with the slope table, the fitted second-stage lm, and the plot
functional_response <- function(dat_age, model_names, age_label) {

  age_pattern <- paste0("_", tolower(age_label), "_hyp.*$")
  site        <- sub(age_pattern, "", model_names)

  if (any(!site %in% names(site_labels))) {
    stop("Unrecognised site prefix in: ",
         paste(model_names[!site %in% names(site_labels)], collapse = ", "))
  }

  # --- Availability per study area, from available points only ---------------
  #   ref_scl           where to evaluate each model's slope, on the scale that
  #                      model was fitted on
  #   mean_radiance_raw between-area availability predictor for step 2
  area_avail_raw <- dat_age %>%
    filter(use == 0) %>%
    group_by(study_area) %>%
    summarise(
      ref_scl           = mean(avg_radiance_scl, na.rm = TRUE),
      mean_radiance_raw = mean(avg_radiance,     na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(site = site_code_map[study_area])

  area_avail <- data.frame(model_name = model_names, site = site) %>%
    left_join(area_avail_raw %>% select(site, ref_scl, mean_radiance_raw),
              by = "site")

  if (anyNA(area_avail$ref_scl) || anyNA(area_avail$mean_radiance_raw)) {
    stop("No availability values for: ",
         paste(area_avail$model_name[is.na(area_avail$ref_scl)], collapse = ", "))
  }

  # --- Step 1: slope and SE for avg_radiance_scl in each area ----------------
  slopes_df <- lapply(model_names, function(nm) {
    mod     <- get(nm)
    this    <- area_avail[area_avail$model_name == nm, ]

    et_df <- as.data.frame(summary(
      emtrends(mod, var = "avg_radiance_scl",
               at = list(avg_radiance_scl = this$ref_scl))
    ))

    data.frame(
      model_name        = nm,
      site              = this$site,
      mean_radiance_raw = this$mean_radiance_raw,
      slope             = et_df$avg_radiance_scl.trend,
      se                = et_df$SE
    )
  }) %>%
    bind_rows() %>%
    mutate(site_full = site_labels[site])

  # --- Step 2: scale availability across the eight areas ---------------------
  # This avail_radiance_scl is scaled across the 8 areas and is NOT the
  # per-row mean_radiance_scl column of the merged dataset.
  slopes_df <- slopes_df %>%
    mutate(
      avail_radiance_scl = as.numeric(scale(mean_radiance_raw)),
      weight             = 1 / se^2
    )

  # --- Step 3: precision-weighted second-stage regression --------------------
  fit <- lm(slope ~ avail_radiance_scl, data = slopes_df, weights = weight)

  # --- Plot ------------------------------------------------------------------
  p <- ggplot(slopes_df, aes(x = avail_radiance_scl, y = slope)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_smooth(method = "lm", formula = y ~ x, mapping = aes(weight = weight),
                color = "steelblue", fill = "steelblue", alpha = 0.15) +
    geom_errorbar(aes(ymin = slope - se, ymax = slope + se),
                  width = 0, color = "grey40") +
    geom_point(aes(size = weight), color = "darkorange") +
    geom_text_repel(aes(label = site_full), size = 3.5, max.overlaps = 20) +
    scale_size_continuous(name = "Precision\n(1/SE\u00b2)", range = c(2, 8)) +
    labs(
      x     = "Mean available radiance (scaled across study areas)",
      y     = "Study area slope: selection for avg_radiance_scl",
      title = paste0(age_label,
                     " functional response: selection slope vs. radiance availability")
    ) +
    theme_minimal(base_size = 13) +
    theme(legend.position = "right")

  list(slopes = slopes_df, fit = fit, plot = p)
}


# --- Adults -------------------------------------------------------------------

adult_models <- c(
  "Atl_adult_hyp3",       # Atlanta
  "Chicago_adult_hyp3",   # Chicago
  "Denv_adult_hyp3",      # Denver
  "Ed_adult_hyp3",        # Edmonton
  "GA_SC_adult_hyp3",     # GA-SC
  "LA_adult_hyp3",        # Los Angeles
  "OH_adult_hyp1",        # Ohio
  "PEC_adult_hyp3.2"      # Prince Edward County
)

fr_adult <- functional_response(dat_adult, adult_models, "Adult")

fr_adult$slopes
summary(fr_adult$fit)
fr_adult$plot

ggsave("Adult_Functional_Response_Plot.pdf", fr_adult$plot,
       width = 8, height = 5.5, device = "pdf")
ggsave("Adult_Functional_Response_Plot.png", fr_adult$plot,
       width = 8, height = 5.5, device = "png", dpi = 300, bg = "white")


# --- Subadults ----------------------------------------------------------------

subadult_models <- c(
  "Atl_subadult_hyp3",      # Atlanta
  "Chicago_subadult_hyp2",  # Chicago
  "Denv_subadult_hyp3",     # Denver
  "Ed_subadult_hyp3",       # Edmonton
  "GA_SC_subadult_hyp3",    # GA-SC
  "LA_subadult_hyp2",       # Los Angeles
  "OH_subadult_hyp3.2",     # Ohio
  "PEC_subadult_hyp3"       # Prince Edward County
)

fr_subadult <- functional_response(dat_sub, subadult_models, "Subadult")

fr_subadult$slopes
summary(fr_subadult$fit)
fr_subadult$plot

ggsave("Subadult_Functional_Response_Plot.pdf", fr_subadult$plot,
       width = 8, height = 5.5, device = "pdf")
ggsave("Subadult_Functional_Response_Plot.png", fr_subadult$plot,
       width = 8, height = 5.5, device = "png", dpi = 300, bg = "white")
