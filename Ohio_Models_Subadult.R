# =============================================================================
# Ohio_Models_Subadult.R
#
#   Fit the candidate RSF models (glmmTMB, binomial, weighted, with a random
#   intercept for individual) and rank them by BIC.
#
# Study area    : Ohio
# Pipeline stage: 5. Model fitting  (see README.md for run order)
#
# Data are archived separately; see README.md for the Dryad DOI and
# Expected_Data_Layout.md for the directory structure these paths assume.
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(glmmTMB)
library(MuMIn)
library(tidyverse)
library(blme)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
rsf_data_all<- read.csv(file.path(data_root, "Ohio_Coyote_Data", "Ohio_RSF_data", "Ohio_RSF_Night_Data.csv"))

rsf_data_all$weight<- ifelse(rsf_data_all$use ==1, 1, 5000)

OH_subadult_rsf_data <- rsf_data_all %>% 
  filter(age_class=="subadult")


# Hypothesis 1: Coyotes linearly select for or avoid nighttime light
OH_subadult_hyp1 <- glmmTMB(use ~ avg_radiance_scl +
                              dist_developed_log_scl +
                              dist_shrub_log_scl +
                              dist_grassland_log_scl +
                              dist_wetland_log_scl +
                              dist_forest_log_scl +
                              dist_agriculture_log_scl +
                              dist_water_log_scl +
                              ndvi_scl +
                              elevation_scl +
                              (1|id), 
               data = OH_subadult_rsf_data, 
               family = binomial, 
               weight = weight, 
               na.action = na.fail)

# Hypothesis 2: Coyotes exhibit a unimodal relationship with nighttime lights
OH_subadult_hyp2 <- glmmTMB(use ~ avg_radiance_scl +
                              I(avg_radiance_scl^2) +
                              dist_developed_log_scl +
                              dist_shrub_log_scl +
                              dist_grassland_log_scl +
                              dist_wetland_log_scl +
                              dist_forest_log_scl +
                              dist_agriculture_log_scl +
                              dist_water_log_scl +
                              ndvi_scl +
                              elevation_scl +
                              (1|id), 
               data = OH_subadult_rsf_data, 
               family = binomial, 
               weight = weight, 
               na.action = na.fail)


# Hypothesis 3: Coyotes are indifferent to the "natural" range of night time light, defined as the range of moonlight from 0 - ~25 nW/cm2/sr, but avoid very bright lights in a non-linear fashion
#Coyotes in rural landscapes select broadly across the full range of naturally and anthropogenically lit habitat available to them, but exhibit categorical avoidance above a critical radiance threshold (~75–80 nW/cm²/sr), consistent with a hard behavioral boundary at lighting intensities that exceed the natural range of lunar illumination and signal structurally developed, human-dominated environments.

OH_subadult_hyp3 <- glmmTMB(use ~ ns(avg_radiance_scl, df = 3) +
                              dist_developed_log_scl +
                              dist_shrub_log_scl +
                              dist_grassland_log_scl +
                              dist_wetland_log_scl +
                              dist_forest_log_scl +
                              dist_agriculture_log_scl +
                              dist_water_log_scl +
                              ndvi_scl +
                              elevation_scl +
                              (1|id), 
               data = OH_subadult_rsf_data, 
               family = binomial, 
               weight = weight, 
               na.action = na.fail)

OH_subadult_hyp3.2 <- glmmTMB(use ~ ns(avg_radiance_scl, df = 2) + 
                                dist_developed_log_scl +
                                dist_shrub_log_scl +
                                dist_grassland_log_scl +
                                dist_wetland_log_scl +
                                dist_forest_log_scl +
                                dist_agriculture_log_scl +
                                dist_water_log_scl +
                                ndvi_scl +
                                elevation_scl +
                                (1|id), 
                           data = OH_subadult_rsf_data, 
                           family = binomial, 
                           weight = weight, 
                           na.action = na.fail)

model.sel(OH_subadult_hyp1, OH_subadult_hyp2, OH_subadult_hyp3, OH_subadult_hyp3.2, rank=BIC)

save(OH_subadult_hyp1, OH_subadult_hyp2, OH_subadult_hyp3,OH_subadult_hyp3.2, OH_subadult_rsf_data, rsf_data_all,  file = "Ohio_Subadult_Hypotheses_Night.rdata")

save(OH_subadult_hyp3.2,OH_subadult_rsf_data, rsf_data_all,  file = "Ohio_Subadult_Hyp3.2.rdata")


# Extract coefficients from the model
coef_table <- summary(OH_subadult_hyp3.2)$coefficients$cond

# Create a clean data frame
results <- data.frame(
  Covariate  = rownames(coef_table),
  Estimate   = coef_table[, "Estimate"],
  Std_Error  = coef_table[, "Std. Error"],
  Lower_CI   = coef_table[, "Estimate"] - 1.96 * coef_table[, "Std. Error"],
  Upper_CI   = coef_table[, "Estimate"] + 1.96 * coef_table[, "Std. Error"]
)

# Round to 2 decimal places
results[, 2:5] <- round(results[, 2:5], 2)

# Write to csv
write.csv(results, "Ohio_Subadult_Night_Hyp3.2_1023926.csv", row.names = FALSE)
