# =============================================================================
# PEC_Models_Adult.R
#
#   Fit the candidate RSF models (glmmTMB, binomial, weighted, with a random
#   intercept for individual) and rank them by BIC.
#
# Study area    : PEC
# Pipeline stage: 5. Model fitting  (see README.md for run order)
#
# Data are archived separately; see README.md for the Dryad DOI and
# Expected_Data_Layout.md for the directory structure these paths assume.
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(MuMIn)
library(tidyverse)
library(glmmTMB)
library(splines)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
rsf_data_all<- read.csv(file.path(data_root, "Prince_Edward_Data", "PEC_RSF_data", "PEC_RSF_Night_Data.csv")) 

rsf_data_all$weight<- ifelse(rsf_data_all$use ==1, 1, 5000)

PEC_adult_rsf_data <- rsf_data_all %>%
  filter(age_class == "adult") 

##### PEC NIGHT TOPMOD ADULTS
# Hypothesis 1: Coyotes linearly select for or avoid nighttime light
PEC_adult_hyp1 <- glmmTMB(use ~ avg_radiance_scl +
                            dist_developed_log_scl +
                            dist_forest_log_scl +
                            dist_shrub_log_scl +
                            dist_grassland_log_scl +
                            dist_wetland_log_scl +
                            dist_agriculture_log_scl +
                            dist_water_log_scl +
                            ndvi_scl +
                            elevation_scl +
                            (1|id), 
                          data = PEC_adult_rsf_data, 
                          family = binomial, 
                          weight = weight, 
                          na.action = na.fail)

# Hypothesis 2: Coyotes exhibit a unimodal relationship with nighttime lights
PEC_adult_hyp2 <- glmmTMB(use ~ avg_radiance_scl +
                            I(avg_radiance_scl^2) +
                            dist_developed_log_scl +
                            dist_forest_log_scl +
                            dist_shrub_log_scl +
                            dist_grassland_log_scl +
                            dist_wetland_log_scl +
                            dist_agriculture_log_scl +
                            dist_water_log_scl +
                            ndvi_scl +
                            elevation_scl +
                            (1|id), 
                          data = PEC_adult_rsf_data, 
                          family = binomial, 
                          weight = weight, 
                          na.action = na.fail)

# Hypothesis 3: Coyotes are indifferent to the "natural" range of night time light, defined as the range of moonlight from 0 - ~25 nW/cm2/sr, but avoid very bright lights in a non-linear fashion
#"Coyotes exhibit an intermediate optimum in ALAN selection, preferring locations with low artificial radiance levels (~5–15 nW/cm²/sr) consistent with the upper range of natural lunar illumination, while avoiding both near-complete darkness and elevated urban lighting — consistent with a crepuscular/nocturnal predator optimizing low-light foraging conditions without incurring the predation-detection or human-exposure costs of brightly lit urban areas."
PEC_adult_hyp3 <- glmmTMB(use ~ ns(avg_radiance_scl, df = 3) +
                            dist_developed_log_scl +
                            dist_forest_log_scl +
                            dist_shrub_log_scl +
                            dist_grassland_log_scl +
                            dist_wetland_log_scl +
                            dist_agriculture_log_scl +
                            dist_water_log_scl +
                            ndvi_scl +
                            elevation_scl +
                            (1|id), 
                          data = PEC_adult_rsf_data, 
                          family = binomial, 
                          weight = weight, 
                          na.action = na.fail)

PEC_adult_hyp3.2 <- glmmTMB(use ~ ns(avg_radiance_scl, df = 2) +
                              dist_developed_log_scl +
                              dist_forest_log_scl +
                              dist_shrub_log_scl +
                              dist_grassland_log_scl +
                              dist_wetland_log_scl +
                              dist_agriculture_log_scl +
                              dist_water_log_scl +
                              ndvi_scl +
                              elevation_scl +
                              (1|id),  
                            data = PEC_adult_rsf_data, 
                            family = binomial, 
                            weight = weight, 
                            na.action = na.fail)


model.sel(PEC_adult_hyp1, PEC_adult_hyp2, PEC_adult_hyp3, PEC_adult_hyp3.2, rank=BIC)

save(PEC_adult_hyp1, PEC_adult_hyp2, PEC_adult_hyp3, PEC_adult_hyp3.2, PEC_adult_rsf_data, rsf_data_all, file = "PEC_Adult_Hypotheses.rdata")

save( PEC_adult_hyp3.2, PEC_adult_rsf_data, rsf_data_all, file = "PEC_Adult_Hyp3.2.rdata")


df_vif<- rsf_data_all %>% dplyr::select(dist_developed_log_scl, 
                                        dist_forest_log_scl,
                                        dist_shrub_log_scl,
                                        dist_grassland_log_scl,
                                        dist_wetland_log_scl,
                                        dist_water_log_scl,
                                        dist_agriculture_scl,  
                                        avg_radiance_scl,
                                        elevation_scl,
                                        ndvi_scl) %>% as.data.frame()

usdm::vif(df_vif)


# Extract coefficients from the model
coef_table <- summary(PEC_adult_hyp3.2)$coefficients$cond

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
write.csv(results, "PEC_Adult_Night_Hyp3.2.csv", row.names = FALSE)
