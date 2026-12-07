# =============================================================================
# Atlanta_Models_Adult.R
#
#   Fit the candidate RSF models (glmmTMB, binomial, weighted, with a random
#   intercept for individual) and rank them by BIC.
#
# Study area    : Atlanta
# Pipeline stage: 5. Model fitting  (see README.md for run order)
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(MuMIn)
library(tidyverse)
library(splines)
library(glmmTMB)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")

# Fitted model objects are written here. The figure and validation scripts
# load them from this same location.
rdata_dir <- file.path(data_root, "Coyote_RSF_Rdata_Files", "Atlanta")
dir.create(rdata_dir, recursive = TRUE, showWarnings = FALSE)

# --- Load Data ---
rsf_data_all <- read.csv(file.path(data_root, "Atlanta_Coyote_Data", "Atlanta_RSF_data", "Atlanta_Coyote_RSF_Dataset_Night.csv"))


rsf_data_all$weight <- ifelse(rsf_data_all$use ==1, 1, 5000)

Atl_adult_rsf_data <- rsf_data_all %>% 
  filter(age_class == "adult") 


# Hypothesis 1: Linear
Atl_adult_hyp1 <- glmmTMB(use ~ avg_radiance_scl + 
                            dist_developed_log_scl +
                            dist_shrub_log_scl +
                            dist_grassland_log_scl +
                            dist_wetland_log_scl +
                            dist_agriculture_log_scl +
                            dist_water_log_scl +
                            ndvi_scl +
                            dist_road_log_scl +
                            zenith_brightness_scl +
                            slope_scl +
                            (1|id), 
                          data = Atl_adult_rsf_data, 
                          family = binomial, 
                          weight = weight, 
                          na.action = na.fail)

# Hypothesis 2: Quadratic
Atl_adult_hyp2 <- glmmTMB(use ~ avg_radiance_scl +
                            I(avg_radiance_scl^2) +
                            dist_developed_log_scl +
                            dist_shrub_log_scl +
                            dist_grassland_log_scl +
                            dist_wetland_log_scl +
                            dist_agriculture_log_scl +
                            dist_road_log_scl +
                            dist_water_log_scl +
                            ndvi_scl +
                            zenith_brightness_scl +
                            slope_scl +
                            (1|id), 
                          data = Atl_adult_rsf_data, 
                          family = binomial, 
                          weight = weight, 
                          na.action = na.fail)

# Hypothesis 3: Spline
#Spline with 4 knots, df = 3
Atl_adult_hyp3 <- glmmTMB(use ~ ns(avg_radiance_scl, df = 3) + 
                            dist_developed_log_scl +
                            dist_shrub_log_scl +
                            dist_grassland_log_scl +
                            dist_wetland_log_scl +
                            dist_water_log_scl +
                            dist_agriculture_log_scl +
                            dist_road_log_scl +
                            ndvi_scl +
                            zenith_brightness_scl +
                            slope_scl +
                            (1|id), 
                          data = Atl_adult_rsf_data, 
                          family = binomial, 
                          weight = weight, 
                          na.action = na.fail)
#Spline with 3 knots, df = 2
Atl_adult_hyp3.2 <- glmmTMB(use ~ ns(avg_radiance_scl, df = 2) +
                              dist_developed_log_scl +
                              dist_shrub_log_scl +
                              dist_grassland_log_scl +
                              dist_wetland_log_scl +
                              dist_water_log_scl +
                              dist_road_log_scl +
                              dist_agriculture_log_scl +
                              ndvi_scl +
                              zenith_brightness_scl +
                              slope_scl +
                              (1|id), 
                            data = Atl_adult_rsf_data, 
                            family = binomial, 
                            weight = weight, 
                            na.action = na.fail)

model.sel(Atl_adult_hyp1, Atl_adult_hyp2,Atl_adult_hyp3,Atl_adult_hyp3.2, rank=BIC)

save(Atl_adult_hyp1, Atl_adult_hyp2,Atl_adult_hyp3,Atl_adult_hyp3.2, Atl_adult_rsf_data, rsf_data_all, file = file.path(rdata_dir, "Atlanta_Adult_Hypotheses.rdata"))

save(Atl_adult_hyp3, Atl_adult_rsf_data, rsf_data_all, file = file.path(rdata_dir, "Atlanta_Adult_Hyp3.rdata"))

# Extract coefficients from the model
coef_table <- summary(Atl_adult_hyp3)$coefficients$cond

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
write.csv(results, "Atlanta_Adult_Hyp3.csv", row.names = FALSE)
