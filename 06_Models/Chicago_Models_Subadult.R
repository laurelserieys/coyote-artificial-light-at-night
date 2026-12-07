# =============================================================================
# Chicago_Models_Subadult.R
#
#   Fit the candidate RSF models (glmmTMB, binomial, weighted, with a random
#   intercept for individual) and rank them by BIC.
#
# Study area    : Chicago
# Pipeline stage: 5. Model fitting  (see README.md for run order)
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(glmmTMB)
library(MuMIn)
library(tidyr)
library(tidyverse)
library(splines)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")

# Fitted model objects are written here. The figure and validation scripts
# load them from this same location.
rdata_dir <- file.path(data_root, "Coyote_RSF_Rdata_Files", "Chicago")
dir.create(rdata_dir, recursive = TRUE, showWarnings = FALSE)
rsf_data_all <- read.csv(file.path(data_root, "Chicago_Coyote_Data", "Chicago_RSF_data", "Chicago_RSF_Night_Data.csv"))

rsf_data_all$year_f <- factor(rsf_data_all$year)
rsf_data_all$weight <- ifelse(rsf_data_all$use ==1, 1, 5000)

unique(rsf_data_all$time_period)


Chicago_subadult_rsf_data <- rsf_data_all %>% 
  filter(age_class == "subadult") 

Chicago_subadult_rsf_data <- rsf_data_all %>% 
  filter(age_class == "subadult", year > 2012)

length(unique(Chicago_subadult_rsf_data$id))

# Hypothesis 1: Linear
Chicago_subadult_hyp1 <- glmmTMB(use ~ avg_radiance_scl +
                                   dist_developed_log_scl +
                                   dist_wetland_log_scl +
                                   dist_water_log_scl +
                                   ndvi_scl +
                                   dist_road_log_scl +
                                   (1|year) + 
                                   (1|id), 
                              data = Chicago_subadult_rsf_data, 
                              family = binomial, 
                              weight = weight, 
                              na.action = na.fail)

# Hypothesis 2: Quadratic
Chicago_subadult_hyp2 <- glmmTMB(use ~ avg_radiance_scl +
                                   I(avg_radiance_scl^2) +
                                   dist_developed_log_scl +
                                   dist_wetland_log_scl +
                                   dist_water_log_scl +
                                   ndvi_scl +
                                   dist_road_log_scl +
                                   (1|year) +
                                   (1|id), 
                              data = Chicago_subadult_rsf_data, 
                              family = binomial, 
                              weight = weight, 
                              na.action = na.fail)

# Hypothesis 3: Spline


#Spline with 4 knots, df = 3
Chicago_subadult_hyp3 <- glmmTMB(use ~ ns(avg_radiance_scl, df = 3) +
                                  dist_developed_log_scl +
                                  dist_wetland_log_scl +
                                  dist_water_log_scl +
                                  ndvi_scl +
                                  dist_road_log_scl +
                                  (1|year) +
                                  (1|id),
                             data = Chicago_subadult_rsf_data, 
                             family = binomial, 
                             weight = weight, 
                             na.action = na.fail)


#Spline with 3 knots, df = 2
Chicago_subadult_hyp3.2 <- glmmTMB(use ~ ns(avg_radiance_scl, df = 2) +
                                    dist_developed_log_scl +
                                    dist_wetland_log_scl +
                                    dist_water_log_scl +
                                    ndvi_scl +
                                    dist_road_log_scl +
                                    (1|year) +
                                    (1|id),
                               data = Chicago_subadult_rsf_data, 
                               family = binomial, 
                               weight = weight, 
                               na.action = na.fail)


model.sel(Chicago_subadult_hyp1, Chicago_subadult_hyp2, Chicago_subadult_hyp3,Chicago_subadult_hyp3.2, rank=BIC)


save(Chicago_subadult_hyp1, Chicago_subadult_hyp2, Chicago_subadult_hyp3,Chicago_subadult_hyp3.2, Chicago_subadult_rsf_data, rsf_data_all, file = file.path(rdata_dir, "Chicago_Subadult_Hypotheses.rdata"))

save(Chicago_subadult_hyp2, Chicago_subadult_rsf_data, rsf_data_all, file = file.path(rdata_dir, "Chicago_Subadult_Hyp2.rdata"))

##### saving tables


# Extract coefficients from the model
coef_table <- summary(Chicago_subadult_hyp2)$coefficients$cond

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
write.csv(results, "Chicago_Subadult_Hyp2.csv", row.names = FALSE)
