# =============================================================================
# Title:    Selecting a topographic covariate (elevation vs. slope) for RSF models
# Author:   Laurel Serieys
# Contact:  lekserieys@gmail.com
#
# Description:
#   Compares univariate mixed-effects logistic regression (resource selection
#   function) models containing either scaled elevation or scaled slope, and
#   ranks them by BIC to determine which topographic covariate to include in the
#   full models. Each study area has its own unique data file.
#
# Required data (rsf_data_all) columns:
#   use            0/1 response (1 = used, 0 = available)
#   elevation_scl  elevation, centered and scaled
#   slope_scl      slope, centered and scaled
#   id             individual animal ID
#   year_f         year (factor)
#   weight         weight for available points
# =============================================================================

# Load packages
library(glmmTMB)
library(MuMIn)

# Load data: Each study area has a unique file with rsf data
rsf_data <- read.csv("data/rsf_data.csv")

# -----------------------------------------------------------------------------
# All study areas except Los Angeles
# Random effect: individual ID
# -----------------------------------------------------------------------------

elevation <- glmmTMB(use ~ elevation_scl + (1 | id),
                     data      = rsf_data,
                     family    = binomial,
                     weights   = weight,
                     na.action = na.fail)

slope <- glmmTMB(use ~ slope_scl + (1 | id),
                 data      = rsf_data,
                 family    = binomial,
                 weights   = weight,
                 na.action = na.fail)

# Rank models by BIC (lower BIC = better supported)
model.sel(elevation, slope, rank = BIC)


# -----------------------------------------------------------------------------
# Los Angeles
# Random effects: individual ID and year
# year included as a random effect for this model and not others because >10 years of data (unlike other data sets)
# -----------------------------------------------------------------------------

elevation <- glmmTMB(use ~ elevation_scl + (1 | id) + (1 | year_f),
                        data      = rsf_data,
                        family    = binomial,
                        weights   = weight,
                        na.action = na.fail)

slope <- glmmTMB(use ~ slope_scl + (1 | id) + (1 | year_f),
                    data      = rsf_data,
                    family    = binomial,
                    weights   = weight,
                    na.action = na.fail)

# Rank models by BIC (lower BIC = better supported)
model.sel(elevation, slope, rank = BIC)