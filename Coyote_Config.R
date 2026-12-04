# =============================================================================
# Coyote_Config.R
#
# Machine-specific paths for the coyote artificial light at night (ALAN)
# resource selection analysis.
#
# THIS IS THE ONLY FILE YOU NEED TO EDIT TO RUN THIS CODE.
#
# Set the three roots below to match your system, then source this file at the
# top of any analysis script:
#     source("Coyote_Config.R")
#
# The GPS, home range and RSF data are archived separately (see README.md for
# the Dryad DOI). Expected_Data_Layout.md describes the directory structure
# these roots are expected to contain.
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Edit these three ---------------------------------------------------------

# Coyote working data: GPS fixes, home ranges, RSF datasets, model objects
project_root <- "~/Dropbox/WD_Coyotes"

# Spatial covariate rasters: VIIRS radiance, NALCMS land cover, NDVI, roads,
# elevation, zenith brightness
gis_root <- "~/Dropbox/GIS"

# Where figures and tables produced by these scripts should be written
output_root <- file.path(project_root, "ALAN_Project")


# --- Derived paths (no need to edit) ------------------------------------------

data_root     <- file.path(project_root, "ALAN_Project")
location_root <- file.path(project_root, "Location_Data")
coyote_gis    <- file.path(gis_root, "Coyotes")


#' Per study area GIS directory
#'
#' @param area one of "Atlanta", "Chicago", "Denver", "Edmonton", "GA_SC",
#'   "LosAngeles", "Ohio", "PEC"
#' @return path to that area's raster directory
area_gis_dir <- function(area) file.path(coyote_gis, paste0(area, "_Coyotes"))


# --- Sanity check -------------------------------------------------------------

for (.p in c("project_root", "gis_root")) {
  if (!dir.exists(path.expand(get(.p)))) {
    warning("Coyote_Config.R: ", .p, " does not exist: ", get(.p),
            "\n  Edit Coyote_Config.R to point at your local copy of the data.")
  }
}
rm(.p)
