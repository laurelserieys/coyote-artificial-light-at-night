# Coyote responses to artificial light at night

R code for a comparative analysis of coyote (*Canis latrans*) resource selection in
relation to artificial light at night (ALAN) across eight North American study areas,
spanning an urban-to-rural gradient.

Study areas: Atlanta GA, Chicago IL, Denver CO, Edmonton AB, Georgia–South Carolina
(GA-SC, rural), Los Angeles CA, Ohio (rural), and Prince Edward County ON (PEC, rural).

## Citation

> Serieys, L. *et al.* Coyote responses to artificial light at night across an
> urban-to-rural gradient. *(manuscript under review)*

Please cite the paper if you use this code. The archived release carries its own DOI
(see **Data and code availability** below).

## What is and is not in this repository

This repository contains **code only**. The GPS telemetry, home ranges, covariate
rasters and RSF datasets are archived separately — some individual files exceed 500 MB,
and the full project tree is roughly 48 GB.

The scripts are syntax-checked but have **not been executed end to end as part of
preparing this repository**, because doing so requires the full external dataset.
See `parse_check_results.csv` in the repository history for the check that was run.

## Getting started

1. Obtain the data archive (see **Data and code availability**).
2. Open `Coyote_Config.R` and set the three paths at the top to match your system.
3. Run the scripts in the order given under **Run order**.

Every script begins by sourcing `Coyote_Config.R`; scripts that use shared helpers also
source `Coyote_Functions.R`. **`Coyote_Config.R` is the only file you need to edit.**
There are no absolute paths and no `setwd()` calls anywhere else in the repository.

```r
source("Coyote_Config.R")
source("Coyote_Functions.R")
```

## Repository layout

Filenames lead with the study area, so all files for one area sort together. Run order
is given below rather than encoded in filenames.

| File pattern | Purpose | n |
|---|---|---|
| `Coyote_Config.R` | Machine-specific paths — **edit this** | 1 |
| `Coyote_Functions.R` | Shared helper functions | 1 |
| `Coyote_Kfold_Functions.R` | Cross-validation helpers (adapted from IndRSA) | 1 |
| `<Area>_Home_Ranges.R` | AKDE home ranges (ctmm) and the DOF criterion | 8 |
| `<Area>_Covariate_Extraction.R` | All spatial covariates for that area | 8 |
| `<Area>_RSF_Dataset.R` | Used/available point pairing | 8 |
| `<Area>_Models_Adult.R`, `<Area>_Models_Subadult.R` | RSF model fitting and selection | 17 |
| `<Area>_logRSS_Figure.R` | log-RSS response curves | 8 |
| `<Area>_Forest_Plot.R` | Coefficient forest plots | 8 |
| `Figure1_ALAN_Map.R` | Figure 1 composite map | 1 |
| `Cross_Validation.R` | k-fold cross-validation | 1 |
| `Data_Cleaning_Quality_Control.R` | GPS data cleaning | 1 |

## Run order

1. `Data_Cleaning_Quality_Control.R` — clean and QC the raw GPS fixes
2. `Chicago_Reassign_Age_Class.R` — area-specific preparation (Chicago only)
3. `<Area>_Home_Ranges.R` — AKDE home ranges; applies the DOF criterion
4. `<Area>_RSF_Dataset.R` — build the used/available dataset
5. `<Area>_Day_Night_Classification.R` — classify fixes as day or night
6. `<Area>_Covariate_Extraction.R` — extract, log-transform and scale spatial covariates
7. `<Area>_Models_Adult.R` / `<Area>_Models_Subadult.R` — fit and rank models
8. `Cross_Validation.R`, `Topographic_Model_Selection.R` — validation
9. `<Area>_logRSS_Figure.R`, `<Area>_Forest_Plot.R`, `Figure1_ALAN_Map.R` — figures

## Model structure

Resource selection functions were fitted with `glmmTMB`, binomial family, weighted,
with a random intercept for individual:

```r
glmmTMB(use ~ <covariates> + (1 | id),
        data = <area>_<age>_rsf_data,
        family = binomial, weight = weight, na.action = na.fail)
```

Four candidate models per study area and age class (`hyp1`, `hyp2`, `hyp3`, `hyp3.2`)
were compared with `MuMIn::model.sel(..., rank = BIC)`. ALAN enters either linearly or
as a natural spline, `ns(avg_radiance_scl, df = 2)` or `df = 3`, depending on the model.
66 model formulas across the eight areas are tabulated in `model_specifications.csv`.

## Home range inclusion criterion

Home ranges were estimated with autocorrelated kernel density estimation (`ctmm`).
Individuals whose area estimate had fewer than **15 degrees of freedom** are excluded
from all downstream analyses. This criterion is applied identically in all eight
`<Area>_Home_Ranges.R` scripts, which write two files: `*_DOF15_included.csv` and
`*_DOF15_excluded.csv`, so the exclusion is auditable.

Note on provenance: in the original analysis this filtering was applied manually from
the AKDE summary tables rather than inside the scripts. It has been made explicit here
so that the criterion is reproducible. The AKDE summary files for some areas contain
home ranges estimated for other projects, which are not part of this analysis.

## Covariate dictionary

All covariates are centred and scaled (suffix `_scl`); distance covariates are
log-transformed before scaling (suffix `_log_scl`). A constant of 1 or 0.01, set per area and
covariate at the end of each `<Area>_Covariate_Extraction.R`, is added before the log. ● = used in that area's models.
Covariate sets differ between areas because land-cover classes are not all present
everywhere.

| Variable | Description | Units | Source | Atlanta | Chicago | Denver | Edmonton | GA-SC | Los-Angeles | Ohio | PEC |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `avg_radiance_scl` | VIIRS night-light radiance | nW/cm²/sr | Annual mean VIIRS DNB radiance at the fix location, matched to the nearest available year | ● | ● | ● | ● | ● | ● | ● | ● |
| `dist_developed_log_scl` | Distance to developed land | log(m) | NALCMS developed classes | ● | ● | ● | ● | ● | ● | ● | ● |
| `dist_water_log_scl` | Distance to open water | log(m) | NALCMS water class | ● | ● | ● | ● | ● | ● | ● | ● |
| `dist_wetland_log_scl` | Distance to wetland | log(m) | NALCMS wetland classes | ● | ● | ● | ● | ● | ● | ● | ● |
| `ndvi_scl` | Normalised difference vegetation index | unitless (−1 to 1) | Annual mean NDVI, matched to the nearest available year | ● | ● | ● | ● | ● | ● | ● | ● |
| `dist_agriculture_log_scl` | Distance to agriculture | log(m) | NALCMS cropland classes | ● | · | ● | ● | ● | ● | ● | ● |
| `dist_grassland_log_scl` | Distance to grassland | log(m) | NALCMS grassland classes | ● | · | ● | ● | ● | ● | ● | ● |
| `dist_forest_log_scl` | Distance to forest | log(m) | NALCMS forest classes | · | · | ● | ● | ● | ● | ● | ● |
| `dist_shrub_log_scl` | Distance to shrubland | log(m) | NALCMS shrub classes | ● | · | ● | ● | ● | · | ● | ● |
| `dist_road_log_scl` | Distance to road | log(m) | TIGER (US) or Canadian national road layers | ● | ● | · | ● | · | ● | · | · |
| `elevation_scl` | Elevation | m | Digital elevation model | · | · | ● | · | ● | · | ● | ● |
| `slope_scl` | Slope | degrees | Derived from the digital elevation model | ● | · | ● | ● | · | ● | · | · |
| `zenith_brightness_scl` | Zenith sky brightness | mag/arcsec² | World Atlas of Artificial Night Sky Brightness | ● | · | ● | ● | ● | · | · | · |

## Random seeds

`set.seed(42)` is used in the available-point sampling for Atlanta, Chicago, GA-SC,
Ohio, PEC and Edmonton; Los Angeles uses `set.seed(2026)`. `Denver_RSF_Dataset.R`
draws available points with `sf::st_sample()` and sets no seed, so Denver's available
points are not exactly reproducible.

## Data and code availability

- **Data** — archived in Dryad: `DOI to be added on acceptance`
- **Code** — this repository, archived in Zenodo: `DOI to be added on acceptance`

`Expected_Data_Layout.md` describes the directory structure the scripts assume.

## Licensing

This repository is licensed under the **GNU General Public License v3.0 or later**
(see `LICENSE`).

GPL-3 was chosen rather than a permissive licence because `kfold_rsf()` in
`Coyote_Kfold_Functions.R` is adapted from `kfoldRSF()` in the IndRSA package
(Bastille-Rousseau & Wittemyer 2019), which is itself GPL (>= 3). GPL is a copyleft
licence, so a modified version must be distributed under the same terms; licensing the
whole repository GPL-3 keeps the code consistent with that obligation and with the
original authors' intent.

In practice this means you may use, modify and redistribute this code freely, provided
derivative works are also released under GPL-3 and the original attribution is kept.

## Software

Developed in R (≥ 4.2). The 22 packages called by the scripts in this
repository are:

`MuMIn`, `amt`, `blme`, `broom.mixed`, `callr`, `ctmm`, `doParallel`, `dplyr`, `foreach`, `glmmTMB`, `lme4`, `lubridate`, `patchwork`, `purrr`, `readr`, `rnaturalearth`, `sf`, `splines`, `suncalc`, `terra`, `tidyr`, `tidyverse`

See `Session_Info.txt` for the full list and a place to record `sessionInfo()` output.

## Author

Laurel Serieys.

Code debugging and refactoring assistance was provided by Anthropic's Claude; all
analytical decisions, model specifications and interpretation are the author's.

## Licence

GPL-3.0-or-later — see `LICENSE`.
