# Coyote responses to artificial light at night

R code for a comparative analysis of coyote (*Canis latrans*) resource selection in
relation to artificial light at night (ALAN) across eight North American urban and
rural study areas.

## Abstract

Artificial light at night (ALAN) is an increasingly pervasive anthropogenic sensory
pollutant, yet its effects on large, mobile carnivores, particularly species that
occupy the urban matrix itself rather than its periphery, remain poorly understood.
Coyotes (*Canis latrans*) are among the most behaviorally flexible carnivores in North
America, routinely inhabiting the urban matrix across a broad gradient of urbanization
and ALAN intensity, making them an ideal model system for investigating carnivore
responses to artificial illumination. We examined how ALAN, measured as average upward
radiance, shaped nocturnal habitat selection of coyotes across five urban study areas
(Chicago, Denver, Atlanta, Los Angeles, Edmonton) and three rural ones (Ohio,
Georgia-South Carolina, Prince Edward County) in the United States and Canada. Using
GPS and VHF locations from 381 individuals collected over 18 years, we fit resource
selection functions to test coyote response to ALAN. We tested linear, quadratic, and
spline relationships between ALAN and habitat selection for both adults and subadults
to characterize the form of coyote responses across the radiance gradient. Non-linear
models best described most relationships (15 of 16). Selection for ALAN varied widely
across a broad spectrum across study areas and age classes, with positive, neutral, and
negative selection observed, particularly across urban areas. Coyotes in rural areas
tolerated radiance levels roughly an order of magnitude lower than in urban landscapes.
We found divergent responses between subadults and adults across most study areas.
Adults tended to respond more moderately than subadults, while subadults tended to
respond more strongly in avoidance or selection. However, trends were inconsistent and
were instead site-specific. These results show that urban coyotes generally tolerate
higher ALAN, but responses depend on age class and local landscape light regimes. The
behavioral plasticity underlying coyote success in urban areas extends to one of the
most pervasive sensory pollutants in human-dominated landscapes.

Study areas: Atlanta GA, Chicago IL, Denver CO, Edmonton AB, Georgia–South Carolina
(GA-SC, rural), Los Angeles CA, Ohio (rural), and Prince Edward County ON (PEC, rural).

The GPS telemetry locations are considered sensitive and not publicly available. Non-sensitive data are available on Figshare.

Every script begins by sourcing `Coyote_Config.R`; scripts that use shared helpers also
source `Coyote_Functions.R`. **`Coyote_Config.R` is the only file you need to edit.**
There are no absolute paths and no `setwd()` calls anywhere else in the repository.

```r
source("Coyote_Config.R")
source("Coyote_Functions.R")
```

## Repository layout

Scripts are grouped into numbered folders that follow the run order. Within a folder,
filenames lead with the study area, so all files for one area sort together.

```
coyote-artificial-light-at-night/
├── Coyote_ALAN.Rproj          open this first - it sets the working directory
├── Coyote_Config.R            machine-specific paths - EDIT THIS
├── Coyote_Functions.R         shared helper functions
├── Coyote_Kfold_Functions.R   cross-validation helpers (adapted from IndRSA)
├── 01_Data_Preparation/       2 scripts
├── 02_Home_Ranges/            8 scripts
├── 03_RSF_Datasets/           8 scripts
├── 04_Day_Night/              8 scripts
├── 05_Covariate_Extraction/   8 scripts
├── 06_Models/                17 scripts
├── 07_Validation/             2 scripts
└── 08_Figures/               17 scripts
```

| Folder | File pattern | Purpose | n |
|---|---|---|---|
| *(root)* | `Coyote_Config.R` | Machine-specific paths — **edit this** | 1 |
| *(root)* | `Coyote_Functions.R` | Shared helper functions | 1 |
| *(root)* | `Coyote_Kfold_Functions.R` | Cross-validation helpers (adapted from IndRSA) | 1 |
| `01_Data_Preparation` | `Data_Cleaning_Quality_Control.R` | GPS data cleaning | 1 |
| `01_Data_Preparation` | `Chicago_Reassign_Age_Class.R` | Area-specific age-class preparation | 1 |
| `02_Home_Ranges` | `<Area>_Home_Ranges.R` | AKDE home ranges (ctmm) and the DOF criterion | 8 |
| `03_RSF_Datasets` | `<Area>_RSF_Dataset.R` | Used/available point pairing | 8 |
| `04_Day_Night` | `<Area>_Day_Night_Classification.R` | Day/night classification from solar position | 8 |
| `05_Covariate_Extraction` | `<Area>_Covariate_Extraction.R` | All spatial covariates for that area | 8 |
| `06_Models` | `Topographic_Model_Selection.R` | Topographic covariate screening (excluding Chicago) | 1 |
| `06_Models` | `<Area>_Models_Adult.R`, `<Area>_Models_Subadult.R` | RSF model fitting and selection | 16 |
| `07_Validation` | `Functional_response_test.R` | Functional response in selection for ALAN | 1 |
| `07_Validation` | `Cross_Validation.R` | k-fold cross-validation | 1 |
| `08_Figures` | `<Area>_logRSS_Figure.R` | log-RSS response curves | 8 |
| `08_Figures` | `<Area>_Forest_Plot.R` | Coefficient forest plots | 8 |
| `08_Figures` | `Figure1_ALAN_Map.R` | Figure 1 composite map | 1 |

### Working directory

Every script refers to `Coyote_Config.R` and writes its figures by relative path, so
**all scripts must be run with the working directory set to the repository root**, not
to the subfolder the script lives in. Opening `Coyote_ALAN.Rproj` in RStudio does this
automatically. From a terminal, run `Rscript 06_Models/Atlanta_Models_Adult.R` from the
repository root rather than `cd`-ing into the folder first.

## Run order

1. `Data_Cleaning_Quality_Control.R` — clean and QC the raw GPS fixes
2. `Chicago_Reassign_Age_Class.R` — area-specific preparation (Chicago only)
3. `<Area>_Home_Ranges.R` — AKDE home ranges; applies the DOF criterion
4. `<Area>_RSF_Dataset.R` — build the used/available dataset
5. `<Area>_Day_Night_Classification.R` — classify fixes as day or night
6. `<Area>_Covariate_Extraction.R` — extract, log-transform and scale spatial covariates
7. `Topographic_Model_Selection.R` — fit and rank models (excludes Chicago)
8. `<Area>_Models_Adult.R` / `<Area>_Models_Subadult.R` — fit and rank models
9. `Functional_response_test.R` — model fit
10. `Cross_Validation.R` — validation
11. `<Area>_logRSS_Figure.R`, `<Area>_Forest_Plot.R`, `Figure1_ALAN_Map.R` — figures

## Licensing

This repository is licensed under the **GNU General Public License v3.0 or later**
(see `LICENSE`).

GPL-3 was chosen rather than a permissive licence because `kfold_rsf()` in
`Coyote_Kfold_Functions.R` is adapted from `kfoldRSF()` in the IndRSA package
(Bastille-Rousseau & Wittemyer 2019), which is itself GPL (>= 3). GPL is a copyleft
licence, so a modified version must be distributed under the same terms; licensing the
whole repository GPL-3 keeps the code consistent with that obligation and with the
original authors' intent.

## Author

Laurel Serieys — lekserieys@gmail.com

Code debugging and refactoring assistance was provided by Anthropic's Claude; all
analytical decisions, model specifications and interpretation are the author's.
