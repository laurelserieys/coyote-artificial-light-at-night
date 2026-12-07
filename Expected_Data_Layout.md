# Expected data layout

The scripts build every path from the roots defined in `Coyote_Config.R`.
Set those roots, then recreate the structure below. The RSF datasets come from the
Dryad archive; the raster layers are not distributed and must be obtained from the
original sources named in the covariate dictionary in `README.md`.

```
<project_root>/                      # Coyote_Config.R: project_root
├── ALAN_Project/                    #   -> data_root
└── Location_Data/                   #   -> location_root

<gis_root>/                          # Coyote_Config.R: gis_root
└── Coyotes/                         #   -> coyote_gis
    ├── Atlanta_Coyotes/
    ├── Chicago_Coyotes/
    ├── Denver_Coyotes/
    ├── Edmonton_Coyotes/
    ├── GA_SC_Coyotes/
    ├── LosAngeles_Coyotes/
    ├── Ohio_Coyotes/
    └── PEC_Coyotes/
```

## Raster files expected per study area

Under `<gis_root>/Coyotes/<Area>_Coyotes/`:

- `Atlanta_Elevation_Slope.tif`
- `Atlanta_NALCMS_2020.tif`
- `Atlanta_NDVI_Annual_Mean_2022_2025.tif`
- `Atlanta_TIGER_Roads.tif`
- `Atlanta_VIIRS_Annual_AvgRad.tif`
- `Atlanta_ZenithBrightness.tif`
- `Chicago_NALCMS_2005_2010_2015_2020.tif`
- `Chicago_NDVI_2000_2024_Annual.tif`
- `Chicago_TIGER_roads_raster.tif`
- `Chicago_VIIRS_Annual_AvgRad.tif`
- `Chicago_zenith_brightness_export.tif`
- `Denver_Elevation_10m.tif`
- `Denver_JRC_Water_Binary_2012_2013.tif`
- `Denver_NALCMS_2010_2015.tif`
- `Denver_NDVI_2012_2013_2014.tif`
- `Denver_Slope_10m.tif`
- `Denver_TIGER_Roads_Raster.tif`
- `Denver_VIIRS_Annual_2013_2015.tif`
- `Denver_WorldAtlas_2015.tif`
- `Edmonton_Annual_Mean_NDVI_2009_2013.tif`
- `Edmonton_Canada_Roads.tif`
- `Edmonton_Elevation_Slope.tif`
- `Edmonton_NALCMS_2010_2015.tif`
- `Edmonton_VIIRS_Annual_2013.tif`
- `Edmonton_WorldAtlas_2015.tif`
- `GA_SC_NALCMS_2015.tif`
- `GA_SC_NDVI_2015_2016_2017.tif`
- `GA_SC_TIGER_2016_Roads.tif`
- `GA_SC_VIIRS_2015_2016_2017.tif`
- `GA_SC_World_Atlas_2015.tif`
- `GA_SC_elevation_slope.tif`
- `LA_Elevation_Slope.tif`
- `LA_NALCMS_2010_2015_2020.tif`
- `LA_NDVI_annual_2012_2025.tif`
- `LA_TIGER_Roads_raster.tif`
- `LA_World_Atlas_2015.tif`
- `LosAngeles_VIIRS_Annual_AvgRad.tif`
- `Ohio_Elevation_SRTM30m.tif`
- `Ohio_LakeErie_Raster.tif`
- `Ohio_NALCMS_2020.tif`
- `Ohio_NDVI_2024_2025.tif`
- `Ohio_Slope_SRTM30m.tif`
- `Ohio_TIGER_Roads_Raster.tif`
- `Ohio_VIIRS_Annual_AvgRad.tif`
- `Ohio_World_Atlas_zenith_brightness.tif`
- `PEC_NALCMS_2010.tif`
- `PEC_NDVI_2010_2013.tif`
- `PEC_Roads_Raster_32618.tif`
- `PEC_VIIRS_Annual_AvgRad_2013.tif`
- `PEC_WorldAtlas.tif`
- `PrinceEdward_Elevation_Slope.tif`
- `lake_michigan_mask.tif`

## Directories referenced under `data_root`

- `ALAN_plots_figures/`
- `Atlanta_Coyote_Data/`
- `Chicago_Coyote_Data/`
- `Coyote_RSF_Rdata_Files/`
- `Denver_Coyote_Data/`
- `Edmonton_Coyote_Data/`
- `GA_SC_rural_Coyote_Data/`
- `Los_Angeles_Coyote_Data/`
- `Ohio_Coyote_Data/`
- `Prince_Edward_Data/`

---

Generated from the `file.path()` calls in the scripts in this repository.

Author: Laurel Serieys
Assistance with code refactoring: Anthropic's Claude
