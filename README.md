# NECC_SeasonalDist

Code and data supporting:

> Allyn AJ, DiFiore BP, Lovas CS, Hermann NT, Furey NB, Mills KE. *Intra-annual distribution dynamics of marine species: seasonal asymmetry in a rapidly warming shelf ecosystem.* Marine Ecology Progress Series (in revision).

The analysis uses NOAA Northeast Fisheries Science Center (NEFSC) spring and fall bottom trawl survey data (1970–2023; 2017, 2020 and spring 2023 excluded) to estimate biomass-weighted seasonal centers of latitude and longitude for 42 species in the Northeast U.S. Shelf Large Marine Ecosystem. It then:

1. fits species-level Bayesian models of spring and fall center-of-latitude trends (with a season-specific survey-timing term) and classifies each species' seasonal redistribution pattern (stable, marching, converging, diverging, unclear); and
2. fits a hierarchical Bayesian model (species nested within feeding guild) of trends in the distance between spring and fall centroids, with a survey-timing covariate.

## How to cite

Please cite the paper above and this archive (see `CITATION.cff`, or the DOI badge on the Zenodo record).

## Workflow

Open `NECC_SeasonalDist.Rproj` and run the scripts in `Code/` in numeric order from the project root (paths use `here::here()`). Scripts 03, 04 and 08 read saved model fits by default; set `fit_mod <- TRUE` in 03 and `fit <- TRUE` in 04 to refit.

| Script | Purpose | Key inputs | Key outputs |
|---|---|---|---|
| `01_DataPrep.R` | Filter survey data (years, strata, species; requires the NEFSC extract, see Data), attach species names, compute survey-timing covariates; Fig. 1 | `Data/survdat_lw.rds`, `Data/sppclass.csv`, `Data/individual_epus/*.geojson` | `Data/dat_clean.rds`, `Data/trawl_yearday_diff.rds`, `Figures/Fig1_SurveyMap_TrawlDayTimeseries.png` |
| `02_SeasonalDistMetrics.R` | Biomass-weighted seasonal centroids and spring–fall centroid distances | `Data/dat_clean.rds` | `Data/seasonal_dist_withnas.rds` |
| `03_BayesSeasonalCentroidsMods.R` | Species-level center-of-latitude (and longitude) models; redistribution classification; Table 2, Fig. 2 | `Data/seasonal_dist_withnas.rds`, `Data/trawl_yearday_diff.rds`, `Data/SOE_species_list_24.RData`, `Data/sppclass.csv` | `Results/Fit_Mods/seasonal_centroid_models_nas.rds`, `Results/seasonal_centroid_*.csv`, `Results/Table2_*`, `Figures/Table2_seasonal_centroid_results.png`, `Figures/Fig2_*`, `Figures/SpeciesSeasonalTrends.jpg` |
| `04_BayesSeasonalDistDiffMods.R` | Hierarchical model of seasonal centroid distance; Figs 3–5 | `Data/seasonal_dist_withnas.rds`, `Data/trawl_yearday_diff.rds`, `Data/SOE_species_list_24.RData` | `Results/Fit_Mods/seasonal_dist_brms_nas.rds`, `Results/seasonal_dist_fg_slopes.csv`, `Results/seasonal_dist_coefplot_total.csv`, `Results/seasonal_dist_predictions_species.rds`, `Figures/Fig3_*`, `Figures/Fig4_*`, `Figures/Fig5_*` |
| `05_Supplemental_Figures.R` | Per-species figures (Figs 6–7 and Supplement 1, Figs S1–S42) | `Data/seasonal_dist_withnas.rds`, `Results/seasonal_dist_predictions_species.rds` | `Figures/Supplemental/*.png`, `Figures/Poster/` |
| `06_CategoryTable.R` | Table 1: redistribution pattern criteria | — | `Figures/statistical_criteria.png` |
| `07_SamplingCoverage.R` | Trends in sampling location and coverage through time | `Data/dat_clean.rds` | `Results/sampling_location_*.csv`, `Figures/SamplingLocation_trends.png` |
| `08_Sensitivity_Rosefish.R` | Sensitivity of feeding-guild distance trends to the guild assignment of blackbelly rosefish (Supplement 2) | `Data/seasonal_dist_withnas.rds`, `Data/trawl_yearday_diff.rds`, `Data/SOE_species_list_24.csv`, `Results/Fit_Mods/seasonal_dist_brms_nas.rds` | `Results/Sensitivity/*.csv`, `Results/Sensitivity/FigS_distance_fg_slopes_rosefish.png`, `Results/Fit_Mods/seasonal_dist_brms_rosefish_*.rds` |

`Code/Archived/` holds earlier exploratory scripts that are not part of the final workflow.

## Manuscript figures, tables and supplements

| Item | File (script) |
|---|---|
| Table 1 | `Figures/statistical_criteria.png` (06) |
| Table 2 | `Results/Table2_seasonal_centroid_results.csv`, `Figures/Table2_seasonal_centroid_results.png` (03) |
| Fig. 1 | `Figures/Fig1_SurveyMap_TrawlDayTimeseries.png` (01) |
| Fig. 2 | `Figures/Fig2_SpeciesSeasonalTrends_CaseStudies.jpg` (03) |
| Fig. 3 | `Figures/Fig3_species_coefplot_total.png` (04) |
| Fig. 4 | `Figures/Fig4_Species_temporaltrends.png` (04) |
| Fig. 5 | `Figures/Fig5_FG_temporaltrends_NoLabels.png` (04) |
| Figs 6–7 | `Figures/Supplemental/alewife supplemental.png`, `Figures/Supplemental/black sea bass supplemental.png` (05) |
| Supplement 1 (Figs S1–S42) | `Figures/Supplemental/Supplement_1_species_figures.pdf`, compiled with captions from the per-species PNGs (05) |
| Supplement 2 (Table S1, Fig. S1) | `Results/Sensitivity/distance_fg_slopes_rosefish_scenarios.csv`, `Results/Sensitivity/FigS_distance_fg_slopes_rosefish.png` (08) |

## Model fits

Fitted brms model objects (`Results/Fit_Mods/`, ~230 MB) are too large for GitHub and are not included in this repository. Re-create them by running scripts 03 (`fit_mod <- TRUE`) and 04 (`fit <- TRUE`), which take several hours, then script 08.

## Data

- `Data/survdat_lw.rds` (not included): the starting point for all analyses is an extract of the NOAA NEFSC spring and fall bottom trawl survey database (biomass by tow and species, with vessel/gear calibration factors applied). These data are collected and maintained by NOAA NEFSC and are not redistributed here; they can be requested from NEFSC. To rerun the workflow from the start, place the extract at `Data/survdat_lw.rds`. All later steps can be run from the intermediate products below.
- `Data/sppclass.csv`: NEFSC species codes, common and scientific names.
- `Data/SOE_species_list_24.*`: NEFSC State of the Ecosystem feeding-guild assignments (NOAA EDAB `ecodata::species_groupings`).
- `Data/individual_epus/`: Ecological production unit polygons (Gulf of Maine, Georges Bank, Mid-Atlantic Bight) used for mapping.
- `Data/dat_clean.rds`, `Data/seasonal_dist_withnas.rds`, `Data/trawl_yearday_diff.rds`: intermediate products from scripts 01–02.

## Software

Analyses were run in R with brms (Stan backend), tidybayes, posterior, tidyverse, sf, rnaturalearth/rnaturalearthhires, patchwork, ggrepel, gt/gtExtras, matrixStats, here and gmRi (GitHub: `gulfofmaine/gmRi`). Exact package versions are recorded in `sessionInfo.txt`.

## License

Code is released under the GNU General Public License v3.0 (see `LICENSE`).
