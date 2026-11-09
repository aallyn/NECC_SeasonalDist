# NECC_SeasonalDist

Code and intermediate data products supporting Allyn, DiFiore, Lovas, Hermann, Furey & Mills, *Intra-annual distribution dynamics of marine species: seasonal asymmetry in a rapidly warming shelf ecosystem* (in revision, Marine Ecology Progress Series).

The analysis uses NOAA NEFSC spring and fall bottom trawl survey data (1970–2023) to estimate biomass-weighted seasonal centers of latitude for 42 species in the Northeast U.S. Continental Shelf Large Marine Ecosystem. It then (1) classifies each species' seasonal redistribution pattern from spring vs. fall center-of-latitude trends and (2) models trends in the Euclidean distance between seasonal centroids with a hierarchical Bayesian model (feeding guild + species).

## Workflow

Run scripts in `Code/` in numeric order from the project root (`NECC_SeasonalDist.Rproj`; paths use `here::here()`).

| Script | Purpose | Key inputs | Key outputs |
|---|---|---|---|
| `01_DataPrep.R` | Clean survey data, attach species classes, compute trawl day-of-year shift; survey map | `Data/survdat_lw.rds`, `Data/sppclass.csv`, `Data/individual_epus/*.geojson` | `Data/dat_clean.rds`, `Data/trawl_yearday_diff.rds`, `Figures/Fig1_SurveyMap_TrawlDayTimeseries.png` |
| `02_SeasonalDistMetrics.R` | Biomass-weighted seasonal centroids and spring–fall distances | `Data/dat_clean.rds` | `Data/seasonal_dist_withnas.rds` |
| `03_BayesSeasonalCentroidsMods.R` | Species-level spring/fall center-of-latitude models; redistribution classification | `Data/seasonal_dist_withnas.rds`, `Data/trawl_yearday_diff.rds`, `Data/SOE_species_list_24.RData` | `Results/Fit_Mods/seasonal_centroid_models_nas.rds`, `Results/seasonal_centroid_*`, `Results/Table2_*`, `Figures/Fig2_*`, `Figures/SpeciesSeasonalTrends.jpg` |
| `04_BayesSeasonalDistDiffMods.R` | Hierarchical Bayesian (brms) model of seasonal centroid distance over time | `Data/seasonal_dist_withnas.rds`, `Data/trawl_yearday_diff.rds` | `Results/Fit_Mods/seasonal_dist_brms_nas.rds`, `Results/seasonal_dist_fg_slopes.csv`, `Results/seasonal_dist_coefplot_total.csv`, `Results/seasonal_dist_predictions_species.rds`, `Figures/Fig3_species_coefplot_total.png`, `Figures/Fig4_*`, `Figures/Fig5_*` |
| `06_Supplemental_Figures.R` | Per-species supplemental panels (incl. alewife and black sea bass case studies, Figs 6–7) | `Data/seasonal_dist_withnas.rds`, `Results/seasonal_dist_predictions_species.rds` | `Figures/Supplemental/`, `Figures/Poster/` |
| `07_CategoryTable.R` | Table 1: redistribution pattern criteria | — | `Figures/statistical_criteria.png` |
| `08_SamplingCoverage.R` | Trends in sampling location/coverage through time | `Data/dat_clean.rds` | `Results/sampling_location_*.csv`, `Figures/SamplingLocation_trends.png` |

`Code/Archived/` holds earlier exploratory scripts that are not part of the current workflow.

## Manuscript figures and tables

| Item | File |
|---|---|
| Table 1 | `Figures/statistical_criteria.png` (07) |
| Table 2 | `Results/Table2_seasonal_centroid_results.csv` / `Figures/Table2_seasonal_centroid_results.png` (03) |
| Figure 1 | `Figures/Fig1_SurveyMap_TrawlDayTimeseries.png` (01) |
| Figure 2 | `Figures/Fig2_SpeciesSeasonalTrends_CaseStudies.jpg` (03) |
| Figure 3 | `Figures/Fig3_species_coefplot_total.png` (04) |
| Figure 4 | `Figures/Fig4_Species_temporaltrends.png` (04) |
| Figure 5 | `Figures/Fig5_FG_temporaltrends_NoLabels.png` (04) |
| Figures 6–7 | `Figures/Supplemental/alewife supplemental.png`, `Figures/Supplemental/black sea bass supplemental.png` (06) |

## Model fits

Fitted brms model objects (`Results/Fit_Mods/`) are too large for GitHub and are git-ignored. Re-create them by running scripts 03 and 04 with model fitting switched on, or obtain them from the archived release.

## Data

Raw NEFSC bottom trawl survey data are available from NOAA NEFSC. Intermediate products (seasonal centroids, centroid distances, model summaries) are provided in `Data/` and `Results/`.
