# preENM <img src="man/figures/logo.png" align="right" height="139" alt="preENM hex logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/kkonowalik/preENM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/kkonowalik/preENM/actions/workflows/R-CMD-check.yaml)
[![Project Status: Active](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25007923.svg)](https://doi.org/10.5281/zenodo.25007923)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/kkonowalik/preENM/blob/main/LICENSE.md)
<!-- After acceptance on CRAN, uncomment these two:
[![CRAN status](https://www.r-pkg.org/badges/version/preENM)](https://CRAN.R-project.org/package=preENM)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/preENM)](https://CRAN.R-project.org/package=preENM)
-->
<!-- badges: end -->

**`preENM`** is a toolkit for data preparation, quality assessment,
sensitivity analysis and evaluation throughout ecological niche and species
distribution modelling (ENM/SDM). It covers every step before and after
fitting, but never fits a model itself: it takes records, rasters and
predictions from any software (biomod2, Maxent, ENMeval, sdm, flexsdm,
tidysdm, ENMTools or your own code), so the same checks apply whatever
algorithm you use.

- **Before fitting:** clean and match the records, delimit the calibration
  area, compute and compare predictors (climate, terrain, soil), correct
  sampling bias, and check the design: niche truncation, collinearity,
  grain, extrapolation.
- **After fitting:** evaluate, validate and select models, combine them,
  set thresholds and range metrics, separate the sources of uncertainty in
  projections, compare niches and report (ODMAP, RMMS).
- **How sensitive is the result?** Most steps can be repeated under
  alternative choices, such as several calibration areas, thinning
  distances, background strategies, grains or threshold rules, to show
  how much the conclusions depend on them.

Every result is printed in plain words first, says when something cannot
be judged, and states which limits come from the literature and which need more research.

**Documentation:** <https://kkonowalik.github.io/preENM/> (articles,
function reference and news), and every function on slides in the
[function overview](https://kkonowalik.github.io/preENM/articles/overview.html).

**Learn by example:** eleven
[tutorials](https://kkonowalik.github.io/preENM/articles/tutorials.html) with real
code, output and figures: an amphibian today and in a future climate, an invasive tree, a relict, a mountain
endemic, past climates, several species together, and simulated species whose
true distribution is known.

## Installation

Install R (≥ 4.1) from <https://cran.r-project.org> and, optionally, RStudio
from <https://posit.co/download/rstudio-desktop/>. Then run in R:

```r
install.packages("remotes")
remotes::install_github("kkonowalik/preENM")
```

Some steps use optional packages (e.g. CoordinateCleaner for coordinate
tests, geodata for downloads, ggrepel for neater labels in plots); a
function that needs one says so and how to install it. To install all of
them at once:

```r
remotes::install_github("kkonowalik/preENM", dependencies = TRUE)
```

## The workflow at a glance

The manual is on the website, <https://kkonowalik.github.io/preENM/>, as
articles that follow the order of a modelling project; start with
[Get started](https://kkonowalik.github.io/preENM/articles/preENM.html),
which runs a short workflow on simulated data. Sections 1 to 16 come before
fitting: clean the records, delimit the calibration area, prepare the
predictors, correct sampling bias and check the design. Then fit the models
in the software of your choice. Sections 17 to 30 come after: evaluate,
validate and select the models, build maps, judge projections, compare
niches and report. Subsections (e.g. 4.3) are steps of their section, and
the section numbers below link to them. Every step can also be used on its
own.

| Stage | Section | Step | Functions |
|---|---|---|---|
| **Before fitting** | | | |
| Records | [1](https://kkonowalik.github.io/preENM/articles/records-and-m.html#point-filtering) | **Name matching and point filtering** (especially GBIF) | `read_gbif()`, `match_names()`, `filter_occurrences()`, `filter_settings()`, `filter_layers()`, `plot_filter_results()` |
| Records | [1.1](https://kkonowalik.github.io/preENM/articles/records-and-m.html#who-are-the-retained-records-from-provenance-and-citation) | **Provenance of the retained records** by provider, change of composition through filtering, citations and the GBIF derived-dataset table | `record_provenance()`, `cite_occurrences()`, `write_provenance()` |
| Area | [2](https://kkonowalik.github.io/preENM/articles/records-and-m.html#accessible-area-m) | **Accessible area (M)**: data-derived, adaptive, simulated or from biogeographic regions, kept apart by barriers and cut to the area a target group shows to be surveyed; several compared as a matter of course | `linking_distance()`, `linking_stability()`, `delimit_m()`, `survey_area()`, `plot_survey_area()`, `download_regions()`, `m_scenarios()`, `m_simulate()`, `m_minimal()`, `m_availability()`, `plot_m_area()`, `m_report()`, `write_m_area()` |
| Area | [3](https://kkonowalik.github.io/preENM/articles/records-and-m.html#cutting-raster-files-to-m) | **Cutting raster files to M** | `crop_rasters()`, `crop_to_m()` |
| Predictors | [4.1](https://kkonowalik.github.io/preENM/articles/predictors.html#climate-indices-from-monthly-data) | **Climate indices** from monthly climatologies (water balance, heat, cold, season, light, bioclim; present, future and past) | `download_chelsa_monthly()`, `download_chelsa_trace21k()`, `monthly_files()`, `climate_indices()`, `climate_index_names()` |
| Predictors | [4.2](https://kkonowalik.github.io/preENM/articles/predictors.html#composite-bioclimatic-variables-and-smooth-substitutes) | **Composite bioclim variables** (bio8, 9, 18, 19) flagged, with smooth substitutes; where and how far their quarters switch in your area | `climate_index_names(flagged = )`, `climate_indices()`, `bioclim_quarters()`, `weight_sensitivity()` |
| Predictors | [4.3](https://kkonowalik.github.io/preENM/articles/predictors.html#which-climate-product-comparing-sources-before-choosing-one) | **Comparing climate products** at the records and across M (agreement, offset, collinearity, map of disagreement) | `climate_source_compare()`, `plot_climate_sources()`, `write_climate_sources()` |
| Predictors | [4.4](https://kkonowalik.github.io/preENM/articles/predictors.html#terrain-variables) | **Terrain variables** from a DEM (slope, aspect, TRI, TPI and DEV at several radii, TWI, heat load) | `topo_indices()` |
| Predictors | [4.5](https://kkonowalik.github.io/preENM/articles/predictors.html#soil-variables) | **Soil variables** from SoilGrids for a region and depth | `download_soilgrids()` |
| Predictors | [5](https://kkonowalik.github.io/preENM/articles/predictors.html#selecting-predictor-variables-across-periods-and-regions) | **Correlation analysis and variable selection** across periods, scenarios and regions | `sample_environment()`, `select_variables()`, `best_sets()`, `recommend_sets()`, `correlation_by_region()`, `plot_variable_tree()`, `plot_correlation()`, `plot_variable_sets()`, `write_variable_selection()` |
| Records | [6](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#imprecise-records-keep-propagate-or-drop) | **Coordinate uncertainty in environmental terms**, set beside the error of the predictors: keep, propagate (jittered replicates) or drop | `uncertainty_environment()`, `jitter_uncertainty()`, `plot_jitter()`, `write_jitter()` |
| Sampling bias | [7](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#one-point-per-raster-cell-and-background-points) | **One point per raster cell, background points** | `merge_occurrences()`, `thin_by_cell()`, `sample_background()` |
| Sampling bias | [8](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#environmental-thinning-and-thinning-by-distance) | **Environmental thinning**, keeping the records' environmental coverage, **thinning by distance**, replicate thinning and record weights | `thin_environment()`, `plot_env_thinning()`, `write_env_thinning()`, `thin_distance()`, `record_weights()` |
| Sampling bias | [9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort) | **Background strategies and recording effort**, target-group background, background thickening, effort from accessibility, effort as a covariate, how many background points | `sample_background(method = )`, `gbif_effort_sql()`, `gbif_target_group_sql()`, `download_gbif_effort()`, `gbif_effort_rasters()`, `accessibility_effort()`, `effort_layers()`, `background_sufficiency()`, `plot_background_sufficiency()`, `target_group_check()`, `resolve_collectors()`, `collector_sensitivity()` |
| Sampling bias | [10](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#which-bias-correction-sensitivity-of-the-data-design) | **Aggregation of the records** at several grains, and **bias-correction sensitivity**: thinning and background choices compared | `sampling_aggregation()`, `bias_sensitivity()`, `plot_bias_sensitivity()` |
| Design checks | [11](https://kkonowalik.github.io/preENM/articles/design-checks.html#checking-that-the-niche-is-not-truncated-by-m) | **Niche truncation by M** and what to do about it (extend M, donor regions, nested datasets); **niche contiguity** with the climate available today, in two dimensions | `niche_truncation()`, `niche_coverage()`, `classify_points()`, `unfilled_records()`, `truncation_remedy()`, `niche_contiguity()` and their plots |
| Design checks | [12](https://kkonowalik.github.io/preENM/articles/design-checks.html#are-the-selected-predictors-better-than-random-variables) | **Predictors against random variables** | `variable_relevance()`, `random_variables()`, `compare_to_random()`, `coordinate_layers()` |
| Design checks | [13](https://kkonowalik.github.io/preENM/articles/design-checks.html#does-the-design-depend-on-the-grain) | **Grain sensitivity** of records, uncertainty, correlation and the selected variables | `grain_sensitivity()`, `plot_grain_sensitivity()`, `write_grain_sensitivity()` |
| Design checks | [13.1](https://kkonowalik.github.io/preENM/articles/design-checks.html#niche-breadth-and-shape-across-grains) | **Niche breadth and shape across grains**: how much the niche the records describe changes with the cell size | `niche_scaling()`, `plot_niche_scaling()`, `write_niche_scaling()` |
| Design checks | [14](https://kkonowalik.github.io/preENM/articles/design-checks.html#mapping-where-a-projection-extrapolates) | **Extrapolation risk of projections** (ExDet, MOP, area of applicability, training point density, Shape, compared; coverage by surveys; disappearing and new conditions) | `extrapolation_risk()`, `plot_extrapolation_risk()`, `environment_shift()` |
| Design checks | [15](https://kkonowalik.github.io/preENM/articles/design-checks.html#final-checks-sample-size-and-climate-period) | **Final checks**: sample size, record years against the climate period; all diagnostics in one report | `check_sample_size()`, `match_climate_period()`, `assess_enm_data()` |
| Design checks | [15.1](https://kkonowalik.github.io/preENM/articles/design-checks.html#how-many-runs-and-background-sets-a-pilot-before-the-full-run) | **How many runs and background sets** are enough: the Monte Carlo error of the ensemble from a pilot, per algorithm, and the cheapest design for the mean, binary or SD map, importance or scores | `replicate_sufficiency()`, `plot_replicate_sufficiency()`, `write_replicate_sufficiency()` |
| Export | [16](https://kkonowalik.github.io/preENM/articles/design-checks.html#preparing-data-for-integrated-models) | **Data for integrated SDMs** (presence-only, presence-absence and counts for intSDM, PointedSDMs or biomod2) | `merge_occurrences(data_type = )`, `export_integrated()`, `write_integrated()` |
| **After fitting** | | | |
| Evaluation | [17](https://kkonowalik.github.io/preENM/articles/evaluation.html#evaluating-and-selecting-models) | **Evaluating and selecting models**: any metrics, Pareto front or minimum values, bootstrap | `evaluate_models()`, `select_models()`, `plot_pareto()`, `plot_selection()` |
| Evaluation | [17.3](https://kkonowalik.github.io/preENM/articles/evaluation.html#prediction-scales-0-1-0-100-0-1000) | **Prediction scales** recognised per model, one scale for all maps of a model; 0-100 and 0-1000 rescaled to 0-1 | `rescale = TRUE`, or the scale itself (e.g. `rescale = 1000`), in `evaluate_models()`, `ensemble_models()`, ... |
| Evaluation | [17.5](https://kkonowalik.github.io/preENM/articles/evaluation.html#how-the-selection-works) | **How the selection works** (Pareto front, compromise distance, bootstrap robustness) | `pareto_rank()` |
| Evaluation | [17.6](https://kkonowalik.github.io/preENM/articles/evaluation.html#plotting-any-metrics-zoom-and-3-d) | **Plotting any metrics**, zoom on the best models, 3-D | `plot_models()`, `plot(sel)` |
| Evaluation | [18.1](https://kkonowalik.github.io/preENM/articles/evaluation.html#calibration-can-the-predictions-be-read-as-probabilities) | **Calibration** (reliability diagram, calibration slope and intercept, Brier decomposition) and **recalibration** (isotonic or Platt, cross-validated) | `calibration_curve()`, `brier_decompose()`, `brier_score()`, `plot_calibration()`, `recalibrate()`, `plot_recalibrate()` |
| Evaluation | [18.2](https://kkonowalik.github.io/preENM/articles/evaluation.html#the-boyce-index-with-few-presences) | **Boyce index with few presences** (smoothed P/E curve, bootstrap interval) | `boyce_index(smooth = , n_boot = )`, `plot_boyce()` |
| Evaluation | [18.3](https://kkonowalik.github.io/preENM/articles/evaluation.html#response-curves-are-they-ecologically-plausible) | **Plausibility of response curves** | `response_check()`, `plot_response_check()` |
| Evaluation | [18.4](https://kkonowalik.github.io/preENM/articles/evaluation.html#is-variable-importance-stable) | **Stability of variable importance** across algorithms, runs and regions | `importance_stability()`, `plot_importance_stability()` |
| Evaluation | [18.5](https://kkonowalik.github.io/preENM/articles/evaluation.html#do-the-responses-agree-between-regions-periods-or-folds) | **Stability of response curves** between regions, periods or folds, within their shared support | `response_stability()`, `plot_response_stability()` |
| Validation | [19](https://kkonowalik.github.io/preENM/articles/validation.html#cross-validation-and-temporal-validation-the-full-workflow) | **Cross-validation**: spatial or environmental folds, held-out metrics | `suggest_block_size()`, `spatial_folds()`, `environmental_folds()`, `evaluate_cv()` |
| Validation | [19.1](https://kkonowalik.github.io/preENM/articles/validation.html#your-own-models-in-r) | **Your own models in R**, given as short functions: training table, held-out predictions, maps for several climates, permutation importance | `training_data()`, `cross_validate()`, `predict_maps()`, `permutation_importance()` |
| Validation | [19.2](https://kkonowalik.github.io/preENM/articles/validation.html#auditing-the-folds-leakage-separation-and-spatial-sorting-bias) | **Auditing the folds** (leakage, separation, spatial sorting bias) | `fold_report()`, `plot_folds()`, `spatial_sorting_bias()` |
| Validation | [19.3](https://kkonowalik.github.io/preENM/articles/validation.html#other-fold-designs-and-how-much-they-change-the-result) | **Other fold designs** (buffered, groups, periods, shifted blocks), how much the evaluation depends on the design, geographic-distance null | `buffer_exclusion()`, `group_folds()`, `temporal_folds()`, `cv_sensitivity()`, `plot_cv_sensitivity()`, `geographic_null()` |
| Validation | [19.4](https://kkonowalik.github.io/preENM/articles/validation.html#where-does-the-model-fail-the-worst-fold-and-error-against-distance) | **Where the model fails**: the worst fold, discrimination and calibration per fold, error against distance, errors by stratum | `worst_fold()`, `plot_worst_fold()`, `plot_folds(highlight = )` |
| Validation | [19.5](https://kkonowalik.github.io/preENM/articles/validation.html#does-the-model-still-work-in-novel-conditions-accuracy-by-novelty) | **Accuracy in novel conditions**: up to which novelty or survey coverage the model still works, with any metric, for one or many species, as a graph and a map | `accuracy_by_novelty()`, `plot_accuracy_by_novelty()`, `write_accuracy_by_novelty()` |
| Validation | [19.6](https://kkonowalik.github.io/preENM/articles/validation.html#fossil-temporal-validation) | **Validation with fossil records** (hindcasts), including records such as pollen types that cover several species | `temporal_validation()`, `combine_taxa()`, `download_neotoma()`, `neotoma_records()`, `calibrate_radiocarbon()`, `age_slice_weights()`, `fossil_site_bins()`, `site_bin_slices()` |
| Validation | [20](https://kkonowalik.github.io/preENM/articles/validation.html#testing-the-models-against-sampling-bias) | **Significance against sampling bias** | `null_model_test()` |
| Maps | [21](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#ensembles-and-disagreement) | **Ensemble** of the selected models and the disagreement between them; the methods compared | `ensemble_models()`, `plot_ensemble()`, `plot_ensemble_pca()`, `ensemble_scenarios()` |
| Maps | [21.1](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#drawing-a-map-with-borders) | **Drawing a map** of any raster, with borders and points | `plot_map()`, `map_borders()` |
| Maps | [22](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#thresholds-how-much-does-the-mapped-range-depend-on-the-rule) | **Thresholds under several rules** and the cells on which they agree | `thresholds()`, `threshold_agreement()`, `plot_thresholds()` |
| Maps | [23](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#range-metrics-for-conservation-assessment) | **Range metrics** (EOO, AOO, locations, fragmentation) per threshold rule, change, IUCN thresholds | `range_metrics()`, `plot_range_metrics()`, `write_range_metrics()` |
| Maps | [23.1](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#how-fast-does-the-range-move-biotic-velocity) | **Biotic velocity**: speed and direction of the centroid, the two margins and elevation between periods; maps of cell-by-cell forward and backward velocity | `biotic_velocity()`, `plot_biotic_velocity()`, `write_biotic_velocity()` |
| Maps | [23.2](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#velocity-without-a-threshold-continuous-suitability) | **Suitability velocity** without a threshold: maps of the distance to the nearest cell at least as suitable (levels chosen by convergence), or bioclimatic (gradient) velocity | `suitability_velocity()`, `plot_suitability_velocity()` |
| Maps | [23.3](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#how-fast-does-the-climate-move-climate-velocity) | **Climate velocity**: maps of the distance to the nearest climate analogue, forward and backward, disappearing and novel climates, and how much it depends on the bins | `climate_velocity()`, `plot_climate_velocity()`, `write_climate_velocity()`, `climate_velocity_sensitivity()` |
| Maps | [23.4](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#where-has-suitability-risen-or-fallen-trends-over-a-time-series) | **Trend of suitability over a time series**: slope, change over the period and fit of a straight line per cell; gain, loss and little change | `suitability_trend()`, `plot_suitability_trend()`, `write_suitability_trend()` |
| Projections | [24](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#is-a-projected-change-driven-by-the-data-or-by-the-study-design) | **Design bias of projections** (models of random points with the records' sampling bias) | `null_occurrences()`, `transfer_bias_test()`, `plot_transfer_bias()` |
| Projections | [25](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#which-source-of-uncertainty-dominates-a-set-of-projections) | **Partitioning projection uncertainty** (GCM, scenario, algorithm, run) | `partition_uncertainty()`, `plot_partition()` |
| Projections | [25.1](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#spread-due-to-coordinate-error) | **Spread due to coordinate error**, compared with the disagreement between models | `coordinate_spread()`, `plot_coordinate_spread()` |
| Projections | [26](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#where-are-the-data-too-sparse-to-trust-a-prediction) | **Maps of biogeographical ignorance** from recording effort, joint map with suitability | `ignorance_map()`, `record_ignorance()`, `record_reliability()`, `taxon_complexity()`, `plot_ignorance()` |
| Uncertainty | [27](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#all-sources-of-uncertainty-side-by-side) | **All sources of uncertainty side by side** (coordinates, models, novelty, ignorance, projections), their correlations, an optional index and the dominant source | `reliability_report()`, `plot_reliability_report()` |
| Uncertainty | [28](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#do-the-diagnostics-work-benchmarking-against-known-truth) | **Benchmarking the diagnostics against known truth**: paired, split by scenario, error prediction and decision value at matched retention, combined layer against its best component, negative controls, prediction stability across replicates, truncation scenario set, reusable bundle | `benchmark_unit()`, `benchmark_diagnostics()`, `truncation_scenario_set()`, `benchmark_truth()`, `negative_control_truth()`, `write_benchmark_bundle()` and plot |
| Comparison | [29](https://kkonowalik.github.io/preENM/articles/niches-and-reporting.html#how-different-are-the-niches-of-two-groups) | **Niche overlap** between species, lineages or cytotypes, how reliable each niche is, which is broader (also with unequal numbers of records), and the sensitivity to methodological choices | `niche_overlap()`, `overlap_scenarios()`, `plot_niche_overlap()`, `prediction_overlap()` |
| Reporting | [30](https://kkonowalik.github.io/preENM/articles/niches-and-reporting.html#reporting-with-odmap-and-rmms) | **Reporting** (ODMAP protocol and RMMS metadata filled from the workflow) | `odmap_table()`, `rmm_table()` |
| Reporting | [30.1](https://kkonowalik.github.io/preENM/articles/niches-and-reporting.html#scoring-a-study-against-the-standards-for-biodiversity-assessments) | **Scoring a study against the standards** for biodiversity assessments (Araujo et al. 2019): which functions supply the evidence for each aspect | `odmap_table()` and the functions listed there |
| With biomod2 | [article](https://kkonowalik.github.io/preENM/articles/biomod2.html) | **preENM's records, background sets, predictors and folds as biomod2 arguments**; biomod2's predictions and variable importance back into preENM | `to_biomod2()`, `biomod2_cv()` |
| With other programs | [article](https://kkonowalik.github.io/preENM/articles/other-software.html) | **The same design for Maxent (Java), ENMeval, predicts and dismo, sdm, flexsdm, tidysdm, ENMTools, voluModel (3D) and Wallace**: files or arguments in each program's format, with preENM's folds; Maxent's results read back | `to_maxent()`, `read_maxent()`, `to_enmeval()`, `to_predicts()`, `to_sdm()`, `to_flexsdm()`, `to_tidysdm()`, `to_enmtools()`, `to_volumodel()`, `to_wallace()` |
| Joint models (Hmsc) | [article](https://kkonowalik.github.io/preENM/articles/hmsc.html) | **Joint species distribution models**: a site x species matrix from opportunistic records (one or several GBIF downloads), keeping cells with a complete inventory; the arguments of Hmsc with preENM's folds; Hmsc predictions back as maps for evaluation | `community_matrix()`, `plot_community_matrix()`, `write_community_matrix()`, `to_hmsc()`, `hmsc_grid()`, `hmsc_maps()` |

Inputs can be GeoTIFF paths, `terra` rasters, CSV files or `sf` objects.
Points are re-projected to each raster automatically.

**The result of one step is the input of the next**, without unpacking or
retyping: thinned records, M, the linking distance, the block size, the
selected predictors, the maps of an ensemble and the thresholds are all taken
as they are
([list](https://kkonowalik.github.io/preENM/reference/step_results.html)):

```r
occ   <- filter_occurrences(read_gbif("download.zip"))
m     <- delimit_m(occ)                               # the kept records
env_m <- crop_to_m(env, m)
vs    <- select_variables(sample_environment(list(present = env_m)))
env_s <- env_m[[kept(vs)]]                            # the suggested set
th    <- thin_environment(occ, env_s)
folds <- spatial_folds(th, k = 5, block_size = suggest_block_size(env_s, points = th))
```

**Every figure can be saved** by the function that draws it: add
`file = "figure.pdf"` (or `.png`, `.jpeg`, `.tiff`, `.svg`),
`file = c("figure.png", "figure.pdf")` for several formats, or a name
without extension (`file = "figure"`) for both PNG and PDF; `width` and
`height` set the size in pixels (e.g. `width = 2100, height = 1500`; PDF
and SVG files get the same size at 300 pixels per inch). The plot is still
returned and can be changed further with ggplot2.

## How much does the result depend on your choices?

Many steps rest on a choice that the data do not settle. For each of them
preENM runs the step under the reasonable alternatives and reports how much
the result changes, and whether the conclusion stays the same. Together
these sensitivity analyses are what preENM adds to the modelling software;
report them with the result. When a step was run under alternatives, its
printout ends by naming the choice it tests, and `?sensitivity_analyses`
lists them all. Choices that only fitted models can judge, such as the
predictor set or model settings, are compared after modelling
([more](https://kkonowalik.github.io/preENM/articles/sensitivity.html#choices-without-a-function-of-their-own)).

| Choice | Function | Section |
|---|---|---|
| Filter thresholds for the records | `filter_sensitivity()` | [1](https://kkonowalik.github.io/preENM/articles/records-and-m.html#point-filtering) |
| How M is delimited and how far it extends; what L rests on | `m_scenarios()`, `m_minimal()`, `linking_stability()` | [2](https://kkonowalik.github.io/preENM/articles/records-and-m.html#accessible-area-m) |
| The weight function of the smooth seasonal indices | `weight_sensitivity()` | [4.2](https://kkonowalik.github.io/preENM/articles/predictors.html#composite-bioclimatic-variables-and-smooth-substitutes) |
| The climate data product | `climate_source_compare()` | [4.3](https://kkonowalik.github.io/preENM/articles/predictors.html#which-climate-product-comparing-sources-before-choosing-one) |
| Where imprecise records really lie | `jitter_uncertainty()`, `coordinate_spread()` | [6](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#imprecise-records-keep-propagate-or-drop), [25.1](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#spread-due-to-coordinate-error) |
| Which records survive thinning | `thin_distance(n_rep = )`, `thin_environment(n_rep = )` | [8](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#environmental-thinning-and-thinning-by-distance) |
| The number of background points | `background_sufficiency()` | [9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort) |
| The identity of the collectors behind an observer-weighted background | `collector_sensitivity()` | [9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort) |
| The thinning and background design | `bias_sensitivity()` | [10](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#which-bias-correction-sensitivity-of-the-data-design) |
| The margin that defines the edge of M | `niche_truncation(edge_check = )` | [11](https://kkonowalik.github.io/preENM/articles/design-checks.html#checking-that-the-niche-is-not-truncated-by-m) |
| The grain of the rasters | `grain_sensitivity()`, `niche_scaling()` | [13](https://kkonowalik.github.io/preENM/articles/design-checks.html#does-the-design-depend-on-the-grain), [13.1](https://kkonowalik.github.io/preENM/articles/design-checks.html#niche-breadth-and-shape-across-grains) |
| The number of runs and background sets | `replicate_sufficiency()` | [15.1](https://kkonowalik.github.io/preENM/articles/design-checks.html#how-many-runs-and-background-sets-a-pilot-before-the-full-run) |
| The evaluation points behind the ranking of models | `evaluate_models(n_boot = )` | [17.5](https://kkonowalik.github.io/preENM/articles/evaluation.html#how-the-selection-works) |
| Algorithm, run and region behind variable importance | `importance_stability()` | [18.4](https://kkonowalik.github.io/preENM/articles/evaluation.html#is-variable-importance-stable) |
| Region, period or fold behind the response curves | `response_stability()` | [18.5](https://kkonowalik.github.io/preENM/articles/evaluation.html#do-the-responses-agree-between-regions-periods-or-folds) |
| The cross-validation design | `cv_sensitivity()` | [19.3](https://kkonowalik.github.io/preENM/articles/validation.html#other-fold-designs-and-how-much-they-change-the-result) |
| How the ensemble is built | `ensemble_scenarios()` | [21](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#ensembles-and-disagreement) |
| The threshold rule | `thresholds()`, `range_metrics()`, `biotic_velocity()` | [22](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#thresholds-how-much-does-the-mapped-range-depend-on-the-rule), [23](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#range-metrics-for-conservation-assessment), [23.1](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#how-fast-does-the-range-move-biotic-velocity) |
| The bin width of a climate match | `climate_velocity_sensitivity()` | [23.3](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#how-fast-does-the-climate-move-climate-velocity) |
| Data versus study design in a projected change | `transfer_bias_test()` | [24](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#is-a-projected-change-driven-by-the-data-or-by-the-study-design) |
| Data, algorithm, climate model and scenario | `partition_uncertainty()` | [25](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#which-source-of-uncertainty-dominates-a-set-of-projections) |
| Background, space and smoothing of a niche comparison | `overlap_scenarios()` | [29](https://kkonowalik.github.io/preENM/articles/niches-and-reporting.html#how-different-are-the-niches-of-two-groups) |

## How preENM is tested

Every function has unit tests with known answers, including the published
equations of the indices and metrics. The `validation/` folder of the
repository holds simulation studies of the methods with known truth (the
linking-distance M, environmental thinning, extrapolation diagnostics with
a clustered reference, the handling of wrong inputs) and their results,
including the conditions in which the methods fail; see
`validation/README.md`.

The converters are also run with the modelling programs themselves, from the
data design to the predictions read back, and the held-out scores of biomod2's
runs are compared with those that biomod2 reports. The versions are in the notes
of the articles [on biomod2](https://kkonowalik.github.io/preENM/articles/biomod2.html#notes),
[on other programs](https://kkonowalik.github.io/preENM/articles/other-software.html#notes)
and [on Hmsc](https://kkonowalik.github.io/preENM/articles/hmsc.html#notes).

For version 2.95.0 all tests were also run on Windows (R 4.4.1) with these
programs installed, Maxent 3.4.4 and biomod2 4.3-4-8 among them, and so were the
code of the articles and the downloads (CHELSA, CHELSA-TraCE21k, SoilGrids,
Neotoma, GBIF recording effort, shoreline, land cover, ecoregions) for small
regions, and `aggregate_ghs()` with the GHS-BUILT-S file of 2030. For version
2.95.1 all tests, Maxent, biomod2 and the downloads of CHELSA, CHELSA-TraCE21k,
SoilGrids, Neotoma and the regions were run there again.

## Citation

The package is still under development. You can use it but some functions may be upgraded or added in the near future, so there is no formal publication describing it yet. If you use it, please cite the software, archived on Zenodo, and, especially if you use the model-selection method, the paper
(both in `citation("preENM")`):

> Konowalik, K. (2026). preENM: Data Preparation, Diagnostics and
> Evaluation for Ecological Niche and Species Distribution Models. R
> package, Zenodo.
> <https://doi.org/10.5281/zenodo.25007923>

> Konowalik, K., Nosol, A. (2021). Evaluation metrics and validation of
> presence-only species distribution models based on distributional maps with
> varying coverage. *Scientific Reports* 11, 1482.
> <https://doi.org/10.1038/s41598-020-80062-1>
> (free to read: <https://rdcu.be/cjB5b>)

Depending on the module you use, `preENM` relies on several other R packages - such as `terra`, `CoordinateCleaner`, `ggplot2` and others. Please cite these underlying packages in your work as well. Additionally, most functions are based on published methodologies, so we recommend citing the original papers too.

Thanks and good luck with modelling!

