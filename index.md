# preENM

**`preENM`** is a toolkit for data preparation, quality assessment,
sensitivity analysis and evaluation throughout ecological niche and
species distribution modelling (ENM/SDM). It covers every step before
and after fitting, but never fits a model itself: it takes records,
rasters and predictions from any software (biomod2, Maxent, ENMeval,
sdm, flexsdm, tidysdm, ENMTools or your own code), so the same checks
apply whatever algorithm you use.

- **Before fitting:** clean and match the records, delimit the
  calibration area, compute and compare predictors (climate, terrain,
  soil), correct sampling bias, and check the design: niche truncation,
  collinearity, grain, extrapolation.
- **After fitting:** evaluate, validate and select models, combine them,
  set thresholds and range metrics, separate the sources of uncertainty
  in projections, compare niches and report (ODMAP, RMMS).
- **How sensitive is the result?** Most steps can be repeated under
  alternative choices, such as several calibration areas, thinning
  distances, background strategies, grains or threshold rules, to show
  how much the conclusions depend on them.

Every result is printed in plain words first, says when something cannot
be judged, and states which limits come from the literature and which
need more research.

**Documentation:** <https://kkonowalik.github.io/preENM/> (articles,
function reference and news), and every function on slides in the
[function
overview](https://kkonowalik.github.io/preENM/articles/overview.html).

## Installation

Install R (≥ 4.1) from <https://cran.r-project.org> and, optionally,
RStudio from <https://posit.co/download/rstudio-desktop/>. Then run in
R:

``` r

install.packages("remotes")
remotes::install_github("kkonowalik/preENM")
```

Some steps use optional packages (e.g. CoordinateCleaner for coordinate
tests, geodata for downloads, ggrepel for neater labels in plots); a
function that needs one says so and how to install it. To install all of
them at once:

``` r

remotes::install_github("kkonowalik/preENM", dependencies = TRUE)
```

## The workflow at a glance

The manual is on the website, <https://kkonowalik.github.io/preENM/>, as
articles that follow the order of a modelling project; start with [Get
started](https://kkonowalik.github.io/preENM/articles/preENM.html),
which runs a short workflow on simulated data. Sections 1 to 16 come
before fitting: clean the records, delimit the calibration area, prepare
the predictors, correct sampling bias and check the design. Then fit the
models in the software of your choice. Sections 17 to 30 come after:
evaluate, validate and select the models, build maps, judge projections,
compare niches and report. Subsections (e.g. 4.3) are steps of their
section, and the section numbers below link to them. Every step can also
be used on its own.

| Stage | Section | Step | Functions |
|----|----|----|----|
| **Before fitting** |  |  |  |
| Records | [1](https://kkonowalik.github.io/preENM/articles/records-and-m.html#point-filtering) | **Name matching and point filtering** (especially GBIF) | [`read_gbif()`](https://kkonowalik.github.io/preENM/reference/read_gbif.md), [`match_names()`](https://kkonowalik.github.io/preENM/reference/match_names.md), [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md), [`filter_settings()`](https://kkonowalik.github.io/preENM/reference/filter_settings.md), [`filter_layers()`](https://kkonowalik.github.io/preENM/reference/filter_layers.md) |
| Records | [1.1](https://kkonowalik.github.io/preENM/articles/records-and-m.html#who-are-the-retained-records-from-provenance-and-citation) | **Provenance of the retained records** by provider, change of composition through filtering, citations and the GBIF derived-dataset table | [`record_provenance()`](https://kkonowalik.github.io/preENM/reference/record_provenance.md), [`cite_occurrences()`](https://kkonowalik.github.io/preENM/reference/cite_occurrences.md), [`write_provenance()`](https://kkonowalik.github.io/preENM/reference/write_provenance.md) |
| Area | [2](https://kkonowalik.github.io/preENM/articles/records-and-m.html#accessible-area-m) | **Accessible area (M)**: data-derived, adaptive, simulated or from biogeographic regions, kept apart by barriers and cut to the area a target group shows to be surveyed; several compared as a matter of course | [`linking_distance()`](https://kkonowalik.github.io/preENM/reference/linking_distance.md), [`linking_stability()`](https://kkonowalik.github.io/preENM/reference/linking_stability.md), [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md), [`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md), [`plot_survey_area()`](https://kkonowalik.github.io/preENM/reference/plot_survey_area.md), [`download_regions()`](https://kkonowalik.github.io/preENM/reference/download_regions.md), [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md), [`m_simulate()`](https://kkonowalik.github.io/preENM/reference/m_simulate.md), [`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md), [`m_availability()`](https://kkonowalik.github.io/preENM/reference/m_availability.md), [`plot_m_area()`](https://kkonowalik.github.io/preENM/reference/plot_m_area.md), [`m_report()`](https://kkonowalik.github.io/preENM/reference/m_report.md), [`write_m_area()`](https://kkonowalik.github.io/preENM/reference/write_m_area.md) |
| Area | [3](https://kkonowalik.github.io/preENM/articles/records-and-m.html#cutting-raster-files-to-m) | **Cutting raster files to M** | [`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md), [`crop_to_m()`](https://kkonowalik.github.io/preENM/reference/crop_to_m.md) |
| Predictors | [4.1](https://kkonowalik.github.io/preENM/articles/predictors.html#climate-indices-from-monthly-data) | **Climate indices** from monthly climatologies (water balance, heat, cold, season, light, bioclim; present, future and past) | [`download_chelsa_monthly()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_monthly.md), [`download_chelsa_trace21k()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_trace21k.md), [`monthly_files()`](https://kkonowalik.github.io/preENM/reference/monthly_files.md), [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md), [`climate_index_names()`](https://kkonowalik.github.io/preENM/reference/climate_index_names.md) |
| Predictors | [4.2](https://kkonowalik.github.io/preENM/articles/predictors.html#composite-bioclimatic-variables-and-smooth-substitutes) | **Composite bioclim variables** (bio8, 9, 18, 19) flagged, with smooth substitutes; where and how far their quarters switch in your area | `climate_index_names(flagged = )`, [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md), [`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md), [`weight_sensitivity()`](https://kkonowalik.github.io/preENM/reference/weight_sensitivity.md) |
| Predictors | [4.3](https://kkonowalik.github.io/preENM/articles/predictors.html#which-climate-product-comparing-sources-before-choosing-one) | **Comparing climate products** at the records and across M (agreement, offset, collinearity, map of disagreement) | [`climate_source_compare()`](https://kkonowalik.github.io/preENM/reference/climate_source_compare.md), [`plot_climate_sources()`](https://kkonowalik.github.io/preENM/reference/plot_climate_sources.md), [`write_climate_sources()`](https://kkonowalik.github.io/preENM/reference/write_climate_sources.md) |
| Predictors | [4.4](https://kkonowalik.github.io/preENM/articles/predictors.html#terrain-variables) | **Terrain variables** from a DEM (slope, aspect, TRI, TPI and DEV at several radii, TWI, heat load) | [`topo_indices()`](https://kkonowalik.github.io/preENM/reference/topo_indices.md) |
| Predictors | [4.5](https://kkonowalik.github.io/preENM/articles/predictors.html#soil-variables) | **Soil variables** from SoilGrids for a region and depth | [`download_soilgrids()`](https://kkonowalik.github.io/preENM/reference/download_soilgrids.md) |
| Predictors | [5](https://kkonowalik.github.io/preENM/articles/predictors.html#selecting-predictor-variables-across-periods-and-regions) | **Correlation analysis and variable selection** across periods, scenarios and regions | [`sample_environment()`](https://kkonowalik.github.io/preENM/reference/sample_environment.md), [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md), [`best_sets()`](https://kkonowalik.github.io/preENM/reference/best_sets.md), [`recommend_sets()`](https://kkonowalik.github.io/preENM/reference/recommend_sets.md), [`correlation_by_region()`](https://kkonowalik.github.io/preENM/reference/correlation_by_region.md), [`plot_variable_tree()`](https://kkonowalik.github.io/preENM/reference/plot_variable_tree.md), [`plot_correlation()`](https://kkonowalik.github.io/preENM/reference/plot_correlation.md), [`plot_variable_sets()`](https://kkonowalik.github.io/preENM/reference/plot_variable_sets.md), [`write_variable_selection()`](https://kkonowalik.github.io/preENM/reference/write_variable_selection.md) |
| Records | [6](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#imprecise-records-keep-propagate-or-drop) | **Coordinate uncertainty in environmental terms**, set beside the error of the predictors: keep, propagate (jittered replicates) or drop | [`uncertainty_environment()`](https://kkonowalik.github.io/preENM/reference/uncertainty_environment.md), [`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md), [`plot_jitter()`](https://kkonowalik.github.io/preENM/reference/plot_jitter.md), [`write_jitter()`](https://kkonowalik.github.io/preENM/reference/write_jitter.md) |
| Sampling bias | [7](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#one-point-per-raster-cell-and-background-points) | **One point per raster cell, background points** | [`merge_occurrences()`](https://kkonowalik.github.io/preENM/reference/merge_occurrences.md), [`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md), [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md) |
| Sampling bias | [8](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#environmental-thinning-and-thinning-by-distance) | **Environmental thinning**, keeping the records’ environmental coverage, **thinning by distance**, replicate thinning and record weights | [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md), [`plot_env_thinning()`](https://kkonowalik.github.io/preENM/reference/plot_env_thinning.md), [`write_env_thinning()`](https://kkonowalik.github.io/preENM/reference/write_env_thinning.md), [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md), [`record_weights()`](https://kkonowalik.github.io/preENM/reference/record_weights.md) |
| Sampling bias | [9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort) | **Background strategies and recording effort**, target-group background, background thickening, effort from accessibility, effort as a covariate, how many background points | `sample_background(method = )`, [`gbif_effort_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_sql.md), [`gbif_target_group_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_target_group_sql.md), [`download_gbif_effort()`](https://kkonowalik.github.io/preENM/reference/download_gbif_effort.md), [`gbif_effort_rasters()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_rasters.md), [`accessibility_effort()`](https://kkonowalik.github.io/preENM/reference/accessibility_effort.md), [`effort_layers()`](https://kkonowalik.github.io/preENM/reference/effort_layers.md), [`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md), [`plot_background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/plot_background_sufficiency.md), [`target_group_check()`](https://kkonowalik.github.io/preENM/reference/target_group_check.md), [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md), [`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md) |
| Sampling bias | [10](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#which-bias-correction-sensitivity-of-the-data-design) | **Aggregation of the records** at several grains, and **bias-correction sensitivity**: thinning and background choices compared | [`sampling_aggregation()`](https://kkonowalik.github.io/preENM/reference/sampling_aggregation.md), [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md), [`plot_bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_bias_sensitivity.md) |
| Design checks | [11](https://kkonowalik.github.io/preENM/articles/design-checks.html#checking-that-the-niche-is-not-truncated-by-m) | **Niche truncation by M** and what to do about it (extend M, donor regions, nested datasets); **niche contiguity** with the climate available today, in two dimensions | [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md), [`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md), [`classify_points()`](https://kkonowalik.github.io/preENM/reference/classify_points.md), [`unfilled_records()`](https://kkonowalik.github.io/preENM/reference/unfilled_records.md), [`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md), [`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md) and their plots |
| Design checks | [12](https://kkonowalik.github.io/preENM/articles/design-checks.html#are-the-selected-predictors-better-than-random-variables) | **Predictors against random variables** | [`variable_relevance()`](https://kkonowalik.github.io/preENM/reference/variable_relevance.md), [`random_variables()`](https://kkonowalik.github.io/preENM/reference/random_variables.md), [`compare_to_random()`](https://kkonowalik.github.io/preENM/reference/compare_to_random.md), [`coordinate_layers()`](https://kkonowalik.github.io/preENM/reference/coordinate_layers.md) |
| Design checks | [13](https://kkonowalik.github.io/preENM/articles/design-checks.html#does-the-design-depend-on-the-grain) | **Grain sensitivity** of records, uncertainty, correlation and the selected variables | [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md), [`plot_grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_grain_sensitivity.md), [`write_grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/write_grain_sensitivity.md) |
| Design checks | [13.1](https://kkonowalik.github.io/preENM/articles/design-checks.html#niche-breadth-and-shape-across-grains) | **Niche breadth and shape across grains**: how much the niche the records describe changes with the cell size | [`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md), [`plot_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/plot_niche_scaling.md), [`write_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/write_niche_scaling.md) |
| Design checks | [14](https://kkonowalik.github.io/preENM/articles/design-checks.html#mapping-where-a-projection-extrapolates) | **Extrapolation risk of projections** (ExDet, MOP, area of applicability, training point density, Shape, compared; coverage by surveys; disappearing and new conditions) | [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md), [`plot_extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/plot_extrapolation_risk.md), [`environment_shift()`](https://kkonowalik.github.io/preENM/reference/environment_shift.md) |
| Design checks | [15](https://kkonowalik.github.io/preENM/articles/design-checks.html#final-checks-sample-size-and-climate-period) | **Final checks**: sample size, record years against the climate period; all diagnostics in one report | [`check_sample_size()`](https://kkonowalik.github.io/preENM/reference/check_sample_size.md), [`match_climate_period()`](https://kkonowalik.github.io/preENM/reference/match_climate_period.md), [`assess_enm_data()`](https://kkonowalik.github.io/preENM/reference/assess_enm_data.md) |
| Design checks | [15.1](https://kkonowalik.github.io/preENM/articles/design-checks.html#how-many-runs-and-background-sets-a-pilot-before-the-full-run) | **How many runs and background sets** are enough: the Monte Carlo error of the ensemble from a pilot, per algorithm, and the cheapest design for the mean, binary or SD map, importance or scores | [`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md), [`plot_replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/plot_replicate_sufficiency.md), [`write_replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/write_replicate_sufficiency.md) |
| Export | [16](https://kkonowalik.github.io/preENM/articles/design-checks.html#preparing-data-for-integrated-models) | **Data for integrated SDMs** (presence-only, presence-absence and counts for intSDM, PointedSDMs or biomod2) | `merge_occurrences(data_type = )`, [`export_integrated()`](https://kkonowalik.github.io/preENM/reference/export_integrated.md), [`write_integrated()`](https://kkonowalik.github.io/preENM/reference/write_integrated.md) |
| **After fitting** |  |  |  |
| Evaluation | [17](https://kkonowalik.github.io/preENM/articles/evaluation.html#evaluating-and-selecting-models) | **Evaluating and selecting models**: any metrics, Pareto front or minimum values, bootstrap | [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md), [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md), [`plot_pareto()`](https://kkonowalik.github.io/preENM/reference/plot_pareto.md), [`plot_selection()`](https://kkonowalik.github.io/preENM/reference/plot_selection.md) |
| Evaluation | [17.3](https://kkonowalik.github.io/preENM/articles/evaluation.html#prediction-scales-0-1-0-100-0-1000) | **Prediction scales** recognised per model, one scale for all maps of a model; 0-100 and 0-1000 rescaled to 0-1 | `rescale = TRUE`, or the scale itself (e.g. `rescale = 1000`), in [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md), [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md), … |
| Evaluation | [17.5](https://kkonowalik.github.io/preENM/articles/evaluation.html#how-the-selection-works) | **How the selection works** (Pareto front, compromise distance, bootstrap robustness) | [`pareto_rank()`](https://kkonowalik.github.io/preENM/reference/pareto_rank.md) |
| Evaluation | [17.6](https://kkonowalik.github.io/preENM/articles/evaluation.html#plotting-any-metrics-zoom-and-3-d) | **Plotting any metrics**, zoom on the best models, 3-D | [`plot_models()`](https://kkonowalik.github.io/preENM/reference/plot_models.md), `plot(sel)` |
| Evaluation | [18.1](https://kkonowalik.github.io/preENM/articles/evaluation.html#calibration-can-the-predictions-be-read-as-probabilities) | **Calibration** (reliability diagram, calibration slope and intercept, Brier decomposition) and **recalibration** (isotonic or Platt, cross-validated) | [`calibration_curve()`](https://kkonowalik.github.io/preENM/reference/calibration_curve.md), [`brier_decompose()`](https://kkonowalik.github.io/preENM/reference/brier_decompose.md), [`brier_score()`](https://kkonowalik.github.io/preENM/reference/brier_score.md), [`plot_calibration()`](https://kkonowalik.github.io/preENM/reference/plot_calibration.md), [`recalibrate()`](https://kkonowalik.github.io/preENM/reference/recalibrate.md), [`plot_recalibrate()`](https://kkonowalik.github.io/preENM/reference/plot_recalibrate.md) |
| Evaluation | [18.2](https://kkonowalik.github.io/preENM/articles/evaluation.html#the-boyce-index-with-few-presences) | **Boyce index with few presences** (smoothed P/E curve, bootstrap interval) | `boyce_index(smooth = , n_boot = )`, [`plot_boyce()`](https://kkonowalik.github.io/preENM/reference/plot_boyce.md) |
| Evaluation | [18.3](https://kkonowalik.github.io/preENM/articles/evaluation.html#response-curves-are-they-ecologically-plausible) | **Plausibility of response curves** | [`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md), [`plot_response_check()`](https://kkonowalik.github.io/preENM/reference/plot_response_check.md) |
| Evaluation | [18.4](https://kkonowalik.github.io/preENM/articles/evaluation.html#is-variable-importance-stable) | **Stability of variable importance** across algorithms, runs and regions | [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md), [`plot_importance_stability()`](https://kkonowalik.github.io/preENM/reference/plot_importance_stability.md) |
| Evaluation | [18.5](https://kkonowalik.github.io/preENM/articles/evaluation.html#do-the-responses-agree-between-regions-periods-or-folds) | **Stability of response curves** between regions, periods or folds, within their shared support | [`response_stability()`](https://kkonowalik.github.io/preENM/reference/response_stability.md), [`plot_response_stability()`](https://kkonowalik.github.io/preENM/reference/plot_response_stability.md) |
| Validation | [19](https://kkonowalik.github.io/preENM/articles/validation.html#cross-validation-and-temporal-validation-the-full-workflow) | **Cross-validation**: spatial or environmental folds, held-out metrics | [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md), [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md), [`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md), [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md) |
| Validation | [19.1](https://kkonowalik.github.io/preENM/articles/validation.html#auditing-the-folds-leakage-separation-and-spatial-sorting-bias) | **Auditing the folds** (leakage, separation, spatial sorting bias) | [`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md), [`plot_folds()`](https://kkonowalik.github.io/preENM/reference/plot_folds.md), [`spatial_sorting_bias()`](https://kkonowalik.github.io/preENM/reference/spatial_sorting_bias.md) |
| Validation | [19.2](https://kkonowalik.github.io/preENM/articles/validation.html#other-fold-designs-and-how-much-they-change-the-result) | **Other fold designs** (buffered, groups, periods, shifted blocks), how much the evaluation depends on the design, geographic-distance null | [`buffer_exclusion()`](https://kkonowalik.github.io/preENM/reference/buffer_exclusion.md), [`group_folds()`](https://kkonowalik.github.io/preENM/reference/group_folds.md), [`temporal_folds()`](https://kkonowalik.github.io/preENM/reference/temporal_folds.md), [`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md), [`plot_cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_cv_sensitivity.md), [`geographic_null()`](https://kkonowalik.github.io/preENM/reference/geographic_null.md) |
| Validation | [19.3](https://kkonowalik.github.io/preENM/articles/validation.html#where-does-the-model-fail-the-worst-fold-and-error-against-distance) | **Where the model fails**: the worst fold, discrimination and calibration per fold, error against distance, errors by stratum | [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md), [`plot_worst_fold()`](https://kkonowalik.github.io/preENM/reference/plot_worst_fold.md), `plot_folds(highlight = )` |
| Validation | [19.4](https://kkonowalik.github.io/preENM/articles/validation.html#does-the-model-still-work-in-novel-conditions-accuracy-by-novelty) | **Accuracy in novel conditions**: up to which novelty or survey coverage the model still works, with any metric, for one or many species, as a graph and a map | [`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md), [`plot_accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/plot_accuracy_by_novelty.md), [`write_accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/write_accuracy_by_novelty.md) |
| Validation | [19.5](https://kkonowalik.github.io/preENM/articles/validation.html#fossil-temporal-validation) | **Validation with fossil records** (hindcasts), including records such as pollen types that cover several species | [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md), [`combine_taxa()`](https://kkonowalik.github.io/preENM/reference/combine_taxa.md), [`download_neotoma()`](https://kkonowalik.github.io/preENM/reference/download_neotoma.md), [`neotoma_records()`](https://kkonowalik.github.io/preENM/reference/neotoma_records.md), [`calibrate_radiocarbon()`](https://kkonowalik.github.io/preENM/reference/calibrate_radiocarbon.md), [`age_slice_weights()`](https://kkonowalik.github.io/preENM/reference/age_slice_weights.md), [`fossil_site_bins()`](https://kkonowalik.github.io/preENM/reference/fossil_site_bins.md), [`site_bin_slices()`](https://kkonowalik.github.io/preENM/reference/site_bin_slices.md) |
| Validation | [20](https://kkonowalik.github.io/preENM/articles/validation.html#testing-the-models-against-sampling-bias) | **Significance against sampling bias** | [`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md) |
| Maps | [21](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#ensembles-and-disagreement) | **Ensemble** of the selected models and the disagreement between them; the methods compared | [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md), [`plot_ensemble()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble.md), [`plot_ensemble_pca()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble_pca.md), [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md) |
| Maps | [22](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#thresholds-how-much-does-the-mapped-range-depend-on-the-rule) | **Thresholds under several rules** and the cells on which they agree | [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md), [`threshold_agreement()`](https://kkonowalik.github.io/preENM/reference/threshold_agreement.md), [`plot_thresholds()`](https://kkonowalik.github.io/preENM/reference/plot_thresholds.md) |
| Maps | [23](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#range-metrics-for-conservation-assessment) | **Range metrics** (EOO, AOO, locations, fragmentation) per threshold rule, change, IUCN thresholds | [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md), [`plot_range_metrics()`](https://kkonowalik.github.io/preENM/reference/plot_range_metrics.md), [`write_range_metrics()`](https://kkonowalik.github.io/preENM/reference/write_range_metrics.md) |
| Maps | [23.1](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#how-fast-does-the-range-move-biotic-velocity) | **Biotic velocity**: speed and direction of the centroid, the two margins and elevation between periods; maps of cell-by-cell forward and backward velocity | [`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md), [`plot_biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_biotic_velocity.md), [`write_biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/write_biotic_velocity.md) |
| Maps | [23.2](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#velocity-without-a-threshold-continuous-suitability) | **Suitability velocity** without a threshold: maps of the distance to the nearest cell at least as suitable (levels chosen by convergence), or bioclimatic (gradient) velocity | [`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md), [`plot_suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_suitability_velocity.md) |
| Maps | [23.3](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#how-fast-does-the-climate-move-climate-velocity) | **Climate velocity**: maps of the distance to the nearest climate analogue, forward and backward, disappearing and novel climates, and how much it depends on the bins | [`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md), [`plot_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity.md), [`write_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/write_climate_velocity.md), [`climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity_sensitivity.md) |
| Maps | [23.4](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#where-has-suitability-risen-or-fallen-trends-over-a-time-series) | **Trend of suitability over a time series**: slope, change over the period and fit of a straight line per cell; gain, loss and little change | [`suitability_trend()`](https://kkonowalik.github.io/preENM/reference/suitability_trend.md), [`plot_suitability_trend()`](https://kkonowalik.github.io/preENM/reference/plot_suitability_trend.md), [`write_suitability_trend()`](https://kkonowalik.github.io/preENM/reference/write_suitability_trend.md) |
| Projections | [24](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#is-a-projected-change-driven-by-the-data-or-by-the-study-design) | **Design bias of projections** (models of random points with the records’ sampling bias) | [`null_occurrences()`](https://kkonowalik.github.io/preENM/reference/null_occurrences.md), [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md), [`plot_transfer_bias()`](https://kkonowalik.github.io/preENM/reference/plot_transfer_bias.md) |
| Projections | [25](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#which-source-of-uncertainty-dominates-a-set-of-projections) | **Partitioning projection uncertainty** (GCM, scenario, algorithm, run) | [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md), [`plot_partition()`](https://kkonowalik.github.io/preENM/reference/plot_partition.md) |
| Projections | [25.1](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#spread-due-to-coordinate-error) | **Spread due to coordinate error**, compared with the disagreement between models | [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md), [`plot_coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/plot_coordinate_spread.md) |
| Projections | [26](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#where-are-the-data-too-sparse-to-trust-a-prediction) | **Maps of biogeographical ignorance** from recording effort, joint map with suitability | [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md), [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md), [`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md), [`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md), [`plot_ignorance()`](https://kkonowalik.github.io/preENM/reference/plot_ignorance.md) |
| Uncertainty | [27](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#all-sources-of-uncertainty-side-by-side) | **All sources of uncertainty side by side** (coordinates, models, novelty, ignorance, projections), their correlations, an optional index and the dominant source | [`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md), [`plot_reliability_report()`](https://kkonowalik.github.io/preENM/reference/plot_reliability_report.md) |
| Uncertainty | [28](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#do-the-diagnostics-work-benchmarking-against-known-truth) | **Benchmarking the diagnostics against known truth**: paired, split by scenario, error prediction and decision value at matched retention, combined layer against its best component, negative controls, prediction stability across replicates, truncation scenario set, reusable bundle | [`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md), [`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md), [`truncation_scenario_set()`](https://kkonowalik.github.io/preENM/reference/truncation_scenario_set.md), [`benchmark_truth()`](https://kkonowalik.github.io/preENM/reference/benchmark_truth.md), [`negative_control_truth()`](https://kkonowalik.github.io/preENM/reference/negative_control_truth.md), [`write_benchmark_bundle()`](https://kkonowalik.github.io/preENM/reference/write_benchmark_bundle.md) and plot |
| Comparison | [29](https://kkonowalik.github.io/preENM/articles/niches-and-reporting.html#how-different-are-the-niches-of-two-groups) | **Niche overlap** between species, lineages or cytotypes, how reliable each niche is, which is broader (also with unequal numbers of records), and the sensitivity to methodological choices | [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md), [`overlap_scenarios()`](https://kkonowalik.github.io/preENM/reference/overlap_scenarios.md), [`plot_niche_overlap()`](https://kkonowalik.github.io/preENM/reference/plot_niche_overlap.md), [`prediction_overlap()`](https://kkonowalik.github.io/preENM/reference/prediction_overlap.md) |
| Reporting | [30](https://kkonowalik.github.io/preENM/articles/niches-and-reporting.html#reporting-with-odmap-and-rmms) | **Reporting** (ODMAP protocol and RMMS metadata filled from the workflow) | [`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md), [`rmm_table()`](https://kkonowalik.github.io/preENM/reference/rmm_table.md) |
| Reporting | [30.1](https://kkonowalik.github.io/preENM/articles/niches-and-reporting.html#scoring-a-study-against-the-standards-for-biodiversity-assessments) | **Scoring a study against the standards** for biodiversity assessments (Araujo et al. 2019): which functions supply the evidence for each aspect | [`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md) and the functions listed there |
| With biomod2 | [article](https://kkonowalik.github.io/preENM/articles/biomod2.html) | **preENM’s records, background sets, predictors and folds as biomod2 arguments**; biomod2’s predictions and variable importance back into preENM | [`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md), [`biomod2_cv()`](https://kkonowalik.github.io/preENM/reference/biomod2_cv.md) |
| With other programs | [article](https://kkonowalik.github.io/preENM/articles/other-software.html) | **The same design for Maxent (Java), ENMeval, predicts and dismo, sdm, flexsdm, tidysdm, ENMTools, voluModel (3D) and Wallace**: files or arguments in each program’s format, with preENM’s folds; Maxent’s results read back | [`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md), [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md), [`to_enmeval()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md), [`to_predicts()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md), [`to_sdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md), [`to_flexsdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md), [`to_tidysdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md), [`to_enmtools()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md), [`to_volumodel()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md), [`to_wallace()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md) |
| Joint models (Hmsc) | [article](https://kkonowalik.github.io/preENM/articles/hmsc.html) | **Joint species distribution models**: a site x species matrix from opportunistic records (one or several GBIF downloads), keeping cells with a complete inventory; the arguments of Hmsc with preENM’s folds; Hmsc predictions back as maps for evaluation | [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md), [`plot_community_matrix()`](https://kkonowalik.github.io/preENM/reference/plot_community_matrix.md), [`write_community_matrix()`](https://kkonowalik.github.io/preENM/reference/write_community_matrix.md), [`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md), [`hmsc_grid()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md), [`hmsc_maps()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md) |

Inputs can be GeoTIFF paths, `terra` rasters, CSV files or `sf` objects.
Points are re-projected to each raster automatically.

**The result of one step is the input of the next**, without unpacking
or retyping: thinned records, M, the linking distance, the block size,
the selected predictors, the maps of an ensemble and the thresholds are
all taken as they are
([list](https://kkonowalik.github.io/preENM/reference/step_results.html)):

``` r

occ   <- filter_occurrences(read_gbif("download.zip"))
m     <- delimit_m(occ)                               # the kept records
env_m <- crop_to_m(env, m)
vs    <- select_variables(sample_environment(list(present = env_m)))
env_s <- env_m[[kept(vs)]]                            # the best set
th    <- thin_environment(occ, env_s)
folds <- spatial_folds(th, k = 5, block_size = suggest_block_size(env_s, points = th))
```

**Every figure can be saved** by the function that draws it: add
`file = "figure.pdf"` (or `.png`, `.jpeg`, `.tiff`, `.svg`),
`file = c("figure.png", "figure.pdf")` for several formats, or a name
without extension (`file = "figure"`) for both PNG and PDF; `width` and
`height` set the size in pixels (e.g. `width = 2100, height = 1500`; PDF
and SVG files get the same size at 300 pixels per inch). The plot is
still returned and can be changed further with ggplot2.

## How much does the result depend on your choices?

Many steps rest on a choice that the data do not settle. For each of
them preENM runs the step under the reasonable alternatives and reports
how much the result changes, and whether the conclusion stays the same.
Together these sensitivity analyses are what preENM adds to the
modelling software; report them with the result. When a step was run
under alternatives, its printout ends by naming the choice it tests, and
[`?sensitivity_analyses`](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md)
lists them all. Choices that only fitted models can judge, such as the
predictor set or model settings, are compared after modelling
([more](https://kkonowalik.github.io/preENM/articles/sensitivity.html#choices-without-a-function-of-their-own)).

| Choice | Function | Section |
|----|----|----|
| Filter thresholds for the records | [`filter_sensitivity()`](https://kkonowalik.github.io/preENM/reference/filter_sensitivity.md) | [1](https://kkonowalik.github.io/preENM/articles/records-and-m.html#point-filtering) |
| How M is delimited and how far it extends; what L rests on | [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md), [`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md), [`linking_stability()`](https://kkonowalik.github.io/preENM/reference/linking_stability.md) | [2](https://kkonowalik.github.io/preENM/articles/records-and-m.html#accessible-area-m) |
| The weight function of the smooth seasonal indices | [`weight_sensitivity()`](https://kkonowalik.github.io/preENM/reference/weight_sensitivity.md) | [4.2](https://kkonowalik.github.io/preENM/articles/predictors.html#composite-bioclimatic-variables-and-smooth-substitutes) |
| The climate data product | [`climate_source_compare()`](https://kkonowalik.github.io/preENM/reference/climate_source_compare.md) | [4.3](https://kkonowalik.github.io/preENM/articles/predictors.html#which-climate-product-comparing-sources-before-choosing-one) |
| Where imprecise records really lie | [`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md), [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md) | [6](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#imprecise-records-keep-propagate-or-drop), [25.1](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#spread-due-to-coordinate-error) |
| Which records survive thinning | `thin_distance(n_rep = )`, `thin_environment(n_rep = )` | [8](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#environmental-thinning-and-thinning-by-distance) |
| The number of background points | [`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md) | [9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort) |
| The identity of the collectors behind an observer-weighted background | [`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md) | [9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort) |
| The thinning and background design | [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md) | [10](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#which-bias-correction-sensitivity-of-the-data-design) |
| The margin that defines the edge of M | `niche_truncation(edge_check = )` | [11](https://kkonowalik.github.io/preENM/articles/design-checks.html#checking-that-the-niche-is-not-truncated-by-m) |
| The grain of the rasters | [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md), [`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md) | [13](https://kkonowalik.github.io/preENM/articles/design-checks.html#does-the-design-depend-on-the-grain), [13.1](https://kkonowalik.github.io/preENM/articles/design-checks.html#niche-breadth-and-shape-across-grains) |
| The number of runs and background sets | [`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md) | [15.1](https://kkonowalik.github.io/preENM/articles/design-checks.html#how-many-runs-and-background-sets-a-pilot-before-the-full-run) |
| The evaluation points behind the ranking of models | `evaluate_models(n_boot = )` | [17.5](https://kkonowalik.github.io/preENM/articles/evaluation.html#how-the-selection-works) |
| Algorithm, run and region behind variable importance | [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md) | [18.4](https://kkonowalik.github.io/preENM/articles/evaluation.html#is-variable-importance-stable) |
| Region, period or fold behind the response curves | [`response_stability()`](https://kkonowalik.github.io/preENM/reference/response_stability.md) | [18.5](https://kkonowalik.github.io/preENM/articles/evaluation.html#do-the-responses-agree-between-regions-periods-or-folds) |
| The cross-validation design | [`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md) | [19.2](https://kkonowalik.github.io/preENM/articles/validation.html#other-fold-designs-and-how-much-they-change-the-result) |
| How the ensemble is built | [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md) | [21](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#ensembles-and-disagreement) |
| The threshold rule | [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md), [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md), [`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md) | [22](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#thresholds-how-much-does-the-mapped-range-depend-on-the-rule), [23](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#range-metrics-for-conservation-assessment), [23.1](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#how-fast-does-the-range-move-biotic-velocity) |
| The bin width of a climate match | [`climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity_sensitivity.md) | [23.3](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#how-fast-does-the-climate-move-climate-velocity) |
| Data versus study design in a projected change | [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md) | [24](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#is-a-projected-change-driven-by-the-data-or-by-the-study-design) |
| Data, algorithm, climate model and scenario | [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md) | [25](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#which-source-of-uncertainty-dominates-a-set-of-projections) |
| Background, space and smoothing of a niche comparison | [`overlap_scenarios()`](https://kkonowalik.github.io/preENM/reference/overlap_scenarios.md) | [29](https://kkonowalik.github.io/preENM/articles/niches-and-reporting.html#how-different-are-the-niches-of-two-groups) |

## How preENM is tested

Every function has unit tests with known answers, including the
published equations of the indices and metrics. The `validation/` folder
of the repository holds simulation studies of the methods with known
truth (the linking-distance M, environmental thinning, extrapolation
diagnostics with a clustered reference, the handling of wrong inputs)
and their results, including the conditions in which the methods fail;
see `validation/README.md`.

The converters are also run with the modelling programs themselves, from
the data design to the predictions read back, and the held-out scores of
biomod2’s runs are compared with those that biomod2 reports. The
versions are in the notes of the articles [on
biomod2](https://kkonowalik.github.io/preENM/articles/biomod2.html#notes),
[on other
programs](https://kkonowalik.github.io/preENM/articles/other-software.html#notes)
and [on
Hmsc](https://kkonowalik.github.io/preENM/articles/hmsc.html#notes).

For version 2.95.0 all tests were also run on Windows (R 4.4.1) with
these programs installed, Maxent 3.4.4 and biomod2 4.3-4-8 among them,
and so were the code of the articles and the downloads (CHELSA,
CHELSA-TraCE21k, SoilGrids, Neotoma, GBIF recording effort, shoreline,
land cover, ecoregions) for small regions, and
[`aggregate_ghs()`](https://kkonowalik.github.io/preENM/reference/aggregate_ghs.md)
with the GHS-BUILT-S file of 2030. For version 2.95.1 all tests, Maxent,
biomod2 and the downloads of CHELSA, CHELSA-TraCE21k, SoilGrids, Neotoma
and the regions were run there again.

## Citation

The package is still under development. You can use it but some
functions may be upgraded or added in the near future, so there is no
formal publication describing it yet. If you use it, please cite the
software, archived on Zenodo, and, especially if you use the
model-selection method, the paper (both in `citation("preENM")`):

> Konowalik, K. (2026). preENM: Data Preparation, Diagnostics and
> Evaluation for Ecological Niche and Species Distribution Models. R
> package, Zenodo. <https://doi.org/10.5281/zenodo.25007923>

> Konowalik, K., Nosol, A. (2021). Evaluation metrics and validation of
> presence-only species distribution models based on distributional maps
> with varying coverage. *Scientific Reports* 11, 1482.
> <https://doi.org/10.1038/s41598-020-80062-1> (free to read:
> <https://rdcu.be/cjB5b>)

Depending on the module you use, `preENM` relies on several other R
packages - such as `terra`, `CoordinateCleaner`, `ggplot2` and others.
Please cite these underlying packages in your work as well.
Additionally, most functions are based on published methodologies, so we
recommend citing the original papers too.

Thanks and good luck with modelling!
