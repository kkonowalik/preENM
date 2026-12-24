# Package index

## Overview

The package, simulated data and the sensitivity analyses

- [`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md)
  : Arguments for biomod2 from a preENM data design
- [`biomod2_cv()`](https://kkonowalik.github.io/preENM/reference/biomod2_cv.md)
  : Held-out predictions of biomod2 for preENM
- [`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  [`to_enmeval()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  [`to_flexsdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  [`to_predicts()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  [`to_sdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  [`to_tidysdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  [`to_wallace()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  [`to_enmtools()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  [`to_volumodel()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  : Hand a preENM data design to other modelling software
- [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md)
  : Build a site-by-species matrix for joint models from occurrence
  records
- [`plot_community_matrix()`](https://kkonowalik.github.io/preENM/reference/plot_community_matrix.md)
  : Plot the completeness of the cells and the matrix it gives
- [`write_community_matrix()`](https://kkonowalik.github.io/preENM/reference/write_community_matrix.md)
  : Write a community matrix to CSV files
- [`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md)
  : Arguments for Hmsc (joint species distribution models) from preENM
- [`hmsc_grid()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md)
  [`hmsc_maps()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md)
  : Prepare a grid for Hmsc predictions, and turn them into maps
- [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md)
  : Read the results of the Maxent Java program
- [`sensitivity_analyses`](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md)
  [`sensitivity`](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md)
  : How much does the result depend on the analyst's choices?
- [`step_results`](https://kkonowalik.github.io/preENM/reference/step_results.md)
  : The result of one step as the input of the next
- [`simulate_enm_data()`](https://kkonowalik.github.io/preENM/reference/simulate_enm_data.md)
  : Simulate example data for trying the package

## Records

Name matching, filtering and the records (article: Records and the
accessible area)

- [`aggregate_ghs()`](https://kkonowalik.github.io/preENM/reference/aggregate_ghs.md)
  : Aggregate GHS-BUILT-S to ~1 km settlement layers
- [`download_landcover()`](https://kkonowalik.github.io/preENM/reference/download_landcover.md)
  : Download ~1 km land-cover layers (built-up, cropland, water)
- [`download_shoreline()`](https://kkonowalik.github.io/preENM/reference/download_shoreline.md)
  : Download a detailed shoreline (GSHHG land polygons)
- [`filter_layers()`](https://kkonowalik.github.io/preENM/reference/filter_layers.md)
  : External layers for occurrence filtering
- [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
  : Filter occurrence records with transparent, ordered rules
- [`filter_report()`](https://kkonowalik.github.io/preENM/reference/filter_report.md)
  : Summary tables of a filtering run
- [`filter_sensitivity()`](https://kkonowalik.github.io/preENM/reference/filter_sensitivity.md)
  : How many records would a threshold remove?
- [`filter_settings()`](https://kkonowalik.github.io/preENM/reference/filter_settings.md)
  : Settings for occurrence filtering
- [`filter_tests()`](https://kkonowalik.github.io/preENM/reference/filter_tests.md)
  : All filtering tests, in the order they are run
- [`match_names()`](https://kkonowalik.github.io/preENM/reference/match_names.md)
  : Match the scientific names of occurrence records to a taxonomic
  backbone
- [`read_gbif()`](https://kkonowalik.github.io/preENM/reference/read_gbif.md)
  : Read a GBIF occurrence download
- [`record_fate()`](https://kkonowalik.github.io/preENM/reference/record_fate.md)
  : Fate of selected records
- [`record_provenance()`](https://kkonowalik.github.io/preENM/reference/record_provenance.md)
  : Which providers do the retained records come from?
- [`cite_occurrences()`](https://kkonowalik.github.io/preENM/reference/cite_occurrences.md)
  : Citations of the datasets behind the retained records
- [`write_provenance()`](https://kkonowalik.github.io/preENM/reference/write_provenance.md)
  : Write the provenance of the records
- [`write_filter_results()`](https://kkonowalik.github.io/preENM/reference/write_filter_results.md)
  : Write the results of a filtering run to CSV files

## Accessible area (M)

Delimiting M and cutting rasters to it

- [`class_polygons()`](https://kkonowalik.github.io/preENM/reference/class_polygons.md)
  : Polygons of selected raster classes
- [`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md)
  : Crop and mask many raster files to M (or any polygon), safely and on
  disk
- [`crop_to_m()`](https://kkonowalik.github.io/preENM/reference/crop_to_m.md)
  : Clip rasters to the accessible area (M)
- [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
  : Delimit the accessible area (M) from occurrence records
- [`download_regions()`](https://kkonowalik.github.io/preENM/reference/download_regions.md)
  : Download biogeographic regions for an accessible area
- [`koppen_geiger_labels()`](https://kkonowalik.github.io/preENM/reference/koppen_geiger_labels.md)
  : Koppen-Geiger class labels
- [`linking_distance()`](https://kkonowalik.github.io/preENM/reference/linking_distance.md)
  : Linking distance of occurrence records
- [`linking_stability()`](https://kkonowalik.github.io/preENM/reference/linking_stability.md)
  : Stability of the linking distance L
- [`m_availability()`](https://kkonowalik.github.io/preENM/reference/m_availability.md)
  : How evenly does M offer the conditions the species occupies?
- [`m_class_shares()`](https://kkonowalik.github.io/preENM/reference/m_class_shares.md)
  : Shares of raster classes within M (e.g. Koppen-Geiger climates)
- [`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md)
  : Smallest calibration area whose environment has stabilised
- [`m_report()`](https://kkonowalik.github.io/preENM/reference/m_report.md)
  : Report of an accessible area (M)
- [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md)
  : Compare several M scenarios
- [`m_simulate()`](https://kkonowalik.github.io/preENM/reference/m_simulate.md)
  : Accessible area (M) by simulating dispersal from the records
- [`plot(`*`<m_minimal>`*`)`](https://kkonowalik.github.io/preENM/reference/plot.m_minimal.md)
  : Plot the stabilisation of the environment with the extent
- [`plot(`*`<m_simulation>`*`)`](https://kkonowalik.github.io/preENM/reference/plot.m_simulation.md)
  : Plot a simulated accessible area
- [`plot_linking()`](https://kkonowalik.github.io/preENM/reference/plot_linking.md)
  : Plot the linking-distance diagnostics
- [`plot_linking_stability()`](https://kkonowalik.github.io/preENM/reference/plot_linking_stability.md)
  : Plot the stability of the linking distance L
- [`plot_m_area()`](https://kkonowalik.github.io/preENM/reference/plot_m_area.md)
  : Preview of an accessible area (M) or of M scenarios
- [`plot_m_availability()`](https://kkonowalik.github.io/preENM/reference/plot_m_availability.md)
  : Plot the availability of the records' conditions in M
- [`plot_survey_area()`](https://kkonowalik.github.io/preENM/reference/plot_survey_area.md)
  : Plot the survey area of a target group
- [`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md)
  : Where was the species looked for? The survey area of a target group
- [`write_m_area()`](https://kkonowalik.github.io/preENM/reference/write_m_area.md)
  : Write an accessible area (M) and its reports to files

## Predictors

Climate indices, climate products, terrain and soil, and the selection
of predictors across periods and regions

- [`anomaly_climate()`](https://kkonowalik.github.io/preENM/reference/anomaly_climate.md)
  : Past climate from present climate and a climate-model anomaly
- [`best_sets()`](https://kkonowalik.github.io/preENM/reference/best_sets.md)
  : The best variable sets of a selection
- [`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md)
  : Where do the quarter-selected bioclimatic variables switch quarters?
- [`chelsa_monthly_urls()`](https://kkonowalik.github.io/preENM/reference/chelsa_monthly_urls.md)
  : URLs of CHELSA V2.1 monthly climatologies
- [`climate_index_names()`](https://kkonowalik.github.io/preENM/reference/climate_index_names.md)
  : Names of the climate indices, by group
- [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  : Derived climate variables from monthly climatologies
- [`climate_source_compare()`](https://kkonowalik.github.io/preENM/reference/climate_source_compare.md)
  : Compare climate products at the records and across M
- [`correlation_by_region()`](https://kkonowalik.github.io/preENM/reference/correlation_by_region.md)
  : Correlation of the variables inside every region
- [`download_chelsa_monthly()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_monthly.md)
  : Download CHELSA V2.1 monthly climatologies, optionally for a region
  only
- [`download_chelsa_trace21k()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_trace21k.md)
  : Download CHELSA-TraCE21k for past periods, optionally for a region
  only
- [`download_soilgrids()`](https://kkonowalik.github.io/preENM/reference/download_soilgrids.md)
  : Download SoilGrids soil layers for a region
- [`monthly_files()`](https://kkonowalik.github.io/preENM/reference/monthly_files.md)
  : Find the 12 monthly files of a variable
- [`plot_bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/plot_bioclim_quarters.md)
  : Map the quarters selected by bioclimatic variables
- [`plot_climate_sources()`](https://kkonowalik.github.io/preENM/reference/plot_climate_sources.md)
  : Plot a comparison of climate products
- [`plot_correlation()`](https://kkonowalik.github.io/preENM/reference/plot_correlation.md)
  : Heatmap of the correlations between variables
- [`plot_variable_sets()`](https://kkonowalik.github.io/preENM/reference/plot_variable_sets.md)
  : Plot the scored variable sets
- [`plot_variable_tree()`](https://kkonowalik.github.io/preENM/reference/plot_variable_tree.md)
  : Dendrogram of the variables, with the best sets below it
- [`plot_weight_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_weight_sensitivity.md)
  : Plot the sensitivity of the seasonal indices to their weights
- [`recommend_sets()`](https://kkonowalik.github.io/preENM/reference/recommend_sets.md)
  : The outcome of a variable selection in plain words
- [`sample_environment()`](https://kkonowalik.github.io/preENM/reference/sample_environment.md)
  : Sample environmental values across periods, scenarios and regions
- [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  : Search all variable sets that pass collinearity limits in every
  period and region
- [`topo_indices()`](https://kkonowalik.github.io/preENM/reference/topo_indices.md)
  : Terrain indices from an elevation raster
- [`trace21k_id()`](https://kkonowalik.github.io/preENM/reference/trace21k_id.md)
  : CHELSA-TraCE21k time-slice ID of an age
- [`trace21k_time()`](https://kkonowalik.github.io/preENM/reference/trace21k_time.md)
  : Time steps of CHELSA-TraCE21k
- [`trace21k_urls()`](https://kkonowalik.github.io/preENM/reference/trace21k_urls.md)
  : URLs of CHELSA-TraCE21k files
- [`weight_sensitivity()`](https://kkonowalik.github.io/preENM/reference/weight_sensitivity.md)
  : How much do the weighted seasonal indices depend on the weight
  function?
- [`write_climate_sources()`](https://kkonowalik.github.io/preENM/reference/write_climate_sources.md)
  : Write a comparison of climate products to CSV files
- [`write_variable_selection()`](https://kkonowalik.github.io/preENM/reference/write_variable_selection.md)
  : Write a variable selection to files

## Imprecise records and sampling bias

Coordinate uncertainty, thinning, background and effort

- [`accessibility_effort()`](https://kkonowalik.github.io/preENM/reference/accessibility_effort.md)
  : Recording effort from accessibility: roads, paths, settlements,
  water
- [`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md)
  : How many background points are enough to represent the environment
  of M?
- [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md)
  : How do sampling-bias corrections change the data you will model?
- [`download_gbif_effort()`](https://kkonowalik.github.io/preENM/reference/download_gbif_effort.md)
  : Download a GBIF recording-effort table
- [`effort_layers()`](https://kkonowalik.github.io/preENM/reference/effort_layers.md)
  : Recording effort as a covariate, to fit and then hold constant
- [`gbif_effort_rasters()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_rasters.md)
  : Recording-effort rasters from a GBIF effort table
- [`gbif_effort_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_sql.md)
  : SQL query for a GBIF recording-effort layer
- [`gbif_target_group_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_target_group_sql.md)
  : SQL query for a GBIF target-group download
- [`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md)
  : Replicate datasets with each record moved within its coordinate
  uncertainty
- [`kept()`](https://kkonowalik.github.io/preENM/reference/kept.md)
  [`removed()`](https://kkonowalik.github.io/preENM/reference/kept.md) :
  Kept or removed records of a filtering or thinning run
- [`merge_occurrences()`](https://kkonowalik.github.io/preENM/reference/merge_occurrences.md)
  : Merge occurrence records from several sources
- [`outside_range()`](https://kkonowalik.github.io/preENM/reference/outside_range.md)
  : Flag values outside the calibration range (non-analog climate)
- [`plot_background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/plot_background_sufficiency.md)
  : Plot the saturation curve of background coverage
- [`plot_bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_bias_sensitivity.md)
  : Plot the designs of a bias-correction sensitivity analysis
- [`plot_env_thinning()`](https://kkonowalik.github.io/preENM/reference/plot_env_thinning.md)
  : Plot an environmental thinning
- [`plot_jitter()`](https://kkonowalik.github.io/preENM/reference/plot_jitter.md)
  : Plot how much the environment of each record varies when jittered
- [`plot_sampling_aggregation()`](https://kkonowalik.github.io/preENM/reference/plot_sampling_aggregation.md)
  : Plot the spatial aggregation of records across grains
- [`plot_target_group()`](https://kkonowalik.github.io/preENM/reference/plot_target_group.md)
  : Plot a target group check
- [`record_weights()`](https://kkonowalik.github.io/preENM/reference/record_weights.md)
  : Weights for records inversely proportional to their local density
- [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
  : Background (pseudo-absence) points: uniform, environmental,
  effort-based
- [`sampling_aggregation()`](https://kkonowalik.github.io/preENM/reference/sampling_aggregation.md)
  : Spatial aggregation of records at several grains
- [`target_group_check()`](https://kkonowalik.github.io/preENM/reference/target_group_check.md)
  : Does the target group share the focal species' observation process?
- [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md)
  : Resolve collector names into clusters of strings, with qualification
  levels
- [`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md)
  : How much does the observer-weighted background depend on who the
  collectors are?
- [`plot_collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_collector_sensitivity.md)
  : Plot the collector sensitivity of a background
- [`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md)
  : Keep one record per raster cell, centred in the cell
- [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md)
  : Thin records so that no two are closer than a distance
- [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)
  : Thin presence records in environmental space, keeping their
  environmental coverage
- [`uncertainty_environment()`](https://kkonowalik.github.io/preENM/reference/uncertainty_environment.md)
  : Coordinate uncertainty in environmental terms
- [`write_env_thinning()`](https://kkonowalik.github.io/preENM/reference/write_env_thinning.md)
  : Write an environmental thinning to files
- [`write_jitter()`](https://kkonowalik.github.io/preENM/reference/write_jitter.md)
  : Write jittered replicate datasets to CSV files

## Checking the design

Niche truncation, predictors against random variables, grain,
extrapolation, final checks, replicates

- [`assess_enm_data()`](https://kkonowalik.github.io/preENM/reference/assess_enm_data.md)
  : One report of the diagnostics of the data before modelling
- [`check_sample_size()`](https://kkonowalik.github.io/preENM/reference/check_sample_size.md)
  : Are there enough records?
- [`classify_points()`](https://kkonowalik.github.io/preENM/reference/classify_points.md)
  [`predict(`*`<niche_coverage>`*`)`](https://kkonowalik.github.io/preENM/reference/classify_points.md)
  : Place new points in the niche space of a niche_coverage result
- [`compare_to_random()`](https://kkonowalik.github.io/preENM/reference/compare_to_random.md)
  : Which predictors are more important than random variables in the
  models?
- [`coordinate_layers()`](https://kkonowalik.github.io/preENM/reference/coordinate_layers.md)
  : Coordinate layers to fit together with the predictors
- [`environment_shift()`](https://kkonowalik.github.io/preENM/reference/environment_shift.md)
  : How much does the available environment change between two periods?
- [`export_integrated()`](https://kkonowalik.github.io/preENM/reference/export_integrated.md)
  : Shape occurrence data for integrated species distribution models
- [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)
  : Where does a projection leave the conditions of the calibration
  data?
- [`plot_extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/plot_extrapolation_risk.md)
  : Plot the extrapolation flags of a projection
- [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md)
  : How the modelling design changes with grain
- [`match_climate_period()`](https://kkonowalik.github.io/preENM/reference/match_climate_period.md)
  : Do the records come from the period of the climate data?
- [`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md)
  : How much of a species' niche does a region contain?
- [`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md)
  : Is the niche cut by the climate available today? Niche contiguity in
  two dimensions
- [`plot_niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/plot_niche_contiguity.md)
  : Plot niche contiguity
- [`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md)
  : How niche breadth and shape change with grain
- [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
  : Is the niche truncated by the calibration area?
- [`plot_grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_grain_sensitivity.md)
  : Plot how the modelling design changes with grain
- [`plot_niche_coverage()`](https://kkonowalik.github.io/preENM/reference/plot_niche_coverage.md)
  : Plot the niche coverage of a region
- [`plot_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/plot_niche_scaling.md)
  : Plot how niche breadth and shape change with grain
- [`plot_niche_truncation()`](https://kkonowalik.github.io/preENM/reference/plot_niche_truncation.md)
  : Plot of a niche truncation report
- [`plot_truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/plot_truncation_remedy.md)
  : Map the remedies for a truncated niche
- [`random_variables()`](https://kkonowalik.github.io/preENM/reference/random_variables.md)
  : Random variables with the values and the spatial structure of real
  ones
- [`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md)
  : How many runs and background sets are enough?
- [`plot_replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/plot_replicate_sufficiency.md)
  : Plot how the Monte Carlo error falls with more runs and background
  sets
- [`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md)
  : What to do about a niche truncated by the calibration area
- [`unfilled_records()`](https://kkonowalik.github.io/preENM/reference/unfilled_records.md)
  : Records of the whole range in the unfilled part of the niche
- [`variable_relevance()`](https://kkonowalik.github.io/preENM/reference/variable_relevance.md)
  : Does the species respond to each predictor, or could it be chance?
- [`write_grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/write_grain_sensitivity.md)
  : Write the grain-sensitivity results to CSV files
- [`write_integrated()`](https://kkonowalik.github.io/preENM/reference/write_integrated.md)
  : Write the datasets for integrated SDMs to files
- [`write_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/write_niche_scaling.md)
  : Write the scaling of niche breadth and shape to CSV files
- [`write_replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/write_replicate_sufficiency.md)
  : Write the result of replicate_sufficiency() to CSV files
- [`write_truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/write_truncation_remedy.md)
  : Write the parent and child datasets of a nested design

## Evaluating and selecting models

Metrics, Pareto selection, calibration, Boyce, responses, importance

- [`auc_score()`](https://kkonowalik.github.io/preENM/reference/auc_score.md)
  : Area under the ROC curve
- [`bias_score()`](https://kkonowalik.github.io/preENM/reference/bias_score.md)
  : Bias
- [`boyce_index()`](https://kkonowalik.github.io/preENM/reference/boyce_index.md)
  : Continuous Boyce index
- [`brier_decompose()`](https://kkonowalik.github.io/preENM/reference/brier_decompose.md)
  : Brier score decomposition
- [`brier_score()`](https://kkonowalik.github.io/preENM/reference/brier_score.md)
  : Brier score
- [`calibration_curve()`](https://kkonowalik.github.io/preENM/reference/calibration_curve.md)
  : Calibration curve (reliability diagram) of a prediction
- [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  : Evaluate one or many models and rank them by Pareto optimality
- [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
  : Extract model predictions at presence and absence/background points
- [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)
  : How stable is variable importance across runs, algorithms and
  regions?
- [`mae_balanced()`](https://kkonowalik.github.io/preENM/reference/mae_balanced.md)
  : Balanced mean absolute error (MAEbal)
- [`mae_score()`](https://kkonowalik.github.io/preENM/reference/mae_score.md)
  : Mean absolute error
- [`pareto_rank()`](https://kkonowalik.github.io/preENM/reference/pareto_rank.md)
  : Pareto ranking and compromise score for multi-criteria model
  selection
- [`plot_boyce()`](https://kkonowalik.github.io/preENM/reference/plot_boyce.md)
  : Plot the P/E curve of the Boyce index
- [`plot_calibration()`](https://kkonowalik.github.io/preENM/reference/plot_calibration.md)
  : Reliability diagram
- [`plot_recalibrate()`](https://kkonowalik.github.io/preENM/reference/plot_recalibrate.md)
  : Plot a recalibration
- [`recalibrate()`](https://kkonowalik.github.io/preENM/reference/recalibrate.md)
  [`predict(`*`<recalibration>`*`)`](https://kkonowalik.github.io/preENM/reference/recalibrate.md)
  : Recalibrate predictions to the observed frequency of occurrence
- [`plot_importance_stability()`](https://kkonowalik.github.io/preENM/reference/plot_importance_stability.md)
  : Plot the stability of variable importance
- [`plot_pareto()`](https://kkonowalik.github.io/preENM/reference/plot_pareto.md)
  [`plot(`*`<enm_evaluation>`*`)`](https://kkonowalik.github.io/preENM/reference/plot_pareto.md)
  : Plot models in the space of two metrics with the Pareto front
- [`plot_response_check()`](https://kkonowalik.github.io/preENM/reference/plot_response_check.md)
  : Plot response curves with their shape and the density of records
- [`plot_response_stability()`](https://kkonowalik.github.io/preENM/reference/plot_response_stability.md)
  : Plot the response curves of the groups, with their shared support
- [`plot_selection()`](https://kkonowalik.github.io/preENM/reference/plot_selection.md)
  [`plot(`*`<enm_selection>`*`)`](https://kkonowalik.github.io/preENM/reference/plot_selection.md)
  : Plot a model selection for any pair of metrics
- [`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md)
  : Check the shape of response curves
- [`response_stability()`](https://kkonowalik.github.io/preENM/reference/response_stability.md)
  : Do the response curves of models fitted to different groups agree
  where the groups share data?
- [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md)
  : Select models or algorithms by minimum values or Pareto optimality
- [`tss_score()`](https://kkonowalik.github.io/preENM/reference/tss_score.md)
  : True skill statistic (TSS)

## Validation

Cross-validation designs, fossil validation, null and bias tests

- [`age_slice_weights()`](https://kkonowalik.github.io/preENM/reference/age_slice_weights.md)
  : Probability of each climate slice from the age of a record
- [`age_to_period()`](https://kkonowalik.github.io/preENM/reference/age_to_period.md)
  : Assign ages to named periods
- [`buffer_exclusion()`](https://kkonowalik.github.io/preENM/reference/buffer_exclusion.md)
  : Training points to exclude around each test fold (buffered CV)
- [`calibrate_radiocarbon()`](https://kkonowalik.github.io/preENM/reference/calibrate_radiocarbon.md)
  : Calibrate radiocarbon ages with IntCal20
- [`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md)
  : How much does the evaluation depend on the cross-validation design?
- [`download_neotoma()`](https://kkonowalik.github.io/preENM/reference/download_neotoma.md)
  : Download Neotoma samples
- [`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md)
  : Assign points to environmentally separated folds
- [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
  : Evaluate cross-validated models on their held-out folds
- [`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md)
  : Audit a cross-validation fold assignment for leakage
- [`fossil_site_bins()`](https://kkonowalik.github.io/preENM/reference/fossil_site_bins.md)
  : One fossil record per site and time bin
- [`geographic_null()`](https://kkonowalik.github.io/preENM/reference/geographic_null.md)
  : AUC of a geographic-distance null model in cross-validation
- [`group_folds()`](https://kkonowalik.github.io/preENM/reference/group_folds.md)
  : Leave-one-group-out folds (regions, populations, lineages)
- [`neotoma_records()`](https://kkonowalik.github.io/preENM/reference/neotoma_records.md)
  : Prepare fossil samples from Neotoma for temporal validation
- [`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md)
  : Are the models better than expected from where records are
  collected?
- [`plot_cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_cv_sensitivity.md)
  : Plot how the evaluation changes with the cross-validation design
- [`plot_folds()`](https://kkonowalik.github.io/preENM/reference/plot_folds.md)
  : Map of cross-validation folds
- [`site_bin_slices()`](https://kkonowalik.github.io/preENM/reference/site_bin_slices.md)
  : Expand fossil site-bins to one row per climate time slice
- [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md)
  : Assign points to spatial cross-validation folds
- [`spatial_sorting_bias()`](https://kkonowalik.github.io/preENM/reference/spatial_sorting_bias.md)
  : Spatial sorting bias and a distance-matched background
- [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md)
  : A block size for spatial cross-validation
- [`temporal_folds()`](https://kkonowalik.github.io/preENM/reference/temporal_folds.md)
  : Temporal folds: blocks of consecutive years
- [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md)
  : Validate hindcasts against dated records (e.g. fossils)
- [`combine_taxa()`](https://kkonowalik.github.io/preENM/reference/combine_taxa.md)
  : Merge the predictions of taxa that records cannot tell apart
- [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
  : Which cross-validation fold does the model fail in, and what is
  distinctive about it?
- [`plot_worst_fold()`](https://kkonowalik.github.io/preENM/reference/plot_worst_fold.md)
  : Plot the worst-fold audit
- [`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
  : How far into novel or poorly surveyed conditions does a model still
  work?
- [`plot_accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/plot_accuracy_by_novelty.md)
  : Plot the accuracy of a model by class of novelty
- [`write_accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/write_accuracy_by_novelty.md)
  : Write the results of accuracy_by_novelty() to files

## Maps, ranges and uncertainty

Ensembles, thresholds, range metrics, projected change, uncertainty,
sparseness

- [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md)
  : Spread of predictions attributable to coordinate error
- [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
  : Combine model predictions into an ensemble, with their disagreement
- [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md)
  : How much does the ensemble depend on the method?
- [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md)
  : Map of biogeographical ignorance from recording effort
- [`null_occurrences()`](https://kkonowalik.github.io/preENM/reference/null_occurrences.md)
  : Random "occurrences" for null models, with the sampling bias of the
  records
- [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md)
  : Which source of uncertainty dominates a set of projections, and
  where?
- [`plot_coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/plot_coordinate_spread.md)
  : Plot the prediction spread due to coordinate error
- [`plot_ensemble()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble.md)
  : Plot an ensemble and the disagreement between its models
- [`plot_ensemble_pca()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble_pca.md)
  : Plot the principal component analysis behind a PCAm ensemble
- [`plot_ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble_scenarios.md)
  : Plot the differences between ensemble methods
- [`plot_ignorance()`](https://kkonowalik.github.io/preENM/reference/plot_ignorance.md)
  : Plot a map of biogeographical ignorance
- [`plot_models()`](https://kkonowalik.github.io/preENM/reference/plot_models.md)
  : Plot models on any two or three metrics, static or interactive
- [`plot_partition()`](https://kkonowalik.github.io/preENM/reference/plot_partition.md)
  : Plot the partition of projection uncertainty
- [`plot_range_metrics()`](https://kkonowalik.github.io/preENM/reference/plot_range_metrics.md)
  : Plot range metrics under each threshold rule
- [`plot_thresholds()`](https://kkonowalik.github.io/preENM/reference/plot_thresholds.md)
  : Plot thresholds or their agreement
- [`plot_transfer_bias()`](https://kkonowalik.github.io/preENM/reference/plot_transfer_bias.md)
  : Plot the design bias of a projected change
- [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md)
  : Range metrics of a predicted distribution
- [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
  : Map of biogeographical ignorance from occurrence records
- [`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md)
  : Taxonomic complexity of species names
- [`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md)
  : Approximate taxonomic reliability of records from what a GBIF
  download holds
- [`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md)
  : Sources of uncertainty of a prediction, side by side
- [`plot_reliability_report()`](https://kkonowalik.github.io/preENM/reference/plot_reliability_report.md)
  : Plot the sources of uncertainty of a prediction
- [`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)
  : Benchmark diagnostics against known truth
- [`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md)
  : One benchmark unit: a realisation, its prediction and its
  diagnostics
- [`benchmark_truth()`](https://kkonowalik.github.io/preENM/reference/benchmark_truth.md)
  : Truth from a virtual species or simulated data
- [`negative_control_truth()`](https://kkonowalik.github.io/preENM/reference/negative_control_truth.md)
  : A negative control: the same predictors, a different probability
- [`truncation_scenario_set()`](https://kkonowalik.github.io/preENM/reference/truncation_scenario_set.md)
  : A crossed scenario set for testing truncation remedies
- [`truncation_contrasts()`](https://kkonowalik.github.io/preENM/reference/truncation_contrasts.md)
  : Contrasts of the truncation scenario set
- [`plot_benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/plot_benchmark_diagnostics.md)
  : Plot a benchmark of diagnostics
- [`write_benchmark_bundle()`](https://kkonowalik.github.io/preENM/reference/write_benchmark_bundle.md)
  : Write a benchmark bundle
- [`threshold_agreement()`](https://kkonowalik.github.io/preENM/reference/threshold_agreement.md)
  : How many threshold rules call each cell suitable?
- [`threshold_p10()`](https://kkonowalik.github.io/preENM/reference/threshold_p10.md)
  : Threshold at a given percentile of presence predictions
- [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
  : Thresholds of a continuous prediction under several rules
- [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md)
  : Is a projected change driven by the data or by the study design?
- [`write_range_metrics()`](https://kkonowalik.github.io/preENM/reference/write_range_metrics.md)
  : Write range metrics to files
- [`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
  : Biotic velocity: how fast and in which direction a predicted
  distribution moves
- [`plot_biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_biotic_velocity.md)
  : Plot biotic velocity
- [`write_biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/write_biotic_velocity.md)
  : Write biotic velocity to files
- [`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md)
  : Suitability velocity: maps of velocity from continuous predictions
- [`plot_suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_suitability_velocity.md)
  : Plot suitability velocity maps
- [`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md)
  : Climate velocity: how far the present climate of each cell moves
- [`climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity_sensitivity.md)
  : How much does climate velocity depend on the bins?
- [`plot_climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity_sensitivity.md)
  : Plot the sensitivity of climate velocity to the bins
- [`plot_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity.md)
  : Plot climate velocity maps
- [`write_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/write_climate_velocity.md)
  : Write climate velocity to files
- [`suitability_trend()`](https://kkonowalik.github.io/preENM/reference/suitability_trend.md)
  : Where has suitability risen or fallen? Trends over a time series
- [`plot_suitability_trend()`](https://kkonowalik.github.io/preENM/reference/plot_suitability_trend.md)
  : Map the trend of suitability over a time series
- [`write_suitability_trend()`](https://kkonowalik.github.io/preENM/reference/write_suitability_trend.md)
  : Write the trend of suitability to a raster file

## Niche comparison and reporting

Niche overlap, ODMAP, RMMS and the assessment report

- [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)
  : Niche overlap between groups of records
- [`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md)
  : Fill the ODMAP reporting protocol from your preENM workflow
- [`overlap_scenarios()`](https://kkonowalik.github.io/preENM/reference/overlap_scenarios.md)
  : Sensitivity of niche overlap to methodological choices
- [`plot_niche_overlap()`](https://kkonowalik.github.io/preENM/reference/plot_niche_overlap.md)
  : Plot niche overlap in environmental space
- [`prediction_overlap()`](https://kkonowalik.github.io/preENM/reference/prediction_overlap.md)
  : Overlap of model predictions in geographic space
- [`rmm_table()`](https://kkonowalik.github.io/preENM/reference/rmm_table.md)
  : Fill the range model metadata standards (RMMS) from your preENM
  workflow
