# preENM: data preparation and model selection for ENM/SDM

preENM covers the steps around fitting an ecological niche or species
distribution model, and never fits one: it takes records, rasters and
predictions from any software, and hands its data design to the package
that fits the models
([`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md),
[sdm_software](https://kkonowalik.github.io/preENM/reference/sdm_software.md)).
To judge a study against the standards for biodiversity assessments of
Araujo et al. (2019), see the manual (section 30).

## Details

Throughout, preENM reports how much a result depends on the choices the
analyst makes (M, grain, climate product, thinning, background, folds,
ensemble, threshold): see
[sensitivity_analyses](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md).
The result of one step is taken as it is by the next: see
[step_results](https://kkonowalik.github.io/preENM/reference/step_results.md).

Data preparation:

- [`match_names()`](https://kkonowalik.github.io/preENM/reference/match_names.md):
  scientific names matched to GBIF, ChecklistBank or a local backbone
  (accepted name, rank, synonyms, fuzzy matches).

- [`read_gbif()`](https://kkonowalik.github.io/preENM/reference/read_gbif.md),
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md),
  [`filter_settings()`](https://kkonowalik.github.io/preENM/reference/filter_settings.md),
  [`filter_layers()`](https://kkonowalik.github.io/preENM/reference/filter_layers.md):
  rule-based filtering of occurrence records, including tests of the
  names.

- [`record_provenance()`](https://kkonowalik.github.io/preENM/reference/record_provenance.md),
  [`cite_occurrences()`](https://kkonowalik.github.io/preENM/reference/cite_occurrences.md),
  [`write_provenance()`](https://kkonowalik.github.io/preENM/reference/write_provenance.md):
  the providers of the records retained after filtering, how their
  composition changed, and the citations of the datasets used.

- [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
  [`linking_distance()`](https://kkonowalik.github.io/preENM/reference/linking_distance.md),
  [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md),
  [`plot_m_area()`](https://kkonowalik.github.io/preENM/reference/plot_m_area.md),
  [`write_m_area()`](https://kkonowalik.github.io/preENM/reference/write_m_area.md),
  [`crop_to_m()`](https://kkonowalik.github.io/preENM/reference/crop_to_m.md):
  the accessible area (M); compare several with
  [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md)
  as a matter of course; M can also be the biogeographic regions that
  hold records, downloaded with
  [`download_regions()`](https://kkonowalik.github.io/preENM/reference/download_regions.md)
  (ecoregions, biomes, realms, TDWG botanical countries, HydroBASINS).
  With `effort`, gaps between records that were recorded without finding
  the species are not bridged. With `barrier`, records on two sides of a
  barrier are kept apart; with `survey`, M is cut to the area a target
  group shows to be surveyed
  ([`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md),
  [`plot_survey_area()`](https://kkonowalik.github.io/preENM/reference/plot_survey_area.md)).

- [`linking_stability()`](https://kkonowalik.github.io/preENM/reference/linking_stability.md),
  [`plot_linking_stability()`](https://kkonowalik.github.io/preENM/reference/plot_linking_stability.md):
  how stable the linking distance L is across thinning grains, search
  ranges and subsamples of the records.

- [`m_simulate()`](https://kkonowalik.github.io/preENM/reference/m_simulate.md):
  M by simulated dispersal, in a stable climate or through a glacial
  cycle;
  [`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md):
  the smallest extent whose environment has stabilised;
  [`m_availability()`](https://kkonowalik.github.io/preENM/reference/m_availability.md),
  [`plot_m_availability()`](https://kkonowalik.github.io/preENM/reference/plot_m_availability.md):
  how evenly M offers the records' conditions.

- [`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md):
  cut folders of raster files to M, keeping values exact.

- [`download_chelsa_monthly()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_monthly.md),
  [`download_chelsa_trace21k()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_trace21k.md),
  [`monthly_files()`](https://kkonowalik.github.io/preENM/reference/monthly_files.md),
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md):
  derived climate variables (water balance, heat, cold, season, light
  and the 19 bioclimatic variables, the composite bio8, bio9, bio18 and
  bio19 flagged and replaced by smooth substitutes; see
  [`climate_index_names()`](https://kkonowalik.github.io/preENM/reference/climate_index_names.md))
  from monthly climatologies of the present, the future or the past.
  Several overlap ENVIREM (Title & Bemmels 2018,
  [doi:10.1111/ecog.02880](https://doi.org/10.1111/ecog.02880) ), whose
  PET quarters get smooth substitutes too.

- [`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md),
  [`plot_bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/plot_bioclim_quarters.md):
  where bio8, bio9, bio18, bio19 (and ENVIREM's PET quarters) switch
  quarters between neighbouring cells, how far, and how much they jump
  there.

- [`weight_sensitivity()`](https://kkonowalik.github.io/preENM/reference/weight_sensitivity.md),
  [`plot_weight_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_weight_sensitivity.md):
  how much the smooth seasonal indices and their departures depend on
  the weights that define "wet", "dry", "warm" and "cold".

- [`topo_indices()`](https://kkonowalik.github.io/preENM/reference/topo_indices.md):
  terrain predictors from an elevation raster (slope, northness,
  eastness, TRI, TPI and DEV at several radii, TWI, HLI).

- [`download_soilgrids()`](https://kkonowalik.github.io/preENM/reference/download_soilgrids.md):
  SoilGrids soil layers (pH, organic carbon, nitrogen, C:N, CEC,
  texture, depth to bedrock) for a region and depth, optionally on the
  grid of the climate layers.

- [`climate_source_compare()`](https://kkonowalik.github.io/preENM/reference/climate_source_compare.md),
  [`plot_climate_sources()`](https://kkonowalik.github.io/preENM/reference/plot_climate_sources.md),
  [`write_climate_sources()`](https://kkonowalik.github.io/preENM/reference/write_climate_sources.md):
  how much two or more climate products disagree at the records and
  across M, before choosing one.

- [`sample_environment()`](https://kkonowalik.github.io/preENM/reference/sample_environment.md),
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md),
  [`best_sets()`](https://kkonowalik.github.io/preENM/reference/best_sets.md),
  [`recommend_sets()`](https://kkonowalik.github.io/preENM/reference/recommend_sets.md):
  predictor sets uncorrelated in every period, scenario and region,
  ranked.

- [`uncertainty_environment()`](https://kkonowalik.github.io/preENM/reference/uncertainty_environment.md):
  coordinate uncertainty judged by how much the predictors vary within
  it (keep, propagate or drop).

- [`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md),
  [`plot_jitter()`](https://kkonowalik.github.io/preENM/reference/plot_jitter.md),
  [`write_jitter()`](https://kkonowalik.github.io/preENM/reference/write_jitter.md):
  replicate datasets with records moved within their uncertainty, to
  propagate it into the models.

- [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md),
  [`plot_niche_truncation()`](https://kkonowalik.github.io/preENM/reference/plot_niche_truncation.md):
  is the niche cut off by the calibration area, and do projections go
  beyond it?

- [`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md),
  [`plot_niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/plot_niche_contiguity.md):
  does the niche touch the limit of the climate available today, in two
  dimensions (Chevalier et al. 2024)?

- [`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md),
  [`plot_truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/plot_truncation_remedy.md),
  [`write_truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/write_truncation_remedy.md):
  what to do about a truncated niche (extend M, donor regions, or
  accept) and the datasets of a spatially nested model.

- [`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md),
  [`plot_niche_coverage()`](https://kkonowalik.github.io/preENM/reference/plot_niche_coverage.md),
  [`classify_points()`](https://kkonowalik.github.io/preENM/reference/classify_points.md),
  [`unfilled_records()`](https://kkonowalik.github.io/preENM/reference/unfilled_records.md):
  how much of a widespread species' niche a region of interest contains;
  is a nested (hierarchical) model needed, and would it help the points
  you predict for?

- [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md),
  [`plot_extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/plot_extrapolation_risk.md):
  maps of novel conditions in a projection (ExDet and MOP) and of the
  support by the training points (area of applicability, local point
  density, Shape) and by surveys (coverage), compared on the same
  projection.

- [`check_sample_size()`](https://kkonowalik.github.io/preENM/reference/check_sample_size.md),
  [`match_climate_period()`](https://kkonowalik.github.io/preENM/reference/match_climate_period.md):
  enough records, and from the period of the climate data?

- [`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md),
  [`plot_replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/plot_replicate_sufficiency.md),
  [`write_replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/write_replicate_sufficiency.md):
  how many runs and background sets are enough for the full run, from
  the Monte Carlo error of a pilot, per algorithm and for the ensemble,
  with the cheapest design.

- [`variable_relevance()`](https://kkonowalik.github.io/preENM/reference/variable_relevance.md),
  [`random_variables()`](https://kkonowalik.github.io/preENM/reference/random_variables.md),
  [`compare_to_random()`](https://kkonowalik.github.io/preENM/reference/compare_to_random.md):
  are the predictors more informative than random variables, before
  modelling and inside the models?

- [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md),
  [`plot_grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_grain_sensitivity.md),
  [`write_grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/write_grain_sensitivity.md):
  how records kept, records too uncertain, correlation structure and the
  selected variable set change at coarser grains, and up to which grain
  the selection is stable.

- [`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md),
  [`plot_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/plot_niche_scaling.md),
  [`write_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/write_niche_scaling.md):
  how the niche breadth (generalized variance), the breadth of each
  variable and the niche shape change at coarser grains (Lu & Jetz
  2026).

- [`merge_occurrences()`](https://kkonowalik.github.io/preENM/reference/merge_occurrences.md),
  [`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md):
  one record per raster cell; the data type of each source
  (presence-only, presence-absence, abundance) is kept through
  filtering.

- [`export_integrated()`](https://kkonowalik.github.io/preENM/reference/export_integrated.md),
  [`write_integrated()`](https://kkonowalik.github.io/preENM/reference/write_integrated.md):
  input for integrated SDMs (intSDM, PointedSDMs, biomod2), one dataset
  per data type.

- [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md),
  [`plot_env_thinning()`](https://kkonowalik.github.io/preENM/reference/plot_env_thinning.md),
  [`write_env_thinning()`](https://kkonowalik.github.io/preENM/reference/write_env_thinning.md):
  thinning in environmental space without truncating the niche,
  optionally keeping the records of the rarest conditions
  (`protect_rare`), with replicate runs (`n_rep`);
  [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md):
  thinning by distance as in spThin, with replicate runs;
  [`record_weights()`](https://kkonowalik.github.io/preENM/reference/record_weights.md):
  weights inversely proportional to the local density of records,
  keeping every record.

- [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md):
  background points, uniform, stratified in environmental space, by
  recording effort, or both, or a target-group background (raw,
  kernel-smoothed, observer-weighted), an aggregation background from
  the presences themselves, or background thickening around the
  presences; effort layers and target-group records from GBIF with
  [`gbif_effort_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_sql.md),
  [`gbif_target_group_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_target_group_sql.md),
  [`download_gbif_effort()`](https://kkonowalik.github.io/preENM/reference/download_gbif_effort.md)
  and
  [`gbif_effort_rasters()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_rasters.md).

- [`effort_layers()`](https://kkonowalik.github.io/preENM/reference/effort_layers.md):
  recording effort as a covariate to fit with and a constant layer to
  predict with (model-based bias control);
  [`accessibility_effort()`](https://kkonowalik.github.io/preENM/reference/accessibility_effort.md):
  effort from the proximity to roads, paths, settlements and water,
  supplied or from OpenStreetMap.

- [`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md),
  [`plot_background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/plot_background_sufficiency.md):
  how many background points represent the environment of M.

- [`sampling_aggregation()`](https://kkonowalik.github.io/preENM/reference/sampling_aggregation.md),
  [`plot_sampling_aggregation()`](https://kkonowalik.github.io/preENM/reference/plot_sampling_aggregation.md):
  aggregation of the records across grains, against random points and a
  target group.

- [`assess_enm_data()`](https://kkonowalik.github.io/preENM/reference/assess_enm_data.md):
  all data diagnostics in one report.

- [`target_group_check()`](https://kkonowalik.github.io/preENM/reference/target_group_check.md),
  [`plot_target_group()`](https://kkonowalik.github.io/preENM/reference/plot_target_group.md):
  whether a target group was recorded where, when and how the focal
  species was.

- [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md),
  [`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md),
  [`plot_collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_collector_sensitivity.md):
  collector names clustered with qualification levels, and how much an
  observer-weighted background depends on who the collectors are.

- [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md),
  [`plot_bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_bias_sensitivity.md):
  how thinning and background choices change the data design (no model
  is fitted), each design against random removal of the same number of
  records.

- [`download_neotoma()`](https://kkonowalik.github.io/preENM/reference/download_neotoma.md),
  [`neotoma_records()`](https://kkonowalik.github.io/preENM/reference/neotoma_records.md),
  [`fossil_site_bins()`](https://kkonowalik.github.io/preENM/reference/fossil_site_bins.md),
  [`site_bin_slices()`](https://kkonowalik.github.io/preENM/reference/site_bin_slices.md),
  [`age_slice_weights()`](https://kkonowalik.github.io/preENM/reference/age_slice_weights.md):
  dated fossil records for
  [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md),
  each climate slice weighted by the dating;
  [`combine_taxa()`](https://kkonowalik.github.io/preENM/reference/combine_taxa.md)
  merges the predictions of species into the types records resolve, such
  as pollen types.

Model evaluation and selection:

- [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md),
  [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md),
  [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md):
  spatial block cross-validation with a block size from the
  autocorrelation of the predictors.

- [`group_folds()`](https://kkonowalik.github.io/preENM/reference/group_folds.md),
  [`temporal_folds()`](https://kkonowalik.github.io/preENM/reference/temporal_folds.md),
  [`buffer_exclusion()`](https://kkonowalik.github.io/preENM/reference/buffer_exclusion.md):
  folds that hold out regions, lineages or periods, or keep a buffer
  around the test fold;
  [`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md),
  [`plot_cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_cv_sensitivity.md):
  how much the evaluation depends on the design;
  [`geographic_null()`](https://kkonowalik.github.io/preENM/reference/geographic_null.md):
  the AUC of distance to known records alone.

- [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md),
  [`plot_importance_stability()`](https://kkonowalik.github.io/preENM/reference/plot_importance_stability.md):
  stability of variable importance across algorithms, runs and regions.

- [`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md),
  [`plot_folds()`](https://kkonowalik.github.io/preENM/reference/plot_folds.md),
  [`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md),
  [`spatial_sorting_bias()`](https://kkonowalik.github.io/preENM/reference/spatial_sorting_bias.md):
  audit of cross-validation folds for leakage, spatial and environmental
  separation and spatial sorting bias.

- [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md),
  [`plot_worst_fold()`](https://kkonowalik.github.io/preENM/reference/plot_worst_fold.md):
  where the model fails in cross-validation, what distinguishes that
  fold, discrimination and calibration per fold, error against distance
  and by stratum.

- [`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md),
  [`plot_accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/plot_accuracy_by_novelty.md),
  [`write_accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/write_accuracy_by_novelty.md):
  accuracy in classes of environmental novelty or survey coverage, for
  one or many species, and a map of where the model still works.

- [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md),
  [`plot_ensemble()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble.md),
  [`plot_ensemble_pca()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble_pca.md):
  ensemble of the selected models and the disagreement between them;
  [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md),
  [`plot_ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble_scenarios.md):
  how much it depends on the method of combination.

- [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md),
  [`plot_partition()`](https://kkonowalik.github.io/preENM/reference/plot_partition.md):
  which source (GCM, scenario, algorithm, run) dominates the variance of
  projections, and where.

- [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md),
  [`plot_coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/plot_coordinate_spread.md):
  spread of the predictions due to coordinate error, from models fitted
  to jittered replicates.

- [`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md),
  [`plot_reliability_report()`](https://kkonowalik.github.io/preENM/reference/plot_reliability_report.md):
  the sources of uncertainty of a prediction (coordinates, models,
  novelty, ignorance, projections) side by side, their correlations, and
  on request a combined index and the dominant source.

- [`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md),
  [`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md),
  [`truncation_scenario_set()`](https://kkonowalik.github.io/preENM/reference/truncation_scenario_set.md),
  [`plot_benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/plot_benchmark_diagnostics.md),
  [`write_benchmark_bundle()`](https://kkonowalik.github.io/preENM/reference/write_benchmark_bundle.md):
  do the diagnostics work? A harness that tests them, and truncation
  remedies, against known truth, with the stability of predictions
  across replicates (Grimmett et al. 2020).

- [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md),
  [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md),
  [`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md),
  [`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md),
  [`plot_ignorance()`](https://kkonowalik.github.io/preENM/reference/plot_ignorance.md):
  biogeographical ignorance from recording effort or from the records
  (completeness, age, reliability, precision, each also as a map of its
  own), and the suitability where the data are sparse.

- [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md),
  [`plot_range_metrics()`](https://kkonowalik.github.io/preENM/reference/plot_range_metrics.md),
  [`write_range_metrics()`](https://kkonowalik.github.io/preENM/reference/write_range_metrics.md):
  EOO, AOO, locations and the patch structure of the range under each
  threshold rule, and their change between projections.

- [`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md),
  [`plot_biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_biotic_velocity.md),
  [`write_biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/write_biotic_velocity.md):
  speed and direction of the centroid, the margins and the elevation of
  a predicted distribution between periods, and maps of cell-by-cell
  forward and backward velocity.

- [`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md),
  [`plot_suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_suitability_velocity.md):
  maps of velocity from continuous predictions, without a threshold.

- [`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md),
  [`plot_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity.md),
  [`write_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/write_climate_velocity.md):
  maps of the distance to the nearest climate analogue in the other
  period, forward and backward.

- [`climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity_sensitivity.md),
  [`plot_climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity_sensitivity.md):
  how much climate velocity depends on the bins (Hamann et al. 2015,
  Fig. 2).

- [`suitability_trend()`](https://kkonowalik.github.io/preENM/reference/suitability_trend.md),
  [`plot_suitability_trend()`](https://kkonowalik.github.io/preENM/reference/plot_suitability_trend.md),
  [`write_suitability_trend()`](https://kkonowalik.github.io/preENM/reference/write_suitability_trend.md):
  where suitability rose or fell over a time series (the slope of each
  cell).

- [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md),
  [`overlap_scenarios()`](https://kkonowalik.github.io/preENM/reference/overlap_scenarios.md),
  [`plot_niche_overlap()`](https://kkonowalik.github.io/preENM/reference/plot_niche_overlap.md),
  [`prediction_overlap()`](https://kkonowalik.github.io/preENM/reference/prediction_overlap.md):
  niche overlap between groups of records, its tests, the reliability of
  each niche and the sensitivity to methodological choices.

- [`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md):
  are the models better than expected from where records are collected?

- [`null_occurrences()`](https://kkonowalik.github.io/preENM/reference/null_occurrences.md),
  [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md),
  [`environment_shift()`](https://kkonowalik.github.io/preENM/reference/environment_shift.md):
  is a projected change driven by the records or by the study design?

- [`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md):
  the ODMAP reporting protocol filled from the objects of your workflow.

- [`rmm_table()`](https://kkonowalik.github.io/preENM/reference/rmm_table.md):
  the range model metadata standards (RMMS) filled from the same
  objects, as a table or an RMM object.

- [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md):
  AUC, MAE and bias for one or many models, Pareto ranking and bootstrap
  robustness.

- [`plot_pareto()`](https://kkonowalik.github.io/preENM/reference/plot_pareto.md):
  publication-ready AUC-MAE plot with the Pareto front.

- [`boyce_index()`](https://kkonowalik.github.io/preENM/reference/boyce_index.md),
  [`plot_boyce()`](https://kkonowalik.github.io/preENM/reference/plot_boyce.md):
  the continuous Boyce index by moving window or smoothed P/E curve,
  with bootstrap interval.

- [`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md),
  [`plot_response_check()`](https://kkonowalik.github.io/preENM/reference/plot_response_check.md):
  are the response curves ecologically plausible (shape, turning points,
  rising edges)?

- [`response_stability()`](https://kkonowalik.github.io/preENM/reference/response_stability.md),
  [`plot_response_stability()`](https://kkonowalik.github.io/preENM/reference/plot_response_stability.md):
  do the response curves of models fitted to different regions, periods
  or folds agree where the groups share data, and which predictor is
  unstable.

- [`calibration_curve()`](https://kkonowalik.github.io/preENM/reference/calibration_curve.md),
  [`brier_decompose()`](https://kkonowalik.github.io/preENM/reference/brier_decompose.md),
  [`plot_calibration()`](https://kkonowalik.github.io/preENM/reference/plot_calibration.md):
  calibration of the predictions (reliability diagram, calibration slope
  and intercept, Brier score decomposition);
  [`recalibrate()`](https://kkonowalik.github.io/preENM/reference/recalibrate.md),
  [`plot_recalibrate()`](https://kkonowalik.github.io/preENM/reference/plot_recalibrate.md):
  its repair, by isotonic or Platt recalibration fitted on held-out
  records.

- [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md),
  [`threshold_agreement()`](https://kkonowalik.github.io/preENM/reference/threshold_agreement.md),
  [`plot_thresholds()`](https://kkonowalik.github.io/preENM/reference/plot_thresholds.md):
  the threshold of a prediction under several rules, and the cells on
  which they agree.

- [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md),
  [`plot_selection()`](https://kkonowalik.github.io/preENM/reference/plot_selection.md),
  [`plot_models()`](https://kkonowalik.github.io/preENM/reference/plot_models.md):
  selection by minimum values or Pareto front; any two or three metrics,
  zoom, static or interactive 3-D plots.

- [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md):
  model predictions at evaluation points.

- [`pareto_rank()`](https://kkonowalik.github.io/preENM/reference/pareto_rank.md):
  generic multi-criteria Pareto ranking.

- [`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md),
  [`biomod2_cv()`](https://kkonowalik.github.io/preENM/reference/biomod2_cv.md):
  the records, background sets, predictors and folds of preENM as
  arguments of biomod2; its predictions and variable importance go back
  into
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  and
  [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)
  (article "preENM with biomod2").

- [`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md),
  [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md),
  [`to_enmeval()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md),
  [`to_predicts()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md),
  [`to_sdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md),
  [`to_flexsdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md),
  [`to_tidysdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md),
  [`to_enmtools()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md),
  [`to_volumodel()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md),
  [`to_wallace()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md):
  the same data design for the Maxent program, ENMeval, predicts and
  dismo, sdm, flexsdm, tidysdm, ENMTools, voluModel (in three
  dimensions) and Wallace (article "preENM with other modelling
  software").

- [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md),
  [`plot_community_matrix()`](https://kkonowalik.github.io/preENM/reference/plot_community_matrix.md),
  [`write_community_matrix()`](https://kkonowalik.github.io/preENM/reference/write_community_matrix.md),
  [`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md),
  [`hmsc_grid()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md),
  [`hmsc_maps()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md):
  joint species distribution models: a site x species matrix from
  occurrence records, keeping the cells with a complete inventory, the
  arguments of Hmsc, and its predictions back as maps (article "Joint
  species distribution models with Hmsc").

- [`simulate_enm_data()`](https://kkonowalik.github.io/preENM/reference/simulate_enm_data.md):
  example data.

Please cite the software, archived on Zenodo
([doi:10.5281/zenodo.25007923](https://doi.org/10.5281/zenodo.25007923)
, all versions), and Konowalik & Nosol (2021)
[doi:10.1038/s41598-020-80062-1](https://doi.org/10.1038/s41598-020-80062-1)
for the model-selection method (see `citation("preENM")`).

## References

Araujo, M.B., Anderson, R.P., Marcia Barbosa, A., Beale, C.M., Dormann,
C.F., Early, R., Garcia, R.A., Guisan, A., Maiorano, L., Naimi, B.,
O'Hara, R.B., Zimmermann, N.E., Rahbek, C. (2019) Standards for
distribution models in biodiversity assessments. *Science Advances* 5,
eaat4858.
[doi:10.1126/sciadv.aat4858](https://doi.org/10.1126/sciadv.aat4858)

## See also

Useful links:

- <https://kkonowalik.github.io/preENM/>

- <https://github.com/kkonowalik/preENM>

- Report bugs at <https://github.com/kkonowalik/preENM/issues>

## Author

**Maintainer**: Kamil Konowalik <kamil.konowalik@upwr.edu.pl>
([ORCID](https://orcid.org/0000-0003-4821-0608)) \[copyright holder\]
