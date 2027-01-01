#' preENM: data preparation and model selection for ENM/SDM
#'
#' preENM covers the steps around fitting an ecological niche or species
#' distribution model, and never fits one: it takes records, rasters and
#' predictions from any software, and hands its data design to the
#' package that fits the models ([to_biomod2()], [sdm_software]). To judge
#' a study against the standards for biodiversity assessments of Araujo et
#' al. (2019), see the manual (section 30).
#'
#' Throughout, preENM reports how much a result depends on the choices the
#' analyst makes (M, grain, climate product, thinning, background, folds,
#' ensemble, threshold): see [sensitivity_analyses]. The result of one step
#' is taken as it is by the next: see [step_results].
#'
#' Eleven worked examples with real and simulated species are on the website:
#' <https://kkonowalik.github.io/preENM/articles/tutorials.html>.
#'
#' Data preparation:
#' * [match_names()]: scientific names matched to GBIF, ChecklistBank or a
#'   local backbone (accepted name, rank, synonyms, fuzzy matches).
#' * [read_gbif()], [filter_occurrences()], [filter_settings()],
#'   [filter_layers()]: rule-based filtering of occurrence records,
#'   including tests of the names.
#' * [record_provenance()], [cite_occurrences()], [write_provenance()]: the
#'   providers of the records retained after filtering, how their
#'   composition changed, and the citations of the datasets used.
#' * [delimit_m()], [linking_distance()], [m_scenarios()], [plot_m_area()],
#'   [write_m_area()], [crop_to_m()]: the accessible area (M); compare
#'   several with [m_scenarios()] as a matter of course; M can also be the
#'   biogeographic regions that hold records, downloaded with
#'   [download_regions()] (ecoregions, biomes, realms, TDWG botanical
#'   countries, HydroBASINS). With `effort`, gaps
#'   between records that were recorded without finding the species are
#'   not bridged.
#'   With `barrier`, records on two sides of a barrier are kept apart;
#'   with `survey`, M is cut to the area a target group shows to be
#'   surveyed ([survey_area()], [plot_survey_area()]).
#' * [linking_stability()], [plot_linking_stability()]: how stable the
#'   linking distance L is across thinning grains, search ranges and
#'   subsamples of the records.
#' * [m_simulate()]: M by simulated dispersal, in a stable climate or
#'   through a glacial cycle; [m_minimal()]: the smallest
#'   extent whose environment has stabilised; [m_availability()],
#'   [plot_m_availability()]: how evenly M offers the records' conditions.
#' * [crop_rasters()]: cut folders of raster files to M, keeping values exact.
#' * [download_chelsa_monthly()], [download_chelsa_trace21k()],
#'   [monthly_files()], [climate_indices()]: derived climate variables
#'   (water balance, heat, cold, season, light and the 19 bioclimatic
#'   variables, the composite bio8, bio9, bio18 and bio19 flagged and
#'   replaced by smooth substitutes; see [climate_index_names()]) from
#'   monthly climatologies of the present, the future or the past. Several
#'   overlap ENVIREM (Title & Bemmels 2018, \doi{10.1111/ecog.02880}),
#'   whose PET quarters get smooth substitutes too.
#' * [bioclim_quarters()], [plot_bioclim_quarters()]: where bio8, bio9,
#'   bio18, bio19 (and ENVIREM's PET quarters) switch quarters between
#'   neighbouring cells, how far, and how much they jump there.
#' * [weight_sensitivity()], [plot_weight_sensitivity()]: how much the
#'   smooth seasonal indices and their departures depend on the weights
#'   that define "wet", "dry", "warm" and "cold".
#' * [topo_indices()]: terrain predictors from an elevation raster (slope,
#'   northness, eastness, TRI, TPI and DEV at several radii, TWI, HLI).
#' * [download_soilgrids()]: SoilGrids soil layers (pH, organic carbon,
#'   nitrogen, C:N, CEC, texture, depth to bedrock) for a region and depth,
#'   optionally on the grid of the climate layers.
#' * [climate_source_compare()], [plot_climate_sources()],
#'   [write_climate_sources()]: how much two or more climate products
#'   disagree at the records and across M, before choosing one.
#' * [sample_environment()], [select_variables()], [best_sets()],
#'   [recommend_sets()]: predictor sets uncorrelated in every period,
#'   scenario and region, ranked.
#' * [uncertainty_environment()]: coordinate uncertainty judged by how much
#'   the predictors vary within it (keep, propagate or drop).
#' * [jitter_uncertainty()], [plot_jitter()], [write_jitter()]: replicate
#'   datasets with records moved within their uncertainty, to propagate it
#'   into the models.
#' * [niche_truncation()], [plot_niche_truncation()]: is the niche cut off
#'   by the calibration area, and do projections go beyond it?
#' * [niche_contiguity()], [plot_niche_contiguity()]: does the niche touch
#'   the limit of the climate available today, in two dimensions
#'   (Chevalier et al. 2024)?
#' * [truncation_remedy()], [plot_truncation_remedy()],
#'   [write_truncation_remedy()]: what to do about a truncated niche
#'   (extend M, donor regions, or accept) and the datasets of a spatially
#'   nested model.
#' * [niche_coverage()], [plot_niche_coverage()], [classify_points()],
#'   [unfilled_records()]: how much of a widespread species' niche a region
#'   of interest contains; is a nested (hierarchical) model needed, and
#'   would it help the points you predict for?
#' * [extrapolation_risk()], [plot_extrapolation_risk()]: maps of novel
#'   conditions in a projection (ExDet and MOP) and of the support by the
#'   training points (area of applicability, local point density, Shape)
#'   and by surveys (coverage), compared on the same projection.
#' * [check_sample_size()], [match_climate_period()]: enough records, and
#'   from the period of the climate data?
#' * [replicate_sufficiency()], [plot_replicate_sufficiency()],
#'   [write_replicate_sufficiency()]: how many runs and background sets are
#'   enough for the full run, from the Monte Carlo error of a pilot, per algorithm and for
#'   the ensemble, with the cheapest design.
#' * [variable_relevance()], [random_variables()], [compare_to_random()]:
#'   are the predictors more informative than random variables, before
#'   modelling and inside the models?
#' * [grain_sensitivity()], [plot_grain_sensitivity()],
#'   [write_grain_sensitivity()]: how records kept, records too uncertain,
#'   correlation structure and the selected variable set change at coarser
#'   grains, and up to which grain the selection is stable.
#' * [niche_scaling()], [plot_niche_scaling()], [write_niche_scaling()]:
#'   how the niche breadth (generalized variance), the breadth of each
#'   variable and the niche shape change at coarser grains (Lu & Jetz
#'   2026).
#' * [merge_occurrences()], [thin_by_cell()]: one record per raster cell;
#'   the data type of each source (presence-only, presence-absence,
#'   abundance) is kept through filtering.
#' * [export_integrated()], [write_integrated()]: input for integrated SDMs
#'   (intSDM, PointedSDMs, biomod2), one dataset per data type.
#' * [thin_environment()], [plot_env_thinning()], [write_env_thinning()]:
#'   thinning in environmental space without truncating the niche,
#'   optionally keeping the records of the rarest conditions
#'   (`protect_rare`), with replicate runs (`n_rep`); [thin_distance()]:
#'   thinning by distance as in spThin, with replicate runs;
#'   [record_weights()]: weights inversely proportional to the local
#'   density of records, keeping every record.
#' * [sample_background()]: background points, uniform, stratified in
#'   environmental space, by recording effort, or both, or a target-group
#'   background (raw, kernel-smoothed, observer-weighted), an
#'   aggregation background from the presences themselves, or background
#'   thickening around the presences; effort layers
#'   and target-group records from GBIF with [gbif_effort_sql()],
#'   [gbif_target_group_sql()], [download_gbif_effort()] and
#'   [gbif_effort_rasters()].
#' * [effort_layers()]: recording effort as a covariate to fit with and a
#'   constant layer to predict with (model-based bias control);
#'   [accessibility_effort()]: effort from the proximity to roads, paths,
#'   settlements and water, supplied or from OpenStreetMap.
#' * [background_sufficiency()], [plot_background_sufficiency()]: how many
#'   background points represent the environment of M.
#' * [sampling_aggregation()], [plot_sampling_aggregation()]: aggregation of
#'   the records across grains, against random points and a target group.
#' * [assess_enm_data()]: all data diagnostics in one report.
#' * [target_group_check()], [plot_target_group()]: whether a target group
#'   was recorded where, when and how the focal species was.
#' * [resolve_collectors()], [collector_sensitivity()],
#'   [plot_collector_sensitivity()]: collector names clustered with
#'   qualification levels, and how much an observer-weighted background
#'   depends on who the collectors are.
#' * [bias_sensitivity()], [plot_bias_sensitivity()]: how thinning and
#'   background choices change the data design (no model is fitted), each
#'   design against random removal of the same number of records.
#' * [download_neotoma()], [neotoma_records()], [fossil_site_bins()],
#'   [site_bin_slices()], [age_slice_weights()]: dated fossil records for
#'   [temporal_validation()], each climate slice weighted by the dating;
#'   [combine_taxa()] merges the predictions of species into the types
#'   records resolve, such as pollen types.
#'
#' Model evaluation and selection:
#' * [training_data()], [cross_validate()], [predict_maps()],
#'   [permutation_importance()]: run your own models, given as short
#'   functions, over the folds and the maps.
#' * [plot_map()], [map_borders()], [plot_filter_results()]: maps of any
#'   raster, with borders, and of the records before and after filtering.
#' * [suggest_block_size()], [spatial_folds()], [evaluate_cv()]: spatial
#'   block cross-validation with a block size from the autocorrelation of
#'   the predictors.
#' * [group_folds()], [temporal_folds()], [buffer_exclusion()]: folds that
#'   hold out regions, lineages or periods, or keep a buffer around the test
#'   fold; [cv_sensitivity()], [plot_cv_sensitivity()]: how much the
#'   evaluation depends on the design; [geographic_null()]: the AUC of
#'   distance to known records alone.
#' * [importance_stability()], [plot_importance_stability()]: stability of
#'   variable importance across algorithms, runs and regions.
#' * [fold_report()], [plot_folds()], [environmental_folds()],
#'   [spatial_sorting_bias()]: audit of cross-validation folds for leakage,
#'   spatial and environmental separation and spatial sorting bias.
#' * [worst_fold()], [plot_worst_fold()]: where the model fails in
#'   cross-validation, what distinguishes that fold, discrimination and
#'   calibration per fold, error against distance and by stratum.
#' * [accuracy_by_novelty()], [plot_accuracy_by_novelty()],
#'   [write_accuracy_by_novelty()]: accuracy in classes of environmental
#'   novelty or survey coverage, for one or many species, and a map of where
#'   the model still works.
#' * [ensemble_models()], [plot_ensemble()], [plot_ensemble_pca()]:
#'   ensemble of the selected models and the disagreement between them;
#'   [ensemble_scenarios()], [plot_ensemble_scenarios()]: how much it
#'   depends on the method of combination.
#' * [partition_uncertainty()], [plot_partition()]: which source (GCM,
#'   scenario, algorithm, run) dominates the variance of projections, and
#'   where.
#' * [coordinate_spread()], [plot_coordinate_spread()]: spread of the
#'   predictions due to coordinate error, from models fitted to jittered
#'   replicates.
#' * [reliability_report()], [plot_reliability_report()]: the sources of
#'   uncertainty of a prediction (coordinates, models, novelty, ignorance,
#'   projections) side by side, their correlations, and on request a
#'   combined index and the dominant source.
#' * [benchmark_diagnostics()], [benchmark_unit()],
#'   [truncation_scenario_set()], [plot_benchmark_diagnostics()],
#'   [write_benchmark_bundle()]: do the diagnostics work? A harness that
#'   tests them, and truncation remedies, against known truth, with the
#'   stability of predictions across replicates (Grimmett et al. 2020).
#' * [ignorance_map()], [record_ignorance()], [record_reliability()],
#'   [taxon_complexity()],
#'   [plot_ignorance()]:
#'   biogeographical ignorance from recording effort or from the records
#'   (completeness, age, reliability, precision, each also as a map of its
#'   own), and the suitability where the data are sparse.
#' * [range_metrics()], [plot_range_metrics()], [write_range_metrics()]:
#'   EOO, AOO, locations and the patch structure of the range under each
#'   threshold rule, and their change between projections.
#' * [biotic_velocity()], [plot_biotic_velocity()],
#'   [write_biotic_velocity()]: speed and direction of the centroid, the
#'   margins and the elevation of a predicted distribution between periods,
#'   and maps of cell-by-cell forward and backward velocity.
#' * [suitability_velocity()], [plot_suitability_velocity()]: maps of
#'   velocity from continuous predictions, without a threshold.
#' * [climate_velocity()], [plot_climate_velocity()],
#'   [write_climate_velocity()]: maps of the distance to the nearest
#'   climate analogue in the other period, forward and backward.
#' * [climate_velocity_sensitivity()],
#'   [plot_climate_velocity_sensitivity()]: how much climate velocity
#'   depends on the bins (Hamann et al. 2015, Fig. 2).
#' * [suitability_trend()], [plot_suitability_trend()],
#'   [write_suitability_trend()]: where suitability rose or fell over a
#'   time series (the slope of each cell).
#' * [niche_overlap()], [overlap_scenarios()], [plot_niche_overlap()],
#'   [prediction_overlap()]: niche overlap between groups of records, its
#'   tests, the reliability of each niche and the sensitivity to
#'   methodological choices.
#' * [null_model_test()]: are the models better than expected from where
#'   records are collected?
#' * [null_occurrences()], [transfer_bias_test()], [environment_shift()]:
#'   is a projected change driven by the records or by the study design?
#' * [odmap_table()]: the ODMAP reporting protocol filled from the objects
#'   of your workflow.
#' * [rmm_table()]: the range model metadata standards (RMMS) filled from
#'   the same objects, as a table or an RMM object.
#' * [evaluate_models()]: AUC, MAE and bias for one or many models, Pareto
#'   ranking and bootstrap robustness.
#' * [plot_pareto()]: publication-ready AUC-MAE plot with the Pareto front.
#' * [boyce_index()], [plot_boyce()]: the continuous Boyce index by moving
#'   window or smoothed P/E curve, with bootstrap interval.
#' * [response_check()], [plot_response_check()]: are the response curves
#'   ecologically plausible (shape, turning points, rising edges)?
#' * [response_stability()], [plot_response_stability()]: do the response
#'   curves of models fitted to different regions, periods or folds agree
#'   where the groups share data, and which predictor is unstable.
#' * [calibration_curve()], [brier_decompose()], [plot_calibration()]:
#'   calibration of the predictions (reliability diagram, calibration slope
#'   and intercept, Brier score decomposition); [recalibrate()],
#'   [plot_recalibrate()]: its repair, by isotonic or Platt recalibration
#'   fitted on held-out records.
#' * [thresholds()], [threshold_agreement()], [plot_thresholds()]: the
#'   threshold of a prediction under several rules, and the cells on which
#'   they agree.
#' * [select_models()], [plot_selection()], [plot_models()]: selection by
#'   minimum values or Pareto front; any two or three metrics, zoom, static
#'   or interactive 3-D plots.
#' * [extract_predictions()]: model predictions at evaluation points.
#' * [pareto_rank()]: generic multi-criteria Pareto ranking.
#' * [to_biomod2()], [biomod2_cv()]: the records, background sets, predictors and folds of
#'   preENM as arguments of biomod2; its predictions and variable
#'   importance go back into [evaluate_models()] and
#'   [importance_stability()] (article "preENM with biomod2").
#' * [to_maxent()], [read_maxent()], [to_enmeval()], [to_predicts()],
#'   [to_sdm()], [to_flexsdm()], [to_tidysdm()], [to_enmtools()],
#'   [to_volumodel()], [to_wallace()]: the same data design for the Maxent
#'   program, ENMeval, predicts and dismo, sdm, flexsdm, tidysdm, ENMTools,
#'   voluModel (in three dimensions) and Wallace (article "preENM with
#'   other modelling software").
#' * [community_matrix()], [plot_community_matrix()],
#'   [write_community_matrix()], [to_hmsc()], [hmsc_grid()], [hmsc_maps()]:
#'   joint species distribution models: a site x species matrix from
#'   occurrence records, keeping the cells with a complete inventory, the
#'   arguments of Hmsc, and its predictions back as maps (article "Joint
#'   species distribution models with Hmsc").
#' * [simulate_enm_data()]: example data.
#'
#' Please cite the software, archived on Zenodo (\doi{10.5281/zenodo.25007923},
#' all versions), and Konowalik & Nosol (2021)
#' \doi{10.1038/s41598-020-80062-1} for the model-selection method (see
#' `citation("preENM")`).
#'
#' @references Araujo, M.B., Anderson, R.P., Marcia Barbosa, A., Beale, C.M.,
#'   Dormann, C.F., Early, R., Garcia, R.A., Guisan, A., Maiorano, L.,
#'   Naimi, B., O'Hara, R.B., Zimmermann, N.E., Rahbek, C. (2019)
#'   Standards for distribution models in biodiversity assessments.
#'   *Science Advances* 5, eaat4858. \doi{10.1126/sciadv.aat4858}
#' @keywords internal
"_PACKAGE"
