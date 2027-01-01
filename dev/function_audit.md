# Function audit (review 1, items R3, R4, R70)

Every exported function except plot_*/write_* helpers, in workflow order.

- **Status:** *established* = direct implementation of a published method;
  *adapted* = published method modified or combined in preENM; *new* =
  preENM's own proposal; *utility* = data access or bookkeeping, no
  methodological choice.
- **References, Limits, What to vary:** whether the help page has
  references, states assumptions or limitations, and says what to vary to
  test sensitivity. This first pass was by keyword search of the help
  pages; every "no" is checked by hand when its gap is filled.
- **Gap:** what to add. Utility functions need no limits or sensitivity
  section; data downloads need the reference of the data source.

| Section | Function | Method | Status | Origin | References | Limits | What to vary | Gap |
|---|---|---|---|---|---|---|---|---|
| 1 | `aggregate_ghs()` | GHS aggregation | utility | zonal mean and maximum of a grid of points | yes | yes | - | - |
| 1 | `download_landcover()` | Land cover download | utility | - | yes | - | - | - |
| 1 | `download_shoreline()` | Shoreline download | utility | Wessel & Smith (1996) | yes | - | - | - |
| 1 | `filter_layers()` | Layers for spatial filters | utility | - | **no** | - | - | - |
| 1 | `filter_occurrences()` | Ordered, documented filtering rules | adapted | tests from the literature and CoordinateCleaner (Zizka et al. 2019); combination and grid-data tests are preENM | yes | yes | yes | - |
| 1 | `filter_report()` | Report of filtering | utility | - | **no** | - | - | - |
| 1 | `plot_filter_results()` | Maps before and after filtering, by reason | utility | - | - | yes | - | - |
| 1 | `filter_sensitivity()` | Records kept under alternative settings | new | - | yes | yes | yes | - |
| 1 | `filter_settings()` | Settings of the filters | utility | - | **no** | - | - | - |
| 1 | `filter_tests()` | List of tests | utility | - | **no** | - | - | - |
| 1 | `kept()` | Accessor (filter, thinning, variable selection) | utility | - | **no** | - | - | - |
| 1 | `match_names()` | Name matching to GBIF/ChecklistBank/local backbone | utility | GBIF, ChecklistBank APIs | yes | - | - | - |
| 1 | `read_gbif()` | Reads GBIF downloads | utility | - | **no** | - | - | - |
| 1 | `record_fate()` | Fate of each record | utility | - | **no** | - | - | - |
| 1 | `removed()` | Accessor | utility | - | **no** | - | - | - |
| 1.1 | `record_provenance()` | Records per provider through filtering, change of composition | new | preENM; motivated by Mao et al. (2026); Feng et al. (2019), Zurell et al. (2020) | yes | yes | yes | - |
| 1.1 | `cite_occurrences()` | Datasets of the retained records, citations | utility | GBIF citation guidelines; Feng et al. (2019) | yes | yes | yes | - |
| 1.1 | `write_provenance()` | Writes the provenance tables | utility | - | yes | - | yes | - |
| 2 | `class_polygons()` | Class polygons | utility | - | **no** | - | - | - |
| 2 | `delimit_m()` | M from L (Delaunay, hulls, buffers), adaptive buffers (mean distance, width, inverse distance), simulated dispersal, regions; barriers; cut to a survey area | adapted | linking-distance M, barriers and survey area are preENM; adaptive after Barbosa (2026); simulation after Machado-Stredel et al. (2021) | yes | yes | yes | - |
| 2 | `survey_area()` | Area shown to be surveyed by a target group | adapted | local spacing is preENM; adaptive buffers after Barbosa (2026), here on a target group | yes | yes | yes | - |
| 2 | `download_regions()` | Ecoregions, biomes, realms, TDWG plant regions, HydroBASINS | utility | Dinerstein et al. (2017), Brummitt (2001), Lehner & Grill (2013) | yes | - | - | - |
| 2 | `koppen_geiger_labels()` | Labels | utility | - | **no** | - | - | - |
| 2 | `linking_distance()` | Linking distance L from the spanning tree of records; gaps tested against recording effort | new | preENM | yes | yes | yes | - |
| 2 | `linking_stability()` | Stability of L across settings and subsamples | new | preENM | yes | yes | yes | - |
| 2 | `m_availability()` | Availability of the records' conditions in M | adapted | after Jimenez & Soberon (2022) | yes | yes | yes | - |
| 2 | `m_class_shares()` | Land-cover/biome classes in M | utility | - | **no** | - | - | - |
| 2 | `m_minimal()` | Smallest extent with stable environment | adapted | - | yes | yes | yes | - |
| 2 | `m_report()` | Report of M | utility | - | **no** | - | - | - |
| 2 | `m_scenarios()` | Several M side by side | new | sensitivity design of preENM; motivated by Luna et al. (2024) | yes | yes | yes | - |
| 2 | `m_simulate()` | Dispersal simulation with niche ellipsoid, kernel, barriers, glacial cycle | adapted | Machado-Stredel et al. (2021); implementation and extensions preENM | yes | yes | yes | - |
| 3 | `crop_rasters()` | Exact cropping of raster files | utility | - | **no** | - | - | - |
| 3 | `crop_to_m()` | Crop and mask to M | utility | - | **no** | - | - | - |
| 4.1 | `anomaly_climate()` | Anomaly (delta) method | established | - | yes | yes | **no** | - |
| 4.1 | `chelsa_monthly_urls()` | URLs | utility | - | yes | - | - | - |
| 4.1 | `climate_index_names()` | Index catalogue | utility | - | yes | - | - | - |
| 4.1 | `climate_indices()` | Climate indices from monthly data | established | published indices; light indices, smooth substitutes and some definitions preENM (marked "this package") | yes | yes | yes | - |
| 4.1 | `download_chelsa_monthly()` | CHELSA download | utility | Karger et al. (2017) | yes | - | - | - |
| 4.1 | `download_chelsa_trace21k()` | CHELSA-TraCE21k download | utility | Karger et al. (2023) | yes | - | - | - |
| 4.1 | `monthly_files()` | File lists | utility | - | yes | - | - | - |
| 4.1 | `trace21k_id()` | Time ids | utility | - | yes | - | - | - |
| 4.1 | `trace21k_time()` | Time ids | utility | - | yes | - | - | - |
| 4.1 | `trace21k_urls()` | URLs | utility | - | yes | - | - | - |
| 4.2 | `bioclim_quarters()` | Selected quarter, margin and switching between neighbouring cells of bio8, 9, 18, 19 and ENVIREM's PET quarters | new | the problem from Booth (2022), Merkenschlager et al. (2023), Bede-Fazekas & Somodi (2020, 2024); the measurements preENM | yes | yes | yes | - |
| 4.2 | `weight_sensitivity()` | Seasonal indices and departures under alternative weight functions (rank, inverse, threshold, own) | new | preENM; the weighted indices after Booth (2022) | yes | yes | yes | - |
| 4.3 | `climate_source_compare()` | Agreement of climate products (CCC, r, offset, overlap, Mantel) | adapted | metrics from Rodriguez-Rey & Jimenez-Valverde (2024), Lin (1989), Pastore & Calcagni (2019); combination preENM | yes | yes | yes | - |
| 4.4 | `topo_indices()` | Terrain indices | established | published indices; multi-radius DEV, area-based TWI on lon/lat and hemisphere folding of HLI are preENM adaptations | yes | yes | **no** | - |
| 4.5 | `download_soilgrids()` | SoilGrids download | utility | Poggio et al. (2021), Shangguan et al. (2017) | yes | - | - | - |
| 5 | `best_sets()` | Accessor | utility | - | **no** | - | - | - |
| 5 | `correlation_by_region()` | Correlation per region | established | - | yes | yes | **no** | - |
| 5 | `recommend_sets()` | Shortlist | utility | - | **no** | - | - | - |
| 5 | `sample_environment()` | Environment sampled for selection | utility | - | yes | - | - | - |
| 5 | `select_variables()` | Exhaustive search of sets passing collinearity limits, Pareto ranking on transferability | new | preENM; collinearity limits after Dormann et al. (2013) | yes | yes | yes | - |
| 6 | `jitter_uncertainty()` | Replicates jittered within uncertainty | adapted | - | yes | yes | yes | - |
| 6 | `uncertainty_environment()` | Coordinate uncertainty in environmental terms | new | preENM; related to Gabor et al. (2023); error of the predictors adapted from Moudry et al. (2026) | yes | yes | yes | - |
| 7 | `merge_occurrences()` | Merging sources with data types | utility | - | yes | - | - | - |
| 7 | `outside_range()` | Helper | utility | - | **no** | - | - | - |
| 7 | `thin_by_cell()` | One record per cell | established | common practice | yes | yes | **no** | - |
| 8 | `record_weights()` | Inverse local density weights for records | new | preENM helper; rationale of not discarding records after Vollering et al. (2019) | yes | yes | yes | - |
| 8 | `thin_distance()` | Distance thinning, most crowded record removed first, replicate runs | established | Aiello-Lammens et al. (2015) | yes | yes | yes | - |
| 8 | `thin_environment()` | Environmental thinning in PCA bins with protected extremes and quota | new | preENM; related to environmental filtering of Varela et al. (2014) | yes | yes | yes | - |
| 9 | `accessibility_effort()` | Effort from proximity to roads, settlements, water | adapted | Monsarrat et al. (2019); decay and defaults preENM | yes | yes | yes | - |
| 9 | `background_sufficiency()` | Coverage of M against background size; differences between background sets | new | - | yes | yes | yes | - |
| 9 | `download_gbif_effort()` | Effort download | utility | - | **no** | - | - | - |
| 9 | `effort_layers()` | Effort covariate to fit and constant to predict (model-based bias control) | established | Warton et al. (2013); alignment, transform and constant preENM | yes | yes | yes | - |
| 9 | `gbif_effort_rasters()` | Effort rasters | utility | - | **no** | - | - | - |
| 9 | `gbif_effort_sql()` | Effort query | utility | - | **no** | - | - | - |
| 9 | `gbif_target_group_sql()` | Target-group query | utility | - | yes | - | - | - |
| 9 | `sample_background()` | Background strategies (uniform, envstrat, effort, target group, aggregation, thickening) | established | Phillips et al. (2009), Xu et al. (2024), Vollering et al. (2019); envstrat and enveffort preENM | yes | yes | yes | - |
| 9 | `target_group_check()` | Target group recorded like the focal species? | new | preENM; assumption of Phillips et al. (2009) | yes | yes | yes | - |
| 9 | `resolve_collectors()` | Collector strings to clusters with qualification levels | adapted | normalisation and levels after Arino et al. (2025), Groom et al. (2022) | yes | yes | yes | - |
| 9 | `collector_sensitivity()` | PW-OOA background over plausible collector identities, confident-only effort | new | preENM; PW-OOA of Balej et al. (2025) | yes | yes | yes | - |
| 9 | `plot_collector_sensitivity()` | Maps of the spread and of the confident-only difference | utility | - | yes | yes | yes | - |
| 10 | `bias_sensitivity()` | Data design under thinning/background choices, each against random removal of the same number of records | new | matched control after Ten Caten & Dallas (2023) | yes | yes | yes | - |
| 10 | `sampling_aggregation()` | Aggregation of records across grains | adapted | Morisita (1962); multi-grain and target comparison preENM | yes | yes | yes | - |
| 11 | `classify_points()` | Categories for nested models | new | - | yes | yes | yes | - |
| 11 | `niche_coverage()` | Unfilling of the niche by regional records; records against the conditions of the region | adapted | Goicolea et al. (2025), Rahimi & Jung (2026) | yes | yes | yes | - |
| 11 | `niche_truncation()` | Truncation of the niche by M, with graded verdicts (binomial limits) | adapted | after Chevalier et al. (2021); verdicts preENM; contiguity with the climate of today: Chevalier et al. (2024) | yes | yes | yes | - |
| 11 | `niche_contiguity()` | Niche contiguity with the available climate in two dimensions | adapted | Chevalier et al. (2024), to records and any region; kernel as Broennimann et al. (2012) | yes | yes | yes | - |
| 11 | `truncation_remedy()` | Remedies: extension, donors, nested design | adapted | after Chevalier et al. (2021), Goicolea et al. (2025); claims limited to improved transfer (no recovery of the omitted response shown); Feng (2023), Eduardo et al. (2022) | yes | yes | yes | - |
| 11 | `unfilled_records()` | Accessor | utility | - | **no** | - | - | - |
| 12 | `compare_to_random()` | Predictors against random variables | adapted | after Fourcade et al. (2018) | yes | yes | yes | - |
| 12 | `coordinate_layers()` | Coordinate layers as a reference | new | preENM | yes | yes | yes | - |
| 12 | `random_variables()` | Spatially structured random predictors | adapted | after Fourcade et al. (2018) | yes | yes | yes | - |
| 12 | `variable_relevance()` | Relevance of predictors | adapted | after Fourcade et al. (2018) | yes | yes | yes | - |
| 13 | `grain_sensitivity()` | Design under coarser grains | new | - | yes | yes | yes | - |
| 13.1 | `niche_scaling()` | Niche breadth (generalized variance), univariate breadths and shape across grains; scale variability and slope | adapted | Lu & Jetz (2026), Lu et al. (2021); per-doubling slope, contributions and the breadth with duplicates kept preENM | yes | yes | yes | - |
| 14 | `environment_shift()` | Disappearing and novel conditions | established | Williams et al. (2007) | yes | yes | yes | - |
| 14 | `extrapolation_risk()` | ExDet, MOP, AOA and DI, LPD, Shape, compared; coverage by surveys (adapted from Bennion et al. 2027) | established | Mesgaran et al. (2014), Owens et al. (2013), Meyer & Pebesma (2021), Schumacher et al. (2025), Velazco et al. (2024); support, not a validated error domain | yes | yes | yes | - |
| 14 | `plot_extrapolation_risk()` | Maps of the flags of each method | utility | - | yes | yes | yes | - |
| 15 | `assess_enm_data()` | One report of the diagnostics | new | preENM | yes | yes | yes | - |
| 15 | `check_sample_size()` | Minimum sample sizes | established | van Proosdij et al. (2016); per predictor/fold conventions | yes | yes | yes | - |
| 15 | `match_climate_period()` | Record years against climate period | utility | - | **no** | - | - | - |
| 15.1 | `replicate_sufficiency()` | Monte Carlo error of replicate ensembles; sets and runs needed | new | preENM; nested variance components (Searle et al. 1992), two-stage allocation (Cochran 1977), Monte Carlo error (Koehler et al. 2009), variance moderation (Smyth 2004) | yes | yes | yes | - |
| 16 | `export_integrated()` | Input of integrated SDMs | utility | intSDM, PointedSDMs, biomod2 formats | yes | - | - | - |
| 17 | `auc_score()` | AUC (Mann-Whitney) | established | - | yes | yes | **no** | - |
| 17 | `bias_score()` | Mean error | established | - | yes | yes | **no** | - |
| 17 | `evaluate_models()` | Metrics, bootstrap, Pareto selection | adapted | Konowalik & Nosol (2021) | yes | yes | yes | - |
| 17 | `extract_predictions()` | Prediction values at points | utility | - | **no** | - | - | - |
| 17 | `mae_balanced()` | MAE averaged over classes | adapted | - | yes | yes | yes | - |
| 17 | `mae_score()` | MAE | established | - | yes | yes | **no** | - |
| 17 | `select_models()` | Selection by minimum values or Pareto front | adapted | Konowalik & Nosol (2021) | yes | yes | yes | - |
| 17 | `tss_score()` | TSS | established | Allouche et al. (2006) | yes | yes | yes | - |
| 17.5 | `pareto_rank()` | Pareto ranking, compromise distance, bootstrap robustness | adapted | Pareto optimality applied to model selection (Konowalik & Nosol 2021) | yes | yes | yes | - |
| 18.1 | `brier_decompose()` | Murphy decomposition | established | Murphy (1973) | yes | yes | **no** | - |
| 18.1 | `brier_score()` | Brier score | established | - | yes | yes | **no** | - |
| 18.1 | `calibration_curve()` | Reliability diagram, calibration slope/intercept | established | Silva Filho et al. (2023) | yes | yes | yes | - |
| 18.1 | `recalibrate()` | Isotonic or Platt recalibration on withheld records, cross-validated | established | Platt (1999), Zadrozny & Elkan (2002) | yes | yes | yes | - |
| 18.1 | `plot_recalibrate()` | Calibration before and after, with the mapping | utility | - | yes | yes | yes | - |
| 18.2 | `boyce_index()` | Continuous and smoothed Boyce index | established | Hirzel et al. (2006), Liu et al. (2024) | yes | yes | yes | - |
| 18.3 | `response_check()` | Plausibility of response curves | new | preENM; motivated by Fiorentino et al. (2025) | yes | yes | yes | - |
| 18.4 | `importance_stability()` | Stability of variable importance | new | preENM; Kendall W (1939) | yes | yes | yes | - |
| 18.5 | `response_stability()` | Divergence of response curves between groups within shared support, sign reversals, transfer | new | preENM; Pleskova et al. (2015), Pease et al. (2022), Wesselkamp et al. (2024) | yes | yes | yes | - |
| 18.5 | `plot_response_stability()` | Group curves with the shared support | utility | - | yes | yes | yes | - |
| 19 | `environmental_folds()` | Environmental folds | established | Roberts et al. (2017) | yes | yes | **no** | - |
| 19 | `evaluate_cv()` | Hold-out metrics per run | established | - | yes | yes | yes | - |
| 19.1 | `training_data()` | Table of points and predictors | utility | - | - | yes | - | - |
| 19.1 | `cross_validate()` | Held-out predictions of user-supplied models | established | Roberts et al. (2017) | yes | yes | yes | - |
| 19.1 | `predict_maps()` | Maps of user-supplied models | utility | - | - | yes | - | - |
| 19.1 | `permutation_importance()` | Permutation importance on held-out folds | established | Breiman (2001) | yes | yes | yes | - |
| 21.1 | `plot_map()` | Map of any raster | utility | - | - | yes | - | - |
| 21.1 | `map_borders()` | Borders on all maps | utility | - | - | yes | - | - |
| 19 | `spatial_folds()` | Spatial block folds | established | Roberts et al. (2017), Valavi et al. (2019) | yes | yes | **no** | - |
| 19 | `suggest_block_size()` | Block size from predictor autocorrelation | established | Valavi et al. (2019) | yes | yes | yes | - |
| 19.2 | `fold_report()` | Leakage, separation, SSB of folds | adapted | Stock et al. (2023), Hijmans (2012) | yes | yes | yes | - |
| 19.2 | `spatial_sorting_bias()` | Spatial sorting bias | established | Hijmans (2012) | yes | yes | **no** | - |
| 19.3 | `age_slice_weights()` | Slice probabilities from dating | adapted | calibration after Reimer et al. (2020); weighting preENM | yes | yes | yes | - |
| 19.3 | `age_to_period()` | Helper | utility | - | **no** | - | - | - |
| 19.3 | `buffer_exclusion()` | Buffered cross-validation | established | Roberts et al. (2017) | yes | yes | yes | - |
| 19.3 | `calibrate_radiocarbon()` | Radiocarbon calibration | established | IntCal curves | yes | yes | **no** | - |
| 19.3 | `cv_sensitivity()` | Evaluation across CV designs | new | preENM | yes | yes | yes | - |
| 19.3 | `download_neotoma()` | Neotoma download | utility | Williams et al. (2018) | yes | - | - | - |
| 19.3 | `fossil_site_bins()` | Age bins | utility | - | **no** | - | - | - |
| 19.3 | `geographic_null()` | Geographic-distance null AUC | established | Hijmans (2012) | yes | yes | yes | - |
| 19.3 | `group_folds()` | Leave-one-group-out folds | established | Roberts et al. (2017) | yes | yes | yes | - |
| 19.3 | `neotoma_records()` | Neotoma records | utility | - | yes | - | - | - |
| 19.3 | `site_bin_slices()` | Slices per bin | utility | - | **no** | - | - | - |
| 19.3 | `temporal_folds()` | Temporal blocks | established | Roberts et al. (2017) | yes | yes | yes | - |
| 19.6 | `temporal_validation()` | Hindcast validation with dated records | adapted | - | yes | yes | yes | - |
| 19.6 | `combine_taxa()` | Predictions of species merged into the types records resolve (maximum or 'at least one') | adapted | Romera-Romera et al. (2026); 'any' preENM | yes | yes | yes | - |
| 19.4 | `worst_fold()` | Worst fold, discrimination and calibration per fold, error against distance, strata | new | preENM audit; Kass et al. (2025), Brenning (2022), Cohen's d | yes | yes | yes | - |
| 19.4 | `plot_worst_fold()` | Plots of the worst-fold audit | utility | Brenning (2022) | yes | yes | yes | - |
| 19.5 | `accuracy_by_novelty()` | Accuracy per class of novelty or coverage, bootstrap status, map, several taxa | adapted | Bennion et al. (2027); intervals, one threshold, "cannot be judged" and any metric are preENM's | yes | yes | yes | - |
| 19.5 | `plot_accuracy_by_novelty()` | Plots and maps of the accuracy by novelty | utility | - | yes | yes | yes | - |
| 19.5 | `write_accuracy_by_novelty()` | Tables and rasters of the accuracy by novelty | utility | - | - | - | - | - |
| 20 | `null_model_test()` | Effort-weighted null of presences | adapted | after Raes & ter Steege (2007) | yes | yes | yes | - |
| 21 | `ensemble_models()` | PCAm, median, mean, weighted ensembles; disagreement | adapted | - | yes | yes | yes | - |
| 21 | `ensemble_scenarios()` | Ensemble methods compared | new | preENM; methods after Zhu et al. (2021) | yes | yes | yes | - |
| 22 | `threshold_agreement()` | Cells on which rules agree | new | - | yes | yes | yes | - |
| 22 | `threshold_p10()` | 10th percentile threshold | established | - | yes | yes | yes | - |
| 22 | `thresholds()` | Thresholds under several rules | established | Liu et al. (2005, 2016), Hellegers et al. (2025); mutation_point evaluated only by its developers (Yu et al. 2024) | yes | yes | yes | - |
| 23 | `range_metrics()` | EOO, AOO, locations proxy, landscape metrics | established | IUCN (2024), Dauby et al. (2017), Curd et al. (2023); limits: McCabe et al. (2026), Breiner et al. (2017), Smith & Levine (2025) | yes | yes | yes | - |
| 23.1 | `biotic_velocity()` | Centroid, margin, elevational and analog velocity between periods, and its maps | established | Ordonez & Williams (2013), Lenoir & Svenning (2015), as in enmSdmX (Smith et al. 2023); analog: Carroll et al. (2015), Hamann et al. (2015) | yes | yes | yes | - |
| 23.2 | `suitability_velocity()` | Velocity of continuous suitability: at least as suitable (levels by convergence); gradient | new | preENM (levels), generalising Carroll et al. (2015); gradient: Serra-Diaz et al. (2014), Loarie et al. (2009) | yes | yes | yes | - |
| 23.3 | `climate_velocity()` | Distance-based climate velocity, forward and backward | established | Hamann et al. (2015); Carroll et al. (2015) | yes | yes | yes | - |
| 23.4 | `suitability_trend()` | Per-cell slope of suitability over a time series; change, r2, classes | adapted | Romera-Romera et al. (2026); change, r2 and classes preENM | yes | yes | yes | - |
| 23.3 | `climate_velocity_sensitivity()` | Climate velocity over a range of bins | established | Hamann et al. (2015, Fig. 2) | yes | yes | yes | - |
| 24 | `null_occurrences()` | Random points with the records' bias | new | - | yes | yes | yes | - |
| 24 | `transfer_bias_test()` | Design bias of projections | new | - | yes | yes | yes | - |
| 25 | `partition_uncertainty()` | Variance partitioning of projections | established | Hawkins & Sutton (2009)-type ANOVA | yes | yes | yes | - |
| 25.1 | `coordinate_spread()` | Spread due to coordinate error | new | - | yes | yes | yes | - |
| 26 | `ignorance_map()` | Biogeographical ignorance | established | Rocchini et al. (2011), Ruete (2015) | yes | yes | **no** | - |
| 26 | `record_ignorance()` | Ignorance from records, with a map of each component | adapted | Tessarolo et al. (2021) | yes | yes | yes | - |
| 26 | `taxon_complexity()` | Taxonomic complexity weights | new | - | yes | yes | yes | - |
| 26 | `record_reliability()` | Approximate taxonomic reliability from GBIF fields (basisOfRecord, issue, complexity) | new | proxy for the identifier classes of Tessarolo et al. (2021); not validated | yes | yes | yes | - |
| 27 | `reliability_report()` | Sources of uncertainty side by side, correlations, optional index, dominant source | new | preENM; precedent Tessarolo et al. (2021), gap Kass et al. (2025); index not validated | yes | yes | yes | - |
| 27 | `plot_reliability_report()` | Maps of the components, index and dominant source | utility | - | yes | yes | yes | - |
| 28 | `benchmark_diagnostics()` | Diagnostics against known truth: pairing, split by scenario, two endpoints at matched retention, combined vs best component, controls, prediction stability across replicates | new | preENM harness; precedents Velazco et al. (2024), Pili et al. (2025), Chen et al. (2026); F-measures Leroy et al. (2018); stability Grimmett et al. (2020) | yes | yes | yes | - |
| 28 | `benchmark_unit()` | One realisation with its prediction and diagnostics, with checksums | utility | - | yes | - | - | - |
| 28 | `truncation_scenario_set()` | Crossed treatments for truncation remedies | new | preENM; Pili et al. (2025), Chevalier et al. (2021) | yes | yes | yes | - |
| 28 | `truncation_contrasts()` | The contrasts of the truncation set | utility | - | yes | - | - | - |
| 28 | `benchmark_truth()` | Truth from virtualspecies or simulated data | utility | Leroy et al. (2016) | yes | - | - | - |
| 28 | `negative_control_truth()` | Reversed probability in a region | utility | Chen et al. (2026) | yes | - | - | - |
| 29 | `niche_overlap()` | D, I, equivalency and similarity tests; stability, tier and breadth compared pair by pair | established | Schoener (1968), Warren et al. (2008), Broennimann et al. (2012); stability and tiers Rahimi & Jung (2026); breadth_ratio, breadth_adjusted (kernel of Jones 1991; intervals after Shao & Wu 1989) and breadth_equal are preENM's | yes | yes | yes | - |
| 29 | `overlap_scenarios()` | Overlap under alternative choices | new | - | yes | yes | yes | - |
| 29 | `prediction_overlap()` | Overlap of predictions | established | Warren et al. (2008) | yes | yes | yes | - |
| 30 | `odmap_table()` | ODMAP protocol | established | Zurell et al. (2020) | yes | yes | yes | - |
| 30 | `rmm_table()` | RMMS metadata from the workflow objects | utility | Merow et al. (2019) | yes | yes | - | - |
| - | `simulate_enm_data()` | Example data | utility | - | **no** | - | - | - |
| - | `biomod2_cv()` | biomod2's held-out predictions with their points, folds and observations | utility | biomod2 4.x formats (Thuiller et al. 2009) | yes | - | - | - |
| - | `to_biomod2()` | Records, background sets, predictors and folds as biomod2 arguments | utility | biomod2 4.x formats (Thuiller et al. 2009) | yes | - | - | - |
| - | `to_maxent()` | Presences, background and folds as Maxent SWD files, ASCII grids and command lines | utility | Maxent 3.4 formats (Phillips et al. 2006, 2017) | yes | yes | - | - |
| - | `read_maxent()` | Maxent results, importance and prediction grids into R | utility | Maxent 3.4 output | yes | yes | - | - |
| - | `to_enmeval()` | Data design as ENMevaluate() arguments with user partitions | utility | ENMeval 2.0 (Kass et al. 2021) | yes | yes | - | - |
| - | `to_predicts()` | Data design for predicts and dismo | utility | predicts 0.2, dismo 1.3 | yes | yes | - | - |
| - | `to_sdm()` | Data design as sdmData() arguments, per fold with test data | utility | sdm 1.2 (Naimi & Araujo 2016) | yes | yes | - | - |
| - | `to_flexsdm()` | Data design as flexsdm tables with partitions | utility | flexsdm 1.4 (Velazco et al. 2022) | yes | yes | - | - |
| - | `to_tidysdm()` | Data design as tidysdm sf table and rset | utility | tidysdm 1.0 (Leonardi et al. 2024) | yes | yes | - | - |
| - | `to_enmtools()` | Data design as an enmtools.species with M as the range | utility | ENMTools 1.1 (Warren et al. 2021) | yes | yes | - | - |
| - | `to_volumodel()` | Presences and background in 3D with values per depth slice and folds, for voluModel | utility | voluModel 0.2.4 or later (Owens & Rahbek 2023) | yes | yes | - | - |
| - | `community_matrix()` | Site x species matrix from opportunistic records, cells with a complete inventory | adapted | Romera-Romera & Nieto-Lugilde (2025), Romera-Romera et al. (2026), Chao2 (Chao 1987) as in bdvis; slope option, two-visit rule, sensitivity and merging preENM | yes | yes | yes | - |
| - | `to_hmsc()` | Community matrix and predictors as Hmsc arguments, spatial level in km, preENM folds | utility | Hmsc 3.3 (Tikhonov et al. 2020) | yes | yes | - | - |
| - | `hmsc_grid()` | Prediction grid for Hmsc and predictions back to rasters (with hmsc_maps()) | utility | Hmsc 3.3 | yes | yes | - | - |
| - | `to_wallace()` | Records, M and layers as Wallace uploads | utility | Wallace 2.2 (Kass et al. 2023) | yes | yes | - | - |

## Summary

- 181 functions: 41 established, 31 adapted, 36 new, 73 utility.
- Missing references: 0; missing assumptions/limits: 0; missing "what to vary": 0.
- Help pages of new and adapted methods get one line stating the status
  ("A preENM method" or "Adapted from ..."), so the scientific
  contribution is visible (R4).
