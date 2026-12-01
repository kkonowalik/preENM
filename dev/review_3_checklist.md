# Review 3 (ChatGPT, December 2026): what was checked and what was done

Sources: `Executive_Summary.pdf` (English) and
`Podsumowanie_zmian_i_aktualnych_funkcji.pdf` (Polish). The Polish review
describes version 2.43.0. The English review says it could not run the code;
many of its "updates" describe functions or arguments that preENM does not
have (see C). Every claim below was checked against the code of 2.52.0.

## A. Acted on (2.53.0)

| Point | Finding when checked | Change |
|---|---|---|
| Edge cases: very small, identical or degenerate inputs | Tested 20 cases. `delimit_m()` with 1-3 records, collinear records, `thin_distance()`, `record_weights()`, `range_metrics()` with nothing suitable: fine. Failures found: `thin_environment()` with its defaults on rasters coarser than 1 km (the window was the record's own cell, so the bin width was 0; this affected the package's own simulated data), with a single kept record (dbscan needs two reference points), with equal uncertainties (tercile cut); `sample_background(n = 0)` gave a cryptic error; `evaluate_models()` without absence/background said "no points with coordinates" | Window at least 3 x 3 cells with a message; single reference point handled; terciles guarded; clear errors for `n` and for a missing class |
| EOO from records, not only from the model | `range_metrics()` computed EOO from the suitable area only | `settings$EOO_records_km2` and a line in the printout |
| Force known predictors into every variable set | Already possible with `require_one_of`, not documented | Documented: a group of one variable |
| Thin on the predictors that will be modelled | Not stated | Stated in `thin_environment(env = )` |

## B. Already in preENM (the reviews did not see it)

| Point | Where |
|---|---|
| BIO15 "+1" | `100 * SD(P) / (1 + mean P)`, eq. 16 of O'Donnell & Ignizio (2012), the WorldClim/ANUCLIM definition; verified in review 1 (R20) and documented. No change. |
| Kira's coldness index sign | Negative, as Kira (1945, 1991) defined it; documented (review 1, R21). The English review wrongly says preENM made it positive. |
| VPD, PET, Emberger formulas and units | VPD in kPa (Tetens, FAO-56), Hargreaves-Samani PET with FAO-56 Ra, Emberger 2000 P / (M^2 - m^2) in Kelvin; each with source and units in `climate_indices()`; PET/VPD limits documented |
| Temperature units | `temp_units = "auto"` detects Kelvin and Kelvin x 10 |
| Synchronicity ties | Documented; continuous `tp_correlation` added (review 1, R22) |
| Fallback of L with few links | Stops with the longest links, or an explicit, marked fallback (review 1) |
| Elbow plot of link lengths | `plot_linking()` |
| Niche truncation at 1, 2.5, 5, 10% | `niche_truncation(edge_check = )` |
| Truncation versus sampling | `niche_truncation(effort = )` |
| Nested models assume a common response | Stated in `truncation_remedy()` (local adaptation, ecotypes) and the README recipe |
| Background versus absence | `data_type` in `evaluate_models()` and `evaluate_cv()`; calibration with background documented |
| AUC and TSS limits optional | `min_metrics`, defaults kept by the maintainer (R43) |
| Block size from the data | `suggest_block_size()` |
| Buffered and leave-one-region-out CV | `buffer_exclusion()`, `group_folds()`, `temporal_folds()` |
| Fold maps | `plot_folds()` |
| Ensemble weights, PCAm details, disagreement wording | `ensemble_models()` help |
| AOO grid size and grid shifts; locations as a proxy | `aoo_km`, `shifts`, `threat_km`, documented |
| MOP direction and constant variables | "larger = less similar"; constant layers handled |
| Seeds | Every random step takes `seed` (review 1, R64) |
| Coordinate uncertainty propagated | `jitter_uncertainty()`, `coordinate_spread()` |
| Age uncertainty of fossils | `age_slice_weights()`, `temporal_validation(weight = )` |
| Fossil identification caveat | `temporal_validation()` and `neotoma_records()` help |
| Clustering indices | Clark-Evans in `bias_sensitivity()`, Morisita in `sampling_aggregation()` |
| CITATION | `inst/CITATION` exists |

## C. Incorrect claims (no action)

Functions or arguments that do not exist and were not planned:
`fossil_validate()`, `niche_plot()`, `fold_visualize()`, `autoblock()`,
`MAEpa()` (no renaming happened), `stabilize =` for BIO15, `n_keep` in
`thin_environment()`, a `method = "majority"` ensemble, a "spatial shuffle"
null in `null_model_test()`. The English review also says the README was
shortened and that the package depends on raster, dismo and spatstat; none
is true (Imports: dbscan, sf, terra, ggplot2, grid, rlang, stats, tools,
utils).

## D. Not adopted

| Point | Reason |
|---|---|
| assertthat/checkmate for input checks | Would add a dependency; checks are written in base R |
| A function for a "novelty mask" summary | `extrapolation_risk()` returns `n_outside` and `most_novel`; a mask is one line for the user |
| Partial correlations after selection | Outside the purpose of the selection; VIF and correlations are reported |
| Synthetic test scenarios proposed in the reviews | Equivalent known-answer tests exist (e.g. two clusters for L, two patches for EOO/AOO, perfect predictor for metrics); the edge cases above were added as tests |

## E. For the website and paper stage

Getting-started vignette (one species, GBIF to report), an example data set
shipped with the package, pkgdown sections, CRAN, Zenodo DOI: planned with
review 1 R68/R69 and review 2 A4.
