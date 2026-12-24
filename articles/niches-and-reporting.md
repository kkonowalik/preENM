# Niche comparison and reporting

Comparing the niches of groups and reporting with ODMAP.

## 29. How different are the niches of two groups?

Comparing the niches of species, lineages, cytotypes or native and
introduced ranges follows Broennimann et al. (2012, *Global Ecology and
Biogeography* 21, 481-497), as in ecospat and ENMTools (Warren et
al. 2021, *Ecography* 44, 504-511).
[`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)
takes the records with a grouping column (or a named list of tables) and
the shared predictors:

``` r

no <- niche_overlap(records, env, group = "cytotype",
                    background = list(diploid = m_2x, tetraploid = m_4x),
                    n_rep = 100, seed = 1)
no                                     # overlap, tests, in plain words
plot_niche_overlap(no, file = "niche_overlap.pdf")
plot_niche_overlap(no, limits = "niches")             # zoom to the two niches
plot_niche_overlap(no, limits = c(-3, 3, -2, 2.5))    # same axes for several plots
```

By default the plot shows all environments available to either group
(`limits = "available"`); `limits = "niches"` zooms to the occupied
envelopes of the pair, for niches much narrower than the available
environment, and four numbers set the window by hand. The grid of the
densities ends at the most extreme record or background point, so the
available environment can look cut off at the edges of the plot: that is
the edge of what was sampled, not of the species’ niche.

![Niches of two groups in the shared PCA environmental
space](../reference/figures/niche_overlap.png)

Niches of two groups in the shared PCA environmental space

- **Space**: a PCA of the pooled backgrounds of all groups (the same PCA
  as
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)),
  or two raw predictors (`space = "raw"`).
- **Densities**: records and available environments are smoothed with a
  Gaussian kernel on a `grid` x `grid` lattice; the occupancy is the
  record density divided by the environment density, so that common
  environments do not look preferred. On longitude/latitude rasters the
  environment is weighted by the area of the cells, which shrink towards
  the poles.
- **Overlap**: Schoener’s D and the corrected Hellinger I (Rodder and
  Engler 2011, *Global Ecology and Biogeography* 20, 915-927; the form
  used by ecospat and ENMTools), 0 = none, 1 = identical, graded with
  Rodder and Engler’s classes (below 0.2 no or very limited, …, above
  0.8 very high); Levins’ breadth of each group. D, I and breadth use
  the full densities, as ecospat does by default. `truncate = TRUE` sets
  the densities outside the occupied envelope to 0 first (ecospat’s
  `th.sp`); in simulations with known overlap this lowered D in every
  case (a true D of 0.5 was estimated as 0.40 instead of 0.48 with 200
  records per group, 0.32 instead of 0.46 with 20), so it is an option,
  not the default.
- **Niche dynamics** (Guisan et al. 2014, *Trends in Ecology &
  Evolution* 29, 260-269): expansion, stability and unfilling of the
  second group relative to the first, within environments available to
  both; the occupied envelope holds 95% of the records
  (`marginal_records`), rare environments can be left out with
  `marginal_env`.
- **Tests** with null distributions, p-values and standardised effect
  sizes: equivalency (records pooled and re-split) and similarity in
  both directions (one group against random points of the other’s
  background).
- **Geographic space**: `predictions` (one suitability raster per group)
  adds D, I and the rank correlation of the model predictions, as the
  first ENMTools did
  ([`prediction_overlap()`](https://kkonowalik.github.io/preENM/reference/prediction_overlap.md));
  they depend on the area mapped, so niches are better compared in
  environmental space.

**Is each niche known well enough?** The table of groups in the printout
answers this before you compare anything:

| Column | Meaning |
|----|----|
| `cells`, `tier` | number of raster cells with records, and the reliability class of Rahimi & Jung (2026, *Scientific Data*, <doi:10.1038/s41597-026-08979-2>): A (100 or more) for shape and breadth, B (20-99) for position and breadth, C (5-19) for position and approximate breadth, D (1-4) for position only. Their cells were 20 km wide; with smaller cells the class is too optimistic |
| `stability`, `stability_low` | median and 5th percentile of D between the niche and those of bootstrap samples of its own records. A D between groups close to this is noise |
| `kernel_ratio` | area of the niche over that of a single smoothing kernel. Near 1, the niche is only the smoothing around one point |
| `breadth_adjusted` | breadth from all records of the group, corrected for the smoothing |

**Which niche is broader?** The groups may have any numbers of records,
but the breadth itself depends on that number: ten records are smoothed
with a wide kernel and look broad, a thousand with a narrow one. Three
columns take this into account; use the first to compare two niches:

| Column | Table | Meaning |
|----|----|----|
| `breadth_ratio`, `breadth_low`, `breadth_high` | `pairs` | breadth of `group1` divided by that of `group2`, with an approximate 95% interval. The larger group is repeatedly reduced to the size of the smaller one **of that pair**, and its remaining records count in the interval. The printout names the broader niche, or says that the two cannot be told apart |
| `breadth_adjusted` | `groups` | uses all records of each group, for ranking many groups or relating breadth to something else |
| `breadth_equal` | `groups` | every group reduced to the smallest of all groups; one small group then costs all the others their records |

How well this works was tested on 1440 simulated pairs of niches of
known breadth, one group with 500 records and one with 10 to 200. The
uncorrected breadth of the smaller group was on average 2 to 23% too
large. `breadth_adjusted` was between 1% too small and 12% too large,
and `breadth_ratio` between 4% too small and 11% too large; the larger
errors belong to 10 records. The interval held the true ratio in 92% of
the pairs, somewhat less than the 95% it aims at, so read a limit close
to 1 with care. No correction adds information: with 10 records only
large differences in breadth can be seen.

One smoothing for all groups (`bandwidth = "common"`, the principle of
Rahimi & Jung 2026) does not solve this: a group of 10 to 50 records
then looks 9 to 35% too narrow. Overlap depends on the number of records
too: two samples of the same niche had a D of only about 0.65 with 10
records in the smaller one, and 0.8 with 50. The equivalency test allows
for this; a bare D does not.

**Is the conclusion robust?** Background, variables, space and thinning
can decide whether a niche shift is found at all (Lo Parrino et
al. 2023, *Ecography* 2023, e06432).
[`overlap_scenarios()`](https://kkonowalik.github.io/preENM/reference/overlap_scenarios.md)
repeats the analysis over a grid of such choices and says whether each
verdict holds in every scenario or which choice changes it:

``` r

os <- overlap_scenarios(records, env, group = "cytotype",
                        backgrounds = list(M = list(diploid = m_2x,
                                                    tetraploid = m_4x),
                                           whole = NULL),
                        spaces = c("pca", "raw"), thin_km = c(0, 10),
                        grids = c(50, 100), bandwidths = c("group", "common"),
                        n_rep = 100, seed = 1)
os                                     # robust, or which choice flips it
```

## 30. Reporting with ODMAP and RMMS

[`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md)
writes the entries of the ODMAP protocol (Zurell et al. 2020) that your
workflow determines, from the objects themselves, and leaves the others
for you:

``` r

od <- odmap_table(filter = res, m = m, thinning = th, records = occ_final,
                  background = bg, variables = vs, predictors = names(env),
                  truncation = tr, block_size = bs, folds = pts$fold,
                  evaluation = ev, selection = sel,
                  fields = list("Study title" = "...", "Focal Taxon" = "..."),
                  file = "odmap.csv")
```

ODMAP is written for a paper. The range model metadata standards (RMMS;
Merow et al. 2019, *Global Ecology and Biogeography* 28, 1912-1924)
record the same workflow as named fields, such as
`dataPrep$geographic$spatialThin$rule`, for a repository or a model
database.
[`rmm_table()`](https://kkonowalik.github.io/preENM/reference/rmm_table.md)
takes the same objects as
[`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md),
plus the thinning by distance, the layers and the thresholds, and fills
the RMMS fields they decide:

``` r

rm <- rmm_table(filter = res, m = m, spatial_thinning = thd, thinning = th,
                records = occ_final, background = bg, env = env,
                variables = vs, folds = pts$fold, evaluation = ev,
                selection = sel, thresholds = thr, threshold_rule = "maxTSS",
                fields = list("data$occurrence$taxon" = "...",
                              "model$algorithms" = "Maxent"),
                file = "rmm.csv")
r <- rmm_table(filter = res, records = occ_final, object = TRUE)
rangeModelMetadata::rmmCheckFinalize(r)   # the package's own checks
```

The cleaning tests of
[`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
are sorted into the RMMS cleaning fields (duplicates, centroids, points
outside the range, geographic and environmental outliers, names,
imprecise records). With `object = TRUE` the result is an RMM object of
the rangeModelMetadata package (in Suggests), with numbers as numbers.
RMMS calls data held out by cross-validation “testing” and independent
data “evaluation”, so an
[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
result goes to the first and an
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
result to the second. If your evaluation data were not independent, move
the values with `fields`.

### 30.1 Scoring a study against the standards for biodiversity assessments

Araujo et al. (2019, *Science Advances* 5, eaat4858) set four levels of
standards for species distribution models used in biodiversity
assessments: gold (aspirational), silver (current cutting edge), bronze
(the minimum acceptable) and deficient, for four aspects of a study,
with scoring guidelines in their supplementary tables S2.1 to S2.4. Kass
et al. (2025, *Ecography* e07346) scored their worked analyses against
recent standards in this way. The score is the assessor’s judgement;
preENM supplies the evidence for each aspect:

| Aspect | What the standards ask (Araujo et al. 2019) | preENM functions that supply the evidence |
|----|----|----|
| Response variable | Are the records comprehensive and representative of the regions and environments where the species lives or could live? Does their spatial accuracy match the resolution of the predictors? Is the taxonomy stable and consistently applied? | [`match_names()`](https://kkonowalik.github.io/preENM/reference/match_names.md), [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md), [`record_provenance()`](https://kkonowalik.github.io/preENM/reference/record_provenance.md), [`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md), [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md), [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md), [`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md), [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md), [`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md), [`sampling_aggregation()`](https://kkonowalik.github.io/preENM/reference/sampling_aggregation.md), [`uncertainty_environment()`](https://kkonowalik.github.io/preENM/reference/uncertainty_environment.md), [`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md) |
| Predictor variables | Do the variables affect the species, or are they likely surrogates? Are their spatial and temporal resolutions consistent with the response? Is the uncertainty of their choice quantified? | [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md), [`variable_relevance()`](https://kkonowalik.github.io/preENM/reference/variable_relevance.md), [`random_variables()`](https://kkonowalik.github.io/preENM/reference/random_variables.md), [`climate_source_compare()`](https://kkonowalik.github.io/preENM/reference/climate_source_compare.md), [`match_climate_period()`](https://kkonowalik.github.io/preENM/reference/match_climate_period.md), [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md), [`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md) |
| Model building | Is model complexity considered? Are imperfections of the data, such as biased sampling, dealt with? Are the consequences of the modelling choices for the predictions explored (the gold standard explores all of them)? | [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md), [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md), [`effort_layers()`](https://kkonowalik.github.io/preENM/reference/effort_layers.md), [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md), [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md), [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md), [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md), [`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md), and the other [sensitivity analyses](https://kkonowalik.github.io/preENM/articles/sensitivity.md) |
| Model evaluation | Is the model robust to departures from its assumptions, are the metrics meaningful, and is it tested on independent data, for realism, accuracy and generality (transfer)? | [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md), [`calibration_curve()`](https://kkonowalik.github.io/preENM/reference/calibration_curve.md), [`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md), [`response_stability()`](https://kkonowalik.github.io/preENM/reference/response_stability.md), [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md), [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md), [`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md), [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md), [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md), [`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md), [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md), [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md) |

ODMAP integrates the range model metadata standards (RMMS) of Merow et
al. (2019, *Global Ecology and Biogeography* 28, 1912-1924), which make
a model citable and reproducible.
