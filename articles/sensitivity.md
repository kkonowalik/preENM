# How much does the result depend on your choices?

The sensitivity analyses of preENM in one place.

Many steps rest on a choice that the data do not settle. For each of
them preENM runs the step under the reasonable alternatives and reports
how much the result changes, and whether the conclusion stays the same.
Together these sensitivity analyses are what preENM adds to the
modelling software; report them with the result. When a step was run
under alternatives (several rules, replicate runs, a bootstrap, several
margins), its printout ends by naming the choice it tests, and
[`?sensitivity_analyses`](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md)
lists them all.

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
| The grain of the rasters | [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md) | [13](https://kkonowalik.github.io/preENM/articles/design-checks.html#does-the-design-depend-on-the-grain) |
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

## Choices without a function of their own

Some choices can be judged only by fitting models, which preENM does not
do. Their effect is read with the same functions after modelling:

- **The predictor set.**
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  returns a ranked list of sets rather than one answer ([section
  5](https://kkonowalik.github.io/preENM/articles/predictors.html#selecting-predictor-variables-across-periods-and-regions)).
  Fit the models with two or three of the best sets
  ([`best_sets()`](https://kkonowalik.github.io/preENM/reference/best_sets.md),
  [`recommend_sets()`](https://kkonowalik.github.io/preENM/reference/recommend_sets.md))
  and compare them with
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md);
  with the set as a factor,
  [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md)
  says how much of the spread of the projections it explains.
- **Model settings** (e.g. regularisation, feature classes, number of
  trees). Fit the alternatives and compare them as models with
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  and
  [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md),
  or as runs with
  [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)
  and
  [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md).
