# How much does the result depend on your choices?

The sensitivity analyses of preENM in one place.

Many steps rest on a choice that the data do not settle. For each of
them preENM runs the step under the reasonable alternatives and reports
how much the result changes, and whether the conclusion stays the same.
Together these sensitivity analyses are what preENM adds to the
modelling software; report them with the result. Their printouts end by
naming the choice they test, and
[`?sensitivity_analyses`](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md)
lists them all.

| Choice | Function | Section |
|----|----|----|
| Filter thresholds for the records | [`filter_sensitivity()`](https://kkonowalik.github.io/preENM/reference/filter_sensitivity.md) | [1](https://kkonowalik.github.io/preENM/articles/records-and-m.html#point-filtering) |
| How M is delimited; what L rests on | [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md), [`linking_stability()`](https://kkonowalik.github.io/preENM/reference/linking_stability.md) | [2](https://kkonowalik.github.io/preENM/articles/records-and-m.html#accessible-area-m) |
| The climate data product | [`climate_source_compare()`](https://kkonowalik.github.io/preENM/reference/climate_source_compare.md) | [4.3](https://kkonowalik.github.io/preENM/articles/predictors.html#which-climate-product-comparing-sources-before-choosing-one) |
| Where imprecise records really lie | [`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md), [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md) | [5](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#imprecise-records-keep-propagate-or-drop), [25.1](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#spread-due-to-coordinate-error) |
| Which records survive thinning | [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md), `thin_environment(n_rep = )` | [7](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#environmental-thinning-and-thinning-by-distance) |
| The number of background points | [`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md) | [8](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort) |
| The thinning and background design | [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md) | [9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#which-bias-correction-sensitivity-of-the-data-design) |
| The grain of the rasters | [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md) | [13](https://kkonowalik.github.io/preENM/articles/design-checks.html#does-the-design-depend-on-the-grain) |
| Algorithm, run and region behind variable importance | [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md) | [18.4](https://kkonowalik.github.io/preENM/articles/evaluation.html#is-variable-importance-stable) |
| The cross-validation design | [`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md) | [19.2](https://kkonowalik.github.io/preENM/articles/validation.html#other-fold-designs-and-how-much-they-change-the-result) |
| How the ensemble is built | [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md) | [21](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#ensembles-and-disagreement) |
| The threshold rule | [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md), [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md) | [22](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#thresholds-how-much-does-the-mapped-range-depend-on-the-rule), [23](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#range-metrics-for-conservation-assessment) |
| Data versus study design in a projected change | [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md) | [24](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#is-a-projected-change-driven-by-the-data-or-by-the-study-design) |
| Data, algorithm, climate model and scenario | [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md) | [25](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#which-source-of-uncertainty-dominates-a-set-of-projections) |
| Background and space of a niche comparison | [`overlap_scenarios()`](https://kkonowalik.github.io/preENM/reference/overlap_scenarios.md) | [27](https://kkonowalik.github.io/preENM/articles/niches-and-reporting.html#how-different-are-the-niches-of-two-groups) |
