# Benchmark diagnostics against known truth

**In plain words.** You fit a model for a species and project it, say to
2070 or to another continent, and preENM tells you where not to trust
the map: cells outside the area of applicability, or with high novelty
([`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)),
little recording effort, or a high combined uncertainty index
([`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md)).
But do such warnings really mark the cells where the map is wrong? With
real data nobody can tell, because the true distribution is unknown.
With a *virtual species* it is known: you create a species whose
probability of occurrence in every cell is set by you (e.g. with the
virtualspecies package), sample records from it as a survey would, fit
your model to those records as you would to real ones, and compute the
diagnostics. Because the truth is known, the error of the map is known
in every cell, and one can ask:

- **Error prediction.** Do the cells a diagnostic flags have larger
  errors? Measured by the rank correlation between the diagnostic and
  the local error (1 = it ranks the cells exactly by their error, 0 = no
  better than chance).

- **Decision value.** If you mask the cells the diagnostic distrusts, is
  the rest of the map better? The *retained fraction* is the share of
  the map you keep (e.g. 0.8 = the 80% of cells the diagnostic trusts
  most). Masking always removes some error, so the comparison is with
  *random exclusion*: masking the same share of the map at random, which
  on average leaves the error unchanged. A diagnostic is useful for
  decisions if it removes more error than that, at the same retained
  fraction.

## Usage

``` r
benchmark_diagnostics(
  units,
  split = "auto",
  dev_share = 0.5,
  combined = NULL,
  components = NULL,
  combine = c("given", "rank_mean", "dev_weighted"),
  retention = seq(0.5, 0.95, by = 0.05),
  error = c("absolute", "squared", "rank"),
  n_bins = 10,
  contrasts = NULL,
  threshold = NULL,
  stability = TRUE,
  n_boot = 2000,
  conf = 0.95,
  bundle = NULL,
  seed = 1
)
```

## Arguments

- units:

  A list of
  [`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md)s
  (or a
  [`truncation_scenario_set()`](https://kkonowalik.github.io/preENM/reference/truncation_scenario_set.md)
  result).

- split:

  How scenarios are split into `"development"` and `"evaluation"`:
  `"auto"` (a random share `dev_share` of the scenarios for development,
  by `seed`), a vector named by scenario, a vector with one value per
  unit (checked for straddling), or `NULL` (all evaluation; no combined
  test).

- dev_share:

  Share of scenarios for development with `split = "auto"`.

- combined:

  Name of the combined diagnostic to test, or `NULL`. With
  `combine = "rank_mean"` or `"dev_weighted"`, it is built from
  `components` and named `combined`.

- components:

  The single diagnostics the combination is tested against (default: all
  others).

- combine:

  `"given"` (the diagnostic `combined` of the units), `"rank_mean"` (the
  mean of the within-unit ranks of the oriented components) or
  `"dev_weighted"` (a weighted mean of the ranks, with weights
  proportional to each component's error-prediction score on the
  development scenarios).

- retention:

  Retained fractions at which the decision value is compared.

- error:

  Local error: `"absolute"` (\|prediction - truth\|), `"squared"` or
  `"rank"` (the absolute difference of the within-unit ranks, for
  predictions that are not probabilities).

- n_bins:

  Bins per predictor for the response use.

- contrasts:

  Optional list of pairs of treatment names, e.g.
  [`truncation_contrasts()`](https://kkonowalik.github.io/preENM/reference/truncation_contrasts.md).

- threshold:

  Threshold of the prediction for the F-measures (default: the one that
  predicts the realised prevalence).

- stability:

  Add the prediction stability across replicates (the diagnostic
  `replicate_sd` and the tables `stability` and `stability_test`) where
  a scenario has two or more replicates.

- n_boot:

  Bootstrap resamples of scenarios for the intervals.

- conf:

  Confidence level of the intervals.

- bundle:

  Optional folder to write the bundle to.

- seed:

  Seed for the split and the bootstrap.

## Value

A list of class `benchmark_diagnostics`:

- `units`: one row per unit (scenario, replicate, treatment, split,
  control, cells, target and achieved prevalence, presence:background
  ratio, fingerprints);

- `model`: per unit and use: MAE and Spearman correlation against the
  truth, Sorensen and Jaccard similarity, calibration bias and slope;

- `error_prediction`: per unit, diagnostic and use, the Spearman
  correlation with the local error;

- `decision`: per unit, diagnostic, use and retained fraction, the mean
  error kept, that of all cells and the improvement over random
  exclusion;

- `summary`: per diagnostic, use and treatment (ordinary scenarios), the
  mean of both endpoints over scenarios with intervals;

- `pairwise`: per pair of diagnostics, the paired difference over
  scenarios with intervals;

- `combined_test`: per use, the combined diagnostic against the best
  component chosen on development data, on the evaluation scenarios;

- `controls`: the negative controls, per diagnostic and use;

- `contrasts`: per treatment contrast and use, the paired difference in
  model error, with the share recovered relative to `full`;

- `stability`: per scenario and treatment with replicates, the number of
  replicates and cells, the mean pairwise Spearman correlation of the
  replicate predictions (`stability_cor`), the mean SD per cell
  (`stability_sd`) and the mean error;

- `stability_test`: per treatment, the Spearman correlation across
  ordinary scenarios between `stability_sd` and the error, with an
  interval;

- `settings`, and `data` (the units, with `replicate_sd` where added,
  for the bundle).

## Details

Repeat this over many virtual species and landscapes (*scenarios*), and
you learn whether a diagnostic works, and in which situations (within
the sampled region, when transferring to new regions or periods such as
climate-change projections, or for the response curves). This applies to
any species distribution or ecological niche model, from any software.
In the examples, an *ideal* diagnostic, equal to the true error
(possible only with a virtual species), shows the best any diagnostic
could do, and a *noise* diagnostic shows what no information looks like.

**What preENM does and does not do.** preENM computes diagnostics whose
interpretations are not validated: no combined data-quality and novelty
surface
([`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md))
has been shown to predict independent error better than its best
component, and neither the area of applicability nor the local point
density
([`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md))
has been validated for presence-background models.
`benchmark_diagnostics()` is the harness for such tests. It does not
generate species: the truth comes from you, from virtualspecies
([`benchmark_truth()`](https://kkonowalik.github.io/preENM/reference/benchmark_truth.md)),
from
[`simulate_enm_data()`](https://kkonowalik.github.io/preENM/reference/simulate_enm_data.md)
or from a published set of virtual species, packed with its
realisations, predictions and diagnostics into
[`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md)s.
It fits nothing: the predictions come from your models (for the
truncation set, from your `fit` function; see
[`truncation_scenario_set()`](https://kkonowalik.github.io/preENM/reference/truncation_scenario_set.md)).

**Design properties, each closing a way the experiment can flatter
itself:**

- *Pairing.* Diagnostics are compared only within a unit, which holds
  one realisation and one prediction (see
  [`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md));
  realisations vary across scenarios and replicates, never within a
  comparison.

- *Splitting.* `split` assigns scenarios, not units, to development and
  evaluation: all replicates and treatments of a scenario stay on one
  side, so choosing aggregation weights or thresholds on development
  data cannot exploit repeated versions of the same truth. A split given
  per unit that puts one scenario on both sides is refused.

- *Two endpoints, reported separately.* (a) **Error prediction**: the
  Spearman correlation, within a unit, between the diagnostic (oriented
  so that higher means less reliable) and the local error of the
  prediction against the known generating probability. (b) **Decision
  value**: the error remaining when cells are excluded by the
  diagnostic, compared at *matched retained fractions* (`retention`): at
  each fraction, the cells judged most reliable are kept, and the mean
  error of the kept cells is compared with that of all cells, which is
  what random exclusion of the same fraction leaves on average. Without
  matching, a diagnostic wins by rejecting more of the map: Velazco et
  al. (2024) found that truncating projections improved predictions
  whichever extrapolation metric was used. Binary diagnostics reach any
  fraction through a stored random key that breaks ties.

- *Paired improvement across scenarios* is the headline: scores are
  averaged within a scenario (over replicates), and the mean over
  scenarios, or of the difference between two diagnostics, is given with
  a bootstrap interval over scenarios, not a correlation pooled over
  cells.

- *The combined layer.* With `combined` (a diagnostic of the units, or
  one built from `components` by `combine`), the primary test: on the
  evaluation scenarios, does the combination predict local error better
  than the best single component chosen on the development scenarios?

- *Three uses scored separately*: the regions of the units (e.g.
  prediction `within` the sampled region, `transfer` outside it) and,
  with `env`, the recovery of the `response`: cells are binned along
  each predictor (`n_bins` quantile bins), the response error of a bin
  is the absolute difference between its mean prediction and its mean
  truth, and the diagnostic is averaged per bin. Cross-validation can
  favour models that recover the response worse and transfer worse (Pili
  et al. 2025), so the uses are never collapsed.

- *Support and background.* Diagnostics built from presences alone and
  from the full training sample (`support` in
  [`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md))
  are reported separately, and treatments (e.g. narrow and wide
  background) of one replicate must share the evaluation set, so that
  the crossing tests whether apparent support reflects occurrence
  information or the background design.

- *Negative controls* (`control = TRUE`): scenarios in which the same
  predictor values imply different probabilities in different regions
  ([`negative_control_truth()`](https://kkonowalik.github.io/preENM/reference/negative_control_truth.md)).
  They are reported apart and excluded from the headline. A
  feature-space diagnostic cannot see the mechanism and should not be
  credited with reliability there; crediting a diagnostic beyond its
  information is the failure Chen et al. (2026) demonstrated for the
  area of applicability.

- *Prevalence.* The ecological prevalence (target and achieved: the mean
  probability and the realised share) and the presence:background ratio
  are reported as separate factors.

- *Discrimination and calibration.* Models are scored by the similarity
  indices (F-measures) Sorensen and Jaccard against the realised
  occurrence, as Leroy et al. (2018) recommend for virtual species, not
  by TSS, whose dependence on prevalence makes it misleading; the
  threshold predicts the realised prevalence (preENM default) unless
  `threshold` is given. Calibration is reported apart: the mean bias and
  the slope of the truth on the prediction.

- *Treatment contrasts* (`contrasts`, e.g.
  [`truncation_contrasts()`](https://kkonowalik.github.io/preENM/reference/truncation_contrasts.md)):
  the paired difference in model error between two treatments of the
  same replicate, per region and for the response, with the share of the
  loss recovered relative to a `full`-information treatment. Internal
  cross-validation is not used: it was unreliable for identifying the
  benefit of correcting sampling bias (Pili et al. 2025).

- *Prediction stability* (`stability = TRUE`): models fitted to
  replicate samples of one species should give similar maps, and
  Grimmett et al. (2020) recommend measuring this agreement between
  replicate predictions, not only performance metrics such as AUC. Where
  a scenario has two or more replicates (per treatment), the SD of their
  predictions in each cell is added to every unit as the diagnostic
  `replicate_sd` (higher = less stable), scored like any other: it needs
  no truth, so a user with replicate models can map it. `stability`
  gives, per scenario, the mean pairwise Spearman correlation of the
  replicate maps, the mean SD and the mean error; `stability_test` the
  Spearman correlation across scenarios between the mean SD and the mean
  error, with a bootstrap interval over scenarios (from 5 scenarios,
  preENM default): whether a less stable scenario is also a less
  accurate one.

**The bundle.** With `bundle`, the truth, observation realisations,
background treatments, predictions, diagnostics, split and results are
written to a documented directory with a stand-alone evaluation script
in base R
([`write_benchmark_bundle()`](https://kkonowalik.github.io/preENM/reference/write_benchmark_bundle.md)),
so another implementation can test the same claim without preENM.

**Caveats.** Independent Bernoulli generation of occurrences omits the
dispersal and population processes that create spatial dependence and
non-stationarity, so passing a simple benchmark does not establish
robustness (Grimmett et al. 2021). A result from an ideal, orthogonal
virtual landscape is not a requirement for field data, as the literature
on minimum numbers of records shows. With fewer than 5 evaluation
scenarios the intervals over scenarios are unreliable (preENM default,
not from the literature); the printout warns.

**Context.** Meynard et al. (2019) review what virtual species have
taught about SDMs and recommend practices for simulations, and Lotterhos
et al. (2022) the pitfalls of testing methods with simulated data.
Generators exist (virtualspecies, NicheA: Qiao et al. 2016), as do a
published fixed virtual-species set (Garzon-Lopez et al. 2016) and a
real-data benchmark without known truth (MarineSPEED: Bosch et al.
2018), but no benchmark of diagnostics against known truth with fixed
development and evaluation partitions, which is what the bundle
provides. Discrimination accuracy was only weakly informative about the
recovery of the true response (Warren et al. 2020), hence the separate
response use; and minimum numbers of records found in an ideal virtual
landscape were lower than in a real African one (van Proosdij et al.
2016), hence the caveat above.

Local errors and diagnostics are compared to 10 significant digits, so
that differences in the last bits cannot reorder cells.

**Status.** A preENM method: a harness, not a diagnostic. Vary the
scenarios (niche breadth, prevalence, sample size, background design,
landscape structure), `retention` and `error`.

## References

Velazco, S.J.E., Rose, M.B., De Marco, P., Regan, H.M., Franklin, J.
(2024) How far can I extrapolate my species distribution model?
Exploring Shape, a novel method. *Ecography* 2024, e06992.
[doi:10.1111/ecog.06992](https://doi.org/10.1111/ecog.06992)

Pili, A.N., Leroy, B., Zurell, D. (2025) Correcting environmental
sampling bias improves transferability of species distribution models.
*Ecography* 2025, e08002.
[doi:10.1002/ecog.08002](https://doi.org/10.1002/ecog.08002)

Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X. (2026) Inside
the area of applicability: feature-space reliability diagnostics can
miss failures in a grassland biomass map. *IEEE Transactions on
Geoscience and Remote Sensing* 64, 4418217.
[doi:10.1109/TGRS.2026.3738126](https://doi.org/10.1109/TGRS.2026.3738126)

Leroy, B., Delsol, R., Hugueny, B., Meynard, C.N., Barhoumi, C.,
Barbet-Massin, M., Bellard, C. (2018) Without quality presence-absence
data, discrimination metrics such as TSS can be misleading measures of
model performance. *Journal of Biogeography* 45, 1994-2002.
[doi:10.1111/jbi.13402](https://doi.org/10.1111/jbi.13402)

Grimmett, L., Whitsed, R., Horta, A. (2020) Presence-only species
distribution models are sensitive to sample prevalence: evaluating
models using spatial prediction stability and accuracy metrics.
*Ecological Modelling* 431, 109194.
[doi:10.1016/j.ecolmodel.2020.109194](https://doi.org/10.1016/j.ecolmodel.2020.109194)

Grimmett, L., Whitsed, R., Horta, A. (2021) Creating virtual species to
test species distribution models: the importance of landscape structure,
dispersal and population processes. *Ecography* 44, 753-765.
[doi:10.1111/ecog.05555](https://doi.org/10.1111/ecog.05555)

Meyer, H., Pebesma, E. (2021) Predicting into unknown space? Estimating
the area of applicability of spatial prediction models. *Methods in
Ecology and Evolution* 12, 1620-1633.
[doi:10.1111/2041-210X.13650](https://doi.org/10.1111/2041-210X.13650)

Meynard, C.N., Leroy, B., Kaplan, D.M. (2019) Testing methods in species
distribution modelling using virtual species: what have we learnt and
what are we missing? *Ecography* 42, 2021-2036.
[doi:10.1111/ecog.04385](https://doi.org/10.1111/ecog.04385)

Lotterhos, K.E., Fitzpatrick, M.C., Blackmon, H. (2022) Simulation tests
of methods in evolution, ecology, and systematics: pitfalls, progress,
and principles. *Annual Review of Ecology, Evolution, and Systematics*
53, 113-136.
[doi:10.1146/annurev-ecolsys-102320-093722](https://doi.org/10.1146/annurev-ecolsys-102320-093722)

Qiao, H., Peterson, A.T., Campbell, L.P., Soberon, J., Ji, L., Escobar,
L.E. (2016) NicheA: creating virtual species and ecological niches in
multivariate environmental scenarios. *Ecography* 39, 805-813.
[doi:10.1111/ecog.01961](https://doi.org/10.1111/ecog.01961)

Garzon-Lopez, C.X., Bastin, L., Foody, G.M., Rocchini, D. (2016) A
virtual species set for robust and reproducible species distribution
modelling tests. *Data in Brief* 7, 476-479.
[doi:10.1016/j.dib.2016.02.058](https://doi.org/10.1016/j.dib.2016.02.058)

Bosch, S., Tyberghein, L., Deneudt, K., Hernandez, F., De Clerck, O.
(2018) In search of relevant predictors for marine species distribution
modelling using the MarineSPEED benchmark dataset. *Diversity and
Distributions* 24, 144-157.
[doi:10.1111/ddi.12668](https://doi.org/10.1111/ddi.12668)

Warren, D.L., Matzke, N.J., Iglesias, T.L. (2020) Evaluating presence-
only species distribution models with discrimination accuracy is
uninformative for many applications. *Journal of Biogeography* 47,
167-180. [doi:10.1111/jbi.13705](https://doi.org/10.1111/jbi.13705)

van Proosdij, A.S.J., Sosef, M.S.M., Wieringa, J.J., Raes, N. (2016)
Minimum required number of specimen records to develop accurate species
distribution models. *Ecography* 39, 542-552.
[doi:10.1111/ecog.01509](https://doi.org/10.1111/ecog.01509)

## See also

[`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md),
[`truncation_scenario_set()`](https://kkonowalik.github.io/preENM/reference/truncation_scenario_set.md),
[`plot_benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/plot_benchmark_diagnostics.md),
[`write_benchmark_bundle()`](https://kkonowalik.github.io/preENM/reference/write_benchmark_bundle.md)

## Examples

``` r
# 6 simulated species with known truth; for each, the map of one model
# and two diagnostics: an ideal one (the true error of the map, known
# only for a virtual species) and one that is noise
units <- lapply(1:6, function(s) {
  sim <- simulate_enm_data(seed = s)
  pred <- sim$models[["GLM"]]
  err <- abs(pred - sim$truth)
  benchmark_unit(paste0("s", s), truth = sim$truth, prediction = pred,
                 diagnostics = list(ideal = err,
                                    noise = terra::init(err, "cell") %% 13))
})
b <- benchmark_diagnostics(units, split = NULL, n_boot = 200)
b
#> Benchmark of diagnostics: 6 scenarios (0 development, 6 evaluation), 6 units, 1 treatment(s)
#> 
#> IN SHORT
#> - within: error prediction (Spearman with local error, mean over scenarios
#>   [95% interval]) ideal 1.00 [1.00, 1.00]; noise 0.00 [0.00, 0.00].
#>   Decision value (error removed beyond random exclusion of the same area,
#>   averaged over the retained fractions): ideal 0.06 [0.06, 0.06]; noise
#>   0.00 [0.00, 0.00].
#> 
#> - Headline numbers are paired across scenarios, not pooled over cells;
#>   models are scored by Sorensen and Jaccard similarity, not TSS, and
#>   calibration apart (x$model).
#> - Independent Bernoulli occurrences omit dispersal and population
#>   processes, so passing a simple benchmark does not establish robustness
#>   (Grimmett et al. 2021); a result on an ideal virtual landscape is not a
#>   requirement for field data.
```
