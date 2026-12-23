# Sources of uncertainty of a prediction, side by side

**In plain words.** A suitability map can be uncertain for different
reasons in different places: here the records were badly georeferenced,
there the algorithms disagree, elsewhere the conditions are new, the
area was barely surveyed, or the climate models diverge. Knowing which
reason applies where tells you what would help (better coordinates, more
surveys, another climate model). `reliability_report()` puts the
uncertainty layers you have computed side by side on one grid, says how
far they tell the same story (their correlations), and maps which source
dominates in each cell. A single combined index is offered only on
request, because collapsing different reasons into one number hides
which one matters.

## Usage

``` r
reliability_report(
  spread = NULL,
  ensemble = NULL,
  novelty = NULL,
  ignorance = NULL,
  partition = NULL,
  region = NULL,
  novelty_layer = c("auto", "di", "mop", "shape", "nt2"),
  template = NULL,
  index = FALSE,
  rescale = c("rank", "quantile"),
  clip = c(0.02, 0.98),
  weights = NULL,
  high_cor = 0.7,
  n_sample = 1e+05,
  filename = NULL,
  overwrite = FALSE,
  big_cells = 1e+07,
  seed = 1
)
```

## Arguments

- spread:

  A
  [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md)
  result.

- ensemble:

  An
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
  result.

- novelty:

  An
  [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)
  result.

- ignorance:

  An
  [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md)
  or
  [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
  result.

- partition:

  A
  [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md)
  result.

- region:

  Optional polygon (sf, SpatVector or path) for a second summary. Also a
  result of
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
  [`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md)
  or
  [`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md),
  or an extent (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- novelty_layer:

  Layer of `novelty`: `"auto"` (`di` if computed, else `mop`), `"di"`,
  `"mop"`, `"shape"` or `"nt2"`.

- template:

  Optional raster defining the common grid (default: the component with
  the most cells).

- index:

  Compute the combined index and the dominant source.

- rescale:

  `"rank"` (percentile among the cells) or `"quantile"` (linear between
  the `clip` quantiles, clipped).

- clip:

  Lower and upper quantiles for `rescale = "quantile"`.

- weights:

  Optional named weights of the components for the index.

- high_cor:

  Absolute rank correlation from which two components are reported as
  telling the same story (preENM default, not from the literature).

- n_sample:

  Cells sampled for the correlations, summaries and rescaling.

- filename:

  Optional GeoTIFF for the components (and, with `index`, the index and
  the dominant source).

- overwrite:

  Overwrite `filename`.

- big_cells:

  Rasters with more cells are processed with every intermediate layer in
  temporary files (terra option `todisk`).

- seed:

  Seed for the cell sample.

## Value

An object of class `reliability_report`: `raster` (the aligned
components on their own scales and, with `index`, `index` and
`dominant`), `supplied` and `missing` (the components given and not
given), `correlation` (pairwise Spearman correlations over the sampled
cells), `summary` (per component, area and region: cells, median, 10th
and 90th percentiles), `dominant` (share of cells each component
dominates) and `settings`.

## Details

preENM measures the uncertainty of a prediction from several sources,
each in its own function: the georeferencing error of the records
([`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md)),
the disagreement between algorithms
([`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)),
environmental novelty
([`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)),
the sparseness of the data
([`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md),
[`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md))
and the variance between projections of different scenarios or models
([`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md)).
The field lacks tools to consider these sources jointly, and asks for
maps of aggregated model confidence (Kass et al. 2025).
`reliability_report()` brings the results you have onto one grid and
reports them **side by side**, each on its own scale; a combined index
is offered only second, on request.

|  |  |  |
|----|----|----|
| Component | From | Layer (larger = less reliable) |
| `coordinates` | [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md) | SD of the predictions of models fitted to jittered records |
| `models` | [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md) | SD of the predictions of the algorithms |
| `novelty` | [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md) | the dissimilarity index of the area of applicability (`di`) when computed, else MOP (`novelty_layer`) |
| `ignorance` | [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md), [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md) | biogeographical ignorance |
| `partition` | [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md) | total variance between the projections |

**Output first: the components.** The components are aligned to one grid
(`template`, by default the finest grid among them; resampled
bilinearly), kept on their own scales in `raster`, and summarised over
the area and, with `region`, inside it. Their pairwise rank (Spearman)
correlations are reported prominently: two components that tell the same
story make any combination count it twice. A component that was not
given is listed as not supplied, never treated as zero uncertainty.

**Second, on request: an index and the dominant source.** With
`index = TRUE`, each component is rescaled to 0-1 over the area, by its
percentile among the cells (`rescale = "rank"`, default) or linearly
between its `clip` quantiles (`"quantile"`), and the index is their
weighted mean (equal `weights` unless given; `NA` where any component is
missing). It is a user-defined summary, not a probability and not a
validated measure of confidence or reliability. With at least two
components, `dominant` names the component with the largest rescaled
value in each cell: the source that is relatively worst there.

**What it cannot tell.** A feature-space diagnostic can miss failure.
Chen et al. (2026) found most records of the worst-predicted vegetation
type inside the area of applicability, with an error inside it about
twice the pooled cross-validated one, because different response regimes
can share the same distribution of the predictors. Low novelty and low
disagreement between models together therefore do not establish that a
prediction is reliable; that is the misreading a combined layer invites.
A map of biogeographical ignorance that combines several indicators of
data quality (Tessarolo et al. 2021) is the nearest precedent; no
published method combines georeferencing error, model disagreement,
environmental novelty and data sparseness into one calibrated surface.

**Validation.** The index would become a measure of reliability, rather
than a summary, only if it predicted independent error (or the coverage
of prediction intervals) better than its strongest single component, and
did so within relevant subgroups (regions, habitats, species), not only
on average: a calibration that is repaired overall can leave an
identifiable subgroup poorly covered. This test has not been done; with
independent data,
[`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
(errors by stratum) and the components of this report are the material
for it.

For novelty that test exists:
[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
measures the accuracy at evaluation points in classes of novelty or of
environmental coverage, and maps where the model still works, after
Bennion et al. (2027). Do it before reading the novelty component as
unreliability.

**Status and what to vary.** A preENM summary of results of other
functions; it adds no new measure. Vary `rescale`, `clip` and `weights`;
an index whose map changes with them carries little information beyond
its components. Large rasters are processed block by block by terra, and
above `big_cells` cells every intermediate layer goes to temporary
files.

## References

Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F., Hortal, J. (2021)
Using maps of biogeographical ignorance to reveal the uncertainty in
distributional data hidden in species distribution models. *Ecography*
44, 1743-1755.
[doi:10.1111/ecog.05793](https://doi.org/10.1111/ecog.05793)

Kass, J.M., Smith, A.B., Warren, D.L., et al. (2025) Achieving higher
standards in species distribution modeling by leveraging the diversity
of available software. *Ecography* 2025, e07346.
[doi:10.1111/ecog.07346](https://doi.org/10.1111/ecog.07346)

Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X., Wang, Q.
(2026) Inside the area of applicability: feature-space reliability
diagnostics can miss failures in a grassland biomass map. *IEEE
Transactions on Geoscience and Remote Sensing* 64, 4418217.
[doi:10.1109/TGRS.2026.3738126](https://doi.org/10.1109/TGRS.2026.3738126)

Bennion, M., Lundquist, C., Stephenson, F., Kelly, M., Mills, S.,
Brough, T. (2027) Examining the predictive performance of species
distribution models in poorly sampled spaces to support communication of
uncertainty. *Ecological Modelling* 525, 111960.
[doi:10.1016/j.ecolmodel.2026.111960](https://doi.org/10.1016/j.ecolmodel.2026.111960)

## See also

[`plot_reliability_report()`](https://kkonowalik.github.io/preENM/reference/plot_reliability_report.md),
[`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md),
[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
ens <- ensemble_models(sim$models, n_sample = 2000)
m <- terra::crop(sim$env, terra::ext(14, 20, 49, 55))
ex <- extrapolation_risk(m, sim$env)
rr <- reliability_report(ensemble = ens, novelty = ex)
rr
#> Sources of uncertainty: 2 of 5 supplied; 4800 cells compared
#> 
#> IN SHORT
#> - Supplied: models, novelty. Not supplied: coordinates, ignorance,
#>   partition. These are unknown, not zero: a cell can look reliable here
#>   only because a source was not measured.
#> - Rank correlations between the components: models-novelty 0.03. No two
#>   tell the same story.
#> - Relatively worst source, by share of cells: novelty 51%, models 49% (on
#>   rank-rescaled components).
#> - Low novelty and low disagreement between models do not establish that a
#>   prediction is reliable: failures occur where different responses share
#>   the same predictors (Chen et al. 2026).
#> 
#> Components (own scales; larger = less reliable):
#>  component where cells median   q10   q90
#>     models  area  4800  0.244 0.152 0.338
#>    novelty  area  4800  0.516 0.412 2.120
#> 
#> Spearman correlations:
#>         models novelty
#> models    1.00    0.03
#> novelty   0.03    1.00
#> 
#> coordinates = SD over models fitted to jittered records; models = SD between
#> algorithms; novelty = mop of extrapolation_risk(); ignorance =
#> biogeographical ignorance; partition = variance between projections. 'Tell
#> the same story' from |rho| >= 0.7 (a preENM default, not from the
#> literature). Validation of an index against independent error within
#> subgroups has not been done: see the help.
rr2 <- reliability_report(ensemble = ens, novelty = ex, index = TRUE)
plot_reliability_report(rr2, "both")
```
