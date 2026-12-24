# A crossed scenario set for testing truncation remedies

Builds the
[`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md)s
of a truncation experiment for
[`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md),
crossing treatments against a common held-out projection region, since
no published experiment separates them. The truth is yours (e.g. from
[`benchmark_truth()`](https://kkonowalik.github.io/preENM/reference/benchmark_truth.md));
the models are fitted by your `fit` function, so preENM fits nothing.

## Usage

``` r
truncation_scenario_set(
  truth,
  env,
  full,
  truncated,
  wide,
  projection,
  fit,
  correct = NULL,
  polygons = NULL,
  diagnose = NULL,
  n_presence = 100,
  n_background = 1000,
  supplement_share = 0.2,
  replicates = 5,
  scenario = "truncation",
  prevalence_target = NA_real_,
  seed = 1
)
```

## Arguments

- truth:

  Occurrence probability
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html),
  0-1).

- env:

  Predictors
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html))
  on the grid of `truth`.

- full, truncated, wide, projection:

  Regions (polygons, logical rasters or one logical value per cell): the
  whole range sampled by the full-information fit, the truncated
  sampling region, the wide background domain, and the held-out
  projection region.

- fit:

  Your model: `function(presence, background, env)` returning a
  prediction (raster or vector over the cells of `truth`, 0-1).
  `presence` and `background` are data.frames with `x`, `y` and the
  predictor values.

- correct:

  Optional `function(records, env)` returning the rows of `records` to
  keep (see Details).

- polygons:

  Optional named list of regions (given in the same ways) to draw the
  background from, e.g.
  `list(proposed = ..., area_matched = ..., environment_matched = ...)`.

- diagnose:

  Optional `function(presence, background, env, prediction)` returning a
  named list of diagnostic rasters or vectors, with optional attributes
  `direction` and `support` (as in
  [`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md)).

- n_presence, n_background:

  Records and background points per treatment.

- supplement_share:

  Share of the records replaced by records from the omitted segment in
  `supplemented_wide`.

- replicates:

  Number of realisations.

- scenario:

  Name of the scenario (call once per species-landscape scenario, with
  different names).

- prevalence_target:

  Optional target prevalence, recorded.

- seed:

  Seed.

## Value

A list of
[`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md)s,
with attribute `omitted_share` (the share of the projection cells in the
omitted segment).

## Details

**Each replicate** draws one realised occurrence of every cell from the
truth (Bernoulli), then the records and backgrounds that the treatments
share, so that treatments differ only in what they are meant to differ
in:

- `truncated_narrow`: `n_presence` records from the occupied cells of
  the `truncated` region, background from the same region;

- `truncated_wide`: the same records, background from the `wide` region
  (background-domain expansion with no new presence information);

- `supplemented_wide`: the same records with `supplement_share` of them
  replaced by records from the omitted environmental segment of the
  `full` range (the same number of records, so occurrence coverage is
  separated from sample size), on the same wide background;

- `corrected_wide`: the truncated records after `correct`, on the same
  wide background (the correction's own effect, without widening the
  fitting domain);

- `random_deletion_wide`: as many truncated records as the correction
  kept, removed at random, on the same background (whether the gain
  exceeds the effect of a smaller sample);

- `polygon_<name>`: the truncated records with background from each of
  `polygons` (e.g. `proposed`, `area_matched`, `environment_matched`:
  whether the geometry of a proposed area contributes beyond its size or
  environmental coverage);

- `full`: records and background from the whole `full` range (how much
  of the truncation-induced loss is recovered).

**Evaluation.** Every treatment of a replicate is evaluated on the same
cells and regions: `within` (the truncated region), `transfer` (the
`projection` region) and `omitted` (the projection cells whose
environment lies outside the range of the truncated region on at least
one predictor), with the response recovery from `env`. A whole-map
improvement can coexist with failure exactly where truncation mattered,
so read the `omitted` region and the response separately. Pass the
result to
[`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)
with `contrasts = truncation_contrasts()`. Internal cross-validation is
not used to judge the treatments: it has been unreliable for identifying
the benefit of correction (Pili et al. 2025).

**Correction.** `correct` takes the records (a data.frame with `x`, `y`
and the predictor values) and returns the rows to keep. The default is a
simple environmental thinning (one record per cell of a 10 x 10 x ...
grid over the predictors of the truncated records; preENM default, not
from the literature); give your own, e.g. a wrapper of
[`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md).

## References

Pili, A.N., Leroy, B., Zurell, D. (2025) Correcting environmental
sampling bias improves transferability of species distribution models.
*Ecography* 2025, e08002.
[doi:10.1002/ecog.08002](https://doi.org/10.1002/ecog.08002)

Chevalier, M., Broennimann, O., Cornuault, J., Guisan, A. (2021) Data
integration methods to account for spatial niche truncation effects in
regional projections of species distribution. *Ecological Applications*
31, e02427. [doi:10.1002/eap.2427](https://doi.org/10.1002/eap.2427)

## See also

[`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md),
[`truncation_contrasts()`](https://kkonowalik.github.io/preENM/reference/truncation_contrasts.md),
[`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md)

## Examples

``` r
# \donttest{
sim <- simulate_enm_data(seed = 1)
x <- terra::init(sim$truth, "x")
# an envelope model (1 inside the range of the records' predictors)
envelope <- function(presence, background, env) {
  v <- terra::values(env)
  r <- apply(presence[names(env)], 2, range)
  inside <- rep(TRUE, nrow(v))
  for (k in colnames(v)) inside <- inside & v[, k] >= r[1, k] &
    v[, k] <= r[2, k]
  as.numeric(inside)
}
units <- truncation_scenario_set(sim$truth, sim$env, full = x > 0,
                                 truncated = x < 19, wide = x < 21,
                                 projection = x >= 19, fit = envelope,
                                 replicates = 3)
b <- benchmark_diagnostics(units, split = NULL,
                           contrasts = truncation_contrasts(),
                           n_boot = 200)
b$contrasts[, c("contrast", "use", "difference")]
#>                        contrast      use    difference
#> 1          background_expansion   within  0.0000000000
#> 2          background_expansion transfer  0.0000000000
#> 3          background_expansion  omitted  0.0000000000
#> 4          background_expansion response  0.0000000000
#> 5           occurrence_coverage   within -0.0040255299
#> 6           occurrence_coverage transfer -0.5301506652
#> 7           occurrence_coverage  omitted -0.5301506652
#> 8           occurrence_coverage response -0.1802197742
#> 9                    correction   within -0.0205097057
#> 10                   correction transfer  0.0000000000
#> 11                   correction  omitted  0.0000000000
#> 12                   correction response -0.0099535340
#> 13         correction_vs_random   within  0.0040087593
#> 14         correction_vs_random transfer  0.0000000000
#> 15         correction_vs_random  omitted  0.0000000000
#> 16         correction_vs_random response -0.0113965383
#> 17       truncated_wide_vs_full   within  0.0198685105
#> 18       truncated_wide_vs_full transfer  0.5243398305
#> 19       truncated_wide_vs_full  omitted  0.5243398305
#> 20       truncated_wide_vs_full response  0.1630014012
#> 21     truncated_narrow_vs_full   within  0.0198685105
#> 22     truncated_narrow_vs_full transfer  0.5243398305
#> 23     truncated_narrow_vs_full  omitted  0.5243398305
#> 24     truncated_narrow_vs_full response  0.1630014012
#> 25    supplemented_wide_vs_full   within  0.0158429805
#> 26    supplemented_wide_vs_full transfer -0.0058108347
#> 27    supplemented_wide_vs_full  omitted -0.0058108347
#> 28    supplemented_wide_vs_full response -0.0172183730
#> 29       corrected_wide_vs_full   within -0.0006411952
#> 30       corrected_wide_vs_full transfer  0.5243398305
#> 31       corrected_wide_vs_full  omitted  0.5243398305
#> 32       corrected_wide_vs_full response  0.1530478671
#> 33 random_deletion_wide_vs_full   within -0.0046499545
#> 34 random_deletion_wide_vs_full transfer  0.5243398305
#> 35 random_deletion_wide_vs_full  omitted  0.5243398305
#> 36 random_deletion_wide_vs_full response  0.1644444054
# }
```
