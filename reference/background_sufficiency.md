# How many background points are enough to represent the environment of M?

[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
draws `n = 10000` points by default, yet the number and the spatial
spread of background points change presence-background models (Whitford
et al. 2024), and the best number depends on the species and the study
area (Rausell-Moreno et al. 2025). `background_sufficiency()` checks the
part of the question that does not depend on the model: how many points
are needed for the background to represent the environment available in
the calibration area. It draws background at an increasing series of
`n`, several times each, and measures:

## Usage

``` r
background_sufficiency(
  raster,
  ns = c(250, 500, 1000, 2500, 5000, 10000, 25000, 50000),
  n_rep = 5,
  ref_n = 1e+05,
  total_bins = 1000,
  env_cumvar = 0.95,
  env_axes = NULL,
  tol = 0.01,
  n_presences = NULL,
  log_vars = NULL,
  seed = 1,
  ...
)
```

## Arguments

- raster:

  Predictor layers clipped to M
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or files), as for
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md).

- ns:

  Numbers of background points to try.

- n_rep:

  Replicate draws per `n` (different seeds).

- ref_n:

  Cells in the reference sample of M (all cells if fewer).

- total_bins:

  Approximate number of environmental bins.

- env_cumvar, env_axes:

  PCs used for the bins: those explaining `env_cumvar` of the variance
  (at most 3), or exactly `env_axes`.

- tol:

  Tolerance of the saturation (coverage, 0-1).

- n_presences:

  Optional number of presences, to report the ratio of background to
  presences.

- log_vars:

  Layers log-transformed for the PCA (default: bioclim precipitation
  amounts).

- seed:

  Random seed of the reference sample and the draws.

- ...:

  Further arguments for
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
  (e.g. `method`, `effort`, `target`, `exclude`), so that the background
  you will use is the one assessed.

## Value

An object of class `background_sufficiency`: `draws` (one row per `n`
and replicate), `summary` (per `n`: mean and SD of the measures, and the
differences between draws, `set_overlap` and `set_difference`),
`recommended_n`, `saturated` (`NA` when the raster leaves only one size
to test), `reference` (bins, PCs) and `settings`. See
[`plot_background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/plot_background_sufficiency.md).

## Details

- **Coverage of environmental space**: the environment of M is a PCA of
  a large reference sample of its cells (`ref_n`), cut into about
  `total_bins` bins on the first PCs (as in
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)'s
  environmental methods). Coverage is the share of the occupied bins
  that hold at least one background point (`coverage`), and the share of
  the area of M in covered bins (`coverage_area`). Rare environments, in
  bins with few cells, are the last to be covered.

- **Stability of the marginal distributions**: the largest
  Kolmogorov-Smirnov distance between the background and the reference
  values of any layer (`ks_max`). It falls roughly as one over the
  square root of `n` for a uniform background; for a biased (effort or
  target-group) background it levels off at the size of the bias.

- **Differences between background sets**: when the models are fitted to
  several background sets, how different are the sets themselves? For
  every pair of draws of the same `n`: the share of covered bins they
  have in common (`set_overlap`) and the total variation distance
  between their distributions over the bins (`set_difference`, the share
  of points that would have to move to other bins to make the two
  alike). It falls as `n` grows. This is the part of the difference
  between models fitted to different sets that comes from the
  environment sampled, a hint before modelling; how much the models
  themselves differ, and so how many sets are needed, is measured on
  pilot models with
  [`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md).

**Recommended n**: the smallest `n` whose mean coverage is within `tol`
(default 1 percentage point) of the coverage at the largest `n` tested.
When coverage still rises by more than `tol` between the two largest
`n`, the curve has not saturated within the range tested, and the
printout says so.

This is about representing M, not about the accuracy of a particular
model: in simulations, the best background was about 0.5-1 times the
number of presences or about 5% of the cells of the area, depending on
prevalence, and the number of background points mattered little for
projections to future climates (Rausell-Moreno et al. 2025). Use the
saturation point as a defensible lower bound for representing the
environment, and test the models themselves if they are sensitive.

**What it measures.** How well a background of each size covers the
environment of the area. It does not show that a model fitted with that
number of points converges or gives stable estimates, which depends on
the algorithm.

**Status and what to vary.** A preENM method. The answer depends on the
environmental space (`total_bins`, `env_cumvar`) and on `tol`: a finer
space needs more points before coverage saturates.

## References

Whitford, A.M., Shipley, B.R., McGuire, J.L. (2024) The influence of the
number and distribution of background points in presence-background
species distribution models. *Ecological Modelling* 488, 110604.
[doi:10.1016/j.ecolmodel.2023.110604](https://doi.org/10.1016/j.ecolmodel.2023.110604)

Rausell-Moreno, A., Galiana, N., Naimi, B., Araujo, M.B. (2025)
Improving species distribution models by optimising background points:
impacts on current and future climate projections. *Ecological
Modelling* 507, 111177.
[doi:10.1016/j.ecolmodel.2025.111177](https://doi.org/10.1016/j.ecolmodel.2025.111177)

## See also

[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md),
[`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
bs <- background_sufficiency(sim$env, ns = c(100, 250, 500, 1000, 2500),
                             n_rep = 3, total_bins = 400, seed = 1)
bs
#> Background sufficiency (uniform background): n from 100 to 2 500, 3 draws each
#> 
#> IN SHORT
#> - Coverage has not saturated within the range tested: it still rises from
#>   93.3% to 100.0% between n = 1 000 and 2 500. Test larger n, or accept
#>   that the rarest environments (0 bins with at most 2 of the reference
#>   cells) stay partly uncovered.
#> - The marginal distributions differ from those of M by at most 0.024
#>   (Kolmogorov-Smirnov distance, worst layer) at that n, 0.024 at the
#>   largest.
#> - Two background sets of n = 2 500 drawn the same way share 100.0% of their
#>   covered environmental bins, and 15.2% of the points of one would have to
#>   move to other bins to match the other. This is how much the environment
#>   sampled differs between sets: the smaller it is, the less reason models
#>   fitted to different sets have to differ, though some algorithms amplify
#>   small differences. How much the models themselves differ, and how many
#>   sets are enough, is measured on pilot models with
#>   replicate_sufficiency().
#> - The number and spread of background points change model predictions in a
#>   species-dependent way (Whitford et al. 2024); test your models at the
#>   chosen n and at a larger one if the result matters. Coverage of the
#>   environment is not the same as a stable model fit, which depends on the
#>   algorithm.
#> 
#>     n coverage coverage_sd coverage_area ks_max ks_sd set_overlap
#>   100    0.223       0.004         0.223  0.115 0.048       0.134
#>   250    0.482       0.010         0.482  0.068 0.036       0.300
#>   500    0.734       0.019         0.734  0.051 0.005       0.593
#>  1000    0.933       0.006         0.933  0.048 0.007       0.879
#>  2500    1.000       0.000         1.000  0.024 0.003       1.000
#>  set_difference
#>           0.787
#>           0.624
#>           0.441
#>           0.309
#>           0.152
#> 
#> coverage = share of the environmental bins of M (PC1-PC2, 100% of the
#> variance, 20 bins per axis, from 4 800 reference cells) holding at least
#> one background point; coverage_area = share of the area of M in covered
#> bins; ks_max = largest Kolmogorov-Smirnov distance between background and
#> reference values of any layer; _sd over 3 draws; set_overlap = mean share
#> of the covered bins that two draws of the same n have in common;
#> set_difference = mean total variation distance between the bin
#> distributions of two draws (the share of points that would have to move).
#> Saturation = within 0.01 of the coverage at the largest n: a preENM
#> default, not from the literature.
#> 
#> A preENM sensitivity analysis: how much the result depends on the number of
#> background points. The others are listed in ?sensitivity_analyses.
plot_background_sufficiency(bs)
```
