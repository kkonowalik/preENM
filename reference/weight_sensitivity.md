# How much do the weighted seasonal indices depend on the weight function?

The weighted seasonal indices of
[`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
average one monthly quantity with weights that say how wet, dry, warm or
cold each month is. "Dryness", "warmth" and "coldness" do not define
unique weights: max(P) - P is one choice among several, and T - min(T)
has an arbitrary zero. This function recomputes the indices, and their
departures from the annual mean, under other weight functions in a
sample of cells, and reports how much each index moves and whether the
order of the cells changes, for the whole area and per region.

## Usage

``` r
weight_sensitivity(
  tmax,
  tmin,
  prec,
  tmean = NULL,
  indices = NULL,
  schemes = c("rank", "inverse", "threshold"),
  custom = NULL,
  k_P = 10,
  k_T = 1,
  regions = NULL,
  region_col = NULL,
  n_sample = 20000,
  seed = 1,
  temp_units = c("auto", "C", "K", "K10")
)
```

## Arguments

- tmax, tmin, prec, tmean, temp_units:

  Monthly climate as in
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md):
  12-layer
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)s
  or 12 files each. `tmax` and `tmin` are needed for the PET indices;
  without them give `tmean` and set `tmax = NULL, tmin = NULL`.

- indices:

  Indices to recompute: any of `"temp_wet_weighted"`,
  `"temp_dry_weighted"`, `"prec_warm_weighted"`, `"prec_cold_weighted"`,
  their departures (`"temp_wet_departure"` and so on) and the PET
  analogues (`"pet_wet_weighted"` and so on). Default: the four weighted
  indices and their departures.

- schemes:

  Built-in alternatives to the linear weights: any of `"rank"`,
  `"inverse"` and `"threshold"`.

- custom:

  Optional named list of weight functions `function(x, high)`, see
  Details.

- k_P, k_T:

  Constants of the inverse weights (mm, degrees).

- regions, region_col:

  Optional regions for separate summaries, as in
  [`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md).

- n_sample:

  Number of cells sampled (all cells if the raster has no more).

- seed:

  Seed of the sample (`NULL` for none).

## Value

An object of class `weight_sensitivity`: `summary` (one row per index,
scheme and region: `cells`, `spearman`, `pearson`, `mad` (median
absolute difference to the linear weights, in the units of the index),
`rel_mad` (`mad` / interquartile range of the linear values)), `indices`
(one row per index and region: the lowest `spearman`, the scheme behind
it, the largest `rel_mad`, and the `grade`), `values` (a data.frame of
the sampled cells: coordinates, region, and each index under each scheme
as `<index>.<scheme>`) and `settings`.

## Details

**Weight functions.** For each of the four directions, with x the
monthly precipitation P (wet, dry) or mean temperature T (warm, cold):

|  |  |  |  |  |
|----|----|----|----|----|
| Scheme | wet | dry | warm | cold |
| `linear` (as in [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)) | P | max(P) - P | T - min(T) | max(T) - T |
| `rank` | rank of P | rank of -P | rank of T | rank of -T |
| `inverse` | 1 / (max(P) - P + k_P) | 1 / (P + k_P) | 1 / (max(T) - T + k_T) | 1 / (T - min(T) + k_T) |
| `threshold` | 1 if P \> mean(P) | 1 if P \< mean(P) | 1 if T \> mean(T) | 1 if T \< mean(T) |

Ranks run from 0 (the lowest month) to 11, ties averaged. The inverse
weights grow towards the wettest, driest, warmest or coldest month;
`k_P` and `k_T` keep them finite. The threshold weights select the half
of the year above or below the mean, so they partly bring back the
selection of months that the indices were made to avoid. A scheme of
your own is a function of the 12 monthly values and of `high` (`TRUE`
for wet and warm, `FALSE` for dry and cold) that returns 12 weights of
at least 0. When the weights of a cell are all 0 (no season), the index
is the plain mean, as in
[`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md).

**What is reported.** For every index and scheme, against the `linear`
weights: the Spearman rank correlation over the sampled cells (does the
order of the cells, which is what a model uses, change?), the Pearson
correlation, and the median absolute difference, also relative to the
interquartile range of the linear values. An index is graded *robust*
when its lowest rank correlation with the linear weights is at least
0.9, *moderately robust* from 0.7 and *sensitive* below (preENM
defaults, not from the literature).

**Judge the departures.** The absolute forms are the annual mean plus
one synchrony term (see
[`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)),
so they keep the order of bio1 or bio12 whatever the weights, and look
robust for that reason alone. The departures contain only the term the
weights shape, so they show whether the seasonal signal itself depends
on the choice.

**Status and limits.** A preENM method: the alternatives are reasonable
readings of "dryness", "warmth" and "coldness", not a complete set. The
result depends on the area and the sample; use your M and the regions
where the species lives. Vary the schemes, `k_P` and `k_T` (their
defaults, 10 mm and 1 degree, are preENM defaults, not from the
literature), and add your own weights through `custom`.

## References

Booth, T.H. (2022) Checking bioclimatic variables that combine
temperature and precipitation data before their use in species
distribution models. *Austral Ecology* 47, 1506-1514.
[doi:10.1111/aec.13234](https://doi.org/10.1111/aec.13234)

Markham, C.G. (1970) Seasonality of precipitation in the United States.
*Annals of the Association of American Geographers* 60, 593-597.
[doi:10.1111/j.1467-8306.1970.tb00743.x](https://doi.org/10.1111/j.1467-8306.1970.tb00743.x)

## See also

[`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md),
[`plot_weight_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_weight_sensitivity.md),
[sensitivity_analyses](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md)

## Examples

``` r
r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12, ymin = 36,
                 ymax = 48, nlyrs = 12)
x <- terra::init(r[[1]], "x") / 12
y <- terra::init(r[[1]], "y")
season <- sin((1:12 - 4) / 12 * 2 * pi)
tmax <- terra::rast(lapply(1:12, function(m) 34 - 1.5 * (y - 36) +
                             11 * season[m]))
tmin <- tmax - 10
prec <- terra::rast(lapply(1:12, function(m) {
  20 + 80 * (1 - x) * pmax(-season[m], 0) + 80 * x * pmax(season[m], 0)
}))
ws <- weight_sensitivity(tmax, tmin, prec)
ws
#> Weight functions of the seasonal indices: 8 indices, 3 alternative(s) to the linear weights (rank, inverse, threshold), 144 cells
#> 
#> IN SHORT
#> - Robust to the choice of weights: temp_wet_departure, temp_dry_weighted,
#>   temp_dry_departure, prec_warm_weighted, prec_warm_departure,
#>   prec_cold_weighted, prec_cold_departure.
#> - Moderately robust: temp_wet_weighted.
#> - The order of the cells changes most for temp_wet_weighted under the
#>   threshold weights (rank correlation with the linear weights 0.88).
#> 
#>                index cells min_spearman worst_scheme max_rel_mad
#>    temp_wet_weighted   144         0.88    threshold        0.46
#>   temp_wet_departure   144         0.92         rank        0.92
#>    temp_dry_weighted   144         0.96    threshold        0.23
#>   temp_dry_departure   144         0.93    threshold        0.35
#>   prec_warm_weighted   144         1.00      inverse        0.40
#>  prec_warm_departure   144         1.00      inverse        0.40
#>   prec_cold_weighted   144         1.00      inverse        0.40
#>  prec_cold_departure   144         1.00      inverse        0.40
#>              grade
#>  moderately robust
#>             robust
#>             robust
#>             robust
#>             robust
#>             robust
#>             robust
#>             robust
#> 
#> min_spearman = lowest rank correlation over the cells between an
#> alternative and the linear weights of climate_indices(), and worst_scheme
#> the alternative behind it; max_rel_mad = largest median absolute difference
#> to the linear weights, divided by the interquartile range of the linear
#> values. Grades: robust at least 0.9, moderately robust at least 0.7,
#> sensitive below: preENM defaults, not from the literature. Judge the
#> departures: the absolute forms follow bio1 or bio12 whatever the weights.
#> Every scheme against the linear one: $summary.
#> 
#> A preENM sensitivity analysis: how much the result depends on the weight
#> function of the seasonal indices. The others are listed in
#> ?sensitivity_analyses.
plot_weight_sensitivity(ws)

# weights of your own: squared distance from the extreme month
sq <- function(x, high) if (high) (x - min(x))^2 else (max(x) - x)^2
weight_sensitivity(tmax, tmin, prec, custom = list(squared = sq))
#> Weight functions of the seasonal indices: 8 indices, 4 alternative(s) to the linear weights (rank, inverse, threshold, squared), 144 cells
#> 
#> IN SHORT
#> - Robust to the choice of weights: temp_wet_departure, temp_dry_weighted,
#>   temp_dry_departure, prec_warm_weighted, prec_warm_departure,
#>   prec_cold_weighted, prec_cold_departure.
#> - Moderately robust: temp_wet_weighted.
#> - The order of the cells changes most for temp_wet_weighted under the
#>   squared weights (rank correlation with the linear weights 0.87).
#> 
#>                index cells min_spearman worst_scheme max_rel_mad
#>    temp_wet_weighted   144         0.87      squared        0.53
#>   temp_wet_departure   144         0.92         rank        1.05
#>    temp_dry_weighted   144         0.96    threshold        0.23
#>   temp_dry_departure   144         0.93    threshold        0.35
#>   prec_warm_weighted   144         1.00      squared        0.40
#>  prec_warm_departure   144         1.00      squared        0.40
#>   prec_cold_weighted   144         1.00      inverse        0.40
#>  prec_cold_departure   144         1.00      inverse        0.40
#>              grade
#>  moderately robust
#>             robust
#>             robust
#>             robust
#>             robust
#>             robust
#>             robust
#>             robust
#> 
#> min_spearman = lowest rank correlation over the cells between an
#> alternative and the linear weights of climate_indices(), and worst_scheme
#> the alternative behind it; max_rel_mad = largest median absolute difference
#> to the linear weights, divided by the interquartile range of the linear
#> values. Grades: robust at least 0.9, moderately robust at least 0.7,
#> sensitive below: preENM defaults, not from the literature. Judge the
#> departures: the absolute forms follow bio1 or bio12 whatever the weights.
#> Every scheme against the linear one: $summary.
#> 
#> A preENM sensitivity analysis: how much the result depends on the weight
#> function of the seasonal indices. The others are listed in
#> ?sensitivity_analyses.
```
