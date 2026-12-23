# How niche breadth and shape change with grain

In plain words: the same records describe a wider or narrower niche
depending on the cell size of the climate layers they are matched to. A
record placed in a 1 km cell gets the climate of that cell; in a 100 km
cell it gets the average of a large area, and records that fall in the
same coarse cell become one. `niche_scaling()` measures the breadth and
the shape of the niche occupied by the records at a series of coarser
grains and says how much they change. Lu & Jetz (2026) did this for 1810
bird species and found that a quarter of them had a niche breadth twice
as large (or half as large) at a 100 times coarser grain, and that which
species count as niche specialists depends on the grain. Use it to see
whether the grain of the predictors matters for a niche estimate, before
choosing the grain or comparing niche breadths between species or
studies that used different grains. It fits no model.

## Usage

``` r
niche_scaling(
  records,
  env,
  vars = NULL,
  factors = c(1, 2, 4, 8, 16, 32, 64, 128),
  method = c("average", "med", "near"),
  dedupe = TRUE,
  thin_km = NULL,
  n_rep = 100,
  min_records = 20,
  coords = NULL,
  points_crs = "EPSG:4326",
  seed = 1,
  file = NULL,
  width = 2400,
  height = 1600,
  verbose = TRUE
)
```

## Arguments

- records:

  Presence records: a data.frame with coordinates, a CSV path, an `sf`
  object or a
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html).
  Results of a filter or thinning are taken as they are (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- env:

  Predictor layers at their native grain: a
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or file paths.

- vars:

  Names of the variables that span the niche (at least two; default: all
  layers), or the result of
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md).
  Lu & Jetz (2026) used temperature and precipitation.

- factors:

  Aggregation factors (whole numbers, 1 = native grain). The default
  spans a 128-fold change, as in Lu & Jetz (2026).

- method:

  GDAL resampling method for aggregation: `"average"` (default), `"med"`
  (median) or `"near"`.

- dedupe:

  Count records that fall in the same cell once at each grain.

- thin_km:

  Optional minimum distance (km) for thinning the records before the
  analysis, repeated `n_rep` times
  ([`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md)).

- n_rep:

  Number of thinning runs when `thin_km` is given.

- min_records:

  Fewest records at a grain for a covariance worth reading (a preENM
  default, not from the literature).

- coords, points_crs:

  Coordinate columns and their CRS when `records` is a table.

- seed:

  Random seed for the thinning (`NULL` for none).

- file:

  Optional file name(s): the plot of the scaling
  ([`plot_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/plot_niche_scaling.md))
  is saved there.

- width, height:

  Size of the saved figure in pixels.

- verbose:

  Print progress.

## Value

An object of class `niche_scaling`:

- `table`: one row per grain: `factor`, `cell_km` (side of a square cell
  of the same area at the records' median latitude), `records` (records
  used, median over thinning runs), `breadth`, one column per variable
  (its variance), `shape`, `breadth_all` (the breadth with the
  duplicates in a cell kept, equal to `breadth` when `dedupe = FALSE`),
  and with thinning replicates the 2.5% and 97.5% quantiles of each
  measure (`_lo`, `_hi`);

- `scaling`: one row per measure (`breadth`, each variable, `shape`)
  with `finest`, `coarsest`, `fold`, `log2_fold`, `range_fold`, `cv`,
  `slope_km`, `slope_doubling` and `contribution` (share of the log2
  fold change of the breadth, for the variables and the shape);

- `replicates`: the metrics for every thinning run and grain;

- `ellipses`: per grain, the mean and covariance of the first two
  variables in the first run, for
  [`plot_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/plot_niche_scaling.md);

- `records`: values of the first two variables at the records used at
  the finest grain (first run);

- `notes` and `settings`.

See
[`plot_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/plot_niche_scaling.md)
and
[`write_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/write_niche_scaling.md).

## Details

**At each grain** (the native resolution times each of `factors`):

1.  The layers are aggregated with GDAL to the mean (`method`) of the
    native cells, as in
    [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md),
    but only over the coarse cells that hold records, so that a global
    30 arc-second layer is not averaged as a whole. The records keep
    their coordinates, as in Lu & Jetz (2026): this mimics records that
    are only accurate to that grain.

2.  With `dedupe = TRUE` (default, as in Lu & Jetz 2026) the records
    that fall in the same cell count once.

3.  The covariance matrix S of the variables at the records gives the
    **niche breadth**, the generalized variance det(S) (Lu et al. 2021).
    It is the product of the **univariate breadths** (the variance of
    each variable) and the **niche shape**, det(R), the determinant of
    the correlation matrix: 1 - rho^2 for two variables, 1 for a round
    niche and close to 0 for an elongated one, whose variables change
    together.

**Thinning replicates.** With `thin_km`, the records are first thinned
by distance
[`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md)
`n_rep` times; every metric is computed for each thinned set, and the
median per grain is reported, with the 2.5% and 97.5% quantiles (Lu &
Jetz 2026 used 100 sets).

**Scale dependence.** For the breadth, each univariate breadth and the
shape: `fold`, the value at the coarsest grain divided by the value at
the finest; `range_fold`, the largest value divided by the smallest;
`cv`, the coefficient of variation (SD / mean) across grains, the scale
variability of Lu & Jetz (2026); `slope_km`, the slope of log2(value) on
the cell size in km, their scale slope (positive: larger at coarser
grains); and `slope_doubling`, the slope of log2(value) on log2(cell
size), i.e. the change in log2 units per doubling of the cell, which,
unlike `slope_km`, does not depend on the grains chosen. Because the
breadth is the product of its parts, its log2 fold change is the sum of
the log2 fold changes of the univariate breadths and of the shape
(exactly without thinning replicates, nearly so with them, as medians
are taken per part): `contribution` says which variable drives the
change. All these measures are unit-free: rescaling a variable (e.g. mm
to cm) changes the breadth by a constant factor at every grain and
leaves them unchanged.

**Status, assumptions and limits.** Adapted from Lu & Jetz (2026), with
the generalized variance and its partition from Lu et al. (2021).
`slope_doubling`, `range_fold` and `contribution` are preENM additions.
The breadth describes the realized niche occupied by the records, not
the fundamental niche, and is sensitive to sampling bias: thin the
records first, or give `thin_km`. The generalized variance needs no
normal distribution, but one far record can widen it, so remove outliers
first (e.g. with the outlier tests of
[`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)).
Removing duplicates at coarse grains gives isolated records in rare
conditions more weight, and can widen the niche at coarse grains (Lu &
Jetz 2026); `dedupe = FALSE` shows how much of the change comes from
that. The covariance needs records: fewer than `min_records` at a grain
are flagged. Averaging smooths extremes, so fine structure such as cold
summits is lost at coarse grains, which is part of what is measured. Lu
& Jetz (2026) studied birds with two variables; how general their
figures are for other groups is not known. The rank of species is less
sensitive than the values: across 20, 40 and 80 km cells, Rahimi & Jung
(2026) found the breadths of climatic niches of range maps correlated at
rho = 0.99 (40 km) and 0.95 (80 km) with those at 20 km.

**What to vary.** `factors` (grains up to the accuracy of the records
and to the grain the model will use), `vars` (the effect differs between
variables: temperature changed more than precipitation in Lu & Jetz
2026), `dedupe`, and `thin_km` and `n_rep`.

## References

Lu, M., Jetz, W. (2026) The spatial scaling of species' climatic niche
geometry. *Global Ecology and Biogeography* 35, e70350.
[doi:10.1111/geb.70350](https://doi.org/10.1111/geb.70350)

Lu, M., Winner, K., Jetz, W. (2021) A unifying framework for quantifying
and comparing n-dimensional hypervolumes. *Methods in Ecology and
Evolution* 12, 1953-1968.
[doi:10.1111/2041-210X.13665](https://doi.org/10.1111/2041-210X.13665)

Lu, M., Jetz, W. (2023) Scale-sensitivity in the measurement and
interpretation of environmental niches. *Trends in Ecology & Evolution*
38, 554-567.
[doi:10.1016/j.tree.2023.01.003](https://doi.org/10.1016/j.tree.2023.01.003)

Rahimi, E., Jung, C. (2026) A global dataset of climatic niche grid
space for biodiversity. *Scientific Data*, article in press.
[doi:10.1038/s41597-026-08979-2](https://doi.org/10.1038/s41597-026-08979-2)

## See also

[`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md)
for the effect of grain on the choice of variables,
[`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)
for niche breadth in a grid of environmental space.

## Examples

``` r
sim <- simulate_enm_data(seed = 1, n_presence = 300)
ns <- niche_scaling(sim$presence, sim$env, factors = c(1, 2, 4, 8),
                    verbose = FALSE)
ns
#> Niche scaling: 2 variables (env1, env2), 4 grain(s) from 9.8 km to 79 km; 300 records
#> 
#> IN SHORT
#> - The niche breadth depends moderately on the grain: at 79 km it is 1.84
#>   times the breadth at 9.8 km (wider); across all grains the largest is
#>   1.84 times the smallest.
#> - The change comes mostly from env2 (51% of the log change of the breadth).
#>   Its variance changes 1.36 times.
#> - The niche shape changes by less than 20% (1.00 to 1.00).
#> - With the duplicates in a cell kept, the breadth changes 1.05 times
#>   instead: most of the change comes from counting the records of a cell
#>   once (300 records at the finest grain, 63 at the coarsest), which gives
#>   isolated records in rare conditions more weight.
#> - Report the grain with the niche breadth, and compare breadths between
#>   species or studies at the same grain.
#> 
#>  factor cell_km records breadth   env1   env2 shape breadth_all
#>       1    9.82     300 0.00250 0.0454 0.0551 0.999     0.00250
#>       2   19.60     266 0.00261 0.0475 0.0549 0.999     0.00250
#>       4   39.30     168 0.00313 0.0536 0.0585 0.999     0.00251
#>       8   78.50      63 0.00460 0.0612 0.0751 0.999     0.00261
#> 
#>  measure finest coarsest fold log2_fold range_fold       cv  slope_km
#>  breadth 0.0025   0.0046 1.84   0.88000       1.84 0.301000  1.32e-02
#>     env1 0.0454   0.0612 1.35   0.43200       1.35 0.137000  6.31e-03
#>     env2 0.0551   0.0751 1.36   0.44800       1.37 0.158000  6.85e-03
#>    shape 0.9990   0.9990 1.00  -0.00041       1.00 0.000244 -6.82e-06
#>  slope_doubling contribution
#>        2.90e-01           NA
#>        1.47e-01     0.491000
#>        1.43e-01     0.509000
#>       -9.66e-05    -0.000466
#> 
#> breadth = generalized variance det(S) of the variables at the records (Lu
#> et al. 2021); the columns named after the variables are their variances;
#> shape = det(R), the determinant of the correlation matrix (1 - rho^2 for
#> two variables); breadth_all = breadth with the duplicates in a cell kept.
#> fold = coarsest / finest; range_fold = largest / smallest; cv = SD / mean
#> across grains (scale variability) and slope_km = slope of log2(value) on
#> cell size in km (scale slope), both as Lu & Jetz (2026); slope_doubling =
#> change of log2(value) per doubling of the cell; contribution = share of the
#> log2 fold change of the breadth. The twofold limit for a strong change is
#> the difference Lu & Jetz (2026) counted (a quarter of 1810 bird species
#> over a 100-fold change of grain); 1.25 for a moderate change, 20% for the
#> shape (after their figures) and min_records = 20 are preENM defaults, not
#> from the literature.
#> 
#> A preENM sensitivity analysis: how much the result depends on the grain of
#> the rasters. The others are listed in ?sensitivity_analyses.
plot_niche_scaling(ns)

plot_niche_scaling(ns, type = "ellipses")
```
