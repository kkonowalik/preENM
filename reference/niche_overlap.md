# Niche overlap between groups of records

Compares the environmental niches of two or more groups of records:
species, lineages, cytotypes, or native and introduced ranges (a
grouping column handles within-species comparisons, e.g. Zhang and
Kubota 2021). Follows the framework of Broennimann et al. (2012), as in
ecospat and ENMTools (Warren et al. 2021):

## Usage

``` r
niche_overlap(
  records,
  env,
  group = "group",
  background = NULL,
  space = c("pca", "raw"),
  vars = NULL,
  log_vars = NULL,
  grid = 100,
  correct = TRUE,
  marginal_records = 0.05,
  truncate = FALSE,
  marginal_env = 0,
  n_rep = 100,
  tests = c("equivalency", "similarity"),
  n_background = 10000,
  predictions = NULL,
  seed = NULL,
  coords = NULL,
  points_crs = "EPSG:4326",
  crs = NULL,
  bandwidth = "group",
  n_stability = 50
)
```

## Arguments

- records:

  Records: a data.frame (or CSV path, `sf`, SpatVector) with coordinates
  and a `group` column, or a named list of record tables, one per group.
  Results of a filter or thinning are taken as they are (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- env:

  Predictor rasters shared by all groups.

- group:

  Column with the group of each record.

- background:

  Available environment of each group: `NULL` (the whole raster, the
  same for all groups), one area for all groups, a named list of areas
  per group (polygons, `sf`, SpatVector, an `m_area` from
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
  or a raster whose non-`NA`, non-0 cells are the area), or a data.frame
  of background points with coordinates and the `group` column.
  Comparisons of groups with different histories (e.g. native and
  invaded ranges) should give each group its own accessible area; the
  choice of M changes overlap and similarity tests markedly (Qiao et al.
  2017).

- space:

  `"pca"` or `"raw"`.

- vars:

  Predictors to use, by name, or the result of
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  (its best set). With `space = "pca"` the components are computed from
  them (default: all layers); with `space = "raw"` they are the two axes
  (default: the first two layers).

- log_vars:

  Predictors to log-transform before the PCA (default: Bioclim
  precipitation amounts, as in
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)).

- grid:

  Number of grid cells per axis of the density estimate.

- correct:

  Divide the density of records by the density of the environment
  (Broennimann et al. 2012).

- marginal_records:

  Share of records at the lowest densities left out of the occupied
  envelope used for expansion, stability, unfilling and the plot: cells
  below the density at that quantile of the records are not occupied.
  Default 0.05: the niche holds 95% of the records (Lo Parrino et al.
  2023); with 0 the kernel tails make nearly the whole space "occupied".
  D, I and breadth use the full densities, as ecospat does by default.

- truncate:

  Also compute D, I and breadth from densities set to 0 outside the
  occupied envelope (`marginal_records`), as ecospat does with
  `th.sp > 0`. Default `FALSE`: in simulations with known overlap
  (uniform niches in a uniform environment; 100 replicates of 20, 50 and
  200 records per group), truncation lowered D in every case, e.g. for a
  true D of 0.5 a mean of 0.40 instead of 0.48 with 200 records and 0.32
  instead of 0.46 with 20, and raised its error; it only brought D of
  fully separate niches from 0.007 to exactly 0. The equivalency and
  similarity tests use the same choice.

- marginal_env:

  Share of the rarest available environments ignored in the niche
  dynamics (0 = none; 0.25 = above the 25th percentile).

- n_rep:

  Number of replicates of each test (0 = no tests).

- tests:

  `"equivalency"` and/or `"similarity"`.

- n_background:

  Number of background points sampled per group.

- predictions:

  Optional suitability rasters, one layer per group (named as the
  groups), for overlap in geographic space.

- seed:

  Optional random seed.

- coords:

  Optional names of the x/longitude and y/latitude columns when points
  are tabular. Detected automatically if `NULL`.

- points_crs:

  CRS of tabular coordinates (default WGS84, `"EPSG:4326"`).

- crs:

  Deprecated: the former name of `points_crs`, still accepted with a
  warning.

- bandwidth:

  Smoothing of the records: `"group"` (the reference bandwidth of each
  group, as in ecospat), `"common"` (one for all groups) or a number
  (the standard deviation of the kernel as a share of the length of the
  axes, e.g. 0.05). The tests use the same choice.

- n_stability:

  Bootstrap samples for the stability of each niche, and random subsets
  for `breadth_ratio` and `breadth_equal` (0 = none of them).

## Value

A list of class `niche_overlap`: `pairs` (one row per pair of groups:
`D`, `I`, `expansion`, `stability`, `unfilling`, `breadth_ratio`,
`breadth_low`, `breadth_high` and, with tests, `p`, `ses` and verdicts,
and with `predictions`, `geo_D`, `geo_I`, `geo_rho`), `groups` (per
group: records, background points, `breadth_B2`, `breadth_adjusted`,
`breadth_equal`, `bandwidth`, `cells`, `tier`, `stability`,
`stability_low` and `kernel_ratio`), `null` (the null distributions),
`densities` (the grids), `space` (axes, variance explained, loadings)
and `settings`.

## Details

1.  **Environmental space.** The predictor values of the backgrounds of
    all groups are pooled and summarised by a principal component
    analysis (the PCA of
    [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md),
    precipitation amounts log-transformed); the first two axes form the
    space (`space = "pca"`). With `space = "raw"`, two standardised
    predictors are used instead (`vars`).

2.  **Densities.** The space is cut into a `grid` x `grid` lattice; the
    densities of records and of available environments (the background)
    of each group are estimated with a Gaussian kernel (reference
    bandwidth, as in ecospat; see `bandwidth`). The occupancy is the
    density of records divided by the density of the environment
    (`correct = TRUE`, Broennimann et al. 2012), so that common
    environments do not look preferred.

3.  **Overlap.** Schoener's `D = 1 - 0.5 * sum(|p1 - p2|)` and Warren's
    `I = 1 - 0.5 * sum((sqrt(p1) - sqrt(p2))^2)`, from the two
    occupancies scaled to sum to 1: 0 = no overlap, 1 = identical. This
    is the corrected Hellinger index `I_cor` of Rodder and Engler
    (2011), used by ecospat and ENMTools; the original form `1 - H / 2`
    (Warren et al. 2008) cannot fall below 0.29.

4.  **Breadth.** Levins' B2 (standardised inverse Simpson index of the
    occupancy over the cells with available environment): 0 = one cell,
    1 = all cells equally.

5.  **Niche dynamics** of the second group relative to the first (Guisan
    et al. 2014): `expansion` (share of the second group's occupancy in
    environments the first does not occupy), `stability` (the rest) and
    `unfilling` (share of the first group's occupancy in environments
    the second does not occupy), within the environments available to
    both. `marginal_env` removes rare environments (e.g. 0.25 for the
    75th percentile used by Lo Parrino et al. 2023), `marginal_records`
    the most marginal records (e.g. 0.05 for 95% of the records).

**Tests** (`n_rep` replicates each), reported with a null distribution,
p-values and a standardised effect size
(`(observed - null mean) / null SD`), as in
[`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md)
and
[`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md):

- **Equivalency** (identity) test: the records of both groups are pooled
  and randomly re-split into groups of the same sizes (Warren et al.
  2008). `p_lower` small = the niches are less alike than random splits:
  not equivalent.

- **Similarity** (background) test, in both directions: the occupancy of
  one group is compared with that of random points from the background
  of the other (Warren et al. 2008, ENMTools). `p_higher` small = more
  similar than expected from the environments available (niche
  conservatism); `p_lower` small = less similar (divergence).

**Comparing breadths.** The groups may have any numbers of records, but
the breadth of a niche depends on that number: few records are smoothed
with a wide kernel, which makes their niche look broader. Two results
allow for it (both preENM additions):

- `breadth_ratio` in `pairs`: the breadth of `group1` over that of
  `group2`, both at the number of records of the smaller of the two (the
  larger group is represented by the mean of `n_stability` random
  subsets, so all its records count), with an approximate 95% interval
  (`breadth_low`, `breadth_high`; from 10 records in the smaller group).
  Every pair is compared at its own number, so a third group with few
  records does not weaken the comparison of two large ones. An interval
  that excludes 1 means that one niche is broader. With many pairs some
  intervals exclude 1 by chance.

- `breadth_adjusted` in `groups`: the breadth from all records of a
  group, without the widening by the kernel: the records are moved
  towards their mean until the smoothed niche has the variance of the
  records (Jones 1991). Use it to rank several groups or to set breadth
  against something else.

`breadth_B2` is the uncorrected breadth, and `breadth_equal` the median
`breadth_B2` of random subsets as large as the smallest of all groups.

In 1440 simulated pairs of known breadth, one group with 500 records and
one with 10 to 200 (`dev/breadth_ratio_simulation.R`), the uncorrected
breadth of the small group was 2 to 23% too large on average,
`breadth_adjusted` between 1% too small and 12% too large and
`breadth_ratio` between 4% too small and 11% too large. The interval
held the true ratio in 92% of the pairs (88 to 99% by case, 73% in one).
With 10 records a single comparison is still off by about 30%: the
interval shows this.

`bandwidth = "common"` smooths every group alike, with the geometric
mean of their reference bandwidths (a preENM default, not from the
literature). It does not make breadths comparable: few records then
cover less of the niche, and in simulations
(`dev/overlap_breadth_simulation.R`) groups of 10 to 50 records looked 9
to 35% too narrow. The error in D was about the same with both. It is
the principle of Rahimi & Jung (2026), who smooth the niches of 45,547
species with one bandwidth chosen by spatially blocked cross-validation,
so that a species' kernel does not depend on its number of records.

**Is the niche itself known well enough?** For each group the result
gives:

- `cells`: the number of different raster cells with records, and a
  `tier` after Rahimi & Jung (2026): A (100 or more), B (20-99), C
  (5-19) and D (1-4). They recommend tier A for shape and breadth, B for
  position and breadth, C for position and approximate breadth, and D
  for position only. Their cells were 20 km wide: with smaller cells,
  neighbouring records repeat the same conditions and the tier is too
  optimistic.

- `stability`: the median D between the niche and those of `n_stability`
  bootstrap samples of its own records, and `stability_low`, the 5th
  percentile. A D between two groups that is close to these values is no
  more than resampling noise. Lower values can be noise too: in
  simulations, two samples of the same niche had a D of only about 0.65
  with 10 records in the smaller one, 0.73 with 20 and 0.8 with 50. The
  equivalency test allows for this.

- `kernel_ratio`: the area holding 95% of the density of records over
  that of a single kernel. Near 1 the niche is only the kernel around
  one point: its breadth and shape say nothing. A high stability is then
  no comfort.

**Area.** On longitude/latitude rasters cells become smaller towards the
poles; the available environment is weighted by the area of the cells,
so that high latitudes do not count too much. Projected rasters are
taken as equal-area.

**Geographic overlap.** ENMTools first measured overlap between model
predictions in geographic space. With `predictions` (one suitability
raster per group, layer names = groups), D, I and the Spearman
correlation of the suitabilities are added
([`prediction_overlap()`](https://kkonowalik.github.io/preENM/reference/prediction_overlap.md)).
They describe where the groups could co-occur in the area mapped, not
their niches: they depend on the extent and on which environments it
contains, so niche comparisons are better made in environmental space
(Broennimann et al. 2012).

**Sensitivity.** Whether a niche shift is detected can depend on the
background, the variables, the space and the thinning more than on the
species (Lo Parrino et al. 2023);
[`overlap_scenarios()`](https://kkonowalik.github.io/preENM/reference/overlap_scenarios.md)
repeats the analysis across such choices.

## References

Broennimann, O., Fitzpatrick, M.C., Pearman, P.B., Petitpierre, B.,
Pellissier, L., Yoccoz, N.G., Thuiller, W., Fortin, M.-J., Randin, C.,
Zimmermann, N.E., Graham, C.H., Guisan, A. (2012) Measuring ecological
niche overlap from occurrence and spatial environmental data. *Global
Ecology and Biogeography* 21, 481-497.
[doi:10.1111/j.1466-8238.2011.00698.x](https://doi.org/10.1111/j.1466-8238.2011.00698.x)

Warren, D.L., Glor, R.E., Turelli, M. (2008) Environmental niche
equivalency versus conservatism: quantitative approaches to niche
evolution. *Evolution* 62, 2868-2883.
[doi:10.1111/j.1558-5646.2008.00482.x](https://doi.org/10.1111/j.1558-5646.2008.00482.x)

Qiao, H., Escobar, L.E., Peterson, A.T. (2017) Accessible areas in
ecological niche comparisons of invasive species: recognized but still
overlooked. *Scientific Reports* 7, 1213.
[doi:10.1038/s41598-017-01313-2](https://doi.org/10.1038/s41598-017-01313-2)

Warren, D.L. et al. (2021) ENMTools 1.0: an R package for comparative
ecological biogeography. *Ecography* 44, 504-511.
[doi:10.1111/ecog.05485](https://doi.org/10.1111/ecog.05485)

Guisan, A., Petitpierre, B., Broennimann, O., Daehler, C., Kueffer, C.
(2014) Unifying niche shift studies: insights from biological invasions.
*Trends in Ecology & Evolution* 29, 260-269.
[doi:10.1016/j.tree.2014.02.009](https://doi.org/10.1016/j.tree.2014.02.009)

Lo Parrino, E., Falaschi, M., Manenti, R., Ficetola, G.F. (2023) All
that changes is not shift: methodological choices influence niche shift
detection in freshwater invasive species. *Ecography* 2023, e06432.
[doi:10.1111/ecog.06432](https://doi.org/10.1111/ecog.06432)

Zhang, Z., Kubota, S. (2021) Integrating intraspecific variation in
species distribution models by quantifying niche differentiation.
*Biological Journal of the Linnean Society* 133, 187-201.
[doi:10.1093/biolinnean/blab021](https://doi.org/10.1093/biolinnean/blab021)

Rahimi, E., Jung, C. (2026) A global dataset of climatic niche grid
space for biodiversity. *Scientific Data*, article in press.
[doi:10.1038/s41597-026-08979-2](https://doi.org/10.1038/s41597-026-08979-2)

Jones, M.C. (1991) On correcting for variance inflation in kernel
density estimation. *Computational Statistics & Data Analysis* 11, 3-15.
[doi:10.1016/0167-9473(91)90049-8](https://doi.org/10.1016/0167-9473%2891%2990049-8)

Shao, J., Wu, C.F.J. (1989) A general theory for jackknife variance
estimation. *The Annals of Statistics* 17, 1176-1197 (the interval of
`breadth_ratio`).
[doi:10.1214/aos/1176347263](https://doi.org/10.1214/aos/1176347263)

Rodder, D., Engler, J.O. (2011) Quantitative metrics of overlaps in
Grinnellian niches: advances and possible drawbacks. *Global Ecology and
Biogeography* 20, 915-927.
[doi:10.1111/j.1466-8238.2011.00659.x](https://doi.org/10.1111/j.1466-8238.2011.00659.x)

## See also

[`overlap_scenarios()`](https://kkonowalik.github.io/preENM/reference/overlap_scenarios.md),
[`plot_niche_overlap()`](https://kkonowalik.github.io/preENM/reference/plot_niche_overlap.md),
[`prediction_overlap()`](https://kkonowalik.github.io/preENM/reference/prediction_overlap.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
pres <- sim$presence
# two "lineages": west and east of the area
pres$group <- ifelse(pres$lon < 19, "west", "east")
no <- niche_overlap(pres, sim$env, n_rep = 19, seed = 1)
no
#> Niche overlap: 2 groups in the PCA environmental space (100 x 100 grid; background: whole area)
#> 
#> IN SHORT
#> - east vs west: no or very limited overlap (D = 0.19, I = 0.39). 92% of
#>   west's niche lies in environments that east does not occupy, and 94% of
#>   east's niche in environments that west does not occupy.
#> - Equivalency test: the niches cannot be told apart from random splits of
#>   the pooled records (p = 0.05); with few records the test has little
#>   power.
#> - Similarity test: east is as similar to west as random points of its range
#>   (p = 0.05); west is as similar to east as random points of its range (p =
#>   0.05).
#> - Resampling the records of a group changes its own niche to a D of 0.89
#>   (east), 0.88 (west) in the median. A D between groups close to these
#>   values is no more than noise; with few records lower values can be too,
#>   which the equivalency test allows for.
#> - east and west (ratio 1.21, 0.92 to 1.59) cannot be told apart in breadth
#>   at equal numbers of records.
#> - Only 19 replicates: p-values cannot be smaller than 0.05; use 100 or
#>   more.
#> 
#>  group1 group2     D     I expansion stability unfilling breadth_ratio
#>    east   west 0.187 0.386     0.922     0.078     0.944          1.21
#>  breadth_low breadth_high eq_p_lower  eq_ses sim12_p_higher sim21_p_higher
#>        0.921         1.59       0.05 -17.969              1              1
#> 
#> Groups:
#>  group n_records n_background breadth_B2 breadth_adjusted breadth_equal
#>   east        54         4800      0.480            0.416         0.483
#>   west        46         4800      0.398            0.326         0.398
#>  bandwidth cells tier stability stability_low kernel_ratio
#>      0.101    54    B     0.894         0.831        2.666
#>      0.089    46    B     0.881         0.829        3.072
#> 
#> D = Schoener's overlap, I = Warren's (corrected) overlap of the occupancies
#> (record density / environment density); 0 = none, 1 = identical. Grades
#> (below 0.2 no or very limited, 0.2-0.4 low, 0.4-0.6 moderate, 0.6-0.8 high,
#> above 0.8 very high) are those suggested by Rodder and Engler (2011).
#> breadth_B2 = Levins' standardised breadth (0-1); breadth_adjusted = the same
#> without the widening by the kernel, from all records; breadth_equal =
#> breadth_B2 at the number of records of the smallest group; breadth_ratio =
#> breadth of group1 over group2 at the number of records of the smaller of the
#> two, with an approximate 95% interval. bandwidth = SD of the kernel as a
#> share of the axes; cells = raster cells with records; stability,
#> stability_low = median and 5th percentile of D between the niche and 50
#> bootstrap samples of its records; kernel_ratio = 95% area of the niche over
#> that of one kernel (near 1 = only the kernel). Tests: equivalency p_lower
#> small = not equivalent; similarity p_higher small = more similar than
#> expected (conservatism), p_lower small = less similar. ses = (observed - null
#> mean) / null SD.
plot_niche_overlap(no)

# which niche is broader, and how stable each niche is
no$pairs[c("group1", "group2", "breadth_ratio", "breadth_low",
           "breadth_high")]
#>   group1 group2 breadth_ratio breadth_low breadth_high
#> 1   east   west      1.209996   0.9206851     1.590218
no$groups[c("group", "n_records", "breadth_adjusted", "tier", "stability")]
#>   group n_records breadth_adjusted tier stability
#> 1  east        54        0.4163450    B 0.8937296
#> 2  west        46        0.3259041    B 0.8807717
```
