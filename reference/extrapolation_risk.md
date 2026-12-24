# Where does a projection leave the conditions of the calibration data?

**In plain words.** A model learns how a species responds to the
conditions in its training data. Projected to 2070 or to another
continent, it meets places that are hotter, drier, or combine climates
in ways it never saw, and there its predictions are guesses that follow
the shape of the fitted curves, not data. `extrapolation_risk()` maps
those places: where a single variable is outside the training range,
where the combination is new although each variable is familiar, how far
each place is from the training data, and whether a place lies inside
the area where the model can be applied (the area of applicability).
Mask such places, or read the predictions there with caution. The
measures answer slightly different questions and are compared on the
same projection, so you can see where they agree.

## Usage

``` r
extrapolation_risk(
  reference,
  projection,
  mop_share = 0.1,
  n_ref = 5000,
  seed = 1,
  filename = "",
  overwrite = FALSE,
  training = NULL,
  obs = "obs",
  folds = NULL,
  weights = NULL,
  support = c("presence", "all"),
  shape_threshold = 50,
  n_summary = 1e+05,
  detail = FALSE,
  survey = NULL,
  coords = NULL,
  points_crs = "EPSG:4326"
)
```

## Arguments

- reference:

  The calibration conditions: the rasters of the calibration area (M),
  from which `n_ref` cells are sampled, or a matrix or data.frame of
  values (e.g. at the records and background points used for fitting).

- projection:

  Rasters to project to, with the same layer names.

- mop_share:

  Share of the reference used as nearest neighbours of `mop` (Owens et
  al. used 0.1).

- n_ref:

  Number of reference cells sampled from a raster.

- seed:

  Seed for the samples.

- filename:

  Optional output file for the layers.

- overwrite:

  Overwrite `filename`.

- training:

  Optional predictor values at the points used to fit the model (a
  data.frame with the layer names of `reference`, and a column `obs`: 1
  presence, 0 background or absence), for `di`, `aoa`, `lpd` and
  `shape`.

- obs:

  Column of `training` with 1 for presences.

- folds:

  Optional cross-validation folds of the training points: a vector with
  one value per row of `training`, or a column name (e.g. from
  [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md)).

- weights:

  Importance of the predictors for the dissimilarity index: an
  [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)
  result (its mean share of importance) or named non-negative numbers.
  Without, all predictors weigh the same (with a message).

- support:

  Training points that count: `"presence"` (default) or `"all"`
  (presences and background or absences); see Details.

- shape_threshold:

  Shape value above which a cell counts as extrapolated.

- n_summary:

  Cells of the projection sampled for the comparison of the methods and
  for `outside`.

- detail:

  Add two layers per variable: 1 where the cell lies below
  (`<variable>_low`) or above (`<variable>_high`) the reference range.

- survey:

  Optional sites surveyed, for `coverage`: records with coordinates
  (e.g. all records of the target group; each cell of `reference` counts
  once), or a table with the predictor values at the sites (one row per
  site). Records need a raster `reference`.

- coords, points_crs:

  Coordinate columns and coordinate system of `survey` given as records.

## Value

An object of class `extrapolation_risk`: `raster` (a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
with the layers above), `summary` (one row per method: what it flags and
the share of cells flagged), `disagreement` (share of cells flagged by
one method but not the other, for ExDet novelty, MOP, AOA and Shape),
`outside` (per variable, the share of cells below and above its
reference range) and `settings` (the AOA threshold, the training
dissimilarity, the support set and weights used). Until version 2.64 the
function returned the raster alone: use `x$raster`. See
[`plot_extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/plot_extrapolation_risk.md).

## Details

Maps how far the conditions of a projection (another period, scenario or
region) are from those the model was calibrated on, with several
measures that answer different questions, and compares them on the same
projection, so that predictions there can be masked or read with
caution.

**From the calibration conditions** (`reference`, always):

|  |  |
|----|----|
| Layer | Meaning |
| `nt1` | ExDet novelty of single variables: 0 inside the reference range of every variable, negative outside (the sum over variables of the distance beyond the range, in units of the range) |
| `nt2` | ExDet novelty of combinations: Mahalanobis distance to the reference centre divided by the largest such distance in the reference; above 1 = a combination of values that the reference lacks, even if each value is within range |
| `mop` | mobility-oriented parity: mean distance, in standardised units, to the nearest `mop_share` of the reference; larger = less similar |
| `n_outside` | number of variables outside the reference range |
| `most_novel` | the variable farthest outside its reference range (its position in `names(reference)`; `NA` where none is outside) |

`nt1` and `n_outside` show strict extrapolation; `nt2` detects new
combinations (e.g. warm and wet where the reference has warm and dry),
which MESS and range checks miss; `mop` grades similarity also inside
the reference range.
[`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
summarises the same question per variable in a table; this function maps
it. As in the detailed results of the extended MOP of Cobos et al.
(2024), `outside` gives, for every variable, the share of cells below
and above its reference range, and `detail = TRUE` adds two maps per
variable, `<variable>_low` and `<variable>_high` (1 where the cell is
beyond that end), so that each cell shows which variables are out of
range and towards which end.

This per-variable, per-end view is what is needed to decide, in your
modelling software, how the model extrapolates at each tail of each
variable: Pinilla-Buitrago et al. (2026) choose clamping or
unconstrained extrapolation separately for each variable and tail, from
the marginal response curves and the density of non-analogue cells, and
in a Last Glacial Maximum hindcast for a Mexican mouse this custom
clamping avoided unrealistically high suitability in non-analogue
environments. Combinations of predictors that are new although each
predictor is within its range (`nt2`) are easily overlooked when model
behaviour is inspected; Zurell et al. (2012) proposed visualisations for
them and suggested they may explain why methods differ in
transferability.

**From the training data** (`training`: the predictor values at the
points used to fit the model, with a presence column `obs`):

|  |  |
|----|----|
| Layer | Meaning |
| `di` | dissimilarity index (Meyer & Pebesma 2021): distance to the nearest training point in the space of the standardised predictors, each multiplied by its importance (`weights`), divided by the mean distance between training points |
| `aoa` | area of applicability: 1 where `di` is at most the threshold, 0 outside |
| `lpd` | local training data point density (Schumacher et al. 2025): the number of training points within the threshold distance; 0 outside the AOA |
| `shape` | Shape (Velazco et al. 2024): Mahalanobis distance to the nearest training point, divided by the mean Mahalanobis distance of the training points to their centroid, x 100 |

The threshold of the AOA is the one published by Meyer & Pebesma (2021):
the outlier-removed maximum of the dissimilarity index of the training
points, each measured against the training points of the other
cross-validation folds (`folds`; without folds, against all other
training points), i.e. the upper whisker of a boxplot,
`min(Q3 + 1.5 x IQR, max)`, as in their CAST package. It is not the 0.95
quantile of the training dissimilarity used in the 2020 preprint. LPD
tells a location supported by one isolated training point from one
supported by many, which a distance alone cannot; under clustered
sampling it tracked areas of high error better than the dissimilarity
index alone (Schumacher et al. 2025). Shape has the largest comparative
evaluation in this family (760 virtual species, judged by whether
truncating projections improved predictions; Velazco et al. 2024);
`shape_threshold` (default 50, as in their flexsdm package) sets which
values count as extrapolation, and the result depended on it.

**Which training points count** (`support`). With `"presence"` (the
default) the dissimilarity index, the AOA, LPD and Shape are computed
from the presences (`obs == 1`): support from recorded occurrences. With
`"all"`, also from the background or absence points: then they partly
measure the design of the background (how many points, where), not the
data on the species. The two are different diagnostics, and no study has
shown which better predicts ecological error. flexsdm computes Shape
from all training rows (`"all"`). The output names the set used.

**From surveys** (`survey`: where anything was recorded, e.g. the
records of the target group, not only of the species):

|  |  |
|----|----|
| Layer | Meaning |
| `coverage` | how well the conditions of the cell were surveyed, 0-1: 0 = no survey site has similar conditions, 0.5 = surveyed in proportion to how common the conditions are in `reference`, towards 1 = surveyed more than their share |

`coverage` is the density of the surveyed sites divided by the sum of
the densities of surveyed sites and available conditions, both from the
nearest neighbours in the space of the standardised predictors. It is
the environmental coverage of Bennion et al. (2027), who estimate it
with a boosted regression tree of sampled against random sites; here no
model is fitted (a preENM adaptation), so the values are comparable but
not identical. It measures recording effort, not the data on one
species, and is the natural classification for
[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md):
does the model still work where little was surveyed? Give the predictors
of the model and no others: every predictor in `reference` weighs the
same. With few sites the neighbourhoods are wide and only broad
differences can be seen. As in
[`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md),
low coverage is ignorance, not an error.

**Different questions, so expect disagreement.** A value outside a range
(strict departure), a new combination within the ranges (ExDet NT2),
similarity to the nearest share of the reference (MOP), an
importance-weighted distance to the nearest training point (AOA), the
number of training points nearby (LPD) and a distance relative to the
spread of the training data (Shape) are different questions. A cell can
be within every range but far from the training points (sparse or
clustered records), or outside the range of a variable that matters
little to the model (outside by ExDet, inside the AOA). Disagreement
between them is informative, not a sign that one is wrong: the printout
and `disagreement` say where it is largest.

**Support, not a validated error domain.** Meyer & Pebesma derived the
AOA threshold from cross-validated distances in predictor space, not
from an error threshold, and neither the AOA nor LPD has been validated
for presence-background models: without true absences, the
cross-validated error that the threshold stands for is not the same
quantity. Failures also occur inside the AOA, when responses differ
although the distributions of the predictors are the same (Chen et al.
2026). Read AOA, LPD and Shape as diagnostics of environmental support
by the training points named in the output, not as the area where the
model is right.

**A clustered reference.** MOP measures the distance to the nearest
tenth of the reference points, so a reference made of clustered records
makes everything far from the clusters look novel: in the validation in
`validation/validate_mop.R` (an area sampled evenly or 20 times more
densely in one corner), MOP distances nearly doubled and the two maps
correlated at 0.79, while ExDet novelty agreed in 98% of cells. Use an
even sample of the calibration area (the raster, or the background
points) as `reference`, not the records alone.

**Novelty is not uncertainty.** These maps show environmental novelty
and support: how far conditions lie outside the reference or training
data. A novel cell can still get similar predictions from all models,
and models can disagree in familiar conditions. Model disagreement is
mapped by
[`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
and its sources by
[`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md);
neither covers ecological uncertainty such as adaptation or new biotic
interactions.

**Status and what to vary.** ExDet, MOP, the AOA, LPD and Shape are
established methods (references below); the comparison of their flags,
and the flag of MOP (above the 95th percentile of the MOP of the
reference itself), are preENM's, as is the estimate of `coverage`
without a model. Vary `weights` (importance from different algorithms),
`folds`, `support` and `shape_threshold`.

## References

Bennion, M., Lundquist, C., Stephenson, F., Kelly, M., Mills, S.,
Brough, T. (2027) Examining the predictive performance of species
distribution models in poorly sampled spaces to support communication of
uncertainty. *Ecological Modelling* 525, 111960.
[doi:10.1016/j.ecolmodel.2026.111960](https://doi.org/10.1016/j.ecolmodel.2026.111960)

Mesgaran, M.B., Cousens, R.D., Webber, B.L. (2014) Here be dragons: a
tool for quantifying novelty due to covariate range and correlation
change when projecting species distribution models. *Diversity and
Distributions* 20, 1147-1159.
[doi:10.1111/ddi.12209](https://doi.org/10.1111/ddi.12209)

Owens, H.L., Campbell, L.P., Dornak, L.L., Saupe, E.E., Barve, N.,
Soberon, J., Ingenloff, K., Lira-Noriega, A., Hensz, C.M., Myers, C.E.,
Peterson, A.T. (2013) Constraints on interpretation of ecological niche
models by limited environmental ranges on calibration areas. *Ecological
Modelling* 263, 10-18.
[doi:10.1016/j.ecolmodel.2013.04.011](https://doi.org/10.1016/j.ecolmodel.2013.04.011)

Cobos, M.E., Owens, H.L., Soberon, J., Peterson, A.T. (2024) Detailed
multivariate comparisons of environments with mobility oriented parity.
*Frontiers of Biogeography* 17, e132916.
[doi:10.21425/fob.17.132916](https://doi.org/10.21425/fob.17.132916)

Meyer, H., Pebesma, E. (2021) Predicting into unknown space? Estimating
the area of applicability of spatial prediction models. *Methods in
Ecology and Evolution* 12, 1620-1633.
[doi:10.1111/2041-210X.13650](https://doi.org/10.1111/2041-210X.13650)

Schumacher, F.L., Knoth, C., Ludwig, M., Meyer, H. (2025) Estimation of
local training data point densities to support the assessment of spatial
prediction uncertainty. *Geoscientific Model Development* 18,
10185-10202.
[doi:10.5194/gmd-18-10185-2025](https://doi.org/10.5194/gmd-18-10185-2025)

Velazco, S.J.E., Rose, M.B., De Marco, P., Regan, H.M., Franklin, J.
(2024) How far can I extrapolate my species distribution model?
Exploring Shape, a novel method. *Ecography* 2024, e06992.
[doi:10.1111/ecog.06992](https://doi.org/10.1111/ecog.06992)

Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X., Wang, Q.
(2026) Inside the area of applicability: feature-space reliability
diagnostics can miss failures in a grassland biomass map. *IEEE
Transactions on Geoscience and Remote Sensing* 64, 4418217.
[doi:10.1109/TGRS.2026.3738126](https://doi.org/10.1109/TGRS.2026.3738126)

Pinilla-Buitrago, G., Kass, J.M., Anderson, R.P. (2026) Extrapolation
strategy matters when transferring ecological niche models: new
visualization tools for informed decisions. *Ecography* 2026, e08590.
[doi:10.1002/ecog.08590](https://doi.org/10.1002/ecog.08590)

Zurell, D., Elith, J., Schroeder, B. (2012) Predicting to new
environments: tools for visualizing model behaviour and impacts on
mapped distributions. *Diversity and Distributions* 18, 628-634.
[doi:10.1111/j.1472-4642.2012.00887.x](https://doi.org/10.1111/j.1472-4642.2012.00887.x)

## See also

[`plot_extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/plot_extrapolation_risk.md),
[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md),
[`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md),
[`environment_shift()`](https://kkonowalik.github.io/preENM/reference/environment_shift.md),
[`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
m <- terra::crop(sim$env, terra::ext(14, 20, 49, 55))    # calibration area
ex <- extrapolation_risk(m, sim$env)
ex
#> Extrapolation risk: 2 predictors; 2880 reference rows
#> 
#> IN SHORT
#> - 40% of the projected cells have a value outside the range of the
#>   reference and 0% a new combination of values within the ranges (ExDet);
#>   43% are far from the nearest reference conditions (MOP).
#> - Out of range most often: env1 (above in 40%) of the cells (x$outside;
#>   detail = TRUE maps each variable and end).
#> - Where they disagree most (share of cells flagged by one but not the
#>   other): exdet vs mop 3%. Disagreement is expected: they answer different
#>   questions (below), and none is the right one.
#> 
#> Cells flagged by each method, and what it asks:
#>   range (40%): a value outside the range of the reference (ExDet NT1)
#>   combination (0%): a new combination of values within the ranges (ExDet
#>     NT2 > 1)
#>   mop (43%): far from the nearest reference conditions (MOP above the 95th
#>     percentile of the reference itself)
#> 
#> Disagreement (share of cells flagged by one method but not the other):
#>       exdet  mop
#> exdet  0.00 0.03
#> mop    0.03 0.00
#> 
#> Shares over 4800 sampled cells of the projection; exdet = range or
#> combination. range: outside the range of a variable in the reference;
#> combination: within all ranges but NT2 > 1; mop: MOP above the 95th
#> percentile of the reference's own MOP (a preENM default, not from the
#> literature). Layers in x$raster; disagreement between flags in
#> x$disagreement.
terra::plot(ex$raster[[c("nt1", "nt2", "mop")]])


# with the training points: AOA, LPD and Shape
pres <- terra::extract(m, sim$presence[sim$presence$lon < 20, 1:2],
                       ID = FALSE)
bg <- terra::spatSample(m, 300, na.rm = TRUE)
tr <- rbind(cbind(pres, obs = 1), cbind(bg, obs = 0))
tr <- tr[stats::complete.cases(tr), ]
ex2 <- extrapolation_risk(m, sim$env, training = tr,
                          weights = c(env1 = 2, env2 = 1))
ex2
#> Extrapolation risk: 2 predictors; 2880 reference rows; 62 support points (presences only)
#> 
#> IN SHORT
#> - 40% of the projected cells have a value outside the range of the
#>   reference and 0% a new combination of values within the ranges (ExDet);
#>   43% are far from the nearest reference conditions (MOP).
#> - Out of range most often: env1 (above in 40%) of the cells (x$outside;
#>   detail = TRUE maps each variable and end).
#> - 48% lie outside the area of applicability (dissimilarity above 0.298, the
#>   outlier-removed maximum of the training dissimilarity), and 10% lie
#>   inside it on a single training point (LPD = 1); Shape flags 46% (above
#>   50).
#> - Where they disagree most (share of cells flagged by one but not the
#>   other): exdet vs shape 18%; mop vs shape 17%; exdet vs aoa 16%.
#>   Disagreement is expected: they answer different questions (below), and
#>   none is the right one.
#> - AOA, LPD and Shape describe environmental support by the presences only:
#>   they are not a validated error domain, least of all for
#>   presence-background models.
#> 
#> Cells flagged by each method, and what it asks:
#>   range (40%): a value outside the range of the reference (ExDet NT1)
#>   combination (0%): a new combination of values within the ranges (ExDet
#>     NT2 > 1)
#>   mop (43%): far from the nearest reference conditions (MOP above the 95th
#>     percentile of the reference itself)
#>   aoa (48%): far from every training point, weighted by importance (outside
#>     the AOA)
#>   single_point (10%): inside the AOA but supported by one training point
#>     only (LPD = 1)
#>   shape (46%): far from the nearest training point relative to the spread
#>     of the training data (Shape > 50)
#> 
#> Disagreement (share of cells flagged by one method but not the other):
#>       exdet  mop  aoa shape
#> exdet  0.00 0.03 0.16  0.18
#> mop    0.03 0.00 0.16  0.17
#> aoa    0.16 0.16 0.00  0.06
#> shape  0.18 0.17 0.06  0.00
#> 
#> Shares over 4800 sampled cells of the projection; exdet = range or
#> combination. range: outside the range of a variable in the reference;
#> combination: within all ranges but NT2 > 1; mop: MOP above the 95th
#> percentile of the reference's own MOP (a preENM default, not from the
#> literature); aoa: dissimilarity index above the AOA threshold (Meyer &
#> Pebesma 2021); single_point: local training data point density 1 (Schumacher
#> et al. 2025); shape: Shape extrapolation above 50 (Velazco et al. 2024).
#> Layers in x$raster; disagreement between flags in x$disagreement.
plot_extrapolation_risk(ex2)


# which conditions were surveyed? (records of the target group)
set.seed(1)
sites <- terra::spatSample(m, 400, na.rm = TRUE, xy = TRUE)
sites <- sites[sites$x < 17, c("x", "y")]          # only the west surveyed
ex3 <- extrapolation_risk(m, sim$env, survey = sites)
terra::plot(ex3$raster$coverage)
```
