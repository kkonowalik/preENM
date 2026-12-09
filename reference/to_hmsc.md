# Arguments for Hmsc (joint species distribution models) from preENM

**In plain words.** Hmsc (Hierarchical Modelling of Species Communities;
Ovaskainen et al. 2017; Tikhonov et al. 2020) fits one model for many
species at once: each species responds to the predictors, as in an
ordinary distribution model, and what the predictors leave unexplained
is shared between species through a few "latent factors", from which the
model estimates which species occur together more (or less) often than
their environments explain. `to_hmsc()` turns a
[`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md)
and the predictor rasters into the arguments of
[`Hmsc::Hmsc()`](https://rdrr.io/pkg/Hmsc/man/Hmsc.html), with preENM's
folds for
[`Hmsc::computePredictedValues()`](https://rdrr.io/pkg/Hmsc/man/computePredictedValues.html).
preENM fits nothing: you run Hmsc (see Examples and the manual article
"Joint species distribution models with Hmsc"), and
[`hmsc_grid()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md)
and
[`hmsc_maps()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md)
prepare the predictions to rasters, which then go to
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
and the rest of preENM like those of any other model.

## Usage

``` r
to_hmsc(
  x,
  env,
  folds = NULL,
  spatial = c("nngp", "full", "none"),
  n_neighbours = 10,
  formula = NULL,
  distr = "probit"
)
```

## Arguments

- x:

  A `community_matrix` from
  [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md).

- env:

  Predictor rasters
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html));
  their values are read at the sites only.

- folds:

  Optional folds of the sites: an integer vector (one per site of `x`)
  or a function of the sites table (`x$sites`, with `x` and `y` in the
  CRS of the template), e.g.
  `function(s) spatial_folds(s, k = 4, block_size = 100, coords = c("x", "y"))`.

- spatial:

  `"nngp"`, `"full"` or `"none"`.

- n_neighbours:

  Neighbours of the NNGP spatial level.

- formula:

  Optional one-sided formula of the fixed effects.

- distr:

  Distribution of the response: `"probit"` for presence and absence.

## Value

An object of class `hmsc_input` (see *What the result holds*), with
`sites` (the sites used, with their fold) and `settings`.

## Details

**What the result holds.**

- `Y`: the presence-absence matrix (sites x species).

- `XData`: the predictor values at the sites (cell centres), one column
  per layer of `env`; sites without values in every layer are dropped,
  with a message.

- `XFormula`: `~ var1 + var2 + ...` (linear terms), or your `formula`,
  e.g. `~ poly(bio1, 2, raw = TRUE) + bio12` for a unimodal response.

- `studyDesign` and, with `spatial`, `ranLevels`: a spatial random level
  named `site`. It adds to each species a smooth surface over space for
  what the predictors miss (dispersal limitation, history, unmeasured
  conditions, uneven recording), estimated through the shared latent
  factors. `"nngp"` (nearest-neighbour Gaussian process, Tikhonov et al.
  2020b) is fast for hundreds or thousands of sites; `"full"` is exact
  but slow beyond a few hundred; `"none"` fits no spatial level, and the
  latent factors are then shared at the level of sites without spatial
  structure.

- `sData`: the coordinates of the sites for the spatial level, in km.
  Longitude and latitude are projected to a Lambert azimuthal equal-area
  projection centred on the sites, so that distances are in km;
  projected coordinates in metres are divided by 1000.

- `partition`: the fold of every site, from `folds`, for
  `Hmsc::computePredictedValues(m, partition = x$partition)`.

- `args`: the arguments of
  [`Hmsc::Hmsc()`](https://rdrr.io/pkg/Hmsc/man/Hmsc.html), for
  `do.call(Hmsc::Hmsc, x$args)`.

**Projecting a model with a spatial random level.** When an Hmsc model
with a spatial level predicts to new sites, the latent factors there are
interpolated from those of the calibration sites (`prepareGradient()`
with `sDataNew`, `predictEtaMean = TRUE`). The prediction is then the
response to the predictors *plus* the residual spatial pattern of the
present-day data. In a projection to other times this residual pattern
stays as it is today, with the coordinates: where a species is absent
today for reasons the predictors miss (it never arrived, was cleared,
was never recorded), the model carries that absence into the past or
future too. This helps predictions of the present and can mislead
projections to other climates, all the more when the random level
explains much of the variance (see
[`Hmsc::computeVariancePartitioning()`](https://rdrr.io/pkg/Hmsc/man/computeVariancePartitioning.html)).
To see how much of a projection comes from it, fit the same model with
`spatial = "none"` and compare the two projections (e.g. with
[`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md)
or simply their difference).

**Residual associations are not interactions.** The residual
correlations between species
([`Hmsc::computeAssociations()`](https://rdrr.io/pkg/Hmsc/man/computeAssociations.html))
show which species occur together more or less than their environments
explain. They can come from interactions, but also from shared responses
to unmeasured conditions, shared dispersal history, how the sites were
chosen (e.g. sites where all species are assumed absent) and the grain
(Zurell et al. 2018; Blanchet et al. 2020; Poggiato et al. 2021).

**Status and limits.** A utility: the formats follow Hmsc 3.3. preENM
does not choose priors, the number of latent factors or the MCMC
settings; check convergence in Hmsc (effective sample size and the
Gelman diagnostic of
[`Hmsc::convertToCodaObject()`](https://rdrr.io/pkg/Hmsc/man/convertToCodaObject.html))
before using a model.

## References

Ovaskainen, O., Tikhonov, G., Norberg, A., Blanchet, F.G., Duan, L.,
Dunson, D., Roslin, T., Abrego, N. (2017) How to make more out of
community data? A conceptual framework and its implementation as models
and software. *Ecology Letters* 20, 561-576.
[doi:10.1111/ele.12757](https://doi.org/10.1111/ele.12757)

Tikhonov, G., Opedal, O.H., Abrego, N., Lehikoinen, A., de Jonge,
M.M.J., Oksanen, J., Ovaskainen, O. (2020) Joint species distribution
modelling with the R-package Hmsc. *Methods in Ecology and Evolution*
11, 442-447.
[doi:10.1111/2041-210X.13345](https://doi.org/10.1111/2041-210X.13345)

Tikhonov, G., Duan, L., Abrego, N., Newell, G., White, M., Dunson, D.,
Ovaskainen, O. (2020b) Computationally efficient joint species
distribution modeling of big spatial data. *Ecology* 101, e02929.
[doi:10.1002/ecy.2929](https://doi.org/10.1002/ecy.2929)

Warton, D.I., Blanchet, F.G., O'Hara, R.B., Ovaskainen, O., Taskinen,
S., Walker, S.C., Hui, F.K.C. (2015) So many variables: joint modeling
in community ecology. *Trends in Ecology & Evolution* 30, 766-779.
[doi:10.1016/j.tree.2015.09.007](https://doi.org/10.1016/j.tree.2015.09.007)

Zurell, D., Pollock, L.J., Thuiller, W. (2018) Do joint species
distribution models reliably detect interspecific interactions from
co-occurrence data in homogenous environments? *Ecography* 41,
1812-1819. [doi:10.1111/ecog.03315](https://doi.org/10.1111/ecog.03315)

Blanchet, F.G., Cazelles, K., Gravel, D. (2020) Co-occurrence is not
evidence of ecological interactions. *Ecology Letters* 23, 1050-1063.
[doi:10.1111/ele.13525](https://doi.org/10.1111/ele.13525)

Poggiato, G., Munkemuller, T., Bystrova, D., Arbel, J., Clark, J.S.,
Thuiller, W. (2021) On the interpretations of joint modeling in
community ecology. *Trends in Ecology & Evolution* 36, 391-401.
[doi:10.1016/j.tree.2021.01.002](https://doi.org/10.1016/j.tree.2021.01.002)

## See also

[`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md),
[`hmsc_grid()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md),
[`hmsc_maps()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md),
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)

## Examples

``` r
set.seed(1)
r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 40,
                 ymax = 50, crs = "EPSG:4326")
env <- c(terra::init(r, "x"), terra::init(r, "y"))
names(env) <- c("east", "north")
xy <- terra::xyFromCell(r, 1:100)
rec <- do.call(rbind, lapply(1:100, function(k) {
  sp <- c("sp_a", if (xy[k, 1] < 6) "sp_b", if (xy[k, 2] > 45) "sp_c")
  v <- rep(1:6, each = length(sp))
  keep <- runif(length(v)) < 0.6
  data.frame(species = rep(sp, 6)[keep], lon = unname(xy[k, 1]),
             lat = unname(xy[k, 2]),
             eventDate = paste0("2020-01-0", v[keep]))
}))
cm <- community_matrix(rec, r, min_records = 5)
hm <- to_hmsc(cm, env, folds = function(s) spatial_folds(
  s, k = 3, block_size = 300, coords = c("x", "y"), seed = 1))
hm
#> Input for Hmsc
#> 
#> IN SHORT
#> - 85 sites x 3 species, 2 predictor(s): east, north; response probit.
#> - Spatial random level `site`: nearest-neighbour Gaussian process (10
#>   neighbours) on coordinates in km.
#> - 3 folds from preENM for computePredictedValues(partition = x$partition).
#> - In projections to other times the spatial level carries today's residual
#>   pattern along: compare with a model without it (spatial = "none"); see
#>   ?to_hmsc.
#> 
#> Use:
#>   m <- do.call(Hmsc::Hmsc, x$args)
#>   m <- Hmsc::sampleMcmc(m, thin = 10, samples = 250, transient = 2500,
#>                         nChains = 4)
#>   cv <- Hmsc::computePredictedValues(m, partition = x$partition)
#>   Hmsc::evaluateModelFit(m, cv)
# \donttest{
if (requireNamespace("Hmsc", quietly = TRUE)) {
  m <- do.call(Hmsc::Hmsc, hm$args)
  m <- Hmsc::sampleMcmc(m, samples = 50, transient = 50, nChains = 1,
                        verbose = 0)       # far too short for real use
  g <- hmsc_grid(hm, env)
  gr <- Hmsc::prepareGradient(m, XDataNew = g$XDataNew,
                              sDataNew = g$sDataNew)
  pr <- predict(m, Gradient = gr, expected = TRUE, predictEtaMean = TRUE)
  maps <- hmsc_maps(pr, g)     # one layer per species, for preENM
  terra::plot(maps)
}

# }
```
