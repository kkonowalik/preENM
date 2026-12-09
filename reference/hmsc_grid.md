# Prepare a grid for Hmsc predictions, and turn them into maps

**In plain words.** To map an Hmsc model, it predicts at every cell of a
grid. `hmsc_grid()` reads the predictor values of the cells and their
coordinates in the same km units as the model's spatial level, ready for
`Hmsc::prepareGradient(m, XDataNew = g$XDataNew, sDataNew = g$sDataNew)`
and [`predict()`](https://rdrr.io/r/stats/predict.html). `hmsc_maps()`
turns the predictions back into rasters, one layer per species (the mean
over posterior samples, or another summary), so that they can be
evaluated, combined and thresholded in preENM like the predictions of
any model.

## Usage

``` r
hmsc_grid(x, env, mask = NULL)

hmsc_maps(pred, grid, fun = c("mean", "median", "sd"))
```

## Arguments

- x:

  An `hmsc_input` from
  [`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md).

- env:

  Predictor rasters for the predictions, with the layers used in the
  model.

- mask:

  Optional polygon
  ([terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html),
  `sf`, or an `m_area` from
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md))
  to predict within.

- pred:

  Predictions from [`predict()`](https://rdrr.io/r/stats/predict.html)
  of Hmsc: a list of matrices (posterior samples, sites x species) or
  one matrix.

- grid:

  The result of `hmsc_grid()` used for the predictions.

- fun:

  Summary over posterior samples: `"mean"` (default), `"median"` or
  `"sd"` (the posterior uncertainty).

## Value

`hmsc_grid()`: a list with `XDataNew` (predictor values of the cells),
`sDataNew` (a list with the km coordinates of the cells, for the level
`site`), `cells` and `template`. `hmsc_maps()`: a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
with one layer per species.

## Details

For a projection to another time or place, give the predictor rasters of
that time or place as `env` (same layer names as for the model). Read
the note on projections with a spatial random level in
[`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md).

**Memory.** Every cell with values in all layers is a new site for Hmsc,
and Hmsc predicts site by site: for a fine grid over a large area this
is slow and large. Use `mask` (e.g. the accessible area) or an
aggregated grid
([`terra::aggregate()`](https://rspatial.github.io/terra/reference/aggregate.html)).

**Status and limits.** Utilities; they read and arrange values and
predict nothing.

## References

Tikhonov, G., Opedal, O.H., Abrego, N., Lehikoinen, A., de Jonge,
M.M.J., Oksanen, J., Ovaskainen, O. (2020) Joint species distribution
modelling with the R-package Hmsc. *Methods in Ecology and Evolution*
11, 442-447.
[doi:10.1111/2041-210X.13345](https://doi.org/10.1111/2041-210X.13345)

## See also

[`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md)

## Examples

``` r
# see ?to_hmsc
```
