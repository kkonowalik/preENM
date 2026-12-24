# Extract model predictions at presence and absence/background points

Builds the observation/prediction table that all evaluation metrics are
computed from. Points are re-projected to each raster's CRS when needed,
and presences and absences may be in different CRSs. Coordinates may be
written with a decimal point or a decimal comma.

## Usage

``` r
extract_predictions(
  models,
  presence,
  absence,
  coords = NULL,
  points_crs = "EPSG:4326",
  na_action = c("common", "per_model"),
  rescale = TRUE,
  crs = NULL
)
```

## Arguments

- models:

  Model predictions: a
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  (one layer per model); raster files or folders with GeoTIFFs, in which
  every layer is a model, named by the file when it has one layer; a
  named list of these; or the result of
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md),
  [`recalibrate()`](https://kkonowalik.github.io/preENM/reference/recalibrate.md)
  or
  [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md).
  The rasters may have different grids.

- presence:

  Presence points (data.frame, CSV path, `sf` or `SpatVector`). Results
  of a filter or thinning are taken as they are (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- absence:

  Absence points or, for presence-only data, background / pseudo-absence
  points (same formats as `presence`).

- coords:

  Optional names of the x/longitude and y/latitude columns when points
  are tabular. Detected automatically if `NULL`.

- points_crs:

  CRS of tabular coordinates (default WGS84, `"EPSG:4326"`).

- na_action:

  How to handle points that fall on `NA` cells. `"common"` (default)
  drops a point for *all* models if it is `NA` in any model, so every
  model is evaluated on exactly the same points (a fair comparison).
  `"per_model"` keeps points independently for each model (this
  reproduces the original 2021 script).

- rescale:

  Bring predictions to the 0-1 scale. `TRUE` (default) recognises the
  scale of each model (0-1, 0-100 or 0-1000) from its largest value and
  divides by 100 or 1000, with a message. A number states the scale
  instead: the value that means 1, e.g. `rescale = 1000` for biomod2, or
  one number per model, e.g. `c(GLM = 1, RF = 1000)`. `FALSE` keeps the
  values and warns when they are not on 0-1. See *Prediction scales*.

- crs:

  Deprecated: the former name of `points_crs`, still accepted with a
  warning.

## Value

A data.frame with columns `obs` (1 = presence, 0 = absence) and one
column of predicted values per model. Attribute `"n_dropped"` holds the
number of points removed because of `NA` predictions, `"n_no_coords"`
the number left out because they have no coordinates, and `"scales"` the
recognised scale of each model and what it was divided by.

## Prediction scales

Algorithms write their output on different scales (0-1, 0-100, 0-1000).
Every function of preENM with a `rescale` argument treats them alike:

- **Different models** (the columns of an evaluation table, the members
  of an ensemble) may be on different scales, so each is judged on its
  own.

- **Predictions of one model** (its periods, scenarios, replicates, null
  models and new data) are on one scale, so they are judged together,
  from the largest value of all of them, and divided by one number. A
  poor future whose values stay below 100 on the 0-1000 scale is thus
  not mistaken for one on 0-100.

- The largest value is that of the values used and, for rasters, of the
  range stored with the file, where there is one.

- Up to 1.5 is read as the 0-1 scale, because some models predict
  slightly above 1; above 1.5 up to 100 is read as 0-100, and up to 1000
  as 0-1000. The limit of 1.5 is a preENM default, not from the
  literature. Negative values or values above 1000 (e.g. raw Maxent
  output) cannot be recognised and are left as they are, with a warning.

- **Thresholds** may be given on 0-1, as
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
  writes them, or on the scale of the model: those of one model are
  judged together, and when the largest is above 1.5 they are divided
  like its predictions.

The guess can be wrong: a model on 0-1000 whose values all stay below
100 looks like one on 0-100. Doubtful cases give a warning, the message
says which scale was used, and `rescale = 1000` (or 100, or 1) settles
it.

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
tab <- extract_predictions(sim$models, sim$presence, sim$absence)
head(tab)
#>   obs Maxent_LQ Maxent_H_rm4       GLM RandomForest   BIOCLIM     Random
#> 1   1 0.2979312    0.4337935 0.6526770    0.1466617 0.5514160 0.20221411
#> 2   1 0.9796628    0.8719577 1.0000000    0.4620941 1.0000000 0.08439184
#> 3   1 0.4368495    0.4779061 0.7857962    0.2294358 0.9026098 0.05459043
#> 4   1 0.9883641    0.9499223 1.0000000    0.7200858 0.9610085 0.91074815
#> 5   1 0.8972504    0.5913426 0.9432208    0.5846884 0.9695164 0.67316815
#> 6   1 0.9173116    0.8838167 0.8973709    0.4702934 1.0000000 0.34535315
#>         GBM
#> 1 0.4934240
#> 2 0.8953851
#> 3 0.6478384
#> 4 0.8499142
#> 5 1.0000000
#> 6 0.6642130
```
