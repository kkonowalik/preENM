# Arguments for biomod2 from a preENM data design

biomod2 (Thuiller et al. 2009) fits and projects the models; preENM
prepares the data and judges the results. `to_biomod2()` turns the
outputs of preENM into the arguments of
[`biomod2::BIOMOD_FormatingData()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_FormatingData.html)
and
[`biomod2::BIOMOD_Modeling()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_Modeling.html),
so that the records, background points and folds chosen with preENM are
the ones biomod2 uses:

## Usage

``` r
to_biomod2(
  presence,
  env,
  background = NULL,
  absence = NULL,
  folds = NULL,
  resp_name = "species",
  dir_name = ".",
  coords = NULL,
  points_crs = "EPSG:4326",
  full_models = FALSE
)
```

## Arguments

- presence:

  Presence records: a data.frame with coordinates, an `sf` object or a
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html).
  Results of a filter or thinning are taken as they are (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- env:

  Predictor rasters
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or file paths).

- background:

  Optional background points, e.g. from
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md);
  with a `set` column, each set becomes one pseudo-absence set.

- absence:

  Optional true absences (0 in `resp.var`), instead of `background`:
  biomod2 refuses data with both. With a background, true absences can
  still serve to evaluate the predictions
  ([`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)).

- folds:

  Optional cross-validation folds: an integer vector with one fold per
  point in the order of `points` in the result (presences, absences,
  background), or a function that takes that table (columns `x`, `y`,
  `resp`, `set`) and returns the folds, e.g.
  `function(p) spatial_folds(p, k = 4, block_size = 100, coords = c("x", "y"), points_crs = terra::crs(env))`.

- resp_name:

  Name of the species for biomod2.

- dir_name:

  Folder where biomod2 writes its files. To project the models with
  biomod2 4.3-4-8, keep `"."` and set the working directory instead:
  that version makes the folder of a projection in the working
  directory, so `BIOMOD_Projection()` stops with "path does not exist"
  elsewhere.

- coords, points_crs:

  Coordinate columns and their CRS when the points are tables.

- full_models:

  Also fit one model per pseudo-absence set on all its points
  (`allRun`), beside those of the folds. biomod2 ignores its own
  `CV.do.full.models = TRUE` when the folds are given as a table without
  columns for these models; `full_models = TRUE` adds them.

## Value

An object of class `biomod2_input`: `formating` (a list of arguments for
[`biomod2::BIOMOD_FormatingData()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_FormatingData.html)),
`modeling` (a list of the cross-validation arguments for
[`biomod2::BIOMOD_Modeling()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_Modeling.html),
empty without `folds`), `points` (the points in the order of `resp.var`,
with `x`, `y`, `resp`, `set` and `fold`) and `summary`.

## Details

- the presences (e.g. after
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md),
  [`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md)
  or
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md))
  and true absences, if any, as `resp.var` (1 and 0) with their
  coordinates in `resp.xy`;

- the background points of
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
  as pseudo-absences (`NA` in `resp.var`), one biomod2 pseudo-absence
  set per background set (`set` column), given as
  `PA.strategy = "user.defined"` and `PA.user.table`;

- the predictors (e.g. cropped to M with
  [`crop_to_m()`](https://kkonowalik.github.io/preENM/reference/crop_to_m.md)
  and selected with
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md))
  as `expl.var`;

- the folds of
  [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md),
  [`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md),
  [`group_folds()`](https://kkonowalik.github.io/preENM/reference/group_folds.md)
  or
  [`temporal_folds()`](https://kkonowalik.github.io/preENM/reference/temporal_folds.md)
  as `CV.strategy = "user.defined"` and `CV.user.table`, one
  cross-validation run per fold, repeated for every pseudo-absence set.

preENM fits nothing: the result is a list of arguments, passed to
biomod2 with [`do.call()`](https://rdrr.io/r/base/do.call.html) (see
Examples; `BIOMOD_Modeling()` needs biomod2 attached with
[`library(biomod2)`](https://biomodhub.github.io/biomod2/)). The
predictions of biomod2
([`biomod2::get_predictions()`](https://biomodhub.github.io/biomod2/reference/getters.out.html),
on a 0-1000 scale) go back into
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md),
[`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md),
[`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
and
[`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md),
which rescale them.

**Status and limits.** A preENM utility; the formats follow biomod2 4.x
(`PA.user.table` with columns `PA1`, `PA2`, ...; `CV.user.table` with
columns `_PA1_RUN1`, ... or `_allData_RUN1`, ..., `TRUE` for the
calibration rows). Coordinates are given in the CRS of `env`. Points
without values in all layers of `env` are dropped, as biomod2 would.

## References

Thuiller, W., Lafourcade, B., Engler, R., Araujo, M.B. (2009) BIOMOD - a
platform for ensemble forecasting of species distributions. *Ecography*
32, 369-373.
[doi:10.1111/j.1600-0587.2008.05742.x](https://doi.org/10.1111/j.1600-0587.2008.05742.x)

## See also

[`biomod2_cv()`](https://kkonowalik.github.io/preENM/reference/biomod2_cv.md)
for the held-out predictions of the fitted models,
[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md),
[`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md),
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1, n_presence = 100)
bg <- sample_background(sim$env, n = 500, n_sets = 2, seed = 1)
#> Cells available for background: 4800
b2 <- to_biomod2(sim$presence, sim$env, background = bg,
                 folds = function(p) spatial_folds(p, k = 3,
                   block_size = 150, coords = c("x", "y"), seed = 1))
b2
#> Input for biomod2 (species)
#> 
#> IN SHORT
#> - 100 presences, 1000 background points in 2 pseudo-absence set(s)
#>   (PA.strategy = "user.defined"); 2 predictors.
#> - 3 cross-validation folds from preENM, for each of the 2 pseudo-absence
#>   sets (CV.strategy = "user.defined").
#> 
#> Use:
#>   library(biomod2)
#>   dat <- do.call(BIOMOD_FormatingData, x$formating)
#>   mod <- do.call(BIOMOD_Modeling, c(list(bm.format = dat,
#>                  modeling.id = "preENM", models = c("GLM", "RF")), x$modeling))
names(b2$formating)
#> [1] "resp.name"     "resp.var"      "resp.xy"       "expl.var"     
#> [5] "dir.name"      "PA.strategy"   "PA.user.table"
head(b2$modeling$CV.user.table)
#>   _PA1_RUN1 _PA1_RUN2 _PA1_RUN3 _PA2_RUN1 _PA2_RUN2 _PA2_RUN3
#> 1     FALSE      TRUE      TRUE     FALSE      TRUE      TRUE
#> 2     FALSE      TRUE      TRUE     FALSE      TRUE      TRUE
#> 3      TRUE      TRUE     FALSE      TRUE      TRUE     FALSE
#> 4      TRUE      TRUE     FALSE      TRUE      TRUE     FALSE
#> 5      TRUE      TRUE     FALSE      TRUE      TRUE     FALSE
#> 6      TRUE      TRUE     FALSE      TRUE      TRUE     FALSE
# \donttest{
# biomod2 also needs R.utils to format the data
if (requireNamespace("biomod2", quietly = TRUE) &&
    requireNamespace("R.utils", quietly = TRUE)) {
  b2$formating$dir.name <- tempdir()
  dat <- do.call(biomod2::BIOMOD_FormatingData, b2$formating)
  # library(biomod2)
  # mod <- do.call(BIOMOD_Modeling,
  #                c(list(bm.format = dat, modeling.id = "preENM",
  #                       models = c("GLM", "RF"),
  #                       metric.eval = c("TSS", "AUCroc")), b2$modeling))
}
#> 
#> -=-=-=-=-=-=-=-=-=-=-=-=-= [BIOMOD] Do Data Formating -=-=-=-=-=-=-=-=-=-=-=-=-=
#> 
#> Checking arguments...
#> 
#>   + BIOMOD.formated.data.PA object
#> 
#> Some data is located in the same raster cell. Please set 'filter.raster = TRUE' for automatic filtering.
#> 
#> 
#> -=-=-=--=-=-=- [bm] Pseudo-absences 
#> 
#> Checking arguments...
#> 
#>   + User-defined pseudo-absence selection
#> 
#> 
#>  > Checking duplicated cells (calibration/validation)...
#> 
#> Some data is located in the same raster cell. Please set 'filter.raster = TRUE' for automatic filtering.
#> 
#>  > Formating data (no evaluation)...
#> 
#> -=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-= Done -=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
# }
```
