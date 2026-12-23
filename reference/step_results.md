# The result of one step as the input of the next

The functions of preENM take each other's results as they are, so
nothing has to be unpacked, converted or typed again between two steps.
This page lists what each kind of argument accepts.

## Details

|  |  |
|----|----|
| Argument | Accepts |
| records (`points`, `records`, `presence`, `presences`, `target`, `focal`, `occurrences`, ...) | a data.frame or tibble with coordinates, a CSV path, `sf`, [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html); or the result of [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md), [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md) or [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md), of which the kept records are used, as by [`kept()`](https://kkonowalik.github.io/preENM/reference/kept.md) |
| an area (`m`, `region`, `add`, `exclude`, `barrier`, ...) | polygons (`sf`, [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html), a path), a [`terra::ext()`](https://rspatial.github.io/terra/reference/ext.html) in longitude and latitude; or the result of [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md), [`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md) or [`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md). Of [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md), choose one: `x$areas[["name"]]` |
| a region of longitude and latitude (`extent`) | `c(xmin, xmax, ymin, ymax)` or anything with an extent: a raster, polygons, an `m_area` |
| a linking distance (`link_km`) | a number of km, or the result of [`linking_distance()`](https://kkonowalik.github.io/preENM/reference/linking_distance.md) or [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md) |
| a block size (`block_size`) | a number of km, or the result of [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md) |
| predictors (`vars`, `variables`, `n_predictors`) | names, or the result of [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md) or [`best_sets()`](https://kkonowalik.github.io/preENM/reference/best_sets.md), of which the best set is taken. For a raster: `env[[kept(vs)]]` |
| a threshold (`threshold`, `thresholds`, `suitability_threshold`) | a number, or the result of [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md); where one number is needed and the table has several rules, `maxSSS` is taken, with a message. On 0-1 or on the scale of the model (see the section "Prediction scales" of [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)) |

**Coordinates.** Columns are recognised by their names or named in
`coords`; tables are read in `points_crs` (longitude and latitude by
default), as are `sf` and `SpatVector` points without a CRS. Results
remember the columns and the CRS they were made with. When a function
returns the records it was given as `sf` or `SpatVector`, they come back
as a table with `lon` and `lat` in degrees.

**What is not taken.**
[`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md)
and
[`null_occurrences()`](https://kkonowalik.github.io/preENM/reference/null_occurrences.md)
give several data sets, not one: run the next step for each, e.g.
`lapply(j$replicates, thin_by_cell, raster = env)`.
[`m_report()`](https://kkonowalik.github.io/preENM/reference/m_report.md),
[`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md)
and
[`rmm_table()`](https://kkonowalik.github.io/preENM/reference/rmm_table.md)
describe how M was delimited, so their `m` must come from
[`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md).

## See also

[`kept()`](https://kkonowalik.github.io/preENM/reference/kept.md) to
take the records out, e.g. to write or change them.

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
th <- thin_environment(sim$presence, sim$env, seed = 1, verbose = FALSE)
#> radius_km (1 km) is smaller than half a cell (7.19 km): the window is the 3 x 3 cells around each record.
m <- delimit_m(th, link_km = 120)            # the thinned records
env_m <- crop_to_m(sim$env, m)               # M itself
bs <- suggest_block_size(env_m, points = th, n = 500)
folds <- spatial_folds(th, k = 3, block_size = bs, seed = 1)
table(folds)
#> folds
#>  1  2  3 
#> 45 26 25 
```
