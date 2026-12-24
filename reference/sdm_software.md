# Hand a preENM data design to other modelling software

In plain words: preENM prepares the records, background points,
predictors and folds; the models are fitted elsewhere. These functions
turn that data design into exactly what each program expects, so that
the points and folds chosen with preENM are the ones the model uses,
without conversion by hand. Their predictions then come back into
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md),
[`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md),
[`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
and the rest of preENM (see the manual article "preENM with other
modelling software"); biomod2 has its own function,
[`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md).

## Usage

``` r
to_maxent(
  presence,
  env,
  background = NULL,
  folds = NULL,
  dir,
  species = "species",
  layers = TRUE,
  bg_set = 1,
  maxent_jar = "maxent.jar",
  memory = "2g",
  args = character(0),
  coords = NULL,
  points_crs = "EPSG:4326",
  overwrite = FALSE
)

to_enmeval(
  presence,
  env,
  background = NULL,
  folds = NULL,
  bg_set = 1,
  coords = NULL,
  points_crs = "EPSG:4326"
)

to_flexsdm(
  presence,
  env,
  background = NULL,
  absence = NULL,
  folds = NULL,
  bg_set = 1,
  coords = NULL,
  points_crs = "EPSG:4326"
)

to_predicts(
  presence,
  env,
  background = NULL,
  folds = NULL,
  bg_set = 1,
  coords = NULL,
  points_crs = "EPSG:4326"
)

to_sdm(
  presence,
  env,
  background = NULL,
  absence = NULL,
  folds = NULL,
  bg_set = 1,
  species = "species",
  coords = NULL,
  points_crs = "EPSG:4326"
)

to_tidysdm(
  presence,
  env,
  background = NULL,
  absence = NULL,
  folds = NULL,
  bg_set = 1,
  coords = NULL,
  points_crs = "EPSG:4326"
)

to_wallace(
  presence,
  dir,
  species,
  m = NULL,
  env = NULL,
  coords = NULL,
  points_crs = "EPSG:4326",
  overwrite = FALSE
)

to_enmtools(
  presence,
  env,
  species,
  background = NULL,
  m = NULL,
  bg_set = 1,
  coords = NULL,
  points_crs = "EPSG:4326"
)

to_volumodel(
  presence,
  env,
  background,
  folds = NULL,
  depth = "depth",
  coords = NULL,
  points_crs = "EPSG:4326"
)
```

## Arguments

- presence:

  Presence records: a data.frame with coordinates, an `sf` object or a
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html).

- env:

  Predictor rasters
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or file paths).

- background:

  Optional background points, e.g. from
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md).

- folds:

  Optional folds: an integer vector with one fold per point (presences,
  absences, background, in that order), or a function that takes the
  points table and returns them, e.g.
  `function(p) spatial_folds(p, k = 4, block_size = 100, coords = c("x", "y"))`.

- dir:

  Folder for the files (created if needed).

- species:

  Name of the species in the files.

- layers:

  Write the predictors as ESRI ASCII grids (`layers/`), for Maxent to
  project onto. This converts every layer in full, file to file with
  GDAL; set `FALSE` if you project elsewhere.

- bg_set:

  Which background set to use when `background` has several.

- maxent_jar:

  Path of `maxent.jar` for the script.

- memory:

  Java memory for the script, e.g. `"2g"`.

- args:

  Further Maxent options for every run, e.g.
  `c("betamultiplier=2", "outputformat=cloglog")`.

- coords, points_crs:

  Coordinate columns and their CRS when the points are tables.

- overwrite:

  Replace existing files.

- absence:

  Optional true absences.

- m:

  Optional accessible area from
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
  (or an `sf` or
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  polygon), written as the user background extent. Also a result of
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
  [`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md)
  or
  [`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md),
  or an extent (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- depth:

  Name of the depth column of `presence` and `background` (positive, in
  the units of the layer names of `env`).

## Value

An object of class `sdm_input` (`to_wallace()` and `to_maxent()` also
write files): `tool`, the converted data or arguments (see each
function), `points` (the points with `x`, `y`, `resp`, `set` and
`fold`), and `summary`. Printing it says what the program gets and how
to call it.

## Details

- `to_maxent()` writes the files of the Maxent Java program (Phillips et
  al. 2006, 2017): presences and background in SWD format, the
  predictors as ESRI ASCII grids for projection, one pair of training
  and test files per fold, and a script with the command lines.
  [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md)
  reads the results back.

- `to_enmeval()`: the arguments of
  [`ENMeval::ENMevaluate()`](https://jamiemkass.github.io/ENMeval/reference/ENMevaluate.html)
  (Kass et al. 2021) with `partitions = "user"` and the folds as
  `user.grp`.

- `to_flexsdm()`: the tables of flexsdm (Velazco et al. 2022), with
  `pr_ab` and the folds in `.part`, for `fit_*()` and `tune_*()`.

- `to_predicts()`: presences, background and folds for `predicts`
  (Hijmans et al.) and `dismo`, as coordinates with the rasters and as a
  table of values (samples with data).

- `to_sdm()`: the arguments of
  [`sdm::sdmData()`](https://rdrr.io/pkg/sdm/man/sdmData.html) (Naimi &
  Araujo 2016) for the full model and one set per fold with the held-out
  fold as independent test data.

- `to_tidysdm()`: an `sf` table with the factor `class` (`presence`
  first) for tidysdm (Leonardi et al. 2024), with the folds as an
  `rsample` resampling object when rsample is installed.

- `to_enmtools()`: an `enmtools.species` object of ENMTools (Warren et
  al. 2021), with the presences, the background and, from M, the range
  raster, for its models, niche breadth and overlap tests.

- `to_volumodel()`: the presences and background in three dimensions
  (longitude, latitude, depth) with their values in each depth slice and
  preENM's folds, for
  [`voluModel::maxent_3D()`](https://hannahlowens.github.io/voluModel/reference/maxent_3D.html)
  (Owens & Rahbek 2023).

- `to_wallace()` writes what the Wallace application (Kass et al. 2023)
  can upload: the records as a CSV, the accessible area as a polygon,
  the predictors as GeoTIFF files.

The folds of
[`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md),
[`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md),
[`group_folds()`](https://kkonowalik.github.io/preENM/reference/group_folds.md)
or
[`temporal_folds()`](https://kkonowalik.github.io/preENM/reference/temporal_folds.md)
can be given as a vector or as a function of the points table (columns
`x`, `y`, `resp` and `set`), so that they are made for the same points
the program receives. Background points get folds too, as the programs
evaluate held-out presences against held-out background. With several
background sets
([`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
with `n_sets`), the programs here take one set (`bg_set`); call the
function once per set to repeat the models.

**Status and limits.** Utilities; preENM fits nothing and needs none of
these programs to run. The formats follow Maxent 3.4, ENMeval 2.0,
flexsdm 1.4, predicts 0.2 and dismo 1.3, sdm 1.2, tidysdm 1.0, ENMTools
1.1, voluModel 0.2 and Wallace 2.2. Coordinates are given in the CRS of
`env`. Points without values in all layers of `env` are dropped, as the
programs would. ENMTools takes no user folds (it holds out a random
share or spatial blocks of its own), and Wallace neither user folds nor
a user background: it samples its own within the area.

All were run with the programs themselves, `to_maxent()` and
[`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md)
with Maxent 3.4.4; for Wallace only the files were checked. By default
Maxent adds the training presences to the background, so it reports more
background points than the file holds and slightly lower AUCs than
[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
gives for the same points; `args = "addsamplestobackground=false"` keeps
to the file.

flexsdm and tidysdm have a
[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
of their own, tidysdm also
[`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md)
and
[`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md),
and maxnet
[`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md).
When one of them is attached after preENM, write
[`preENM::sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
and so on.

`to_maxent()` writes `samples.csv` (species, x, y and the predictor
values of the presences; Maxent's "samples with data" format) and
`background.csv` (the same for the background, species `background`),
and with `folds` the files `folds/train_<k>.csv`, `folds/test_<k>.csv`
(the presences in and out of fold k) and `folds/background_<k>.csv` (the
background outside fold k). `run_maxent.sh` and `run_maxent.bat` run the
full model and one model per fold (`samplesfile`, `testsamplesfile`,
`environmentallayers`, `projectionlayers`, `outputdirectory`). Maxent
does not make its output folders and stops with "Output directory does
not exist"; `to_maxent()` makes them (`output_full`, `output_fold<k>`),
and so do the scripts if they are missing. The result holds the paths
(`files`) and the command lines (`commands`).

`to_enmeval()` returns `args`: `occs` and `bg` (the coordinates,
longitude or x first), `envs`, and with `folds` `partitions = "user"`
and `user.grp` (`occs.grp`, `bg.grp`). Pass them with
`do.call(ENMeval::ENMevaluate, c(x$args, list(algorithm = ..., tune.args = ...)))`.

`to_flexsdm()` returns `data` (presences, and absences if given, with
`pr_ab` 1/0, `x`, `y`, the predictor values and `.part`) and
`background` (the background with `pr_ab` 0, the same columns),
`pseudo_absences` (presences and background together, for the algorithms
that take pseudo-absences as 0 in `data`), `response` (`"pr_ab"`),
`predictors` and `partition` (`".part"`). For `fit_max()` and
`fit_net()` give `data` and `background`; for the other `fit_*()` give
`pseudo_absences` (or `data` with true absences).

`to_predicts()` returns `x` (the rasters), `p` and `a` (the coordinates
of presences and background) for `predicts::MaxEnt(x, p, a)` or
`dismo::maxent(x, p, a)`; `swd`, the same as a table of values with the
response (`swd$x`, `swd$p`) for models fitted without rasters; and with
`folds`, `p_fold` and `a_fold` to split them (`p[p_fold != k, ]` trains,
`p[p_fold == k, ]` tests).

`to_sdm()` returns `sdmdata`, the arguments of
[`sdm::sdmData()`](https://rdrr.io/pkg/sdm/man/sdmData.html) for the
full model: `formula` (the species against the predictors, with the
coordinates), `train` (presences and absences with `x`, `y` and the
predictor values) and `bg` (the background with its values; the rasters
are not passed, as sdmData() refuses them when the values are given);
and with `folds`, `folds`: one such list per fold, training on the other
folds and with the held-out presences, absences and background as
independent `test` data.

`to_tidysdm()` returns `data`, an `sf` table with `class` (a factor:
`presence`, then `pseudoabs` for the background or `absence` for true
absences, as tidysdm expects), the predictor values and the geometry;
with `folds` and rsample installed, `folds` is an `rset`
([`rsample::manual_rset()`](https://rsample.tidymodels.org/reference/manual_rset.html))
whose analysis sets are the other folds, for
`tune::tune_grid(resamples = )` or `tidysdm::workflow_set` tuning.

`to_wallace()` writes `<species>.csv` (columns `scientific_name`,
`longitude`, `latitude`, as Wallace's user occurrence upload requires;
the species name must be "Genus epithet"), `m.shp` with its `.shx`,
`.dbf` and `.prj` and `m.csv` (the vertices of the outer ring of the
largest part; Wallace reads either as a user background extent) and
`envs/<layer>.tif` (one single-band GeoTIFF per predictor). Upload them
in Wallace's "Occ Data" (user CSV), "Env Data" (user-specified
variables) and "Process Envs" (user polygon) steps. Records must be in
longitude/latitude.

`to_enmtools()` returns `species`, a list of class `enmtools.species`
(`presence.points` and `background.points` as
[terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html)s
in the CRS of `env`, `range`, `species.name`, `models`), checked with
[`ENMTools::check.species()`](https://rdrr.io/pkg/ENMTools/man/check.species.html)
when ENMTools is installed. With `m`, `range` is M rasterized on the
grid of `env` (1 inside, `NA` outside, cropped to M), which ENMTools
uses to draw background (`bg.source = "range"`) and in its range-based
tests. Fit with `bg.source = "points"` to use preENM's background.

`to_volumodel()` works in three dimensions: `env` is a named list of
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)s,
one per variable, whose layers are the depth slices, named by their
depth (voluModel's format); `presence` and `background` carry a depth
column. A point takes the values of the slice whose depth is nearest to
its own, the shallower one on a tie
([`voluModel::xyzSample()`](https://hannahlowens.github.io/voluModel/reference/xyzSample.html),
so voluModel is needed). The background comes from
[`voluModel::mSampling3D()`](https://hannahlowens.github.io/voluModel/reference/mSampling3D.html),
e.g. within the accessible area of
[`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md).
The result holds `maxent_df` (`p` and the values), `coord_df`
(`longitude`, `latitude`, `depth`), `occs` and, with `folds`,
`wanted_partition` (a list with the folds of the presences,
`occ_partitions`, and of the background, `bg_partitions`); `args`
gathers them for
[`voluModel::maxent_3D()`](https://hannahlowens.github.io/voluModel/reference/maxent_3D.html)
(voluModel 0.2.4 or later), to which you add the feature classes,
regularization, `projection_layers`
([`voluModel::env_stack_transform()`](https://hannahlowens.github.io/voluModel/reference/env_stack_transform.html))
and `depth_list`. The folds are made on the points table (`x`, `y`,
`depth`, `resp`), e.g. spatial blocks in longitude and latitude, which
hold every depth of a place together. preENM's two-dimensional steps
(thinning by cell, background, grain) do not apply in three dimensions:
use voluModel's `downsample()` and `mSampling3D()` for those.

## References

Phillips, S.J., Anderson, R.P., Schapire, R.E. (2006) Maximum entropy
modeling of species geographic distributions. *Ecological Modelling*
190, 231-259.
[doi:10.1016/j.ecolmodel.2005.03.026](https://doi.org/10.1016/j.ecolmodel.2005.03.026)

Phillips, S.J., Anderson, R.P., Dudik, M., Schapire, R.E., Blair, M.E.
(2017) Opening the black box: an open-source release of Maxent.
*Ecography* 40, 887-893.
[doi:10.1111/ecog.03049](https://doi.org/10.1111/ecog.03049)

Kass, J.M., Muscarella, R., Galante, P.J., Bohl, C.L., Pinilla-Buitrago,
G.E., Boria, R.A., Soley-Guardia, M., Anderson, R.P. (2021) ENMeval 2.0:
redesigned for customizable and reproducible modeling of species' niches
and distributions. *Methods in Ecology and Evolution* 12, 1602-1608.
[doi:10.1111/2041-210X.13628](https://doi.org/10.1111/2041-210X.13628)

Velazco, S.J.E., Rose, M.B., de Andrade, A.F.A., Minoli, I., Franklin,
J. (2022) flexsdm: an R package for supporting a comprehensive and
flexible species distribution modelling workflow. *Methods in Ecology
and Evolution* 13, 1661-1669.
[doi:10.1111/2041-210X.13874](https://doi.org/10.1111/2041-210X.13874)

Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R
platform for species distribution modelling. *Ecography* 39, 368-375.
[doi:10.1111/ecog.01881](https://doi.org/10.1111/ecog.01881)

Leonardi, M., Colucci, M., Pozzi, A.V., Scerri, E.M.L., Manica, A.
(2024) tidysdm: leveraging the flexibility of tidymodels for species
distribution modelling in R. *Methods in Ecology and Evolution* 15,
1789-1795.
[doi:10.1111/2041-210X.14406](https://doi.org/10.1111/2041-210X.14406)

Kass, J.M., Pinilla-Buitrago, G.E., Paz, A., Johnson, B.A.,
Grisales-Betancur, V., Meenan, S.I., Attali, D., Broennimann, O.,
Galante, P.J., Maitner, B.S., Owens, H.L., Varela, S., Aiello-Lammens,
M.E., Merow, C., Blair, M.E., Anderson, R.P. (2023) wallace 2: a shiny
app for modeling species niches and distributions redesigned to
facilitate expansion via module contributions. *Ecography* 2023, e06547.
[doi:10.1111/ecog.06547](https://doi.org/10.1111/ecog.06547)

Owens, H.L., Rahbek, C. (2023) voluModel: modelling species
distributions in three-dimensional space. *Methods in Ecology and
Evolution* 14, 841-847.
[doi:10.1111/2041-210X.14064](https://doi.org/10.1111/2041-210X.14064)

Warren, D.L., Matzke, N.J., Cardillo, M., Baumgartner, J.B., Beaumont,
L.J., Turelli, M., Glor, R.E., Huron, N.A., Simoes, M., Iglesias, T.L.,
Piquet, J.C., Dinnage, R. (2021) ENMTools 1.0: an R package for
comparative ecological biogeography. *Ecography* 44, 504-511.
[doi:10.1111/ecog.05485](https://doi.org/10.1111/ecog.05485)

## See also

[`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md),
[`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md),
[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md),
[`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md),
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1, n_presence = 100)
bg <- sample_background(sim$env, n = 500, seed = 1)
#> Cells available for background: 4800
blocks <- function(p) spatial_folds(p, k = 3, block_size = 150,
                                    coords = c("x", "y"), seed = 1)
en <- to_enmeval(sim$presence, sim$env, background = bg, folds = blocks)
en
#> Input for ENMeval
#> 
#> IN SHORT
#> - 100 presences, 500 background points; 2 predictors.
#> - 3 folds from preENM, for presences and background alike.
#> 
#> Use:
#>   e <- do.call(ENMeval::ENMevaluate, c(x$args,
#>          list(algorithm = "maxnet",
#>               tune.args = list(fc = c("L", "LQ"), rm = 1:4))))
fx <- to_flexsdm(sim$presence, sim$env, background = bg, folds = blocks)
head(fx$data)
#>   pr_ab        x        y    env1      env2 .part
#> 1     1 23.98384 50.96446 0.99375 0.3250000     1
#> 2     1 17.82989 50.50659 0.38125 0.2583333     1
#> 3     1 15.64720 52.92472 0.16875 0.6583333     3
#> 4     1 17.90590 51.16244 0.39375 0.3583333     3
#> 5     1 16.56407 50.46428 0.25625 0.2416667     3
#> 6     1 18.53947 53.88081 0.45625 0.8083333     3
# layers = FALSE: the simulated cells are not square, as ASCII grids need
mx <- to_maxent(sim$presence, sim$env, background = bg, folds = blocks,
                dir = file.path(tempdir(), "maxent_in"), layers = FALSE,
                overwrite = TRUE)
mx
#> Input for Maxent
#> 
#> IN SHORT
#> - 100 presences, 500 background points; 2 predictors.
#> - 3 folds from preENM, for presences and background alike.
#> 
#> Use:
#>   Files in /tmp/RtmpfYhpSq/maxent_in; run run_maxent.sh (or .bat) with maxent.jar, then read_maxent() on each output folder.
# \donttest{
if (requireNamespace("ENMeval", quietly = TRUE) &&
    requireNamespace("maxnet", quietly = TRUE)) {
  e <- do.call(ENMeval::ENMevaluate,
               c(en$args, list(algorithm = "maxnet",
                               tune.args = list(fc = "LQ", rm = 1:2))))
}
#> Package ecospat is not installed, so Continuous Boyce Index (CBI) cannot be calculated.
#> *** Running initial checks... ***
#> * Clamping predictor variable rasters...
#> * Model evaluations with user-defined 3-fold cross validation...
#> 
#> *** Running ENMeval v2.0.6 with maxnet from maxnet package v0.1.4 ***
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |===================================                                   |  50%
  |                                                                            
  |======================================================================| 100%
#> Making model prediction rasters...
#> ENMevaluate completed in 0 minutes 1.1 seconds.
# }
```
