# preENM with other modelling software

preENM fits nothing. It prepares the data before the models are fitted
and judges them after, whatever program fits them. biomod2 has its own
article ([preENM with
biomod2](https://kkonowalik.github.io/preENM/articles/biomod2.md)). This
one shows the same hand-over for the other widely used programs: the
Maxent Java program, ENMeval, predicts and dismo, sdm, flexsdm, tidysdm,
ENMTools, voluModel and Wallace, and the presence-only models of
proniche. Joint species distribution models (Hmsc) have an article of
their own ([Joint species distribution models with
Hmsc](https://kkonowalik.github.io/preENM/articles/hmsc.md)).

Each `to_*()` function takes the records, background points, predictors
and folds chosen with preENM and returns them in the form the program
expects, so that the models use exactly the points and folds that preENM
prepared and audited. None of them needs the program to be installed.
The predictions come back into preENM as rasters or values
([below](#predictions-back-into-preenm)).

| Program | preENM | What the program gets | Back into preENM |
|----|----|----|----|
| Maxent (Java) | [`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md), [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md) | SWD files, ASCII grids, one training and test file per fold, a script | [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md): importance, AUCs, prediction grids |
| ENMeval | [`to_enmeval()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md) | `occs`, `bg`, `envs`, `partitions = "user"`, `user.grp` | `e@predictions` |
| predicts, dismo | [`to_predicts()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md) | `x`, `p`, `a` and fold vectors; a values table (SWD) | [`predict()`](https://rspatial.github.io/terra/reference/predict.html) |
| sdm | [`to_sdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md) | [`sdmData()`](https://rdrr.io/pkg/sdm/man/sdmData.html) arguments, and one set per fold with the held-out fold as test data | [`predict()`](https://rspatial.github.io/terra/reference/predict.html), [`getVarImp()`](https://rdrr.io/pkg/sdm/man/varImportance.html) |
| flexsdm | [`to_flexsdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md) | `pr_ab` tables with `.part`, background apart | `sdm_predict()` |
| tidysdm | [`to_tidysdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md) | an `sf` table with `class`, the folds as an `rset` | `predict_raster()` |
| ENMTools | [`to_enmtools()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md) | an `enmtools.species` with presences, background and M as the range | `m$suitability` |
| voluModel (3D) | [`to_volumodel()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md) | `maxent_df`, `occs` and the folds as `wanted_partition`, in three dimensions | predictions per depth slice, sampled with [`xyzSample()`](https://hannahlowens.github.io/voluModel/reference/xyzSample.html) |
| Wallace | [`to_wallace()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md) | the records as CSV, M as a polygon, the layers as GeoTIFF | the maps Wallace writes |
| proniche | (none needed) | the predictor values at the records, [`terra::extract()`](https://rspatial.github.io/terra/reference/extract.html) | [`predict()`](https://rspatial.github.io/terra/reference/predict.html), rescaled to 0-1 first |

The design is prepared once, as in the rest of the manual:

``` r

library(preENM)

env  <- crop_to_m(env, m)                        # predictors cut to M
pres <- thin_by_cell(records, env)               # one record per cell
bg   <- sample_background(env, n = 10000, method = "effort",
                          effort = effort, seed = 1)
blocks <- function(p) spatial_folds(p, k = 4, block_size = 100,
                                    coords = c("x", "y"), seed = 1)
```

The folds are given as a function of the points table, so that they are
made for the same points the program receives: presences and background
points alike, as the programs test held-out presences against held-out
background. A vector of folds works too. With several background sets
(`sample_background(n_sets = )`), each call takes one set (`bg_set`):
repeat it for the others. Points without values in all predictors are
left out, as the programs would.

**Functions with the same name.** A package attached with
[`library()`](https://rdrr.io/r/base/library.html) after preENM hides
functions of the same name. flexsdm and tidysdm have a
[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md),
tidysdm also
[`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md)
and
[`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md),
and maxnet, which tidysdm and biomod2 load,
[`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md).
An error such as “unused argument” or “‘list’ object cannot be coerced”
is the usual sign. Write
[`preENM::sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
and so on, as below.

## Maxent, the Java program

The Maxent program (Phillips et al. 2006, *Ecological Modelling* 190,
231-259; open source since version 3.4, Phillips et al. 2017,
*Ecography* 40, 887-893) reads presences and background as “samples with
data” (SWD) tables and projects onto ESRI ASCII grids.
[`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
writes both:

``` r

mx <- to_maxent(pres, env, background = bg, folds = blocks,
                dir = "maxent_run", species = "species",
                args = c("outputformat=cloglog", "betamultiplier=1.5",
                         "responsecurves", "jackknife"))
mx                                  # what was written, and how to run it
```

The folder then holds:

- `samples.csv` and `background.csv`: the presences and the background,
  each with the species name (`background` for the background), the
  coordinates and the predictor values;
- `layers/`: one `.asc` grid per predictor, named as the columns, for
  projection (`layers = FALSE` skips them if you project elsewhere;
  ASCII grids need square cells);
- `folds/`: per fold k, `train_k.csv` (the presences outside fold k),
  `test_k.csv` (those in it) and `background_k.csv` (the background
  outside fold k);
- `run_maxent.sh` and `run_maxent.bat`: one command for the full model
  and one per fold, e.g.

&nbsp;

    java -mx2g -jar maxent.jar samplesfile=folds/train_1.csv
      environmentallayers=folds/background_1.csv
      testsamplesfile=folds/test_1.csv projectionlayers=layers
      outputdirectory=output_fold1 outputformat=cloglog ... redoifexists autorun

- `output_full/` and `output_fold1/`, …: empty folders for the results,
  which Maxent does not make itself (it stops with “Output directory
  does not exist”). The scripts make them again when they are missing;
  if you start Maxent by hand with another `outputdirectory`, make that
  folder first.

Put `maxent.jar` in the folder (or give its path in `maxent_jar`) and
run the script. Maxent’s own `replicates` and `replicatetype` options
make random folds; the fold files carry preENM’s spatial or
environmental folds instead.

[`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md)
reads the results of one or more output folders:

``` r

mr <- read_maxent(c("maxent_run/output_full",
                    file.path("maxent_run", paste0("output_fold", 1:4))))
mr                                   # AUCs and mean importance
st <- importance_stability(mr$importance, value = "permutation_importance",
                           run = "model")
ev <- evaluate_models(mr$predictions, survey_presences, survey_absences)
```

`mr$importance` has the percent contribution and the permutation
importance of every variable in every run, `mr$evaluation` the training
and test AUC that Maxent reports, and `mr$predictions` the prediction
grids it wrote, in the coordinate system of `layers/`. Its other grids
(clamping, novelty, and the summaries over Maxent’s own replicates) are
left out. Maxent’s AUCs use its own background, to which it adds the
training presences (unless `args` has `addsamplestobackground=false`),
so they are slightly lower than those of
[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
for the same points. Where you have independent absences,
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
gives the stronger test.

## ENMeval

ENMeval (Kass et al. 2021, *Methods in Ecology and Evolution* 12,
1602-1608) tunes Maxent (through maxnet or the Java program) and other
algorithms across settings and partitions. Its “user” partition takes
preENM’s folds:

``` r

en <- to_enmeval(pres, env, background = bg, folds = blocks)
e  <- do.call(ENMeval::ENMevaluate,
              c(en$args, list(algorithm = "maxnet",
                              tune.args = list(fc = c("L", "LQ", "LQH"),
                                               rm = c(0.5, 1, 2, 4)))))
e@results                        # ENMeval's statistics per setting
terra::crs(e@predictions) <- terra::crs(env)     # ENMeval drops the coordinate system
```

`en$args` holds `occs` and `bg` (coordinates in the CRS of `env`),
`envs`, `partitions = "user"` and `user.grp` (`occs.grp` and `bg.grp`).
The tuning results stay with ENMeval. The predictions of every setting,
`e@predictions`, go to
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
and
[`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md),
which choose by the trade-off between discrimination and calibration
rather than by one statistic. ENMeval also writes range model metadata
(`e@rmm`), which complements
[`rmm_table()`](https://kkonowalik.github.io/preENM/reference/rmm_table.md)
([section
30](https://kkonowalik.github.io/preENM/articles/niches-and-reporting.html#reporting-with-odmap-and-rmms)).

## predicts and dismo

predicts and dismo are by the same author. predicts is built on terra,
dismo on raster and sp. Both call the Maxent program through `MaxEnt()`
(predicts) or `maxent()` (dismo), which needs `maxent.jar` and rJava,
and both offer simpler methods such as `envelope()` (predicts) or
`bioclim()` (dismo).

``` r

pd <- to_predicts(pres, env, background = bg, folds = blocks)
mp <- predicts::MaxEnt(pd$x, pd$p, pd$a)          # or dismo::maxent()
# per fold: train on the other folds, predict, and test in preENM
k  <- 1
mk <- predicts::MaxEnt(pd$x, pd$p[pd$p_fold != k, ], pd$a[pd$a_fold != k, ])
pk <- predict(pd$x, mk)
names(pk) <- "predicts_fold1"             # its layer has no name of its own
```

`pd$p` and `pd$a` are the coordinates of the presences and background,
`pd$p_fold` and `pd$a_fold` their folds, and `pd$swd` the same points as
a table of values with a 0/1 response (`pd$swd$x`, `pd$swd$p`) for
methods fitted without rasters.

## sdm

sdm (Naimi & Araujo 2016, *Ecography* 39, 368-375) fits many methods
through one interface.
[`sdmData()`](https://rdrr.io/pkg/sdm/man/sdmData.html) takes the
presences and the background with their predictor values, and an
independent test set:

``` r

library(sdm)                          # sdmData() needs sdm attached
sd <- to_sdm(pres, env, background = bg, folds = blocks)
d  <- do.call(sdmData, sd$sdmdata)
ms <- sdm(species ~ ., data = d, methods = c("glm", "brt", "rf"))
# preENM's folds: one model per fold, tested on the held-out fold
mf <- lapply(sd$folds, function(a) {
  sdm(species ~ ., data = do.call(sdmData, a), methods = c("glm", "rf"))
})
getEvaluation(mf[[1]], wtest = "test.indep", stat = c("AUC", "TSS"))
p_sdm <- predict(ms, env)             # one layer per model
```

sdm’s own `replication = "cv"` makes random folds. `sd$folds` gives one
[`sdmData()`](https://rdrr.io/pkg/sdm/man/sdmData.html) call per preENM
fold instead, with the held-out presences, absences and background as
independent test data. The rasters are not passed to
[`sdmData()`](https://rdrr.io/pkg/sdm/man/sdmData.html), as the values
are already in the tables.
[`getVarImp()`](https://rdrr.io/pkg/sdm/man/varImportance.html) gives
the importance of the variables, for
[`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md).

## flexsdm

flexsdm (Velazco et al. 2022, *Methods in Ecology and Evolution* 13,
1661-1669) works with tables that hold a presence-absence column, the
predictor values and a partition column:

``` r

fx <- to_flexsdm(pres, env, background = bg, folds = blocks)
mx <- flexsdm::fit_max(fx$data, response = fx$response,
                       predictors = fx$predictors,
                       partition = fx$partition, background = fx$background)
gl <- flexsdm::fit_glm(fx$pseudo_absences, response = fx$response,
                       predictors = fx$predictors, partition = fx$partition)
pr <- flexsdm::sdm_predict(models = list(mx, gl), pred = env)
```

`fx$data` holds the presences (and absences, if given) with `pr_ab`,
`x`, `y`, the predictor values and the folds in `.part`; `fx$background`
the background in the same columns. `fit_max()` and `fit_net()` take the
two apart. The other `fit_*()` and `tune_*()` functions take
`fx$pseudo_absences`, the presences and the background together with the
background as 0. preENM’s folds replace the `part_*()` functions of
flexsdm.

## tidysdm

tidysdm (Leonardi et al. 2024, *Methods in Ecology and Evolution* 15,
1789-1795) fits models with tidymodels. It expects an `sf` table with a
factor `class` whose first level is `presence`, and takes the folds as a
resampling object:

``` r

library(tidysdm)
td  <- to_tidysdm(pres, env, background = preENM::sample_background(
                    env, n = 10000, seed = 1), folds = blocks)
rec <- recipe(td$data, formula = class ~ .)
ws  <- workflow_set(preproc = list(default = rec),
                    models = list(glm = sdm_spec_glm(),
                                  maxent = sdm_spec_maxent()),
                    cross = TRUE) |>
  workflow_map("tune_grid", resamples = td$folds, grid = 5,
               metrics = sdm_metric_set(),
               control = control_ensemble_grid())      # keeps what the ensemble needs
ens_tidy <- simple_ensemble() |> add_member(ws, metric = "boyce_cont")
p_tidy <- predict_raster(ens_tidy, env)
```

`td$folds` is an `rset` of rsample, one split per preENM fold, so it
replaces `spatialsample::spatial_block_cv()`. The background is labelled
`pseudoabs`, true absences `absence`.

## ENMTools

ENMTools (Warren et al. 2021, *Ecography* 44, 504-511) fits models and
compares niches: niche breadth in environmental space, and the identity,
background and range-breaking tests between species or groups. It works
on `enmtools.species` objects, which
[`to_enmtools()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
builds:

``` r

et <- to_enmtools(pres, env, species = "Genus species",
                  background = bg, m = m)
m1 <- ENMTools::enmtools.glm(et$species, env, bg.source = "points",
                             test.prop = 0.2)
ENMTools::env.breadth(m1, env)
# two groups, each prepared with preENM
other <- to_enmtools(pres_b, env, species = "group B", background = bg_b)
ENMTools::identity.test(et$species, other$species, env, type = "glm",
                        nreps = 99)
```

`et$species` holds the presences and the background as terra points and,
with `m`, the range: M rasterized on the grid of `env`, which ENMTools
uses to draw background (`bg.source = "range"`) and in its range-based
tests. Use `bg.source = "points"` to fit with preENM’s background.
ENMTools takes no user folds: it holds out a random share (`test.prop`)
or spatial blocks (`test.prop = "block"`). Its suitability maps
(`m1$suitability`) go back into preENM like any other prediction. Niche
overlap between groups can also be compared in preENM with
[`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)
([section
29](https://kkonowalik.github.io/preENM/articles/niches-and-reporting.html#how-different-are-the-niches-of-two-groups)),
with the background and grid chosen there.

## voluModel: three dimensions

voluModel (Owens & Rahbek 2023, *Methods in Ecology and Evolution* 14,
841-847) models species in the water column (or any other volume):
records have a depth, each predictor is a stack of depth slices, and the
model is projected to every slice. Most of preENM works in two
dimensions, so the hand-over is narrower than for the other programs:

- **What carries over.** Record cleaning
  ([`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)),
  the accessible area
  ([`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
  whose polygon voluModel’s
  [`mSampling3D()`](https://hannahlowens.github.io/voluModel/reference/mSampling3D.html)
  takes to sample background in every slice), folds made on longitude
  and latitude
  ([`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md),
  which keep all depths of a place together), and everything after
  modelling that works on predicted values: evaluation and selection,
  thresholds, bootstraps.
- **What does not.** Thinning by cell, background sampling, grain and
  the raster-based checks of preENM are two-dimensional. Thin the
  records within each depth slice (voluModel’s
  [`downsample()`](https://hannahlowens.github.io/voluModel/reference/downsample.html)
  works on one slice) and sample the background with
  [`mSampling3D()`](https://hannahlowens.github.io/voluModel/reference/mSampling3D.html).

``` r

library(voluModel)
# env3d: a named list, one SpatRaster per variable, layers = depth slices
# occs: longitude, latitude and depth of the records, thinned per slice
M    <- terra::project(terra::vect(m$m), env3d[[1]])     # M in the CRS of the slices
bg3d <- mSampling3D(occs, env3d[[1]], mShp = M)
vm <- to_volumodel(occs, env3d, background = bg3d,
                   folds = function(p) spatial_folds(p, k = 4,
                     block_size = 200, coords = c("x", "y"), seed = 1))
layers <- env_stack_transform(env3d, names(env3d))
fit <- do.call(maxent_3D, c(vm$args, list(
  wanted_fc = c("L", "LQ"), wanted_rm = 1:3,
  projection_layers = layers, depth_list = vm$depth_list)))
```

[`to_volumodel()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
samples every point in the depth slice nearest to its depth, as
voluModel does, and returns `maxent_df` (`p` and the values),
`coord_df`, `occs` and the folds as `wanted_partition`, those of the
presences and of the background apart.
[`maxent_3D()`](https://hannahlowens.github.io/voluModel/reference/maxent_3D.html)
came with voluModel 0.2.4; it fits through predicts and needs rJava and
`maxent.jar`. To evaluate the predictions in preENM, sample each
prediction stack (one layer per depth slice) at held-out points with
[`xyzSample()`](https://hannahlowens.github.io/voluModel/reference/xyzSample.html)
and pass the values:

``` r

pred3d <- fit$predictions[[1]]               # first model, a layer per slice
names(pred3d) <- vm$depth_list
tab <- data.frame(obs = c(rep(1, nrow(test_occs)), rep(0, nrow(test_bg))),
                  maxent = c(xyzSample(test_occs, pred3d),
                             xyzSample(test_bg, pred3d)))
evaluate_models(data = tab)
```

## Wallace

Wallace (Kass et al. 2023, *Ecography* 2023, e06547) is an application
run in the browser. It takes uploaded files, so
[`to_wallace()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
writes them:

``` r

to_wallace(pres, dir = "wallace_upload", species = "Genus species",
           m = m, env = env)
```

- `Genus_species.csv` (columns `scientific_name`, `longitude`,
  `latitude`): upload it in **Occ Data** as a user-specified CSV.
  Wallace requires the name as “Genus epithet”.
- `envs/`: one GeoTIFF per predictor, for **Env Data**, user-specified
  variables.
- `m.shp` (with `.shx`, `.dbf`, `.prj`) or `m.csv` (the vertices of the
  outer ring of M): the user-provided background extent in **Process
  Envs**.

Wallace cannot take preENM’s folds or background: it samples its own
background within the uploaded area and offers its own partitions. Use
it with preENM’s cleaned records, accessible area and selected
predictors. Its prediction maps can be downloaded and evaluated in
preENM like any other.

## proniche: presence-only models

proniche (Barbosa & Tarroso 2026, *Biodiversity Informatics* 20,
314-324; on GitHub, `ptarroso/proniche`) fits true presence-only models:
models that use only the predictor values at the records, with no
background or pseudo-absences. Its six methods are envelopes (Bioclim, a
convex hull), distances (Domain, Mahalanobis) and densities (a kernel
density, a multivariate normal). They suit species with very few or
heavily biased records, where a background cannot be trusted, and they
show plainly what a niche model does, which makes them good for
teaching.

**Before.** No converter is needed: proniche takes a table of predictor
values at the records, which
[`terra::extract()`](https://rspatial.github.io/terra/reference/extract.html)
gives from the cleaned, thinned records and selected predictors of
preENM. These models depend on the extremes of the records even more
than others do, so two earlier steps matter more: removing outliers and
doubtful records (section
[1](https://kkonowalik.github.io/preENM/articles/records-and-m.html#point-filtering)),
and checking whether M truncates the niche (section
[11](https://kkonowalik.github.io/preENM/articles/design-checks.html#checking-that-the-niche-is-not-truncated-by-m)):
an envelope drawn round incompletely sampled records cuts the niche
short.

``` r

vals <- terra::extract(env, pres[c("lon", "lat")], ID = FALSE)
bc <- proniche::promodel(vals, method = "bioclim")
dm <- proniche::promodel(vals, method = "domain")
mh <- proniche::promodel(vals, method = "mahalanobis")
```

**After: put the predictions on one scale first.** The methods return
different quantities:

| Method | Prediction |
|----|----|
| Bioclim, convex hull | the number of envelopes (or hulls) that hold the cell: 0 to their number |
| Domain | Gower similarity to the nearest record, 0-1 |
| Mahalanobis | 1 minus the chi-squared p-value of the distance, 0-1 |
| kernel, multivariate normal | a density, not bounded |

preENM’s automatic rescaling (`rescale = TRUE`) recognises 0-1, 0-100
and 0-1000 from the largest value, so it would wrongly divide a Bioclim
map of 0-10 envelopes by 100 and leave densities unscaled. Rank-based
measures (AUC, the Boyce index) do not depend on the scale, but MAE,
calibration, thresholds and ensembles do. Bring every map to 0-1
yourself, by its range or by quantiles (proniche’s `quantReclass()`),
and turn rescaling off:

``` r

p <- c(predict(bc, env), predict(dm, env), predict(mh, env))
names(p) <- c("bioclim", "domain", "mahalanobis")
mm <- terra::minmax(p)
p01 <- (p - mm[1, ]) / (mm[2, ] - mm[1, ])       # each map to 0-1
```

**Evaluation without absences.** The models used no background, but
evaluating them needs points without records to compare with: draw them
in M for the evaluation only. The continuous Boyce index (Hirzel et
al. 2006, *Ecological Modelling* 199, 142-152) asks whether the records
fall where the prediction is high more often than the background does,
and needs no absences; with few records give its bootstrap interval,
which will be wide. As Barbosa & Tarroso (2026) note, few presence-only
records often cannot show how accurate a model is.

``` r

bg_eval <- preENM::sample_background(env, n = 10000, seed = 1)   # evaluation only
ev <- evaluate_models(p01, pres, bg_eval, rescale = FALSE)
ev                                       # AUC, Boyce and the others
boyce_index(terra::extract(p01[["domain"]], pres[c("lon", "lat")],
                           ID = FALSE)[[1]],
            terra::extract(p01[["domain"]], bg_eval[c("lon", "lat")],
                           ID = FALSE)[[1]], n_boot = 999)
```

When
[`check_sample_size()`](https://kkonowalik.github.io/preENM/reference/check_sample_size.md)
(section
[15](https://kkonowalik.github.io/preENM/articles/design-checks.html#final-checks-sample-size-and-climate-period))
finds too few records for a background model, these methods are a
transparent alternative; with enough records, background and
presence-absence models usually predict better (Elith et al. 2006,
*Ecography* 29, 129-151).

## Predictions back into preENM

Whatever the program, its predictions are rasters (or values at points),
and the rest of the manual applies to them:

``` r

# any mix of the programs above
pred <- c(e@predictions, pk, p_sdm, pr$glm, mr$predictions)
ev   <- evaluate_models(pred, survey_presences, survey_absences)
sel  <- select_models(ev, rule = "both")
plot_pareto(ev)
ens  <- ensemble_models(pred[[sel$model[sel$selected]]])
thr  <- preENM::thresholds(extract_predictions(ens, survey_presences,
                                               survey_absences))
```

The predictions of different programs can be compared on the same
points. They can be combined in one ensemble when they are on one grid
and one scale.
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
rescales the 0-1000 scale of biomod2, and the other programs here
predict on 0-1. Variable importance from any of them goes to
[`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)
as a long table.

## Notes

- **Tested with the programs.** The code of this article was run on
  Windows, in order, on simulated data, from the data design to the
  predictions read back into preENM: with Maxent 3.4.4, ENMeval 2.0,
  predicts 0.2, sdm 1.2-59, flexsdm 1.4.2, tidysdm 1.0.4, ENMTools 1.1,
  voluModel 0.2.5.9000 and proniche 0.6 (both from GitHub). dismo was
  not run (its `maxent()` takes the same tables), and the files for
  Wallace 2.2 were written but not uploaded to it. Other versions may
  name their arguments differently.
- **Layer names.** A name such as `CHELSA_bio1_1981-2010_V.2.1` is not a
  valid name in R (it holds a hyphen), and sdm, flexsdm, ENMTools, the
  maxnet models of ENMeval and the models of biomod2 stop at it; Maxent
  (Java) does not. Change the names once, before anything else:
  `names(env) <- make.names(names(env))`. The converters say so too.
- Each program has its own way of making folds and background. With
  preENM’s, they can be audited before modelling
  ([`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md),
  [`plot_folds()`](https://kkonowalik.github.io/preENM/reference/plot_folds.md),
  [section
  19.1](https://kkonowalik.github.io/preENM/articles/validation.html#auditing-the-folds-leakage-separation-and-spatial-sorting-bias))
  and compared after it
  ([`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md),
  [section
  19.2](https://kkonowalik.github.io/preENM/articles/validation.html#other-fold-designs-and-how-much-they-change-the-result)).
- Other programs fit the same pattern: what they need is points, folds
  and rasters, which
  [`to_predicts()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  also provides in plain form.
