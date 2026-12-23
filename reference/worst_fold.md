# Which cross-validation fold does the model fail in, and what is distinctive about it?

Mean cross-validated metrics may be insufficient for understanding how a
model will perform, and with blocked cross-validation for transfer the
held-out group that performs worst, and its conditions, can matter more
than the mean (Kass et al. 2025).
[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
reports metrics per fold and
[`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md)
the separation of the folds; `worst_fold()` takes the same held-out
predictions and audits the folds:

## Usage

``` r
worst_fold(
  data,
  metric = "AUC",
  model = "model",
  which_model = NULL,
  fold = "fold",
  obs = "obs",
  pred = "pred",
  coords = NULL,
  env = NULL,
  vars = NULL,
  strata = NULL,
  aoa = NULL,
  importance = NULL,
  n_bins = 5,
  min_records = 10,
  points_crs = "EPSG:4326",
  rescale = TRUE
)
```

## Arguments

- data:

  A long table of held-out predictions, as for
  [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md):
  one row per held-out record and model, with the columns named below
  and coordinates.

- metric:

  The metric that defines the worst fold: `"AUC"` (default), `"TSS"`,
  `"Boyce"`, `"MAE"`, `"calibration_slope"`, `"calibration_intercept"`
  or `"brier"`.

- model:

  Column with the model name, and `which_model` the model to audit
  (default the first).

- which_model:

  Model to audit (a value of the `model` column).

- fold, obs, pred:

  Columns with the held-out fold, the observation (1 presence, 0 absence
  or background) and the prediction (0-1).

- coords:

  Coordinate columns (detected by default).

- env:

  Optional predictor rasters, read at the records.

- vars:

  Alternatively, columns of `data` with the predictor values.

- strata:

  Optional external categorical layer: a column of `data` or a
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  read at the records.

- aoa:

  Optional area of applicability: an
  [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)
  result computed with `training`, a raster with 1 inside, or a column
  of `data`.

- importance:

  Optional long table with columns `variable`, `importance` and
  `distance`: importance computed elsewhere on held-out records at
  several prediction distances.

- n_bins:

  Number of distance classes of the error profile.

- min_records:

  Fewest records (with both presences and zeros for AUC) for a fold,
  class or stratum to be scored.

- points_crs:

  CRS of the coordinates.

- rescale:

  Bring the predictions to the 0-1 scale (`TRUE`, `FALSE` or the scale
  as a number, e.g. 1000); see *Prediction scales* in
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md).

## Value

An object of class `worst_fold`: `folds` (one row per fold: size,
extent, distance to training, metrics, `max_d`, rank), `worst` (the
worst fold, its value, gaps, the z-score and the pattern), `by_metric`
(the worst fold under each metric), `effects` (per predictor: d,
direction, shares beyond the training range), `profile` (per distance
class and kind: AUC, MAE, calibration slope), `importance_profile`,
`strata`, `points` (each audited record: its row in `data`, fold,
observation, prediction and distances to the training records) and
`settings`. See
[`plot_worst_fold()`](https://kkonowalik.github.io/preENM/reference/plot_worst_fold.md)
and
[`plot_folds()`](https://kkonowalik.github.io/preENM/reference/plot_folds.md)
with `highlight`.

## Details

1.  **Discrimination and calibration per fold.** AUC, TSS and the Boyce
    index, and the calibration slope and intercept, the Brier score and
    MAE, side by side. Discrimination and calibration deteriorate
    differently outside the training support: when whole regions were
    held out, discrimination fell consistently while calibration changed
    from region to region, and calibration needed far more local data to
    recover (Portes et al. 2026). A fold can therefore rank presences
    well and still be badly calibrated; the result says which fold is
    worst under each metric, and whether it is the same one.

2.  **The worst fold** under `metric`: its value, the gap from the mean
    of all folds and from the best fold, and whether failure is
    concentrated in it or spread across the folds. Concentrated: the
    worst fold lies at least two standard deviations of the other folds
    below their mean (a preENM default, not from the literature). A
    single failing fold points to particular conditions; uniformly weak
    folds point to the model.

3.  **What distinguishes it** (with `env` or `vars`): for each
    predictor, the standardised difference between the fold and the
    training folds (the other folds), Cohen's d = (mean of the fold -
    mean of the others) / pooled SD, with its direction, and the share
    of the fold's records beyond the training range at either end. A
    fold is called environmentally distinctive when some \|d\| is at
    least 0.5 (Cohen's medium effect; 0.8 large). `max_d` gives the same
    for every fold, so whether the worst fold is also the most separated
    one can be read. For the conditions of a projection, map them with
    [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)
    (with the training folds as `reference`); for the edge of the
    calibration area, see
    [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md).

4.  **Where it is**: its number of records and presences, the diagonal
    of its bounding box (km) and the median distance from its records to
    the nearest training record.

5.  **Error against distance** (Brenning 2022): every held-out record's
    distance to the nearest record of the training folds, in
    geographical (km) and in environmental space (Euclidean, on
    predictors standardised over all records), cut into `n_bins` classes
    of equal size, with AUC, MAE and the calibration slope per class.
    This is the form the question "how far can this model be
    transferred" takes: the per-fold table generalised into a curve.
    With `importance` (a long table of `variable`, `importance` and
    `distance`, e.g. permutation importance computed in your software on
    held-out records at several prediction distances, as Brenning does),
    the importance of each variable is profiled over the same distance;
    preENM computes none itself, since it fits no model. The examples
    show how to compute it with your models: in each class of distance
    (`x$points$dist_km`; `x$points$row` is the row of `data`), shuffle
    one predictor among the held-out records, predict them again with
    the model of their fold, and record the drop in AUC.

6.  **Errors by stratum** (with `strata`): held-out discrimination and
    calibration per class of an external categorical layer (vegetation,
    biome, substrate, management unit, stream network position) and,
    with `aoa` (the area of applicability of
    [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)),
    separately inside and outside it. An external vegetation map
    separated error distributions where feature-space diagnostics did
    not (Chen et al. 2026), and a pooled calibration can hide a subgroup
    that stays poorly calibrated; error concentrated in one stratum
    inside the applicability domain is invisible to pooled metrics. The
    strata are candidate failure partitions that you supply, not
    validated ecological regimes, and no published SDM study has yet
    shown that an external categorical layer detects failures that
    feature-space diagnostics miss when the predictors are equally
    distributed: preENM reports the partition, it does not certify it.

**A poor fold is not a diagnosis.** Spatial and environmental blocking
can themselves force extrapolation (Roberts et al. 2017), so a poor fold
may test a harder transfer than the model will face, rather than expose
a defective model. The audit reports the conditions that accompany poor
performance; it does not identify their cause, and the most separated
fold is not necessarily the most informative one. With background points
instead of absences, AUC and calibration measure the separation of
presences from the background (see
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)).

**Status and what to vary.** The metrics, Cohen's d and the
distance-based diagnostics (Brenning 2022) are established; this audit
of the folds is preENM's. Vary `metric`, the fold design (compare with
[`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md))
and `n_bins`.

## References

Kass, J.M., Smith, A.B., Warren, D.L., et al. (2025) Achieving higher
standards in species distribution modeling by leveraging the diversity
of available software. *Ecography* 2025, e07346.
[doi:10.1111/ecog.07346](https://doi.org/10.1111/ecog.07346)

Brenning, A. (2022) Spatial machine-learning model diagnostics: a
model-agnostic distance-based approach. *International Journal of
Geographical Information Science* 37, 584-606.
[doi:10.1080/13658816.2022.2131789](https://doi.org/10.1080/13658816.2022.2131789)

Portes, C., Ienco, D., Gabriel, E. (2026) When machine learning
extrapolates in space: how local data shape spatial transferability.
*Spatial Statistics* 74, 101009.
[doi:10.1016/j.spasta.2026.101009](https://doi.org/10.1016/j.spasta.2026.101009)

Roberts, D.R., Bahn, V., Ciuti, S., et al. (2017) Cross-validation
strategies for data with temporal, spatial, hierarchical, or
phylogenetic structure. *Ecography* 40, 913-929.
[doi:10.1111/ecog.02881](https://doi.org/10.1111/ecog.02881)

Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X., Wang, Q.
(2026) Inside the area of applicability: feature-space reliability
diagnostics can miss failures in a grassland biomass map. *IEEE
Transactions on Geoscience and Remote Sensing* 64, 4418217.
[doi:10.1109/TGRS.2026.3738126](https://doi.org/10.1109/TGRS.2026.3738126)

Cohen, J. (1988) *Statistical Power Analysis for the Behavioral
Sciences*. 2nd edition. Lawrence Erlbaum, Hillsdale.

## See also

[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md),
[`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md),
[`plot_worst_fold()`](https://kkonowalik.github.io/preENM/reference/plot_worst_fold.md),
[`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md),
[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
for the accuracy by novelty or environmental coverage

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
pts <- rbind(cbind(sim$presence, obs = 1), cbind(sim$absence, obs = 0))
pts$fold <- spatial_folds(pts, k = 4, block_size = 150, occ = pts$obs,
                          seed = 1)
# held-out predictions of a model (here the true suitability, with noise)
pts$pred <- terra::extract(sim$models[[1]], pts[c("lon", "lat")],
                           ID = FALSE)[[1]]
wf <- worst_fold(pts, env = sim$env)
wf
#> Worst-fold audit: 4 folds, 400 held-out records
#> 
#> IN SHORT
#> - Worst fold under AUC: fold 4 (0.952; mean of all folds 0.976, best fold 3
#>   0.998).
#> - Failure is concentrated in this fold (2.5 SD of the other folds beyond
#>   their mean): look at what is particular about its conditions.
#> - Fold 4: 112 records (25 presences), 895 km across, a median 55 km from
#>   the nearest training record.
#> - Its environment is not distinctive (largest |d| 0.13): the failure is not
#>   explained by different predictor values.
#> - The most separated fold is fold 2, not the worst one.
#> - The same fold is worst under TSS, MAE, brier; another fold under Boyce
#>   (fold 2), calibration_slope (fold 3), calibration_intercept (fold 1).
#>   Discrimination (AUC, fold 4) and calibration (slope, fold 3) fail in
#>   different folds: a fold can rank presences well and still be badly
#>   calibrated.
#> - Error against geographic distance from the training records: AUC 0.975 in
#>   the nearest class, 0.966 in the farthest (MAE 0.139 to 0.185).
#> - Error against environmental distance from the training records: AUC 0.975
#>   in the nearest class, 0.968 in the farthest (MAE 0.139 to 0.181).
#> - A poor fold is not a diagnosis: blocking can itself force extrapolation
#>   (Roberts et al. 2017), so it may test a harder transfer than the model
#>   will face. The audit reports the conditions that accompany poor
#>   performance, not their cause.
#> 
#> Folds:
#>  fold   n n_presence extent_km dist_train_km dist_train_env   AUC   TSS Boyce
#>     1 101         23   945.354        50.983          0.222 0.973 0.844 0.677
#>     2  71         29   931.867        53.762          0.239 0.982 0.870 0.512
#>     3 116         23   946.553        42.391          0.186 0.998 0.957 0.559
#>     4 112         25   895.347        54.799          0.239 0.952 0.794 0.844
#>    MAE calibration_slope calibration_intercept brier max_d rank
#>  0.159             1.079                -1.652 0.085 0.232    2
#>  0.167             1.794                -0.965 0.069 0.354    3
#>  0.100             2.906                -1.266 0.029 0.215    4
#>  0.233             1.455                -1.496 0.108 0.128    1
#> 
#> extent_km = diagonal of the fold's bounding box; dist_train = median distance
#> to the nearest record of the other folds (km, and in standardised predictor
#> units); max_d = largest |Cohen's d| of a predictor between the fold and the
#> others; rank 1 = worst under AUC. Concentrated: worst fold at least 2 SD of
#> the other folds beyond their mean (a preENM default); distinctive: |d| >= 0.5
#> (Cohen's medium effect). Effects in x$effects, the error-distance profile in
#> x$profile, strata in x$strata.
plot_worst_fold(wf)


# Importance over distance (Brenning 2022), with your own models. The
# model is fitted outside preENM (a GLM per fold here, for the example
# only; use your software and its predict function).
pts <- cbind(pts, terra::extract(sim$env, pts[c("lon", "lat")],
                                 ID = FALSE))
fits <- lapply(1:4, function(k) {
  glm(obs ~ env1 + env2, binomial, data = pts[pts$fold != k, ])
})
predict_held_out <- function(d) {        # each record by its fold's model
  vapply(seq_len(nrow(d)), function(i) {
    unname(predict(fits[[d$fold[i]]], d[i, ], type = "response"))
  }, numeric(1))
}
pts$pred <- predict_held_out(pts)
wf <- worst_fold(pts, vars = c("env1", "env2"))
# classes of distance from the training records; in each, the drop in AUC
# when one predictor is shuffled among the held-out records
d_km <- wf$points$dist_km
cls <- cut(d_km, unique(quantile(d_km, 0:4 / 4)), include.lowest = TRUE)
set.seed(1)
imp <- do.call(rbind, lapply(levels(cls), function(cl) {
  i <- which(cls == cl)
  base <- auc_score(pts$obs[i], pts$pred[i])
  do.call(rbind, lapply(c("env1", "env2"), function(v) {
    sh <- pts[i, ]
    sh[[v]] <- sample(sh[[v]])
    data.frame(variable = v, distance = median(d_km[i]),
               importance = base - auc_score(sh$obs, predict_held_out(sh)))
  }))
}))
wf <- worst_fold(pts, vars = c("env1", "env2"), importance = imp)
plot_worst_fold(wf, "importance")
```
