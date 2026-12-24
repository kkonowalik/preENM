# Recalibrate predictions to the observed frequency of occurrence

[`calibration_curve()`](https://kkonowalik.github.io/preENM/reference/calibration_curve.md)
shows whether predictions match the observed frequency of occurrence;
`recalibrate()` repairs a mismatch. It fits a mapping from the predicted
value to the observed frequency on held-out records (observations and
predictions, from any software) and applies it to a prediction raster or
a vector. Both methods are model-free: they use only pairs of
observation and prediction, as in ENMTools through CalibratR (Kass et
al. 2025; Schwarz & Heider 2019).

## Usage

``` r
recalibrate(
  obs,
  pred,
  newdata = NULL,
  method = c("isotonic", "platt"),
  folds = NULL,
  bins = 10,
  binning = c("width", "count"),
  filename = "",
  overwrite = FALSE,
  rescale = TRUE
)

# S3 method for class 'recalibration'
predict(object, newdata, rescale = TRUE, ...)
```

## Arguments

- obs:

  Observations of the held-out records (1 presence, 0 absence or
  background).

- pred:

  Predictions at those records (0-1).

- newdata:

  Predictions to recalibrate: a
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  (or a path, or the result of
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md))
  or a numeric vector. `NULL` recalibrates nothing and returns the
  mapping.

- method:

  `"isotonic"` or `"platt"`.

- folds:

  Optional fold of each held-out record, for cross-validated
  recalibration.

- bins, binning:

  Bins of
  [`calibration_curve()`](https://kkonowalik.github.io/preENM/reference/calibration_curve.md)
  for the metrics.

- filename:

  Optional GeoTIFF for a recalibrated raster.

- overwrite:

  Overwrite `filename`.

- rescale:

  Bring the predictions to the 0-1 scale (`TRUE`, `FALSE` or the scale
  as a number, e.g. 1000), with one scale for `pred` and `newdata`,
  which come from the same model. When `pred` is already on 0-1 and
  `newdata` is not (a raw map), only `newdata` is divided.
  [`predict()`](https://rdrr.io/r/stats/predict.html) reads new data on
  the scale the mapping was fitted on. See *Prediction scales* in
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md).

- object:

  A `recalibration` object.

- ...:

  Not used.

## Value

An object of class `recalibration`: `predictions` (the recalibrated
`newdata`), `mapping` (the fitted mapping: for isotonic the knots `x`
and `y` of the step function, for Platt the coefficients), `before` and
`after`
([`calibration_curve()`](https://kkonowalik.github.io/preENM/reference/calibration_curve.md)
results on the held-out records; `after` out-of-fold with `folds`),
`auc` (before and after), `withheld` (the observations, predictions and
recalibrated values) and `settings`. `predict(x, newdata)` applies the
mapping to another projection. See
[`plot_recalibrate()`](https://kkonowalik.github.io/preENM/reference/plot_recalibrate.md).

## Details

- `"isotonic"` (default): isotonic regression (Zadrozny & Elkan 2002),
  the monotone step function closest to the observations (pool adjacent
  violators, on the distinct predicted values; new values between two of
  them are interpolated linearly); no assumption about the shape of the
  miscalibration, but it needs enough records (several hundred).

- `"platt"`: logistic rescaling in the manner of Platt (1999), a
  logistic regression of the observations on the logit of the
  predictions, i.e. a recalibration of the calibration slope and
  intercept; smooth and stable with few records, but only for
  miscalibration of that shape. Niculescu-Mizil & Caruana (2005) compare
  the two.

**In plain words.** A model may rank places well yet put the wrong
numbers on them. Suppose that, among held-out survey sites the model
gave about 0.8, the species was found at only 4 in 10, and among sites
it gave about 0.2, at 1 in 10. Recalibration learns this translation
("0.8 means 0.4, 0.2 means 0.1") from the held-out records and rewrites
the map with it: a cell that showed 0.8 now shows 0.4. Which places rank
highest does not change; only the numbers do. This matters when the
number itself is used: an expected number of occupied sites (the sum of
the probabilities), a threshold such as "probability at least 0.5", or a
probability combined with others (detection, cost, risk) or compared
across species. It does not matter for ranking areas, or for a threshold
chosen on the same predictions (e.g. maximum TSS), which moves with the
numbers. It gives probabilities of occurrence only when the held-out
records are presences and true absences from a representative survey
(see below).

**Held-out records.** Fit the mapping on records not used to fit the
model (an independent sample, or the held-out folds of
cross-validation), and apply it to other predictions: fitting and
applying on the same records is refused. With `folds`, the mapping is
fitted by cross-validation: each fold is recalibrated by the mapping of
the other folds, so the calibration reported after recalibration is
out-of-fold, not optimistic; the mapping applied to `newdata` is then
fitted on all records. Without `folds`, the "after" calibration is
measured on the records the mapping was fitted on, which flatters it.

**What it changes.** Recalibration changes calibration and leaves
discrimination essentially unchanged by construction: a monotone mapping
keeps the order of the predictions (Platt exactly, isotonic up to ties),
so AUC is not the measure of whether it worked. The calibration slope
and intercept and the reliability term of the Brier score are.

**Presence-background data.** With background points instead of
absences, the observed frequency is not an absolute probability of
occurrence: recalibration aligns the predictions with the share of
presences among the records supplied, which depends on how many
background points there are, and it inherits the sampling bias of those
records. If the held-out data are biased, the recalibration transfers
the bias. Recalibrate to absolute probabilities only with
presence-absence data from a representative design.

**Status and what to vary.** Established methods (Platt 1999; Zadrozny &
Elkan 2002); preENM applies them to prediction rasters. Compare the two
methods, and the folds.

## References

Platt, J.C. (1999) Probabilistic outputs for support vector machines and
comparisons to regularized likelihood methods. In: Smola, A.J.,
Bartlett, P., Schoelkopf, B., Schuurmans, D. (eds.) *Advances in Large
Margin Classifiers*. MIT Press, Cambridge, 61-74.

Zadrozny, B., Elkan, C. (2002) Transforming classifier scores into
accurate multiclass probability estimates. *Proceedings of the 8th ACM
SIGKDD International Conference on Knowledge Discovery and Data Mining*,
694-699.
[doi:10.1145/775047.775151](https://doi.org/10.1145/775047.775151)

Niculescu-Mizil, A., Caruana, R. (2005) Predicting good probabilities
with supervised learning. *Proceedings of the 22nd International
Conference on Machine Learning*, 625-632.
[doi:10.1145/1102351.1102430](https://doi.org/10.1145/1102351.1102430)

Schwarz, J., Heider, D. (2019) GUESS: projecting machine learning scores
to well-calibrated probability estimates for clinical decision-making.
*Bioinformatics* 35, 2458-2465.
[doi:10.1093/bioinformatics/bty984](https://doi.org/10.1093/bioinformatics/bty984)

Kass, J.M., Smith, A.B., Warren, D.L., et al. (2025) Achieving higher
standards in species distribution modeling by leveraging the diversity
of available software. *Ecography* 2025, e07346.
[doi:10.1111/ecog.07346](https://doi.org/10.1111/ecog.07346)

## See also

[`calibration_curve()`](https://kkonowalik.github.io/preENM/reference/calibration_curve.md),
[`brier_decompose()`](https://kkonowalik.github.io/preENM/reference/brier_decompose.md),
[`plot_recalibrate()`](https://kkonowalik.github.io/preENM/reference/plot_recalibrate.md)

## Examples

``` r
set.seed(1)
p <- runif(2000)                       # well-calibrated suitability
y <- rbinom(2000, 1, p)
q <- p^3                               # a model that predicts too low
i <- 1:1000                            # held-out records
rc <- recalibrate(y[i], q[i], newdata = q[-i])
rc
#> Recalibration (isotonic) fitted on 1000 held-out records
#> 
#> IN SHORT
#> - Calibration slope 0.571 -> 1.00 (1 = calibrated), intercept 2.093 -> 0.00
#>   (0 = calibrated); reliability term of the Brier score 0.071 -> 0.00
#>   (lower is better).
#> - These are measured on the records the mapping was fitted on, so the
#>   improvement is optimistic: give `folds` for an out-of-fold estimate.
#> - AUC 0.836 -> 0.843: recalibration keeps the order of the predictions (up
#>   to ties), and AUC does not show whether it worked.
#> - With background points instead of absences, the observed frequency is the
#>   share of presences among the records supplied, not a probability of
#>   occurrence: the recalibration inherits their sampling bias.
#> - Recalibrated: 1000 predictions (x$predictions); predict(x, newdata)
#>   applies the mapping to another projection.
plot_recalibrate(rc)

# cross-validated, and applied to a raster
sim <- simulate_enm_data(seed = 1)
rr <- recalibrate(y[i], q[i], newdata = sim$models[[1]],
                  folds = rep(1:5, 200))
rr$predictions
#> class       : SpatRaster
#> size        : 60, 80, 1  (nrow, ncol, nlyr)
#> resolution  : 0.125, 0.1  (x, y)
#> extent      : 14, 24, 49, 55  (xmin, xmax, ymin, ymax)
#> coord. ref. : lon/lat WGS 84 (EPSG:4326)
#> source(s)   : memory
#> name        : Maxent_LQ_recalibrated
#> min value   :               0.055556
#> max value   :                      1
predict(rr, c(0.1, 0.5, 0.9))
#> [1] 0.4166667 0.8316832 1.0000000
```
