# How far into novel or poorly surveyed conditions does a model still work?

**In plain words.** A novelty map says where a projection leaves the
known conditions, but not whether that matters: some models still rank
sites well in fairly new conditions, others fail at once. A single AUC
does not tell either, because most evaluation points lie in familiar
conditions and hide what happens at the edge. `accuracy_by_novelty()`
sorts the evaluation points into classes from the best supported to the
most novel conditions, computes the accuracy in each class, and finds
the limit up to which the model works. It then maps the area on each
side of that limit, and keeps apart the places where the model fails
from the places where nobody can tell because there are too few records.

## Usage

``` r
accuracy_by_novelty(
  data,
  novelty,
  layer = NULL,
  higher = NULL,
  obs = "obs",
  pred = NULL,
  model = "model",
  taxon = NULL,
  breaks = 5,
  style = c("auto", "quantile", "equal"),
  metrics = c("AUC", "TSS", "sensitivity", "specificity", "Boyce"),
  limits = c(AUC = 0.7, TSS = 0.6),
  criteria = NULL,
  threshold = NULL,
  min_presence = 10,
  min_absence = 10,
  n_boot = 200,
  conf = 0.95,
  boot_blocks = NULL,
  novelty_values = NULL,
  data_type = c("background", "absence", "pseudo_absence"),
  rescale = TRUE,
  coords = NULL,
  points_crs = "EPSG:4326",
  n_summary = 1e+05,
  filename = "",
  overwrite = FALSE,
  seed = 1
)
```

## Arguments

- data:

  Evaluation points: a data.frame with the observations and predictions,
  best from cross-validation. For a novelty raster it also needs
  coordinates, or must come from
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md),
  which remembers the points it read.

- novelty:

  The measure that defines the classes: an
  [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)
  or
  [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md)
  result, a raster or file, the name of a column of `data`, or one value
  per row of `data`. With a raster or a result object the classes are
  also mapped.

- layer:

  Layer of `novelty`. Default: for
  [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)
  the first of `coverage`, `di` and `mop` that was computed, else the
  first layer.

- higher:

  What larger values mean: `"novel"` (e.g. a distance) or `"supported"`
  (e.g. survey coverage, number of records). Known for the layers of
  preENM; otherwise taken as `"novel"`, with a message.

- obs, pred:

  Columns with the observations (1 presence, 0 absence or background)
  and the predictions. Several names in `pred` are several models.
  Default of `pred`: the column `pred`, or all models of a table of
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md).

- model:

  Column that names the model, used when `data` has it.

- taxon:

  Optional column that names the taxon, for several taxa (one model
  each).

- breaks:

  Number of classes, or their boundaries in the units of `novelty`.

- style:

  Boundaries when `breaks` is a number: `"quantile"` (equal numbers of
  points), `"equal"` (equal width) or `"auto"`: equal width for
  `coverage` and `ignorance`, which have a fixed 0-1 scale, else
  quantiles.

- metrics:

  Metrics to compute: names, or a list of names and named functions(obs,
  pred).

- limits:

  Named limits of acceptable accuracy, e.g. `c(AUC = 0.7)`. For metrics
  where lower is better the limit is a maximum, for `bias` and the
  calibration metrics the largest distance from their ideal value.

- criteria:

  For your own metrics in `limits`: which direction is better, e.g.
  `c(omission = "min")` (`"max"`, `"min"`, `"zero"`, `"one"`).

- threshold:

  Threshold for `TSS`, `sensitivity` and `specificity`: one number, one
  per model or taxon, named, or the result of
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md).
  Default: the threshold that maximises TSS over all points of the
  model.

- min_presence, min_absence:

  Smallest numbers in a class to judge it.

- n_boot:

  Bootstrap replicates (0 = no intervals).

- conf:

  Confidence level.

- boot_blocks:

  For clustered points: a block size in km, or one block per row of
  `data`, resampled as a whole.

- novelty_values:

  Novelty of the points, one value per row of `data`, when it should not
  be read from the map in `novelty`, e.g. because the points date from
  another period.

- data_type:

  What the zeros are, for the printout; see
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md).

- rescale:

  Bring predictions on a 0-100 or 0-1000 scale to 0-1; see
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md).

- coords, points_crs:

  Coordinate columns and coordinate system of `data`.

- n_summary:

  Cells sampled for the shares of the area.

- filename, overwrite:

  Optional output file of the maps.

- seed:

  Seed of the bootstrap and the sample of cells.

## Value

An object of class `accuracy_by_novelty`:

- `classes`: per model or taxon and class, from the best supported to
  the most novel: the range of novelty, numbers of points, each metric
  with its interval, and `status_<metric>` for the metrics in `limits`;

- `limits`: per metric, `usable_to` (the novelty up to which the limit
  is met), the first class that fails and, for several taxa, the kind of
  `gap`;

- `change`: the change of each metric from the best supported to the
  most novel class that can be judged, with its interval;

- `taxa`: for several taxa, per class the mean and the numbers judged
  and failing;

- `raster`: `class`, and `status_<metric>` (1 works, 2 probably works, 3
  probably fails, 4 fails, 5 cannot be judged; one layer per model), or
  for several taxa `n_fail_<metric>` and `n_unjudged`;

- `area`: the share of the mapped area by status;

- `settings`.

## Details

Any measure of novelty or support can define the classes: the survey
`coverage`, the dissimilarity index, MOP or Shape of
[`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md),
the ignorance of
[`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md),
or a raster or column of your own (distance to the training records,
time since the last survey, ...). The limit found is a threshold derived
from the data, for this model and this measure, instead of a convention
such as the 95th percentile.

**What is computed in each class.**

- All metrics use the points of the class only. `TSS`, `sensitivity` and
  `specificity` use one threshold for all classes (`threshold`, by
  default the one that maximises TSS over all points), because a map is
  cut at one threshold. The maximum TSS of each class separately would
  hide a shift of the predictions.

- Other metrics can be added by name (`"MAE"`, `"bias"`, `"brier"`,
  `"calibration_slope"`, `"calibration_intercept"`, `"MAEbal"`,
  `"Boyce_smooth"`) or as your own functions.

- Intervals come from a stratified bootstrap of the points in the class,
  or of whole blocks (`boot_blocks`) when the points are clustered.

- A class with fewer than `min_presence` presences or `min_absence`
  absences or background points gets no value: it *cannot be judged*.

**How each class is graded.** For every metric in `limits`, the class
*works* or *fails* when the whole interval lies on one side of the
limit, and *probably works* or *probably fails* when only the estimate
does. The model is usable up to the last class that meets the limit
before the first one that does not. The default limits, AUC 0.7 and TSS
0.6, are conventions used by Bennion et al. (2027), not properties of
your data: with stricter or more lenient ones (0.8 and 0.7, or 0.6 and
0.5) their limits of coverage moved too. TSS at one fixed threshold is a
stricter test than the maximum TSS.

**Several taxa** (`taxon`). Each taxon is judged separately, and the
result counts, in every cell, for how many taxa the predictions fail and
for how many they cannot be judged: a map of where new surveys would
help most. Following Bennion et al. (2027), a *spatial* gap is where the
taxa fail on average, whichever they are; a *taxonomic* gap is a taxon
that already fails in conditions where the taxa on average still work.

**Status.** Adapted from Bennion et al. (2027), who compute AUC and TSS
in ten blocks of environmental coverage. Different here (preENM
choices): any measure of novelty and any metric; intervals and graded
verdicts; classes with too few records are set apart instead of scored
as 0; one threshold for all classes; and cells more novel than every
evaluation point are mapped as not judged. The minimum of 10 presences
and 10 absences per class is a preENM default, not from the literature.

**Assumptions and limits.**

- Use predictions for points that were **not** used to fit the model:
  cross-validation predictions, best from spatial or environmental folds
  ([`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md)),
  or independent data. For the training points every class looks better
  than it is. preENM cannot see the difference.

- Accuracy within a class also depends on how varied its conditions are:
  where presences and absences share nearly the same environment, a good
  model has a low AUC too (Lobo et al. 2008). Compare classes of similar
  width, and look at `sensitivity` and calibration beside AUC.

- Predictions pooled over folds come from several models; differences
  between the folds lower the pooled AUC a little.

- The limit describes conditions like those of the evaluation points. It
  says nothing about novelty beyond them, nor about another period in
  which the species may respond differently.

**What to vary.** The number of classes (`breaks`; fewer with few
presences), the measure of novelty, the `limits`, and the metric. A
limit that moves a lot between them is not firm.

[`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
asks a related question about a single model: which fold is worst, and
how error grows with the distance to the training data. Use
`accuracy_by_novelty()` for a limit, a map, or several models or taxa.

## References

Bennion, M., Lundquist, C., Stephenson, F., Kelly, M., Mills, S.,
Brough, T. (2027) Examining the predictive performance of species
distribution models in poorly sampled spaces to support communication of
uncertainty. *Ecological Modelling* 525, 111960.
[doi:10.1016/j.ecolmodel.2026.111960](https://doi.org/10.1016/j.ecolmodel.2026.111960)

Lobo, J.M., Jimenez-Valverde, A., Real, R. (2008) AUC: a misleading
measure of the performance of predictive distribution models. *Global
Ecology and Biogeography* 17, 145-151.
[doi:10.1111/j.1466-8238.2007.00358.x](https://doi.org/10.1111/j.1466-8238.2007.00358.x)

## See also

[`plot_accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/plot_accuracy_by_novelty.md),
[`write_accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/write_accuracy_by_novelty.md),
[`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md),
[`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md),
[`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md),
[`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md),
[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)

## Examples

``` r
# held-out predictions of a model that works up to a novelty of 0.5
set.seed(1)
d <- data.frame(obs = rbinom(1500, 1, 0.3), novelty = runif(1500))
d$pred <- plogis(ifelse(d$novelty < 0.5, 2.5, 0) * (d$obs - 0.5) +
                   rnorm(1500))
a <- accuracy_by_novelty(d, "novelty", n_boot = 100)
a
#> Accuracy by class of novelty: 1500 evaluation points in 5 classes, from the best supported to the most novel
#> 
#> IN SHORT
#> - AUC (limit 0.7): the limit is met at a novelty of 0.586 or less. The
#>   first class that misses it is 0.59 to 0.8: 0.49 (95% interval 0.42 to
#>   0.55), fails.
#> - TSS (limit 0.6): the limit is met at a novelty of 0.387 or less. The
#>   first class that misses it is 0.39 to 0.59: 0.39 (95% interval 0.29 to
#>   0.50), fails.
#> - from the best supported to the most novel class judged, AUC changes by
#>   -0.42 (95% interval -0.50 to -0.35).
#> - This holds for points that were not used to fit the model. If these are
#>   its training points, every class looks better than it is.
#> 
#> Classes:
#>            label n_presence n_absence   AUC   TSS sensitivity specificity
#>  0.00057 to 0.18         82       218 0.944 0.716       0.854       0.862
#>     0.18 to 0.39         83       217 0.952 0.754       0.855       0.899
#>     0.39 to 0.59         92       208 0.759 0.390       0.674       0.716
#>      0.59 to 0.8         96       204 0.494 0.026       0.531       0.495
#>         0.8 to 1         96       204 0.521 0.029       0.500       0.529
#>   Boyce by_AUC by_TSS
#>   0.976  works  works
#>   0.983  works  works
#>   0.941  works  fails
#>  -0.279  fails  fails
#>   0.297  fails  fails
#> 
#> Data: presences against background points. AUC measures how well the models
#> separate presences from the background; MAE, bias, the specificity in TSS and
#> the calibration metrics treat background points as absences, so they compare
#> models evaluated on the same background, not absolute errors of occurrence
#> probability. Classes: equal numbers of points; larger novelty = more novel.
#> TSS, sensitivity and specificity at one threshold in all classes (0.497, the
#> maxTSS of all points). Works / fails: the whole 95% interval on one side of
#> the limit; probably: only the estimate. The limits are conventions (AUC 0.7
#> and TSS 0.6: Bennion et al. 2027). At least 10 presences and 10 absences per
#> class (preENM default, not from the literature).
plot_accuracy_by_novelty(a)


# classes of survey coverage, with a map
sim <- simulate_enm_data(seed = 1)
sites <- terra::spatSample(sim$env, 400, na.rm = TRUE, xy = TRUE)
sites <- sites[sites$x < 19, c("x", "y")]          # only the west surveyed
ex <- extrapolation_risk(sim$env, sim$env, survey = sites, n_ref = 1000)
tab <- extract_predictions(sim$models["GLM"], sim$presence, sim$absence)
a2 <- accuracy_by_novelty(tab, ex, pred = "GLM", breaks = 4, n_boot = 100)
a2
#> Accuracy by class of coverage: 400 evaluation points in 4 classes, from the best supported to the most novel
#> 
#> IN SHORT
#> - AUC (limit 0.7): the limit is met in every class that can be judged, the
#>   most novel of them 0 to 0.25 (0.97).
#> - TSS (limit 0.6): the limit is met in every class that can be judged, the
#>   most novel of them 0 to 0.25 (0.85).
#> - from the best supported to the most novel class judged, AUC changes by
#>   -0.02 (95% interval -0.05 to 0.01): no clear change with novelty.
#> - classes that cannot be judged: 0.75 to 1 (no points); 0.25 to 0.5 (11
#>   presences, 5 absences). The accuracy there is unknown, which is not the
#>   same as poor.
#> - Mapped area, by AUC: 90% works, 10% cannot be judged.
#> - Mapped area, by TSS: 90% works, 10% cannot be judged.
#> - This holds for points that were not used to fit the model. If these are
#>   its training points, every class looks better than it is.
#> 
#> Classes:
#>        label n_presence n_absence   AUC   TSS sensitivity specificity Boyce
#>    0.75 to 1          0         0    NA    NA          NA          NA    NA
#>  0.5 to 0.75         47       189 0.988 0.905       0.957       0.947 0.966
#>  0.25 to 0.5         11         5    NA    NA          NA          NA    NA
#>    0 to 0.25         42       106 0.968 0.849       0.952       0.896 0.836
#>            by_AUC           by_TSS
#>  cannot be judged cannot be judged
#>             works            works
#>  cannot be judged cannot be judged
#>             works            works
#> 
#> Data: presences against background points. AUC measures how well the models
#> separate presences from the background; MAE, bias, the specificity in TSS and
#> the calibration metrics treat background points as absences, so they compare
#> models evaluated on the same background, not absolute errors of occurrence
#> probability. Classes: equal width; larger coverage = better supported. TSS,
#> sensitivity and specificity at one threshold in all classes (0.802, the
#> maxTSS of all points). Works / fails: the whole 95% interval on one side of
#> the limit; probably: only the estimate. The limits are conventions (AUC 0.7
#> and TSS 0.6: Bennion et al. 2027). At least 10 presences and 10 absences per
#> class (preENM default, not from the literature).
plot_accuracy_by_novelty(a2, "map")

# keep the predictions where the AUC limit is met
ok <- terra::ifel(a2$raster$status_AUC <= 2, sim$models[["GLM"]], NA)
```
