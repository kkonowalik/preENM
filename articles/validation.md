# Validation

Cross-validation designs, fold audits, fossil (temporal) validation and
tests against sampling bias.

## 19. Cross-validation and temporal validation: the full workflow

A typical workflow for choosing the algorithms of an ensemble, building
it and mapping it. Steps 1, 3 and 4 are explained in 19.1 to 19.5 below;
the selection, the ensemble and the thresholds in sections 17, 21 and
22.

1.  **Spatial folds.**
    [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md)
    splits the study area into square blocks and assigns them to folds
    with balanced numbers of presences and background points.
    `suggest_block_size(env)` gives the median range of spatial
    autocorrelation of the predictors; with `points` it adds the scale
    over which the records are more clustered than random points (or,
    with `value`, the range of your model’s residuals at the records),
    and with `transfer_km` the distance you mean to transfer the model
    over, and suggests the largest of these.
    [`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md)
    clusters the records in environmental space instead, to test
    transfer to new conditions. **Audit the folds** with
    [`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md)
    (see [19.1 Auditing the
    folds](#auditing-the-folds-leakage-separation-and-spatial-sorting-bias)
    below).
2.  **Fit models** on all folds but one, for each algorithm, fold and,
    optionally, several background sets. Predict on the held-out fold.
3.  **Held-out metrics.**
    [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
    computes AUC, MAE, bias, TSS and the Boyce index per run and
    summarises them per algorithm (and, given the coordinates, audits
    the folds). It also shows whether background sets or folds cause
    more variation, and AUC per fold.
    [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
    then says where the model fails and what accompanies the failure
    (see [19.3 Where does the model
    fail?](#where-does-the-model-fail-the-worst-fold-and-error-against-distance)
    below), and
    [`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
    whether it still works in new conditions (see
    [19.4](#does-the-model-still-work-in-novel-conditions-accuracy-by-novelty)
    below).
4.  **Temporal validation** (optional).
    [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md)
    checks hindcasts against fossil records (see [19.5 Fossil (temporal)
    validation](#fossil-temporal-validation) below).
5.  **Selection.**
    [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md)
    keeps every algorithm that reaches conventional minimum values
    (default AUC \>= 0.8, TSS \>= 0.6; widely used conventions rather
    than validated limits, so make them stricter or change them with
    `min_metrics` to suit the study), only the Pareto front, or both
    (`rule = "both"`). For an ensemble the minimum values are usually
    the better rule: the Pareto front finds the best *single* models,
    and a model can reach it through one criterion alone, e.g. the best
    present-day fit with weak hindcasts. How the Pareto front and the
    ranking work is explained in [section
    17.5](https://kkonowalik.github.io/preENM/articles/evaluation.html#how-the-selection-works)
    above.
6.  **Plots.** `plot(sel)` draws the full view and a zoom on the best
    models;
    [`plot_models()`](https://kkonowalik.github.io/preENM/reference/plot_models.md)
    draws any two or three metrics, static or interactive (see [section
    17.6](https://kkonowalik.github.io/preENM/articles/evaluation.html#plotting-any-metrics-zoom-and-3-d)
    above).
7.  **Ensemble.**
    [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
    combines the prediction rasters of the selected models and maps
    where they disagree (see [section
    21](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#ensembles-and-disagreement)
    below).
8.  **Binary map** (optional).
    [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
    gives the threshold of the ensemble (or any prediction) under
    several rules, and
    [`threshold_agreement()`](https://kkonowalik.github.io/preENM/reference/threshold_agreement.md)
    the cells on which they agree (see [section
    22](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#thresholds-how-much-does-the-mapped-range-depend-on-the-rule)
    below).

A complete example you can run with the simulated data. It compares
three GLMs on 4 spatial folds and 2 background sets:

``` r

library(preENM)
sim <- simulate_enm_data(seed = 1, n_presence = 150, n_absence = 600)
pts <- rbind(cbind(sim$presence, occ = 1, set = 0),                  # presences
             cbind(sim$absence, occ = 0, set = rep(1:2, each = 300))) # 2 background sets
pts$fold <- spatial_folds(pts, k = 4, block_size = 100, occ = pts$occ, seed = 1)
pts <- cbind(pts, terra::extract(sim$env, pts[c("lon", "lat")], ID = FALSE))

formulas <- list(GLM_quadratic = occ ~ env1 + I(env1^2) + env2 + I(env2^2),
                 GLM_linear    = occ ~ env1 + env2,
                 GLM_env2_only = occ ~ env2 + I(env2^2))
holdout <- list()
for (s in 1:2) for (f in 1:4) for (a in names(formulas)) {
  d <- pts[pts$set %in% c(0, s), ]              # presences + background set s
  fit <- glm(formulas[[a]], binomial, data = d[d$fold != f, ])
  test <- d[d$fold == f, ]
  holdout[[length(holdout) + 1]] <- data.frame(
    model = a, set = s, fold = f, obs = test$occ,
    pred = predict(fit, test, type = "response"))
}
cv <- evaluate_cv(do.call(rbind, holdout), set = "set")
cv
sel <- select_models(cv, min_metrics = c(AUC = 0.8, TSS = 0.6))
sel
plot_selection(sel)                       # AUC vs MAE
plot_selection(sel, x_metric = "TSS")     # AUC vs TSS
plot(sel)                                 # full view + zoom on the best models
```

![Selection example](../reference/figures/selection_example.png)

Selection example

The input to
[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
is a simple long table: one row per held-out point and run, with columns
`model`, `fold`, `obs` (1/0), `pred` and, optionally, `set`. Any
modelling software’s output can be put in this form. With biomod2,
[`biomod2_cv()`](https://kkonowalik.github.io/preENM/reference/biomod2_cv.md)
makes it from the fitted models and the result of
[`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md)
(see [preENM with
biomod2](https://kkonowalik.github.io/preENM/articles/biomod2.html#held-out-scores-of-the-runs)).

### 19.1 Auditing the folds: leakage, separation and spatial sorting bias

Cross-validation tests a model on data it has not seen, but data
leakage, information about the test data reaching the model during
training, inflates the reported performance and is widespread in
ecological machine learning (Stock et al. 2023, *Nature Ecology &
Evolution* 7, 1743-1745).
[`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md)
checks a fold assignment, each fold against the rest:

``` r

a <- fold_report(pts, pts$fold, occ = pts$occ, env = sim$env,
                 block_size = 100)
a                                        # leakage? which folds?
plot_folds(a, file = "folds.pdf")        # map, leaking records crossed
```

![Folds with three duplicated records split between
folds](../reference/figures/folds.png)

Folds with three duplicated records split between folds

- **Leakage**: records with the same coordinates, or in the same raster
  cell, in more than one fold. The model has seen the same place and
  predictor values in training, so the metrics of those folds are
  inflated; keep one record per cell
  ([`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md))
  before making folds.
- **Spatial separation**: the distance from each test record to the
  nearest training record, against the block size and against the
  distance between neighbouring records. Folds whose test records are as
  close to training records as records are to each other behave like
  random cross-validation, and spatial autocorrelation makes their
  metrics optimistic (Yoo and Koo 2025, *Cartography and Geographic
  Information Science* 52, 596-609; Koldasbayeva and Zaytsev 2025,
  *Ecological Informatics* 92, 103521).
- **Environmental separation** (with `env`): the overlap of each
  predictor’s distribution between training and testing records, and the
  share of test records outside the training range (extrapolation).
- **Spatial sorting bias** (with `occ`): see below.
- **Time** (with `time`, e.g. the year of each record): the share of
  training records later than the test records. A model to be projected
  forward in time should be tested on records later than those it was
  trained on (folds ordered in time; Koldasbayeva and Zaytsev 2025). For
  a model of one period this does not matter, so it is reported, not
  called leakage.
- **Suspect predictors** (with `env`): layers named like coordinates or
  time (`lon`, `lat`, `x`, `y`, `year`, `doy`, …), which let a model
  learn where and when records were made rather than the response to the
  environment (Stock et al. 2023, Table 1). Only the names are checked.

Give
[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
the coordinate columns and it audits the folds itself, prints the audit
with the metrics and **warns when leakage is found**:

``` r

cv <- evaluate_cv(holdout_with_coordinates, set = "set",
                  coords = c("lon", "lat"), env = sim$env, block_size = 100)
```

**Environmental folds.** `environmental_folds(pts, env, k = 4)` places
the records in the environmental space of
[`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)
(a PCA of the standardised predictors) and clusters them by k-means;
each cluster is a fold. Folds differ in size, and a fold may have no
presences (a warning says so).

**Spatial sorting bias.** Test presences usually lie closer to the
training presences than test background points do, so a model scores
well by predicting high values near known records (Hijmans 2012,
*Ecology* 93, 679-688).
[`spatial_sorting_bias()`](https://kkonowalik.github.io/preENM/reference/spatial_sorting_bias.md)
gives SSB = Dp / Da, the mean distance from test presences to the
nearest training presence divided by that from test background points: 1
= no bias, near 0 = extreme. It also returns a distance-matched sample
(pairwise distance sampling): each test presence is paired with the
background point at the most similar distance from the training
presences, and evaluating on that sample removes the bias.

``` r

test <- pts[pts$fold == 1, ]
train <- pts[pts$fold != 1 & pts$occ == 1, ]
s <- spatial_sorting_bias(test[test$occ == 1, ], test[test$occ == 0, ],
                          train, seed = 1)
s                                         # SSB, matched sample
p <- test[test$occ == 1, ][s$presence_index, ]
b <- test[test$occ == 0, ][s$background_index, ]   # evaluate on p and b
```

### 19.2 Other fold designs, and how much they change the result

Spatial blocks test transfer between nearby areas. Other questions need
other folds (Roberts et al. 2017, *Ecography* 40, 913-929):

| Design | Function | Tests |
|----|----|----|
| Spatial blocks, boundaries shifted | `spatial_folds(shift = TRUE, seed = )` | whether the result depends on where the blocks fall |
| Buffered blocks | `buffer_exclusion(points, fold, buffer_km)` | transfer at least `buffer_km` from any training point (drop the marked training points) |
| Environmental folds | [`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md) | transfer to new conditions |
| Leave one group out | `group_folds(region)` | transfer between regions, populations, lineages, cytotypes |
| Temporal blocks | `temporal_folds(year, k)` | prediction forward in time |

[`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md)
takes the
[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
results of the same models under several designs and says how much the
metric and the ranking change, and whether the best model stays the
same.
[`geographic_null()`](https://kkonowalik.github.io/preENM/reference/geographic_null.md)
gives the AUC of predicting by distance to the nearest training presence
alone (Hijmans 2012): models must beat it, and a high value means the
folds reward closeness to known records.

``` r

cs <- cv_sensitivity(random = cv_random, blocks = cv_blocks,
                     buffered = cv_buffered, regions = cv_regions)
cs                                     # does the best model depend on the design?
plot_cv_sensitivity(cs)
geographic_null(pts, pts$fold, pts$occ, cv = cv_blocks)
```

![AUC of the same models under four cross-validation
designs](../reference/figures/cv_sensitivity.png)

AUC of the same models under four cross-validation designs

### 19.3 Where does the model fail? The worst fold and error against distance

Mean cross-validated metrics can hide where a model fails; for transfer,
the held-out group that performs worst, and its conditions, can matter
more (Kass et al. 2025, *Ecography* 2025, e07346).
[`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
takes the held-out predictions in the long form of
[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md),
with coordinates and the predictor values (`env` or `vars`), and audits
the folds:

1.  **Discrimination and calibration per fold**, side by side (AUC, TSS,
    Boyce; calibration slope and intercept, Brier score; MAE), and the
    worst fold under each: a fold can rank presences well and still be
    badly calibrated. When whole regions were held out, discrimination
    fell consistently while calibration changed from region to region
    and needed far more local data to recover (Portes et al. 2026,
    *Spatial Statistics* 74, 101009).
2.  **The worst fold** under `metric`, its gap from the mean and from
    the best fold, and whether failure is concentrated in it (at least
    two standard deviations of the other folds beyond their mean; a
    preENM default) or spread across the folds, which says more about
    the model than about particular conditions.
3.  **What distinguishes it**: for each predictor, Cohen’s d between the
    fold and the training folds, its direction, and the share of the
    fold’s records beyond the training range; distinctive from \|d\| =
    0.5 (Cohen’s medium effect). Its size, extent and distance from the
    training records, and whether it is also the most separated fold.
4.  **Error against distance** (Brenning 2022, *International Journal of
    Geographical Information Science* 37, 584-606): AUC, MAE and the
    calibration slope in classes of the distance from each held-out
    record to the nearest training record, in geographical and
    environmental space; with an importance table computed in your
    software at several prediction distances, the importance profile
    over the same distance.
5.  **Errors by stratum** (optional): per class of an external
    categorical layer (vegetation, biome, substrate, management unit),
    inside and outside the area of applicability of
    [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)
    (see
    [14](https://kkonowalik.github.io/preENM/articles/design-checks.html#mapping-where-a-projection-extrapolates)).
    Error concentrated in one stratum inside the applicability domain is
    invisible to pooled metrics (Chen et al. 2026). The strata are
    candidate failure partitions you supply, not validated ecological
    regimes: preENM reports the partition, it does not certify it.

``` r

cvd$fold <- folds                       # held-out predictions, as for evaluate_cv()
wf <- worst_fold(cvd, metric = "AUC", env = env_m,
                 strata = vegetation_map, aoa = ex)   # extrapolation_risk(..., training = )
wf                                      # IN SHORT: where it fails, and with what
plot_worst_fold(wf, "profile")          # error against distance
plot_worst_fold(wf, "effects")          # what distinguishes the worst fold
plot_folds(fold_report(pts, folds), highlight = wf)
```

The importance profile needs your models, since preENM fits none: in
each class of distance from the training records, shuffle one predictor
among the held-out records, predict them again with the model of their
fold, and record the drop in AUC (permutation importance at a prediction
distance, as in Brenning 2022). `wf$points$dist_km` gives each record’s
distance, in the order of `data`:

``` r

d_km <- wf$points$dist_km
cls <- cut(d_km, unique(quantile(d_km, 0:4 / 4)), include.lowest = TRUE)
imp <- do.call(rbind, lapply(levels(cls), function(cl) {
  i <- which(cls == cl)
  base <- auc_score(cvd$obs[i], cvd$pred[i])
  do.call(rbind, lapply(c("bio1", "bio12"), function(v) {
    shuffled <- cvd[i, ]
    shuffled[[v]] <- sample(shuffled[[v]])
    p <- predict_held_out(shuffled)      # your models: each record by the
                                         # model fitted without its fold
    data.frame(variable = v, distance = median(d_km[i]),
               importance = base - auc_score(shuffled$obs, p))
  }))
}))
wf <- worst_fold(cvd, env = env_m, importance = imp)
plot_worst_fold(wf, "importance")        # importance over distance
```

[`?worst_fold`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
has a complete example with one GLM per fold.

![AUC and MAE against the distance from the training records, geographic
and environmental](../reference/figures/worst_fold_profile.png)

AUC and MAE against the distance from the training records, geographic
and environmental

A poor fold is not a diagnosis. Spatial and environmental blocking can
themselves force extrapolation (Roberts et al. 2017), so a poor fold may
test a harder transfer than the model will face rather than expose a
defective model. The audit reports the conditions that accompany poor
performance, not their cause, and the most separated fold is not
necessarily the most informative one.

### 19.4 Does the model still work in novel conditions? Accuracy by novelty

[`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)
([section
14](https://kkonowalik.github.io/preENM/articles/design-checks.html#mapping-where-a-projection-extrapolates))
says where the conditions are new, not whether the model fails there. If
you have evaluation points across the gradient of novelty, you can
measure it. Bennion et al. (2027, *Ecological Modelling* 525, 111960)
compared AUC and TSS between classes of environmental coverage for 207
genera of marine invertebrates and 235 species of fish, and mapped where
the models were still acceptable.
[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
does this for any model and any measure of novelty:

``` r

# cvd: held-out predictions with coordinates, obs and pred
# ex:  extrapolation_risk(..., survey = all_survey_sites)
a <- accuracy_by_novelty(cvd, ex)             # classes of coverage, or `layer =`
a                                             # IN SHORT: up to where does it work?
plot_accuracy_by_novelty(a)                   # each metric over the classes
plot_accuracy_by_novelty(a, "map")            # where the model works or fails
write_accuracy_by_novelty(a, "accuracy_by_novelty")

# keep the predictions only where the AUC limit is met
kept <- terra::ifel(a$raster$status_AUC <= 2, prediction, NA)
```

![Accuracy of one model in classes of environmental
coverage](../reference/figures/accuracy_novelty.png)

Accuracy of one model in classes of environmental coverage

The novelty can be any layer in which larger means more novel (`nt1`,
`nt2`, `mop`, `di`, `shape`), or better supported (`coverage`, `lpd`),
or a column of the table, e.g. the distance to the nearest record.
Instead of `cvd`, the table of
[`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
can be given as it is: it remembers its points, and each of its models
is judged. Metrics are those of
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md):
discrimination (AUC, TSS, sensitivity, specificity, MCC, F), the Boyce
index for presence-background data, errors (MAE, bias) and calibration,
or a function of your own; give limits for those you want to judge.

It goes further than the paper in four ways:

- **Uncertainty.** Every value has a bootstrap interval, by spatial
  block with `boot_blocks`. A class *works* or *fails* only when the
  whole interval is on one side of the limit; otherwise it *probably*
  does.
- **Too few points is a result.** A class with fewer than 10 presences
  or 10 absences *cannot be judged* (preENM default, not from the
  literature). It is never counted as failing or as working.
- **One threshold for all classes.** TSS, sensitivity and specificity
  use the threshold of all points, as the final map does. The best
  threshold of each class would hide a model that is miscalibrated in
  new conditions.
- **Which way it fails.** Sensitivity and specificity by class tell
  whether the model misses presences or predicts too many of them.

The limits (AUC 0.7, TSS 0.6) are those of Bennion et al. (2027) and are
conventions. AUC also rises when the background is easier to tell apart
(Lobo et al. 2008, *Global Ecology and Biogeography* 17, 145-151), so
compare classes with several metrics. Use predictions for points the
model has not seen: at its training points every class looks too good.

**Several species.** With `taxon`, each species gets its own classes and
limits. The printout names the species that fail where the others still
work (gaps in knowledge about that species) and the conditions where
most fail (gaps for the whole group), and the map counts, cell by cell,
the species below the limit and those with too few records to judge, as
a guide to where new surveys would help most:

``` r

g <- accuracy_by_novelty(all_species, ex, taxon = "species",
                         limits = c(AUC = 0.7))
g                                             # gaps by species and by class
plot_accuracy_by_novelty(g, "map")            # number of species per cell
```

![Number of species below the AUC limit, and with too few records to
judge](../reference/figures/accuracy_novelty_taxa.png)

Number of species below the AUC limit, and with too few records to judge

### 19.5 Fossil (temporal) validation

Hindcasts can be tested against dated records, such as fossils or
pollen. Records have no true absences, so each record is compared with
background cells *of the same time slice*. Its score is the proportion
of those cells with lower predicted suitability (0.5 = random, 1 =
perfect). A record spanning several slices, e.g. a 1000-year bin matched
to ten 100-year TraCE21k slices, gets its mean score. The mean over
records is a “fossil AUC”.

``` r

# sites: one row per record x time slice x model (x run), with the prediction
#        under that slice's climate, e.g. columns record, slice, model, run,
#        period, novel, pred
# bg:    the same for background cells (same cells in every slice): slice,
#        model, run, pred
fos <- temporal_validation(
  sites, bg, run = "run", period = "period", novel = "novel",
  combine = list(deep = c("Lateglacial", "Glacial")),  # the periods that matter
  thresholds = thr,       # optional: 10% presence threshold per model and run
  prefix = "fossil")
all <- merge(cv, fos, by = "model")
sel <- select_models(all,
                     min_metrics = c(AUC = 0.8, TSS = 0.6, fossil_AUC_deep = 0.7),
                     max_metrics = c(MAEbal = 0.3),   # calibration, too
                     criteria = c(AUC = "max", MAEbal = "min", fossil_AUC_deep = "max"),
                     tol = 0.01)
plot_selection(sel, x_metric = "AUC", y_metric = "fossil_AUC_deep")
```

Call
[`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md)
**once for all models** (the `model` column; `thresholds` as a table
with `model`, `run`, `threshold`), not once per model: the per-record
scores (`attr(fos, "records")`) then cover every model, and the
bootstrap below can compare them.

`max_metrics` sets upper limits for “lower is better” metrics. A rule
with minimum values for discrimination (AUC, TSS) and a maximum for
calibration (MAEbal) keeps models that rank sites well *and* predict
sensible values; a model with good AUC but values shifted upwards
everywhere (high MAEbal, positive bias) would otherwise pass. **Criteria
are only enforced through required values**: `criteria` decides the
Pareto front and the ranking, not which models pass. When a selected
model is far worse than the other selected models on a criterion without
a required value, the printout says so and suggests the limit to add:

      Note: MAXNET is selected but its MAEbal (0.332) is far higher than the other
      selected models (0.196-0.236), and MAEbal has no required value. To require
      one, add max_metrics = c(MAEbal = ...).

**Are the differences real? Record bootstrap.** With a few hundred
fossil records, gaps of a few hundredths may be noise. `n_boot`
resamples the records, scoring the **same resampled records for every
model** (a paired comparison):

``` r

fos <- temporal_validation(sites, bg, run = "run", period = "period",
                           combine = list(deep = c("Lateglacial", "Glacial")),
                           prefix = "fossil", n_boot = 2000, seed = 1,
                           compare = "fossil_AUC_deep", margin = 0.02)
fos[c("model", "fossil_AUC_deep", "fossil_AUC_deep_lower",
      "fossil_AUC_deep_upper", "fossil_AUC_deep_diff",
      "fossil_AUC_deep_diff_lower", "fossil_AUC_deep_p_best",
      "fossil_AUC_deep_worse")]
```

Every metric gets a percentile interval (`_lower`, `_upper`). For the
`compare` metric you also get the gap to the best model with its paired
interval (`_diff`, `_diff_lower`, `_diff_upper`), the share of resamples
in which each model is the best (`_p_best`) or is beaten by the best
(`_p_worse`), and `_worse`: the gap exceeds `margin` with 95%
confidence. Because records that are hard for one model are usually hard
for all, even small gaps are often consistent; a consistent gap is not
necessarily an important one. Fix `margin` (the difference that would
matter to you) before looking at the results, and use the bootstrap to
report the ranking and its certainty rather than to drop every model
that is detectably worse.

**Out-of-fold records are pooled.** When each record is scored by only
one run (spatial cross-validation: the model of fold *k* scores the
records in fold *k*), the records of all runs are pooled and every
record counts once. Averaging the fold means instead would give a few
records in a small fold as much weight as many records in a large one.
When records are scored by several runs (e.g. every background set), the
run values are averaged. `pool = TRUE`/`FALSE` forces either; the `_sd`
columns are always the SD across runs, and `attr(fos, "records")` has
the score of every record.

With `thresholds`, the result also has the sensitivity (`_sens`), the
share of background predicted suitable (`_area`) and their ratio
(`_lift`): a model that predicts everything as suitable has a lift of 1,
however high its sensitivity.

**Fossil records from Neotoma** (optional; packages `neotoma2` and
`rintcal`). Find the dataset IDs of your taxon in the Neotoma Explorer,
then:

``` r

smp <- download_neotoma(dataset_ids, cache = "neotoma_downloads.rds")
rec <- neotoma_records(smp, taxon_regex = "^Dryas", area = m,
                       max_age = 22000)       # CHELSA-TraCE21k coverage
table(rec$FLAG)                               # why samples are not usable
sb  <- fossil_site_bins(rec, bin_years = 1000)  # one record per site and millennium
sites <- site_bin_slices(sb)                  # record x TraCE21k slice
# add each slice's prediction to `sites` (column pred), then temporal_validation()
```

A dated record rarely belongs to one slice with certainty.
[`age_slice_weights()`](https://kkonowalik.github.io/preENM/reference/age_slice_weights.md)
turns an age with its error (or a radiocarbon age, calibrated with
IntCal20) into the probability of each slice, and
`temporal_validation(weight = )` then counts each slice of a record by
how likely it is instead of equally:

``` r

w <- age_slice_weights(age = 12000, sd = 100)   # or c14 = , err =
w
#>   id slice weight
#> 1  1  -102  0.065
#> 2  1  -101  0.232
#> 3  1  -100  0.405
#> 4  1   -99  0.232
#> 5  1   -98  0.065
```

Each sample keeps its own age and age window (radiocarbon ages are
calibrated with IntCal20) and is matched to the CHELSA-TraCE21k century
slices it covers
([`trace21k_id()`](https://kkonowalik.github.io/preENM/reference/trace21k_id.md);
use `slice_fun` for other climate data). Flags mark samples outside M,
with zero values, without (calendar) ages or older than the climate
data.

Helpers for preparing the climate of each record:

- [`anomaly_climate()`](https://kkonowalik.github.io/preENM/reference/anomaly_climate.md):
  past climate = high-resolution present (e.g. CHELSA) plus the
  climate-model anomaly (past minus the model’s present). It uses a
  ratio for precipitation and works on point tables (fast) or rasters.
- [`outside_range()`](https://kkonowalik.github.io/preENM/reference/outside_range.md):
  flags non-analog climates (outside the calibration range). The
  `fossil_AUC_analog` score ignores them.
- [`age_to_period()`](https://kkonowalik.github.io/preENM/reference/age_to_period.md):
  Holocene / Lateglacial / Glacial from ages in cal BP.
- [`threshold_p10()`](https://kkonowalik.github.io/preENM/reference/threshold_p10.md):
  the 10th-percentile training presence threshold, for sensitivity.

**Records that cannot tell species apart: pollen types.** Pollen is
often identified only to a type that holds several species, such as the
*Quercus ilex* type, which covers *Q. ilex*, *Q. rotundifolia* and *Q.
coccifera*. A record of the type says that *at least one* of these
species was there, while each model predicts one species. Before a
record is scored, the predictions of the species of its type must
therefore be merged into one prediction for the type. Romera-Romera et
al. (2026, *Journal of Biogeography* 53, e70440) did this for twelve
tree species validated against six pollen types, taking the largest
prediction.

Give
[`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md)
the mapping of species to types, the column with the species of each
prediction and the column with the type found at each record:

``` r

types <- c("Quercus ilex"         = "Quercus ilex-type",
           "Quercus rotundifolia" = "Quercus ilex-type",
           "Quercus coccifera"    = "Quercus ilex-type",
           "Pinus nigra"          = "Pinus nigra/sylvestris-type",
           "Pinus sylvestris"     = "Pinus nigra/sylvestris-type")
# sites: record x slice x model x species, with pred and the type found
#        at the record (column found); background: cell x slice x model x
#        species, with pred
pol <- temporal_validation(sites, bg, types = types, taxon = "species",
                           record_type = "found", period = "period",
                           combine = list(deep = c("Lateglacial", "Glacial")),
                           prefix = "pollen")
pol[c("type", "model", "pollen_AUC", "pollen_AUC_deep")]
```

The result has one row per type and model. Each record is scored with
the merged prediction of its own type, against background cells whose
predictions were merged in the same way. `combine_taxa` chooses how:

- `"max"` (default): the largest prediction of the species of the type.
  Whatever the species do to each other, the chance that at least one is
  present is at least this large, so it is the cautious choice, and the
  one used by Romera-Romera et al. (2026).
- `"any"`: `1 - (1 - p1)(1 - p2)...`, the chance that at least one is
  present if the species occur independently of each other. It is higher
  than `"max"` where several species are likely, and too high for
  species that replace each other.

Run both: if the ranking of models changes, the result depends on an
assumption the records cannot check.
[`combine_taxa()`](https://kkonowalik.github.io/preENM/reference/combine_taxa.md)
does the same merge on any table of predictions, e.g. before
`evaluate_models(data = )`. Pollen also differs in how much each species
produces and how far it travels, which neither method models: a type
dominated by one abundant producer may be better matched by that species
alone.

## 20. Testing the models against sampling bias

A model can reach a high AUC by predicting where people record.
[`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md)
replaces the presences by random locations drawn in proportion to
recording effort and recomputes the metrics, many times; the p-value is
the share of these null values at least as good as the real one:

``` r

tab <- extract_predictions(models, presence, background)
null_model_test(tab, pool = models, weight = effort, n_null = 499, seed = 1)
```

`pool` supplies the predictions at candidate cells (the model rasters,
or a table); `weight` is a recording-effort raster (see
[`gbif_effort_rasters()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_rasters.md))
or a column of the table. Without `weight` the draws are uniform. The
models are not refitted, so it works with predictions of any software;
it tests the locations, not the flexibility of the algorithm, unlike the
null models of Raes and ter Steege (2007).

The null hypothesis is that the model does no better than one whose
presences are random locations drawn in proportion to the effort. With
effort as `weight` the null keeps the sampling bias of the records, so a
significant result means the model predicts more than where people
record; uniform draws are a weaker null for biased records. Significance
does not show that the predictors are the causes of the distribution.
