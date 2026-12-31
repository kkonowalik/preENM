# preENM with biomod2

biomod2 (Thuiller et al. 2009, *Ecography* 32, 369-373) fits, evaluates
and projects species distribution models with many algorithms. preENM
fits nothing: it prepares the data before biomod2 and judges the results
after it. The two meet at three points, and at each one preENM’s output
is used by biomod2 without conversion by hand.

| Step | preENM | biomod2 |
|----|----|----|
| Records | [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md), [`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md), [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md), [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md) | `resp.var`, `resp.xy` |
| Accessible area and predictors | [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md), [`crop_to_m()`](https://kkonowalik.github.io/preENM/reference/crop_to_m.md), [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md) | `expl.var` |
| Background (pseudo-absences) | [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md) with `n_sets` (uniform, effort, target group, thickening) | `PA.strategy = "user.defined"`, `PA.user.table` |
| Folds | [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md), [`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md), [`group_folds()`](https://kkonowalik.github.io/preENM/reference/group_folds.md), [`temporal_folds()`](https://kkonowalik.github.io/preENM/reference/temporal_folds.md) | `CV.strategy = "user.defined"`, `CV.user.table` |
| Predictions | [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md), [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md), [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md), [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md), [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md), [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md) | [`get_predictions()`](https://biomodhub.github.io/biomod2/reference/getters.out.html) |
| Held-out predictions | [`biomod2_cv()`](https://kkonowalik.github.io/preENM/reference/biomod2_cv.md), [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md), [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md), [`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md) | [`BIOMOD_Modeling()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_Modeling.html) |
| Variable importance | [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md) | [`get_variables_importance()`](https://biomodhub.github.io/biomod2/reference/getters.out.html) |

## Before biomod2: the data design

[`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md)
turns the records, background sets, predictors and folds into the
arguments of
[`BIOMOD_FormatingData()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_FormatingData.html)
and
[`BIOMOD_Modeling()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_Modeling.html).
Each background set of `sample_background(n_sets = )` becomes one
pseudo-absence set, and each fold one cross-validation run, repeated for
every pseudo-absence set. The folds can be given as a function of the
points table, so that they are made for the same points biomod2
receives.

``` r

library(preENM)
library(biomod2)

env  <- crop_to_m(env, m)                        # predictors cut to M
pres <- thin_by_cell(records, env)               # one record per cell
bg   <- sample_background(env, n = 10000, n_sets = 3, method = "effort",
                          effort = effort, seed = 1)

b2 <- to_biomod2(pres, env, background = bg, resp_name = "species",
                 folds = function(p) spatial_folds(p, k = 4,
                   block_size = 100, coords = c("x", "y"), seed = 1))
b2                                               # what biomod2 will get

dat <- do.call(BIOMOD_FormatingData, b2$formating)
mod <- do.call(BIOMOD_Modeling,
               c(list(bm.format = dat, modeling.id = "preENM",
                      models = c("GLM", "GAM", "RF", "MAXNET"),
                      metric.eval = c("TSS", "AUCroc"),
                      var.import = 3, CV.do.full.models = FALSE),
                 b2$modeling))
```

The pseudo-absence table holds, in each set, all presences plus the
background points of that set; the cross-validation table marks the
calibration rows (`TRUE`) of each run, with column names in biomod2’s
format (`_PA1_RUN1`, …). Points without values in all predictors are
left out, as biomod2 would.

- **True absences.** Give them as `absence` instead of `background`:
  biomod2 refuses data that hold both true absences and pseudo-absences.
  If you model with a background, keep the absences to evaluate the
  predictions, as below.
- **Full models.** biomod2 fits models on all points of a set (`allRun`)
  only if the table has a column for them; without one it ignores
  `CV.do.full.models = TRUE` and says so.
  `to_biomod2(full_models = TRUE)` adds the columns.
- **Scores.** biomod2 evaluates its models only when `metric.eval` is
  given; without it
  [`get_evaluations()`](https://biomodhub.github.io/biomod2/reference/getters.out.html)
  returns `NULL`.
- **Another folder.** biomod2 4.3-4-8 makes the folder of a projection
  in the working directory, whatever `dir_name` says, and then stops
  with “path does not exist”. Use
  [`setwd()`](https://rdrr.io/r/base/getwd.html) rather than `dir_name`
  to write elsewhere.
- **[`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md).**
  [`library(biomod2)`](https://biomodhub.github.io/biomod2/) also
  attaches maxnet, whose function of the same name then hides that of
  preENM. Write
  [`preENM::thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md),
  as below.

## After biomod2: predictions into preENM

biomod2’s projections are rasters on a 0-1000 scale; preENM reads them
directly and rescales them. Since the scale is known, state it with
`rescale = 1000`, so that a map of low suitability is not taken for one
on 0-100 (see [Prediction
scales](https://kkonowalik.github.io/preENM/articles/evaluation.html#prediction-scales-0-1-0-100-0-1000)).
Evaluate them on independent data where you have it (here true absences
of a survey), and select models by the Pareto front of AUC and MAE as in
the article on evaluation:

``` r

proj <- BIOMOD_Projection(bm.mod = mod, proj.name = "current",
                          new.env = env, models.chosen = "all")
pred <- get_predictions(proj)                    # one layer per model run

ev  <- evaluate_models(pred, survey_presences, survey_absences,
                       data_type = "absence", rescale = 1000)
sel <- select_models(ev, rule = "both")
plot_pareto(ev)
```

![Pareto front of AUC and MAE for 18 biomod2 models (GLM, GAM and RF,
two pseudo-absence sets, three spatial folds of preENM), evaluated on
independent absences](../reference/figures/biomod2_pareto.png)

Pareto front of AUC and MAE for 18 biomod2 models (GLM, GAM and RF, two
pseudo-absence sets, three spatial folds of preENM), evaluated on
independent absences

The selected models then go to the rest of preENM: an ensemble and the
disagreement between models
([`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)),
thresholds and range metrics
([`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md),
[`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md)),
where projections extrapolate
([`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md))
and how much a projected change owes to the study design
([`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md)).

``` r

best <- pred[[sel$model[sel$selected]]]
ens  <- ensemble_models(best, rescale = 1000)
tab  <- extract_predictions(best, survey_presences, survey_absences,
                            rescale = 1000)
thr  <- preENM::thresholds(tab)                  # maxnet has a thresholds() too
```

## Held-out scores of the runs

The predictions that `get_predictions(mod)` gives for the points of the
design are numbered within each pseudo-absence set.
[`biomod2_cv()`](https://kkonowalik.github.io/preENM/reference/biomod2_cv.md)
finds the points again and returns, for every run, the predictions at
the points held out from it, with their coordinates:

``` r

cvd <- biomod2_cv(mod, b2)                       # model, set, fold, point, obs, pred, x, y
cv  <- evaluate_cv(cvd, set = "set", rescale = 1000)
cv                                               # do the folds tell the models apart?
worst_fold(cvd[cvd$set == "PA1", ], which_model = "GLM", env = env,
           points_crs = terra::crs(env), rescale = 1000)
```

The AUC and TSS agree with biomod2’s own
([`get_evaluations()`](https://biomodhub.github.io/biomod2/reference/getters.out.html)),
and the other metrics, the audit of the folds and
[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
are open to the same predictions.

## Variable importance across runs

biomod2 measures the importance of each variable in every run. Whether
the order of the variables holds across algorithms, pseudo-absence sets
and folds is the question of
[`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md):

``` r

vi <- get_variables_importance(mod)
st <- importance_stability(vi, variable = "expl.var", value = "var.imp",
                           algorithm = "algo", run = "full.name")
st
plot_importance_stability(st)
```

## How many pseudo-absence sets and runs?

`PA.nb.rep` (pseudo-absence sets) and `CV.nb.rep` (runs) are often set
by habit.
[`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md)
answers the question from a pilot: fit once with more sets and runs than
you think you need, then ask how many would have been enough for the
maps, the variable importance and the evaluation scores (manual section
[15.1](https://kkonowalik.github.io/preENM/articles/design-checks.html#how-many-runs-and-background-sets-a-pilot-before-the-full-run)).
It reads biomod2’s model names (`species_PA1_RUN2_GLM`) and the columns
of
[`get_evaluations()`](https://biomodhub.github.io/biomod2/reference/getters.out.html)
and
[`get_variables_importance()`](https://biomodhub.github.io/biomod2/reference/getters.out.html)
as they are.

``` r

# pilot: 5 pseudo-absence sets x 5 runs (here preENM's folds, repeated in
# every set), four algorithms
bg  <- sample_background(env, n = 10000, n_sets = 5, seed = 1)
b2  <- to_biomod2(pres, env, background = bg, resp_name = "species",
                  folds = function(p) spatial_folds(p, k = 5,
                    block_size = 100, coords = c("x", "y"), seed = 1),
                  full_models = TRUE)    # also one model per set on all points
dat <- do.call(BIOMOD_FormatingData, b2$formating)
mod <- do.call(BIOMOD_Modeling,
               c(list(bm.format = dat, modeling.id = "pilot",
                      models = c("GLM", "GAM", "RF", "MAXNET"),
                      metric.eval = c("TSS", "AUCroc"),
                      var.import = 3, CV.do.full.models = TRUE),
                 b2$modeling))

# 1. the maps: projections of every run (the layers are read only at a
#    sample of cells)
proj <- BIOMOD_Projection(bm.mod = mod, proj.name = "pilot", new.env = env,
                          models.chosen = "all")
rs_map <- replicate_sufficiency(get_predictions(proj), threshold = 0.5)
rs_map                                   # ensemble and each algorithm
plot_replicate_sufficiency(rs_map, algorithms = TRUE)

# 2. the evaluation scores of the runs: is the order of the algorithms
#    resolved?
rs_eval <- replicate_sufficiency(get_evaluations(mod), what = "evaluation")

# 3. variable importance: is the order of the variables resolved?
rs_imp <- replicate_sufficiency(get_variables_importance(mod),
                                what = "importance")
```

When both the runs and the full models of each set (`allRun`) are
present, the full models are left out by default, since they are a
different kind of replicate (`full_models = "only"` keeps only them).

**Full models projected, runs only evaluated.** A common design projects
only the full model of each set and algorithm to every period, and uses
the runs for evaluation alone. For the maps, the only replicates are
then the sets, each costing one projection per algorithm and period; for
the scores, the runs. Judge the two separately:

``` r

full <- get_predictions(proj)
full <- full[[grep("_allRun_", names(full))]]   # one map per set and algorithm
replicate_sufficiency(full)                     # how many sets for the maps
replicate_sufficiency(get_evaluations(mod), what = "evaluation")  # runs
```

If every run is projected instead, and projecting is the expensive step,
give the extra cost of a set relative to a run, e.g.
`cost = c(set = 20, run = 1)`, and the cheapest split between sets and
runs follows.

A quick check of this kind, the change in the ensemble when one set is
left out, underestimates the remaining noise: with `K` sets, dropping
one changes the mean by about `1 / sqrt(K - 1)` of the error that
remains (half of it with 5 sets).
[`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md)
reports the error itself and the number of sets that brings it below the
tolerance.

## Notes

- biomod2 reports its own evaluation on the cross-validation folds.
  preENM evaluates the same predictions on any points you give, with any
  metrics, and selects by the trade-off between them; with independent
  absences this is the stronger test.
- **Layer names** such as `CHELSA_bio1_1981-2010_V.2.1` (with a hyphen)
  or `1` are not valid names in R, and the models of biomod2 stop at
  them.
  [`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md)
  warns; change them once, before anything else:
  `names(env) <- make.names(names(env))`.
- The folds of preENM can be audited before modelling
  ([`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md),
  [`plot_folds()`](https://kkonowalik.github.io/preENM/reference/plot_folds.md))
  and compared after it
  ([`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md)).
- [`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md)
  needs no biomod2 to run: it returns lists of arguments. The formats
  follow biomod2 4.x. The code of this article was run with biomod2
  4.3-4-8 on Windows, and the round trip is tested with it on Linux too:
  the held-out points, predictions and AUCs of
  [`biomod2_cv()`](https://kkonowalik.github.io/preENM/reference/biomod2_cv.md)
  are those of biomod2.
