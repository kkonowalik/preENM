# Held-out predictions of biomod2 for preENM

In plain words: biomod2 keeps, for every model, the predictions at the
points it was given, but numbers those points within each pseudo-absence
set. `biomod2_cv()` finds the points again and returns the predictions
of every cross-validation run at the points held out from it, as one
table that preENM's evaluation takes:
[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md),
[`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
and
[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md).

## Usage

``` r
biomod2_cv(predictions, x)
```

## Arguments

- predictions:

  The result of
  [`biomod2::BIOMOD_Modeling()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_Modeling.html),
  or the table of its predictions, `biomod2::get_predictions(mod)`
  (columns `PA`, `run`, `algo`, `points` and `pred`).

- x:

  The result of
  [`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md).

## Value

A data.frame with one row per model, set and held-out point: `model`
(the algorithm), `set`, `fold`, `obs`, `pred` (on the 0-1000 scale of
biomod2, which preENM recognises), the coordinates `x` and `y` in the
CRS of the predictors, and `point`, the row of `x$points`.

## Details

Background points (pseudo-absences) get `obs` 0, like true absences.
Full models (`allRun`) hold nothing out and are left out.

**Status and limits.** A utility for biomod2 4.x. It needs the result of
[`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md)
the models were fitted with, unchanged and with `folds`. preENM fits
nothing.

## References

Thuiller, W., Lafourcade, B., Engler, R., Araujo, M.B. (2009) BIOMOD - a
platform for ensemble forecasting of species distributions. *Ecography*
32, 369-373.
[doi:10.1111/j.1600-0587.2008.05742.x](https://doi.org/10.1111/j.1600-0587.2008.05742.x)

## See also

[`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md),
[`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1, n_presence = 60)
bg <- sample_background(sim$env, n = 200, seed = 1)
#> Cells available for background: 4800
b2 <- to_biomod2(sim$presence, sim$env, background = bg,
                 folds = function(p) rep(1:3, length.out = nrow(p)))
# mod <- do.call(biomod2::BIOMOD_Modeling, ...)   # see ?to_biomod2
# d <- biomod2_cv(mod, b2)

# the same with made-up predictions, in the format of get_predictions(mod)
p <- expand.grid(points = seq_len(nrow(b2$points)),
                 run = paste0("RUN", 1:3))
p <- data.frame(p, PA = "PA1", algo = "GLM", pred = runif(nrow(p), 0, 1000))
d <- biomod2_cv(p, b2)
head(d)
#>   model set fold obs      pred        x        y point
#> 1   GLM PA1    1   1 128.26515 23.93086 50.99900     1
#> 2   GLM PA1    1   1 420.15036 17.99137 51.13467     4
#> 3   GLM PA1    1   1  88.23663 18.20773 51.52078     7
#> 4   GLM PA1    1   1 595.40149 19.46543 49.15030    10
#> 5   GLM PA1    1   1  78.81758 21.96450 51.13655    13
#> 6   GLM PA1    1   1 386.21051 18.13483 54.39100    16
evaluate_cv(d, set = "set")
#> The predictions of GLM (0-1000, max 995) are not on the 0-1 scale; they were divided by 1000 to the 0-1 scale. Check that this is right: a number (1, 100 or 1000) for `rescale` states the scale, rescale = FALSE keeps the original values.
#> Cross-validated evaluation: 1 model(s), 3 folds, 1 background sets
#> 
#> IN SHORT
#> - One model, GLM: mean AUC 0.437 on the held-out folds.
#> 
#> Data: presences against background points. AUC measures how well the models
#>   separate presences from the background; MAE, bias, the specificity in TSS
#>   and the calibration metrics treat background points as absences, so they
#>   compare models evaluated on the same background, not absolute errors of
#>   occurrence probability.
#> 
#>  model n_runs   AUC   MAE MAEbal   bias TSS  Boyce AUC_sd MAE_sd MAEbal_sd
#>    GLM      3 0.437 0.511  0.529 -0.251 0.1 -0.076  0.033  0.017     0.016
#>  bias_sd TSS_sd Boyce_sd AUC_sd_folds AUC_sd_sets
#>    0.013  0.025    0.147        0.033          NA
#> 
#> Mean held-out AUC per fold:
#>  model fold_1 fold_2 fold_3
#>    GLM   0.42  0.475  0.415
#> 
#> Median SD of AUC between background sets: NA; between folds: 0.033
```
