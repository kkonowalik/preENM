# Read the results of the Maxent Java program

In plain words: after Maxent has run on the files of
[`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
(or any Maxent run), `read_maxent()` reads its summary table back into R
in the forms preENM uses: the variable importance of every run as a long
table for
[`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md),
the AUCs Maxent reports, and the prediction grids it wrote, ready for
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md),
[`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
and
[`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md).

## Usage

``` r
read_maxent(dir, read_predictions = TRUE, crs = NULL)
```

## Arguments

- dir:

  One or more Maxent output folders (e.g. `output_full`, `output_fold1`,
  ... of
  [`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)).

- read_predictions:

  Read the prediction grids (`.asc`, or `.tif`) that Maxent wrote next
  to its results, as one
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  (named `<folder>_<file>`). Its other grids are left out: the effect of
  clamping, the novelty maps and, with replicates, the summaries over
  the runs (`_avg`, `_stddev`, ...), of which
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
  gives its own.

- crs:

  CRS of the grids, which Maxent does not record. Default: that of the
  grids
  [`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  wrote to `layers/` beside the output folder; if there are none, the
  grids have no CRS.

## Value

A list of class `maxent_results`: `results` (the summary table, with a
column `folder`), `importance` (long: `folder`, `run`, `model` (folder
and run), `variable`, `contribution`, `permutation_importance`),
`evaluation` (`folder`, `run`, training and test AUC and the numbers of
samples), and `predictions` (a SpatRaster or `NULL`).

## Details

**Status and limits.** A utility for Maxent 3.4 output
(`maxentResults.csv`, one row per run; with replicates, also one
`(average)` row, which only `results` keeps). Maxent's own AUCs use its
background, not independent absences; evaluate the predictions with
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
on independent points where you have them.

## References

Phillips, S.J., Anderson, R.P., Dudik, M., Schapire, R.E., Blair, M.E.
(2017) Opening the black box: an open-source release of Maxent.
*Ecography* 40, 887-893.
[doi:10.1111/ecog.03049](https://doi.org/10.1111/ecog.03049)

## See also

[`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md),
[`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)

## Examples

``` r
# a minimal maxentResults.csv as Maxent writes it
d <- file.path(tempdir(), "maxent_out")
dir.create(d, showWarnings = FALSE)
writeLines(c(paste0("Species,#Training samples,Training AUC,",
                    "#Test samples,Test AUC,bio1 contribution,",
                    "bio12 contribution,bio1 permutation importance,",
                    "bio12 permutation importance"),
             "species,80,0.85,20,0.81,70.5,29.5,65.2,34.8"),
           file.path(d, "maxentResults.csv"))
mr <- read_maxent(d, read_predictions = FALSE)
mr$importance
#>       folder     run              model variable contribution
#> 1 maxent_out species maxent_out:species     bio1         70.5
#> 2 maxent_out species maxent_out:species    bio12         29.5
#>   permutation_importance
#> 1                   65.2
#> 2                   34.8
```
