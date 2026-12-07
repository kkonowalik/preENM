# Write a benchmark bundle

Writes everything a
[`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)
result rests on to a documented folder, so that another implementation
can test the same claim without adopting preENM's functions:

## Usage

``` r
write_benchmark_bundle(x, dir)
```

## Arguments

- x:

  A
  [`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)
  result.

- dir:

  Output folder.

## Value

The folder, invisibly.

## Details

    <dir>/
      README.md          the structure and how to rerun the evaluation
      manifest.csv       one row per unit: scenario, replicate, treatment,
                         development/evaluation split, negative control,
                         target and achieved prevalence, presence:background
                         ratio, fingerprints of realisation and evaluation set
      split.csv          scenario -> development / evaluation
      diagnostics.csv    diagnostic, direction, support
      settings.csv       error, retention, bins, seed, combined layer
      units/<unit>/cells.csv       per evaluated cell: cell, x, y, truth
                                   (generating probability), prediction,
                                   tiebreak, occurrence (realised),
                                   region_* (uses), env_* (predictors),
                                   diag_* (diagnostics)
      units/<unit>/records.csv     the presence records of the realisation
      units/<unit>/background.csv  the background of the realisation
      results/*.csv      the tables of the result
      code/evaluate.R    stand-alone evaluation in base R

`Rscript code/evaluate.R <dir>` recomputes the error-prediction scores
and the decision values from the cells and writes them to `check/`; they
equal those of `results/`.

## References

Leroy, B., Delsol, R., Hugueny, B., Meynard, C.N., Barhoumi, C.,
Barbet-Massin, M., Bellard, C. (2018) Without quality presence-absence
data, discrimination metrics such as TSS can be misleading measures of
model performance. *Journal of Biogeography* 45, 1994-2002.
[doi:10.1111/jbi.13402](https://doi.org/10.1111/jbi.13402)

## Examples

``` r
units <- lapply(1:3, function(s) {
  sim <- simulate_enm_data(seed = s)
  err <- abs(sim$models[["GLM"]] - sim$truth)
  benchmark_unit(paste0("s", s), sim$truth, sim$models[["GLM"]],
                 diagnostics = list(oracle = err))
})
b <- benchmark_diagnostics(units, split = NULL, n_boot = 100)
d <- write_benchmark_bundle(b, file.path(tempdir(), "bundle"))
list.files(d)
#> [1] "README.md"       "code"            "diagnostics.csv" "manifest.csv"   
#> [5] "results"         "settings.csv"    "split.csv"       "units"          
```
