# Contrasts of the truncation scenario set

The treatment pairs of
[`truncation_scenario_set()`](https://kkonowalik.github.io/preENM/reference/truncation_scenario_set.md)
whose paired differences
[`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)
reports (`contrasts`). Each isolates one effect:

- `background_expansion`: truncated records with a wide against a narrow
  background, the effect of widening the background with no new presence
  information;

- `occurrence_coverage`: environmentally supplemented against truncated
  records, on the same wide background, the benefit of occurrence
  coverage apart from background extent;

- `correction`: corrected against uncorrected truncated records, on the
  same background, the correction's own effect;

- `correction_vs_random`: correction against random deletion of the same
  number of records, whether the gain exceeds the effect of a smaller
  sample;

- `polygon_vs_area`, `polygon_vs_environment`: the proposed area polygon
  against area-matched and environmentally matched alternatives, whether
  its geometry contributes beyond size or environmental coverage (only
  with `polygons`);

- `<treatment>_vs_full`: every treatment against the full-information
  fit, how much of the truncation-induced loss remains.

## Usage

``` r
truncation_contrasts(polygons = FALSE)
```

## Arguments

- polygons:

  Include the polygon contrasts.

## Value

A named list of pairs of treatment names (first minus second).

## References

Pili, A.N., Leroy, B., Zurell, D. (2025) Correcting environmental
sampling bias improves transferability of species distribution models.
*Ecography* 2025, e08002.
[doi:10.1002/ecog.08002](https://doi.org/10.1002/ecog.08002)

## Examples

``` r
names(truncation_contrasts())
#> [1] "background_expansion"         "occurrence_coverage"         
#> [3] "correction"                   "correction_vs_random"        
#> [5] "truncated_wide_vs_full"       "truncated_narrow_vs_full"    
#> [7] "supplemented_wide_vs_full"    "corrected_wide_vs_full"      
#> [9] "random_deletion_wide_vs_full"
```
