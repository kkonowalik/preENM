# How many records would a threshold remove?

A sensitivity table to choose thresholds: for each candidate threshold,
the number of records it would remove among those that passed every
other test (records kept, plus those removed only by the tests that use
this column).

## Usage

``` r
filter_sensitivity(
  x,
  column,
  thresholds,
  direction = c("above", "below"),
  by = NULL,
  reasons = NULL
)
```

## Arguments

- x:

  An `occ_filter` object.

- column:

  Diagnostic column, e.g. `"climate"`, `"built_pct"`, `"crop_pct"`,
  `"ghs_mean_pct"`, `"ghs_max_m2"`, `"dist_land_m"`.

- thresholds:

  Numeric vector of thresholds to try.

- direction:

  `"above"`: values at or above the threshold would be removed
  (default); `"below"`: values at or below.

- by:

  Optional grouping column (e.g. `"countryCode"`): counts are then also
  given per group.

- reasons:

  Removal reasons whose records are also counted (default: the tests
  that use `column`).

## Value

A data.frame with `threshold`, `removed` and one column per group.

## Details

**Status and limits.** A preENM tool. It counts records, not their
effect on a model: a threshold that removes few records can still remove
those at the edge of the niche, so check where the removed records lie
(see
[`record_fate()`](https://kkonowalik.github.io/preENM/reference/record_fate.md)).

## References

Zizka, A., Silvestro, D., Andermann, T., et al. (2019)
CoordinateCleaner: standardized cleaning of occurrence records from
biological collection databases. *Methods in Ecology and Evolution* 10,
744-751.
[doi:10.1111/2041-210X.13152](https://doi.org/10.1111/2041-210X.13152)

## Examples

``` r
occ <- data.frame(decimalLongitude = c(10, 11, 12), decimalLatitude = 46,
                  built = c(0.5, 4, 20))
res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
                           verbose = FALSE)
res$data$built_pct <- res$data$built     # normally added by a built layer
filter_sensitivity(res, "built_pct", c(1, 5, 10))
#>   threshold removed
#> 1         1       0
#> 2         5       0
#> 3        10       0
```
