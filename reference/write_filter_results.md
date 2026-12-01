# Write the results of a filtering run to CSV files

Writes `<prefix>_kept.csv` (records that passed every test),
`<prefix>_removed.csv` (the rest, with the `reason`), `<prefix>_log.csv`
(records removed per test and skipped tests) and, for GBIF data,
`<prefix>_datasets.csv` (gridded-data diagnostics per dataset).

## Usage

``` r
write_filter_results(x, dir, prefix = "occurrences")
```

## Arguments

- x:

  An `occ_filter` object.

- dir:

  Output folder (created if needed).

- prefix:

  File name prefix, e.g. the species and preset.

## Value

The paths of the written files, invisibly.

## Examples

``` r
occ <- data.frame(decimalLongitude = c(10.123, 0), decimalLatitude = c(46.1, 0))
res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
                           verbose = FALSE)
#> Warning: [vect] guessed crs
write_filter_results(res, tempdir(), "example")
```
