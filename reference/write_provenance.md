# Write the provenance of the records

Writes the tables of
[`record_provenance()`](https://kkonowalik.github.io/preENM/reference/record_provenance.md)
(one row per provider, and the records per provider and stage), the
table of dataset keys and counts of the retained records that GBIF asks
for to register a derived dataset, and, if given, the citations of
[`cite_occurrences()`](https://kkonowalik.github.io/preENM/reference/cite_occurrences.md).

## Usage

``` r
write_provenance(x, dir, prefix = "provenance", citations = NULL)
```

## Arguments

- x:

  A `record_provenance` object.

- dir:

  Output folder (created if needed).

- prefix:

  File name prefix.

- citations:

  Optional result of
  [`cite_occurrences()`](https://kkonowalik.github.io/preENM/reference/cite_occurrences.md).

## Value

The paths of the written files, invisibly.

## See also

[`record_provenance()`](https://kkonowalik.github.io/preENM/reference/record_provenance.md),
[`cite_occurrences()`](https://kkonowalik.github.io/preENM/reference/cite_occurrences.md)

## Examples

``` r
occ <- data.frame(gbifID = as.character(1:4),
                  datasetKey = c("ds-a", "ds-a", "ds-b", "ds-b"),
                  decimalLongitude = c(10.1, 10.2, 10.3, 0),
                  decimalLatitude = c(46.1, 46.2, 46.3, 0))
res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
                          verbose = FALSE)
write_provenance(record_provenance(res), tempdir(), "example")
```
