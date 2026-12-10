# Write the result of replicate_sufficiency() to CSV files

Writes the designs (sets needed for each number of runs per set), the
table of algorithms, the units (cells, variables or metrics) and, where
present, the binary designs, the ranking of variables or the comparison
of algorithms, as CSV files in `dir`.

## Usage

``` r
write_replicate_sufficiency(x, dir, prefix = "replicates")
```

## Arguments

- x:

  A `replicate_sufficiency` object.

- dir:

  Folder (created if needed).

- prefix:

  Start of the file names.

## Value

The file names, invisibly.

## Examples

``` r
set.seed(1)
design <- expand.grid(run = 1:3, set = 1:3)
pred <- sapply(seq_len(nrow(design)), function(i) {
  stats::runif(50, 0.4, 0.6)
})
rs <- replicate_sufficiency(pred, design, n_boot = 0)
write_replicate_sufficiency(rs, tempdir())
```
