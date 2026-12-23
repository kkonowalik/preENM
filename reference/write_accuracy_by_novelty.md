# Write the results of accuracy_by_novelty() to files

The tables as CSV and, when there is a map, the layers as GeoTIFF.

## Usage

``` r
write_accuracy_by_novelty(x, dir, prefix = "accuracy_novelty")
```

## Arguments

- x:

  An
  [`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
  result.

- dir:

  Folder, created if needed.

- prefix:

  Start of the file names.

## Value

The file names, invisibly.

## See also

[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)

## Examples

``` r
set.seed(1)
d <- data.frame(obs = rbinom(500, 1, 0.3), novelty = runif(500))
d$pred <- plogis((1 - d$novelty) * 4 * (d$obs - 0.5) + rnorm(500))
a <- accuracy_by_novelty(d, "novelty", n_boot = 0)
write_accuracy_by_novelty(a, tempdir())
```
