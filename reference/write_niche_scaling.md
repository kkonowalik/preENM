# Write the scaling of niche breadth and shape to CSV files

Writes three tables: the metrics per grain, the scale dependence per
measure, and the metrics of every thinning run.

## Usage

``` r
write_niche_scaling(x, dir, prefix = "niche_scaling")
```

## Arguments

- x:

  A `niche_scaling` from
  [`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md).

- dir:

  Output folder (created if needed).

- prefix:

  File name prefix.

## Value

The paths of the written files, invisibly.

## Examples

``` r
sim <- simulate_enm_data(seed = 1, n_presence = 200)
ns <- niche_scaling(sim$presence, sim$env, factors = c(1, 2, 4),
                    verbose = FALSE)
write_niche_scaling(ns, tempdir())
```
