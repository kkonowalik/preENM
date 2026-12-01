# Write the grain-sensitivity results to CSV files

Write the grain-sensitivity results to CSV files

## Usage

``` r
write_grain_sensitivity(x, dir, prefix = "grain_sensitivity")
```

## Arguments

- x:

  A `grain_sensitivity` from
  [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md).

- dir:

  Output folder (created if needed).

- prefix:

  File name prefix.

## Value

Invisibly, the paths of the two files written: the per-grain table and
the passing variable sets of every grain.

## References

Henderson, A.F., Santoro, J.A., Kremer, P. (2023) Impacts of spatial
scale and resolution on species distribution models of American chestnut
(*Castanea dentata*) in Pennsylvania, USA. *Forest Ecology and
Management* 529, 120741.
[doi:10.1016/j.foreco.2022.120741](https://doi.org/10.1016/j.foreco.2022.120741)

## Examples

``` r
# \donttest{
# see ?grain_sensitivity
# }
```
