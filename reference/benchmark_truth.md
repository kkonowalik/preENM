# Truth from a virtual species or simulated data

Converts a virtual species made with the virtualspecies package
(`generateRandomSp()`, `generateSpFromFun()` and `convertToPA()`; Leroy
et al. 2016) or a
[`simulate_enm_data()`](https://kkonowalik.github.io/preENM/reference/simulate_enm_data.md)
result into the truth of
[`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md):
the occurrence probability and, if there is one, the realised
presence-absence raster. For a virtual species without `convertToPA()`,
the suitability is taken as the probability, with a message.

## Usage

``` r
benchmark_truth(x)
```

## Arguments

- x:

  A `virtualspecies` object or a
  [`simulate_enm_data()`](https://kkonowalik.github.io/preENM/reference/simulate_enm_data.md)
  result.

## Value

A list with `truth` (a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
of probabilities) and `occurrence` (a 0/1 raster or `NULL`).

## References

Leroy, B., Meynard, C.N., Bellard, C., Courchamp, F. (2016)
virtualspecies, an R package to generate virtual species distributions.
*Ecography* 39, 599-607.
[doi:10.1111/ecog.01388](https://doi.org/10.1111/ecog.01388)

## Examples

``` r
tr <- benchmark_truth(simulate_enm_data(seed = 1))
tr$truth
#> class       : SpatRaster
#> size        : 60, 80, 1  (nrow, ncol, nlyr)
#> resolution  : 0.125, 0.1  (x, y)
#> extent      : 14, 24, 49, 55  (xmin, xmax, ymin, ymax)
#> coord. ref. : lon/lat WGS 84 (EPSG:4326)
#> source(s)   : memory
#> name        :    truth
#> min value   : 0.000037
#> max value   :  0.99752
```
