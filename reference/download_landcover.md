# Download ~1 km land-cover layers (built-up, cropland, water)

Downloads global ~1 km (30 arc-second) fractions of built-up area,
cropland or open water derived from ESA WorldCover, via
[`geodata::landcover()`](https://rspatial.github.io/geodata/reference/landcover.html)
(needs the `geodata` package and internet; files are cached in `path`).
Use them in
[`filter_layers()`](https://kkonowalik.github.io/preENM/reference/filter_layers.md)
as `built`, `cropland` and `water`.

## Usage

``` r
download_landcover(var = c("built", "cropland", "water"), path)
```

## Arguments

- var:

  One of `"built"`, `"cropland"`, `"water"` (or any other
  [`geodata::landcover()`](https://rspatial.github.io/geodata/reference/landcover.html)
  variable).

- path:

  Folder where the file is stored (and re-used next time); geodata puts
  it into a folder `landuse` there.

## Value

A
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html).

## References

Zanaga, D., Van De Kerchove, R., Daems, D., et al. (2022) ESA WorldCover
10 m 2021 v200. Zenodo.
[doi:10.5281/zenodo.7254221](https://doi.org/10.5281/zenodo.7254221)

## Examples

``` r
if (FALSE) { # \dontrun{
built <- download_landcover("built", "data")
water <- download_landcover("water", "data")
} # }
```
