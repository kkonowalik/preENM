# Write the trend of suitability to a raster file

Writes the layers `slope`, `change`, `difference`, `r2` and `class` to
one GeoTIFF.

## Usage

``` r
write_suitability_trend(x, filename, overwrite = FALSE)
```

## Arguments

- x:

  A `suitability_trend` from
  [`suitability_trend()`](https://kkonowalik.github.io/preENM/reference/suitability_trend.md).

- filename:

  Output file (`.tif`).

- overwrite:

  Overwrite an existing file.

## Value

The file name, invisibly.

## Examples

``` r
# see ?suitability_trend
```
