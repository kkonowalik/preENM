# Clip rasters to the accessible area (M)

Crops the rasters to M and sets cells outside M to `NA`, ready for
[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
and model fitting.

## Usage

``` r
crop_to_m(raster, m, filename = "")
```

## Arguments

- raster:

  A
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or file path(s).

- m:

  An `m_area` object, any other area (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)),
  or polygons (`sf`,
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  or a path; for a GeoPackage written by
  [`write_m_area()`](https://kkonowalik.github.io/preENM/reference/write_m_area.md)
  its `M` layer is used).

- filename:

  Optional output file.

## Value

The clipped
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html).

## Examples

``` r
sim <- simulate_enm_data(seed = 1, n_presence = 150)
m <- delimit_m(sim$presence, link_km = 120, thin_km = 5)
env_m <- crop_to_m(sim$env, m)
terra::plot(env_m)
```
