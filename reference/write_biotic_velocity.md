# Write biotic velocity to files

Writes `<prefix>.csv` (velocities per pair of periods and weighting),
`<prefix>_positions.csv` (centroid, margins and elevations per period)
`<prefix>_shift.png`
([`plot_biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_biotic_velocity.md))
and, with maps, `<prefix>_maps.tif`.

## Usage

``` r
write_biotic_velocity(x, dir, prefix = "biotic_velocity")
```

## Arguments

- x:

  A
  [`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
  result.

- dir:

  Output folder.

- prefix:

  File name prefix.

## Value

The paths of the written files, invisibly.

## References

Carroll, C., Lawler, J.J., Roberts, D.R., Hamann, A. (2015) Biotic and
climatic velocity identify contrasting areas of vulnerability to climate
change. *PLoS ONE* 10, e0140486.
[doi:10.1371/journal.pone.0140486](https://doi.org/10.1371/journal.pone.0140486)

## Examples

``` r
r0 <- terra::rast(nrows = 30, ncols = 20, xmin = 0, xmax = 2e5,
                  ymin = 0, ymax = 3e5, crs = "EPSG:32633")
a <- terra::init(r0, 0); a[15:20, 5:15] <- 1
b <- terra::init(r0, 0); b[10:15, 5:15] <- 1
v <- biotic_velocity(c(a, b), times = c(2000, 2050))
write_biotic_velocity(v, tempdir())
#> Saved: /tmp/RtmpRCLNOu/biotic_velocity_shift.png
```
