# Write climate velocity to files

Writes `<prefix>.tif` (forward and backward maps),
`<prefix>_summary.csv` and `<prefix>.png`
([`plot_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity.md)).

## Usage

``` r
write_climate_velocity(x, dir, prefix = "climate_velocity")
```

## Arguments

- x:

  A
  [`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md)
  result.

- dir:

  Output folder.

- prefix:

  File name prefix.

## Value

The paths of the written files, invisibly.

## References

Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C., Nielsen, S.E.
(2015) Velocity of climate change algorithms for guiding conservation
and management. *Global Change Biology* 21, 997-1004.
[doi:10.1111/gcb.12736](https://doi.org/10.1111/gcb.12736)

## Examples

``` r
r0 <- terra::rast(nrows = 30, ncols = 20, xmin = 0, xmax = 2e5,
                  ymin = 0, ymax = 3e5, crs = "EPSG:32633")
now <- terra::init(r0, "y") / 1e5
names(now) <- "temp"
cv <- climate_velocity(now, now + 0.5, interval = 50, width = 0.1)
write_climate_velocity(cv, tempdir())
#> Saved: /tmp/RtmpDOAe33/climate_velocity.png
```
