# Plot the sensitivity of climate velocity to the bins

The median forward and backward velocity with the band between the 25th
and 75th percentiles (as Fig. 2 of Hamann et al. 2015), and the shares
of the area without an analogue and with velocity 0, against the number
of bins (or the bin width).

## Usage

``` r
plot_climate_velocity_sensitivity(
  x,
  base_size = 11,
  file = NULL,
  width = 2400,
  height = 1300
)
```

## Arguments

- x:

  A
  [`climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity_sensitivity.md)
  result.

- base_size:

  Base font size.

- file:

  Optional file path(s) to save the figure; the format follows the
  extension, and a name without extension is saved as PNG and PDF.

- width, height:

  Size of the saved figure in pixels (at 300 pixels per inch).

## Value

A ggplot object.

## References

Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C., Nielsen, S.E.
(2015) Velocity of climate change algorithms for guiding conservation
and management. *Global Change Biology* 21, 997-1004.
[doi:10.1111/gcb.12736](https://doi.org/10.1111/gcb.12736)

## Examples

``` r
r0 <- terra::rast(nrows = 60, ncols = 30, xmin = 0, xmax = 3e5,
                  ymin = 0, ymax = 6e5, crs = "EPSG:32633")
now <- terra::init(r0, "y") / 1e5 + terra::init(r0, "x") / 3e5
names(now) <- "temp"
s <- climate_velocity_sensitivity(now, now + 1, interval = 50,
                                  bins = c(5, 10, 20, 40, 80))
plot_climate_velocity_sensitivity(s)
```
