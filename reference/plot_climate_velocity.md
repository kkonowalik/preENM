# Plot climate velocity maps

Maps of the forward and backward climate velocity of
[`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md),
in classes on a logarithmic scale as in Hamann et al. (2015), with cells
that keep their climate (0) and cells without an analogue in the extent
shown apart. The legend gives the number and share of cells in each
class.

## Usage

``` r
plot_climate_velocity(
  x,
  direction = c("both", "forward", "backward"),
  base_size = 11,
  file = NULL,
  width = 2400,
  height = 1500
)
```

## Arguments

- x:

  A
  [`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md)
  result.

- direction:

  `"both"`, `"forward"` or `"backward"`.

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
now <- terra::init(r0, "y") / 1e5
names(now) <- "temp"
cv <- climate_velocity(now, now + 1, interval = 50, width = 0.1)
plot_climate_velocity(cv)
```
