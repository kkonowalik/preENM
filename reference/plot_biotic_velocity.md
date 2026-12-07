# Plot biotic velocity

Three views of a
[`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
result:

- `"shift"` (default): the position of the centroid and of the two
  margins along the axis (km north, or east, of the southern, or
  western, edge of the extent) against time, each segment labelled with
  its velocity; the slopes are the velocities, so margins that move at
  different speeds or in opposite directions are seen at once;

- `"track"`: the track of the centroid in map coordinates, with the
  period at each point and the velocity and compass direction on each
  segment;

- `"velocity"`: the velocities of the centroid (its component along the
  axis) and of the margins for each pair of consecutive periods;

- `"map"`: with `biotic_velocity(maps = TRUE)`, the maps of forward and
  backward velocity in classes on a logarithmic scale, as in Hamann et
  al. (2015) and Carroll et al. (2015), with cells that stay
  suitable (0) and cells with no suitable cell in the extent shown
  apart; the legend gives the number and share of cells in each class.

## Usage

``` r
plot_biotic_velocity(
  x,
  type = c("shift", "track", "velocity", "map", "thresholds"),
  weighting = NULL,
  layers = NULL,
  style = c("continuous", "classes"),
  base_size = 11,
  file = NULL,
  width = 2100,
  height = 1500
)
```

## Arguments

- x:

  A
  [`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
  result.

- type:

  `"shift"`, `"track"`, `"velocity"`, `"map"` or `"thresholds"`.

- weighting:

  The weightings to show (default: all); one panel each.

- layers:

  For `type = "map"`, the layers of `x$maps` to draw (default: all).

- style:

  For `type = "map"`: `"continuous"` (a continuous logarithmic colour
  bar, as in Hamann et al. 2015, with cells without a suitable cell in
  black) or `"classes"` (logarithmic classes with their counts in the
  legend).

- base_size:

  Base font size.

- file:

  Optional file path(s) to save the figure; the format follows the
  extension, and a name without extension is saved as PNG and PDF.

- width, height:

  Size of the saved figure in pixels (at 300 pixels per inch).

## Value

A ggplot object.

## Details

- `"thresholds"`: with continuous predictions and several `thresholds`,
  the velocities of the centroid, the two margins and, cell by cell, the
  median forward and backward velocity, against the threshold, from the
  first period to the last: how much the result depends on where
  suitable begins (the counterpart, for predictions, of the bin width in
  [`climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity_sensitivity.md)).

## References

Ordonez, A., Williams, J.W. (2013) Climatic and biotic velocities for
woody taxa distributions over the last 16 000 years in eastern North
America. *Ecology Letters* 16, 773-781.
[doi:10.1111/ele.12110](https://doi.org/10.1111/ele.12110)

Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C., Nielsen, S.E.
(2015) Velocity of climate change algorithms for guiding conservation
and management. *Global Change Biology* 21, 997-1004.
[doi:10.1111/gcb.12736](https://doi.org/10.1111/gcb.12736)

## Examples

``` r
r0 <- terra::rast(nrows = 60, ncols = 40, xmin = 0, xmax = 4e5,
                  ymin = 0, ymax = 6e5, crs = "EPSG:32633")
band <- function(top, n = 10) {
  r <- terra::init(r0, 0)
  r[top:(top + n - 1), 10:30] <- 1
  r
}
x <- c(band(30), band(25, 14), band(15, 20))
v <- biotic_velocity(x, times = c(2000, 2025, 2050))
plot_biotic_velocity(v)

plot_biotic_velocity(v, type = "track")

plot_biotic_velocity(v, type = "velocity")
```
