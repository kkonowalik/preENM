# Plot suitability velocity maps

`type = "map"`: the maps of
[`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md),
as
[`plot_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity.md)
(see `style`). `type = "convergence"`: for `levels = "auto"`, the
weighted median and 90th percentile of the forward velocity against the
number of levels tried: coarse levels underestimate, and the curve
flattens as the answer converges (the counterpart of the bin-width
sensitivity of Hamann et al. 2015, Fig. 2).

## Usage

``` r
plot_suitability_velocity(
  x,
  type = c("map", "convergence"),
  layers = NULL,
  style = c("continuous", "classes"),
  base_size = 11,
  file = NULL,
  width = 2400,
  height = 1500
)
```

## Arguments

- x:

  A
  [`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md)
  result.

- type:

  `"map"` or `"convergence"`.

- layers:

  The layers of `x$maps` to draw (default: all).

- style:

  `"continuous"` (default): a continuous colour bar on a logarithmic
  scale, as in the maps of Hamann et al. (2015), with cells without a
  match in black; `"classes"`: logarithmic classes with the number and
  share of cells of each in the legend.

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

Serra-Diaz, J.M., Franklin, J., Ninyerola, M., Davis, F.W., Syphard,
A.D., Regan, H.M., Ikegami, M. (2014) Bioclimatic velocity: the pace of
species exposure to climate change. *Diversity and Distributions* 20,
169-180. [doi:10.1111/ddi.12131](https://doi.org/10.1111/ddi.12131)

## Examples

``` r
r0 <- terra::rast(nrows = 40, ncols = 30, xmin = 0, xmax = 3e5,
                  ymin = 0, ymax = 4e5, crs = "EPSG:32633")
a <- terra::init(r0, "y") / 4e5
sv <- suitability_velocity(c(a, a * 0.9), times = c(0, 50))
plot_suitability_velocity(sv)
```
