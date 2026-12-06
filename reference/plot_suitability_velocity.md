# Plot suitability velocity maps

Maps of
[`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md)
in classes on a logarithmic scale, as
[`plot_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity.md),
with cells of velocity 0 and `Inf` shown apart and the number and share
of cells of each class in the legend.

## Usage

``` r
plot_suitability_velocity(
  x,
  layers = NULL,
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

- layers:

  The layers of `x$maps` to draw (default: all).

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
