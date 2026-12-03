# Plot the sensitivity of the seasonal indices to their weights

One row per index: the rank correlation over the sampled cells between
each alternative weight function and the linear weights of
[`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md).
Dashed lines mark the grades of
[`weight_sensitivity()`](https://kkonowalik.github.io/preENM/reference/weight_sensitivity.md)
(0.7 and 0.9, preENM defaults). With regions, one panel per region.

## Usage

``` r
plot_weight_sensitivity(
  x,
  regions = TRUE,
  base_size = 11,
  file = NULL,
  width = 2400,
  height = 1500
)
```

## Arguments

- x:

  A result of
  [`weight_sensitivity()`](https://kkonowalik.github.io/preENM/reference/weight_sensitivity.md).

- regions:

  Show the regions as panels (if there are any).

- base_size:

  Base font size.

- file:

  Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
  `c("fig.png", "fig.pdf")`; the format follows the extension, and a
  name without extension is saved as PNG and PDF.

- width, height:

  Size of the saved figure in pixels (PDF and SVG at 300 pixels per
  inch).

## Value

A ggplot.

## References

Booth, T.H. (2022) Checking bioclimatic variables that combine
temperature and precipitation data before their use in species
distribution models. *Austral Ecology* 47, 1506-1514.
[doi:10.1111/aec.13234](https://doi.org/10.1111/aec.13234)

## Examples

``` r
r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12, ymin = 36,
                 ymax = 48, nlyrs = 12)
x <- terra::init(r[[1]], "x") / 12
y <- terra::init(r[[1]], "y")
season <- sin((1:12 - 4) / 12 * 2 * pi)
tmax <- terra::rast(lapply(1:12, function(m) 34 - 1.5 * (y - 36) +
                             11 * season[m]))
prec <- terra::rast(lapply(1:12, function(m) {
  20 + 80 * (1 - x) * pmax(-season[m], 0) + 80 * x * pmax(season[m], 0)
}))
plot_weight_sensitivity(weight_sensitivity(tmax, tmax - 10, prec))
```
