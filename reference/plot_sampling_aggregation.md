# Plot the spatial aggregation of records across grains

Morisita's index of the records relative to random points in the area
(`ratio`, 1 = random) at each grain, and of the target group when given.

## Usage

``` r
plot_sampling_aggregation(
  x,
  base_size = 11,
  file = NULL,
  width = 1800,
  height = 1200
)
```

## Arguments

- x:

  A `sampling_aggregation` object.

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

A ggplot object.

## References

Morisita, M. (1962) I-sigma-index, a measure of dispersion of
individuals. *Researches on Population Ecology* 4, 1-7.
[doi:10.1007/BF02533903](https://doi.org/10.1007/BF02533903)

## See also

[`sampling_aggregation()`](https://kkonowalik.github.io/preENM/reference/sampling_aggregation.md)

## Examples

``` r
# see ?sampling_aggregation
```
