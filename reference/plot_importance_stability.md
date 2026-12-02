# Plot the stability of variable importance

The rank of every variable over runs (1 = most important), per
algorithm.

## Usage

``` r
plot_importance_stability(
  x,
  base_size = 11,
  file = NULL,
  width = 2100,
  height = 1350
)
```

## Arguments

- x:

  An `importance_stability` object.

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

Kendall, M.G., Babington Smith, B. (1939) The problem of m rankings.
*The Annals of Mathematical Statistics* 10, 275-287.
[doi:10.1214/aoms/1177732186](https://doi.org/10.1214/aoms/1177732186)

## See also

[`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)

## Examples

``` r
# see ?importance_stability
```
