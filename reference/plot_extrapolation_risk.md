# Plot the extrapolation flags of a projection

One map per method of
[`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md):
the cells it flags (outside a range, a new combination, far by MOP,
outside the area of applicability, supported by a single training point,
Shape above its threshold, never surveyed), and a map of how many
methods flag each cell, so that the methods can be compared on the same
projection.

## Usage

``` r
plot_extrapolation_risk(
  x,
  max_cells = 2e+05,
  base_size = 11,
  file = NULL,
  width = 3000,
  height = 2000
)
```

## Arguments

- x:

  An `extrapolation_risk` object.

- max_cells:

  Largest number of cells drawn.

- base_size:

  Base font size.

- file:

  Optional file(s) to save the plot to; the format follows the
  extension, a name without extension is saved as PNG and PDF.

- width, height:

  Size of the saved figure in pixels (PDF and SVG at 300 pixels per
  inch).

## Value

A ggplot object.

## References

Meyer, H., Pebesma, E. (2021) Predicting into unknown space? Estimating
the area of applicability of spatial prediction models. *Methods in
Ecology and Evolution* 12, 1620-1633.
[doi:10.1111/2041-210X.13650](https://doi.org/10.1111/2041-210X.13650)

## See also

[`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)

## Examples

``` r
# see ?extrapolation_risk
```
