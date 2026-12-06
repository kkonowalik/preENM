# Plot the sources of uncertainty of a prediction

`type = "components"`: each component rescaled to its percentile among
the cells (so that all share one scale; the values on their own scales
are in `x$raster`); `"index"`: the combined index; `"dominant"`: the
relatively worst source in each cell, with the number and share of
cells; `"both"`: index and dominant source side by side.

## Usage

``` r
plot_reliability_report(
  x,
  type = c("components", "index", "dominant", "both"),
  max_cells = 2e+05,
  base_size = 11,
  file = NULL,
  width = NULL,
  height = NULL
)
```

## Arguments

- x:

  A `reliability_report` object.

- type:

  `"components"`, `"index"`, `"dominant"` or `"both"`.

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

A ggplot, or for `type = "both"` invisibly a list of two.

## References

Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F., Hortal, J. (2021)
Using maps of biogeographical ignorance to reveal the uncertainty in
distributional data hidden in species distribution models. *Ecography*
44, 1743-1755.
[doi:10.1111/ecog.05793](https://doi.org/10.1111/ecog.05793)

## See also

[`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md)

## Examples

``` r
# see ?reliability_report
```
