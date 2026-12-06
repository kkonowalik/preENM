# Plot the collector sensitivity of a background

`type = "spread"`: the coefficient of variation of each cell's
observer-weighted density over the identity assignments; `"confident"`:
the difference between the confident-only density and the mean over the
replicates (positive where the confident set records more).

## Usage

``` r
plot_collector_sensitivity(
  x,
  type = c("spread", "confident"),
  max_cells = 2e+05,
  base_size = 11,
  file = NULL,
  width = 1950,
  height = 1650
)
```

## Arguments

- x:

  A `collector_sensitivity` object.

- type:

  `"spread"` or `"confident"`.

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

Balej, P., Moudry, V., Prajzlerova, D., Gabor, L., Sillero, N.,
Rocchini, D., Simova, P. (2025) Species-observer link and kernel density
estimation of background points allow for sampling bias correction in
bird species distribution models. *Ecography* 2025, e08202.
[doi:10.1002/ecog.08202](https://doi.org/10.1002/ecog.08202)

## See also

[`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md)

## Examples

``` r
# see ?collector_sensitivity
```
