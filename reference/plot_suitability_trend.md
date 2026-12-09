# Map the trend of suitability over a time series

`layer = "change"` (default): the change over the whole period implied
by the trend, on a diverging scale (brown = loss, green = gain), with
cells never suitable in grey. `"slope"`, `"difference"` and `"r2"` map
the other layers; `"class"` maps loss, little change and gain, with
their counts and shares.

## Usage

``` r
plot_suitability_trend(
  x,
  layer = c("change", "slope", "difference", "r2", "class"),
  max_cells = 5e+05,
  base_size = 11,
  file = NULL,
  width = 2400,
  height = 1800
)
```

## Arguments

- x:

  A `suitability_trend` from
  [`suitability_trend()`](https://kkonowalik.github.io/preENM/reference/suitability_trend.md).

- layer:

  `"change"`, `"slope"`, `"difference"`, `"r2"` or `"class"`.

- max_cells:

  Cells drawn at most (a regular sample of larger rasters).

- base_size:

  Base font size.

- file:

  Optional file name(s) to save the figure; the format follows the
  extension, a name without extension is saved as PNG and PDF.

- width, height:

  Size of the saved figure in pixels.

## Value

A ggplot object (invisibly the saved file names when `file` is given).

## References

Romera-Romera, D., Alba-Sanchez, F., Abel-Schaad, D., Svenning, J.-C.,
Nieto-Lugilde, D. (2026) Accounting for co-occurrences improves
projections of species dynamics from the LGM into the future. *Journal
of Biogeography* 53, e70440.
[doi:10.1111/jbi.70440](https://doi.org/10.1111/jbi.70440)

## Examples

``` r
# see ?suitability_trend
```
