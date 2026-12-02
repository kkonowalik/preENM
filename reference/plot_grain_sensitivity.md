# Plot how the modelling design changes with grain

Four panels against cell size: records kept after cell and environmental
thinning, the share of records too uncertain for the grain, the
agreement of the selected and passing variable sets with the finest
grain (Jaccard index), and the number of collinear variable pairs.

## Usage

``` r
plot_grain_sensitivity(
  x,
  base_size = 11,
  file = NULL,
  width = 2100,
  height = 1650
)
```

## Arguments

- x:

  A `grain_sensitivity` from
  [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md).

- base_size:

  Base font size.

- file:

  Optional file name(s) to save the figure; the format follows the
  extension, a name without extension is saved as PNG and PDF.

- width, height:

  Size of the saved figure in pixels (PDF and SVG at 300 pixels per
  inch).

## Value

A ggplot object (invisibly the saved file names when `file` is given).

## References

Henderson, A.F., Santoro, J.A., Kremer, P. (2023) Impacts of spatial
scale and resolution on species distribution models of American chestnut
(*Castanea dentata*) in Pennsylvania, USA. *Forest Ecology and
Management* 529, 120741.
[doi:10.1016/j.foreco.2022.120741](https://doi.org/10.1016/j.foreco.2022.120741)

## Examples

``` r
# \donttest{
# see ?grain_sensitivity
# }
```
