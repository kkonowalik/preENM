# Plot niche contiguity

`type = "space"`: the climatic space of
[`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md),
with the available climate, the limit of the niche, the part of that
limit contiguous with the limit of the available climate and, for a
`projection`, the conditions that appear and disappear; the legend gives
the number and share of cells of each class, and the records are drawn
on top. `type = "variables"`: each variable against the first (or
`axis`) principal component, for the available climate and the records,
with the records in contiguous cells marked, which shows which variables
carry the contiguity.

## Usage

``` r
plot_niche_contiguity(
  x,
  type = c("space", "variables"),
  projection = NULL,
  axis = 1,
  base_size = 11,
  file = NULL,
  width = 2400,
  height = 1800
)
```

## Arguments

- x:

  A
  [`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md)
  result.

- type:

  `"space"` or `"variables"`.

- projection:

  For `type = "space"`, the projection whose appearing and disappearing
  conditions are drawn (default: the first, if any).

- axis:

  For `type = "variables"`, the axis (1 or 2) on the x axis.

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

Chevalier, M., Broennimann, O., Guisan, A. (2024) Climate change may
reveal currently unavailable parts of species' ecological niches.
*Nature Ecology & Evolution* 8, 1298-1310.
[doi:10.1038/s41559-024-02426-4](https://doi.org/10.1038/s41559-024-02426-4)

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
nc <- niche_contiguity(sim$presence, sim$env)
plot_niche_contiguity(nc)

plot_niche_contiguity(nc, type = "variables")
#> Error in data.frame(variable = v, score = d[[ax]], value = d[[v]], what = what,     stringsAsFactors = FALSE): arguments imply differing number of rows: 1, 0
```
