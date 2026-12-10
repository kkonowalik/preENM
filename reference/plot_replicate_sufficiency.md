# Plot how the Monte Carlo error falls with more runs and background sets

Figures of
[`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md):

## Usage

``` r
plot_replicate_sufficiency(
  x,
  type = c("designs", "components", "map"),
  algorithms = FALSE,
  layer = c("error", "flip"),
  base_size = 11,
  file = NULL,
  width = 2100,
  height = 1500
)
```

## Arguments

- x:

  A `replicate_sufficiency` object.

- type:

  `"designs"`, `"components"` or `"map"`.

- algorithms:

  For `"designs"`: one panel per algorithm too.

- layer:

  For `"map"`: `"error"` or `"flip"`.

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

## Details

- `"designs"`: the Monte Carlo error of the target (the quantile of the
  error over cells, or its largest value over variables or metrics)
  against the number of background sets, one line per number of runs per
  set, with the tolerance (dashed), the pilot (circle) and the cheapest
  design that reaches the tolerance (diamond). With `algorithms = TRUE`,
  one panel per algorithm as well.

- `"components"`: the standard deviation between background sets and
  between runs within a set, per algorithm and for the ensemble (median
  over units, bars from the 25th to the 75th percentile).

- `"map"`: the error of the pilot ensemble mean in every sampled cell
  (needs coordinates, as from a raster), or with `layer = "flip"` the
  probability that the cell would change class.

## References

Koehler, E., Brown, E., Haneuse, S.J.-P.A. (2009) On the assessment of
Monte Carlo error in simulation-based statistical analyses. *The
American Statistician* 63, 155-162.
[doi:10.1198/tast.2009.0030](https://doi.org/10.1198/tast.2009.0030)

## Examples

``` r
# see ?replicate_sufficiency
```
