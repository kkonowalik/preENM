# Plot a benchmark of diagnostics

`type = "decision"`: for each diagnostic, how much error is removed by
masking the cells it distrusts, beyond masking the same share of the map
at random (0 = no better than random), against the share of the map
kept, mean over scenarios with intervals. `type = "error"`: the error
prediction score of each diagnostic per use, with intervals.
`type = "contrasts"`: the paired differences of the treatment contrasts.

## Usage

``` r
plot_benchmark_diagnostics(
  x,
  type = c("decision", "error", "contrasts"),
  use = "within",
  base_size = 11,
  file = NULL,
  width = 2100,
  height = 1500
)
```

## Arguments

- x:

  A
  [`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)
  result.

- type:

  `"decision"`, `"error"` or `"contrasts"`.

- use:

  For `"decision"`, the use (region) to draw.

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

Velazco, S.J.E., Rose, M.B., De Marco, P., Regan, H.M., Franklin, J.
(2024) How far can I extrapolate my species distribution model?
Exploring Shape, a novel method. *Ecography* 2024, e06992.
[doi:10.1111/ecog.06992](https://doi.org/10.1111/ecog.06992)

## Examples

``` r
units <- lapply(1:4, function(s) {
  sim <- simulate_enm_data(seed = s)
  err <- abs(sim$models[["GLM"]] - sim$truth)
  benchmark_unit(paste0("s", s), sim$truth, sim$models[["GLM"]],
                 diagnostics = list(ideal = err,
                                    noise = terra::init(err, "cell") %% 13))
})
b <- benchmark_diagnostics(units, split = NULL, n_boot = 200)
plot_benchmark_diagnostics(b)
```
