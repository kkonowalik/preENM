# Plot how niche breadth and shape change with grain

`type = "scaling"`: the niche breadth, the univariate breadths and the
shape at each grain, relative to the finest grain (1 = no change), on
log2 axes. A dotted line shows the breadth with the duplicates in a cell
kept, when
[`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md)
removed them. With thinning replicates, bands show the 2.5-97.5% range
of the runs. `type = "ellipses"`: the niche at each grain in the space
of the first two variables, drawn as the ellipse that holds 95% of a
normal distribution with the covariance of the records, over the records
at the finest grain.

## Usage

``` r
plot_niche_scaling(
  x,
  type = c("scaling", "ellipses"),
  base_size = 11,
  file = NULL,
  width = 2400,
  height = 1600
)
```

## Arguments

- x:

  A `niche_scaling` from
  [`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md).

- type:

  `"scaling"` or `"ellipses"`.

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

Lu, M., Jetz, W. (2026) The spatial scaling of species' climatic niche
geometry. *Global Ecology and Biogeography* 35, e70350.
[doi:10.1111/geb.70350](https://doi.org/10.1111/geb.70350)

## Examples

``` r
sim <- simulate_enm_data(seed = 1, n_presence = 300)
ns <- niche_scaling(sim$presence, sim$env, factors = c(1, 2, 4, 8),
                    verbose = FALSE)
plot_niche_scaling(ns)

plot_niche_scaling(ns, type = "ellipses")
```
