# Plot the accuracy of a model by class of novelty

`type = "classes"`: each metric against the classes, from the best
supported to the most novel, with its interval and the limit (dashed);
the axis gives the numbers of presences and absences. For several taxa,
one grey line per taxon and their mean. `type = "map"`: where the
predictions meet the limit, miss it, or cannot be judged; for several
taxa, the number of taxa for which they fail or cannot be judged.

## Usage

``` r
plot_accuracy_by_novelty(
  x,
  type = c("classes", "map"),
  metrics = NULL,
  max_cells = 2e+05,
  base_size = 11,
  file = NULL,
  width = 2700,
  height = 1650
)
```

## Arguments

- x:

  An
  [`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
  result.

- type:

  `"classes"` or `"map"`.

- metrics:

  Metrics shown. Default: for `"classes"` all, for `"map"` the first one
  with a limit.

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

Bennion, M., Lundquist, C., Stephenson, F., Kelly, M., Mills, S.,
Brough, T. (2027) Examining the predictive performance of species
distribution models in poorly sampled spaces to support communication of
uncertainty. *Ecological Modelling* 525, 111960.
[doi:10.1016/j.ecolmodel.2026.111960](https://doi.org/10.1016/j.ecolmodel.2026.111960)

## See also

[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)

## Examples

``` r
set.seed(1)
d <- data.frame(obs = rbinom(900, 1, 0.3), novelty = runif(900))
d$pred <- plogis((1 - d$novelty) * 4 * (d$obs - 0.5) + rnorm(900))
a <- accuracy_by_novelty(d, "novelty", n_boot = 50)
plot_accuracy_by_novelty(a, metrics = c("AUC", "sensitivity"))
```
