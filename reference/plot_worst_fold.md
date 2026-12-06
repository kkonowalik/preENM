# Plot the worst-fold audit

`type = "profile"`: AUC and MAE against the distance from the training
records, geographic and environmental (Brenning 2022), one point per
distance class, with the number of records; `"effects"`: the
standardised difference (Cohen's d) of each predictor between the worst
fold and the training folds, with lines at \|d\| = 0.5 and 0.8;
`"strata"`: AUC per stratum, inside and outside the area of
applicability; `"importance"`: the importance profile over distance.

## Usage

``` r
plot_worst_fold(
  x,
  type = c("profile", "effects", "strata", "importance"),
  base_size = 11,
  file = NULL,
  width = 2400,
  height = 1350
)
```

## Arguments

- x:

  A `worst_fold` object.

- type:

  `"profile"`, `"effects"`, `"strata"` or `"importance"`.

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

Brenning, A. (2022) Spatial machine-learning model diagnostics: a
model-agnostic distance-based approach. *International Journal of
Geographical Information Science* 37, 584-606.
[doi:10.1080/13658816.2022.2131789](https://doi.org/10.1080/13658816.2022.2131789)

## See also

[`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md),
[`plot_folds()`](https://kkonowalik.github.io/preENM/reference/plot_folds.md)

## Examples

``` r
# see ?worst_fold
```
