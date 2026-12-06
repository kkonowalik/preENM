# Plot a recalibration

The calibration curve of the withheld records before and after
recalibration (observed frequency per bin against the mean prediction,
with the line of perfect calibration) and the fitted mapping from the
original to the recalibrated prediction.

## Usage

``` r
plot_recalibrate(x, base_size = 11, file = NULL, width = 2100, height = 1650)
```

## Arguments

- x:

  A `recalibration` object.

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

Zadrozny, B., Elkan, C. (2002) Transforming classifier scores into
accurate multiclass probability estimates. *Proceedings of the 8th ACM
SIGKDD International Conference on Knowledge Discovery and Data Mining*,
694-699.
[doi:10.1145/775047.775151](https://doi.org/10.1145/775047.775151)

## See also

[`recalibrate()`](https://kkonowalik.github.io/preENM/reference/recalibrate.md),
[`plot_calibration()`](https://kkonowalik.github.io/preENM/reference/plot_calibration.md)

## Examples

``` r
# see ?recalibrate
```
