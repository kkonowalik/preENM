# Plot the response curves of the groups, with their shared support

One panel per predictor: the standardised response curve of each group,
the support shared by all groups shaded, and the range only some groups
sampled marked by dotted lines at the limits of the shared support.

## Usage

``` r
plot_response_stability(
  x,
  variables = NULL,
  base_size = 11,
  file = NULL,
  width = 2700,
  height = 1500
)
```

## Arguments

- x:

  A `response_stability` object.

- variables:

  Optional subset of predictors (default: all, ranked by divergence).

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

Pleskova, Z., Jirousek, M., Peterka, T., Hajek, T., Dite, D., Hajkova,
P., Navratilova, J., Simova, A., Syrovatka, V., Hajek, M. (2015) Testing
inter-regional variation in pH niches of fen mosses. *Journal of
Vegetation Science* 27, 352-364.
[doi:10.1111/jvs.12348](https://doi.org/10.1111/jvs.12348)

## See also

[`response_stability()`](https://kkonowalik.github.io/preENM/reference/response_stability.md)

## Examples

``` r
# see ?response_stability
```
