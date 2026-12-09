# Plot the completeness of the cells and the matrix it gives

`type = "map"`: the completeness of every cell that can be judged, with
the cells kept as sites outlined. `type = "threshold"`: how the number
of sites and the presences of the rarest species change with the
completeness threshold, with the 50% and 75% of Romera-Romera &
Nieto-Lugilde (2025) marked.

## Usage

``` r
plot_community_matrix(
  x,
  type = c("map", "threshold"),
  base_size = 11,
  file = NULL,
  width = 2400,
  height = 1700
)
```

## Arguments

- x:

  A `community_matrix` from
  [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md).

- type:

  `"map"` or `"threshold"`.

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

Romera-Romera, D., Nieto-Lugilde, D. (2025) Should we exploit
opportunistic databases with joint species distribution models?
Artificial and real data suggest it depends on the sampling
completeness. *Ecography* 2025, e07340.
[doi:10.1111/ecog.07340](https://doi.org/10.1111/ecog.07340)

## Examples

``` r
# see ?community_matrix
```
