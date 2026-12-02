# Map the remedies for a truncated niche

M, the proposed extension and the sampled cells of the missing
conditions, coloured by donor region, from
[`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md).

## Usage

``` r
plot_truncation_remedy(
  x,
  base_size = 11,
  file = NULL,
  width = 2100,
  height = 1800
)
```

## Arguments

- x:

  A `truncation_remedy` object.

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

Goicolea, T. et al. (2025) Spatially-nested hierarchical species
distribution models to overcome niche truncation in national-scale
studies. *Ecography* 2025, e07328.
[doi:10.1111/ecog.07328](https://doi.org/10.1111/ecog.07328)

## Examples

``` r
# see ?truncation_remedy
```
