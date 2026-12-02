# Plot the stabilisation of the environment with the extent

The change of the environment between consecutive extents and against
the largest extent, with the 5% critical value and the minimal extent,
from
[`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md).

## Usage

``` r
# S3 method for class 'm_minimal'
plot(x, base_size = 11, file = NULL, width = 2100, height = 1350, ...)
```

## Arguments

- x:

  An `m_minimal` object.

- base_size:

  Base font size.

- file:

  Optional file(s) to save the plot to; the format follows the
  extension, a name without extension is saved as PNG and PDF.

- width, height:

  Size of the saved figure in pixels (PDF and SVG at 300 pixels per
  inch).

- ...:

  Not used.

## Value

A ggplot object.

## References

Rotllan-Puig, X., Traveset, A. (2021) Determining the minimal background
area for species distribution models: MinBAR package. *Ecological
Modelling* 439, 109353.
[doi:10.1016/j.ecolmodel.2020.109353](https://doi.org/10.1016/j.ecolmodel.2020.109353)

## Examples

``` r
# see ?m_minimal
```
