# Plot a simulated accessible area

The mean number of accesses per cell over the replicates, the outline of
M and the records' cells.

## Usage

``` r
# S3 method for class 'm_simulation'
plot(x, base_size = 11, file = NULL, width = 2100, height = 1800, ...)
```

## Arguments

- x:

  An `m_simulation` from
  [`m_simulate()`](https://kkonowalik.github.io/preENM/reference/m_simulate.md).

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

Machado-Stredel, F., Cobos, M.E., Peterson, A.T. (2021) A
simulation-based method for selecting calibration areas for ecological
niche models and species distribution models. *Frontiers of
Biogeography* 13, e48814.
[doi:10.21425/F5FBG48814](https://doi.org/10.21425/F5FBG48814)

## Examples

``` r
# see ?m_simulate
```
