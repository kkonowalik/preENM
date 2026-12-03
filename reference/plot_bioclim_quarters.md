# Map the quarters selected by bioclimatic variables

Maps from
[`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md):
the quarter a variable uses in each cell, with the boundaries where
neighbouring cells use different quarters, and the relative margin by
which the quarter won (0 = an exact tie between two seasons). The
boundaries are drawn on the map of quarters only, so that the low
margins along them stay visible on the other.

## Usage

``` r
plot_bioclim_quarters(
  x,
  index = NULL,
  type = c("both", "quarter", "margin"),
  boundaries = TRUE,
  max_cells = 5e+05,
  base_size = 11,
  file = NULL,
  width = NULL,
  height = NULL
)
```

## Arguments

- x:

  A result of
  [`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md).

- index:

  The variable to map (default: the first).

- type:

  `"both"` (side by side), `"quarter"` or `"margin"`.

- boundaries:

  Draw the boundaries in black on the map of quarters.

- max_cells:

  Largest number of cells drawn.

- base_size:

  Base font size.

- file:

  Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
  `c("fig.png", "fig.pdf")`; the format follows the extension, and a
  name without extension is saved as PNG and PDF.

- width, height:

  Size of the saved figure in pixels (PDF and SVG at 300 pixels per
  inch).

## Value

A ggplot, or for `type = "both"` invisibly a list of two.

## Details

Large rasters are drawn from a regular sample of at most `max_cells`
cells, and the boundaries are found on that sample, so on a coarse
sample they are approximate. The legend gives the cells of each quarter
in the sample of
[`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md),
with their share.

## References

Booth, T.H. (2022) Checking bioclimatic variables that combine
temperature and precipitation data before their use in species
distribution models. *Austral Ecology* 47, 1506-1514.
[doi:10.1111/aec.13234](https://doi.org/10.1111/aec.13234)

## Examples

``` r
r <- terra::rast(nrows = 20, ncols = 30, xmin = 0, xmax = 12, ymin = 40,
                 ymax = 48, nlyrs = 12)
x <- terra::init(r[[1]], "x") / 12
y <- terra::init(r[[1]], "y")
season <- sin((1:12 - 4) / 12 * 2 * pi)
tmean <- terra::rast(lapply(1:12, function(m) 29 - 1.5 * (y - 40) +
                              11 * season[m]))
spring <- exp(-((1:12 - 3)^2) / 2)
summer <- exp(-((1:12 - 8)^2) / 2)
prec <- terra::rast(lapply(1:12, function(m) {
  20 + 90 * (1 - x) * spring[m] + 90 * x * summer[m]
}))
bq <- bioclim_quarters(tmean, prec, indices = "bio8")
plot_bioclim_quarters(bq, type = "quarter")
```
