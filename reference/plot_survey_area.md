# Plot the survey area of a target group

The area shown to be surveyed by
[`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md),
with the thinned records of the target group and of the species, and
optionally the outline of an accessible area M.

## Usage

``` r
plot_survey_area(
  x,
  m = NULL,
  base_size = 11,
  file = NULL,
  width = 2100,
  height = 1800
)
```

## Arguments

- x:

  A `survey_area` object.

- m:

  Optional `m_area` object from
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
  drawn as an outline.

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

Barbosa, A.M. (2026) Spatially adaptive background delimitation
strategies for species distribution models with unevenly surveyed
occurrences. *Biodiversity Informatics* 20, 81-88.
[doi:10.17161/bi.v20i1.25045](https://doi.org/10.17161/bi.v20i1.25045)

## Examples

``` r
# see ?survey_area
```
