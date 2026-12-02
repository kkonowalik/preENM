# Plot how much the environment of each record varies when jittered

One point per record: its coordinate uncertainty against the largest
relative range of the predictors over the replicates, coloured by
whether it exceeds `max_rel`.

## Usage

``` r
plot_jitter(x, base_size = 11, file = NULL, width = 2100, height = 1350)
```

## Arguments

- x:

  A `jittered_records` from
  [`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md)
  (with `env`).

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

Gabor, L. et al. (2023) Species distribution models affected by
positional uncertainty in species occurrences can still be ecologically
interpretable. *Ecography* 2023, e06358.
[doi:10.1111/ecog.06358](https://doi.org/10.1111/ecog.06358)

## Examples

``` r
# see ?jitter_uncertainty
```
