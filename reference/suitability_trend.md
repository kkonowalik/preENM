# Where has suitability risen or fallen? Trends over a time series

**In plain words.** With predictions for many times, e.g. every 1000
years from the Last Glacial Maximum to today, or every decade to 2100, a
map of the trend shows at a glance where conditions have become more
suitable for the species, where less, and where they barely changed: the
expanding and retreating edges of its range, and its stable refugia.
`suitability_trend()` fits a straight line through the predictions of
every cell against time and maps its slope, the change it implies over
the whole period, and how well a straight line describes the series.
Romera-Romera et al. (2026) mapped such slopes from 22,000 years ago to
today to compare joint and single-species models.

## Usage

``` r
suitability_trend(
  x,
  times,
  threshold = NULL,
  stable = 0.05,
  per = 1,
  time_unit = "year",
  rescale = TRUE,
  filename = "",
  overwrite = FALSE
)
```

## Arguments

- x:

  A
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  of suitability, one layer per time, in the order of `times` (or file
  paths).

- times:

  The time of each layer, increasing (e.g. years, or years BP written as
  negative numbers so that they increase towards today).

- threshold:

  Optional suitability above which a cell counts as suitable: cells
  below it at every time are left out of the classes and the summary. A
  number (on 0-1, or on the scale of the maps) or a
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
  result.

- stable:

  Smallest `change` (on the 0-1 scale) counted as a gain or a loss.

- per:

  Time units per slope unit, e.g. 1000 for a slope per 1000 years.

- time_unit:

  Name of the time unit, for the printout and the plot.

- rescale:

  Bring the predictions to the 0-1 scale, with one scale for all periods
  (`TRUE`, `FALSE` or the scale as a number, e.g. 1000); see *Prediction
  scales* in
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md).

- filename:

  Optional file to write the result raster to.

- overwrite:

  Overwrite `filename`.

## Value

An object of class `suitability_trend`: `raster` (layers `slope`,
`change`, `difference`, `r2`, `class`), `summary` (cells, area and share
of the area of loss, little change and gain), `median_change` (over the
cells), `suitable` (cells above `threshold` at every time) and
`settings`. See
[`plot_suitability_trend()`](https://kkonowalik.github.io/preENM/reference/plot_suitability_trend.md)
and
[`write_suitability_trend()`](https://kkonowalik.github.io/preENM/reference/write_suitability_trend.md).

## Details

**What it computes, per cell** (cells with a value at every time):

- `slope`: the least-squares slope of suitability on time, per `per`
  time units (e.g. per 1000 years), using the actual times, which need
  not be evenly spaced;

- `change`: the change the line implies from the first to the last time
  (slope x length of the period), on the 0-1 scale of suitability;

- `difference`: the last prediction minus the first, without the line;

- `r2`: the share of the variance of the series that the line explains.
  A low `r2` with a small slope can hide a rise and a fall (suitable in
  the middle of the period only): look at the series of such cells;

- `class`: 1 = loss (`change` below `-stable`), 2 = little change, 3 =
  gain (`change` above `stable`).

Cells never suitable (below `threshold` at every time) are left out of
the classes, as in Romera-Romera et al. (2026), where they were shown
apart; without `threshold`, every cell counts.

The computation streams through the rasters with terra (weighted sums of
the layers), so large rasters are not read into memory at once.

**Status, assumptions and limits.** An established summary (the slope of
a linear regression), applied per cell as in Romera-Romera et al.
(2026); `change`, `r2`, the classes and the summary are preENM
additions, and `stable = 0.05` is a preENM default, not from the
literature. A straight line summarises the direction of change, not its
path; the trend inherits every assumption of the models and the climate
series (e.g. that the niche and the species' associations stay the same
over the period, and, for models with a spatial random level, today's
residual spatial pattern; see
[`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md)).

**What to vary.** The models (the trends of different algorithms or of
joint and single-species models side by side), `threshold`, `stable` and
the period (e.g. trends before and after the onset of the Holocene).

## References

Romera-Romera, D., Alba-Sanchez, F., Abel-Schaad, D., Svenning, J.-C.,
Nieto-Lugilde, D. (2026) Accounting for co-occurrences improves
projections of species dynamics from the LGM into the future. *Journal
of Biogeography* 53, e70440.
[doi:10.1111/jbi.70440](https://doi.org/10.1111/jbi.70440)

## See also

[`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md),
[`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)

## Examples

``` r
# suitability that rises in the west and falls in the east over 10 slices
r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20, ymin = 0,
                 ymax = 20)
xx <- terra::init(r, "x")
times <- seq(-9000, 0, by = 1000)                # years, towards today
s <- terra::rast(lapply(seq_along(times), function(i) {
  terra::clamp(0.5 + (10 - xx) / 20 * (i - 5.5) / 9, 0, 1)
}))
tr <- suitability_trend(s, times, threshold = 0.6, per = 1000)
tr
#> Suitability trend: 10 times from -9000 to 0 (year)
#> 
#> IN SHORT
#> - Of the area of the 240 cells suitable at some time (above 0.6)
#>   suitability rose in 50%, fell in 50% and changed little in 0% (change
#>   over the whole period beyond +/-0.05).
#> - Median change over the period: -0.00 on the 0-1 scale of suitability.
#> - Cells above the threshold: 120 at -9000, 120 at 0 (most: 120 at -9000).
#> 
#> slope = least-squares slope of suitability on time, per 1000 year(s);
#> change = slope x length of the period; difference = last minus first
#> prediction; r2 = share of the variance of the series explained by the line
#> (low with a small slope: look for a rise and a fall). stable = 0.05 is a
#> preENM default, not from the literature. Layers in x$raster;
#> plot_suitability_trend(x).
plot_suitability_trend(tr)
#> Warning: Raster pixels are placed at uneven horizontal intervals and will be shifted
#> ℹ Consider using `geom_tile()` instead.
```
