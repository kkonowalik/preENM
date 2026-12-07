# How much does climate velocity depend on the bins?

**In plain words.** Climate velocity matches the climate of each cell
with cells of "the same" climate in the other period, and "the same"
means falling in the same bin. Narrow bins demand a close match, so the
nearest match lies further away and velocities rise; with several
variables, more cells also find no match at all. Wide bins accept loose
matches, and velocities fall until most cells match themselves (0).
Hamann et al. (2015, Fig. 2) showed this dependence and chose the bin
width as small as possible while avoiding the noise of excessive
precision, and, with several variables, balancing precision against the
share of cells without an analogue. `climate_velocity_sensitivity()`
recomputes
[`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md)
over a range of bins (or widths) from one reading of the layers and
draws the same picture.

## Usage

``` r
climate_velocity_sensitivity(
  present,
  future,
  interval,
  bins = c(10, 25, 50, 100, 200, 400),
  width = NULL,
  pca = NULL,
  n_axes = 2,
  n_sample = 2e+05,
  time_unit = "year"
)
```

## Arguments

- present, future:

  Climate layers of the two periods
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or file paths) with the same layers (matched by name) on the same
  grid.

- interval:

  Time between the periods (e.g. 80 years between the means of 1961-1990
  and 2041-2070), in `time_unit`s.

- bins:

  Numbers of bins over the first variable or axis to try.

- width:

  Optional bin widths to try instead of `bins` (one width per setting,
  used on every axis).

- pca:

  Replace several variables by principal components (default `TRUE` when
  there is more than one layer).

- n_axes:

  Number of principal components kept.

- n_sample:

  Maximum number of cells read (a regular grid).

- time_unit:

  Name of the unit of `interval`, for the printout.

## Value

A list of class `climate_velocity_sensitivity`: `table` (one row per
setting and direction: bins, width, the 25th, 50th and 75th percentiles
of the velocity, and the shares of the area with velocity 0 and without
an analogue) and `settings`. See
[`plot_climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity_sensitivity.md).

## Details

**Reading it.** Look for a range of bins over which the median velocity
changes slowly and the share of cells without an analogue stays small;
the printout marks the settings at which more than 10% of the area has
no analogue or more than half keeps its bin (both preENM defaults, not
from the literature). Report the bins used, and the velocities at the
neighbouring settings as their sensitivity.

**Status and what to vary.** Established (Hamann et al. 2015, Fig. 2),
as a preENM sensitivity analysis (see
[sensitivity_analyses](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md)).
Vary the bins, the variables and `n_axes`.

## References

Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C., Nielsen, S.E.
(2015) Velocity of climate change algorithms for guiding conservation
and management. *Global Change Biology* 21, 997-1004.
[doi:10.1111/gcb.12736](https://doi.org/10.1111/gcb.12736)

## See also

[`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md)

## Examples

``` r
r0 <- terra::rast(nrows = 60, ncols = 30, xmin = 0, xmax = 3e5,
                  ymin = 0, ymax = 6e5, crs = "EPSG:32633")
now <- terra::init(r0, "y") / 1e5 + terra::init(r0, "x") / 3e5
names(now) <- "temp"
s <- climate_velocity_sensitivity(now, now + 1, interval = 50,
                                  bins = c(5, 10, 20, 40, 80))
s
#> Climate velocity at 5 bin settings, 50 years
#> 
#> IN SHORT
#> - The median forward velocity ranges from 0.40 to 1.84 km per year over 5
#>   bins (width 1.57) to 80 bins (width 0.0983); finer bins give larger
#>   velocities.
#> - Between 5 bins (width 1.57) and 80 bins (width 0.0983) neither happens;
#>   within that range the median changes from 0.40 to 1.84 km per year.
#>   Choose there, and report the neighbouring settings as the sensitivity.
#> 
#> - Thresholds of 10% without analogue and half the area unchanged are preENM
#>   defaults, not from the literature. Hamann et al. (2015, Fig. 2) show the
#>   same dependence.
#> 
#> A preENM sensitivity analysis: how much the result depends on the bin width
#> of the climate match. The others are listed in ?sensitivity_analyses.
plot_climate_velocity_sensitivity(s)
```
