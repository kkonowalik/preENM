# Biotic velocity: how fast and in which direction a predicted distribution moves

**In plain words.** A model predicts the range of a species today and in
2070; the 2070 map lies further north. How fast must the range move, and
in which direction? `biotic_velocity()` answers in km per year: how far
the centre of the range moves, and, since the two edges of a range often
move differently (the northern edge may advance fast while the southern
edge barely retreats), how fast each edge moves; with an elevation
model, how fast the range climbs. With maps (`maps = TRUE`) it also
says, cell by cell, how far the nearest suitable cell of the other
period lies. These are properties of the two maps, telling how fast the
species would have to move to keep up, not how fast it can.

## Usage

``` r
biotic_velocity(
  x,
  times,
  thresholds = NULL,
  model = NULL,
  continuous = TRUE,
  margins = c(0.05, 0.95),
  axis = c("north", "east"),
  elevation = NULL,
  analog = TRUE,
  maps = FALSE,
  n_sample = 1e+06,
  time_unit = "year",
  rescale = TRUE,
  filename = "",
  overwrite = FALSE
)
```

## Arguments

- x:

  Prediction rasters
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or file paths), one layer per period, in the order of `times`: binary
  (0/1) or continuous.

- times:

  The time of each layer (e.g. the mid-year of each period), increasing.
  Velocities are per unit of `times`. The periods are named by the layer
  names, or by `times` when the layers are unnamed or share a name.

- thresholds:

  For continuous input: a
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
  result or a numeric vector, named (names = rules) or not (e.g.
  `seq(0.1, 0.9, 0.1)` to see how the velocity depends on the threshold,
  with `plot_biotic_velocity(type = "thresholds")`), on 0-1 or on the
  scale of `x`. Each threshold gives a binary weighting.

- model:

  For a
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
  result of several models, the model to use.

- continuous:

  For continuous input, also report the suitability-weighted velocities
  (always, when `thresholds` is `NULL`).

- margins:

  Two quantiles (0-1) of the cumulative weight that define the lower and
  upper margins along `axis`.

- axis:

  `"north"` (southern and northern margins) or `"east"` (western and
  eastern margins).

- elevation:

  Optional digital elevation model
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or path) for the elevational velocities; it is read at the sampled
  cells only.

- analog:

  Compute the analog (forward and backward) velocities for binary
  weightings.

- maps:

  Return the maps of forward and backward velocity of every pair of
  periods and binary weighting (`x$maps`), on the grid of the sampled
  cells. Needs binary maps, or `thresholds` for continuous predictions:
  with continuous suitability there is no "nearest suitable cell".

- n_sample:

  Maximum number of cells read (a regular grid).

- time_unit:

  Name of the unit of `times`, for the printout.

- rescale:

  For continuous input, bring the predictions to the 0-1 scale, with one
  scale for all periods (`TRUE`, `FALSE` or the scale as a number, e.g.
  1000); see *Prediction scales* in
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md).

- filename:

  Optional GeoTIFF for the maps.

- overwrite:

  Overwrite `filename`.

## Value

A list of class `biotic_velocity`:

- `velocity`: one row per pair of periods and weighting: `from`, `to`,
  `interval`, `pair` (`"consecutive"` or `"overall"`), `weighting`,
  `centroid_km`, `centroid_velocity` (km per unit of time), `bearing`,
  `direction` (compass point), `north_velocity` and `east_velocity`
  (signed components), `<lower>_margin_velocity` and
  `<upper>_margin_velocity` (e.g. `south_margin_velocity`), and with
  elevation `elevation_velocity`, `elevation_lower_velocity` and
  `elevation_upper_velocity`; for binary weightings with `analog`,
  `forward_median`, `forward_p95`, `backward_median`, `backward_p95` (km
  per unit of time) and `stayed` (share of the earlier suitable area
  still suitable); `change` is the change of centroid velocity from the
  previous consecutive pair, which shows acceleration;

- `positions`: one row per period and weighting: centroid (`lon`, `lat`,
  or `x`, `y` in km), margin coordinates, elevations, total weight,
  number of cells with weight, and `edge_lower`/`edge_upper` (the margin
  lies at the edge of the extent);

- `maps`: with `maps = TRUE`, a
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  with layers `forward_<from>-<to>` and `backward_<from>-<to>` (with the
  rule appended when there are several), in km per unit of time: 0 where
  a cell stays suitable, `Inf` where nothing is suitable in the other
  period, `NA` outside the suitable cells of the source period;

- `settings`.

See
[`plot_biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_biotic_velocity.md)
and
[`write_biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/write_biotic_velocity.md).

## Details

Given prediction rasters for two or more periods and the times they
represent, `biotic_velocity()` measures how fast, and in which
direction, the predicted distribution moves between consecutive periods:
its centroid, its two margins and, with a digital elevation model, its
elevation. No model is fitted: the input is the prediction rasters of
any software, as in
[`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md),
which summarises the same rasters as areas and Red List metrics, period
by period.

**What is measured** (per pair of consecutive periods, and from the
first to the last when there are more than two):

- the *centroid*: the weighted mean position of the distribution, its
  displacement in km per unit of time and its bearing (degrees clockwise
  from north), and the north-south and east-west components;

- the two *margins* along `axis` (by default the southern and northern
  margins): the coordinate at which the cumulative weight of the cells,
  ordered from south to north, reaches `margins[1]` and `margins[2]` (5%
  and 95% by default). Their velocities are signed (positive =
  northward, or eastward) and reported separately, since the leading and
  trailing margins often differ in speed and even in sign (Ordonez &
  Williams 2013, for the northern and southern boundaries of the core
  distributions of trees since the last glaciation; Lenoir & Svenning
  2015);

- with `elevation`, the weighted mean elevation and the lower and upper
  elevational margins (the same quantiles of elevation), in elevation
  units (usually m) per unit of time; positive = upslope;

- with binary weighting and `analog = TRUE`, the cell-by-cell *analog*
  velocities of Carroll et al. (2015), who applied the distance-based
  climate-velocity algorithm of Hamann et al. (2015) to predicted
  ranges: the forward velocity of a cell suitable in the earlier period
  is the distance to the nearest cell suitable in the later one (0 if it
  stays suitable), divided by the interval; the backward velocity of a
  cell suitable in the later period is the distance to the nearest cell
  suitable in the earlier one. They are summarised by their median and
  95th percentile over cells, weighted by cell area. Forward velocity
  speaks to how far populations must move to stay in suitable
  conditions, backward velocity to how far colonists must come from. A
  forward velocity is infinite when nothing is suitable in the later
  period. With `maps = TRUE` the two are also returned as maps, one
  value per cell, as in the maps of Carroll et al. (2015); they are
  straight-line distances, ignoring barriers. For continuous predictions
  without a threshold, see
  [`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md);
  for the velocity of the climate itself,
  [`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md).

**Forward and backward, in plain words** (terms of Hamann et al. 2015
and Carroll et al. 2015). *Forward* starts from the range of today: from
each cell suitable now, how far is the nearest cell suitable later? It
is 0 where the cell stays suitable and large where the range is lost
locally and populations would have to move far. *Backward* starts from
the range of the future: to each cell suitable later, how far is the
nearest cell suitable now? It is large in new parts of the range far
from the present one, which colonists would have to reach. Forward is
about the range being lost, backward about the range being gained.

**Binary or continuous weighting.** With binary maps (or continuous maps
cut at `thresholds`), every suitable cell has the same weight per unit
area: the centroid is that of the suitable area, and the margins are
those of the suitable area. With continuous predictions, each cell is
weighted by its predicted value times its area: the centroid is the
suitability-weighted centroid, every cell of the extent contributes, and
low values spread over a large extent pull the centroid and the margins
towards the middle of the extent. Continuous velocities are therefore
usually smaller than binary ones and depend on the scale of the
predictions (a cloglog and a logistic output of the same model give
different centroids). Both are reported when continuous predictions are
given with `thresholds` (`continuous = TRUE`); the spread over the rules
shows how much the velocity depends on the thresholding.

**What it is not.** The velocity is a geometric property of two maps,
not a dispersal prediction: it says how fast the species would have to
move to keep up with the predicted change, not how fast it can or will.
The centroid can stand still while both margins move, in opposite
directions (an expansion or contraction about a stable centre), so read
the margins, not the centroid alone; the printout says when this
happens. The result depends on the thresholding (above) and on the
extent: a margin that reaches the edge of the extent cannot move beyond
it, and the centroid of a continuous map depends on how much unsuitable
area the extent contains. The printout warns when a margin lies at the
edge. Compare velocities across scenarios, periods or models within one
extent and one weighting, not across studies. Cells that have values in
one period and none in another (a changing coastline or mask) move the
distribution too; use the same mask for every period.

**Geometry.** For rasters in longitude/latitude, the centroid is the
area-weighted mean on the sphere (the mean of the unit vectors), the
distance is the great-circle distance (radius 6371.0088 km) and the
bearing the initial bearing; margins are quantiles of latitude (or
longitude), converted to km along the meridian (or along the parallel of
the centroid). Cell areas are taken as proportional to the cosine of
latitude. For projected rasters, coordinates are used as they are, cells
are taken to have equal area (true for an equal-area projection) and the
bearing is relative to grid north, which is true north only on the
central meridian.

**Memory.** Values are read at the cells of a regular grid of at most
`n_sample` cells, the same cells in every period (all cells when the
raster is smaller). Positions and distances are then resolved to the
spacing of that grid (`settings$spacing_km`): the minimum non-zero
analog distance is one spacing (Hamann et al. 2015 note the same
dependence of the minimum velocity on the resolution). Raise `n_sample`
or crop to the region for a finer result.

**Status and what to vary.** Established: the centroid and margin
velocities are the usual measures of range shifts (Ordonez & Williams
2013; Lenoir & Svenning 2015) and are computed in the same way as by
`enmSdmX::bioticVelocity()` (Smith et al. 2023); the analog velocities
follow Carroll et al. (2015) and Hamann et al. (2015). The margin
quantiles of 5% and 95% are a preENM default (as among the quantiles of
enmSdmX), not from the literature. Vary the threshold rule and the
weighting, `margins` (e.g. 0.1 and 0.9) and `n_sample`.

## References

Carroll, C., Lawler, J.J., Roberts, D.R., Hamann, A. (2015) Biotic and
climatic velocity identify contrasting areas of vulnerability to climate
change. *PLoS ONE* 10, e0140486.
[doi:10.1371/journal.pone.0140486](https://doi.org/10.1371/journal.pone.0140486)

Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C., Nielsen, S.E.
(2015) Velocity of climate change algorithms for guiding conservation
and management. *Global Change Biology* 21, 997-1004.
[doi:10.1111/gcb.12736](https://doi.org/10.1111/gcb.12736)

Lenoir, J., Svenning, J.-C. (2015) Climate-related range shifts - a
global multidimensional synthesis and new research directions.
*Ecography* 38, 15-28.
[doi:10.1111/ecog.00967](https://doi.org/10.1111/ecog.00967)

Loarie, S.R., Duffy, P.B., Hamilton, H., Asner, G.P., Field, C.B.,
Ackerly, D.D. (2009) The velocity of climate change. *Nature* 462,
1052-1055.
[doi:10.1038/nature08649](https://doi.org/10.1038/nature08649)

Ordonez, A., Williams, J.W. (2013) Climatic and biotic velocities for
woody taxa distributions over the last 16 000 years in eastern North
America. *Ecology Letters* 16, 773-781.
[doi:10.1111/ele.12110](https://doi.org/10.1111/ele.12110)

Smith, A.B., Murphy, S.J., Henderson, D., Erickson, K.D. (2023)
Including imprecisely georeferenced specimens improves accuracy of
species distribution models and estimates of niche breadth. *Global
Ecology and Biogeography* 32, 342-355.
[doi:10.1111/geb.13628](https://doi.org/10.1111/geb.13628) (the
reference given for the enmSdmX package)

## See also

[`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md),
[`prediction_overlap()`](https://kkonowalik.github.io/preENM/reference/prediction_overlap.md),
[`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md)

## Examples

``` r
# a suitable band that moves 50 km north in 25 years (2 km per year)
r0 <- terra::rast(nrows = 60, ncols = 40, xmin = 0, xmax = 4e5,
                  ymin = 0, ymax = 6e5, crs = "EPSG:32633")
band <- function(top) {
  r <- terra::init(r0, 0)
  r[top:(top + 9), 10:30] <- 1
  r
}
x <- c(band(30), band(25), band(15))
names(x) <- c("2000", "2025", "2050")
v <- biotic_velocity(x, times = c(2000, 2025, 2050))
v
#> Biotic velocity: 3 periods (2000, 2025, 2050), 1 weighting (binary)
#> 
#> IN SHORT
#> - Between 2000 and 2050, under 'binary', the centroid moved 150.0 km to the
#>   north (bearing 0 degrees), 3.00 km per year.
#> - The northern margin moved north at 3.00 km per year and the southern
#>   margin moved north at 3.00 km per year.
#> - Cell by cell, 0% of the area suitable in 2000 is still suitable in 2050;
#>   the forward velocity (to the nearest cell suitable later) has median 2.00
#>   km per year and 95th percentile 3.00 km per year, the backward velocity
#>   (from the nearest cell suitable earlier) median 2.00 km per year and 95th
#>   percentile 3.00 km per year.
#> - Between consecutive periods the centroid velocity was 2.00 (2000-2025),
#>   4.00 (2025-2050) km per year: accelerating.
#> 
#> - This is a geometric property of the maps, not a dispersal prediction: how
#>   fast the species would have to move to keep up, not how fast it can. It
#>   depends on the thresholding and on the extent: compare scenarios within
#>   one extent, not across studies.
#> - Margins: the 5% and 95% quantiles of the cumulative weight along the
#>   north-south axis (preENM default, not from the literature). Read from
#>   2400 cells, spaced 10.00 km: positions are resolved to that spacing.
#>   Bearings are relative to grid north.
plot_biotic_velocity(v)

plot_biotic_velocity(v, type = "track")
```
