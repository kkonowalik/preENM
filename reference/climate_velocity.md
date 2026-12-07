# Climate velocity: how far the present climate of each cell moves

**In plain words.** If the climate warms, how far must a population move
to keep the climate it lives in now? On a steep mountain slope the same
temperature may be found a few hundred metres uphill (a slow velocity);
on a plain it may lie hundreds of kilometres north (a fast one); on a
summit it may vanish altogether (no analogue left). Climate velocity
maps this for every cell, from the climate layers alone, without a
species or a model: a measure of exposure to climate change that sets
the scale against which species' range shifts
([`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md))
can be read.

## Usage

``` r
climate_velocity(
  present,
  future,
  interval,
  width = NULL,
  bins = 100,
  pca = NULL,
  n_axes = 2,
  n_sample = 1e+06,
  time_unit = "year",
  filename = "",
  overwrite = FALSE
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

- width:

  Bin width: one number (for one variable, or for all PCA axes) or one
  per variable (with `pca = FALSE`). `NULL` uses `bins`.

- bins:

  Number of equal intervals over the range of the first variable or axis
  (pooled over both periods), used when `width` is `NULL`; with
  `pca = FALSE`, over the range of each variable.

- pca:

  Replace several variables by principal components (default `TRUE` when
  there is more than one layer).

- n_axes:

  Number of principal components kept.

- n_sample:

  Maximum number of cells read (a regular grid).

- time_unit:

  Name of the unit of `interval`, for the printout.

- filename:

  Optional GeoTIFF for the two maps.

- overwrite:

  Overwrite `filename`.

## Value

A list of class `climate_velocity`: `maps` (a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
with layers `forward` and `backward`, km per unit of time; `Inf` where
no analogue exists in the extent), `summary` (per direction: the 5th,
25th, 50th, 75th and 95th percentiles of the finite velocities, as in
Table 1 of Hamann et al., weighted by cell area, and the shares of cells
with velocity 0 and without an analogue), `pca` (the loadings and
variance explained, with `pca = TRUE`) and `settings`. See
[`plot_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity.md)
and
[`write_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/write_climate_velocity.md).

## Details

**Forward and backward, in plain words.** The two terms come from Hamann
et al. (2015) and Carroll et al. (2015). *Forward* starts from today: a
population living here now, where will its climate be later? It is high
where today's climate leaves the place and the nearest place with that
climate later is far: the exposure of what lives there now, and infinite
where that climate disappears from the map. *Backward* starts from the
future: the climate this place will have, where is it found today? It is
high where the future climate of a place is far from anywhere that has
it now, so that organisms adapted to it would have to come from far away
(Hamann et al. use it to plan assisted migration), and infinite where
that climate is new. Forward is about losing the conditions of today;
backward about gaining new ones.

A check of the climate layers, before or beside any model: for every
cell, how far away the nearest cell lies whose climate in the other
period matches, divided by the time between the periods. This is the
distance-based velocity of climate change of Hamann et al. (2015),
computed in two directions:

- *forward* (present to future): from each present cell to the nearest
  cell with a matching future climate. It is the exposure of what lives
  there now: how far a population would have to move to keep its
  climate.

- *backward* (future to present): from each future cell to the nearest
  cell with a matching present climate. It is the distance from which
  organisms adapted to the future climate of the cell would have to
  come, which Hamann et al. use to prioritise assisted migration.

A cell with no match anywhere in the extent gets an infinite velocity:
its climate has no analogue in the other period (a disappearing climate
forward, a novel climate backward). A cell whose climate stays in the
same bin gets 0.

**Matching.** Given enough precision no two cells share a climate, so a
match is a shared bin. With one variable, values are binned by `width`
(in the units of the variable; Hamann et al. found 0.2 degrees C a good
width for mean annual temperature in western North America). With
several variables (`pca = TRUE`, the default), a principal component
analysis of the pooled present and future values (on the correlation
matrix) replaces them by `n_axes` uncorrelated axes, so that correlated
variables do not count twice, and all axes are binned with the same
width; by default `width` gives `bins` equal intervals over the first
axis (Hamann et al. used about 100 to 120 bins for the first of two
axes, Carroll et al. 2015 a width of 2 units). With `pca = FALSE`, each
variable is binned by its own width.

**What the choices do.** Narrower bins (more of them) raise every
velocity and, with several variables, the share of cells without an
analogue; wider bins lower them until most cells get 0 (Hamann et al.
2015, Fig. 2). More variables or axes raise the velocities too. The
smallest non-zero velocity is one cell (or sampled cell) divided by the
interval, so velocities depend on the resolution. Compare maps made with
the same variables, bins and resolution.

**What it is not.** Distances are straight lines, ignoring barriers and
the shape of the landscape between the cells, and matches outside the
extent are not seen, so a cell near the edge may get a larger velocity,
or an infinite one, than it would in a larger extent. Climate velocity
assumes that a population needs exactly its present climate (no
tolerance beyond the bin), so it is an upper bound on the movement a
species needs; the biotic velocity of a species, from its predicted
range
([`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
with `maps = TRUE`), assumes it tolerates every climate of its range and
is a lower bound (Carroll et al. 2015). The slope-based velocity of
Loarie et al. (2009), the temporal change divided by the local spatial
gradient, is not computed: it tends to infinity on flat ground and
misses climates that disappear from mountain tops, which the
distance-based method handles (Hamann et al. 2015).

**Memory.** Values are read at the cells of a regular grid of at most
`n_sample` cells (all cells when the raster is smaller), the same cells
in both periods, and the maps are returned on that grid.

**Status and what to vary.** Established (Hamann et al. 2015; Carroll et
al. 2015). The default of 100 bins follows the maps of Hamann et al.
(2015, Fig. 4); it is a choice, not a standard. Vary `bins` (or
`width`), the variables and `n_axes`, and the resolution.

## References

Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C., Nielsen, S.E.
(2015) Velocity of climate change algorithms for guiding conservation
and management. *Global Change Biology* 21, 997-1004.
[doi:10.1111/gcb.12736](https://doi.org/10.1111/gcb.12736)

Carroll, C., Lawler, J.J., Roberts, D.R., Hamann, A. (2015) Biotic and
climatic velocity identify contrasting areas of vulnerability to climate
change. *PLoS ONE* 10, e0140486.
[doi:10.1371/journal.pone.0140486](https://doi.org/10.1371/journal.pone.0140486)

Loarie, S.R., Duffy, P.B., Hamilton, H., Asner, G.P., Field, C.B.,
Ackerly, D.D. (2009) The velocity of climate change. *Nature* 462,
1052-1055.
[doi:10.1038/nature08649](https://doi.org/10.1038/nature08649)

## See also

[`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
and
[`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md)
for the velocity of a predicted range.

## Examples

``` r
# a temperature gradient of 1 degree per 100 km that warms by 1 degree
# in 50 years: the isotherms move 100 km in 50 years, 2 km per year
r0 <- terra::rast(nrows = 60, ncols = 30, xmin = 0, xmax = 3e5,
                  ymin = 0, ymax = 6e5, crs = "EPSG:32633")
now <- terra::init(r0, "y") / 1e5
names(now) <- "temp"
later <- now + 1
cv <- climate_velocity(now, later, interval = 50, width = 0.1)
cv
#> Climate velocity over 50 years: temp
#> 
#> IN SHORT
#> - Forward (exposure): the present climate of half of the area has its
#>   nearest future analogue within 100.0 km (median 2.00 km per year; 95th
#>   percentile 2.00). 0% keep their climate in place; 17% have no future
#>   analogue in the extent (disappearing climates).
#> - Backward (colonisation): the future climate of half of the area has its
#>   nearest present analogue within 100.0 km (median 2.00 km per year; 95th
#>   percentile 2.00); 15% have no present analogue in the extent (novel
#>   climates).
#> - Warning: more than 10% of the area has no analogue (preENM default, not
#>   from the literature). Narrow bins, many axes or a small extent produce
#>   this; widen the bins or enlarge the extent before reading the velocities.
#> 
#> - Velocities depend on the bins, the variables and the resolution; compare
#>   maps made with the same choices. Distances are straight lines within the
#>   extent, ignoring barriers. Climate velocity is an upper bound on the
#>   movement a species needs (it assumes no tolerance beyond the bin).
#> - Bins: width 0.1 (69 bins over the first variable). Read from 1800 cells,
#>   spaced 10.00 km: the smallest non-zero velocity is about 0.20 km per
#>   year.
plot_climate_velocity(cv)
```
