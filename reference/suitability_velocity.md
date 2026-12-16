# Suitability velocity: maps of velocity from continuous predictions

**In plain words.** For each place, how far away will equally good
conditions be? A cell with suitability 0.7 today may hold only 0.4 in
2070; the nearest cell that will offer at least 0.7 then may lie 80 km
away, so over 50 years its suitability moves at 1.6 km per year. Maps of
this velocity show where a population would have to move far to keep its
conditions (high values) and where it can stay (0), without choosing a
threshold that turns the prediction into suitable and unsuitable. The
backward map asks the reverse: how far colonists from equally suitable
places would have to come to a cell.

## Usage

``` r
suitability_velocity(
  x,
  times,
  method = c("levels", "gradient"),
  levels = "auto",
  tol = 0.02,
  max_levels = 256,
  n_sample = 1e+06,
  time_unit = "year",
  rescale = TRUE,
  filename = "",
  overwrite = FALSE
)
```

## Arguments

- x:

  Continuous prediction rasters
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or file paths), one layer per period, in the order of `times`.

- times:

  The time of each layer, increasing. The periods are named by the layer
  names, or by `times` when the layers are unnamed or share a name.

- method:

  `"levels"` (default) or `"gradient"`.

- levels:

  For `"levels"`: `"auto"` (default) or a number of levels.

- tol:

  For `levels = "auto"`: the relative change of the weighted median and
  90th percentile below which more levels are not added.

- max_levels:

  For `levels = "auto"`: the largest number of levels.

- n_sample:

  Maximum number of cells read (a regular grid).

- time_unit:

  Name of the unit of `times`, for the printout.

- rescale:

  Bring the predictions to the 0-1 scale, with one scale for all periods
  (`TRUE`, `FALSE` or the scale as a number, e.g. 1000); see *Prediction
  scales* in
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md).

- filename:

  Optional GeoTIFF for the maps.

- overwrite:

  Overwrite `filename`.

## Value

A list of class `suitability_velocity`: `maps` (a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html):
for `"levels"` layers `forward_<from>-<to>` and `backward_<from>-<to>`,
for `"gradient"` layers `gradient_<from>-<to>`, in km per unit of time),
`summary` (per pair of periods and layer: the 5th, 25th, 50th, 75th and
95th percentiles of the finite velocities weighted by suitability times
cell area, the weighted shares with velocity 0 and `Inf`, and the number
of levels), `convergence` (for `levels = "auto"`: the medians and 90th
percentiles at each number of levels tried) and `settings`. See
[`plot_suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_suitability_velocity.md).

## Details

**Forward and backward, in plain words** (terms of Hamann et al. 2015
and Carroll et al. 2015). *Forward* starts from today: for the
conditions a place offers now, how far away will equally good conditions
be later? High values mark places whose suitability is lost locally,
where populations would have to move far. *Backward* starts from the
future: for the conditions a place will offer, how far away were equally
good conditions earlier? High values mark newly suitable places that are
far from where the species could live before, so colonists would have to
come far. Forward is about losing suitable conditions; backward about
gaining them.

[`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
maps velocities from binary maps: the distance to the nearest cell
suitable in the other period. `suitability_velocity()` does the same for
continuous predictions, without choosing a threshold, by one of two
methods.

**`"levels"` (default): at least as suitable.** The forward velocity of
a cell with suitability *s* in the earlier period is the distance to the
nearest cell whose suitability in the later period is at least *s*,
divided by the interval: how far the cell's present suitability moves.
The backward velocity of a cell with suitability *s* in the later period
is the distance to the nearest cell at least as suitable in the earlier
period: how far colonists from equally suitable places would have to
come. A cell whose own suitability does not fall gets 0; a cell more
suitable than any cell of the other period gets `Inf`. This is the
binary velocity of Carroll et al. (2015) computed at every threshold at
once, each cell at its own value: no rule has to be chosen. Cells of low
suitability get small velocities, since many cells are at least as
suitable; the summaries are therefore weighted by suitability (times
cell area), so that they describe the velocity of the suitable part of
the map. A preENM method.

**Levels.** The search is run for a set of suitability levels: a cell is
matched to cells at least as suitable as the level just below its own
value, so distances are slightly underestimated, and they increase
towards the exact value as levels are added. Unlike the two-sided bins
of climate velocity
([`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md)),
finer levels therefore do not add noise; they only converge. With
`levels = "auto"`, the data decide: the levels are quantiles of the
positive suitabilities (so each holds the same number of cells), their
number is doubled from 8 until the weighted median and 90th percentile
of the forward velocity change by less than `tol` (relative; 2% by
default) between two steps, up to `max_levels`; the path is returned
(`convergence`). The tolerance is a preENM default, not from the
literature. A number gives that many levels.

**`"gradient"`: bioclimatic velocity.** The temporal change of
suitability divided by its spatial gradient, the velocity of climate
change of Loarie et al. (2009) applied to suitability as by Serra-Diaz
et al. (2014): the speed at which the iso-lines of suitability move. The
spatial gradient is that of the mean of the two maps (Horn's method, via
[`terra::terrain()`](https://rspatial.github.io/terra/reference/terrain.html));
cells without gradient get `Inf`. The method is local: it tends to
infinity where suitability is flat (large unsuitable or uniformly
suitable areas), and it does not see that the suitability of a summit
can vanish with nowhere to go, which the distance-based `"levels"`
method does (Hamann et al. 2015). It is given for comparison with
studies that used it.

**Limits.** Both are properties of two maps, not dispersal predictions.
Distances are straight lines within the extent, ignoring barriers, and
matches beyond the extent are not seen. The result depends on the scale
of the predictions (relative suitability from different algorithms or
outputs is not comparable) and on the resolution: values are read at a
regular grid of at most `n_sample` cells, the same in both periods, and
the smallest non-zero velocity is one sampled cell divided by the
interval. For the gradient method on longitude/latitude rasters, terra
measures the gradient with its own distance per degree, which can differ
from the great-circle distance by about 1%.

**Status and what to vary.** `"levels"`: a preENM method, the
threshold-free generalisation of the analog velocity of Carroll et al.
(2015). `"gradient"`: established (Loarie et al. 2009; Serra-Diaz et al.
2014). Compare the two methods, and `"levels"` with the binary
velocities of
[`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
under a threshold; vary `tol` or the number of levels and the
resolution.

## References

Carroll, C., Lawler, J.J., Roberts, D.R., Hamann, A. (2015) Biotic and
climatic velocity identify contrasting areas of vulnerability to climate
change. *PLoS ONE* 10, e0140486.
[doi:10.1371/journal.pone.0140486](https://doi.org/10.1371/journal.pone.0140486)

Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C., Nielsen, S.E.
(2015) Velocity of climate change algorithms for guiding conservation
and management. *Global Change Biology* 21, 997-1004.
[doi:10.1111/gcb.12736](https://doi.org/10.1111/gcb.12736)

Loarie, S.R., Duffy, P.B., Hamilton, H., Asner, G.P., Field, C.B.,
Ackerly, D.D. (2009) The velocity of climate change. *Nature* 462,
1052-1055.
[doi:10.1038/nature08649](https://doi.org/10.1038/nature08649)

Serra-Diaz, J.M., Franklin, J., Ninyerola, M., Davis, F.W., Syphard,
A.D., Regan, H.M., Ikegami, M. (2014) Bioclimatic velocity: the pace of
species exposure to climate change. *Diversity and Distributions* 20,
169-180. [doi:10.1111/ddi.12131](https://doi.org/10.1111/ddi.12131)

## See also

[`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
for binary maps and the centroid and margins,
[`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md)
for the climate itself.

## Examples

``` r
# a cone of suitability that moves 40 km north in 20 years
r0 <- terra::rast(nrows = 60, ncols = 40, xmin = 0, xmax = 4e5,
                  ymin = 0, ymax = 6e5, crs = "EPSG:32633")
cone <- function(row) {
  rc <- terra::rowColFromCell(r0, seq_len(terra::ncell(r0)))
  r <- terra::init(r0, 0)
  terra::values(r) <- pmax(0, 1 - sqrt((rc[, 1] - row)^2 +
                                        (rc[, 2] - 20)^2) / 10)
  r
}
sv <- suitability_velocity(c(cone(35), cone(31)), times = c(2000, 2020))
sv
#> Suitability velocity (at least as suitable): 2 periods (2000, 2020)
#> 
#> IN SHORT
#> - 2000-2020: the suitability of the cells moves with weighted median 1.12
#>   km per year (95th percentile 2.00); 36% keep or gain suitability in
#>   place, and 0% have no cell as suitable later in the extent. Backward:
#>   median 1.12 km per year, 0% more suitable than any earlier cell. 43
#>   levels.
#> - The number of levels was chosen by convergence: doubled from 8 until the
#>   weighted median and 90th percentile changed by less than 2% (preENM
#>   default, not from the literature).
#> 
#> - A geometric property of the maps, not a dispersal prediction;
#>   straight-line distances within the extent. Summaries are weighted by
#>   suitability, so they describe the suitable part of the map. Read from
#>   2400 cells, spaced 10.00 km.
plot_suitability_velocity(sv)
```
