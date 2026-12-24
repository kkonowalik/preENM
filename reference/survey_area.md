# Where was the species looked for? The survey area of a target group

**In plain words.** Background points and pseudo-absences say "the
species could have been recorded here but was not". That is only true
where someone looked. The records of a target group (related taxa
recorded in the same way, by the same people) show where people looked.
`survey_area()` draws the area they cover, so that M, and the background
drawn in it, can be kept to ground that was demonstrably surveyed.

## Usage

``` r
survey_area(
  target,
  focal = NULL,
  method = c("spacing", "adaptive", "adaptive_width", "adaptive_invdist"),
  k = 5,
  link_km = 100,
  thin_km = 10,
  mult = 1,
  min_km = 1,
  weight = FALSE,
  barrier = NULL,
  barrier_km = 1,
  extent = NULL,
  crs = "auto",
  coords = NULL,
  points_crs = "EPSG:4326"
)
```

## Arguments

- target:

  Records of the target group: a data.frame with coordinates (lon/lat or
  detected column names), a CSV path, an `sf` object or a
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  of points.

- focal:

  Optional records of the species, added as evidence of survey (so that
  all of them lie inside the area).

- method:

  `"spacing"`, `"adaptive"`, `"adaptive_width"` or `"adaptive_invdist"`.

- k:

  For `"spacing"`: the neighbour whose distance sets the radius.

- link_km:

  Distance (km), or the result of
  [`linking_distance()`](https://kkonowalik.github.io/preENM/reference/linking_distance.md),
  within which records form one cluster (for `"spacing"`: within which a
  record needs `k` others not to count as isolated); `NULL` derives it
  from the records as the linking distance L of
  [`linking_distance()`](https://kkonowalik.github.io/preENM/reference/linking_distance.md).
  See
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md).

- thin_km:

  Thinning cell size (km); 0 = no thinning.

- mult:

  Multiplier of the radii.

- min_km:

  Smallest radius (km), that of isolated records.

- weight:

  Scale each cluster's radius by its number of records relative to the
  largest cluster (not for `"adaptive_invdist"`).

- barrier, barrier_km:

  Optional barriers and the width given to barrier lines, as in
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md).

- extent:

  Optional `c(xmin, xmax, ymin, ymax)` in longitude/latitude. Or
  anything with an extent: a raster, polygons, an `m_area`.

- crs:

  Equal-area projection, or `"auto"` (as in
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)).

- coords, points_crs:

  Coordinate columns and their CRS when `target` is a table.

## Value

An object of class `survey_area`: `area` (the surveyed area, `sfc` in
`crs`), `m` (the underlying `m_area` object, with the thinned records
and their clusters), `summary` (records, clusters, area) and `settings`.
Use it with
[`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
(`survey = `),
[`crop_to_m()`](https://kkonowalik.github.io/preENM/reference/crop_to_m.md)
(`m = x$area`),
[`plot_survey_area()`](https://kkonowalik.github.io/preENM/reference/plot_survey_area.md)
and
[`write_m_area()`](https://kkonowalik.github.io/preENM/reference/write_m_area.md)
(`x$m`).

## Details

**Method.** The records of the target group (and, with `focal`, those of
the species, which are evidence of survey too) are thinned to one per
`thin_km` cell and buffered:

- `"spacing"` (default): around every record, a circle as wide as the
  distance to its `k`-th nearest record, so the area follows where the
  group was recorded densely and reaches beyond its edge only by the
  local spacing of the records. A record with fewer than `k` others
  within `link_km` is isolated and keeps only a small circle (`min_km`):
  it shows that its own spot was visited, not the area around it. (A
  preENM method, in the spirit of Barbosa 2026.)

or with the spatially adaptive buffers of Barbosa (2026), around
clusters of records linked at `link_km`:

- `"adaptive"` (cluster mean distance): around each cluster, a buffer
  whose radius is the mean distance between its records, so extensive,
  well-recorded clusters reach further and isolated records keep only a
  small circle (`min_km`).

- `"adaptive_width"` (cluster width): the radius is half the width of
  the cluster, the narrowest band that holds its records; for elongated
  clusters along coasts, rivers or mountain ranges.

- `"adaptive_invdist"` (inverse distance): a buffer around every record
  whose radius grows with how close the other records are, needing no
  clusters.

Barbosa's radii grow with the extent of a whole cluster (or of all the
records), and a target group usually forms one large cluster: its buffer
then reaches hundreds of kilometres beyond the records and shows hardly
any ground as unsurveyed. Use them for sparse target groups or to
compare; `"spacing"` stays close to the records.

With `barrier`, clusters do not reach across barriers and the area is
cut at them (see
[`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)).
Holes are kept: an unrecorded hole inside the area is not shown to be
surveyed.

**Why a target group.** Barbosa (2026) infers survey from the species'
own records. Ground that was surveyed but where the species was not
found is then left out, although it is exactly the background that shows
where the species is absent, so the background comes to resemble the
presences. The records of a target group show survey wherever it
happened, whether or not the species was found.

**Status, assumptions and limits.** The adaptive buffers follow Barbosa
(2026); using them on a target group, and intersecting the result with M
([`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
with `survey`), is a preENM method. It assumes that the target group was
recorded where and how the species would have been: check it with
[`target_group_check()`](https://kkonowalik.github.io/preENM/reference/target_group_check.md).
A target group recorded far more widely than the species (e.g. common,
conspicuous taxa) shows survey where the species would not have been
noticed. The clustering distance `link_km` sets the scale: 100 km is the
default of `fuzzySim::getRegion()`, not an estimate from the data;
[`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
uses the species' linking distance L instead.

**What to vary.** `method`, `link_km`, `mult` and the target group
itself (e.g. stricter or looser groups of taxa), and `k`: a larger `k`
asks for more records nearby before a record counts as part of surveyed
ground, and widens the circles where it does (`k = 5` is a preENM
default, not from the literature).

## References

Barbosa, A.M. (2026) Spatially adaptive background delimitation
strategies for species distribution models with unevenly surveyed
occurrences. *Biodiversity Informatics* 20, 81-88.
[doi:10.17161/bi.v20i1.25045](https://doi.org/10.17161/bi.v20i1.25045)

Phillips, S.J., Dudik, M., Elith, J., Graham, C.H., Lehmann, A.,
Leathwick, J., Ferrier, S. (2009) Sample selection bias and
presence-only distribution models: implications for background and
pseudo-absence data. *Ecological Applications* 19, 181-197.
[doi:10.1890/07-2153.1](https://doi.org/10.1890/07-2153.1)

## See also

[`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
[`target_group_check()`](https://kkonowalik.github.io/preENM/reference/target_group_check.md),
[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)

## Examples

``` r
# a target group recorded well in the west, a few records in the east
set.seed(1)
target <- rbind(data.frame(lon = runif(300, 10, 14), lat = runif(300, 48, 52)),
                data.frame(lon = runif(5, 18, 22), lat = runif(5, 48, 52)))
focal <- data.frame(lon = runif(40, 11, 13), lat = runif(40, 49, 51))
sv <- survey_area(target, focal = focal, link_km = 100, thin_km = 5)
sv
#> Survey area of a target group (spacing)
#> 
#> IN SHORT
#> - The target group shows survey over 164 518 km2: 305 records and 40 of the
#>   species, 332 after thinning to 5 km. Each record covers the distance to
#>   its 5th nearest record (median 24 km); 5 isolated records, with fewer
#>   than 5 others within 100 km, keep only a circle of 1 km.
#> - The species' own records were added as evidence of survey, so all of them
#>   lie inside the area.
#> - Use it with delimit_m(survey = ) to keep the part of M that was surveyed,
#>   so that background points are drawn only where the species could have
#>   been recorded. Check first that the target group was recorded like the
#>   species (target_group_check()).
#> 
#> 
#> Isolated: fewer than k records within 100 km (the default clustering
#> distance of fuzzySim::getRegion(), not an estimate from the data). Radii:
#> the distance to the 5th nearest record (k = 5, a preENM default, not from
#> the literature); a preENM method in the spirit of the adaptive buffers of
#> Barbosa (2026). Holes are kept: they were not shown to be surveyed.
plot_survey_area(sv)

# M of the species cut to the surveyed area
m <- delimit_m(focal, link_km = 150, thin_km = 5, method = "buffer",
               buffer_km = 200, survey = sv)
m
#> Accessible area (M): method buffer
#> 
#> IN SHORT
#> - M covers 164 502 km2 and holds all records.
#> - Records up to 150 km apart count as linked, which gives 1 cluster.
#> 
#> Linking distance L = 150 km (set by hand); L2 = 150 km; 1 cluster(s) at L
#> Records: 40 read, 0 outside the extent or excluded, 40 after thinning to 5 km
#> Closing 0 km; holes filled: TRUE; corridors: FALSE
#> Survey area (survey_area object): 164 518 km2; it removed 104 705 km2
#> (38.9%) of the automatic M as not shown to be surveyed
#> 
#>             part area_km2 records_inside_pct
#>        automatic   164502                100
#>  added_by_expert        0                 NA
#>                M   164502                100
```
