# Range metrics of a predicted distribution

The usual end of a modelling workflow is a suitability map; what an
assessment needs are the measures of the range derived from it: its
extent and occupancy as used by the IUCN Red List (criterion B), its
area and its landscape structure (Curd et al. 2023). Today these are
obtained with ConR (Dauby et al. 2017) or by hand in a GIS.
`range_metrics()` computes them from binary maps, under every threshold
rule given, and reports how much they depend on the rule.

## Usage

``` r
range_metrics(
  x,
  thresholds = NULL,
  model = NULL,
  occurrences = NULL,
  occupied = FALSE,
  aoo_km = 2,
  threat_km = 10,
  shifts = 4,
  baseline = 1,
  equal_area = NULL,
  rescale = TRUE,
  coords = NULL,
  points_crs = "EPSG:4326",
  eoo_concave = NULL,
  crs = NULL
)
```

## Arguments

- x:

  Binary or continuous prediction rasters
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html),
  file paths, or a named list with e.g. an ensemble per period; see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)):
  one layer per projection.

- thresholds:

  For continuous input: a
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
  result or a named numeric vector (names = rules), on 0-1 or on the
  scale of `x`.

- model:

  For a
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
  result of several models, the model to use.

- occurrences:

  Optional records (data.frame with coordinates, `sf`, SpatVector or CSV
  path), for `occupied` and for the EOO of the records themselves
  (`settings$EOO_records_km2`, the minimum convex polygon of the
  occurrences, which is what IUCN assessments usually report; the EOO of
  the metrics is that of the predicted suitable area). Results of a
  filter or thinning are taken as they are (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- occupied:

  Keep only patches containing at least one record.

- aoo_km:

  Side of the AOO grid (km).

- threat_km:

  Side of the grid of locations (km).

- shifts:

  Number of grid origins tried per axis.

- baseline:

  The projection (layer name or number) changes are computed from.

- equal_area:

  Optional equal-area CRS for EOO, AOO and locations. Default: that of
  the raster when it is a Lambert azimuthal or Albers conic equal-area
  projection (e.g. EPSG:3035), else a Lambert azimuthal equal-area
  projection centred on the raster.

- rescale:

  For continuous input, bring the predictions to the 0-1 scale of the
  thresholds, with one scale for all projections (`TRUE`, `FALSE` or the
  scale as a number, e.g. 1000); see *Prediction scales* in
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md).

- coords:

  Optional names of the x/longitude and y/latitude columns when points
  are tabular. Detected automatically if `NULL`.

- points_crs:

  CRS of tabular coordinates (default WGS84, `"EPSG:4326"`).

- eoo_concave:

  Optional ratio (0-1) for a second, concave EOO (`EOO_concave_km2`):
  the concave hull of the suitable cells
  ([`sf::st_concave_hull()`](https://r-spatial.github.io/sf/reference/geos_unary.html),
  smaller = tighter; e.g. 0.3), widened by half a cell, kept between the
  AOO and the convex EOO. The minimum convex polygon of the IUCN
  overstates disjunct and fragmented ranges, and a concave (alpha-type)
  hull is the usual refinement (Burgman & Fox 2003); it is not the IUCN
  measure, so report it beside `EOO_km2`. `NULL` (default) = not
  computed.

- crs:

  Deprecated: the former name of `points_crs`, still accepted with a
  warning.

## Value

A list of class `range_metrics`: `metrics` (one row per projection and
rule), `change` (with several projections: absolute and relative
(proportional) change of each metric from the baseline, per rule; read
the relative one), `patches` (area of every patch), `categories` (the
criterion-B thresholds met by EOO, AOO and locations) and `settings`.

## Details

**Input.** Binary rasters (1 = suitable, 0 = unsuitable; one layer per
projection, e.g. present and future), or continuous predictions with
thresholds: a
[`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
result (all its rules are used) or a named vector, e.g.
`c(maxTSS = 0.42, p10 = 0.31)`. Each layer is a projection; each
projection is binarised under each rule.

**Metrics** (per projection and rule):

- `area_km2`: total suitable area.

- `EOO_km2`, extent of occurrence: the area of the minimum convex
  polygon around the suitable cells, in an equal-area projection; as in
  the IUCN guidelines, it is set to the AOO when smaller. A minimum
  convex polygon includes unsuitable gaps and grows with the extent of
  the sampling, so it overstates the range of a fragmented or disjunct
  distribution (Burgman & Fox 2003); read it as the IUCN measure, not as
  the area occupied.

- `AOO_km2`, area of occupancy: the number of cells of an `aoo_km` grid
  (2 x 2 km, the IUCN standard) that contain suitable area, times their
  area, in an equal-area projection. Cells coarser than the grid are
  subdivided first. The grid starts at the lower-left edge of the
  suitable cells and is shifted (`shifts` positions per axis); the
  smallest count is kept, as ConR does for locations.

- `locations`: the number of cells of a `threat_km` grid (the extent of
  a single threatening event; e.g. 10 km, Dauby et al. 2017) containing
  suitable area, also minimised over grid origins. This is a proxy: an
  IUCN location is defined by a single threatening event, which a grid
  can only approximate. EOO and AOO follow the IUCN definitions; the
  landscape metrics below are general range metrics, not IUCN criteria.

- Landscape structure (Curd et al. 2023): `n_patches` (8-neighbour
  connected suitable cells), `mean_patch_km2`, `median_patch_km2`,
  `largest_patch_km2`, `largest_patch_index` (largest patch as a
  percentage of the landscape, all cells with values), `edge_density` (m
  of edge between suitable and unsuitable cells per ha of landscape, as
  in FRAGSTATS), `mean_nn_km` (mean distance from each patch to the
  nearest other patch, edge to edge) and, for continuous input,
  `mean_patch_suitability`.

**What the area is, and what it is not.** Three quantities are easily
mistaken for one another:

- the *expected occupied area*, the sum over cells of cell area times
  the probability that the species occupies the cell. It needs
  calibrated occupancy probabilities, which the relative suitability of
  a presence-only model does not identify;

- an *integrated suitability index*, the sum of cell area times
  suitability, which has no unit of occupied area;

- the *thresholded suitable area*, the area of the cells at or above a
  threshold, which is what this function computes, under each rule.

Which one an application needs, and whether the data can give it, is the
question of fitness for purpose (Guillera-Arroita et al. 2015). EOO is
none of the three: it describes the spatial envelope of the range, not
an occupied area.

An estimate of the occupied area for the IUCN can be built as the area
of habitat times the prevalence, the share of habitat sites the species
occupies, estimated from presence-absence or occupancy data, or with
care from primary biodiversity records (Anderson 2023).

**Threshold sensitivity.** AOO and EOO under different binarisation
rules can cross Red List thresholds, so the category a map supports may
depend on the rule rather than on the species. The printout reports the
range of each metric over the rules and whether the criterion-B
thresholds they meet differ. This range measures how sensitive the
metrics are to the rule, not how far they are from the truth. Against a
known AOO, in data simulated for five Patagonian raptors, the AOO of
Maxent presence-background models correlated with the truth at r = 0.09
whatever the threshold, whereas integrated SDMs that model detection and
sampling reached r = 0.78, with credible intervals that covered the
truth at their nominal rate (McCabe et al. 2026; the truth was simulated
from an integrated model). The remedy for an accurate AOO is therefore
the observation model, not the choice of threshold rule. Nor does a
thresholded range follow the occurrences it was built from: in 148 Swiss
vascular plants, range sizes from SDMs failed to register simulated
local extinctions of 10-50% of the occurrences in most cases, and often
increased (Breiner et al. 2017).

**Occupied patches.** The predicted suitable area is not the occupied
area: suitable but unoccupied areas inflate EOO and AOO. With
`occupied = TRUE` only patches containing at least one record
(`occurrences`) are kept, closer to the IUCN practice of estimating
occupancy from known, inferred or projected sites.

**Red List thresholds** (IUCN 2012, criterion B): EOO below 100, 5000
and 20000 km^2 (CR, EN, VU; B1), AOO below 10, 500 and 2000 km^2 (B2),
and 1, at most 5 and at most 10 locations (condition a). Meeting a
threshold is not a listing: criterion B also needs at least two of the
conditions (a) to (c), and an assessment needs evidence on threats and
trends that a model cannot give.

**Projected changes.** With several projections, the change of every
metric from the `baseline` is reported. Species distribution models
foresaw fewer than a third of the extirpations observed over a century
of climate and land-use change, missed many colonisations, and predicted
extirpations that had not happened where change was largest (Auffret et
al. 2024): projected range changes are uncertain in both directions.
Read the proportional change (`relative`), not the absolute one: across
354 bird species back-cast to 1981, a common threshold and the default
logistic output overstated the effect of past climate change on range
size and could misplace where the range expands or contracts most, and
analysing proportional change avoided these biases (Smith & Levine
2025). The change is computed within each rule; setting the smallest
area under one rule against the largest under another is a contrast
between methods, not an uncertainty interval.

Memory: the suitable cells are read (with their coordinates); for large
rasters at fine resolution aggregate first, e.g. to 1 km.

## References

Burgman, M.A., Fox, J.C. (2003) Bias in species range estimates from
minimum convex polygons: implications for conservation and options for
improved planning. *Animal Conservation* 6, 19-28.
[doi:10.1017/S1367943003003044](https://doi.org/10.1017/S1367943003003044)

Curd, A., Chevalier, M., Vasquez, M., Boye, A., Firth, L.B., Marzloff,
M.P., Bricheno, L.M., Burrows, M.T., Bush, L.E., Cordier, C., Davies,
A.J., Green, J.A.M., Hawkins, S.J., Lima, F.P., Meneghesso, C.,
Mieszkowska, N., Seabra, R., Dubois, S.F. (2023) Applying landscape
metrics to species distribution model predictions to characterize
internal range structure and associated changes. *Global Change Biology*
29, 631-647. [doi:10.1111/gcb.16496](https://doi.org/10.1111/gcb.16496)

Dauby, G., Stevart, T., Droissart, V., Cosiaux, A., Deblauwe, V.,
Simo-Droissart, M., Sosef, M.S.M., Lowry, P.P., Schatz, G.E., Gereau,
R.E., Couvreur, T.L.P. (2017) ConR: an R package to assist large-scale
multispecies preliminary conservation assessments using distribution
data. *Ecology and Evolution* 7, 11292-11303.
[doi:10.1002/ece3.3704](https://doi.org/10.1002/ece3.3704)

Omar, K., Elgamal, I. (2021) IUCN Red List and species distribution
models as tools for the conservation of poorly known species: a case
study of endemic plants *Micromeria serbaliana* and *Veronica kaiseri*
in South Sinai, Egypt. *Kew Bulletin* 76, 477-496.
[doi:10.1007/s12225-021-09953-4](https://doi.org/10.1007/s12225-021-09953-4)

Auffret, A.G., Nenzen, H.K., Polaina, E. (2024) Underprediction of
extirpation and colonisation following climate and land-use change using
species distribution models. *Diversity and Distributions* 30, e13834.
[doi:10.1111/ddi.13834](https://doi.org/10.1111/ddi.13834)

IUCN (2012) *IUCN Red List Categories and Criteria: Version 3.1*. Second
edition. IUCN, Gland and Cambridge.

Guillera-Arroita, G., Lahoz-Monfort, J.J., Elith, J., Gordon, A.,
Kujala, H., Lentini, P.E., McCarthy, M.A., Tingley, R., Wintle, B.A.
(2015) Is my species distribution model fit for purpose? Matching data
and models to applications. *Global Ecology and Biogeography* 24,
276-292. [doi:10.1111/geb.12268](https://doi.org/10.1111/geb.12268)

McCabe, J.D., Johnson, J.A., Clare, J.D.J., Balza, U., Barber, D.R.,
Rivas-Fuenzalida, T., Ojeda, V.S., Santander, F., Sutton, L.J.,
Zambrano, B., McClure, C.J.W. (2026) Using integrated species
distribution models to improve range size metrics for IUCN Red List
assessments. *Diversity and Distributions* 32, e70271.
[doi:10.1111/ddi.70271](https://doi.org/10.1111/ddi.70271)

Breiner, F.T., Guisan, A., Nobis, M.P., Bergamini, A. (2017) Including
environmental niche information to improve IUCN Red List assessments.
*Diversity and Distributions* 23, 484-495.
[doi:10.1111/ddi.12545](https://doi.org/10.1111/ddi.12545)

Smith, J.R., Levine, J.M. (2025) Linking relative suitability to
probability of occurrence in presence-only species distribution models:
implications for global change projections. *Methods in Ecology and
Evolution* 16, 854-865.
[doi:10.1111/2041-210X.70003](https://doi.org/10.1111/2041-210X.70003)

Anderson, R.P. (2023) Integrating habitat-masked range maps with
quantifications of prevalence to estimate area of occupancy in IUCN
assessments. *Conservation Biology* 37, e14019.
[doi:10.1111/cobi.14019](https://doi.org/10.1111/cobi.14019)

## See also

[`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md),
[`write_range_metrics()`](https://kkonowalik.github.io/preENM/reference/write_range_metrics.md),
[`plot_range_metrics()`](https://kkonowalik.github.io/preENM/reference/plot_range_metrics.md);
[`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
for how fast and in which direction the range moves between projections

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
tab <- extract_predictions(sim$models[["GLM"]], sim$presence,
                           sim$absence)
th <- thresholds(tab, rules = c("maxSSS", "p10"))
rm <- range_metrics(sim$models[["GLM"]], th, aoo_km = 5, threat_km = 50)
#> The raster is in longitude/latitude: EOO, AOO and locations are computed in a Lambert azimuthal equal-area projection centred on it.
rm
#> Range metrics: 1 projection(s) x 2 threshold rule(s)
#> 
#> IN SHORT
#> - GLM: suitable area 255 571 km2 (p10) to 302 503 km2 (maxSSS); EOO 293 755
#>   km2 (p10) to 325 076 km2 (maxSSS); AOO 266 125 km2 (p10) to 308 150 km2
#>   (maxSSS); 133 locations (p10) to 143 locations (maxSSS); 3 to 11 patches.
#> - The spread over the rules shows how much the metrics depend on the rule,
#>   not how close they are to the true range: with presence-only models the
#>   AOO can be far from the truth under every rule (McCabe et al. 2026).
#> - EOO and AOO are computed from the whole predicted suitable area, which is
#>   larger than the occupied area; occupied = TRUE keeps only patches with
#>   records, closer to IUCN practice.
#> 
#>    rule threshold area_km2  EOO_km2 AOO_km2 locations n_patches
#>  maxSSS       0.8 302503.2 325076.3  308150       143         3
#>     p10       0.9 255571.1 293755.5  266125       133        11
#>  largest_patch_index edge_density mean_nn_km
#>                 66.0          0.1       13.0
#>                 55.5          0.2        8.9
#> 
#> EOO = minimum convex polygon of the suitable cells; AOO = 5 x 5 km grid cells
#> with suitable area; locations = 50 km grid cells (the extent of one threat);
#> both grids are placed to give the fewest cells, in an equal-area projection.
#> largest_patch_index = largest patch, % of the landscape; edge_density = m of
#> edge per ha of landscape; mean_nn_km = mean distance to the nearest other
#> patch. IUCN (2012) criterion B: EOO < 100 / 5000 / 20000 km2 and AOO < 10 /
#> 500 / 2000 km2 (CR / EN / VU), locations 1 / <= 5 / <= 10; a threshold met is
#> not a listing, which also needs conditions (a)-(c) and evidence on threats.
#> 
#> A preENM sensitivity analysis: how much the result depends on the threshold
#> rule. The others are listed in ?sensitivity_analyses.
```
