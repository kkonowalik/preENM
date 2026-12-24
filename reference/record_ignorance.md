# Map of biogeographical ignorance from occurrence records

**In plain words.** Where many naturalists have recorded many species,
the lack of a record of your species probably means it is absent; where
hardly anyone has looked, it means nothing. `record_ignorance()` turns
the records of a reference group (e.g. all vascular plants of a GBIF
download) into a map of how little is known in each cell: how complete
the inventory is, how old the records are, and how reliable their
identifications. Use it to read a prediction with caution where
ignorance is high, or to decide where surveys would add most.

## Usage

``` r
record_ignorance(
  records,
  template,
  species = NULL,
  species_col = NULL,
  year = NULL,
  half_life = NULL,
  reliability = NULL,
  reliability_col = NULL,
  uncertainty = NULL,
  min_records = 50,
  radius_km = 50,
  env = NULL,
  suitability = NULL,
  threshold = 0.5,
  suitability_threshold = 0.5,
  coords = NULL,
  points_crs = "EPSG:4326",
  crs = NULL
)
```

## Arguments

- records:

  Records of the reference group (including the focal species): a
  data.frame or CSV path (e.g. a GBIF download), with coordinates and
  the other columns named below. Results of a filter or thinning are
  taken as they are (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- template:

  A raster defining the grid (e.g. 10 km cells; the result has one value
  per cell). Keep it coarse: every cell is interpolated.

- species:

  Optional name of the focal species (a value of the species column).

- species_col:

  Column with species names (default: `species`, else `scientificName`).

- year:

  Column with the year of collection (default `year` if present; `NULL`
  or `FALSE` to ignore age).

- half_life:

  Age (years) at which the age component falls to 0.5.

- reliability:

  Optional taxonomic reliability: a column with values 0-1, a named
  vector translating the values of `reliability_col`, one value per
  record (e.g. from
  [`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md)),
  or a
  [`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md)
  result (one weight per species, from its number of synonyms and
  infraspecific taxa).

- reliability_col:

  Column translated by a named `reliability`.

- uncertainty:

  Column with the coordinate uncertainty in metres (default
  `coordinateUncertaintyInMeters` if present; `FALSE` to ignore).

- min_records:

  Fewest records in a cell for its completeness.

- radius_km:

  Distance within which empty cells are interpolated.

- env:

  Optional predictor rasters: empty cells are then interpolated with the
  spatio-environmental distance of Tessarolo et al. (2021): geographic
  and environmental (standardised predictors) distances, each divided by
  its largest value in the area, combined as
  `space^0.5 x environment^0.5`.

- suitability:

  Optional suitability raster (or a path, or the result of
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md))
  to annotate.

- threshold:

  Ignorance above which a cell counts as not known.

- suitability_threshold:

  Suitability at or above which a cell counts as suitable (for `class`):
  a number, or a
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
  result. Maps on 0-100 or 0-1000 are brought to 0-1 first.

- coords, points_crs:

  Coordinate columns and their CRS (detected by default).

- crs:

  Deprecated: the former name of `points_crs`, still accepted with a
  warning.

## Value

An `ignorance_map` (see
[`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md));
`settings` lists the components used and their `scale`, `records` the
quality of each record, and `components` a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
with one layer per component, `limiting` (the weakest component per
cell) and `source` (see Details).

## Details

Builds a map of biogeographical ignorance from the records themselves
(e.g. a GBIF download of the reference group), following the components
of Tessarolo et al. (2021). Each record gets a quality from the
components available:

- **Completeness** of the inventory of its cell, from the species
  accumulation curve: `1 - f1 / N`, where `N` is the number of records
  of the group in the cell and `f1` the number of species recorded only
  once. `f1 / N` is the expected slope at the end of a randomised
  accumulation curve, the quantity Tessarolo et al. averaged over 100
  randomisations. Cells with fewer than `min_records` records have
  completeness 0 (Tessarolo et al. used 50 individuals). The same
  completeness, or the Chao2 estimator, picks the cells whose 0s can be
  trusted when a community matrix for joint models is built from records
  ([`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md);
  Romera-Romera & Nieto-Lugilde 2025).

- **Age** (`year`): a Gaussian decay with the time since the record, 1
  for the most recent record; `half_life` is the age at which it falls
  to 0.5 (default: half of the period spanned by the records, so the
  oldest records are the least informative, as in Tessarolo et al.).

- **Taxonomic reliability** (`reliability`): a value from 0 to 1 per
  record, e.g. by identifier class (Tessarolo et al. used 1, 0.9 and
  0.75 for taxonomists, experts and amateurs). Give a column, or a named
  vector translating the values of a column (e.g. `basisOfRecord` or a
  class of identifier), or one weight per species from the taxonomic
  complexity of its name
  ([`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md):
  the number of synonyms and of subspecies and varieties in World Flora
  Online or another backbone), or one weight per record approximated
  from what a GBIF download holds
  ([`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md):
  specimen or observation, GBIF flags of uncertain name matches, and
  optionally taxonomic complexity). These proxies are not published or
  validated: the printout says so when one is used, and identifier
  classes are better when you have them.

- **Precision** (`uncertainty`, e.g. `coordinateUncertaintyInMeters`):
  not in Tessarolo et al.; `min(1, (cell size / (2 x uncertainty))^2)`,
  roughly the share of the uncertainty circle that falls in the cell.

As in Tessarolo et al., the components of each record are added and
rescaled to 0-1 over all records, and ignorance is 1 minus that. A cell
with records of the focal `species` takes the ignorance of its best one;
a cell with records of other species only, the mean over species of
their best record (records of the group there make an absence of the
focal species informative). Cells without records are interpolated by
inverse squared distance from the cells with records within `radius_km`
(Tessarolo et al. used the range of spatial autocorrelation of the
predictors, see
[`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md));
farther cells get ignorance 1. The distance is geographic or, with
`env`, the spatio-environmental distance of Tessarolo et al. (geographic
and environmental distances, each rescaled to 0-1, combined as
`space^0.5 x environment^0.5`), so that records from similar
environments inform an empty cell more. As in Tessarolo et al., when a
focal `species` is given, the cells with its records carry half of the
weight.

**Which component drives ignorance where.** `components` holds a map of
each component (0-1, 1 = best): in a cell with records, the components
of the record(s) that set its value; in an empty cell, the components
interpolated with the same weights as the ignorance. They therefore add
up to the ignorance exactly:
`ignorance = 1 - (sum of components - lo) / span`, with `lo` and `span`
in `settings$scale` (cells beyond `radius_km` have ignorance 1 and no
components). The layer `limiting` names the component with the lowest
value in each cell, and `source` says whether the value comes from
records of the species, records of the group, interpolation, or nothing
within `radius_km`. See `plot_ignorance(x, "components")`.

Each component can be left out: `year = FALSE`, `uncertainty = FALSE`
and no `reliability`. A `half_life` of `Inf` gives every record the same
age weight, the same map as `year = FALSE`. Completeness is always used.

**Limits.** Completeness uses the expected final slope of the
accumulation curve (`f1 / N`) instead of the mean over 100 randomised
curves of Tessarolo et al.; the two agree in expectation. The classes of
identifiers behind taxonomic quality are rarely in GBIF downloads;
[`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md)
and
[`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md)
approximate them, but the proxies are not validated, and expert-coded
classes are better. Interpolation is by inverse squared distance within
`radius_km`, as in Tessarolo et al., so cells farther from every record
have ignorance 1.

**What to vary.** `half_life`, `min_records` and the reliability
weights: read the broad pattern of the map, which should be stable
across them.

## References

Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F., Hortal, J. (2021)
Using maps of biogeographical ignorance to reveal the uncertainty in
distributional data hidden in species distribution models. *Ecography*
44, 1743-1755.
[doi:10.1111/ecog.05793](https://doi.org/10.1111/ecog.05793)

Romera-Romera, D., Nieto-Lugilde, D. (2025) Should we exploit
opportunistic databases with joint species distribution models?
Artificial and real data suggest it depends on the sampling
completeness. *Ecography* 2025, e07340.
[doi:10.1111/ecog.07340](https://doi.org/10.1111/ecog.07340)

## See also

[`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md),
[`plot_ignorance()`](https://kkonowalik.github.io/preENM/reference/plot_ignorance.md)

## Examples

``` r
set.seed(1)
rec <- data.frame(lon = runif(600, 10, 12), lat = runif(600, 50, 51),
                  species = sample(paste0("sp", 1:30), 600, TRUE),
                  year = sample(1950:2020, 600, TRUE))
rec <- rec[rec$lon < 11.5, ]                  # the east is unrecorded
grid <- terra::rast(xmin = 10, xmax = 12, ymin = 50, ymax = 51,
                    resolution = 0.1, crs = "EPSG:4326")
ig <- record_ignorance(rec, grid, species = "sp1", min_records = 5,
                       radius_km = 20)
ig
#> Biogeographical ignorance (from 454 records: completeness, age; interpolated within 20 km)
#> 
#> IN SHORT
#> - 86% of the cells have an ignorance above 0.5: there, the records of the
#>   reference group are few, old, imprecise or from incomplete inventories,
#>   so missing records of the species say little.
#> - Where ignorance is high, the weakest component is completeness in 81%,
#>   age in 2% of the cells (the rest lie beyond 20 km of any record).
#> - 16% of the cells are interpolated from cells with records and 15% lie
#>   beyond 20 km of any record (ignorance 1); the components are in
#>   x$components.
#> 
#> Ignorance 0 = well recorded, 1 = nothing recorded (Tessarolo et al. 2021: per
#> record, the components are added and rescaled to 0-1 over all records; a cell
#> takes its best record of the focal species, or the mean over the other
#> species; empty cells are interpolated within 20 km). The threshold of 0.5 is
#> a preENM default, not from the literature.
plot_ignorance(ig)
```
