# Records and the accessible area

Cleaning and matching the occurrence records, delimiting the calibration
area (M) and cutting the predictor rasters to it.

## 1. Point filtering

[`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
removes records unsuitable for niche modelling with a fixed, ordered
list of transparent rules. It is designed especially for **GBIF
downloads**, but works on any table with coordinates: tests whose
columns are missing are skipped. Nothing is removed silently. Each
record keeps the **first** test it failed in the `reason` column and is
kept only if it passes every active test, so every decision can be
checked.

| Group | Tests (in order) | Needs |
|----|----|----|
| Names | `name_unmatched` (not resolved, or only above the genus), `name_synonym_conflict` (resolves to an accepted name other than the target; hybrid names), `rank_conflict` (only the genus, or an infraspecific taxon out of scope) | the columns of [`match_names()`](https://kkonowalik.github.io/preENM/reference/match_names.md), `target_taxon` |
| Records and metadata | `invalid_coordinates`, `absence_record` (`occurrenceStatus` `ABSENT` or `NOT_DETECTED` in presence-only data), `duplicate`, `grid_cell_centre` (atlas cell centres recognised from the uncertainty), `gbif_issue`, `basis_of_record`, `establishment_means`, `coord_uncertainty`, `coarse_decimals`, `garden_text`, `settlement_text`, `locality_is_country`, `too_old`, `manual_exclude`, `excluded_dataset` | GBIF columns |
| Gridded datasets | `grid_uncertainty_block`, `lattice_dataset`, `stacked_dataset` (atlas or grid data recognised per dataset) | `datasetKey` |
| CoordinateCleaner | `country_mismatch`, `coordinatecleaner` (centroids, institutions, zeros, GBIF HQ, urban areas) | the CoordinateCleaner package |
| Layers | `outside_range`, `at_sea` / `on_water`, `no_climate_data`, `built_up`, `cropland`, `ghs_dense`, `ghs_building_nearby` | range polygon, shoreline, climate, land-cover rasters |
| Isolation and climate | `isolated_climate_outlier`, `small_isolated_cluster`, `climate_limit`, `climate_soft_limit` (beyond a soft limit, kept only with a climatic refuge nearby, e.g. a valley below cold mountains) | climate raster, thresholds |

**You choose the tests and thresholds.** Two presets give sensible
defaults: `"strict"` for presence records used in modelling, and
`"lenient"` for delimiting the accessible area (M). Climate thresholds
depend on the species, so they are off until you set them. Whether a
land-cover layer holds fractions (0-1) or percentages is judged from its
largest value; if a region has hardly any of it, say so with
`layer_units = "percent"` or `"fraction"`.

``` r

library(preENM)

occ <- read_gbif("0020328-260928105237408.zip")       # your GBIF download

settings <- filter_settings(
  "strict",
  max_coord_unc_m = 1000,
  climate_limit = 22, climate_soft_limit = 16,         # deg C, warmest quarter
  refuge_limit = 11, refuge_radius_km = 10,            # e.g. an arctic-alpine plant
  target_taxon = "Dryas octopetala",                   # accepted name
  drop_tests = "too_old")                              # switch tests off/on

layers <- filter_layers(
  range    = "range_polygon.shp",                      # optional, any CRS
  land     = download_shoreline("data/coast"),         # GSHHG, downloaded once
  climate  = "CHELSA_bio10_1981-2010_V.2.1.tif",
  built    = download_landcover("built", "data"),      # ESA WorldCover ~1 km
  cropland = download_landcover("cropland", "data"))

occ <- match_names(occ, kingdom = "Plantae")          # names against GBIF

res <- filter_occurrences(occ, settings, layers,
                          exclude_ids = c("1701093660"),   # gbifID lists
                          keep_ids    = c("2571281411"))
res                                    # records removed per test
filter_report(res, by = "countryCode") # which tests remove records where
filter_sensitivity(res, "climate", c(16, 18, 20, 22, 24))  # choose thresholds
record_fate(res, c("2571281411", "1701093660"))
write_filter_results(res, "results", "species_strict")       # CSV files
clean <- kept(res)                     # the kept records as a table
```

The next steps take `res` itself as well, e.g. `delimit_m(res)`: preENM
reads the kept records from it. The same holds for the result of a
thinning
([`?step_results`](https://kkonowalik.github.io/preENM/reference/step_results.md)).

Only tests whose data you supply are run; the others are listed as
skipped. Optional helpers download the layers:
[`download_shoreline()`](https://kkonowalik.github.io/preENM/reference/download_shoreline.md),
[`download_landcover()`](https://kkonowalik.github.io/preENM/reference/download_landcover.md)
and
[`aggregate_ghs()`](https://kkonowalik.github.io/preENM/reference/aggregate_ghs.md)
(settlement layers for your region from the GHS-BUILT-S file, which you
download once from the JRC). See
[`?filter_occurrences`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
and
[`?filter_settings`](https://kkonowalik.github.io/preENM/reference/filter_settings.md)
for every test and threshold.

**Is the name right?** Records arrive under synonyms, outdated names,
misspellings, genus-only, aggregate and hybrid names. Cleaning pipelines
differ most in how they treat them, and none found misidentified
specimens without expert knowledge (Fuehrding-Potschkat et al. 2022,
*Ecology and Evolution* 12, e9168); records that could not be
confidently assigned to the accepted taxon are best excluded and the
losses documented (Lipinski 2026, *Conservation* 6, 40).
[`match_names()`](https://kkonowalik.github.io/preENM/reference/match_names.md)
resolves each distinct name once against a backbone and adds the matched
and accepted name, the accepted species, rank, status, match type
(exact, fuzzy, higher rank, none), confidence and flags for synonyms,
hybrids, aggregates, higher-rank and fuzzy matches:

- `backbone = "gbif"` (default; rgbif), `"checklistbank"` (a
  ChecklistBank dataset, by default the Catalogue of Life) or a Darwin
  Core taxon table such as the World Flora Online backbone, matched
  locally without internet;
- results are cached for the session and, with `cache_file`, across
  sessions, so a large download is looked up only once;
- for GBIF downloads the verbatim name is matched by default, so you see
  what GBIF’s own interpretation did.

The three name tests then come first in
[`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md).
Which infraspecific taxa belong to the unit you model is yours to
declare, not a fixed rule: in polyploid complexes cytotypes are often
recorded under an aggregate or a species name.

``` r

settings <- filter_settings(
  "strict",
  target_taxon = "Aus bus",                           # accepted name(s)
  infraspecific_include = c("Aus bus subsp. bus",     # in scope
                            "Aus bus subsp. cus"),
  infraspecific_exclude = "Aus bus subsp. dus",       # always out
  aggregates_in_scope = TRUE,                         # "Aus bus agg." kept
  accept_fuzzy = FALSE)                               # misspelled: removed
```

**Different data, different tests.** For records of several kinds (see
`data_type` in
[`merge_occurrences()`](https://kkonowalik.github.io/preENM/reference/merge_occurrences.md)),
give
[`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
a list of settings named by data type,
e.g. `list(presence_only = filter_settings("strict"), presence_absence = filter_settings("lenient", drop_tests = "coarse_decimals"))`;
see [section
16](https://kkonowalik.github.io/preENM/articles/design-checks.html#preparing-data-for-integrated-models).

**Relation to CoordinateCleaner.** Its standard tests are called, not
re-implemented, so please also cite Zizka et al. (2019), *Methods in
Ecology and Evolution* 10: 744-751. The other tests are specific to
`preENM`: atlas grid detection, gridded datasets, coordinate decimals,
text clues, shoreline distance, settlement, range, climate and
isolation.

### 1.1 Who are the retained records from? Provenance and citation

Filtering does not remove records evenly across data providers: an atlas
dataset on a lattice, or a provider with coarse coordinates, can lose
most of its records.
[`record_provenance()`](https://kkonowalik.github.io/preENM/reference/record_provenance.md)
accounts for the removals by provider (GBIF `datasetKey`, with its
institution): records submitted, retained and removed, retention, the
share of the raw and of the final data, and the test at which each
provider’s records were lost (`x$stages`; every row sums to the records
submitted). It also reports whether filtering changed the composition of
the providers (the share of the retained records that would have to come
from other providers to match the raw data, and Cramer’s V between
provider and fate) and names the providers whose shares changed most.

``` r

pv <- record_provenance(res)                      # res from filter_occurrences()
pv                                                # composition change, lost providers
record_provenance(res, final = th)                # with a later step: th from thin_environment()
res$data$period <- ifelse(res$data$year < 2000, "before 2000", "from 2000")
record_provenance(res, group = "period")          # provider turnover between periods
ct <- cite_occurrences(res)                       # datasets of the retained records
write_provenance(pv, "results", citations = ct)
```

The composition matters beyond citation. When the contributing
institutions changed between two periods and recorded different
habitats, contributor turnover confounded a temporal comparison of
recorded habitats (Mao et al. 2026, *Plants* 15, 2933): with `group`,
the association between provider and group among the retained records is
the diagnostic to check before comparing the groups.

[`cite_occurrences()`](https://kkonowalik.github.io/preENM/reference/cite_occurrences.md)
lists the datasets of the retained records only, with their counts
(providers whose records were all removed are not cited), and fetches
their titles, DOIs and citations with rgbif when it is installed and
online. Reporting standards ask for the source, download DOI and date of
the records, and for the final dataset after cleaning (Feng et al. 2019,
*Nature Ecology & Evolution* 3, 1382-1395; Zurell et al. 2020,
*Ecography* 43, 1261-1277). For a filtered GBIF download, GBIF asks for
a derived dataset with its own DOI, registered with a table of dataset
keys and counts:
[`write_provenance()`](https://kkonowalik.github.io/preENM/reference/write_provenance.md)
writes it (`_derived_dataset.csv`).

## 2. Accessible area (M)

[`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
draws the area the species could have reached (the M of the BAM
diagram), where background points are drawn and to which the predictors
are clipped. Instead of choosing buffer radii by hand, one number is
derived from the records: the **linking distance L**. The thinned
records are joined by single-linkage clustering (their minimum spanning
tree). Gaps within a continuous range are sampling gaps; gaps between
separate parts of the range are much longer. L is the last link before
the largest jump in the sorted links (searched between 100 and 600 km by
default). Everything else follows from L: buffers of L/2 join every
chain of records linked at L into one patch.

L is a spatial connectivity threshold derived from the records, not a
dispersal distance. It depends on how densely the range was recorded as
well as on the species, and the largest gap between records need not be
a barrier to dispersal (nor every barrier the largest gap). The default
search range of 100 to 600 km suits continental ranges; for narrow
endemics, island species or very mobile animals set `link_search` to the
scale of the range, and check that L is stable under other `thin_km` and
`link_search` values (`thin_km = 0` uses every distinct place, without
thinning). If too few links fall within `link_search` to find a jump,
[`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
stops and lists the longest links instead of choosing a value; with
`link_fallback = "upper"` it takes the upper end of the range, marked as
a fallback in every printout. The methods below are alternative
hypotheses about accessibility, best compared side by side with
[`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md).

A long link may be a sampling gap (nobody looked) or a real gap (people
looked and did not find the species), and the records alone cannot tell
them apart: in simulations, sparse records joined populations that were
truly separate in up to 40% of runs (`validation/`). Give `effort`, a
raster of recording effort such as the records of a target group per
cell
([`gbif_effort_rasters()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_rasters.md)),
and every long link is tested: the number of records expected in the gap
along it is the effort there times the records per unit of effort around
the records. If several were expected and none was recorded (Poisson
probability of none below `effort_alpha`, 0.05), the gap is taken as
real, a derived L is lowered below it and no corridor crosses it; a gap
nobody recorded stays a possible sampling gap. The records per unit of
effort are counted around each link, so parts of the range recorded at
different rates are each judged by their own. In the simulations, a
recorded gap between populations that sparse records had joined in 40%
of runs kept them apart in every run, and a gap nobody recorded changed
nothing. A gap of unsuitable habitat is real for the records but may
still be crossed by dispersal: leave such links untested with
`effort_min_km`, set somewhat above the distance between records across
the gap (records lie farther apart than its edges).

``` r

eff <- gbif_effort_rasters(target_table, extent = ext)   # or any effort raster
m <- delimit_m(pres, effort = eff$n_records)
m                                   # says whether L was lowered, and from what
```

[`linking_stability()`](https://kkonowalik.github.io/preENM/reference/linking_stability.md)
shows how much L depends on these choices: it recomputes L at every
combination of thinning grain and search range, and on subsamples that
drop a fifth of the records at random or mostly from densely recorded
areas (as if the range were recorded less intensively there). An L that
moves by more than a quarter rests on the recording pattern as much as
on the range, and alternative M then deserve as much weight.

| Method | What it draws |
|----|----|
| `"delaunay"` (default) | Delaunay triangles with all edges up to L, plus L/2 buffers, closed by L/2, holes filled. Follows concave outlines; e.g. the M of alpine plant *Dryas octopetala* in Europe (L = 340 km). The closing also joins clusters whose records are up to about 2L apart, including area that may have been accessible though the records do not show it; `closing_mode = "strict"` closes each cluster on its own, so the patches of M are the clusters linked at L. |
| `"cluster_hull"` | convex (or concave, `hull_ratio < 1`) hull of each cluster linked at L: fills hollows inside a cluster automatically |
| `"convex_hull"` | one convex hull around all records: the most generous M |
| `"buffer"` | buffers of fixed radius (`buffer_km`), e.g. as a reference |
| `"regions"` | the biogeographic units that hold records (Barve et al. 2011): ecoregions, biomes or, for freshwater taxa, river basins (e.g. HydroBASINS) given as `regions`, those with at least `region_min` records, optionally cut to buffers of `region_buffer_km` around the records. [`download_regions()`](https://kkonowalik.github.io/preENM/reference/download_regions.md) fetches RESOLVE ecoregions (the update of the WWF ecoregions), biomes and realms, the botanical countries and other levels of the TDWG scheme for plants, and HydroBASINS |
| `"simulation"` | dispersal simulated from the records over the landscape (`env`), with a niche ellipsoid, a dispersal kernel and optional barriers (Machado-Stredel et al. 2021, *Frontiers of Biogeography* 13, e48814; [`m_simulate()`](https://kkonowalik.github.io/preENM/reference/m_simulate.md)): it models accessibility explicitly, but its result depends on the niche, kernel and barrier assumptions |
| `"adaptive"` | spatially adaptive buffers for unevenly surveyed areas (Barbosa 2026, *Biodiversity Informatics* 20): each cluster linked at L buffered by the mean distance between its records, isolated records by a small circle (`adaptive_min_km`), so unsurveyed land is not pulled into M; generous for one large, well-surveyed cluster |
| `"adaptive_width"` | as `"adaptive"`, but each cluster buffered by half its width, the narrowest band that holds its records (Barbosa’s “cluster width”): for elongated clusters along coasts, rivers or mountain ranges, where the mean distance would reach far beyond the band recorded |
| `"adaptive_invdist"` | a buffer around every record whose radius grows with how close the other records are, scaled by the mean distance between all records (Barbosa’s “inverse distance”): no clusters and no L, for ranges whose records thin out towards the edges |

``` r

eco <- download_regions("ecoregions", path = "data", extent = c(-10, 40, 35, 72))
m_eco <- delimit_m(pres, method = "regions", regions = eco, region_min = 3)
bc <- download_regions("wgsrpd3", path = "data")     # botanical countries
```

**Barriers.** Two groups of records a few tens of kilometres apart are
joined by L even when a mountain chain, a large lake, a sea strait, a
city or a motorway lies between them. Give such barriers as polygons or
lines (`barrier`; lines are widened to `barrier_km`, 1 km by default)
and
[`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
does not join records across them: Delaunay links that cross a barrier
neither link clusters nor carry corridors, and Delaunay triangles that
touch it are dropped. The barrier is then cut out of M and only the
parts holding records are kept, so a buffer cannot spill over a barrier
onto ground without records. For aquatic species, give the land as the
barrier. Where records lie on both sides, each side keeps its own M up
to the barrier; L is still derived from all the records. This answers
the “future developments” of Barbosa (2026), who proposed barriers for
the adaptive buffers; here they work with every method.

``` r

mountains <- sf::st_read("mountain_ranges.gpkg")
rivers <- sf::st_read("large_rivers.gpkg")
m_b <- delimit_m(pres, barrier = rbind(mountains, rivers), barrier_km = 2)
m_b                      # links cut, clusters left, area cut off
```

**Only where the species was looked for: the survey area.** Background
points mean “the species could have been recorded here and was not”,
which is true only where someone looked. The adaptive methods infer
where people looked from the species’ own records, which leaves out
ground that was surveyed without finding the species: exactly the
background that shows where it is absent. The records of a target group
(related taxa recorded in the same way) show survey whether or not the
species was found.
[`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md)
draws the area they cover, and `delimit_m(survey = )` cuts M to it, so M
is both accessible and demonstrably surveyed:

- `"spacing"` (default): every record covers a circle as wide as the
  distance to its 5th nearest record, so the area follows where the
  group was recorded densely; a record with fewer than 5 others within
  the clustering distance is isolated and keeps only a small circle. (A
  preENM method, in the spirit of Barbosa 2026.)
- `"adaptive"`, `"adaptive_width"`, `"adaptive_invdist"`: Barbosa’s
  buffers applied to the target group. A target group usually forms one
  large cluster, whose mean-distance radius reaches hundreds of
  kilometres beyond the records, so these show hardly any ground as
  unsurveyed; the printout warns when most records form one cluster.

The species’ own records are added as evidence of survey, so none of
them falls outside. Inside
[`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
the clustering distance is the species’ L; on its own,
[`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md)
uses 100 km (the default of `fuzzySim::getRegion()`, not an estimate
from the data). Check first that the target group was recorded where,
when and how the species would have been
([`target_group_check()`](https://kkonowalik.github.io/preENM/reference/target_group_check.md),
[9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort)).

``` r

sv <- survey_area(target_records, focal = pres)  # area shown to be surveyed
sv
plot_survey_area(sv, m = m)                      # with M as a dashed outline
m_s <- delimit_m(pres, survey = sv)              # M cut to the survey area
m_s                                              # how much of M it removed
```

![The area shown to be surveyed by a target group recorded densely in
the west, with the species’ records and its M (dashed): the sparsely
recorded east of M is not shown to be
surveyed](../reference/figures/survey_area.png)

The area shown to be surveyed by a target group recorded densely in the
west, with the species’ records and its M (dashed): the sparsely
recorded east of M is not shown to be surveyed

This is a way of delimiting M, not a second background step: in preENM
the background is drawn inside M (section
[9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort)),
so drawing the background again within the same kind of polygon adds
nothing. Within the surveyed M, recording effort can still differ (a
well-recorded city and a once-visited valley both count as surveyed),
and an effort or target-group background corrects for that.

For several species, lineages or cytotypes, build one M per group (call
[`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
on each subset): individual accessible areas improved stacked models
(Cooper & Soberon 2018, *Global Ecology and Biogeography* 27, 156-165),
and niche comparisons should give each group its own M
([`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)
with a list of areas; Qiao et al. 2017, *Scientific Reports* 7, 1213).

**Room for expert judgement.** The automatic M can leave out areas the
species could have crossed, e.g. a hollow between two mountain chains.
You can then:

- add polygons drawn in a GIS (`add`);
- add sites known from the literature with a radius (`add_sites`);
- join isolated parts by corridors along the spanning tree, up to a
  second linking distance L2 (`corridors = TRUE`);
- choose a hull method that fills hollows;
- use a range of any width: when records lie more than 30 degrees (about
  3300 km) from the centre of the map, links between records and the
  buffers around them are measured along the great circle instead of on
  the map, and a message says what is still measured on it;
- set L by hand (`link_km`), remove areas (`exclude`), clip to a study
  `extent`, trim the sea (`land`), or keep records on two sides of a
  barrier apart (`barrier`).

The report states how much area the expert additions contribute, so it
can be reported as expert-based.

``` r

env <- terra::rast(list.files("layers", "\\.tif$", full.names = TRUE))
occ <- merge_occurrences(GBIF = clean, Neotoma = fossils)  # e.g. modern + fossil
occ$time <- ifelse(occ$source == "Neotoma", "fossil", "modern")

lk <- linking_distance(occ, group = "time")   # diagnostics: is L sensible?
lk
plot_linking(lk)                              # the jump at L
st <- linking_stability(occ, group = "time")  # L across grains, ranges, subsamples
plot_linking_stability(st)

m <- delimit_m(occ, group = "time",
               extent = c(-26, 74, 38, 82),                  # lon/lat box
               add = "additional_areas.gpkg",                # expert polygons
               add_sites = data.frame(name = c("Jan Mayen", "Bjornoya"),
                                      lon = c(-8.3, 19.0), lat = c(71.0, 74.4),
                                      buffer_km = 60))
m                                   # L, settings and areas
plot_m_area(m)                      # preview: automatic M + expert additions
m_report(m, raster = env)           # areas (incl. land area), records inside
m_class_shares(m, "CHELSA_kg0_1981-2010_V.2.1.tif",
               labels = koppen_geiger_labels(), fact = 3)   # climate types

# sensitivity: several methods side by side, compared with the default
sc <- m_scenarios(occ, group = "time", extent = c(-26, 74, 38, 82))
sc$comparison                       # area, records inside, overlap, Jaccard
plot_m_area(sc)

write_m_area(m, "M_area", "species_M")     # GeoPackage, CSV reports, PNG maps
env_m <- crop_to_m(env, m)               # predictors clipped to M
```

![The linking distance L across thinning grains, search ranges and
subsamples](../reference/figures/linking_stability.png)

The linking distance L across thinning grains, search ranges and
subsamples

![The 40 longest links of the spanning tree, with L and
L2](../reference/figures/linking.png)

The 40 longest links of the spanning tree, with L and L2

![M scenarios](../reference/figures/m_scenarios.png)

M scenarios

The example above uses simulated records with a hollow between two arms
of the range. The default Delaunay M leaves the hollow out; an expert
polygon or a cluster hull includes it.

**Compare several M by default.** The calibration area was the most
influential choice in simulations of model accuracy, explaining half of
its variance, more than regularisation, collinearity treatment and
spatial thinning together (Luna et al. 2024, *Biodiversity Informatics*
18, 43-55). Treat
[`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md)
as part of choosing M, not as an optional check, and report how much the
candidates differ.

**M by simulated dispersal.**
[`m_simulate()`](https://kkonowalik.github.io/preENM/reference/m_simulate.md)
(or `delimit_m(method = "simulation", env = env)`) follows
Machado-Stredel et al. (2021): a niche ellipsoid on the first principal
components of the layers decides where dispersers can establish; from
random halves of the records, dispersers move over `n_events` steps with
a normal kernel (`kernel_sd` cells), and the cells reached most often,
without the 5% least accessed, form M. Cells without values and
`barrier` polygons cannot be crossed, so M stops at a barrier wider than
the kernel allows; the cells of all records are always added. The grid
is aggregated on disk when it is very large.

With `past` (the same layers for a glacial climate, e.g. the Last
Glacial Maximum), the simulation runs through a glacial cycle, as in
their “changing framework”: a transition to glacial conditions, a
glacial period, a transition back and a current period (5, 10, 5 and 10
thousand years by default, `periods`), in scenarios of 1 ka, each a
weighted mean of the two climates projected with the present PCA.
Populations go extinct where a new scenario is unsuitable; cells that
had values only in the past (shelves exposed at low sea level) can carry
dispersal while the glacial climate dominates, so land bridges are
crossed. M is the accessed cells with values today.

``` r

ms <- m_simulate(occ, env_region, barrier = "mountain_ranges.gpkg",
                 kernel_sd = 2, n_events = 30)
ms_lgm <- m_simulate(occ, env_region, past = env_lgm,   # glacial cycle
                     kernel_sd = 2, n_events = 5)
ms; plot(ms)
sc <- m_scenarios(occ, scenarios = list(
  delaunay = list(),
  simulated = list(method = "simulation", env = env_region,
                   simulation = list(kernel_sd = 2, n_events = 30))))
```

**Minimal background area.**
[`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md)
grows circles around the centre of the records in steps of records
included, then beyond the farthest one, as in MinBAR (Rotllan-Puig &
Traveset 2021, *Ecological Modelling* 439, 109353), but asks a
model-free question: from which extent on does the available environment
stop changing? Consecutive extents count as stable when their
environments cannot be told apart (largest Kolmogorov-Smirnov distance
over the layers below its 5% critical value) for two steps. The stable
extent is a lower bound to compare with the other delimitations; a
continental gradient may never stabilise, and the printout then says so.

**Is the environment of M offered evenly?** Uneven availability of
climates inside the calibration area biases the estimated niche (Jimenez
& Soberon 2022, *Ecological Modelling* 464, 109823).
[`m_availability()`](https://kkonowalik.github.io/preENM/reference/m_availability.md)
(or `m_report(m, env = env)`) is the continuous analogue of
[`m_class_shares()`](https://kkonowalik.github.io/preENM/reference/m_class_shares.md):
for each predictor it cuts the records’ range into bins, compares the
share of M’s cells in each with an even spread, and flags variables with
a large thinly represented part, gaps, or low evenness. Read their
response curves with care, or consider a background stratified in
environmental space.

``` r

av <- m_availability(env, occ, m = m)
av                                   # flagged predictors, in plain words
plot_m_availability(av)
```

![Availability in M of the conditions of the records, per
predictor](../reference/figures/m_availability.png)

Availability in M of the conditions of the records, per predictor

## 3. Cutting raster files to M

[`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md)
cuts whole folders of rasters (e.g. the layers of every period or
scenario) to M or any polygon and writes them to a new folder. GDAL does
the work file to file, so memory use stays low. Finished files are
skipped when the run is repeated, and a failing file does not stop the
others.

``` r

res <- crop_rasters(c("climate/bio", "climate/orog"),      # folders of rasters
                    m,                                  # or "species_M.gpkg"
                    out_dir = "climate/M_area",
                    variables = c("bio01", "bio04", "bio05", "bio06", "bio10",
                                  "bio12", "bio17", "scd", "dem"))
table(res$status)
```

**Values are copied exactly.** CHELSA stores integers with a scale and
offset in the file metadata (e.g. temperature x 10 in Kelvin). Cropping
by reading the values into R and writing them back in the original
integer type, e.g.
`terra::crop(r, v, mask = TRUE, filename = ..., datatype = datatype(r))`,
can round the values and drop the scale and offset. In our test it gave
errors of up to 0.95 deg C.
[`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md)
keeps the raw values, the data type, the scale/offset and NoData, on
exactly the input grid (nothing is resampled). Only a NoData value that
the data type cannot hold, as in CHELSA’s files, is replaced (before
2.95.0 the cells outside M then became 0: crop such files again). For a
single raster in memory,
[`crop_to_m()`](https://kkonowalik.github.io/preENM/reference/crop_to_m.md)
is enough.
