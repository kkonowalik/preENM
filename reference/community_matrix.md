# Build a site-by-species matrix for joint models from occurrence records

**In plain words.** A joint species distribution model (JSDM), such as
Hmsc, models several species at once and needs a table with one row per
site and one column per species: 1 where the species was found, 0 where
it was looked for and not found. Occurrence records from GBIF or
herbaria give the 1s, but not the 0s: a species missing from a cell may
be absent, or nobody looked for it. `community_matrix()` keeps only the
cells whose inventory looks complete, where a missing species is
probably absent, and builds the matrix from them. It can read and merge
several files at once, e.g. a few GBIF downloads. Use it before
[`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md).

## Usage

``` r
community_matrix(
  records,
  template,
  species = NULL,
  reference = NULL,
  completeness = c("chao2", "slope"),
  threshold = 0.75,
  min_records = 10,
  keep_cells_with = NULL,
  absence_sites = NULL,
  min_presences = 10,
  species_col = NULL,
  date_col = NULL,
  coords = NULL,
  points_crs = "EPSG:4326"
)
```

## Arguments

- records:

  Occurrence records of the species to model: a data.frame, `sf` or
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html);
  a path to a GBIF download (`.zip` or its tab-delimited table) or a
  CSV; or several of these, as a character vector of paths or a list,
  which are merged. Results of a filter or thinning are taken as they
  are (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- template:

  A
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  whose cells are the sites (e.g. one layer of the predictors). Only
  cell numbers are used, no values are read.

- species:

  Species to make columns of (default: every species in `records`).
  Records of other species still count for completeness.

- reference:

  Optional records of a wider group (same forms as `records`) used only
  to estimate completeness, together with `records`.

- completeness:

  `"chao2"` or `"slope"`.

- threshold:

  Lowest completeness of a cell to be a site.

- min_records:

  Fewest records in a cell for its completeness to be estimated (10 in
  bdvis).

- keep_cells_with:

  Species whose cells are kept whatever their completeness.

- absence_sites:

  Optional coordinates (data.frame, `sf` or
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html),
  in `points_crs`) of sites where every species is set to 0.

- min_presences:

  Species with fewer presences in the matrix are flagged (a preENM
  default, not from the literature).

- species_col, date_col, coords:

  Column names of the species, the date of the visit and the coordinates
  (default: detected, e.g. `species`, `eventDate`,
  `decimalLongitude`/`decimalLatitude`).

- points_crs:

  CRS of the coordinates of the records.

## Value

An object of class `community_matrix`:

- `Y`: the matrix, sites x species (0/1), row names = site ids;

- `sites`: one row per site: `site`, `cell`, `x`, `y` (cell centre or
  the given coordinates, in the CRS of `template`), `n_records`,
  `n_visits`, `n_species`, `completeness`, `reason` (`"complete"`,
  `"kept for <species>"` or `"assumed absent"`);

- `cells`: completeness of every cell with records (also those not
  kept);

- `species`: per species, `records`, `cells` (cells with records),
  `presences` (in the matrix), `retained` (presences / cells) and
  `prevalence`;

- `sensitivity`: per threshold, the number of complete sites and the
  presences of the rarest species;

- `inputs` (records per input and duplicates removed) and `settings`.

See
[`plot_community_matrix()`](https://kkonowalik.github.io/preENM/reference/plot_community_matrix.md),
[`write_community_matrix()`](https://kkonowalik.github.io/preENM/reference/write_community_matrix.md)
and
[`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md).

## Details

**What it does.**

1.  Reads and merges the records: one data.frame, or several files or
    tables (`records = c("download1.zip", "download2.zip")` or a list).
    GBIF downloads (`.zip`, or their tab-delimited table) are read with
    [`read_gbif()`](https://kkonowalik.github.io/preENM/reference/read_gbif.md),
    other files as CSV. Records found in more than one input are counted
    once (by `gbifID` when every input has it, otherwise by species,
    coordinates and date).

2.  Puts every record in a cell of `template` (the grid of the
    predictors: one cell, one site).

3.  Estimates the completeness of the inventory of each cell from the
    records of all species in it, or from a wider `reference` group
    (e.g. all trees or all vascular plants: a richer group shows better
    how well a cell was searched). The sampling unit is a visit, i.e. a
    distinct date (`date_col`); without dates, every record is one unit.

    - `"chao2"` (default): observed species / species estimated with the
      bias-corrected Chao2 estimator,
      `S_obs + (m - 1) / m * Q1 (Q1 - 1) / (2 (Q2 + 1))`, where `m` is
      the number of visits and `Q1`, `Q2` the species seen on one and on
      two visits (Chao 1987). This is the completeness of the bdvis
      package (Barve & Otegui 2016) used by Romera-Romera &
      Nieto-Lugilde (2025) and Romera-Romera et al. (2026).

    - `"slope"`: `1 - f1 / N`, one minus the final slope of the species
      accumulation curve over the `N` species-visits, `f1` of them of
      species seen once; the completeness of
      [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
      (Tessarolo et al. 2021).

    A cell needs `min_records` records and at least two visits to be
    judged; with one visit Chao2 has no information and would return 1,
    so such cells are left out (a preENM choice).

4.  Keeps the cells whose completeness reaches `threshold` and writes 1
    for every species of `species` recorded there, 0 for the others.

**How complete is complete enough?** Romera-Romera & Nieto-Lugilde
(2025) degraded complete community data and fitted Hmsc: with half of
the presences missing, the models still estimated niches and
distributions well, but the matrix of residual co-occurrences between
species needed at least 75% of the presences. The printout grades the
chosen `threshold` against these two values, and `sensitivity` shows how
the number of sites and the presences of each species change with the
threshold.

**Rare species.** Rare species may have few or no records in complete
cells. `keep_cells_with` keeps the cells of the species named, whatever
their completeness (as Romera-Romera et al. 2026 did for two rare
conifers). The 0s of the other species in those cells are then not
supported by a complete inventory; such sites are marked in
`sites$reason`.

**Sites where all species are assumed absent.** `absence_sites` adds
sites (coordinates) where every species gets 0, e.g. points in
environments none of the species can live in, so that the model sees
those conditions. Because all species are absent there together, such
sites push the residual correlations between species towards positive
values (Romera-Romera et al. 2026 noted this for their pseudo-absences):
read the residual associations of a model with them with that in mind.

**Status, assumptions and limits.** Adapted from Romera-Romera &
Nieto-Lugilde (2025) and Romera-Romera et al. (2026), with the Chao2
completeness of bdvis; the `"slope"` option, the two-visit rule, the
sensitivity table and the merging of files are preENM additions. A
complete inventory makes a 0 likely, not certain: detection differs
between species, and a cell can be completely searched for common
species while a cryptic one is missed. Completeness depends on the grain
(a larger cell gathers more records) and on the group used as reference.
The matrix describes the present-day sites; whether its associations
hold elsewhere or at other times is an assumption of the model, not
something the data can show.

**What to vary.** `threshold` (see `sensitivity`), `completeness`,
`min_records`, the `reference` group and the grain of `template`.

## References

Romera-Romera, D., Nieto-Lugilde, D. (2025) Should we exploit
opportunistic databases with joint species distribution models?
Artificial and real data suggest it depends on the sampling
completeness. *Ecography* 2025, e07340.
[doi:10.1111/ecog.07340](https://doi.org/10.1111/ecog.07340)

Romera-Romera, D., Alba-Sanchez, F., Abel-Schaad, D., Svenning, J.-C.,
Nieto-Lugilde, D. (2026) Accounting for co-occurrences improves
projections of species dynamics from the LGM into the future. *Journal
of Biogeography* 53, e70440.
[doi:10.1111/jbi.70440](https://doi.org/10.1111/jbi.70440)

Chao, A. (1987) Estimating the population size for capture-recapture
data with unequal catchability. *Biometrics* 43, 783-791.
[doi:10.2307/2531532](https://doi.org/10.2307/2531532)

Barve, V., Otegui, J. (2016) bdvis: visualizing biodiversity data in R.
*Bioinformatics* 32, 3049-3050.
[doi:10.1093/bioinformatics/btw333](https://doi.org/10.1093/bioinformatics/btw333)

Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F., Hortal, J. (2021)
Using maps of biogeographical ignorance to reveal the uncertainty in
distributional data hidden in species distribution models. *Ecography*
44, 1743-1755.
[doi:10.1111/ecog.05793](https://doi.org/10.1111/ecog.05793)

## See also

[`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md),
[`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)

## Examples

``` r
# 12 species on a 10 x 10 grid; the west is rarely visited, and on each
# visit a species present in the cell is recorded with probability 0.4
set.seed(1)
r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 40,
                 ymax = 50, crs = "EPSG:4326")
xy <- terra::xyFromCell(r, 1:100)
sp <- paste0("sp_", letters[1:12])
present <- matrix(runif(1200) < rep(seq(0.9, 0.2, length.out = 12),
                                    each = 100), 100, 12,
                  dimnames = list(NULL, sp))
visits <- rpois(100, ifelse(xy[, 1] < 4, 2, 12))
rec <- do.call(rbind, lapply(which(visits > 0), function(k) {
  v <- rep(seq_len(visits[k]), each = 12)
  seen <- rep(present[k, ], visits[k]) & runif(length(v)) < 0.4
  data.frame(species = rep(sp, visits[k])[seen], lon = unname(xy[k, 1]),
             lat = unname(xy[k, 2]),
             eventDate = as.character(as.Date("2020-01-01") + v[seen]))
}))
cm <- community_matrix(rec, r, threshold = 0.75)
cm
#> Community matrix: 65 sites x 12 species (completeness chao2, threshold 0.75)
#> 
#> IN SHORT
#> - 92 cells hold records; 66 have enough records and visits to judge their
#>   inventory (at least 10 records and 2 visits), and 65 (98%) of these are
#>   at least 75% complete.
#> - The matrix has 65 sites: 65 complete.
#> - At this completeness Hmsc recovered niches, distributions and residual
#>   co-occurrences in the tests of Romera-Romera & Nieto-Lugilde (2025),
#>   which needed at least 50% for the first two and 75% for co-occurrences.
#> 
#>  species records cells presences retained prevalence
#>     sp_a     292    77        60     0.78       0.92
#>     sp_b     265    65        55     0.85       0.85
#>     sp_c     267    69        54     0.78       0.83
#>     sp_d     241    58        47     0.81       0.72
#>     sp_e     183    49        38     0.78       0.58
#>     sp_f     143    38        33     0.87       0.51
#>     sp_g     172    41        35     0.85       0.54
#>     sp_h     168    38        33     0.87       0.51
#>     sp_i     148    37        29     0.78       0.45
#>     sp_j     125    32        25     0.78       0.38
#>     sp_k      73    17        14     0.82       0.22
#>     sp_l      64    18        15     0.83       0.23
#> 
#> completeness = observed / estimated species of a cell (bias-corrected Chao2
#> over visits, as in bdvis); records = records of the species; cells = cells
#> with records; presences = 1s in the matrix; retained = presences / cells;
#> prevalence = presences / sites. The 50% and 75% limits are from
#> Romera-Romera & Nieto-Lugilde (2025); min_presences = 10 and the two-visit
#> rule are preENM defaults, not from the literature. x$sensitivity shows the
#> matrix at other thresholds.
head(cm$Y)
#>           sp_a sp_b sp_c sp_d sp_e sp_f sp_g sp_h sp_i sp_j sp_k sp_l
#> site_0001    1    1    1    1    0    0    1    0    0    1    0    0
#> site_0002    1    1    1    1    0    1    0    0    1    1    1    1
#> site_0003    1    1    1    0    0    0    0    1    0    1    1    0
#> site_0004    0    1    1    1    1    1    1    1    1    1    0    0
#> site_0005    1    1    1    0    0    0    1    0    0    1    0    0
#> site_0006    1    0    1    1    1    0    0    0    1    1    0    0
plot_community_matrix(cm)

plot_community_matrix(cm, type = "threshold")

# several sources at once, e.g. two GBIF downloads:
# community_matrix(c("0001234-zip.zip", "0005678-zip.zip"), r)
```
