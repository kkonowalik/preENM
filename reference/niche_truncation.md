# Is the niche truncated by the calibration area?

A check to run before modelling. A model can only learn the part of a
species' response that the calibration area (M) contains. If the records
are still frequent where the conditions of M end, the limit of the niche
on that variable lies outside M: the response is *truncated*, and
projecting the model to conditions beyond M (another period, scenario or
region) extrapolates a curve whose end was never seen (Thuiller et al.
2004; Chevalier et al. 2021). The function reports, for every layer and
for both ends of its range:

## Usage

``` r
niche_truncation(
  points,
  env,
  projections = NULL,
  edge = 0.05,
  edge_ratio = 1,
  min_share = 0.01,
  n = 1e+05,
  edge_check = c(0.01, 0.025, 0.05, 0.1),
  effort = NULL,
  coords = NULL,
  points_crs = "EPSG:4326",
  seed = 1,
  conf = 0.95
)
```

## Arguments

- points:

  Records: a data.frame, CSV path, `sf` or
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html).
  Results of a filter or thinning are taken as they are (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- env:

  Predictor layers of the calibration area, e.g. from
  [`crop_to_m()`](https://kkonowalik.github.io/preENM/reference/crop_to_m.md)
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or file paths).

- projections:

  Optional named list of rasters to project to (other periods, scenarios
  or regions) with the same layer names.

- edge:

  Share of M's conditions that counts as its margin.

- edge_ratio:

  `edge_*` at or above which an end is called truncated (1 = the margin
  is used as often as M offers it).

- min_share:

  Share of a projection's cells beyond M above which a truncated end is
  a risk.

- n:

  Number of cells sampled from M and from each projection.

- edge_check:

  Other margins at which the diagnosis is repeated; the printout says
  whether truncation is found at all of them or only at some, and
  `edge_stability` holds the details.

- effort:

  Optional recording-effort raster (e.g. from
  [`gbif_effort_rasters()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_rasters.md)).
  Records crowding at a limit of M can come from intense recording
  there, and a margin without records can be one that nobody recorded:
  `effort_low`/`effort_high` give the mean effort in each margin
  relative to M, and `evidence_*` grade what that means (above 2 for a
  truncated end: weaker evidence; below 0.5 for an end that is not
  truncated: truncation cannot be ruled out; preENM defaults, not from
  the literature).

- coords:

  Names of the coordinate columns, if not recognised.

- points_crs:

  CRS of the coordinates.

- seed:

  Seed for the cell samples.

- conf:

  Confidence (one-sided) of the verdicts `"truncated"` and `"inside M"`.
  The default of 0.95 is a preENM default, not from the literature.

## Value

A `niche_truncation` object: a list with `variables` (one row per
layer), `projections` (one row per projection and layer, or `NULL`),
`ranges` (the quantiles drawn by
[`plot_niche_truncation()`](https://kkonowalik.github.io/preENM/reference/plot_niche_truncation.md)),
`edge_stability` (one row per layer and end: at how many of the margins
in `edge_check` the end is truncated, which ones, and a verdict: all
edges, some edges, no edge or cannot be judged) and `settings`.

## Details

- `gap_low`, `gap_high`: the distance between the most extreme record
  and the most extreme conditions of M, as a share of M's range (0 = the
  records reach the limit of M).

- `edge_low`, `edge_high`: how often records fall in the outer `edge`
  (default 5%) of M's conditions, relative to how common those
  conditions are in M. About 0 means that the species avoids the margin,
  so its limit lies inside M; 1 means that it uses the margin as often
  as M offers it; above 1, that it prefers it.

- `truncated_low`, `truncated_high`: `edge_*` at or above `edge_ratio`.

- `verdict_low`, `verdict_high`: how sure that is with this number of
  records, from the confidence interval of `edge_*` (exact binomial,
  `conf`): `"truncated"` or `"inside M"` when the whole interval lies on
  one side of `edge_ratio`, `"possibly truncated"` or
  `"probably inside M"` when it does not. `"cannot be judged"` when all
  records have the same value of the variable.

**How to read the verdicts.** Records scattered over M at random have
`edge_*` close to 1, above it as often as below, so `truncated_*` alone
is TRUE for 44-57% of the ends of a species that is indifferent to a
variable (simulations with 30-500 independent records and a margin of
5%); the verdict is `"truncated"` for 2-5% of them. The stricter verdict
also misses real truncation: for a simulated species whose optimum lies
inside M but whose upper limit lies outside, the margin is used about as
often as M offers it, and only about 10% (30 or 60 records) to 23% (150
records) of the samples gave `"truncated"` (`truncated_*` was TRUE for
50, 63 and 82% with 30, 60 and 150 records). So `"truncated"` can be
relied on, but `"possibly truncated"` is not a reason to dismiss it: the
limit of the niche was not seen there. In a validation with 2000 species
whose limits were known (5% of the highest density; `validation/`), the
limit lay beyond M at 94% of the ends called `"truncated"`, 97% of
`"possibly truncated"`, 71% of `"probably inside M"` and 33% of
`"inside M"`; at the last the species was already rare, and models
projected beyond the end were wrong by 0.01 of the highest density on
average, against 0.09, 0.15 and 0.22 for `"probably inside M"`,
`"truncated"` and `"possibly truncated"`. The default flag
(`edge_ratio = 1`) found 41% of the truncated ends and flagged 3% of the
others; `edge_ratio = 0.5` found 67% and flagged 6%, but also flagged
84% of the ends of a variable the species does not respond to (49% with
the default). Clustered records are not independent, and make the
interval too narrow: thin them first.

With `projections` it also gives the share of cells of each projection
that lie outside the conditions of M and outside those of the records,
and marks as `risk_low` / `risk_high` the layers that are truncated at
an end beyond which the projection has more than `min_share` of its
cells. For those, consider a larger M (so that the limit is sampled),
another variable, or clamping and a cautious reading of the projection.

Clamping can be chosen per variable and tail (Pinilla-Buitrago et al.
2026). Truncation is not the only cause of poor projections from part of
a range: for seven European trees modelled from German records against
European ones, the instability of the algorithms' response functions and
indiscriminate variable selection mattered more for performance than the
degree of truncation, and ensembles did not compensate (Hannemann et al.
2016), so check the response curves too
([`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md)).

The flags are a screening aid, not a test: a species may truly live up
to the edge of M because M ends at a coast or a mountain crest. Records
concentrated near an edge because of sampling bias inflate `edge_*`; run
it on thinned records
([`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md),
[`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)).

**What next.**
[`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md)
takes this result and layers extending beyond M, and proposes what to
do: extend M towards the missing conditions, look for records in donor
regions, or accept the truncation; it also prepares the datasets of a
spatially nested model. With records of the whole range,
[`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md)
measures how much of the niche a region misses.

**Truncation by the climate of today.** A niche can also be cut by the
climate that exists anywhere today, not only by M. When the limits of
the realised niche touch the limits of the currently available climate,
the fundamental niche may extend into conditions that do not exist now
but may appear as the climate changes; Chevalier et al. (2024) call this
niche contiguity. Of 24,944 terrestrial and marine animals and plants,
about 49% showed it, most often in tropical and marine species; in
scenarios where the niche expands beyond current limits, 86% of those
species could have a fundamental niche reaching beyond them, which
lowered, but did not remove, their predicted losses. To screen for it,
run this function with M as large as the climate the species could have
met (a continent or the globe): an end flagged there is contiguous with
the available climate, and a projection beyond it (`risk_low`,
`risk_high`) is where a forecast is least certain. Chevalier et al.
(2024) measured contiguity in a two-dimensional climatic space, as the
share of the niche perimeter touching the limits of the available
climate; this function works variable by variable, and
[`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md)
does it in two dimensions.

**Assumptions and limits.** The edge (`edge`, default 5%) is a screening
choice, not a biological threshold. Records crowding at a limit of M can
also come from sampling bias near that limit, a discontinuous
distribution or predictors that do not limit the species, so read the
result together with recording effort and
[`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md).

## References

Thuiller, W., Brotons, L., Araujo, M.B., Lavorel, S. (2004) Effects of
restricting environmental range of data to project current and future
species distributions. *Ecography* 27, 165-172. Chevalier, M.,
Broennimann, O., Cornuault, J., Guisan, A. (2021) Data integration
methods to account for spatial niche truncation effects in regional
projections of species distribution. *Ecological Applications* 31,
e02427.

Chevalier, M., Broennimann, O., Guisan, A. (2024) Climate change may
reveal currently unavailable parts of species' ecological niches.
*Nature Ecology & Evolution* 8, 1298-1310.
[doi:10.1038/s41559-024-02426-4](https://doi.org/10.1038/s41559-024-02426-4)

Pinilla-Buitrago, G., Kass, J.M., Anderson, R.P. (2026) Extrapolation
strategy matters when transferring ecological niche models: new
visualization tools for informed decisions. *Ecography* 2026, e08590.
[doi:10.1002/ecog.08590](https://doi.org/10.1002/ecog.08590)

Hannemann, H., Willis, K.J., Macias-Fauria, M. (2016) The devil is in
the detail: unstable response functions in species distribution models
challenge bulk ensemble modelling. *Global Ecology and Biogeography* 25,
26-35. [doi:10.1111/geb.12381](https://doi.org/10.1111/geb.12381)

## See also

[`plot_niche_truncation()`](https://kkonowalik.github.io/preENM/reference/plot_niche_truncation.md),
[`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md),
[`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1, n_presence = 150)
# a calibration area that is too small: only the western part, where
# env1 stops at 0.7 although the species goes on to the east
m <- terra::crop(sim$env, terra::ext(14, 21, 49, 55))
tr <- niche_truncation(sim$presence, m,
                       projections = list(whole_area = sim$env))
tr
#> Niche truncation: 110 records, 3360 cells of M; margin = outer 5% of M's conditions
#> 
#> IN SHORT
#> - The niche is not truncated on any layer: the records become rare before
#>   the conditions of M end.
#> - Not clear for env1 (high end).
#> 
#>   Truncated: none
#>   Possibly truncated: env1 (high end)
#>     (records use the margin about as often as M offers it: the limit of the niche
#>     was not seen there, but chance could explain it)
#>   Other margins (1%, 2.5%, 5%, 10%): the diagnosis depends on the margin for env2 (low end; truncated at 0.01); read these with care
#>   Truncated at every margin: env1 (high end)
#> 
#>  layer   m_min m_max rec_min rec_max gap_low gap_high edge_low edge_high
#>   env1 0.00625 0.694 0.09380   0.694   0.127    0.000    0.000      1.02
#>   env2 0.00833 0.992 0.00833   0.892   0.000    0.102    0.727      0.00
#>  truncated_low truncated_high
#>          FALSE           TRUE
#>          FALSE          FALSE
#> 
#> Projections (share of cells outside M and outside the records)
#>   Truncated ends that a projection goes beyond: env1 in whole_area
#> 
#>  projection layer below_m above_m below_records above_records risk_low
#>  whole_area  env1       0     0.3        0.0875           0.3    FALSE
#>  whole_area  env2       0     0.0        0.0000           0.1    FALSE
#>  risk_high
#>       TRUE
#>      FALSE
#> 
#> A preENM sensitivity analysis: how much the result depends on the margin
#> that defines the edge of M. The others are listed in ?sensitivity_analyses.
plot_niche_truncation(tr)
```
