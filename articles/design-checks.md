# Checking the design

Niche truncation by M, predictors against random variables, grain,
extrapolation, final checks and data for integrated models.

## 11. Checking that the niche is not truncated by M

A model learns only the part of a species’ response that the calibration
area contains. If the records are still frequent where the conditions of
M end, the limit of the niche lies outside M, and a projection to
conditions beyond M extrapolates a curve whose end was never seen.
[`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
checks every predictor at both ends:

``` r

tr <- niche_truncation(occ, env_m,
                       projections = list(lgm = env_lgm, ssp370 = env_2070))
tr
plot_niche_truncation(tr)
```

![Records and M along each
predictor](../reference/figures/niche_truncation.png)

Records and M along each predictor

- `edge_low`, `edge_high`: how often records fall in the outer 5% of M’s
  conditions, relative to how common those conditions are in M (0 = the
  species avoids the margin, so its limit is inside M; 1 or more = it
  uses the margin at least as often as M offers it: `truncated_*`).
- `verdict_low`, `verdict_high`: how sure that is with your number of
  records: `"truncated"` or `"inside M"` when the 95% limits of `edge_*`
  lie on one side of 1, `"possibly truncated"` or `"probably inside M"`
  when they do not. A species that uses M at random has `edge_*` close
  to 1, so about half of its ends are flagged `truncated_*`, but only
  2-5% are called `"truncated"`. `"Possibly truncated"` is no reason to
  dismiss an end: real truncation often looks like this, because a
  species whose optimum lies inside M uses the margin about as often as
  M offers it. With simulated species the limit lay beyond M at 94-97%
  of the ends with these two verdicts, and at 71% and 33% of those
  `"probably inside M"` and `"inside M"`; at the last, projections
  beyond M were hardly wrong.
- `gap_low`, `gap_high`: the distance between the most extreme record
  and the limit of M, as a share of M’s range.
- For each projection, the share of cells beyond M and beyond the
  records, and `risk_low` / `risk_high` where a truncated end is
  exceeded.
- The 5% margin is a screening choice: the diagnosis is repeated at
  margins of 1%, 2.5%, 5% and 10% (`edge_check`), and the printout says
  whether a truncated end is found at every margin or only at some
  (`edge_stability`). Records crowding at a limit can also come from
  sampling bias near it: give `effort` (a recording-effort raster) and
  each end gets `effort_low`/`effort_high`, the effort in the margin
  relative to M, with a reading: truncation at an intensely recorded
  margin is weaker evidence, and a margin without records that was
  barely recorded may still be truncated.

For a flagged variable, consider a larger M, another variable, or
clamping and a cautious reading of the projection. The flags are a
screening aid: a species may truly live up to a coast or a mountain
crest where M ends, and sampling bias near an edge inflates them, so use
thinned records.

**Truncation by the climate of today.** A niche can also be cut by the
climate that exists anywhere today: when the limits of the realised
niche touch the limits of the currently available climate, the
fundamental niche may extend into conditions that appear only as the
climate changes (niche contiguity). About 49% of 24,944 terrestrial and
marine animals and plants showed it, most often tropical and marine
species; in niche-expansion scenarios 86% of them could reach beyond
current limits, which lowered, but did not remove, their predicted
losses (Chevalier et al. 2024, *Nature Ecology & Evolution* 8,
1298-1310). To screen for it, run
[`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
with M as large as the climate the species could have met (a continent
or the globe): an end flagged there is contiguous with the available
climate, and a projection beyond it (`risk_low`, `risk_high`) is where a
forecast is least certain.

[`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md)
measures it as Chevalier et al. (2024) did, in a two-dimensional
climatic space (the first two principal components of the available
climate, or two variables): the share of the limit of the niche (the
kernel density region holding 99% of the records) that touches the limit
of the available climate, and the variables whose ends it faces. With
projections, it says whether the contiguous part faces conditions that
appear (where a pre-adapted species could expand) or disappear, and how
contiguity changes when the projected climate is the available one:

``` r

nc <- niche_contiguity(records, env_continent,
                       projections = list(ssp585_2070 = env_2070))
nc                                       # magnitude, direction, fronts
plot_niche_contiguity(nc)                # the space
plot_niche_contiguity(nc, "variables")   # each variable against PC1
```

![The niche limit in the space of the first two principal components,
the part contiguous with the limit of the available climate, and the
conditions that appear and disappear in a projected
climate](../reference/figures/niche_contiguity.png)

The niche limit in the space of the first two principal components, the
part contiguous with the limit of the available climate, and the
conditions that appear and disappear in a projected climate

The variables view shows each variable against the first (or second)
component, the available climate behind the records, and the records in
contiguous cells marked, so the variable that carries the contiguity is
visible. Contiguity says the niche may be truncated by the climate
available, not that it is; the magnitude depends on the grid and on how
much of the world `env` covers.

**Modelling a widespread species in one region: is a nested model
needed?** Many studies model a species only in a region of interest,
e.g. one country, although it lives far beyond. The regional model then
learns only the conditions the species meets there, which is the
truncation above caused by the borders of the study rather than by M.
Spatially nested (hierarchical) models combine a model of the whole
range, often coarser, with the regional one (e.g. the regional model
gets the whole-range model as a covariate, or the two are multiplied).
In 108 tree species of Spain and Switzerland, they removed truncation
and extrapolation and predicted better than regional-only models
(Goicolea et al. 2025, *Ecography* e07328). Whether you need one depends
on how much of the niche your region contains.
[`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md)
measures this from records of the whole range (e.g. GBIF) and layers
covering it:

``` r

nc <- niche_coverage(occ_whole_range, env_whole_range, region = country,
                     log_vars = "auto",   # log1p of precipitation amounts
                     file = c("niche_coverage.png", "niche_coverage.pdf"))
nc                                    # results, statistics, advice
plot_niche_coverage(nc)               # niche space and map side by side
unfilled_records(nc)                  # records in the unfilled niche, to check

# with a separate regional dataset (e.g. a national survey), the usual
# case for nested models
nc <- niche_coverage(occ_whole_range, env_whole_range, region = country,
                     region_points = occ_national)
```

Large global layers (e.g. 30 arc-second CHELSA) are fine: the function
reads values only at the records and at random locations in the region
(`n`, default 100,000), so memory does not grow with the size of the
rasters.

**The records and the layers must cover the whole range of the
species.** Records outside the layers have no values and are left out;
the function says how many. If only the records of the region remain
(e.g. the layers were cut to M, or the records are those already thinned
within M), the region trivially contains their niche: the function warns
and the advice reads “cannot be judged”. The region itself can be a
country or the M of the regional model.

![The niche of the whole range and the part in the region, in the niche
space and on the map](../reference/figures/niche_coverage.png)

The niche of the whole range and the part in the region, in the niche
space and on the map

| Result | Meaning |
|----|----|
| `unfilling` | share of the species’ niche without a regional record, the measure of Goicolea et al. (2025): the space of the first two principal components is cut into cells, the niche is the cells holding whole-range records, and each cell counts once however many records it holds |
| `not_available` | share of the niche cells whose conditions do not occur in the region at all; no regional model can learn them |
| `unfilling_records`, `not_available_records` | the same counted by records; for comparison only (see below) |
| per variable: `coverage`, `outside_records`, `outside_region` | part of the variable’s range covered by the regional records, and the share of whole-range records beyond the regional records and beyond the region’s conditions |
| `unfilling_lo`, `unfilling_hi` | bootstrap 95% interval of `unfilling` (resampled records) |
| `unfilling_null`, `unfilling_ses`, `unfilling_p` | the unfilling a random sample of the whole-range records of the size of the regional records would leave, and how far the region’s value is beyond it |
| `region_D`, `region_D_null`, `region_D_p` | are the regional records a random sample of the region’s conditions? Schoener’s D between the two, and what as many random cells of the region give |
| robustness tables | `unfilling` when a niche cell needs 1, 2, 3 or 5 records, and with a coarser and a finer grid; the printout gives the resulting range |
| `advice` | graded by `unfilling` (`limits = c(0.1, 0.25, 0.5)`): small gap, regional model sufficient; moderate gap, a nested model worth considering for projections; large gap, nested model advised; very large gap (above 50%, “very poorly filled” in Goicolea et al. 2025, the only limit taken from the paper), strongly advised; “cannot be judged” if all records lie in the region |

**How serious is the gap?** The bootstrap interval says how much the
unfilling depends on the particular records. The null comparison
separates two causes: if the region leaves much more of the niche
unfilled than a random sample of the same number of whole-range records
would (large SES, small p), the region lacks conditions of the niche; if
not, the gap is about what its number of records alone would leave, and
more regional records may close it.

**Do the records represent the region?** `region_D` well below the value
for random cells means that the species uses only part of the conditions
of the region, or that it was recorded unevenly. Give a range map as
`region` to tell the two apart: the species should then occur
throughout, and a low D points to uneven recording, or to a map that is
too generous. For 1,181 species, Rahimi & Jung (2026, *Scientific Data*,
<doi:10.1038/s41597-026-08979-2>) found a median D of 0.72 between the
climatic niches of ranges and of occurrences, against 0.89 for random
cells of the ranges.

**Sparse records and the grid.** One record in a remote cell counts as
much as a thousand in another, so a handful of outliers, records of a
related taxon or wrong coordinates can decide the advice. The printout
gives the unfilling when cells need 2, 3 or 5 records and with a coarser
and a finer grid, and sums it up as a range, e.g. “19% to 36%: from a
moderate to a large gap”;
[`unfilled_records()`](https://kkonowalik.github.io/preENM/reference/unfilled_records.md)
lists the records in unfilled cells with their coordinates so you can
map and check them. The grid is 20 x 20 cells by default and coarser
with fewer than about 1,200 records, so that occupied cells hold several
records on average (`n_bins` to set it).

**Why niche cells and not records.** Regions of interest are usually the
best-sampled part of a range. If 93% of the records come from the
region, the share of *records* in the unfilled niche can never exceed
7%, even if the other 7% reveal a large part of the niche: a broad niche
known from few records elsewhere would hardly count, and the advice
would wrongly say that a regional model is enough. Counting each
occupied cell of environmental space once removes this dependence on
recording effort. The printout gives both, and the plot frames the
unfilled niche cells in red. Per variable, the shares are smaller than
in the niche, because a record can lie within the range of every single
variable but in a combination of conditions that the region lacks.

If `unfilling` is much larger than `not_available`, the missing
conditions exist in the region but the species has no records there
(absent, undersampled or limited by other factors), which a nested model
does not solve by itself. Then run
[`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
on the regional calibration area to see along which predictors and at
which end the response is cut.

**What a nested model adds to projections.** A model of the whole range
knows conditions that the regional records lack. A species common across
Europe and modelled only in Poland, for example: as Poland becomes
warmer, its future conditions leave the Polish niche, and a regional
model predicts losses, although the species lives in such conditions
further south. The whole-range model does not predict those losses. This
assumes that the regional populations can live in the conditions of the
populations elsewhere (or be replaced by them); strong local adaptation
would make the nested model too optimistic.
[`classify_points()`](https://kkonowalik.github.io/preENM/reference/classify_points.md)
shows how much of the region is in that situation: it places any points
in the same niche space, e.g. the region under a future (or past)
climate, evaluation sites or fossil sites. Projected conditions in cells
known only from elsewhere are where the nested model changes the
prediction. With `predicted` (whether your regional model predicted each
point as suitable), it counts the misses per category:

``` r

fut <- terra::spatSample(env_2070_region, 5000, na.rm = TRUE)  # or values at sites
cl <- classify_points(nc, values = fut)
cl                                         # share of points per category
cl <- classify_points(nc, values = site_values, predicted = suitable)
cl                                         # where the misses are
```

| Category | Meaning for a nested model |
|----|----|
| `filled` | conditions known from regional records: a nested model adds nothing; misses here come from the model, the variables or the records |
| `elsewhere, available` / `elsewhere, absent` | conditions known only from records outside the region (occurring in the region today, or not): a nested model can help |
| `region only`, `available, unoccupied`, `unoccupied` | conditions with too few or no records of the species anywhere |
| `outside` | beyond all conditions the species is known from: extrapolation for any model |

New values must be in the units of the layers used in
[`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md);
points that land far beyond the whole range in the niche space, or
variables with a median far from that of the records (e.g. Kelvin
against degrees Celsius), give a warning.

**Acting on truncation.** Ignoring truncation is costly: models lose
accuracy when transferred over distance and with extrapolation (Rousseau
& Betts 2022, *Ecography* e06060), when the niche has changed (Liu et
al. 2022, *Ecology* 103, e3719), and in invaded ranges (Nguyen & Leung
2022, *Global Ecology and Biogeography* 31, 1051-1065).
[`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md)
takes the result of
[`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md),
the records, layers that reach beyond M and M itself, and proposes a
remedy for each truncated end:

- **Extend M** when the missing conditions are adjacent: the band of
  conditions just beyond M’s limit (a quarter of M’s range, with the
  other variables within the records’ range) begins next to M, and a
  modest extension towards it (at most three times M’s area) samples
  every part of the band. The printout says how far and how much larger.
  Extension is preferred because it is conservative about what the
  species can reach, an argument of caution and convenience, not of
  performance: it has not been shown to beat a wide enough training
  domain. Across 87 hummingbird species, performance rose with the size
  of the training domain and then saturated, and the accessible area
  performed comparably to that saturation (Feng 2023, *Journal of
  Biogeography* 50, 1955-1966).
- **Integrate donor regions** when the conditions occur only farther
  away: regions where they do, with their distance and the ends they
  supply, so that you can look for records there and combine the data
  (Chevalier et al. 2021, *Ecological Applications* 31, e02427).
- **Accept the truncation**, and state it, when the conditions occur
  nowhere in the layers (e.g. only in a future climate): projections
  into them extrapolate. Before that, consider a temporal donor: if the
  conditions existed in a past climate and there are records from that
  period, a layer of that climate can supply them. In virtual species,
  calibration on several periods did better than on one when the
  climates of the periods were not analogous (Eduardo et al. 2022,
  *Ecological Informatics* 71, 101787).

What can such a remedy claim? Three things, each stronger than the last:
that the transfer improves after truncation; that it improves beyond
what a larger extent or sample alone would give; and that the omitted
response is recovered. For the first there is evidence against a known
truth. For correcting sampling bias it is mixed (Inman et al. 2021,
*Ecosphere* 12, e03422; Lamboley & Fourcade 2024, *Journal of
Biogeography* 51, 1783-1794), and it concerns the environments already
sampled: processing the records cannot supply environments absent from
them. Adding external data can, and has simulation support under spatial
truncation (Chevalier et al. 2021). The third is not established in the
literature: despite the name, a remedy gives a better-informed model,
not the missing part of the niche.

It also prepares a spatially nested design: a *parent* dataset (records
of the whole range, `parent_records`, within the extended extent and the
donor regions, to be modelled at a coarser resolution with climatic
variables) and a *child* dataset (the records in M at full resolution).
Fit the parent first, project it onto the child’s grid, and use the
projection as a covariate of the child model, or multiply the two
predictions (geometric mean); the covariate strategy was the more
accurate (Goicolea et al. 2025).

``` r

rem <- truncation_remedy(tr, occ, env_europe, m,
                         parent_records = gbif_whole_range)
rem                                  # remedy per truncated end, in plain words
plot_truncation_remedy(rem)          # M, the extension, the donor regions
write_truncation_remedy(rem, "nested")   # parent/child CSV, extents, README
```

Is the nested or extended model actually better for the region? Test
both on independent regional records (e.g. a survey, or a spatial fold
that the models did not see): extract the predictions of the regional
and the whole-range (or nested) model at those points and compare them
with
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md).
If local adaptation is possible, a whole-range model can be worse in the
region even when it looks better elsewhere.

``` r

# predictions of both models, as SpatRaster layers named after the model
evaluate_models(c(regional = pred_regional, nested = pred_nested),
                presence = survey_presences, absence = survey_absences,
                data_type = "absence")
```

## 12. Are the selected predictors better than random variables?

A set of uncorrelated predictors can still hold layers that mean nothing
to the species. The test of Konowalik (2022) answers this by modelling
the predictors together with random variables and removing those that
are no more important than the random ones (Konowalik, K. (2022)
Phylogeography and colonization pattern of subendemic round-leaved oxeye
daisy from the Dinarides to the Carpathians. *Scientific Reports* 12,
16443. <https://doi.org/10.1038/s41598-022-19619-1>). preENM offers it
in two forms.

**Before any modelling.**
[`variable_relevance()`](https://kkonowalik.github.io/preENM/reference/variable_relevance.md)
compares, for each layer, the values at the records with the values
available in the calibration area (Kolmogorov-Smirnov distance `D`), and
asks how often a random layer reaches the same distance at the same
records:

``` r

rel <- variable_relevance(occ_thinned, env, n_null = 499)
rel
#>        layer     D null_mean null_95 p_value relevant shift_sd breadth_ratio
#>  temperature 0.458     0.190   0.311   0.002     TRUE    0.705         0.459
#>     rainfall 0.290     0.179   0.319   0.080    FALSE   -0.306         0.478
#>        slope 0.063     0.185   0.310   0.995    FALSE   -0.029         0.911
```

The random layers are not white noise. Real layers are smooth and
records are clustered, so a meaningless smooth layer differs from the
background at the records far more than noise does (Fourcade et al. 2018
predicted distributions from paintings). The null layers therefore have
the spatial structure of the real one: `null = "field"` draws smooth
random surfaces with the same autocorrelation range (any shape of M),
`null = "shift"` moves the layer itself around the raster (torus
translation, Harms et al. 2001; faster and exact, for an M that fills
most of the rectangle). `null = "noise"` is the classic random variable
without spatial structure (the layer’s values shuffled among the cells);
it is there for comparison and nearly every layer passes it. `shift_sd`
and `breadth_ratio` say how the species responds: its optimum is shifted
from the mean of the area, or its niche is narrower than the area.

It is a screen and it has limits: it looks at one layer at a time (an
interaction can be missed), a layer correlated with a true driver passes
too, sampling bias along a layer looks like a response (use thinned
records), and a layer that is one gradient across the whole area cannot
be told apart from geography.

**With cross-validation, run it within the folds.** The test uses the
records, so dropping layers because of it is feature selection on the
response. If the models are later cross-validated, selection on all
records lets the test records influence the models, a common form of
data leakage (Stock et al. 2023, Table 1): run it on the training
records of each fold. Collinearity screening with
[`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
does not use the records and can be done once.

**Inside the models, with any software.**
[`random_variables()`](https://kkonowalik.github.io/preENM/reference/random_variables.md)
writes random layers to add to the predictors. Each takes the values of
one real layer (same distribution, same empty cells) and arranges them
in smooth random patches of the same size as in the real layer;
`method = "shuffle"` gives the classic white-noise variable.

![A real layer and two random layers made from
it](../reference/figures/random_variables.png)

A real layer and two random layers made from it

``` r

rnd <- random_variables(env, n = 5, seed = 1, filename = "random.tif")
# fit your models with c(env, rnd), several algorithms and runs, and
# collect the importance of every variable in a long table
keep <- compare_to_random(importance, variable = "variable",
                          value = "importance", algorithm = "algorithm",
                          run = "run")
keep
#>     variable Maxent  GLM   RF  GBM  GAM algorithms mean_importance  keep
#>  temperature    1.0  1.0  1.0  1.0  1.0          5            41.2  TRUE
#>     rainfall    0.8  0.4  1.0  0.6  0.2          3            12.9  TRUE
#>        slope    0.0  0.2  0.4  0.0  0.0          0             2.1 FALSE
```

The columns of the algorithms give the share of runs in which the
predictor was more important than the best random variable
(`threshold = "max"`; a number such as `0.95` uses that quantile of the
random variables instead, which is less dependent on how many there
are). A predictor is dropped only when most algorithms do not support
it. Remove those, make new random variables, fit again, and repeat until
every predictor is kept, because importance is shared among predictors
and changes when one is removed.

A third reference is geographic position itself: fit the models with
`coordinate_layers(env)` as well, and
`compare_to_random(..., coordinates = "^coord_")` adds
`beats_coordinates`, the share of runs in which each predictor is more
important than the coordinates. A predictor that is not may stand in for
geography rather than for the environment.

## 13. Does the design depend on the grain?

The grain (cell size) of a model is usually whatever resolution the
rasters happen to have, yet spatial scale and resolution can change the
conclusions of distribution models (Henderson et al. 2023), and how well
suitability predicts local abundance depends on grain and on the scale
of the covariates (Brambilla et al. 2023; Ferrer-Ferrando et al. 2025).
[`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md)
repeats the preparation at a series of coarser grains and reports how
the design changes;
[`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md)
([below](#niche-breadth-and-shape-across-grains)) does the same for the
breadth and shape of the niche. At each grain
[`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md):

1.  aggregates the layers on disk with GDAL, one grain at a time (as
    [`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md)
    does), to the mean of the native cells, in floating point so that
    averages of integer layers are not rounded;
2.  keeps one record per cell
    ([`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md),
    [section
    7](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#one-point-per-raster-cell-and-background-points))
    and thins the records in environmental space
    ([`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md),
    [section
    8](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#environmental-thinning-and-thinning-by-distance));
3.  counts the records whose coordinate uncertainty spans too much of
    the niche at that grain
    ([`uncertainty_environment()`](https://kkonowalik.github.io/preENM/reference/uncertainty_environment.md),
    [section
    6](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#imprecise-records-keep-propagate-or-drop));
4.  samples the layers and runs the variable selection
    ([`sample_environment()`](https://kkonowalik.github.io/preENM/reference/sample_environment.md),
    [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md),
    [section
    5](https://kkonowalik.github.io/preENM/articles/predictors.html#selecting-predictor-variables-across-periods-and-regions)).

``` r

g <- grain_sensitivity(records, list(present = now, LGM = lgm),
                       factors = c(1, 2, 4, 8), sizes = 3:6, seed = 1)
g                                 # IN SHORT: up to which grain the set is stable
plot_grain_sensitivity(g, file = "grain_sensitivity")
write_grain_sensitivity(g, "grain")
```

The printout starts with the practical answer: the coarsest grain at
which the selected variable set (the top-ranked set of `size` variables)
is still the same as at the finest grain. Agreement between grains is
measured with the Jaccard index of the selected sets and of the
collections of passing sets; the latter is safer when several sets share
the top rank. The table also gives the records kept after cell and
environmental thinning, the share of records too uncertain for the
grain, the number of collinear pairs and the mean change of Spearman
rho. Give the periods or scenarios of the projections as datasets, as in
your own selection, so that novelty and gradient stability rank the sets
too. A record that sits near the edge of a coarse cell may span two
cells with different values, so the share of records too uncertain can
rise as well as fall with grain.

![Records kept, records too uncertain, agreement of the variable sets
with the finest grain and collinear pairs at four
grains](../reference/figures/grain_sensitivity.png)

Records kept, records too uncertain, agreement of the variable sets with
the finest grain and collinear pairs at four grains

Grain is a choice about the ecology (the scale at which the species
responds) and the data (the positional accuracy of the records); the
stable range is the room within which to make it. Treat “stable” (by
default the same set) as a preENM default, not a published limit.

### 13.1 Niche breadth and shape across grains

The grain also changes the niche the records describe. Matched to a 1 km
cell, a record gets the climate of that cell; matched to a 100 km cell,
the average of a large area, and records that fall in the same coarse
cell become one. Lu & Jetz (2026, *Global Ecology and Biogeography* 35,
e70350) measured the niche of 1810 bird species at grains from 1 to 128
km: for a quarter of them the niche breadth differed twofold or more
over that range, and only 63% of the species counted as niche
specialists (the narrowest fifth) at 1 km were still specialists at 128
km.
[`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md)
repeats their measurement for one set of records. At each grain it:

1.  averages the layers with GDAL over the coarse cells that hold
    records only (so a global 30 arc-second layer is not averaged as a
    whole), and keeps the coordinates of the records;
2.  counts the records in the same cell once (`dedupe = TRUE`, as Lu &
    Jetz did);
3.  computes the niche breadth as the generalized variance, the
    determinant of the covariance matrix of the variables at the records
    (Lu et al. 2021, *Methods in Ecology and Evolution* 12, 1953-1968),
    and splits it into the variance of each variable (the univariate
    breadths) and the niche shape, the determinant of the correlation
    matrix (1 - rho^2 for two variables: 1 for a round niche, near 0 for
    an elongated one).

``` r

ns <- niche_scaling(records, env[[c("bio1", "bio12")]],
                    factors = c(1, 2, 4, 8, 16, 32, 64, 128),
                    thin_km = 5, n_rep = 100)
ns                               # IN SHORT: how much breadth and shape change
plot_niche_scaling(ns, file = "niche_scaling")
plot_niche_scaling(ns, type = "ellipses")   # the niche at each grain
write_niche_scaling(ns, "grain")
```

![Niche breadth, the breadth of each variable and the niche shape at
four grains, relative to the
finest](../reference/figures/niche_scaling.png)

Niche breadth, the breadth of each variable and the niche shape at four
grains, relative to the finest

The printout says how many times wider or narrower the niche is at the
coarsest grain, which variable drives the change and whether the shape
changes. The table under it gives the measures of Lu & Jetz: the
coefficient of variation across grains (scale variability) and the slope
of log2(breadth) on the cell size in km (scale slope). It adds the
change per doubling of the cell, which does not depend on the grains
chosen, and the share of the change that comes from each variable. The
breadth is the product of its parts, so these shares sum to one. All
these measures are unit-free.

With `thin_km`, the records are thinned by distance `n_rep` times
([`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md),
[section
8](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#environmental-thinning-and-thinning-by-distance)),
and medians and 95% bands of the runs are reported, as Lu & Jetz did
with 100 thinned sets.

Counting the records of a coarse cell once gives isolated records in
rare conditions more weight, which can widen the niche at coarse grains
(Lu & Jetz 2026). The function therefore also reports the breadth with
the duplicates kept, as a dotted line in the figure. In the example
above it hardly changes, so the widening there comes from counting
records once, not from the climate. With real layers the averaging
matters more: temperature changes over short distances in mountains, and
in Lu & Jetz (2026) the temperature breadth changed most with grain,
narrower at coarse grains for some species and wider for others.

A change of twofold or more is called strong after the difference Lu &
Jetz counted. The limit of 1.25 for a moderate change, and 20% for the
shape, are preENM defaults, not from the literature. Use the result to
pick a grain matched to the accuracy of the records, to report the grain
with any niche breadth, and to compare species or studies only at the
same grain.

## 14. Mapping where a projection extrapolates

[`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
answers per variable;
[`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)
maps it, so that predictions in novel conditions can be masked or read
with care:

``` r

ex <- extrapolation_risk(reference = env_m, projection = env_2070)
ex                                         # IN SHORT: what each method flags
terra::plot(ex$raster[[c("nt1", "nt2", "mop")]])
novel <- ex$raster$nt1 < 0 | ex$raster$nt2 > 1   # outside a range, or a new combination
```

![NT1, NT2 and MOP for a projection beyond the calibration
area](../reference/figures/extrapolation.png)

NT1, NT2 and MOP for a projection beyond the calibration area

`nt1` (ExDet) is 0 inside the range of every variable and negative
outside; `nt2` above 1 marks combinations of values that the calibration
data lack although each value is within range, which range checks and
MESS miss; `mop` grades similarity to the nearest tenth of the
calibration data; `n_outside` and `most_novel` say how many variables
are out of range and which is the farthest. `reference` can also be a
table of the values at the records and background points used for
fitting. Prefer an even sample of M (the rasters, or the background
points) over the records alone: with a reference clustered like biased
records, MOP distances nearly doubled in a simulation
(`validation/validate_mop.R`), while the novelty flags of ExDet hardly
changed. As the extended MOP of Cobos et al. (2024, *Frontiers of
Biogeography* 17, e132916), `ex$outside` says which variables are out of
range and towards which end (the share of cells below and above each
range), and `detail = TRUE` maps it per variable (`<variable>_low`,
`<variable>_high`).

**Support by the training points.** Given the predictor values at the
points the model was fitted to (`training`, with a column `obs`, 1 for
presences), the function adds four layers that look at the training data
rather than at the calibration area:

- `di` and `aoa`: the dissimilarity index and the area of applicability
  of Meyer & Pebesma (2021, *Methods in Ecology and Evolution* 12,
  1620-1633): the distance to the nearest training point among the
  standardised predictors, each weighted by its importance (`weights`,
  e.g. an
  [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)
  result; equal weights otherwise, with a message), divided by the mean
  distance between training points. The AOA threshold is their published
  rule, the outlier-removed maximum of the training dissimilarity
  measured across cross-validation folds (`folds`, e.g. from
  [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md)),
  `min(Q3 + 1.5 x IQR, max)`, not the 0.95 quantile of the 2020
  preprint.
- `lpd`: the local training data point density of Schumacher et
  al. (2025, *Geoscientific Model Development* 18, 10185-10202), the
  number of training points within that threshold distance: one isolated
  point and many points give the same distance but not the same support.
- `shape`: Shape (Velazco et al. 2024, *Ecography* 2024, e06992), the
  Mahalanobis distance to the nearest training point relative to the
  spread of the training data, with an adjustable threshold
  (`shape_threshold`, default 50).

``` r

pts <- rbind(occ[c("lon", "lat")], bg[c("lon", "lat")])
training <- cbind(terra::extract(env_m, pts, ID = FALSE),
                  obs = rep(1:0, c(nrow(occ), nrow(bg))))
ex <- extrapolation_risk(env_m, env_2070, training = training,
                         folds = spatial_folds(pts, k = 5, block_size = 50),
                         weights = importance_stability(imp))
ex                                  # where the methods agree and disagree
plot_extrapolation_risk(ex)
```

![Cells flagged by each method on the same
projection](../reference/figures/extrapolation_flags.png)

Cells flagged by each method on the same projection

**Support by surveys.** The layers above depend on one species and its
model. `survey` asks a question that holds for every species: were
conditions like these ever surveyed? Give the sites visited by any
survey (or the records of the whole target group), and the layer
`coverage` compares, among the nearest neighbours of a cell in
environmental space, the surveyed sites with the conditions available: 0
= no surveyed site is similar, 0.5 = surveyed in proportion to how
common the conditions are, towards 1 = surveyed more. It is a model-free
counterpart of the environmental coverage of Bennion et al. (2027,
*Ecological Modelling* 525, 111960), who fitted boosted regression trees
to surveyed against random sites:

``` r

ex <- extrapolation_risk(env_m, env, survey = target_group_records)
ex                                  # share of the area never surveyed
terra::plot(ex$raster[["coverage"]])
```

![Coverage of the conditions by survey sites
(points)](../reference/figures/extrapolation_coverage.png)

Coverage of the conditions by survey sites (points)

Whether low coverage or high novelty really means poor predictions can
be measured with evaluation points:
[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
([section
19.4](https://kkonowalik.github.io/preENM/articles/validation.html#does-the-model-still-work-in-novel-conditions-accuracy-by-novelty)).

By default only the presences count as support (`support = "presence"`);
with `support = "all"` the background points count too, and the
diagnostics then partly measure the design of the background. No study
has shown which better predicts ecological error, so the output names
the set used.

The methods answer different questions: a value outside a range, a new
combination within the ranges, similarity to the nearest reference
conditions, an importance-weighted distance to the training points, the
number of training points nearby, and a distance relative to the spread
of the training data. The printout lists what each flags, and
`ex$disagreement` the share of cells flagged by one but not the other.
Disagreement is informative, not a sign that one method is wrong: a cell
can lie within every range but far from the presences, or outside the
range of a variable that matters little to the model. AOA, LPD and Shape
describe environmental support, not a validated error domain: the AOA
threshold comes from cross-validated distances, not from an error
threshold, neither AOA nor LPD has been validated for
presence-background models, and failures occur inside the AOA when
responses differ at the same predictor distributions (Chen et al. 2026,
*IEEE Transactions on Geoscience and Remote Sensing* 64, 4418217).

[`environment_shift()`](https://kkonowalik.github.io/preENM/reference/environment_shift.md)
gives the summary in numbers, in both directions: how much of the
present environment of the study area is gone in the projection, and how
much of the projection is new (Williams et al. 2007).

``` r

environment_shift(env_m, list(period_2 = env_p2, period_3 = env_p3))
#>  projection       variable shift_sd disappearing novel
#>    period_2          bio01     1.04         0.30  0.30
#>    ...
#> - period_2: 30% of present cells have conditions that disappear and 30%
#>     of projected cells have new ones. Expect a predicted decline that
#>     does not depend on the records; ...
```

The disappearing share matters as much as the new one: a model can only
call suitable what it saw during training, so when present conditions
disappear, most methods predict a decline for *any* species ([section
24](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#is-a-projected-change-driven-by-the-data-or-by-the-study-design)).

Novelty is not the same as uncertainty: a novel cell can get similar
predictions from all models, and models can disagree in familiar
conditions. Model disagreement is mapped in [section
21](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#ensembles-and-disagreement)
and its sources separated in [section
25](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#which-source-of-uncertainty-dominates-a-set-of-projections).

## 15. Final checks: sample size and climate period

``` r

check_sample_size(occ_thinned, env, k = 5)       # enough records? per predictor? per fold?
occ <- match_climate_period(occ, c(1981, 2010))  # records from the period of the climate data?
```

[`check_sample_size()`](https://kkonowalik.github.io/preENM/reference/check_sample_size.md)
counts occupied cells and compares them with the minimum numbers of van
Proosdij et al. (2016; 14 for narrow-ranged, 25 for widespread species),
with 10 records per predictor and with 5 per fold. Below these numbers,
true presence-only models (envelopes, distances and densities in
environmental space, e.g. in the proniche package) need no background
and make fewer assumptions; see [preENM with other modelling
software](https://kkonowalik.github.io/preENM/articles/other-software.html#proniche-presence-only-models).
[`match_climate_period()`](https://kkonowalik.github.io/preENM/reference/match_climate_period.md)
adds `period_match` (`within`, `before`, `after`, `unknown`) and
`years_outside`, and prints the counts; full dates such as `1985-05-03`
give their year.

[`assess_enm_data()`](https://kkonowalik.github.io/preENM/reference/assess_enm_data.md)
gathers the diagnostics you ran into one table: for each, the area of
the data, a status (ok, review, issue or info), the finding and what to
do. Each status is the verdict of the function that made the result;
there is deliberately no overall score, and a diagnostic that was not
run is absent, not “ok”.

``` r

assess_enm_data(sample_size = ss, m = m, l_stability = st,
                truncation = tr, predictors = sel, background = bs,
                target_group = tg, aggregation = sa)
```

### 15.1 How many runs and background sets? A pilot before the full run

An ensemble of replicates (background or pseudo-absence sets, and runs
within each set: cross-validation splits, bootstraps or seeds) is an
average, and an average of a few noisy replicates is itself noisy: draw
the sets and runs again and the map changes a little. Habit decides the
number of replicates more often than the data (“we always use 5”), but
the answer depends on how noisy the models are, and it can differ
between algorithms and between the mean map, the binary map, the
uncertainty map, variable importance and evaluation scores. The number
has to be chosen before the full run, yet it can only be measured on
models: so fit a small pilot first.
[`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md)
measures the noise of the pilot and works out how many sets and runs the
full run needs, at the least cost. preENM fits nothing; the pilot is
fitted with your modelling software.

**What is the pilot?** A small version of the full run: the same
records, predictors, background strategy, folds and algorithms, but with
more sets and runs than you think you need (e.g. 5 sets x 5 runs),
predicted to the study area or to a sample of its cells. What goes into
[`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md)
are the predictions of the **individual models**, one per set, run and
algorithm, never an ensemble: an ensemble has already averaged the
replicates whose noise is to be measured. A raster is read only at
`n_cells` random cells (5000 by default), so a pilot projected to part
of the area, or only to a sample of its cells, is enough.

**What more replicates buy.** More replicates do not make a single model
better. They make the average over replicates, and the spread around it,
less noisy. “How many are enough” is therefore a question about the
Monte Carlo error of the ensemble: the standard error of the mean of the
replicates (Koehler et al. 2009, *The American Statistician* 63,
155-162), which shrinks as one over the square root of their number.

**Sets and runs are nested, and they are not interchangeable.** A new
run within a set re-uses that set’s background points; a new set draws
new ones. In every cell, a nested analysis of variance of the pilot
splits the variance of the predictions into a part between sets and a
part between runs within a set. The error of the mean of `B` sets with
`R` runs each is

`error = sqrt(var_set / B + var_run / (B * R))`

More runs shrink only the second term. When most of the noise comes from
the background sets, 100 runs of 3 sets are worse than 3 runs of 10
sets:

| Design (sets x runs) | Models | Error of the mean, for sd_set = 0.04 and sd_run = 0.06 |
|----|----|----|
| 3 x 3 | 9 | 0.031 |
| 5 x 5 | 25 | 0.021 |
| 10 x 3 | 30 | 0.017 |
| 3 x 100 | 300 | 0.023 |

**The cost of a set and of a run.** If every model costs the same, the
cheapest design usually has more sets and few runs. A set may cost more
than a run, e.g. when only the full model of each set is projected to
every period while the runs are only evaluated. The best number of runs
per set is then about `sqrt(cost_set / cost_run * var_run / var_set)`
(the optimal allocation of two-stage sampling; Cochran 1977, *Sampling
Techniques*, chapter 10). `cost = c(set = 20, run = 1)` says that a set
costs 20 runs more than its runs, and the function searches every whole
number of sets and runs for the cheapest design that reaches the
tolerance.

``` r

# A. A pilot fitted with biomod2 (`mod`, e.g. 5 pseudo-absence sets x 5
#    runs, as in the biomod2 article). Use the projections of the
#    individual models, not the output of BIOMOD_EnsembleForecasting():
#    one layer per model, named species_PA1_RUN1_GLM, ..., from which
#    preENM reads the set, run and algorithm, so no `design` is needed
proj  <- BIOMOD_Projection(bm.mod = mod, proj.name = "pilot", new.env = env,
                           models.chosen = "all")
pilot <- get_predictions(proj)
rs <- replicate_sufficiency(pilot, threshold = 0.5)

# B. A pilot fitted with any other software: one prediction raster per
#    model, and a table saying which background set, run and algorithm
#    each layer comes from (or a matrix of predictions at sample points,
#    one column per model, with the same table)
pilot2 <- terra::rast(c("rf_set1_run1.tif", "rf_set1_run2.tif",
                        "rf_set2_run1.tif", "rf_set2_run2.tif"))
design <- data.frame(set = c(1, 1, 2, 2), run = c(1, 2, 1, 2),
                     algorithm = "RF")
rs2 <- replicate_sufficiency(pilot2, design, threshold = 0.5)

rs                                     # how many sets and runs are enough?
plot_replicate_sufficiency(rs, algorithms = TRUE)   # error against sets
plot_replicate_sufficiency(rs, "components")        # sets or runs?
plot_replicate_sufficiency(rs, "map")               # where the error is
write_replicate_sufficiency(rs, "replicates")       # the tables as CSV

# a set costs 20 runs more (its projections); also judge the SD map
replicate_sufficiency(pilot, cost = c(set = 20, run = 1), sd_map = TRUE)
```

Maxent (java) run with replicates writes one grid per replicate; all of
them share one background, so the variation between background sets
cannot be judged from them. For several sets, run Maxent once per
background file
([`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
writes them) and give the set of each grid in `design`. The biomod2
article shows a whole pilot, including evaluation scores and variable
importance ([preENM with
biomod2](https://kkonowalik.github.io/preENM/articles/biomod2.html#how-many-pseudo-absence-sets-and-runs)).

![Monte Carlo error of the ensemble mean and of each algorithm against
the number of background sets, for 1 to 10 runs per set, in a simulated
pilot of 5 sets x 5 runs](../reference/figures/replicate_designs.png)

Monte Carlo error of the ensemble mean and of each algorithm against the
number of background sets, for 1 to 10 runs per set, in a simulated
pilot of 5 sets x 5 runs

The printout leads with the answer, for example:

    - With 5 sets x 5 runs, the Monte Carlo error of the ensemble mean map is
      at most 0.016 in 90% of the cells, above the tolerance of 0.01. The
      cheapest design that reaches it is 18 sets x 1 run (18 models per
      algorithm).
    - Background sets cause 85% of this error and runs within a set 15%. More
      runs cannot reduce the part due to the sets: add sets rather than runs.
    - Resampling the 5 sets, the number of sets needed at 1 run per set ranges
      from 14 to 21 (90% of 200 bootstrap resamples) ...
    - The algorithms differ: on its own, GBM 66 sets x 1 run, GLM 18 sets x 1
      run and Maxent_LQ 21 sets x 1 run would reach the tolerance ...

![Standard deviation between background sets and between runs within a
set, per algorithm and for the
ensemble](../reference/figures/replicate_components.png)

Standard deviation between background sets and between runs within a
set, per algorithm and for the ensemble

What it reports, and how to read it:

- **The ensemble and each algorithm.** The ensemble is formed per set
  and run as the (weighted, `weights`) mean of the algorithms, so a
  background set shared by all algorithms is handled correctly. Each
  algorithm is also judged alone: a random forest or boosted trees may
  need many more replicates than a GLM. Its noise enters the ensemble
  scaled by its weight, so the ensemble may be precise while a map of
  that algorithm alone is not; if you report single-algorithm maps, read
  their rows.
- **Targets other than the mean map.** With `threshold`, the share of
  cells expected on the other side of the threshold than with infinitely
  many replicates (cells close to the threshold change class most
  easily). With `sd_map = TRUE`, the error of the map of the standard
  deviation between models, the usual uncertainty map (estimated by
  resampling the pilot; approximate).
- **Variable importance** (`what = "importance"`, a long table as from
  biomod2’s
  [`get_variables_importance()`](https://biomodhub.github.io/biomod2/reference/getters.out.html)):
  the error of each variable’s mean share, and whether neighbours in the
  ranking are resolved (their difference larger than twice its error,
  from the paired differences).
- **Evaluation scores** (`what = "evaluation"`,
  e.g. [`get_evaluations()`](https://biomodhub.github.io/biomod2/reference/getters.out.html)):
  the error of each algorithm’s mean score, and whether the order of the
  algorithms is resolved. Comparing algorithms may need more runs than
  making the maps, or fewer.
- **How firm the advice is.** The variance between sets rests on the
  number of sets minus one. The per-cell variances are moderated by
  empirical Bayes (Smyth 2004, *Statistical Applications in Genetics and
  Molecular Biology* 3, 3): without it the 90th percentile of noisy
  estimates from 3-5 sets overstates the need by a third or more. A
  bootstrap of the sets gives an interval for the number of sets needed.
  With one set the variation between sets is unknown, and with one run
  per set the two sources cannot be told apart; the printout says so.
- **What it does not measure.** The error is the noise of replication,
  not the bias of the models: a precise ensemble can be precisely wrong.
  The defaults (an error of 0.01 on the 0-1 scale in 90% of the cells,
  1% of cells changing class, twice the error for a resolved order) are
  preENM defaults, not from the literature; choose them for the use of
  the map.

**Before the pilot.** Background sets differ partly because they sample
different environments.
[`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md)
now also reports how different two sets of the same size are: the share
of covered environmental bins they have in common and the share of
points that would have to move to make them alike
([9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort)).
Small differences make large differences between models less likely, but
some algorithms amplify them, so the number of sets is settled on the
pilot models.

## 16. Preparing data for integrated models

Integrated species distribution models combine presence-only records,
presence-absence surveys and counts in one model, each with its own
observation process (Zulian et al. 2021, *Diversity and Distributions*
27, 2498-2509; Morera-Pujol et al. 2023, *Ecography* e06451). For
data-deficient, narrow-ranged species, integration improved models
compared with presence-absence data alone, though only slightly, and
more clearly compared with presence-only data (Makinen et al. 2026,
*Diversity and Distributions* 32, e70157). preENM does not fit them; it
prepares their input, keeping track of the kind of data each record is
from merging to export.

1.  **Merge with a data type per source.**
    [`merge_occurrences()`](https://kkonowalik.github.io/preENM/reference/merge_occurrences.md)
    adds `data_type` (`"presence_only"`, `"presence_absence"`,
    `"abundance"` or your own label) and `response` (1 for presences,
    1/0 for surveys, the count otherwise; read from `occurrenceStatus`,
    `present`, `individualCount` or a column you name). Presence-only
    records whose `occurrenceStatus` is `ABSENT` or `NOT_DETECTED` are
    reported, and removed in the next step.
2.  **Filter each type with its own settings.**
    [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
    takes a list of settings named by data type: a structured survey
    need not pass the coordinate-precision tests meant for herbarium
    records. Absences are exempt from the tests that judge whether a
    presence is plausible (range, isolation, climate limits).
    [`filter_report()`](https://kkonowalik.github.io/preENM/reference/filter_report.md)
    gives one column per data type and
    [`record_fate()`](https://kkonowalik.github.io/preENM/reference/record_fate.md)
    shows the type and response of each record.
3.  **Export.**
    [`export_integrated()`](https://kkonowalik.github.io/preENM/reference/export_integrated.md)
    returns one dataset per data type (or per source,
    `split = "source"`) in the structure the modelling package expects,
    with no dependency on it.

``` r

occ <- merge_occurrences(GBIF = gbif, herbarium = specimens, survey = plots,
                         counts = transects,
                         data_type = c(survey = "presence_absence",
                                       counts = "abundance"))
st <- list(presence_only    = filter_settings("strict"),
           presence_absence = filter_settings("lenient",
                                drop_tests = c("coarse_decimals",
                                               "grid_cell_centre")),
           abundance        = filter_settings("lenient"))
res <- filter_occurrences(occ, st, layers)
filter_report(res)                    # outcomes per data type

ex <- export_integrated(res, "PointedSDMs", split = "source",
                        crs = "EPSG:3035")
ex                                    # datasets, prevalence, warnings
# PointedSDMs::startISDM(ex$export$data, Projection = ex$export$args$Projection,
#                        responsePA = "present", responseCounts = "counts", ...)
```

| Format | What you get |
|----|----|
| `"intSDM"` | per dataset, the arguments of `$addStructured()`: `dataStructured` (`sf`), `datasetType` (`"PO"`, `"PA"`, `"Counts"`), `responseName`, `trialsName`, `speciesName`, `datasetName`; `do.call(workflow$addStructured, d)` |
| `"PointedSDMs"` | `data`: named `sf` objects, presence-absence with column `present`, counts with `counts`, presence-only without a response column (how PointedSDMs recognises them); `args`: `responsePA`, `responseCounts`, `trialsPA`, `Projection`, `speciesName` |
| `"biomod2"` | per dataset and species, the arguments of [`BIOMOD_FormatingData()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_FormatingData.html): `resp.name`, `resp.var`, `resp.xy`, `data.type` (`"binary"`, `"count"`, `"abundance"`); biomod2 models each data type separately rather than integrating them (Gueguen et al. 2026, *Ecography* e08588) |
| `"generic"` | data.frames with `species`, `x`, `y`, `response`, `data_type`, `source` |

The printout warns about presence-absence datasets without absences
(they cannot inform a presence-absence likelihood), extreme prevalence
and small datasets;
[`write_integrated()`](https://kkonowalik.github.io/preENM/reference/write_integrated.md)
saves one CSV per dataset. Thin presence-only data with
[`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md)
per data type, not across types: a survey absence and an opportunistic
presence in one cell are both information.
