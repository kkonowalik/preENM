# Maps, ranges and uncertainty

Ensembles, thresholds, range metrics, biotic, suitability and climate
velocity, projected change against the study design, sources of
uncertainty and data sparseness.

## 21. Ensembles and disagreement

[`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
takes the prediction rasters of the models (a SpatRaster or
files/folders, from any software) and the result of
[`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md)
or
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md),
and returns the ensemble together with the disagreement between the
models in every cell:

``` r

ens <- ensemble_models(sim$models, sel)          # PCAm of the selected models
ens                                              # where do the models disagree?
plot_ensemble(ens, file = "ensemble.pdf")        # ensemble and SD side by side
ensemble_models(prediction_folder, sel, method = "pcam",
                filename = "ensemble.tif")       # large rasters, written to disk
```

![Median of the selected models and the standard deviation between
them](../reference/figures/ensemble.png)

Median of the selected models and the standard deviation between them

- **Which models:** only the selected models of
  [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md),
  or the Pareto front of
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md);
  dominated or unselected models are left out (`use = "all"` keeps them
  all).
- **How they are combined:** `"pcam"` (default: the median of the half
  of the models closest to their common trend, the first principal
  component of the standardised predictions; with fewer than three
  models the median;
  [`plot_ensemble_pca()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble_pca.md)
  shows the loadings, and the printout warns when the first component
  explains less than `pc_warn` (default half) of the variance, so that
  there is hardly a common trend: a reason to compare the methods, not
  to drop PCAm, since the models on a consensus axis of 29.9% still
  projected the range shifts of 116 British birds significantly better;
  Araujo et al. 2005, *Global Ecology and Biogeography* 14, 529-538),
  `"median"`, `"mean"` or `"weighted"` (weights `1 - distance`, the
  compromise score of the evaluation, or your own `weights`). Models on
  0-100 or 0-1000 are brought to 0-1 first (see [Prediction
  scales](https://kkonowalik.github.io/preENM/articles/evaluation.html#prediction-scales-0-1-0-100-0-1000)).
- **Why weighting is not the default:** weights based on the evaluation
  reward predicting the data the models were evaluated on, which is not
  the same as predicting new areas or periods. In transfers across
  continents, consensus models weighted by AUC were worse than the
  median of the models closest to their common trend, and the mean was
  pulled by models with extreme predictions (Zhu et al. 2021,
  *Ecological Modelling* 448, 109502). Zhu et al. recommend PCAm. The
  support depends on the study: with eight algorithms and 28 threatened
  plants, the unweighted mean and the weighted average were
  significantly more robust than the median of the PCA-selected models
  by AUC (Marmion et al. 2009, *Diversity and Distributions* 15, 59-69).
  No study shows PCAm closer to the true suitability than the mean or
  median, or says when to prefer them: compare the methods on your
  models with
  [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md)
  (below).
- **Disagreement:** the standard deviation (`sd`) and coefficient of
  variation (`cv`) of the predictions of the models used, per cell. The
  printout says how much the models disagree, on how much of the area
  the SD exceeds 0.1 and 0.2 (preENM defaults for predictions on the 0-1
  scale), at which level of the ensemble prediction the disagreement is
  highest, and which model departs most from the ensemble. It is
  variation among the predictions supplied, so it may not reveal a bias
  that all models share (the same records, predictors or similar
  algorithms), the case in which combining does not repair their error;
  no published study relates the spread in a cell to the error of the
  prediction there.
- **Large rasters:** terra combines the layers block by block from disk;
  above 10 million cells every intermediate layer goes to a temporary
  file, and the block size follows
  `terra::terraOptions(memfrac, memmax)`. `filename` writes the result
  (layers `ensemble`, `sd`, `cv`) to a GeoTIFF.

How much does the ensemble depend on the method?
[`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md)
combines the same models with every method on one sample of cells and
gives the mean absolute difference and rank correlation between methods,
the suitable share at a threshold, and the AUC at independent points:

``` r

es <- ensemble_scenarios(sim$models, sel, threshold = 0.5,
                         presence = test_pres, absence = test_bg)
es
plot_ensemble_scenarios(es)          # each method against the median
```

### 21.1 How many runs and background sets are enough?

An ensemble of replicates (background or pseudo-absence sets, and runs
within each set: cross-validation splits, bootstraps or seeds) is an
average, and an average of a few noisy replicates is itself noisy: draw
the sets and runs again and the map changes a little. Habit decides the
number of replicates more often than the data (“we always use 5”), but
the answer depends on how noisy the models are, and it can differ
between algorithms and between the mean map, the binary map, the
uncertainty map, variable importance and evaluation scores.
[`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md)
measures it on models you have already fitted (a pilot) and works out
how many sets and runs would be enough, at the least cost.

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

# a pilot: 5 background sets x 5 runs x 3 algorithms, predictions as rasters
# (or a matrix with one column per model); names in biomod2's format
# (species_PA1_RUN1_GLM) are read, otherwise give `design`
rs <- replicate_sufficiency(pilot, threshold = 0.5)
rs                                     # how many sets and runs are enough?
plot_replicate_sufficiency(rs, algorithms = TRUE)   # error against sets
plot_replicate_sufficiency(rs, "components")        # sets or runs?
plot_replicate_sufficiency(rs, "map")               # where the error is
write_replicate_sufficiency(rs, "replicates")       # the tables as CSV

# a set costs 20 runs more (its projections); also judge the SD map
replicate_sufficiency(pilot, cost = c(set = 20, run = 1), sd_map = TRUE)
```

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

**Before modelling.** Background sets differ partly because they sample
different environments.
[`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md)
now also reports how different two sets of the same size are: the share
of covered environmental bins they have in common and the share of
points that would have to move to make them alike
([9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort)).
Small differences make large differences between models less likely, but
some algorithms amplify them, so the number of sets is settled on the
pilot models.

## 22. Thresholds: how much does the mapped range depend on the rule?

A binary map needs a threshold, and the rules for choosing it disagree
enough to change the mapped range considerably, so report several
together (Hellegers et al. 2025, *Diversity and Distributions* 31,
e70019) or choose the rule by the goal of the study: rules that minimise
underprediction (maxTSS, DSS) suit e.g. finding where invasive species
may establish, rules that penalise overprediction (MCC, F) suit
extinction-risk assessments.
[`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
takes the predictions at presence and at absence/background points (two
vectors, or the table of
[`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
for several models at once) and gives, for each rule, the threshold,
sensitivity, specificity, TSS and the predicted-suitable share (the
share of absence/background points at or above the threshold; with
background that represents the study area, the share of the area mapped
as suitable):

``` r

tab <- extract_predictions(models, presence, background)
th <- thresholds(tab)                          # all rules, every model
th                                             # how much the mapped range varies
plot_thresholds(th, file = "thresholds.pdf")
ag <- threshold_agreement(models[["GLM"]], th, model = "GLM")
ag                                             # area suitable under all / most / any rule
terra::writeRaster(ag$count, "GLM_rules_suitable.tif")
```

![Share of the background mapped as suitable under each
rule](../reference/figures/thresholds.png)

Share of the background mapped as suitable under each rule

| Rule | Threshold |
|----|----|
| `maxSSS`, `maxTSS` | maximum of sensitivity + specificity (the same criterion under two names; Liu et al. 2013 recommend it for presence-background data; almost unaffected by the ratio of presences to random points, Liu et al. 2016, *Ecology and Evolution* 6, 337-348) |
| `equal_ss` | sensitivity equal to specificity (DSS) |
| `maxMCC`, `maxF` | maximum of Matthews’ correlation coefficient or of the F-measure; they penalise overprediction and give smaller ranges (in 1671 European plants the median range under maxTSS was 3.6 and 9.2 times that under MCC and F; Hellegers et al. 2025); need true or pseudo-absences |
| `prevalence` | predicted prevalence equal to the observed one, or to a `prevalence` you give; prevalence estimated from a threshold was almost always biased (Liu et al. 2016), so the share mapped as suitable is not the share occupied |
| `fixed_sens` | keeps at least `sensitivity` of the presences (default 0.95) |
| `p10` | 10th percentile of the presence predictions (about a fixed sensitivity of 0.90) |
| `mutation_point` | the break of Boyce’s predicted-to-expected curve (100 classes) found by threshold regression (BTQR, Yu et al. 2024); needs no absences, usually strict; evaluated so far only by its developers |

The printout says how many times larger the area of the most inclusive
rule is than that of the least inclusive one.
[`threshold_agreement()`](https://kkonowalik.github.io/preENM/reference/threshold_agreement.md)
counts, for every cell of a prediction raster, the rules that call it
suitable: the cells suitable under all rules are the robust core of the
range, those suitable under at least one its widest extent. Restrict the
set with `rules`, e.g. `thresholds(tab, rules = c("maxSSS", "p10"))`.

## 23. Range metrics for conservation assessment

A suitability map is rarely the final product: an assessment needs the
measures of the range derived from it, the quantities of the IUCN Red
List criterion B (Omar and Elgamal 2021, *Kew Bulletin* 76, 477-496),
usually obtained with ConR (Dauby et al. 2017, *Ecology and Evolution*
7, 11292-11303) or by hand in a GIS, and the landscape structure of the
range (Curd et al. 2023, *Global Change Biology* 29, 631-647).
[`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md)
computes them from the binary maps under every threshold rule:

``` r

th <- thresholds(tab, rules = c("maxSSS", "p10", "maxMCC"))
rm <- range_metrics(c(present = ens_now, future = ens_2070), th,
                    threat_km = 10, occurrences = records, occupied = TRUE)
rm                                     # does the rule change the category?
plot_range_metrics(rm, "AOO_km2", file = "aoo.pdf")
write_range_metrics(rm, "range_metrics")
```

![AOO under each threshold rule, present and
future](../reference/figures/range_metrics.png)

AOO under each threshold rule, present and future

- **EOO**: the minimum convex polygon of the suitable cells; **AOO**:
  the 2 x 2 km grid cells (IUCN standard) containing suitable area; the
  **number of locations**: cells of a grid of the size of one
  threatening event (`threat_km`). All three are computed in an
  equal-area projection (a warning or message says when one is set up),
  and the grids are placed to give the fewest cells, as ConR does. EOO
  is never smaller than AOO. The minimum convex polygon spans the gaps
  of a disjunct or fragmented range and overstates it (Burgman & Fox
  2003, *Animal Conservation* 6, 19-28); `eoo_concave = 0.3` adds a
  concave EOO beside the IUCN one. With `occurrences`, the EOO of the
  records themselves (the usual basis of an IUCN assessment) is reported
  too.
- **Area and landscape structure** (Curd et al. 2023): total suitable
  area, number and sizes of patches, largest patch index, edge density,
  distance to the nearest other patch and, for continuous input, mean
  suitability per patch.
- **What the area is**: the thresholded suitable area, under each rule.
  It is neither the expected occupied area (cell area times occupancy
  probability, summed; it needs calibrated probabilities that the
  relative suitability of a presence-only model does not give) nor an
  integrated suitability index (cell area times suitability). Which one
  an application needs is a question of fitness for purpose
  (Guillera-Arroita et al. 2015, *Global Ecology and Biogeography* 24,
  276-292). EOO is none of them: it describes the envelope of the range,
  not an occupied area.
- **Threshold sensitivity**: AOO and EOO under different rules can cross
  a Red List threshold, so the printout says when the threshold met
  depends on the rule rather than on the species. Report the range. It
  measures sensitivity to the rule, not distance from the truth: against
  a known AOO simulated for five Patagonian raptors, the AOO of Maxent
  presence-background models correlated with the truth at r = 0.09 under
  every threshold, that of integrated SDMs with a model of detection and
  sampling at r = 0.78 (McCabe et al. 2026, *Diversity and
  Distributions* 32, e70271). An accurate AOO needs an observation
  model, not a better threshold rule. In 148 Swiss plants, SDM range
  sizes mostly failed to register simulated extinctions of 10-50% of the
  occurrences, and often grew (Breiner et al. 2017, *Diversity and
  Distributions* 23, 484-495).
- **Occupied patches** (`occupied = TRUE`): only patches containing a
  record, since the predicted suitable area is larger than the occupied
  area.
- **Change** between projections, for every metric and rule. Projected
  changes are uncertain in both directions: over a century of climate
  and land-use change, models foresaw fewer than a third of the observed
  extirpations, missed many colonisations and predicted extirpations
  that had not happened where change was largest (Auffret et al. 2024,
  *Diversity and Distributions* 30, e13834). Read the proportional
  change: for 354 bird species back-cast to 1981, a common threshold and
  the default logistic output overstated the effect of past climate
  change on range size and could misplace where ranges expand or
  contract most, which proportional change avoided (Smith & Levine 2025,
  *Methods in Ecology and Evolution* 16, 854-865). Each change is
  computed within one rule: the smallest area under one rule against the
  largest under another is a contrast between methods, not an
  uncertainty interval. How fast and in which direction the range moves
  is in [23.1](#how-fast-does-the-range-move-biotic-velocity) below.
- A threshold met is not a listing: criterion B also needs two of the
  conditions (a) to (c), and an assessment needs evidence on threats
  that a model cannot give (IUCN 2012). For millions of cells, aggregate
  the map first (e.g. to 1 km); a noisy map of 4 million cells takes
  about half a minute per rule.

### 23.1 How fast does the range move? Biotic velocity

The same prediction rasters, given for two or more periods with the time
each represents, say how fast and in which direction the predicted
distribution moves.
[`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
reports, between consecutive periods (and from the first to the last),
the velocity of the centroid in km per year with its bearing, the
velocities of the two margins separately, and, with a digital elevation
model, the velocity of the mean elevation and of the lower and upper
elevational margins:

``` r

bv <- biotic_velocity(c(ens_1990, ens_2050, ens_2090),
                      times = c(1990, 2050, 2090), thresholds = th,
                      elevation = dem)
bv                                      # centroid, margins, acceleration
plot_biotic_velocity(bv)                # positions over time, velocities on segments
plot_biotic_velocity(bv, type = "track")     # the centroid on the map
write_biotic_velocity(bv, "velocity")
```

With `maps = TRUE` the cell-by-cell velocities below are returned as
maps too, one forward and one backward layer per pair of periods and
rule (`bv$maps`, `plot_biotic_velocity(bv, type = "map")`); for
continuous predictions without a threshold, see
[23.2](#velocity-without-a-threshold-continuous-suitability) below.

![Position of the centroid and of the northern and southern margins over
three periods, labelled with their
velocities](../reference/figures/biotic_velocity.png)

Position of the centroid and of the northern and southern margins over
three periods, labelled with their velocities

- **Margins**: the latitudes (or, with `axis = "east"`, longitudes) at
  which the cumulative weight of the distribution, ordered from south to
  north, reaches 5% and 95% (`margins`; a preENM default, not from the
  literature). Leading and trailing margins often move at different
  speeds, and even in opposite directions (Ordonez & Williams 2013,
  *Ecology Letters* 16, 773-781, for the core-distribution boundaries of
  trees since the last glaciation; Lenoir & Svenning 2015, *Ecography*
  38, 15-28), so both are reported. The centroid can stand still while
  both margins move apart (an expansion about a stable centre); the
  printout says so.
- **Weighting**: binary maps (or continuous maps cut at each rule of
  `thresholds`) weight every suitable cell by its area, so the centroid
  is that of the suitable area. Continuous predictions weight every cell
  by suitability times area: low values across the whole extent pull the
  centroid and margins towards its middle, so continuous velocities are
  smaller and depend on the scale of the output. With `thresholds`, both
  are reported, and the spread over the rules shows how much the
  velocity depends on the thresholding. Give a sequence of thresholds
  (`thresholds = seq(0.1, 0.9, 0.1)`) and
  `plot_biotic_velocity(bv, type = "thresholds")` draws every velocity
  against the threshold: the counterpart, for predictions, of the bin
  width of climate velocity (23.3 below).
- **Forward and backward** (terms of Hamann et al. 2015 and Carroll et
  al. 2015): *forward* starts from today’s range and asks how far each
  currently suitable cell is from the nearest cell suitable later, which
  is high where the range is lost locally; *backward* starts from the
  future range and asks how far each newly suitable cell is from the
  nearest cell suitable today, which is high in new parts of the range
  that colonists would have to reach. Forward is about losing, backward
  about gaining.
- **Cell by cell**: for binary weightings, the forward velocity of each
  cell suitable earlier (the distance to the nearest cell suitable
  later) and the backward velocity of each cell suitable later (from the
  nearest cell suitable earlier), summarised by median and 95th
  percentile. These are the analog-based biotic velocities of Carroll et
  al. (2015, *PLoS ONE* 10, e0140486), who applied the climate-velocity
  algorithm of Hamann et al. (2015, *Global Change Biology* 21,
  997-1004) to predicted ranges. As maps, 0 marks cells that stay
  suitable and infinity cells with no suitable cell in the other period;
  distances are straight lines, ignoring barriers. They need binary
  maps: with continuous suitability there is no “nearest suitable cell”.
- **Series**: with more than two periods, the velocities between
  consecutive pairs show whether the shift accelerates (`change`).
- **Limits**: the velocity is a geometric property of two maps, not a
  dispersal prediction: how fast the species would have to move to keep
  up, not how fast it can. It depends on the threshold rule and on the
  extent: a margin at the edge of the extent cannot move beyond it (the
  printout warns), and the continuous centroid depends on how much
  unsuitable area the extent contains. Compare scenarios, periods or
  models within one extent, not across studies, and use the same mask in
  every period. Values are read at a regular grid of at most `n_sample`
  cells (the same cells in every period), so positions are resolved to
  its spacing, which the printout gives.

### 23.2 Velocity without a threshold: continuous suitability

The cell-by-cell velocities of 23.1 need binary maps.
[`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md)
maps velocity from continuous predictions, without a threshold:

``` r

sv <- suitability_velocity(c(ens_1990, ens_2090), times = c(1990, 2090))
sv                                     # weighted medians; levels chosen
plot_suitability_velocity(sv)
suitability_velocity(c(ens_1990, ens_2090), times = c(1990, 2090),
                     method = "gradient")  # bioclimatic velocity
```

![Forward and backward suitability velocity of a range that retreats
north while a new suitable area appears in the
north-east](../reference/figures/suitability_velocity.png)

Forward and backward suitability velocity of a range that retreats north
while a new suitable area appears in the north-east

- **At least as suitable** (`method = "levels"`, the default; a preENM
  method): the forward velocity of a cell with suitability *s* is the
  distance to the nearest cell at least as suitable later; the backward
  velocity, from the nearest cell at least as suitable earlier. It is
  the binary velocity of 23.1 at every threshold at once, each cell at
  its own value. Cells of low suitability move little (many cells are at
  least as suitable), so the summaries are weighted by suitability.
- **How many levels**: the search runs over levels of suitability
  (quantiles, so each holds as many cells). Coarse levels can only
  underestimate the distances, and finer ones converge on the exact
  value without adding noise, unlike the two-sided bins of climate
  velocity in 23.3 below. With `levels = "auto"` the number is doubled
  from 8 until the weighted median and 90th percentile change by less
  than 2% (`tol`; a preENM default, not from the literature);
  `sv$convergence` and
  `plot_suitability_velocity(sv, type = "convergence")` show the path.
- **Gradient** (`method = "gradient"`): the temporal change of
  suitability divided by its spatial gradient, the speed of the
  iso-lines of suitability (Serra-Diaz et al. 2014, *Diversity and
  Distributions* 20, 169-180, after Loarie et al. 2009, *Nature* 462,
  1052-1055). It is local: it tends to infinity where suitability is
  flat and does not see that a summit’s suitability can vanish with
  nowhere to go (Hamann et al. 2015). Given for comparison with studies
  that used it.
- Both depend on the scale of the predictions, so compare maps from the
  same model output, and on the extent and resolution, as above.

### 23.3 How fast does the climate move? Climate velocity

The same question asked of the climate layers themselves, without a
species: for every cell, how far away is the nearest cell whose climate
in the other period matches, divided by the time between the periods
(the distance-based velocity of Hamann et al. 2015, *Global Change
Biology* 21, 997-1004).
[`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md)
computes it in two directions:

``` r

cv <- climate_velocity(climate_1981_2010, climate_2071_2100, interval = 90,
                       bins = 100)           # PCA of the layers, 2 axes
cv                                           # medians, disappearing and novel climates
plot_climate_velocity(cv)                    # forward and backward maps
write_climate_velocity(cv, "climate_velocity")
```

![Forward and backward climate velocity of a mountainous landscape
warming by 2 degrees in 80 years, on a logarithmic colour scale: slow on
slopes, faster on plains, no analogue (black) on the highest summits
and, backward, for the warmest future
climates](../reference/figures/climate_velocity.png)

Forward and backward climate velocity of a mountainous landscape warming
by 2 degrees in 80 years, on a logarithmic colour scale: slow on slopes,
faster on plains, no analogue (black) on the highest summits and,
backward, for the warmest future climates

- **Forward** (present to future): the distance from each cell to the
  nearest cell with its present climate in the future, the exposure of
  what lives there now. Infinite where the climate disappears from the
  extent.
- **Backward** (future to present): the distance from each cell to the
  nearest cell with its future climate today, from which colonists
  adapted to it would have to come. Infinite where the future climate is
  novel.
- **Matching**: a match is a shared bin. Several layers are first
  replaced by `n_axes` principal components of the pooled present and
  future values, so correlated variables do not count twice, and every
  axis is binned with the same width (`bins` intervals over the first
  axis; Hamann et al. used 100 to 120). Narrower bins raise the
  velocities and the share of cells without an analogue; wider bins
  lower them until most cells keep their bin. Compare maps made with the
  same layers, bins and resolution.
- **How much the bins matter**:
  [`climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity_sensitivity.md)
  recomputes the velocity over a range of bins from one reading of the
  layers and draws the picture of Hamann et al. (2015, Fig. 2): the
  median velocity with its interquartile band, and the shares of the
  area without an analogue and with velocity 0. Choose bins where the
  median changes slowly and few cells lack an analogue, and report the
  neighbouring settings as the sensitivity:

``` r

s <- climate_velocity_sensitivity(climate_1981_2010, climate_2071_2100,
                                  interval = 90,
                                  bins = c(10, 25, 50, 100, 200, 400))
s                                     # where velocities are stable
plot_climate_velocity_sensitivity(s)
```

![Median forward and backward climate velocity with interquartile band,
and the shares of the area without an analogue and unchanged, against
the number of
bins](../reference/figures/climate_velocity_sensitivity.png)

Median forward and backward climate velocity with interquartile band,
and the shares of the area without an analogue and unchanged, against
the number of bins

- **Forward and backward**: forward starts from today (where will this
  place’s climate be found later; high where today’s climate leaves, the
  exposure of what lives there), backward from the future (where is this
  place’s future climate found today; high where it is far from anywhere
  that has it now, so adapted organisms would have to come far).
- **Reading it beside biotic velocity**: climate velocity assumes that a
  population needs exactly its present climate and is an upper bound on
  the movement a species needs; biotic velocity
  ([23.1](#how-fast-does-the-range-move-biotic-velocity) above) assumes
  it tolerates every climate of its predicted range and is a lower bound
  (Carroll et al. 2015). Both are straight-line distances within the
  extent: a cell near the edge may have its match outside and get a
  larger or infinite value.

### 23.4 Where has suitability risen or fallen? Trends over a time series

Velocities compare two times. With predictions for many times,
e.g. every 1000 years since the Last Glacial Maximum or every decade to
2100, the trend of each cell shows at a glance where conditions became
more suitable, where less, and where they hardly changed: the expanding
and retreating edges of a range and its stable refugia. Romera-Romera et
al. (2026, *Journal of Biogeography* 53, e70440) mapped such trends from
22,000 years ago to today.
[`suitability_trend()`](https://kkonowalik.github.io/preENM/reference/suitability_trend.md)
fits a straight line through the predictions of every cell against time:

``` r

# hind: one layer per time slice, oldest first; ages BP as negative years
tr <- suitability_trend(hind, times = -seq(21000, 0, by = -1000),
                        threshold = 0.3, per = 1000)
tr                                     # IN SHORT: shares of gain, loss, little change
plot_suitability_trend(tr)             # change over the whole period
plot_suitability_trend(tr, "class")    # gain, little change, loss
plot_suitability_trend(tr, "r2")       # how well a straight line fits
write_suitability_trend(tr, "trend.tif")
```

![Change of suitability over the period implied by the trend of each
cell, with cells never suitable in
grey](../reference/figures/suitability_trend.png)

Change of suitability over the period implied by the trend of each cell,
with cells never suitable in grey

- `slope` is the least-squares slope per `per` time units, using the
  actual times (they need not be evenly spaced); `change` is the change
  it implies over the whole period, on the 0-1 scale of suitability, and
  `difference` the last prediction minus the first.
- `r2` says how well a straight line describes the series. A cell
  suitable only in the middle of the period has a slope near 0 and a low
  `r2`: the trend hides a rise and a fall, so look at such series before
  reading the map.
- With `threshold`, cells below it at every time are left out (grey), so
  that the classes describe the cells the species could use at some
  time; `tr$suitable` gives the number of suitable cells at each time.
- Gain and loss are a `change` beyond `stable` (0.05 by default, a
  preENM default, not from the literature).

The trend inherits every assumption of the models and the climate
series: compare the trends of several algorithms, or of joint and
single-species models, before reading one. For models with a spatial
random level, see [Joint species distribution models with
Hmsc](https://kkonowalik.github.io/preENM/articles/hmsc.html#projections-with-a-spatial-random-level).

## 24. Is a projected change driven by the data or by the study design?

A model projected to another period can predict a decline (or an
increase) that has little to do with the species. Think of a scale that
shows 2 kg with nothing on it: before trusting a weight, you look at
what the empty scale shows. For a projection, the “empty scale” is the
same model fitted to points that know nothing about the species, that is
random points from the study area. If those models also predict a
decline of 30%, then a decline of 30% for your species is what the study
design (area, variables, algorithm, scenario) produces by itself. Warren
et al. (2021) found exactly this for several common algorithms. This
pipeline works with the predictions of any software, in three steps.

**1. Draw the random points**, as many as you have records. Real records
are concentrated where people collect, so the random points should be
too; otherwise the test is too easy to pass (Warren et al. 2026):

``` r

sets <- null_occurrences(area = env_m, points = occ, method = "bias",
                         weight = effort, n_sets = 99)
for (i in seq_along(sets)) {
  write.csv(sets[[i]], sprintf("null/%s.csv", names(sets)[i]), row.names = FALSE)
}
```

`method = "bias"` draws cells in proportion to recording effort (see
[`gbif_effort_rasters()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_rasters.md)),
`"uniform"` draws them evenly, and `"pattern"` moves and turns the real
point pattern, which keeps its clustering when there is no estimate of
effort.

**2. Fit and project the models** for each set exactly as for the real
records (same background, variables and settings), in your software.
Save each result as one raster file with the present prediction and one
layer per projection.

**3. Compare:**

``` r

tb <- transfer_bias_test(observed = "models/real.tif",
                         null = as.list(list.files("models/null", full.names = TRUE)),
                         region = present_range,     # optional second summary
                         threshold = "p10", points = occ, null_points = sets)
tb
plot_transfer_bias(tb)
terra::plot(tb$maps[[1]])
write.csv(tb$summary, "transfer_bias.csv", row.names = FALSE)
```

If you model in R, give your own function instead of the files:
`transfer_bias_test(fit = my_fit, points = occ, null_points = sets)`,
where `my_fit(points)` returns the predictions. If you have several
models of the real records (cross-validation runs, background sets,
bootstrap samples of the records), give them all as a list in
`observed`: their mean is compared with the random points, and their own
variation enters `prob_exceed`.

![Change predicted from the real records against the change predicted by
models of random points](../reference/figures/transfer_bias.png)

Grey is the change predicted by the models of random points and the line
their 95% interval; the dot is the model of the real records, labelled
with two numbers explained below. The verdict for each projection is one
of four:

| Verdict | Meaning |
|----|----|
| **design-driven** | The real model predicts what the random-point models predict, and those agree on the direction. Any species would give this result. |
| **not distinguishable** | The real model is within the spread of the random-point models, which do not agree on a direction. |
| **design-dominated** | The real model is outside 95% of the random-point models, but these predict at least half of its change (`dominance`), or even more. The records change the prediction, but the change itself comes mostly from the design. |
| **data-driven** | The real model is outside 95% of the random-point models, and they predict less than half of its change, or the opposite direction. |

**How different, and does it matter?** Whether the real model lies
inside the grey interval is only the first question. Two numbers answer
the rest:

- **SES** (standardised effect size) = (observed − mean of random
  points) / their SD: how far the real model is from the random points,
  in their standard deviations. Unlike the p-value, which cannot go
  below 1 / (number of null models + 1) and so cannot tell “just
  outside” from “far outside”, it keeps growing with the distance and
  can be compared between projections, metrics and studies. \|SES\|
  below about 2 means the real model is among the random ones.
- **design share** = change predicted by random points / change
  predicted by the real model: the part of the predicted change that the
  study design produces by itself. 0.2 = random points give 20% of the
  change, the records the rest; 1 = all of it; above 1 (shown as “design
  alone 1.4x”) random points predict *more* change than the records,
  which weaken it; below 0 random points predict the opposite direction.

Read them together. A large SES with a design share near or above 1 (the
figure: SES 7, design alone 1.4×) means the records clearly changed the
prediction, yet the predicted decline is what the design produces
anyway: it is not evidence that this species is vulnerable. A large SES
with a small design share means the change comes from the records. In
short:

| SES | design share | What the predicted change is |
|----|----|----|
| \|SES\| \< 2 | any | within the random points: design-driven or not distinguishable |
| large | ≥ 0.5 | different from random points, but mostly the design |
| large | \< 0.5 or negative | mostly the records |

`prob_exceed` gives the probability that a model of the real records
predicts a change beyond that of a model of random points (0.5 = they
overlap completely, 1 = always beyond). With one model of the records it
is the share of random-point models it exceeds; with several models of
the records (a list in `observed`), every pair of a real and a
random-point model counts, so the variation among the real models is
included.

The measures are the mean change of suitability, the share of cells
where it falls and, with a threshold, the proportional change of
suitable area. The maps show, per cell, the mean and spread of the
change across the random-point models: where the mean is far from zero
and the spread is small, the direction of the prediction is fixed by the
design. A design-driven result is not necessarily wrong (if the whole
area becomes unsuitable, every model says so), but it does not come from
your records and needs other evidence. Use 99 or more null models for
stable intervals.

## 25. Which source of uncertainty dominates a set of projections?

A realistic set of projections varies at once in climate model (GCM),
scenario, algorithm and cross-validation run, and it is hard to see
which choice matters most, and where.
[`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md)
splits, in every cell, the variance of the projected suitability among
these factors, as in an analysis of variance with the factors as main
effects (the partitioning used for climate projections by Hawkins and
Sutton 2009 and for their ecological consequences by Wilson et al. 2024,
*Ecological Informatics* 80, 102537):

``` r

design <- data.frame(layer = names(projections),          # one row per raster
                     gcm = ..., scenario = ..., algorithm = ..., run = ...)
pu <- partition_uncertainty(projections, design, region = alps)
pu                                       # which source dominates, overall and in the region
plot_partition(pu, file = "partition.pdf")
```

![Dominant source of variance and the pooled
shares](../reference/figures/partition.png)

Dominant source of variance and the pooled shares

- **Shares**: the variance explained by each factor divided by the total
  variance between projections; what the main effects do not explain
  (interactions, replicate noise) is `interactions/residual`. They sum
  to 1 in every cell. The result holds one share map per factor, the
  total variance and the **dominant source** of each cell.
- **Pooled shares** for the whole area and an optional `region` (as in
  [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md)):
  each cell weighted by its variance, so places where the projections
  agree count little.
- **Balance**: with every combination of levels equally often the shares
  do not depend on the order of the factors; otherwise a warning says
  that they do (sequential sums of squares).
- **Scenario is a choice, not an error**: its share depends on which
  scenarios are included and is not directly comparable with the share
  of climate models (Wilson et al. 2024).
- Large stacks are processed block by block on disk; projections on
  0-100 or 0-1000 are rescaled to 0-1.

### 25.1 Spread due to coordinate error

Fitting one model per replicate of
[`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md)
([section
6](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#imprecise-records-keep-propagate-or-drop)
above) gives predictions that differ only in where the records were
placed.
[`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md)
returns their per-cell mean, standard deviation and coefficient of
variation, computed as the disagreement layer of
[`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md),
so the two are directly comparable: with `ensemble`, it says in which
share of cells coordinate error moves the predictions more than the
choice of model.

``` r

cs <- coordinate_spread("predictions/jittered", ensemble = ens)
cs                                       # IN SHORT: how much, and compared with the models
plot_coordinate_spread(cs, file = "coordinate_spread.pdf")
```

![Mean prediction and spread due to coordinate
error](../reference/figures/coordinate_spread.png)

Mean prediction and spread due to coordinate error

## 26. Where are the data too sparse to trust a prediction?

Where few records of any species have been made, the absence of records
of your species says little, and a prediction there rests on
extrapolation. Maps of biogeographical ignorance show this next to the
prediction (Tessarolo et al. 2021, *Ecography* 44, 1743-1755).
[`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md)
turns a recording-effort raster (e.g. from
[`gbif_effort_rasters()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_rasters.md),
[section
9](https://kkonowalik.github.io/preENM/articles/sampling-bias.html#background-strategies-and-recording-effort))
into an ignorance score from 0 (well recorded) to 1 (nothing recorded),
and annotates a suitability raster with it:

``` r

eff <- gbif_effort_rasters("effort_table.csv", extent)
ig <- ignorance_map(eff, half = 10, radius_km = 50, suitability = ens$raster[["ensemble"]])
ig                                        # share of the suitable area that is poorly known
plot_ignorance(ig, file = "ignorance.pdf")
terra::writeRaster(ig$raster, "ignorance.tif")
```

![Ignorance and the joint map of suitability and
ignorance](../reference/figures/ignorance.png)

Ignorance and the joint map of suitability and ignorance

- **Scores** (Ruete 2015, *Biodiversity Data Journal* 3, e5361):
  `"half"` (default), `I = O / (N + O)` with `O` (`half`) the effort
  that halves ignorance, independent of the most recorded cell; `"log"`
  and `"linear"`, relative to the most recorded cell. `index = TRUE`
  uses records per species, less inflated by a few very common species.
- `radius_km` lets effort count for the neighbouring cells within that
  distance (information decays with distance; the range from
  [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md)
  is a natural choice).
- With `suitability`, the result adds the suitability where ignorance is
  low (`suitability_known`) and four classes: suitable or not, known or
  ignorant.

**From the records themselves.** With a records table (e.g. a GBIF
download of the reference group),
[`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
follows the components of Tessarolo et al. more closely. Each record’s
quality combines the **completeness** of its cell’s inventory
(`1 - f1 / N`, the expected final slope of the species accumulation
curve; cells with fewer than `min_records` records count as incomplete),
its **age** (`year`; a Gaussian decay, half at `half_life` years),
optionally its **taxonomic reliability** (a 0-1 value per record, e.g. 1
/ 0.9 / 0.75 for taxonomist / expert / amateur identifiers, as in
Tessarolo et al.) and the **precision** of its coordinates
(`coordinateUncertaintyInMeters`, an addition). A cell takes its best
record of the focal species, or the mean over the other species; empty
cells are interpolated within `radius_km`.

``` r

ig <- record_ignorance("gbif_group_download.csv", grid_10km,
                       species = "Focal species", radius_km = 100,
                       reliability = c(PRESERVED_SPECIMEN = 1,
                                       HUMAN_OBSERVATION = 0.9),
                       reliability_col = "basisOfRecord",   # your choice
                       suitability = ens$raster[["ensemble"]])
```

Taxonomic reliability has no standard proxy in GBIF data: identifier
classes need expert coding. As an option,
[`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md)
derives one weight per species from the number of its synonyms and of
its subspecies and varieties in World Flora Online (via the WorldFlora
package) or another Darwin Core backbone: `1 / (1 + log(1 + n))`, a
preENM default rather than a published weighting (difficult groups have
many synonyms, but well-studied ones too):

``` r

library(WorldFlora)
WFO.download(); WFO.remember()           # the WFO backbone, once
tc <- taxon_complexity(unique(gbif$species), WFO.data)
ig <- record_ignorance(gbif, grid_10km, species = "Focal species",
                       reliability = tc, env = predictors)
```

[`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md)
approximates a weight per record from what a GBIF download holds:
whether the record can be re-examined (`basisOfRecord`: specimens 1,
observations 0.9, machine observations 0.75), whether GBIF matched its
name only fuzzily or to a higher rank (`issue`: 0.75, 0.5), and
optionally the taxonomic complexity of the species, multiplied. All
values are preENM defaults, not from the literature, and the proxies are
not validated against identification errors: the printouts of both
functions say so. Use your own identifier classes when you have them.

``` r

w <- record_reliability(gbif, complexity = tc)
w                                        # what was used, and its limits
ig <- record_ignorance(gbif, grid_10km, species = "Focal species",
                       reliability = w, env = predictors)
```

With `env`, empty cells are interpolated with the spatio-environmental
distance of Tessarolo et al. (geographic and environmental distances,
each rescaled to 0-1, combined as space^0.5 x environment^0.5), so
records from similar environments inform an empty cell more; cells with
records of the focal species carry half of the weight, as in Tessarolo
et al.

**Which component drives ignorance where.** `ig$components` holds a map
of each component (0-1, 1 = best): in a cell with records, those of the
record(s) that set its value; in an empty cell, the components
interpolated with the same weights. They add up to the ignorance exactly
(`ignorance = 1 - (sum of components - lo) / span`, with
`ig$settings$scale`), so they show whether a cell is ignorant because
its inventory is incomplete, its records are old, or their
identifications are doubtful. The layer `limiting` names the weakest
component in each cell, and `source` whether the value comes from
records of the species, of the group, from interpolation, or from
nothing within `radius_km`. The printout says which component is weakest
where ignorance is high. Each component can be left out (`year = FALSE`,
`uncertainty = FALSE`, no `reliability`); `half_life = Inf` gives every
record the same age weight.

``` r

plot_ignorance(ig, "components", file = "ignorance_components.png")
```

![Each component of ignorance, and the weakest component in each
cell](../reference/figures/ignorance_components.png)

Each component of ignorance, and the weakest component in each cell

## 27. All sources of uncertainty side by side

The sections above and section 14 each measure one source of uncertainty
of a prediction: the georeferencing error of the records (25.1), the
disagreement between algorithms (21), environmental novelty
([14](https://kkonowalik.github.io/preENM/articles/design-checks.html#mapping-where-a-projection-extrapolates)),
the sparseness of the data (26) and the variance between projections
(25). The field lacks tools to consider them jointly (Kass et al. 2025,
*Ecography* 2025, e07346).
[`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md)
brings the results you have onto one grid and reports them side by side,
each on its own scale:

``` r

rr <- reliability_report(spread = sp, ensemble = ens, novelty = ex,
                         ignorance = ig, partition = pu, region = m)
rr                                   # which sources, and how they correlate
plot_reliability_report(rr)          # each component, as a percentile
```

- **Supplied and not supplied.** A source that was not measured is
  listed as such, never treated as zero uncertainty.
- **Correlations.** The pairwise rank correlations come first: two
  components that tell the same story (\|rho\| \>= 0.7, a preENM
  default, not from the literature) would be counted twice by any
  combination.
- **Summaries** of each component over the area and, with `region`,
  inside it.

On request (`index = TRUE`), each component is rescaled to 0-1 over the
area (its percentile among the cells, or linearly between two quantiles
with `rescale = "quantile"`), and the index is their weighted mean
(equal weights unless given). With two or more components, `dominant`
names the relatively worst source in each cell.

``` r

rr <- reliability_report(ensemble = ens, novelty = ex, ignorance = ig,
                         index = TRUE)
plot_reliability_report(rr, "both")  # index and dominant source
```

![The combined index and the relatively worst source in each
cell](../reference/figures/reliability_report.png)

The combined index and the relatively worst source in each cell

The index is a user-defined summary, not a probability and not a
validated measure of reliability. The nearest precedent is the
multi-indicator map of biogeographical ignorance (Tessarolo et al. 2021,
section 26); no published method combines georeferencing error, model
disagreement, novelty and sparseness into one calibrated surface. Low
novelty and low disagreement together do not establish that a prediction
is reliable: failures occur inside the area of applicability where
different responses share the same predictors (Chen et al. 2026). The
index would become a measure of reliability only if it predicted
independent error, or the coverage of prediction intervals, better than
its strongest single component within relevant subgroups (regions,
habitats, species) and not only on average; that test has not been done,
and
[`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
(errors by stratum,
[19.3](https://kkonowalik.github.io/preENM/articles/validation.html#where-does-the-model-fail-the-worst-fold-and-error-against-distance))
gives the material for it.

## 28. Do the diagnostics work? Benchmarking against known truth

**The question.** You model a species, project it to 2070, and section
14 marks where the projection extrapolates (outside the area of
applicability, or in novel conditions), section 26 where records are
sparse, section 27 an overall uncertainty index. You then mask the
untrustworthy cells, or say “the map is reliable inside the area of
applicability”. But does a high dissimilarity index really mean a large
error? With real data nobody can check, because the true distribution is
unknown.

**The idea.** With a *virtual species* the truth is known. You set the
probability of occurrence of a species in every cell (e.g. with the
virtualspecies package), sample records from it as a survey would, fit
your model to those records exactly as you would to real ones, and
compute the diagnostics. Because the truth is known, so is the error of
the map in every cell, and two questions can be answered:

- **Error prediction**: are the cells a diagnostic flags those with
  larger errors? Measured by the rank (Spearman) correlation between the
  diagnostic and the error, within each map: 1 = it ranks cells exactly
  by their error, 0 = no better than chance.
- **Decision value**: if you mask the cells the diagnostic distrusts, is
  the rest of the map better? Masking any cells changes the error a
  little, so the comparison is with masking the *same share* of the map
  at random. The *retained fraction* is the share of the map you keep
  (0.8 = the 80% of cells the diagnostic trusts most). A diagnostic
  earns its place if it removes more error than random masking at the
  same retained fraction; otherwise it wins only by masking more of the
  map.

Repeated over many virtual species and landscapes (*scenarios*), this
tells you whether a diagnostic works and where: within the sampled
region, when transferring to another region or period (as in
climate-change projections), or for the response curves. It applies to
any species distribution or ecological niche model, fitted with any
software.

**The steps.** For each scenario: (1) set the truth and sample records;
(2) fit your model and predict; (3) compute the diagnostics; (4) pack
the truth, prediction and diagnostics in a
[`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md);
then (5) score all units with
[`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md).
preENM does (4) and (5) and computes the diagnostics of (3); it
generates no species and fits no model.

``` r

library(virtualspecies)
units <- lapply(1:20, function(i) {
  # (1) a virtual species with known probability of occurrence
  sp <- convertToPA(generateRandomSp(env, plot = FALSE), plot = FALSE)
  tr <- benchmark_truth(sp)
  pres <- sampleOccurrences(sp, n = 100, plot = FALSE)$sample.points
  # (2) your model, with your software, on the sampled region only
  pred <- my_model(pres, env_sampled_region, env)
  # (3) the diagnostics
  ex <- extrapolation_risk(env_sampled_region, env, training = training_data)
  # (4) one unit: truth, prediction and diagnostics of the same realisation
  benchmark_unit(paste0("species_", i), truth = tr$truth, prediction = pred,
                 diagnostics = list(dissimilarity = ex$raster[["di"]],
                                    point_density = ex$raster[["lpd"]]),
                 direction = c(point_density = "higher_better"),
                 regions = list(within = sampled_region, transfer = elsewhere),
                 occurrence = tr$occurrence, env = env)
})
# (5) score them
b <- benchmark_diagnostics(units, split = "auto", bundle = "benchmark_bundle")
b                                     # in short: which diagnostics work, where
plot_benchmark_diagnostics(b)         # decision value against the share kept
```

![Decision value of three diagnostics against the share of the map kept:
an ideal one (the true error, possible only for a virtual species), one
with a weak signal, and noise; 0 = no better than masking the same share
at random](../reference/figures/benchmark_diagnostics.png)

Decision value of three diagnostics against the share of the map kept:
an ideal one (the true error, possible only for a virtual species), one
with a weak signal, and noise; 0 = no better than masking the same share
at random

In the figure, the *ideal* diagnostic is the true error itself, which
only a virtual species can give: it shows the most any diagnostic could
achieve. *Noise* stays at 0, as a diagnostic without information should.
A real diagnostic lies between them; the benchmark tells you how close
to the ideal it gets, with an interval over scenarios.

**The details**, for designing or reviewing a benchmark. Each design
property closes a way the experiment can flatter itself:

- **Pairing**: diagnostics are compared only within a unit, on the same
  records, background and prediction; units carry checksums, and two
  units of the same scenario, replicate and treatment are refused.
- **Splitting**: scenarios, not units, go to development or evaluation,
  so weights or thresholds chosen on development data cannot exploit
  repeated versions of the same truth; a scenario on both sides is
  refused.
- **Two endpoints**, reported separately: *error prediction* (the
  Spearman correlation of the diagnostic with the local error against
  the truth) and *decision value* (the error left after excluding cells
  by the diagnostic, at matched retained fractions, against random
  exclusion of the same area). Without matching, a diagnostic wins by
  rejecting more of the map: truncating projections improved predictions
  whichever extrapolation metric was used (Velazco et al. 2024,
  *Ecography* 2024, e06992).
- **The headline is paired across scenarios**, with a bootstrap interval
  over scenarios, not a correlation pooled over cells. For a combined
  layer (`combined`, or one built from `components`), the primary test:
  on held-out scenarios, does it predict local error better than the
  best single component chosen on the development scenarios?
- **Three uses**: prediction within the sampled region, transfer outside
  it, and recovery of the response (cells binned along each predictor).
  Cross-validation favoured uncorrected models where correction
  recovered responses and transfer better (Pili et al. 2025, *Ecography*
  2025, e08002), so they are never collapsed.
- **Support and background**: diagnostics built from presences alone and
  from the full training sample are reported apart, and treatments of a
  replicate (e.g. narrow and wide background) must share the evaluation
  set.
- **Negative controls** (`control = TRUE`, truth from
  [`negative_control_truth()`](https://kkonowalik.github.io/preENM/reference/negative_control_truth.md)):
  the same predictor values imply different probabilities in different
  regions. A feature-space diagnostic cannot see this and should not be
  credited with reliability there, the failure Chen et al. (2026, *IEEE
  Transactions on Geoscience and Remote Sensing* 64, 4418217) showed for
  the area of applicability.
- **Prevalence** (target and achieved) and the presence:background ratio
  are separate factors. Models are scored by Sorensen and Jaccard
  similarity, not TSS (Leroy et al. 2018, *Journal of Biogeography* 45,
  1994-2002), and calibration apart.
- **Prediction stability across replicates**: models fitted to replicate
  samples of one species should give similar maps. Grimmett et
  al. (2020, *Ecological Modelling* 431, 109194) recommend measuring
  this agreement, not only performance metrics such as AUC. Where a
  scenario has two or more replicates, the SD of their predictions in
  each cell becomes the diagnostic `replicate_sd`, scored like any
  other. It needs no truth, so with your own replicate models you can
  map it. `b$stability` gives, per scenario, the mean correlation
  between the replicate maps, the mean SD and the mean error.
  `b$stability_test` then answers whether a less stable scenario is also
  a less accurate one (Spearman across scenarios, with an interval).
  Turn it off with `stability = FALSE`.

**The truncation scenario set.**
[`truncation_scenario_set()`](https://kkonowalik.github.io/preENM/reference/truncation_scenario_set.md)
crosses the remedies for a truncated niche against a common withheld
projection region, with your model as `fit`: truncated records with a
narrow and a wide background (background expansion without new
presences), truncated and environmentally supplemented records on the
same wide background (occurrence coverage), corrected and uncorrected
records (the correction’s own effect), correction against random
deletion of the same number of records, a proposed area polygon against
area-matched and environmentally matched ones, and every treatment
against a full-information fit. Score them with
`contrasts = truncation_contrasts()`; read the omitted environmental
segment and the response apart from the whole projection region, since a
whole-map gain can coexist with failure where truncation mattered.
Internal cross-validation is not used to judge them.

``` r

units <- truncation_scenario_set(truth, env, full = range_all,
                                 truncated = region, wide = region_buffer,
                                 projection = elsewhere, fit = my_model,
                                 replicates = 10)
benchmark_diagnostics(units, contrasts = truncation_contrasts())
```

**The bundle** (`bundle =`, or
[`write_benchmark_bundle()`](https://kkonowalik.github.io/preENM/reference/write_benchmark_bundle.md))
holds the truth, the realisations, backgrounds, predictions,
diagnostics, split and results in a documented folder, with
`code/evaluate.R` in base R that recomputes both endpoints from the
cells: another implementation can test the same claim without preENM.

**Caveats.** Independent Bernoulli occurrences omit the dispersal and
population processes that create spatial dependence and
non-stationarity, so passing a simple benchmark does not establish
robustness (Grimmett et al. 2021, *Ecography* 44, 753-765); a result
from an ideal virtual landscape is not a requirement for field data.
