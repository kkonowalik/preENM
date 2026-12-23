# How many runs and background sets are enough?

**In plain words.** You fitted your models with 3 background
(pseudo-absence) sets and 5 runs each and averaged them. Would 10 sets
have given a different map? Would 100 runs? An ensemble of replicates is
an average, and an average of a few noisy replicates is itself noisy:
redraw the background sets or the runs and the map changes a little.
`replicate_sufficiency()` measures how much, from the models you already
have, and works out how many sets and runs would make that noise smaller
than a tolerance you choose, at the least cost. Use it before the full
run, on a small pilot fitted with more sets and runs than you think you
need (e.g. 5 x 5): preENM fits nothing, so the pilot is fitted with your
modelling software.

## Usage

``` r
replicate_sufficiency(
  x,
  design = NULL,
  what = c("map", "importance", "evaluation"),
  set = NULL,
  run = NULL,
  algorithm = NULL,
  id = NULL,
  value = NULL,
  model = NULL,
  tolerance = 0.01,
  quantile = NULL,
  cost = c(set = 0, run = 1),
  threshold = NULL,
  binary_tolerance = 0.01,
  sd_map = FALSE,
  weights = NULL,
  full_models = c("drop", "only"),
  normalise = TRUE,
  moderate = TRUE,
  max_sets = 100,
  max_runs = 50,
  n_cells = 5000,
  n_boot = 200,
  n_resample = 30,
  rescale = TRUE,
  seed = 1
)
```

## Arguments

- x:

  Predictions of the individual models of the pilot (one per set, run
  and algorithm; never an ensemble, which has already averaged the
  replicates): a
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  (or files) with one layer per model, e.g. biomod2's
  `get_predictions()` of a `BIOMOD_Projection()` with
  `models.chosen = "all"`, a matrix or data.frame with one column per
  model (columns `x` and `y` are kept as coordinates), or a long
  data.frame (give `value`).

- design:

  Optional data.frame with one row per model (in the order of the layers
  or columns, or with a column `model` or `layer` naming them) and
  columns for the set, run and algorithm. Without it, biomod2 model
  names are read.

- what:

  `"map"`, `"importance"` or `"evaluation"` (see Details).

- set, run, algorithm:

  Column names of the set, run and algorithm in `design` or in the long
  table. By default the usual names are found (`set`/`PA`,
  `run`/`RUN`/`replicate`/`fold`, `algorithm`/`algo`). A missing set
  column means one set; a missing run column, one run per model; a
  missing algorithm column, one algorithm.

- id, value:

  For a long table: the column naming the unit (cell, variable or
  metric; default `variable`/`expl.var` for importance,
  `metric`/`metric.eval` for evaluation) and the column of values
  (default `importance`/`var.imp` or `validation`/`value`). Repeated
  rows of a model and unit (e.g. permutation repeats) are averaged.

- model:

  Optional column of the long table naming the model (e.g. `full.name`),
  used to read biomod2 names when the set, run and algorithm columns are
  absent.

- tolerance:

  Largest acceptable Monte Carlo error (one standard error) of the mean:
  0.01 by default (0-1 scale; for importance, shares; for evaluation,
  the units of the metric).

- quantile:

  Share of the cells whose error must be within the tolerance (default
  0.9 for maps, 1, every row, for importance and evaluation).

- cost:

  Cost of one set and of one run, named `set` and `run`.

- threshold:

  Optional threshold of the binary map (`what = "map"`): a number (on
  0-1, or on the scale of the predictions) or a
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
  result.

- binary_tolerance:

  Acceptable share of cells on the other side of the threshold than with
  infinitely many replicates.

- sd_map:

  Also judge the map of the standard deviation between models.

- weights:

  Optional weights of the algorithms in the ensemble, named.

- full_models:

  When both runs and full models (`allRun`, `full`) are present:
  `"drop"` the full models or keep `"only"` them.

- normalise:

  For importance: normalise to shares in every model.

- moderate:

  Moderate the per-unit variances by empirical Bayes.

- max_sets, max_runs:

  Largest numbers of sets and runs considered.

- n_cells:

  Cells sampled from a raster.

- n_boot:

  Bootstrap resamples of the sets for the interval of the number of sets
  needed (0 to skip).

- n_resample:

  Resamples per subset size for the SD map.

- rescale:

  Bring map predictions to the 0-1 scale, with one scale for all models
  (`TRUE`, `FALSE` or the scale as a number, e.g. 1000); see *Prediction
  scales* in
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md).

- seed:

  Random seed.

## Value

An object of class `replicate_sufficiency`: `pilot` (sets, runs,
algorithms, models, units), `units` (per cell, variable or metric: the
mean, `sd_set`, `sd_run`, the error now and, for maps, coordinates and
the probability of changing class), `algorithms` (per algorithm and the
ensemble: noise, error now, the cheapest design), `designs` (for every
number of runs per set, the sets needed and the cost), `recommended`,
`interval` (bootstrap interval of the sets needed), `binary`, `sd_map`,
`ranks` (importance) or `comparisons` (evaluation), and `settings`. See
[`plot_replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/plot_replicate_sufficiency.md)
and
[`write_replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/write_replicate_sufficiency.md).

## Details

More replicates do not make any single model better; they make the
*average* over replicates, and the spread around it, less noisy. The
question "how many are enough" is therefore the question of the Monte
Carlo error of the ensemble (Koehler et al. 2009): the standard error of
the mean of the replicates, which shrinks as one over the square root of
their number.

**Method.** Background sets and runs are nested: each set is a new draw
of background points, and each run within a set is a new partition,
bootstrap or seed. In every cell (or variable, or metric) a nested
analysis of variance of the pilot models splits the variance of the
predictions into a part between sets (`var_set`) and a part between runs
within a set (`var_run`) (Searle et al. 1992). The Monte Carlo error of
the mean of `B` sets with `R` runs each is then
`sqrt(var_set / B + var_run / (B * R))`. More runs only shrink the
second term: when most of the noise is between sets, 100 runs of 3 sets
are worse than 3 runs of 10 sets. With a cost per set and per run, the
cheapest design that reaches the tolerance follows (the optimal
allocation of two-stage sampling, Cochran 1977): about
`sqrt(cost_set / cost_run * var_run / var_set)` runs per set, computed
here exactly over whole numbers of sets and runs.

**Few sets.** The variance between sets in one cell rests on `B - 1`
degrees of freedom, so with 3-5 sets the per-cell estimates are noisy,
and their upper quantile overstates the need. With `moderate = TRUE`
(default) they are shrunk towards a common value by empirical Bayes
(Smyth 2004), as far as their spread exceeds what sampling noise alone
would give. A bootstrap of the sets gives an interval of the number of
sets needed.

**Several algorithms.** The ensemble is built per set and run as the
(weighted) mean of the algorithms, so background sets shared by all
algorithms are handled correctly. Each algorithm is also judged on its
own: one algorithm (often a random forest or a boosted tree) may need
many more replicates than another. Its noise enters the ensemble scaled
by its weight, so the ensemble may be precise while a map of that
algorithm alone is not.

**What can be judged.** Use `what` to choose the output:

- `"map"` (default): predictions in cells. Targets: the ensemble mean
  map (always), the binary map at `threshold` (the share of cells
  expected on the other side of the threshold than with infinitely many
  replicates, from the normal approximation of the error in each cell),
  and the map of the standard deviation between models (`sd_map = TRUE`;
  its error is estimated by resampling sets and runs of the pilot, and
  extrapolated as one over the number of sets; approximate).

- `"importance"`: variable importance, normalised to shares in every
  model. The error of each variable's mean share, and whether the order
  of neighbouring variables is resolved (their difference larger than
  twice its error, computed on the paired differences).

- `"evaluation"`: evaluation scores of the runs (e.g. TSS, AUC on the
  held-out folds). The error of each algorithm's mean score, and whether
  the order of algorithms is resolved. This is the question of how many
  runs are needed to compare algorithms, which may differ from how many
  are needed for the maps.

**Input.** Any software: a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
of predictions, one layer per model (read only at a random sample of
`n_cells` cells), a matrix or data.frame with one column per model and
one row per cell, or a long table (one row per model and unit, with
`value` and `id`), as biomod2's `get_evaluations()` and
`get_variables_importance()` return. `design` gives the set, run and
algorithm of each model; without it, model names in biomod2's format
(`species_PA1_RUN2_GLM`) are read. Full models (biomod2's `allRun`) are
a different kind of model from the runs: when both are present,
`full_models` chooses which to judge.

**Status, assumptions and limits.** The variance components and the
error of the mean are established (Searle et al. 1992; Cochran 1977;
Koehler et al. 2009); their use to choose the number of background sets
and runs of distribution models is a preENM method. Assumptions: the
sets and runs of the pilot are random draws of the kind you would add
(the same number of background points, the same partitioning); the error
then shrinks as one over the square root of their number, which holds
for means and is approximate for the SD map and the binary map. The
variance between sets rests on `B - 1` degrees of freedom: with 3-5 sets
the advice is rough, and the printout gives a bootstrap interval of the
number of sets needed. The error measured is the noise of replication
only, not the bias of the models: a precise ensemble can be precisely
wrong. Barbet-Massin et al. (2012) advised repeating the draw of
pseudo-absences and averaging the runs when few pseudo-absences are
drawn; this function says how many repetitions your models need.
**Defaults** (`tolerance` 0.01 on the 0-1 scale, the 90% of cells,
`binary_tolerance` 1% of the cells, twice the error to call an order
resolved) are preENM defaults, not from the literature.

**What to vary.** `tolerance` and `quantile` (how precise, and in how
much of the area), `cost` (the cost of a set relative to a run, see
below), the target (mean, binary, SD, importance, evaluation) and the
pilot (more sets make the advice firmer).

**Cost.** `cost = c(set = 0, run = 1)` (default) treats every model as
equally costly. When each set carries an extra cost (e.g. full models
projected to every period for every set, while the runs are only
evaluated), give it in units of one run, e.g. `c(set = 20, run = 1)`.

## References

Koehler, E., Brown, E., Haneuse, S.J.-P.A. (2009) On the assessment of
Monte Carlo error in simulation-based statistical analyses. *The
American Statistician* 63, 155-162.
[doi:10.1198/tast.2009.0030](https://doi.org/10.1198/tast.2009.0030)

Searle, S.R., Casella, G., McCulloch, C.E. (1992) *Variance Components*.
Wiley, New York.
[doi:10.1002/9780470316856](https://doi.org/10.1002/9780470316856)

Smyth, G.K. (2004) Linear models and empirical Bayes methods for
assessing differential expression in microarray experiments.
*Statistical Applications in Genetics and Molecular Biology* 3, 3.
[doi:10.2202/1544-6115.1027](https://doi.org/10.2202/1544-6115.1027)

Cochran, W.G. (1977) *Sampling Techniques*, 3rd edn. Wiley, New York
(chapter 10, two-stage sampling).

Barbet-Massin, M., Jiguet, F., Albert, C.H., Thuiller, W. (2012)
Selecting pseudo-absences for species distribution models: how, where
and how many? *Methods in Ecology and Evolution* 3, 327-338.
[doi:10.1111/j.2041-210X.2011.00172.x](https://doi.org/10.1111/j.2041-210X.2011.00172.x)

## See also

[`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md)
(how many background points),
[`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md)
(which factor dominates),
[`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md),
[`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md),
[`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)

## Examples

``` r
# A pilot of 4 background sets x 3 runs x 2 algorithms, simulated so
# that the background sets matter more than the runs
set.seed(1)
sim <- simulate_enm_data(seed = 1)
base <- terra::values(sim$models[["GLM"]], mat = FALSE)
cells <- sample(which(!is.na(base)), 2000)
design <- expand.grid(run = 1:3, set = 1:4, algorithm = c("GLM", "RF"))
set_eff <- matrix(stats::rnorm(2000 * 4, 0, 0.04), 2000)
pred <- sapply(seq_len(nrow(design)), function(i) {
  d <- design[i, ]
  noise <- if (d$algorithm == "RF") 0.08 else 0.02
  pmin(1, pmax(0, base[cells] + set_eff[, d$set] +
                 stats::rnorm(2000, 0, noise)))
})
rs <- replicate_sufficiency(pred, design, threshold = 0.5)
rs
#> Replicate sufficiency of the ensemble mean map: 4 background sets x 3 runs x 2 algorithms (24 models), 2000 cells
#> 
#> IN SHORT
#> - With 4 sets x 3 runs, the Monte Carlo error of the ensemble mean map is
#>   at most 0.022 in 90% of the cells, above the tolerance of 0.01. The
#>   cheapest design that reaches it is 28 sets x 1 run (28 models per
#>   algorithm).
#> - Background sets cause 72% of this error and runs within a set 28%. More
#>   runs cannot reduce the part due to the sets: add sets rather than runs.
#> - Resampling the 4 sets, the number of sets needed at 1 run per set ranges
#>   from 22 to 34 (90% of 198 bootstrap resamples): with 4 sets the variation
#>   between sets is known only roughly.
#> - The algorithms differ: on its own, RF 68 sets x 1 run and GLM 20 sets x 1
#>   run would reach the tolerance at the least cost. All are above it with
#>   the pilot design. In the ensemble each algorithm's noise is scaled by its
#>   weight, so the ensemble needs fewer replicates than its noisiest member;
#>   a map of one algorithm needs its own row.
#> - Binary map at 0.5: with the pilot, 0.8% of the cells are expected on the
#>   other side of the threshold than with infinitely many replicates
#>   (tolerance 1%); enough. Cells close to the threshold change class most
#>   easily: 3% lie within two errors of it.
#> 
#> Designs that reach the tolerance (sets needed for each number of runs per set):
#>  runs sets models cost  error
#>     1   28     28   28 0.0099
#>     2   22     44   44 0.0098
#>     3   20     60   60 0.0098
#>     5   18     90   90 0.0098
#>    10   17    170  170 0.0097
#>    20   16    320  320 0.0099
#>    50   16    800  800 0.0098
#> 
#> Per algorithm and the ensemble:
#>  algorithm weight sets runs sd_set sd_run error_now share_set sets_needed
#>        GLM    0.5    4    3 0.0279 0.0165    0.0210    0.9059          18
#>         RF    0.5    4    3 0.0283 0.0606    0.0276    0.3984          31
#>   ensemble     NA    4    3 0.0275 0.0315    0.0218    0.7159          20
#>  best_sets best_runs best_cost
#>         20         1        20
#>         68         1        68
#>         28         1        28
#> 
#> Monte Carlo error = one standard error of the mean of the replicates,
#> sqrt(var_set / B + var_run / (B R)) per cell, with var_set and var_run from
#> a nested analysis of variance of the pilot (sd_set and sd_run are their
#> square roots, medians over cells); share_set = part of the error now due to
#> the sets; sets_needed = sets needed at the present runs per set; best_ =
#> the cheapest design. Cost = sets x (0 + runs x 1). The tolerance (0.01),
#> the 90% of cells, the 1% of cells changing class and the factor 2 for a
#> resolved order are preENM defaults, not from the literature. The error is
#> the noise of replication, not the bias of the models.
#> 
#> A preENM sensitivity analysis: how much the result depends on the number of
#> runs and background sets. The others are listed in ?sensitivity_analyses.
plot_replicate_sufficiency(rs)


# The same question for variable importance (a long table)
imp <- expand.grid(variable = c("temp", "prec", "soil"), run = 1:3,
                   set = 1:4, algorithm = "GLM", stringsAsFactors = FALSE)
imp$importance <- c(temp = 0.5, prec = 0.3, soil = 0.2)[imp$variable] +
  stats::rnorm(nrow(imp), 0, 0.05)
replicate_sufficiency(imp, what = "importance", value = "importance")
#> Replicate sufficiency of the mean variable importance (GLM): 4 background sets x 3 runs x 1 algorithm (12 models), 3 variables
#> 
#> IN SHORT
#> - With 4 sets x 3 runs, the Monte Carlo error of the mean variable
#>   importance (GLM) is at most 0.015 in every variable, above the tolerance
#>   of 0.01. The cheapest design that reaches it is 24 sets x 1 run (24
#>   models).
#> - Background sets cause 9% of this error and runs within a set 91%. More
#>   runs per set reduce it almost as well as more sets, and are cheaper when
#>   a set is costly.
#> - Resampling the 4 sets, the number of sets needed at 1 run per set ranges
#>   from 18 to 29 (90% of 198 bootstrap resamples): with 4 sets the variation
#>   between sets is known only roughly.
#> - The order of the variables is resolved: every neighbour in the ranking
#>   differs by more than twice the error of the difference.
#> 
#> Designs that reach the tolerance (sets needed for each number of runs per set):
#>  runs sets models cost  error
#>     1   24     24   24 0.0098
#>     2   13     26   26 0.0097
#>     3    9     27   27 0.0099
#>     5    7     35   35 0.0093
#>    10    5     50   50 0.0090
#>    20    4     80   80 0.0088
#>    50    3    150  150 0.0091
#> 
#> Per algorithm:
#>  algorithm weight sets runs sd_set sd_run error_now share_set sets_needed
#>        GLM      1    4    3      0 0.0449    0.0148    0.0933           9
#>  best_sets best_runs best_cost
#>         24         1        24
#> 
#> Ranking of the variables:
#>  rank variable next_variable  share difference  error resolved sets_needed
#>     1     temp          prec 0.5004     0.1902 0.0225     TRUE           1
#>     2     prec          soil 0.3102     0.1208 0.0265     TRUE           1
#> 
#> Monte Carlo error = one standard error of the mean of the replicates,
#> sqrt(var_set / B + var_run / (B R)) per variable, with var_set and var_run
#> from a nested analysis of variance of the pilot (sd_set and sd_run are
#> their square roots, medians over variables); share_set = part of the error
#> now due to the sets; sets_needed = sets needed at the present runs per set;
#> best_ = the cheapest design. Cost = sets x (0 + runs x 1). The tolerance
#> (0.01), the 100% of variables and the factor 2 for a resolved order are
#> preENM defaults, not from the literature. The error is the noise of
#> replication, not the bias of the models.
#> 
#> A preENM sensitivity analysis: how much the result depends on the number of
#> runs and background sets. The others are listed in ?sensitivity_analyses.
```
