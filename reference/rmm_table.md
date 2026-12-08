# Fill the range model metadata standards (RMMS) from your preENM workflow

In plain words: RMMS (Merow et al. 2019) is a dictionary of named fields
(such as `data$occurrence$presenceSampleSize` or
`dataPrep$geographic$spatialThin$rule`) that describe how a range model
was built, so that it can be cited, searched and repeated. Where
[`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md)
writes the ODMAP protocol, a text for a paper, `rmm_table()` writes the
same workflow as RMMS fields, a record for a repository or a model
database. It fills the fields that preENM steps decide (which cleaning
tests removed how many records, how the records were thinned, how M was
delimited, the background, the predictors, the folds, the evaluation
metrics, the thresholds) from the objects you already have, and leaves
the rest (authorship, the taxon, the algorithm and its settings) for you
to fill, or to give in `fields`. With `object = TRUE` it returns an RMM
object of the rangeModelMetadata package, which that package can check
and write.

## Usage

``` r
rmm_table(
  filter = NULL,
  uncertainty = NULL,
  m = NULL,
  spatial_thinning = NULL,
  thinning = NULL,
  records = NULL,
  background = NULL,
  env = NULL,
  variables = NULL,
  predictors = NULL,
  truncation = NULL,
  block_size = NULL,
  folds = NULL,
  evaluation = NULL,
  selection = NULL,
  null_test = NULL,
  thresholds = NULL,
  threshold_rule = NULL,
  fields = list(),
  object = FALSE,
  file = NULL
)
```

## Arguments

- filter:

  An `occ_filter` from
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md).

- uncertainty:

  The result of
  [`uncertainty_environment()`](https://kkonowalik.github.io/preENM/reference/uncertainty_environment.md).

- m:

  An `m_area` from
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md).

- spatial_thinning:

  A `distance_thinning` from
  [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md).

- thinning:

  An `env_thinning` from
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md).

- records:

  The final presence records used for modelling (a data.frame; only
  their number is reported).

- background:

  Background points from
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md).

- env:

  The predictor layers
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)):
  their resolution, CRS and extent (and range, where the file stores it;
  no values are read).

- variables:

  A `var_selection` from
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md).

- predictors:

  Names of the predictors finally used.

- truncation:

  A `niche_truncation` from
  [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md).

- block_size:

  A `block_size` from
  [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md).

- folds:

  Fold numbers from
  [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md).

- evaluation:

  An `enm_evaluation` from
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  or an `enm_cv` from
  [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md).

- selection:

  An `enm_selection` from
  [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md).

- null_test:

  The result of
  [`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md).

- thresholds:

  An `enm_thresholds` from
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md).

- threshold_rule:

  The rule(s) of `thresholds` used for the binary maps (default: all in
  the table).

- fields:

  Named list of your own entries, named by RMMS field, e.g.
  `list("data$occurrence$taxon" = "...", "model$algorithms" = "Maxent")`.
  Your entry replaces the automatic one. Fields of the algorithms (e.g.
  `model$algorithm$maxent$featureSet`) are accepted too.

- object:

  Return an RMM object (a nested list of class `RMM`, made with the
  rangeModelMetadata package) instead of a table.

- file:

  Optional path of a CSV file to write the table to.

## Value

A data.frame with `field` (the RMMS path), `value` and `filled_by`
(`"preENM"`, `"user"` or empty), one row per field, invisibly if written
to a file; or, with `object = TRUE`, an RMM object with the filled
fields (numbers as numbers).

## Details

The cleaning tests of
[`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
are sorted into the RMMS cleaning fields: duplicates
(`duplicateRemoval`), coordinates on centroids, institutions or
grid-cell centres (`centroidRemoval`), records outside the range or at
sea (`pointInPolygon`), small isolated clusters
(`geographicalOutlierRemoval`), climate outliers
(`environmentalOutlierRemoval`), names (`taxonomicHarmonization`) and
imprecise, old or excluded records (`questionablePointRemoval`).

Every argument is optional: pass what your workflow used.

**Status and limits.** A utility: it applies the RMMS dictionary (Merow
et al. 2019; the fields of rangeModelMetadata 0.1.5, without the
algorithm-specific and Wallace fields, which you can still give in
`fields`). The table is filled only from the objects given, and an
automatic entry is only as accurate as the object it comes from. RMMS
names the evaluation on data withheld by cross-validation "testing" and
on independent data "evaluation": an `enm_cv` goes to
`assessment$testingDataStats`, an `enm_evaluation` to
`assessment$evaluationDataStats`; move it with `fields` if your
evaluation data were not independent.

## References

Merow, C., Maitner, B.S., Owens, H.L., Kass, J.M., Enquist, B.J., Jetz,
W., Guralnick, R. (2019) Species' range model metadata standards: RMMS.
*Global Ecology and Biogeography* 28, 1912-1924.
[doi:10.1111/geb.12993](https://doi.org/10.1111/geb.12993)

Zurell, D. et al. (2020) A standard protocol for reporting species
distribution models. *Ecography* 43, 1261-1277.
[doi:10.1111/ecog.04960](https://doi.org/10.1111/ecog.04960)

## See also

[`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1, n_presence = 150)
th <- thin_distance(sim$presence, dist_km = 10, n_rep = 3)
bg <- sample_background(sim$env, 500, seed = 1)
#> Cells available for background: 4800
ev <- evaluate_models(sim$models, sim$presence, sim$absence)
rm <- rmm_table(spatial_thinning = th, records = sim$presence,
                background = bg, env = sim$env, evaluation = ev,
                fields = list("data$occurrence$taxon" = "a simulated species"))
rm[rm$filled_by != "", ]
#>                                                 field
#> 17                              data$occurrence$taxon
#> 23                 data$occurrence$presenceSampleSize
#> 25            data$occurrence$backgroundSampleSizeSet
#> 26           data$occurrence$backgroundSampleSizeRule
#> 28                     data$environment$variableNames
#> 29                            data$environment$minVal
#> 30                            data$environment$maxVal
#> 33                         data$environment$extentSet
#> 35                        data$environment$resolution
#> 36                        data$environment$projection
#> 61               dataPrep$geographic$spatialThin$rule
#> 152                assessment$evaluationDataStats$AUC
#> 155 assessment$evaluationDataStats$trueSkillStatistic
#> 160              assessment$evaluationDataStats$boyce
#> 163            assessment$evaluationDataStats$metrics
#> 167                                  assessment$notes
#> 168                            code$software$platform
#> 169                            code$software$packages
#>                                                                                                                                  value
#> 17                                                                                                                 a simulated species
#> 23                                                                                                                                 150
#> 25                                                                                                                                 500
#> 26                                                                                           preENM::sample_background, method uniform
#> 28                                                                                                                          env1, env2
#> 29                                                                                                                 0.00625, 0.00833333
#> 30                                                                                                                   0.99375, 0.991667
#> 33                                                                                                                      14, 24, 49, 55
#> 35                                                                                                                          0.125, 0.1
#> 36                                                                                                 +proj=longlat +datum=WGS84 +no_defs
#> 61  Minimum distance 10 km between records (preENM::thin_distance, most crowded record removed first; best of 3 runs): 141 of 150 kept
#> 152                                                                              0.9826, 0.9845, 0.985, 0.9725, 0.9757, 0.7991, 0.4763
#> 155                                                                               0.8667, 0.8667, 0.8967, 0.8433, 0.8667, 0.5567, 0.03
#> 160                                                                            0.9419, 0.9802, 0.9342, 0.9447, 0.9825, 0.8457, -0.1314
#> 163                                                                                                 AUC, MAE, MAEbal, bias, TSS, Boyce
#> 167                 Models (in this order): Maxent_LQ, Maxent_H_rm4, GLM, GBM, RandomForest, BIOCLIM, Random (preENM::evaluate_models)
#> 168                                                                                                       R version 4.6.2 (2026-10-29)
#> 169                                                                                                                      preENM 2.84.0
#>     filled_by
#> 17       user
#> 23     preENM
#> 25     preENM
#> 26     preENM
#> 28     preENM
#> 29     preENM
#> 30     preENM
#> 33     preENM
#> 35     preENM
#> 36     preENM
#> 61     preENM
#> 152    preENM
#> 155    preENM
#> 160    preENM
#> 163    preENM
#> 167    preENM
#> 168    preENM
#> 169    preENM
```
