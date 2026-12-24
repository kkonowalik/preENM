# Combine model predictions into an ensemble, with their disagreement

Takes the prediction rasters of several models (from any software) and
an evaluation or selection, and returns the ensemble prediction together
with how much the models disagree in every cell. The disagreement is as
much the result as the ensemble: where the models disagree, the ensemble
is an average of different answers, not a confident prediction.

## Usage

``` r
ensemble_models(
  models,
  evaluation = NULL,
  method = c("pcam", "median", "mean", "weighted"),
  use = c("selected", "all"),
  weights = NULL,
  filename = NULL,
  overwrite = FALSE,
  n_sample = 1e+05,
  levels = c(0.1, 0.2),
  pattern = "\\.tif{1,2}$",
  recursive = FALSE,
  seed = 1,
  big_cells = 1e+07,
  rescale = TRUE,
  pc_warn = 0.5
)
```

## Arguments

- models:

  Prediction rasters: a
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  with one layer per model (layer names = model names), raster files
  and/or folders (model names = file names without extension, or the
  names of the vector; with `pattern` and `recursive` as in
  [`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md)),
  or a named list of rasters and files. All must share the same grid.

- evaluation:

  Optional result of
  [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md)
  or
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  (or
  [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
  passed through
  [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md));
  its `model` names must match the rasters.

- method:

  `"pcam"` (default), `"median"`, `"mean"` or `"weighted"`.

- use:

  `"selected"` (default; the Pareto front for an
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  result) or `"all"` models of the evaluation.

- weights:

  Optional named weights for `method = "weighted"` (names = models);
  default: the compromise score of the evaluation.

- filename:

  Optional GeoTIFF for the result (layers `ensemble`, `sd`, `cv`).

- overwrite:

  Overwrite `filename`.

- n_sample:

  Number of cells sampled for the PCA of `"pcam"` and for the summaries.

- levels:

  Levels of `sd` for the area summary (for predictions on the 0-1 scale;
  preENM defaults, not from the literature).

- pattern, recursive:

  File search in folders, as in
  [`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md).

- seed:

  Seed for the cell sample.

- big_cells:

  Rasters with more cells are combined with every intermediate layer in
  temporary files (terra option `todisk`), so memory use stays bounded.

- rescale:

  Bring every model to the 0-1 scale before combining. `TRUE` recognises
  the scale of each model from its largest value; `FALSE` keeps the
  values and warns; a number, or one per model, states the scale, e.g.
  `rescale = 1000` for biomod2. State it for maps of a projection in
  which some models predict little; see *Prediction scales* in
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md).

- pc_warn:

  For `"pcam"`: the printout warns when the first principal component
  explains less than this share of the variance (default 0.5, a preENM
  default, not from the literature; 0 never warns). Stored in the
  result; `print(x, pc_warn = )` overrides it.

## Value

A list of class `enm_ensemble`: `raster` (a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
with layers `ensemble`, `sd` and `cv`), `models` (the models used),
`left_out`, `method`, `weights` (for `"weighted"`), `loadings` (for
`"pcam"`: loading of each model on the consensus axis and whether it was
kept), `pc_share` (for `"pcam"`: share of variance of each principal
component), `summary` (quantiles of `sd` and `cv`), `by_level` (mean
`sd` per class of the ensemble prediction), `area` (area with `sd` above
each level, km^2 and share), `departure` (mean absolute difference of
each model from the ensemble), `scales` (the recognised scale of each
model and what it was divided by), `scale01` (whether the predictions
are on the 0-1 scale) and `pc_warn`.

## Details

**Which models.** By default only the models chosen by the evaluation:
the `selected` models of
[`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md),
or the Pareto front (`pareto_front == 1`) of
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md).
Dominated or unselected models are left out (`use = "all"` keeps every
model of the evaluation). Without an evaluation every supplied model is
used.

**How they are combined** (`method`):

- `"pcam"` (default): the median of the half of the models closest to
  their common trend: a principal component analysis of the model
  predictions (on a sample of cells) is computed and the models with the
  highest loadings on the first component, the consensus axis, are kept
  (Thuiller 2004; Araujo et al. 2005). It is a choice oriented to the
  consensus of the models, and how it compares with other methods
  depends on the study: Zhu et al. (2021) found it the most reliable
  consensus in transfers to new areas, whereas Marmion et al. (2009),
  with eight algorithms and 28 threatened plants, found the unweighted
  mean of all models and the weighted average significantly more robust
  than the median of the models selected by the PCA, by AUC. No study
  has shown that PCAm recovers a continuous suitability that generated
  the data better than an unweighted mean or median, and none gives a
  condition under which the mean or median should be preferred: compare
  them on your models with
  [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md).
  Needs at least three models; with fewer, the default falls back to the
  median. In detail: the predictions of the `n` models at the sampled
  cells are centred and scaled, so the PCA is that of their correlation
  matrix and models with different spreads of values count alike; the
  first axis is oriented so that its loadings sum to a positive value;
  the `ceiling(n / 2)` models with the highest loadings are kept, and
  the ensemble is their median in every cell. `pc_share` gives the share
  of variance of each axis: a first axis that explains little means
  there is hardly a common trend to follow, and the printout warns below
  50% (see "How strong must the consensus axis be" below);
  [`plot_ensemble_pca()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble_pca.md)
  shows the loadings.

- `"median"`: the median prediction per cell; robust to a single model
  with extreme values.

- `"mean"`: the unweighted mean.

- `"weighted"`: the mean weighted by the compromise score of the
  evaluation, `1 - distance`, where `distance` is the normalised
  distance of the model to the ideal point on the evaluation criteria
  (as in
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  and
  [`pareto_rank()`](https://kkonowalik.github.io/preENM/reference/pareto_rank.md);
  all models of the evaluation define the scale), or by your own
  `weights`.

**Why weighting is not the default.** Weights based on how well models
predict the data they were evaluated on reward interpolation, which is
not the same as predicting new areas or periods: in transfers across
continents, consensus models weighted by AUC on held-out data were worse
than the median of the models closest to their common trend (PCAm), and
the mean was pulled by models with extreme predictions (Zhu et al.
2021). With spatially separated folds (see
[`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md))
the evaluation is closer to a transfer, but the evaluation criteria
still do not measure transferability.

**How strong must the consensus axis be.** The printout warns when the
first axis explains less than `pc_warn` (default 50%) of the variance of
the standardised predictions; the default is a preENM default, not from
the literature, and can be changed here or in
[`print()`](https://rdrr.io/r/base/print.html). Such an axis is a reason
to compare the methods with
[`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md),
not a reason to abandon PCAm: in a PCA of the range shifts of 116
British breeding birds projected by 16 models, Araujo et al. (2005)
found a consensus axis explaining 29.9% of the variation, and the models
selected on it still agreed significantly better with the observed range
changes. preENM does not switch to another method on its own, because no
rule based on the first axis has been validated. The share of variance
measures how much of the variation among the models lies along one axis;
whether the consensus is reliable also depends on the biases of the
models and on how dependent they are, so a strong axis can coexist with
an error that the models share.

**Disagreement.** For the models used, per cell: the standard deviation
of their predictions (`sd`) and the coefficient of variation (`cv` = sd
/ mean; `NA` where the mean is 0). The printout summarises where the
models disagree: overall, by level of the ensemble prediction, the area
above levels of disagreement, and which model departs most from the
ensemble.

**Large rasters.** The rasters are read from disk and combined block by
block by terra, so stacks larger than memory work (above `big_cells`
cells every intermediate layer goes to temporary files); give `filename`
to write the result to a GeoTIFF (otherwise terra keeps it in memory
when it fits and in temporary files when it does not). The PCA of
`"pcam"` and the summaries use a random sample of `n_sample` cells.

**Disagreement, not total uncertainty.** `sd` and the other spread
layers measure model disagreement among the predictions given. They
leave out the uncertainty of the records, of the predictors, of each
model's parameters and of the future climate; see
[`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md)
and
[`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md).
Because they measure variation among the predictions supplied, they may
not reveal a bias that the models share (for example from the same
records, the same predictors or similar algorithms). That is the case in
which combining models does not repair their error, and low disagreement
there is no sign of accuracy. No published study has established a
calibrated relationship between the spread in a cell and the error of
the prediction there.

## References

Zhu, G., Fan, J., Peterson, A.T. (2021) Cautions in weighting individual
ecological niche models in ensemble forecasting. *Ecological Modelling*
448, 109502.
[doi:10.1016/j.ecolmodel.2021.109502](https://doi.org/10.1016/j.ecolmodel.2021.109502)

Thuiller, W. (2004) Patterns and uncertainties of species' range shifts
under climate change. *Global Change Biology* 10, 2020-2027.
[doi:10.1111/j.1365-2486.2004.00859.x](https://doi.org/10.1111/j.1365-2486.2004.00859.x)

Araujo, M.B., Whittaker, R.J., Ladle, R.J., Erhard, M. (2005) Reducing
uncertainty in projections of extinction risk from climate change.
*Global Ecology and Biogeography* 14, 529-538.
[doi:10.1111/j.1466-822X.2005.00182.x](https://doi.org/10.1111/j.1466-822X.2005.00182.x)

Marmion, M., Parviainen, M., Luoto, M., Heikkinen, R.K., Thuiller, W.
(2009) Evaluation of consensus methods in predictive species
distribution modelling. *Diversity and Distributions* 15, 59-69.
[doi:10.1111/j.1472-4642.2008.00491.x](https://doi.org/10.1111/j.1472-4642.2008.00491.x)

## See also

[`plot_ensemble()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble.md),
[`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md),
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
ev <- evaluate_models(sim$models, sim$presence, sim$absence)
sel <- select_models(ev, plot = FALSE)
ens <- ensemble_models(sim$models, sel)
ens
#> Ensemble of 5 models: median of the models closest to the consensus axis (PCAm)
#>   Used: Maxent_LQ, Maxent_H_rm4, GLM, RandomForest, GBM
#>   Left out (not selected or dominated): BIOCLIM, Random
#>   Median of: Maxent_LQ, Maxent_H_rm4, GLM
#>   Consensus axis (PC1): 92% of the variance of the standardised predictions
#> 
#> IN SHORT
#> - The models disagree over much of the area: the median standard deviation
#>   between models is 0.17 (90% of cells below 0.22).
#> - The standard deviation exceeds 0.1 on 92% of the area (423 790 km2) and
#>   0.2 on 22% of the area (99 390 km2).
#> - Disagreement is highest where the ensemble predicts 0.4-0.6 (mean sd
#>   0.19; 11% of the area), intermediate values.
#> - RandomForest departs most from the ensemble (mean absolute difference
#>   0.29; next GBM 0.11).
#> 
#> Disagreement by level of the ensemble prediction:
#>  ensemble share_of_area mean_sd
#>     0-0.2           12%   0.098
#>   0.2-0.4           12%   0.167
#>   0.4-0.6           11%   0.191
#>   0.6-0.8           13%   0.186
#>     0.8-1           53%   0.173
#> 
#> sd = standard deviation of the predictions of the models used, per cell; cv =
#> sd / mean. Shares and levels come from a sample of 4800 cells; areas from all
#> cells. The grades (median sd below 0.05 "agree closely", below 0.1 "mostly
#> agree") and the levels of sd are preENM defaults for predictions on the 0-1
#> scale, not from the literature.
plot_ensemble(ens)
```
