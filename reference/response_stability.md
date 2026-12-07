# Do the response curves of models fitted to different groups agree where the groups share data?

**In plain words.** You fitted the same model to two regions (or two
periods, or the folds of a cross-validation) and plotted the response
curves. They differ: does the species respond differently, or did one
model simply extrapolate over temperatures that its region does not
have? `response_stability()` compares the curves only where both groups
have data, so a real difference in response is told apart from a
difference caused by one group never seeing part of the gradient, and it
says how well each group's model predicts the other's records.

## Usage

``` r
response_stability(
  curves,
  data = NULL,
  group = "group",
  variable = "variable",
  value = "value",
  suitability = "suitability",
  pred = "pred",
  transfer = NULL,
  standardise = c("max", "none"),
  support_q = c(0, 1),
  n_grid = 100,
  n_segments = 10,
  sign_tol = 0.05,
  span = 0.75
)
```

## Arguments

- curves:

  Response curves (long table) or fitted values per group (wide table
  with `pred`); see Details.

- data:

  Predictor values of each group (with the `group` column), for the
  support. Without it, the support of fitted values is their own rows,
  and that of supplied curves the range of the curves (with a message).

- group, variable, value, suitability, pred:

  Column names.

- transfer:

  Optional transfer results: a table with `from` (the group whose model
  predicted), `to` (the group predicted) and either `AUC` or `obs` and
  `pred` per record.

- standardise:

  `"max"` (each curve divided by its maximum) or `"none"`.

- support_q:

  Quantiles of a group's predictor values that bound its support.

- n_grid:

  Points along the shared support.

- n_segments, sign_tol:

  Parts of the shared support for the sign comparison, and the smallest
  change counted as a direction.

- span:

  Span of the loess smoother for curves derived from fitted values.

## Value

An object of class `response_stability`: `pairs` (one row per predictor
and pair of groups: shared support, divergence, sign change, outside
share and divergence, and with `transfer` the AUCs), `ranking` (one row
per predictor: largest divergence, grade, sign change, rank), `support`
(per group and predictor), `curves` (the standardised curves on a common
grid), `transfer` and `settings` (including whether the curves were
derived). See
[`plot_response_stability()`](https://kkonowalik.github.io/preENM/reference/plot_response_stability.md).

## Details

preENM's extrapolation diagnostics
([`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md),
[`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md))
ask whether a projection presents unfamiliar predictor values; they
cannot see a change in the species' response to familiar values.
Different response regimes can share one distribution of the predictors
and so evade feature-space diagnostics (Chen et al. 2026). Tests of
non-stationarity need observations in each setting; with models you
fitted separately to two or more groups (regions, periods,
cross-validation folds), `response_stability()` compares their response
curves and separates three things: a different response where both
groups have data (instability), a difference only over a range one group
never sampled (extrapolation), and how well the groups' models transfer
to each other.

**Input.** Response curves per group: a long table with `group`,
`variable`, `value` and `suitability` (e.g. partial-dependence or
evaluation-strip curves from your software). Alternatively, fitted
values at the records of each group (a `group` column, the predictors
and `pred`): the curves are then derived by a loess smoother of the
fitted values along each predictor (marginal curves, which mix in the
effects of correlated predictors), and the output says that they were
derived, not supplied. `data` gives the predictor values of each group
(the records and background points it was fitted to); its support per
predictor is the range between the `support_q` quantiles.

**Per predictor and pair of groups:**

- `divergence`: the area between the two standardised curves over the
  support the groups share, with the predictor rescaled to 0-1 over that
  support, i.e. the mean absolute difference between the curves there.
  Each curve is divided by its maximum (`standardise = "max"`), so that
  a different overall prevalence is not counted as a different response.
  The whole curve is compared, not only its optimum and width: optima
  and amplitudes can agree between regions while the frequency along
  part of the gradient differs (Pleskova et al. 2015).

- `sign_change`: the fitted direction reverses within the shared
  support: the shared support is cut into `n_segments` parts, and in
  some part one curve rises and the other falls, each by at least
  `sign_tol` (standardised units). `reversed_share` is the share of such
  parts.

- `outside_share` and `divergence_outside`: the part of the joint
  support that only one group sampled, and the difference of the curves
  there. A difference there is extrapolation by the other group's model,
  not instability.

- With `transfer` (predictions of each group's model for the records of
  the other groups), the AUC of each transfer, beside the divergence of
  the pair: do the groups whose responses diverge transfer poorly?

Transfer between groups is the test of transferability of Wenger & Olden
(2012) and Randin et al. (2006); poor transfer together with different
curves is evidence to investigate, not proof that the response itself
differs.

Predictors are ranked by their largest divergence within shared support
over the pairs: the actionable output is which variable is unstable.
Grades: stable below 0.05, moderate below 0.15, strong above (preENM
defaults, not from the literature).

**What it does not tell.** The function reports instability; it does not
attribute a cause.

- Detecting non-stationarity does not establish that a locally fitted
  relationship transfers: local models fitted better and reduced
  residual autocorrelation, yet predicted well only inside their
  training area (Osborne et al. 2007).

- A changed fitted relationship can reflect the observation process
  rather than the habitat, including detectability that varies in space
  (Thorson et al. 2023).

- Sampling bias distorts fitted curves, and cross-validation does not
  reveal it: cross-validation favoured uncorrected models although
  subsampling in environmental space recovered the true curves better
  and improved transfer (Pili et al. 2025). Divergence is a reason to
  look at the sampling of the groups as well as at their ecology.

Regions with different responses have been delineated from spatially
varying coefficients (Pease et al. 2022; Wesselkamp et al. 2024); this
function compares responses of models fitted separately and fits none
itself.

**Status and what to vary.** The comparison is preENM's; the curves come
from your models. Vary `support_q`, `standardise`, `n_segments` and
`sign_tol`, and the grouping itself.

## References

Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X., Wang, Q.
(2026) Inside the area of applicability: feature-space reliability
diagnostics can miss failures in a grassland biomass map. *IEEE
Transactions on Geoscience and Remote Sensing* 64, 4418217.
[doi:10.1109/TGRS.2026.3738126](https://doi.org/10.1109/TGRS.2026.3738126)

Pleskova, Z., Jirousek, M., Peterka, T., Hajek, T., Dite, D., Hajkova,
P., Navratilova, J., Simova, A., Syrovatka, V., Hajek, M. (2015) Testing
inter-regional variation in pH niches of fen mosses. *Journal of
Vegetation Science* 27, 352-364.
[doi:10.1111/jvs.12348](https://doi.org/10.1111/jvs.12348)

Osborne, P.E., Foody, G.M., Suarez-Seoane, S. (2007) Non-stationarity
and local approaches to modelling the distributions of wildlife.
*Diversity and Distributions* 13, 313-323.
[doi:10.1111/j.1472-4642.2007.00344.x](https://doi.org/10.1111/j.1472-4642.2007.00344.x)

Thorson, J.T., Barnes, C.L., Friedman, S.T., Morano, J.L., Siple, M.C.
(2023) Spatially varying coefficients can improve parsimony and
descriptive power for species distribution models. *Ecography* 2023,
e06510. [doi:10.1111/ecog.06510](https://doi.org/10.1111/ecog.06510)

Pili, A., Leroy, B., Zurell, D. (2025) Correcting environmental sampling
bias improves transferability of species distribution models.
*Ecography* 2025, e08002.
[doi:10.1002/ecog.08002](https://doi.org/10.1002/ecog.08002)

Pease, B.S., Pacifici, K., Kays, R., Reich, B. (2022) What drives
spatially varying ecological relationships in a wide-ranging species?
*Diversity and Distributions* 28, 1752-1768.
[doi:10.1111/ddi.13594](https://doi.org/10.1111/ddi.13594)

Wesselkamp, M., Roberts, D.R., Dormann, C.F. (2024) Identifying
potential provenances for climate-change adaptation using spatially
variable coefficient models. *BMC Ecology and Evolution* 24, 70.
[doi:10.1186/s12862-024-02260-z](https://doi.org/10.1186/s12862-024-02260-z)

Wenger, S.J., Olden, J.D. (2012) Assessing transferability of ecological
models: an underappreciated aspect of statistical validation. *Methods
in Ecology and Evolution* 3, 260-267.
[doi:10.1111/j.2041-210X.2011.00170.x](https://doi.org/10.1111/j.2041-210X.2011.00170.x)

Randin, C.F., Dirnboeck, T., Dullinger, S., Zimmermann, N.E., Zappa, M.,
Guisan, A. (2006) Are niche-based species distribution models
transferable in space? *Journal of Biogeography* 33, 1689-1703.
[doi:10.1111/j.1365-2699.2006.01466.x](https://doi.org/10.1111/j.1365-2699.2006.01466.x)

## See also

[`plot_response_stability()`](https://kkonowalik.github.io/preENM/reference/plot_response_stability.md),
[`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md),
[`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md),
[`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)

## Examples

``` r
# curves of models fitted separately to two regions (from your software)
x <- seq(0, 30, length.out = 61)
curves <- rbind(
  data.frame(group = "north", variable = "temp", value = x,
             suitability = dnorm(x, 15, 5)),
  data.frame(group = "south", variable = "temp", value = x,
             suitability = dnorm(x, 15, 5)),
  data.frame(group = "north", variable = "prec", value = x,
             suitability = plogis((x - 10) / 3)),
  data.frame(group = "south", variable = "prec", value = x,
             suitability = plogis((20 - x) / 3)))
set.seed(1)
data <- data.frame(group = rep(c("north", "south"), each = 200),
                   temp = c(runif(200, 0, 20), runif(200, 10, 30)),
                   prec = runif(400, 0, 30))
rs <- response_stability(curves, data)
rs
#> Response stability: 2 predictor(s), 2 groups (north, south)
#> 
#> IN SHORT
#> - Least stable within the support the groups share: prec (strong, 0.606,
#>   north vs south).
#> - The direction of the response reverses within the shared support for
#>   prec.
#> - The function reports instability, not its cause: a changed fitted
#>   response can come from the observation process (e.g. detectability;
#>   Thorson et al. 2023) or from sampling bias, which cross-validation does
#>   not reveal (Pili et al. 2025), and a stable local response need not
#>   transfer (Osborne et al. 2007).
#> 
#>  rank variable divergence  grade sign_change outside_share divergence_outside
#>     1     prec      0.606 strong        TRUE         0.006              0.965
#>     2     temp      0.000 stable       FALSE         0.687              0.000
#>            pair
#>  north vs south
#>  north vs south
#> 
#> divergence = area between the curves (each divided by its maximum) over the
#> support the groups share, the predictor rescaled to 0-1 there; sign_change =
#> one curve rises and the other falls in some of 10 parts of that support (by
#> at least 0.05); outside_share = part of the joint support only one group
#> sampled, divergence_outside = the difference there. Grades: stable < 0.05,
#> moderate < 0.15, strong above (preENM defaults, not from the literature).
#> Pairs in x$pairs.
#> 
#> A preENM sensitivity analysis: how much the result depends on the region,
#> period or fold behind the response curves. The others are listed in
#> ?sensitivity_analyses.
plot_response_stability(rs)
```
