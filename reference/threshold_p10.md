# Threshold at a given percentile of presence predictions

The "10th percentile training presence" threshold: the suitability value
exceeded by 90% of presence points. Usually computed on the calibration
(training) presences and then applied to independent data, e.g. to
compute sensitivity of a hindcast in
[`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md).

## Usage

``` r
threshold_p10(pred_presence, p = 0.1)
```

## Arguments

- pred_presence:

  Predicted values at presence points.

- p:

  Proportion of presences allowed below the threshold (0.1 = 10%).

## Value

The threshold: a single number on the scale of `pred_presence`.

## Details

**Limits.** It is sensitive to presences in low-suitability places, e.g.
records with wrong coordinates.

## References

Pearson, R.G., Raxworthy, C.J., Nakamura, M., Peterson, A.T. (2007)
Predicting species distributions from small numbers of occurrence
records: a test case using cryptic geckos in Madagascar. *Journal of
Biogeography* 34, 102-117.
[doi:10.1111/j.1365-2699.2006.01594.x](https://doi.org/10.1111/j.1365-2699.2006.01594.x)

Liu, C., Berry, P.M., Dawson, T.P., Pearson, R.G. (2005) Selecting
thresholds of occurrence in the prediction of species distributions.
*Ecography* 28, 385-393.
[doi:10.1111/j.0906-7590.2005.03957.x](https://doi.org/10.1111/j.0906-7590.2005.03957.x)

## Examples

``` r
threshold_p10(c(0.2, 0.5, 0.6, 0.8, 0.9))
#> [1] 0.32
```
