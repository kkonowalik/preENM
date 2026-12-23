# How many threshold rules call each cell suitable?

Applies every threshold of a
[`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
result to a prediction raster and counts, per cell, the rules under
which the cell is suitable (`prediction >= threshold`). Cells suitable
under all rules are the robust core of the mapped range; cells suitable
under at least one rule its widest extent. The summary gives the area of
each.

## Usage

``` r
threshold_agreement(raster, thresholds, model = NULL, rescale = TRUE)
```

## Arguments

- raster:

  The prediction raster
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or file); one layer, or the layer named after the model.

- thresholds:

  A result of
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md).
  On 0-1, or on the scale of `raster`.

- model:

  The model (layer and rows of `thresholds`) when `thresholds` covers
  several models.

- rescale:

  How to bring the raster to the 0-1 scale of
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md):
  `TRUE` (recognise 0-100 and 0-1000), `FALSE`, or the value that means
  1 (see the section "Prediction scales" of
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)).

## Value

A list of class `threshold_agreement` with `count` (an integer raster:
number of rules calling the cell suitable), `rules` (the distinct rules
and thresholds used) and `summary` (cells and area, km2, suitable under
all rules, under most, i.e. more than half, and under at least one).

## Details

Rules with the same threshold (e.g. `maxSSS` and `maxTSS`) are counted
once, so that the count is not inflated by duplicates.

**Status and limits.** A preENM summary. The core and the widest extent
depend on which rules are included.

## References

Liu, C., Berry, P.M., Dawson, T.P., Pearson, R.G. (2005) Selecting
thresholds of occurrence in the prediction of species distributions.
*Ecography* 28, 385-393.
[doi:10.1111/j.0906-7590.2005.03957.x](https://doi.org/10.1111/j.0906-7590.2005.03957.x)

Hellegers, M., van Hinsberg, A., Lenoir, J., Dengler, J., Huijbregts,
M.A.J., Schipper, A.M. (2025) Multiple threshold-selection methods are
needed to binarise species distribution model predictions. *Diversity
and Distributions* 31, e70019.
[doi:10.1111/ddi.70019](https://doi.org/10.1111/ddi.70019)

## See also

[`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md),
[`plot_thresholds()`](https://kkonowalik.github.io/preENM/reference/plot_thresholds.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
tab <- extract_predictions(sim$models, sim$presence, sim$absence)
th <- thresholds(tab)
ag <- threshold_agreement(sim$models[["GLM"]], th, model = "GLM")
ag
#> Agreement of 7 threshold rules (maxSSS, minDSS, maxMCC, equalPrev, fixed_sens, p10, mutation_point)
#> 
#>     suitable_under cells area_km2 share
#>          all rules  2650   254711   56%
#>         most rules  2865   275305   60%
#>  at least one rule  3149   302503   66%
#> 
#> IN SHORT
#> - Suitable under every rule: 254711 km2 (56% of the area); under at least one
#>     rule: 302503 km2 (66%). The widest mapped range is 1.2 times the range on
#>     which all rules agree.
plot_thresholds(ag)
```
