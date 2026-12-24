# A negative control: the same predictors, a different probability

Builds the truth of a negative control scenario for
[`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md):
in the cells of `region`, the occurrence probability is replaced by
`1 - truth`, so that the same predictor values imply different
probabilities in different regions. A diagnostic built in feature space
(dissimilarity, density of training points) cannot see this mechanism;
the benchmark asks whether it nevertheless credits the region with
reliability.

## Usage

``` r
negative_control_truth(truth, region)
```

## Arguments

- truth:

  The occurrence probability
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or vector).

- region:

  Cells where the relationship is reversed: polygons, a logical raster,
  or one logical value per cell.

## Value

The modified truth, of the class of `truth`.

## References

Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X. (2026) Inside
the area of applicability: feature-space reliability diagnostics can
miss failures in a grassland biomass map. *IEEE Transactions on
Geoscience and Remote Sensing* 64, 4418217.
[doi:10.1109/TGRS.2026.3738126](https://doi.org/10.1109/TGRS.2026.3738126)

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
east <- terra::init(sim$truth, "x") > 19
nc <- negative_control_truth(sim$truth, east)
```
