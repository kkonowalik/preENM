# Leave-one-group-out folds (regions, populations, lineages)

Each group (a region, a population, a lineage, a cytotype, a survey) is
held out in turn, or groups are combined into `k` folds of similar size.
This tests transfer between biological or geographic units, the question
behind most projections to other regions or to related taxa, rather than
interpolation between nearby points (Roberts et al. 2017).

## Usage

``` r
group_folds(groups, k = NULL)
```

## Arguments

- groups:

  Group of each point (vector).

- k:

  Optional number of folds. `NULL` (default): one fold per group.
  Otherwise groups are assigned to `k` folds, largest first, each to the
  fold with the fewest points so far.

## Value

An integer vector of folds, with attribute `groups` (the group of each
fold).

## Details

Wenger & Olden (2012) proposed this cross-validation across spatially,
temporally or otherwise distinct groups as a test of transferability,
and showed that random forests and neural networks could fit trout
distributions excellently in-sample yet transfer poorly unless their
complexity was constrained; Randin et al. (2006) fitted models of 54
alpine plants in one region and projected them to another, and found the
more flexible models less transferable.

**Status and limits.** An established design (leave-one-group-out;
Roberts et al. 2017). Groups of very different size give folds of very
different size; with few groups each fold is a single unit, and the
metrics vary with that unit. **What to vary.** The grouping (e.g.
regions against lineages) and `k`.

## References

Roberts, D.R., Bahn, V., Ciuti, S., et al. (2017) Cross-validation
strategies for data with temporal, spatial, hierarchical, or
phylogenetic structure. *Ecography* 40, 913-929.
[doi:10.1111/ecog.02881](https://doi.org/10.1111/ecog.02881)

Wenger, S.J., Olden, J.D. (2012) Assessing transferability of ecological
models: an underappreciated aspect of statistical validation. *Methods
in Ecology and Evolution* 3, 260-267.
[doi:10.1111/j.2041-210X.2011.00170.x](https://doi.org/10.1111/j.2041-210X.2011.00170.x)

Randin, C.F., Dirnboeck, T., Dullinger, S., Zimmermann, N.E., Zappa, M.,
Guisan, A. (2006) Are niche-based species distribution models
transferable in space? *Journal of Biogeography* 33, 1689-1703.
[doi:10.1111/j.1365-2699.2006.01466.x](https://doi.org/10.1111/j.1365-2699.2006.01466.x)

## See also

[`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md),
[`temporal_folds()`](https://kkonowalik.github.io/preENM/reference/temporal_folds.md),
[`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md)

## Examples

``` r
group_folds(c("north", "north", "south", "east", "south"))
#> [1] 1 1 2 3 2
#> attr(,"groups")
#> [1] "north" "south" "east" 
group_folds(rep(letters[1:6], times = 6:1), k = 3)
#>  [1] 1 1 1 1 1 1 2 2 2 2 2 3 3 3 3 3 3 3 2 2 1
#> attr(,"groups")
#> [1] "a, f" "b, e" "c, d"
```
