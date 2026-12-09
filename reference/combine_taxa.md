# Merge the predictions of taxa that records cannot tell apart

In plain words: when a record identifies only a group of species, such
as a pollen type that holds several species of oak, it says that at
least one of them was there. The models, however, predict each species
separately. `combine_taxa()` merges the predictions of the species of
each group into one prediction per group, so that it can be compared
with the records, e.g. in
[`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md)
(argument `types`) or
[`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
(with a table of values).

## Usage

``` r
combine_taxa(
  x,
  types,
  taxon = "taxon",
  pred = "pred",
  by = NULL,
  method = c("max", "any")
)
```

## Arguments

- x:

  A long data.frame of predictions: one row per taxon and whatever else
  identifies a prediction (record or cell, time slice, model, run).

- types:

  A named character vector (names = taxa, values = types) or a
  data.frame with columns `taxon` and `type`. Taxa not listed are
  dropped, with a message.

- taxon, pred:

  Columns of `x` with the taxon and the prediction.

- by:

  Columns that identify one prediction apart from the taxon (default:
  all other columns).

- method:

  `"max"` or `"any"`.

## Value

A data.frame with the `by` columns, `type`, `pred` (named as the input
column) and `n_taxa` (taxa merged; a type whose taxa are not all present
in a group is merged from those present).

## Details

The probability that at least one of the taxa of a type is present lies
between the largest of their probabilities and their sum (capped at 1),
whatever the dependence between the taxa. The two methods are:

- `"max"` (default): the largest prediction, i.e. the lower bound, which
  holds whether the taxa occur together, exclude each other or are
  independent. Romera-Romera et al. (2026) used it to compare hindcasts
  of twelve tree species with pollen types.

- `"any"`: `1 - prod(1 - p)`, the probability that at least one is
  present if the taxa occurred independently of each other. It is higher
  than `"max"` wherever two or more taxa are likely, and too high for
  taxa that tend to replace each other.

Both need probabilities on the 0-1 scale.

**Status and limits.** `"max"` follows Romera-Romera et al. (2026);
`"any"` is the standard formula for independent events; offering both is
a preENM choice, so that the effect of the assumption can be seen.
Neither accounts for how the pollen of the taxa is produced or
dispersed: a type dominated by one abundant producer is better matched
by that taxon alone.

## References

Romera-Romera, D., Alba-Sanchez, F., Abel-Schaad, D., Svenning, J.-C.,
Nieto-Lugilde, D. (2026) Accounting for co-occurrences improves
projections of species dynamics from the LGM into the future. *Journal
of Biogeography* 53, e70440.
[doi:10.1111/jbi.70440](https://doi.org/10.1111/jbi.70440)

## See also

[`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md)

## Examples

``` r
x <- data.frame(record = c(1, 1, 2, 2),
                taxon = c("Quercus ilex", "Quercus coccifera"),
                pred = c(0.6, 0.5, 0.1, 0.2))
types <- c("Quercus ilex" = "Q. ilex-type", "Quercus coccifera" = "Q. ilex-type")
combine_taxa(x, types)                   # the larger: 0.6 and 0.2
#>   record         type pred n_taxa
#> 1      1 Q. ilex-type  0.6      2
#> 2      2 Q. ilex-type  0.2      2
combine_taxa(x, types, method = "any")   # 1 - 0.4 * 0.5 = 0.8, and 0.28
#>   record         type pred n_taxa
#> 1      1 Q. ilex-type 0.80      2
#> 2      2 Q. ilex-type 0.28      2
```
