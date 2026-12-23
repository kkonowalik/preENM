# Which providers do the retained records come from?

[`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
records why each record was removed; this function accounts for the
removals by data provider (GBIF `datasetKey`, with its institution where
the download gives one). For every provider: the records submitted,
retained and removed, the retention rate, its share of the raw and of
the final data, and the tests at which its records were lost. The
composition of the providers matters beyond citation: when the
contributing institutions changed between two periods, and recorded
different habitats, contributor turnover confounded a temporal
comparison of recorded habitats (Mao et al. 2026). Filtering can change
that composition too, so the function reports whether the providers'
shares of the retained records differ from those of the raw download,
and which providers' shares changed most.

## Usage

``` r
record_provenance(
  x,
  final = NULL,
  provider = c("dataset", "institution"),
  group = NULL,
  top = 5
)
```

## Arguments

- x:

  An `occ_filter` object from
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md).

- final:

  Optional records kept after later steps: the result of
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)
  or
  [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md),
  a logical vector over the rows of `x$data`, or the ids (the id column,
  e.g. `gbifID`) of the records kept in the end.

- provider:

  `"dataset"` (GBIF `datasetKey`, default) or `"institution"`
  (`institutionCode`).

- group:

  Optional column of `x$data` (e.g. a period) for the association
  between provider and group among the retained records.

- top:

  Number of providers named in the printout.

## Value

An object of class `record_provenance`: `providers` (one row per
provider), `stages` (records per provider and stage, in the order of the
tests; each row sums to the records submitted), `composition` (the
measures above) and `settings`. See
[`cite_occurrences()`](https://kkonowalik.github.io/preENM/reference/cite_occurrences.md)
and
[`write_provenance()`](https://kkonowalik.github.io/preENM/reference/write_provenance.md).

## Details

**Measures.** `composition_change`: the share of the retained records
that would have to come from other providers for the retained set to
have the raw composition (total variation distance, half the sum of the
absolute differences of the shares). `cramers_v`: the association
between provider and fate (kept or removed), as in Mao et al. Graded:
negligible below 0.05, small below 0.15, large above (preENM defaults,
not from the literature). With `group` (e.g. a period or region column),
also the association between provider and group among the retained
records: Mao et al.'s diagnostic of contributor turnover, to check
before comparing the groups. With `final` (the records kept after later
steps, e.g. thinning), those steps are a further stage.

**Status and limits.** A preENM summary of the filtering log. A change
in composition is a reason to check whether the providers differ in what
and where they record; it does not show that they do. Records without a
provider are grouped as `"(unknown)"`.

## References

Mao, L., Shen, Y., Cao, X., Dong, Q., Hu, W., Tian, D., Zhang, K., Zou,
Q. (2026) Contributor turnover confounds temporal comparison of recorded
habitats: a voucher-based case study of three Lycoris species in China
from 2010 to 2020. *Plants* 15, 2933.
[doi:10.3390/plants15192933](https://doi.org/10.3390/plants15192933)

Feng, X., Park, D.S., Walker, C., Peterson, A.T., Merow, C., Papes, M.
(2019) A checklist for maximizing reproducibility of ecological niche
models. *Nature Ecology & Evolution* 3, 1382-1395.
[doi:10.1038/s41559-019-0972-5](https://doi.org/10.1038/s41559-019-0972-5)

Zurell, D., Franklin, J., Konig, C., et al. (2020) A standard protocol
for reporting species distribution models. *Ecography* 43, 1261-1277.
[doi:10.1111/ecog.04960](https://doi.org/10.1111/ecog.04960)

## See also

[`cite_occurrences()`](https://kkonowalik.github.io/preENM/reference/cite_occurrences.md),
[`write_provenance()`](https://kkonowalik.github.io/preENM/reference/write_provenance.md),
[`filter_report()`](https://kkonowalik.github.io/preENM/reference/filter_report.md),
[`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md)

## Examples

``` r
occ <- data.frame(
  gbifID = as.character(1:8), datasetKey = rep(c("ds-a", "ds-b"), 4),
  decimalLongitude = c(10.1, 10.2, 10.3, 0, 10.5, 0, 10.7, 0),
  decimalLatitude = c(46.1, 46.2, 46.3, 0, 46.5, 0, 46.7, 0))
res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
                          verbose = FALSE)
pv <- record_provenance(res)
pv
#> Provenance of the records: 8 submitted by 2 provider(s) (datasetKey); 0 retained
#> 
#> IN SHORT
#> - No record was retained: there is no composition to compare.
#> - 2 provider(s) lost every record: ds-a, ds-b. They are not cited by
#>   cite_occurrences().
#> 
#>  provider submitted retained retention share_raw share_retained  lost_mostly_at
#>      ds-a         4        0         0       0.5             NA coarse_decimals
#>      ds-b         4        0         0       0.5             NA       duplicate
#> 
#> retention = retained / submitted; share_raw and share_retained = the
#> provider's share of all and of the retained records; lost_mostly_at = the
#> test that removed most of its records (stages per provider in x$stages).
#> Grades of the change and of Cramer's V: negligible < 0.05, small < 0.15,
#> large above (preENM defaults, not from the literature).
cite_occurrences(res, fetch = FALSE)
#> Datasets of the retained records: 0 datasets, 0 records
#> 
#> Keys and counts only (no titles fetched). This table is what GBIF asks for
#> to register a derived dataset with its own DOI.
#> 
#> [1] datasetKey records   
#> <0 rows> (or 0-length row.names)
```
