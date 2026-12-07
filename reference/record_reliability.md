# Approximate taxonomic reliability of records from what a GBIF download holds

**In plain words.** Some records are more trustworthy than others: a
herbarium specimen can be checked again, a photograph-less observation
cannot, and a name that GBIF could match only approximately may belong
to another species. `record_reliability()` gives every record a weight
between 0 and 1 from what a GBIF download says about it, for use where
records are weighted by their reliability (e.g.
[`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)).
The weights are rough proxies, stated as such; replace them with your
own knowledge of the identifiers where you have it.

## Usage

``` r
record_reliability(
  records,
  complexity = NULL,
  basis = c(PRESERVED_SPECIMEN = 1, MATERIAL_SAMPLE = 1, FOSSIL_SPECIMEN = 1,
    LIVING_SPECIMEN = 1, HUMAN_OBSERVATION = 0.9, OBSERVATION = 0.9, MATERIAL_CITATION =
    0.9, OCCURRENCE = 0.9, MACHINE_OBSERVATION = 0.75, other = 0.9),
  issues = c(TAXON_MATCH_FUZZY = 0.75, TAXON_MATCH_HIGHERRANK = 0.5),
  species_col = NULL
)
```

## Arguments

- records:

  Records: a data.frame or CSV path (e.g. a GBIF download).

- complexity:

  Optional
  [`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md)
  result.

- basis:

  Named weights per `basisOfRecord` value; `other` for any value not
  listed (and missing values). `NULL` to ignore the column.

- issues:

  Named weights per GBIF issue flag; a record takes the smallest weight
  of its flags. `NULL` to ignore the column.

- species_col:

  Column with species names, for `complexity` (default `species`, else
  `scientificName`).

## Value

A numeric vector of weights (0-1), one per record, with attributes
`sources` (the proxies used) and `table` (the weights per source and
record). Pass it as `reliability` to
[`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md).

## Details

Where records come from structured citizen science, observer expertise
can be estimated from the data themselves: from the species accumulation
curves of observers (Kelling et al. 2015), a score that improved
occupancy models as a covariate of detectability (Johnston et al. 2018).
Such a score per record can be given to
[`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
as `reliability`.

Tessarolo et al. (2021) weighted each record by the class of its
identifier (1, 0.9 and 0.75 for taxonomists, experts and amateurs). GBIF
downloads rarely say who identified a record, so `record_reliability()`
approximates the weight from what they do hold, and
[`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
uses it like any other reliability:

- **Verifiability** (`basisOfRecord`): a specimen can be re-examined and
  re-identified, an observation cannot. Specimens 1, observations and
  citations 0.9, machine observations (e.g. camera traps, acoustic
  recorders) 0.75, other or missing values 0.9 (`basis`).

- **Name matching** (`issue`): records whose name GBIF matched only
  fuzzily (`TAXON_MATCH_FUZZY`, 0.75) or only to a higher rank
  (`TAXON_MATCH_HIGHERRANK`, 0.5) (`issues`).

- **Taxonomic complexity of the species** (optional `complexity`, a
  [`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md)
  result): its weight per species.

The weight of a record is the product of those available. Every value
above is a preENM default, not from the literature: the classes only
echo the spacing of Tessarolo et al.'s, and none of these proxies has
been validated against identification errors. They are better than
nothing when nothing else is known; identifier classes coded by an
expert, or the verification status of a dataset, are better, and should
replace them when available.

**Status and what to vary.** A preENM proxy, not validated. Compare the
ignorance map with and without it, and with other `basis` and `issues`
weights.

## References

Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F., Hortal, J. (2021)
Using maps of biogeographical ignorance to reveal the uncertainty in
distributional data hidden in species distribution models. *Ecography*
44, 1743-1755.
[doi:10.1111/ecog.05793](https://doi.org/10.1111/ecog.05793)

Kelling, S., Johnston, A., Hochachka, W.M., Iliff, M., Fink, D.,
Gerbracht, J., Lagoze, C., La Sorte, F.A., et al. (2015) Can observation
skills of citizen scientists be estimated using species accumulation
curves? *PLoS ONE* 10, e0139600.
[doi:10.1371/journal.pone.0139600](https://doi.org/10.1371/journal.pone.0139600)

Johnston, A., Fink, D., Hochachka, W.M., Kelling, S. (2018) Estimates of
observer expertise improve species distributions from citizen science
data. *Methods in Ecology and Evolution* 9, 88-97.
[doi:10.1111/2041-210X.12838](https://doi.org/10.1111/2041-210X.12838)

## See also

[`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md),
[`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)

## Examples

``` r
rec <- data.frame(species = c("Aus bus", "Aus bus", "Aus cus"),
                  basisOfRecord = c("PRESERVED_SPECIMEN",
                                    "HUMAN_OBSERVATION",
                                    "MACHINE_OBSERVATION"),
                  issue = c("", "TAXON_MATCH_FUZZY", ""))
w <- record_reliability(rec)
w
#> Approximate taxonomic reliability of 3 records
#> 
#> IN SHORT
#> - From verifiability (basisOfRecord), name matching (GBIF issue flags):
#>   median 0.75, 67% of the records below 1, lowest 0.68.
#> - A preENM proxy, not validated against identification errors; the weights
#>   are preENM defaults, not from the literature. Identifier classes coded by
#>   an expert (as in Tessarolo et al. 2021) are better: use them when you
#>   have them.
attr(w, "table")
#>   basis issue
#> 1  1.00  1.00
#> 2  0.90  0.75
#> 3  0.75  1.00
```
