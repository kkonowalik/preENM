# Resolve collector names into clusters of strings, with qualification levels

Weighting a background by observer (the PW-OOA of Balej et al. 2025, in
[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
with `target_observer`) needs to know which records were made by the
same person, and collector names are the obstacle (Kass et al. 2025).
Parsing name strings is automatable, establishing who the people are
needs biographical context (Groom et al. 2022). `resolve_collectors()`
does the first part only and says how far it got:

## Usage

``` r
resolve_collectors(x, col = "recordedBy")
```

## Arguments

- x:

  Collector strings (a character vector) or a data.frame with the column
  `col`.

- col:

  Column with the collector strings (default `recordedBy`).

## Value

An object of class `collector_resolution`: `mapping` (one row per
distinct agent string: surname, initials, first name, key, cluster,
level, candidates, records as principal and as associated), `records`
(one row per record: the principal string, its cluster and level, and
the associated strings), `summary` (strings, clusters, reduction, shares
by level and the unresolvable share of records) and `settings`.

## Details

1.  **Agents.** A `recordedBy` value can list several people (GBIF
    separates them with `|`; labels use `&`, `;`, "and", "et", "y",
    "with", or commas between full names). The first is the principal
    collector, the others associated collectors, as in Schmidt et al.
    (2025), who analysed principal collectors only, since the principal
    collector usually records the field notes and deposits the
    specimens.

2.  **Normalisation.** Case, punctuation, accents (transliterated to
    ASCII), role words (`leg.`, `coll.`, `det.`), particles (van, von,
    de, del, der, da, di, du, la, le) and the order of surname and
    initials ("Smith, A.", "A. Smith", "SMITH A"): each agent becomes a
    surname, initials and, where written, a first name.

3.  **Clusters.** Within a surname and first initial, the strings whose
    initials and names agree form one cluster. A string that fits
    several clusters (e.g. "A. Smith" where both "Alan Smith" and "Anne
    Smith" occur) is not merged with any of them: it keeps its
    candidates.

4.  **Qualification**, four levels named as in Arino et al. (2025), who
    count `very low` and `low` as poor and `medium` and `full` as good
    attribution. Their definitions rest on manual checks (their
    supplement); here the levels are defined from the strings alone:
    `full` (a first name and a surname, unambiguous), `medium` (initials
    and a surname, fitting one cluster), `low` (fitting several
    clusters) and `very low` (a surname alone, initials alone, or
    nothing to parse: unresolvable, never guessed). The levels are
    categories, not probabilities. Schmidt et al. (2025) excluded
    records with only initials, only a surname, or only a first initial
    and a surname (about 18% of their records): the last are `medium`
    here, so keeping `full` only reproduces their rule.

**Is the result plausible?** The reduction (distinct strings in,
clusters out) can be compared with the 41.5% of Arino et al. (2025), who
reduced 5939 collector strings of 58 000 specimens to 3473; that figure
includes checks against outside sources and curators' knowledge, and
automated steps alone raised good attribution from 21% to 47% in one of
their collections, so string clustering should reduce less. Overall 57%
of their names reached good attribution (`medium` or `full`), and
attribution was worst where collectors contributed few specimens
(academic collections, 8 specimens per collector and 61% single-specimen
collectors, against 30 and 25% in historical ones).

**Limits.** Identity beyond string clustering needs biographical context
and shared infrastructure such as Bionomia or Wikidata (Groom et al.
2022); this function does not consult external authority files. Two
people with the same surname and initials are merged; one person written
with different first initials (e.g. a second name used) is split. The
unresolved share limits any correction that depends on collectors: see
[`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md).

## References

Arino, A.H., Alvarez Fidalgo, P., Amezcua, A., et al. (2025) Untangling
attribution in biodiversity data records. *Biodiversity Information
Science and Standards* 9, e183199.
[doi:10.3897/biss.9.183199](https://doi.org/10.3897/biss.9.183199)

Groom, Q., Brauchler, C., Cubey, R., et al. (2022) The disambiguation of
people names in biological collections. *Biodiversity Data Journal* 10,
e86089.
[doi:10.3897/BDJ.10.e86089](https://doi.org/10.3897/BDJ.10.e86089)

Kass, J.M., Smith, A.B., Warren, D.L., et al. (2025) Achieving higher
standards in species distribution modeling by leveraging the diversity
of available software. *Ecography* 2025, e07346.
[doi:10.1111/ecog.07346](https://doi.org/10.1111/ecog.07346)

Balej, P., Moudry, V., Prajzlerova, D., Gabor, L., Sillero, N.,
Rocchini, D., Simova, P. (2025) Species-observer link and kernel density
estimation of background points allow for sampling bias correction in
bird species distribution models. *Ecography* 2025, e08202.
[doi:10.1002/ecog.08202](https://doi.org/10.1002/ecog.08202)

Schmidt, R.J., Saban, K.E., Struwe, L., Davis, C.C. (2025) The collector
practices that shape spatial, temporal, and taxonomic bias in herbaria.
*New Phytologist* 251, 830-841.
[doi:10.1111/nph.70297](https://doi.org/10.1111/nph.70297)

## See also

[`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md),
[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md),
[`match_names()`](https://kkonowalik.github.io/preENM/reference/match_names.md)

## Examples

``` r
rc <- resolve_collectors(c("Smith, A.", "A. Smith", "SMITH A",
                           "Smith A. & Jones B.", "Smith", "Alan Smith",
                           "J. de la Cruz | P. Moreno"))
rc
#> Collector names: 9 distinct strings in 7 records
#> 
#> IN SHORT
#> - Normalisation and clustering reduced 9 strings to 5 (44%). Arino et al.
#>   (2025) reached 41.5% with checks against outside sources and curators;
#>   string clustering alone usually reaches less.
#> - 89% of the strings reached good attribution (medium or full; 57% in Arino
#>   et al. 2025). 14% of the records have a principal collector that cannot
#>   be resolved (a surname or initials alone): a limit on any correction that
#>   depends on collectors.
#> 
#> Strings by level:
#> 
#>     full   medium      low very low 
#>        1        7        0        1 
#> 
#> Levels as in Arino et al. (2025): full = first name and surname; medium =
#> initials and surname fitting one cluster; low = fitting several; very low =
#> surname or initials alone, not resolved. They are categories, not
#> probabilities. The mapping of every string is in x$mapping.
rc$mapping
#>          string surname initials first      key    cluster    level candidates
#> 1     Smith, A.   smith        a  <NA>  smith a smith alan   medium       <NA>
#> 2      A. Smith   smith        a  <NA>  smith a smith alan   medium       <NA>
#> 3       SMITH A   smith        a  <NA>  smith a smith alan   medium       <NA>
#> 4      Smith A.   smith        a  <NA>  smith a smith alan   medium       <NA>
#> 5      Jones B.   jones        b  <NA>  jones b    jones b   medium       <NA>
#> 6         Smith   smith     <NA>  <NA>     <NA>       <NA> very low smith alan
#> 7    Alan Smith   smith        a  alan  smith a smith alan     full       <NA>
#> 8 J. de la Cruz    cruz        j  <NA>   cruz j     cruz j   medium       <NA>
#> 9     P. Moreno  moreno        p  <NA> moreno p   moreno p   medium       <NA>
#>           kind as_principal as_associated
#> 1         name            1             0
#> 2         name            1             0
#> 3         name            1             0
#> 4         name            1             0
#> 5         name            0             1
#> 6 surname only            1             0
#> 7         name            1             0
#> 8         name            1             0
#> 9         name            0             1
```
