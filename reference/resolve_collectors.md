# Resolve collector names into clusters of strings, with qualification levels

**In plain words.** The same collector appears in the records as "Smith,
J.", "J. Smith", "John Smith" and "SMITH J", and several people may
share a surname. Before records can be grouped by the person who made
them (e.g. to weight a background by observer), these strings must be
resolved. `resolve_collectors()` cleans and groups the strings that
surely belong together, flags those that could belong to several people,
and grades how well each name identifies a person; it does not claim to
know who the people are, which needs biographical sources.

## Usage

``` r
resolve_collectors(x, col = "recordedBy", known = NULL)
```

## Arguments

- x:

  Collector strings (a character vector) or a data.frame with the column
  `col`.

- col:

  Column with the collector strings (default `recordedBy`).

- known:

  Optional names confirmed from your own listings, literature or
  curators (clusters as named in `mapping`, e.g. `"smith alan"`, or
  original strings): their `medium` strings become `full`.

## Value

An object of class `collector_resolution`: `mapping` (one row per
distinct agent string: surname, initials, first name, key, cluster,
level, ambiguous, candidates, records as principal and as associated),
`records` (one row per record: the principal string, its cluster and
level, and the associated strings), `summary` (strings, clusters,
reduction, shares by level and the unresolvable share of records) and
`settings`.

## Details

Weighting a background by observer (the PW-OOA of Balej et al. 2025, in
[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
with `target_observer`) needs to know which records were made by the
same person, and collector names are the obstacle (Kass et al. 2025).
Parsing name strings is automatable, establishing who the people are
needs biographical context (Groom et al. 2022). Establishing who the
people are is done by linking collectors to persistent identifiers (e.g.
Wikidata or ORCID), as the European botanical collections began to do
(Guentsch et al. 2021); give such resolved names in `known`.

`resolve_collectors()` does the first part only and says how far it got:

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
    candidates, and counts as `low`. Two different first names are never
    joined, not even through a string that fits both ("James Smith",
    "J.A. Smith" and "John Smith" are two people and one ambiguous
    string).

4.  **Qualification**, the four identity levels of Arino et al. (2025,
    their Table S3), as far as the strings allow: `very low` (a single
    surname or first name, or initials alone: unresolvable, never
    guessed), `low` (a surname with initials, since no ancillary data
    are consulted), `medium` (a surname with a full first name, or two
    surnames) and `full` (a full name known in listings, literature or
    to curators: only for the names you confirm in `known`). They count
    `very low` and `low` as poor and `medium` and `full` as good
    attribution. The levels are categories, not probabilities.
    Separately, `ambiguous` marks a string that fits several clusters,
    with its `candidates`. Schmidt et al. (2025) excluded records with
    only initials, only a surname, or only a first initial and a surname
    (about 18% of their records): keeping `medium` or better reproduces
    their rule.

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

Guentsch, A., Groom, Q., Ernst, M., Holetschek, J., Plank, A., Roepert,
D., Fichtmueller, D., Shorthouse, D.P., et al. (2021) A botanical
demonstration of the potential of linking data using unique identifiers
for people. *PLoS ONE* 16, e0261130.
[doi:10.1371/journal.pone.0261130](https://doi.org/10.1371/journal.pone.0261130)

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
#> - 11% of the strings reached good attribution (medium or full; 57% in Arino
#>   et al. 2025). 14% of the records have a principal collector that cannot
#>   be resolved (a surname or initials alone): a limit on any correction that
#>   depends on collectors.
#> - 1 string(s) fit several clusters and were not merged;
#>   collector_sensitivity() draws among their candidates.
#> 
#> Strings by level:
#> 
#>     full   medium      low very low 
#>        0        1        7        1 
#> 
#> Levels after Arino et al. (2025, Table S3), from the strings: very low = a
#> surname, first name or initials alone, not resolved; low = surname and
#> initials; medium = surname and full first name, or two surnames; full =
#> confirmed in `known`. Categories, not probabilities. Ambiguous strings fit
#> several clusters. The mapping of every string is in x$mapping.
rc$mapping
#>          string surname initials first      key    cluster    level ambiguous
#> 1     Smith, A.   smith        a  <NA>  smith a smith alan      low     FALSE
#> 2      A. Smith   smith        a  <NA>  smith a smith alan      low     FALSE
#> 3       SMITH A   smith        a  <NA>  smith a smith alan      low     FALSE
#> 4      Smith A.   smith        a  <NA>  smith a smith alan      low     FALSE
#> 5      Jones B.   jones        b  <NA>  jones b    jones b      low     FALSE
#> 6         Smith   smith     <NA>  <NA>     <NA>       <NA> very low      TRUE
#> 7    Alan Smith   smith        a  alan  smith a smith alan   medium     FALSE
#> 8 J. de la Cruz    cruz        j  <NA>   cruz j     cruz j      low     FALSE
#> 9     P. Moreno  moreno        p  <NA> moreno p   moreno p      low     FALSE
#>   candidates         kind as_principal as_associated
#> 1       <NA>         name            1             0
#> 2       <NA>         name            1             0
#> 3       <NA>         name            1             0
#> 4       <NA>         name            1             0
#> 5       <NA>         name            0             1
#> 6 smith alan surname only            1             0
#> 7       <NA>         name            1             0
#> 8       <NA>         name            1             0
#> 9       <NA>         name            0             1
```
