# How much does the observer-weighted background depend on who the collectors are?

**In plain words.** A background weighted by observer depends on which
records were made by the same person, and names cannot always tell
("Smith" may be two people). Rather than trusting one guess,
`collector_sensitivity()` repeats the construction of the background
under many plausible ways of assigning the uncertain names to people,
and maps where the background changes: where it does, the model built on
it depends on a guess about the collectors.

## Usage

``` r
collector_sensitivity(
  presences,
  target,
  raster,
  col = "recordedBy",
  n_rep = 10,
  n = 10000,
  target_bandwidth_km = 0,
  confident = c("medium", "full"),
  resolution = NULL,
  seed = 1
)
```

## Arguments

- presences:

  Records of your species, with coordinates and the collector column.
  Results of a filter or thinning are taken as they are (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- target:

  Records of the target group, with coordinates and the collector
  column.

- raster:

  The study area (the grid of the background).

- col:

  Collector column (default `recordedBy`).

- n_rep:

  Number of identity assignments.

- n:

  Background points per replicate.

- target_bandwidth_km:

  Kernel bandwidth, as in
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
  (0 = records per cell).

- confident:

  Lowest level kept in the confident-only scenario: `"medium"` (a full
  first name or two surnames; default) or `"full"` (names confirmed with
  `known` in
  [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md)).

- resolution:

  Optional
  [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md)
  result of the collector strings of both tables (computed when not
  given).

- seed:

  Seed for the identity draws and the background points.

## Value

An object of class `collector_sensitivity`: `raster` (layers `mean`,
`sd` and `cv` of the scaled density over the replicates, `confident` and
`difference` = confident minus mean), `summary` (the spread over the
cells, the share of probability that moves, the agreement on records),
`effort` (represented recording effort of the full and the confident
set), `records` (per target record: share of replicates in which it is
up-weighted), `backgrounds`, `resolution` and `settings`. See
[`plot_collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_collector_sensitivity.md).

## Details

The presence-weighted observer-oriented background (PW-OOA, Balej et al.
2025;
[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
with `target_observer`) weights the recording effort of each collector
by that collector's share of the records of the species. It therefore
depends on which records belong to the same person, which
[`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md)
can establish only in part. Instead of treating one resolution as
correct, `collector_sensitivity()` draws `n_rep` plausible identity
assignments and reports how much the background design varies across
them:

- **Replicates.** Strings resolved to one cluster keep it; a string that
  fits several clusters (`ambiguous`) is assigned to one of its
  candidates at random; a surname alone to one of the clusters of that
  surname or to a person of its own; initials alone, to a person of
  their own. The draws are uniform (a preENM default, not from the
  literature): the levels are categories, not calibrated probabilities,
  so weighting a record by its level would be a sensitivity rule
  disguised as a correction.

- **Density spread.** In each replicate the observer-weighted density of
  the target records is computed at every cell (as in
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md))
  and scaled to sum 1; per cell, its standard deviation and coefficient
  of variation over the replicates, and the share of the background
  probability that moves between replicates.

- **Records up- and down-weighted.** A target record is up-weighted when
  its collector's weight gives it more than an even share of the density
  (1 / number of records), down-weighted otherwise; the agreement is the
  share of target records classified alike in every replicate.

- **Confident only.** One further scenario keeps only the records whose
  principal collector reached `confident` (default `"medium"`): how much
  the represented recording effort differs from the full set (records,
  collectors, records per collector, single-record collectors) and how
  far its background moves. Dropping unresolved names is not neutral:
  attribution was worst where collectors contributed few specimens
  (Arino et al. 2025), so the confident set represents prolific
  collectors more. The default, `"medium"`, keeps names with a full
  first name or two surnames, the rule of Schmidt et al. (2025);
  `"full"` keeps only the names confirmed in `known` of
  [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md).

- `backgrounds`: the background points of each replicate and of the
  confident scenario, drawn by
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
  with the same seed, so that they differ only through the identities.

**What this is not.** No published study compares confident-only
filtering, confidence weighting and ordinary assignment of resolved
names in PW-OOA or TGOB+; this function reports sensitivity, it does not
correct a known bias. The unresolved share is a limit on any correction
based on collectors, not a detail. Identity beyond string clustering
needs biographical context (Groom et al. 2022) and infrastructure such
as Bionomia; no external authority file is consulted.

**Status and what to vary.** A preENM sensitivity analysis of the
established PW-OOA (Balej et al. 2025). Vary `n_rep`,
`target_bandwidth_km` and `confident`.

## References

Balej, P., Moudry, V., Prajzlerova, D., Gabor, L., Sillero, N.,
Rocchini, D., Simova, P. (2025) Species-observer link and kernel density
estimation of background points allow for sampling bias correction in
bird species distribution models. *Ecography* 2025, e08202.
[doi:10.1002/ecog.08202](https://doi.org/10.1002/ecog.08202)

Arino, A.H., Alvarez Fidalgo, P., Amezcua, A., et al. (2025) Untangling
attribution in biodiversity data records. *Biodiversity Information
Science and Standards* 9, e183199.
[doi:10.3897/biss.9.183199](https://doi.org/10.3897/biss.9.183199)

Groom, Q., Brauchler, C., Cubey, R., et al. (2022) The disambiguation of
people names in biological collections. *Biodiversity Data Journal* 10,
e86089.
[doi:10.3897/BDJ.10.e86089](https://doi.org/10.3897/BDJ.10.e86089)

Schmidt, R.J., Saban, K.E., Struwe, L., Davis, C.C. (2025) The collector
practices that shape spatial, temporal, and taxonomic bias in herbaria.
*New Phytologist* 251, 830-841.
[doi:10.1111/nph.70297](https://doi.org/10.1111/nph.70297)

## See also

[`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md),
[`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md),
[`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1, n_presence = 60)
set.seed(1)
who <- c("Smith, A.", "A. Smith", "Alan Smith", "Anne Smith", "Jones B.",
         "Smith", "B. Jones")
pres <- data.frame(sim$presence, recordedBy = sample(who, 60, TRUE))
tg <- data.frame(lon = runif(400, 14, 24), lat = runif(400, 49, 55),
                 recordedBy = sample(who, 400, TRUE))
cs <- collector_sensitivity(pres, tg, sim$env[[1]], n_rep = 5, n = 500)
cs
#> Collector sensitivity of the observer-weighted background: 5 identity assignment(s)
#> 
#> IN SHORT
#> - 3 collector string(s) (44% of the target records) could be more than one
#>   person. Across the assignments, 3% of the background probability moves
#>   between replicates; the median coefficient of variation of a cell's
#>   density is 0.06 (0% of cells above 0.25).
#> - 26% of the target records are up- or down-weighted alike in every
#>   replicate.
#> - Keeping only medium or better names keeps 30% of the target records and 2
#>   of 4 collectors; records per collector 100 -> 60.5, single-record
#>   collectors 0% -> 0%; 69% of the background probability moves. Dropping
#>   unresolved names is not neutral: it changes which collectors represent
#>   the effort.
#> - No study has compared confident-only filtering, confidence weighting and
#>   ordinary assignment in PW-OOA or TGOB+: this is a sensitivity analysis,
#>   not a correction of a known bias. The unresolved share limits any
#>   correction based on collectors.
#> 
#>               set target_records collectors records_per_collector
#>       all records            400          4                 100.0
#>  medium or better            121          2                  60.5
#>  single_record_collectors share_of_records
#>                         0            1.000
#>                         0            0.302
#> 
#> Replicates: ambiguous strings assigned uniformly to one of their candidates
#> (a preENM default). Moves = half the summed absolute difference of the scaled
#> densities, averaged over pairs of replicates; up-weighted = more than an even
#> share of the density. The 0.25 limit of the coefficient of variation is a
#> preENM default, not from the literature. Layers in x$raster, background
#> points in x$backgrounds.
#> 
#> A preENM sensitivity analysis: how much the result depends on the identity
#> of the collectors. The others are listed in ?sensitivity_analyses.
plot_collector_sensitivity(cs)
```
