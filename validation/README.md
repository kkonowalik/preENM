# Validation of preENM

preENM is tested at four levels. The first two run in every `R CMD check`;
the last two are scripts in this folder. They are not part of the package
build and are rerun by hand when the methods change.

| Level | What it establishes | Where |
|---|---|---|
| Unit tests | each function gives the known answer in a case where it is known in advance (e.g. BIO15 by eq. 16 of O'Donnell & Ignizio 2012, Kira's indices by Kira 1991, TWI on an inclined plane, Lin's CCC by hand) | `tests/testthat/` |
| Integration tests | functions work together on simulated data (`simulate_enm_data()`), outputs feed the next step | `tests/testthat/` |
| Numerical validation | results agree with published equations and independent implementations | unit tests marked "known answer", "published", "hand computation" |
| Simulation studies | methods behave as intended under known ecological scenarios, and how they fail | `validation/*.R`, results in `validation/results/` |

Run a study from the package root, e.g. `Rscript validation/validate_m.R`;
the result is written to `validation/results/<name>.md`.

## Simulation studies and what they showed

| Script | Review item | Question | Result (see `results/`) |
|---|---|---|---|
| `validate_m.R` | R11 | Does the linking-distance M recover known accessible areas under even, uneven and sparse sampling? | Separates a population 400 km away in every run. Joins two populations 50 km apart in every run. Keeps two populations 120 km apart (beyond reach for the simulated disperser) apart in 100% / 90% / 60% of runs as sampling goes from even to uneven to sparse. L follows the spacing of the records, not dispersal; the overlap with the true area is 0.84-0.92 when populations are close and about 0.6 when they are not. |
| `validate_thinning.R` | R15, R17 | Does environmental thinning keep the niche better than geographic thinning and random removal to the same number of records? | Better than random removal on niche coverage (0.60 vs 0.53), rare combinations (0.60 vs 0.41) and geographic coverage (0.82 vs 0.63); close to geographic thinning (0.58, 0.58, 0.85). `protect_rare = 0.05` raises the share of rare combinations kept to 0.63. |
| `validate_mop.R` | R37 | How robust are MOP and ExDet to a clustered reference sample? | MOP distances nearly double and the maps correlate at 0.79 when the reference is clustered; ExDet novelty agrees in 98% of cells. Use an even sample of M as the reference. |
| `validate_inputs.R` | R66 | Do the main functions stop early, with a message that says what to correct, on wrong inputs? | All cases tested give a clear message, or run and return an empty or zero result where that is a valid answer. |

## Reproducibility (R64)

Every function that draws random numbers takes a `seed` (default `1` or
`NULL` as documented) and restores the caller's random state afterwards
(`with_seed()`), so results do not depend on what ran before. The audit
in review 1 added seeds to `prediction_overlap()`, `response_check()`,
`select_variables()` and `range_metrics()`.

## Provenance of downloaded data (R65)

Every download function appends a row per file to `preENM_sources.csv`
in its folder: file, source, version, address, retrieval time (UTC),
preENM version and a note (e.g. the extent read). Cite the data from it.
