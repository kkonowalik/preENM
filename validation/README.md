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

## Everything at once, on a computer with the modelling programs

`R CMD check` skips tests of programs that are not installed and examples marked
as slow. After an update of preENM, R or the programs, run

```
Rscript validation/run_all.R tests
Rscript validation/run_all.R examples
Rscript validation/run_programs.R
```

The first two run all tests and all examples and list the exported functions that
were really executed. The third fits models with sdm, flexsdm and Hmsc from
preENM's data design and reads the predictions back; for Hmsc the maps are
compared with the known truth. Results go to `dev/run_all/` (not kept in git).

## Simulation studies and what they showed

| Script | Review item | Question | Result (see `results/`) |
|---|---|---|---|
| `validate_m.R` | R11; E1 (review 2) | Does the linking-distance M recover known accessible areas under even, uneven and sparse sampling, and does recording effort help? | Without effort: separates a population 400 km away in every run; joins two populations 50 km apart in every run; keeps two populations 120 km apart (beyond reach for the simulated disperser) apart in 100% / 90% / 60% of runs as sampling goes from even to uneven to sparse. L follows the spacing of the records, not dispersal. With `effort` and the gap recorded: 100% in all three; with the gap not recorded: unchanged (as intended). Costs: a recorded 50 km gap that dispersal crosses is split unless `effort_min_km` is set above the distance between records across it (80 km here restores 100% / 95% / 70%); a population recorded rarely per unit of effort can show false gaps within itself (70% correct with only the populations recorded and uneven sampling). The M polygon can join clusters that L separates, because the closing of `"delaunay"` bridges records up to about 2L apart. |
| `validate_thinning.R` | R15, R17 | Does environmental thinning keep the niche better than geographic thinning and random removal to the same number of records? | Four scenarios (smooth or rugged landscape; recording bias in one corner or in part of the environment). Environmental thinning always keeps the records holding the minimum and maximum of each variable (by design); geographic thinning loses 7-12% of them in a smooth landscape and 25% in a rugged one, random removal 65-75%. Always better than random removal (niche coverage +0.05 to +0.12, rare combinations +0.16 to +0.52, geographic coverage +0.18 to +0.25). Close to geographic thinning on the other measures: niche coverage +0.00 to +0.03, rare combinations -0.01 to +0.07, geographic coverage -0.01 to -0.04. `protect_rare = 0.05` keeps the most rare combinations when the bias is environmental in a smooth landscape (0.98 vs 0.86 and 0.79) and changes little otherwise. With 10 replicates, differences of 0.02-0.03 are within noise. |
| `validate_defaults.R` | version 2.92.0 | Are the area-weighted uniform background and the default flag of `niche_truncation()` the better choices? | Background: where records arise per unit of area, the area-weighted background lowers the error of GLM and Maxent on wide and global rasters (RMSE of log density 0.34 to 0.22 and 0.32 to 0.22 on the wide raster; predicted change of the suitable area 3.4 to 1.8 percentage points off), also mostly for species recorded thoroughly and kept once per cell; no real difference on a raster of 6 degrees of latitude; equal cells are better only if records are drawn per cell whatever its area. Null points: a 5% test on records at random over the land raised 39-43% false alarms with equal cells and 3% with area weighting on wide and global rasters (2% for both on the regional one). Truncation: the flag `edge_* >= 1` has a balanced accuracy of 69%, the strict verdict "truncated" 56%, so the flag stays; it finds 41% of the truncated ends. A cut-off of 0.5 finds 67% but flags 84% of the ends of a variable without influence (49% at 1). |
| `validate_mop.R` | R37 | How robust are MOP and ExDet to a clustered reference sample? | MOP distances nearly double and the maps correlate at 0.79 when the reference is clustered; ExDet novelty agrees in 98% of cells. Use an even sample of M as the reference. |
| `validate_inputs.R` | R66 | Do the main functions stop early, with a message that says what to correct, on wrong inputs? | All cases tested give a clear message, or run and return an empty or zero result where that is a valid answer. |

## Reproducibility (R64)

Every function that draws random numbers takes a `seed` (default `1` or
`NULL` as documented) and restores the caller's random state afterwards
(`with_seed()`), so results do not depend on what ran before. 

## Provenance of downloaded data (R65)

Every download function appends a row per file to `preENM_sources.csv`
in its folder: file, source, version, address, retrieval time (UTC),
preENM version and a note (e.g. the extent read). Cite the data from it.
