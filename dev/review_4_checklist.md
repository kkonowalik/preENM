# Review 4 (Claude, preENM 2.53.0): what was checked and what was done

Source: `preENM_review_v253.md`, a static review (the code was parsed, not
run). It found no defect and made one request and two suggestions.

| Item | Point | Check | Status |
|---|---|---|---|
| R4.1 | Run `R CMD check --as-cran` with the `\donttest{}` examples, which the review could not execute | Run with `_R_CHECK_DONTTEST_EXAMPLES_=true` and `--run-donttest`: all examples run; one guarded example (`filter_report`, 12 s) is reported as slow, which is allowed inside `\donttest{}`. Other notes as usual in this container (locale, clock, missing geodata, blocked Geofabrik URL, new submission) | done |
| R4.2 | `delimit_m()` has 38 arguments; group the method-specific ones into lists (`linking`, `adaptive`, `regions`, `effort`, `closing`), as `simulation = list()` already does, keeping the flat names for compatibility | Confirmed (38). A comfort change, not a correctness one; best done before CRAN, since afterwards it needs a deprecation cycle | decide |
| R4.3 | The Description field has 879 words; CRAN expects a paragraph | Confirmed. A shorter draft is below; the detail is already in the package help and on the website. The rule in CLAUDE.md to extend the Description with each feature would then change to "keep it to one paragraph" | decide |
| R4.4 | README split and website (review 2 A4, review 1 R68) | pkgdown site (Bootswatch Spacelab) with nine workflow articles, a sensitivity article and a runnable "Get started" vignette; README shortened to the home page | in progress |

Standing decisions, unchanged: R23 (paper on the seasonal indices), R59
(no `environmental_coverage()`), R69 (CRAN, Zenodo, software paper).

## Draft of a short Description (R4.3)

Tools for the steps around fitting ecological niche models and species
distribution models (ENM/SDM) with any software; the package never fits a
model itself. Before modelling: rule-based cleaning and name matching of
occurrence records, delimitation of the accessible area (M), climate,
terrain and soil predictors, selection of predictors across periods and
regions, thinning and background designs that correct sampling bias, and
checks of niche truncation, grain and extrapolation. After modelling:
evaluation and multi-criteria selection of models from their predictions
(Konowalik and Nosol (2021) <doi:10.1038/s41598-020-80062-1>), spatial,
environmental and temporal validation, ensembles, thresholds, range
metrics, the partitioning of projection uncertainty and niche comparison.
Most steps can be repeated under alternative choices to show how much the
result depends on them.
