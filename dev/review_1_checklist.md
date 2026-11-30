# Review 1 (ChatGPT, November 2026): checklist

Every point of the review, numbered. Verdicts were checked against the code
and, where possible, the original sources. Status: `todo`, `done`,
`decide` (needs the maintainer's decision), `no` (not adopted, with reason).

Verdicts: **Agree**, **Partly done** (preENM already does part of it),
**Already done**, **Disagree** (the review is mistaken; evidence given).

## A. Positioning and documentation principles

| # | Review § | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|---|
| R1 | 2 | Do not claim to be first; compare functionality systematically with ENMeval, kuenm, ENMTools, ENMTML, biomod2, Wallace | Agree | Comparison table (README and paper) | 6 | draft in `dev/package_comparison.md`, to verify |
| R2 | 9.1 | Do not market as data cleaning; widen title | Already done | 2.43.1 | – | done |
| R3 | 9.2 | Same transparency structure for every function (problem, principle, assumptions, limitations, parameters, sensitivity, references) | Agree, lighter form | Audit table `dev/function_audit.md` done; filling its gaps (23 references, 38 limits, 13 what-to-vary) is R71 | 1 | done |
| R4 | 9.3 | Classify methods as established / adapted / new | Agree | Column in the audit table, a line in each help page | 1 | done |
| R5 | 9.4 | Every function usable on its own | Already done | Keep | – | done |
| R6 | – | Replace "rule of thumb" by "preENM default, not from the literature" (maintainer) | Agree | All printouts, help pages, README, CLAUDE.md | 1 | done |

## B. Methods

### Accessible area (§3.1)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R7 | L is a spatial connectivity threshold from the records, not a dispersal distance | Agree | Wording in docs and printout | 1 | done |
| R8 | L depends on sampling effort; test by removing records from well-sampled regions | Agree | Stability of L under subsampling of the records | 3 | done |
| R9 | Search interval 100-600 km not universal; show stability across thinning grains and search intervals | Agree | Report L across intervals and thinning grains | 3 | done |
| R10 | Delaunay geometry can join populations across unsuitable land; present M methods as alternative hypotheses, not a hierarchy | Agree | README calls simulation "conceptually closest": reword | 1 | done |
| R11 | Validate the linking-distance M with simulated ranges (known barriers, sampling) | Agree | Validation suite | 5 | done (2.47.0) |
| R12 | `auto_link()` returns NA with < 3 links and `m_linking()` silently uses the upper bound as L | Agree (confirmed, `R/m_area.R` ~l. 565) | Stop by default with an explanation; explicit `fallback` option; mark L as a fallback in result and printout | 1 | done |

### Environmental thinning (§3.2)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R13 | PCA at 95% may drop low-variance but relevant variables; compare raw, standardised, PCA 90/95/99%, user set | Partly done (`axes = "raw"`, `pc_cumvar`) | Document; optional comparison in `bias_sensitivity()` | 3 | done |
| R14 | Bin width depends on `radius_km`, resolution and local heterogeneity (lowland vs mountains) | Agree | Report bin width per region/record; document | 3 | done |
| R15 | Min/max and PC-pair hulls do not guarantee rare multivariate combinations | Agree, to test | Test; option to protect low-density cells in full PC space | 5 | done (2.47.0) |
| R16 | Say "retains observed environmental coverage", not "preserves the niche" | Agree | Wording | 1 | done |
| R17 | Simulation comparison with geographic thinning, clustering, random removal | Partly done (`bias_sensitivity()` compares with random removal) | Validation suite | 5 | done (2.47.0) |

### Climate indices (§3.3)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R18 | VPD is a climatological approximation (Tmin as dew point), not monthly mean of daily VPD | Agree | Wording | 1 | done |
| R19 | Hargreaves-Samani PET/CMD is not Penman-Monteith | Agree | Wording | 1 | done |
| R20 | BIO15 uses SD(P+1)/mean(P+1); "conventional" is SD(P)/mean(P) | **Disagree.** O'Donnell & Ignizio (2012, eq. 16) define BIO15 = SD(P) / (1 + mean P) x 100; SD(P+1) = SD(P), so preENM's formula is identical. Plain SD/mean is undefined in hyper-arid cells | Show the eq. 16 form in docs; known-answer test against it | 1 | done |
| R21 | Kira's coldness index should be positive | **Probably disagree.** Kira's index is conventionally negative (limit of evergreen broad-leaved forest about -10); preENM docs already state the sign | Verified: Kira (1991, Fig. 6) defines CI = -sum(5 - t); kept, documented, tested | 1 | done |
| R22 | Synchronicity: ties and switching months; offer a continuous alternative from the whole monthly cycles | Agree (already flagged) | Phase difference of the first annual harmonics of T and P: continuous, no ties | 3 | done |
| R23 | Smooth seasonal indices are own constructions; validate; maybe a short paper | Partly done (labelled as own) | Paper is the maintainer's choice | – | decide |

### Background and sampling bias (§3.4)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R24 | Distinguish geographic availability, effort, environmental representation and the model's reference distribution; envstrat is not "better" | Agree | Docs (section 8 and `sample_background()`) | 1 | done |
| R25 | Target group must share the focal species' observation process; diagnostic comparing spatial and temporal coverage | Agree | Diagnostic of focal vs target group (space, years, basis of record) | 3 | done |
| R26 | `background_sufficiency()` measures environmental coverage, not model convergence | Agree | Printout and docs | 1 | done |

### Niche truncation (§3.5)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R27 | 5% edge is a screening choice: test 1, 2.5, 5, 10% and report stability | Agree (only one `edge` now) | Accept several edges, report stability | 3 | done |
| R28 | Separate evidence for truncation from undersampled environmental boundaries | Partly done (sampling bias mentioned) | Use recording effort near the edge where available | 4 | done |
| R29 | Nested models can remove real limits under local adaptation, ploidy, ecotypes | Agree | Warning in `truncation_remedy()` docs and printout | 1 | done |
| R30 | Compare whole-range and regional models against independent records | Agree | Documented recipe with existing evaluation tools | 6 | done (2.47.0) |

### Predictor selection (§3.6)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R31 | Exhaustive subset search explodes; screen first, then search; heuristics for large sets | Partly done (pairwise screening, then compatible subsets only; `max_subsets`) | Document limits; greedy fallback above `max_subsets` | 4 | done |
| R32 | Sets pass collinearity criteria; they are not "independent" | Agree | Wording check | 1 | done |
| R33 | Document VIF variants (raw, rank, per region, across periods) | Agree | Docs | 1 | done |
| R34 | Gradient stability is a property of the data, not of the species' response | Agree | Docs | 1 | done |
| R35 | Ecological reasoning before statistical optimisation | Already done (final choice left to the user) | Reinforce in printout | 1 | done (help; the printout already says "on ecological grounds") |

### Extrapolation (§3.7)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R36 | Distinguish environmental novelty, model disagreement, statistical and ecological uncertainty | Agree | Consistent terms across extrapolation, ensemble, partition docs | 1 | done |
| R37 | MOP robustness to a clustered reference sample | Agree, to test | Validation suite | 5 | done (2.47.0) |

### Evaluation and selection (§3.8)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R38 | Classify evaluation data (presence-absence survey, presence-background, pseudo-absence, independent presence-only) and flag metrics accordingly | Agree | `data_type` in `evaluate_models()`/`evaluate_cv()`; warnings per metric | 2 | done |
| R39 | MAEbal does not make background into absences | Agree | Docs | 1 | done |
| R40 | Default AUC + MAE; prefer AUC + Boyce for presence-background | **Decided:** keep AUC + MAE (Konowalik & Nosol 2021); other pairs remain options | Documented in v2.43.3 | 2 | done |
| R41 | Easy to inspect the ranking without compromise distance | Agree | Check output; add if missing | 2 | done |
| R42 | Bootstrap resamples points independently; spatial clustering needs a block bootstrap | Agree (confirmed: stratified point bootstrap, `R/evaluate.R` ~l. 232) | Block bootstrap option; warning when clustered | 2 | done |
| R43 | AUC >= 0.8, TSS >= 0.6 are conventions, applied automatically by `select_models()` | **Decided:** keep AUC >= 0.8, TSS >= 0.6 as default, changeable with `min_metrics` | Labelled as conventions in help and printout (v2.43.3) | 2 | done |

### Cross-validation (§3.9)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R44 | Block size from predictors' autocorrelation only; also occurrences/residuals and the intended transfer distance | Agree | `suggest_block_size()` reports all three when given | 2 | done |
| R45 | Leave-one-region-out, lineage-out, temporal, buffered CV, repeated block placement | Agree (spatial and environmental folds exist) | New fold designs | 4 | done |
| R46 | `cv_sensitivity()`: how evaluation changes with the CV design | Agree | Compares `evaluate_cv()` results from the user's runs | 4 | done |

### Ensembles, thresholds, range metrics (§3.10-3.11)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R47 | Call the SD "model disagreement", not uncertainty | Agree | Wording | 1 | done |
| R48 | Explain PCAm mathematically; diagnostic of PCA and retained models | Agree | Docs and plot | 3 | done |
| R49 | Compare median, mean, PCAm, weighted ensembles (maps, range, validation) | Agree | Ensemble sensitivity function | 3 | done |
| R50 | Separate IUCN-compatible metrics from general ones; grid locations are a proxy, not IUCN locations | Partly done | Wording | 1 | done |
| R51 | AOO grid-origin sensitivity | **Already done** (grid shifted, smallest count kept) | Document clearly | 1 | done |

### Null models (§3.12)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R52 | State the null hypothesis of each test | Agree | Docs and printout | 1 | done |
| R53 | Uniform random points are an inadequate null for biased GBIF records | **Already done** (`null_model_test(weight = effort)`) | Document | 1 | done |
| R54 | More nulls: distance to training points (Hijmans 2012), cluster-preserving nulls | Partly done (`spatial_sorting_bias()`) | Geographic-distance null comparison | 4 | done |

### Fossil validation (§3.13)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R55 | Propagate age uncertainty with weights over the calibrated interval | Partly done (mean over spanned slices, equal weights) | Weights from the calibrated age distribution | 3 | done |
| R56 | Fossil identification, spatial and preservation uncertainty; circularity with palaeoclimate models | Agree | Docs | 1 | done |

## C. New tools (§4)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R57 | `assess_enm_data()`: one diagnostic report, no single score | Agree | Collects existing results | 4 | done |
| R58 | Spatial sampling-bias diagnostics at several grains | Partly done | Multi-grain clustering index | 4 | done |
| R59 | General `environmental_coverage()` | Partly done (`niche_coverage()`, `m_availability()`, `background_sufficiency()`) | Prefer linking existing functions over a new one | 4 | decide |
| R60 | Coordinate uncertainty vs raster resolution | Partly done (`uncertainty_environment()`) | Docs | 1 | done |
| R61 | Predictors vs spatial structure: lat/lon, spatial eigenvectors | Partly done (`random_variables(method = "field")` is spatially structured) | Add lat/lon comparison | 4 | done |
| R62 | Stability of variable importance across algorithms, folds, regions (from importance tables) | Agree | New function taking importance tables | 4 | done |

## D. Software and dissemination (§6-§10)

| # | Point | Verdict | Action | Batch | Status |
|---|---|---|---|---|---|
| R63 | Four test levels; numerical and simulation validation | Partly done (known-answer unit tests) | Validation suite outside CRAN checks | 5 | done (2.47.0) |
| R64 | Seeds and reproducibility in every stochastic function | Agree | Audit | 5 | done (2.47.0) |
| R65 | Record data-source versions; offline use | Partly done (files kept, local paths accepted) | Version metadata in downloads | 5 | done (2.47.0) |
| R66 | Input validation everywhere (CRS, units, alignment, empty data) | Partly done | Audit | 5 | done (2.47.0) |
| R67 | Resampling: continuous vs categorical; soil depth | Partly done (soil layers continuous only) | Docs | 1 | done |
| R68 | pkgdown website, vignettes, one complete worked example | Agree | – | 6 | decide |
| R69 | CRAN, Zenodo DOI, benchmark datasets, software paper with 3-4 demonstrations | Maintainer's decision | – | 6 | decide |
| R71 | Fill the gaps found by the audit (references, assumptions/limits, what to vary, status line) | Agree | Help pages | 1b | done |
| R70 | Function tracking table (method, reference, assumptions, test data, status) | Agree | Same file as R3/R4 | 1 | done |

## Batches

1. Correctness and wording: R3, R4, R6, R7, R10, R12, R16, R18-R21, R24, R26, R29, R32-R36, R39, R47, R50-R53, R56, R60, R67, R70.
2. Evaluation statistics: R38, R40-R44.
3. Sensitivity extensions: R8, R9, R13, R14, R22, R25, R27, R48, R49, R55.
4. New diagnostics: R28, R31, R45, R46, R54, R57-R59, R61, R62.
5. Validation suite and robustness: R11, R15, R17, R37, R63-R66.
6. Documentation and dissemination: R1, R30, R68, R69.
