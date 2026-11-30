# preENM and related R packages: a draft comparison (review item R1)

**Status: draft for the maintainer to verify.** Written from the papers
below and general knowledge of the packages, not from running their current
versions. Every cell for another package must be checked against its
current documentation before it goes into the README or a paper; cells
marked "?" are uncertain. The purpose is to state what preENM adds, not to
claim it is first.

The main difference is one of design: ENMeval, kuenm, ENMTools, ENMTML,
biomod2 and Wallace fit models (Maxent and others); preENM never does. It
prepares data for, and evaluates the output of, any of them, so it is
complementary to them rather than an alternative.

Legend: **yes** = a dedicated function or module; **partly** = possible
with a related function or a fixed option; **no** = not offered; **?** =
to check.

## Before modelling

| Step | preENM | ENMeval 2 | kuenm | ENMTools | ENMTML | biomod2 4 | Wallace 2 |
|---|---|---|---|---|---|---|---|
| Fits models | **no, by design** | yes (maxnet, Maxent, BIOCLIM, user-defined) | yes (Maxent) | yes (GLM, GAM, Maxent, BIOCLIM, Domain, RF, ...) | yes (many) | yes (many) | yes (via ENMeval) |
| Occurrence download | partly (GBIF effort, Neotoma) | no | no | no | no | no | yes (GBIF and others) |
| Rule-based cleaning of records (grid data, precision, settlements, sea, outliers), name matching | yes | no | no | partly (duplicates per cell) | no | no | partly (spatial thinning, manual removal) |
| Coordinate uncertainty against the predictors | yes | no | no | no | no | no | no |
| Accessible area (M) | yes (data-derived linking distance, adaptive buffers, simulated dispersal, stability, minimal extent) | no (user supplies background) | no ? | no | yes (buffer, ecoregion masks, user) | no | yes (bounding box, convex hull, point buffers, user) |
| Niche truncation by M and remedies | yes | no | no | no | no | no | no |
| Derived climate, terrain and soil predictors; downloads | yes | no | no | no | no | no | partly (WorldClim and others downloaded) |
| Variable selection | yes (uncorrelated in every period/scenario/region, ranked by transferability; random-variable tests) | no | partly (combinations of variable sets as candidates) | partly (correlation tables) | partly (PCA of predictors) | no | no |
| Thinning | yes (environmental, with protected extremes; one per cell) | no | no | partly (one per cell) | yes (distance, cell size, Moran's I based) | no | yes (spThin) |
| Background / pseudo-absence design | yes (uniform, environmental, effort, target group, aggregation; sufficiency check) | no | no | partly | yes (several strategies) | yes (random, SRE, disk, user) | partly (sample within extent) |
| Sensitivity of the data design (thinning, background, grain) | yes | no | no | no | no | no | no |

## After modelling

| Step | preENM | ENMeval 2 | kuenm | ENMTools | ENMTML | biomod2 4 | Wallace 2 |
|---|---|---|---|---|---|---|---|
| Cross-validation partitions | yes (spatial blocks, environmental, groups, temporal, buffered, shifted; sensitivity to the design; geographic-distance null) | yes (block, checkerboard, jackknife, random, user) | partly (random split) | partly | yes (bootstrap, k-fold, band, checkerboard) | yes (random, k-fold, block, stratified, environmental, user) | yes (via ENMeval) |
| Evaluation metrics | yes (any metrics; AUC + MAE Pareto front, bootstrap) | yes (AUC, AUCdiff, omission rates, Boyce, AICc) | yes (partial ROC, omission, AICc) | yes (AUC and others) | yes (several) | yes (ROC, TSS, Kappa, Boyce and others) | yes (via ENMeval) |
| Null models of evaluation | partly (geographic null; random variables) | yes (ENMnulls) | no ? | yes (identity, background, rangebreak tests) | no | no | no ? |
| Calibration, response plausibility, importance stability | yes | no | no | partly (response plots) | no | partly (response curves, importance) | partly (response curves) |
| Ensembles | yes (weights, PCA-median members; takes predictions) | no | no | no | yes (mean, weighted, superior, PCA) | yes (mean, weighted mean, committee averaging, median, CV) | no |
| Extrapolation (MESS, MOP, ExDet) | yes | yes (MESS) | yes (MOP) | no ? | no ? | no ? | yes (MESS) |
| Niche coverage of a regional model, niche overlap | yes | no | no | yes (overlap, similarity tests) | no | no | no |
| Range metrics, change between scenarios | yes | no | no | no | partly | yes (range size change) | no |
| Fossil (temporal) validation, radiocarbon calibration | yes | no | no | no | no | no | no |
| One assessment report | yes | partly (results tables) | partly | no | no | no | yes (reproducible R Markdown) |

## What preENM adds, in short

The steps where preENM has no counterpart in these packages (to confirm):
the data-derived accessible area with its stability, the niche truncation
diagnosis and remedies, predictor selection across periods and regions,
environmental thinning that keeps the niche limits, the sensitivity of the
data design, niche coverage of regional models, fossil validation with
calibrated ages, and the assessment report. Everything after modelling
works with the output of any of the packages above.

## References (checked against Crossref)

- Andrade, A. F. A. de, Velazco, S. J. E., & De Marco Junior, P. (2020)
  ENMTML: An R package for a straightforward construction of complex
  ecological niche models. *Environmental Modelling & Software* 125,
  104615. doi:10.1016/j.envsoft.2019.104615
- Cobos, M. E., Peterson, A. T., Barve, N., & Osorio-Olvera, L. (2019)
  kuenm: an R package for detailed development of ecological niche models
  using Maxent. *PeerJ* 7, e6281. doi:10.7717/peerj.6281
- Kass, J. M., Vilela, B., Aiello-Lammens, M. E., et al. (2018) Wallace: A
  flexible platform for reproducible modeling of species niches and
  distributions built for community expansion. *Methods in Ecology and
  Evolution* 9, 1151-1156. doi:10.1111/2041-210X.12945
- Kass, J. M., Muscarella, R., Galante, P. J., et al. (2021) ENMeval 2.0:
  Redesigned for customizable and reproducible modeling of species' niches
  and distributions. *Methods in Ecology and Evolution* 12, 1602-1608.
  doi:10.1111/2041-210X.13628
- Kass, J. M., Pinilla-Buitrago, G. E., Paz, A., et al. (2023) wallace 2: a
  shiny app for modeling species niches and distributions redesigned to
  facilitate expansion via module contributions. *Ecography* 2023,
  e06547. doi:10.1111/ecog.06547
- Thuiller, W., Lafourcade, B., Engler, R., & Araujo, M. B. (2009) BIOMOD -
  a platform for ensemble forecasting of species distributions.
  *Ecography* 32, 369-373. doi:10.1111/j.1600-0587.2008.05742.x
- Warren, D. L., Matzke, N. J., Cardillo, M., et al. (2021) ENMTools 1.0:
  an R package for comparative ecological biogeography. *Ecography* 44,
  504-511. doi:10.1111/ecog.05485
