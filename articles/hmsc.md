# Joint species distribution models with Hmsc

A joint species distribution model (JSDM) fits one model for several
species at once. Each species still responds to the predictors, as in an
ordinary species distribution model (SDM). What the predictors leave
unexplained is shared between species, and the model estimates which
species occur together more, or less, often than their environments
explain. Hmsc (Hierarchical Modelling of Species Communities; Ovaskainen
et al. 2017, *Ecology Letters* 20, 561-576; Tikhonov et al. 2020,
*Methods in Ecology and Evolution* 11, 442-447) is the most widely used
R package for this.

preENM fits no model, Hmsc included. It prepares what Hmsc needs and
judges what Hmsc predicts:

| Step | preENM | Hmsc |
|----|----|----|
| Records of several species, from one or more downloads | [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md): only the cells with a complete inventory, so that a 0 means “looked for and not found” | `Y` |
| Predictors and spatial coordinates | [`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md): values at the sites, coordinates in km, a spatial random level | `XData`, `XFormula`, `studyDesign`, `ranLevels` |
| Folds | [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md) and the other fold designs, through `to_hmsc(folds = )` | `computePredictedValues(partition = )` |
| Fitting | — | [`Hmsc()`](https://rdrr.io/pkg/Hmsc/man/Hmsc.html), [`sampleMcmc()`](https://rdrr.io/pkg/Hmsc/man/sampleMcmc.html) |
| Maps | [`hmsc_grid()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md), [`hmsc_maps()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md) | [`prepareGradient()`](https://rdrr.io/pkg/Hmsc/man/prepareGradient.html), [`predict()`](https://rdrr.io/r/stats/predict.html) |
| Evaluation, ensembles, thresholds, projections | [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md), [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md), [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md), [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md), … | — |
| Hindcasts against fossil pollen | `temporal_validation(types = )`, [`combine_taxa()`](https://kkonowalik.github.io/preENM/reference/combine_taxa.md) | — |

## What a joint model adds

**Borrowing strength.** In Hmsc the species share a few “latent
factors”: unobserved variables that each species responds to in its own
way. A species with few records borrows information from the others
through them, which is why joint models can help rare species
(Ovaskainen & Soininen 2011, *Ecology* 92, 289-295).

**Residual associations.** From the latent factors the model estimates a
matrix of residual correlations between species: positive where two
species occur together more often than their environments explain,
negative where less. These are often read as signs of interactions, but
they also come from shared responses to conditions the predictors miss,
shared history and dispersal, how the sites were chosen and the grain.
Read them as associations, not interactions (Zurell et al. 2018,
*Ecography* 41, 1812-1819; Blanchet et al. 2020, *Ecology Letters* 23,
1050-1063; Poggiato et al. 2021, *Trends in Ecology & Evolution* 36,
391-401).

**A spatial random level.** Hmsc can add, for every species, a smooth
surface over space for what the predictors leave unexplained: dispersal
limitation, history, land use, unmeasured soils, uneven recording. It is
estimated through the shared latent factors as well. It usually improves
predictions of the present, and needs care in projections
([below](#projections-with-a-spatial-random-level)).

**Do joint models predict better?** Not as a rule. Across 33 models and
9 datasets, joint models were not consistently better than
single-species ones at predicting species distributions (Norberg et
al. 2019, *Ecological Monographs* 89, e01370). For twelve Mediterranean
trees, Romera-Romera et al. (2026, *Journal of Biogeography* 53, e70440)
found joint Hmsc models better than single-species Hmsc models for most
species today, while the difference largely disappeared against fossil
pollen records. Compare the two on your own data, with the same
algorithm and predictors ([below](#maps-and-evaluation-in-preenm)).

## From records to a community matrix

A joint model needs a table with one row per site and one column per
species: 1 where the species was found, 0 where it was looked for and
not found. Occurrence records from GBIF or herbaria give the 1s but not
the 0s: a species missing from a cell may be absent, or nobody looked
for it. Romera-Romera & Nieto-Lugilde (2025, *Ecography* 2025, e07340)
showed how to use such records anyway: keep the cells whose inventory is
complete enough, where a missing species is probably absent.

[`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md)
does this. It reads one or several sources (data frames, CSV files or
GBIF downloads, `.zip` or unzipped), counts a record found in more than
one source once, puts every record in a cell of the predictor grid and
estimates how complete the inventory of each cell is:

``` r

cm <- community_matrix(
  records = c("gbif_conifers.zip", "gbif_oaks.zip", "own_plots.csv"),
  template = env[[1]],                   # the grid of the predictors
  species = c("Abies alba", "Pinus sylvestris", "Quercus ilex",
              "Quercus faginea"),        # the columns of the matrix
  reference = "gbif_all_trees.zip",      # optional: a wider group for completeness
  completeness = "chao2", threshold = 0.75)
cm                                       # IN SHORT: sites kept, species with few presences
plot_community_matrix(cm)                # completeness per cell
plot_community_matrix(cm, type = "threshold")
write_community_matrix(cm, "community")
```

**Completeness.** The sampling unit is a visit: a distinct date of
recording in a cell. With `"chao2"` (the default), completeness is the
number of species recorded in the cell divided by the number estimated
with the bias-corrected Chao2 estimator, from the species seen on only
one or two visits (Chao 1987, *Biometrics* 43, 783-791). This is the
measure of the bdvis package used by Romera-Romera & Nieto-Lugilde
(2025). A cell visited many times in which every species was seen
repeatedly scores near 1; a cell where many species were seen only once
scores low. `"slope"` is one minus the final slope of the species
accumulation curve, the measure of
[`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
(Tessarolo et al. 2021). A cell needs `min_records` records and at least
two visits to be judged at all.

**Which group?** Completeness is estimated from the records of all
species in `records`, and from `reference` when given. A richer group
(all trees, all vascular plants) shows better how well a cell was
searched than the few species you model. Columns are made only for
`species`.

**How complete is complete enough?** Romera-Romera & Nieto-Lugilde
(2025) removed presences from complete community data and fitted Hmsc to
what was left. With half of the presences missing the models still
recovered the species’ niches and distributions, but the residual
associations needed at least 75%. The printout grades your threshold
against these two values, and `cm$sensitivity` and
`plot_community_matrix(cm, type = "threshold")` show how many sites, and
how many presences of the rarest species, each threshold leaves:

![Completeness of the inventory per cell, with the cells kept as sites
outlined](../reference/figures/community_matrix.png)

Completeness of the inventory per cell, with the cells kept as sites
outlined

**Rare species.** Rare species may have few presences in complete cells.
`keep_cells_with` keeps their cells whatever the completeness; the 0s of
the other species there are then not backed by a complete inventory, and
`cm$sites$reason` marks those sites.

**Sites where all species are absent.** `absence_sites` adds sites where
every species is set to 0, e.g. in conditions none of them tolerates, so
that the model learns those conditions too. As all species are absent
there together, such sites make the species look positively associated:
keep them out of any reading of the residual associations.

The matrix (`cm$Y`), the sites (`cm$sites`, with completeness and the
reason each was kept) and the species summary (`cm$species`: presences,
the share of their cells retained, prevalence) are plain tables, usable
with any joint modelling package.

## Hand the matrix to Hmsc

[`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md)
reads the predictor values at the sites (only there, not the whole
rasters), puts the coordinates in km, sets up the spatial random level
and the folds, and returns the arguments of
[`Hmsc::Hmsc()`](https://rdrr.io/pkg/Hmsc/man/Hmsc.html):

``` r

library(Hmsc)
hm <- to_hmsc(cm, env,
              folds = function(s) spatial_folds(s, k = 4, block_size = 100,
                                                coords = c("x", "y"), seed = 1),
              spatial = "nngp", n_neighbours = 10)
hm                                      # what Hmsc will get, and how to call it

m <- do.call(Hmsc, hm$args)
m <- sampleMcmc(m, thin = 10, samples = 250, transient = 2500,
                nChains = 4, nParallel = 4)
```

What the pieces are:

- `hm$Y`: the 0/1 matrix, sites x species. `distr = "probit"` models
  presence and absence.
- `hm$XData` and `hm$XFormula`: the predictor values at the sites and
  the fixed effects, linear by default. A species often peaks at
  intermediate values: give
  e.g. `formula = ~ poly(bio1, 2, raw = TRUE) + poly(bio12, 2, raw = TRUE)`
  for a curved response.
- `hm$studyDesign` and `hm$ranLevels`: the random level `site`. With
  `spatial = "nngp"` it is a nearest-neighbour Gaussian process
  (Tikhonov et al. 2020, *Ecology* 101, e02929), fast enough for
  thousands of sites; `"full"` is exact but slow beyond a few hundred;
  `"none"` has latent factors without spatial structure.
- `hm$sData`: the coordinates of the sites in km. Longitude and latitude
  are projected to an equal-area projection centred on the sites, so
  that distances are in km whatever the latitude.
- `hm$partition`: preENM’s fold of every site.

**The sampler.** Hmsc estimates the model by Markov chain Monte Carlo
(MCMC): a chain of random draws that, after a burn-in, wanders through
the plausible values of every parameter. `transient` is the burn-in,
`samples` the number of draws kept per chain, `thin` keeps every
*thin*-th draw (so the chain runs `transient + samples x thin`
iterations) and `nChains` independent chains are run. Start small to
check that everything works, then increase until the chains agree:

``` r

post <- convertToCodaObject(m)
summary(coda::effectiveSize(post$Beta))       # effective draws: aim for hundreds
summary(coda::gelman.diag(post$Beta, multivariate = FALSE)$psrf)  # close to 1
```

An effective sample size far below the number of draws, or a Gelman
diagnostic above about 1.1, means the chains have not converged: run
them longer (larger `thin` and `transient`). Romera-Romera et al. (2026)
used `thin = 50`, `samples = 100`, `transient = 4000` and four chains.

**Cross-validation with preENM’s folds:**

``` r

cv  <- computePredictedValues(m, partition = hm$partition)
fit <- evaluateModelFit(hM = m, predY = cv)   # AUC, TjurR2, RMSE per species
```

**What drives the species, and which occur together:**

``` r

vp <- computeVariancePartitioning(m)   # share of each predictor and of the spatial level
plotVariancePartitioning(m, vp)
as <- computeAssociations(m)           # residual correlations (read with care, above)
```

If the spatial level explains much of the variance of a species, much of
its predicted distribution today rests on where it is, not on the
predictors.

## Maps and evaluation in preENM

To map the model, Hmsc predicts at every cell of a grid.
[`hmsc_grid()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md)
reads the predictor values of the cells (within `mask`, e.g. the
accessible area) and their coordinates in the same km as the model;
[`hmsc_maps()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md)
turns the predictions into rasters, one layer per species:

``` r

g  <- hmsc_grid(hm, env, mask = m_area)
gr <- prepareGradient(m, XDataNew = g$XDataNew, sDataNew = g$sDataNew)
pr <- predict(m, Gradient = gr, expected = TRUE, predictEtaMean = TRUE)
maps    <- hmsc_maps(pr, g)                   # posterior mean
maps_sd <- hmsc_maps(pr, g, fun = "sd")       # posterior uncertainty
```

Every cell is a new site for Hmsc, which predicts site by site: on a
fine grid over a large area, aggregate the rasters first or predict
within the accessible area only.

From here the maps are predictions like any other: evaluate them per
species on independent data, select by the trade-off between
discrimination and calibration, threshold them and measure ranges.

``` r

pred <- c(maps[["Quercus ilex"]], sdm_maps[["Quercus ilex"]])
names(pred) <- c("jsdm", "sdm")
ev <- evaluate_models(pred, survey_presences, survey_absences,
                      data_type = "absence")
plot_pareto(ev)
thr <- thresholds(extract_predictions(maps[["Quercus ilex"]],
                                      survey_presences, survey_absences))
```

**Joint against single-species models.** To see what modelling the
species jointly adds, fit single-species models with the same algorithm,
predictors and random level (Hmsc with one species at a time) and
compare the two per species on the same evaluation points, as
Romera-Romera et al. (2026) did. Replicates that differ only in a random
subsample of the same data are not independent tests: with more
replicates almost any difference becomes “significant”. Prefer the
paired intervals of `evaluate_models(n_boot = )` on independent data,
and report how large the differences are.

## Projections with a spatial random level

When a model with a spatial random level predicts to new sites, the
latent factors there are interpolated from those of the calibration
sites
([`prepareGradient()`](https://rdrr.io/pkg/Hmsc/man/prepareGradient.html)
with `sDataNew`, `predict(predictEtaMean = TRUE)`). The prediction is
the response to the predictors *plus* the residual spatial pattern of
the present-day data. Projected to another time, the coordinates stay
the same, so the residual pattern stays as it is today. Where a species
is absent today for reasons the predictors miss (it never arrived, its
habitat was cleared, nobody recorded it), the projection carries that
absence into the past or the future as well. This improves predictions
of the present and can mislead projections to other climates, the more
so the larger the share of variance the spatial level explains.

How much of a projection comes from it is easy to check:

``` r

hm0 <- to_hmsc(cm, env, folds = hm_folds, spatial = "none")
m0  <- sampleMcmc(do.call(Hmsc, hm0$args), thin = 10, samples = 250,
                  transient = 2500, nChains = 4)
# predict both models with the climate of the past or future (env_lgm),
# then compare the two maps of each species
g_lgm  <- hmsc_grid(hm, env_lgm, mask = m_area)
p_sp   <- hmsc_maps(predict(m, Gradient = prepareGradient(
  m, g_lgm$XDataNew, g_lgm$sDataNew), expected = TRUE,
  predictEtaMean = TRUE), g_lgm)
g0     <- hmsc_grid(hm0, env_lgm, mask = m_area)
p_nosp <- hmsc_maps(predict(m0, Gradient = prepareGradient(
  m0, g0$XDataNew, g0$sDataNew), expected = TRUE,
  predictEtaMean = TRUE), g0)
terra::plot(p_sp - p_nosp)            # where the spatial level changes the projection
```

Where the two differ, the projection rests on today’s residual pattern,
not on the climate. Report both, or prefer the model without the spatial
level for projections far from the present.
[`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md)
([section
24](https://kkonowalik.github.io/preENM/articles/maps-and-uncertainty.html#is-a-projected-change-driven-by-the-data-or-by-the-study-design))
asks the same question of any projected change: how much of it the data
and study design alone would produce. `accuracy_by_novelty(taxon = )`
([section
19.4](https://kkonowalik.github.io/preENM/articles/validation.html#does-the-model-still-work-in-novel-conditions-accuracy-by-novelty))
shows, for all species of a joint model at once, up to which novelty its
held-out predictions still work, and for which species they fail first.

## Validation against fossil pollen

Hindcasts of a joint model can be tested against dated records like
those of any model
([`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md),
[section
19.5](https://kkonowalik.github.io/preENM/articles/validation.html#fossil-temporal-validation)).
Pollen is often identified only to a type holding several species: give
`types` so that the predictions of the species of each type are merged
before the records are scored, as Romera-Romera et al. (2026) did.

## Notes

- [`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md),
  [`hmsc_grid()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md)
  and
  [`hmsc_maps()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md)
  follow Hmsc 3.3. They need Hmsc only for the random level; the tables
  are plain R objects. The code of this article was run with Hmsc 3.3-7
  on simulated data, with short chains.
- The community matrix (`cm$Y`, `cm$sites`) also suits other joint
  modelling packages, such as sjSDM, gjam or boral.
- A complete inventory makes a 0 likely, not certain. Detection differs
  between species, completeness depends on the grain and on the group
  used as reference, and the associations estimated today are assumed to
  hold elsewhere and at other times.
