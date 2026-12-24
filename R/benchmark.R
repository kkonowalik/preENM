# Benchmarking preENM's diagnostics against known truth ---------------------------------

#' One benchmark unit: a realisation, its prediction and its diagnostics
#'
#' The building block of [benchmark_diagnostics()]. A unit holds one
#' realisation of one species-landscape scenario: the known truth (the
#' generating occurrence probability), the observation realisation drawn
#' from it (records, background, and optionally the realised occurrence of
#' every cell), the prediction of a model fitted to that realisation (with
#' any software), and every diagnostic computed for it.
#'
#' **Pairing is enforced by the structure.** All diagnostics to be
#' compared are stored in the same unit, so they share the sampled
#' records, the background realisation and the fitted prediction by
#' construction: a diagnostic computed on another realisation cannot be
#' added to a unit. Units carry fingerprints (MD5 checksums) of the
#' realisation (records, background, prediction) and of the evaluation set
#' (truth, cells, regions); [benchmark_diagnostics()] refuses two units of
#' the same scenario, replicate and treatment (their diagnostics would not
#' be paired) and treatments of one replicate evaluated on different
#' evaluation sets.
#'
#' **Regions** are the uses scored separately: e.g. `within` (the sampled
#' region), `transfer` (the region projected to, outside it) and, for the
#' truncation scenario set, `omitted` (the projection cells whose
#' environment lies outside that of the sampled region). With `env`, the
#' recovery of the response is scored too (see [benchmark_diagnostics()]).
#'
#' @param scenario Name of the species-landscape scenario. All replicates of
#'   a scenario stay on one side of the development/evaluation split.
#' @param truth The generating occurrence probability (0-1): a
#'   [terra::SpatRaster] or a numeric vector over cells.
#' @param prediction The prediction of the model fitted to this
#'   realisation, on the same cells (raster or vector, 0-1).
#' @param diagnostics Diagnostics on the same cells: a named list of
#'   rasters or vectors, or a multi-layer [terra::SpatRaster].
#' @param replicate Replicate number within the scenario.
#' @param treatment Name of the treatment (e.g. a background design).
#' @param direction Per diagnostic, `"higher_worse"` (default; e.g. a
#'   dissimilarity index) or `"higher_better"` (e.g. local point density).
#' @param support Per diagnostic, what it was built from: `"presence"`
#'   (the presences alone) or `"all"` (the full training sample); reported
#'   separately. `NA` when not applicable.
#' @param records,background The presence records and background points of
#'   the realisation (data.frames), stored for the fingerprint and the
#'   bundle.
#' @param occurrence The realised occurrence (0/1) of every cell, drawn
#'   from `truth`, for the discrimination and achieved prevalence.
#' @param regions Named list of the regions: polygons (`sf`,
#'   [terra::SpatVector] or an M), logical rasters, or one logical value per
#'   cell (default: all cells, `within`).
#' @param env Predictor values of the cells (raster or matrix), for the
#'   response recovery.
#' @param prevalence_target The target ecological prevalence of the
#'   scenario, if one was set.
#' @param pb_ratio The presence:background ratio of the training sample.
#' @param control `TRUE` for a negative control scenario (see
#'   [benchmark_diagnostics()]).
#' @param cells Optional cell numbers to evaluate (default: all cells with
#'   truth and prediction).
#' @param seed Seed of the random key that breaks ties between cells when
#'   cells are ranked (stored, so that it is reproducible elsewhere).
#' @return A list of class `benchmark_unit`.
#' @references Leroy, B., Meynard, C.N., Bellard, C., Courchamp, F.
#'   (2016) virtualspecies, an R package to generate virtual species
#'   distributions. *Ecography* 39, 599-607. \doi{10.1111/ecog.01388}
#' @seealso [benchmark_diagnostics()], [benchmark_truth()],
#'   [truncation_scenario_set()]
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' u <- benchmark_unit("sim", truth = sim$truth,
#'                     prediction = sim$models[["GLM"]],
#'                     diagnostics = list(noise = terra::init(sim$truth,
#'                                                            "cell") %% 7))
#' u
benchmark_unit <- function(scenario, truth, prediction, diagnostics = NULL,
                           replicate = 1, treatment = "default",
                           direction = NULL, support = NULL, records = NULL,
                           background = NULL, occurrence = NULL,
                           regions = NULL, env = NULL,
                           prevalence_target = NA_real_, pb_ratio = NA_real_,
                           control = FALSE, cells = NULL, seed = 1) {
  if (!is.character(scenario) || length(scenario) != 1 || !nzchar(scenario)) {
    stop("`scenario` must be one name.", call. = FALSE)
  }
  ref <- if (inherits(truth, "SpatRaster")) truth[[1]] else NULL
  tv <- bench_values(truth, ref, "truth")
  n <- length(tv)
  pv <- bench_values(prediction, ref, "prediction", n)
  if (any(tv < 0 | tv > 1, na.rm = TRUE)) {
    stop("`truth` must be a probability (0-1).", call. = FALSE)
  }
  if (is.null(cells)) cells <- which(!is.na(tv) & !is.na(pv))
  cells <- sort(unique(as.integer(cells)))
  if (length(cells) < 10) stop("Fewer than 10 cells to evaluate.",
                               call. = FALSE)
  dl <- list()
  if (!is.null(diagnostics)) {
    if (inherits(diagnostics, "SpatRaster")) {
      dl <- lapply(names(diagnostics), function(k) diagnostics[[k]])
      names(dl) <- names(diagnostics)
    } else if (is.list(diagnostics) && !is.null(names(diagnostics)) &&
               all(nzchar(names(diagnostics)))) {
      dl <- diagnostics
    } else {
      stop("`diagnostics` must be a named list or a SpatRaster.",
           call. = FALSE)
    }
  }
  dv <- lapply(names(dl), function(k) bench_values(dl[[k]], ref, k, n))
  names(dv) <- names(dl)
  dirs <- stats::setNames(rep("higher_worse", length(dv)), names(dv))
  if (!is.null(direction)) {
    if (is.null(names(direction)) || !all(names(direction) %in% names(dv)) ||
        !all(direction %in% c("higher_worse", "higher_better"))) {
      stop("`direction` must be named by diagnostic, with values ",
           "\"higher_worse\" or \"higher_better\".", call. = FALSE)
    }
    dirs[names(direction)] <- direction
  }
  sup <- stats::setNames(rep(NA_character_, length(dv)), names(dv))
  if (!is.null(support)) {
    if (is.null(names(support)) || !all(names(support) %in% names(dv)) ||
        !all(support %in% c("presence", "all", NA))) {
      stop("`support` must be named by diagnostic, with values ",
           "\"presence\" or \"all\".", call. = FALSE)
    }
    sup[names(support)] <- support
  }
  rg <- if (is.null(regions)) list(within = rep(TRUE, n)) else regions
  if (!is.list(rg) || is.null(names(rg)) || any(!nzchar(names(rg)))) {
    stop("`regions` must be a named list.", call. = FALSE)
  }
  rv <- lapply(names(rg), function(k) {
    v <- bench_region(rg[[k]], ref, k, n)
    !is.na(v) & v != 0
  })
  names(rv) <- names(rg)
  ov <- if (is.null(occurrence)) NULL else
    bench_values(occurrence, ref, "occurrence", n)
  if (!is.null(ov) && !all(ov[cells] %in% c(0, 1, NA))) {
    stop("`occurrence` must be 0/1.", call. = FALSE)
  }
  ev <- NULL
  if (!is.null(env)) {
    if (inherits(env, "SpatRaster")) {
      ev <- terra::values(env)
    } else {
      ev <- as.matrix(env)
    }
    if (nrow(ev) != n) stop("`env` must cover the cells of `truth`.",
                            call. = FALSE)
    if (is.null(colnames(ev))) colnames(ev) <- paste0("v", seq_len(ncol(ev)))
  }
  xy <- if (!is.null(ref)) terra::xyFromCell(ref, cells) else
    cbind(x = NA_real_, y = NA_real_)[rep(1, length(cells)), , drop = FALSE]
  tie <- with_seed(seed, stats::runif(length(cells)))
  df <- data.frame(cell = cells, x = xy[, 1], y = xy[, 2],
                   truth = tv[cells], prediction = pv[cells], tiebreak = tie)
  if (!is.null(ov)) df$occurrence <- ov[cells]
  for (k in names(rv)) df[[paste0("region_", k)]] <- rv[[k]][cells]
  if (!is.null(ev)) {
    for (k in colnames(ev)) df[[paste0("env_", k)]] <- ev[cells, k]
  }
  for (k in names(dv)) df[[paste0("diag_", k)]] <- dv[[k]][cells]
  fp_real <- bench_md5(list(records, background, round(df$prediction, 10)))
  fp_eval <- bench_md5(list(round(df$truth, 10), df$cell,
                            df[grep("^region_", names(df))]))
  structure(list(
    scenario = scenario, replicate = replicate, treatment = treatment,
    data = df, records = records, background = background,
    diagnostics = data.frame(diagnostic = names(dv),
                             direction = unname(dirs[names(dv)]),
                             support = unname(sup[names(dv)]),
                             stringsAsFactors = FALSE),
    regions = names(rv), env = if (is.null(ev)) character(0) else
      colnames(ev),
    prevalence_target = prevalence_target, pb_ratio = pb_ratio,
    control = isTRUE(control),
    fingerprint = c(realisation = fp_real, evaluation = fp_eval)),
    class = "benchmark_unit")
}

# A region given as polygons, an M or cells, as one value per cell of the truth
# (internal): polygons mark the cells whose centre they hold
bench_region <- function(x, ref, what, n = NULL) {
  x <- area_in(x, what)
  if (inherits(x, c("sf", "sfc", "SpatVector"))) {
    if (is.null(ref)) {
      stop("`", what, "` can be polygons only when `truth` is a raster.",
           call. = FALSE)
    }
    x <- region_mask(x, ref)
  } else if (!inherits(x, "SpatRaster") && !is.numeric(x) && !is.logical(x)) {
    stop("`", what, "` must be polygons, a SpatRaster or a numeric vector.",
         call. = FALSE)
  }
  bench_values(x, ref, what, n)
}

# Values of a raster or vector over all cells (internal)
bench_values <- function(x, ref, what, n = NULL) {
  if (inherits(x, "SpatRaster")) {
    if (!is.null(ref) && !terra::compareGeom(x, ref, stopOnError = FALSE)) {
      stop("`", what, "` is not on the grid of `truth`.", call. = FALSE)
    }
    v <- terra::values(x[[1]])[, 1]
  } else if (is.numeric(x) || is.logical(x)) {
    v <- as.numeric(x)
    if (length(v) == 1 && !is.null(n)) v <- rep(v, n)
  } else {
    stop("`", what, "` must be a SpatRaster or a numeric vector.",
         call. = FALSE)
  }
  if (!is.null(n) && length(v) != n) {
    stop("`", what, "` has ", length(v), " cells, `truth` ", n, ".",
         call. = FALSE)
  }
  v
}

# MD5 checksum of an R object (internal)
bench_md5 <- function(x) {
  f <- tempfile()
  on.exit(unlink(f))
  writeBin(serialize(x, NULL, version = 2), f)
  unname(tools::md5sum(f))
}

#' @export
print.benchmark_unit <- function(x, ...) {
  cat("Benchmark unit: scenario '", x$scenario, "', replicate ",
      x$replicate, ", treatment '", x$treatment, "'", if (x$control)
        " (negative control)", "\n", sep = "")
  cat("  ", nrow(x$data), " cells; regions: ",
      paste(x$regions, collapse = ", "), "; diagnostics: ",
      if (nrow(x$diagnostics)) paste(x$diagnostics$diagnostic,
                                     collapse = ", ") else "none",
      "\n", sep = "")
  invisible(x)
}

#' Truth from a virtual species or simulated data
#'
#' Converts a virtual species made with the virtualspecies package
#' (`generateRandomSp()`, `generateSpFromFun()` and `convertToPA()`; Leroy
#' et al. 2016) or a [simulate_enm_data()] result into the truth of
#' [benchmark_unit()]: the occurrence probability and, if there is one, the
#' realised presence-absence raster. For a virtual species without
#' `convertToPA()`, the suitability is taken as the probability, with a
#' message.
#'
#' @param x A `virtualspecies` object or a [simulate_enm_data()] result.
#' @return A list with `truth` (a [terra::SpatRaster] of probabilities) and
#'   `occurrence` (a 0/1 raster or `NULL`).
#' @references Leroy, B., Meynard, C.N., Bellard, C., Courchamp, F.
#'   (2016) virtualspecies, an R package to generate virtual species
#'   distributions. *Ecography* 39, 599-607. \doi{10.1111/ecog.01388}
#' @export
#' @examples
#' tr <- benchmark_truth(simulate_enm_data(seed = 1))
#' tr$truth
benchmark_truth <- function(x) {
  to_rast <- function(r) {
    if (inherits(r, "SpatRaster")) return(r)
    if (inherits(r, c("RasterLayer", "RasterStack", "RasterBrick"))) {
      return(terra::rast(r))
    }
    stop("Unexpected raster class: ", class(r)[1], call. = FALSE)
  }
  if (inherits(x, "virtualspecies")) {
    if (!is.null(x$probability.of.occurrence)) {
      tr <- to_rast(x$probability.of.occurrence)
    } else {
      message("No probability of occurrence (convertToPA() was not run): ",
              "the suitability is taken as the probability.")
      tr <- to_rast(x$suitab.raster)
    }
    oc <- if (!is.null(x$pa.raster)) to_rast(x$pa.raster) else NULL
  } else if (is.list(x) && !is.null(x$truth) &&
             inherits(x$truth, "SpatRaster")) {
    tr <- x$truth
    oc <- NULL
  } else {
    stop("`x` must be a virtualspecies object or a simulate_enm_data() ",
         "result.", call. = FALSE)
  }
  names(tr) <- "truth"
  list(truth = tr, occurrence = oc)
}

#' A negative control: the same predictors, a different probability
#'
#' Builds the truth of a negative control scenario for
#' [benchmark_diagnostics()]: in the cells of `region`, the occurrence
#' probability is replaced by `1 - truth`, so that the same predictor
#' values imply different probabilities in different regions. A diagnostic
#' built in feature space (dissimilarity, density of training points)
#' cannot see this mechanism; the benchmark asks whether it nevertheless
#' credits the region with reliability.
#'
#' @param truth The occurrence probability ([terra::SpatRaster] or vector).
#' @param region Cells where the relationship is reversed: polygons, a logical
#'   raster, or one logical value per cell.
#' @return The modified truth, of the class of `truth`.
#' @references Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X.
#'   (2026) Inside the area of applicability: feature-space reliability
#'   diagnostics can miss failures in a grassland biomass map. *IEEE
#'   Transactions on Geoscience and Remote Sensing* 64, 4418217.
#'   \doi{10.1109/TGRS.2026.3738126}
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' east <- terra::init(sim$truth, "x") > 19
#' nc <- negative_control_truth(sim$truth, east)
negative_control_truth <- function(truth, region) {
  if (inherits(truth, "SpatRaster")) {
    rv <- bench_region(region, truth[[1]], "region",
                       terra::ncell(truth))
    v <- terra::values(truth[[1]])[, 1]
    flip <- !is.na(rv) & rv != 0
    v[flip] <- 1 - v[flip]
    out <- truth[[1]]
    terra::values(out) <- v
    return(out)
  }
  rv <- as.logical(region)
  if (length(rv) != length(truth)) {
    stop("`region` must have one value per cell of `truth`.", call. = FALSE)
  }
  truth[rv %in% TRUE] <- 1 - truth[rv %in% TRUE]
  truth
}

#' Benchmark diagnostics against known truth
#'
#' **In plain words.** You fit a model for a species and project it, say
#' to 2070 or to another continent, and preENM tells you where not to trust
#' the map: cells outside the area of applicability, or with high novelty
#' ([extrapolation_risk()]), little recording effort, or a high combined
#' uncertainty index ([reliability_report()]). But do such warnings really
#' mark the cells where the map is wrong? With real data nobody can tell,
#' because the true distribution is unknown. With a *virtual species* it is
#' known: you create a species whose probability of occurrence in every
#' cell is set by you (e.g. with the virtualspecies package), sample
#' records from it as a survey would, fit your model to those records as
#' you would to real ones, and compute the diagnostics. Because the truth is
#' known, the error of the map is known in every cell, and one can ask:
#' * **Error prediction.** Do the cells a diagnostic flags have larger
#'   errors? Measured by the rank correlation between the diagnostic and the
#'   local error (1 = it ranks the cells exactly by their error, 0 = no
#'   better than chance).
#' * **Decision value.** If you mask the cells the diagnostic distrusts,
#'   is the rest of the map better? The *retained fraction* is the share of
#'   the map you keep (e.g. 0.8 = the 80% of cells the diagnostic trusts
#'   most). Masking always removes some error, so the comparison is with
#'   *random exclusion*: masking the same share of the map at random,
#'   which on average leaves the error unchanged. A diagnostic is useful
#'   for decisions if it removes more error than that, at the same
#'   retained fraction.
#'
#' Repeat this over many virtual species and landscapes (*scenarios*),
#' and you learn whether a diagnostic works, and in which situations (within
#' the sampled region, when transferring to new regions or periods such as
#' climate-change projections, or for the response curves). This applies
#' to any species distribution or ecological niche model, from any
#' software. In the examples, an *ideal* diagnostic, equal to the true
#' error (possible only with a virtual species), shows the best any
#' diagnostic could do, and a *noise* diagnostic shows what no information
#' looks like.
#'
#' **What preENM does and does not do.** preENM computes diagnostics whose
#' interpretations are not validated: no combined data-quality and novelty
#' surface ([reliability_report()]) has been shown to predict independent
#' error better than its best component, and neither the area of
#' applicability nor the local point density ([extrapolation_risk()]) has
#' been validated for presence-background models.
#' `benchmark_diagnostics()` is the harness for such tests. It does not
#' generate species: the truth comes from you, from virtualspecies
#' ([benchmark_truth()]), from [simulate_enm_data()] or from a published set
#' of virtual species, packed with its realisations, predictions and
#' diagnostics into [benchmark_unit()]s. It fits nothing: the predictions
#' come from your models (for the truncation set, from your `fit` function;
#' see [truncation_scenario_set()]).
#'
#' **Design properties, each closing a way the experiment can flatter
#' itself:**
#' * *Pairing.* Diagnostics are compared only within a unit, which holds one
#'   realisation and one prediction (see [benchmark_unit()]); realisations
#'   vary across scenarios and replicates, never within a comparison.
#' * *Splitting.* `split` assigns scenarios, not units, to development and
#'   evaluation: all replicates and treatments of a scenario stay on one
#'   side, so choosing aggregation weights or thresholds on development data
#'   cannot exploit repeated versions of the same truth. A split given per
#'   unit that puts one scenario on both sides is refused.
#' * *Two endpoints, reported separately.* (a) **Error prediction**: the
#'   Spearman correlation, within a unit, between the diagnostic (oriented
#'   so that higher means less reliable) and the local error of the
#'   prediction against the known generating probability. (b) **Decision
#'   value**: the error remaining when cells are excluded by the
#'   diagnostic, compared at *matched retained fractions* (`retention`):
#'   at each fraction, the cells judged most reliable are kept, and the
#'   mean error of the kept cells is compared with that of all cells, which
#'   is what random exclusion of the same fraction leaves on average.
#'   Without matching, a diagnostic wins by rejecting more of the map:
#'   Velazco et al. (2024) found that truncating projections improved
#'   predictions whichever extrapolation metric was used. Binary
#'   diagnostics reach any fraction through a stored random key that
#'   breaks ties.
#' * *Paired improvement across scenarios* is the headline: scores are
#'   averaged within a scenario (over replicates), and the mean over
#'   scenarios, or of the difference between two diagnostics, is given with
#'   a bootstrap interval over scenarios, not a correlation pooled over
#'   cells.
#' * *The combined layer.* With `combined` (a diagnostic of the units, or
#'   one built from `components` by `combine`), the primary test: on the
#'   evaluation scenarios, does the combination predict local error better
#'   than the best single component chosen on the development scenarios?
#' * *Three uses scored separately*: the regions of the units (e.g.
#'   prediction `within` the sampled region, `transfer` outside it) and,
#'   with `env`, the recovery of the `response`: cells are binned along each
#'   predictor (`n_bins` quantile bins), the response error of a bin is the
#'   absolute difference between its mean prediction and its mean truth,
#'   and the diagnostic is averaged per bin. Cross-validation can favour
#'   models that recover the response worse and transfer worse (Pili et
#'   al. 2025), so the uses are never collapsed.
#' * *Support and background.* Diagnostics built from presences alone and
#'   from the full training sample (`support` in [benchmark_unit()]) are
#'   reported separately, and treatments (e.g. narrow and wide background)
#'   of one replicate must share the evaluation set, so that the crossing
#'   tests whether apparent support reflects occurrence information or the
#'   background design.
#' * *Negative controls* (`control = TRUE`): scenarios in which the same
#'   predictor values imply different probabilities in different regions
#'   ([negative_control_truth()]). They are reported apart and excluded
#'   from the headline. A feature-space diagnostic cannot see the mechanism
#'   and should not be credited with reliability there; crediting a
#'   diagnostic beyond its information is the failure Chen et al. (2026)
#'   demonstrated for the area of applicability.
#' * *Prevalence.* The ecological prevalence (target and achieved: the mean
#'   probability and the realised share) and the presence:background ratio
#'   are reported as separate factors.
#' * *Discrimination and calibration.* Models are scored by the similarity
#'   indices (F-measures) Sorensen and Jaccard against the realised
#'   occurrence, as Leroy et al. (2018) recommend for virtual species, not
#'   by TSS, whose dependence on prevalence makes it misleading; the
#'   threshold predicts the realised prevalence (preENM default) unless
#'   `threshold` is given. Calibration is reported apart: the mean bias and
#'   the slope of the truth on the prediction.
#' * *Treatment contrasts* (`contrasts`, e.g. [truncation_contrasts()]):
#'   the paired difference in model error between two treatments of the
#'   same replicate, per region and for the response, with the share of
#'   the loss recovered relative to a `full`-information treatment.
#'   Internal cross-validation is not used: it was unreliable for
#'   identifying the benefit of correcting sampling bias (Pili et al.
#'   2025).
#' * *Prediction stability* (`stability = TRUE`): models fitted to
#'   replicate samples of one species should give similar maps, and
#'   Grimmett et al. (2020) recommend measuring this agreement between
#'   replicate predictions, not only performance metrics such as AUC.
#'   Where a scenario has two or more replicates (per treatment), the SD of
#'   their predictions in each cell is added to every unit as the
#'   diagnostic `replicate_sd` (higher = less stable), scored like any
#'   other: it needs no truth, so a user with replicate models can map it.
#'   `stability` gives, per scenario, the mean pairwise Spearman
#'   correlation of the replicate maps, the mean SD and the mean error;
#'   `stability_test` the Spearman correlation across scenarios between
#'   the mean SD and the mean error, with a bootstrap interval over
#'   scenarios (from 5 scenarios, preENM default): whether a less stable
#'   scenario is also a less accurate one.
#'
#' **The bundle.** With `bundle`, the truth, observation realisations,
#' background treatments, predictions, diagnostics, split and results are
#' written to a documented directory with a stand-alone evaluation script
#' in base R ([write_benchmark_bundle()]), so another implementation can
#' test the same claim without preENM.
#'
#' **Caveats.** Independent Bernoulli generation of occurrences omits the
#' dispersal and population processes that create spatial dependence and
#' non-stationarity, so passing a simple benchmark does not establish
#' robustness (Grimmett et al. 2021). A result from an ideal, orthogonal
#' virtual landscape is not a requirement for field data, as the
#' literature on minimum numbers of records shows. With fewer than 5
#' evaluation scenarios the intervals over scenarios are unreliable
#' (preENM default, not from the literature); the printout warns.
#'
#' **Context.** Meynard et al. (2019) review what virtual species have taught
#' about SDMs and recommend practices for simulations, and Lotterhos et al.
#' (2022) the pitfalls of testing methods with simulated data. Generators
#' exist (virtualspecies, NicheA: Qiao et al. 2016), as do a published fixed
#' virtual-species set (Garzon-Lopez et al. 2016) and a real-data benchmark
#' without known truth (MarineSPEED: Bosch et al. 2018), but no benchmark of
#' diagnostics against known truth with fixed development and evaluation
#' partitions, which is what the bundle provides. Discrimination accuracy was
#' only weakly informative about the recovery of the true response (Warren et
#' al. 2020), hence the separate response use; and minimum numbers of records
#' found in an ideal virtual landscape were lower than in a real African one
#' (van Proosdij et al. 2016), hence the caveat above.
#'
#' Local errors and diagnostics are compared to 10 significant digits, so
#' that differences in the last bits cannot reorder cells.
#'
#' **Status.** A preENM method: a harness, not a diagnostic. Vary the
#' scenarios (niche breadth, prevalence, sample size, background design,
#' landscape structure), `retention` and `error`.
#'
#' @param units A list of [benchmark_unit()]s (or a [truncation_scenario_set()]
#'   result).
#' @param split How scenarios are split into `"development"` and
#'   `"evaluation"`: `"auto"` (a random share `dev_share` of the scenarios
#'   for development, by `seed`), a vector named by scenario, a vector with
#'   one value per unit (checked for straddling), or `NULL` (all
#'   evaluation; no combined test).
#' @param dev_share Share of scenarios for development with `split =
#'   "auto"`.
#' @param combined Name of the combined diagnostic to test, or `NULL`. With
#'   `combine = "rank_mean"` or `"dev_weighted"`, it is built from
#'   `components` and named `combined`.
#' @param components The single diagnostics the combination is tested
#'   against (default: all others).
#' @param combine `"given"` (the diagnostic `combined` of the units),
#'   `"rank_mean"` (the mean of the within-unit ranks of the oriented
#'   components) or `"dev_weighted"` (a weighted mean of the ranks, with
#'   weights proportional to each component's error-prediction score on
#'   the development scenarios).
#' @param retention Retained fractions at which the decision value is
#'   compared.
#' @param error Local error: `"absolute"` (|prediction - truth|),
#'   `"squared"` or `"rank"` (the absolute difference of the within-unit
#'   ranks, for predictions that are not probabilities).
#' @param n_bins Bins per predictor for the response use.
#' @param contrasts Optional list of pairs of treatment names, e.g.
#'   [truncation_contrasts()].
#' @param threshold Threshold of the prediction for the F-measures
#'   (default: the one that predicts the realised prevalence).
#' @param stability Add the prediction stability across replicates (the
#'   diagnostic `replicate_sd` and the tables `stability` and
#'   `stability_test`) where a scenario has two or more replicates.
#' @param n_boot Bootstrap resamples of scenarios for the intervals.
#' @param conf Confidence level of the intervals.
#' @param bundle Optional folder to write the bundle to.
#' @param seed Seed for the split and the bootstrap.
#' @return A list of class `benchmark_diagnostics`:
#'   * `units`: one row per unit (scenario, replicate, treatment, split,
#'     control, cells, target and achieved prevalence, presence:background
#'     ratio, fingerprints);
#'   * `model`: per unit and use: MAE and Spearman correlation against the
#'     truth, Sorensen and Jaccard similarity, calibration bias and slope;
#'   * `error_prediction`: per unit, diagnostic and use, the Spearman
#'     correlation with the local error;
#'   * `decision`: per unit, diagnostic, use and retained fraction, the mean
#'     error kept, that of all cells and the improvement over random
#'     exclusion;
#'   * `summary`: per diagnostic, use and treatment (ordinary scenarios),
#'     the mean of both endpoints over scenarios with intervals;
#'   * `pairwise`: per pair of diagnostics, the paired difference over
#'     scenarios with intervals;
#'   * `combined_test`: per use, the combined diagnostic against the best
#'     component chosen on development data, on the evaluation scenarios;
#'   * `controls`: the negative controls, per diagnostic and use;
#'   * `contrasts`: per treatment contrast and use, the paired difference
#'     in model error, with the share recovered relative to `full`;
#'   * `stability`: per scenario and treatment with replicates, the number
#'     of replicates and cells, the mean pairwise Spearman correlation of
#'     the replicate predictions (`stability_cor`), the mean SD per cell
#'     (`stability_sd`) and the mean error;
#'   * `stability_test`: per treatment, the Spearman correlation across
#'     ordinary scenarios between `stability_sd` and the error, with an
#'     interval;
#'   * `settings`, and `data` (the units, with `replicate_sd` where added,
#'     for the bundle).
#' @references Velazco, S.J.E., Rose, M.B., De Marco, P., Regan, H.M.,
#'   Franklin, J. (2024) How far can I extrapolate my species distribution
#'   model? Exploring Shape, a novel method. *Ecography* 2024, e06992.
#'   \doi{10.1111/ecog.06992}
#'
#'   Pili, A.N., Leroy, B., Zurell, D. (2025) Correcting environmental
#'   sampling bias improves transferability of species distribution
#'   models. *Ecography* 2025, e08002. \doi{10.1002/ecog.08002}
#'
#'   Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X. (2026) Inside
#'   the area of applicability: feature-space reliability diagnostics can
#'   miss failures in a grassland biomass map. *IEEE Transactions on
#'   Geoscience and Remote Sensing* 64, 4418217.
#'   \doi{10.1109/TGRS.2026.3738126}
#'
#'   Leroy, B., Delsol, R., Hugueny, B., Meynard, C.N., Barhoumi, C.,
#'   Barbet-Massin, M., Bellard, C. (2018) Without quality presence-absence
#'   data, discrimination metrics such as TSS can be misleading measures of
#'   model performance. *Journal of Biogeography* 45, 1994-2002.
#'   \doi{10.1111/jbi.13402}
#'
#'   Grimmett, L., Whitsed, R., Horta, A. (2020) Presence-only species
#'   distribution models are sensitive to sample prevalence: evaluating
#'   models using spatial prediction stability and accuracy metrics.
#'   *Ecological Modelling* 431, 109194.
#'   \doi{10.1016/j.ecolmodel.2020.109194}
#'
#'   Grimmett, L., Whitsed, R., Horta, A. (2021) Creating virtual species
#'   to test species distribution models: the importance of landscape
#'   structure, dispersal and population processes. *Ecography* 44,
#'   753-765. \doi{10.1111/ecog.05555}
#'
#'   Meyer, H., Pebesma, E. (2021) Predicting into unknown space? Estimating
#'   the area of applicability of spatial prediction models. *Methods in
#'   Ecology and Evolution* 12, 1620-1633. \doi{10.1111/2041-210X.13650}
#'
#'   Meynard, C.N., Leroy, B., Kaplan, D.M. (2019) Testing methods in species
#'   distribution modelling using virtual species: what have we learnt and
#'   what are we missing? *Ecography* 42, 2021-2036. \doi{10.1111/ecog.04385}
#'
#'   Lotterhos, K.E., Fitzpatrick, M.C., Blackmon, H. (2022) Simulation tests
#'   of methods in evolution, ecology, and systematics: pitfalls, progress,
#'   and principles. *Annual Review of Ecology, Evolution, and Systematics*
#'   53, 113-136. \doi{10.1146/annurev-ecolsys-102320-093722}
#'
#'   Qiao, H., Peterson, A.T., Campbell, L.P., Soberon, J., Ji, L., Escobar,
#'   L.E. (2016) NicheA: creating virtual species and ecological niches in
#'   multivariate environmental scenarios. *Ecography* 39, 805-813.
#'   \doi{10.1111/ecog.01961}
#'
#'   Garzon-Lopez, C.X., Bastin, L., Foody, G.M., Rocchini, D. (2016) A
#'   virtual species set for robust and reproducible species distribution
#'   modelling tests. *Data in Brief* 7, 476-479.
#'   \doi{10.1016/j.dib.2016.02.058}
#'
#'   Bosch, S., Tyberghein, L., Deneudt, K., Hernandez, F., De Clerck, O.
#'   (2018) In search of relevant predictors for marine species distribution
#'   modelling using the MarineSPEED benchmark dataset. *Diversity and
#'   Distributions* 24, 144-157. \doi{10.1111/ddi.12668}
#'
#'   Warren, D.L., Matzke, N.J., Iglesias, T.L. (2020) Evaluating presence-
#'   only species distribution models with discrimination accuracy is
#'   uninformative for many applications. *Journal of Biogeography* 47,
#'   167-180. \doi{10.1111/jbi.13705}
#'
#'   van Proosdij, A.S.J., Sosef, M.S.M., Wieringa, J.J., Raes, N. (2016)
#'   Minimum required number of specimen records to develop accurate species
#'   distribution models. *Ecography* 39, 542-552. \doi{10.1111/ecog.01509}
#' @seealso [benchmark_unit()], [truncation_scenario_set()],
#'   [plot_benchmark_diagnostics()], [write_benchmark_bundle()]
#' @export
#' @examples
#' # 6 simulated species with known truth; for each, the map of one model
#' # and two diagnostics: an ideal one (the true error of the map, known
#' # only for a virtual species) and one that is noise
#' units <- lapply(1:6, function(s) {
#'   sim <- simulate_enm_data(seed = s)
#'   pred <- sim$models[["GLM"]]
#'   err <- abs(pred - sim$truth)
#'   benchmark_unit(paste0("s", s), truth = sim$truth, prediction = pred,
#'                  diagnostics = list(ideal = err,
#'                                     noise = terra::init(err, "cell") %% 13))
#' })
#' b <- benchmark_diagnostics(units, split = NULL, n_boot = 200)
#' b
benchmark_diagnostics <- function(units, split = "auto", dev_share = 0.5,
                                  combined = NULL, components = NULL,
                                  combine = c("given", "rank_mean",
                                              "dev_weighted"),
                                  retention = seq(0.5, 0.95, by = 0.05),
                                  error = c("absolute", "squared", "rank"),
                                  n_bins = 10, contrasts = NULL,
                                  threshold = NULL, stability = TRUE,
                                  n_boot = 2000, conf = 0.95, bundle = NULL,
                                  seed = 1) {
  combine <- match.arg(combine)
  error <- match.arg(error)
  if (inherits(units, "benchmark_unit")) units <- list(units)
  if (!is.list(units) || !length(units) ||
      !all(vapply(units, inherits, logical(1), "benchmark_unit"))) {
    stop("`units` must be a list of benchmark_unit() objects.",
         call. = FALSE)
  }
  if (any(retention <= 0 | retention > 1)) {
    stop("`retention` must be in (0, 1].", call. = FALSE)
  }
  key <- vapply(units, function(u) paste(u$scenario, u$replicate,
                                         u$treatment, sep = " | "),
                character(1))
  if (anyDuplicated(key)) {
    stop("Two units for scenario | replicate | treatment '",
         key[duplicated(key)][1], "'. Put all diagnostics of one ",
         "realisation in one unit, so that they are compared on the same ",
         "records, background and prediction.", call. = FALSE)
  }
  rep_key <- vapply(units, function(u) paste(u$scenario, u$replicate,
                                             sep = " | "), character(1))
  fe <- vapply(units, function(u) u$fingerprint[["evaluation"]],
               character(1))
  bad <- tapply(fe, rep_key, function(z) length(unique(z)) > 1)
  if (any(bad)) {
    stop("The treatments of '", names(bad)[bad][1], "' are evaluated on ",
         "different evaluation sets (truth, cells or regions). Hold the ",
         "evaluation set fixed when crossing treatments.", call. = FALSE)
  }
  scen <- vapply(units, function(u) u$scenario, character(1))
  sides <- bench_split(split, scen, dev_share, seed)
  # prediction stability across replicates: a per-cell diagnostic
  stab <- NULL
  if (isTRUE(stability)) {
    st <- bench_add_stability(units, error)
    units <- st$units
    stab <- st$table
  }

  # diagnostics: directions must agree
  dtab <- do.call(rbind, lapply(units, function(u) u$diagnostics))
  dtab <- dtab[!duplicated(dtab), , drop = FALSE]
  if (anyDuplicated(dtab$diagnostic)) {
    d <- dtab$diagnostic[duplicated(dtab$diagnostic)][1]
    stop("Diagnostic '", d, "' has different directions or supports in ",
         "different units.", call. = FALSE)
  }
  # the combined diagnostic
  if (!is.null(combined) && combine != "given") {
    comp <- if (is.null(components)) dtab$diagnostic else components
    if (!all(comp %in% dtab$diagnostic) || length(comp) < 2) {
      stop("`components` must name at least two diagnostics.",
           call. = FALSE)
    }
    w <- stats::setNames(rep(1, length(comp)), comp)
    if (combine == "dev_weighted") {
      dev_u <- units[sides == "development"]
      if (!length(dev_u)) {
        stop("combine = \"dev_weighted\" needs development scenarios.",
             call. = FALSE)
      }
      sc <- vapply(comp, function(k) {
        mean(vapply(dev_u, function(u) {
          e <- bench_error(u$data, error)
          d <- bench_oriented(u, k)
          suppressWarnings(stats::cor(d, e, method = "spearman",
                                      use = "complete.obs"))
        }, numeric(1)), na.rm = TRUE)
      }, numeric(1))
      w <- pmax(sc, 0)
      if (sum(w) == 0) w[] <- 1
    }
    w <- w / sum(w)
    units <- lapply(units, function(u) {
      have <- comp[paste0("diag_", comp) %in% names(u$data)]
      if (length(have) < length(comp)) return(u)
      rk <- sapply(comp, function(k) {
        d <- bench_oriented(u, k)
        rank(d, na.last = "keep", ties.method = "average") / sum(!is.na(d))
      })
      u$data$diag_combined <- drop(rk %*% w[comp])
      u$diagnostics <- rbind(u$diagnostics,
                             data.frame(diagnostic = "combined",
                                        direction = "higher_worse",
                                        support = NA_character_))
      u
    })
    dtab <- rbind(dtab, data.frame(diagnostic = "combined",
                                   direction = "higher_worse",
                                   support = NA_character_))
    combined <- "combined"
    components <- comp
    weights <- w
  } else {
    weights <- NULL
    if (!is.null(combined) && !combined %in% dtab$diagnostic) {
      stop("`combined` is not a diagnostic of the units.", call. = FALSE)
    }
    if (!is.null(combined)) {
      components <- if (is.null(components))
        setdiff(dtab$diagnostic, combined) else components
    }
  }

  utab <- do.call(rbind, lapply(seq_along(units), function(i) {
    u <- units[[i]]
    data.frame(unit = i, scenario = u$scenario, replicate = u$replicate,
               treatment = u$treatment, split = sides[i], control = u$control,
               cells = nrow(u$data), prevalence_target = u$prevalence_target,
               prevalence_truth = mean(u$data$truth),
               prevalence_realised = if ("occurrence" %in% names(u$data))
                 mean(u$data$occurrence, na.rm = TRUE) else NA_real_,
               pb_ratio = u$pb_ratio,
               fingerprint_realisation = u$fingerprint[["realisation"]],
               fingerprint_evaluation = u$fingerprint[["evaluation"]],
               stringsAsFactors = FALSE)
  }))

  mod <- list()
  ep <- list()
  dec <- list()
  for (i in seq_along(units)) {
    u <- units[[i]]
    d <- u$data
    e <- bench_error(d, error)
    uses <- c(u$regions, if (length(u$env)) "response")
    for (use in uses) {
      if (use == "response") {
        mod[[length(mod) + 1]] <- data.frame(
          unit = i, use = use, response_error = bench_response(
            d, u$env, NULL, n_bins)$error_mean, stringsAsFactors = FALSE)
        for (k in u$diagnostics$diagnostic) {
          rb <- bench_response(d, u$env, bench_oriented(u, k), n_bins)
          ep[[length(ep) + 1]] <- data.frame(unit = i, diagnostic = k,
                                             use = use, score = rb$score,
                                             stringsAsFactors = FALSE)
        }
        next
      }
      sel <- d[[paste0("region_", use)]]
      if (sum(sel) < 10) next
      mod[[length(mod) + 1]] <- cbind(data.frame(unit = i, use = use,
                                                 stringsAsFactors = FALSE),
                                      bench_model(d[sel, ], threshold))
      for (k in u$diagnostics$diagnostic) {
        dv <- bench_oriented(u, k)[sel]
        es <- e[sel]
        ok <- !is.na(dv) & !is.na(es)
        sc <- if (sum(ok) >= 10 && stats::sd(dv[ok]) > 0 &&
                  stats::sd(es[ok]) > 0) {
          stats::cor(dv[ok], es[ok], method = "spearman")
        } else NA_real_
        ep[[length(ep) + 1]] <- data.frame(unit = i, diagnostic = k,
                                           use = use, score = sc,
                                           stringsAsFactors = FALSE)
        dec[[length(dec) + 1]] <- data.frame(
          unit = i, diagnostic = k, use = use,
          bench_decision(dv[ok], es[ok], d$tiebreak[sel][ok], retention),
          stringsAsFactors = FALSE)
      }
    }
  }
  mod <- bench_bind(mod)
  ep <- bench_bind(ep)
  dec <- bench_bind(dec)
  addu <- function(tab) {
    if (is.null(tab)) return(NULL)
    cbind(utab[tab$unit, c("scenario", "replicate", "treatment", "split",
                           "control")], tab, row.names = NULL)
  }
  mod <- addu(mod)
  ep <- addu(ep)
  dec <- addu(dec)

  keep_random_state()
  set.seed(seed)
  ord <- !utab$control
  dsum <- if (!is.null(dec)) {
    stats::aggregate(improvement ~ unit + diagnostic + use, data = dec,
                     FUN = mean)
  } else NULL
  if (!is.null(dsum)) dsum <- addu(dsum)
  pick <- function(tab, ctl) {
    if (is.null(tab)) NULL else tab[tab$control == ctl, , drop = FALSE]
  }
  summ <- bench_summary(pick(ep, FALSE), pick(dsum, FALSE), dtab, n_boot,
                        conf)
  pw <- bench_pairwise(pick(ep, FALSE), pick(dsum, FALSE), n_boot, conf)
  ctest <- NULL
  if (!is.null(combined) && !is.null(ep)) {
    ctest <- bench_combined(pick(ep, FALSE), pick(dsum, FALSE), combined,
                            components, n_boot, conf)
  }
  ctrl <- NULL
  if (any(utab$control) && !is.null(ep)) {
    ctrl <- bench_controls(pick(ep, TRUE), pick(dec, TRUE))
  }
  con <- NULL
  if (!is.null(contrasts)) {
    con <- bench_contrasts(mod, contrasts, n_boot, conf)
  }
  stest <- if (!is.null(stab)) {
    bench_stability_test(stab[!stab$control, , drop = FALSE], n_boot, conf,
                         seed)
  } else NULL
  out <- structure(list(
    units = utab, model = mod, error_prediction = ep, decision = dec,
    summary = summ, pairwise = pw, combined_test = ctest, controls = ctrl,
    contrasts = con, stability = stab, stability_test = stest,
    settings = list(error = error, retention = retention, n_bins = n_bins,
                    combined = combined, components = components,
                    combine = combine, weights = weights,
                    diagnostics = dtab, n_boot = n_boot, conf = conf,
                    threshold = threshold, stability = isTRUE(stability),
                    seed = seed,
                    n_eval_scenarios = length(unique(
                      utab$scenario[utab$split == "evaluation" &
                                      !utab$control])),
                    n_dev_scenarios = length(unique(
                      utab$scenario[utab$split == "development"]))),
    data = units), class = "benchmark_diagnostics")
  if (!is.null(bundle)) write_benchmark_bundle(out, bundle)
  out
}

# Prediction stability across replicates (internal; Grimmett et al. 2020).
# For every scenario and treatment with two or more replicates: the SD of
# the replicate predictions in each cell, added to the units as the
# diagnostic `replicate_sd` (higher = less stable = less reliable); and per
# scenario the mean pairwise Spearman correlation of the replicate maps, the
# mean SD and the mean error.
bench_add_stability <- function(units, error) {
  have <- unlist(lapply(units, function(u) u$diagnostics$diagnostic))
  if ("replicate_sd" %in% have) {
    stop("A diagnostic is already called 'replicate_sd': rename it, or ",
         "set `stability = FALSE`.", call. = FALSE)
  }
  grp <- vapply(units, function(u) paste(u$scenario, u$treatment,
                                         sep = " | "), character(1))
  rows <- list()
  for (g in unique(grp)) {
    i <- which(grp == g)
    if (length(i) < 2) next
    cells <- sort(unique(unlist(lapply(units[i], function(u) u$data$cell))))
    P <- vapply(units[i], function(u) {
      u$data$prediction[match(cells, u$data$cell)]
    }, numeric(length(cells)))
    nn <- rowSums(!is.na(P))
    sdv <- apply(P, 1, stats::sd, na.rm = TRUE)
    sdv[nn < 2] <- NA_real_
    sdv <- signif(sdv, 10)
    cm <- suppressWarnings(stats::cor(P, method = "spearman",
                                      use = "pairwise.complete.obs"))
    err <- vapply(units[i], function(u) mean(bench_error(u$data, error)),
                  numeric(1))
    for (j in i) {
      u <- units[[j]]
      u$data$diag_replicate_sd <- sdv[match(u$data$cell, cells)]
      u$diagnostics <- rbind(u$diagnostics, data.frame(
        diagnostic = "replicate_sd", direction = "higher_worse",
        support = NA_character_, stringsAsFactors = FALSE))
      units[[j]] <- u
    }
    rows[[length(rows) + 1]] <- data.frame(
      scenario = units[[i[1]]]$scenario, treatment = units[[i[1]]]$treatment,
      control = units[[i[1]]]$control, replicates = length(i),
      cells = length(cells),
      stability_cor = mean(cm[lower.tri(cm)], na.rm = TRUE),
      stability_sd = mean(sdv, na.rm = TRUE), error = mean(err),
      stringsAsFactors = FALSE)
  }
  list(units = units, table = bench_bind(rows))
}

# Does a less stable scenario have a larger error? Spearman correlation
# across scenarios of the mean replicate SD with the mean error, with a
# bootstrap interval over scenarios (internal)
bench_stability_test <- function(st, n_boot, conf, seed) {
  if (is.null(st) || !nrow(st)) return(NULL)
  out <- lapply(unique(st$treatment), function(tr) {
    z <- st[st$treatment == tr, , drop = FALSE]
    n <- nrow(z)
    rho <- if (n >= 3 && stats::sd(z$stability_sd) > 0 &&
               stats::sd(z$error) > 0) {
      stats::cor(z$stability_sd, z$error, method = "spearman")
    } else NA_real_
    lim <- c(NA_real_, NA_real_)
    if (n >= 5 && !is.na(rho)) {
      b <- with_seed(seed, vapply(seq_len(n_boot), function(r) {
        k <- sample.int(n, n, replace = TRUE)
        suppressWarnings(stats::cor(z$stability_sd[k], z$error[k],
                                    method = "spearman"))
      }, numeric(1)))
      lim <- stats::quantile(b, c((1 - conf) / 2, 1 - (1 - conf) / 2),
                             na.rm = TRUE, names = FALSE)
    }
    data.frame(treatment = tr, scenarios = n, rho = rho, lower = lim[1],
               upper = lim[2], stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

# Development/evaluation side of each unit (internal)
bench_split <- function(split, scen, dev_share, seed) {
  if (is.null(split)) return(rep("evaluation", length(scen)))
  if (identical(split, "auto")) {
    s <- unique(scen)
    n_dev <- floor(dev_share * length(s))
    dev <- if (n_dev > 0) with_seed(seed, sample(s, n_dev)) else character(0)
    return(ifelse(scen %in% dev, "development", "evaluation"))
  }
  ok <- c("development", "evaluation")
  if (!all(split %in% ok)) {
    stop("`split` values must be \"development\" or \"evaluation\".",
         call. = FALSE)
  }
  if (!is.null(names(split)) && all(scen %in% names(split))) {
    return(unname(split[scen]))
  }
  if (length(split) != length(scen)) {
    stop("`split` must be named by scenario or give one value per unit.",
         call. = FALSE)
  }
  both <- tapply(split, scen, function(z) length(unique(z)) > 1)
  if (any(both)) {
    stop("Scenario '", names(both)[both][1], "' has units on both sides of ",
         "the development/evaluation split. All replicates of a ",
         "species-landscape scenario must stay on one side, so that choices ",
         "made on development data cannot exploit repeated versions of the ",
         "same truth.", call. = FALSE)
  }
  unname(split)
}

# Local error of the prediction (internal), to 10 significant digits so
# that differences in the last bits (arithmetic, or reading the bundle on
# another platform) cannot reorder cells
bench_error <- function(d, error) {
  signif(switch(error,
                absolute = abs(d$prediction - d$truth),
                squared = (d$prediction - d$truth)^2,
                rank = abs(rank(d$prediction) - rank(d$truth)) / nrow(d)),
         10)
}

# A diagnostic oriented so that higher = less reliable (internal)
bench_oriented <- function(u, k) {
  v <- u$data[[paste0("diag_", k)]]
  if (is.null(v)) return(rep(NA_real_, nrow(u$data)))
  v <- signif(v, 10)
  if (u$diagnostics$direction[u$diagnostics$diagnostic == k] ==
      "higher_better") -v else v
}

# Mean error kept when the most reliable fractions are kept (internal)
bench_decision <- function(d, e, tie, retention) {
  n <- length(e)
  if (n < 10) return(data.frame(retained = retention, error_kept = NA_real_,
                                error_all = NA_real_,
                                improvement = NA_real_))
  o <- order(d, tie)
  cm <- cumsum(e[o])
  k <- pmax(1, ceiling(round(retention * n, 8)))
  kept <- cm[k] / k
  all_e <- mean(e)
  data.frame(retained = retention, error_kept = kept, error_all = all_e,
             improvement = all_e - kept)
}

# Response use: binned truth, prediction and diagnostic (internal)
bench_response <- function(d, env, diag, n_bins) {
  rows <- list()
  for (v in env) {
    x <- d[[paste0("env_", v)]]
    ok <- !is.na(x)
    br <- unique(stats::quantile(x[ok], seq(0, 1, length.out = n_bins + 1),
                                 names = FALSE))
    if (length(br) < 3) next
    b <- cut(x, br, include.lowest = TRUE)
    err <- abs(tapply(d$prediction, b, mean) - tapply(d$truth, b, mean))
    dg <- if (is.null(diag)) rep(NA_real_, length(err)) else
      tapply(diag, b, mean, na.rm = TRUE)
    rows[[length(rows) + 1]] <- data.frame(err = as.numeric(err),
                                           diag = as.numeric(dg))
  }
  r <- do.call(rbind, rows)
  if (is.null(r)) return(list(error_mean = NA_real_, score = NA_real_))
  ok <- !is.na(r$err) & !is.na(r$diag)
  sc <- if (!is.null(diag) && sum(ok) >= 5 && stats::sd(r$diag[ok]) > 0 &&
            stats::sd(r$err[ok]) > 0) {
    stats::cor(r$diag[ok], r$err[ok], method = "spearman")
  } else NA_real_
  list(error_mean = mean(r$err, na.rm = TRUE), score = sc)
}

# Model scores of one region (internal): no TSS
bench_model <- function(d, threshold) {
  mae <- mean(abs(d$prediction - d$truth))
  rho <- if (stats::sd(d$prediction) > 0 && stats::sd(d$truth) > 0) {
    stats::cor(d$prediction, d$truth, method = "spearman")
  } else NA_real_
  bias <- mean(d$prediction - d$truth)
  slope <- if (stats::sd(d$prediction) > 0) {
    unname(stats::coef(stats::lm(d$truth ~ d$prediction))[2])
  } else NA_real_
  sor <- jac <- NA_real_
  if ("occurrence" %in% names(d) && any(!is.na(d$occurrence))) {
    o <- d$occurrence
    ok <- !is.na(o)
    th <- if (is.null(threshold)) {
      k <- sum(o[ok])
      if (k > 0) sort(d$prediction[ok], decreasing = TRUE)[k] else Inf
    } else threshold
    p <- d$prediction[ok] >= th
    tp <- sum(p & o[ok] == 1)
    fp <- sum(p & o[ok] == 0)
    fn <- sum(!p & o[ok] == 1)
    if (tp + fp + fn > 0) {
      sor <- 2 * tp / (2 * tp + fp + fn)
      jac <- tp / (tp + fp + fn)
    }
  }
  data.frame(mae = mae, spearman = rho, sorensen = sor, jaccard = jac,
             calibration_bias = bias, calibration_slope = slope)
}

# Row-bind a list of data.frames, NULL when empty (internal)
bench_bind <- function(l) {
  l <- Filter(Negate(is.null), l)
  if (!length(l)) return(NULL)
  cols <- unique(unlist(lapply(l, names)))
  l <- lapply(l, function(z) {
    z[setdiff(cols, names(z))] <- NA
    z[cols]
  })
  out <- do.call(rbind, l)
  rownames(out) <- NULL
  out
}

# Mean over scenarios with a bootstrap interval over scenarios (internal)
bench_ci <- function(by_scen, n_boot, conf) {
  v <- by_scen[!is.na(by_scen)]
  if (!length(v)) return(c(mean = NA_real_, lower = NA_real_,
                           upper = NA_real_, n = 0))
  if (length(v) < 3) return(c(mean = mean(v), lower = NA_real_,
                              upper = NA_real_, n = length(v)))
  b <- replicate(n_boot, mean(sample(v, replace = TRUE)))
  a <- (1 - conf) / 2
  c(mean = mean(v), lower = unname(stats::quantile(b, a)),
    upper = unname(stats::quantile(b, 1 - a)), n = length(v))
}

# Scenario means (internal): average over replicates within a scenario
bench_scen <- function(tab, value, by) {
  tab <- tab[!is.na(tab[[value]]), , drop = FALSE]
  if (!nrow(tab)) {
    out <- as.data.frame(stats::setNames(replicate(length(by) + 2,
                                                   character(0),
                                                   simplify = FALSE),
                                         c("scenario", by, value)))
    out[[value]] <- numeric(0)
    return(out)
  }
  f <- stats::as.formula(paste(value, "~", paste(c("scenario", by),
                                                 collapse = " + ")))
  stats::aggregate(f, data = tab, FUN = mean, na.action = stats::na.omit)
}

# Headline table (internal)
bench_summary <- function(ep, ds, dtab, n_boot, conf) {
  if (is.null(ep) || !nrow(ep)) return(NULL)
  s1 <- bench_scen(ep, "score", c("diagnostic", "use", "treatment"))
  if (!nrow(s1)) s1 <- unique(cbind(ep[c("scenario", "diagnostic", "use",
                                         "treatment")], score = NA_real_))
  s2 <- if (!is.null(ds) && nrow(ds)) bench_scen(ds, "improvement",
                                                 c("diagnostic", "use",
                                                   "treatment")) else NULL
  grp <- unique(s1[c("diagnostic", "use", "treatment")])
  rows <- lapply(seq_len(nrow(grp)), function(i) {
    g <- grp[i, ]
    a <- s1[s1$diagnostic == g$diagnostic & s1$use == g$use &
              s1$treatment == g$treatment, "score"]
    ca <- bench_ci(a, n_boot, conf)
    cb <- c(mean = NA_real_, lower = NA_real_, upper = NA_real_)
    if (!is.null(s2)) {
      b <- s2[s2$diagnostic == g$diagnostic & s2$use == g$use &
                s2$treatment == g$treatment, "improvement"]
      if (length(b)) cb <- bench_ci(b, n_boot, conf)
    }
    data.frame(diagnostic = g$diagnostic, use = g$use,
               treatment = g$treatment,
               support = dtab$support[match(g$diagnostic, dtab$diagnostic)],
               scenarios = ca[["n"]],
               error_prediction = ca[["mean"]],
               error_prediction_lower = ca[["lower"]],
               error_prediction_upper = ca[["upper"]],
               decision = cb[["mean"]], decision_lower = cb[["lower"]],
               decision_upper = cb[["upper"]], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out[order(out$use, out$treatment, -out$error_prediction), ]
}

# Paired differences between diagnostics (internal)
bench_pairwise <- function(ep, ds, n_boot, conf) {
  if (is.null(ep) || !nrow(ep)) return(NULL)
  dg <- sort(unique(ep$diagnostic))
  if (length(dg) < 2) return(NULL)
  rows <- list()
  for (use in unique(ep$use)) for (tr in unique(ep$treatment)) {
    for (a in seq_along(dg)) for (b in seq_along(dg)) {
      if (a >= b) next
      one <- function(tab, val) {
        if (is.null(tab) || !nrow(tab)) return(NULL)
        x <- tab[tab$use == use & tab$treatment == tr, ]
        A <- x[x$diagnostic == dg[a], c("unit", "scenario", val)]
        B <- x[x$diagnostic == dg[b], c("unit", val)]
        m <- merge(A, B, by = "unit")
        if (!nrow(m)) return(NULL)
        m$diff <- m[[paste0(val, ".x")]] - m[[paste0(val, ".y")]]
        sc <- tapply(m$diff, m$scenario, mean, na.rm = TRUE)
        bench_ci(sc, n_boot, conf)
      }
      e1 <- one(ep, "score")
      if (is.null(e1)) next
      e2 <- one(ds, "improvement")
      rows[[length(rows) + 1]] <- data.frame(
        use = use, treatment = tr, first = dg[a], second = dg[b],
        scenarios = e1[["n"]],
        error_prediction_diff = e1[["mean"]],
        error_prediction_lower = e1[["lower"]],
        error_prediction_upper = e1[["upper"]],
        decision_diff = if (is.null(e2)) NA_real_ else e2[["mean"]],
        decision_lower = if (is.null(e2)) NA_real_ else e2[["lower"]],
        decision_upper = if (is.null(e2)) NA_real_ else e2[["upper"]],
        stringsAsFactors = FALSE)
    }
  }
  bench_bind(rows)
}

# The combined layer against the best component chosen on development
# data, scored on evaluation data (internal)
bench_combined <- function(ep, ds, combined, components, n_boot, conf) {
  rows <- list()
  for (use in unique(ep$use)) {
    dev <- ep[ep$use == use & ep$split == "development" &
                ep$diagnostic %in% components, ]
    if (!nrow(dev)) {
      best <- NA_character_
      chosen_on <- "no development scenarios"
    } else {
      m <- tapply(bench_scen(dev, "score", "diagnostic")$score,
                  bench_scen(dev, "score", "diagnostic")$diagnostic, mean)
      best <- names(m)[which.max(m)]
      chosen_on <- "development"
    }
    ev <- ep[ep$use == use & ep$split == "evaluation", ]
    if (is.na(best) || !nrow(ev)) {
      rows[[length(rows) + 1]] <- data.frame(
        use = use, best_component = best, chosen_on = chosen_on,
        scenarios = 0, error_prediction_diff = NA_real_,
        error_prediction_lower = NA_real_, error_prediction_upper = NA_real_,
        decision_diff = NA_real_, decision_lower = NA_real_,
        decision_upper = NA_real_, verdict = "not tested",
        stringsAsFactors = FALSE)
      next
    }
    pair <- function(tab, val) {
      if (is.null(tab) || !nrow(tab)) return(NULL)
      x <- tab[tab$use == use & tab$split == "evaluation", ]
      A <- x[x$diagnostic == combined, c("unit", "scenario", val)]
      B <- x[x$diagnostic == best, c("unit", val)]
      mm <- merge(A, B, by = "unit")
      if (!nrow(mm)) return(NULL)
      sc <- tapply(mm[[paste0(val, ".x")]] - mm[[paste0(val, ".y")]],
                   mm$scenario, mean, na.rm = TRUE)
      bench_ci(sc, n_boot, conf)
    }
    a <- pair(ep, "score")
    b <- pair(ds, "improvement")
    verdict <- if (is.null(a) || is.na(a[["lower"]])) "too few scenarios"
    else if (a[["lower"]] > 0) "combination better"
    else if (a[["upper"]] < 0) "combination worse"
    else "no clear difference"
    rows[[length(rows) + 1]] <- data.frame(
      use = use, best_component = best, chosen_on = chosen_on,
      scenarios = if (is.null(a)) 0 else a[["n"]],
      error_prediction_diff = if (is.null(a)) NA_real_ else a[["mean"]],
      error_prediction_lower = if (is.null(a)) NA_real_ else a[["lower"]],
      error_prediction_upper = if (is.null(a)) NA_real_ else a[["upper"]],
      decision_diff = if (is.null(b)) NA_real_ else b[["mean"]],
      decision_lower = if (is.null(b)) NA_real_ else b[["lower"]],
      decision_upper = if (is.null(b)) NA_real_ else b[["upper"]],
      verdict = verdict, stringsAsFactors = FALSE)
  }
  bench_bind(rows)
}

# Negative controls (internal): scores, and the error of the cells kept at
# half the map relative to all cells (1 = no better than random)
bench_controls <- function(ep, dec) {
  if (is.null(ep) || !nrow(ep)) return(NULL)
  s <- stats::aggregate(score ~ diagnostic + use, data = ep, FUN = mean)
  if (!is.null(dec) && nrow(dec)) {
    half <- dec[abs(dec$retained - 0.5) < 1e-9, ]
    if (!nrow(half)) half <- dec[dec$retained == min(dec$retained), ]
    half$ratio <- half$error_kept / half$error_all
    r <- stats::aggregate(ratio ~ diagnostic + use, data = half, FUN = mean)
    s <- merge(s, r, by = c("diagnostic", "use"), all.x = TRUE)
  } else s$ratio <- NA_real_
  names(s)[names(s) == "score"] <- "error_prediction"
  names(s)[names(s) == "ratio"] <- "kept_error_ratio"
  s
}

#' Contrasts of the truncation scenario set
#'
#' The treatment pairs of [truncation_scenario_set()] whose paired
#' differences [benchmark_diagnostics()] reports (`contrasts`). Each
#' isolates one effect:
#' * `background_expansion`: truncated records with a wide against a narrow
#'   background, the effect of widening the background with no new presence
#'   information;
#' * `occurrence_coverage`: environmentally supplemented against truncated
#'   records, on the same wide background, the benefit of occurrence
#'   coverage apart from background extent;
#' * `correction`: corrected against uncorrected truncated records, on the
#'   same background, the correction's own effect;
#' * `correction_vs_random`: correction against random deletion of the
#'   same number of records, whether the gain exceeds the effect of a
#'   smaller sample;
#' * `polygon_vs_area`, `polygon_vs_environment`: the proposed area polygon
#'   against area-matched and environmentally matched alternatives, whether
#'   its geometry contributes beyond size or environmental coverage (only
#'   with `polygons`);
#' * `<treatment>_vs_full`: every treatment against the full-information
#'   fit, how much of the truncation-induced loss remains.
#'
#' @param polygons Include the polygon contrasts.
#' @return A named list of pairs of treatment names (first minus second).
#' @references Pili, A.N., Leroy, B., Zurell, D. (2025) Correcting
#'   environmental sampling bias improves transferability of species
#'   distribution models. *Ecography* 2025, e08002. \doi{10.1002/ecog.08002}
#' @export
#' @examples
#' names(truncation_contrasts())
truncation_contrasts <- function(polygons = FALSE) {
  out <- list(
    background_expansion = c("truncated_wide", "truncated_narrow"),
    occurrence_coverage = c("supplemented_wide", "truncated_wide"),
    correction = c("corrected_wide", "truncated_wide"),
    correction_vs_random = c("corrected_wide", "random_deletion_wide"))
  if (polygons) {
    out$polygon_vs_area <- c("polygon_proposed", "polygon_area_matched")
    out$polygon_vs_environment <- c("polygon_proposed",
                                    "polygon_environment_matched")
  }
  tr <- unique(c(unlist(out)))
  for (t in tr) out[[paste0(t, "_vs_full")]] <- c(t, "full")
  out
}

# Paired treatment contrasts of model error (internal)
bench_contrasts <- function(mod, contrasts, n_boot, conf) {
  if (is.null(mod) || !nrow(mod)) return(NULL)
  if (!is.list(contrasts) || is.null(names(contrasts))) {
    stop("`contrasts` must be a named list of pairs of treatments.",
         call. = FALSE)
  }
  mod$err <- ifelse(mod$use == "response", mod$response_error, mod$mae)
  rows <- list()
  for (nm in names(contrasts)) {
    pr <- contrasts[[nm]]
    for (use in unique(mod$use)) {
      x <- mod[mod$use == use, ]
      A <- x[x$treatment == pr[1], c("scenario", "replicate", "err")]
      B <- x[x$treatment == pr[2], c("scenario", "replicate", "err")]
      m <- merge(A, B, by = c("scenario", "replicate"))
      if (!nrow(m)) next
      m$diff <- m$err.x - m$err.y
      sc <- tapply(m$diff, m$scenario, mean)
      ci <- bench_ci(sc, n_boot, conf)
      rec <- NA_real_
      Fu <- x[x$treatment == "full", c("scenario", "replicate", "err")]
      if (nrow(Fu) && pr[2] != "full") {
        mf <- merge(m, Fu, by = c("scenario", "replicate"))
        gap <- mf$err.y - mf$err
        if (nrow(mf) && mean(gap) > 0) rec <- mean(-mf$diff) / mean(gap)
      }
      rows[[length(rows) + 1]] <- data.frame(
        contrast = nm, first = pr[1], second = pr[2], use = use,
        replicates = nrow(m), scenarios = ci[["n"]],
        error_first = mean(m$err.x), error_second = mean(m$err.y),
        difference = ci[["mean"]], lower = ci[["lower"]],
        upper = ci[["upper"]], recovered = rec, stringsAsFactors = FALSE)
    }
  }
  bench_bind(rows)
}

#' @export
print.benchmark_diagnostics <- function(x, digits = 2, ...) {
  s <- x$settings
  u <- x$units
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  f <- function(z) formatC(z, digits = digits, format = "f")
  ci <- function(m, l, h) paste0(f(m), ifelse(!is.na(l),
    paste0(" [", f(l), ", ", f(h), "]"), " [too few scenarios]"))
  cat("Benchmark of diagnostics: ", length(unique(u$scenario)),
      " scenarios (", s$n_dev_scenarios, " development, ",
      s$n_eval_scenarios, " evaluation), ", nrow(u), " units, ",
      length(unique(u$treatment)), " treatment(s)",
      if (any(u$control)) paste0(", ", length(unique(
        u$scenario[u$control])), " negative control(s)"), "\n\nIN SHORT\n",
      sep = "")
  sm <- x$summary
  if (!is.null(sm) && nrow(sm)) {
    for (use in unique(sm$use)) {
      z <- sm[sm$use == use, ]
      z <- z[order(-z$error_prediction), ]
      top <- utils::head(z, 3)
      say(paste0(use, ": error prediction (Spearman with local error, mean ",
                 "over scenarios [", 100 * s$conf, "% interval]) ",
                 paste(paste0(top$diagnostic, if (length(unique(
                   z$treatment)) > 1) paste0(" (", top$treatment, ")"), " ",
                   ci(top$error_prediction, top$error_prediction_lower,
                      top$error_prediction_upper)), collapse = "; "),
                 if (use != "response") paste0(". Decision value (error ",
                   "removed beyond random exclusion of the same area, ",
                   "averaged over the retained fractions): ",
                   paste(paste0(top$diagnostic, " ",
                                ci(top$decision, top$decision_lower,
                                   top$decision_upper)), collapse = "; "))
                 else "", "."))
    }
    flat <- sm[!is.na(sm$error_prediction_lower) &
                 sm$error_prediction_lower <= 0 &
                 sm$error_prediction_upper >= 0, ]
    if (nrow(flat)) {
      say(paste0("No evidence that these predict local error (interval ",
                 "includes 0): ", paste(unique(paste0(flat$diagnostic, " (",
                                                      flat$use, ")")),
                                        collapse = ", "), "."))
    }
    sup <- sm[!is.na(sm$support), ]
    if (length(unique(sup$support)) > 1) {
      say("Diagnostics built from presences alone and from the full training sample are listed apart in x$summary (column support); compare them within each treatment.")
    }
  }
  ct <- x$combined_test
  if (!is.null(ct)) {
    for (k in seq_len(nrow(ct))) {
      z <- ct[k, ]
      say(paste0("Combined layer, ", z$use, ": against the best single ",
                 "component on development data (", z$best_component,
                 "), on held-out scenarios: ", z$verdict, " (difference in ",
                 "error prediction ", ci(z$error_prediction_diff,
                                        z$error_prediction_lower,
                                        z$error_prediction_upper), ")."))
    }
  }
  if (!is.null(x$stability_test)) {
    for (k in seq_len(nrow(x$stability_test))) {
      z <- x$stability_test[k, ]
      st <- x$stability[x$stability$treatment == z$treatment &
                          !x$stability$control, ]
      scored <- !is.null(sm) && any(sm$diagnostic == "replicate_sd" &
                                      !is.na(sm$error_prediction))
      say(paste0("Prediction stability", if (nrow(x$stability_test) > 1)
        paste0(" (", z$treatment, ")"), ": replicate maps of a scenario ",
        "agree with a mean Spearman of ", f(mean(st$stability_cor)), ". ",
        if (is.na(z$rho)) paste0(
          "Whether a larger spread between replicates goes with a larger ",
          "error cannot be judged: fewer than 3 scenarios, or the spread ",
          "or the error does not vary between them.") else paste0(
            "Across ", z$scenarios, " scenarios, a larger spread between ",
            "replicates goes with a larger error at rho ",
            ci(z$rho, z$lower, z$upper), if (!is.na(z$lower)) {
              if (z$lower > 0) paste0(": stability is a usable, truth-free ",
                                      "sign of accuracy here") else
                ": no evidence that stability signals accuracy"
            }, "."),
        if (scored) paste0(" Per cell, the spread is scored above as the ",
                           "diagnostic replicate_sd.") else
          paste0(" Per cell, the spread (diagnostic replicate_sd) does not ",
                 "vary enough to be scored.")))
    }
  }
  if (!is.null(x$controls)) {
    cc <- x$controls[x$controls$use != "response", ]
    if (nrow(cc)) {
      say(paste0("Negative control (same predictors, different ",
                 "probabilities): the cells each diagnostic keeps as most ",
                 "reliable at half the map have ", paste(paste0(
                   cc$diagnostic, " ", f(cc$kept_error_ratio), " x"),
                   collapse = ", "), " the average error (1 = no better than ",
                 "random). Near 1 means it credits these cells with no ",
                 "reliability it cannot see; below 1 would mean it detects ",
                 "something about the mechanism, worth checking."))
    }
  }
  if (!is.null(x$contrasts)) {
    cn <- x$contrasts[!grepl("_vs_full$", x$contrasts$contrast), ]
    for (nm in unique(cn$contrast)) {
      z <- cn[cn$contrast == nm, ]
      say(paste0(nm, " (", z$first[1], " - ", z$second[1], ", model error; ",
                 "negative = first better): ", paste(paste0(z$use, " ",
                   ci(z$difference, z$lower, z$upper)), collapse = "; "),
                 "."))
    }
  }
  if (any(!is.na(u$prevalence_target))) {
    dd <- u[!is.na(u$prevalence_target), ]
    rel <- abs(dd$prevalence_truth - dd$prevalence_target) /
      pmax(dd$prevalence_target, 1e-9)
    if (any(rel > 0.2)) {
      say(paste0("Warning: the achieved prevalence differs from the target ",
                 "by more than 20% in ", sum(rel > 0.2), " unit(s) (x$units ",
                 "gives both); report the achieved prevalence."))
    }
  }
  if (s$n_eval_scenarios < 5) {
    say(paste0("Warning: ", s$n_eval_scenarios, " evaluation scenario(s); ",
               "intervals over fewer than 5 scenarios are unreliable (preENM ",
               "default, not from the literature)."))
  }
  cat("\n")
  say(paste0("Headline numbers are paired across scenarios, not pooled ",
             "over cells; models are scored by Sorensen and Jaccard ",
             "similarity, not TSS, and calibration apart (x$model)."))
  say(paste0("Independent Bernoulli occurrences omit dispersal and ",
             "population processes, so passing a simple benchmark does not ",
             "establish robustness (Grimmett et al. 2021); a result on an ",
             "ideal virtual landscape is not a requirement for field data."))
  invisible(x)
}

#' Plot a benchmark of diagnostics
#'
#' `type = "decision"`: for each diagnostic, how much error is removed by
#' masking the cells it distrusts, beyond masking the same share of the map
#' at random (0 = no better than random), against the share of the map kept,
#' mean over scenarios with intervals. `type = "error"`: the error
#' prediction score of each diagnostic per use, with intervals.
#' `type = "contrasts"`: the paired differences of the treatment contrasts.
#'
#' @param x A [benchmark_diagnostics()] result.
#' @param type `"decision"`, `"error"` or `"contrasts"`.
#' @param use For `"decision"`, the use (region) to draw.
#' @param base_size Base font size.
#' @param file Optional file path(s) to save the figure; the format follows
#'   the extension, and a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (at 300 pixels
#'   per inch).
#' @return A ggplot object.
#' @references Velazco, S.J.E., Rose, M.B., De Marco, P., Regan, H.M.,
#'   Franklin, J. (2024) How far can I extrapolate my species distribution
#'   model? Exploring Shape, a novel method. *Ecography* 2024, e06992.
#'   \doi{10.1111/ecog.06992}
#' @export
#' @examples
#' units <- lapply(1:4, function(s) {
#'   sim <- simulate_enm_data(seed = s)
#'   err <- abs(sim$models[["GLM"]] - sim$truth)
#'   benchmark_unit(paste0("s", s), sim$truth, sim$models[["GLM"]],
#'                  diagnostics = list(ideal = err,
#'                                     noise = terra::init(err, "cell") %% 13))
#' })
#' b <- benchmark_diagnostics(units, split = NULL, n_boot = 200)
#' plot_benchmark_diagnostics(b)
plot_benchmark_diagnostics <- function(x, type = c("decision", "error",
                                                   "contrasts"),
                                       use = "within", base_size = 11,
                                       file = NULL, width = 2100,
                                       height = 1500) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "benchmark_diagnostics")) {
    stop("`x` must come from benchmark_diagnostics().", call. = FALSE)
  }
  type <- match.arg(type)
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  conf <- x$settings$conf
  if (type == "decision") {
    d <- x$decision
    if (is.null(d)) stop("No decision results.", call. = FALSE)
    d <- d[!d$control & d$use == use, ]
    if (!nrow(d)) stop("No decision results for use '", use, "'.",
                       call. = FALSE)
    s <- stats::aggregate(improvement ~ scenario + diagnostic + retained,
                          data = d, FUN = mean)
    g <- unique(s[c("diagnostic", "retained")])
    rows <- lapply(seq_len(nrow(g)), function(i) {
      v <- s$improvement[s$diagnostic == g$diagnostic[i] &
                           s$retained == g$retained[i]]
      ci <- bench_ci(v, x$settings$n_boot, conf)
      data.frame(diagnostic = g$diagnostic[i], retained = g$retained[i],
                 mean = ci[["mean"]], lower = ci[["lower"]],
                 upper = ci[["upper"]])
    })
    p <- do.call(rbind, rows)
    nd <- length(unique(p$diagnostic))
    pal <- if (nd <= 8) c("#1b9e77", "#d95f02", "#7570b3", "#e7298a",
                          "#66a61e", "#e6ab02", "#a6761d", "#666666")[
                            seq_len(nd)] else
                              grDevices::hcl.colors(nd, "Dark 3")
    ns <- length(unique(s$scenario))
    return(ggplot2::ggplot(p, ggplot2::aes(.data$retained, .data$mean,
                                           colour = .data$diagnostic)) +
      ggplot2::geom_hline(yintercept = 0, colour = muted, linewidth = 0.4) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower,
                                        ymax = .data$upper,
                                        fill = .data$diagnostic),
                           alpha = 0.15, colour = NA, na.rm = TRUE) +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::geom_point(size = 1.6) +
      ggplot2::scale_colour_manual(values = pal, name = NULL) +
      ggplot2::scale_fill_manual(values = pal, guide = "none") +
      ggplot2::labs(x = "Share of the map kept (the cells each diagnostic trusts most)",
                    y = "Error removed beyond masking at random",
                    title = paste0("Decision value of each diagnostic (",
                                   use, ")"),
                    subtitle = paste0("Mean over ", ns, " scenarios; band: ",
                                      100 * conf, "% interval\n0 = no better ",
                                      "than masking the same share of the ",
                                      "map at random")) +
      theme_enm(base_size, ink, muted))
  }
  if (type == "error") {
    s <- x$summary
    if (is.null(s) || !nrow(s)) stop("No summary.", call. = FALSE)
    s$label <- if (length(unique(s$treatment)) > 1)
      paste0(s$diagnostic, " (", s$treatment, ")") else s$diagnostic
    return(ggplot2::ggplot(s, ggplot2::aes(.data$error_prediction,
                                           .data$label)) +
      ggplot2::geom_vline(xintercept = 0, colour = muted, linewidth = 0.4) +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$error_prediction_lower,
                                          xmax = .data$error_prediction_upper),
                             width = 0.25, colour = "#d95f02",
                             orientation = "y", na.rm = TRUE) +
      ggplot2::geom_point(colour = "#1b9e77", size = 2.4) +
      ggplot2::facet_wrap(~use) +
      ggplot2::labs(x = "Spearman correlation with local error",
                    y = NULL, title = "Error prediction",
                    subtitle = paste0("Mean over scenarios; bars: ",
                                      100 * conf, "% interval")) +
      theme_enm(base_size, ink, muted))
  }
  cn <- x$contrasts
  if (is.null(cn)) stop("No contrasts.", call. = FALSE)
  cn <- cn[!grepl("_vs_full$", cn$contrast), ]
  ggplot2::ggplot(cn, ggplot2::aes(.data$difference, .data$contrast)) +
    ggplot2::geom_vline(xintercept = 0, colour = muted, linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lower,
                                        xmax = .data$upper),
                           width = 0.25, colour = "#d95f02",
                           orientation = "y", na.rm = TRUE) +
    ggplot2::geom_point(colour = "#1b9e77", size = 2.4) +
    ggplot2::facet_wrap(~use) +
    ggplot2::labs(x = "Paired difference in model error (first - second)",
                  y = NULL, title = "Treatment contrasts",
                  subtitle = paste0("Negative: the first treatment has less ",
                                    "error; bars: ", 100 * conf,
                                    "% interval over scenarios")) +
    theme_enm(base_size, ink, muted)
}
