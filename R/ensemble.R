# Ensembles of model predictions ------------------------------------------------------

#' Combine model predictions into an ensemble, with their disagreement
#'
#' Takes the prediction rasters of several models (from any software) and an
#' evaluation or selection, and returns the ensemble prediction together with
#' how much the models disagree in every cell. The disagreement is as much
#' the result as the ensemble: where the models disagree, the ensemble is
#' an average of different answers, not a confident prediction.
#'
#' **Which models.** By default only the models chosen by the evaluation:
#' the `selected` models of [select_models()], or the Pareto front
#' (`pareto_front == 1`) of [evaluate_models()]. Dominated or unselected
#' models are left out (`use = "all"` keeps every model of the
#' evaluation). Without an evaluation every supplied model is used.
#'
#' **How they are combined** (`method`):
#' * `"pcam"` (default): the median of the half of the models closest to
#'   their common trend: a principal component analysis of the model
#'   predictions (on a sample of cells) is computed and the models with the
#'   highest loadings on the first component, the consensus axis, are kept
#'   (Thuiller 2004; Araujo et al. 2005). It is a choice oriented to the
#'   consensus of the models, and how it compares with other methods
#'   depends on the study: Zhu et al. (2021) found it the most reliable
#'   consensus in transfers to new areas, whereas Marmion et al. (2009),
#'   with eight algorithms and 28 threatened plants, found the unweighted
#'   mean of all models and the weighted average significantly more robust
#'   than the median of the models selected by the PCA, by AUC. No study
#'   has shown that PCAm recovers a continuous suitability that generated
#'   the data better than an unweighted mean or median, and none gives a
#'   condition under which the mean or median should be preferred: compare
#'   them on your models with [ensemble_scenarios()]. Needs at least three
#'   models; with fewer, the default falls back to the median. In detail:
#'   the predictions of the `n` models at the sampled cells are centred and
#'   scaled, so the PCA is that of their correlation matrix and models with
#'   different spreads of values count alike; the first axis is oriented so
#'   that its loadings sum to a positive value; the `ceiling(n / 2)` models
#'   with the highest loadings are kept, and the ensemble is their median
#'   in every cell. `pc_share` gives the share of variance of each axis: a
#'   first axis that explains little means there is hardly a common trend
#'   to follow, and the printout warns below 50% (see "How strong must the
#'   consensus axis be" below); [plot_ensemble_pca()] shows the loadings.
#' * `"median"`: the median prediction per cell; robust to a single model
#'   with extreme values.
#' * `"mean"`: the unweighted mean.
#' * `"weighted"`: the mean weighted by the compromise score of the
#'   evaluation, `1 - distance`, where `distance` is the normalised distance
#'   of the model to the ideal point on the evaluation criteria (as in
#'   [evaluate_models()] and [pareto_rank()]; all models of the evaluation
#'   define the scale), or by your own `weights`.
#'
#' **Why weighting is not the default.** Weights based on how well models
#' predict the data they were evaluated on reward interpolation, which is
#' not the same as predicting new areas or periods: in transfers across
#' continents, consensus models weighted by AUC on held-out data were worse
#' than the median of the models closest to their common trend (PCAm), and
#' the mean was pulled by models with extreme predictions (Zhu et al. 2021).
#' With spatially separated folds (see [fold_report()]) the evaluation is
#' closer to a transfer, but the evaluation criteria still do not measure
#' transferability.
#'
#' **How strong must the consensus axis be.** The printout warns when the
#' first axis explains less than `pc_warn` (default 50%) of the variance of
#' the standardised predictions; the default is a preENM default, not from
#' the literature, and can be changed here or in `print()`. Such an axis is
#' a reason to compare the methods with [ensemble_scenarios()], not a
#' reason to abandon PCAm: in a PCA of the range shifts of 116 British
#' breeding birds projected by 16 models, Araujo et al. (2005) found a
#' consensus axis explaining 29.9% of the variation, and the models
#' selected on it still agreed significantly better with the observed
#' range changes. preENM does not switch
#' to another method on its own, because no rule based on the first axis
#' has been validated. The share of variance measures how much of the
#' variation among the models lies along one axis; whether the consensus
#' is reliable also depends on the biases of the models and on how
#' dependent they are, so a strong axis can coexist with an error that
#' the models share.
#'
#' **Disagreement.** For the models used, per cell: the standard deviation
#' of their predictions (`sd`) and the coefficient of variation (`cv` =
#' sd / mean; `NA` where the mean is 0). The printout summarises where the
#' models disagree: overall, by level of the ensemble prediction, the area
#' above levels of disagreement, and which model departs most from the
#' ensemble.
#'
#' **Large rasters.** The rasters are read from disk and combined block by
#' block by terra, so stacks larger than memory work (above `big_cells`
#' cells every intermediate layer goes to temporary files); give `filename` to
#' write the result to a GeoTIFF (otherwise terra keeps it in memory when
#' it fits and in temporary files when it does not). The PCA of `"pcam"`
#' and the summaries use a random sample of `n_sample` cells.
#'
#' **Disagreement, not total uncertainty.** `sd` and the other spread layers
#' measure model disagreement among the predictions given. They leave out the
#' uncertainty of the records, of the predictors, of each model's parameters
#' and of the future climate; see [partition_uncertainty()] and
#' [extrapolation_risk()]. Because they measure variation among the
#' predictions supplied, they may not reveal a bias that the models share
#' (for example from the same records, the same predictors or similar
#' algorithms). That is the case in which combining models does not repair
#' their error, and low disagreement there is no sign of accuracy. No
#' published study has established a calibrated relationship between the
#' spread in a cell and the error of the prediction there.
#'
#' @param models Prediction rasters: a [terra::SpatRaster] with one layer
#'   per model (layer names = model names), or raster files and/or folders
#'   (model names = file names without extension; with `pattern` and
#'   `recursive` as in [crop_rasters()]). All must share the same grid.
#' @param evaluation Optional result of [select_models()] or
#'   [evaluate_models()] (or [evaluate_cv()] passed through
#'   [select_models()]); its `model` names must match the rasters.
#' @param method `"pcam"` (default), `"median"`, `"mean"` or `"weighted"`.
#' @param rescale Bring every model to the 0-1 scale before combining.
#'   `TRUE` recognises the scale of each model from its largest value;
#'   `FALSE` keeps the values and warns; a number, or one per model, states
#'   the scale, e.g. `rescale = 1000` for biomod2. State it for maps of a
#'   projection in which some models predict little; see *Prediction scales* in
#'   [extract_predictions()].
#' @param use `"selected"` (default; the Pareto front for an
#'   [evaluate_models()] result) or `"all"` models of the evaluation.
#' @param weights Optional named weights for `method = "weighted"` (names =
#'   models); default: the compromise score of the evaluation.
#' @param filename Optional GeoTIFF for the result (layers `ensemble`,
#'   `sd`, `cv`).
#' @param overwrite Overwrite `filename`.
#' @param n_sample Number of cells sampled for the PCA of `"pcam"` and for
#'   the summaries.
#' @param levels Levels of `sd` for the area summary (for predictions on
#'   the 0-1 scale; preENM defaults, not from the literature).
#' @param pattern,recursive File search in folders, as in [crop_rasters()].
#' @param seed Seed for the cell sample.
#' @param pc_warn For `"pcam"`: the printout warns when the first
#'   principal component explains less than this share of the variance
#'   (default 0.5, a preENM default, not from the literature; 0 never
#'   warns). Stored in the result; `print(x, pc_warn = )` overrides it.
#' @param big_cells Rasters with more cells are combined with every
#'   intermediate layer in temporary files (terra option `todisk`), so
#'   memory use stays bounded.
#' @return A list of class `enm_ensemble`: `raster` (a
#'   [terra::SpatRaster] with layers `ensemble`, `sd` and `cv`), `models`
#'   (the models used), `left_out`, `method`, `weights` (for `"weighted"`),
#'   `loadings` (for `"pcam"`: loading of each model on the consensus axis
#'   and whether it was kept), `pc_share` (for `"pcam"`: share of variance
#'   of each principal component), `summary` (quantiles of `sd` and `cv`),
#'   `by_level` (mean `sd` per class of the ensemble prediction), `area`
#'   (area with `sd` above each level, km^2 and share), `departure` (mean
#'   absolute difference of each model from the ensemble), `scales` (the
#'   recognised scale of each model and what it was divided by),
#'   `scale01` (whether the predictions are on the 0-1 scale) and
#'   `pc_warn`.
#' @references Zhu, G., Fan, J., Peterson, A.T. (2021) Cautions in weighting
#'   individual ecological niche models in ensemble forecasting. *Ecological
#'   Modelling* 448, 109502. \doi{10.1016/j.ecolmodel.2021.109502}
#'
#'   Thuiller, W. (2004) Patterns and uncertainties of species' range shifts
#'   under climate change. *Global Change Biology* 10, 2020-2027.
#'   \doi{10.1111/j.1365-2486.2004.00859.x}
#'
#'   Araujo, M.B., Whittaker, R.J., Ladle, R.J., Erhard, M. (2005) Reducing
#'   uncertainty in projections of extinction risk from climate change.
#'   *Global Ecology and Biogeography* 14, 529-538.
#'   \doi{10.1111/j.1466-822X.2005.00182.x}
#'
#'   Marmion, M., Parviainen, M., Luoto, M., Heikkinen, R.K., Thuiller, W.
#'   (2009) Evaluation of consensus methods in predictive species
#'   distribution modelling. *Diversity and Distributions* 15, 59-69.
#'   \doi{10.1111/j.1472-4642.2008.00491.x}
#' @seealso [plot_ensemble()], [select_models()], [evaluate_models()]
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' ev <- evaluate_models(sim$models, sim$presence, sim$absence)
#' sel <- select_models(ev, plot = FALSE)
#' ens <- ensemble_models(sim$models, sel)
#' ens
#' plot_ensemble(ens)
ensemble_models <- function(models, evaluation = NULL,
                            method = c("pcam", "median", "mean", "weighted"),
                            use = c("selected", "all"), weights = NULL,
                            filename = NULL, overwrite = FALSE,
                            n_sample = 1e5, levels = c(0.1, 0.2),
                            pattern = "\\.tif{1,2}$", recursive = FALSE,
                            seed = 1, big_cells = 1e7, rescale = TRUE,
                            pc_warn = 0.5) {
  check_pc_warn(pc_warn)
  default_method <- missing(method)
  method <- match.arg(method)
  use <- match.arg(use)
  x <- ensemble_stack(models, pattern, recursive)
  available <- names(x)

  # models to use
  ch <- ens_choose(available, evaluation, use)
  chosen <- ch$chosen
  left_out <- ch$left_out
  score <- ch$score
  x <- x[[chosen]]
  # large stacks: keep intermediate layers in temporary files, so memory
  # stays bounded however many layers are combined
  if (terra::ncell(x) > big_cells) {
    old <- terra::terraOptions(print = FALSE)$todisk
    terra::terraOptions(todisk = TRUE)
    on.exit(terra::terraOptions(todisk = old), add = TRUE)
  }
  n <- length(chosen)
  if (n == 1) {
    warning("Only one model (", chosen, "): the ensemble is that model ",
            "and there is no disagreement to measure.", call. = FALSE)
  }

  # cell sample (PCA, summaries)
  smp <- with_seed(seed, sample_complete(x, n_sample))
  if (!nrow(smp)) stop("No cell has predictions of all models.",
                       call. = FALSE)
  # one scale for all models (0-1, 0-100 and 0-1000 outputs)
  h <- harmonise_scales(as.data.frame(smp), rescale, "prediction rasters",
                        ranges = layer_ranges(x))
  div <- h$divisor[chosen]
  if (any(div != 1)) {
    x <- x / unname(div)
    names(x) <- chosen
    smp <- sweep(smp, 2, div, "/")
  }
  if (method == "pcam" && n < 3 && default_method) {
    message("Fewer than three models: the median is used instead of PCAm.")
    method <- "median"
  }

  w <- NULL
  loadings <- NULL
  pc_share <- NULL
  if (method == "weighted") w <- ens_weights(weights, score, chosen)
  members <- chosen
  if (method == "pcam") {
    pm <- pcam_members(smp)
    members <- pm$members
    loadings <- pm$loadings
    pc_share <- pm$pc_share
  }

  # combine (block by block, on disk when needed)
  ens <- switch(method,
                median = terra::median(x),
                mean = terra::mean(x),
                pcam = if (length(members) == 1) x[[members]] else
                  terra::median(x[[members]]),
                weighted = if (sum(w > 0) == 1) x[[names(w)[w > 0]]] else
                  terra::weighted.mean(x[[names(w)[w > 0]]],
                                       w = unname(w[w > 0])))
  if (n > 1) {
    # deviations from the mean, after shifting by the first model (the
    # standard deviation does not change): exactly 0 for identical models
    y <- x - x[[1]]
    sdv <- sqrt(sum((y - terra::mean(y))^2) / (n - 1))
    mn <- terra::mean(x)
    cvv <- terra::ifel(mn == 0, NA, sdv / mn)
  } else {
    sdv <- ens * 0
    cvv <- ens * 0
  }
  out <- c(ens, sdv, cvv)
  names(out) <- c("ensemble", "sd", "cv")
  if (!is.null(filename)) {
    out <- terra::writeRaster(out, filename, overwrite = overwrite,
                              gdal = c("COMPRESS=LZW", "TILED=YES",
                                       "BIGTIFF=IF_SAFER"))
  }

  # summaries on the sample
  e_s <- ens_combine(smp, method, members, w)
  sd_s <- if (n > 1) apply(smp, 1, stats::sd) else rep(0, nrow(smp))
  mn_s <- rowMeans(smp)
  cv_s <- ifelse(mn_s == 0, NA_real_, sd_s / mn_s)
  scale01 <- all(smp >= 0 & smp <= scale_tolerance)
  probs <- c(0.5, 0.9, 0.99, 1)
  summ <- data.frame(statistic = c("sd", "cv"),
                     rbind(stats::quantile(sd_s, probs, names = FALSE),
                           stats::quantile(cv_s, probs, na.rm = TRUE,
                                           names = FALSE)))
  names(summ)[-1] <- c("median", "q90", "q99", "max")
  rg <- range(e_s)
  br <- if (scale01) c(seq(0, 0.8, by = 0.2), max(1, rg[2])) else
    seq(rg[1], rg[2], length.out = 6)
  cls <- cut(e_s, br, include.lowest = TRUE,
             labels = paste(signif(br[-length(br)], 2), signif(br[-1], 2),
                            sep = "-"))
  by_level <- data.frame(
    ensemble = levels(cls),
    share_of_area = as.vector(table(cls)) / length(cls),
    mean_sd = as.vector(tapply(sd_s, cls, mean)),
    stringsAsFactors = FALSE)
  by_level <- by_level[by_level$share_of_area > 0, , drop = FALSE]
  departure <- data.frame(
    model = chosen,
    mean_abs_diff = colMeans(abs(smp - e_s)),
    member = chosen %in% members, stringsAsFactors = FALSE)
  departure <- departure[order(-departure$mean_abs_diff), , drop = FALSE]
  rownames(departure) <- NULL

  # area above each disagreement level (exact, on the raster)
  area <- NULL
  if (scale01 && n > 1) {
    cs <- terra::cellSize(sdv, mask = TRUE, unit = "km")
    tot <- terra::global(cs, "sum", na.rm = TRUE)[[1]]
    area <- do.call(rbind, lapply(levels, function(l) {
      a <- terra::global(terra::ifel(sdv > l, cs, 0), "sum",
                         na.rm = TRUE)[[1]]
      data.frame(sd_above = l, area_km2 = a, share = a / tot)
    }))
  }

  structure(list(raster = out, models = chosen, members = members,
                 scales = h$table,
                 left_out = left_out, method = method, weights = w,
                 loadings = loadings, pc_share = pc_share,
                 summary = summ, by_level = by_level,
                 area = area, departure = departure, scale01 = scale01,
                 n_sample = nrow(smp), pc_warn = pc_warn),
            class = "enm_ensemble")
}

# Models of an evaluation to combine (internal)
ens_choose <- function(available, evaluation, use) {
  chosen <- available
  left_out <- character(0)
  score <- NULL
  if (!is.null(evaluation)) {
    if (!is.data.frame(evaluation) || !"model" %in% names(evaluation)) {
      stop("`evaluation` must come from select_models() or ",
           "evaluate_models().", call. = FALSE)
    }
    ev <- as.data.frame(evaluation)
    miss <- setdiff(ev$model, available)
    if (length(miss)) {
      stop("No raster for model(s) of the evaluation: ",
           paste(miss, collapse = ", "), ". Rasters: ",
           paste(available, collapse = ", "), call. = FALSE)
    }
    keep <- if (use == "all") rep(TRUE, nrow(ev)) else
      if ("selected" %in% names(ev)) ev$selected else
        if ("pareto_front" %in% names(ev)) ev$pareto_front %in% 1 else
          stop("`evaluation` has neither `selected` nor `pareto_front`.",
               call. = FALSE)
    chosen <- ev$model[keep]
    left_out <- c(ev$model[!keep], setdiff(available, ev$model))
    crit <- attr(evaluation, "criteria")
    if (!is.null(crit)) {
      crit <- crit[names(crit) %in% names(ev)]
      d <- pareto_core(to_minimise(ev, crit))$distance
      score <- stats::setNames(1 - d, ev$model)
    }
  }
  if (!length(chosen)) stop("No model to combine.", call. = FALSE)
  list(chosen = chosen, left_out = left_out, score = score)
}

# Normalised weights of the models (internal)
ens_weights <- function(weights, score, chosen) {
  w <- if (!is.null(weights)) weights else score
  if (is.null(w)) {
    stop("method = \"weighted\" needs `weights` or an evaluation with ",
         "criteria.", call. = FALSE)
  }
  if (is.null(names(w)) || !all(chosen %in% names(w))) {
    stop("`weights` must be named and cover the models: ",
         paste(chosen, collapse = ", "), call. = FALSE)
  }
  w <- pmax(w[chosen], 0)
  if (sum(w) == 0) {
    warning("All weights are 0; equal weights used.", call. = FALSE)
    w[] <- 1
  }
  w / sum(w)
}

# PCAm (internal): PCA of the standardised predictions (their correlation
# matrix), first axis oriented so that the loadings sum to a positive
# value, and the ceiling(n / 2) models with the highest loadings kept
pcam_members <- function(smp) {
  n <- ncol(smp)
  if (n < 3) stop("method = \"pcam\" needs at least three models.",
                  call. = FALSE)
  sds <- apply(smp, 2, stats::sd)
  if (any(sds == 0)) {
    stop("A model is constant over the sampled cells; use another method.",
         call. = FALSE)
  }
  pc <- stats::prcomp(smp, center = TRUE, scale. = TRUE)
  l1 <- pc$rotation[, 1]
  if (sum(l1) < 0) l1 <- -l1          # orient the consensus axis
  k <- ceiling(n / 2)
  members <- names(sort(l1, decreasing = TRUE))[seq_len(k)]
  loadings <- data.frame(model = names(l1), loading = unname(l1),
                         kept = names(l1) %in% members,
                         stringsAsFactors = FALSE)
  loadings <- loadings[order(-loadings$loading), , drop = FALSE]
  rownames(loadings) <- NULL
  list(members = members, loadings = loadings,
       pc_share = pc$sdev^2 / sum(pc$sdev^2))
}

# Ensemble of a matrix of predictions (rows = cells or points) (internal)
ens_combine <- function(M, method, members, w = NULL) {
  switch(method,
         median = apply(M, 1, stats::median),
         mean = rowMeans(M),
         pcam = apply(M[, members, drop = FALSE], 1, stats::median),
         weighted = drop(M[, names(w), drop = FALSE] %*% w))
}

# Values of all layers at up to `n` random cells with values in every layer
# (internal): random cell numbers read with terra::extract(), drawing more
# when many cells are empty (much faster than spatSample(na.rm = TRUE) on
# rasters read from files)
sample_complete <- function(x, n) {
  nc <- terra::ncell(x)
  if (nc <= n) {
    v <- as.matrix(terra::extract(x, seq_len(nc)))
    ok <- stats::complete.cases(v)
    v <- v[ok, , drop = FALSE]
    colnames(v) <- names(x)
    attr(v, "cells") <- which(ok)
    return(v)
  }
  got <- matrix(numeric(0), 0, terra::nlyr(x))
  from <- numeric(0)
  tried <- integer(0)
  for (k in 1:8) {
    left <- n - nrow(got)
    if (left <= 0 || length(tried) >= nc) break
    share <- if (length(tried)) max(nrow(got) / length(tried), 0.01) else 1
    m <- min(nc, ceiling(1.2 * left / share))
    cells <- unique(sample.int(nc, m))
    cells <- cells[!cells %in% tried]
    if (!length(cells)) next
    tried <- c(tried, cells)
    cells <- sort(cells)
    v <- as.matrix(terra::extract(x, cells))
    ok <- stats::complete.cases(v)
    got <- rbind(got, v[ok, , drop = FALSE])
    from <- c(from, cells[ok])
  }
  if (nrow(got) > n) {
    # a random part: each round is sorted by cell, so the first `n` would
    # leave out the last rows of the raster
    k <- sort(sample.int(nrow(got), n))
    got <- got[k, , drop = FALSE]
    from <- from[k]
  }
  colnames(got) <- names(x)
  attr(got, "cells") <- from
  got
}

# Prediction rasters as one stack with model names (internal)
ensemble_stack <- function(models, pattern, recursive, unique_names = TRUE) {
  if (inherits(models, "SpatRaster")) {
    x <- models
  } else if (is.character(models)) {
    is_dir <- dir.exists(models)
    missing <- models[!is_dir & !file.exists(models)]
    if (length(missing)) {
      stop("Not found: ", paste(missing, collapse = ", "), call. = FALSE)
    }
    files <- unique(c(models[!is_dir],
                      unlist(lapply(models[is_dir], list.files,
                                    pattern = pattern, full.names = TRUE,
                                    recursive = recursive,
                                    ignore.case = TRUE))))
    if (!length(files)) stop("No raster files found.", call. = FALSE)
    x <- tryCatch(terra::rast(files), error = function(e) {
      stop("The rasters cannot be stacked (do they share the same grid?): ",
           conditionMessage(e), call. = FALSE)
    })
    if (terra::nlyr(x) == length(files)) {
      names(x) <- tools::file_path_sans_ext(basename(files))
    }
  } else {
    stop("`models` must be a SpatRaster or raster files/folders.",
         call. = FALSE)
  }
  if (!unique_names) {
    names(x) <- make.unique(names(x), sep = "_")
  } else if (anyDuplicated(names(x))) {
    stop("Model names must be unique: ",
         paste(unique(names(x)[duplicated(names(x))]), collapse = ", "),
         call. = FALSE)
  }
  x
}

# pc_warn must be one share between 0 and 1
check_pc_warn <- function(pc_warn) {
  if (!is.numeric(pc_warn) || length(pc_warn) != 1 || is.na(pc_warn) ||
      pc_warn < 0 || pc_warn > 1) {
    stop("`pc_warn` must be one number between 0 and 1.", call. = FALSE)
  }
  invisible(pc_warn)
}

#' @export
print.enm_ensemble <- function(x, digits = 3, pc_warn = NULL, ...) {
  if (is.null(pc_warn)) pc_warn <- if (is.null(x$pc_warn)) 0.5 else x$pc_warn
  check_pc_warn(pc_warn)
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  f <- function(v) formatC(v, digits = 2, format = "f")
  how <- switch(x$method, median = "median", mean = "unweighted mean",
                weighted = "weighted mean",
                pcam = "median of the models closest to the consensus axis (PCAm)")
  cat("Ensemble of ", length(x$models), " models: ", how, "\n", sep = "")
  cat("  Used: ", paste(x$models, collapse = ", "), "\n", sep = "")
  if (length(x$left_out)) {
    cat("  Left out (not selected or dominated): ",
        paste(x$left_out, collapse = ", "), "\n", sep = "")
  }
  if (x$method == "pcam") {
    cat("  Median of: ", paste(x$members, collapse = ", "), "\n", sep = "")
    if (!is.null(x$pc_share)) {
      cat("  Consensus axis (PC1): ", round(100 * x$pc_share[1]),
          "% of the variance of the standardised predictions\n", sep = "")
    }
  }
  if (!is.null(x$weights)) {
    cat("  Weights: ", paste(names(x$weights), f(x$weights), sep = " = ",
                             collapse = ", "), "\n", sep = "")
  }
  cat("\nIN SHORT\n")
  n <- length(x$models)
  if (identical(x$method, "pcam") && !is.null(x$pc_share) &&
      x$pc_share[1] < pc_warn) {
    say(paste0("The consensus axis explains only ",
               round(100 * x$pc_share[1]), "% of the variance: the models ",
               "share little common trend, so the choice of PCAm members is ",
               "weakly determined. This is a reason to compare the methods ",
               "with ensemble_scenarios(), not to abandon PCAm: consensus ",
               "has improved projections with a first axis of 29.9% ",
               "(Araujo et al. 2005). The limit of ",
               signif(100 * pc_warn, 3), "% is set by pc_warn",
               if (pc_warn == 0.5) " (a preENM default, not from the literature)",
               "."))
  }
  if (n < 2) {
    say("One model only: there is no disagreement to measure.")
  } else {
    s <- x$summary
    msd <- s$median[s$statistic == "sd"]
    if (x$scale01) {
      grade <- if (msd < 0.05) "agree closely over most of the area" else
        if (msd < 0.1) "mostly agree" else "disagree over much of the area"
      say(paste0("The models ", grade, ": the median standard deviation ",
                 "between models is ", f(msd), " (90% of cells below ",
                 f(s$q90[s$statistic == "sd"]), ")."))
      if (!is.null(x$area)) {
        a <- x$area
        parts <- ifelse(a$area_km2 > 0, paste0(
          a$sd_above, " on ", share_label(a$share), " of the area (",
          formatC(round(a$area_km2), format = "d", big.mark = " "),
          " km2)"), paste0(a$sd_above, " nowhere"))
        say(paste0("The standard deviation exceeds ",
                   paste(parts, collapse = " and "), "."))
      }
    } else {
      say(paste0("The predictions are not on the 0-1 scale: compare the ",
                 "coefficient of variation (median ",
                 f(s$median[s$statistic == "cv"]), ") rather than the ",
                 "standard deviation."))
    }
    bl <- x$by_level
    w <- which.max(bl$mean_sd)
    say(paste0("Disagreement is highest where the ensemble predicts ",
               bl$ensemble[w], " (mean sd ", f(bl$mean_sd[w]), "; ",
               share_label(bl$share_of_area[w]), " of the area), ",
               if (w > 1 && w < nrow(bl)) "intermediate values" else
                 if (w == 1) "the lowest values" else "the highest values",
               "."))
    d <- x$departure
    say(paste0(d$model[1], " departs most from the ensemble (mean ",
               "absolute difference ", f(d$mean_abs_diff[1]), "; next ",
               d$model[min(2, nrow(d))], " ",
               f(d$mean_abs_diff[min(2, nrow(d))]), ")."))
  }
  if (x$method == "weighted") {
    say(paste0("Weights reward performance on the evaluation data, which ",
               "need not mean better predictions in new areas or periods ",
               "(Zhu et al. 2021)."))
  }
  cat("\nDisagreement by level of the ensemble prediction:\n")
  bl <- x$by_level
  bl$share_of_area <- share_label(bl$share_of_area)
  bl$mean_sd <- round(bl$mean_sd, digits)
  print(bl, row.names = FALSE)
  cat("", strwrap(paste0(
    "sd = standard deviation of the predictions of the models used, per ",
    "cell; cv = sd / mean. Shares and levels come from a sample of ",
    x$n_sample, " cells; areas from all cells. The grades (median sd ",
    "below 0.05 \"agree closely\", below 0.1 \"mostly agree\") and the ",
    "levels of sd are preENM defaults for predictions on the 0-1 scale, ",
    "not from the literature."),
    width = 78), sep = "\n")
  invisible(x)
}

#' Plot an ensemble and the disagreement between its models
#'
#' The ensemble prediction and, next to it, the standard deviation (or
#' coefficient of variation) between the models used, from
#' [ensemble_models()]. Large rasters are drawn from a regular sample of
#' about `max_cells` cells.
#'
#' @param x A result of [ensemble_models()].
#' @param type `"both"` (side by side), `"ensemble"` or `"disagreement"`.
#' @param disagreement `"sd"` or `"cv"`.
#' @param max_cells Largest number of cells drawn.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
#'   `c("fig.png", "fig.pdf")`; the format follows the extension, and a
#'   name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (default 3900 x
#'   1650 for both panels, 2100 x 1650 for one; PDF and SVG at 300 pixels
#'   per inch).
#' @return A ggplot, or for `type = "both"` invisibly a list of two.
#' @references Zhu, G., Fan, J., Peterson, A.T. (2021) Cautions in weighting
#'   individual ecological niche models in ensemble forecasting. *Ecological
#'   Modelling* 448, 109502. \doi{10.1016/j.ecolmodel.2021.109502}
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' ens <- ensemble_models(sim$models)
#' plot_ensemble(ens)
plot_ensemble <- function(x, type = c("both", "ensemble", "disagreement"),
                          disagreement = c("sd", "cv"), max_cells = 5e5,
                          base_size = 11, file = NULL, width = NULL,
                          height = NULL) {
  if (!inherits(x, "enm_ensemble")) {
    stop("`x` must come from ensemble_models().", call. = FALSE)
  }
  type <- match.arg(type)
  disagreement <- match.arg(disagreement)
  if (is.null(width)) width <- if (type == "both") 3900 else 2100
  if (is.null(height)) height <- 1650
  r <- x$raster[[c("ensemble", disagreement)]]
  if (terra::ncell(r) > max_cells) {
    r <- terra::spatSample(r, max_cells, method = "regular",
                           as.raster = TRUE)
  }
  d <- terra::as.data.frame(r, xy = TRUE, na.rm = FALSE)
  lonlat <- terra::is.lonlat(r)
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  panel <- function(v, title, sub, pal, lab) {
    dd <- d[!is.na(d[[v]]), c("x", "y", v)]
    names(dd)[3] <- "value"
    ggplot2::ggplot(dd, ggplot2::aes(.data$x, .data$y, fill = .data$value)) +
      ggplot2::geom_raster() +
      ggplot2::scale_fill_distiller(palette = pal, direction = 1,
                                    name = lab) +
      (if (lonlat) ggplot2::coord_quickmap() else ggplot2::coord_equal()) +
      ggplot2::labs(x = NULL, y = NULL, title = title, subtitle = sub) +
      theme_enm(base_size, ink, muted)
  }
  how <- switch(x$method, median = "Median", mean = "Mean",
                weighted = "Weighted mean", pcam = "PCAm median")
  n <- length(x$models)
  p_e <- panel("ensemble", "Ensemble prediction",
               paste0(how, " of ", n, " models",
                      if (x$method == "pcam") paste0(" (", length(x$members),
                                                     " closest to consensus)"),
                      "."), "YlGnBu", "Prediction")
  p_d <- panel(disagreement, "Disagreement between models",
               paste0(if (disagreement == "sd") "Standard deviation" else
                 "Coefficient of variation", " of the ", n,
                 " model predictions per cell."), "OrRd",
               if (disagreement == "sd") "SD" else "CV")
  p <- switch(type, ensemble = p_e, disagreement = p_d,
              list(ensemble = p_e, disagreement = p_d))
  if (!is.null(file)) save_figure(p, file, width, height)
  if (type == "both") {
    print_side_by_side(p)
    return(invisible(p))
  }
  p
}

#' Plot the principal component analysis behind a PCAm ensemble
#'
#' The loading of each model on the consensus axis (the first principal
#' component of the standardised predictions), with the models whose
#' median forms the ensemble marked, and the share of variance of the axis.
#'
#' @param x An `enm_ensemble` object made with `method = "pcam"`.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
#'   `c("fig.png", "fig.pdf")`; the format follows the extension, and a
#'   name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @seealso [ensemble_models()], [ensemble_scenarios()]
#' @references Thuiller, W. (2004) Patterns and uncertainties of species'
#'   range shifts under climate change. *Global Change Biology* 10,
#'   2020-2027. \doi{10.1111/j.1365-2486.2004.00859.x}
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' ens <- ensemble_models(sim$models)
#' plot_ensemble_pca(ens)
#' @export
plot_ensemble_pca <- function(x, base_size = 11, file = NULL, width = 1800,
                              height = 1200) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "enm_ensemble") || is.null(x$loadings)) {
    stop("`x` must be an ensemble made with method = \"pcam\".",
         call. = FALSE)
  }
  l <- x$loadings
  nk <- sum(l$kept)
  lab <- c(sprintf("in the median (n = %d)", nk),
           sprintf("left out (n = %d)", nrow(l) - nk))
  l$group <- factor(ifelse(l$kept, lab[1], lab[2]), levels = lab)
  l$model <- factor(l$model, levels = rev(l$model))
  ggplot2::ggplot(l, ggplot2::aes(x = .data$loading, y = .data$model,
                                  fill = .data$group)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_vline(xintercept = 0, colour = "#7f7f7f") +
    ggplot2::scale_fill_manual(values = stats::setNames(
      c("#1b9e77", "#bdbdbd"), lab), name = NULL) +
    ggplot2::labs(x = "Loading on the consensus axis (PC1)", y = NULL,
                  title = "PCAm: models along their common trend",
                  subtitle = sprintf("PC1: %.0f%% of the variance of the %d standardised predictions",
                                     100 * x$pc_share[1], nrow(l))) +
    theme_enm(base_size, "#2b2b2b", "#6b6b6b") +
    ggplot2::theme(legend.position = "bottom")
}

#' How much does the ensemble depend on the method?
#'
#' [ensemble_models()] offers four ways to combine models (PCAm, median,
#' mean, weighted mean), and none is best everywhere (Zhu et al. 2021).
#' `ensemble_scenarios()` combines the same models with each method on one
#' sample of cells and compares the results:
#'
#' * per pair of methods: the mean absolute difference of the ensembles
#'   and their rank correlation over the cells;
#' * with `threshold`: the share of cells at or above it under each method
#'   (the suitable share of the area when the cells represent it);
#' * with `presence` and `absence` (independent points): the AUC of each
#'   ensemble at these points.
#'
#' It works on a sample of cells (`n_sample`) and reads the rasters only
#' there, so global layers are no problem.
#'
#' **Status and limits.** A preENM sensitivity design over the methods of
#' [ensemble_models()]. The grades of the largest mean absolute difference
#' (below 0.02 negligible, below 0.05 small, otherwise noticeable, for
#' predictions on the 0-1 scale) are preENM defaults, not from the
#' literature. Agreement between methods is not accuracy: all can be wrong
#' together. **What to vary.** The models given (`use`), `threshold`, and
#' the independent points.
#'
#' @inheritParams ensemble_models
#' @param methods Methods compared (`"weighted"` needs `weights` or an
#'   evaluation with criteria; it is skipped otherwise).
#' @param threshold Optional threshold for the suitable share: a number (on
#'   0-1, or on the scale of the maps) or a [thresholds()] result.
#' @param presence,absence Optional independent points (data frames with
#'   coordinates, `sf` or `SpatVector`) for the AUC of each ensemble.
#' @param coords,points_crs Coordinate columns and CRS of the points.
#' @param crs Deprecated: the former name of `points_crs`, still accepted
#'   with a warning.
#' @return An object of class `ensemble_scenarios`: `pairs` (one row per
#'   pair of methods: `mean_abs_diff`, `spearman`), `methods` (one row per
#'   method: `suitable_share`, `AUC`, the PCAm members), `sample` (the
#'   ensembles of every method at the sampled cells) and `settings`.
#' @seealso [ensemble_models()], [plot_ensemble_pca()]
#' @references Zhu, G., Fan, J., Peterson, A.T. (2021) Cautions in weighting
#'   individual ecological niche models in ensemble forecasting. *Ecological
#'   Modelling* 448, 109502. \doi{10.1016/j.ecolmodel.2021.109502}
#'
#'   Marmion, M., Parviainen, M., Luoto, M., Heikkinen, R.K., Thuiller, W.
#'   (2009) Evaluation of consensus methods in predictive species
#'   distribution modelling. *Diversity and Distributions* 15, 59-69.
#'   \doi{10.1111/j.1472-4642.2008.00491.x}
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' ev <- evaluate_models(sim$models, sim$presence, sim$absence)
#' es <- ensemble_scenarios(sim$models, ev, use = "all", threshold = 0.5,
#'                          presence = sim$presence, absence = sim$absence,
#'                          n_sample = 5000)
#' es
#' plot_ensemble_scenarios(es)
#' @export
ensemble_scenarios <- function(models, evaluation = NULL,
                               methods = c("pcam", "median", "mean",
                                           "weighted"),
                               use = c("selected", "all"), weights = NULL,
                               threshold = NULL, presence = NULL,
                               absence = NULL, coords = NULL,
                               points_crs = "EPSG:4326", n_sample = 1e5,
                               pattern = "\\.tif{1,2}$", recursive = FALSE,
                               seed = 1, rescale = TRUE, crs = NULL) {
  points_crs <- crs_alias(crs, points_crs)
  use <- match.arg(use)
  methods <- match.arg(methods, several.ok = TRUE)
  x <- ensemble_stack(models, pattern, recursive)
  ch <- ens_choose(names(x), evaluation, use)
  x <- x[[ch$chosen]]
  smp <- with_seed(seed, sample_complete(x, n_sample))
  if (!nrow(smp)) stop("No cell has predictions of all models.",
                       call. = FALSE)
  h <- harmonise_scales(as.data.frame(smp), rescale, "prediction rasters",
                        ranges = layer_ranges(x))
  div <- h$divisor[ch$chosen]
  smp <- sweep(smp, 2, div, "/")
  threshold <- scale_threshold(threshold_of(threshold), max(div))
  if ("pcam" %in% methods && ncol(smp) < 3) {
    message("Fewer than three models: PCAm is left out.")
    methods <- setdiff(methods, "pcam")
  }
  w <- NULL
  if ("weighted" %in% methods) {
    w <- tryCatch(ens_weights(weights, ch$score, ch$chosen),
                  error = function(e) NULL)
    if (is.null(w)) {
      message("No weights or evaluation criteria: \"weighted\" is left out.")
      methods <- setdiff(methods, "weighted")
    }
  }
  if (length(methods) < 2) {
    stop("At least two methods are needed to compare.", call. = FALSE)
  }
  members <- if ("pcam" %in% methods) pcam_members(smp)$members else
    ch$chosen
  E <- vapply(methods, function(m) ens_combine(smp, m, members, w),
              numeric(nrow(smp)))
  pairs <- do.call(rbind, utils::combn(methods, 2, simplify = FALSE,
                                        FUN = function(pr) {
    data.frame(method_1 = pr[1], method_2 = pr[2],
               mean_abs_diff = mean(abs(E[, pr[1]] - E[, pr[2]])),
               max_abs_diff = max(abs(E[, pr[1]] - E[, pr[2]])),
               spearman = suppressWarnings(stats::cor(E[, pr[1]], E[, pr[2]],
                                                      method = "spearman")))
  }))
  mt <- data.frame(method = methods,
                   suitable_share = if (is.null(threshold)) NA_real_ else
                     colMeans(E >= threshold),
                   AUC = NA_real_)
  if (!is.null(presence) && !is.null(absence)) {
    tab <- predictions_at(as_model_list(x), presence, absence, coords,
                          points_crs)
    P <- sweep(as.matrix(tab[ch$chosen]), 2, div, "/")
    mt$AUC <- vapply(methods, function(m) {
      auc_score(tab$obs, ens_combine(P, m, members, w))
    }, numeric(1))
  }
  structure(list(pairs = pairs, methods = mt, sample = E,
                 settings = list(models = ch$chosen, members = members,
                                 threshold = threshold,
                                 n_sample = nrow(smp),
                                 scale01 = all(smp >= 0 &
                                                 smp <= scale_tolerance))),
            class = "ensemble_scenarios")
}

#' @export
print.ensemble_scenarios <- function(x, digits = 3, ...) {
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Ensemble methods compared: ", paste(x$methods$method, collapse = ", "),
      "; ", length(s$models), " models, ", s$n_sample, " cells\n\nIN SHORT\n",
      sep = "")
  pr <- x$pairs
  worst <- pr[which.max(pr$mean_abs_diff), ]
  g <- if (!s$scale01) NA_character_ else
    if (worst$mean_abs_diff < 0.02) "negligible" else
      if (worst$mean_abs_diff < 0.05) "small" else "noticeable"
  say(paste0("The choice of method matters ",
             if (is.na(g)) "to an extent that cannot be graded off the 0-1 scale" else g,
             ": the largest mean absolute difference between two methods ",
             "is ", formatC(worst$mean_abs_diff, format = "f", digits = 3),
             " (", worst$method_1, " against ", worst$method_2, "); rank ",
             "correlations ", formatC(min(pr$spearman), format = "f",
                                      digits = 2), " to ",
             formatC(max(pr$spearman), format = "f", digits = 2), "."))
  if (!is.null(s$threshold)) {
    sh <- x$methods$suitable_share
    say(paste0("At the threshold ", s$threshold, " the suitable share is ",
               paste0(x$methods$method, " ", share_label(sh),
                      collapse = ", "), "."))
  }
  if (any(!is.na(x$methods$AUC))) {
    say(paste0("AUC at the independent points: ",
               paste0(x$methods$method, " ",
                      formatC(x$methods$AUC, format = "f", digits = 3),
                      collapse = ", "),
               ". Agreement between methods is not accuracy: they can all ",
               "be wrong together."))
  }
  cat("\n")
  show <- pr
  num <- vapply(show, is.double, logical(1))
  show[num] <- lapply(show[num], round, digits)
  print(show, row.names = FALSE)
  if ("pcam" %in% x$methods$method) {
    cat("\nPCAm members: ", paste(s$members, collapse = ", "), "\n", sep = "")
  }
  cat("", strwrap(paste0(
    "mean_abs_diff = mean absolute difference of the two ensembles over the ",
    "sampled cells. Grades of the largest one (below 0.02 negligible, below ",
    "0.05 small) are preENM defaults for the 0-1 scale, not from the ",
    "literature."), width = 76), sep = "\n")
  sensitivity_footer("how the ensemble is built")
  invisible(x)
}

#' Plot the differences between ensemble methods
#'
#' Each ensemble method against the median, cell by cell, over the sampled
#' cells of [ensemble_scenarios()], with the 1:1 line.
#'
#' @param x An `ensemble_scenarios` object.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
#'   `c("fig.png", "fig.pdf")`; the format follows the extension, and a
#'   name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @seealso [ensemble_scenarios()]
#' @references Zhu, G., Fan, J., Peterson, A.T. (2021) Cautions in weighting
#'   individual ecological niche models in ensemble forecasting. *Ecological
#'   Modelling* 448, 109502. \doi{10.1016/j.ecolmodel.2021.109502}
#' @examples
#' # see ?ensemble_scenarios
#' @export
plot_ensemble_scenarios <- function(x, base_size = 11, file = NULL,
                                    width = 2400, height = 1050) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "ensemble_scenarios")) {
    stop("`x` must come from ensemble_scenarios().", call. = FALSE)
  }
  E <- x$sample
  ref <- if ("median" %in% colnames(E)) "median" else colnames(E)[1]
  others <- setdiff(colnames(E), ref)
  d <- do.call(rbind, lapply(others, function(m) {
    data.frame(method = m, ref = E[, ref], value = E[, m])
  }))
  d$method <- factor(d$method, levels = others)
  ggplot2::ggplot(d, ggplot2::aes(x = .data$ref, y = .data$value)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "#d95f02",
                         linetype = "dashed") +
    ggplot2::geom_point(size = 0.4, alpha = 0.3, colour = "#1b9e77") +
    ggplot2::facet_wrap(~method, nrow = 1) +
    ggplot2::coord_equal() +
    ggplot2::labs(x = paste0("Ensemble (", ref, ")"), y = "Ensemble",
                  title = "Ensemble methods compared cell by cell",
                  subtitle = sprintf("%s sampled cells; dashed: 1:1 line",
                                     format(nrow(E), big.mark = ","))) +
    theme_enm(base_size, "#2b2b2b", "#6b6b6b")
}
