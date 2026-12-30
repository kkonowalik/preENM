# Model evaluation and bootstrap ------------------------------------------------

#' Evaluate one or many models and rank them by Pareto optimality
#'
#' The main entry point of the package. Extracts predictions at presence and
#' absence/background points, computes AUC, MAE, bias, TSS and the Boyce
#' index (plus any metrics you add), and ranks models by Pareto optimality on
#' the chosen `criteria`. The default, AUC (maximised) and MAE (minimised), is
#' the combination recommended by Konowalik & Nosol (2021).
#'
#' **Choosing the metrics to compare.** `criteria` can be any of the computed
#' metrics, each with a direction: `"max"` (higher is better), `"min"`
#' (lower is better), `"zero"` (closer to 0 is better) or `"one"` (closer
#' to 1 is better). For example
#' `c(AUC = "max", TSS = "max")`, `c(Boyce = "max", MAE = "min")` or three
#' criteria `c(AUC = "max", MAE = "min", bias = "zero")`.
#'
#' **Calibration as a criterion.** Three optional metrics are computed when
#' they are named in `criteria` or in `metrics`: `calibration_slope`
#' (closer to 1 is better), `calibration_intercept` (closer to 0 is better)
#' and `brier` (the Brier score, lower is better); see
#' [calibration_curve()] and [brier_score()]. Together with AUC and MAE they
#' give the three sides of an evaluation: discrimination, calibration and
#' ranking, e.g. `criteria = c(AUC = "max", calibration_slope = "one")`.
#' With background points instead of absences they compare models evaluated
#' on the same background only, not absolute calibration
#' (Jimenez-Valverde 2025, 2026; see [calibration_curve()]). They need
#' predictions on the 0-1 scale (otherwise `NA`).
#'
#' **Smoothed Boyce index.** The optional metric `Boyce_smooth` is the Boyce
#' index from a smoothed P/E curve (`boyce_index(smooth = "spline")`; Liu et
#' al. 2024), steadier than `Boyce` with few presences; see
#' [boyce_index()] for its caveats.
#'
#' Your own metrics are
#' added with `metrics`, e.g.
#' `metrics = list(Brier = function(obs, pred) mean((obs - pred)^2))`, and can
#' then be used in `criteria` (`c(AUC = "max", Brier = "min")`).
#'
#' When `n_boot > 0`, evaluation points are resampled with replacement
#' (separately for presences and absences, so their numbers stay fixed) and all
#' models are re-evaluated on each resample. This gives:
#'   * percentile confidence intervals for every criterion, and
#'   * `p_pareto`: the proportion of resamples in which the model lies on the
#'     Pareto front. It shows how robust the selection is: a model with
#'     `p_pareto = 0.95` is almost always among the best trade-offs, while
#'     `0.20` means it reached the front partly by chance.
#'
#' Single points are resampled independently by default. Records are
#' usually clustered, and nearby points are not independent, so this
#' understates the uncertainty; `boot_blocks` resamples whole spatial
#' blocks instead (a cluster bootstrap), which keeps the clustering in each
#' resample.
#'
#' **Assumptions and limits.** The default pair, AUC and MAE, agreed best
#' with verification against independent distribution data in Konowalik &
#' Nosol (2021); it is a default, not the best pair for every study, and any
#' computed metrics can be used instead. With background points instead of
#' absences, AUC measures discrimination of presences from the background,
#' and MAE, bias and the calibration metrics do not measure the error of
#' occurrence probabilities; `data_type` puts this in the printout. Without
#' `boot_blocks` the bootstrap resamples points independently, which
#' understates the uncertainty when records are spatially clustered.
#'
#' @inheritParams extract_predictions
#' @param n_boot Number of bootstrap resamples (0 = no bootstrap). 500 to 1000
#'   is a good choice for final results.
#' @param conf Confidence level for bootstrap intervals (default 0.95).
#' @param criteria Named vector of the metrics to compare and their
#'   direction (`"max"`, `"min"`, `"zero"` or `"one"`); see Details. Default
#'   `c(AUC = "max", MAE = "min")`.
#' @param metrics Optional extra metrics: a named list of functions
#'   `function(obs, pred)` returning a single number (`obs` is 0/1, `pred`
#'   the predicted suitability), and/or names of optional metrics
#'   (`"calibration_slope"`, `"calibration_intercept"`, `"brier"`,
#'   `"Boyce_smooth"`), e.g.
#'   `metrics = "brier"` to add the Brier score to the table.
#' @param weights Optional named vector of the relative importance of the
#'   criteria in the compromise score (default: equal); see [pareto_rank()].
#' @param tol Tolerance for Pareto ties; see [pareto_rank()].
#' @param boot_metrics Metrics that get bootstrap intervals: `"criteria"`
#'   (default) or `"all"` metrics (slower, mainly because of the Boyce
#'   index).
#' @param seed Optional random seed for reproducible bootstraps.
#' @param rescale Bring the predictions of every model to the 0-1 scale
#'   (`TRUE`, `FALSE` or the scale as a number, e.g. 1000); see *Prediction scales* in
#'   [extract_predictions()]. Algorithms differ in their output scale,
#'   and MAE, bias, calibration and ensembles are only comparable on one
#'   scale.
#' @param data Optionally, a table returned by [extract_predictions()]. When
#'   supplied, `models`, `presence` and `absence` are ignored. This is also
#'   useful when predictions were extracted with other software: supply a
#'   data.frame with a 0/1 column `obs` and one numeric column per model.
#'   Missing predictions (`NA`) are allowed: each model is then evaluated
#'   on the points it has (also in the bootstrap), so do not drop rows with
#'   an `NA` in one model, which would remove those points for all models.
#'   With out-of-fold predictions from cross-validation (each point
#'   predicted by the model that did not see it), this bootstraps the pooled
#'   held-out predictions.
#'
#' @param data_type What the zeros are: `"background"` (default; background
#'   points), `"absence"` (recorded absences) or `"pseudo_absence"`. It does
#'   not change the numbers; the printout says what the metrics mean for
#'   this kind of data, which matters most for MAE, bias and calibration.
#' @param boot_blocks Block bootstrap for spatially clustered points: a
#'   block size in km (square blocks in an equal-area projection; needs
#'   `models`, `presence` and `absence`), or one block id per evaluation
#'   point, e.g. `attr(spatial_folds(...), "block")`. Whole blocks are
#'   resampled, so nearby points, which are not independent, move together
#'   and the intervals are wider and more honest. `NULL` (default)
#'   resamples single points.
#' @param rank_by `"compromise"` (default): Pareto front, then bootstrap
#'   robustness, then the compromise distance to the ideal point.
#'   `"front"`: Pareto front (and bootstrap robustness) only; models of one
#'   front share a rank, and `distance` is reported but not used.
#' @return An object of class `enm_evaluation` (a data.frame) with one row per
#'   model and columns `model`, `AUC`, `MAE`, `bias`, `TSS`, `Boyce`, any
#'   extra metrics, `n_presence`, `n_absence`, `pareto_front` (1 =
#'   non-dominated on the criteria), `distance` (normalised distance to the
#'   ideal point, lower is better) and `rank`. With bootstrapping there are
#'   also `<criterion>_lower`, `<criterion>_upper` and `<criterion>_sd` for
#'   each criterion, and `p_pareto`. The bootstrap replicates are stored in
#'   `attr(x, "bootstrap")` and the criteria in `attr(x, "criteria")`.
#' @export
#' @references Konowalik, K., Nosol, A. (2021) Evaluation metrics and
#'   validation of presence-only species distribution models based on
#'   distributional maps with varying coverage. *Scientific Reports* 11, 1482.
#'   \doi{10.1038/s41598-020-80062-1}
#'
#'   Silva Filho, T., Song, H., Perello-Nieto, M., Santos-Rodriguez, R.,
#'   Kull, M., Flach, P. (2023) Classifier calibration: a survey on how to
#'   assess and improve predicted class probabilities. *Machine Learning*
#'   112, 3211-3260. \doi{10.1007/s10994-023-06336-7}
#'
#'   Jimenez-Valverde, A. (2026) The environmental representativeness effect
#'   in species distribution model evaluation without absence data.
#'   *Biodiversity Informatics* 20, 74-80. \doi{10.17161/bi.v20i1.24860}
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' res <- evaluate_models(sim$models, sim$presence, sim$absence,
#'                        n_boot = 100, seed = 1)
#' res
#' plot_pareto(res)
#'
#' # compare other metrics, e.g. TSS and the Boyce index
#' res2 <- evaluate_models(sim$models, sim$presence, sim$absence,
#'                         criteria = c(TSS = "max", Boyce = "max"))
#' plot_pareto(res2)
#'
#' # add your own metric and use it as a criterion
#' brier <- function(obs, pred) mean((obs - pred)^2)
#' res3 <- evaluate_models(sim$models, sim$presence, sim$absence,
#'                         metrics = list(Brier = brier),
#'                         criteria = c(AUC = "max", Brier = "min"))
evaluate_models <- function(models = NULL, presence = NULL, absence = NULL,
                            criteria = c(AUC = "max", MAE = "min"),
                            metrics = NULL,
                            n_boot = 0, conf = 0.95,
                            weights = NULL, tol = 0,
                            coords = NULL, points_crs = "EPSG:4326",
                            na_action = c("common", "per_model"),
                            boot_metrics = c("criteria", "all"),
                            seed = NULL, data = NULL, rescale = TRUE,
                            data_type = c("background", "absence",
                                          "pseudo_absence"),
                            boot_blocks = NULL,
                            rank_by = c("compromise", "front"), crs = NULL) {
  points_crs <- crs_alias(crs, points_crs)
  na_action <- match.arg(na_action)
  boot_metrics <- match.arg(boot_metrics)
  data_type <- match.arg(data_type)
  rank_by <- match.arg(rank_by)
  if (is.null(data)) {
    if (is.null(models) || is.null(presence) || is.null(absence)) {
      stop("Supply `models`, `presence` and `absence`, or `data`.",
           call. = FALSE)
    }
    data <- extract_predictions(models, presence, absence, coords = coords,
                                points_crs = points_crs, na_action = na_action,
                                rescale = rescale)
  } else {
    validate_table(data)
    data <- rescale_table(data, rescale)
  }
  validate_table(data)
  obs <- data$obs
  preds <- data[setdiff(names(data), "obs")]

  extra <- check_extra_metrics(metrics, names(criteria))
  res <- do.call(rbind, lapply(preds, function(p) metric_row(obs, p, extra)))
  res <- data.frame(model = names(preds), res, row.names = NULL,
                    check.names = FALSE)
  res$n_presence <- as.integer(res$n_presence)
  res$n_absence <- as.integer(res$n_absence)
  criteria <- check_criteria(criteria, names(metric_funs(extra)))

  pc <- pareto_core(to_minimise(res, criteria), weights = weights, tol = tol)
  res$pareto_front <- pc$front
  res$distance <- pc$distance

  boot <- NULL
  blocks <- NULL
  if (n_boot > 0 && !is.null(boot_blocks)) {
    blocks <- boot_block_ids(boot_blocks, data)
  }
  if (n_boot > 0) {
    bmets <- if (boot_metrics == "all") names(metric_funs(extra)) else
      names(criteria)
    funs <- metric_funs(extra)[union(names(criteria), bmets)]
    boot <- with_seed(seed, bootstrap_metrics(obs, preds, n_boot, funs,
                                              criteria, tol, blocks = blocks))
    alpha <- (1 - conf) / 2
    q <- function(x) stats::quantile(x, c(alpha, 1 - alpha), na.rm = TRUE,
                                     names = FALSE)
    stats_by_model <- lapply(split(boot, boot$model), function(b) {
      d <- data.frame(model = b$model[1])
      for (k in names(funs)) {
        qq <- q(b[[k]])
        d[[paste0(k, "_lower")]] <- qq[1]
        d[[paste0(k, "_upper")]] <- qq[2]
        d[[paste0(k, "_sd")]] <- stats::sd(b[[k]], na.rm = TRUE)
      }
      d$p_pareto <- mean(b$pareto_front == 1)
      d
    })
    bs <- do.call(rbind, stats_by_model)
    res <- cbind(res, bs[match(res$model, bs$model), -1, drop = FALSE])
  }

  # Final ranking: Pareto front first, then bootstrap robustness (if any),
  # then compromise distance to the ideal point.
  ord <- if (!is.null(boot)) {
    order(res$pareto_front, -res$p_pareto, res$distance)
  } else {
    order(res$pareto_front, res$distance)
  }
  res$rank <- NA_integer_
  if (rank_by == "compromise") {
    res$rank[ord] <- seq_along(ord)
  } else {
    # Pareto front only (then bootstrap robustness): models of one front
    # share a rank; the compromise distance is reported but not used
    key <- if (!is.null(boot)) paste(res$pareto_front, res$p_pareto) else
      as.character(res$pareto_front)
    sk <- if (!is.null(boot)) order(res$pareto_front, -res$p_pareto) else
      order(res$pareto_front)
    lev <- unique(key[sk])
    res$rank <- as.integer(rank(match(key, lev), ties.method = "min"))
  }
  res <- res[ord, , drop = FALSE]
  rownames(res) <- NULL

  attr(res, "bootstrap") <- boot
  attr(res, "conf") <- conf
  attr(res, "n_boot") <- n_boot
  attr(res, "criteria") <- criteria
  attr(res, "tol") <- tol
  attr(res, "data_type") <- data_type
  attr(res, "rank_by") <- rank_by
  attr(res, "boot_blocks") <- if (is.null(blocks)) NULL else
    length(unique(blocks))
  class(res) <- c("enm_evaluation", "data.frame")
  res
}

validate_table <- function(data) {
  if (!is.data.frame(data) || !"obs" %in% names(data)) {
    stop("`data` must be a data.frame with an `obs` column (1/0).",
         call. = FALSE)
  }
  if (!all(data$obs %in% c(0, 1))) {
    stop("`obs` must contain only 0 (absence/background) and 1 (presence).",
         call. = FALSE)
  }
  if (ncol(data) < 2) stop("`data` has no prediction columns.", call. = FALSE)
  if (sum(data$obs == 1) < 2 || sum(data$obs == 0) < 2) {
    stop("At least two presence and two absence points are required.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# Stratified bootstrap of evaluation points (internal)
bootstrap_metrics <- function(obs, preds, n_boot, funs, criteria, tol = 0,
                              blocks = NULL) {
  i1 <- which(obs == 1)
  i0 <- which(obs == 0)
  if (!is.null(blocks)) {
    members <- split(seq_along(obs), blocks)
    nb <- length(members)
  }
  out <- vector("list", n_boot)
  for (b in seq_len(n_boot)) {
    if (is.null(blocks)) {
      idx <- c(i1[sample.int(length(i1), replace = TRUE)],
               i0[sample.int(length(i0), replace = TRUE)])
    } else {
      # whole blocks with replacement; redraw until both classes have >= 2
      for (try in 1:100) {
        idx <- unlist(members[sample.int(nb, replace = TRUE)],
                      use.names = FALSE)
        if (sum(obs[idx] == 1) >= 2 && sum(obs[idx] == 0) >= 2) break
      }
    }
    o <- obs[idx]
    m <- do.call(rbind, lapply(preds, function(p) {
      compute_metrics(o, p[idx], funs)
    }))
    d <- data.frame(replicate = b, model = names(preds), m, row.names = NULL,
                    check.names = FALSE)
    d$pareto_front <- pareto_fronts(to_minimise(d, criteria),
                                    tol = expand_tol(tol, names(criteria)))
    out[[b]] <- d
  }
  do.call(rbind, out)
}

# Block ids for the block bootstrap (internal): a block size in km (needs
# the coordinates kept by extract_predictions()) or one id per point
boot_block_ids <- function(boot_blocks, data) {
  n <- nrow(data)
  if (length(boot_blocks) == 1 && is.numeric(boot_blocks)) {
    xy <- attr(data, "xy")
    if (is.null(xy)) {
      stop("A block size in km needs the coordinates of the points: give ",
           "`models`, `presence` and `absence`, or pass one block id per ",
           "row of `data` (e.g. attr(spatial_folds(...), \"block\")).",
           call. = FALSE)
    }
    unit <- attr(data, "unit_m")
    ids <- block_index(xy, isTRUE(attr(data, "lonlat")), boot_blocks,
                       unit = if (is.null(unit)) 1 else unit)
  } else {
    if (length(boot_blocks) != n) {
      stop("`boot_blocks` must be a block size in km or one block id per ",
           "evaluation point (", n, "); got ", length(boot_blocks), ".",
           call. = FALSE)
    }
    if (anyNA(boot_blocks)) {
      stop("`boot_blocks` has missing ids.", call. = FALSE)
    }
    ids <- match(boot_blocks, unique(boot_blocks))
  }
  if (length(unique(ids)) < 10) {
    warning("Only ", length(unique(ids)), " blocks: block bootstrap ",
            "intervals are unreliable with fewer than about 10 blocks ",
            "(preENM default, not from the literature).", call. = FALSE)
  }
  ids
}

# What the metrics mean for each kind of evaluation data (internal)
data_type_note <- function(type) {
  switch(type,
    background = paste0(
      "presences against background points. AUC measures how well the ",
      "models separate presences from the background; MAE, bias, the ",
      "specificity in TSS and the calibration metrics treat background ",
      "points as absences, so they compare models evaluated on the same ",
      "background, not absolute errors of occurrence probability."),
    absence = paste0(
      "presences against recorded absences. The metrics have their usual ",
      "meaning, within the sampling design of the survey that recorded ",
      "the absences."),
    pseudo_absence = paste0(
      "presences against pseudo-absences. The metrics depend on how the ",
      "pseudo-absences were generated (distance, environmental profile), ",
      "so compare models only within one pseudo-absence design."))
}

#' @export
print.enm_evaluation <- function(x, digits = 3, ...) {
  if (!all(c("model", "pareto_front", "n_presence") %in% names(x))) {
    return(print_plain(x, digits, ...))
  }
  nb <- attr(x, "n_boot")
  same_n <- length(unique(x$n_presence)) == 1 &&
    length(unique(x$n_absence)) == 1
  cat("ENM evaluation: ", nrow(x), " model(s), ", max(x$n_presence),
      " presence and ", max(x$n_absence), " absence/background points\n",
      sep = "")
  if (!same_n) {
    few <- x$n_presence < max(x$n_presence) | x$n_absence < max(x$n_absence)
    cat("Fewer points (missing predictions): ",
        paste0(x$model[few], " ", x$n_presence[few], "/", x$n_absence[few],
               collapse = ", "), "\n", sep = "")
  }
  crit <- attr(x, "criteria")
  if (is.null(crit)) crit <- c(AUC = "max", MAE = "min")
  if (all(c("rank", names(crit)) %in% names(x))) {
    in_short(short_evaluation(as.data.frame(x), crit))
  }
  dt <- attr(x, "data_type")
  if (!is.null(dt)) {
    cat(strwrap(paste0("Data: ", data_type_note(dt)), width = 78,
                exdent = 2), sep = "\n")
  }
  if (!is.null(nb) && nb > 0) {
    bb <- attr(x, "boot_blocks")
    cat("Bootstrap: ", nb, " resamples ",
        if (is.null(bb)) "of single points" else
          paste0("of ", bb, " spatial blocks"), ", ", 100 * attr(x, "conf"),
        "% percentile intervals\n", sep = "")
    if (is.null(bb)) {
      cat("  (points resampled independently; with spatially clustered ",
          "records use boot_blocks)\n", sep = "")
    }
  }
  cat("Criteria: ", paste0(names(crit), " (", vapply(crit, direction_label,
                                                     character(1)), ")",
                           collapse = ", "), "\n", sep = "")
  cat("Pareto front (best trade-offs): ",
      paste(x$model[x$pareto_front == 1], collapse = ", "), "\n", sep = "")
  if (identical(attr(x, "rank_by"), "front")) {
    cat("Ranking: by Pareto front only", if (!is.null(nb) && nb > 0)
      " and bootstrap robustness", "; models of one front share a rank\n",
      sep = "")
  }
  cat("\n")
  with_ci <- function(ks) unlist(lapply(ks, function(k) {
    c(k, paste0(k, c("_lower", "_upper")))
  }))
  crit_cols <- with_ci(names(crit))
  skip <- c("rank", "model", crit_cols, "pareto_front", "p_pareto",
            "distance", "n_presence", "n_absence",
            grep("_(sd|lower|upper)$", names(x), value = TRUE))
  other <- with_ci(setdiff(names(x), skip))
  cols <- intersect(c("rank", "model", crit_cols, other, "pareto_front",
                      "p_pareto", "distance"), names(x))
  df <- as.data.frame(x)[cols]
  num <- vapply(df, is.double, logical(1))
  df[num] <- lapply(df[num], round, digits = digits)
  print(df, row.names = FALSE, ...)
  if (!is.null(nb) && nb > 0) {
    sensitivity_footer("the evaluation points behind the ranking of models")
  }
  invisible(x)
}
