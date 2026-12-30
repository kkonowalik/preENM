# Further cross-validation designs and their comparison

#' Leave-one-group-out folds (regions, populations, lineages)
#'
#' Each group (a region, a population, a lineage, a cytotype, a survey) is
#' held out in turn, or groups are combined into `k` folds of similar size.
#' This tests transfer between biological or geographic units, the question
#' behind most projections to other regions or to related taxa, rather than
#' interpolation between nearby points (Roberts et al. 2017).
#'
#' Wenger & Olden (2012) proposed this cross-validation across spatially,
#' temporally or otherwise distinct groups as a test of transferability, and
#' showed that random forests and neural networks could fit trout
#' distributions excellently in-sample yet transfer poorly unless their
#' complexity was constrained; Randin et al. (2006) fitted models of 54
#' alpine plants in one region and projected them to another, and found the
#' more flexible models less transferable.
#'
#' **Status and limits.** An established design (leave-one-group-out;
#' Roberts et al. 2017). Groups of very different size give folds of very
#' different size; with few groups each fold is a single unit, and the
#' metrics vary with that unit. **What to vary.** The grouping (e.g.
#' regions against lineages) and `k`.
#'
#' @param groups Group of each point (vector).
#' @param k Optional number of folds. `NULL` (default): one fold per group.
#'   Otherwise groups are assigned to `k` folds, largest first, each to the
#'   fold with the fewest points so far.
#' @return An integer vector of folds, with attribute `groups` (the group of
#'   each fold).
#' @seealso [spatial_folds()], [temporal_folds()], [cv_sensitivity()]
#' @references Roberts, D.R., Bahn, V., Ciuti, S., et al. (2017)
#'   Cross-validation strategies for data with temporal, spatial,
#'   hierarchical, or phylogenetic structure. *Ecography* 40, 913-929.
#'   \doi{10.1111/ecog.02881}
#'
#'   Wenger, S.J., Olden, J.D. (2012) Assessing transferability of ecological
#'   models: an underappreciated aspect of statistical validation. *Methods
#'   in Ecology and Evolution* 3, 260-267.
#'   \doi{10.1111/j.2041-210X.2011.00170.x}
#'
#'   Randin, C.F., Dirnboeck, T., Dullinger, S., Zimmermann, N.E., Zappa, M.,
#'   Guisan, A. (2006) Are niche-based species distribution models
#'   transferable in space? *Journal of Biogeography* 33, 1689-1703.
#'   \doi{10.1111/j.1365-2699.2006.01466.x}
#' @examples
#' group_folds(c("north", "north", "south", "east", "south"))
#' group_folds(rep(letters[1:6], times = 6:1), k = 3)
#' @export
group_folds <- function(groups, k = NULL) {
  g <- as.character(groups)
  if (anyNA(g)) stop("`groups` has missing values.", call. = FALSE)
  ug <- unique(g)
  if (length(ug) < 2) stop("At least two groups are needed.", call. = FALSE)
  if (is.null(k) || k >= length(ug)) {
    fold <- match(g, ug)
    attr(fold, "groups") <- ug
    return(fold)
  }
  sz <- sort(table(g), decreasing = TRUE)
  load <- rep(0, k)
  assign <- integer(length(sz))
  for (i in seq_along(sz)) {
    f <- which.min(load)
    assign[i] <- f
    load[f] <- load[f] + sz[i]
  }
  fold <- assign[match(g, names(sz))]
  attr(fold, "groups") <- vapply(seq_len(k), function(f)
    paste(names(sz)[assign == f], collapse = ", "), character(1))
  fold
}

#' Temporal folds: blocks of consecutive years
#'
#' Records are ordered by year and cut into `k` blocks of consecutive years
#' with about equal numbers of records; each block is a fold. Holding out
#' the latest block tests prediction forward in time, the situation of a
#' model used to predict change (Roberts et al. 2017). Records of one year
#' always stay in one fold.
#'
#' **Status and limits.** An established design (temporal blocking;
#' Roberts et al. 2017). Records of different periods also differ in
#' recording effort and methods, so a drop in performance may reflect
#' recording as much as change. **What to vary.** `k`.
#'
#' @param years Year of each point.
#' @param k Number of folds.
#' @return An integer vector of folds (1 = earliest years), with attribute
#'   `years` (the range of years of each fold).
#' @seealso [group_folds()], [spatial_folds()], [cv_sensitivity()]
#' @references Roberts, D.R., Bahn, V., Ciuti, S., et al. (2017)
#'   Cross-validation strategies for data with temporal, spatial,
#'   hierarchical, or phylogenetic structure. *Ecography* 40, 913-929.
#'   \doi{10.1111/ecog.02881}
#' @examples
#' temporal_folds(c(1950, 1960, 1970, 1980, 1990, 2000, 2010, 2020), k = 4)
#' @export
temporal_folds <- function(years, k = 5) {
  y <- as.numeric(years)
  if (anyNA(y)) stop("`years` has missing values.", call. = FALSE)
  uy <- sort(unique(y))
  if (length(uy) < k) {
    stop("Only ", length(uy), " distinct years for k = ", k, " folds.",
         call. = FALSE)
  }
  # cut the cumulative share of records at equal steps, by whole years
  cum <- cumsum(as.vector(table(factor(y, uy)))) / length(y)
  fy <- pmin(k, findInterval(cum - 1e-9, seq(0, 1, length.out = k + 1)[-1]) +
               1)
  fy <- cummax(fy)
  fold <- fy[match(y, uy)]
  fold <- match(fold, sort(unique(fold)))
  attr(fold, "years") <- vapply(sort(unique(fold)), function(f) {
    r <- range(y[fold == f])
    paste(r, collapse = "-")
  }, character(1))
  fold
}

#' Training points to exclude around each test fold (buffered CV)
#'
#' Spatial blocks keep test points away from most training points, but
#' points on either side of a block boundary are still neighbours. Buffered
#' cross-validation removes from the training data every point within
#' `buffer_km` of a test point, so the model is always tested at least that
#' far from its training data (Roberts et al. 2017). `buffer_exclusion()`
#' gives, for each fold, which points to drop from training; fit each model
#' without them.
#'
#' **Status and limits.** An established design (buffered or spatially
#' separated CV; Roberts et al. 2017). Large buffers remove much of the
#' training data, especially around big folds; the printed share says how
#' much. **What to vary.** `buffer_km`, e.g. from [suggest_block_size()].
#'
#' @param points Points (data frame with coordinates, `sf` or `SpatVector`)
#'   in the order of `fold`.
#' @param fold Fold of each point.
#' @param buffer_km Buffer distance (km).
#' @param coords,points_crs Coordinate columns and CRS of `points`.
#' @param crs Deprecated: the former name of `points_crs`, still accepted
#'   with a warning.
#' @return A logical matrix with one row per point and one column per fold:
#'   `TRUE` = drop the point from training when that fold is the test fold.
#'   Points of the test fold itself are `FALSE` (they are not training
#'   points), points without coordinates are `TRUE` for every fold.
#'   Attribute `share_dropped`: the share of training points dropped for
#'   each fold.
#' @seealso [spatial_folds()], [evaluate_cv()]
#' @references Roberts, D.R., Bahn, V., Ciuti, S., et al. (2017)
#'   Cross-validation strategies for data with temporal, spatial,
#'   hierarchical, or phylogenetic structure. *Ecography* 40, 913-929.
#'   \doi{10.1111/ecog.02881}
#' @examples
#' pts <- data.frame(lon = c(10, 10.05, 10.5, 11, 12), lat = 50)
#' ex <- buffer_exclusion(pts, fold = c(1, 2, 2, 1, 2), buffer_km = 10)
#' ex
#' # training data for fold 1: points not in fold 1 and not excluded
#' which(c(1, 2, 2, 1, 2) != 1 & !ex[, 1])
#' @export
buffer_exclusion <- function(points, fold, buffer_km, coords = NULL,
                             points_crs = "EPSG:4326", crs = NULL) {
  points_crs <- crs_alias(crs, points_crs)
  rp <- read_points(points, coords, points_crs)
  pts <- rp$points
  fold <- per_point(fold, rp, "fold")
  km <- to_km(terra::crds(pts), terra::is.lonlat(pts), unit_m(pts))
  folds <- sort(unique(fold))
  out <- vapply(folds, function(f) {
    test <- which(fold == f)
    train <- which(fold != f)
    drop <- rep(FALSE, length(fold))
    if (length(train) && length(test)) {
      nn <- nearest_km(km[train, , drop = FALSE], km[test, , drop = FALSE])
      drop[train[nn <= buffer_km]] <- TRUE
    }
    drop
  }, logical(length(fold)))
  out <- matrix(out, ncol = length(folds))
  colnames(out) <- paste0("fold_", folds)
  share <- stats::setNames(vapply(seq_along(folds),
    function(j) mean(out[fold != folds[j], j], na.rm = TRUE), numeric(1)),
    colnames(out))
  # one row per point given; points without coordinates are never used
  if (nrow(out) < rp$n) {
    full <- matrix(TRUE, rp$n, ncol(out), dimnames = dimnames(out))
    full[rp$kept, ] <- out
    out <- full
  }
  attr(out, "share_dropped") <- share
  out
}

#' How much does the evaluation depend on the cross-validation design?
#'
#' Random folds, spatial blocks (and where their boundaries fall), buffered
#' blocks, environmental folds, held-out groups and held-out periods answer
#' different questions: interpolation, transfer in space, transfer to new
#' conditions, transfer between units or forward in time. Random
#' cross-validation can greatly overestimate performance when the data are
#' spatially structured (Roberts et al. 2017). `cv_sensitivity()` takes the
#' [evaluate_cv()] results of the same models under several designs and
#' reports how much the metrics and the ranking of the models change.
#'
#' **Status and limits.** A preENM comparison of established designs. The
#' designs must be applied to the same models and data. The grades (a
#' ranking is stable when the rank correlations between designs are all at
#' least 0.8; a metric changes noticeably when its range over designs
#' exceeds 0.05) are preENM defaults, not from the literature. **What to
#' vary.** The designs themselves: include at least the random and the
#' design closest to the intended use.
#'
#' @param ... Named [evaluate_cv()] results, one per design (e.g. `random =
#'   cv1, blocks = cv2, buffered = cv3`), or one named list of them.
#' @param metric Metric compared.
#' @param higher_better Is a higher value of `metric` better?
#' @return An object of class `cv_sensitivity`: `table` (one row per model
#'   and design: the metric and the model's rank), `by_model` (range of the
#'   metric over designs), `rank_agreement` (Spearman correlations of the
#'   rankings between designs) and `settings`.
#' @seealso [evaluate_cv()], [spatial_folds()], [buffer_exclusion()],
#'   [group_folds()], [temporal_folds()], [environmental_folds()]
#' @references Roberts, D.R., Bahn, V., Ciuti, S., et al. (2017)
#'   Cross-validation strategies for data with temporal, spatial,
#'   hierarchical, or phylogenetic structure. *Ecography* 40, 913-929.
#'   \doi{10.1111/ecog.02881}
#' @examples
#' mk <- function(auc) structure(data.frame(model = c("A", "B", "C"),
#'                                          AUC = auc), class = c("enm_cv",
#'                                          "data.frame"))
#' cs <- cv_sensitivity(random = mk(c(0.92, 0.90, 0.85)),
#'                      blocks = mk(c(0.80, 0.83, 0.74)))
#' cs
#' plot_cv_sensitivity(cs)
#' @export
cv_sensitivity <- function(..., metric = "AUC", higher_better = TRUE) {
  res <- list(...)
  if (length(res) == 1 && is.list(res[[1]]) && !is.data.frame(res[[1]])) {
    res <- res[[1]]
  }
  if (length(res) < 2 || is.null(names(res)) || any(!nzchar(names(res)))) {
    stop("Give two or more named evaluate_cv() results.", call. = FALSE)
  }
  tab <- do.call(rbind, lapply(names(res), function(d) {
    x <- as.data.frame(res[[d]])
    if (!all(c("model", metric) %in% names(x))) {
      stop("Design '", d, "' lacks columns model and ", metric, ".",
           call. = FALSE)
    }
    data.frame(design = d, model = x$model, value = x[[metric]])
  }))
  models <- Reduce(intersect, lapply(split(tab$model, tab$design), unique))
  if (length(models) < 1) stop("No model is common to all designs.",
                               call. = FALSE)
  left <- setdiff(unique(tab$model), models)
  if (length(left)) {
    message("Left out, as not all designs have them: ",
            paste(left, collapse = ", "))
  }
  tab <- tab[tab$model %in% models, , drop = FALSE]
  designs <- names(res)
  # ranks among the models that all designs share (missing values last)
  tab$rank <- NA_real_
  for (d in designs) {
    i <- which(tab$design == d)
    v <- tab$value[i]
    tab$rank[i] <- rank(if (higher_better) -v else v, ties.method = "min",
                        na.last = "keep")
  }
  tab$design <- factor(tab$design, levels = designs)
  by_model <- do.call(rbind, lapply(models, function(m) {
    v <- tab$value[tab$model == m]
    data.frame(model = m, min = min(v), max = max(v), range = diff(range(v)))
  }))
  agr <- NULL
  if (length(models) >= 3) {
    R <- sapply(designs, function(d) {
      t <- tab[tab$design == d, ]
      t$rank[match(models, t$model)]
    })
    agr <- do.call(rbind, utils::combn(designs, 2, simplify = FALSE,
                                        FUN = function(pr) {
      data.frame(design_1 = pr[1], design_2 = pr[2],
                 spearman = suppressWarnings(stats::cor(
                   R[, pr[1]], R[, pr[2]], method = "spearman",
                   use = "na.or.complete")))
    }))
  }
  best <- vapply(designs, function(d) {
    t <- tab[tab$design == d, ]
    paste(t$model[t$rank %in% 1], collapse = ", ")
  }, character(1))
  structure(list(table = tab, by_model = by_model, rank_agreement = agr,
                 best = best,
                 settings = list(metric = metric,
                                 higher_better = higher_better,
                                 designs = designs, models = models)),
            class = "cv_sensitivity")
}

#' @export
print.cv_sensitivity <- function(x, digits = 3, ...) {
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Cross-validation designs compared: ", paste(s$designs, collapse = ", "),
      "; ", length(s$models), " model(s), ", s$metric, "\n\nIN SHORT\n",
      sep = "")
  rng <- max(x$by_model$range)
  means <- tapply(x$table$value, x$table$design, mean)
  say(paste0("The mean ", s$metric, " is ",
             paste0(names(means), " ", formatC(means, format = "f",
                                                digits = 3), collapse = ", "),
             "; it changes by up to ", formatC(rng, format = "f", digits = 3),
             " for one model across designs",
             if (rng > 0.05) " (noticeably)." else " (little)."))
  if (length(unique(x$best)) == 1) {
    say(paste0("The best model is the same under every design: ",
               x$best[1], "."))
  } else {
    say(paste0("The best model depends on the design: ",
               paste0(names(x$best), " ", x$best, collapse = "; "),
               ". Choose the design that matches how the model will be ",
               "used (interpolation, transfer in space or time)."))
  }
  if (!is.null(x$rank_agreement) && all(is.na(x$rank_agreement$spearman))) {
    say(paste0("Whether the rankings agree cannot be judged: the models tie, ",
               "or have no value, in at least one design of every pair."))
  } else if (!is.null(x$rank_agreement)) {
    lo <- min(x$rank_agreement$spearman, na.rm = TRUE)
    say(paste0("Rankings ", if (lo >= 0.8) "agree" else "differ",
               " between designs (lowest rank correlation ",
               formatC(lo, format = "f", digits = 2), ")."))
  } else {
    say("With fewer than three models the agreement of rankings is not computed.")
  }
  cat("\n")
  w <- stats::reshape(x$table[c("design", "model", "value")],
                      idvar = "model", timevar = "design", direction = "wide")
  names(w) <- sub("^value\\.", "", names(w))
  num <- vapply(w, is.double, logical(1))
  w[num] <- lapply(w[num], round, digits)
  print(w, row.names = FALSE)
  cat("", strwrap(paste0(
    "Rankings agree when every rank correlation between designs is at ",
    "least 0.8; a change above 0.05 is noticeable. preENM defaults, not ",
    "from the literature."), width = 76), sep = "\n")
  sensitivity_footer("the cross-validation design")
  invisible(x)
}

#' Plot how the evaluation changes with the cross-validation design
#'
#' The metric of every model under each design, models joined by lines.
#'
#' @param x A `cv_sensitivity` object.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
#'   `c("fig.png", "fig.pdf")`; the format follows the extension, and a
#'   name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @seealso [cv_sensitivity()]
#' @references Roberts, D.R., Bahn, V., Ciuti, S., et al. (2017)
#'   Cross-validation strategies for data with temporal, spatial,
#'   hierarchical, or phylogenetic structure. *Ecography* 40, 913-929.
#'   \doi{10.1111/ecog.02881}
#' @examples
#' # see ?cv_sensitivity
#' @export
plot_cv_sensitivity <- function(x, base_size = 11, file = NULL, width = 2100,
                                height = 1350) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "cv_sensitivity")) {
    stop("`x` must come from cv_sensitivity().", call. = FALSE)
  }
  t <- x$table
  pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02",
           "#a6761d", "#666666")
  cols <- stats::setNames(rep(pal, length.out = length(x$settings$models)),
                          x$settings$models)
  ggplot2::ggplot(t, ggplot2::aes(x = .data$design, y = .data$value,
                                  colour = .data$model,
                                  group = .data$model)) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::scale_colour_manual(values = cols, name = "Model") +
    ggplot2::labs(x = "Cross-validation design", y = x$settings$metric,
                  title = paste0(x$settings$metric,
                                 " under each cross-validation design")) +
    theme_enm(base_size, "#2b2b2b", "#6b6b6b")
}

#' AUC of a geographic-distance null model in cross-validation
#'
#' Clustered records make test presences lie closer to training presences
#' than test background points do, so any model that predicts "near known
#' records" scores well (spatial sorting bias). Hijmans (2012) showed that
#' a model of geographic distance alone, with no environmental predictor,
#' can reach a high AUC in cross-validation. `geographic_null()` computes
#' that null for your folds: for every fold, the prediction at each test
#' point is minus its distance to the nearest training presence, and the
#' AUC of that prediction is the value an environmental model has to beat.
#' Nothing is fitted: the null is a fixed function of distance.
#'
#' **Status and limits.** The null of Hijmans (2012), computed without
#' fitting. An environmental model that does not beat it may be predicting
#' the recording pattern; one that beats it by little gains little from the
#' environment. Pairwise distance sampling ([spatial_sorting_bias()])
#' removes the bias instead of measuring it. **What to vary.** The folds
#' (random, blocks, buffered).
#'
#' @param points Points (presences and absences or background) with
#'   coordinates, in the order of `fold` and `occ`.
#' @param fold Fold of each point.
#' @param occ 1 for presence, 0 for absence or background.
#' @param cv Optional [evaluate_cv()] result of the same folds: the printout
#'   then says which models beat the null.
#' @param coords,points_crs Coordinate columns and CRS of `points`.
#' @param crs Deprecated: the former name of `points_crs`, still accepted
#'   with a warning.
#' @return An object of class `geographic_null`: `by_fold` (fold, AUC),
#'   `AUC` (mean over folds) and `models` (with `cv`: the models' AUC and
#'   whether it is above the null).
#' @seealso [spatial_sorting_bias()], [null_model_test()], [evaluate_cv()]
#' @references Hijmans, R.J. (2012) Cross-validation of species
#'   distribution models: removing spatial sorting bias and calibration
#'   with a null model. *Ecology* 93, 679-688. \doi{10.1890/11-0826.1}
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 150, n_absence = 600)
#' pts <- rbind(cbind(sim$presence, occ = 1), cbind(sim$absence, occ = 0))
#' fold <- spatial_folds(pts, k = 4, block_size = 100, occ = pts$occ,
#'                       seed = 1)
#' geographic_null(pts, fold, pts$occ)
#' @export
geographic_null <- function(points, fold, occ, cv = NULL, coords = NULL,
                            points_crs = "EPSG:4326", crs = NULL) {
  points_crs <- crs_alias(crs, points_crs)
  rp <- read_points(points, coords, points_crs)
  pts <- rp$points
  fold <- per_point(fold, rp, "fold")
  occ <- per_point(occ, rp, "occ")
  km <- to_km(terra::crds(pts), terra::is.lonlat(pts), unit_m(pts))
  folds <- sort(unique(fold))
  by_fold <- do.call(rbind, lapply(folds, function(f) {
    train <- which(fold != f & occ == 1)
    test <- which(fold == f)
    if (!length(train) || length(unique(occ[test])) < 2) {
      return(data.frame(fold = f, AUC = NA_real_))
    }
    d <- nearest_km(km[test, , drop = FALSE], km[train, , drop = FALSE])
    data.frame(fold = f, AUC = auc_score(occ[test], -d))
  }))
  null_auc <- mean(by_fold$AUC, na.rm = TRUE)
  models <- NULL
  if (!is.null(cv)) {
    cvd <- as.data.frame(cv)
    models <- data.frame(model = cvd$model, AUC = cvd$AUC,
                         above_null = cvd$AUC > null_auc,
                         margin = cvd$AUC - null_auc)
  }
  structure(list(by_fold = by_fold, AUC = null_auc, models = models),
            class = "geographic_null")
}

#' @export
print.geographic_null <- function(x, digits = 3, ...) {
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Geographic-distance null: ", nrow(x$by_fold), " folds\n\nIN SHORT\n",
      sep = "")
  say(paste0("Predicting by distance to the nearest training presence alone ",
             "reaches a mean AUC of ", formatC(x$AUC, format = "f",
                                                digits = 3),
             " on these folds",
             if (x$AUC > 0.7) ": the folds reward closeness to known records, so a high AUC says little about the environment." else
               ": closeness to known records is rewarded little by these folds."))
  if (!is.null(x$models)) {
    m <- x$models
    if (all(m$above_null)) {
      say(paste0("Every model beats it (by ", formatC(min(m$margin),
                 format = "f", digits = 3), " to ",
                 formatC(max(m$margin), format = "f", digits = 3), ")."))
    } else {
      say(paste0("Not above the null: ", paste(m$model[!m$above_null],
                                                collapse = ", "),
                 ". These models may be predicting the recording pattern ",
                 "rather than the environment."))
    }
  }
  cat("\n")
  b <- x$by_fold
  b$AUC <- round(b$AUC, digits)
  print(b, row.names = FALSE)
  cat("", strwrap(paste0(
    "Null model of Hijmans (2012): prediction = minus the distance to the ",
    "nearest training presence. The wording above 0.7 is a preENM default, ",
    "not from the literature."), width = 76), sep = "\n")
  invisible(x)
}

# Distance from each row of `query` to the nearest row of `data` (internal);
# dbscan::kNN() needs at least two reference points
nearest_km <- function(query, data) {
  if (nrow(data) < 2) {
    return(sqrt(rowSums(sweep(query, 2, data[1, ])^2)))
  }
  dbscan::kNN(data, k = 1, query = query)$dist[, 1]
}
