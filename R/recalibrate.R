# Recalibration of predictions ------------------------------------------------------

#' Recalibrate predictions to the observed frequency of occurrence
#'
#' [calibration_curve()] shows whether predictions match the observed
#' frequency of occurrence; `recalibrate()` repairs a mismatch. It fits a
#' mapping from the predicted value to the observed frequency on held-out
#' records (observations and predictions, from any software) and applies it
#' to a prediction raster or a vector. Both methods are model-free: they use
#' only pairs of observation and prediction, as in ENMTools through CalibratR
#' (Kass et al. 2025; Schwarz & Heider 2019).
#'
#' * `"isotonic"` (default): isotonic regression (Zadrozny & Elkan 2002),
#'   the monotone step function closest to the observations (pool adjacent
#'   violators, on the distinct predicted values; new values between two of
#'   them are interpolated linearly); no assumption about the
#'   shape of the miscalibration, but it needs enough records (several
#'   hundred).
#' * `"platt"`: logistic rescaling in the manner of Platt (1999), a logistic
#'   regression of the observations on the logit of the predictions, i.e. a
#'   recalibration of the calibration slope and intercept; smooth and
#'   stable with few records, but only for miscalibration of that shape.
#'   Niculescu-Mizil & Caruana (2005) compare the two.
#'
#' **In plain words.** A model may rank places well yet put the wrong
#' numbers on them. Suppose that, among held-out survey sites the model
#' gave about 0.8, the species was found at only 4 in 10, and among sites
#' it gave about 0.2, at 1 in 10. Recalibration learns this translation
#' ("0.8 means 0.4, 0.2 means 0.1") from the held-out records and rewrites
#' the map with it: a cell that showed 0.8 now shows 0.4. Which places
#' rank highest does not change; only the numbers do. This matters when
#' the number itself is used: an expected number of occupied sites (the
#' sum of the probabilities), a threshold such as "probability at least
#' 0.5", or a probability combined with others (detection, cost, risk) or
#' compared across species. It does not matter for ranking areas, or for a
#' threshold chosen on the same predictions (e.g. maximum TSS), which
#' moves with the numbers. It gives probabilities of occurrence only when
#' the held-out records are presences and true absences from a
#' representative survey (see below).
#'
#' **Held-out records.** Fit the mapping on records not used to fit the
#' model (an independent sample, or the held-out folds of cross-validation),
#' and apply it to other predictions: fitting and applying on the same
#' records is refused. With `folds`, the mapping is fitted by
#' cross-validation: each fold is recalibrated by the mapping of the other
#' folds, so the calibration reported after recalibration is out-of-fold,
#' not optimistic; the mapping applied to `newdata` is then fitted on all
#' records. Without `folds`, the "after" calibration is measured on the
#' records the mapping was fitted on, which flatters it.
#'
#' **What it changes.** Recalibration changes calibration and leaves
#' discrimination essentially unchanged by construction: a monotone mapping
#' keeps the order of the predictions (Platt exactly, isotonic up to ties),
#' so AUC is not the measure of whether it worked. The calibration slope
#' and intercept and the reliability term of the Brier score are.
#'
#' **Presence-background data.** With background points instead of
#' absences, the observed frequency is not an absolute probability of
#' occurrence: recalibration aligns the predictions with the share of
#' presences among the records supplied, which depends on how many
#' background points there are, and it inherits the sampling bias of those
#' records. If the held-out data are biased, the recalibration transfers
#' the bias. Recalibrate to absolute probabilities only with presence-absence
#' data from a representative design.
#'
#' **Status and what to vary.** Established methods (Platt 1999; Zadrozny
#' & Elkan 2002); preENM applies them to prediction rasters. Compare the two
#' methods, and the folds.
#'
#' @param obs Observations of the held-out records (1 presence, 0 absence or
#'   background).
#' @param pred Predictions at those records (0-1).
#' @param newdata Predictions to recalibrate: a [terra::SpatRaster] (or a
#'   path, or the result of [ensemble_models()]) or a numeric vector. `NULL` recalibrates nothing and returns the
#'   mapping.
#' @param method `"isotonic"` or `"platt"`.
#' @param folds Optional fold of each held-out record, for cross-validated
#'   recalibration.
#' @param bins,binning Bins of [calibration_curve()] for the metrics.
#' @param filename Optional GeoTIFF for a recalibrated raster.
#' @param overwrite Overwrite `filename`.
#' @param rescale Bring the predictions to the 0-1 scale (`TRUE`, `FALSE`
#'   or the scale as a number, e.g. 1000), with one scale for `pred` and
#'   `newdata`, which come from the same model. When `pred` is already on
#'   0-1 and `newdata` is not (a raw map), only `newdata` is divided.
#'   `predict()` reads new data on the scale the mapping was fitted on. See
#'   *Prediction scales* in [extract_predictions()].
#' @return An object of class `recalibration`: `predictions` (the
#'   recalibrated `newdata`), `mapping` (the fitted mapping: for isotonic the
#'   knots `x` and `y` of the step function, for Platt the coefficients),
#'   `before` and `after` ([calibration_curve()] results on the held-out
#'   records; `after` out-of-fold with `folds`), `auc` (before and after),
#'   `withheld` (the observations, predictions and recalibrated values) and
#'   `settings`. `predict(x, newdata)` applies the mapping to another
#'   projection. See [plot_recalibrate()].
#' @references Platt, J.C. (1999) Probabilistic outputs for support vector
#'   machines and comparisons to regularized likelihood methods. In: Smola,
#'   A.J., Bartlett, P., Schoelkopf, B., Schuurmans, D. (eds.) *Advances in
#'   Large Margin Classifiers*. MIT Press, Cambridge, 61-74.
#'
#'   Zadrozny, B., Elkan, C. (2002) Transforming classifier scores into
#'   accurate multiclass probability estimates. *Proceedings of the 8th ACM
#'   SIGKDD International Conference on Knowledge Discovery and Data
#'   Mining*, 694-699. \doi{10.1145/775047.775151}
#'
#'   Niculescu-Mizil, A., Caruana, R. (2005) Predicting good probabilities
#'   with supervised learning. *Proceedings of the 22nd International
#'   Conference on Machine Learning*, 625-632. \doi{10.1145/1102351.1102430}
#'
#'   Schwarz, J., Heider, D. (2019) GUESS: projecting machine learning scores
#'   to well-calibrated probability estimates for clinical decision-making.
#'   *Bioinformatics* 35, 2458-2465. \doi{10.1093/bioinformatics/bty984}
#'
#'   Kass, J.M., Smith, A.B., Warren, D.L., et al. (2025) Achieving higher
#'   standards in species distribution modeling by leveraging the diversity
#'   of available software. *Ecography* 2025, e07346.
#'   \doi{10.1111/ecog.07346}
#' @seealso [calibration_curve()], [brier_decompose()],
#'   [plot_recalibrate()]
#' @export
#' @examples
#' set.seed(1)
#' p <- runif(2000)                       # well-calibrated suitability
#' y <- rbinom(2000, 1, p)
#' q <- p^3                               # a model that predicts too low
#' i <- 1:1000                            # held-out records
#' rc <- recalibrate(y[i], q[i], newdata = q[-i])
#' rc
#' plot_recalibrate(rc)
#' # cross-validated, and applied to a raster
#' sim <- simulate_enm_data(seed = 1)
#' rr <- recalibrate(y[i], q[i], newdata = sim$models[[1]],
#'                   folds = rep(1:5, 200))
#' rr$predictions
#' predict(rr, c(0.1, 0.5, 0.9))
recalibrate <- function(obs, pred, newdata = NULL,
                        method = c("isotonic", "platt"), folds = NULL,
                        bins = 10, binning = c("width", "count"),
                        filename = "", overwrite = FALSE, rescale = TRUE) {
  method <- match.arg(method)
  binning <- match.arg(binning)
  if (length(obs) != length(pred)) {
    stop("`obs` and `pred` must have the same length.", call. = FALSE)
  }
  ok <- !is.na(obs) & !is.na(pred)
  if (!all(obs[ok] %in% c(0, 1))) stop("`obs` must be 0 or 1.",
                                       call. = FALSE)
  if (!is.null(newdata) && !is.numeric(newdata) && !is.data.frame(newdata)) {
    newdata <- as_grid(newdata)
  }
  if (!is.null(newdata) && !is.numeric(newdata) &&
      !inherits(newdata, "SpatRaster")) {
    stop("`newdata` must be a SpatRaster, a raster path or numbers.",
         call. = FALSE)
  }
  # one model, so one scale for the fitting records and the new data
  div <- paired_divisors(pred[ok], recal_range(newdata), rescale)
  p <- pred[ok] / div[["ref"]]
  y <- obs[ok]
  fo <- if (is.null(folds)) NULL else {
    if (length(folds) != length(obs)) {
      stop("`folds` must have one value per record.", call. = FALSE)
    }
    folds[ok]
  }
  if (any(p < 0 | p > 1)) {
    stop("Predictions outside 0-1 cannot be recalibrated to frequencies.",
         call. = FALSE)
  }
  if (length(unique(y)) < 2) {
    stop("The held-out records need both presences and zeros.",
         call. = FALSE)
  }
  # the records to recalibrate must not be the fitting records themselves
  if (is.numeric(newdata) && !inherits(newdata, "SpatRaster") &&
      length(newdata) == length(pred) &&
      isTRUE(all.equal(as.numeric(newdata), as.numeric(pred)))) {
    stop("`newdata` are the records the mapping is fitted on: fitting and ",
         "applying on the same records gives an optimistic, circular ",
         "result. Fit on held-out records and apply to other predictions, ",
         "or give `folds` and leave `newdata` out to recalibrate the ",
         "held-out records out-of-fold.", call. = FALSE)
  }
  fit <- recal_fit(y, p, method)
  # recalibrated held-out values: out-of-fold with folds, else in-sample
  if (!is.null(fo)) {
    r_in <- numeric(length(y))
    for (k in unique(fo)) {
      te <- fo == k
      if (length(unique(y[!te])) < 2) {
        stop("A training set of the folds lacks presences or zeros.",
             call. = FALSE)
      }
      r_in[te] <- recal_apply(recal_fit(y[!te], p[!te], method), p[te])
    }
  } else {
    r_in <- recal_apply(fit, p)
  }
  before <- calibration_curve(y, p, bins = bins, binning = binning,
                              rescale = FALSE)
  after <- calibration_curve(y, r_in, bins = bins, binning = binning,
                             rescale = FALSE)
  auc <- c(before = auc_score(y, p), after = auc_score(y, r_in))
  out_pred <- NULL
  if (!is.null(newdata)) {
    d2 <- div[["new"]]
    if (inherits(newdata, "SpatRaster")) {
      nd <- newdata[[1]]
      out_pred <- terra::app(nd, function(v) recal_apply(fit, v / d2))
      names(out_pred) <- paste0(names(nd), "_recalibrated")
      if (nzchar(filename)) {
        out_pred <- terra::writeRaster(out_pred, filename,
                                       overwrite = overwrite)
      }
    } else {
      out_pred <- recal_apply(fit, newdata / d2)
    }
  }
  structure(list(predictions = out_pred, mapping = fit, before = before,
                 after = after, auc = auc,
                 withheld = data.frame(obs = y, pred = p, recalibrated = r_in),
                 settings = list(method = method, cv = !is.null(fo),
                                 n = length(y), n_folds = if (is.null(fo))
                                   NA_integer_ else length(unique(fo)),
                                 divisor = div[["ref"]],
                                 divisor_new = div[["new"]])),
            class = "recalibration")
}

# Fit a recalibration mapping (internal)
recal_fit <- function(y, p, method) {
  if (method == "platt") {
    lp <- stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
    g <- suppressWarnings(stats::glm.fit(cbind(1, lp), y,
                                         family = stats::binomial()))
    cf <- unname(g$coefficients)
    if (!is.finite(cf[2]) || cf[2] <= 0) {
      warning("The fitted Platt slope is not positive: the predictions do ",
              "not rank the held-out records, and recalibration would ",
              "reverse or flatten them.", call. = FALSE)
    }
    return(list(method = "platt", intercept = cf[1], slope = cf[2]))
  }
  # isotonic regression on the distinct predicted values, weighted by their
  # counts (pool adjacent violators)
  ux <- sort(unique(p))
  g <- match(p, ux)
  w <- tabulate(g, length(ux))
  m <- as.numeric(tapply(y, factor(g, seq_along(ux)), mean))
  val <- m
  wt <- w
  start <- seq_along(ux)
  end <- seq_along(ux)
  k <- 1
  # blocks as a stack
  bv <- numeric(0)
  bw <- numeric(0)
  bs <- integer(0)
  be <- integer(0)
  for (i in seq_along(ux)) {
    bv <- c(bv, val[i])
    bw <- c(bw, wt[i])
    bs <- c(bs, i)
    be <- c(be, i)
    while (length(bv) > 1 && bv[length(bv) - 1] > bv[length(bv)]) {
      n <- length(bv)
      nw <- bw[n - 1] + bw[n]
      bv[n - 1] <- (bv[n - 1] * bw[n - 1] + bv[n] * bw[n]) / nw
      bw[n - 1] <- nw
      be[n - 1] <- be[n]
      bv <- bv[-n]
      bw <- bw[-n]
      bs <- bs[-n]
      be <- be[-n]
    }
  }
  yy <- rep(bv, be - bs + 1)
  list(method = "isotonic", x = ux, y = yy)
}

# Smallest and largest value of the new data (internal): every value of a
# vector; for a raster the stored range, or that of all its cells
recal_range <- function(newdata) {
  if (inherits(newdata, "SpatRaster")) {
    return(layer_ranges(newdata[[1]], compute = TRUE)[1, ])
  }
  finite_range(newdata)
}

# Apply a recalibration mapping (internal)
recal_apply <- function(fit, v) {
  out <- rep(NA_real_, length(v))
  ok <- !is.na(v)
  if (!any(ok)) return(out)
  if (fit$method == "platt") {
    lp <- stats::qlogis(pmin(pmax(v[ok], 1e-6), 1 - 1e-6))
    out[ok] <- stats::plogis(fit$intercept + fit$slope * lp)
  } else if (length(fit$x) == 1) {
    out[ok] <- fit$y
  } else {
    # step function between the knots, interpolated linearly within a block
    # boundary, constant outside the fitted range
    out[ok] <- stats::approx(fit$x, fit$y, v[ok], method = "linear",
                             rule = 2, ties = mean)$y
  }
  out
}

#' @rdname recalibrate
#' @param object A `recalibration` object.
#' @param ... Not used.
#' @export
predict.recalibration <- function(object, newdata, rescale = TRUE, ...) {
  if (!is.null(newdata) && !is.numeric(newdata) && !is.data.frame(newdata)) {
    newdata <- as_grid(newdata)
  }
  d <- recal_divisor(object$settings, recal_range(newdata), rescale)
  if (inherits(newdata, "SpatRaster")) {
    r <- terra::app(newdata[[1]],
                    function(v) recal_apply(object$mapping, v / d))
    names(r) <- paste0(names(newdata)[1], "_recalibrated")
    return(r)
  }
  recal_apply(object$mapping, as.numeric(newdata) / d)
}

# Divisor for the new data of a fitted recalibration (internal): the scale of
# the records it was fitted on; when these were on 0-1 and the new data are
# not, that of the new data given to recalibrate(), or judged from them
recal_divisor <- function(settings, new, rescale) {
  if (!isTRUE(rescale)) {
    return(paired_divisors(c(0, 1), new, rescale, before = 1)[["new"]])
  }
  d <- settings$divisor
  if (d == 1) {
    b <- settings$divisor_new
    return(paired_divisors(c(0, 1), new, TRUE,
                           before = if (isTRUE(b > 1)) b)[["new"]])
  }
  if (!is.na(new[2]) && new[2] <= scale_tolerance) {
    warning("The new data (max ", signif(new[2], 3), ") have no value above ",
            scale_tolerance, ", while the mapping was fitted on predictions ",
            "on 0-", d, "; they were read on the same scale and divided by ",
            d, ". Use rescale = 1 if they are on 0-1.", call. = FALSE)
  } else if (!is.na(new[2]) && new[2] > scale_tolerance * d) {
    warning("The new data (max ", signif(new[2], 3), ") exceed the 0-", d,
            " scale of the predictions the mapping was fitted on. State the ",
            "scale with `rescale`.", call. = FALSE)
  }
  d
}

#' @export
print.recalibration <- function(x, digits = 3, ...) {
  s <- x$settings
  b <- x$before$summary
  a <- x$after$summary
  f <- function(v) format(round(v, digits), nsmall = 2)
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Recalibration (", s$method, ") fitted on ", s$n, " held-out records",
      if (s$cv) paste0(", ", s$n_folds, "-fold cross-validated"),
      "\n\nIN SHORT\n", sep = "")
  say(paste0("Calibration slope ", f(b$slope), " -> ", f(a$slope),
             " (1 = calibrated), intercept ", f(b$intercept), " -> ",
             f(a$intercept), " (0 = calibrated); reliability term of the ",
             "Brier score ", f(b$reliability), " -> ", f(a$reliability),
             " (lower is better)."))
  if (!s$cv) {
    say(paste0("These are measured on the records the mapping was fitted ",
               "on, so the improvement is optimistic: give `folds` for an ",
               "out-of-fold estimate."))
  }
  say(paste0("AUC ", f(x$auc[["before"]]), " -> ", f(x$auc[["after"]]),
             ": recalibration keeps the order of the predictions",
             if (s$method == "isotonic") " (up to ties)" else "",
             if (s$cv) paste0(" within a fold; each fold has its own ",
                              "mapping, so across folds the order changes ",
                              "slightly") else "",
             ", and AUC does not show whether it worked."))
  say(paste0("With background points instead of absences, the observed ",
             "frequency is the share of presences among the records ",
             "supplied, not a probability of occurrence: the recalibration ",
             "inherits their sampling bias."))
  if (!is.null(x$predictions)) {
    say(paste0("Recalibrated: ", if (inherits(x$predictions, "SpatRaster"))
      "a raster (x$predictions)" else paste0(length(x$predictions),
                                             " predictions (x$predictions)"),
      "; predict(x, newdata) applies the mapping to another projection."))
  }
  invisible(x)
}

#' Plot a recalibration
#'
#' The calibration curve of the held-out records before and after
#' recalibration (observed frequency per bin against the mean prediction,
#' with the line of perfect calibration) and the fitted mapping from the
#' original to the recalibrated prediction.
#'
#' @param x A `recalibration` object.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to; the format follows the
#'   extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @references Zadrozny, B., Elkan, C. (2002) Transforming classifier
#'   scores into accurate multiclass probability estimates. *Proceedings of
#'   the 8th ACM SIGKDD International Conference on Knowledge Discovery and
#'   Data Mining*, 694-699. \doi{10.1145/775047.775151}
#' @seealso [recalibrate()], [plot_calibration()]
#' @export
#' @examples
#' # see ?recalibrate
plot_recalibrate <- function(x, base_size = 11, file = NULL, width = 2100,
                             height = 1650) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "recalibration")) {
    stop("`x` must come from recalibrate().", call. = FALSE)
  }
  lab_b <- paste0("before (", x$settings$n, " records)")
  lab_a <- paste0("after", if (x$settings$cv) " (out-of-fold)" else
    " (in-sample)")
  bins <- rbind(data.frame(x$before$bins[c("mean_pred", "observed",
                                           "lower", "upper")],
                           curve = lab_b),
                data.frame(x$after$bins[c("mean_pred", "observed",
                                          "lower", "upper")],
                           curve = lab_a))
  grid <- seq(0, 1, length.out = 201)
  mp <- data.frame(mean_pred = grid, observed = recal_apply(x$mapping, grid),
                   curve = "mapping")
  lv <- c(lab_b, lab_a, "mapping")
  bins$curve <- factor(bins$curve, lv)
  mp$curve <- factor(mp$curve, lv)
  pal <- stats::setNames(c("#d95f02", "#1b9e77", "#7570b3"), lv)
  ggplot2::ggplot(bins, ggplot2::aes(.data$mean_pred, .data$observed,
                                     colour = .data$curve)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                         colour = "#8a8a86") +
    ggplot2::geom_line(data = mp, linewidth = 0.8) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower,
                                        ymax = .data$upper),
                           width = 0.015, colour = "#bdbdbd") +
    ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::scale_colour_manual(values = pal, name = NULL) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "Predicted (mean per bin); mapping: original value",
                  y = "Observed frequency; mapping: recalibrated value",
                  title = paste0("Recalibration (", x$settings$method, ")"),
                  subtitle = "Dashed: perfect calibration; grey bars: 95% intervals.") +
    theme_enm(base_size, "#3a3a38", "#8a8a86")
}
