# Model / algorithm selection ---------------------------------------------------

#' Select models or algorithms by minimum values or Pareto optimality
#'
#' Combines the two selection rules used in practice:
#'
#' * **`"threshold"`** (default): keep every model reaching conventional
#'   minimum values on all `min_metrics` (and not exceeding the
#'   `max_metrics`, for "lower is better" metrics such as MAEbal). This drops only clearly poor models
#'   and keeps several good ones for an ensemble. Typical values: AUC >= 0.8
#'   ("excellent" discrimination; 0.7-0.8 "acceptable", Hosmer & Lemeshow
#'   2000), TSS >= 0.6 ("substantial" agreement on the Landis & Koch 1977
#'   scale), Boyce >= 0.5.
#' * **`"pareto"`**: keep only models on the Pareto front of `criteria`: no
#'   other model is better on one criterion without being worse on another.
#'   Stricter; use `tol` so that differences within sampling noise count as
#'   ties.
#' * **`"both"`**: models that reach the minimum values *and* are on the
#'   Pareto front (if none, those reaching the minimum values).
#'
#' **Choosing the rule.** The Pareto front finds the best single models (the
#' best trade-offs), not a group: a model can be on the front through one
#' criterion alone (e.g. the best present-day fit) while being weak on
#' another (e.g. hindcasts). For an ensemble, the minimum values usually
#' give a more robust set; compare the candidate sets on independent data
#' where you can.
#'
#' Both rules are always computed and reported (`pass`, `pareto`), so you can
#' compare them; `rule` only decides which one fills `selected`. If no model
#' passes all minimum values, the Pareto front is used instead, with a
#' warning. `rank_mean` (mean rank over `criteria`, 1 = best) orders the
#' output.
#'
#' Any table with a `model` column and metric columns works: the output of
#' [evaluate_cv()], [evaluate_models()] or [temporal_validation()], or
#' several of them joined with [merge()], e.g. hold-out metrics together with
#' fossil validation.
#'
#' **Assumptions and limits.** The default minimum values, AUC >= 0.8 and
#' TSS >= 0.6, are widely used conventions from the scales of Hosmer &
#' Lemeshow (2000) and Landis & Koch (1977), not limits validated for
#' distribution models: AUC and TSS depend on the evaluation design, the
#' background and the extent. Set `min_metrics` (e.g. stricter values) to
#' suit the study. **What to vary.** The rule, `min_metrics` and `tol`: a
#' selection that changes with small changes of these is not robust.
#'
#' @param x A data.frame with one row per model and a `model` column.
#' @param rule `"threshold"`, `"pareto"` or `"both"` (see Details).
#' @param min_metrics Named vector of minimum values (larger = better).
#'   Metrics that are not columns of `x` are ignored with a message.
#' @param max_metrics Named vector of maximum values for "lower is better"
#'   metrics, e.g. `c(MAEbal = 0.3)`: a model passes only if it does not
#'   exceed them. Together with `min_metrics` this lets the rule require
#'   both discrimination (AUC, TSS) and calibration (MAE, MAEbal).
#' @param criteria Named character vector giving, for each Pareto criterion,
#'   `"max"` (larger is better), `"min"` (smaller is better), `"zero"`
#'   (closer to 0 is better, e.g. `bias`) or `"one"` (closer to 1 is
#'   better, e.g. `calibration_slope`). Default: the criteria that
#'   [evaluate_models()] used, so that both report the same Pareto front;
#'   for any other table AUC and MAE.
#' @param tol Tolerance for Pareto ties; see [pareto_rank()]. Default: that of
#'   [evaluate_models()] when its criteria are used, else 0.
#' @param override Optional character vector of model names to select by
#'   hand. The rules are still computed and reported.
#' @param plot Draw the selection (the first two criteria, full view and
#'   zoom; see [plot_selection()]). Default: in interactive sessions.
#' @return An object of class `enm_selection` (a data.frame): `x` with
#'   columns `pass`, `pareto`, `rank_mean` and `selected`, sorted with the
#'   selected models first. A criterion is only enforced through the
#'   minimum/maximum values: a selected model can still be much worse than
#'   the others on a criterion without a required value. Such models (worse
#'   than the other selected models by more than 1.5 interquartile ranges,
#'   with at least four selected) are reported when printing and in
#'   `attr(x, "outliers")`.
#' @references Konowalik, K., Nosol, A. (2021) Evaluation metrics and
#'   validation of presence-only species distribution models based on
#'   distributional maps with varying coverage. *Scientific Reports* 11,
#'   1482. \doi{10.1038/s41598-020-80062-1}
#'
#'   Hosmer, D.W., Lemeshow, S. (2000) *Applied Logistic Regression*, 2nd
#'   edn. Wiley, New York.
#'
#'   Landis, J.R., Koch, G.G. (1977) The measurement of observer agreement
#'   for categorical data. *Biometrics* 33, 159-174. \doi{10.2307/2529310}
#' @export
#' @examples
#' df <- data.frame(model = c("GLM", "GBM", "RF", "SRE"),
#'                  AUC = c(0.86, 0.88, 0.87, 0.71),
#'                  TSS = c(0.62, 0.65, 0.66, 0.38),
#'                  MAE = c(0.30, 0.27, 0.24, 0.41))
#' select_models(df)                                   # minimum values
#' select_models(df, max_metrics = c(MAE = 0.3))       # ... and a maximum
#' select_models(df, rule = "pareto", tol = 0.01)      # Pareto front
select_models <- function(x, rule = c("threshold", "pareto", "both"),
                          min_metrics = c(AUC = 0.8, TSS = 0.6),
                          max_metrics = NULL,
                          criteria = NULL, tol = NULL, override = NULL,
                          plot = interactive()) {
  rule <- match.arg(rule)
  # the criteria (and tolerance) of an evaluation, unless others are given
  if (is.null(criteria)) {
    criteria <- attr(x, "criteria")
    if (is.null(tol)) tol <- attr(x, "tol")
  }
  if (is.null(criteria)) criteria <- c(AUC = "max", MAE = "min")
  if (is.null(tol)) tol <- 0
  x <- as.data.frame(x)
  if (!"model" %in% names(x)) {
    stop("`x` needs a `model` column.", call. = FALSE)
  }
  check_criteria(criteria, names(criteria))

  # rule 1: minimum (and maximum) values
  miss <- setdiff(c(names(min_metrics), names(max_metrics)), names(x))
  if (length(miss)) {
    message("Minimum/maximum values ignored (no such column): ",
            paste(miss, collapse = ", "))
  }
  mins <- min_metrics[names(min_metrics) %in% names(x)]
  maxs <- if (is.null(max_metrics)) numeric(0) else
    max_metrics[names(max_metrics) %in% names(x)]
  tests <- c(lapply(names(mins), function(k) {
    !is.na(x[[k]]) & x[[k]] >= mins[[k]]
  }), lapply(names(maxs), function(k) {
    !is.na(x[[k]]) & x[[k]] <= maxs[[k]]
  }))
  x$pass <- if (length(tests)) Reduce(`&`, tests) else rep(TRUE, nrow(x))
  rule_text <- c(if (length(mins)) paste(names(mins), mins, sep = " >= "),
                 if (length(maxs)) paste(names(maxs), maxs, sep = " <= "))

  # rule 2: Pareto front (missing values count as worst)
  miss_c <- setdiff(names(criteria), names(x))
  if (length(miss_c)) {
    message("Pareto criteria ignored (no such column): ",
            paste(miss_c, collapse = ", "))
  }
  crit <- criteria[names(criteria) %in% names(x)]
  if (!length(crit)) stop("None of the `criteria` are columns of `x`.",
                          call. = FALSE)
  m <- to_minimise(x, crit)
  x$pareto <- pareto_fronts(m, tol = expand_tol(tol, names(crit))) == 1
  # (a matrix also for one model, where apply() returns a vector)
  x$rank_mean <- rowMeans(matrix(apply(m, 2, rank, ties.method = "average"),
                                 nrow = nrow(m)))

  sel <- if (!is.null(override)) {
    unknown <- setdiff(override, x$model)
    if (length(unknown)) {
      stop("Unknown model(s) in `override`: ",
           paste(unknown, collapse = ", "), call. = FALSE)
    }
    x$model %in% override
  } else if (rule == "pareto") {
    x$pareto
  } else if (rule == "both") {
    if (any(x$pass & x$pareto)) x$pass & x$pareto else x$pass
  } else {
    x$pass
  }
  if (!any(sel)) {
    warning("No model reaches all minimum/maximum values (",
            paste(rule_text, collapse = ", "),
            "); the Pareto front is selected instead.", call. = FALSE)
    sel <- x$pareto
  }
  x$selected <- sel
  outl <- selection_outliers(x, crit, c(names(mins), names(maxs)))
  x <- x[order(!x$selected, x$rank_mean), , drop = FALSE]
  rownames(x) <- NULL
  attr(x, "rule") <- if (!is.null(override)) "manual" else rule
  attr(x, "min_metrics") <- mins
  attr(x, "max_metrics") <- maxs
  attr(x, "outliers") <- outl
  attr(x, "criteria") <- crit
  attr(x, "tol") <- tol
  class(x) <- c("enm_selection", "data.frame")
  if (isTRUE(plot) && length(crit) >= 2) plot(x)
  x
}

#' @export
print.enm_selection <- function(x, digits = 3, ...) {
  if (is.null(attr(x, "criteria")) ||
      !all(c("model", "pass", "pareto", "selected") %in% names(x))) {
    return(print_plain(x, digits, ...))
  }
  mins <- attr(x, "min_metrics")
  maxs <- attr(x, "max_metrics")
  crit <- attr(x, "criteria")
  cat("Model selection (rule: ", attr(x, "rule"), ")\n", sep = "")
  rt <- c(if (length(mins)) paste(names(mins), mins, sep = " >= "),
          if (length(maxs)) paste(names(maxs), maxs, sep = " <= "))
  if (length(rt)) {
    cat("  Required values: ", paste(rt, collapse = ", "),
        " | pass: ", paste(x$model[x$pass], collapse = ", "), "\n", sep = "")
    cat("  (conventional limits, not validated for distribution models; ",
        "change them with min_metrics / max_metrics)\n", sep = "")
  }
  cat("  Pareto front (", paste(names(crit), crit, sep = ":", collapse = ", "),
      "; tol ", paste(attr(x, "tol"), collapse = "/"), "): ",
      paste(x$model[x$pareto], collapse = ", "), "\n", sep = "")
  cat("  SELECTED: ", paste(x$model[x$selected], collapse = ", "), "\n",
      sep = "")
  ol <- attr(x, "outliers")
  if (!is.null(ol) && nrow(ol)) {
    for (i in seq_len(nrow(ol))) {
      cat("  Note: ", ol$model[i], " is selected but its ", ol$metric[i],
          " (", signif(ol$value[i], 3), ") is far ", ol$side[i],
          " than the other selected models (", ol$others[i], "), and ",
          ol$metric[i], " has no required value. To require one, ",
          switch(ol$side[i],
                 higher = paste0("add max_metrics = c(", ol$metric[i],
                                 " = ...)"),
                 lower = paste0("add min_metrics = c(", ol$metric[i],
                                " = ...)"),
                 paste0("add a column abs_", ol$metric[i], " = abs(",
                        ol$metric[i], ") and max_metrics = c(abs_",
                        ol$metric[i], " = ...)")),
          ".\n", sep = "")
    }
  }
  cat("\n")
  df <- as.data.frame(x)
  num <- vapply(df, is.double, logical(1))
  df[num] <- lapply(df[num], round, digits = digits)
  print(df, row.names = FALSE, ...)
  invisible(x)
}

# Selected models far worse than the other selected models on a criterion
# that has no required value (Tukey fence on the worse side) (internal)
selection_outliers <- function(x, crit, required) {
  empty <- data.frame(model = character(0), metric = character(0),
                      value = numeric(0), side = character(0),
                      others = character(0), stringsAsFactors = FALSE)
  s <- x[x$selected, , drop = FALSE]
  if (nrow(s) < 4) return(empty)
  out <- lapply(setdiff(names(crit), required), function(k) {
    v <- s[[k]]
    worse <- switch(crit[[k]], max = -v, min = v, zero = abs(v),
                    one = abs(v - 1))
    q <- stats::quantile(worse, c(0.25, 0.75), na.rm = TRUE, names = FALSE)
    hit <- !is.na(worse) & worse > q[2] + 1.5 * diff(q) &
      worse - stats::median(worse, na.rm = TRUE) > 1e-9
    if (!any(hit)) return(NULL)
    rg <- signif(range(v[!hit], na.rm = TRUE), 3)
    data.frame(model = s$model[hit], metric = k, value = v[hit],
               side = switch(crit[[k]], max = "lower", min = "higher",
                             zero = "further from 0",
                             one = "further from 1"),
               others = paste(rg, collapse = "-"), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  if (is.null(out)) empty else out
}
