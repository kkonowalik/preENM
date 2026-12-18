# Stability of variable importance

#' How stable is variable importance across runs, algorithms and regions?
#'
#' Variable importance from one model run is a weak basis for ecological
#' interpretation: it changes between algorithms, which measure it
#' differently, between cross-validation folds and replicates, and between
#' regions or scenarios. `importance_stability()` takes importance from any
#' software as a long table and reports, for every variable:
#'
#' * its mean share of importance (importance normalised to sum to 1 in
#'   each run, so that measures on different scales can be combined);
#' * its mean rank and the standard deviation of its rank over runs;
#' * the share of runs in which it is the most important variable;
#'
#' and, for the whole set, the agreement of the rankings over runs:
#' Kendall's W (Kendall & Babington Smith 1939; 1 = every run ranks the
#' variables alike, 0 = no agreement), overall and per algorithm, and the
#' rank correlation of the mean ranks between algorithms. With `group`
#' (regions, scenarios, periods) it says whether the most important
#' variable differs between groups: a sign of genuine differences in the
#' species' response, or of a model that will transfer poorly.
#'
#' Even a stable importance need not be right: in simulations, models failed
#' to tell an influential variable from an uninfluential one with fewer than
#' 8-64 training occurrences, prevalence above 0.5, a small extent, coarse
#' environmental data or predictors correlated at |r| > 0.7 (Smith & Santos
#' 2020). Stability across runs is necessary for interpretation, not
#' sufficient.
#'
#' **Status and limits.** Kendall's W is established; this summary of
#' importance is preENM's. It consumes importance computed elsewhere and
#' fits nothing. Importance is shared among correlated predictors, so an
#' unstable ranking of two correlated variables says little. Permutation
#' importance, response-curve sensitivity and model-specific measures differ;
#' compare like with like (`value` from one kind of measure). The grades of
#' W (at least 0.7 strong, 0.4 moderate agreement) are preENM defaults, not
#' from the literature. **What to vary.** Algorithms, runs and groups.
#'
#' @param importance Long table: one row per variable and run.
#' @param variable,value Columns with the variable and its importance
#'   (larger = more important).
#' @param algorithm,run,group Optional columns: the algorithm, the run
#'   (replicate, fold, background set) and a grouping such as region or
#'   scenario. A run is identified by algorithm, group and run together.
#' @return An object of class `importance_stability`: `variables` (one row
#'   per variable: `mean_share`, `mean_rank`, `sd_rank`, `top_share`),
#'   `agreement` (Kendall's W overall and per algorithm, with the number of
#'   runs), `algorithms` (rank correlations of the mean ranks between
#'   algorithms, or `NULL`), `groups` (top variable per group, or `NULL`),
#'   `ranks` (the rank of every variable in every run) and `settings`.
#' @seealso [compare_to_random()], [variable_relevance()]
#' @references Kendall, M.G., Babington Smith, B. (1939) The problem of m
#'   rankings. *The Annals of Mathematical Statistics* 10, 275-287.
#'   \doi{10.1214/aoms/1177732186}
#'
#'   Smith, A.B., Santos, M.J. (2020) Testing the ability of species
#'   distribution models to infer variable importance. *Ecography* 43,
#'   1801-1813. \doi{10.1111/ecog.05317}
#' @examples
#' set.seed(1)
#' imp <- expand.grid(variable = c("temp", "prec", "soil", "slope"),
#'                    run = 1:5, algorithm = c("GLM", "RF"),
#'                    stringsAsFactors = FALSE)
#' imp$importance <- c(temp = 40, prec = 30, soil = 10, slope = 5)[
#'   imp$variable] + stats::rnorm(nrow(imp), 0, 6)
#' st <- importance_stability(imp)
#' st
#' plot_importance_stability(st)
#' @export
importance_stability <- function(importance, variable = "variable",
                                 value = "importance", algorithm = NULL,
                                 run = NULL, group = NULL) {
  d <- as.data.frame(importance, stringsAsFactors = FALSE)
  if (is.null(algorithm) && "algorithm" %in% names(d)) algorithm <- "algorithm"
  if (is.null(run) && "run" %in% names(d)) run <- "run"
  miss <- setdiff(c(variable, value, algorithm, run, group), names(d))
  if (length(miss)) {
    stop("Column(s) not found: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  v <- as.character(d[[variable]])
  imp <- as.numeric(d[[value]])
  alg <- if (is.null(algorithm)) rep("all", nrow(d)) else
    as.character(d[[algorithm]])
  grp <- if (is.null(group)) rep("all", nrow(d)) else as.character(d[[group]])
  rn <- if (is.null(run)) rep("1", nrow(d)) else as.character(d[[run]])
  key <- paste(alg, grp, rn, sep = "\r")
  vars <- unique(v)
  if (length(vars) < 2) stop("At least two variables are needed.",
                             call. = FALSE)
  # one row per run: share and rank of every variable
  runs <- split(seq_len(nrow(d)), key)
  R <- do.call(rbind, lapply(names(runs), function(k) {
    i <- runs[[k]]
    x <- stats::setNames(rep(NA_real_, length(vars)), vars)
    x[v[i]] <- imp[i]
    pos <- pmax(x, 0)
    share <- if (sum(pos, na.rm = TRUE) > 0) pos / sum(pos, na.rm = TRUE) else
      pos * NA
    rk <- rank(-x, ties.method = "average", na.last = "keep")
    data.frame(run_key = k, algorithm = alg[i[1]], group = grp[i[1]],
               variable = vars, share = unname(share), rank = unname(rk),
               stringsAsFactors = FALSE)
  }))
  vt <- do.call(rbind, lapply(vars, function(x) {
    r <- R[R$variable == x, ]
    data.frame(variable = x, mean_share = mean(r$share, na.rm = TRUE),
               mean_rank = mean(r$rank, na.rm = TRUE),
               sd_rank = if (sum(!is.na(r$rank)) > 1)
                 stats::sd(r$rank, na.rm = TRUE) else NA_real_,
               top_share = mean(r$rank == 1, na.rm = TRUE))
  }))
  vt <- vt[order(vt$mean_rank), , drop = FALSE]
  rownames(vt) <- NULL
  kendall <- function(sub) {
    M <- stats::reshape(sub[c("run_key", "variable", "rank")],
                        idvar = "run_key", timevar = "variable",
                        direction = "wide")
    M <- as.matrix(M[, -1, drop = FALSE])
    M <- M[stats::complete.cases(M), , drop = FALSE]
    m <- nrow(M)
    n <- ncol(M)
    if (m < 2 || n < 2) return(c(W = NA_real_, runs = m))
    Rj <- colSums(M)
    S <- sum((Rj - mean(Rj))^2)
    c(W = 12 * S / (m^2 * (n^3 - n)), runs = m)
  }
  agr <- rbind(data.frame(algorithm = "all", t(kendall(R))),
               if (length(unique(alg)) > 1) do.call(rbind, lapply(
                 unique(alg), function(a) {
                   data.frame(algorithm = a, t(kendall(R[R$algorithm == a, ])))
                 })))
  rownames(agr) <- NULL
  algs <- NULL
  if (length(unique(alg)) > 1) {
    mr <- sapply(unique(alg), function(a) {
      tapply(R$rank[R$algorithm == a], factor(R$variable[R$algorithm == a],
                                               vars), mean, na.rm = TRUE)
    })
    algs <- do.call(rbind, utils::combn(unique(alg), 2, simplify = FALSE,
                                         FUN = function(pr) {
      data.frame(algorithm_1 = pr[1], algorithm_2 = pr[2],
                 spearman = suppressWarnings(stats::cor(
                   mr[, pr[1]], mr[, pr[2]], method = "spearman",
                   use = "na.or.complete")))
    }))
  }
  groups <- NULL
  if (!is.null(group)) {
    groups <- do.call(rbind, lapply(unique(grp), function(g) {
      r <- R[R$group == g, ]
      mr <- tapply(r$rank, r$variable, mean, na.rm = TRUE)
      first <- which.min(mr)
      data.frame(group = g, top_variable = if (length(first))
        names(mr)[first] else NA_character_,
        top_mean_rank = if (length(first)) mr[[first]] else NA_real_)
    }))
  }
  structure(list(variables = vt, agreement = agr, algorithms = algs,
                 groups = groups, ranks = R,
                 settings = list(n_runs = length(runs),
                                 n_variables = length(vars),
                                 algorithms = unique(alg))),
            class = "importance_stability")
}

# Grade of Kendall's W (internal)
w_grade <- function(w) {
  if (is.na(w)) return("not computed")
  if (w >= 0.7) "strong" else if (w >= 0.4) "moderate" else "weak"
}

#' @export
print.importance_stability <- function(x, digits = 2, ...) {
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Stability of variable importance: ", s$n_variables, " variables, ",
      s$n_runs, " runs", if (length(s$algorithms) > 1)
        paste0(", ", length(s$algorithms), " algorithms"),
      "\n\nIN SHORT\n", sep = "")
  v <- x$variables
  W <- x$agreement$W[1]
  if (all(is.na(v$mean_rank))) {
    say(paste0("The importance of every variable is missing in every run: ",
               "there is nothing to rank."))
    return(invisible(x))
  }
  full <- x$agreement$runs[1]
  if (!is.na(W)) {
    say(paste0("The ranking of the variables agrees ", w_grade(W),
               "ly over runs (Kendall's W = ", formatC(W, format = "f",
                                                       digits = 2), ")."))
  } else if (s$n_runs == 1) {
    say(paste0("Whether the ranking of the variables is stable cannot be ",
               "judged from one run: repeat the model with other folds, ",
               "replicates or algorithms."))
  } else {
    say(paste0("Whether the ranking of the variables is stable cannot be ",
               "judged: ", if (full == 1) "only one run has" else
                 "no run has", " a value for every variable."))
  }
  top <- v[1, ]
  say(paste0(top$variable, " is the most important on average (",
             round(100 * top$mean_share), "% of importance) and first in ",
             round(100 * top$top_share), "% of runs",
             if (top$top_share < 0.5) "; no variable is reliably first" else "",
             "."))
  if (!is.null(x$algorithms) && all(is.na(x$algorithms$spearman))) {
    say(paste0("Whether the algorithms agree on the order of the variables ",
               "cannot be judged: their mean ranks tie, so the rank ",
               "correlation is undefined."))
  } else if (!is.null(x$algorithms)) {
    lo <- min(x$algorithms$spearman, na.rm = TRUE)
    say(paste0("Algorithms ", if (lo >= 0.8) "agree" else "disagree",
               " on the order of the variables (lowest rank correlation ",
               formatC(lo, format = "f", digits = 2), "); they measure ",
               "importance differently, so read the order with the ",
               "consensus of several."))
  }
  if (!is.null(x$groups) && nrow(x$groups) > 1) {
    tv <- unique(x$groups$top_variable)
    if (length(tv) == 1) {
      say(paste0(tv, " is the most important variable in every group."))
    } else {
      say(paste0("The most important variable differs between groups (",
                 paste0(x$groups$group, ": ", x$groups$top_variable,
                        collapse = "; "),
                 "): a different response of the species, or a model that ",
                 "will transfer poorly between them."))
    }
  }
  cat("\n")
  show <- v
  num <- vapply(show, is.double, logical(1))
  show[num] <- lapply(show[num], round, digits)
  print(show, row.names = FALSE)
  cat("", strwrap(paste0(
    "mean_share = mean share of importance (normalised to 1 in each run); ",
    "top_share = share of runs in which the variable ranks first. Kendall's ",
    "W at least 0.7 strong, 0.4 moderate: preENM defaults, not from the ",
    "literature."), width = 76), sep = "\n")
  sensitivity_footer("the algorithm, run and region behind variable importance")
  invisible(x)
}

#' Plot the stability of variable importance
#'
#' The rank of every variable over runs (1 = most important), per
#' algorithm.
#'
#' @param x An `importance_stability` object.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
#'   `c("fig.png", "fig.pdf")`; the format follows the extension, and a
#'   name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @seealso [importance_stability()]
#' @references Kendall, M.G., Babington Smith, B. (1939) The problem of m
#'   rankings. *The Annals of Mathematical Statistics* 10, 275-287.
#'   \doi{10.1214/aoms/1177732186}
#' @examples
#' # see ?importance_stability
#' @export
plot_importance_stability <- function(x, base_size = 11, file = NULL,
                                      width = 2100, height = 1350) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "importance_stability")) {
    stop("`x` must come from importance_stability().", call. = FALSE)
  }
  R <- x$ranks[!is.na(x$ranks$rank), ]
  R$variable <- factor(R$variable, levels = rev(x$variables$variable))
  algs <- x$settings$algorithms
  pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02")
  cnt <- table(R$algorithm[!duplicated(R$run_key)])
  lab <- sprintf("%s (%d runs)", names(cnt), as.integer(cnt))
  ggplot2::ggplot(R, ggplot2::aes(x = .data$rank, y = .data$variable,
                                  fill = .data$algorithm)) +
    ggplot2::geom_boxplot(width = 0.6, outlier.size = 0.8,
                          colour = "#4d4d4d") +
    ggplot2::scale_fill_manual(values = stats::setNames(
      rep(pal, length.out = length(names(cnt))), names(cnt)),
      labels = lab, name = NULL) +
    ggplot2::scale_x_continuous(breaks = seq_len(x$settings$n_variables)) +
    ggplot2::labs(x = "Rank (1 = most important)", y = NULL,
                  title = "Rank of each variable over runs",
                  subtitle = if (is.na(x$agreement$W[1]))
                    sprintf("%d run%s", x$settings$n_runs,
                            if (x$settings$n_runs == 1) "" else "s") else
                    sprintf("Kendall's W = %.2f over %d runs",
                            x$agreement$W[1], x$settings$n_runs)) +
    theme_enm(base_size, "#2b2b2b", "#6b6b6b") +
    ggplot2::theme(legend.position = "bottom")
}
