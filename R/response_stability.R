# Stability of response curves between regions, periods or folds -------------------

#' Do the response curves of models fitted to different groups agree where
#' the groups share data?
#'
#' **In plain words.** You fitted the same model to two regions (or two
#' periods, or the folds of a cross-validation) and plotted the response
#' curves. They differ: does the species respond differently, or did one
#' model simply extrapolate over temperatures that its region does not
#' have? `response_stability()` compares the curves only where both groups
#' have data, so a real difference in response is told apart from a
#' difference caused by one group never seeing part of the gradient, and it
#' says how well each group's model predicts the other's records.
#'
#' preENM's extrapolation diagnostics ([extrapolation_risk()],
#' [niche_truncation()]) ask whether a projection presents unfamiliar
#' predictor values; they cannot see a change in the species' response to
#' familiar values. Different response regimes can share one distribution of
#' the predictors and so evade feature-space diagnostics (Chen et al. 2026).
#' Tests of non-stationarity need observations in each setting; with models
#' you fitted separately to two or more groups (regions, periods,
#' cross-validation folds), `response_stability()` compares their response
#' curves and separates three things: a different response where both
#' groups have data (instability), a difference only over a range one group
#' never sampled (extrapolation), and how well the groups' models transfer
#' to each other.
#'
#' **Input.** Response curves per group: a long table with `group`,
#' `variable`, `value` and `suitability` (e.g. partial-dependence or
#' evaluation-strip curves from your software). Alternatively, fitted values
#' at the records of each group (a `group` column, the predictors and
#' `pred`): the curves are then derived by a loess smoother of the fitted
#' values along each predictor (marginal curves, which mix in the effects of
#' correlated predictors), and the output says that they were derived, not
#' supplied. `data` gives the predictor values of each group (the records
#' and background points it was fitted to); its support per predictor is
#' the range between the `support_q` quantiles.
#'
#' **Per predictor and pair of groups:**
#' * `divergence`: the area between the two standardised curves over the
#'   support the groups share, with the predictor rescaled to 0-1 over that
#'   support, i.e. the mean absolute difference between the curves there.
#'   Each curve is divided by its maximum (`standardise = "max"`), so that a
#'   different overall prevalence is not counted as a different response.
#'   The whole curve is compared, not only its optimum and width: optima and
#'   amplitudes can agree between regions while the frequency along part of
#'   the gradient differs (Pleskova et al. 2015).
#' * `sign_change`: the fitted direction reverses within the shared support:
#'   the shared support is cut into `n_segments` parts, and in some part one
#'   curve rises and the other falls, each by at least `sign_tol`
#'   (standardised units). `reversed_share` is the share of such parts.
#' * `outside_share` and `divergence_outside`: the part of the joint support
#'   that only one group sampled, and the difference of the curves there. A
#'   difference there is extrapolation by the other group's model, not
#'   instability.
#' * With `transfer` (predictions of each group's model for the records of
#'   the other groups), the AUC of each transfer, beside the divergence of
#'   the pair: do the groups whose responses diverge transfer poorly?
#'
#' Transfer between groups is the test of transferability of Wenger & Olden
#' (2012) and Randin et al. (2006); poor transfer together with different
#' curves is evidence to investigate, not proof that the response itself
#' differs.
#'
#' Predictors are ranked by their largest divergence within shared support
#' over the pairs: the actionable output is which variable is unstable.
#' Grades: stable below 0.05, moderate below 0.15, strong above (preENM
#' defaults, not from the literature).
#'
#' **What it does not tell.** The function reports instability; it does not
#' attribute a cause.
#' * Detecting non-stationarity does not establish that a locally fitted
#'   relationship transfers: local models fitted better and reduced residual
#'   autocorrelation, yet predicted well only inside their training area
#'   (Osborne et al. 2007).
#' * A changed fitted relationship can reflect the observation process
#'   rather than the habitat, including detectability that varies in space
#'   (Thorson et al. 2023).
#' * Sampling bias distorts fitted curves, and cross-validation does not
#'   reveal it: cross-validation favoured uncorrected models although
#'   subsampling in environmental space recovered the true curves better and
#'   improved transfer (Pili et al. 2025). Divergence is a reason to look at
#'   the sampling of the groups as well as at their ecology.
#'
#' Regions with different responses have been delineated from spatially
#' varying coefficients (Pease et al. 2022; Wesselkamp et al. 2024); this
#' function compares responses of models fitted separately and fits none
#' itself.
#'
#' **Status and what to vary.** The comparison is preENM's; the curves come
#' from your models. Vary `support_q`, `standardise`, `n_segments` and
#' `sign_tol`, and the grouping itself.
#'
#' @param curves Response curves (long table) or fitted values per group
#'   (wide table with `pred`); see Details.
#' @param data Predictor values of each group (with the `group` column), for
#'   the support. Without it, the support of fitted values is their own
#'   rows, and that of supplied curves the range of the curves (with a
#'   message).
#' @param group,variable,value,suitability,pred Column names.
#' @param transfer Optional transfer results: a table with `from` (the group
#'   whose model predicted), `to` (the group predicted) and either `AUC` or
#'   `obs` and `pred` per record.
#' @param standardise `"max"` (each curve divided by its maximum) or
#'   `"none"`.
#' @param support_q Quantiles of a group's predictor values that bound its
#'   support.
#' @param n_grid Points along the shared support.
#' @param n_segments,sign_tol Parts of the shared support for the sign
#'   comparison, and the smallest change counted as a direction.
#' @param span Span of the loess smoother for curves derived from fitted
#'   values.
#' @return An object of class `response_stability`: `pairs` (one row per
#'   predictor and pair of groups: shared support, divergence, sign change,
#'   outside share and divergence, and with `transfer` the AUCs), `ranking`
#'   (one row per predictor: largest divergence, grade, sign change, rank),
#'   `support` (per group and predictor), `curves` (the standardised curves
#'   on a common grid), `transfer` and `settings` (including whether the
#'   curves were derived). See [plot_response_stability()].
#' @references Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X.,
#'   Wang, Q. (2026) Inside the area of applicability: feature-space
#'   reliability diagnostics can miss failures in a grassland biomass map.
#'   *IEEE Transactions on Geoscience and Remote Sensing* 64, 4418217.
#'   \doi{10.1109/TGRS.2026.3738126}
#'
#'   Pleskova, Z., Jirousek, M., Peterka, T., Hajek, T., Dite, D., Hajkova,
#'   P., Navratilova, J., Simova, A., Syrovatka, V., Hajek, M. (2015)
#'   Testing inter-regional variation in pH niches of fen mosses. *Journal
#'   of Vegetation Science* 27, 352-364. \doi{10.1111/jvs.12348}
#'
#'   Osborne, P.E., Foody, G.M., Suarez-Seoane, S. (2007) Non-stationarity
#'   and local approaches to modelling the distributions of wildlife.
#'   *Diversity and Distributions* 13, 313-323.
#'   \doi{10.1111/j.1472-4642.2007.00344.x}
#'
#'   Thorson, J.T., Barnes, C.L., Friedman, S.T., Morano, J.L., Siple, M.C.
#'   (2023) Spatially varying coefficients can improve parsimony and
#'   descriptive power for species distribution models. *Ecography* 2023,
#'   e06510. \doi{10.1111/ecog.06510}
#'
#'   Pili, A., Leroy, B., Zurell, D. (2025) Correcting environmental
#'   sampling bias improves transferability of species distribution models.
#'   *Ecography* 2025, e08002. \doi{10.1002/ecog.08002}
#'
#'   Pease, B.S., Pacifici, K., Kays, R., Reich, B. (2022) What drives
#'   spatially varying ecological relationships in a wide-ranging species?
#'   *Diversity and Distributions* 28, 1752-1768. \doi{10.1111/ddi.13594}
#'
#'   Wesselkamp, M., Roberts, D.R., Dormann, C.F. (2024) Identifying
#'   potential provenances for climate-change adaptation using spatially
#'   variable coefficient models. *BMC Ecology and Evolution* 24, 70.
#'   \doi{10.1186/s12862-024-02260-z}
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
#' @seealso [plot_response_stability()], [response_check()],
#'   [extrapolation_risk()], [worst_fold()]
#' @export
#' @examples
#' # curves of models fitted separately to two regions (from your software)
#' x <- seq(0, 30, length.out = 61)
#' curves <- rbind(
#'   data.frame(group = "north", variable = "temp", value = x,
#'              suitability = dnorm(x, 15, 5)),
#'   data.frame(group = "south", variable = "temp", value = x,
#'              suitability = dnorm(x, 15, 5)),
#'   data.frame(group = "north", variable = "prec", value = x,
#'              suitability = plogis((x - 10) / 3)),
#'   data.frame(group = "south", variable = "prec", value = x,
#'              suitability = plogis((20 - x) / 3)))
#' set.seed(1)
#' data <- data.frame(group = rep(c("north", "south"), each = 200),
#'                    temp = c(runif(200, 0, 20), runif(200, 10, 30)),
#'                    prec = runif(400, 0, 30))
#' rs <- response_stability(curves, data)
#' rs
#' plot_response_stability(rs)
response_stability <- function(curves, data = NULL, group = "group",
                               variable = "variable", value = "value",
                               suitability = "suitability", pred = "pred",
                               transfer = NULL,
                               standardise = c("max", "none"),
                               support_q = c(0, 1), n_grid = 100,
                               n_segments = 10, sign_tol = 0.05,
                               span = 0.75) {
  standardise <- match.arg(standardise)
  if (!is.data.frame(curves)) stop("`curves` must be a data.frame.",
                                   call. = FALSE)
  if (!group %in% names(curves)) {
    stop("`curves` needs a `", group, "` column.", call. = FALSE)
  }
  if (length(support_q) != 2 || support_q[1] < 0 || support_q[2] > 1 ||
      support_q[1] >= support_q[2]) {
    stop("`support_q` must be two quantiles, lower first.", call. = FALSE)
  }
  long <- all(c(variable, value, suitability) %in% names(curves))
  derived <- FALSE
  if (long) {
    cur <- data.frame(group = as.character(curves[[group]]),
                      variable = as.character(curves[[variable]]),
                      value = as.numeric(curves[[value]]),
                      suitability = as.numeric(curves[[suitability]]),
                      stringsAsFactors = FALSE)
    cur <- cur[stats::complete.cases(cur), , drop = FALSE]
  } else if (pred %in% names(curves)) {
    derived <- TRUE
    vars_w <- setdiff(names(curves)[vapply(curves, is.numeric, logical(1))],
                      c(pred, "obs"))
    if (!length(vars_w)) stop("No predictor columns in `curves`.",
                              call. = FALSE)
    if (is.null(data)) {
      data <- curves[c(group, vars_w)]
    }
    cur <- do.call(rbind, lapply(split(curves, curves[[group]]), function(g) {
      do.call(rbind, lapply(vars_w, function(v) {
        ok <- stats::complete.cases(g[[v]], g[[pred]])
        xv <- g[[v]][ok]
        yv <- g[[pred]][ok]
        if (length(unique(xv)) < 5) return(NULL)
        grid <- seq(min(xv), max(xv), length.out = n_grid)
        fit <- tryCatch(stats::loess(yv ~ xv, span = span, degree = 2),
                        error = function(e) NULL)
        yy <- if (is.null(fit)) stats::approx(xv, yv, grid, ties = mean)$y
          else stats::predict(fit, data.frame(xv = grid))
        data.frame(group = as.character(g[[group]][1]), variable = v,
                   value = grid, suitability = pmax(yy, 0),
                   stringsAsFactors = FALSE)
      }))
    }))
  } else {
    stop("`curves` needs the columns ", variable, ", ", value, " and ",
         suitability, " (curves) or `", pred, "` with predictor columns ",
         "(fitted values).", call. = FALSE)
  }
  groups <- unique(cur$group)
  if (length(groups) < 2) stop("At least two groups are needed.",
                               call. = FALSE)
  vars <- unique(cur$variable)

  # support of each group on each predictor
  from_curves <- is.null(data)
  if (from_curves) {
    message("No `data`: the support of each group is the range of its ",
            "curve, so differences outside the shared support cannot be ",
            "told from extrapolation. Give the predictor values of each ",
            "group.")
  } else if (!group %in% names(data)) {
    stop("`data` needs a `", group, "` column.", call. = FALSE)
  }
  sup <- do.call(rbind, lapply(groups, function(gname) {
    do.call(rbind, lapply(vars, function(v) {
      r <- if (!from_curves && v %in% names(data)) {
        z <- data[[v]][as.character(data[[group]]) == gname]
        z <- z[!is.na(z)]
        if (length(z)) stats::quantile(z, support_q, names = FALSE) else
          c(NA, NA)
      } else {
        range(cur$value[cur$group == gname & cur$variable == v])
      }
      data.frame(group = gname, variable = v, low = r[1], high = r[2],
                 stringsAsFactors = FALSE)
    }))
  }))

  # standardised curve of a group on a grid (NA outside its own curve)
  curve_at <- function(gname, v, xg) {
    d <- cur[cur$group == gname & cur$variable == v, , drop = FALSE]
    if (nrow(d) < 2) return(rep(NA_real_, length(xg)))
    d <- d[order(d$value), , drop = FALSE]
    y <- d$suitability
    if (standardise == "max") {
      mx <- max(y, na.rm = TRUE)
      if (is.finite(mx) && mx > 0) y <- y / mx
    }
    stats::approx(d$value, y, xg, rule = 1, ties = mean)$y
  }
  direction <- function(y) {
    br <- round(seq(1, length(y), length.out = n_segments + 1))
    vapply(seq_len(n_segments), function(k) {
      ch <- y[br[k + 1]] - y[br[k]]
      if (is.na(ch) || abs(ch) < sign_tol) 0 else sign(ch)
    }, numeric(1))
  }
  pairs_g <- utils::combn(groups, 2, simplify = FALSE)
  prs <- do.call(rbind, lapply(vars, function(v) {
    do.call(rbind, lapply(pairs_g, function(pg) {
      s1 <- sup[sup$group == pg[1] & sup$variable == v, ]
      s2 <- sup[sup$group == pg[2] & sup$variable == v, ]
      lo <- max(s1$low, s2$low)
      hi <- min(s1$high, s2$high)
      jlo <- min(s1$low, s2$low)
      jhi <- max(s1$high, s2$high)
      shared <- is.finite(lo) && is.finite(hi) && hi > lo
      div <- sc <- rev_sh <- NA
      if (shared) {
        xg <- seq(lo, hi, length.out = n_grid)
        y1 <- curve_at(pg[1], v, xg)
        y2 <- curve_at(pg[2], v, xg)
        ok <- !is.na(y1) & !is.na(y2)
        if (sum(ok) >= 2) {
          div <- mean(abs(y1[ok] - y2[ok]))
          d1 <- direction(y1)
          d2 <- direction(y2)
          opp <- d1 * d2 < 0
          sc <- any(opp)
          rev_sh <- mean(opp)
        }
      }
      # outside the shared support: only one group sampled it
      out_share <- if (jhi > jlo) 1 - max(0, hi - lo) / (jhi - jlo) else 0
      div_out <- NA_real_
      if (out_share > 0) {
        xo <- seq(jlo, jhi, length.out = n_grid)
        outside <- if (shared) xo < lo | xo > hi else rep(TRUE, length(xo))
        y1 <- curve_at(pg[1], v, xo)
        y2 <- curve_at(pg[2], v, xo)
        ok <- outside & !is.na(y1) & !is.na(y2)
        if (any(ok)) div_out <- mean(abs(y1[ok] - y2[ok]))
      }
      data.frame(variable = v, group_a = pg[1], group_b = pg[2],
                 shared_low = if (shared) lo else NA_real_,
                 shared_high = if (shared) hi else NA_real_,
                 divergence = div, sign_change = sc,
                 reversed_share = rev_sh, outside_share = out_share,
                 divergence_outside = div_out, stringsAsFactors = FALSE)
    }))
  }))
  rownames(prs) <- NULL

  # transfer between the groups
  tr_tab <- NULL
  if (!is.null(transfer)) {
    td <- as.data.frame(transfer, stringsAsFactors = FALSE)
    if (!all(c("from", "to") %in% names(td))) {
      stop("`transfer` needs columns from and to.", call. = FALSE)
    }
    if ("AUC" %in% names(td)) {
      tr_tab <- stats::aggregate(AUC ~ from + to, td, mean)
    } else if (all(c("obs", "pred") %in% names(td))) {
      key <- paste(td$from, td$to, sep = "\r")
      tr_tab <- do.call(rbind, lapply(split(td, key), function(z) {
        data.frame(from = z$from[1], to = z$to[1],
                   AUC = auc_score(z$obs, z$pred), stringsAsFactors = FALSE)
      }))
    } else {
      stop("`transfer` needs AUC, or obs and pred.", call. = FALSE)
    }
    rownames(tr_tab) <- NULL
    tr_tab$from <- as.character(tr_tab$from)
    tr_tab$to <- as.character(tr_tab$to)
    auc_of <- function(a, b) {
      v <- tr_tab$AUC[tr_tab$from == a & tr_tab$to == b]
      if (length(v)) v[1] else NA_real_
    }
    prs$AUC_a_to_b <- mapply(auc_of, prs$group_a, prs$group_b)
    prs$AUC_b_to_a <- mapply(auc_of, prs$group_b, prs$group_a)
  }

  # ranking of predictors by their largest divergence in shared support
  grade_of <- function(d) ifelse(is.na(d), NA_character_,
                                 ifelse(d < 0.05, "stable",
                                        ifelse(d < 0.15, "moderate",
                                               "strong")))
  rk <- do.call(rbind, lapply(vars, function(v) {
    p <- prs[prs$variable == v, , drop = FALSE]
    m <- if (all(is.na(p$divergence))) NA_real_ else
      max(p$divergence, na.rm = TRUE)
    w <- if (is.na(m)) NA_integer_ else which.max(p$divergence)
    data.frame(variable = v, divergence = m,
               pair = if (is.na(w)) NA_character_ else
                 paste(p$group_a[w], p$group_b[w], sep = " vs "),
               sign_change = any(p$sign_change %in% TRUE),
               outside_share = max(p$outside_share),
               divergence_outside = if (all(is.na(p$divergence_outside)))
                 NA_real_ else max(p$divergence_outside, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  rk$grade <- grade_of(rk$divergence)
  rk <- rk[order(-rk$divergence, na.last = TRUE), , drop = FALSE]
  rk$rank <- seq_len(nrow(rk))
  rownames(rk) <- NULL

  # the standardised curves on one grid per predictor, for plotting
  cg <- do.call(rbind, lapply(vars, function(v) {
    s <- sup[sup$variable == v, ]
    rg <- range(c(s$low, s$high, cur$value[cur$variable == v]),
                na.rm = TRUE)
    xg <- seq(rg[1], rg[2], length.out = n_grid)
    do.call(rbind, lapply(groups, function(gname) {
      data.frame(variable = v, group = gname, value = xg,
                 suitability = curve_at(gname, v, xg),
                 stringsAsFactors = FALSE)
    }))
  }))
  structure(list(pairs = prs, ranking = rk, support = sup, curves = cg,
                 transfer = tr_tab,
                 settings = list(groups = groups, derived = derived,
                                 support_from_curves = from_curves,
                                 standardise = standardise,
                                 support_q = support_q,
                                 n_segments = n_segments,
                                 sign_tol = sign_tol)),
            class = "response_stability")
}

#' @export
print.response_stability <- function(x, digits = 3, ...) {
  s <- x$settings
  rk <- x$ranking
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  f <- function(v) format(round(v, digits), nsmall = 2)
  cat("Response stability: ", nrow(rk), " predictor(s), ", length(s$groups),
      " groups (", paste(s$groups, collapse = ", "), ")\n\nIN SHORT\n",
      sep = "")
  if (s$derived) {
    say(paste0("The curves were derived by a loess smoother from the ",
               "fitted values of each group, not supplied: they are ",
               "marginal curves, which mix in correlated predictors."))
  }
  if (s$support_from_curves) {
    say(paste0("No predictor data: the support of each group is the range ",
               "of its curve, so extrapolation cannot be told from ",
               "instability."))
  }
  un <- rk[rk$grade %in% c("strong", "moderate"), , drop = FALSE]
  if (nrow(un)) {
    say(paste0("Least stable within the support the groups share: ",
               paste0(un$variable, " (", un$grade, ", ", f(un$divergence),
                      ", ", un$pair, ")", collapse = "; "), "."))
  } else if (all(is.na(rk$divergence))) {
    say("No predictor has a support shared by the groups: nothing to compare.")
  } else {
    say(paste0("The responses agree within the shared support (largest ",
               "divergence ", f(max(rk$divergence, na.rm = TRUE)), ")."))
  }
  sg <- rk$variable[rk$sign_change]
  if (length(sg)) {
    say(paste0("The direction of the response reverses within the shared ",
               "support for ", paste(sg, collapse = ", "), "."))
  }
  ou <- rk[rk$outside_share > 0.05 & !is.na(rk$divergence_outside) &
             rk$divergence_outside >= 0.05 &
             (is.na(rk$divergence) | rk$divergence < 0.05), , drop = FALSE]
  if (nrow(ou)) {
    say(paste0("Differences only outside the shared support (extrapolation ",
               "by one group's model, not instability): ",
               paste0(ou$variable, " (", vapply(ou$outside_share,
                                                share_label, ""),
                      " of the joint range)", collapse = "; "), "."))
  }
  p <- x$pairs
  if (!is.null(p$AUC_a_to_b)) {
    pp <- stats::aggregate(divergence ~ group_a + group_b, p, max,
                           na.action = stats::na.pass)
    auc <- unique(p[c("group_a", "group_b", "AUC_a_to_b", "AUC_b_to_a")])
    pp <- merge(pp, auc)
    say(paste0("Transfer between groups beside their largest divergence: ",
               paste0(pp$group_a, "-", pp$group_b, " divergence ",
                      f(pp$divergence), ", AUC ", f(pp$AUC_a_to_b), " / ",
                      f(pp$AUC_b_to_a), collapse = "; "), "."))
  }
  say(paste0("The function reports instability, not its cause: a changed ",
             "fitted response can come from the observation process ",
             "(e.g. detectability; Thorson et al. 2023) or from sampling ",
             "bias, which cross-validation does not reveal (Pili et al. ",
             "2025), and a stable local response need not transfer ",
             "(Osborne et al. 2007)."))
  cat("\n")
  show <- rk[c("rank", "variable", "divergence", "grade", "sign_change",
               "outside_share", "divergence_outside", "pair")]
  num <- vapply(show, is.double, logical(1))
  show[num] <- lapply(show[num], round, digits)
  print(show, row.names = FALSE)
  cat("", strwrap(paste0(
    "divergence = area between the curves (each ",
    if (s$standardise == "max") "divided by its maximum" else "as given",
    ") over the support the groups share, the predictor rescaled to 0-1 ",
    "there; sign_change = one curve rises and the other falls in some of ",
    s$n_segments, " parts of that support (by at least ", s$sign_tol,
    "); outside_share = part of the joint support only one group sampled, ",
    "divergence_outside = the difference there. Grades: stable < 0.05, ",
    "moderate < 0.15, strong above (preENM defaults, not from the ",
    "literature). Pairs in x$pairs."), width = 78), sep = "\n")
  sensitivity_footer("the region, period or fold behind the response curves")
  invisible(x)
}

#' Plot the response curves of the groups, with their shared support
#'
#' One panel per predictor: the standardised response curve of each group,
#' the support shared by all groups shaded, and the range only some groups
#' sampled marked by dotted lines at the limits of the shared support.
#'
#' @param x A `response_stability` object.
#' @param variables Optional subset of predictors (default: all, ranked by
#'   divergence).
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to; the format follows the
#'   extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @references Pleskova, Z., Jirousek, M., Peterka, T., Hajek, T., Dite, D.,
#'   Hajkova, P., Navratilova, J., Simova, A., Syrovatka, V., Hajek, M.
#'   (2015) Testing inter-regional variation in pH niches of fen mosses.
#'   *Journal of Vegetation Science* 27, 352-364. \doi{10.1111/jvs.12348}
#' @seealso [response_stability()]
#' @export
#' @examples
#' # see ?response_stability
plot_response_stability <- function(x, variables = NULL, base_size = 11,
                                    file = NULL, width = 2700,
                                    height = 1500) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "response_stability")) {
    stop("`x` must come from response_stability().", call. = FALSE)
  }
  vars <- if (is.null(variables)) x$ranking$variable else variables
  miss <- setdiff(vars, x$ranking$variable)
  if (length(miss)) stop("Unknown predictor(s): ", paste(miss, collapse = ", "),
                         call. = FALSE)
  cg <- x$curves[x$curves$variable %in% vars & !is.na(x$curves$suitability),
                 , drop = FALSE]
  sup <- x$support[x$support$variable %in% vars, , drop = FALSE]
  shared <- do.call(rbind, lapply(vars, function(v) {
    s <- sup[sup$variable == v, ]
    data.frame(variable = v, low = max(s$low), high = min(s$high))
  }))
  shared <- shared[shared$high > shared$low, , drop = FALSE]
  lab <- vapply(vars, function(v) {
    r <- x$ranking[x$ranking$variable == v, ]
    paste0(v, if (!is.na(r$divergence)) paste0(": divergence ",
                                               sprintf("%.2f", r$divergence))
           else "")
  }, character(1))
  cg$panel <- factor(lab[match(cg$variable, vars)], lab)
  shared$panel <- factor(lab[match(shared$variable, vars)], lab)
  grp <- x$settings$groups
  pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
           "#e6ab02", "#a6761d", "#666666")
  pal <- if (length(grp) <= 8) pal[seq_along(grp)] else
    grDevices::hcl.colors(length(grp), "Dark 3")
  ggplot2::ggplot(cg, ggplot2::aes(.data$value, .data$suitability)) +
    ggplot2::geom_rect(data = shared, inherit.aes = FALSE,
                       ggplot2::aes(xmin = .data$low, xmax = .data$high,
                                    ymin = -Inf, ymax = Inf),
                       fill = "#e5e5e5", alpha = 0.7) +
    ggplot2::geom_vline(data = shared, ggplot2::aes(xintercept = .data$low),
                        linetype = "dotted", colour = "#8a8a86") +
    ggplot2::geom_vline(data = shared, ggplot2::aes(xintercept = .data$high),
                        linetype = "dotted", colour = "#8a8a86") +
    ggplot2::geom_line(ggplot2::aes(colour = .data$group), linewidth = 0.8) +
    ggplot2::facet_wrap(~panel, scales = "free_x") +
    ggplot2::scale_colour_manual(values = stats::setNames(pal, grp),
                                 name = NULL) +
    ggplot2::labs(x = NULL,
                  y = if (x$settings$standardise == "max")
                    "Suitability / its maximum" else "Suitability",
                  title = "Response curves of the groups",
                  subtitle = paste0("Shaded: support shared by all groups;\n",
                                    "outside the dotted lines, only some ",
                                    "groups have data.",
                                    if (x$settings$derived)
                                      "\nCurves derived from fitted values." else
                                      "")) +
    theme_enm(base_size, "#3a3a38", "#8a8a86")
}
