# One report of the data diagnostics

#' One report of the diagnostics of the data before modelling
#'
#' preENM checks the data from many sides, each in its own function. Before
#' fitting, `assess_enm_data()` gathers the results you have into one table:
#' for each, the area of the data it concerns, a status (`ok`, `review`,
#' `issue`, or `info` where nothing is judged), the finding in plain words
#' and what to do. Each status is the verdict of the function that made the
#' result, read from it, so the grades and their sources stay as
#' documented there. There is deliberately no overall score: a total of the
#' statuses would suggest a confidence that the separate diagnostics do not
#' give.
#'
#' Results understood: [check_sample_size()], [delimit_m()],
#' [linking_stability()], [m_availability()], [niche_truncation()],
#' [niche_coverage()], [select_variables()], [background_sufficiency()],
#' [target_group_check()], [sampling_aggregation()], [geographic_null()],
#' [cv_sensitivity()], [importance_stability()], and the records of
#' [filter_occurrences()] or [uncertainty_environment()]. Others are listed
#' as not assessed.
#'
#' **Status and limits.** A preENM summary of preENM diagnostics; it adds no
#' new judgement. A diagnostic that was not run is absent, not "ok".
#'
#' @param ... Results of the functions below or others, named (the name is
#'   shown) or not; a second result of the same kind (e.g. another M) goes
#'   here.
#' @param records Result of [filter_occurrences()].
#' @param uncertainty Result of [uncertainty_environment()].
#' @param sample_size Result of [check_sample_size()].
#' @param m Result of [delimit_m()].
#' @param l_stability Result of [linking_stability()].
#' @param availability Result of [m_availability()].
#' @param truncation Result of [niche_truncation()].
#' @param coverage Result of [niche_coverage()].
#' @param predictors Result of [select_variables()].
#' @param aggregation Result of [sampling_aggregation()].
#' @param background Result of [background_sufficiency()].
#' @param target_group Result of [target_group_check()].
#' @param cv_design Result of [cv_sensitivity()].
#' @param geographic_null Result of [geographic_null()].
#' @param importance Result of [importance_stability()]. The slots must be
#'   named in full.
#' @return An object of class `enm_assessment`: `table` (one row per result:
#'   `name`, `area`, `status`, `finding`, `advice`).
#' @seealso The functions above.
#' @references Zurell, D., Franklin, J., Konig, C., et al. (2020) A standard
#'   protocol for reporting species distribution models. *Ecography* 43,
#'   1261-1277. \doi{10.1111/ecog.04960}
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 150)
#' ss <- check_sample_size(sim$presence, sim$env, n_predictors = 2)
#' tr <- niche_truncation(sim$presence, sim$env)
#' sa <- sampling_aggregation(sim$presence, sim$env, grains = c(25, 50),
#'                            n_null = 9)
#' assess_enm_data(sample_size = ss, truncation = tr, aggregation = sa)
#' @export
assess_enm_data <- function(..., records = NULL, uncertainty = NULL,
                            sample_size = NULL, m = NULL, l_stability = NULL,
                            availability = NULL, truncation = NULL,
                            coverage = NULL, predictors = NULL,
                            aggregation = NULL, background = NULL,
                            target_group = NULL, cv_design = NULL,
                            geographic_null = NULL, importance = NULL) {
  slots <- list(records = records, uncertainty = uncertainty,
                sample_size = sample_size, m = m, l_stability = l_stability,
                availability = availability, truncation = truncation,
                coverage = coverage, predictors = predictors,
                aggregation = aggregation, background = background,
                target_group = target_group, cv_design = cv_design,
                geographic_null = geographic_null, importance = importance)
  res <- c(Filter(Negate(is.null), slots), list(...))
  if (!length(res)) stop("Give one or more diagnostic results.",
                         call. = FALSE)
  nm <- names(res)
  if (is.null(nm)) nm <- rep("", length(res))
  rows <- lapply(seq_along(res), function(i) {
    a <- assess_one(res[[i]])
    a$name <- if (nzchar(nm[i])) nm[i] else a$area
    a[c("name", "area", "status", "finding", "advice")]
  })
  tab <- do.call(rbind, rows)
  tab$status <- factor(tab$status, levels = c("issue", "review", "ok", "info",
                                              "not assessed"))
  tab <- tab[order(tab$status), , drop = FALSE]
  tab$status <- as.character(tab$status)
  rownames(tab) <- NULL
  structure(list(table = tab), class = "enm_assessment")
}

# The verdict of one result (internal)
assess_one <- function(x) {
  row <- function(area, status, finding, advice = "") {
    data.frame(area = area, status = status, finding = finding,
               advice = advice, stringsAsFactors = FALSE)
  }
  pc <- function(v) paste0(round(100 * v), "%")
  if (is.data.frame(x) && all(c("check", "value", "required", "ok") %in%
                              names(x))) {
    bad <- x$check[x$ok %in% FALSE]
    return(if (length(bad)) {
      row("sample size", "issue", paste0("below the minimum: ",
                                         paste(bad, collapse = ", ")),
          "more records, fewer predictors or fewer folds")
    } else row("sample size", "ok", "all minimum numbers reached"))
  }
  if (inherits(x, "m_area")) {
    src <- x$linking$L_source
    return(if (identical(src, "fallback")) {
      row("accessible area", "issue",
          paste0("L = ", round(x$linking$L), " km is a fallback, not ",
                 "estimated from the records"),
          "set link_search to cover the links, or L by hand")
    } else row("accessible area", "info",
               paste0("method ", x$settings$method, ", L = ",
                      round(x$linking$L), " km (",
                      if (is.null(src)) "data" else src, ")"),
               "compare alternatives with m_scenarios()"))
  }
  if (inherits(x, "linking_stability")) {
    if (is.na(x$base_L)) {
      return(row("accessible area", "issue", "no L at the reference setting",
                 "widen the search range"))
    }
    rel <- c((x$settings$L - x$base_L) / x$base_L,
             (x$subsamples$L - x$base_L) / x$base_L)
    g <- l_grade(stats::quantile(rel, c(0.05, 0.95), na.rm = TRUE))
    return(row("accessible area",
               switch(g, stable = "ok", `moderately stable` = "review",
                      "issue"),
               paste0("linking distance L ", g, " across settings and ",
                      "subsamples"),
               if (g != "stable") "give alternative M as much weight" else ""))
  }
  if (inherits(x, "m_availability")) {
    d <- x$variables$layer[x$variables$distorted %in% TRUE]
    return(if (length(d)) {
      row("accessible area", "review",
          paste0("M offers the records' conditions unevenly for ",
                 paste(d, collapse = ", ")),
          "read these responses with care; consider weighting by availability")
    } else row("accessible area", "ok",
               "M offers the records' conditions fairly evenly"))
  }
  if (inherits(x, "niche_truncation")) {
    v <- x$variables
    ends <- c(v$layer[v$truncated_low], v$layer[v$truncated_high])
    if (!length(ends)) {
      return(row("niche truncation", "ok", "no predictor truncated by M"))
    }
    es <- x$edge_stability
    firm <- if (is.null(es)) ends else
      unique(es$layer[es$verdict == "all edges"])
    return(row("niche truncation",
               if (length(firm)) "issue" else "review",
               paste0("truncated: ", paste(unique(ends), collapse = ", "),
                      if (!is.null(es)) paste0(" (at every margin: ",
                        if (length(firm)) paste(firm, collapse = ", ") else
                          "none", ")")),
               "see truncation_remedy(): extend M, donors or a nested design"))
  }
  if (inherits(x, "niche_coverage")) {
    a <- x$summary$advice[1]
    st <- if (a %in% c("regional model sufficient")) "ok" else
      if (a %in% c("cannot be judged")) "info" else
        if (grepl("worth considering", a)) "review" else "issue"
    return(row("niche coverage", st,
               paste0("unfilling ", pc(x$summary$unfilling[1]), ": ", a)))
  }
  if (inherits(x, "var_selection")) {
    top <- x$sets$set[x$sets$rank == 1]
    fl <- flagged_names(unique(unlist(strsplit(top, " "))))
    if (!length(top)) {
      return(row("predictors", "issue", "no variable set passes the limits",
                 "relax the limits or reconsider the candidates"))
    }
    return(if (length(fl)) {
      row("predictors", "review",
          paste0("a top-ranked set holds composite variable(s) ",
                 paste(fl, collapse = ", ")),
          "check their maps or use the smooth substitutes")
    } else row("predictors", "ok",
               paste0(length(top), " top-ranked set(s), e.g. ", top[1]),
               "choose among them on ecological grounds"))
  }
  if (inherits(x, "background_sufficiency")) {
    return(if (isTRUE(x$saturated)) {
      row("background", "ok", paste0("coverage of M saturates at about ",
                                     format(x$recommended_n,
                                            big.mark = ","), " points"))
    } else row("background", "review",
               "coverage has not saturated within the sizes tested",
               "test larger backgrounds"))
  }
  if (inherits(x, "target_group_check")) {
    g <- x$summary$grade
    st <- if (any(g == "different")) "issue" else
      if (any(g == "partly the same")) "review" else "ok"
    return(row("background", st,
               paste0("target group: ", paste0(x$summary$account, " ", g,
                                               collapse = ", ")),
               if (st != "ok") "use a group recorded like the focal species"
               else ""))
  }
  if (inherits(x, "sampling_aggregation")) {
    t <- x$table
    if (!any(t$aggregated %in% TRUE)) {
      return(row("sampling bias", "ok",
                 "records not more aggregated than random"))
    }
    rd <- if ("reading" %in% names(t)) {
      paste0("; against the target group: ",
             paste(unique(t$reading[t$aggregated %in% TRUE]),
                   collapse = ", "))
    } else "; no target group to tell recording from the species"
    return(row("sampling bias", "review",
               paste0("records aggregated at ",
                      paste(t$grain_km[t$aggregated %in% TRUE],
                            collapse = ", "), " km", rd),
               "consider thinning or a bias-corrected background"))
  }
  if (inherits(x, "geographic_null")) {
    return(if (x$AUC > 0.7) {
      row("validation design", "review",
          paste0("distance alone reaches AUC ", sprintf("%.2f", x$AUC)),
          "use blocks or buffers that reduce spatial sorting bias")
    } else row("validation design", "ok",
               paste0("distance alone reaches AUC ", sprintf("%.2f", x$AUC))))
  }
  if (inherits(x, "cv_sensitivity")) {
    return(if (length(unique(x$best)) > 1) {
      row("validation design", "review",
          "the best model depends on the cross-validation design",
          "choose the design that matches the intended use")
    } else row("validation design", "ok",
               "the best model is the same under every design"))
  }
  if (inherits(x, "importance_stability")) {
    W <- x$agreement$W[1]
    g <- w_grade(W)
    return(row("variable importance",
               switch(g, strong = "ok", moderate = "review", "issue"),
               paste0("rankings agree ", g, "ly (W = ", sprintf("%.2f", W),
                      ")"),
               if (g != "strong") "interpret importance with care" else ""))
  }
  if (inherits(x, "occ_filter")) x <- x$data
  if (is.data.frame(x) && "unc_action" %in% names(x)) {
    tb <- table(x$unc_action)
    return(row("coordinate uncertainty", "info",
               paste0(names(tb), ": ", as.integer(tb), collapse = ", ")))
  }
  if (is.data.frame(x) && "reason" %in% names(x)) {
    k <- mean(is.na(x$reason) | x$reason == "")
    return(row("records", "info", paste0(pc(k), " of ", nrow(x),
                                         " records passed the filters")))
  }
  row(paste(class(x)[1]), "not assessed", "result type not known to assess_enm_data()")
}

#' @export
print.enm_assessment <- function(x, ...) {
  t <- x$table
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  n <- table(factor(t$status, levels = c("issue", "review", "ok", "info",
                                         "not assessed")))
  cat("Assessment of the data before modelling: ", nrow(t), " result(s)\n\n",
      "IN SHORT\n", sep = "")
  say(paste0(n[["issue"]], " issue(s), ", n[["review"]], " to review, ",
             n[["ok"]], " ok", if (n[["info"]]) paste0(", ", n[["info"]],
                                                     " for information"),
             if (n[["not assessed"]]) paste0(", ", n[["not assessed"]],
                                            " not assessed"), "."))
  for (i in which(t$status %in% c("issue", "review"))) {
    say(paste0(toupper(t$status[i]), " ", t$name[i], ": ", t$finding[i],
               if (nzchar(t$advice[i])) paste0(". ", toupper(substr(
                 t$advice[i], 1, 1)), substring(t$advice[i], 2)), "."))
  }
  cat("\n")
  print(t[c("name", "area", "status", "finding")], row.names = FALSE)
  cat("", strwrap(paste0(
    "Each status is the verdict of the function that made the result. ",
    "There is no overall score, and a diagnostic not run is absent, not ",
    "ok."), width = 76), sep = "\n")
  invisible(x)
}
