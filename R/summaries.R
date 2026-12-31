# The "IN SHORT" summary at the top of printed results (internal) ---------------
#
# Each function returns the sentences for one kind of result; its print method
# shows them below the title, before the tables and definitions.

in_short <- function(...) {
  txt <- c(...)
  txt <- txt[!is.na(txt) & nzchar(txt)]
  cat("\nIN SHORT\n")
  for (t in txt) {
    cat(strwrap(t, width = 76, initial = "- ", exdent = 2), sep = "\n")
  }
  cat("\n")
}

# "a, b and c" (internal)
and_list <- function(x) {
  if (length(x) < 2) return(paste(x))
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

fmt3 <- function(v) formatC(v, digits = 3, format = "f")
# A whole number with spaces between thousands. Rounded first: formatC() cuts
# the decimals off, and 10^log10(500) would become 499.
whole_number <- function(v) formatC(round(v), format = "d", big.mark = " ")
km2_text <- whole_number

short_evaluation <- function(x, crit) {
  first <- x$model[x$rank == min(x$rank)]
  vals <- paste(names(crit), vapply(names(crit), function(k) {
    fmt3(x[[k]][match(first[1], x$model)])
  }, ""), collapse = ", ")
  front <- x$model[x$pareto_front == 1]
  best <- if ("AUC" %in% names(x)) suppressWarnings(max(x$AUC, na.rm = TRUE))
  c(if (nrow(x) == 1) {
      paste0("Only one model (", x$model, "), so there is nothing to compare: ",
             vals, ".")
    } else {
      c(paste0("Best trade-off", if (length(front) > 1) "s", " between ",
               and_list(names(crit)), ": ", and_list(front),
               if (length(crit) > 1) paste0(
                 ". No other model is better on one of these criteria ",
                 "without being worse on another"), "."),
        paste0("First in the ranking: ", and_list(first),
               if (length(first) == 1) paste0(" (", vals, ")"), "."))
    },
    if (length(best) && is.finite(best) && best < 0.7) {
      paste0("The ", if (nrow(x) > 1) "best ", "AUC is ", fmt3(best),
             ": below 0.7, the usual limit of acceptable discrimination ",
             "(Hosmer & Lemeshow 2000).")
    })
}

short_selection <- function(x, required) {
  sel <- x$model[x$selected]
  rule <- attr(x, "rule")
  crit <- names(attr(x, "criteria"))
  pareto <- paste0("they are on the Pareto front: no other model is better ",
                   "on one of ", and_list(crit), " without being worse on ",
                   "another")
  if (length(crit) < 2) pareto <- paste0("best on ", crit)
  need <- paste0("they reach the required values (",
                 paste(required, collapse = ", "), ")")
  none <- rule %in% c("threshold", "both") && !any(x$pass)
  why <- if (rule == "manual") {
    "Chosen by hand."
  } else if (none) {
    paste0("No model reaches the required values (",
           paste(required, collapse = ", "), "), so the Pareto front was ",
           "taken instead: these are the best of a weak set.")
  } else if (rule == "pareto") {
    paste0("Why: ", pareto, ".")
  } else if (rule == "both" && any(x$pass & x$pareto)) {
    paste0("Why: ", need, " and ", pareto, ".")
  } else if (rule == "both") {
    paste0("Why: ", need, "; none of these is on the Pareto front.")
  } else if (length(required)) {
    paste0("Why: ", need, ".")
  } else {
    "No required values were given, so every model passes."
  }
  c(paste0("SELECTED: ", paste(sel, collapse = ", "), " (", length(sel),
           " of ", nrow(x), " models)."), why)
}

short_cv <- function(x) {
  a <- x$AUC
  ok <- which(is.finite(a))
  if (!length(ok)) return("No AUC could be computed: nothing can be judged.")
  o <- ok[order(-a[ok])]
  if (length(o) == 1) {
    return(paste0("One model, ", x$model[o], ": mean AUC ", fmt3(a[o]),
                  " on the held-out folds."))
  }
  gap <- a[o[1]] - a[o[2]]
  s <- max(x$AUC_sd[o[1:2]])
  c(paste0(x$model[o[1]], " has the highest mean AUC on the held-out folds (",
           fmt3(a[o[1]]), "), followed by ", x$model[o[2]], " (",
           fmt3(a[o[2]]), ")."),
    if (is.finite(s)) paste0(
      "The difference between them is ",
      if (gap > s) "larger than" else "not larger than",
      " the variation between runs (SD ", fmt3(s), ")",
      if (gap > s) "." else ": these folds do not tell them apart."))
}

short_truncation <- function(v, places) {
  one <- v$rec_min == v$rec_max
  if (isTRUE(places < 10) || all(one)) {
    return(paste0("Nothing can be judged: the records cover too few different ",
                  "places or values."))
  }
  ends <- function(k) c(paste0(v$layer, " (low end)")[v$verdict_low %in% k],
                        paste0(v$layer, " (high end)")[v$verdict_high %in% k])
  yes <- ends("truncated")
  maybe <- ends("possibly truncated")
  c(if (length(yes)) paste0(
      "The records reach the edge of the conditions in M for ",
      and_list(yes), ": the niche may continue beyond, and a model cannot ",
      "know where it ends.") else if (length(maybe)) paste0(
        "The niche is not clearly truncated on any layer, but it may be for ",
        and_list(maybe), ": the records are still common where the ",
        "conditions of M end.") else
        paste0("The niche is not truncated on any layer: the records become ",
               "rare before the conditions of M end."),
    if (length(yes) && length(maybe)) paste0(
      "Not clear for ", and_list(maybe), "."))
}

short_m <- function(x) {
  r <- x$report
  i <- match("M", r$part)
  # one share, or one per group of records
  pct <- unlist(r[i, startsWith(names(r), "records_inside_pct"), drop = FALSE])
  grp <- sub("^records_inside_pct_?", "", names(pct))
  of <- if (length(pct) == 1) paste0(pct, "% of the records") else
    and_list(paste0(pct, "% of ", c("the records of ", rep("", length(pct) - 1)),
                    grp))
  c(paste0("M covers ", km2_text(r$area_km2[i]), " km2 and holds ",
           if (all(pct %in% 100)) "all records" else
             paste0(of, "; look at those outside before using M"), "."),
    if (!identical(x$linking$L_source, "unused")) {
      n <- x$linking$n_clusters
      paste0("Records up to ", round(x$linking$L), " km apart count as ",
             "linked, which gives ", n, " cluster", if (n != 1) "s", ".")
    },
    if (identical(x$linking$L_source, "fallback")) {
      paste0("This distance could not be estimated from the records: give ",
             "`link_km`, or compare several with m_scenarios().")
    })
}

short_linking <- function(x) {
  c(paste0("Records up to ", round(x$L), " km apart count as linked: the ",
           nrow(x$points), " records form ", x$n_clusters, " cluster",
           if (x$n_clusters != 1) "s", "."),
    if (identical(x$L_source, "fallback")) {
      paste0("The records show no clear distance, so this is the upper end of ",
             "the search range, not an estimate.")
    })
}

short_scenarios <- function(x) {
  d <- x$comparison
  if (nrow(d) < 2) return("Only one scenario: nothing to compare.")
  lo <- which.min(d$area_km2)
  hi <- which.max(d$area_km2)
  o <- d[d$scenario != x$reference, , drop = FALSE]
  far <- which.min(o$jaccard_with_reference)
  c(paste0("The smallest M is ", d$scenario[lo], " (", km2_text(d$area_km2[lo]),
           " km2), the largest ", d$scenario[hi], " (",
           km2_text(d$area_km2[hi]), " km2, ",
           signif(d$area_km2[hi] / d$area_km2[lo], 2), " times as large)."),
    if (length(far)) paste0(
      "Least like the reference is ", o$scenario[far], ": of the area in ",
      "either, ", round(100 * o$jaccard_with_reference[far]), "% is in both."),
    paste0("A conclusion that holds in all of them does not depend on how M ",
           "was drawn."))
}

short_block <- function(x) {
  d <- x$distances
  src <- if (is.null(d) || !nrow(d)) "predictors" else
    sub(" *\\(.*", "", d$source[which.max(d$km)])
  c(paste0("Use blocks of about ", x$block_size_km, " km, so that training ",
           "and test records are independent."),
    paste0("This size is set by the ", src, "."),
    if (any(!x$ranges$reached, na.rm = TRUE)) paste0(
      "For ", and_list(x$ranges$layer[x$ranges$reached %in% FALSE]), " the ",
      "true range is longer than could be measured here, so this is a lower ",
      "limit."))
}

short_thinning <- function(x) {
  k <- sum(x$data$kept)
  n <- x$settings$n_input
  rg <- x$report$ranges
  moved <- rg$layer[abs(rg$min_all - rg$min_kept) > 1e-9 |
                      abs(rg$max_all - rg$max_kept) > 1e-9]
  c(paste0(k, " of ", n, " records are kept (", round(100 * k / n, 1), "%)",
           if (k < n) paste0("; those removed repeat conditions that kept ",
                             "records already show"), "."),
    if (length(moved)) paste0("The range changed for ", and_list(moved),
                              ": check these layers.") else
      "The range of every layer is unchanged.")
}

# Datasets on a projected grid that the lattice test removed records from
short_grids <- function(d, ds) {
  if (is.null(ds$grid) || !any(ds$grid) || is.null(d$lattice_dataset)) {
    return(NULL)
  }
  hit <- d$reason %in% "lattice_dataset"
  g <- ds[ds$grid, ]
  key <- find_column(names(d), "datasetKey")
  if (is.na(key)) return(NULL)
  g$removed <- vapply(g$dataset, function(k) sum(hit & d[[key]] %in% k), 0)
  g <- g[g$removed > 0, ]
  g <- g[order(-g$removed), ]
  vapply(seq_len(min(3, nrow(g))), function(i) {
    stated <- if (is.na(g$modal_unc[i])) "no uncertainty" else
      paste0("an uncertainty of ", signif(g$modal_unc[i], 3), " m")
    paste0("The places of dataset ", g$dataset[i], " (", g$removed[i],
           " records) lie on a regular grid of about ",
           signif(g$grid_km[i], 2), " km: they can be ",
           signif(g$grid_km[i] / sqrt(2), 2), " km off, although the data ",
           "state ", stated, ".")
  }, "")
}
short_filter <- function(x) {
  d <- x$data
  n <- nrow(d)
  k <- sum(is.na(d$reason))
  t <- sort(table(d$reason), decreasing = TRUE)
  t <- t[seq_len(min(3, length(t)))]
  sk <- unique(x$log$test[x$log$status == "skipped"])
  c(paste0(k, " of ", n, " records are kept (", round(100 * k / max(n, 1), 1),
           "%)."),
    if (length(t)) paste0("Most were removed for: ",
                          paste0(names(t), " (", t, ")", collapse = ", "),
                          "."),
    short_grids(d, x$datasets),
    if (length(sk)) paste0(
      length(sk), " test", if (length(sk) > 1) "s", " did not run, mostly ",
      "because a column or layer is missing; see the list below for what ",
      "was not checked."))
}

short_relevance <- function(df) {
  y <- df$layer[df$relevant]
  c(if (length(y)) paste0(
      "The records are placed along ", and_list(y), " in a way that random ",
      "layers do not reproduce: evidence that ", if (length(y) > 1)
        "these variables matter, or stand" else "it matters, or stands",
      " for something that does.") else paste0(
      "No variable is told apart from random layers. That is weak evidence ",
      "against them: few records, or a broad niche, give the same result."))
}

short_shift <- function(x) {
  r <- x[x$variable == "(any variable)", , drop = FALSE]
  vapply(seq_len(nrow(r)), function(i) {
    a <- r$disappearing[i]
    b <- r$novel[i]
    paste0(r$projection[i], ": ", if (a < 0.05 && b < 0.05) {
      "little change of the available conditions; little design bias expected."
    } else {
      paste0(
        round(100 * a), "% of present cells have conditions that disappear ",
        "and ", round(100 * b), "% of projected cells have new ones. ",
        if (a >= 0.05) paste0(
          "Expect a predicted decline that does not depend on the records",
          if (b >= 0.05) "; " else "."),
        if (b >= 0.05) paste0(
          if (a >= 0.05) "p" else "P",
          "redictions in the new conditions are extrapolated and depend ",
          "on the algorithm."),
        " Check with transfer_bias_test().")
    })
  }, "")
}
