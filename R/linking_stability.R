# How stable is the linking distance L?

#' Stability of the linking distance L
#'
#' **In plain words.** The calibration area of [delimit_m()] links records
#' that lie close enough to belong to one connected range, and "close
#' enough" (the linking distance L) is taken from the records themselves.
#' If a region had been recorded less intensively, or the records thinned
#' differently, would L, and therefore the calibration area, change much?
#' `linking_stability()` recomputes L under such changes and reports how
#' far it moves, so you know whether the calibration area is a property of
#' the species' range or of how it happened to be recorded.
#'
#' The linking distance L of [delimit_m()] is derived from the records, so
#' it depends on how they were recorded and prepared. `linking_stability()`
#' recomputes L
#'
#' * at every combination of thinning grain (`thin_km`) and search range
#'   (`link_search`), and
#' * on `n_rep` subsamples that drop a share `drop` of the thinned records,
#'   either at random or preferentially from densely recorded areas (each
#'   record dropped with a probability proportional to the number of
#'   records around it). Removing records from well-sampled regions
#'   imitates a range recorded less intensively there, the situation in
#'   which a link-based L is most likely to change.
#'
#' and reports how far L moves from the value at the reference setting
#' (`base`). A stable L supports using the linking-distance M; an L that
#' moves a lot means M rests on the recording pattern as much as on the
#' range, and alternatives in [m_scenarios()] deserve as much weight.
#'
#' **Status and limits.** A preENM method for a preENM quantity. The grades
#' (L within 10% of the reference "stable", within 25% "moderately stable")
#' are preENM defaults, not from the literature. Settings in which fewer
#' than three links fall within the search range give no L and are listed.
#' Subsampling only removes records, so it cannot show how L would change
#' if unrecorded parts of the range were recorded.
#'
#' @inheritParams delimit_m
#' @param thin_km Thinning grains (km) compared; 0 = no thinning.
#' @param link_search List of search ranges (km) compared.
#' @param base Reference setting: `list(thin_km = , link_search = )`; by
#'   default the middle grain and the middle search range.
#' @param drop Share of the thinned records removed in each subsample.
#' @param n_rep Number of subsamples of each kind.
#' @param seed Seed for the subsamples.
#' @return An object of class `linking_stability`: `settings` (one row per
#'   grain and search range: `thin_km`, `search_from`, `search_to`,
#'   `n_records`, `L`), `subsamples` (`type`, `rep`, `L`), `base_L` and
#'   `settings_used`.
#' @seealso [linking_distance()], [delimit_m()], [m_scenarios()]
#' @references Barve, N., Barve, V., Jimenez-Valverde, A., et al. (2011) The
#'   crucial role of the accessible area in ecological niche modeling and
#'   species distribution modeling. *Ecological Modelling* 222, 1810-1819.
#'   \doi{10.1016/j.ecolmodel.2011.02.011}
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 150)
#' st <- linking_stability(sim$presence, thin_km = c(2, 5, 10),
#'                         link_search = list(c(10, 100), c(20, 200),
#'                                            c(40, 300)),
#'                         n_rep = 10)
#' st
#' plot_linking_stability(st)
#' @export
linking_stability <- function(points, thin_km = c(5, 10, 20),
                              link_search = list(c(50, 300), c(100, 600),
                                                 c(200, 1200)),
                              base = NULL, drop = 0.2, n_rep = 20,
                              link2_max_km = 1000, group = NULL,
                              extent = NULL, exclude = NULL, crs = "auto",
                              coords = NULL, points_crs = "EPSG:4326",
                              effort = NULL, effort_alpha = 0.05,
                              seed = 1) {
  if (is.numeric(link_search)) link_search <- list(link_search)
  if (is.null(base)) {
    base <- list(thin_km = thin_km[ceiling(length(thin_km) / 2)],
                 link_search = link_search[[ceiling(length(link_search) / 2)]])
  }
  if (!(drop > 0 && drop < 1)) {
    stop("`drop` must be between 0 and 1.", call. = FALSE)
  }
  prep_at <- function(tk) {
    m_prepare(points, extent = extent, exclude = exclude, thin_km = tk,
              group = group, priority = NULL, priority_col = "source",
              crs = crs, coords = coords, points_crs = points_crs)
  }
  L_of <- function(prep, ls) {
    tryCatch(m_linking(prep, link_km = NULL, link_search = ls,
                       link2_max_km = max(link2_max_km, ls[2]),
                       link_fallback = "stop", effort = effort,
                       effort_alpha = effort_alpha)$L,
             error = function(e) NA_real_)
  }
  grains <- sort(unique(c(thin_km, base$thin_km)))
  preps <- lapply(grains, prep_at)
  names(preps) <- grains
  settings <- do.call(rbind, lapply(grains, function(tk) {
    do.call(rbind, lapply(link_search, function(ls) {
      data.frame(thin_km = tk, search_from = ls[1], search_to = ls[2],
                 n_records = nrow(preps[[as.character(tk)]]$thin),
                 L = L_of(preps[[as.character(tk)]], ls))
    }))
  }))
  bp <- preps[[as.character(base$thin_km)]]
  base_L <- L_of(bp, base$link_search)
  # subsamples of the thinned records at the base setting
  th <- bp$thin
  n <- nrow(th)
  if (n < 3) {
    stop("Only ", n, " record(s) at different places after thinning: at ",
         "least 3 are needed to link them.", call. = FALSE)
  }
  k <- max(1, round(n * (1 - drop)))
  xy <- as.matrix(th[c("x", "y")])
  r <- 3 * stats::median(dbscan::kNN(xy, k = 1)$dist[, 1])
  crowd <- lengths(dbscan::frNN(xy, eps = r)$id)
  subs <- with_seed(seed, do.call(rbind, lapply(c("random", "dense"),
                                                function(type) {
    do.call(rbind, lapply(seq_len(n_rep), function(i) {
      w <- if (type == "random") rep(1, n) else crowd + 1
      gone <- sample.int(n, n - k, prob = w)
      p2 <- bp
      p2$thin <- th[-gone, , drop = FALSE]
      data.frame(type = type, rep = i, L = L_of(p2, base$link_search))
    }))
  })))
  structure(list(settings = settings, subsamples = subs, base_L = base_L,
                 settings_used = list(base = base, drop = drop,
                                      n_rep = n_rep, n_records = n,
                                      crowd_radius_km = r / 1000)),
            class = "linking_stability")
}

# Grade of a relative change of L (internal)
l_grade <- function(rel) {
  rel <- max(abs(rel), na.rm = TRUE)
  if (!is.finite(rel)) return(NA_character_)
  if (rel <= 0.10) "stable" else if (rel <= 0.25) "moderately stable" else
    "unstable"
}

#' @export
print.linking_stability <- function(x, ...) {
  s <- x$settings_used
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Stability of the linking distance L: ", nrow(x$settings),
      " settings, ", 2 * s$n_rep, " subsamples (", 100 * s$drop,
      "% of ", s$n_records, " thinned records dropped)\n\nIN SHORT\n",
      sep = "")
  if (is.na(x$base_L)) {
    say(paste0("No L can be derived at the reference setting (thin_km ",
               s$base$thin_km, ", search ", s$base$link_search[1], "-",
               s$base$link_search[2], " km): choose a search range that ",
               "covers the links of these records."))
    return(invisible(x))
  }
  rel_set <- (x$settings$L - x$base_L) / x$base_L
  g1 <- l_grade(rel_set)
  say(paste0("At the reference setting L = ", round(x$base_L), " km. Across ",
             "thinning grains and search ranges it is ", g1, ": ",
             round(min(x$settings$L, na.rm = TRUE)), " to ",
             round(max(x$settings$L, na.rm = TRUE)), " km (",
             sprintf("%+.0f%% to %+.0f%%", 100 * min(rel_set, na.rm = TRUE),
                     100 * max(rel_set, na.rm = TRUE)), ")."))
  for (type in c("random", "dense")) {
    v <- x$subsamples$L[x$subsamples$type == type]
    rel <- (v - x$base_L) / x$base_L
    q <- stats::quantile(v, c(0.05, 0.95), na.rm = TRUE, names = FALSE)
    say(paste0("Dropping ", 100 * s$drop, "% of the records ",
               if (type == "random") "at random" else
                 "mostly from densely recorded areas", ": L is ",
               l_grade(stats::quantile(rel, c(0.05, 0.95), na.rm = TRUE)),
               ", 90% of subsamples between ", round(q[1]), " and ",
               round(q[2]), " km",
               if (any(is.na(v))) paste0("; ", sum(is.na(v)),
                                          " subsample(s) gave no L"), "."))
  }
  if (identical(g1, "unstable") ||
      any(abs(x$subsamples$L - x$base_L) / x$base_L > 0.25, na.rm = TRUE)) {
    say(paste0("M rests on the recording pattern as much as on the range: ",
               "give alternative M (m_scenarios()) as much weight as the ",
               "linking-distance M."))
  }
  miss <- x$settings[is.na(x$settings$L), , drop = FALSE]
  if (nrow(miss)) {
    say(paste0("No L at: ", paste0("thin_km ", miss$thin_km, " / search ",
                                   miss$search_from, "-", miss$search_to,
                                   collapse = "; "),
               " (fewer than three links in the search range)."))
  }
  cat("\n")
  tab <- x$settings
  tab$L <- round(tab$L, 1)
  print(tab, row.names = FALSE)
  cat("", strwrap(paste0(
    "Reference setting: thin_km ", s$base$thin_km, ", search ",
    s$base$link_search[1], "-", s$base$link_search[2], " km. Dense ",
    "subsamples drop each record with a probability proportional to the ",
    "number of records within ", round(s$crowd_radius_km), " km (3 x the ",
    "median nearest-neighbour distance). Grades: within 10% of the ",
    "reference stable, within 25% moderately stable; preENM defaults, not ",
    "from the literature; subsamples are graded by their 5-95% range."),
    width = 76), sep = "\n")
  sensitivity_footer("the records, grain and search range behind the linking distance L")
  invisible(x)
}

#' Plot the stability of the linking distance L
#'
#' L at every thinning grain and search range, and the spread of L over
#' the subsamples of [linking_stability()], against the reference L.
#'
#' @param x A `linking_stability` object.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
#'   `c("fig.png", "fig.pdf")`; the format follows the extension, and a
#'   name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @seealso [linking_stability()]
#' @references Barve, N., Barve, V., Jimenez-Valverde, A., et al. (2011) The
#'   crucial role of the accessible area in ecological niche modeling and
#'   species distribution modeling. *Ecological Modelling* 222, 1810-1819.
#'   \doi{10.1016/j.ecolmodel.2011.02.011}
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 150)
#' st <- linking_stability(sim$presence, thin_km = c(2, 5),
#'                         link_search = list(c(10, 100), c(20, 200)),
#'                         n_rep = 5)
#' plot_linking_stability(st)
#' @export
plot_linking_stability <- function(x, base_size = 11, file = NULL,
                                   width = 2100, height = 1350) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "linking_stability")) {
    stop("`x` must come from linking_stability().", call. = FALSE)
  }
  s <- x$settings_used
  set <- x$settings
  set$label <- paste0("thin ", set$thin_km, " km, search ", set$search_from,
                      "-", set$search_to, " km")
  set$group <- "settings"
  sub <- x$subsamples
  lab <- c(random = sprintf("drop %d%% at random (n = %d)",
                            round(100 * s$drop), sum(sub$type == "random")),
           dense = sprintf("drop %d%% from dense areas (n = %d)",
                           round(100 * s$drop), sum(sub$type == "dense")))
  sub$label <- lab[sub$type]
  levs <- c(rev(unique(set$label)), rev(lab))
  set$label <- factor(set$label, levels = levs)
  sub$label <- factor(sub$label, levels = levs)
  p <- ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = x$base_L, colour = "#7f7f7f",
                        linetype = "dashed") +
    ggplot2::geom_boxplot(data = sub[is.finite(sub$L), ],
                          ggplot2::aes(x = .data$L, y = .data$label,
                                       fill = .data$type),
                          width = 0.5, outlier.size = 1, colour = "#4d4d4d") +
    ggplot2::geom_point(data = set[is.finite(set$L), ],
                        ggplot2::aes(x = .data$L, y = .data$label),
                        colour = "#1b1b1b", size = 2.4) +
    ggplot2::scale_fill_manual(values = c(random = "#66c2a5",
                                          dense = "#fc8d62"),
                               guide = "none") +
    ggplot2::labs(x = "Linking distance L (km)", y = NULL,
                  title = "Linking distance across settings and subsamples",
                  subtitle = sprintf(paste0("Dashed: reference L = %.0f km ",
                                            "(thin %s km, search %s-%s km)"),
                                     x$base_L, s$base$thin_km,
                                     s$base$link_search[1],
                                     s$base$link_search[2])) +
    theme_enm(base_size, "#2b2b2b", "#6b6b6b")
  p
}
