# Sources of uncertainty of a prediction, side by side ----------------------------

#' Sources of uncertainty of a prediction, side by side
#'
#' **In plain words.** A suitability map can be uncertain for different
#' reasons in different places: here the records were badly georeferenced,
#' there the algorithms disagree, elsewhere the conditions are new, the
#' area was barely surveyed, or the climate models diverge. Knowing which
#' reason applies where tells you what would help (better coordinates,
#' more surveys, another climate model). `reliability_report()` puts the
#' uncertainty layers you have computed side by side on one grid, says how
#' far they tell the same story (their correlations), and maps which source
#' dominates in each cell. A single combined index is offered only on
#' request, because collapsing different reasons into one number hides
#' which one matters.
#'
#' preENM measures the uncertainty of a prediction from several sources,
#' each in its own function: the georeferencing error of the records
#' ([coordinate_spread()]), the disagreement between algorithms
#' ([ensemble_models()]), environmental novelty ([extrapolation_risk()]),
#' the sparseness of the data ([ignorance_map()], [record_ignorance()]) and
#' the variance between projections of different scenarios or models
#' ([partition_uncertainty()]). The field lacks tools to consider these
#' sources jointly, and asks for maps of aggregated model confidence (Kass
#' et al. 2025). `reliability_report()` brings the results you have onto
#' one grid and reports them **side by side**, each on its own scale; a
#' combined index is offered only second, on request.
#'
#' | Component | From | Layer (larger = less reliable) |
#' |---|---|---|
#' | `coordinates` | [coordinate_spread()] | SD of the predictions of models fitted to jittered records |
#' | `models` | [ensemble_models()] | SD of the predictions of the algorithms |
#' | `novelty` | [extrapolation_risk()] | the dissimilarity index of the area of applicability (`di`) when computed, else MOP (`novelty_layer`) |
#' | `ignorance` | [ignorance_map()], [record_ignorance()] | biogeographical ignorance |
#' | `partition` | [partition_uncertainty()] | total variance between the projections |
#'
#' **Output first: the components.** The components are aligned to one
#' grid (`template`, by default the finest grid among them; resampled
#' bilinearly), kept on their own scales in `raster`, and summarised over
#' the area and, with `region`, inside it. Their pairwise rank (Spearman)
#' correlations are reported prominently: two components that tell the same
#' story make any combination count it twice. A component that was not
#' given is listed as not supplied, never treated as zero uncertainty.
#'
#' **Second, on request: an index and the dominant source.** With `index =
#' TRUE`, each component is rescaled to 0-1 over the area, by its percentile
#' among the cells (`rescale = "rank"`, default) or linearly between its
#' `clip` quantiles (`"quantile"`), and the index is their weighted mean
#' (equal `weights` unless given; `NA` where any component is missing). It
#' is a user-defined summary, not a probability and not a validated measure
#' of confidence or reliability. With at least two components, `dominant`
#' names the component with the largest rescaled value in each cell: the
#' source that is relatively worst there.
#'
#' **What it cannot tell.** A feature-space diagnostic can miss failure.
#' Chen et al. (2026) found most records of the worst-predicted vegetation
#' type inside the area of applicability, with an error inside it about
#' twice the pooled cross-validated one, because different response regimes
#' can share the same distribution of the predictors. Low novelty and low
#' disagreement between models together therefore do not establish that a
#' prediction is reliable; that is the misreading a combined layer invites.
#' A map of biogeographical ignorance that combines several indicators of
#' data quality (Tessarolo et al. 2021) is the nearest precedent; no
#' published method combines georeferencing error, model disagreement,
#' environmental novelty and data sparseness into one calibrated surface.
#'
#' **Validation.** The index would become a measure of reliability, rather
#' than a summary, only if it predicted independent error (or the coverage
#' of prediction intervals) better than its strongest single component, and
#' did so within relevant subgroups (regions, habitats, species), not only
#' on average: a calibration that is repaired overall can leave an
#' identifiable subgroup poorly covered. This test has not been done; with
#' independent data, [worst_fold()] (errors by stratum) and the components
#' of this report are the material for it.
#'
#' For novelty that test exists: [accuracy_by_novelty()] measures the accuracy
#' at evaluation points in classes of novelty or of environmental coverage,
#' and maps where the model still works, after Bennion et al. (2027). Do it
#' before reading the novelty component as unreliability.
#'
#' **Status and what to vary.** A preENM summary of results of other
#' functions; it adds no new measure. Vary `rescale`, `clip` and `weights`;
#' an index whose map changes with them carries little information beyond
#' its components. Large rasters are processed block by block by terra,
#' and above `big_cells` cells every intermediate layer goes to temporary
#' files.
#'
#' @param spread A [coordinate_spread()] result.
#' @param ensemble An [ensemble_models()] result.
#' @param novelty An [extrapolation_risk()] result.
#' @param ignorance An [ignorance_map()] or [record_ignorance()] result.
#' @param partition A [partition_uncertainty()] result.
#' @param region Optional polygon (sf, SpatVector or path) for a second
#'   summary. Also a result of [delimit_m()], [m_minimal()] or [survey_area()],
#'   or an extent (see [step_results]).
#' @param novelty_layer Layer of `novelty`: `"auto"` (`di` if computed,
#'   else `mop`), `"di"`, `"mop"`, `"shape"` or `"nt2"`.
#' @param template Optional raster defining the common grid (default: the
#'   component with the most cells).
#' @param index Compute the combined index and the dominant source.
#' @param rescale `"rank"` (percentile among the cells) or `"quantile"`
#'   (linear between the `clip` quantiles, clipped).
#' @param clip Lower and upper quantiles for `rescale = "quantile"`.
#' @param weights Optional named weights of the components for the index.
#' @param high_cor Absolute rank correlation from which two components are
#'   reported as telling the same story (preENM default, not from the
#'   literature).
#' @param n_sample Cells sampled for the correlations, summaries and
#'   rescaling.
#' @param filename Optional GeoTIFF for the components (and, with `index`,
#'   the index and the dominant source).
#' @param overwrite Overwrite `filename`.
#' @param big_cells Rasters with more cells are processed with every
#'   intermediate layer in temporary files (terra option `todisk`).
#' @param seed Seed for the cell sample.
#' @return An object of class `reliability_report`: `raster` (the aligned
#'   components on their own scales and, with `index`, `index` and
#'   `dominant`), `supplied` and `missing` (the components given and not
#'   given), `correlation` (pairwise Spearman correlations over the sampled
#'   cells), `summary` (per component, area and region: cells, median, 10th
#'   and 90th percentiles), `dominant` (share of cells each component
#'   dominates) and `settings`.
#' @references Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F.,
#'   Hortal, J. (2021) Using maps of biogeographical ignorance to reveal the
#'   uncertainty in distributional data hidden in species distribution
#'   models. *Ecography* 44, 1743-1755. \doi{10.1111/ecog.05793}
#'
#'   Kass, J.M., Smith, A.B., Warren, D.L., et al. (2025) Achieving higher
#'   standards in species distribution modeling by leveraging the diversity
#'   of available software. *Ecography* 2025, e07346.
#'   \doi{10.1111/ecog.07346}
#'
#'   Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X., Wang, Q.
#'   (2026) Inside the area of applicability: feature-space reliability
#'   diagnostics can miss failures in a grassland biomass map. *IEEE
#'   Transactions on Geoscience and Remote Sensing* 64, 4418217.
#'   \doi{10.1109/TGRS.2026.3738126}
#'
#'   Bennion, M., Lundquist, C., Stephenson, F., Kelly, M., Mills, S.,
#'   Brough, T. (2027) Examining the predictive performance of species
#'   distribution models in poorly sampled spaces to support communication
#'   of uncertainty. *Ecological Modelling* 525, 111960.
#'   \doi{10.1016/j.ecolmodel.2026.111960}
#' @seealso [plot_reliability_report()], [worst_fold()],
#'   [accuracy_by_novelty()]
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' ens <- ensemble_models(sim$models, n_sample = 2000)
#' m <- terra::crop(sim$env, terra::ext(14, 20, 49, 55))
#' ex <- extrapolation_risk(m, sim$env)
#' rr <- reliability_report(ensemble = ens, novelty = ex)
#' rr
#' rr2 <- reliability_report(ensemble = ens, novelty = ex, index = TRUE)
#' plot_reliability_report(rr2, "both")
reliability_report <- function(spread = NULL, ensemble = NULL, novelty = NULL,
                               ignorance = NULL, partition = NULL,
                               region = NULL,
                               novelty_layer = c("auto", "di", "mop",
                                                 "shape", "nt2"),
                               template = NULL, index = FALSE,
                               rescale = c("rank", "quantile"),
                               clip = c(0.02, 0.98), weights = NULL,
                               high_cor = 0.7, n_sample = 1e5,
                               filename = NULL, overwrite = FALSE,
                               big_cells = 1e7, seed = 1) {
  novelty_layer <- match.arg(novelty_layer)
  rescale <- match.arg(rescale)
  all_names <- c("coordinates", "models", "novelty", "ignorance",
                 "partition")
  pick <- function(x, cls, layer, what) {
    if (is.null(x)) return(NULL)
    if (!inherits(x, cls)) {
      stop("`", what, "` must come from ", switch(what,
        spread = "coordinate_spread()", ensemble = "ensemble_models()",
        novelty = "extrapolation_risk()",
        ignorance = "ignorance_map() or record_ignorance()",
        partition = "partition_uncertainty()"), ".", call. = FALSE)
    }
    if (!layer %in% names(x$raster)) {
      stop("`", what, "` has no layer ", layer, ".", call. = FALSE)
    }
    x$raster[[layer]]
  }
  nl <- if (is.null(novelty)) NULL else if (novelty_layer == "auto") {
    if ("di" %in% names(novelty$raster)) "di" else "mop"
  } else novelty_layer
  comps <- list(
    coordinates = pick(spread, "coordinate_spread", "sd", "spread"),
    models = pick(ensemble, "enm_ensemble", "sd", "ensemble"),
    novelty = pick(novelty, "extrapolation_risk", nl, "novelty"),
    ignorance = pick(ignorance, "ignorance_map", "ignorance", "ignorance"),
    partition = pick(partition, "uncertainty_partition", "variance",
                     "partition"))
  comps <- comps[!vapply(comps, is.null, logical(1))]
  if (!length(comps)) {
    stop("Give at least one result: spread, ensemble, novelty, ignorance ",
         "or partition.", call. = FALSE)
  }
  supplied <- names(comps)
  missing_c <- setdiff(all_names, supplied)
  if (!is.null(weights)) {
    if (!is.numeric(weights) || is.null(names(weights)) ||
        any(weights < 0) || !all(supplied %in% names(weights))) {
      stop("`weights` must be named non-negative numbers for: ",
           paste(supplied, collapse = ", "), call. = FALSE)
    }
    weights <- weights[supplied]
    if (sum(weights) == 0) stop("`weights` sum to 0.", call. = FALSE)
  } else {
    weights <- stats::setNames(rep(1, length(supplied)), supplied)
  }
  if (length(clip) != 2 || clip[1] < 0 || clip[2] > 1 || clip[1] >= clip[2]) {
    stop("`clip` must be two quantiles, lower first.", call. = FALSE)
  }

  # one grid: the template, or the component with the most cells
  tmpl <- if (!is.null(template)) as_grid(template)[[1]] else
    comps[[which.max(vapply(comps, terra::ncell, numeric(1)))]]
  if (terra::ncell(tmpl) > big_cells) {
    old <- terra::terraOptions(print = FALSE)$todisk
    terra::terraOptions(todisk = TRUE)
    on.exit(terra::terraOptions(todisk = old), add = TRUE)
  }
  align <- function(r) {
    if (isTRUE(terra::compareGeom(r, tmpl, stopOnError = FALSE))) return(r)
    if (!terra::same.crs(r, tmpl)) {
      return(terra::project(r, tmpl, method = "bilinear"))
    }
    terra::resample(r, tmpl, method = "bilinear")
  }
  stk <- terra::rast(lapply(comps, align))
  names(stk) <- supplied

  # a sample of cells with every component
  nc <- terra::ncell(stk)
  cells <- if (nc <= n_sample) seq_len(nc) else
    sort(with_seed(seed, sample.int(nc, n_sample)))
  v <- as.matrix(terra::extract(stk, cells))
  ok <- stats::complete.cases(v)
  v <- v[ok, , drop = FALSE]
  cells <- cells[ok]
  if (nrow(v) < 10) {
    stop("Fewer than 10 cells with values in every component.",
         call. = FALSE)
  }
  colnames(v) <- supplied

  # pairwise rank correlations
  cr <- if (length(supplied) > 1) {
    suppressWarnings(stats::cor(v, method = "spearman"))
  } else NULL
  pairs <- NULL
  if (!is.null(cr)) {
    ij <- which(upper.tri(cr), arr.ind = TRUE)
    pairs <- data.frame(a = supplied[ij[, 1]], b = supplied[ij[, 2]],
                        rho = cr[ij], stringsAsFactors = FALSE)
    pairs$same_story <- !is.na(pairs$rho) & abs(pairs$rho) >= high_cor
    pairs <- pairs[order(-abs(pairs$rho)), , drop = FALSE]
    rownames(pairs) <- NULL
  }

  # summaries over the area and the region
  in_region <- NULL
  if (!is.null(region)) {
    reg <- if (inherits(region, "SpatVector")) region else
      terra::vect(as_sfc(region, "region"))
    if (!terra::same.crs(reg, stk)) reg <- terra::project(reg, stk)
    xy <- terra::vect(terra::xyFromCell(stk, cells), crs = terra::crs(stk))
    in_region <- !is.na(terra::extract(reg, xy)[, 2])
  }
  summ <- function(m, where) {
    data.frame(component = colnames(m), where = where, cells = nrow(m),
               median = apply(m, 2, stats::median),
               q10 = apply(m, 2, stats::quantile, 0.1),
               q90 = apply(m, 2, stats::quantile, 0.9),
               stringsAsFactors = FALSE)
  }
  sm <- summ(v, "area")
  if (!is.null(in_region) && any(in_region)) {
    sm <- rbind(sm, summ(v[in_region, , drop = FALSE], "region"))
  }
  rownames(sm) <- NULL

  # rescaling (for the index and the dominant source), from the sample
  rescalers <- lapply(supplied, function(k) {
    x <- v[, k]
    if (rescale == "rank") {
      f <- stats::ecdf(x)
      function(z) f(z)
    } else {
      q <- stats::quantile(x, clip, names = FALSE)
      function(z) if (q[2] > q[1]) pmin(1, pmax(0, (z - q[1]) / (q[2] - q[1])))
        else z * 0
    }
  })
  names(rescalers) <- supplied
  dom_tab <- NULL
  out <- stk
  if (index || length(supplied) > 1) {
    resc <- function(m) {
      r <- m
      for (j in seq_along(supplied)) r[, j] <- rescalers[[j]](m[, j])
      r
    }
    w <- weights / sum(weights)
    combine <- function(m) {
      r <- resc(m)
      idx <- as.vector(r %*% w)
      dom <- if (ncol(r) > 1) max.col(r, ties.method = "first") else
        rep(1L, nrow(r))
      bad <- !stats::complete.cases(m)
      idx[bad] <- NA
      dom[bad] <- NA
      cbind(idx, dom)
    }
    cd <- terra::app(stk, combine)
    names(cd) <- c("index", "dominant")
    lev <- data.frame(id = seq_along(supplied), dominant = supplied)
    dl <- cd[["dominant"]]
    levels(dl) <- lev
    if (index) out <- c(out, cd[["index"]])
    if (length(supplied) > 1) {
      out <- c(out, dl)
      rv <- resc(v)
      dm <- max.col(rv, ties.method = "first")
      dom_tab <- data.frame(component = supplied,
                            share = tabulate(dm, length(supplied)) /
                              length(dm), stringsAsFactors = FALSE)
    }
  }
  if (!is.null(filename)) {
    out <- terra::writeRaster(out, filename, overwrite = overwrite)
  }
  structure(list(raster = out, supplied = supplied, missing = missing_c,
                 correlation = cr, pairs = pairs, summary = sm,
                 dominant = dom_tab,
                 settings = list(index = index, rescale = rescale,
                                 clip = clip, weights = weights,
                                 high_cor = high_cor,
                                 novelty_layer = nl,
                                 cells_sampled = nrow(v),
                                 region = !is.null(in_region),
                                 resolution = terra::res(tmpl))),
            class = "reliability_report")
}

#' @export
print.reliability_report <- function(x, digits = 2, ...) {
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Sources of uncertainty: ", length(x$supplied), " of 5 supplied; ",
      s$cells_sampled, " cells compared\n\nIN SHORT\n", sep = "")
  say(paste0("Supplied: ", paste(x$supplied, collapse = ", "), ". ",
             if (length(x$missing)) paste0("Not supplied: ",
               paste(x$missing, collapse = ", "), ". These are unknown, ",
               "not zero: a cell can look reliable here only because a ",
               "source was not measured.") else
               "Every source was supplied."))
  pr <- x$pairs
  if (!is.null(pr) && nrow(pr)) {
    hi <- pr[pr$same_story, , drop = FALSE]
    say(paste0("Rank correlations between the components: ",
               paste0(pr$a, "-", pr$b, " ", format(round(pr$rho, 2),
                                                   nsmall = 2),
                      collapse = "; "), ".",
               if (nrow(hi)) paste0(" ", paste0(hi$a, " and ", hi$b,
                                                collapse = ", "),
                 " tell much the same story (|rho| >= ", s$high_cor,
                 "): a combination would count it twice.") else
                 " No two tell the same story."))
  }
  if (!is.null(x$dominant)) {
    d <- x$dominant[order(-x$dominant$share), , drop = FALSE]
    say(paste0("Relatively worst source, by share of cells: ",
               paste0(d$component, " ", vapply(d$share, share_label, ""),
                      collapse = ", "), " (on ", s$rescale,
               "-rescaled components)."))
  }
  if (isTRUE(s$index)) {
    say(paste0("The index is a user-defined summary (", s$rescale,
               " rescaling, ", if (length(unique(s$weights)) == 1)
                 "equal weights" else "given weights", "): not a ",
               "probability and not a validated measure of reliability."))
  }
  if (any(c("novelty", "models") %in% x$supplied)) {
    say(paste0("Low novelty and low disagreement between models do not ",
               "establish that a prediction is reliable: failures occur ",
               "where different responses share the same predictors ",
               "(Chen et al. 2026)."))
  }
  cat("\nComponents (own scales; larger = less reliable):\n")
  sm <- x$summary
  num <- vapply(sm, is.double, logical(1))
  sm[num] <- lapply(sm[num], signif, 3)
  print(sm, row.names = FALSE)
  if (!is.null(x$correlation)) {
    cat("\nSpearman correlations:\n")
    print(round(x$correlation, digits))
  }
  cat("", strwrap(paste0(
    "coordinates = SD over models fitted to jittered records; models = SD ",
    "between algorithms; novelty = ", if (is.null(s$novelty_layer)) "-"
    else s$novelty_layer, " of extrapolation_risk(); ignorance = ",
    "biogeographical ignorance; partition = variance between projections. ",
    "'Tell the same story' from |rho| >= ", s$high_cor, " (a preENM ",
    "default, not from the literature). Validation of an index against ",
    "independent error within subgroups has not been done: see the help."),
    width = 78), sep = "\n")
  invisible(x)
}

#' Plot the sources of uncertainty of a prediction
#'
#' `type = "components"`: each component rescaled to its percentile among
#' the cells (so that all share one scale; the values on their own scales
#' are in `x$raster`); `"index"`: the combined index; `"dominant"`: the
#' relatively worst source in each cell, with the number and share of cells;
#' `"both"`: index and dominant source side by side.
#'
#' @param x A `reliability_report` object.
#' @param type `"components"`, `"index"`, `"dominant"` or `"both"`.
#' @param max_cells Largest number of cells drawn.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to; the format follows the
#'   extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot, or for `type = "both"` invisibly a list of two.
#' @references Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F.,
#'   Hortal, J. (2021) Using maps of biogeographical ignorance to reveal the
#'   uncertainty in distributional data hidden in species distribution
#'   models. *Ecography* 44, 1743-1755. \doi{10.1111/ecog.05793}
#' @seealso [reliability_report()]
#' @export
#' @examples
#' # see ?reliability_report
plot_reliability_report <- function(x, type = c("components", "index",
                                                 "dominant", "both"),
                                    max_cells = 2e5, base_size = 11,
                                    file = NULL, width = NULL,
                                    height = NULL) {
  type <- match.arg(type)
  if (is.null(width)) width <- if (type %in% c("both", "components")) 3600
    else 1950
  if (is.null(height)) height <- 1650
  if (!is.null(file) && type != "both") {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "reliability_report")) {
    stop("`x` must come from reliability_report().", call. = FALSE)
  }
  r <- x$raster
  if (type %in% c("index", "both") && !"index" %in% names(r)) {
    stop("No index: use reliability_report(index = TRUE).", call. = FALSE)
  }
  if (type %in% c("dominant", "both") && !"dominant" %in% names(r)) {
    stop("No dominant source: it needs at least two components.",
         call. = FALSE)
  }
  if (terra::ncell(r) > max_cells) {
    r <- terra::spatSample(r, max_cells, method = "regular",
                           as.raster = TRUE)
  }
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  crd <- if (terra::is.lonlat(r)) ggplot2::coord_quickmap() else
    ggplot2::coord_equal()
  d <- terra::as.data.frame(r, xy = TRUE, na.rm = FALSE)
  if (type == "components") {
    long <- do.call(rbind, lapply(x$supplied, function(k) {
      z <- d[[k]]
      data.frame(x = d$x, y = d$y, component = k,
                 value = stats::ecdf(z[!is.na(z)])(z) * ifelse(is.na(z), NA, 1))
    }))
    long <- long[!is.na(long$value), , drop = FALSE]
    long$component <- factor(long$component, x$supplied)
    return(ggplot2::ggplot(long, ggplot2::aes(.data$x, .data$y,
                                              fill = .data$value)) +
      ggplot2::geom_raster() +
      ggplot2::facet_wrap(~component) +
      ggplot2::scale_fill_distiller(palette = "YlOrRd", direction = 1,
                                    limits = c(0, 1),
                                    name = "Percentile") +
      crd +
      ggplot2::labs(x = NULL, y = NULL,
                    title = "Sources of uncertainty",
                    subtitle = paste0("Each component as its percentile ",
                                      "among the cells; 1 = least reliable.")) +
      theme_enm(base_size, ink, muted))
  }
  p_i <- if ("index" %in% names(r)) {
    di <- d[!is.na(d$index), , drop = FALSE]
    ggplot2::ggplot(di, ggplot2::aes(.data$x, .data$y, fill = .data$index)) +
      ggplot2::geom_raster() +
      ggplot2::scale_fill_distiller(palette = "YlOrRd", direction = 1,
                                    limits = c(0, 1), name = "Index") +
      crd +
      ggplot2::labs(x = NULL, y = NULL, title = "Combined index",
                    subtitle = paste0("Weighted mean of ",
                                      x$settings$rescale,
                                      "-rescaled components (",
                                      paste(x$supplied, collapse = ", "),
                                      ").")) +
      theme_enm(base_size, ink, muted)
  }
  p_d <- if ("dominant" %in% names(r)) {
    dd <- d[!is.na(d$dominant), , drop = FALSE]
    dd$dominant <- factor(as.character(dd$dominant), x$supplied)
    cnt <- table(dd$dominant)
    lab <- paste0(names(cnt), ": ", as.vector(cnt), " (",
                  vapply(as.vector(cnt) / max(1, sum(cnt)), share_label, ""),
                  ")")
    # ColorBrewer Set2
    pal <- c("#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3",
             "#a6d854")[seq_along(x$supplied)]
    ggplot2::ggplot(dd, ggplot2::aes(.data$x, .data$y,
                                     fill = .data$dominant)) +
      ggplot2::geom_raster() +
      ggplot2::scale_fill_manual(values = stats::setNames(pal, x$supplied),
                                 labels = lab, drop = FALSE, name = NULL) +
      crd +
      ggplot2::labs(x = NULL, y = NULL, title = "Relatively worst source",
                    subtitle = "The component with the highest rescaled value.") +
      theme_enm(base_size, ink, muted)
  }
  if (type == "index") return(p_i)
  if (type == "dominant") return(p_d)
  p <- list(index = p_i, dominant = p_d)
  if (!is.null(file)) save_figure(p, file, width, height)
  print_side_by_side(p)
  invisible(p)
}
