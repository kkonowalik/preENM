# How much do the weighted seasonal indices depend on their weights? --------

#' How much do the weighted seasonal indices depend on the weight function?
#'
#' The weighted seasonal indices of [climate_indices()] average one monthly
#' quantity with weights that say how wet, dry, warm or cold each month is.
#' "Dryness", "warmth" and "coldness" do not define unique weights:
#' max(P) - P is one choice among several, and T - min(T) has an arbitrary
#' zero. This function recomputes the indices, and their departures from
#' the annual mean, under other weight functions in a sample of cells, and
#' reports how much each index moves and whether the order of the cells
#' changes, for the whole area and per region.
#'
#' **Weight functions.** For each of the four directions, with x the
#' monthly precipitation P (wet, dry) or mean temperature T (warm, cold):
#'
#' | Scheme | wet | dry | warm | cold |
#' |---|---|---|---|---|
#' | `linear` (as in [climate_indices()]) | P | max(P) - P | T - min(T) | max(T) - T |
#' | `rank` | rank of P | rank of -P | rank of T | rank of -T |
#' | `inverse` | 1 / (max(P) - P + k_P) | 1 / (P + k_P) | 1 / (max(T) - T + k_T) | 1 / (T - min(T) + k_T) |
#' | `threshold` | 1 if P > mean(P) | 1 if P < mean(P) | 1 if T > mean(T) | 1 if T < mean(T) |
#'
#' Ranks run from 0 (the lowest month) to 11, ties averaged. The inverse
#' weights grow towards the wettest, driest, warmest or coldest month;
#' `k_P` and `k_T` keep them finite. The threshold weights select the half
#' of the year above or below the mean, so they partly bring back the
#' selection of months that the indices were made to avoid. A scheme of
#' your own is a function of the 12 monthly values and of `high` (`TRUE`
#' for wet and warm, `FALSE` for dry and cold) that returns 12 weights of
#' at least 0. When the weights of a cell are all 0 (no season), the index
#' is the plain mean, as in [climate_indices()].
#'
#' **What is reported.** For every index and scheme, against the `linear`
#' weights: the Spearman rank correlation over the sampled cells (does the
#' order of the cells, which is what a model uses, change?), the Pearson
#' correlation, and the median absolute difference, also relative to the
#' interquartile range of the linear values. An index is graded *robust*
#' when its lowest rank correlation with the linear weights is at least
#' 0.9, *moderately robust* from 0.7 and *sensitive* below (preENM
#' defaults, not from the literature).
#'
#' **Judge the departures.** The absolute forms are the annual mean plus
#' one synchrony term (see [climate_indices()]), so they keep the order of
#' bio1 or bio12 whatever the weights, and look robust for that reason
#' alone. The departures contain only the term the weights shape, so they
#' show whether the seasonal signal itself depends on the choice.
#'
#' **Status and limits.** A preENM method: the alternatives are reasonable
#' readings of "dryness", "warmth" and "coldness", not a complete set. The
#' result depends on the area and the sample; use your M and the regions
#' where the species lives. Vary the schemes, `k_P` and `k_T` (their
#' defaults, 10 mm and 1 degree, are preENM defaults, not from the
#' literature), and add your own weights through `custom`.
#'
#' @param tmax,tmin,prec,tmean,temp_units Monthly climate as in
#'   [climate_indices()]: 12-layer [terra::SpatRaster]s or 12 files each.
#'   `tmax` and `tmin` are needed for the PET indices; without them give
#'   `tmean` and set `tmax = NULL, tmin = NULL`.
#' @param indices Indices to recompute: any of `"temp_wet_weighted"`,
#'   `"temp_dry_weighted"`, `"prec_warm_weighted"`, `"prec_cold_weighted"`,
#'   their departures (`"temp_wet_departure"` and so on) and the PET
#'   analogues (`"pet_wet_weighted"` and so on). Default: the four weighted
#'   indices and their departures.
#' @param schemes Built-in alternatives to the linear weights: any of
#'   `"rank"`, `"inverse"` and `"threshold"`.
#' @param custom Optional named list of weight functions `function(x,
#'   high)`, see Details.
#' @param k_P,k_T Constants of the inverse weights (mm, degrees).
#' @param regions,region_col Optional regions for separate summaries, as in
#'   [bioclim_quarters()].
#' @param n_sample Number of cells sampled (all cells if the raster has no
#'   more).
#' @param seed Seed of the sample (`NULL` for none).
#' @return An object of class `weight_sensitivity`: `summary` (one row per
#'   index, scheme and region: `cells`, `spearman`, `pearson`, `mad` (median
#'   absolute difference to the linear weights, in the units of the index),
#'   `rel_mad` (`mad` / interquartile range of the linear values)),
#'   `indices` (one row per index and region: the lowest `spearman`, the
#'   scheme behind it, the largest `rel_mad`, and the `grade`), `values` (a
#'   data.frame of the sampled cells: coordinates, region, and each index
#'   under each scheme as `<index>.<scheme>`) and `settings`.
#' @references Booth, T.H. (2022) Checking bioclimatic variables that
#'   combine temperature and precipitation data before their use in species
#'   distribution models. *Austral Ecology* 47, 1506-1514.
#'   \doi{10.1111/aec.13234}
#'
#'   Markham, C.G. (1970) Seasonality of precipitation in the United States.
#'   *Annals of the Association of American Geographers* 60, 593-597.
#'   \doi{10.1111/j.1467-8306.1970.tb00743.x}
#' @seealso [climate_indices()], [plot_weight_sensitivity()],
#'   [sensitivity_analyses]
#' @export
#' @examples
#' r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12, ymin = 36,
#'                  ymax = 48, nlyrs = 12)
#' x <- terra::init(r[[1]], "x") / 12
#' y <- terra::init(r[[1]], "y")
#' season <- sin((1:12 - 4) / 12 * 2 * pi)
#' tmax <- terra::rast(lapply(1:12, function(m) 34 - 1.5 * (y - 36) +
#'                              11 * season[m]))
#' tmin <- tmax - 10
#' prec <- terra::rast(lapply(1:12, function(m) {
#'   20 + 80 * (1 - x) * pmax(-season[m], 0) + 80 * x * pmax(season[m], 0)
#' }))
#' ws <- weight_sensitivity(tmax, tmin, prec)
#' ws
#' plot_weight_sensitivity(ws)
#' # weights of your own: squared distance from the extreme month
#' sq <- function(x, high) if (high) (x - min(x))^2 else (max(x) - x)^2
#' weight_sensitivity(tmax, tmin, prec, custom = list(squared = sq))
weight_sensitivity <- function(tmax, tmin, prec, tmean = NULL,
                               indices = NULL,
                               schemes = c("rank", "inverse", "threshold"),
                               custom = NULL, k_P = 10, k_T = 1,
                               regions = NULL, region_col = NULL,
                               n_sample = 2e4, seed = 1,
                               temp_units = c("auto", "C", "K", "K10")) {
  temp_units <- match.arg(temp_units)
  all_ix <- weight_index_table()
  if (is.null(indices)) {
    indices <- all_ix$index[all_ix$quantity != "pet"]
  }
  bad <- setdiff(indices, all_ix$index)
  if (length(bad)) {
    stop("Unknown index: ", paste(bad, collapse = ", "), ". Available: ",
         paste(all_ix$index, collapse = ", "), call. = FALSE)
  }
  defs <- all_ix[match(indices, all_ix$index), , drop = FALSE]
  schemes <- unique(schemes)
  bad <- setdiff(schemes, c("rank", "inverse", "threshold"))
  if (length(bad)) {
    stop("Unknown scheme: ", paste(bad, collapse = ", "), ". Use rank, ",
         "inverse or threshold, or give your own in `custom`.", call. = FALSE)
  }
  if (!is.null(custom)) {
    if (!is.list(custom) || is.null(names(custom)) ||
        any(!nzchar(names(custom))) ||
        !all(vapply(custom, is.function, logical(1)))) {
      stop("`custom` must be a named list of functions(x, high).",
           call. = FALSE)
    }
    if (any(names(custom) %in% c("linear", schemes))) {
      stop("Names in `custom` must differ from the built-in schemes.",
           call. = FALSE)
    }
  }
  sch <- c("linear", schemes, names(custom))
  if (length(sch) < 2) {
    stop("Give at least one alternative to the linear weights.",
         call. = FALSE)
  }
  monthly <- function(x, what) {
    if (is.character(x)) x <- terra::rast(x)
    if (!inherits(x, "SpatRaster") || terra::nlyr(x) != 12) {
      stop("`", what, "` must be 12 monthly layers (January to December).",
           call. = FALSE)
    }
    x
  }
  prec <- monthly(prec, "prec")
  has_mm <- !is.null(tmax) && !is.null(tmin)
  if (has_mm) {
    tmax <- monthly(tmax, "tmax")
    tmin <- monthly(tmin, "tmin")
  } else if (is.null(tmean)) {
    stop("Give tmax and tmin, or tmean.", call. = FALSE)
  }
  if (!is.null(tmean)) tmean <- monthly(tmean, "tmean")
  if (any(defs$quantity == "pet") && !has_mm) {
    stop("The PET indices need tmax and tmin.", call. = FALSE)
  }
  check_precipitation(prec)

  # the sample of cells, and their monthly values
  ref <- prec[[1]]
  cells <- if (terra::ncell(ref) <= n_sample) {
    terra::cells(ref)
  } else {
    with_seed(seed, terra::spatSample(ref, n_sample, method = "random",
                                      na.rm = TRUE, cells = TRUE))$cell
  }
  cells <- sort(unique(cells))
  getv <- function(r) {
    v <- terra::extract(r, cells)
    # by position: layers may share a name
    v <- as.matrix(v[, names(v) != "ID", drop = FALSE])
    dimnames(v) <- NULL
    v
  }
  P <- getv(prec)
  if (has_mm) {
    conv <- temperature_converter(tmax, temp_units)
    TX <- conv(getv(tmax))
    TN <- conv(getv(tmin))
    TM <- if (is.null(tmean)) (TX + TN) / 2 else conv(getv(tmean))
  } else {
    conv <- temperature_converter(tmean, temp_units)
    TM <- conv(getv(tmean))
  }
  ok <- stats::complete.cases(P, TM)
  xy <- terra::xyFromCell(ref, cells)
  if (any(defs$quantity == "pet")) {
    lat <- if (terra::is.lonlat(ref)) xy[, 2] * pi / 180 else
      sf::sf_project(terra::crs(ref), "EPSG:4326", xy, warn = FALSE)[, 2] *
        pi / 180
    days <- c(31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
    PET <- vapply(1:12, function(i) {
      ra <- extraterrestrial_radiation(lat, i)
      pmax(0.0023 * 0.408 * ra * (TM[, i] + 17.8) *
             sqrt(pmax(TX[, i] - TN[, i], 0)) * days[i], 0)
    }, numeric(length(cells)))
    PET <- matrix(PET, ncol = 12)
    ok <- ok & stats::complete.cases(PET)
  }
  if (sum(ok) < 3) stop("Fewer than three cells with values.", call. = FALSE)
  P <- P[ok, , drop = FALSE]
  TM <- TM[ok, , drop = FALSE]
  if (exists("PET", inherits = FALSE)) PET <- PET[ok, , drop = FALSE]
  xy <- xy[ok, , drop = FALSE]
  reg <- rep("all", nrow(P))
  if (!is.null(regions)) {
    reg <- assign_regions(data.frame(.x = xy[, 1], .y = xy[, 2]), regions,
                          region_col, ref)
  }

  # weights of each scheme and direction: one row per cell, one column per
  # month; x is P (wet, dry) or T (warm, cold)
  rmax <- function(m) apply(m, 1, max)
  rmin <- function(m) apply(m, 1, min)
  weights <- function(s, x, dir) {
    high <- dir %in% c("wet", "warm")
    k <- if (dir %in% c("wet", "dry")) k_P else k_T
    w <- switch(s,
      linear = switch(dir, wet = x, dry = rmax(x) - x, warm = x - rmin(x),
                      cold = rmax(x) - x),
      rank = t(apply(if (high) x else -x, 1, rank)) - 1,
      inverse = switch(dir, wet = 1 / (rmax(x) - x + k),
                       dry = 1 / (x + k), warm = 1 / (rmax(x) - x + k),
                       cold = 1 / (x - rmin(x) + k)),
      threshold = (if (high) x > rowMeans(x) else x < rowMeans(x)) + 0,
      t(apply(x, 1, function(v) {
        w <- custom[[s]](v, high)
        if (length(w) != 12 || any(!is.finite(w)) || any(w < 0)) {
          stop("The weights of scheme '", s, "' must be 12 numbers of at ",
               "least 0.", call. = FALSE)
        }
        w
      })))
    matrix(w, ncol = 12)
  }
  # weighted mean per cell; the plain mean where all weights are 0
  wmean <- function(v, w) {
    sw <- rowSums(w)
    ifelse(sw > 0, rowSums(v * w) / ifelse(sw > 0, sw, 1), rowMeans(v))
  }
  n <- nrow(P)
  vals <- list()
  for (k in seq_len(nrow(defs))) {
    d <- defs[k, ]
    by <- if (d$direction %in% c("wet", "dry")) P else TM
    v <- switch(d$quantity, temp = TM, prec = P, pet = PET)
    f <- if (d$quantity == "prec") 3 else 1
    for (s in sch) {
      out <- f * wmean(v, weights(s, by, d$direction))
      if (d$departure) out <- out - f * rowMeans(v)
      vals[[paste0(d$index, ".", s)]] <- out
    }
  }
  values <- data.frame(x = xy[, 1], y = xy[, 2], region = reg,
                       vals, check.names = FALSE, stringsAsFactors = FALSE)

  regs <- c("all", if (!is.null(regions)) sort(unique(stats::na.omit(reg))))
  rows <- list()
  for (rg in regs) {
    sel <- if (rg == "all") rep(TRUE, n) else !is.na(reg) & reg == rg
    for (ix in defs$index) {
      lin <- vals[[paste0(ix, ".linear")]][sel]
      iq <- stats::IQR(lin)
      for (s in setdiff(sch, "linear")) {
        alt <- vals[[paste0(ix, ".", s)]][sel]
        cr <- function(m) if (length(lin) > 2 && stats::sd(lin) > 0 &&
                               stats::sd(alt) > 0)
          stats::cor(lin, alt, method = m) else NA_real_
        md <- if (length(lin)) stats::median(abs(alt - lin)) else NA_real_
        rows[[length(rows) + 1]] <- data.frame(
          index = ix, scheme = s, region = rg, cells = sum(sel),
          spearman = cr("spearman"), pearson = cr("pearson"), mad = md,
          rel_mad = if (!is.na(md) && iq > 0) md / iq else NA_real_,
          stringsAsFactors = FALSE)
      }
    }
  }
  summ <- do.call(rbind, rows)
  rownames(summ) <- NULL
  agg <- lapply(split(summ, list(summ$index, summ$region), drop = TRUE),
                function(d) {
    lo <- if (all(is.na(d$spearman))) NA_integer_ else
      which.min(d$spearman)
    data.frame(index = d$index[1], region = d$region[1], cells = d$cells[1],
               min_spearman = if (is.na(lo)) NA_real_ else d$spearman[lo],
               worst_scheme = if (is.na(lo)) NA_character_ else d$scheme[lo],
               max_rel_mad = if (all(is.na(d$rel_mad))) NA_real_ else
                 max(d$rel_mad, na.rm = TRUE),
               grade = weight_grade(if (is.na(lo)) NA_real_ else
                 d$spearman[lo]),
               stringsAsFactors = FALSE)
  })
  agg <- do.call(rbind, agg)
  agg <- agg[order(match(agg$region, regs), match(agg$index, defs$index)), ]
  rownames(agg) <- NULL
  structure(list(summary = summ, indices = agg, values = values,
                 settings = list(indices = defs, schemes = sch,
                                 k_P = k_P, k_T = k_T, n_sample = n_sample,
                                 sampled = n, seed = seed,
                                 regions = !is.null(regions))),
            class = "weight_sensitivity")
}

#' @export
print.weight_sensitivity <- function(x, digits = 2, ...) {
  a <- x$indices[x$indices$region == "all", ]
  st <- x$settings
  say <- function(...) cat(strwrap(paste0(...), width = 76,
                                   initial = "- ", prefix = "  "), sep = "\n")
  cat("Weight functions of the seasonal indices: ", nrow(a), " indices, ",
      length(st$schemes) - 1, " alternative(s) to the linear weights (",
      paste(setdiff(st$schemes, "linear"), collapse = ", "), "), ",
      st$sampled, " cells\n\n", sep = "")
  cat("IN SHORT\n")
  if (st$sampled < 30) {
    say("Only ", st$sampled, " cells: too few to judge the order of cells.")
  }
  for (g in c("robust", "moderately robust", "sensitive")) {
    ix <- a$index[!is.na(a$grade) & a$grade == g]
    if (length(ix)) {
      say(switch(g, robust = "Robust to the choice of weights",
                 "moderately robust" = "Moderately robust",
                 sensitive = "Sensitive to the choice of weights"),
          ": ", paste(ix, collapse = ", "), ".")
    }
  }
  na <- a$index[is.na(a$grade)]
  if (length(na)) {
    say("Cannot be judged (no variation among the cells): ",
        paste(na, collapse = ", "), ".")
  }
  w <- a[!is.na(a$min_spearman), ]
  if (nrow(w)) {
    m <- w[which.min(w$min_spearman), ]
    say("The order of the cells changes most for ", m$index, " under the ",
        m$worst_scheme, " weights (rank correlation with the linear ",
        "weights ", formatC(m$min_spearman, format = "f", digits = 2), ").")
  }
  abs_ix <- a[!grepl("_departure$", a$index), ]
  dep_ix <- a[grepl("_departure$", a$index), ]
  if (nrow(abs_ix) && nrow(dep_ix)) {
    pair <- merge(abs_ix, dep_ix, by = character(0))
    pair <- pair[sub("_weighted$", "", pair$index.x) ==
                   sub("_departure$", "", pair$index.y), ]
    hid <- pair$index.x[!is.na(pair$grade.x) & !is.na(pair$grade.y) &
                          pair$grade.x == "robust" &
                          pair$grade.y != "robust"]
    if (length(hid)) {
      say(paste(hid, collapse = ", "), " look", if (length(hid) == 1) "s",
          " robust only because the annual mean dominates; ",
          "the seasonal term in the departure", if (length(hid) > 1) "s",
          " depends on the weights.")
    }
  }
  if (st$regions) {
    r <- x$indices[x$indices$region != "all" & !is.na(x$indices$grade), ]
    if (nrow(r)) {
      m <- r[which.min(r$min_spearman), ]
      say("Least robust region: ", m$region, " (", m$index, ", rank ",
          "correlation ", formatC(m$min_spearman, format = "f",
                                  digits = 2), " under ", m$worst_scheme,
          ").")
    }
  }
  cat("\n")
  out <- x$indices
  if (!st$regions) out$region <- NULL
  out$min_spearman <- round(out$min_spearman, digits)
  out$max_rel_mad <- round(out$max_rel_mad, digits)
  print(out, row.names = FALSE)
  cat("\n")
  cat(strwrap(paste0(
    "min_spearman = lowest rank correlation over the cells between an ",
    "alternative and the linear weights of climate_indices(), and ",
    "worst_scheme the alternative behind it; max_rel_mad = largest median ",
    "absolute difference to the linear weights, divided by the ",
    "interquartile range of the linear values. Grades: robust at least ",
    "0.9, moderately robust at least 0.7, sensitive below: preENM ",
    "defaults, not from the literature. Judge the departures: the ",
    "absolute forms follow bio1 or bio12 whatever the weights. Every ",
    "scheme against the linear one: $summary."), width = 76), sep = "\n")
  sensitivity_footer("the weight function of the seasonal indices")
  invisible(x)
}

#' Plot the sensitivity of the seasonal indices to their weights
#'
#' One row per index: the rank correlation over the sampled cells between
#' each alternative weight function and the linear weights of
#' [climate_indices()]. Dashed lines mark the grades of
#' [weight_sensitivity()] (0.7 and 0.9, preENM defaults). With regions,
#' one panel per region.
#'
#' @param x A result of [weight_sensitivity()].
#' @param regions Show the regions as panels (if there are any).
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
#'   `c("fig.png", "fig.pdf")`; the format follows the extension, and a
#'   name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot.
#' @references Booth, T.H. (2022) Checking bioclimatic variables that
#'   combine temperature and precipitation data before their use in species
#'   distribution models. *Austral Ecology* 47, 1506-1514.
#'   \doi{10.1111/aec.13234}
#' @export
#' @examples
#' r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12, ymin = 36,
#'                  ymax = 48, nlyrs = 12)
#' x <- terra::init(r[[1]], "x") / 12
#' y <- terra::init(r[[1]], "y")
#' season <- sin((1:12 - 4) / 12 * 2 * pi)
#' tmax <- terra::rast(lapply(1:12, function(m) 34 - 1.5 * (y - 36) +
#'                              11 * season[m]))
#' prec <- terra::rast(lapply(1:12, function(m) {
#'   20 + 80 * (1 - x) * pmax(-season[m], 0) + 80 * x * pmax(season[m], 0)
#' }))
#' plot_weight_sensitivity(weight_sensitivity(tmax, tmax - 10, prec))
plot_weight_sensitivity <- function(x, regions = TRUE, base_size = 11,
                                    file = NULL, width = 2400,
                                    height = 1500) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "weight_sensitivity")) {
    stop("`x` must come from weight_sensitivity().", call. = FALSE)
  }
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  d <- x$summary
  if (!(regions && x$settings$regions)) d <- d[d$region == "all", ]
  d <- d[!is.na(d$spearman), ]
  lv <- rev(x$settings$indices$index)
  d$index <- factor(d$index, lv)
  sch <- setdiff(x$settings$schemes, "linear")
  d$scheme <- factor(d$scheme, sch)
  pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
           "#e6ab02", "#a6761d")
  pal <- rep(pal, length.out = length(sch))
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$spearman, .data$index,
                                       colour = .data$scheme,
                                       shape = .data$scheme)) +
    ggplot2::geom_vline(xintercept = c(0.7, 0.9), linetype = "dashed",
                        colour = muted, linewidth = 0.4) +
    ggplot2::geom_point(size = 2.6, alpha = 0.9) +
    ggplot2::scale_colour_manual(values = stats::setNames(pal, sch),
                                 name = "Weights") +
    ggplot2::scale_shape_manual(values = stats::setNames(
      rep(c(16, 17, 15, 18, 8, 3, 4), length.out = length(sch)), sch),
      name = "Weights") +
    ggplot2::labs(x = "Rank correlation with the linear weights over the cells",
                  y = NULL, title = "Seasonal indices under other weight functions",
                  subtitle = paste0(x$settings$sampled, " cells; dashed: ",
                                    "0.7 and 0.9 (preENM defaults).")) +
    theme_enm(base_size, ink, muted)
  if (regions && x$settings$regions) {
    p <- p + ggplot2::facet_wrap(~region)
  }
  p
}

# The indices weight_sensitivity() recomputes (internal)
weight_index_table <- function() {
  b <- data.frame(
    index = c("temp_wet_weighted", "temp_dry_weighted",
              "prec_warm_weighted", "prec_cold_weighted"),
    quantity = c("temp", "temp", "prec", "prec"),
    direction = c("wet", "dry", "warm", "cold"),
    departure = FALSE, stringsAsFactors = FALSE)
  d <- b
  d$index <- sub("_weighted$", "_departure", d$index)
  d$departure <- TRUE
  p <- data.frame(
    index = c("pet_wet_weighted", "pet_dry_weighted", "pet_warm_weighted",
              "pet_cold_weighted"),
    quantity = "pet", direction = c("wet", "dry", "warm", "cold"),
    departure = FALSE, stringsAsFactors = FALSE)
  out <- rbind(b, d, p)
  out[order(c(1, 3, 5, 7, 2, 4, 6, 8, 9:12)), ]
}

# Grade of the lowest rank correlation (internal; preENM defaults)
weight_grade <- function(r) {
  if (is.na(r)) NA_character_ else if (r >= 0.9) "robust" else
    if (r >= 0.7) "moderately robust" else "sensitive"
}
