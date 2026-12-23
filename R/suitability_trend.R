# Trend of suitability over a time series -------------------------------------

#' Where has suitability risen or fallen? Trends over a time series
#'
#' **In plain words.** With predictions for many times, e.g. every 1000
#' years from the Last Glacial Maximum to today, or every decade to 2100,
#' a map of the trend shows at a glance where conditions have become more
#' suitable for the species, where less, and where they barely changed:
#' the expanding and retreating edges of its range, and its stable
#' refugia. `suitability_trend()` fits a straight line through the
#' predictions of every cell against time and maps its slope, the change
#' it implies over the whole period, and how well a straight line describes
#' the series. Romera-Romera et al. (2026) mapped such slopes from 22,000
#' years ago to today to compare joint and single-species models.
#'
#' **What it computes, per cell** (cells with a value at every time):
#' * `slope`: the least-squares slope of suitability on time, per
#'   `per` time units (e.g. per 1000 years), using the actual times, which
#'   need not be evenly spaced;
#' * `change`: the change the line implies from the first to the last time
#'   (slope x length of the period), on the 0-1 scale of suitability;
#' * `difference`: the last prediction minus the first, without the line;
#' * `r2`: the share of the variance of the series that the line explains.
#'   A low `r2` with a small slope can hide a rise and a fall (suitable in
#'   the middle of the period only): look at the series of such cells;
#' * `class`: 1 = loss (`change` below `-stable`), 2 = little change, 3 =
#'   gain (`change` above `stable`).
#'
#' Cells never suitable (below `threshold` at every time) are left out of
#' the classes, as in Romera-Romera et al. (2026), where they were shown
#' apart; without `threshold`, every cell counts.
#'
#' The computation streams through the rasters with terra (weighted sums of
#' the layers), so large rasters are not read into memory at once.
#'
#' **Status, assumptions and limits.** An established summary (the slope of
#' a linear regression), applied per cell as in Romera-Romera et al.
#' (2026); `change`, `r2`, the classes and the summary are preENM
#' additions, and `stable = 0.05` is a preENM default, not from the
#' literature. A straight line summarises the direction of change, not its
#' path; the trend inherits every assumption of the models and the climate
#' series (e.g. that the niche and the species' associations stay the same
#' over the period, and, for models with a spatial random level, today's
#' residual spatial pattern; see [to_hmsc()]).
#'
#' **What to vary.** The models (the trends of different algorithms or of
#' joint and single-species models side by side), `threshold`, `stable`
#' and the period (e.g. trends before and after the onset of the Holocene).
#'
#' @param x A [terra::SpatRaster] of suitability, one layer per time, in the
#'   order of `times` (or file paths).
#' @param times The time of each layer, increasing (e.g. years, or years BP
#'   written as negative numbers so that they increase towards today).
#' @param threshold Optional suitability above which a cell counts as
#'   suitable: cells below it at every time are left out of the classes and
#'   the summary. A number (on 0-1, or on the scale of the maps) or a
#'   [thresholds()] result.
#' @param stable Smallest `change` (on the 0-1 scale) counted as a gain or
#'   a loss.
#' @param per Time units per slope unit, e.g. 1000 for a slope per 1000
#'   years.
#' @param time_unit Name of the time unit, for the printout and the plot.
#' @param rescale Bring the predictions to the 0-1 scale, with one scale for
#'   all periods (`TRUE`, `FALSE` or the scale as a number, e.g. 1000); see
#'   *Prediction scales* in [extract_predictions()].
#' @param filename Optional file to write the result raster to.
#' @param overwrite Overwrite `filename`.
#' @return An object of class `suitability_trend`: `raster` (layers
#'   `slope`, `change`, `difference`, `r2`, `class`), `summary` (cells, area
#'   and share of the area of loss, little change and gain), `median_change`
#'   (over the cells),
#'   `suitable` (cells above `threshold` at every time) and `settings`.
#'   See [plot_suitability_trend()] and [write_suitability_trend()].
#' @references Romera-Romera, D., Alba-Sanchez, F., Abel-Schaad, D.,
#'   Svenning, J.-C., Nieto-Lugilde, D. (2026) Accounting for co-occurrences
#'   improves projections of species dynamics from the LGM into the future.
#'   *Journal of Biogeography* 53, e70440. \doi{10.1111/jbi.70440}
#' @seealso [suitability_velocity()], [biotic_velocity()]
#' @export
#' @examples
#' # suitability that rises in the west and falls in the east over 10 slices
#' r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20, ymin = 0,
#'                  ymax = 20)
#' xx <- terra::init(r, "x")
#' times <- seq(-9000, 0, by = 1000)                # years, towards today
#' s <- terra::rast(lapply(seq_along(times), function(i) {
#'   terra::clamp(0.5 + (10 - xx) / 20 * (i - 5.5) / 9, 0, 1)
#' }))
#' tr <- suitability_trend(s, times, threshold = 0.6, per = 1000)
#' tr
#' plot_suitability_trend(tr)
suitability_trend <- function(x, times, threshold = NULL, stable = 0.05,
                              per = 1, time_unit = "year", rescale = TRUE,
                              filename = "", overwrite = FALSE) {
  r <- as_grid(x)
  n <- terra::nlyr(r)
  if (n < 2) stop("`x` needs at least two layers (times).", call. = FALSE)
  if (!is.numeric(times) || length(times) != n || anyNA(times)) {
    stop("`times` must give a number for each of the ", n, " layers.",
         call. = FALSE)
  }
  if (any(diff(times) <= 0)) {
    stop("`times` must increase, in the order of the layers.",
         call. = FALSE)
  }
  if (!is.numeric(stable) || length(stable) != 1 || stable < 0) {
    stop("`stable` must be one number of at least 0.", call. = FALSE)
  }
  # the scale of the predictions, from a regular sample of cells
  cells <- as.vector(regular_cells(r, 1e5))
  V <- as.matrix(terra::extract(r, cells))
  h <- harmonise_scales(stats::setNames(as.data.frame(V), names(r)), rescale,
                        "predictions", group = "all",
                        ranges = layer_ranges(r))
  div <- unique(unname(h$divisor))
  if (any(div != 1)) r <- r / unname(h$divisor)
  threshold <- scale_threshold(threshold_of(threshold), div)
  tc <- times - mean(times)
  sxx <- sum(tc^2)
  slope <- sum(r * (tc / sxx))
  ybar <- terra::mean(r)
  syy <- sum(r^2) - n * ybar^2
  span <- max(times) - min(times)
  change <- slope * span
  r2 <- terra::ifel(syy > 1e-12, slope^2 * sxx / syy, NA)
  r2 <- terra::clamp(r2, 0, 1)
  difference <- r[[n]] - r[[1]]
  ever <- if (is.null(threshold)) !is.na(slope) else
    terra::app(r, max) >= threshold
  cls <- terra::ifel(ever, terra::ifel(change > stable, 3,
                                       terra::ifel(change < -stable, 1, 2)),
                     NA)
  out <- c(slope * per, change, difference, r2, cls)
  names(out) <- c("slope", "change", "difference", "r2", "class")
  if (nzchar(filename)) {
    out <- terra::writeRaster(out, filename, overwrite = overwrite)
  }
  # summary over the cells counted
  ct <- terra::freq(out[["class"]])
  cnt <- stats::setNames(rep(0, 3), c("loss", "little change", "gain"))
  if (!is.null(ct) && nrow(ct)) cnt[ct$value] <- ct$count
  # shares of the area, not of the cells, which differ in size on
  # longitude/latitude rasters
  km2 <- stats::setNames(rep(0, 3), names(cnt))
  if (sum(cnt)) {
    ex <- terra::expanse(out[["class"]], unit = "km", byValue = TRUE)
    km2[ex$value] <- ex$area
  }
  tot <- sum(km2)
  med <- terra::global(terra::mask(out[["change"]], out[["class"]]),
                       stats::median, na.rm = TRUE)[1, 1]
  summ <- data.frame(class = names(cnt), cells = as.numeric(cnt),
                     area_km2 = as.numeric(km2),
                     share = if (tot) as.numeric(km2) / tot else NA_real_)
  suit <- NULL
  if (!is.null(threshold)) {
    sv <- terra::global(r >= threshold, "sum", na.rm = TRUE)[, 1]
    suit <- data.frame(time = times, layer = names(r), suitable_cells = sv)
  }
  structure(list(raster = out, summary = summ, median_change = med,
                 suitable = suit,
                 settings = list(times = times, threshold = threshold,
                                 stable = stable, per = per,
                                 time_unit = time_unit, divisor = div,
                                 n_times = n,
                                 lonlat = isTRUE(terra::is.lonlat(r)))),
            class = "suitability_trend")
}

#' @export
print.suitability_trend <- function(x, digits = 2, ...) {
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  sm <- x$summary
  tot <- sum(sm$cells)
  pct <- function(v) vapply(100 * v, function(z) {
    if (is.na(z)) return("NA")
    paste0(formatC(z, digits = if (z > 0 && z < 1) 1 else 0, format = "f"),
           "%")
  }, character(1))
  cat("Suitability trend: ", s$n_times, " times from ", min(s$times),
      " to ", max(s$times), " (", s$time_unit, ")\n\nIN SHORT\n", sep = "")
  if (!tot) {
    say(paste0("No cell is suitable at any time",
               if (!is.null(s$threshold)) paste0(" (threshold ",
                                                 s$threshold, ")"),
               ": the trend cannot be judged."))
  } else {
    say(paste0("Of the area of the ", format(tot, big.mark = ","), " cells ",
               if (!is.null(s$threshold)) paste0("suitable at some time ",
                                                 "(above ", s$threshold,
                                                 ") ") else "",
               "suitability rose in ", pct(sm$share[3]), ", fell in ",
               pct(sm$share[1]), " and changed little in ",
               pct(sm$share[2]), " (change over the whole period beyond ",
               "+/-", s$stable, ")."))
    say(paste0("Median change over the period: ",
               formatC(x$median_change, digits = digits, format = "f"),
               " on the 0-1 scale of suitability."))
  }
  if (!is.null(x$suitable)) {
    sv <- x$suitable
    say(paste0("Cells above the threshold: ", sv$suitable_cells[1], " at ",
               sv$time[1], ", ", sv$suitable_cells[nrow(sv)], " at ",
               sv$time[nrow(sv)], " (most: ", max(sv$suitable_cells),
               " at ", sv$time[which.max(sv$suitable_cells)], ")."))
  }
  if (s$divisor != 1) {
    say(paste0("Predictions were divided by ", s$divisor, " to the 0-1 ",
               "scale."))
  }
  cat("", strwrap(paste0(
    "slope = least-squares slope of suitability on time, per ", s$per, " ",
    s$time_unit, "(s); change = slope x length of the period; difference = ",
    "last minus first prediction; r2 = share of the variance of the series ",
    "explained by the line (low with a small slope: look for a rise and a ",
    "fall). stable = ", s$stable, " is a preENM default, not from the ",
    "literature. Layers in x$raster; plot_suitability_trend(x)."),
    width = 76), sep = "\n")
  invisible(x)
}

#' Map the trend of suitability over a time series
#'
#' `layer = "change"` (default): the change over the whole period implied by
#' the trend, on a diverging scale (brown = loss, green = gain), with cells
#' never suitable in grey. `"slope"`, `"difference"` and `"r2"` map the
#' other layers; `"class"` maps loss, little change and gain, with their
#' counts and shares.
#'
#' @param x A `suitability_trend` from [suitability_trend()].
#' @param layer `"change"`, `"slope"`, `"difference"`, `"r2"` or
#'   `"class"`.
#' @param max_cells Cells drawn at most (a regular sample of larger rasters).
#' @param base_size Base font size.
#' @param file Optional file name(s) to save the figure; the format follows
#'   the extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels.
#' @return A ggplot object (invisibly the saved file names when `file` is
#'   given).
#' @references Romera-Romera, D., Alba-Sanchez, F., Abel-Schaad, D.,
#'   Svenning, J.-C., Nieto-Lugilde, D. (2026) Accounting for co-occurrences
#'   improves projections of species dynamics from the LGM into the future.
#'   *Journal of Biogeography* 53, e70440. \doi{10.1111/jbi.70440}
#' @export
#' @examples
#' # see ?suitability_trend
plot_suitability_trend <- function(x, layer = c("change", "slope",
                                                "difference", "r2", "class"),
                                   max_cells = 5e5, base_size = 11,
                                   file = NULL, width = 2400, height = 1800) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "suitability_trend")) {
    stop("`x` must come from suitability_trend().", call. = FALSE)
  }
  layer <- match.arg(layer)
  s <- x$settings
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  r <- x$raster
  if (terra::ncell(r) > max_cells) {
    r <- terra::spatSample(r, max_cells, method = "regular",
                           as.raster = TRUE)
  }
  d <- as.data.frame(r, xy = TRUE, na.rm = FALSE)
  d <- d[!is.na(d$slope), , drop = FALSE]
  never <- is.na(d$class)
  sm <- x$summary
  tot <- sum(sm$cells)
  pct <- function(v) vapply(100 * v, function(z) {
    if (is.na(z)) return("NA")
    formatC(z, digits = if (z > 0 && z < 1) 1 else 0, format = "f")
  }, character(1))
  lab_never <- paste0("Never suitable (", sum(never), " cells drawn)")
  per_lab <- if (s$per == 1) s$time_unit else paste(s$per, paste0(s$time_unit,
                                                                  "s"))
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y))
  if (any(never) && !is.null(s$threshold)) {
    p <- p + ggplot2::geom_raster(data = d[never, ], fill = "#d9d9d9")
  }
  dd <- if (is.null(s$threshold)) d else d[!never, , drop = FALSE]
  if (layer == "class") {
    lv <- c("loss", "little change", "gain")
    lab <- paste0(c("Loss", "Little change", "Gain"), " (", sm$cells,
                  " cells, ", pct(sm$share), "% of the area)")
    dd$k <- factor(lv[dd$class], lv, lab)
    p <- p + ggplot2::geom_raster(data = dd, ggplot2::aes(fill = .data$k)) +
      ggplot2::scale_fill_manual(values = stats::setNames(
        c("#a6611a", "#fee08b", "#018571"), lab), name = NULL, drop = FALSE)
    sub <- paste0("Change over the period beyond +/-", s$stable,
                  " counts as gain or loss")
  } else if (layer == "r2") {
    p <- p + ggplot2::geom_raster(data = dd, ggplot2::aes(fill = .data$r2)) +
      ggplot2::scale_fill_distiller(palette = "YlGnBu", direction = 1,
                                    limits = c(0, 1), name = "R2")
    sub <- "Share of the variance of each series explained by a straight line"
  } else {
    v <- dd[[layer]]
    lim <- max(abs(v), na.rm = TRUE)
    if (!is.finite(lim) || lim == 0) lim <- 1
    nm <- switch(layer, change = "Change over\nthe period",
                 difference = "Last minus\nfirst",
                 slope = paste0("Slope per\n", per_lab))
    p <- p + ggplot2::geom_raster(data = dd,
                                  ggplot2::aes(fill = .data[[layer]])) +
      ggplot2::scale_fill_distiller(palette = "BrBG", direction = 1,
                                    limits = c(-lim, lim), name = nm)
    sub <- switch(layer,
                  change = "Change implied by the least-squares trend, 0-1 scale",
                  difference = "Last prediction minus the first, 0-1 scale",
                  slope = paste0("Least-squares slope of suitability per ",
                                 per_lab))
  }
  p + ggplot2::coord_equal() +
    ggplot2::labs(x = NULL, y = NULL,
                  title = paste0("Trend of suitability, ", min(s$times),
                                 " to ", max(s$times)),
                  subtitle = paste0(sub, if (!is.null(s$threshold))
                    paste0("\nGrey: below ", s$threshold, " at every time"),
                    ""),
                  caption = if (layer != "class" && tot) paste0(
                    "Gain ", sm$cells[3], " cells (", pct(sm$share[3]),
                    "%), loss ", sm$cells[1], " (", pct(sm$share[1]),
                    "%), little change ", sm$cells[2], " (",
                    pct(sm$share[2]), "%)") else NULL) +
    theme_enm(base_size, ink, muted) +
    ggplot2::theme(plot.caption = ggplot2::element_text(colour = muted))
}

#' Write the trend of suitability to a raster file
#'
#' Writes the layers `slope`, `change`, `difference`, `r2` and `class` to
#' one GeoTIFF.
#'
#' @param x A `suitability_trend` from [suitability_trend()].
#' @param filename Output file (`.tif`).
#' @param overwrite Overwrite an existing file.
#' @return The file name, invisibly.
#' @export
#' @examples
#' # see ?suitability_trend
write_suitability_trend <- function(x, filename, overwrite = FALSE) {
  if (!inherits(x, "suitability_trend")) {
    stop("`x` must come from suitability_trend().", call. = FALSE)
  }
  terra::writeRaster(x$raster, filename, overwrite = overwrite)
  invisible(filename)
}
