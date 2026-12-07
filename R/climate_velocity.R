# Climate velocity (distance to the nearest climate analogue) -------------------------

#' Climate velocity: how far the present climate of each cell moves
#'
#' **In plain words.** If the climate warms, how far must a population
#' move to keep the climate it lives in now? On a steep mountain slope the
#' same temperature may be found a few hundred metres uphill (a slow
#' velocity); on a plain it may lie hundreds of kilometres north (a fast
#' one); on a summit it may vanish altogether (no analogue left). Climate
#' velocity maps this for every cell, from the climate layers alone,
#' without a species or a model: a measure of exposure to climate change
#' that sets the scale against which species' range shifts
#' ([biotic_velocity()]) can be read.
#'
#' A check of the climate layers, before or beside any model: for every
#' cell, how far away the nearest cell lies whose climate in the other
#' period matches, divided by the time between the periods. This is the
#' distance-based velocity of climate change of Hamann et al. (2015),
#' computed in two directions:
#' * *forward* (present to future): from each present cell to the nearest
#'   cell with a matching future climate. It is the exposure of what lives
#'   there now: how far a population would have to move to keep its
#'   climate.
#' * *backward* (future to present): from each future cell to the nearest
#'   cell with a matching present climate. It is the distance from which
#'   organisms adapted to the future climate of the cell would have to
#'   come, which Hamann et al. use to prioritise assisted migration.
#'
#' A cell with no match anywhere in the extent gets an infinite velocity:
#' its climate has no analogue in the other period (a disappearing climate
#' forward, a novel climate backward). A cell whose climate stays in the
#' same bin gets 0.
#'
#' **Matching.** Given enough precision no two cells share a climate, so a
#' match is a shared bin. With one variable, values are binned by `width`
#' (in the units of the variable; Hamann et al. found 0.2 degrees C a good
#' width for mean annual temperature in western North America). With
#' several variables (`pca = TRUE`, the default), a principal component
#' analysis of the pooled present and future values (on the correlation
#' matrix) replaces them by `n_axes` uncorrelated axes, so that correlated
#' variables do not count twice, and all axes are binned with the same
#' width; by default `width` gives `bins` equal intervals over the first
#' axis (Hamann et al. used about 100 to 120 bins for the first of two
#' axes, Carroll et al. 2015 a width of 2 units). With `pca = FALSE`, each
#' variable is binned by its own width.
#'
#' **What the choices do.** Narrower bins (more of them) raise every
#' velocity and, with several variables, the share of cells without an
#' analogue; wider bins lower them until most cells get 0 (Hamann et al.
#' 2015, Fig. 2). More variables or axes raise the velocities too. The
#' smallest non-zero velocity is one cell (or sampled cell) divided by the
#' interval, so velocities depend on the resolution. Compare maps made
#' with the same variables, bins and resolution.
#'
#' **What it is not.** Distances are straight lines, ignoring barriers and
#' the shape of the landscape between the cells, and matches outside the
#' extent are not seen, so a cell near the edge may get a larger velocity,
#' or an infinite one, than it would in a larger extent. Climate velocity
#' assumes that a population needs exactly its present climate (no
#' tolerance beyond the bin), so it is an upper bound on the movement a
#' species needs; the biotic velocity of a species, from its predicted
#' range ([biotic_velocity()] with `maps = TRUE`), assumes it tolerates
#' every climate of its range and is a lower bound (Carroll et al. 2015).
#' The slope-based velocity of Loarie et al. (2009), the temporal change
#' divided by the local spatial gradient, is not computed: it tends to
#' infinity on flat ground and misses climates that disappear from
#' mountain tops, which the distance-based method handles (Hamann et al.
#' 2015).
#'
#' **Memory.** Values are read at the cells of a regular grid of at most
#' `n_sample` cells (all cells when the raster is smaller), the same cells
#' in both periods, and the maps are returned on that grid.
#'
#' **Status and what to vary.** Established (Hamann et al. 2015; Carroll et
#' al. 2015). The default of 100 bins follows the maps of Hamann et al.
#' (2015, Fig. 4); it is a choice, not a standard. Vary `bins` (or
#' `width`), the variables and `n_axes`, and the resolution.
#'
#' @param present,future Climate layers of the two periods
#'   ([terra::SpatRaster] or file paths) with the same layers (matched by
#'   name) on the same grid.
#' @param interval Time between the periods (e.g. 80 years between the
#'   means of 1961-1990 and 2041-2070), in `time_unit`s.
#' @param width Bin width: one number (for one variable, or for all PCA
#'   axes) or one per variable (with `pca = FALSE`). `NULL` uses `bins`.
#' @param bins Number of equal intervals over the range of the first
#'   variable or axis (pooled over both periods), used when `width` is
#'   `NULL`; with `pca = FALSE`, over the range of each variable.
#' @param pca Replace several variables by principal components (default
#'   `TRUE` when there is more than one layer).
#' @param n_axes Number of principal components kept.
#' @param n_sample Maximum number of cells read (a regular grid).
#' @param time_unit Name of the unit of `interval`, for the printout.
#' @param filename Optional GeoTIFF for the two maps.
#' @param overwrite Overwrite `filename`.
#' @return A list of class `climate_velocity`: `maps` (a
#'   [terra::SpatRaster] with layers `forward` and `backward`, km per unit
#'   of time; `Inf` where no analogue exists in the extent), `summary` (per
#'   direction: the 5th, 25th, 50th, 75th and 95th percentiles of the
#'   finite velocities, as in Table 1 of Hamann et al., weighted by cell
#'   area, and the shares of cells with velocity 0 and without an
#'   analogue), `pca` (the loadings and variance explained, with
#'   `pca = TRUE`) and `settings`. See [plot_climate_velocity()] and
#'   [write_climate_velocity()].
#' @references Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C.,
#'   Nielsen, S.E. (2015) Velocity of climate change algorithms for guiding
#'   conservation and management. *Global Change Biology* 21, 997-1004.
#'   \doi{10.1111/gcb.12736}
#'
#'   Carroll, C., Lawler, J.J., Roberts, D.R., Hamann, A. (2015) Biotic and
#'   climatic velocity identify contrasting areas of vulnerability to
#'   climate change. *PLoS ONE* 10, e0140486.
#'   \doi{10.1371/journal.pone.0140486}
#'
#'   Loarie, S.R., Duffy, P.B., Hamilton, H., Asner, G.P., Field, C.B.,
#'   Ackerly, D.D. (2009) The velocity of climate change. *Nature* 462,
#'   1052-1055. \doi{10.1038/nature08649}
#' @seealso [biotic_velocity()] and [suitability_velocity()] for the
#'   velocity of a predicted range.
#' @export
#' @examples
#' # a temperature gradient of 1 degree per 100 km that warms by 1 degree
#' # in 50 years: the isotherms move 100 km in 50 years, 2 km per year
#' r0 <- terra::rast(nrows = 60, ncols = 30, xmin = 0, xmax = 3e5,
#'                   ymin = 0, ymax = 6e5, crs = "EPSG:32633")
#' now <- terra::init(r0, "y") / 1e5
#' names(now) <- "temp"
#' later <- now + 1
#' cv <- climate_velocity(now, later, interval = 50, width = 0.1)
#' cv
#' plot_climate_velocity(cv)
climate_velocity <- function(present, future, interval, width = NULL,
                             bins = 100, pca = NULL, n_axes = 2,
                             n_sample = 1e6, time_unit = "year",
                             filename = "", overwrite = FALSE) {
  p <- as_grid(present)
  f <- as_grid(future)
  if (!is.numeric(interval) || length(interval) != 1 || is.na(interval) ||
      interval <= 0) {
    stop("`interval` must be one positive number.", call. = FALSE)
  }
  if (terra::nlyr(p) != terra::nlyr(f) ||
      !setequal(names(p), names(f))) {
    stop("`present` and `future` must have the same layers (names).",
         call. = FALSE)
  }
  f <- f[[names(p)]]
  if (!terra::compareGeom(p, f, stopOnError = FALSE)) {
    stop("`present` and `future` must be on the same grid.", call. = FALSE)
  }
  nv <- terra::nlyr(p)
  if (is.null(pca)) pca <- nv > 1
  p <- velocity_crs(p)
  terra::crs(f) <- terra::crs(p)
  lonlat <- isTRUE(terra::is.lonlat(p))
  km_per_unit <- NA_real_
  if (!lonlat) {
    lu <- terra::linearUnits(p)
    km_per_unit <- (if (is.na(lu) || lu == 0) 1 else lu) / 1000
  }
  grid <- regular_cells(p, n_sample)
  step <- attr(grid, "step")
  cells <- as.vector(grid)
  P <- as.matrix(terra::extract(p, cells))
  Fu <- as.matrix(terra::extract(f, cells))
  okp <- stats::complete.cases(P)
  okf <- stats::complete.cases(Fu)
  keep <- okp | okf
  cells <- cells[keep]
  P <- P[keep, , drop = FALSE]
  Fu <- Fu[keep, , drop = FALSE]
  okp <- okp[keep]
  okf <- okf[keep]
  if (!any(okp) || !any(okf)) stop("The layers have no values.",
                                   call. = FALSE)
  xy <- terra::xyFromCell(p, cells)
  coord <- if (lonlat) xy else xy * km_per_unit
  pts <- nn_points(coord, lonlat)
  area <- if (lonlat) cos(xy[, 2] * pi / 180) else rep(1, nrow(xy))
  spacing <- if (lonlat) {
    step * terra::res(p)[2] * pi / 180 * earth_radius_km()
  } else step * mean(terra::res(p)) * km_per_unit

  # scores to bin
  pc <- NULL
  if (pca && nv > 1) {
    pool <- rbind(P[okp, , drop = FALSE], Fu[okf, , drop = FALSE])
    sds <- apply(pool, 2, stats::sd)
    if (any(sds == 0)) {
      stop("Layer(s) without variation: ",
           paste(colnames(pool)[sds == 0], collapse = ", "), ".",
           call. = FALSE)
    }
    pr <- stats::prcomp(pool, center = TRUE, scale. = TRUE)
    n_axes <- min(n_axes, nv)
    SP <- stats::predict(pr, P[okp, , drop = FALSE])[, seq_len(n_axes),
                                                    drop = FALSE]
    SF <- stats::predict(pr, Fu[okf, , drop = FALSE])[, seq_len(n_axes),
                                                     drop = FALSE]
    ve <- pr$sdev^2 / sum(pr$sdev^2)
    pc <- list(loadings = pr$rotation[, seq_len(n_axes), drop = FALSE],
               variance = stats::setNames(ve[seq_len(n_axes)],
                                          paste0("PC", seq_len(n_axes))))
  } else {
    SP <- P[okp, , drop = FALSE]
    SF <- Fu[okf, , drop = FALSE]
  }
  na <- ncol(SP)
  pool_rng <- apply(rbind(SP, SF), 2, function(v) diff(range(v)))
  if (is.null(width)) {
    if (!is.numeric(bins) || length(bins) != 1 || bins < 1) {
      stop("`bins` must be one number of at least 1.", call. = FALSE)
    }
    width <- if (pca || na == 1) rep(pool_rng[1] / bins, na) else
      pool_rng / bins
  } else {
    if (!is.numeric(width) || any(width <= 0) ||
        !length(width) %in% c(1, na)) {
      stop("`width` must be positive: one number, or one per variable.",
           call. = FALSE)
    }
    width <- rep_len(width, na)
  }
  width[width == 0] <- 1
  key <- function(S) {
    do.call(paste, c(lapply(seq_len(na), function(j) {
      floor(S[, j] / width[j] + 0.5)
    }), sep = "_"))
  }
  kp <- key(SP)
  kf <- key(SF)
  ip <- which(okp)
  iff <- which(okf)
  fw <- nearest_match(pts, ip, iff, lonlat, kp, kf)
  bw <- nearest_match(pts, iff, ip, lonlat, kf, kp)
  vf <- vb <- rep(NA_real_, length(cells))
  vf[ip] <- fw / interval
  vb[iff] <- bw / interval
  maps <- sample_raster(p, cells, grid, list(forward = vf, backward = vb))
  if (nzchar(filename)) {
    maps <- terra::writeRaster(maps, filename, overwrite = overwrite)
  }
  summ <- do.call(rbind, lapply(list(forward = list(fw, ip),
                                     backward = list(bw, iff)),
                                function(z) {
    d <- z[[1]] / interval
    w <- area[z[[2]]]
    fin <- is.finite(d)
    q <- weighted_quantile(d[fin], w[fin], c(0.05, 0.25, 0.5, 0.75, 0.95))
    data.frame(p5 = q[1], p25 = q[2], p50 = q[3], p75 = q[4], p95 = q[5],
               share_zero = sum(w[d == 0]) / sum(w),
               share_no_analogue = sum(w[!fin]) / sum(w), n_cells = length(d))
  }))
  summ <- cbind(direction = rownames(summ), summ, stringsAsFactors = FALSE)
  rownames(summ) <- NULL
  structure(list(
    maps = maps, summary = summ, pca = pc,
    settings = list(variables = names(p), interval = interval,
                    time_unit = time_unit, pca = pca && nv > 1,
                    n_axes = na, width = width, bins = bins,
                    n_bins_first = pool_rng[1] / width[1],
                    n_cells = length(cells), spacing_km = spacing,
                    lonlat = lonlat)),
    class = "climate_velocity")
}

#' @export
print.climate_velocity <- function(x, digits = 2, ...) {
  s <- x$settings
  sm <- x$summary
  u <- s$time_unit
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  f <- function(z) formatC(z, digits = digits, format = "f")
  pc <- function(z) paste0(formatC(100 * z, digits = if (z > 0 && z < 0.01)
    1 else 0, format = "f"), "%")
  km <- function(v) formatC(v * s$interval, digits = 1, format = "f",
                            big.mark = " ")
  fw <- sm[sm$direction == "forward", ]
  bw <- sm[sm$direction == "backward", ]
  cat("Climate velocity over ", s$interval, " ", u, "s: ",
      if (s$pca) paste0(s$n_axes, " principal component",
                        if (s$n_axes > 1) "s", " of ",
                        length(s$variables), " variables") else
        paste(s$variables, collapse = ", "),
      "\n\nIN SHORT\n", sep = "")
  say(paste0("Forward (exposure): the present climate of half of the area ",
             "has its nearest future analogue within ", km(fw$p50),
             " km (median ", f(fw$p50), " km per ", u, "; 95th percentile ",
             f(fw$p95), "). ", pc(fw$share_zero), " keep their climate in ",
             "place; ", pc(fw$share_no_analogue), " have no future ",
             "analogue in the extent (disappearing climates)."))
  say(paste0("Backward (colonisation): the future climate of half of the ",
             "area has its nearest present analogue within ",
             km(bw$p50), " km (median ", f(bw$p50), " km per ",
             u, "; 95th percentile ", f(bw$p95), "); ",
             pc(bw$share_no_analogue), " have no present analogue in the ",
             "extent (novel climates)."))
  if (max(sm$share_no_analogue) > 0.1) {
    say(paste0("Warning: more than 10% of the area has no analogue ",
               "(preENM default, not from the literature). Narrow bins, ",
               "many axes or a small extent produce this; widen the bins ",
               "or enlarge the extent before reading the velocities."))
  }
  if (min(sm$share_zero) > 0.5) {
    say(paste0("Warning: more than half of the area keeps its bin. Either ",
               "the climate changes little, or the bins are too wide to ",
               "show the change; try more bins (half the area: preENM ",
               "default, not from the literature)."))
  }
  cat("\n")
  say(paste0("Velocities depend on the bins, the variables and the ",
             "resolution; compare maps made with the same choices. ",
             "Distances are straight lines within the extent, ignoring ",
             "barriers. Climate velocity is an upper bound on the movement a ",
             "species needs (it assumes no tolerance beyond the bin)."))
  say(paste0("Bins: width ", paste(signif(unique(s$width), 3),
                                    collapse = ", "),
             if (s$pca) " on every axis" else "", " (",
             round(s$n_bins_first), " bins over the first ",
             if (s$pca) "axis" else "variable", ")",
             if (s$pca && !is.null(x$pca)) paste0("; the axes explain ",
                                                  pc(sum(x$pca$variance)),
                                                  " of the variance"),
             ". Read from ", s$n_cells, " cells, spaced ", f(s$spacing_km),
             " km: the smallest non-zero velocity is about ",
             f(s$spacing_km / s$interval), " km per ", u, "."))
  invisible(x)
}

#' Plot climate velocity maps
#'
#' Maps of the forward and backward climate velocity of
#' [climate_velocity()], in classes on a logarithmic scale as in Hamann et
#' al. (2015), with cells that keep their climate (0) and cells without an
#' analogue in the extent shown apart. The legend gives the number and
#' share of cells in each class.
#'
#' @param x A [climate_velocity()] result.
#' @param direction `"both"`, `"forward"` or `"backward"`.
#' @param base_size Base font size.
#' @param file Optional file path(s) to save the figure; the format follows
#'   the extension, and a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (at 300 pixels
#'   per inch).
#' @return A ggplot object.
#' @references Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C.,
#'   Nielsen, S.E. (2015) Velocity of climate change algorithms for guiding
#'   conservation and management. *Global Change Biology* 21, 997-1004.
#'   \doi{10.1111/gcb.12736}
#' @export
#' @examples
#' r0 <- terra::rast(nrows = 60, ncols = 30, xmin = 0, xmax = 3e5,
#'                   ymin = 0, ymax = 6e5, crs = "EPSG:32633")
#' now <- terra::init(r0, "y") / 1e5
#' names(now) <- "temp"
#' cv <- climate_velocity(now, now + 1, interval = 50, width = 0.1)
#' plot_climate_velocity(cv)
plot_climate_velocity <- function(x, direction = c("both", "forward",
                                                   "backward"),
                                  base_size = 11, file = NULL,
                                  width = 2400, height = 1500) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "climate_velocity")) {
    stop("`x` must come from climate_velocity().", call. = FALSE)
  }
  direction <- match.arg(direction)
  lay <- if (direction == "both") c("forward", "backward") else direction
  s <- x$settings
  labs <- c(forward = "Forward", backward = "Backward")
  velocity_map_plot(x$maps[[lay]], labs[lay], s$time_unit, s$lonlat,
                    base_size, title = "Climate velocity",
                    subtitle = paste0(
                      "Forward: to the nearest future analogue; backward: ",
                      "from the nearest present\nanalogue; distance / ",
                      s$interval, " ", s$time_unit, "s"),
                    zero = "0 (climate stays in place)",
                    none = "No analogue in the extent")
}

#' Write climate velocity to files
#'
#' Writes `<prefix>.tif` (forward and backward maps),
#' `<prefix>_summary.csv` and `<prefix>.png` ([plot_climate_velocity()]).
#'
#' @param x A [climate_velocity()] result.
#' @param dir Output folder.
#' @param prefix File name prefix.
#' @return The paths of the written files, invisibly.
#' @references Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C.,
#'   Nielsen, S.E. (2015) Velocity of climate change algorithms for guiding
#'   conservation and management. *Global Change Biology* 21, 997-1004.
#'   \doi{10.1111/gcb.12736}
#' @export
#' @examples
#' r0 <- terra::rast(nrows = 30, ncols = 20, xmin = 0, xmax = 2e5,
#'                   ymin = 0, ymax = 3e5, crs = "EPSG:32633")
#' now <- terra::init(r0, "y") / 1e5
#' names(now) <- "temp"
#' cv <- climate_velocity(now, now + 0.5, interval = 50, width = 0.1)
#' write_climate_velocity(cv, tempdir())
write_climate_velocity <- function(x, dir, prefix = "climate_velocity") {
  if (!inherits(x, "climate_velocity")) {
    stop("`x` must come from climate_velocity().", call. = FALSE)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  f <- function(s) file.path(dir, paste0(prefix, s))
  out <- c(maps = f(".tif"), summary = f("_summary.csv"), plot = f(".png"))
  terra::writeRaster(x$maps, out[["maps"]], overwrite = TRUE)
  utils::write.csv(x$summary, out[["summary"]], row.names = FALSE)
  save_figure(plot_climate_velocity(x), out[["plot"]], width = 2400,
              height = 1500)
  invisible(out)
}

# Map of velocity layers in classes on a log scale (internal; shared by
# plot_climate_velocity and plot_biotic_velocity)
velocity_map_plot <- function(r, labels, unit, lonlat, base_size, title,
                              subtitle, zero, none) {
  if (terra::ncell(r) > 4e5) {
    r <- terra::spatSample(r, 4e5, method = "regular", as.raster = TRUE)
  }
  d <- terra::as.data.frame(r, xy = TRUE, na.rm = FALSE)
  long <- do.call(rbind, lapply(names(r), function(n) {
    data.frame(x = d$x, y = d$y, layer = n, v = d[[n]])
  }))
  if (all(is.na(long$v))) stop("Nothing to draw.", call. = FALSE)
  if (!lonlat) {
    long$x <- long$x / 1000
    long$y <- long$y / 1000
  }
  brk <- c(0, 0.01, 0.1, 1, 10, 100, Inf)
  cls <- c("< 0.01", "0.01-0.1", "0.1-1", "1-10", "10-100", "> 100")
  k <- as.character(cut(long$v, brk, labels = cls, right = TRUE,
                        include.lowest = FALSE))
  k[long$v %in% 0] <- zero
  k[is.infinite(long$v)] <- none
  lev <- c(zero, cls, none)
  cnt <- table(factor(k, lev))
  share <- 100 * as.numeric(cnt) / sum(cnt)
  pct <- vapply(share, function(z) formatC(z, digits = if (z > 0 && z < 1)
    1 else 0, format = "f"), character(1))
  lab <- paste0(lev, "  (n = ", as.numeric(cnt), ", ", pct, "%)")
  keep <- cnt > 0
  long$k <- factor(k, lev[keep], lab[keep])
  pal <- stats::setNames(c("#c6dbef", "#ffffb2", "#fed976", "#feb24c",
                           "#fd8d3c", "#f03b20", "#bd0026", "#252525"), lev)
  long$layer <- factor(long$layer, names(r),
                       if (is.null(labels)) names(r) else labels)
  p <- ggplot2::ggplot(long, ggplot2::aes(.data$x, .data$y,
                                          fill = .data$k)) +
    ggplot2::geom_raster(na.rm = TRUE) +
    ggplot2::scale_fill_manual(values = stats::setNames(pal[keep],
                                                        lab[keep]),
                               name = paste0("km per ", unit),
                               na.value = NA, na.translate = FALSE) +
    ggplot2::scale_x_continuous(breaks = function(l) pretty(l, 3)) +
    ggplot2::scale_y_continuous(breaks = function(l) pretty(l, 4)) +
    ggplot2::labs(x = if (lonlat) "Longitude" else "x (km)",
                  y = if (lonlat) "Latitude" else "y (km)", title = title,
                  subtitle = subtitle) +
    theme_enm(base_size, "#3a3a38", "#8a8a86") +
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                   panel.spacing = ggplot2::unit(1.5, "lines"))
  p <- p + if (lonlat) ggplot2::coord_quickmap(expand = FALSE) else
    ggplot2::coord_equal(expand = FALSE)
  if (terra::nlyr(r) > 1) p <- p + ggplot2::facet_wrap(~layer)
  p
}
