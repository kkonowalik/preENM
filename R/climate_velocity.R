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
#' **Forward and backward, in plain words.** The two terms come from
#' Hamann et al. (2015) and Carroll et al. (2015). *Forward* starts from
#' today: a population living here now, where will its climate be later?
#' It is high where today's climate leaves the place and the nearest place
#' with that climate later is far: the exposure of what lives there now,
#' and infinite where that climate disappears from the map. *Backward*
#' starts from the future: the climate this place will have, where is it
#' found today? It is high where the future climate of a place is far from
#' anywhere that has it now, so that organisms adapted to it would have to
#' come from far away (Hamann et al. use it to plan assisted migration),
#' and infinite where that climate is new. Forward is about losing the
#' conditions of today; backward about gaining new ones.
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
  cv_check_interval(interval)
  d <- cv_prepare(present, future, pca, n_axes, n_sample)
  if (is.null(width)) {
    if (!is.numeric(bins) || length(bins) != 1 || bins < 1) {
      stop("`bins` must be one number of at least 1.", call. = FALSE)
    }
  }
  width <- cv_width(d, width, bins)
  m <- cv_match(d, width)
  vf <- vb <- rep(NA_real_, length(d$cells))
  vf[d$ip] <- m$fw / interval
  vb[d$iff] <- m$bw / interval
  maps <- sample_raster(d$p, d$cells, d$grid,
                        list(forward = vf, backward = vb))
  if (nzchar(filename)) {
    maps <- terra::writeRaster(maps, filename, overwrite = overwrite)
  }
  summ <- cv_summary(d, m, interval)
  structure(list(
    maps = maps, summary = summ, pca = d$pc,
    settings = list(variables = d$vars, interval = interval,
                    time_unit = time_unit, pca = d$pca,
                    n_axes = ncol(d$SP), width = width, bins = bins,
                    n_bins_first = d$pool_rng[1] / width[1],
                    n_cells = length(d$cells), spacing_km = d$spacing,
                    lonlat = d$lonlat)),
    class = "climate_velocity")
}

# Check of the interval (internal)
cv_check_interval <- function(interval) {
  if (!is.numeric(interval) || length(interval) != 1 || is.na(interval) ||
      interval <= 0) {
    stop("`interval` must be one positive number.", call. = FALSE)
  }
}

# Read the cells, and the scores to bin (internal)
cv_prepare <- function(present, future, pca, n_axes, n_sample) {
  p <- as_grid(present)
  f <- as_grid(future)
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
  if (!lonlat) km_per_unit <- unit_m(p) / 1000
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
  spacing <- if (lonlat) {
    step * terra::res(p)[2] * pi / 180 * earth_radius_km()
  } else step * mean(terra::res(p)) * km_per_unit
  pc <- NULL
  if (pca && nv > 1) {
    pool <- rbind(P[okp, , drop = FALSE], Fu[okf, , drop = FALSE])
    sds <- apply(pool, 2, stats::sd)
    if (any(sds == 0)) {
      stop("Layer(s) without variation: ",
           paste(colnames(pool)[sds == 0], collapse = ", "), ".",
           call. = FALSE)
    }
    pr <- safe_pca(pool, center = TRUE, scale. = TRUE)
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
  list(p = p, cells = cells, grid = grid, lonlat = lonlat,
       pts = nn_points(coord, lonlat),
       area = if (lonlat) cos(xy[, 2] * pi / 180) else rep(1, nrow(xy)),
       spacing = spacing, SP = SP, SF = SF, ip = which(okp),
       iff = which(okf), pc = pc, pca = pca && nv > 1, vars = names(p),
       pool_rng = apply(rbind(SP, SF), 2, function(v) diff(range(v))))
}

# Bin widths (internal)
cv_width <- function(d, width, bins) {
  na <- ncol(d$SP)
  if (is.null(width)) {
    width <- if (d$pca || na == 1) rep(d$pool_rng[1] / bins, na) else
      d$pool_rng / bins
  } else {
    if (!is.numeric(width) || any(width <= 0) ||
        !length(width) %in% c(1, na)) {
      stop("`width` must be positive: one number, or one per variable.",
           call. = FALSE)
    }
    width <- rep_len(width, na)
  }
  width[width == 0] <- 1
  width
}

# Forward and backward distances (km) for one set of widths (internal)
cv_match <- function(d, width) {
  na <- ncol(d$SP)
  key <- function(S) {
    do.call(paste, c(lapply(seq_len(na), function(j) {
      floor(S[, j] / width[j] + 0.5)
    }), sep = "_"))
  }
  kp <- key(d$SP)
  kf <- key(d$SF)
  list(fw = nearest_match(d$pts, d$ip, d$iff, d$lonlat, kp, kf),
       bw = nearest_match(d$pts, d$iff, d$ip, d$lonlat, kf, kp))
}

# Summary of the velocities (internal)
cv_summary <- function(d, m, interval) {
  summ <- do.call(rbind, lapply(list(forward = list(m$fw, d$ip),
                                     backward = list(m$bw, d$iff)),
                                function(z) {
    v <- z[[1]] / interval
    w <- d$area[z[[2]]]
    fin <- is.finite(v)
    q <- weighted_quantile(v[fin], w[fin], c(0.05, 0.25, 0.5, 0.75, 0.95))
    data.frame(p5 = q[1], p25 = q[2], p50 = q[3], p75 = q[4], p95 = q[5],
               share_zero = sum(w[v == 0]) / sum(w),
               share_no_analogue = sum(w[!fin]) / sum(w),
               n_cells = length(v))
  }))
  summ <- cbind(direction = rownames(summ), summ, stringsAsFactors = FALSE)
  rownames(summ) <- NULL
  summ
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
#' [climate_velocity()] on a logarithmic scale, as in Hamann et al. (2015).
#' By default (`style = "continuous"`) a continuous colour bar from blue
#' (slow) to red (fast), with cells that keep their climate (0) in light
#' grey and cells without an analogue in the extent in black, their numbers
#' in the caption; `style = "classes"` uses
#' logarithmic classes with the number and share of cells of each in the
#' legend. With real climate layers at a fine resolution the maps show the
#' structure of the landscape (slow on steep slopes, fast on plains, no
#' analogue on summits), as in the maps of Hamann et al.
#'
#' @param x A [climate_velocity()] result.
#' @param direction `"both"`, `"forward"` or `"backward"`.
#' @param style `"continuous"` or `"classes"`.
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
                                  style = c("continuous", "classes"),
                                  base_size = 11, file = NULL,
                                  width = 2400, height = 1600) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "climate_velocity")) {
    stop("`x` must come from climate_velocity().", call. = FALSE)
  }
  direction <- match.arg(direction)
  style <- match.arg(style)
  lay <- if (direction == "both") c("forward", "backward") else direction
  s <- x$settings
  labs <- c(forward = "Forward: how far today's climate moves",
            backward = "Backward: how far away it is today")
  velocity_map_plot(x$maps[[lay]], labs[lay], s$time_unit, s$lonlat,
                    base_size, title = "Climate velocity",
                    subtitle = paste0(
                      "Forward: to the nearest place with this climate in ",
                      "the future; backward: from the\nnearest place with ",
                      "this future climate today; distance / ", s$interval,
                      " ", s$time_unit, "s"),
                    zero = "0 (climate stays in place)",
                    none = "No analogue in the extent", style = style)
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
                              subtitle, zero, none,
                              style = c("continuous", "classes")) {
  style <- match.arg(style)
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
  long$layer <- factor(long$layer, names(r),
                       if (is.null(labels)) names(r) else labels)
  n_all <- sum(!is.na(long$v))
  pct <- function(k) {
    z <- 100 * k / max(n_all, 1)
    formatC(z, digits = if (z > 0 && z < 1) 1 else 0, format = "f")
  }
  # a tall map leaves narrow panels: wrap the headings and the subtitle
  e <- as.vector(terra::ext(r))
  shape <- (e[2] - e[1]) / (e[4] - e[3])
  if (lonlat) shape <- shape * cos(mean(e[3:4]) * pi / 180)
  narrow <- shape < 1
  if (narrow) {
    subtitle <- paste(strwrap(gsub("\n", " ", subtitle), 56),
                      collapse = "\n")
  }
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  base <- function(p) {
    p <- p + ggplot2::scale_x_continuous(breaks = function(l) pretty(l, 3)) +
      ggplot2::scale_y_continuous(breaks = function(l) pretty(l, 4)) +
      ggplot2::labs(x = if (lonlat) "Longitude" else "x (km)",
                    y = if (lonlat) "Latitude" else "y (km)", title = title,
                    subtitle = subtitle) +
      theme_enm(base_size, ink, muted) +
      ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                     panel.spacing = ggplot2::unit(1.5, "lines"))
    p <- p + border_layer(e, terra::crs(r), if (lonlat) 1 else 1000)
    p <- p + if (lonlat) ggplot2::coord_quickmap(expand = FALSE) else
      ggplot2::coord_equal(expand = FALSE)
    if (terra::nlyr(r) > 1) {
      p <- p + ggplot2::facet_wrap(
        ~layer, labeller = ggplot2::label_wrap_gen(if (narrow) 17 else 34))
    }
    p
  }
  if (style == "continuous") {
    fin <- is.finite(long$v)
    pos <- long$v[fin & long$v > 0]
    lo <- if (length(pos)) 10^floor(log10(stats::quantile(pos, 0.02,
                                                          names = FALSE)))
    else 0.01
    hi <- if (length(pos)) 10^ceiling(log10(stats::quantile(pos, 0.98,
                                                            names = FALSE)))
    else 10
    lo <- max(lo, 1e-3)
    hi <- max(hi, lo * 10)
    long$lv <- ifelse(fin & long$v > 0, log10(pmin(pmax(long$v, lo), hi)),
                      NA_real_)
    brk <- seq(log10(lo), log10(hi))
    labs <- format(10^brk, scientific = FALSE, drop0trailing = TRUE,
                   trim = TRUE)
    labs[1] <- paste0("< ", labs[1])
    labs[length(labs)] <- paste0("> ", labs[length(labs)])
    spectral <- c("#5e4fa2", "#3288bd", "#66c2a5", "#abdda4", "#e6f598",
                  "#ffffbf", "#fee08b", "#fdae61", "#f46d43", "#d53e4f",
                  "#9e0142")
    n_inf <- sum(is.infinite(long$v))
    n_zero <- sum(long$v %in% 0)
    cap <- paste0(if (n_zero) paste0("Light grey: ", zero, ", ", n_zero,
                                     " cells (", pct(n_zero), "%). ")
                  else "",
                  if (n_inf) paste0("Black: ", tolower(substring(none, 1, 1)),
                                    substring(none, 2), ", ", n_inf,
                                    " cells (", pct(n_inf), "%).") else "")
    p <- ggplot2::ggplot(long, ggplot2::aes(.data$x, .data$y)) +
      ggplot2::geom_raster(ggplot2::aes(fill = .data$lv), na.rm = TRUE)
    ux <- sort(unique(long$x))
    uy <- sort(unique(long$y))
    rx <- if (length(ux) > 1) min(diff(ux)) else 1
    ry <- if (length(uy) > 1) min(diff(uy)) else 1
    if (n_zero) {
      p <- p + ggplot2::geom_tile(data = long[long$v %in% 0, ],
                                  fill = "#d9d9d9", width = rx * 1.1,
                                  height = ry * 1.1, na.rm = TRUE)
    }
    if (n_inf) {
      p <- p + ggplot2::geom_tile(data = long[is.infinite(long$v), ],
                                  fill = "#252525", width = rx * 1.1,
                                  height = ry * 1.1, na.rm = TRUE)
    }
    p <- p + ggplot2::scale_fill_gradientn(
      colours = spectral, limits = log10(c(lo, hi)), breaks = brk,
      labels = labs, name = paste0("Velocity (km per ", unit, ")"),
      na.value = NA,
      guide = ggplot2::guide_colourbar(title.position = "top",
                                       barwidth = ggplot2::unit(14, "lines"),
                                       barheight = ggplot2::unit(0.6,
                                                                 "lines"))) +
      ggplot2::labs(caption = if (nzchar(cap)) cap else NULL)
    p <- base(p) + ggplot2::theme(legend.position = "bottom",
                                  plot.caption = ggplot2::element_text(
                                    colour = muted, hjust = 0))
    return(p)
  }
  brk <- c(0, 0.01, 0.1, 1, 10, 100, Inf)
  cls <- c("< 0.01", "0.01-0.1", "0.1-1", "1-10", "10-100", "> 100")
  k <- as.character(cut(long$v, brk, labels = cls, right = TRUE,
                        include.lowest = FALSE))
  k[long$v %in% 0] <- zero
  k[is.infinite(long$v)] <- none
  lev <- c(zero, cls, none)
  cnt <- table(factor(k, lev))
  lab <- paste0(lev, "  (n = ", as.numeric(cnt), ", ",
                vapply(as.numeric(cnt), pct, character(1)), "%)")
  keep <- cnt > 0
  long$k <- factor(k, lev[keep], lab[keep])
  pal <- stats::setNames(c("#c6dbef", "#ffffb2", "#fed976", "#feb24c",
                           "#fd8d3c", "#f03b20", "#bd0026", "#252525"), lev)
  p <- ggplot2::ggplot(long, ggplot2::aes(.data$x, .data$y,
                                          fill = .data$k)) +
    ggplot2::geom_raster(na.rm = TRUE) +
    ggplot2::scale_fill_manual(values = stats::setNames(pal[keep],
                                                        lab[keep]),
                               name = paste0("km per ", unit),
                               na.value = NA, na.translate = FALSE)
  base(p)
}

#' How much does climate velocity depend on the bins?
#'
#' **In plain words.** Climate velocity matches the climate of each cell
#' with cells of "the same" climate in the other period, and "the same"
#' means falling in the same bin. Narrow bins demand a close match, so the
#' nearest match lies further away and velocities rise; with several
#' variables, more cells also find no match at all. Wide bins accept loose
#' matches, and velocities fall until most cells match themselves (0).
#' Hamann et al. (2015, Fig. 2) showed this dependence and chose the bin
#' width as small as possible while avoiding the noise of excessive
#' precision, and, with several variables, balancing precision against the
#' share of cells without an analogue. `climate_velocity_sensitivity()`
#' recomputes [climate_velocity()] over a range of bins (or widths) from one
#' reading of the layers and draws the same picture.
#'
#' **Reading it.** Look for a range of bins over which the median velocity
#' changes slowly and the share of cells without an analogue stays small;
#' the printout marks the settings at which more than 10% of the area has
#' no analogue or more than half keeps its bin (both preENM defaults, not
#' from the literature). Report the bins used, and the velocities at the
#' neighbouring settings as their sensitivity.
#'
#' **Status and what to vary.** Established (Hamann et al. 2015, Fig. 2),
#' as a preENM sensitivity analysis (see [sensitivity_analyses]). Vary the
#' bins, the variables and `n_axes`.
#'
#' @inheritParams climate_velocity
#' @param bins Numbers of bins over the first variable or axis to try.
#' @param width Optional bin widths to try instead of `bins` (one width per
#'   setting, used on every axis).
#' @return A list of class `climate_velocity_sensitivity`: `table` (one row
#'   per setting and direction: bins, width, the 25th, 50th and 75th
#'   percentiles of the velocity, and the shares of the area with velocity
#'   0 and without an analogue) and `settings`. See
#'   [plot_climate_velocity_sensitivity()].
#' @references Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C.,
#'   Nielsen, S.E. (2015) Velocity of climate change algorithms for guiding
#'   conservation and management. *Global Change Biology* 21, 997-1004.
#'   \doi{10.1111/gcb.12736}
#' @seealso [climate_velocity()]
#' @export
#' @examples
#' r0 <- terra::rast(nrows = 60, ncols = 30, xmin = 0, xmax = 3e5,
#'                   ymin = 0, ymax = 6e5, crs = "EPSG:32633")
#' now <- terra::init(r0, "y") / 1e5 + terra::init(r0, "x") / 3e5
#' names(now) <- "temp"
#' s <- climate_velocity_sensitivity(now, now + 1, interval = 50,
#'                                   bins = c(5, 10, 20, 40, 80))
#' s
#' plot_climate_velocity_sensitivity(s)
climate_velocity_sensitivity <- function(present, future, interval,
                                         bins = c(10, 25, 50, 100, 200, 400),
                                         width = NULL, pca = NULL,
                                         n_axes = 2, n_sample = 2e5,
                                         time_unit = "year") {
  cv_check_interval(interval)
  d <- cv_prepare(present, future, pca, n_axes, n_sample)
  if (!is.null(width)) {
    if (!is.numeric(width) || any(width <= 0)) {
      stop("`width` must be positive numbers.", call. = FALSE)
    }
    widths <- sort(width, decreasing = TRUE)
  } else {
    if (!is.numeric(bins) || any(bins < 1)) {
      stop("`bins` must be numbers of at least 1.", call. = FALSE)
    }
    widths <- d$pool_rng[1] / sort(bins)
  }
  rows <- lapply(widths, function(w) {
    wv <- if (d$pca || ncol(d$SP) == 1) rep(w, ncol(d$SP)) else
      d$pool_rng / (d$pool_rng[1] / w)
    sm <- cv_summary(d, cv_match(d, wv), interval)
    data.frame(bins = d$pool_rng[1] / w, width = w, sm[c(
      "direction", "p25", "p50", "p75", "share_zero",
      "share_no_analogue")], stringsAsFactors = FALSE, row.names = NULL)
  })
  tab <- do.call(rbind, rows)
  rownames(tab) <- NULL
  structure(list(table = tab,
                 settings = list(variables = d$vars, interval = interval,
                                 time_unit = time_unit, pca = d$pca,
                                 n_axes = ncol(d$SP),
                                 by_width = !is.null(width),
                                 n_cells = length(d$cells),
                                 spacing_km = d$spacing)),
            class = "climate_velocity_sensitivity")
}

#' @export
print.climate_velocity_sensitivity <- function(x, digits = 2, ...) {
  t <- x$table
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  f <- function(z) formatC(z, digits = digits, format = "f")
  fw <- t[t$direction == "forward", ]
  fw <- fw[order(fw$bins), ]
  lab <- function(z) paste0(round(z$bins), " bins (width ",
                            signif(z$width, 3), ")")
  cat("Climate velocity at ", nrow(fw), " bin settings, ", s$interval, " ",
      s$time_unit, "s\n\nIN SHORT\n", sep = "")
  say(paste0("The median forward velocity ranges from ", f(min(fw$p50)),
             " to ", f(max(fw$p50)), " km per ", s$time_unit, " over ",
             lab(fw[1, ]), " to ", lab(fw[nrow(fw), ]), "; finer bins ",
             "give larger velocities."))
  many <- fw[fw$share_no_analogue > 0.1, ]
  if (nrow(many)) {
    say(paste0("More than 10% of the area has no analogue from ",
               lab(many[1, ]), " on: velocities there describe a shrinking ",
               "share of the map."))
  }
  flat <- fw[fw$share_zero > 0.5, ]
  if (nrow(flat)) {
    say(paste0("More than half of the area keeps its bin up to ",
               lab(flat[nrow(flat), ]), ": the bins are too wide to show ",
               "the change."))
  }
  ok <- fw[fw$share_no_analogue <= 0.1 & fw$share_zero <= 0.5, ]
  if (nrow(ok) >= 2) {
    say(paste0("Between ", lab(ok[1, ]), " and ", lab(ok[nrow(ok), ]),
               " neither happens; within that range the median changes from ",
               f(min(ok$p50)), " to ", f(max(ok$p50)), " km per ",
               s$time_unit, ". Choose there, and report the neighbouring ",
               "settings as the sensitivity."))
  } else {
    say(paste0("No setting avoids both a large share without analogue and ",
               "a large share that keeps its bin; consider fewer variables, ",
               "fewer axes or a larger extent."))
  }
  cat("\n")
  say("Thresholds of 10% without analogue and half the area unchanged are preENM defaults, not from the literature. Hamann et al. (2015, Fig. 2) show the same dependence.")
  sensitivity_footer("the bin width of the climate match")
  invisible(x)
}

#' Plot the sensitivity of climate velocity to the bins
#'
#' The median forward and backward velocity with the band between the 25th
#' and 75th percentiles (as Fig. 2 of Hamann et al. 2015), and the shares
#' of the area without an analogue and with velocity 0, against the number
#' of bins (or the bin width).
#'
#' @param x A [climate_velocity_sensitivity()] result.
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
#' now <- terra::init(r0, "y") / 1e5 + terra::init(r0, "x") / 3e5
#' names(now) <- "temp"
#' s <- climate_velocity_sensitivity(now, now + 1, interval = 50,
#'                                   bins = c(5, 10, 20, 40, 80))
#' plot_climate_velocity_sensitivity(s)
plot_climate_velocity_sensitivity <- function(x, base_size = 11, file = NULL,
                                              width = 2400, height = 1300) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "climate_velocity_sensitivity")) {
    stop("`x` must come from climate_velocity_sensitivity().",
         call. = FALSE)
  }
  t <- x$table
  s <- x$settings
  xv <- if (s$by_width) "width" else "bins"
  xl <- if (s$by_width) "Bin width" else
    paste0("Number of bins over the first ", if (s$pca) "axis" else
      "variable")
  vel_lab <- paste0("Velocity (km per ", s$time_unit, ")")
  sh_lab <- "Share of the area (%)"
  t$direction <- factor(t$direction, c("forward", "backward"),
                        c("Forward", "Backward"))
  v <- data.frame(x = t[[xv]], direction = t$direction, panel = vel_lab,
                  y = t$p50, lo = t$p25, hi = t$p75)
  sh <- rbind(
    data.frame(x = t[[xv]], direction = t$direction, panel = sh_lab,
               what = "Without an analogue", y = 100 * t$share_no_analogue),
    data.frame(x = t[[xv]], direction = t$direction, panel = sh_lab,
               what = "Velocity 0 (keeps its bin)",
               y = 100 * t$share_zero))
  v$panel <- factor(v$panel, c(vel_lab, sh_lab))
  sh$panel <- factor(sh$panel, c(vel_lab, sh_lab))
  pal <- c(Forward = "#1b9e77", Backward = "#7570b3")
  ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = v, ggplot2::aes(.data$x, ymin = .data$lo,
                                                ymax = .data$hi,
                                                fill = .data$direction),
                         alpha = 0.2, na.rm = TRUE) +
    ggplot2::geom_line(data = v, ggplot2::aes(.data$x, .data$y,
                                              colour = .data$direction),
                       linewidth = 0.7, na.rm = TRUE) +
    ggplot2::geom_point(data = v, ggplot2::aes(.data$x, .data$y,
                                               colour = .data$direction),
                        size = 1.8, na.rm = TRUE) +
    ggplot2::geom_line(data = sh, ggplot2::aes(.data$x, .data$y,
                                               colour = .data$direction,
                                               linetype = .data$what),
                       linewidth = 0.7) +
    ggplot2::geom_point(data = sh, ggplot2::aes(.data$x, .data$y,
                                                colour = .data$direction),
                        size = 1.4) +
    ggplot2::facet_wrap(~panel, scales = "free_y") +
    ggplot2::scale_colour_manual(values = pal, name = NULL) +
    ggplot2::scale_fill_manual(values = pal, guide = "none") +
    ggplot2::scale_linetype_manual(values = c("solid", "22"), name = NULL) +
    ggplot2::labs(x = xl, y = NULL,
                  title = "Climate velocity and the width of the climate match",
                  subtitle = paste0("Left: median, band between the 25th and ",
                                    "75th percentiles; right: shares of ",
                                    "the area")) +
    theme_enm(base_size, "#3a3a38", "#8a8a86") +
    ggplot2::theme(legend.position = "bottom")
}
