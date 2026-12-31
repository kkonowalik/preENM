# Velocity of continuous suitability, without a threshold ------------------------------

#' Suitability velocity: maps of velocity from continuous predictions
#'
#' **In plain words.** For each place, how far away will equally good
#' conditions be? A cell with suitability 0.7 today may hold only 0.4 in
#' 2070; the nearest cell that will offer at least 0.7 then may lie 80 km
#' away, so over 50 years its suitability moves at 1.6 km per year. Maps of
#' this velocity show where a population would have to move far to keep
#' its conditions (high values) and where it can stay (0), without
#' choosing a threshold that turns the prediction into suitable and
#' unsuitable. The backward map asks the reverse: how far colonists from
#' equally suitable places would have to come to a cell.
#'
#' **Forward and backward, in plain words** (terms of Hamann et al. 2015
#' and Carroll et al. 2015). *Forward* starts from today: for the conditions
#' a place offers now, how far away will equally good conditions be later?
#' High values mark places whose suitability is lost locally, where
#' populations would have to move far. *Backward* starts from the future:
#' for the conditions a place will offer, how far away were equally good
#' conditions earlier? High values mark newly suitable places that are far
#' from where the species could live before, so colonists would have to
#' come far. Forward is about losing suitable conditions; backward about
#' gaining them.
#'
#' [biotic_velocity()] maps velocities from binary maps: the distance to
#' the nearest cell suitable in the other period. `suitability_velocity()`
#' does the same for continuous predictions, without choosing a threshold,
#' by one of two methods.
#'
#' **`"levels"` (default): at least as suitable.** The forward velocity of
#' a cell with suitability *s* in the earlier period is the distance to the
#' nearest cell whose suitability in the later period is at least *s*,
#' divided by the interval: how far the cell's present suitability moves.
#' The backward velocity of a cell with suitability *s* in the later period
#' is the distance to the nearest cell at least as suitable in the earlier
#' period: how far colonists from equally suitable places would have to
#' come. A cell whose own suitability does not fall gets 0; a cell more
#' suitable than any cell of the other period gets `Inf`. This is the
#' binary velocity of Carroll et al. (2015) computed at every threshold at
#' once, each cell at its own value: no rule has to be chosen. Cells of
#' low suitability get small velocities, since many cells are at least as
#' suitable; the summaries are therefore weighted by suitability (times
#' cell area), so that they describe the velocity of the suitable part of
#' the map. A preENM method.
#'
#' **Levels.** The search is run for a set of suitability levels: a cell is
#' matched to cells at least as suitable as the level just below its own
#' value, so distances are slightly underestimated, and they increase
#' towards the exact value as levels are added. Unlike the two-sided bins of
#' climate velocity ([climate_velocity()]), finer levels therefore do not
#' add noise; they only converge. With `levels = "auto"`, the data decide:
#' the levels are quantiles of the positive suitabilities (so each holds
#' the same number of cells), their number is doubled from 8 until the
#' weighted median and 90th percentile of the forward velocity change by
#' less than `tol` (relative; 2% by default) in two steps in a row, up to
#' `max_levels`; the path is returned (`convergence`). The tolerance is a
#' preENM default, not from the literature. A number gives that many
#' levels.
#'
#' **`"gradient"`: bioclimatic velocity.** The temporal change of
#' suitability divided by its spatial gradient, the velocity of climate
#' change of Loarie et al. (2009) applied to suitability as by Serra-Diaz
#' et al. (2014): the speed at which the iso-lines of suitability move. The
#' spatial gradient is that of the mean of the two maps (Horn's method,
#' via [terra::terrain()]); cells without gradient get `Inf`. The
#' method is local: it tends to infinity where suitability is flat (large
#' unsuitable or uniformly suitable areas), and it does not see that the
#' suitability of a summit can vanish with nowhere to go, which the
#' distance-based `"levels"` method does (Hamann et al. 2015). It is given
#' for comparison with studies that used it.
#'
#' **Limits.** Both are properties of two maps, not dispersal predictions.
#' Distances are straight lines within the extent, ignoring barriers, and
#' matches beyond the extent are not seen. The result depends on the scale
#' of the predictions (relative suitability from different algorithms or
#' outputs is not comparable) and on the resolution: values are read at a
#' regular grid of at most `n_sample` cells, the same in both periods, and
#' the smallest non-zero velocity is one sampled cell divided by the
#' interval. For the gradient method on longitude/latitude rasters, terra
#' measures the gradient with its own distance per degree, which can
#' differ from the great-circle distance by about 1%.
#'
#' **Status and what to vary.** `"levels"`: a preENM method, the
#' threshold-free generalisation of the analog velocity of Carroll et al.
#' (2015). `"gradient"`: established (Loarie et al. 2009; Serra-Diaz et al.
#' 2014). Compare the two methods, and `"levels"` with the binary
#' velocities of [biotic_velocity()] under a threshold; vary `tol` or the
#' number of levels and the resolution.
#'
#' @param x Continuous prediction rasters ([terra::SpatRaster] or file
#'   paths), one layer per period, in the order of `times`.
#' @param times The time of each layer, increasing. The periods are named
#'   by the layer names, or by `times` when the layers are unnamed or share
#'   a name.
#' @param method `"levels"` (default) or `"gradient"`.
#' @param levels For `"levels"`: `"auto"` (default) or a number of levels.
#' @param tol For `levels = "auto"`: the relative change of the weighted
#'   median and 90th percentile below which more levels are not added.
#' @param max_levels For `levels = "auto"`: the largest number of levels.
#' @param n_sample Maximum number of cells read (a regular grid).
#' @param time_unit Name of the unit of `times`, for the printout.
#' @param rescale Bring the predictions to the 0-1 scale, with one scale for
#'   all periods (`TRUE`, `FALSE` or the scale as a number, e.g. 1000); see
#'   *Prediction scales* in [extract_predictions()].
#' @param filename Optional GeoTIFF for the maps.
#' @param overwrite Overwrite `filename`.
#' @return A list of class `suitability_velocity`: `maps` (a
#'   [terra::SpatRaster]: for `"levels"` layers `forward_<from>-<to>` and
#'   `backward_<from>-<to>`, for `"gradient"` layers `gradient_<from>-<to>`,
#'   in km per unit of time), `summary` (per pair of periods and layer: the
#'   5th, 25th, 50th, 75th and 95th percentiles of the finite velocities
#'   weighted by suitability times cell area, the weighted shares with
#'   velocity 0 and `Inf`, and the number of levels), `convergence` (for
#'   `levels = "auto"`: the medians and 90th percentiles at each number of
#'   levels tried) and `settings`. See [plot_suitability_velocity()].
#' @references Carroll, C., Lawler, J.J., Roberts, D.R., Hamann, A. (2015)
#'   Biotic and climatic velocity identify contrasting areas of
#'   vulnerability to climate change. *PLoS ONE* 10, e0140486.
#'   \doi{10.1371/journal.pone.0140486}
#'
#'   Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C., Nielsen, S.E.
#'   (2015) Velocity of climate change algorithms for guiding conservation
#'   and management. *Global Change Biology* 21, 997-1004.
#'   \doi{10.1111/gcb.12736}
#'
#'   Loarie, S.R., Duffy, P.B., Hamilton, H., Asner, G.P., Field, C.B.,
#'   Ackerly, D.D. (2009) The velocity of climate change. *Nature* 462,
#'   1052-1055. \doi{10.1038/nature08649}
#'
#'   Serra-Diaz, J.M., Franklin, J., Ninyerola, M., Davis, F.W.,
#'   Syphard, A.D., Regan, H.M., Ikegami, M. (2014) Bioclimatic velocity:
#'   the pace of species exposure to climate change. *Diversity and
#'   Distributions* 20, 169-180. \doi{10.1111/ddi.12131}
#' @seealso [biotic_velocity()] for binary maps and the centroid and
#'   margins, [climate_velocity()] for the climate itself.
#' @export
#' @examples
#' # a cone of suitability that moves 40 km north in 20 years
#' r0 <- terra::rast(nrows = 60, ncols = 40, xmin = 0, xmax = 4e5,
#'                   ymin = 0, ymax = 6e5, crs = "EPSG:32633")
#' cone <- function(row) {
#'   rc <- terra::rowColFromCell(r0, seq_len(terra::ncell(r0)))
#'   r <- terra::init(r0, 0)
#'   terra::values(r) <- pmax(0, 1 - sqrt((rc[, 1] - row)^2 +
#'                                         (rc[, 2] - 20)^2) / 10)
#'   r
#' }
#' sv <- suitability_velocity(c(cone(35), cone(31)), times = c(2000, 2020))
#' sv
#' plot_suitability_velocity(sv)
suitability_velocity <- function(x, times, method = c("levels", "gradient"),
                                 levels = "auto", tol = 0.02,
                                 max_levels = 256, n_sample = 1e6,
                                 time_unit = "year", rescale = TRUE,
                                 filename = "", overwrite = FALSE) {
  method <- match.arg(method)
  r <- as_grid(x)
  np <- terra::nlyr(r)
  if (np < 2) stop("`x` needs at least two layers (periods).", call. = FALSE)
  if (!is.numeric(times) || length(times) != np || anyNA(times)) {
    stop("`times` must give a number for each of the ", np, " layers.",
         call. = FALSE)
  }
  if (any(diff(times) <= 0)) {
    stop("`times` must increase, in the order of the layers.", call. = FALSE)
  }
  auto <- identical(levels, "auto")
  if (!auto && (!is.numeric(levels) || length(levels) != 1 ||
                levels < 1)) {
    stop("`levels` must be \"auto\" or a number of at least 1.",
         call. = FALSE)
  }
  per <- names(r)
  if (all(grepl("^lyr", per)) || anyDuplicated(per)) {
    per <- format(times, trim = TRUE)
  }
  per <- make.unique(per)
  r <- velocity_crs(r)
  lonlat <- isTRUE(terra::is.lonlat(r))
  km_per_unit <- NA_real_
  if (!lonlat) km_per_unit <- unit_m(r) / 1000
  grid <- regular_cells(r, n_sample)
  step <- attr(grid, "step")
  cells <- as.vector(grid)
  V <- as.matrix(terra::extract(r, cells))
  keep <- rowSums(!is.na(V)) > 0
  cells <- cells[keep]
  V <- V[keep, , drop = FALSE]
  if (!length(cells)) stop("The rasters have no values.", call. = FALSE)
  if (any(V < 0, na.rm = TRUE)) {
    stop("`x` has negative values; give probability-like predictions.",
         call. = FALSE)
  }
  colnames(V) <- per
  h <- harmonise_scales(stats::setNames(as.data.frame(V), per), rescale,
                        "predictions", group = "all",
                        ranges = layer_ranges(r))
  divisor <- unname(h$divisor[per])
  V <- sweep(V, 2, divisor, "/")
  xy <- terra::xyFromCell(r, cells)
  coord <- if (lonlat) xy else xy * km_per_unit
  pts <- nn_points(coord, lonlat)
  area <- if (lonlat) cos(xy[, 2] * pi / 180) else rep(1, nrow(xy))
  spacing <- if (lonlat) {
    step * terra::res(r)[2] * pi / 180 * earth_radius_km()
  } else step * mean(terra::res(r)) * km_per_unit

  pairs <- cbind(seq_len(np - 1), seq_len(np - 1) + 1)
  if (np > 2) pairs <- rbind(pairs, c(1, np))
  lay <- list()
  rows <- list()
  conv <- list()
  for (k in seq_len(nrow(pairs))) {
    a <- pairs[k, 1]
    b <- pairs[k, 2]
    dt <- times[b] - times[a]
    tag <- paste0(per[a], "-", per[b])
    sa <- V[, a]
    sb <- V[, b]
    if (method == "levels") {
      run <- function(K) {
        list(fw = level_match(pts, sa, sb, K, lonlat) / dt,
             bw = level_match(pts, sb, sa, K, lonlat) / dt)
      }
      wa <- ifelse(is.na(sa), 0, sa) * area
      wb <- ifelse(is.na(sb), 0, sb) * area
      if (auto) {
        n_pos <- length(unique(c(sa[sa > 0], sb[sb > 0])))
        K <- min(8, max(1, n_pos))
        res <- run(K)
        path <- list()
        # two steps in a row: with few levels the median can be 0 twice only
        # because every cell stays within its level
        stable <- 0
        repeat {
          q <- velocity_quantiles(res$fw, wa, c(0.5, 0.9))
          path[[length(path) + 1]] <- data.frame(pair = tag, levels = K,
                                                 median = q[1], p90 = q[2])
          if (K >= min(max_levels, n_pos)) break
          K2 <- min(2 * K, max_levels, n_pos)
          res2 <- run(K2)
          q2 <- velocity_quantiles(res2$fw, wa, c(0.5, 0.9))
          rel <- abs(q2 - q) / pmax(abs(q2), spacing / dt)
          K <- K2
          res <- res2
          stable <- if (all(rel[is.finite(rel)] < tol)) stable + 1 else 0
          if (stable >= 2) {
            path[[length(path) + 1]] <- data.frame(pair = tag, levels = K,
                                                   median = q2[1],
                                                   p90 = q2[2])
            break
          }
        }
        conv[[length(conv) + 1]] <- do.call(rbind, path)
      } else {
        K <- levels
        res <- run(K)
      }
      lay[[paste0("forward_", tag)]] <- res$fw
      lay[[paste0("backward_", tag)]] <- res$bw
      rows[[length(rows) + 1]] <- velocity_summary(res$fw, wa, tag,
                                                   "forward", K)
      rows[[length(rows) + 1]] <- velocity_summary(res$bw, wb, tag,
                                                   "backward", K)
    } else {
      ga <- sample_raster(r, cells, grid, list(m = (sa + sb) / 2))
      sl <- terra::terrain(ga, v = "slope", unit = "radians")
      oc <- sample_index(r, cells, grid)
      # gradient per km: terra measures run in metres on the sphere and
      # in map units otherwise
      g <- tan(terra::values(sl)[oc, 1])
      g <- if (lonlat) g * 1000 else g / km_per_unit
      v <- abs(sb - sa) / dt / g
      v[!is.na(g) & g <= 1e-12 & !is.na(sa) & !is.na(sb) & sb != sa] <- Inf
      v[!is.na(sa) & !is.na(sb) & sb == sa] <- 0
      lay[[paste0("gradient_", tag)]] <- v
      w <- (ifelse(is.na(sa), 0, sa) + ifelse(is.na(sb), 0, sb)) / 2 * area
      rows[[length(rows) + 1]] <- velocity_summary(v, w, tag, "gradient",
                                                   NA_integer_)
    }
  }
  maps <- sample_raster(r, cells, grid, lay)
  if (nzchar(filename)) {
    maps <- terra::writeRaster(maps, filename, overwrite = overwrite)
  }
  summ <- do.call(rbind, rows)
  rownames(summ) <- NULL
  structure(list(
    maps = maps, summary = summ,
    convergence = if (length(conv)) do.call(rbind, conv) else NULL,
    settings = list(method = method, periods = per, times = times,
                    time_unit = time_unit, auto = auto, tol = tol,
                    max_levels = max_levels, n_cells = length(cells),
                    spacing_km = spacing, lonlat = lonlat,
                    divisor = divisor)),
    class = "suitability_velocity")
}

# Distance (km) from each cell to the nearest cell whose suitability in
# `to` is at least the level just below the cell's suitability in `from`
# (internal); levels are K quantiles of the positive suitabilities
level_match <- function(pts, from, to, K, lonlat) {
  out <- rep(NA_real_, length(from))
  ok <- !is.na(from)
  pos <- c(from[ok & from > 0], to[!is.na(to) & to > 0])
  out[ok] <- 0
  if (!length(pos)) return(out)
  q <- unique(stats::quantile(pos, probs = (seq_len(K) - 1) / K,
                              names = FALSE, type = 1))
  lev <- findInterval(from, q)
  lev[!ok] <- 0
  for (k in sort(unique(lev[lev > 0]))) {
    src <- which(lev == k)
    tgt <- which(!is.na(to) & to >= q[k])
    out[src] <- nearest_match(pts, src, tgt, lonlat)
  }
  out
}

# Weighted quantiles of the finite velocities (internal)
velocity_quantiles <- function(v, w, p) {
  f <- is.finite(v) & !is.na(w) & w > 0
  weighted_quantile(v[f], w[f], p)
}

# One summary row (internal)
velocity_summary <- function(v, w, pair, layer, K) {
  w[is.na(w)] <- 0
  q <- velocity_quantiles(v, w, c(0.05, 0.25, 0.5, 0.75, 0.95))
  tot <- sum(w[!is.na(v)])
  data.frame(pair = pair, layer = layer, p5 = q[1], p25 = q[2], p50 = q[3],
             p75 = q[4], p95 = q[5],
             share_zero = if (tot > 0) sum(w[v %in% 0]) / tot else NA_real_,
             share_inf = if (tot > 0) sum(w[is.infinite(v)]) / tot else
               NA_real_,
             levels = K, stringsAsFactors = FALSE)
}

# Index of the sampled cells in the raster of sample_raster() (internal)
sample_index <- function(r, cells, grid) {
  step <- attr(grid, "step")
  first <- attr(grid, "first")
  d <- attr(grid, "dim_out")
  rc <- terra::rowColFromCell(r, cells)
  ((rc[, 1] - first) / step) * d[2] + (rc[, 2] - first) / step + 1
}

#' @export
print.suitability_velocity <- function(x, digits = 2, ...) {
  s <- x$settings
  sm <- x$summary
  u <- s$time_unit
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  f <- function(z) formatC(z, digits = digits, format = "f")
  pc <- function(z) paste0(formatC(100 * z, digits = if (z > 0 && z < 0.01)
    1 else 0, format = "f"), "%")
  cat("Suitability velocity (", if (s$method == "levels")
    "at least as suitable" else "gradient", "): ", length(s$periods),
    " periods (", paste(s$periods, collapse = ", "), ")\n\nIN SHORT\n",
    sep = "")
  for (pr in unique(sm$pair)) {
    z <- sm[sm$pair == pr, ]
    if (s$method == "levels") {
      fw <- z[z$layer == "forward", ]
      bw <- z[z$layer == "backward", ]
      say(paste0(pr, ": the suitability of the cells moves with weighted ",
                 "median ", f(fw$p50), " km per ", u, " (95th percentile ",
                 f(fw$p95), "); ", pc(fw$share_zero), " keep or gain ",
                 "suitability in place, and ", pc(fw$share_inf), " have no ",
                 "cell as suitable later in the extent. Backward: median ",
                 f(bw$p50), " km per ", u, ", ", pc(bw$share_inf),
                 " more suitable than any earlier cell. ", fw$levels,
                 " levels."))
    } else {
      say(paste0(pr, ": the iso-lines of suitability move with weighted ",
                 "median ", f(z$p50), " km per ", u, " (95th percentile ",
                 f(z$p95), "); ", pc(z$share_inf), " of the weight lies ",
                 "where suitability changes but is flat in space (infinite ",
                 "velocity)."))
    }
  }
  if (s$method == "levels" && s$auto && !is.null(x$convergence)) {
    cv <- x$convergence
    last <- cv[!duplicated(cv$pair, fromLast = TRUE), ]
    hit <- any(last$levels >= s$max_levels)
    say(paste0("The number of levels was chosen by convergence: doubled ",
               "from 8 until the weighted median and 90th percentile ",
               "changed by less than ", 100 * s$tol, "% twice in a row (preENM ",
               "default, ",
               "not from the literature)", if (hit)
                 paste0("; the maximum (", s$max_levels, ") was reached ",
                        "before convergence for some pairs, so raise ",
                        "`max_levels`") else "", "."))
  }
  if (s$method == "gradient" && max(sm$share_inf, na.rm = TRUE) > 0.1) {
    say(paste0("Warning: more than 10% of the weight has infinite velocity ",
               "(flat suitability; preENM default, not from the ",
               "literature). The gradient method is unstable there; ",
               "compare with method = \"levels\"."))
  }
  cat("\n")
  say(paste0("A geometric property of the maps, not a dispersal ",
             "prediction; straight-line distances within the extent. ",
             "Summaries are weighted by suitability, so they describe the ",
             "suitable part of the map. Read from ", s$n_cells,
             " cells, spaced ", f(s$spacing_km), " km."))
  invisible(x)
}

#' Plot suitability velocity maps
#'
#' `type = "map"`: the maps of [suitability_velocity()], as
#' [plot_climate_velocity()] (see `style`). `type = "convergence"`: for
#' `levels = "auto"`, the weighted median and 90th percentile of the forward
#' velocity against the number of levels tried: coarse levels underestimate,
#' and the curve flattens as the answer converges (the counterpart of the
#' bin-width sensitivity of Hamann et al. 2015, Fig. 2).
#'
#' @param x A [suitability_velocity()] result.
#' @param type `"map"` or `"convergence"`.
#' @param layers The layers of `x$maps` to draw (default: all).
#' @param style `"continuous"` (default): a continuous colour bar on a
#'   logarithmic scale, as in the maps of Hamann et al. (2015), with cells
#'   without a match in black; `"classes"`: logarithmic classes with the
#'   number and share of cells of each in the legend.
#' @param base_size Base font size.
#' @param file Optional file path(s) to save the figure; the format follows
#'   the extension, and a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (at 300 pixels
#'   per inch).
#' @return A ggplot object.
#' @references Serra-Diaz, J.M., Franklin, J., Ninyerola, M., Davis, F.W.,
#'   Syphard, A.D., Regan, H.M., Ikegami, M. (2014) Bioclimatic velocity:
#'   the pace of species exposure to climate change. *Diversity and
#'   Distributions* 20, 169-180. \doi{10.1111/ddi.12131}
#' @export
#' @examples
#' r0 <- terra::rast(nrows = 40, ncols = 30, xmin = 0, xmax = 3e5,
#'                   ymin = 0, ymax = 4e5, crs = "EPSG:32633")
#' a <- terra::init(r0, "y") / 4e5
#' sv <- suitability_velocity(c(a, a * 0.9), times = c(0, 50))
#' plot_suitability_velocity(sv)
plot_suitability_velocity <- function(x, type = c("map", "convergence"),
                                      layers = NULL, style = c("continuous",
                                                               "classes"),
                                      base_size = 11, file = NULL,
                                      width = 2400, height = 1500) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "suitability_velocity")) {
    stop("`x` must come from suitability_velocity().", call. = FALSE)
  }
  type <- match.arg(type)
  style <- match.arg(style)
  if (type == "convergence") {
    cv <- x$convergence
    if (is.null(cv)) {
      stop("No convergence path: use method = \"levels\" with ",
           "levels = \"auto\".", call. = FALSE)
    }
    d <- rbind(data.frame(pair = cv$pair, levels = cv$levels,
                          what = "Weighted median", value = cv$median),
               data.frame(pair = cv$pair, levels = cv$levels,
                          what = "Weighted 90th percentile", value = cv$p90))
    d$what <- factor(d$what, c("Weighted median", "Weighted 90th percentile"))
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$levels, .data$value,
                                         colour = .data$what)) +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::geom_point(size = 1.8) +
      ggplot2::scale_x_continuous(trans = "log2") +
      ggplot2::scale_colour_manual(values = c("#1b9e77", "#d95f02"),
                                   name = NULL) +
      ggplot2::labs(x = "Number of suitability levels (log scale)",
                    y = paste0("Forward velocity (km per ",
                               x$settings$time_unit, ")"),
                    title = "Suitability velocity as levels are added",
                    subtitle = paste0("Coarse levels underestimate; the ",
                                      "search stopped when both changed by ",
                                      "less than ", 100 * x$settings$tol,
                                      "%")) +
      theme_enm(base_size, "#3a3a38", "#8a8a86")
    if (length(unique(d$pair)) > 1) p <- p + ggplot2::facet_wrap(~pair)
    return(p)
  }
  ln <- names(x$maps)
  if (!is.null(layers)) {
    bad <- setdiff(layers, ln)
    if (length(bad)) stop("Unknown layer: ", paste(bad, collapse = ", "),
                          call. = FALSE)
    ln <- layers
  }
  s <- x$settings
  lab <- ifelse(grepl("^forward_", ln),
                paste0(sub("^forward_", "Forward ", ln),
                       ": how far it moves"),
                ifelse(grepl("^backward_", ln),
                       paste0(sub("^backward_", "Backward ", ln),
                              ": how far away it was"),
                       sub("^gradient_", "", ln)))
  lev <- s$method == "levels"
  velocity_map_plot(
    x$maps[[ln]], lab, s$time_unit, s$lonlat, base_size,
    title = "Suitability velocity",
    subtitle = if (lev) paste0("Forward: to the nearest cell at least as ",
                               "suitable later; backward: from the nearest\n",
                               "cell at least as suitable earlier") else
      "Temporal change of suitability / its spatial gradient",
    zero = if (lev) "0 (as suitable in place)" else "0 (no change)",
    none = if (lev) "No cell as suitable in the extent" else
      "Flat suitability (infinite)", style = style)
}
