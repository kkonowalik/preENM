# Biotic velocity of predicted distributions -------------------------------------------

#' Biotic velocity: how fast and in which direction a predicted distribution
#' moves
#'
#' **In plain words.** A model predicts the range of a species today and
#' in 2070; the 2070 map lies further north. How fast must the range move,
#' and in which direction? `biotic_velocity()` answers in km per year: how
#' far the centre of the range moves, and, since the two edges of a range
#' often move differently (the northern edge may advance fast while the
#' southern edge barely retreats), how fast each edge moves; with an
#' elevation model, how fast the range climbs. With maps (`maps = TRUE`)
#' it also says, cell by cell, how far the nearest suitable cell of the
#' other period lies. These are properties of the two maps, telling how
#' fast the species would have to move to keep up, not how fast it can.
#'
#' Given prediction rasters for two or more periods and the times they
#' represent, `biotic_velocity()` measures how fast, and in which
#' direction, the predicted distribution moves between consecutive periods:
#' its centroid, its two margins and, with a digital elevation model, its
#' elevation. No model is fitted: the input is the prediction rasters of
#' any software, as in [range_metrics()], which summarises the same rasters
#' as areas and Red List metrics, period by period.
#'
#' **What is measured** (per pair of consecutive periods, and from the
#' first to the last when there are more than two):
#' * the *centroid*: the weighted mean position of the distribution, its
#'   displacement in km per unit of time and its bearing (degrees clockwise
#'   from north), and the north-south and east-west components;
#' * the two *margins* along `axis` (by default the southern and northern
#'   margins): the coordinate at which the cumulative weight of the cells,
#'   ordered from south to north, reaches `margins[1]` and `margins[2]`
#'   (5% and 95% by default). Their velocities are signed (positive =
#'   northward, or eastward) and reported separately, since the leading and
#'   trailing margins often differ in speed and even in sign (Ordonez &
#'   Williams 2013, for the northern and southern boundaries of the core
#'   distributions of trees since the last glaciation; Lenoir & Svenning
#'   2015);
#' * with `elevation`, the weighted mean elevation and the lower and upper
#'   elevational margins (the same quantiles of elevation), in elevation
#'   units (usually m) per unit of time; positive = upslope;
#' * with binary weighting and `analog = TRUE`, the cell-by-cell *analog*
#'   velocities of Carroll et al. (2015), who applied the distance-based
#'   climate-velocity algorithm of Hamann et al. (2015) to predicted
#'   ranges: the forward velocity of a cell suitable in the earlier period
#'   is the distance to the nearest cell suitable in the later one (0 if it
#'   stays suitable), divided by the interval; the backward velocity of a
#'   cell suitable in the later period is the distance to the nearest cell
#'   suitable in the earlier one. They are summarised by their median and
#'   95th percentile over cells, weighted by cell area. Forward velocity
#'   speaks to how far populations must move to stay in suitable
#'   conditions, backward velocity to how far colonists must come from.
#'   A forward velocity is infinite when nothing is suitable in the later
#'   period. With `maps = TRUE` the two are also returned as maps, one
#'   value per cell, as in the maps of Carroll et al. (2015); they are
#'   straight-line distances, ignoring barriers. For continuous
#'   predictions without a threshold, see [suitability_velocity()]; for the
#'   velocity of the climate itself, [climate_velocity()].
#'
#' **Forward and backward, in plain words** (terms of Hamann et al. 2015
#' and Carroll et al. 2015). *Forward* starts from the range of today: from
#' each cell suitable now, how far is the nearest cell suitable later? It
#' is 0 where the cell stays suitable and large where the range is lost
#' locally and populations would have to move far. *Backward* starts from
#' the range of the future: to each cell suitable later, how far is the
#' nearest cell suitable now? It is large in new parts of the range far
#' from the present one, which colonists would have to reach. Forward is
#' about the range being lost, backward about the range being gained.
#'
#' **Binary or continuous weighting.** With binary maps (or continuous
#' maps cut at `thresholds`), every suitable cell has the same weight per
#' unit area: the centroid is that of the suitable area, and the margins
#' are those of the suitable area. With continuous predictions, each cell
#' is weighted by its predicted value times its area: the centroid is the
#' suitability-weighted centroid, every cell of the extent contributes,
#' and low values spread over a large extent pull the centroid and the
#' margins towards the middle of the extent. Continuous velocities are
#' therefore usually smaller than binary ones and depend on the scale of
#' the predictions (a cloglog and a logistic output of the same model give
#' different centroids). Both are reported when continuous predictions are
#' given with `thresholds` (`continuous = TRUE`); the spread over the
#' rules shows how much the velocity depends on the thresholding.
#'
#' **What it is not.** The velocity is a geometric property of two maps,
#' not a dispersal prediction: it says how fast the species would have to
#' move to keep up with the predicted change, not how fast it can or will.
#' The centroid can stand still while both margins move, in opposite
#' directions (an expansion or contraction about a stable centre), so read
#' the margins, not the centroid alone; the printout says when this
#' happens. The result depends on the thresholding (above) and on the
#' extent: a margin that reaches the edge of the extent cannot move beyond
#' it, and the centroid of a continuous map depends on how much unsuitable
#' area the extent contains. The printout warns when a margin lies at the
#' edge. Compare velocities across scenarios, periods or models within one
#' extent and one weighting, not across studies. Cells that have values in
#' one period and none in another (a changing coastline or mask) move the
#' distribution too; use the same mask for every period.
#'
#' **Geometry.** For rasters in longitude/latitude, the centroid is the
#' area-weighted mean on the sphere (the mean of the unit vectors), the
#' distance is the great-circle distance (radius 6371.0088 km) and the
#' bearing the initial bearing; margins are quantiles of latitude
#' (or longitude), converted to km along the meridian (or along the parallel
#' of the centroid). Cell areas are taken as proportional to the cosine of
#' latitude. For projected rasters, coordinates are used as they are, cells
#' are taken to have equal area (true for an equal-area projection) and the
#' bearing is relative to grid north, which is true north only on the
#' central meridian.
#'
#' **Memory.** Values are read at the cells of a regular grid of at most
#' `n_sample` cells, the same cells in every period (all cells when the
#' raster is smaller). Positions and distances are then resolved to the
#' spacing of that grid (`settings$spacing_km`): the minimum non-zero
#' analog distance is one spacing (Hamann et al. 2015 note the same
#' dependence of the minimum velocity on the resolution). Raise `n_sample`
#' or crop to the region for a finer result.
#'
#' **Status and what to vary.** Established: the centroid and margin
#' velocities are the usual measures of range shifts (Ordonez & Williams
#' 2013; Lenoir & Svenning 2015) and are computed in the same way as by
#' `enmSdmX::bioticVelocity()` (Smith et al. 2023); the analog velocities
#' follow Carroll et al. (2015) and Hamann et al. (2015). The margin
#' quantiles of 5% and 95% are a preENM default (as among the quantiles of
#' enmSdmX), not from the literature. Vary the threshold rule and the
#' weighting, `margins` (e.g. 0.1 and 0.9) and `n_sample`.
#'
#' @param x Prediction rasters ([terra::SpatRaster] or file paths), one
#'   layer per period, in the order of `times`: binary (0/1) or continuous.
#' @param times The time of each layer (e.g. the mid-year of each period),
#'   increasing. Velocities are per unit of `times`. The periods are named
#'   by the layer names, or by `times` when the layers are unnamed or share
#'   a name.
#' @param thresholds For continuous input: a [thresholds()] result or a
#'   numeric vector, named (names = rules) or not (e.g. `seq(0.1, 0.9,
#'   0.1)` to see how the velocity depends on the threshold, with
#'   `plot_biotic_velocity(type = "thresholds")`), on 0-1 or on the scale of
#'   `x`. Each threshold gives a binary weighting.
#' @param model For a [thresholds()] result of several models, the model to
#'   use.
#' @param continuous For continuous input, also report the
#'   suitability-weighted velocities (always, when `thresholds` is `NULL`).
#' @param margins Two quantiles (0-1) of the cumulative weight that define
#'   the lower and upper margins along `axis`.
#' @param axis `"north"` (southern and northern margins) or `"east"`
#'   (western and eastern margins).
#' @param elevation Optional digital elevation model ([terra::SpatRaster]
#'   or path) for the elevational velocities; it is read at the sampled
#'   cells only.
#' @param analog Compute the analog (forward and backward) velocities for
#'   binary weightings.
#' @param maps Return the maps of forward and backward velocity of every
#'   pair of periods and binary weighting (`x$maps`), on the grid of the
#'   sampled cells. Needs binary maps, or `thresholds` for continuous
#'   predictions: with continuous suitability there is no "nearest
#'   suitable cell".
#' @param filename Optional GeoTIFF for the maps.
#' @param overwrite Overwrite `filename`.
#' @param n_sample Maximum number of cells read (a regular grid).
#' @param time_unit Name of the unit of `times`, for the printout.
#' @param rescale For continuous input, bring the predictions to the 0-1
#'   scale, with one scale for all periods (`TRUE`, `FALSE` or the scale as a
#'   number, e.g. 1000); see *Prediction scales* in
#'   [extract_predictions()].
#' @return A list of class `biotic_velocity`:
#'   * `velocity`: one row per pair of periods and weighting: `from`, `to`,
#'     `interval`, `pair` (`"consecutive"` or `"overall"`), `weighting`,
#'     `centroid_km`, `centroid_velocity` (km per unit of time),
#'     `bearing`, `direction` (compass point), `north_velocity` and
#'     `east_velocity` (signed components), `<lower>_margin_velocity` and
#'     `<upper>_margin_velocity` (e.g. `south_margin_velocity`), and with
#'     elevation `elevation_velocity`, `elevation_lower_velocity` and
#'     `elevation_upper_velocity`; for binary weightings with `analog`,
#'     `forward_median`, `forward_p95`, `backward_median`, `backward_p95`
#'     (km per unit of time) and `stayed` (share of the earlier suitable
#'     area still suitable); `change` is the change of centroid velocity
#'     from the previous consecutive pair, which shows acceleration;
#'   * `positions`: one row per period and weighting: centroid (`lon`,
#'     `lat`, or `x`, `y` in km), margin coordinates, elevations, total
#'     weight, number of cells with weight, and `edge_lower`/`edge_upper`
#'     (the margin lies at the edge of the extent);
#'   * `maps`: with `maps = TRUE`, a [terra::SpatRaster] with layers
#'     `forward_<from>-<to>` and `backward_<from>-<to>` (with the rule
#'     appended when there are several), in km per unit of time: 0 where a
#'     cell stays suitable, `Inf` where nothing is suitable in the other
#'     period, `NA` outside the suitable cells of the source period;
#'   * `settings`.
#'
#'   See [plot_biotic_velocity()] and [write_biotic_velocity()].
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
#'   Lenoir, J., Svenning, J.-C. (2015) Climate-related range shifts - a
#'   global multidimensional synthesis and new research directions.
#'   *Ecography* 38, 15-28. \doi{10.1111/ecog.00967}
#'
#'   Loarie, S.R., Duffy, P.B., Hamilton, H., Asner, G.P., Field, C.B.,
#'   Ackerly, D.D. (2009) The velocity of climate change. *Nature* 462,
#'   1052-1055. \doi{10.1038/nature08649}
#'
#'   Ordonez, A., Williams, J.W. (2013) Climatic and biotic velocities for
#'   woody taxa distributions over the last 16 000 years in eastern North
#'   America. *Ecology Letters* 16, 773-781. \doi{10.1111/ele.12110}
#'
#'   Smith, A.B., Murphy, S.J., Henderson, D., Erickson, K.D. (2023)
#'   Including imprecisely georeferenced specimens improves accuracy of
#'   species distribution models and estimates of niche breadth. *Global
#'   Ecology and Biogeography* 32, 342-355. \doi{10.1111/geb.13628}
#'   (the reference given for the enmSdmX package)
#' @seealso [range_metrics()], [prediction_overlap()],
#'   [climate_velocity()]
#' @export
#' @examples
#' # a suitable band that moves 50 km north in 25 years (2 km per year)
#' r0 <- terra::rast(nrows = 60, ncols = 40, xmin = 0, xmax = 4e5,
#'                   ymin = 0, ymax = 6e5, crs = "EPSG:32633")
#' band <- function(top) {
#'   r <- terra::init(r0, 0)
#'   r[top:(top + 9), 10:30] <- 1
#'   r
#' }
#' x <- c(band(30), band(25), band(15))
#' names(x) <- c("2000", "2025", "2050")
#' v <- biotic_velocity(x, times = c(2000, 2025, 2050))
#' v
#' plot_biotic_velocity(v)
#' plot_biotic_velocity(v, type = "track")
biotic_velocity <- function(x, times, thresholds = NULL, model = NULL,
                            continuous = TRUE, margins = c(0.05, 0.95),
                            axis = c("north", "east"), elevation = NULL,
                            analog = TRUE, maps = FALSE, n_sample = 1e6,
                            time_unit = "year", rescale = TRUE,
                            filename = "", overwrite = FALSE) {
  axis <- match.arg(axis)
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
  if (!is.numeric(margins) || length(margins) != 2 || anyNA(margins) ||
      any(margins <= 0 | margins >= 1) || margins[1] >= margins[2]) {
    stop("`margins` must be two increasing quantiles between 0 and 1.",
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

  # cells: a regular grid, the same in every period
  grid <- regular_cells(r, n_sample)
  step <- attr(grid, "step")
  cells <- as.vector(grid)
  V <- as.matrix(terra::extract(r, cells))
  keep <- rowSums(!is.na(V)) > 0
  cells <- cells[keep]
  V <- V[keep, , drop = FALSE]
  if (!length(cells)) stop("The rasters have no values.", call. = FALSE)
  colnames(V) <- per
  xy <- terra::xyFromCell(r, cells)
  spacing <- if (lonlat) {
    step * terra::res(r)[2] * pi / 180 * earth_radius_km()
  } else step * mean(terra::res(r)) * km_per_unit

  vals <- V[!is.na(V)]
  binary <- all(vals %in% c(0, 1))
  divisor <- 1
  W <- list()
  if (binary) {
    if (!is.null(thresholds)) {
      message("`x` is binary; `thresholds` is ignored.")
    }
    W$binary <- V
  } else {
    if (any(vals < 0)) {
      stop("`x` has negative values; give probability-like predictions ",
           "(e.g. cloglog) or binary maps.", call. = FALSE)
    }
    h <- harmonise_scales(stats::setNames(as.data.frame(V), per), rescale,
                          "predictions", group = "all",
                          ranges = layer_ranges(r))
    divisor <- unname(h$divisor[per])
    V <- sweep(V, 2, divisor, "/")
    if (!is.null(thresholds)) {
      rules <- scale_threshold(threshold_rules(thresholds, model), divisor)
      for (k in names(rules)) W[[k]] <- (V >= rules[[k]]) * 1
    }
    if (continuous || is.null(thresholds)) W$continuous <- V
  }
  wkind <- stats::setNames(ifelse(names(W) == "continuous", "continuous",
                                  "binary"), names(W))

  area <- if (lonlat) cos(xy[, 2] * pi / 180) else rep(1, nrow(xy))
  coord <- if (lonlat) xy else xy * km_per_unit
  pts <- nn_points(coord, lonlat)
  ax <- if (axis == "north") 2 else 1
  ends <- if (axis == "north") c("south", "north") else c("west", "east")
  elev <- NULL
  if (!is.null(elevation)) {
    dem <- as_grid(elevation)[[1]]
    p <- terra::vect(xy, crs = terra::crs(r))
    if (!terra::same.crs(p, dem)) p <- terra::project(p, dem)
    elev <- terra::extract(dem, p, ID = FALSE)[[1]]
    if (all(is.na(elev))) {
      warning("`elevation` has no values at the cells of `x`; elevational ",
              "velocities are not computed.", call. = FALSE)
      elev <- NULL
    }
  }
  # the outermost band of sampled cells along the axis
  cmin <- min(coord[, ax])
  cmax <- max(coord[, ax])
  band <- 1.01 * step * terra::res(r)[ax] * (if (lonlat) 1 else km_per_unit)

  pos <- list()
  for (wn in names(W)) {
    for (i in seq_len(np)) {
      w <- W[[wn]][, i]
      w[is.na(w)] <- 0
      m <- w * area
      pos[[length(pos) + 1]] <- velocity_position(
        m, w, coord, elev, lonlat, ax, margins, cmin, cmax, band,
        wkind[[wn]], per[i], times[i], wn)
    }
  }
  pos <- do.call(rbind, pos)
  rownames(pos) <- NULL

  pairs <- cbind(seq_len(np - 1), seq_len(np - 1) + 1)
  if (np > 2) pairs <- rbind(pairs, c(1, np))
  rows <- list()
  lay <- list()
  nbin <- sum(wkind == "binary")
  for (wn in names(W)) {
    for (k in seq_len(nrow(pairs))) {
      a <- pairs[k, 1]
      b <- pairs[k, 2]
      pa <- pos[pos$weighting == wn & pos$period == per[a], ]
      pb <- pos[pos$weighting == wn & pos$period == per[b], ]
      row <- velocity_pair(pa, pb, times[b] - times[a], lonlat, ax, ends)
      row <- cbind(data.frame(from = per[a], to = per[b],
                              interval = times[b] - times[a],
                              pair = if (b - a == 1) "consecutive" else
                                "overall",
                              weighting = wn, stringsAsFactors = FALSE), row)
      if ((analog || maps) && wkind[[wn]] == "binary") {
        dt <- times[b] - times[a]
        av <- analog_velocity(W[[wn]][, a], W[[wn]][, b], pts, area, lonlat,
                              dt)
        if (analog) row <- cbind(row, av$row)
        if (maps) {
          tag <- paste0(per[a], "-", per[b], if (nbin > 1) paste0("_", wn))
          f <- b2 <- rep(NA_real_, length(cells))
          f[av$A] <- av$fw / dt
          b2[av$B] <- av$bw / dt
          lay[[paste0("forward_", tag)]] <- f
          lay[[paste0("backward_", tag)]] <- b2
        }
      }
      rows[[length(rows) + 1]] <- row
    }
  }
  vel <- do.call(rbind, lapply(rows, function(z) {
    miss <- setdiff(c("forward_median", "forward_p95", "backward_median",
                      "backward_p95", "stayed"), names(z))
    if (analog && length(miss)) z[miss] <- NA_real_
    z
  }))
  rownames(vel) <- NULL
  vel$change <- NA_real_
  for (wn in names(W)) {
    j <- which(vel$weighting == wn & vel$pair == "consecutive")
    if (length(j) > 1) {
      vel$change[j[-1]] <- diff(vel$centroid_velocity[j])
    }
  }
  vmap <- NULL
  if (maps && length(lay)) {
    vmap <- sample_raster(r, cells, grid, lay)
    if (nzchar(filename)) {
      vmap <- terra::writeRaster(vmap, filename, overwrite = overwrite)
    }
  } else if (maps) {
    message("Velocity maps need binary maps, or `thresholds` for ",
            "continuous predictions; none were made.")
  }
  structure(list(
    velocity = vel, positions = pos, maps = vmap,
    settings = list(periods = per, times = times, time_unit = time_unit,
                    weightings = wkind, margins = margins, axis = axis,
                    ends = ends, lonlat = lonlat,
                    n_cells = length(cells), spacing_km = spacing,
                    elevation = !is.null(elev), analog = analog,
                    divisor = divisor,
                    rules = if (!binary && !is.null(thresholds))
                      rules else NULL)),
    class = "biotic_velocity")
}

# Mean radius of the Earth, km (internal)
earth_radius_km <- function() 6371.0088

# Thresholds as a named vector of rules (internal; shared with
# range_metrics)
threshold_rules <- function(thresholds, model = NULL) {
  if (is.data.frame(thresholds)) {
    th <- as.data.frame(thresholds)
    if ("model" %in% names(th)) {
      mods <- unique(th$model)
      if (length(mods) > 1) {
        if (is.null(model)) {
          stop("`thresholds` has several models (",
               paste(mods, collapse = ", "), "); choose one with `model`.",
               call. = FALSE)
        }
        th <- th[th$model == model, , drop = FALSE]
      }
    }
    rules <- stats::setNames(th$threshold, th$rule)
  } else if (is.numeric(thresholds)) {
    rules <- thresholds
    if (is.null(names(rules)) || any(!nzchar(names(rules)))) {
      names(rules) <- format(signif(thresholds, 4), trim = TRUE)
    }
  } else {
    stop("`thresholds` must come from thresholds() or be numeric.",
         call. = FALSE)
  }
  rules <- rules[!is.na(rules)]
  if (!length(rules)) stop("No threshold.", call. = FALSE)
  rules
}

# A CRS for a raster without one (internal; as in range_metrics)
velocity_crs <- function(r) {
  if (is.na(terra::crs(r)) || terra::crs(r) == "") {
    e <- as.vector(terra::ext(r))
    if (all(abs(e[1:2]) <= 180) && all(abs(e[3:4]) <= 90)) {
      warning("The raster has no CRS; its coordinates look like degrees, ",
              "so EPSG:4326 is assumed. Set the CRS (terra::crs(x) <- ...) ",
              "to be sure.", call. = FALSE)
      terra::crs(r) <- "EPSG:4326"
    } else {
      warning("The raster has no CRS; coordinates are taken as metres. ",
              "Set the CRS to be sure.", call. = FALSE)
    }
  }
  r
}

# Weighted quantile: the value at which the cumulative weight, in order of
# the values, first reaches q (internal)
weighted_quantile <- function(v, w, q) {
  ok <- !is.na(v) & !is.na(w) & w > 0
  v <- v[ok]
  w <- w[ok]
  if (!length(v)) return(rep(NA_real_, length(q)))
  o <- order(v)
  v <- v[o]
  cw <- cumsum(w[o]) / sum(w)
  vapply(q, function(p) v[which(cw >= p - 1e-12)[1]], numeric(1))
}

# Position of one weighted map (internal)
velocity_position <- function(m, w, coord, elev, lonlat, ax, margins, cmin,
                              cmax, band, kind, period, time, weighting) {
  tot <- sum(m)
  out <- data.frame(period = period, time = time, weighting = weighting,
                    stringsAsFactors = FALSE)
  nm <- if (lonlat) c("lon", "lat") else c("x", "y")
  if (tot <= 0) {
    out[nm] <- NA_real_
    out[c("margin_lower", "margin_upper", "elevation", "elevation_lower",
          "elevation_upper")] <- NA_real_
    out$weight <- 0
    out$n_cells <- 0L
    out$edge_lower <- out$edge_upper <- NA
    return(out[position_columns(nm)])
  }
  if (lonlat) {
    phi <- coord[, 2] * pi / 180
    lam <- coord[, 1] * pi / 180
    v <- c(sum(m * cos(phi) * cos(lam)), sum(m * cos(phi) * sin(lam)),
           sum(m * sin(phi))) / tot
    cen <- c(atan2(v[2], v[1]), atan2(v[3], sqrt(v[1]^2 + v[2]^2))) *
      180 / pi
  } else {
    cen <- c(sum(m * coord[, 1]), sum(m * coord[, 2])) / tot
  }
  out[nm] <- as.list(cen)
  mq <- weighted_quantile(coord[, ax], m, margins)
  out$margin_lower <- mq[1]
  out$margin_upper <- mq[2]
  if (!is.null(elev)) {
    ok <- !is.na(elev)
    out$elevation <- if (sum(m[ok]) > 0) sum(m[ok] * elev[ok]) /
      sum(m[ok]) else NA_real_
    eq <- weighted_quantile(elev, m, margins)
    out$elevation_lower <- eq[1]
    out$elevation_upper <- eq[2]
  } else {
    out$elevation <- out$elevation_lower <- out$elevation_upper <- NA_real_
  }
  out$weight <- tot
  out$n_cells <- sum(w > 0)
  low <- coord[, ax] <= cmin + band
  high <- coord[, ax] >= cmax - band
  if (kind == "binary") {
    out$edge_lower <- any(w[low] > 0)
    out$edge_upper <- any(w[high] > 0)
  } else {
    # preENM default: the edge band is at least as suitable as the extent
    mw <- mean(w)
    out$edge_lower <- mean(w[low]) >= mw && mw > 0
    out$edge_upper <- mean(w[high]) >= mw && mw > 0
  }
  out[position_columns(nm)]
}

# Column order of the positions table (internal)
position_columns <- function(nm) {
  c("period", "time", "weighting", nm, "margin_lower", "margin_upper",
    "elevation", "elevation_lower", "elevation_upper", "weight", "n_cells",
    "edge_lower", "edge_upper")
}

# Velocities between two positions (internal)
velocity_pair <- function(pa, pb, dt, lonlat, ax, ends) {
  R <- earth_radius_km()
  if (lonlat) {
    p1 <- pa$lat * pi / 180
    p2 <- pb$lat * pi / 180
    dl <- ((pb$lon - pa$lon + 180) %% 360 - 180) * pi / 180
    d <- 2 * R * asin(sqrt(pmin(1, sin((p2 - p1) / 2)^2 +
                                  cos(p1) * cos(p2) * sin(dl / 2)^2)))
    br <- atan2(sin(dl) * cos(p2), cos(p1) * sin(p2) -
                  sin(p1) * cos(p2) * cos(dl)) * 180 / pi
    dn <- R * (p2 - p1)
    de <- R * cos((p1 + p2) / 2) * dl
    marg <- function(a, b) {
      if (ax == 2) R * (b - a) * pi / 180 else
        R * cos((p1 + p2) / 2) * ((b - a + 180) %% 360 - 180) * pi / 180
    }
  } else {
    dn <- pb$y - pa$y
    de <- pb$x - pa$x
    d <- sqrt(dn^2 + de^2)
    br <- atan2(de, dn) * 180 / pi
    marg <- function(a, b) b - a
  }
  tiny <- !is.na(d) && d < 1e-9
  br <- if (is.na(d) || tiny) NA_real_ else br %% 360
  out <- data.frame(centroid_km = d, centroid_velocity = d / dt,
                    bearing = br, direction = compass_point(br),
                    north_velocity = dn / dt, east_velocity = de / dt,
                    stringsAsFactors = FALSE)
  out[[paste0(ends[1], "_margin_velocity")]] <-
    marg(pa$margin_lower, pb$margin_lower) / dt
  out[[paste0(ends[2], "_margin_velocity")]] <-
    marg(pa$margin_upper, pb$margin_upper) / dt
  out$elevation_velocity <- (pb$elevation - pa$elevation) / dt
  out$elevation_lower_velocity <- (pb$elevation_lower -
                                     pa$elevation_lower) / dt
  out$elevation_upper_velocity <- (pb$elevation_upper -
                                     pa$elevation_upper) / dt
  out
}

# 16-point compass name of a bearing (internal)
compass_point <- function(b) {
  pts <- c("north", "north-north-east", "north-east", "east-north-east",
           "east", "east-south-east", "south-east", "south-south-east",
           "south", "south-south-west", "south-west", "west-south-west",
           "west", "west-north-west", "north-west", "north-north-west")
  out <- rep(NA_character_, length(b))
  ok <- !is.na(b)
  out[ok] <- pts[(round(b[ok] / 22.5) %% 16) + 1]
  out
}

# Analog (forward and backward) velocities between two binary maps
# (internal; Carroll et al. 2015, after Hamann et al. 2015). Returns the
# summary row and the distances (km) of every source cell.
analog_velocity <- function(wa, wb, pts, area, lonlat, dt) {
  wa[is.na(wa)] <- 0
  wb[is.na(wb)] <- 0
  A <- which(wa > 0)
  B <- which(wb > 0)
  fw <- nearest_match(pts, A, B, lonlat)
  bw <- nearest_match(pts, B, A, lonlat)
  q <- function(d, idx) {
    if (!length(d)) return(c(NA_real_, NA_real_))
    weighted_quantile(d, area[idx], c(0.5, 0.95)) / dt
  }
  f <- q(fw, A)
  b <- q(bw, B)
  list(row = data.frame(forward_median = f[1], forward_p95 = f[2],
                        backward_median = b[1], backward_p95 = b[2],
                        stayed = if (length(A)) sum(area[A][fw == 0]) /
                          sum(area[A]) else NA_real_),
       A = A, B = B, fw = fw, bw = bw)
}

# Points for nearest-neighbour search (internal): km as they are for a
# projected CRS; on the sphere, 3-D Cartesian coordinates in km, whose
# straight-line (chord) distance is converted to great-circle distance
nn_points <- function(coord, lonlat) {
  if (!lonlat) return(as.matrix(coord))
  phi <- coord[, 2] * pi / 180
  lam <- coord[, 1] * pi / 180
  earth_radius_km() * cbind(cos(phi) * cos(lam), cos(phi) * sin(lam),
                            sin(phi))
}

# Distance (km) from each `from` point to the nearest `to` point with the
# same key (internal); Inf when no `to` point has the key
nearest_match <- function(pts, from, to, lonlat, key_from = NULL,
                          key_to = NULL) {
  if (!length(from)) return(numeric(0))
  out <- rep(Inf, length(from))
  if (!length(to)) return(out)
  if (is.null(key_from)) {
    key_from <- rep("1", length(from))
    key_to <- rep("1", length(to))
  }
  gf <- split(seq_along(from), key_from)
  gt <- split(seq_along(to), key_to)
  for (k in intersect(names(gf), names(gt))) {
    i <- gf[[k]]
    j <- gt[[k]]
    q <- pts[from[i], , drop = FALSE]
    p <- pts[to[j], , drop = FALSE]
    out[i] <- if (length(j) < 2) {
      sqrt(rowSums(sweep(q, 2, p[1, ])^2))
    } else {
      dbscan::kNN(p, k = 1, query = q)$dist[, 1]
    }
  }
  if (lonlat) {
    R <- earth_radius_km()
    f <- is.finite(out)
    out[f] <- 2 * R * asin(pmin(1, out[f] / (2 * R)))
  }
  out
}

# Cell numbers of a regular grid of at most n cells (internal), with the
# step (spacing in cells) and the first row and column as attributes
regular_cells <- function(r, n) {
  nr <- terra::nrow(r)
  nc <- terra::ncol(r)
  step <- max(1, ceiling(sqrt(nr * nc / n)))
  first <- ceiling(step / 2)
  rows <- seq(first, nr, by = step)
  cols <- seq(first, nc, by = step)
  cells <- as.vector(outer((rows - 1) * nc, cols, "+"))
  structure(sort(cells), step = step, first = first,
            dim_out = c(length(rows), length(cols)))
}

# A raster on the grid of the sampled cells (internal): blocks of
# step x step original cells from the top-left corner (as
# terra::aggregate), each holding the value of the sampled cell inside it;
# `values` is a named list of vectors in the order of `cells`
sample_raster <- function(r, cells, grid, values) {
  step <- attr(grid, "step")
  first <- attr(grid, "first")
  d <- attr(grid, "dim_out")
  xr <- terra::res(r)[1]
  yr <- terra::res(r)[2]
  x0 <- terra::xmin(r)
  y1 <- terra::ymax(r)
  out <- terra::rast(nrows = d[1], ncols = d[2], xmin = x0,
                     xmax = x0 + d[2] * step * xr, ymin = y1 - d[1] * step * yr,
                     ymax = y1, crs = terra::crs(r))
  rc <- terra::rowColFromCell(r, cells)
  oc <- ((rc[, 1] - first) / step) * d[2] + (rc[, 2] - first) / step + 1
  lay <- lapply(values, function(v) {
    m <- rep(NA_real_, d[1] * d[2])
    m[oc] <- v
    z <- terra::rast(out)
    terra::values(z) <- m
    z
  })
  out <- terra::rast(lay)
  names(out) <- names(values)
  out
}

#' @export
print.biotic_velocity <- function(x, digits = 2, ...) {
  s <- x$settings
  v <- x$velocity
  pos <- x$positions
  u <- s$time_unit
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  f <- function(z) formatC(z, digits = digits, format = "f")
  km <- function(z) paste0(f(abs(z)), " km per ", u)
  way <- function(z, pos_word, neg_word) {
    if (is.na(z)) "NA" else if (abs(z) < 1e-9) "did not move" else
      paste0("moved ", if (z > 0) pos_word else neg_word, " at ", km(z))
  }
  ends <- s$ends
  wn <- names(s$weightings)
  cat("Biotic velocity: ", length(s$periods), " periods (",
      paste(s$periods, collapse = ", "), "), ",
      length(wn), " weighting", if (length(wn) > 1) "s", " (",
      paste(wn, collapse = ", "), ")\n\nIN SHORT\n", sep = "")
  main <- wn[1]
  ov <- v[v$weighting == main, , drop = FALSE]
  whole <- if (any(ov$pair == "overall")) ov[ov$pair == "overall", ] else
    ov[1, ]
  if (is.na(whole$centroid_km)) {
    say(paste0("Nothing has weight in at least one period under '", main,
               "': the velocity cannot be computed."))
  } else {
    say(paste0("Between ", whole$from, " and ", whole$to, ", under '",
               main, "', the centroid ",
               if (whole$centroid_km < 1e-9) "did not move" else
                 paste0("moved ", formatC(whole$centroid_km, digits = 1,
                                          format = "f", big.mark = " "),
                        " km to the ",
                        whole$direction, " (bearing ",
                        round(whole$bearing), " degrees), ",
                        km(whole$centroid_velocity)), "."))
    lo <- whole[[paste0(ends[1], "_margin_velocity")]]
    hi <- whole[[paste0(ends[2], "_margin_velocity")]]
    pw <- if (s$axis == "north") c("north", "south") else c("east", "west")
    say(paste0("The ", ends[2], "ern margin ", way(hi, pw[1], pw[2]),
               " and the ", ends[1], "ern margin ", way(lo, pw[1], pw[2]),
               "."))
    comp <- if (s$axis == "north") whole$north_velocity else
      whole$east_velocity
    if (!is.na(lo) && !is.na(hi) && sign(lo) != sign(hi) &&
        lo != 0 && hi != 0 && abs(comp) < 0.25 * max(abs(c(lo, hi)))) {
      say(paste0("The centroid hardly moved while the margins moved in ",
                 "opposite directions: the distribution ",
                 if (hi > lo) "expanded" else "contracted",
                 " about a stable centre. Read the margins, not the ",
                 "centroid."))
    } else if (!is.na(lo) && !is.na(hi) && lo != 0 && hi != 0 &&
               sign(lo) != sign(hi)) {
      say("The two margins moved in opposite directions.")
    }
    if (s$elevation && !is.na(whole$elevation_velocity)) {
      e <- function(z) paste0(if (z >= 0) "up" else "down", " ",
                              f(abs(z)), " per ", u)
      say(paste0("Elevation: the weighted mean moved ",
                 e(whole$elevation_velocity), ", the lower margin ",
                 e(whole$elevation_lower_velocity), " and the upper margin ",
                 e(whole$elevation_upper_velocity),
                 " (in the units of the elevation model)."))
    }
    if (s$analog && !is.na(whole$forward_median)) {
      say(paste0("Cell by cell, ", round(100 * whole$stayed),
                 "% of the area suitable in ", whole$from,
                 " is still suitable in ", whole$to, "; the forward ",
                 "velocity (to the nearest cell suitable later) has median ",
                 km(whole$forward_median), " and 95th percentile ",
                 km(whole$forward_p95), ", the backward velocity (from the ",
                 "nearest cell suitable earlier) median ",
                 km(whole$backward_median), " and 95th percentile ",
                 km(whole$backward_p95), "."))
    }
  }
  cons <- ov[ov$pair == "consecutive", , drop = FALSE]
  if (nrow(cons) > 1 && !anyNA(cons$centroid_velocity)) {
    tr <- if (all(diff(cons$centroid_velocity) > 0)) "accelerating" else
      if (all(diff(cons$centroid_velocity) < 0)) "decelerating" else
        "changing in speed"
    say(paste0("Between consecutive periods the centroid velocity was ",
               paste(paste0(f(cons$centroid_velocity), " (", cons$from, "-",
                            cons$to, ")"), collapse = ", "), " km per ", u,
               ": ", tr, "."))
  }
  if (length(wn) > 1) {
    oo <- v[v$pair == (if (any(v$pair == "overall")) "overall" else
      "consecutive"), , drop = FALSE]
    oo <- oo[!duplicated(oo$weighting), , drop = FALSE]
    rg <- range(oo$centroid_velocity, na.rm = TRUE)
    say(paste0("Over the weightings, the centroid velocity from ",
               oo$from[1], " to ", oo$to[1], " ranges from ", f(rg[1]),
               " to ", f(rg[2]), " km per ", u, ": this is how much it ",
               "depends on the thresholding."))
  }
  ed <- pos[(pos$edge_lower %in% TRUE) | (pos$edge_upper %in% TRUE), ,
            drop = FALSE]
  if (nrow(ed)) {
    lab <- unique(paste0(ed$weighting, " ", ed$period, " (",
                         ifelse(ed$edge_lower & ed$edge_upper,
                                paste(ends, collapse = " and "),
                                ifelse(ed$edge_lower, ends[1], ends[2])),
                         ")"))
    say(paste0("Warning: the distribution reaches the edge of the extent ",
               "in ", paste(utils::head(lab, 6), collapse = "; "),
               if (length(lab) > 6) "; ...", ". A margin at the edge cannot ",
               "move beyond it, so its velocity is truncated by the extent; ",
               "enlarge the extent if you can."))
  }
  empty <- pos[pos$weight == 0, , drop = FALSE]
  if (nrow(empty)) {
    say(paste0("Warning: nothing has weight in ",
               paste(unique(paste(empty$weighting, empty$period)),
                     collapse = "; "), "; velocities involving it are NA ",
               "(or infinite forward velocities)."))
  }
  if (!is.null(x$maps)) {
    say(paste0("Maps of forward and backward velocity, cell by cell: ",
               "x$maps (", terra::nlyr(x$maps), " layers); ",
               "plot_biotic_velocity(x, type = \"map\")."))
  }
  if ("continuous" %in% wn) {
    say(paste0("The continuous weighting counts every cell of the extent ",
               "by its suitability, so low values far from the range pull ",
               "the centroid and margins towards the middle of the ",
               "extent; it moves less than the binary weightings."))
  }
  cat("\n")
  say(paste0("This is a geometric property of the maps, not a dispersal ",
             "prediction: how fast the species would have to move to keep ",
             "up, not how fast it can. It depends on the thresholding and ",
             "on the extent: compare scenarios within one extent, not ",
             "across studies."))
  say(paste0("Margins: the ", 100 * s$margins[1], "% and ",
             100 * s$margins[2], "% quantiles of the cumulative weight ",
             "along the ", if (s$axis == "north") "north-south" else
               "east-west", " axis (preENM default, not from the ",
             "literature). Read from ", s$n_cells, " cells, spaced ",
             f(s$spacing_km), " km", if (s$lonlat) " (north-south)",
             ": positions are resolved to that spacing.",
             if (!s$lonlat) " Bearings are relative to grid north."))
  invisible(x)
}

#' Plot biotic velocity
#'
#' Three views of a [biotic_velocity()] result:
#' * `"shift"` (default): the position of the centroid and of the two
#'   margins along the axis (km north, or east, of the southern, or
#'   western, edge of the extent) against time, each segment labelled with
#'   its velocity; the slopes are the velocities, so margins that move at
#'   different speeds or in opposite directions are seen at once;
#' * `"track"`: the track of the centroid in map coordinates, with the
#'   period at each point and the velocity and compass direction on each
#'   segment;
#' * `"velocity"`: the velocities of the centroid (its component along the
#'   axis) and of the margins for each pair of consecutive periods;
#' * `"map"`: with `biotic_velocity(maps = TRUE)`, the maps of forward and
#'   backward velocity in classes on a logarithmic scale, as in Hamann et
#'   al. (2015) and Carroll et al. (2015), with cells that stay suitable
#'   (0) and cells with no suitable cell in the extent shown apart; the
#'   legend gives the number and share of cells in each class.
#'
#' * `"thresholds"`: with continuous predictions and several `thresholds`,
#'   the velocities of the centroid, the two margins and, cell by cell, the
#'   median forward and backward velocity, against the threshold, from the
#'   first period to the last: how much the result depends on where
#'   suitable begins (the counterpart, for predictions, of the bin width in
#'   [climate_velocity_sensitivity()]).
#'
#' @param x A [biotic_velocity()] result.
#' @param type `"shift"`, `"track"`, `"velocity"`, `"map"` or
#'   `"thresholds"`.
#' @param layers For `type = "map"`, the layers of `x$maps` to draw
#'   (default: all).
#' @param style For `type = "map"`: `"continuous"` (a continuous
#'   logarithmic colour bar, as in Hamann et al. 2015, with cells without a
#'   suitable cell in black) or `"classes"` (logarithmic classes with their
#'   counts in the legend).
#' @param weighting The weightings to show (default: all); one panel each.
#' @param base_size Base font size.
#' @param file Optional file path(s) to save the figure; the format follows
#'   the extension, and a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (at 300 pixels
#'   per inch).
#' @return A ggplot object.
#' @references Ordonez, A., Williams, J.W. (2013) Climatic and biotic
#'   velocities for woody taxa distributions over the last 16 000 years in
#'   eastern North America. *Ecology Letters* 16, 773-781.
#'   \doi{10.1111/ele.12110}
#'
#'   Hamann, A., Roberts, D.R., Barber, Q.E., Carroll, C., Nielsen, S.E.
#'   (2015) Velocity of climate change algorithms for guiding conservation
#'   and management. *Global Change Biology* 21, 997-1004.
#'   \doi{10.1111/gcb.12736}
#' @export
#' @examples
#' r0 <- terra::rast(nrows = 60, ncols = 40, xmin = 0, xmax = 4e5,
#'                   ymin = 0, ymax = 6e5, crs = "EPSG:32633")
#' band <- function(top, n = 10) {
#'   r <- terra::init(r0, 0)
#'   r[top:(top + n - 1), 10:30] <- 1
#'   r
#' }
#' x <- c(band(30), band(25, 14), band(15, 20))
#' v <- biotic_velocity(x, times = c(2000, 2025, 2050))
#' plot_biotic_velocity(v)
#' plot_biotic_velocity(v, type = "track")
#' plot_biotic_velocity(v, type = "velocity")
plot_biotic_velocity <- function(x, type = c("shift", "track", "velocity",
                                              "map", "thresholds"),
                                 weighting = NULL, layers = NULL,
                                 style = c("continuous", "classes"),
                                 base_size = 11, file = NULL, width = 2100,
                                 height = 1500) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "biotic_velocity")) {
    stop("`x` must come from biotic_velocity().", call. = FALSE)
  }
  type <- match.arg(type)
  style <- match.arg(style)
  s <- x$settings
  if (type == "thresholds") return(velocity_threshold_plot(x, base_size))
  if (type == "map") {
    if (is.null(x$maps)) {
      stop("No maps: run biotic_velocity(..., maps = TRUE) with binary ",
           "maps or `thresholds`.", call. = FALSE)
    }
    ln <- names(x$maps)
    if (!is.null(layers)) {
      bad <- setdiff(layers, ln)
      if (length(bad)) stop("Unknown layer: ", paste(bad, collapse = ", "),
                            call. = FALSE)
      ln <- layers
    }
    lab <- ifelse(grepl("^forward_", ln),
                  paste0(sub("^forward_", "Forward ", ln),
                         ": distance to stay suitable"),
                  paste0(sub("^backward_", "Backward ", ln),
                         ": distance colonists come"))
    return(velocity_map_plot(
      x$maps[[ln]], lab, s$time_unit, s$lonlat, base_size,
      title = "Biotic velocity",
      subtitle = paste0("Forward: to the nearest cell suitable later; ",
                        "backward: from the nearest\ncell suitable earlier"),
      zero = "0 (stays suitable)", none = "No suitable cell in the extent",
      style = style))
  }
  wn <- names(s$weightings)
  if (!is.null(weighting)) {
    bad <- setdiff(weighting, wn)
    if (length(bad)) stop("Unknown weighting: ", paste(bad, collapse = ", "),
                          call. = FALSE)
    wn <- weighting
  }
  ends <- s$ends
  u <- s$time_unit
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  cap <- function(z) paste0(toupper(substring(z, 1, 1)), substring(z, 2))
  cen <- if (type == "shift") "Centroid" else
    paste0("Centroid (", s$axis, "ward component)")
  lab <- c(upper = paste0(cap(ends[2]), "ern margin (",
                          100 * s$margins[2], "%)"),
           centroid = cen,
           lower = paste0(cap(ends[1]), "ern margin (",
                          100 * s$margins[1], "%)"))
  pal <- stats::setNames(c("#7570b3", "#1b9e77", "#d95f02"), lab)
  vel <- x$velocity[x$velocity$pair == "consecutive" &
                      x$velocity$weighting %in% wn, , drop = FALSE]
  pos <- x$positions[x$positions$weighting %in% wn &
                       x$positions$weight > 0, , drop = FALSE]
  if (!nrow(pos)) stop("Nothing to draw.", call. = FALSE)
  ll <- s$lonlat
  cx <- if (ll) "lon" else "x"
  cy <- if (ll) "lat" else "y"
  along <- if (s$axis == "north") cy else cx
  fmt <- function(v) formatC(v, digits = 2, format = "f")

  if (type == "shift") {
    # km along the axis from the lowest position drawn
    to_km <- function(v) {
      if (!ll) return(v)
      if (s$axis == "north") v * pi / 180 * earth_radius_km() else
        v * pi / 180 * earth_radius_km() * cos(mean(pos$lat) * pi / 180)
    }
    base <- min(c(pos$margin_lower, pos[[along]]), na.rm = TRUE)
    d <- rbind(
      data.frame(weighting = pos$weighting, time = pos$time,
                 what = lab[["upper"]],
                 km = to_km(pos$margin_upper) - to_km(base)),
      data.frame(weighting = pos$weighting, time = pos$time,
                 what = lab[["centroid"]],
                 km = to_km(pos[[along]]) - to_km(base)),
      data.frame(weighting = pos$weighting, time = pos$time,
                 what = lab[["lower"]],
                 km = to_km(pos$margin_lower) - to_km(base)))
    d$what <- factor(d$what, lab)
    d$weighting <- factor(d$weighting, wn)
    comp <- if (s$axis == "north") "north_velocity" else "east_velocity"
    seg <- do.call(rbind, lapply(seq_len(nrow(vel)), function(i) {
      z <- vel[i, ]
      vv <- c(z[[paste0(ends[2], "_margin_velocity")]], z[[comp]],
              z[[paste0(ends[1], "_margin_velocity")]])
      do.call(rbind, lapply(1:3, function(k) {
        a <- d[d$weighting == z$weighting & d$what == lab[k] &
                 d$time == s$times[match(z$from, s$periods)], ]
        b <- d[d$weighting == z$weighting & d$what == lab[k] &
                 d$time == s$times[match(z$to, s$periods)], ]
        if (!nrow(a) || !nrow(b)) return(NULL)
        data.frame(weighting = z$weighting, what = lab[k],
                   time = (a$time + b$time) / 2, km = (a$km + b$km) / 2,
                   label = fmt(vv[k]))
      }))
    }))
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$time, .data$km,
                                         colour = .data$what,
                                         group = .data$what)) +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::geom_point(size = 2)
    if (!is.null(seg) && nrow(seg)) {
      seg$what <- factor(seg$what, lab)
      seg$weighting <- factor(seg$weighting, wn)
      p <- p + do.call(ggplot2::geom_label, c(list(
        data = seg, mapping = ggplot2::aes(label = .data$label),
        size = base_size / 3.8, fill = "white", show.legend = FALSE),
        label_no_border()))
    }
    p <- p + ggplot2::scale_colour_manual(values = pal, name = NULL) +
      ggplot2::scale_x_continuous(breaks = s$times,
                                  labels = s$periods) +
      ggplot2::labs(
        x = NULL,
        y = paste0("km ", s$axis, " of the lowest position drawn"),
        title = "Position of the centroid and the margins",
        subtitle = paste0("Labels: velocity along the ", s$axis,
                          "-", if (s$axis == "north") "south" else "west",
                          " axis, km per ", u,
                          "; positive = ", s$axis, "ward")) +
      theme_enm(base_size, ink, muted)
    if (length(wn) > 1) p <- p + ggplot2::facet_wrap(~weighting)
    return(p)
  }

  if (type == "track") {
    tr <- pos[order(pos$weighting, pos$time), ]
    tr$weighting <- factor(tr$weighting, wn)
    seg <- do.call(rbind, lapply(seq_len(nrow(vel)), function(i) {
      z <- vel[i, ]
      a <- tr[tr$weighting == z$weighting & tr$period == z$from, ]
      b <- tr[tr$weighting == z$weighting & tr$period == z$to, ]
      if (!nrow(a) || !nrow(b)) return(NULL)
      out <- data.frame(weighting = z$weighting,
                        label = if (is.na(z$direction)) fmt(0) else
                          paste0(fmt(z$centroid_velocity), " ",
                                 z$direction))
      out[[cx]] <- (a[[cx]] + b[[cx]]) / 2
      out[[cy]] <- (a[[cy]] + b[[cy]]) / 2
      out$long <- max(abs(a[[cx]] - b[[cx]]), abs(a[[cy]] - b[[cy]]))
      out
    }))
    # a square frame, at least 20 sample spacings wide
    unit <- if (ll) s$spacing_km / (earth_radius_km() * pi / 180) else
      s$spacing_km
    span <- max(diff(range(tr[[cx]])), diff(range(tr[[cy]])),
                20 * unit) * 1.2
    mid <- c(mean(range(tr[[cx]])), mean(range(tr[[cy]])))
    # no label on a step too short for it, or beside a labelled period: the
    # first and the last period always keep theirs
    hidden <- FALSE
    if (!is.null(seg) && nrow(seg)) {
      short <- seg$long < 0.1 * span & seg$long > 0
      hidden <- any(short)
      seg <- seg[!short, , drop = FALSE]
    }
    named <- unlist(lapply(split(seq_len(nrow(tr)), tr$weighting), function(i) {
      on <- c(i[1], i[length(i)])
      for (k in setdiff(i, on)) {
        gap <- pmax(abs(tr[[cx]][on] - tr[[cx]][k]),
                    abs(tr[[cy]][on] - tr[[cy]][k]))
        if (all(gap > 0.06 * span)) on <- c(on, k)
      }
      unique(on)
    }))
    hidden <- hidden || length(named) < nrow(tr)
    p <- ggplot2::ggplot(tr, ggplot2::aes(.data[[cx]], .data[[cy]])) +
      ggplot2::geom_path(arrow = ggplot2::arrow(
        length = ggplot2::unit(0.2, "cm"), type = "closed"),
        colour = pal[[2]], linewidth = 0.7) +
      ggplot2::geom_point(colour = pal[[2]], size = 2) +
      ggplot2::geom_text(data = tr[named, , drop = FALSE],
                         ggplot2::aes(label = .data$period), colour = ink,
                         size = base_size / 3.6, hjust = -0.3)
    if (!is.null(seg) && nrow(seg)) {
      seg$weighting <- factor(seg$weighting, wn)
      p <- p + do.call(ggplot2::geom_label, c(list(
        data = seg, mapping = ggplot2::aes(label = .data$label),
        size = base_size / 4, fill = "white", colour = pal[[2]],
        hjust = 1.1), label_no_border()))
    }
    p <- p + ggplot2::labs(
      x = if (ll) "Longitude" else "x (km)",
      y = if (ll) "Latitude" else "y (km)",
      title = "Track of the centroid",
      subtitle = paste0("Labels: velocity (km per ", u, ") and ",
                        "direction\nbetween consecutive periods",
                        if (hidden) "; short steps without a label",
                        if (!ll) "\nDirections relative to grid north")) +
      theme_enm(base_size, ink, muted)
    lim <- list(mid[1] + c(-1, 1) * span / 2, mid[2] + c(-1, 1) * span / 2)
    if (ll) {
      around <- border_layer(unlist(lim) + c(-1, 1, -1, 1) * 0.05 * span,
                             "EPSG:4326")
      if (!is.null(around)) p$layers <- c(list(around), p$layers)
    }
    p <- p + if (ll) ggplot2::coord_quickmap(xlim = lim[[1]],
                                            ylim = lim[[2]]) else
      ggplot2::coord_equal(xlim = lim[[1]], ylim = lim[[2]])
    if (length(wn) > 1) p <- p + ggplot2::facet_wrap(~weighting)
    return(p)
  }

  comp <- if (s$axis == "north") "north_velocity" else "east_velocity"
  pr <- paste0(vel$from, "-", vel$to)
  d <- rbind(
    data.frame(weighting = vel$weighting, pair = pr, what = lab[["upper"]],
               value = vel[[paste0(ends[2], "_margin_velocity")]]),
    data.frame(weighting = vel$weighting, pair = pr,
               what = lab[["centroid"]], value = vel[[comp]]),
    data.frame(weighting = vel$weighting, pair = pr, what = lab[["lower"]],
               value = vel[[paste0(ends[1], "_margin_velocity")]]))
  d$what <- factor(d$what, lab)
  d$pair <- factor(d$pair, unique(d$pair))
  d$weighting <- factor(d$weighting, wn)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$pair, .data$value,
                                       colour = .data$what)) +
    ggplot2::geom_hline(yintercept = 0, colour = muted, linewidth = 0.4) +
    ggplot2::geom_point(size = 2.6,
                        position = ggplot2::position_dodge(width = 0.5)) +
    ggplot2::scale_colour_manual(values = pal, name = NULL) +
    ggplot2::labs(x = "Periods",
                  y = paste0("Velocity (km per ", u, ")"),
                  title = "Velocity of the centroid and the margins",
                  subtitle = paste0("Positive: ", s$axis, "ward; ",
                                    "between consecutive periods")) +
    theme_enm(base_size, ink, muted)
  if (length(wn) > 1) p <- p + ggplot2::facet_wrap(~weighting)
  p
}

#' Write biotic velocity to files
#'
#' Writes `<prefix>.csv` (velocities per pair of periods and weighting),
#' `<prefix>_positions.csv` (centroid, margins and elevations per period)
#' `<prefix>_shift.png` ([plot_biotic_velocity()]) and, with maps,
#' `<prefix>_maps.tif`.
#'
#' @param x A [biotic_velocity()] result.
#' @param dir Output folder.
#' @param prefix File name prefix.
#' @return The paths of the written files, invisibly.
#' @references Carroll, C., Lawler, J.J., Roberts, D.R., Hamann, A. (2015)
#'   Biotic and climatic velocity identify contrasting areas of
#'   vulnerability to climate change. *PLoS ONE* 10, e0140486.
#'   \doi{10.1371/journal.pone.0140486}
#' @export
#' @examples
#' r0 <- terra::rast(nrows = 30, ncols = 20, xmin = 0, xmax = 2e5,
#'                   ymin = 0, ymax = 3e5, crs = "EPSG:32633")
#' a <- terra::init(r0, 0); a[15:20, 5:15] <- 1
#' b <- terra::init(r0, 0); b[10:15, 5:15] <- 1
#' v <- biotic_velocity(c(a, b), times = c(2000, 2050))
#' write_biotic_velocity(v, tempdir())
write_biotic_velocity <- function(x, dir, prefix = "biotic_velocity") {
  if (!inherits(x, "biotic_velocity")) {
    stop("`x` must come from biotic_velocity().", call. = FALSE)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  f <- function(s) file.path(dir, paste0(prefix, s))
  out <- c(velocity = f(".csv"), positions = f("_positions.csv"),
           plot = f("_shift.png"))
  utils::write.csv(x$velocity, out[["velocity"]], row.names = FALSE)
  utils::write.csv(x$positions, out[["positions"]], row.names = FALSE)
  if (!is.null(x$maps)) {
    out <- c(out, maps = f("_maps.tif"))
    terra::writeRaster(x$maps, out[["maps"]], overwrite = TRUE)
  }
  save_figure(plot_biotic_velocity(x), out[["plot"]])
  invisible(out)
}

# Velocity against the threshold (internal)
velocity_threshold_plot <- function(x, base_size) {
  s <- x$settings
  rules <- s$rules
  if (is.null(rules) || length(rules) < 2) {
    stop("type = \"thresholds\" needs continuous predictions and at least ",
         "two `thresholds`.", call. = FALSE)
  }
  v <- x$velocity[x$velocity$weighting %in% names(rules), , drop = FALSE]
  v <- v[v$pair == (if (any(v$pair == "overall")) "overall" else
    "consecutive"), , drop = FALSE]
  v <- v[!duplicated(v$weighting), , drop = FALSE]
  ends <- s$ends
  cap <- function(z) paste0(toupper(substring(z, 1, 1)), substring(z, 2))
  comp <- if (s$axis == "north") "north_velocity" else "east_velocity"
  meas <- c(stats::setNames(comp, paste0("Centroid (", s$axis,
                                         "ward component)")),
            stats::setNames(paste0(ends[2], "_margin_velocity"),
                            paste0(cap(ends[2]), "ern margin")),
            stats::setNames(paste0(ends[1], "_margin_velocity"),
                            paste0(cap(ends[1]), "ern margin")))
  if (isTRUE(s$analog) && "forward_median" %in% names(v)) {
    meas <- c(meas, "Forward, cell median" = "forward_median",
              "Backward, cell median" = "backward_median")
  }
  d <- do.call(rbind, lapply(names(meas), function(m) {
    data.frame(threshold = unname(rules[v$weighting]), what = m,
               value = v[[meas[[m]]]])
  }))
  d$what <- factor(d$what, names(meas))
  pal <- c("#1b9e77", "#7570b3", "#d95f02", "#e7298a", "#66a61e")
  ggplot2::ggplot(d, ggplot2::aes(.data$threshold, .data$value,
                                  colour = .data$what)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#8a8a86",
                        linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.7, na.rm = TRUE) +
    ggplot2::geom_point(size = 1.8, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = pal[seq_along(meas)], name = NULL) +
    ggplot2::labs(x = "Threshold of suitability",
                  y = paste0("Velocity (km per ", s$time_unit, ")"),
                  title = "Velocity under each threshold",
                  subtitle = paste0(v$from[1], " to ", v$to[1],
                                    "; positive margins and centroid: ",
                                    s$axis, "ward")) +
    theme_enm(base_size, "#3a3a38", "#8a8a86")
}
