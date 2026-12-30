# Checks before modelling: sample size, record years, block size -----------------

#' Are there enough records?
#'
#' Compares the number of records with commonly cited minimum numbers, after
#' filtering and thinning:
#'
#' * at least 14 records for narrow-ranged and 25 for widespread species,
#'   the minimum numbers found by van Proosdij et al. (2016) for real
#'   landscapes (fewer records gave models no better than chance);
#' * at least `per_predictor` (default 10) records per predictor, so that
#'   responses can be estimated without overfitting;
#' * with `k` folds, at least `per_fold` (default 5) records in a fold on
#'   average, or the metrics of the folds are too noisy.
#'
#' With `env`, the records are counted as occupied cells (several records
#' in a cell add no information to a model fitted on that grid) and the
#' share of the valid cells that is occupied is reported as a lower bound
#' of the prevalence.
#'
#' **Limits.** The minimum numbers of van Proosdij et al. (2016) come from
#' simulations with particular landscapes and algorithms; the numbers per
#' predictor and per fold are common conventions. Passing them does not
#' guarantee a good model, and failing them does not make one useless.
#'
#' @param points Records (data.frame, CSV path, `sf` or [terra::SpatVector]),
#'   or their number. Results of a filter or thinning are taken as they are
#'   (see [step_results]).
#' @param env Optional predictor rasters you will model with.
#' @param n_predictors Number of predictors (default: the layers of `env`). Or
#'   the result of [select_variables()].
#' @param k Optional number of cross-validation folds.
#' @param per_predictor,per_fold Records required per predictor and per
#'   fold.
#' @param coords,points_crs Coordinate columns and their CRS.
#' @return A data.frame with `check`, `value`, `required`, `ok` and `note`.
#' @references van Proosdij, A.S.J., Sosef, M.S.M., Wieringa, J.J., Raes, N.
#'   (2016) Minimum required number of specimen records to develop accurate
#'   species distribution models. *Ecography* 39, 542-552.
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 40)
#' check_sample_size(sim$presence, sim$env, k = 5)
#' check_sample_size(18, n_predictors = 6)
check_sample_size <- function(points, env = NULL, n_predictors = NULL,
                              k = NULL, per_predictor = 10, per_fold = 5,
                              coords = NULL, points_crs = "EPSG:4326") {
  prevalence <- NA_real_
  if (is.numeric(points) && length(points) == 1) {
    n <- points
    what <- "records"
  } else {
    p <- as_points(points, coords, points_crs)
    n <- nrow(p)
    what <- "records"
    if (!is.null(env)) {
      r <- as_grid(env)
      if (!terra::same.crs(p, r)) p <- terra::project(p, r)
      cell <- terra::cellFromXY(r, terra::crds(p))
      E <- env_at_cells(r, cell)
      n <- length(unique(cell[stats::complete.cases(E)]))
      what <- "occupied cells with values"
      prevalence <- n / length(valid_cells(r))
      if (is.null(n_predictors)) n_predictors <- terra::nlyr(r)
    }
  }
  rows <- list(
    data.frame(check = paste0("number of ", what), value = n, required = 14,
               ok = n >= 14,
               note = if (n < 14) "too few for a reliable model" else
                 if (n < 25) "enough only for a narrow-ranged species" else
                   "enough also for a widespread species"))
  if (!is.na(prevalence)) {
    rows[[length(rows) + 1]] <- data.frame(
      check = "share of the cells occupied (lower bound of prevalence)",
      value = prevalence, required = NA_real_, ok = NA,
      note = "the more widespread a species, the more records it needs")
  }
  if (inherits(n_predictors, "var_selection") ||
      is.character(n_predictors)) {
    n_predictors <- length(vars_of(n_predictors))
  }
  if (!is.null(n_predictors)) {
    v <- n / n_predictors
    rows[[length(rows) + 1]] <- data.frame(
      check = paste0("records per predictor (", n_predictors, ")"),
      value = v, required = per_predictor, ok = v >= per_predictor,
      note = if (v >= per_predictor) "" else paste0(
        "use at most ", max(1, floor(n / per_predictor)),
        " predictors, or simpler models"))
  }
  if (!is.null(k)) {
    v <- n / k
    rows[[length(rows) + 1]] <- data.frame(
      check = paste0("records per fold (k = ", k, ")"), value = v,
      required = per_fold, ok = v >= per_fold,
      note = if (v >= per_fold) "" else paste0(
        "use at most ", max(2, floor(n / per_fold)), " folds"))
  }
  out <- do.call(rbind, rows)
  out$value <- signif(out$value, 3)
  out
}

# Years as numbers, also from dates ("1985-05-03", "03.05.1985", Date); a
# text with two different years at its ends stays NA (internal)
year_of <- function(v) {
  if (inherits(v, c("Date", "POSIXt"))) {
    return(structure(as.numeric(format(v, "%Y")), from_dates = sum(!is.na(v))))
  }
  y <- as_number(v)
  txt <- trimws(as.character(v))
  i <- which(is.na(y) & !is.na(txt))
  pick <- function(pattern) {
    hit <- grepl(pattern, txt[i])
    out <- rep(NA_real_, length(i))
    out[hit] <- as.numeric(sub(pattern, "\\1", txt[i][hit]))
    out
  }
  first <- pick("^([0-9]{4})[-/.][0-9].*$")
  last <- pick("^.*[0-9][-/.]([0-9]{4})$")
  both <- !is.na(first) & !is.na(last) & first != last
  got <- ifelse(is.na(first), last, first)
  got[both] <- NA
  y[i] <- got
  structure(y, from_dates = sum(!is.na(got)))
}

#' Do the records come from the period of the climate data?
#'
#' Climate layers describe a period (e.g. 1981-2010 for CHELSA V2.1,
#' 1970-2000 for WorldClim 2). Records collected long before or after it
#' may come from places where the climate was different then, or where the
#' species no longer occurs. The function labels every record and prints
#' how many fall inside the period, so that you can decide whether to
#' restrict the records, widen the period with `tolerance`, or choose
#' another climatology.
#'
#' @param points Records (data.frame or CSV path). Results of a filter or
#'   thinning are taken as they are (see [step_results]).
#' @param period First and last year of the climate data.
#' @param year Column with the year of collection (default: `year`). Full
#'   dates (`"1985-05-03"`, `"03.05.1985"` or a date column) give their year.
#' @param tolerance Years before and after the period that still count as
#'   inside.
#' @param verbose Print the summary.
#' @return The records with added columns `period_match` (`"within"`,
#'   `"before"`, `"after"` or `"unknown"`) and `years_outside` (0 within;
#'   negative before, positive after). `attr(, "summary")` holds the
#'   counts, shares and median year of each class.
#' @export
#' @examples
#' occ <- data.frame(lon = 1:6, lat = 50,
#'                   year = c(1950, 1985, 1999, 2012, 2021, NA))
#' m <- match_climate_period(occ, c(1981, 2010))
#' m[m$period_match == "within", ]
match_climate_period <- function(points, period = c(1981, 2010), year = NULL,
                                 tolerance = 0, verbose = TRUE) {
  df <- record_table(points)
  if (length(period) != 2 || period[1] > period[2]) {
    stop("`period` must be the first and the last year, e.g. c(1981, 2010).",
         call. = FALSE)
  }
  if (is.null(year)) year <- find_column(names(df), "year")
  if (is.na(year) || !year %in% names(df)) {
    stop("No year column found: name it in `year`.", call. = FALSE)
  }
  y <- year_of(df[[year]])
  if (attr(y, "from_dates") > 0) {
    message(attr(y, "from_dates"), " year(s) read from full dates in `", year,
            "`.")
  }
  attr(y, "from_dates") <- NULL
  lo <- period[1] - tolerance
  hi <- period[2] + tolerance
  off <- ifelse(y < lo, y - lo, ifelse(y > hi, y - hi, 0))
  cls <- ifelse(is.na(y), "unknown",
                ifelse(off < 0, "before", ifelse(off > 0, "after", "within")))
  df$period_match <- cls
  df$years_outside <- off
  lev <- c("within", "before", "after", "unknown")
  s <- data.frame(period_match = lev,
                  n = as.integer(table(factor(cls, lev))))
  s$share <- round(s$n / nrow(df), 3)
  s$median_year <- vapply(lev, function(k) {
    if (any(cls == k & !is.na(y))) stats::median(y[cls == k]) else NA_real_
  }, numeric(1))
  attr(df, "summary") <- s
  if (verbose) {
    message("Climate period ", period[1], "-", period[2],
            if (tolerance > 0) paste0(" (+/- ", tolerance, " years)"), ": ",
            paste0(s$n, " ", s$period_match, collapse = ", "),
            "; median year of the records: ",
            stats::median(y, na.rm = TRUE))
  }
  df
}

#' A block size for spatial cross-validation
#'
#' Suggests `block_size` for [spatial_folds()] from the distance over which
#' the predictors are spatially autocorrelated: blocks at least that large
#' make the held-out fold nearly independent of the training data (Roberts
#' et al. 2017; Valavi et al. 2019). For each layer the empirical
#' semivariogram is computed from a sample of cells, and its *range* is
#' taken as the shortest distance at which the semivariance reaches
#' `sill_share` (default 95%) of the layer's variance. The suggestion is
#' the median range over the layers, as in `blockCV`.
#'
#' Layers that change steadily across the whole area (a trend, such as
#' temperature from north to south) have no patch size: their range comes
#' out large, of the order of the size of the area, or is not reached
#' within the distances examined (`reached = FALSE`; the longest distance
#' is then reported). If the suggested size leaves too few blocks for the
#' folds, blocks cannot be made independent in this area, and the largest
#' size that still gives each fold enough records is the practical choice
#' (see the warnings of [spatial_folds()]).
#'
#' **Three distances, not one.** The autocorrelation of the predictors is a
#' starting point, but the records and the model's errors can be
#' autocorrelated over other distances (dispersal limitation, history,
#' biotic interactions, sampling), and the folds should also reflect the
#' distance over which the model will be transferred. With `points` the
#' function adds the scale of the records: without `value`, the largest
#' distance up to which the records are more clustered than random points
#' in the same area (the share of record pairs in each distance class is
#' compared with the highest share among `n_null` sets of random points
#' from the cells with values, as in a pair-correlation function); with `value` (e.g. model residuals at the
#' points), the range of the semivariogram of that column. `transfer_km` is
#' the distance you intend to transfer the model over. The suggested
#' `block_size_km` is then the largest of the distances available, so that
#' blocks are independent on every account; `predictor_km` keeps the
#' range of the predictors alone.
#'
#' **Status and limits.** The variogram range follows `blockCV` (Valavi et
#' al. 2019); the comparison of three distances is preENM's, after the
#' review of Roberts et al. (2017). The clustering scale depends on the
#' area of the layers (random points are drawn there) and on sampling
#' bias, which also clusters records.
#'
#' @param env Predictor rasters ([terra::SpatRaster] or file paths).
#' @param n Number of cells sampled (all pairs of them are compared).
#' @param max_km Longest distance examined (default: half the largest
#'   distance between sampled cells).
#' @param n_bins Number of distance classes.
#' @param sill_share Share of the variance that defines the range.
#' @param seed Seed for the sample.
#' @param points Optional records (data.frame with coordinates, CSV path, `sf`
#'   or `SpatVector`); at most 1000 are used (a random sample). Results of a
#'   filter or thinning are taken as they are (see [step_results]).
#' @param value Optional name of a numeric column of `points`, e.g. model
#'   residuals, whose semivariogram range is reported instead of the
#'   clustering of the records.
#' @param transfer_km Optional distance (km) over which the model will be
#'   transferred (e.g. from the calibration area to the projection area).
#' @param n_null Number of random point sets for the clustering envelope.
#' @param coords,points_crs Coordinate columns and CRS of `points`.
#' @return A `block_size` object: a list with `block_size_km` (the
#'   suggestion), `predictor_km` (the median range of the predictors),
#'   `distances` (one row per distance considered: `source`, `km`),
#'   `ranges` (one row per layer: `range_km`, `reached`) and `variogram`
#'   (the semivariance of each layer per distance class, in units of its
#'   variance).
#' @references Roberts, D.R. et al. (2017) Cross-validation strategies for
#'   data with temporal, spatial, hierarchical, or phylogenetic structure.
#'   *Ecography* 40, 913-929. Valavi, R., Elith, J., Lahoz-Monfort, J.J.,
#'   Guillera-Arroita, G. (2019) blockCV: an R package for generating
#'   spatially or environmentally separated folds for k-fold
#'   cross-validation of species distribution models. *Methods in Ecology
#'   and Evolution* 10, 225-232.
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' b <- suggest_block_size(sim$env, n = 1000)
#' b
#' # folds <- spatial_folds(points, k = 5, block_size = b$block_size_km)
suggest_block_size <- function(env, n = 2000, max_km = NULL, n_bins = 30,
                               sill_share = 0.95, seed = 1, points = NULL,
                               value = NULL, transfer_km = NULL, n_null = 19,
                               coords = NULL, points_crs = "EPSG:4326") {
  r <- as_grid(env)
  vars <- names(r)
  valid <- valid_cells(r)
  if (length(valid) < 30) stop("Fewer than 30 cells with values.",
                               call. = FALSE)
  s <- with_seed(seed, sort(valid[sample.int(length(valid),
                                             min(length(valid), n))]))
  Z <- read_cells(r, s)
  p <- terra::vect(terra::xyFromCell(r, s), crs = terra::crs(r))
  if (terra::is.lonlat(r)) {
    ll <- terra::crds(p)
    p <- terra::project(p, sprintf(paste0(
      "+proj=laea +lat_0=%.4f +lon_0=%.4f +x_0=0 +y_0=0 +datum=WGS84 ",
      "+units=m +no_defs"), mean(ll[, 2]), mean(ll[, 1])))
  }
  d <- as.vector(stats::dist(terra::crds(p))) * unit_m(p) / 1000
  if (is.null(max_km)) max_km <- max(d) / 2
  use <- d <= max_km
  breaks <- seq(0, max_km, length.out = n_bins + 1)
  bin <- findInterval(d[use], breaks, rightmost.closed = TRUE)
  mid <- (breaks[-1] + breaks[-length(breaks)]) / 2
  npair <- tabulate(bin, n_bins)
  vg <- do.call(rbind, lapply(seq_along(vars), function(j) {
    z <- Z[, j]
    v <- stats::var(z)
    # squared differences of all pairs, in the order of dist()
    g <- as.vector(stats::dist(z))[use]^2 / 2
    gamma <- as.vector(tapply(g, factor(bin, seq_len(n_bins)), mean))
    data.frame(layer = vars[j], distance_km = mid, pairs = npair,
               semivariance = if (v > 0) gamma / v else NA_real_)
  }))
  ranges <- do.call(rbind, lapply(vars, function(v) {
    x <- vg[vg$layer == v & vg$pairs > 0, ]
    hit <- which(x$semivariance >= sill_share)
    data.frame(layer = v,
               range_km = if (length(hit)) x$distance_km[hit[1]] else
                 if (all(is.na(x$semivariance))) NA_real_ else max_km,
               reached = length(hit) > 0)
  }))
  pred_km <- signif(stats::median(ranges$range_km, na.rm = TRUE), 3)
  dist_tab <- data.frame(source = "predictors (median variogram range)",
                         km = pred_km, stringsAsFactors = FALSE)
  if (!is.null(points)) {
    rp <- read_points(points, coords, points_crs)
    pt <- rp$points
    if (!is.null(value)) {
      vals <- rp$data[[value]]
      if (is.null(vals) || !is.numeric(vals)) {
        stop("`value` must name a numeric column of `points`.", call. = FALSE)
      }
    }
    if (!terra::same.crs(pt, r)) pt <- terra::project(pt, r)
    keep <- with_seed(seed, sort(sample.int(nrow(pt), min(nrow(pt), 1000))))
    pxy <- to_km(terra::crds(pt)[keep, , drop = FALSE], terra::is.lonlat(r),
                 unit_m(r))
    if (!is.null(value)) {
      vr <- variogram_range(pxy, vals[keep], n_bins, max_km, sill_share)
      dist_tab <- rbind(dist_tab, data.frame(
        source = paste0("`", value, "` at the records (variogram range)"),
        km = signif(vr, 3)))
    } else {
      cr <- with_seed(seed, clustering_range(pxy, r, valid, n_bins, max_km,
                                             n_null))
      dist_tab <- rbind(dist_tab, data.frame(
        source = "records (clustered beyond random up to)",
        km = signif(cr, 3)))
    }
  }
  if (!is.null(transfer_km)) {
    dist_tab <- rbind(dist_tab, data.frame(
      source = "intended transfer distance", km = transfer_km))
  }
  out <- list(block_size_km = if (nrow(dist_tab) > 1)
                max(dist_tab$km, na.rm = TRUE) else pred_km,
              predictor_km = pred_km, distances = dist_tab,
              ranges = ranges, variogram = vg,
              settings = list(n = length(s), max_km = max_km,
                              sill_share = sill_share))
  class(out) <- "block_size"
  out
}

# Coordinates in km (internal): equal-area projection centred on the
# points when they are longitude/latitude; `unit` = metres per map unit
to_km <- function(xy, lonlat, unit = 1) {
  xy <- as.matrix(xy)
  if (lonlat) {
    laea <- sprintf(paste0("+proj=laea +lat_0=%.4f +lon_0=%.4f +x_0=0 ",
                           "+y_0=0 +datum=WGS84 +units=m +no_defs"),
                    mean(xy[, 2]), mean(xy[, 1]))
    xy <- terra::crds(terra::project(terra::vect(xy, crs = "EPSG:4326"),
                                     laea))
    unit <- 1
  }
  xy * unit / 1000
}

# Range of the semivariogram of z at points (internal)
variogram_range <- function(xy, z, n_bins, max_km, sill_share) {
  ok <- is.finite(z)
  xy <- xy[ok, , drop = FALSE]
  z <- z[ok]
  if (length(z) < 10 || stats::var(z) == 0) return(NA_real_)
  d <- as.vector(stats::dist(xy))
  g <- as.vector(stats::dist(z))^2 / 2
  use <- d <= max_km
  breaks <- seq(0, max_km, length.out = n_bins + 1)
  bin <- findInterval(d[use], breaks, rightmost.closed = TRUE)
  gamma <- as.vector(tapply(g[use], factor(bin, seq_len(n_bins)), mean)) /
    stats::var(z)
  mid <- (breaks[-1] + breaks[-length(breaks)]) / 2
  hit <- which(gamma >= sill_share)
  if (length(hit)) mid[hit[1]] else max_km
}

# Largest distance up to which the records are more clustered than random
# points in the same area (internal): the share of pairs in each distance
# class (a pair-correlation function), against the highest share among
# n_null random sets; cumulative shares would carry the excess of short
# pairs to every longer distance
clustering_range <- function(pxy, r, valid, n_bins, max_km, n_null) {
  n <- nrow(pxy)
  if (n < 10) return(NA_real_)
  edges <- seq(0, max_km, length.out = n_bins + 1)
  breaks <- edges[-1]
  share <- function(xy) {
    d <- as.vector(stats::dist(xy))
    tabulate(findInterval(d, edges, left.open = TRUE), n_bins) / length(d)
  }
  obs <- share(pxy)
  null <- vapply(seq_len(n_null), function(i) {
    cells <- valid[sample_by_area(r, valid, n)]
    share(to_km(terra::xyFromCell(r, cells), terra::is.lonlat(r), unit_m(r)))
  }, numeric(length(breaks)))
  above <- obs > apply(null, 1, max)
  if (!above[1]) return(0)
  breaks[if (all(above)) length(above) else which(!above)[1] - 1]
}

#' @export
print.block_size <- function(x, ...) {
  cat("Suggested block size: ", x$block_size_km, " km\n", sep = "")
  in_short(short_block(x))
  if (!is.null(x$distances) && nrow(x$distances) > 1) {
    cat("The largest of these distances, so that blocks are independent ",
        "on every account:\n", sep = "")
    for (i in seq_len(nrow(x$distances))) {
      cat("  - ", x$distances$source[i], ": ", x$distances$km[i], " km\n",
          sep = "")
    }
    if (any(x$distances$km == 0, na.rm = TRUE)) {
      cat("  (0 km: the records are not more clustered than random points ",
          "at any distance examined)\n", sep = "")
    }
  }
  cat("Predictors: median range ", x$predictor_km, " km over ",
      nrow(x$ranges), " layers (", x$settings$n, " cells, distances up to ",
      signif(x$settings$max_km, 3), " km)\n", sep = "")
  if (any(!x$ranges$reached, na.rm = TRUE)) {
    cat("  Range not reached within that distance: ",
        paste(x$ranges$layer[!x$ranges$reached], collapse = ", "), "\n",
        sep = "")
  }
  r <- x$ranges
  r$range_km <- signif(r$range_km, 3)
  print(r, row.names = FALSE)
  invisible(x)
}
