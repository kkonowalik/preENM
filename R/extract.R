# Reading and harmonising inputs ------------------------------------------------

#' Read model predictions as a SpatRaster
#'
#' Accepts the many ways a user may hold model output and returns a single
#' multi-layer [terra::SpatRaster] with one named layer per model.
#'
#' @param models One of:
#'   * a [terra::SpatRaster] (each layer is treated as one model),
#'   * a character vector of file paths (e.g. GeoTIFF / ASCII grids exported
#'     from Maxent, biomod2, ENMeval, QGIS, ...),
#'   * a (named) list mixing `SpatRaster` objects and file paths,
#'   * a legacy `raster::RasterLayer`/`RasterStack` (converted with
#'     [terra::rast()]).
#' @return A named list of single-layer `SpatRaster`s.
#' @keywords internal
#' @noRd
as_model_list <- function(models) {
  if (inherits(models, c("RasterLayer", "RasterStack", "RasterBrick"))) {
    models <- terra::rast(models)
  }
  if (inherits(models, "SpatRaster")) {
    out <- lapply(seq_len(terra::nlyr(models)), function(i) models[[i]])
    names(out) <- names(models)
  } else if (is.character(models)) {
    nms <- names(models)
    if (is.null(nms)) nms <- sub("\\.[^.]*$", "", basename(models))
    out <- lapply(models, terra::rast)
    out <- lapply(out, function(r) {
      if (terra::nlyr(r) > 1) {
        warning("A file has several layers; only the first one is used.",
                call. = FALSE)
        r <- r[[1]]
      }
      r
    })
    names(out) <- nms
  } else if (is.list(models)) {
    out <- lapply(models, function(m) {
      if (is.character(m)) m <- terra::rast(m)
      if (inherits(m, c("RasterLayer", "RasterStack", "RasterBrick"))) {
        m <- terra::rast(m)
      }
      if (!inherits(m, "SpatRaster")) {
        stop("Every element of `models` must be a SpatRaster or a file path.",
             call. = FALSE)
      }
      m[[1]]
    })
    nms <- names(models)
    if (is.null(nms) || any(nms == "")) {
      auto <- vapply(out, function(r) names(r)[1], character(1))
      nms <- if (is.null(nms)) auto else ifelse(nms == "", auto, nms)
    }
    names(out) <- nms
  } else {
    stop("`models` must be a SpatRaster, file path(s) or a list of them.",
         call. = FALSE)
  }
  if (anyDuplicated(names(out))) names(out) <- make.unique(names(out))
  out
}

#' Read occurrence points as a SpatVector
#'
#' @param x A data.frame / matrix with coordinates, a path to a CSV file,
#'   an `sf` object or a [terra::SpatVector] of points.
#' @param coords Optional character vector of length 2 giving the names of
#'   the x (longitude) and y (latitude) columns. If `NULL`, common names such
#'   as `lon/lat`, `longitude/latitude`, `x/y` or `decimalLongitude/
#'   decimalLatitude` (GBIF) are detected automatically.
#' @param crs Coordinate reference system of tabular coordinates. Defaults to
#'   WGS84 longitude/latitude (`"EPSG:4326"`).
#' @keywords internal
#' @noRd
as_points <- function(x, coords = NULL, crs = "EPSG:4326") {
  read_points(x, coords, crs)$points
}

# Points together with their table (internal). Rows without coordinates are
# left out, with a message. Returns `points` (SpatVector), `data` (the other
# columns, one row per point kept), `kept` (the rows of `x` that were kept),
# `n` (the rows of `x`), and the `coords` and `crs` used. Whoever uses anything
# else that belongs to the rows of `x` (a column, folds, weights) must take it
# from `data`, or through `per_point()`, so that values and points stay
# together. Points without a CRS get `crs`, as the coordinates of a table do.
read_points <- function(x, coords = NULL, crs = "EPSG:4326") {
  src <- records_source(x, coords, crs)
  x <- src$data
  coords <- src$coords
  crs <- src$crs
  if (inherits(x, c("sf", "SpatialPointsDataFrame", "SpatialPoints"))) {
    x <- terra::vect(x)
  }
  if (inherits(x, "SpatVector")) {
    n <- nrow(x)
    kept <- seq_len(n)
    if (n && terra::geomtype(x) == "points" &&
        any(!is.finite(terra::crds(x)))) {
      g <- terra::geom(x)
      kept <- sort(unique(g[is.finite(g[, "x"]) & is.finite(g[, "y"]),
                            "geom"]))
      report_no_coords(n, length(kept))
      x <- x[kept]
    }
    x <- points_with_crs(x, crs)
    return(list(points = x, data = as.data.frame(x), kept = kept, n = n,
                coords = NULL, crs = terra::crs(x)))
  }
  if (is.character(x) && length(x) == 1) {
    x <- utils::type.convert(read_any_csv(x), as.is = TRUE,
                             numerals = "no.loss")
  }
  if (is.matrix(x)) x <- as.data.frame(x)
  if (!is.data.frame(x)) {
    stop("Points must be a data.frame, matrix, CSV path, sf or SpatVector.",
         call. = FALSE)
  }
  if (is.null(coords)) coords <- guess_coords(names(x))
  if (!all(coords %in% names(x))) {
    stop("Coordinate columns not found: ",
         paste(setdiff(coords, names(x)), collapse = ", "), call. = FALSE)
  }
  xy <- data.frame(x = as_number(x[[coords[1]]]),
                   y = as_number(x[[coords[2]]]))
  kept <- which(is.finite(xy$x) & is.finite(xy$y))
  report_no_coords(nrow(x), length(kept))
  list(points = terra::vect(xy[kept, , drop = FALSE], geom = c("x", "y"),
                            crs = crs),
       data = as.data.frame(x)[kept, , drop = FALSE], kept = kept,
       n = nrow(x), coords = coords, crs = crs)
}

# Points without a CRS are read in the CRS given for tables (internal), which
# is longitude and latitude by default; coordinates that cannot be in it stop
points_with_crs <- function(v, crs = "EPSG:4326") {
  own <- terra::crs(v)
  if (!is.na(own) && nzchar(own)) return(v)
  terra::crs(v) <- crs
  if (nrow(v) && suppressWarnings(terra::is.lonlat(v))) {
    e <- as.vector(terra::ext(v))
    if (e[1] < -180.001 || e[2] > 360.001 || e[3] < -90.001 ||
        e[4] > 90.001) {
      stop("The points have no CRS and their coordinates are not longitude ",
           "and latitude: set their CRS, e.g. sf::st_crs(x) <- 3035.",
           call. = FALSE)
    }
  }
  v
}

# Longitude and latitude of points in any supported form: a table, a CSV
# path, an sf object or a SpatVector (internal). Rows without coordinates are
# left out by read_points(). Points without a CRS are taken to be in
# longitude and latitude already and are returned as they are.
lonlat_of <- function(x, coords = NULL, points_crs = "EPSG:4326") {
  v <- read_points(x, coords, points_crs)$points
  cr <- terra::crs(v)
  if (!is.na(cr) && nzchar(cr) && !terra::same.crs(v, "EPSG:4326")) {
    v <- terra::project(v, "EPSG:4326")
  }
  terra::crds(v)
}

# Say how many points have no coordinates; stop when none has (internal)
report_no_coords <- function(n, n_kept) {
  if (!n_kept) {
    stop("No points with coordinates (", n, " row(s) given, none with ",
         "both coordinates).", call. = FALSE)
  }
  if (n_kept < n) {
    message(n - n_kept, " of ", n, " points have no coordinates and were ",
            "left out.")
  }
  invisible(NULL)
}

# A vector that belongs to the rows of the points given, for the points kept
# by read_points() (internal): one value per row given, or one per point with
# coordinates
per_point <- function(v, rp, name) {
  if (is.null(v)) return(NULL)
  if (length(v) == rp$n) return(v[rp$kept])
  if (length(v) == length(rp$kept)) return(v)
  stop("`", name, "` must have one value per point (", rp$n, ").",
       call. = FALSE)
}

# The reverse (internal): one value per row given, NA without coordinates
per_row <- function(v, rp) {
  if (length(rp$kept) == rp$n) return(v)
  out <- rep(v[NA_integer_], rp$n)
  out[rp$kept] <- v
  out
}

# The old name `crs` for the CRS of input coordinates (internal): still
# accepted, with a deprecation warning naming the calling function
crs_alias <- function(crs, points_crs) {
  if (is.null(crs)) return(points_crs)
  fn <- tryCatch(as.character(sys.call(-1)[[1]])[1], error = function(e) "")
  warning("`crs` is deprecated in ", fn, "(): use `points_crs` for the CRS ",
          "of the input coordinates. `crs` now names only a working or ",
          "output projection.", call. = FALSE)
  crs
}

guess_coords <- function(nms) {
  low <- tolower(nms)
  # standard lon/lat first (e.g. merge_occurrences() output, which may also
  # keep the original GBIF columns), then common alternatives
  candidates <- list(
    c("lon", "lat"),
    c("longitude", "latitude"),
    c("decimallongitude", "decimallatitude"),
    c("long", "lat"),
    c("lng", "lat"),
    c("x_long", "y_lat"),
    c("x", "y")
  )
  for (cand in candidates) {
    if (all(cand %in% low)) return(nms[match(cand, low)])
  }
  stop("Could not detect coordinate columns. Please supply ",
       "`coords = c(\"<x/longitude column>\", \"<y/latitude column>\")`.\n",
       "Available columns: ", paste(nms, collapse = ", "), call. = FALSE)
}

#' Extract model predictions at presence and absence/background points
#'
#' Builds the observation/prediction table that all evaluation metrics are
#' computed from. Points are re-projected to each raster's CRS when needed,
#' and presences and absences may be in different CRSs. Coordinates may be
#' written with a decimal point or a decimal comma.
#'
#' @section Prediction scales:
#' Algorithms write their output on different scales (0-1, 0-100, 0-1000).
#' Every function of preENM with a `rescale` argument treats them alike:
#'
#' * **Different models** (the columns of an evaluation table, the members
#'   of an ensemble) may be on different scales, so each is judged on its
#'   own.
#' * **Predictions of one model** (its periods, scenarios, replicates, null
#'   models and new data) are on one scale, so they are judged together,
#'   from the largest value of all of them, and divided by one number. A
#'   poor future whose values stay below 100 on the 0-1000 scale is thus not
#'   mistaken for one on 0-100.
#' * The largest value is that of the values used and, for rasters, of the
#'   range stored with the file, where there is one.
#' * Up to 1.5 is read as the 0-1 scale, because some models predict
#'   slightly above 1; above 1.5 up to 100 is read as 0-100, and up to 1000
#'   as 0-1000. The limit of 1.5 is a preENM default, not from the
#'   literature. Negative values or values above 1000 (e.g. raw Maxent
#'   output) cannot be recognised and are left as they are, with a warning.
#'
#' * **Thresholds** may be given on 0-1, as [thresholds()] writes them, or on
#'   the scale of the model: those of one model are judged together, and when
#'   the largest is above 1.5 they are divided like its predictions.
#'
#' The guess can be wrong: a model on 0-1000 whose values all stay below 100
#' looks like one on 0-100. Doubtful cases give a warning, the message says
#' which scale was used, and `rescale = 1000` (or 100, or 1) settles it.
#'
#' @param models Model predictions: a [terra::SpatRaster] (one layer per
#'   model), file path(s) to rasters, or a named list of these.
#' @param presence Presence points (data.frame, CSV path, `sf` or
#'   `SpatVector`). Results of a filter or thinning are taken as they are (see
#'   [step_results]).
#' @param absence Absence points or, for presence-only data, background /
#'   pseudo-absence points (same formats as `presence`).
#' @param coords Optional names of the x/longitude and y/latitude columns
#'   when points are tabular. Detected automatically if `NULL`.
#' @param points_crs CRS of tabular coordinates (default WGS84,
#'   `"EPSG:4326"`).
#' @param crs Deprecated: the former name of `points_crs`, still accepted
#'   with a warning.
#' @param na_action How to handle points that fall on `NA` cells.
#'   `"common"` (default) drops a point for *all* models if it is `NA` in any
#'   model, so every model is evaluated on exactly the same points (a fair
#'   comparison). `"per_model"` keeps points independently for each model
#'   (this reproduces the original 2021 script).
#' @param rescale Bring predictions to the 0-1 scale. `TRUE` (default)
#'   recognises the scale of each model (0-1, 0-100 or 0-1000) from its
#'   largest value and divides by 100 or 1000, with a message. A number
#'   states the scale instead: the value that means 1, e.g. `rescale =
#'   1000` for biomod2, or one number per model, e.g. `c(GLM = 1, RF =
#'   1000)`. `FALSE` keeps the values and warns when they are not on 0-1.
#'   See *Prediction scales*.
#' @return A data.frame with columns `obs` (1 = presence, 0 = absence) and one
#'   column of predicted values per model. Attribute `"n_dropped"` holds the
#'   number of points removed because of `NA` predictions, `"n_no_coords"`
#'   the number left out because they have no coordinates, and `"scales"`
#'   the recognised scale of each model and what it was divided by.
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' tab <- extract_predictions(sim$models, sim$presence, sim$absence)
#' head(tab)
extract_predictions <- function(models, presence, absence, coords = NULL,
                                points_crs = "EPSG:4326",
                                na_action = c("common", "per_model"),
                                rescale = TRUE, crs = NULL) {
  points_crs <- crs_alias(crs, points_crs)
  na_action <- match.arg(na_action)
  mods <- as_model_list(models)
  tab <- predictions_at(mods, presence, absence, coords, points_crs, na_action)
  # the scale is judged from the points and the stored range of each raster
  rescale_table(tab, rescale, ranges = do.call(rbind, lapply(
    mods, function(r) layer_ranges(r)[1, ])))
}

# The table of extract_predictions() with the values as they are in the
# rasters (internal); `mods` from as_model_list()
predictions_at <- function(mods, presence, absence, coords, points_crs,
                           na_action = "common") {
  empty <- function(p) {
    (is.data.frame(p) || inherits(p, "SpatVector")) && nrow(p) == 0
  }
  if (empty(presence)) stop("No presence points given.", call. = FALSE)
  if (empty(absence)) {
    stop("No absence or background points given: discrimination and ",
         "error metrics need both classes.", call. = FALSE)
  }
  rp <- read_points(presence, coords, points_crs)
  ra <- read_points(absence, coords, points_crs)
  pres <- rp$points
  abs <- ra$points
  known <- function(v) !is.na(terra::crs(v)) && terra::crs(v) != ""
  if (known(pres) && known(abs) && !terra::same.crs(pres, abs)) {
    abs <- terra::project(abs, pres)
  }
  pts <- rbind(pres, abs)
  obs <- c(rep(1L, nrow(pres)), rep(0L, nrow(abs)))

  vals <- lapply(mods, function(r) {
    p <- pts
    if (!is.na(terra::crs(r)) && terra::crs(r) != "" &&
        !is.na(terra::crs(p)) && terra::crs(p) != "" &&
        !terra::same.crs(r, p)) {
      p <- terra::project(p, r)
    }
    terra::extract(r, p, ID = FALSE)[[1]]
  })
  tab <- data.frame(obs = obs, vals, check.names = FALSE)
  names(tab) <- c("obs", names(mods))

  n_before <- nrow(tab)
  xy <- terra::crds(pts)
  lonlat <- terra::is.lonlat(pts)
  if (na_action == "common") {
    keep <- stats::complete.cases(tab)
    tab <- tab[keep, , drop = FALSE]
    xy <- xy[keep, , drop = FALSE]
  }
  dropped <- n_before - nrow(tab)
  if (dropped > 0) {
    message(dropped, " point(s) fell on NA cells (e.g. outside the raster) ",
            "and were removed.")
  }
  rownames(tab) <- NULL
  attr(tab, "n_dropped") <- dropped
  attr(tab, "n_no_coords") <- rp$n - nrow(pres) + ra$n - nrow(abs)
  attr(tab, "xy") <- xy
  attr(tab, "lonlat") <- lonlat
  tab
}

check_prediction_scale <- function(preds) {
  rng <- range(unlist(preds), na.rm = TRUE)
  if (rng[1] < 0 || rng[2] > 1) {
    warning("Some predictions lie outside [0, 1] (range: ",
            signif(rng[1], 3), " to ", signif(rng[2], 3), "). MAE and bias ",
            "assume probability-like suitability values; consider rescaling ",
            "(e.g. Maxent 'cloglog'/'logistic' output).", call. = FALSE)
  }
  invisible(NULL)
}
