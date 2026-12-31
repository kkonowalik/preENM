#' The result of one step as the input of the next
#'
#' The functions of preENM take each other's results as they are, so nothing
#' has to be unpacked, converted or typed again between two steps. This page
#' lists what each kind of argument accepts.
#'
#' | Argument | Accepts |
#' |---|---|
#' | records (`points`, `records`, `presence`, `presences`, `target`, `focal`, `occurrences`, ...) | a data.frame or tibble with coordinates, a CSV path, `sf`, [terra::SpatVector]; or the result of [filter_occurrences()], [thin_environment()] or [thin_distance()], of which the kept records are used, as by [kept()] |
#' | an area (`m`, `region`, `add`, `exclude`, `barrier`, ...) | polygons (`sf`, [terra::SpatVector], a path), a [terra::ext()] in longitude and latitude; or the result of [delimit_m()], [m_minimal()] or [survey_area()]. Of [m_scenarios()], choose one: `x$areas[["name"]]` |
#' | a region of longitude and latitude (`extent`) | `c(xmin, xmax, ymin, ymax)` or anything with an extent: a raster, polygons, an `m_area` |
#' | a linking distance (`link_km`) | a number of km, or the result of [linking_distance()] or [delimit_m()] |
#' | a block size (`block_size`) | a number of km, or the result of [suggest_block_size()] |
#' | predictors (`vars`, `variables`, `n_predictors`) | names, or the result of [select_variables()] or [best_sets()], of which the suggested set is taken: the best set of the largest size. For a raster: `env[[kept(vs)]]` |
#' | prediction maps (`models`, `predictions`, `projections`, `pool`, `suitability`, `newdata`, the `x` of [range_metrics()], [prediction_overlap()] and other functions of maps) | a [terra::SpatRaster], raster files, a named list of maps; or the result of [ensemble_models()] (the ensemble), [recalibrate()] with a raster (the recalibrated map), [read_maxent()] (its grids) or [coordinate_spread()] (the mean). Every layer of a file counts. Models, projections to partition and replicates may also be given as folders |
#' | the evaluation of the models (`x` of [select_models()], `evaluation`) | the result of [evaluate_models()], whose criteria and tolerance are kept, [evaluate_cv()] or [temporal_validation()] |
#' | evaluation points (`data`) | the table of [extract_predictions()], which remembers where its points are |
#' | a threshold (`threshold`, `thresholds`, `suitability_threshold`) | a number, or the result of [thresholds()]; where one number is needed and the table has several rules, `maxSSS` is taken, with a message. On 0-1 or on the scale of the model (see the section "Prediction scales" of [extract_predictions()]) |
#'
#' **Coordinates.** Columns are recognised by their names or named in
#' `coords`; tables are read in `points_crs` (longitude and latitude by
#' default), as are `sf` and `SpatVector` points without a CRS. Results
#' remember the columns and the CRS they were made with. When a function
#' returns the records it was given as `sf` or `SpatVector`, they come back
#' as a table with `lon` and `lat` in degrees.
#'
#' **Units.** A projected map may be in metres, kilometres or feet: the unit
#' is read from its CRS, and distances and areas are given in km and km2. A
#' map without a CRS is read as metres where a function accepts one.
#'
#' For example, the ranges of two ensembles are compared with
#' `range_metrics(list(present = ens1, future = ens2), thresholds = 0.5)`.
#'
#' **What is not taken.** An area is not a raster: where a raster is needed,
#' give `crop_to_m(env, m)`. [jitter_uncertainty()] and [null_occurrences()]
#' give several datasets, not one: run the next step for each, e.g.
#' `lapply(j$replicates, thin_by_cell, raster = env)`. [m_report()],
#' [odmap_table()] and [rmm_table()] describe how M was delimited, so their
#' `m` must come from [delimit_m()].
#'
#' @name step_results
#' @aliases step_results
#' @seealso [kept()] to take the records out, e.g. to write or change them.
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' th <- thin_environment(sim$presence, sim$env, seed = 1, verbose = FALSE)
#' m <- delimit_m(th, link_km = 120)            # the thinned records
#' env_m <- crop_to_m(sim$env, m)               # M itself
#' bs <- suggest_block_size(env_m, points = th, n = 500)
#' folds <- spatial_folds(th, k = 3, block_size = bs, seed = 1)
#' table(folds)
NULL

# The result of one step as the input of the next (internal) --------------------
#
# Every function that takes records, maps, an area, an extent, a linking distance, a
# block size, a set of variables or a threshold reads it through one of the
# helpers below, so that the result of the function that made it can be given
# as it is.

# Records in a result of another function, with the coordinate columns and CRS
# known to that function (NULL = as given by the user). Anything else is
# returned unchanged in `data`.
records_in <- function(x) {
  if (inherits(x, "occ_filter")) {
    return(list(data = kept(x), coords = NULL, crs = NULL))
  }
  if (inherits(x, "env_thinning")) {
    # thin_environment() adds the longitude and latitude it used
    d <- kept(x)
    own <- all(c("lon", "lat") %in% names(d))
    return(list(data = d, coords = if (own) c("lon", "lat"),
                crs = if (own) "EPSG:4326"))
  }
  if (inherits(x, "distance_thinning")) {
    return(list(data = kept(x), coords = x$settings$coords,
                crs = x$settings$points_crs))
  }
  if (inherits(x, "jittered_records")) {
    stop("jitter_uncertainty() gives several replicates of the records, not ",
         "one set: run the step for each of them, e.g. ",
         "lapply(x$replicates, function(d) ...).", call. = FALSE)
  }
  if (inherits(x, "null_occurrences")) {
    stop("null_occurrences() gives several sets of points: run the step for ",
         "each of them, e.g. x[[1]].", call. = FALSE)
  }
  if (inherits(x, c("m_area", "m_scenarios", "m_minimal", "survey_area"))) {
    stop("This is an accessible area or a survey area, not a set of records.",
         call. = FALSE)
  }
  list(data = x, coords = NULL, crs = NULL)
}

record_results <- c("occ_filter", "env_thinning", "distance_thinning",
                    "jittered_records", "null_occurrences", "m_area",
                    "m_scenarios", "m_minimal", "survey_area")

# The same as a table (internal), for functions that read more than points
plain_records <- function(x) records_in(x)$data

# Records as a table with all their columns (internal), for functions that
# return the table: a result of another step, a CSV path, a table, or points as
# sf or SpatVector, whose longitude and latitude are added as `lon` and `lat`
record_table <- function(x) {
  x <- plain_records(x)
  if (is.character(x) && length(x) == 1) x <- read_any_csv(x)
  if (inherits(x, c("sf", "sfc", "SpatVector"))) {
    rp <- read_points(x)
    xy <- lonlat_of(rp$points)
    d <- rp$data[!names(rp$data) %in% c("lon", "lat")]
    return(data.frame(d, lon = xy[, 1], lat = xy[, 2], check.names = FALSE,
                      stringsAsFactors = FALSE))
  }
  as.data.frame(x, stringsAsFactors = FALSE)
}

# Columns and CRS to read `x` with: the user's when columns are named, else
# those the result knows (internal)
records_source <- function(x, coords, points_crs) {
  s <- records_in(x)
  if (is.null(coords)) {
    coords <- s$coords
    if (!is.null(s$crs)) points_crs <- s$crs
  }
  list(data = s$data, coords = coords, crs = points_crs)
}

# The same as a table with the columns and the CRS of its coordinates
# (internal), for functions that return the table with changes: every row is
# kept, with or without coordinates
table_source <- function(x, coords = NULL, points_crs = "EPSG:4326") {
  s <- records_source(x, coords, points_crs)
  if (inherits(s$data, c("sf", "sfc", "SpatVector"))) {
    return(list(data = record_table(s$data), coords = c("lon", "lat"),
                crs = "EPSG:4326"))
  }
  d <- record_table(s$data)
  list(data = d,
       coords = if (is.null(s$coords)) guess_coords(names(d)) else s$coords,
       crs = s$crs)
}

# An area: M, a minimal or survey area, or an extent, as polygons; anything
# else unchanged (internal)
area_in <- function(x, what = "region") {
  if (inherits(x, c("m_area", "m_minimal", "survey_area"))) {
    if (is.null(x$m)) {
      stop("`", what, "` holds no area (the environment did not stabilise; ",
           "see m_minimal()).", call. = FALSE)
    }
    if (inherits(x, "survey_area")) return(sf::st_geometry(x$area))
    return(sf::st_geometry(x$m))
  }
  if (inherits(x, "m_scenarios")) {
    stop("`", what, "` holds ", length(x$areas), " areas: choose one, e.g. ",
         "x$areas[[\"", names(x$areas)[1], "\"]].", call. = FALSE)
  }
  if (inherits(x, "SpatExtent")) {
    e <- as.vector(x)
    if (e[1] < -180.001 || e[2] > 360.001 || e[3] < -90.001 ||
        e[4] > 90.001) {
      stop("`", what, "` is an extent without a CRS, and not in longitude ",
           "and latitude: give polygons.", call. = FALSE)
    }
    return(box_ll(e))
  }
  x
}

# A linking distance in km: a number, or the L of linking_distance() or
# delimit_m() (internal)
link_of <- function(x) {
  if (is.null(x)) return(NULL)
  if (inherits(x, c("m_area", "m_scenarios"))) x <- x$linking
  if (inherits(x, "m_linking")) x <- x$L
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x <= 0) {
    stop("`link_km` must be one distance in km, or the result of ",
         "linking_distance() or delimit_m().", call. = FALSE)
  }
  x
}

# A block size in km: a number, or the result of suggest_block_size()
# (internal)
block_of <- function(x) {
  if (inherits(x, "block_size")) x$block_size_km else x
}

# Names of predictors: a vector, one string of names separated by spaces (a
# row of best_sets()), a table of best_sets() or a variable selection, of
# which the suggested set is taken: the best of the largest size (internal)
vars_of <- function(x, layers = NULL) {
  if (is.null(x)) return(NULL)
  if (inherits(x, "var_selection")) return(kept(x))
  if (is.data.frame(x) && "set" %in% names(x)) {
    if ("n_vars" %in% names(x)) x <- suggested_set(x)
    x <- as.character(x$set[1])
  }
  if (is.character(x) && length(x) == 1 && grepl(" ", x, fixed = TRUE) &&
      !x %in% layers) {
    x <- strsplit(trimws(x), " +")[[1]]
  }
  x
}

# The named layers of a raster, with a clear error (internal)
pick_layers <- function(r, vars) {
  miss <- setdiff(vars, names(r))
  if (length(miss)) {
    stop("Not among the layers: ", paste(miss, collapse = ", "), ".",
         call. = FALSE)
  }
  r[[vars]]
}

# One threshold: a number, or a table of thresholds(), of which the rule
# maxSSS is taken when there are several (internal)
threshold_of <- function(x) {
  if (!inherits(x, "enm_thresholds")) return(x)
  if ("model" %in% names(x) && length(unique(x$model)) > 1) {
    stop("The threshold table has several models: give the rows of one of ",
         "them.", call. = FALSE)
  }
  if (nrow(x) == 1) return(x$threshold)
  i <- match(c("maxSSS", "maxTSS"), x$rule)
  i <- c(i[!is.na(i)], 1)[1]
  message("Threshold: ", signif(x$threshold[i], 3), " (rule ", x$rule[i],
          "; give one row of the table for another).")
  x$threshold[i]
}

# Thresholds of several models as a named vector: numbers unchanged, or a
# table of thresholds(), one rule for all models as in threshold_of() (internal)
thresholds_of <- function(x) {
  if (!inherits(x, "enm_thresholds")) return(x)
  if (!"model" %in% names(x)) return(threshold_of(x))
  mods <- unique(as.character(x$model))
  if (anyDuplicated(x$model)) {
    rules <- Reduce(intersect, split(as.character(x$rule), x$model))
    r <- c(intersect(c("maxSSS", "maxTSS"), rules), rules)[1]
    if (is.na(r)) {
      stop("The threshold table has no rule that all its models share.",
           call. = FALSE)
    }
    message("Thresholds: rule ", r, " (give the rows of one rule for ",
            "another).")
    x <- x[x$rule == r, , drop = FALSE]
  }
  stats::setNames(x$threshold[match(mods, x$model)], mods)
}

# Maps of one step in the next (internal) ---------------------------------------
#
# as_grid(), as_model_list() and ensemble_stack() read every raster of the
# package through map_of() and map_layers(), so that all functions take the
# same kinds of input.

# The map held by the result of another function; anything else unchanged
map_of <- function(x) {
  if (inherits(x, "accessibility_effort")) return(x$layer)
  if (inherits(x, "enm_ensemble")) return(x$raster[["ensemble"]])
  if (inherits(x, "coordinate_spread")) return(x$raster[["mean"]])
  if (inherits(x, "recalibration")) {
    if (!inherits(x$predictions, "SpatRaster")) {
      stop("This result of recalibrate() holds no map: run it with the ",
           "raster of predictions as `newdata`.", call. = FALSE)
    }
    return(x$predictions)
  }
  if (inherits(x, "maxent_results")) {
    if (is.null(x$predictions)) {
      stop("This result of read_maxent() holds no prediction grids.",
           call. = FALSE)
    }
    return(x$predictions)
  }
  if (inherits(x, c("m_area", "m_minimal", "survey_area", "m_scenarios"))) {
    stop("This is an area, not a raster: give a raster with values inside ",
         "it, e.g. crop_to_m(env, m).", call. = FALSE)
  }
  x
}

legacy_rasters <- c("RasterLayer", "RasterStack", "RasterBrick")

# A list of maps, and not a table or another classed result (internal)
is_map_list <- function(x) is.list(x) && !is.object(x)

# Raster files, with the folders among them replaced by the rasters they hold;
# names are kept for files (internal)
raster_files <- function(x, pattern, recursive) {
  # GDAL also reads names that are no files, e.g. /vsizip/a.zip/b.tif or
  # NETCDF:a.nc:var
  special <- grepl("^/vsi|^[A-Za-z0-9_]{2,}:", x)
  missing <- x[!file.exists(x) & !special]
  if (length(missing)) {
    stop("Not found: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  nms <- if (is.null(names(x))) rep("", length(x)) else names(x)
  out <- lapply(seq_along(x), function(i) {
    # (an ArcInfo grid is a folder that is one raster)
    if (!dir.exists(x[i]) || file.exists(file.path(x[i], "hdr.adf"))) {
      return(stats::setNames(x[[i]], nms[i]))
    }
    f <- list.files(x[i], pattern = pattern, full.names = TRUE,
                    recursive = recursive, ignore.case = TRUE)
    stats::setNames(f, rep("", length(f)))
  })
  out <- unlist(out)
  if (!length(out)) stop("No raster files found.", call. = FALSE)
  # (a file given beside its folder counts once)
  out[!duplicated(paste(names(out), out))]
}

# Any maps as a named list of single layers (internal). One layer is named by
# its element of the list or its file; the layers of a raster with several keep
# their own names, with that of the element in front when they would repeat.
map_layers <- function(x, pattern = "\\.tif{1,2}$", recursive = FALSE,
                       what = "models") {
  x <- map_of(x)
  if (inherits(x, legacy_rasters)) x <- terra::rast(x)
  split_layers <- function(r) {
    stats::setNames(lapply(seq_len(terra::nlyr(r)), function(i) r[[i]]),
                    names(r))
  }
  if (inherits(x, "SpatRaster")) return(split_layers(x))
  if (is.character(x)) {
    x <- raster_files(x, pattern, recursive)
    nms <- names(x)
    nms[nms == ""] <- tools::file_path_sans_ext(basename(x[nms == ""]))
    parts <- lapply(unname(x), terra::rast)
  } else if (is_map_list(x) && length(x)) {
    parts <- lapply(unname(x), function(m) {
      m <- map_of(m)
      if (is.character(m) || inherits(m, legacy_rasters)) m <- terra::rast(m)
      if (!inherits(m, "SpatRaster")) {
        stop("Every element of `", what, "` must be a SpatRaster or a file ",
             "path.", call. = FALSE)
      }
      m
    })
    nms <- if (is.null(names(x))) rep("", length(x)) else names(x)
  } else {
    stop("`", what, "` must be a SpatRaster, raster file(s) or folder(s), or ",
         "a list of them.", call. = FALSE)
  }
  n <- vapply(parts, terra::nlyr, numeric(1))
  own <- lapply(parts, names)
  lab <- lapply(seq_along(parts), function(i) {
    if (n[i] == 1 && nms[i] != "") nms[i] else own[[i]]
  })
  if (anyDuplicated(unlist(lab))) {
    many <- n > 1 & nms != ""
    lab[many] <- Map(paste, nms[many], lab[many], sep = "_")
  }
  stats::setNames(unlist(lapply(parts, split_layers), recursive = FALSE),
                  unlist(lab))
}

# Single layers as one raster (internal)
stack_maps <- function(l) {
  x <- tryCatch(terra::rast(unname(l)), error = function(e) {
    stop("The rasters cannot be stacked (do they share the same grid?): ",
         conditionMessage(e), call. = FALSE)
  })
  names(x) <- names(l)
  x
}

# Metres per unit of the coordinates of a map, of points or of a CRS (internal):
# projected maps may be in kilometres or feet. 1 for longitude/latitude, where
# distances are not taken from the coordinates, and without a CRS, which is
# read as metres.
unit_m <- function(x) {
  if (is.character(x)) x <- terra::rast(crs = x)
  u <- suppressWarnings(terra::linearUnits(x))
  if (length(u) == 1 && is.finite(u) && u > 0) u else 1
}

# A projected raster on axes in metres (internal): terra measures the slope and
# the distance between cells in the units of the map. on_grid() takes the result
# back to the grid it came from.
in_metres <- function(r) {
  u <- unit_m(r)
  if (u == 1) return(r)
  e <- as.vector(terra::ext(r)) * u
  terra::ext(r) <- e
  terra::crs(r) <- "+proj=laea +datum=WGS84 +units=m"
  r
}
on_grid <- function(x, r) {
  if (unit_m(r) == 1) return(x)
  terra::crs(x) <- terra::crs(r)
  terra::ext(x) <- terra::ext(r)
  x
}

# Names as a formula takes them (internal): those that are not R names, such as
# the file names of CHELSA, in backticks
formula_name <- function(x) {
  ifelse(x == make.names(x), x, paste0("`", x, "`"))
}
