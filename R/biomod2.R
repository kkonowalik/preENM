# Hand preENM's data design to biomod2

#' Arguments for biomod2 from a preENM data design
#'
#' biomod2 (Thuiller et al. 2009) fits and projects the models; preENM
#' prepares the data and judges the results. `to_biomod2()` turns the
#' outputs of preENM into the arguments of `biomod2::BIOMOD_FormatingData()`
#' and `biomod2::BIOMOD_Modeling()`, so that the records, background points
#' and folds chosen with preENM are the ones biomod2 uses:
#'
#' * the presences (e.g. after [filter_occurrences()], [thin_by_cell()] or
#'   [thin_environment()]) and true absences, if any, as `resp.var` (1 and
#'   0) with their coordinates in `resp.xy`;
#' * the background points of [sample_background()] as pseudo-absences
#'   (`NA` in `resp.var`), one biomod2 pseudo-absence set per background
#'   set (`set` column), given as `PA.strategy = "user.defined"` and
#'   `PA.user.table`;
#' * the predictors (e.g. cropped to M with [crop_to_m()] and selected with
#'   [select_variables()]) as `expl.var`;
#' * the folds of [spatial_folds()], [environmental_folds()],
#'   [group_folds()] or [temporal_folds()] as `CV.strategy = "user.defined"`
#'   and `CV.user.table`, one cross-validation run per fold, repeated for
#'   every pseudo-absence set.
#'
#' preENM fits nothing: the result is a list of arguments, passed to
#' biomod2 with `do.call()` (see Examples). The predictions of biomod2
#' (`biomod2::get_predictions()`, on a 0-1000 scale) go back into
#' [evaluate_models()], [ensemble_models()], [thresholds()] and
#' [range_metrics()], which rescale them.
#'
#' **Status and limits.** A preENM utility; the formats follow biomod2 4.x
#' (`PA.user.table` with columns `PA1`, `PA2`, ...; `CV.user.table` with
#' columns `_PA1_RUN1`, ... or `_allData_RUN1`, ..., `TRUE` for the
#' calibration rows). Coordinates are given in the CRS of `env`. Points
#' without values in all layers of `env` are dropped, as biomod2 would.
#'
#' @param presence Presence records: a data.frame with coordinates, an `sf`
#'   object or a [terra::SpatVector].
#' @param env Predictor rasters ([terra::SpatRaster] or file paths).
#' @param background Optional background points, e.g. from
#'   [sample_background()]; with a `set` column, each set becomes one
#'   pseudo-absence set.
#' @param absence Optional true absences (0 in `resp.var`).
#' @param folds Optional cross-validation folds: an integer vector with one
#'   fold per point in the order of `points` in the result (presences,
#'   absences, background), or a function that takes that table (columns
#'   `x`, `y`, `resp`, `set`) and returns the folds, e.g.
#'   `function(p) spatial_folds(p, k = 4, block_size = 100,
#'   coords = c("x", "y"), points_crs = terra::crs(env))`.
#' @param resp_name Name of the species for biomod2.
#' @param dir_name Folder where biomod2 writes its files.
#' @param coords,points_crs Coordinate columns and their CRS when the
#'   points are tables.
#' @return An object of class `biomod2_input`: `formating` (a list of
#'   arguments for `biomod2::BIOMOD_FormatingData()`), `modeling` (a list
#'   of the cross-validation arguments for `biomod2::BIOMOD_Modeling()`,
#'   empty without `folds`), `points` (the points in the order of
#'   `resp.var`, with `x`, `y`, `resp` and `set`) and `summary`.
#' @seealso [sample_background()], [spatial_folds()], [evaluate_models()]
#' @references Thuiller, W., Lafourcade, B., Engler, R., Araujo, M.B.
#'   (2009) BIOMOD - a platform for ensemble forecasting of species
#'   distributions. *Ecography* 32, 369-373.
#'   \doi{10.1111/j.1600-0587.2008.05742.x}
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 100)
#' bg <- sample_background(sim$env, n = 500, n_sets = 2, seed = 1)
#' b2 <- to_biomod2(sim$presence, sim$env, background = bg,
#'                  folds = function(p) spatial_folds(p, k = 3,
#'                    block_size = 150, coords = c("x", "y"), seed = 1))
#' b2
#' names(b2$formating)
#' head(b2$modeling$CV.user.table)
#' \donttest{
#' # biomod2 also needs R.utils to format the data
#' if (requireNamespace("biomod2", quietly = TRUE) &&
#'     requireNamespace("R.utils", quietly = TRUE)) {
#'   b2$formating$dir.name <- tempdir()
#'   dat <- do.call(biomod2::BIOMOD_FormatingData, b2$formating)
#'   # mod <- do.call(biomod2::BIOMOD_Modeling,
#'   #                c(list(bm.format = dat, modeling.id = "preENM",
#'   #                       models = c("GLM", "RF")), b2$modeling))
#' }
#' }
#' @export
to_biomod2 <- function(presence, env, background = NULL, absence = NULL,
                       folds = NULL, resp_name = "species", dir_name = ".",
                       coords = NULL, points_crs = "EPSG:4326") {
  env <- as_grid(env)
  xy_of <- function(p, what) {
    if (is.null(p)) return(NULL)
    v <- as_points(p, coords, points_crs)
    if (!terra::same.crs(v, env)) v <- terra::project(v, env)
    xy <- terra::crds(v)
    if (!nrow(xy)) stop("No ", what, " with coordinates.", call. = FALSE)
    xy
  }
  p_xy <- xy_of(presence, "presences")
  a_xy <- xy_of(absence, "absences")
  b_xy <- xy_of(background, "background points")
  b_set <- if (is.null(background)) NULL else if (is.data.frame(background) &&
                                                  "set" %in% names(background))
    as.integer(background$set[stats::complete.cases(
      background[c(if (is.null(coords)) guess_coords(names(background)) else
        coords)])]) else rep(1L, nrow(b_xy))
  pts <- data.frame(
    x = c(p_xy[, 1], a_xy[, 1], b_xy[, 1]),
    y = c(p_xy[, 2], a_xy[, 2], b_xy[, 2]),
    resp = c(rep(1, nrow(p_xy)), rep(0, NROW(a_xy)),
             rep(NA_real_, NROW(b_xy))),
    set = c(rep(0L, nrow(p_xy) + NROW(a_xy)), b_set))
  # points without values in all layers are dropped, as biomod2 would
  vals <- terra::extract(env, as.matrix(pts[c("x", "y")]))
  ok <- stats::complete.cases(vals)
  n_drop <- sum(!ok)
  pts <- pts[ok, , drop = FALSE]
  rownames(pts) <- NULL
  if (!any(pts$resp %in% 1)) {
    stop("No presence has values in all layers of `env`.", call. = FALSE)
  }
  formating <- list(resp.name = resp_name, resp.var = pts$resp,
                    resp.xy = as.matrix(pts[c("x", "y")]), expl.var = env,
                    dir.name = dir_name)
  sets <- sort(unique(pts$set[pts$set > 0]))
  pa <- NULL
  if (length(sets)) {
    pa <- vapply(sets, function(k) !is.na(pts$resp) | pts$set == k,
                 logical(nrow(pts)))
    pa <- matrix(pa, nrow = nrow(pts))
    colnames(pa) <- paste0("PA", seq_along(sets))
    formating$PA.strategy <- "user.defined"
    formating$PA.user.table <- as.data.frame(pa)
  }
  modeling <- list()
  if (!is.null(folds)) {
    f <- if (is.function(folds)) folds(pts) else folds
    f <- as.vector(f)
    if (!is.function(folds) && length(f) == nrow(pts) + n_drop) f <- f[ok]
    if (length(f) != nrow(pts)) {
      stop("`folds` must give one fold per point (", nrow(pts), ").",
           call. = FALSE)
    }
    ks <- sort(unique(f[!is.na(f)]))
    if (length(ks) < 2) stop("`folds` must hold at least two folds.",
                             call. = FALSE)
    groups <- if (is.null(pa)) "allData" else colnames(pa)
    cv <- do.call(cbind, lapply(groups, function(g) {
      m <- vapply(ks, function(k) !(f %in% k), logical(nrow(pts)))
      m <- matrix(m, nrow = nrow(pts))
      colnames(m) <- paste0("_", g, "_RUN", seq_along(ks))
      m
    }))
    modeling <- list(CV.strategy = "user.defined",
                     CV.user.table = as.data.frame(cv))
  }
  structure(list(formating = formating, modeling = modeling, points = pts,
                 summary = data.frame(
                   presences = sum(pts$resp %in% 1),
                   absences = sum(pts$resp %in% 0),
                   background = sum(is.na(pts$resp)),
                   pa_sets = length(sets),
                   folds = if (length(modeling)) length(ks) else 0L,
                   dropped = n_drop)),
            class = "biomod2_input")
}

#' @export
print.biomod2_input <- function(x, ...) {
  s <- x$summary
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Input for biomod2 (", x$formating$resp.name, ")\n\nIN SHORT\n",
      sep = "")
  say(paste0(s$presences, " presences", if (s$absences) paste0(", ",
             s$absences, " absences"), if (s$background) paste0(", ",
             s$background, " background points in ", s$pa_sets,
             " pseudo-absence set(s) (PA.strategy = \"user.defined\")"),
             "; ", terra::nlyr(x$formating$expl.var), " predictors."))
  if (s$folds) {
    say(paste0(s$folds, " cross-validation folds from preENM",
               if (s$pa_sets) paste0(", for each of the ", s$pa_sets,
                                      " pseudo-absence sets"),
               " (CV.strategy = \"user.defined\")."))
  } else {
    say("No folds given: biomod2 will make its own cross-validation.")
  }
  if (s$dropped) {
    say(paste0(s$dropped, " point(s) without values in all predictors ",
               "were dropped."))
  }
  cat("\nUse:\n",
      "  dat <- do.call(biomod2::BIOMOD_FormatingData, x$formating)\n",
      "  mod <- do.call(biomod2::BIOMOD_Modeling, c(list(bm.format = dat,\n",
      "                 modeling.id = \"preENM\", models = c(\"GLM\", \"RF\")),",
      " x$modeling))\n", sep = "")
  invisible(x)
}
