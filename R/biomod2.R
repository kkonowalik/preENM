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
#' biomod2 with `do.call()` (see Examples; `BIOMOD_Modeling()` needs biomod2
#' attached with `library(biomod2)`). The predictions of biomod2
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
#'   object or a [terra::SpatVector]. Results of a filter or thinning are taken
#'   as they are (see [step_results]).
#' @param env Predictor rasters ([terra::SpatRaster] or file paths).
#' @param background Optional background points, e.g. from
#'   [sample_background()]; with a `set` column, each set becomes one
#'   pseudo-absence set.
#' @param absence Optional true absences (0 in `resp.var`), instead of
#'   `background`: biomod2 refuses data with both. With a background, true
#'   absences can still serve to evaluate the predictions
#'   ([evaluate_models()]).
#' @param folds Optional cross-validation folds: an integer vector with one
#'   fold per point in the order of `points` in the result (presences,
#'   absences, background), or a function that takes that table (columns
#'   `x`, `y`, `resp`, `set`) and returns the folds, e.g.
#'   `function(p) spatial_folds(p, k = 4, block_size = 100,
#'   coords = c("x", "y"), points_crs = terra::crs(env))`.
#' @param resp_name Name of the species for biomod2.
#' @param dir_name Folder where biomod2 writes its files. To project the models
#'   with biomod2 4.3-4-8, keep `"."` and set the working directory instead:
#'   that version makes the folder of a projection in the working directory, so
#'   `BIOMOD_Projection()` stops with "path does not exist" elsewhere.
#' @param coords,points_crs Coordinate columns and their CRS when the
#'   points are tables.
#' @param full_models Also fit one model per pseudo-absence set on all its
#'   points (`allRun`), beside those of the folds. biomod2 ignores its own
#'   `CV.do.full.models = TRUE` when the folds are given as a table without
#'   columns for these models; `full_models = TRUE` adds them.
#' @return An object of class `biomod2_input`: `formating` (a list of
#'   arguments for `biomod2::BIOMOD_FormatingData()`), `modeling` (a list
#'   of the cross-validation arguments for `biomod2::BIOMOD_Modeling()`,
#'   empty without `folds`), `points` (the points in the order of
#'   `resp.var`, with `x`, `y`, `resp`, `set` and `fold`) and `summary`.
#' @seealso [biomod2_cv()] for the held-out predictions of the fitted models,
#'   [sample_background()], [spatial_folds()], [evaluate_models()]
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
#'   # library(biomod2)
#'   # mod <- do.call(BIOMOD_Modeling,
#'   #                c(list(bm.format = dat, modeling.id = "preENM",
#'   #                       models = c("GLM", "RF"),
#'   #                       metric.eval = c("TSS", "AUCroc")), b2$modeling))
#' }
#' }
#' @export
to_biomod2 <- function(presence, env, background = NULL, absence = NULL,
                       folds = NULL, resp_name = "species", dir_name = ".",
                       coords = NULL, points_crs = "EPSG:4326",
                       full_models = FALSE) {
  if (!is.null(absence) && !is.null(background)) {
    stop("biomod2 does not take true absences together with pseudo-absences. ",
         "Give either `absence` or `background`; with a background, keep the ",
         "absences to evaluate the predictions (see ?evaluate_models).",
         call. = FALSE)
  }
  env <- as_grid(env)
  check_layer_names(env, "The models of biomod2", warning)
  dp <- design_points(presence, env, background, absence, coords,
                      points_crs)
  pts <- dp$points
  n_drop <- dp$dropped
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
    f <- design_folds(folds, dp)
    ks <- sort(unique(f[!is.na(f)]))
    if (length(ks) < 2) stop("`folds` must hold at least two folds.",
                             call. = FALSE)
    groups <- if (is.null(pa)) "allData" else colnames(pa)
    cv <- do.call(cbind, lapply(groups, function(g) {
      m <- vapply(ks, function(k) !(f %in% k), logical(nrow(pts)))
      m <- matrix(m, nrow = nrow(pts))
      colnames(m) <- paste0("_", g, "_RUN", seq_along(ks))
      # with a table of the user, biomod2 fits full models only when they have
      # a column too
      if (full_models) {
        m <- cbind(m, TRUE)
        colnames(m)[ncol(m)] <- paste0("_", g, "_allRun")
      }
      m
    }))
    modeling <- list(CV.strategy = "user.defined",
                     CV.user.table = as.data.frame(cv))
  }
  pts$fold <- if (is.null(folds)) NA_integer_ else match(f, ks)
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
      "  library(biomod2)\n",
      "  dat <- do.call(BIOMOD_FormatingData, x$formating)\n",
      "  mod <- do.call(BIOMOD_Modeling, c(list(bm.format = dat,\n",
      "                 modeling.id = \"preENM\", models = c(\"GLM\", \"RF\")),",
      " x$modeling))\n", sep = "")
  invisible(x)
}

#' Held-out predictions of biomod2 for preENM
#'
#' In plain words: biomod2 keeps, for every model, the predictions at the
#' points it was given, but numbers those points within each pseudo-absence
#' set. `biomod2_cv()` finds the points again and returns the predictions of
#' every cross-validation run at the points held out from it, as one table
#' that preENM's evaluation takes: [evaluate_cv()], [worst_fold()] and
#' [accuracy_by_novelty()].
#'
#' Background points (pseudo-absences) get `obs` 0, like true absences. Full
#' models (`allRun`) hold nothing out and are left out.
#'
#' **Status and limits.** A utility for biomod2 4.x. It needs the result of
#' [to_biomod2()] the models were fitted with, unchanged and with `folds`.
#' preENM fits nothing.
#'
#' @param predictions The result of `biomod2::BIOMOD_Modeling()`, or the table
#'   of its predictions, `biomod2::get_predictions(mod)` (columns `PA`, `run`,
#'   `algo`, `points` and `pred`).
#' @param x The result of [to_biomod2()].
#' @return A data.frame with one row per model, set and held-out point:
#'   `model` (the algorithm), `set`, `fold`, `obs`, `pred` (on the 0-1000 scale
#'   of biomod2, which preENM recognises), the coordinates `x` and `y` in the
#'   CRS of the predictors, and `point`, the row of `x$points`.
#' @seealso [to_biomod2()], [evaluate_cv()]
#' @references Thuiller, W., Lafourcade, B., Engler, R., Araujo, M.B.
#'   (2009) BIOMOD - a platform for ensemble forecasting of species
#'   distributions. *Ecography* 32, 369-373.
#'   \doi{10.1111/j.1600-0587.2008.05742.x}
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 60)
#' bg <- sample_background(sim$env, n = 200, seed = 1)
#' b2 <- to_biomod2(sim$presence, sim$env, background = bg,
#'                  folds = function(p) rep(1:3, length.out = nrow(p)))
#' # mod <- do.call(biomod2::BIOMOD_Modeling, ...)   # see ?to_biomod2
#' # d <- biomod2_cv(mod, b2)
#'
#' # the same with made-up predictions, in the format of get_predictions(mod)
#' p <- expand.grid(points = seq_len(nrow(b2$points)),
#'                  run = paste0("RUN", 1:3))
#' p <- data.frame(p, PA = "PA1", algo = "GLM", pred = runif(nrow(p), 0, 1000))
#' d <- biomod2_cv(p, b2)
#' head(d)
#' evaluate_cv(d, set = "set")
biomod2_cv <- function(predictions, x) {
  if (!inherits(x, "biomod2_input")) {
    stop("`x` must come from to_biomod2().", call. = FALSE)
  }
  cv <- x$modeling$CV.user.table
  if (is.null(cv)) {
    stop("These data were given to biomod2 without `folds`, so it is not ",
         "known which points were held out.", call. = FALSE)
  }
  if (inherits(predictions, "BIOMOD.models.out")) {
    if (!requireNamespace("biomod2", quietly = TRUE)) {
      stop("Install biomod2: install.packages(\"biomod2\")", call. = FALSE)
    }
    predictions <- biomod2::get_predictions(predictions)
  }
  need <- c("PA", "run", "algo", "points", "pred")
  p <- if (is.data.frame(predictions)) as.data.frame(predictions) else NULL
  miss <- setdiff(need, names(p))
  if (length(miss)) {
    stop("`predictions` must be the fitted models of biomod2 or their ",
         "get_predictions(); missing: ", paste(miss, collapse = ", "), ".",
         call. = FALSE)
  }
  p <- p[!grepl("^allrun$", p$run, ignore.case = TRUE), , drop = FALSE]
  p[c("PA", "run", "algo")] <- lapply(p[c("PA", "run", "algo")], as.character)
  key <- paste0("_", p$PA, "_", p$run)
  unknown <- setdiff(key, names(cv))
  if (length(unknown) || !nrow(p)) {
    stop("The predictions do not belong to `x`: ", if (nrow(p)) paste0(
      "no run ", paste(unknown, collapse = ", ")) else
        "no cross-validation runs", ".", call. = FALSE)
  }
  pa <- x$formating$PA.user.table
  rows <- integer(nrow(p))
  for (s in unique(p$PA)) {
    # the points of the set, in the order in which biomod2 numbers them
    of_set <- if (s %in% names(pa)) which(pa[[s]]) else seq_len(nrow(x$points))
    i <- p$PA == s
    rows[i] <- of_set[as.integer(p$points[i])]
  }
  if (anyNA(rows)) {
    stop("The predictions do not belong to `x`: they have more points than ",
         "its sets.", call. = FALSE)
  }
  used <- as.matrix(cv)[cbind(rows, match(key, names(cv)))]
  keep <- !used & !is.na(p$pred)
  p <- p[keep, , drop = FALSE]
  rows <- rows[keep]
  q <- x$points[rows, , drop = FALSE]
  out <- data.frame(model = p$algo, set = p$PA, fold = q$fold,
                    obs = as.integer(q$resp %in% 1), pred = as.numeric(p$pred),
                    x = q$x, y = q$y, point = rows, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}
