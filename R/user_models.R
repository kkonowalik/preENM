# Running the user's own models: the table of training data, predictions for
# the held-out folds, maps and permutation importance. preENM fits nothing
# here. Each model is a function of the user, function(train, new), that fits
# whatever it likes to `train` and returns predictions for `new`.

#' Table of training data for a model
#'
#' **In plain words.** Every modelling program wants the same table: one row
#' per point, a column that says whether the point is a record of the species
#' (1) or a background point (0), and one column per predictor.
#' `training_data()` makes it from the records, the background and the raster
#' layers.
#'
#' @param presence Records of the species: a data.frame with coordinates, an
#'   `sf` or `SpatVector` object, or a result of [thin_by_cell()] or
#'   [filter_occurrences()].
#' @param background Background points, e.g. from [sample_background()], or
#'   places where the species was looked for and not found.
#' @param env A `SpatRaster` with the predictors.
#' @param coords Names of the coordinate columns; detected when `NULL`.
#' @param points_crs Coordinate system of the points when they do not state
#'   one.
#' @return A data.frame with the columns `lon`, `lat`, `obs` (1 = record, 0 =
#'   background) and one column per layer of `env`. Points without a value in
#'   every layer are left out, with a message.
#' @section Status:
#' A utility: it joins tables and reads raster values at points, and makes no
#' choice of its own.
#' @seealso [cross_validate()] and [predict_maps()], which take this table.
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' bg <- sample_background(sim$env, n = 500, seed = 1)
#' d <- training_data(sim$presence, bg, sim$env)
#' head(d)
#' table(d$obs)
training_data <- function(presence, background, env, coords = NULL,
                          points_crs = "EPSG:4326") {
  if (!inherits(env, "SpatRaster")) {
    stop("`env` must be a SpatRaster with the predictors.", call. = FALSE)
  }
  one <- function(x, obs) {
    p <- as_points(x, coords, points_crs)
    xy <- terra::crds(if (terra::is.lonlat(p)) p else
      terra::project(p, "EPSG:4326"))
    v <- terra::extract(env, to_crs_of(p, env), ID = FALSE)
    d <- cbind(data.frame(lon = xy[, 1], lat = xy[, 2], obs = obs), v)
    names(d) <- c("lon", "lat", "obs", names(env))
    d
  }
  d <- rbind(one(presence, 1), one(background, 0))
  ok <- stats::complete.cases(d[names(env)])
  n <- table(factor(d$obs, 0:1), factor(ok, c(FALSE, TRUE)))
  if (!n["1", "TRUE"]) {
    stop("No presence has values in all layers of `env`. Do the records lie ",
         "in the area of the rasters?", call. = FALSE)
  }
  if (any(!ok)) {
    say <- function(k, what) if (k) paste0(k, " ", what, if (k > 1) "s")
    message("Left out, because a layer has no value there: ",
            paste(c(say(n["1", "FALSE"], "presence"),
                    say(n["0", "FALSE"], "background point")),
                  collapse = " and "), ".")
  }
  d <- d[ok, , drop = FALSE]
  rownames(d) <- NULL
  d
}

# Points in the coordinate system of a raster (internal)
to_crs_of <- function(p, r) {
  cr <- terra::crs(r)
  if (!nzchar(cr) || terra::same.crs(p, cr)) return(p)
  terra::project(p, cr)
}

#' Cross-validate your own models
#'
#' **In plain words.** To see how well a model predicts, hide a part of the
#' data, fit the model to the rest, and predict the hidden part. Then hide the
#' next part, until every point was predicted once by a model that had not
#' seen it. `cross_validate()` does this for any model you can write as a
#' short function, and returns the table that [evaluate_cv()] needs.
#'
#' preENM does not fit the model: your function does, with any package.
#'
#' @param data Table from [training_data()], or any data.frame with a column
#'   `obs` (1 = record, 0 = background or absence) and the predictors.
#' @param folds The fold of each row, e.g. from [spatial_folds()],
#'   [environmental_folds()] or [temporal_folds()]. Rows with `NA` are not
#'   used.
#' @param models A named list of functions `function(train, new)`. `train`
#'   holds `obs` and the predictors, `new` only the predictors; the function
#'   returns one number per row of `new`. A single function may be given
#'   without a list.
#' @param vars Names of the predictors. By default all columns except `obs`,
#'   the coordinates (`lon`, `lat`, `x`, `y`), `fold`, `model` and `pred`.
#' @param seed Random seed, set before each fit, so that models with a random
#'   part (e.g. random forests) give the same result again.
#' @return A data.frame: the rows of `data` once per model, with the columns
#'   `fold`, `model` and `pred` (the prediction for the held-out row). Give it
#'   to [evaluate_cv()].
#' @section Status:
#' Established: k-fold cross-validation, here with folds and models chosen by
#' the user.
#' @section Assumptions and limits:
#' The result depends on how the folds were made. Random folds of clustered
#' records test only the filling of gaps and look too good; spatial blocks
#' test the prediction of regions without records (Roberts et al. 2017).
#' Background points often lie in a cell that also holds a record. When random
#' folds put the two into different folds, a flexible model remembers the
#' record and is wrong about the background point, so that its accuracy comes
#' out too low, not too high. A message tells when this concerns more than 10%
#' of the background (preENM default, not from the literature).
#' Everything that learns from the data belongs inside the function, e.g. a
#' choice of variables made by their effect on the response; otherwise the
#' test points have helped to build the model.
#' @section How to test it:
#' Repeat it with other fold designs and compare them with
#' [cv_sensitivity()].
#' @references Roberts, D.R. et al. (2017) Cross-validation strategies for data
#'   with temporal, spatial, hierarchical, or phylogenetic structure.
#'   *Ecography* 40, 913-929. \doi{10.1111/ecog.02881}
#' @seealso [predict_maps()] for the maps of the same models.
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' bg <- sample_background(sim$env, n = 500, seed = 1)
#' d <- training_data(sim$presence, bg, sim$env)
#' folds <- spatial_folds(d, k = 4, block_size = 100, occ = d$obs, seed = 1)
#'
#' # a model is a function: fit to `train`, predict `new`
#' fit_glm <- function(train, new) {
#'   m <- glm(obs ~ poly(env1, 2) + poly(env2, 2), binomial, data = train)
#'   predict(m, new, type = "response")
#' }
#' cv <- cross_validate(d, folds, list(GLM = fit_glm))
#' evaluate_cv(cv)
cross_validate <- function(data, folds, models, vars = NULL, seed = 1) {
  models <- check_user_models(models)
  vars <- model_vars(data, vars)
  folds <- check_user_folds(folds, data)
  ks <- sort(unique(folds[!is.na(folds)]))
  twins <- twin_share(data, folds, vars)
  if (isTRUE(twins > 0.1)) {
    message(round(100 * twins), "% of the background points have exactly the ",
            "conditions of a record in another fold, mostly because they lie ",
            "in the same cell. Flexible models (e.g. random forest) then look ",
            "worse than they are; spatial blocks keep such pairs together ",
            "(?cross_validate).")
  }
  out <- lapply(names(models), function(m) {
    do.call(rbind, lapply(ks, function(k) {
      test <- which(folds == k)
      train <- which(!is.na(folds) & folds != k)
      p <- run_user_model(models[[m]], data[train, c("obs", vars), drop = FALSE],
                          data[test, vars, drop = FALSE], seed,
                          paste0("\"", m, "\" in fold ", k))
      d <- data[test, setdiff(names(data), c("fold", "model", "pred")),
                drop = FALSE]
      d$fold <- k
      d$model <- m
      d$pred <- p
      d
    }))
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

# Share of the background points whose predictor values are identical to those
# of a record in another fold: a model that remembers the record must be wrong
# about the point.
twin_share <- function(data, folds, vars) {
  if (!"obs" %in% names(data)) {
    return(NA_real_)
  }
  ok <- !is.na(folds)
  key <- do.call(paste, c(unname(as.list(data[ok, vars, drop = FALSE])),
                          sep = "|"))
  obs <- data$obs[ok]
  k <- folds[ok]
  # the folds that hold a record with these values
  rec <- unique(data.frame(key = key[obs == 1], k = k[obs == 1]))
  n_folds <- table(rec$key)
  bg <- obs == 0
  n <- as.integer(n_folds[match(key[bg], names(n_folds))])
  n[is.na(n)] <- 0L
  own <- paste(key[bg], k[bg]) %in% paste(rec$key, rec$k)
  mean(n - own > 0)
}

#' Maps of your own models
#'
#' **In plain words.** Fits each of your models once, to all the training
#' data, and predicts a map from the predictor layers. Give several climates
#' (e.g. today and the future) and the same fitted model is applied to all of
#' them.
#'
#' preENM does not fit the model: your function does, with any package. The
#' functions are the ones used in [cross_validate()].
#'
#' @inheritParams cross_validate
#' @param env A `SpatRaster` with the predictors, or a named list of them, one
#'   per climate or period.
#' @return For one raster, a `SpatRaster` with one layer per model. For a list,
#'   a list of such rasters with the names of `env`. Both go straight into
#'   [ensemble_models()], [partition_uncertainty()] or [range_metrics()].
#' @section Status:
#' A utility: the predictions are those of the user's models.
#' @section Assumptions and limits:
#' All cells with values are predicted in one call of each model, so the
#' predictors of these cells must fit into memory. For very large rasters,
#' crop them to the area needed (see [crop_to_m()]) or predict with the
#' modelling package itself, e.g. with `terra::predict()`.
#' A model also returns values for conditions that it never saw: check a
#' projection with [extrapolation_risk()].
#' @seealso [cross_validate()], [plot_map()].
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' bg <- sample_background(sim$env, n = 500, seed = 1)
#' d <- training_data(sim$presence, bg, sim$env)
#' fit_glm <- function(train, new) {
#'   m <- glm(obs ~ poly(env1, 2) + poly(env2, 2), binomial, data = train)
#'   predict(m, new, type = "response")
#' }
#' maps <- predict_maps(d, sim$env, list(GLM = fit_glm))
#' plot_map(maps, points = sim$presence)
predict_maps <- function(data, env, models, vars = NULL, seed = 1) {
  models <- check_user_models(models)
  several <- is.list(env)
  envs <- if (several) env else list(map = env)
  if (!length(envs) || !all(vapply(envs, inherits, TRUE, "SpatRaster"))) {
    stop("`env` must be a SpatRaster or a named list of them.", call. = FALSE)
  }
  if (several && (is.null(names(envs)) || any(!nzchar(names(envs))) ||
                  anyDuplicated(names(envs)))) {
    stop("Give each raster in `env` its own name, e.g. list(today = env, ",
         "future = env2).", call. = FALSE)
  }
  vars <- model_vars(data, vars)
  for (i in names(envs)) {
    miss <- setdiff(vars, names(envs[[i]]))
    if (length(miss)) {
      stop("Not in `env`", if (several) paste0(" (", i, ")"), ": ",
           paste(miss, collapse = ", "), ". The layers must have the names ",
           "of the columns in `data`, or give `vars`.", call. = FALSE)
    }
  }
  cells <- lapply(envs, function(e) {
    d <- terra::as.data.frame(e[[vars]], cells = TRUE, na.rm = TRUE)
    if (!nrow(d)) stop("`env` has no cell with values in all layers.",
                       call. = FALSE)
    d
  })
  new <- do.call(rbind, lapply(cells, function(d) d[vars]))
  rownames(new) <- NULL
  from <- rep(seq_along(cells), vapply(cells, nrow, 1L))
  pred <- lapply(names(models), function(m) {
    run_user_model(models[[m]], data[c("obs", vars)], new, seed,
                   paste0("\"", m, "\""))
  })
  out <- lapply(seq_along(envs), function(i) {
    r <- terra::rast(envs[[i]][[1]], nlyrs = length(models))
    v <- matrix(NA_real_, terra::ncell(r), length(models))
    for (j in seq_along(models)) v[cells[[i]]$cell, j] <- pred[[j]][from == i]
    terra::values(r) <- v
    names(r) <- names(models)
    r
  })
  names(out) <- names(envs)
  if (several) out else out[[1]]
}

#' Importance of the predictors of your own models
#'
#' **In plain words.** Shuffle the values of one predictor and predict again.
#' If the predictions hardly change, the model did not need this predictor; if
#' they change completely, it relied on it. This is done on the held-out part
#' of each fold, so you also see how much the importance varies.
#'
#' preENM does not fit the model: your function does, as in
#' [cross_validate()]. Each model is fitted once per fold.
#'
#' @inheritParams cross_validate
#' @param n Number of times each predictor is shuffled; the mean is returned.
#' @return A data.frame with the columns `algorithm`, `run` (the fold),
#'   `variable` and `importance`, as [importance_stability()] and
#'   [compare_to_random()] expect it. The importance is 1 minus the Pearson
#'   correlation between the original predictions and those with the shuffled
#'   predictor: 0 when the predictor is not used, about 1 when the
#'   predictions depend on nothing else.
#' @section Status:
#' Established: permutation importance (Breiman 2001), in the form used by
#' biomod2, one minus the correlation of the predictions (Thuiller et al.
#' 2009).
#' @section Assumptions and limits:
#' The importance describes the model, not the species. Correlated predictors
#' share their importance, or one takes all of it, so choose the predictors
#' first (see [select_variables()]). A predictor should be clearly more
#' important than a random layer before it is interpreted: see
#' [random_variables()] and [compare_to_random()].
#' @references
#' Breiman, L. (2001) Random forests. *Machine Learning* 45, 5-32.
#' \doi{10.1023/A:1010933404324}
#'
#' Thuiller, W., Lafourcade, B., Engler, R., Araujo, M.B. (2009) BIOMOD - a
#' platform for ensemble forecasting of species distributions. *Ecography* 32,
#' 369-373. \doi{10.1111/j.1600-0587.2008.05742.x}
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' bg <- sample_background(sim$env, n = 500, seed = 1)
#' d <- training_data(sim$presence, bg, sim$env)
#' folds <- spatial_folds(d, k = 4, block_size = 100, occ = d$obs, seed = 1)
#' fit_glm <- function(train, new) {
#'   m <- glm(obs ~ poly(env1, 2) + poly(env2, 2), binomial, data = train)
#'   predict(m, new, type = "response")
#' }
#' imp <- permutation_importance(d, folds, list(GLM = fit_glm))
#' importance_stability(imp)
permutation_importance <- function(data, folds, models, vars = NULL, n = 1,
                                   seed = 1) {
  models <- check_user_models(models)
  vars <- model_vars(data, vars)
  folds <- check_user_folds(folds, data)
  if (!is.numeric(n) || length(n) != 1 || n < 1) {
    stop("`n` must be a positive number.", call. = FALSE)
  }
  n <- as.integer(n)
  ks <- sort(unique(folds[!is.na(folds)]))
  out <- do.call(rbind, lapply(names(models), function(m) {
    do.call(rbind, lapply(ks, function(k) {
      test <- data[which(folds == k), vars, drop = FALSE]
      nt <- nrow(test)
      # the original rows and all shuffled copies are predicted in one call,
      # so each model is fitted once per fold
      copies <- with_seed(seed, lapply(rep(vars, each = n), function(v) {
        s <- test
        s[[v]] <- s[[v]][sample.int(nt)]
        s
      }))
      p <- run_user_model(
        models[[m]], data[which(!is.na(folds) & folds != k), c("obs", vars),
                          drop = FALSE],
        do.call(rbind, c(list(test), copies)), seed,
        paste0("\"", m, "\" in fold ", k))
      p <- matrix(p, nrow = nt)
      full <- p[, 1]
      change <- vapply(seq_along(copies), function(i) {
        s <- p[, i + 1]
        if (identical(s, full) || isTRUE(all.equal(s, full))) return(0)
        if (nt < 3 || stats::sd(full) == 0 || stats::sd(s) == 0) {
          return(NA_real_)
        }
        1 - stats::cor(full, s)
      }, 0)
      data.frame(algorithm = m, run = k, variable = vars,
                 importance = colMeans(matrix(change, nrow = n)),
                 stringsAsFactors = FALSE)
    }))
  }))
  rownames(out) <- NULL
  out
}

# --- helpers ----------------------------------------------------------------

# A named list of functions(train, new) (internal)
check_user_models <- function(models) {
  if (is.function(models)) models <- list(model = models)
  if (!is.list(models) || !length(models) ||
      !all(vapply(models, is.function, TRUE))) {
    stop("`models` must be a named list of functions, e.g. ",
         "list(GLM = function(train, new) ...).", call. = FALSE)
  }
  if (is.null(names(models)) || any(!nzchar(names(models))) ||
      anyDuplicated(names(models))) {
    stop("Give each model its own name, e.g. list(GLM = fit_glm, ",
         "RF = fit_rf).", call. = FALSE)
  }
  ok <- vapply(models, function(f) {
    a <- names(formals(args(f)))
    "..." %in% a || length(a) >= 2
  }, TRUE)
  if (!all(ok)) {
    stop("A model must be a function of two tables, function(train, new): ",
         paste(names(models)[!ok], collapse = ", "), ".", call. = FALSE)
  }
  models
}

# The predictors in a table of training data (internal)
model_vars <- function(data, vars = NULL) {
  if (!is.data.frame(data) || !"obs" %in% names(data)) {
    stop("`data` must be a data.frame with a column `obs` (1 = record, 0 = ",
         "background), as training_data() makes it.", call. = FALSE)
  }
  if (!all(data$obs %in% 0:1)) {
    stop("The column `obs` must hold only 1 (record) and 0 (background or ",
         "absence).", call. = FALSE)
  }
  if (is.null(vars)) {
    vars <- setdiff(names(data), c("obs", "lon", "lat", "x", "y", "fold",
                                   "model", "pred"))
  } else if (!is.character(vars)) {
    stop("`vars` must hold the names of the predictors.", call. = FALSE)
  }
  miss <- setdiff(vars, names(data))
  if (length(miss)) {
    stop("Not in `data`: ", paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  if (!length(vars)) stop("`data` has no predictor.", call. = FALSE)
  vars
}

check_user_folds <- function(folds, data) {
  if (is.list(folds) || length(folds) != nrow(data)) {
    stop("`folds` must hold one fold per row of `data` (", nrow(data), ").",
         call. = FALSE)
  }
  if (is.factor(folds)) folds <- as.character(folds)
  if (length(unique(folds[!is.na(folds)])) < 2) {
    stop("`folds` must hold at least two folds.", call. = FALSE)
  }
  folds
}

# Runs one model of the user and checks what it returns (internal)
run_user_model <- function(f, train, new, seed, what) {
  p <- with_seed(seed, tryCatch(f(train, new), error = function(e) {
    stop("The model ", what, " stopped: ", conditionMessage(e), call. = FALSE)
  }))
  if (is.data.frame(p) && ncol(p) == 1) p <- p[[1]]
  if (!(is.numeric(p) || is.logical(p))) {
    stop("The model ", what, " must return numbers, not ", class(p)[1],
         ". For a probability, ask the package for it, e.g. type = ",
         "\"response\" or type = \"prob\".", call. = FALSE)
  }
  if (length(p) != nrow(new)) {
    stop("The model ", what, " must return one value per row of `new`: ",
         nrow(new), " expected, ", length(p), " returned.", call. = FALSE)
  }
  as.numeric(p)
}
