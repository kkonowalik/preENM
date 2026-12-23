# The fold where a model fails, and what accompanies the failure ----------------

#' Which cross-validation fold does the model fail in, and what is distinctive
#' about it?
#'
#' Mean cross-validated metrics may be insufficient for understanding how a
#' model will perform, and with blocked cross-validation for transfer the
#' held-out group that performs worst, and its conditions, can matter more
#' than the mean (Kass et al. 2025). [evaluate_cv()] reports metrics per
#' fold and [fold_report()] the separation of the folds; `worst_fold()`
#' takes the same held-out predictions and audits the folds:
#'
#' 1. **Discrimination and calibration per fold.** AUC, TSS and the Boyce
#'    index, and the calibration slope and intercept, the Brier score and
#'    MAE, side by side. Discrimination and calibration deteriorate
#'    differently outside the training support: when whole regions were
#'    held out, discrimination fell consistently while calibration changed
#'    from region to region, and calibration needed far more local data to
#'    recover (Portes et al. 2026). A fold can therefore rank presences well
#'    and still be badly calibrated; the result says which fold is worst
#'    under each metric, and whether it is the same one.
#' 2. **The worst fold** under `metric`: its value, the gap from the mean of
#'    all folds and from the best fold, and whether failure is concentrated
#'    in it or spread across the folds. Concentrated: the worst fold lies at
#'    least two standard deviations of the other folds below their mean (a
#'    preENM default, not from the literature). A single failing fold points
#'    to particular conditions; uniformly weak folds point to the model.
#' 3. **What distinguishes it** (with `env` or `vars`): for each predictor,
#'    the standardised difference between the fold and the training folds
#'    (the other folds), Cohen's d = (mean of the fold - mean of the
#'    others) / pooled SD, with its direction, and the share of the fold's
#'    records beyond the training range at either end. A fold is called
#'    environmentally distinctive when some |d| is at least 0.5 (Cohen's
#'    medium effect; 0.8 large). `max_d` gives the same for every fold, so
#'    whether the worst fold is also the most separated one can be read.
#'    For the conditions of a projection, map them with
#'    [extrapolation_risk()] (with the training folds as `reference`); for
#'    the edge of the calibration area, see [niche_truncation()].
#' 4. **Where it is**: its number of records and presences, the diagonal of
#'    its bounding box (km) and the median distance from its records to the
#'    nearest training record.
#' 5. **Error against distance** (Brenning 2022): every held-out record's
#'    distance to the nearest record of the training folds, in geographical
#'    (km) and in environmental space (Euclidean, on predictors
#'    standardised over all records), cut into `n_bins` classes of equal
#'    size, with AUC, MAE and the calibration slope per class. This is the
#'    form the question "how far can this model be transferred" takes: the
#'    per-fold table generalised into a curve. With `importance` (a long
#'    table of `variable`, `importance` and `distance`, e.g. permutation
#'    importance computed in your software on held-out records at several
#'    prediction distances, as Brenning does), the importance of each
#'    variable is profiled over the same distance; preENM computes none
#'    itself, since it fits no model. The examples show how to compute it
#'    with your models: in each class of distance (`x$points$dist_km`;
#'    `x$points$row` is the row of `data`), shuffle one predictor among
#'    the held-out records, predict them again with the model of their
#'    fold, and record the drop in AUC.
#' 6. **Errors by stratum** (with `strata`): held-out discrimination and
#'    calibration per class of an external categorical layer (vegetation,
#'    biome, substrate, management unit, stream network position) and, with
#'    `aoa` (the area of applicability of [extrapolation_risk()]),
#'    separately inside and outside it. An external vegetation map separated
#'    error distributions where feature-space diagnostics did not (Chen et
#'    al. 2026), and a pooled calibration can hide a subgroup that stays
#'    poorly calibrated; error concentrated in one stratum inside the
#'    applicability domain is invisible to pooled metrics. The strata are
#'    candidate failure partitions that you supply, not validated
#'    ecological regimes, and no published SDM study has yet shown that an
#'    external categorical layer detects failures that feature-space
#'    diagnostics miss when the predictors are equally distributed: preENM
#'    reports the partition, it does not certify it.
#'
#' **A poor fold is not a diagnosis.** Spatial and environmental blocking
#' can themselves force extrapolation (Roberts et al. 2017), so a poor fold
#' may test a harder transfer than the model will face, rather than expose
#' a defective model. The audit reports the conditions that accompany poor
#' performance; it does not identify their cause, and the most separated
#' fold is not necessarily the most informative one. With background points
#' instead of absences, AUC and calibration measure the separation of
#' presences from the background (see [evaluate_models()]).
#'
#' **Status and what to vary.** The metrics, Cohen's d and the
#' distance-based diagnostics (Brenning 2022) are established; this audit
#' of the folds is preENM's. Vary `metric`, the fold design (compare with
#' [cv_sensitivity()]) and `n_bins`.
#'
#' @param data A long table of held-out predictions, as for [evaluate_cv()]:
#'   one row per held-out record and model, with the columns named below and
#'   coordinates.
#' @param metric The metric that defines the worst fold: `"AUC"` (default),
#'   `"TSS"`, `"Boyce"`, `"MAE"`, `"calibration_slope"`,
#'   `"calibration_intercept"` or `"brier"`.
#' @param model Column with the model name, and `which_model` the model to
#'   audit (default the first).
#' @param which_model Model to audit (a value of the `model` column).
#' @param fold,obs,pred Columns with the held-out fold, the observation (1
#'   presence, 0 absence or background) and the prediction (0-1).
#' @param coords Coordinate columns (detected by default).
#' @param env Optional predictor rasters, read at the records.
#' @param vars Alternatively, columns of `data` with the predictor values.
#' @param strata Optional external categorical layer: a column of `data` or
#'   a [terra::SpatRaster] read at the records.
#' @param aoa Optional area of applicability: an [extrapolation_risk()]
#'   result computed with `training`, a raster with 1 inside, or a column of
#'   `data`.
#' @param importance Optional long table with columns `variable`,
#'   `importance` and `distance`: importance computed elsewhere on held-out
#'   records at several prediction distances.
#' @param n_bins Number of distance classes of the error profile.
#' @param min_records Fewest records (with both presences and zeros for
#'   AUC) for a fold, class or stratum to be scored.
#' @param points_crs CRS of the coordinates.
#' @param rescale Bring the predictions to the 0-1 scale (`TRUE`, `FALSE`
#'   or the scale as a number, e.g. 1000); see *Prediction scales* in
#'   [extract_predictions()].
#' @return An object of class `worst_fold`: `folds` (one row per fold: size,
#'   extent, distance to training, metrics, `max_d`, rank), `worst` (the
#'   worst fold, its value, gaps, the z-score and the pattern), `by_metric`
#'   (the worst fold under each metric), `effects` (per predictor: d,
#'   direction, shares beyond the training range), `profile` (per distance
#'   class and kind: AUC, MAE, calibration slope), `importance_profile`,
#'   `strata`, `points` (each audited record: its row in `data`, fold,
#'   observation, prediction and distances to the training records) and
#'   `settings`. See [plot_worst_fold()] and [plot_folds()]
#'   with `highlight`.
#' @references Kass, J.M., Smith, A.B., Warren, D.L., et al. (2025)
#'   Achieving higher standards in species distribution modeling by
#'   leveraging the diversity of available software. *Ecography* 2025,
#'   e07346. \doi{10.1111/ecog.07346}
#'
#'   Brenning, A. (2022) Spatial machine-learning model diagnostics: a
#'   model-agnostic distance-based approach. *International Journal of
#'   Geographical Information Science* 37, 584-606.
#'   \doi{10.1080/13658816.2022.2131789}
#'
#'   Portes, C., Ienco, D., Gabriel, E. (2026) When machine learning
#'   extrapolates in space: how local data shape spatial transferability.
#'   *Spatial Statistics* 74, 101009. \doi{10.1016/j.spasta.2026.101009}
#'
#'   Roberts, D.R., Bahn, V., Ciuti, S., et al. (2017) Cross-validation
#'   strategies for data with temporal, spatial, hierarchical, or
#'   phylogenetic structure. *Ecography* 40, 913-929.
#'   \doi{10.1111/ecog.02881}
#'
#'   Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X., Wang, Q.
#'   (2026) Inside the area of applicability: feature-space reliability
#'   diagnostics can miss failures in a grassland biomass map. *IEEE
#'   Transactions on Geoscience and Remote Sensing* 64, 4418217.
#'   \doi{10.1109/TGRS.2026.3738126}
#'
#'   Cohen, J. (1988) *Statistical Power Analysis for the Behavioral
#'   Sciences*. 2nd edition. Lawrence Erlbaum, Hillsdale.
#' @seealso [evaluate_cv()], [fold_report()], [plot_worst_fold()],
#'   [extrapolation_risk()], [accuracy_by_novelty()] for the accuracy by
#'   novelty or environmental coverage
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' pts <- rbind(cbind(sim$presence, obs = 1), cbind(sim$absence, obs = 0))
#' pts$fold <- spatial_folds(pts, k = 4, block_size = 150, occ = pts$obs,
#'                           seed = 1)
#' # held-out predictions of a model (here the true suitability, with noise)
#' pts$pred <- terra::extract(sim$models[[1]], pts[c("lon", "lat")],
#'                            ID = FALSE)[[1]]
#' wf <- worst_fold(pts, env = sim$env)
#' wf
#' plot_worst_fold(wf)
#'
#' # Importance over distance (Brenning 2022), with your own models. The
#' # model is fitted outside preENM (a GLM per fold here, for the example
#' # only; use your software and its predict function).
#' pts <- cbind(pts, terra::extract(sim$env, pts[c("lon", "lat")],
#'                                  ID = FALSE))
#' fits <- lapply(1:4, function(k) {
#'   glm(obs ~ env1 + env2, binomial, data = pts[pts$fold != k, ])
#' })
#' predict_held_out <- function(d) {        # each record by its fold's model
#'   vapply(seq_len(nrow(d)), function(i) {
#'     unname(predict(fits[[d$fold[i]]], d[i, ], type = "response"))
#'   }, numeric(1))
#' }
#' pts$pred <- predict_held_out(pts)
#' wf <- worst_fold(pts, vars = c("env1", "env2"))
#' # classes of distance from the training records; in each, the drop in AUC
#' # when one predictor is shuffled among the held-out records
#' d_km <- wf$points$dist_km
#' cls <- cut(d_km, unique(quantile(d_km, 0:4 / 4)), include.lowest = TRUE)
#' set.seed(1)
#' imp <- do.call(rbind, lapply(levels(cls), function(cl) {
#'   i <- which(cls == cl)
#'   base <- auc_score(pts$obs[i], pts$pred[i])
#'   do.call(rbind, lapply(c("env1", "env2"), function(v) {
#'     sh <- pts[i, ]
#'     sh[[v]] <- sample(sh[[v]])
#'     data.frame(variable = v, distance = median(d_km[i]),
#'                importance = base - auc_score(sh$obs, predict_held_out(sh)))
#'   }))
#' }))
#' wf <- worst_fold(pts, vars = c("env1", "env2"), importance = imp)
#' plot_worst_fold(wf, "importance")
worst_fold <- function(data, metric = "AUC", model = "model",
                       which_model = NULL, fold = "fold", obs = "obs",
                       pred = "pred", coords = NULL, env = NULL, vars = NULL,
                       strata = NULL, aoa = NULL, importance = NULL,
                       n_bins = 5, min_records = 10,
                       points_crs = "EPSG:4326", rescale = TRUE) {
  dirs <- c(AUC = "max", TSS = "max", Boyce = "max", MAE = "min",
            calibration_slope = "one", calibration_intercept = "zero",
            brier = "min")
  if (!metric %in% names(dirs)) {
    stop("`metric` must be one of ", paste(names(dirs), collapse = ", "),
         ".", call. = FALSE)
  }
  d <- as.data.frame(data, stringsAsFactors = FALSE)
  d$.row <- seq_len(nrow(d))
  if (model %in% names(d)) {
    mods <- unique(as.character(d[[model]]))
    if (is.null(which_model)) which_model <- mods[1]
    if (length(mods) > 1 && is.null(match.call()$which_model)) {
      message("Auditing model ", which_model, " (of ", length(mods),
              "); choose another with `which_model`.")
    }
    d <- d[as.character(d[[model]]) == which_model, , drop = FALSE]
  }
  miss <- setdiff(c(fold, obs, pred), names(d))
  if (length(miss)) {
    stop("Columns not found in `data`: ", paste(miss, collapse = ", "),
         call. = FALSE)
  }
  d <- d[!is.na(d[[pred]]) & !is.na(d[[fold]]) & !is.na(d[[obs]]), ,
         drop = FALSE]
  if (!all(d[[obs]] %in% c(0, 1))) {
    stop("`", obs, "` must contain only 0 and 1.", call. = FALSE)
  }
  # records without coordinates cannot be placed in geographic space
  xy_cols <- if (is.null(coords)) guess_coords(names(d)) else coords
  rp <- read_points(d, xy_cols, points_crs)
  d <- rp$data
  h <- harmonise_scales(list(model = d[[pred]]), rescale)
  y <- d[[obs]]
  p <- d[[pred]] / h$divisor[1]
  fo <- as.character(d[[fold]])
  lv <- sort(unique(fo))
  if (length(lv) < 2) stop("At least two folds are needed.", call. = FALSE)

  # coordinates and geographic distances
  pts <- rp$points
  ds <- dist_space(pts)
  # predictor values
  E <- NULL
  if (!is.null(env)) {
    er <- as_grid(env)
    pe <- if (terra::same.crs(pts, er)) pts else terra::project(pts, er)
    E <- as.matrix(terra::extract(er, pe, ID = FALSE))
  } else if (!is.null(vars)) {
    mv <- setdiff(vars, names(d))
    if (length(mv)) stop("Columns not found in `data`: ",
                         paste(mv, collapse = ", "), call. = FALSE)
    E <- as.matrix(d[vars])
  }
  if (!is.null(E)) {
    sdE <- apply(E, 2, stats::sd, na.rm = TRUE)
    sdE[!is.finite(sdE) | sdE == 0] <- 1
    Es <- sweep(sweep(E, 2, colMeans(E, na.rm = TRUE), "-"), 2, sdE, "/")
  }

  scored <- function(i) {
    ok <- length(i) >= min_records && any(y[i] == 1) && any(y[i] == 0)
    if (!ok) return(stats::setNames(rep(NA_real_, length(dirs)), names(dirs)))
    m <- metric_row(y[i], p[i], optional_metrics()[c(
      "calibration_slope", "calibration_intercept", "brier")])
    unlist(m[names(dirs)])
  }
  # distances from each record to the nearest record of the other folds
  geo_d <- env_d <- rep(NA_real_, length(y))
  for (k in lv) {
    te <- which(fo == k)
    tr <- which(fo != k)
    geo_d[te] <- nn_km(ds$X[te, , drop = FALSE], ds$X[tr, , drop = FALSE],
                       ds$lonlat)$dist
    if (!is.null(E)) {
      okt <- tr[stats::complete.cases(Es[tr, , drop = FALSE])]
      oke <- te[stats::complete.cases(Es[te, , drop = FALSE])]
      if (length(okt) && length(oke)) {
        env_d[oke] <- dbscan::kNN(Es[okt, , drop = FALSE], k = 1,
                                  query = Es[oke, , drop = FALSE])$dist[, 1]
      }
    }
  }
  # effects of every fold against the others
  fold_effects <- function(k) {
    if (is.null(E)) return(NULL)
    te <- fo == k
    do.call(rbind, lapply(colnames(E), function(v) {
      a <- E[te, v]
      b <- E[!te, v]
      a <- a[!is.na(a)]
      b <- b[!is.na(b)]
      sp <- sqrt(((length(a) - 1) * stats::var(a) +
                    (length(b) - 1) * stats::var(b)) /
                   max(1, length(a) + length(b) - 2))
      dd <- if (is.finite(sp) && sp > 0) (mean(a) - mean(b)) / sp else 0
      data.frame(variable = v, fold_mean = mean(a), train_mean = mean(b),
                 d = dd, direction = if (dd > 0) "higher" else if (dd < 0)
                   "lower" else "same",
                 below_range = mean(a < min(b)), above_range = mean(a > max(b)),
                 stringsAsFactors = FALSE)
    }))
  }
  eff_all <- lapply(lv, fold_effects)
  names(eff_all) <- lv

  # per-fold table
  ft <- do.call(rbind, lapply(lv, function(k) {
    i <- which(fo == k)
    X <- ds$X[i, , drop = FALSE]
    diag_km <- if (length(i) > 1) {
      ext <- apply(terra::crds(pts)[i, , drop = FALSE], 2, range)
      corners <- terra::vect(rbind(ext[1, ], ext[2, ]), crs = points_crs)
      cx <- dist_space(corners)
      nn_km(cx$X[1, , drop = FALSE], cx$X[2, , drop = FALSE],
            cx$lonlat)$dist
    } else 0
    e <- eff_all[[k]]
    data.frame(fold = k, n = length(i), n_presence = sum(y[i] == 1),
               extent_km = diag_km, dist_train_km = stats::median(geo_d[i]),
               dist_train_env = if (is.null(E)) NA_real_ else
                 stats::median(env_d[i], na.rm = TRUE),
               t(scored(i)),
               max_d = if (is.null(e)) NA_real_ else max(abs(e$d)),
               stringsAsFactors = FALSE, check.names = FALSE)
  }))
  rownames(ft) <- NULL
  badness <- function(v, dir) switch(dir, max = -v, min = v,
                                     one = abs(v - 1), zero = abs(v))
  ft$rank <- rank(badness(ft[[metric]], dirs[[metric]]) * -1,
                  na.last = "keep", ties.method = "min")
  by_metric <- do.call(rbind, lapply(names(dirs), function(mm) {
    b <- badness(ft[[mm]], dirs[[mm]])
    if (all(is.na(b))) return(NULL)
    w <- which.max(b)
    data.frame(metric = mm, kind = if (mm %in% c("AUC", "TSS", "Boyce"))
      "discrimination" else if (mm == "MAE") "error" else "calibration",
      worst_fold = ft$fold[w],
      value = ft[[mm]][w], stringsAsFactors = FALSE)
  }))
  vals <- ft[[metric]]
  if (all(is.na(vals))) {
    stop("No fold could be scored: each needs at least ", min_records,
         " records with presences and zeros.", call. = FALSE)
  }
  b <- badness(vals, dirs[[metric]])
  wi <- which.max(b)
  others <- b[-wi]
  others <- others[!is.na(others)]
  # (other folds that do not vary at all: any worse fold stands out)
  z <- if (length(others) < 2) NA_real_ else if (stats::sd(others) > 0)
    (b[wi] - mean(others)) / stats::sd(others) else
      if (b[wi] > mean(others) + 1e-9) Inf else 0
  pattern <- if (is.na(z)) "cannot be judged" else if (z >= 2)
    "concentrated" else "spread"
  best <- which.min(b)
  worst <- list(fold = ft$fold[wi], metric = metric, value = vals[wi],
                mean = mean(vals, na.rm = TRUE), best = vals[best],
                best_fold = ft$fold[best],
                gap_mean = vals[wi] - mean(vals, na.rm = TRUE),
                gap_best = vals[wi] - vals[best], z = z, pattern = pattern,
                most_separated = if (all(is.na(ft$max_d))) NA_character_ else
                  ft$fold[which.max(ft$max_d)])
  effects <- eff_all[[worst$fold]]
  if (!is.null(effects)) {
    effects <- effects[order(-abs(effects$d)), , drop = FALSE]
    rownames(effects) <- NULL
  }

  # error against distance from the training records (Brenning 2022)
  prof <- function(dist, kind) {
    ok <- !is.na(dist)
    if (sum(ok) < n_bins * min_records) return(NULL)
    br <- unique(stats::quantile(dist[ok], seq(0, 1, length.out = n_bins + 1)))
    if (length(br) < 3) return(NULL)
    cl <- cut(dist, br, include.lowest = TRUE)
    do.call(rbind, lapply(seq_along(levels(cl)), function(j) {
      i <- which(as.integer(cl) == j)
      s <- scored(i)
      data.frame(kind = kind, class = j, from = br[j], to = br[j + 1],
                 distance = stats::median(dist[i]), n = length(i),
                 AUC = s[["AUC"]], MAE = mean(abs(y[i] - p[i])),
                 calibration_slope = s[["calibration_slope"]],
                 stringsAsFactors = FALSE)
    }))
  }
  profile <- rbind(prof(geo_d, "geographic"),
                   if (!is.null(E)) prof(env_d, "environmental"))

  # importance over distance (computed elsewhere)
  imp_prof <- NULL
  if (!is.null(importance)) {
    im <- as.data.frame(importance, stringsAsFactors = FALSE)
    need <- c("variable", "importance", "distance")
    if (!all(need %in% names(im))) {
      stop("`importance` needs columns variable, importance and distance ",
           "(importance computed at several prediction distances).",
           call. = FALSE)
    }
    imp_prof <- stats::aggregate(importance ~ variable + distance, im, mean)
    imp_prof <- imp_prof[order(imp_prof$variable, imp_prof$distance), ]
    rownames(imp_prof) <- NULL
  }

  # errors by stratum, inside and outside the area of applicability
  st_tab <- NULL
  if (!is.null(strata)) {
    sv <- if (inherits(strata, "SpatRaster")) {
      ps <- if (terra::same.crs(pts, strata)) pts else
        terra::project(pts, strata)
      as.character(terra::extract(strata[[1]], ps, ID = FALSE)[[1]])
    } else if (is.character(strata) && length(strata) == 1 &&
               strata %in% names(d)) {
      as.character(d[[strata]])
    } else {
      stop("`strata` must be a column of `data` or a SpatRaster.",
           call. = FALSE)
    }
    av <- NULL
    if (!is.null(aoa)) {
      av <- if (inherits(aoa, "extrapolation_risk")) {
        if (!"aoa" %in% names(aoa$raster)) {
          stop("The extrapolation_risk() result has no AOA: compute it ",
               "with `training`.", call. = FALSE)
        }
        r <- aoa$raster[["aoa"]]
        pa <- if (terra::same.crs(pts, r)) pts else terra::project(pts, r)
        terra::extract(r, pa, ID = FALSE)[[1]]
      } else if (inherits(aoa, "SpatRaster")) {
        pa <- if (terra::same.crs(pts, aoa)) pts else terra::project(pts, aoa)
        terra::extract(aoa[[1]], pa, ID = FALSE)[[1]]
      } else if (is.character(aoa) && length(aoa) == 1 && aoa %in% names(d)) {
        as.numeric(d[[aoa]])
      } else {
        stop("`aoa` must be an extrapolation_risk() result, a raster or a ",
             "column of `data`.", call. = FALSE)
      }
    }
    part <- if (is.null(av)) rep("all", length(y)) else
      ifelse(is.na(av), NA, ifelse(av == 1, "inside AOA", "outside AOA"))
    keys <- unique(data.frame(stratum = sv, part = part,
                              stringsAsFactors = FALSE))
    keys <- keys[!is.na(keys$stratum) & !is.na(keys$part), , drop = FALSE]
    st_tab <- do.call(rbind, lapply(seq_len(nrow(keys)), function(j) {
      i <- which(sv == keys$stratum[j] & part == keys$part[j])
      s <- scored(i)
      data.frame(stratum = keys$stratum[j], part = keys$part[j],
                 n = length(i), n_presence = sum(y[i] == 1),
                 AUC = s[["AUC"]], calibration_slope = s[["calibration_slope"]],
                 brier = s[["brier"]], MAE = mean(abs(y[i] - p[i])),
                 stringsAsFactors = FALSE)
    }))
    st_tab <- st_tab[order(st_tab$part, st_tab$stratum), , drop = FALSE]
    rownames(st_tab) <- NULL
    # pooled within each part, for comparison
    pooled <- do.call(rbind, lapply(unique(st_tab$part), function(pp) {
      i <- which(part == pp)
      s <- scored(i)
      data.frame(part = pp, AUC = s[["AUC"]],
                 calibration_slope = s[["calibration_slope"]])
    }))
    attr(st_tab, "pooled") <- pooled
  }

  structure(list(folds = ft, worst = worst, by_metric = by_metric,
                 effects = effects, profile = profile,
                 importance_profile = imp_prof, strata = st_tab,
                 points = data.frame(row = d$.row, x = terra::crds(pts)[, 1],
                                     y = terra::crds(pts)[, 2], fold = fo,
                                     obs = y, pred = p, dist_km = geo_d,
                                     dist_env = env_d),
                 settings = list(metric = metric, model = which_model,
                                 n_folds = length(lv), n = length(y),
                                 env = !is.null(E), n_bins = n_bins,
                                 min_records = min_records,
                                 lonlat = ds$lonlat)),
            class = "worst_fold")
}

#' @export
print.worst_fold <- function(x, digits = 3, ...) {
  s <- x$settings
  w <- x$worst
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  f <- function(v) format(round(v, digits), nsmall = 2)
  cat("Worst-fold audit", if (!is.null(s$model)) paste0(" of ", s$model),
      ": ", s$n_folds, " folds, ", s$n, " held-out records\n\nIN SHORT\n",
      sep = "")
  say(paste0("Worst fold under ", w$metric, ": fold ", w$fold, " (",
             f(w$value), "; mean of all folds ", f(w$mean), ", best fold ",
             w$best_fold, " ", f(w$best), ")."))
  say(switch(w$pattern,
    concentrated = paste0("Failure is concentrated in this fold (",
                          if (!is.finite(w$z)) "the other folds do not vary at all"
                          else if (w$z > 10) paste0("far more than 10 SD of ",
                            "the other folds beyond their mean, which barely vary")
                          else paste0(round(w$z, 1), " SD of the other folds ",
                                      "beyond their mean"),
                          "): look at what is particular about its ",
                          "conditions."),
    spread = paste0("Failure is not concentrated in one fold (",
                    round(w$z, 1), " SD of the other folds): the folds ",
                    "vary without one outlier, which says more about the ",
                    "model than about particular conditions."),
    "Whether failure is concentrated cannot be judged with so few folds."))
  ft <- x$folds[x$folds$fold == w$fold, ]
  say(paste0("Fold ", w$fold, ": ", ft$n, " records (", ft$n_presence,
             " presences), ", round(ft$extent_km), " km across, a median ",
             round(ft$dist_train_km), " km from the nearest training ",
             "record."))
  e <- x$effects
  if (!is.null(e)) {
    big <- e[abs(e$d) >= 0.5, , drop = FALSE]
    if (nrow(big)) {
      big <- big[seq_len(min(3, nrow(big))), , drop = FALSE]
      out <- paste0(big$variable, " ", big$direction, " (d = ",
                    format(round(big$d, 2), nsmall = 2), if (any(
                      big$below_range + big$above_range > 0)) paste0(
                        ", ", vapply(big$below_range + big$above_range,
                                     share_label, ""), " beyond the ",
                        "training range") else "", ")")
      say(paste0("Its environment is distinctive: compared with the ",
                 "training folds, ", paste(out, collapse = "; "), "."))
    } else {
      say(paste0("Its environment is not distinctive (largest |d| ",
                 format(round(max(abs(e$d)), 2), nsmall = 2), "): the ",
                 "failure is not explained by different predictor values."))
    }
    if (!is.na(w$most_separated) && w$most_separated != w$fold) {
      say(paste0("The most separated fold is fold ", w$most_separated,
                 ", not the worst one."))
    }
  }
  bm <- x$by_metric
  if (!is.null(bm) && nrow(bm)) {
    same <- bm$metric[bm$worst_fold == w$fold & bm$metric != w$metric]
    other <- bm[bm$worst_fold != w$fold, , drop = FALSE]
    disc <- bm$worst_fold[bm$metric == "AUC"]
    cal <- bm$worst_fold[bm$metric == "calibration_slope"]
    say(paste0(if (length(same)) paste0("The same fold is worst under ",
                                         paste(same, collapse = ", "))
               else "No other metric has the same worst fold",
               if (nrow(other)) paste0("; another fold under ",
                 paste0(other$metric, " (fold ", other$worst_fold, ")",
                        collapse = ", ")) else "", ".",
               if (length(disc) && length(cal)) {
                 if (disc == cal) paste0(" Discrimination (AUC) and ",
                   "calibration (slope) fail in the same fold.") else
                   paste0(" Discrimination (AUC, fold ", disc, ") and ",
                          "calibration (slope, fold ", cal, ") fail in ",
                          "different folds: a fold can rank presences ",
                          "well and still be badly calibrated.")
               } else ""))
  }
  pr <- x$profile
  if (!is.null(pr)) {
    for (k in unique(pr$kind)) {
      q <- pr[pr$kind == k & !is.na(pr$AUC), , drop = FALSE]
      if (nrow(q) >= 2) {
        say(paste0("Error against ", k, " distance from the training ",
                   "records: AUC ", f(q$AUC[1]), " in the nearest class, ",
                   f(q$AUC[nrow(q)]), " in the farthest (MAE ",
                   f(q$MAE[1]), " to ", f(q$MAE[nrow(q)]), ")."))
      }
    }
  }
  st <- x$strata
  if (!is.null(st) && nrow(st)) {
    po <- attr(st, "pooled")
    ins <- st[st$part %in% c("inside AOA", "all") & !is.na(st$AUC), ,
              drop = FALSE]
    if (nrow(ins)) {
      lo <- ins[which.min(ins$AUC), ]
      pa <- po$AUC[po$part == lo$part]
      say(paste0("By stratum", if (lo$part == "inside AOA")
                   ", inside the area of applicability" else "",
                 ": AUC is lowest in ",
                 lo$stratum, " (", f(lo$AUC), " against ", f(pa),
                 " pooled). Error concentrated in one stratum is invisible ",
                 "to pooled metrics; the strata are candidate partitions, ",
                 "not validated regimes."))
    }
  }
  say(paste0("A poor fold is not a diagnosis: blocking can itself force ",
             "extrapolation (Roberts et al. 2017), so it may test a harder ",
             "transfer than the model will face. The audit reports the ",
             "conditions that accompany poor performance, not their cause."))
  cat("\nFolds:\n")
  show <- x$folds
  num <- vapply(show, is.double, logical(1))
  show[num] <- lapply(show[num], round, digits)
  print(show, row.names = FALSE)
  cat("", strwrap(paste0(
    "extent_km = diagonal of the fold's bounding box; dist_train = median ",
    "distance to the nearest record of the other folds (km, and in ",
    "standardised predictor units); max_d = largest |Cohen's d| of a ",
    "predictor between the fold and the others; rank 1 = worst under ",
    s$metric, ". Concentrated: worst fold at least 2 SD of the other folds ",
    "beyond their mean (a preENM default); distinctive: |d| >= 0.5 ",
    "(Cohen's medium effect). Effects in x$effects, the error-distance ",
    "profile in x$profile, strata in x$strata."), width = 78), sep = "\n")
  invisible(x)
}

#' Plot the worst-fold audit
#'
#' `type = "profile"`: AUC and MAE against the distance from the training
#' records, geographic and environmental (Brenning 2022), one point per
#' distance class, with the number of records; `"effects"`: the
#' standardised difference (Cohen's d) of each predictor between the worst
#' fold and the training folds, with lines at |d| = 0.5 and 0.8;
#' `"strata"`: AUC per stratum, inside and outside the area of
#' applicability; `"importance"`: the importance profile over distance.
#'
#' @param x A `worst_fold` object.
#' @param type `"profile"`, `"effects"`, `"strata"` or `"importance"`.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to; the format follows the
#'   extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @references Brenning, A. (2022) Spatial machine-learning model
#'   diagnostics: a model-agnostic distance-based approach. *International
#'   Journal of Geographical Information Science* 37, 584-606.
#'   \doi{10.1080/13658816.2022.2131789}
#' @seealso [worst_fold()], [plot_folds()]
#' @export
#' @examples
#' # see ?worst_fold
plot_worst_fold <- function(x, type = c("profile", "effects", "strata",
                                        "importance"),
                            base_size = 11, file = NULL, width = 2400,
                            height = 1350) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "worst_fold")) {
    stop("`x` must come from worst_fold().", call. = FALSE)
  }
  type <- match.arg(type)
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  if (type == "profile") {
    pr <- x$profile
    if (is.null(pr)) stop("Too few records for a distance profile.",
                          call. = FALSE)
    long <- rbind(data.frame(pr[c("kind", "distance", "n")], metric = "AUC",
                             value = pr$AUC),
                  data.frame(pr[c("kind", "distance", "n")], metric = "MAE",
                             value = pr$MAE))
    long <- long[!is.na(long$value), , drop = FALSE]
    long$kind <- factor(long$kind, c("geographic", "environmental"),
                        c("Geographic distance (km)",
                          "Environmental distance (SD units)"))
    long$kind <- droplevels(long$kind)
    return(ggplot2::ggplot(long, ggplot2::aes(.data$distance, .data$value,
                                              colour = .data$metric)) +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::geom_point(size = 2.2) +
      ggplot2::facet_wrap(~kind, scales = "free_x") +
      ggplot2::scale_colour_manual(values = c(AUC = "#1b9e77",
                                              MAE = "#d95f02"), name = NULL) +
      ggplot2::labs(x = "Median distance to the nearest training record",
                    y = "Held-out value",
                    title = "Error against distance from the training data",
                    subtitle = paste0(x$settings$n_bins, " classes of equal ",
                                      "size; ", x$settings$n,
                                      " held-out records.")) +
      theme_enm(base_size, ink, muted))
  }
  if (type == "effects") {
    e <- x$effects
    if (is.null(e)) stop("Give `env` or `vars` to worst_fold().",
                         call. = FALSE)
    e$variable <- factor(e$variable, rev(e$variable))
    e$size <- ifelse(abs(e$d) >= 0.8, "large (|d| >= 0.8)",
                     ifelse(abs(e$d) >= 0.5, "medium (|d| >= 0.5)",
                            "small"))
    cnt <- table(factor(e$size, c("large (|d| >= 0.8)",
                                  "medium (|d| >= 0.5)", "small")))
    lab <- paste0(names(cnt), ": ", as.vector(cnt))
    return(ggplot2::ggplot(e, ggplot2::aes(.data$d, .data$variable,
                                           fill = .data$size)) +
      ggplot2::geom_col(width = 0.6) +
      ggplot2::geom_vline(xintercept = c(-0.8, -0.5, 0.5, 0.8),
                          linetype = "dashed", colour = muted) +
      ggplot2::geom_vline(xintercept = 0, colour = ink) +
      ggplot2::scale_fill_manual(values = c(
        "large (|d| >= 0.8)" = "#b2182b", "medium (|d| >= 0.5)" = "#ef8a62",
        small = "#bdbdbd"), labels = stats::setNames(lab, names(cnt)),
        name = NULL, drop = FALSE) +
      ggplot2::labs(x = "Cohen's d (worst fold minus training folds)",
                    y = NULL,
                    title = paste0("What distinguishes fold ", x$worst$fold),
                    subtitle = paste0("Worst under ", x$worst$metric,
                                      "; dashed: |d| = 0.5 and 0.8.")) +
      theme_enm(base_size, ink, muted))
  }
  if (type == "strata") {
    st <- x$strata
    if (is.null(st)) stop("Give `strata` to worst_fold().", call. = FALSE)
    st <- st[!is.na(st$AUC), , drop = FALSE]
    return(ggplot2::ggplot(st, ggplot2::aes(.data$AUC, .data$stratum,
                                            colour = .data$part)) +
      ggplot2::geom_point(size = 2.6) +
      ggplot2::scale_colour_manual(values = c("inside AOA" = "#1b9e77",
                                              "outside AOA" = "#d95f02",
                                              all = "#7570b3"), name = NULL) +
      ggplot2::labs(x = "Held-out AUC", y = NULL,
                    title = "Held-out discrimination by stratum",
                    subtitle = paste0("Strata with at least ",
                                      x$settings$min_records,
                                      " records, presences and zeros.")) +
      theme_enm(base_size, ink, muted))
  }
  ip <- x$importance_profile
  if (is.null(ip)) stop("Give `importance` to worst_fold().", call. = FALSE)
  ggplot2::ggplot(ip, ggplot2::aes(.data$distance, .data$importance,
                                   colour = .data$variable)) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(size = 2) +
    ggplot2::scale_colour_brewer(palette = "Dark2") +
    ggplot2::labs(x = "Prediction distance", y = "Importance",
                  colour = NULL, title = "Importance over distance",
                  subtitle = "Importance computed in your software at each distance.") +
    theme_enm(base_size, ink, muted)
}
