# Truncation scenario set for benchmark_diagnostics() ----------------------------------

#' A crossed scenario set for testing truncation remedies
#'
#' Builds the [benchmark_unit()]s of a truncation experiment for
#' [benchmark_diagnostics()], crossing treatments against a common held-out
#' projection region, since no published experiment separates them. The
#' truth is yours (e.g. from [benchmark_truth()]); the models are fitted by
#' your `fit` function, so preENM fits nothing.
#'
#' **Each replicate** draws one realised occurrence of every cell from the
#' truth (Bernoulli), then the records and backgrounds that the treatments
#' share, so that treatments differ only in what they are meant to differ
#' in:
#' * `truncated_narrow`: `n_presence` records from the occupied cells of
#'   the `truncated` region, background from the same region;
#' * `truncated_wide`: the same records, background from the `wide` region
#'   (background-domain expansion with no new presence information);
#' * `supplemented_wide`: the same records with `supplement_share` of them
#'   replaced by records from the omitted environmental segment of the
#'   `full` range (the same number of records, so occurrence coverage is
#'   separated from sample size), on the same wide background;
#' * `corrected_wide`: the truncated records after `correct`, on the same
#'   wide background (the correction's own effect, without widening the
#'   fitting domain);
#' * `random_deletion_wide`: as many truncated records as the correction
#'   kept, removed at random, on the same background (whether the gain
#'   exceeds the effect of a smaller sample);
#' * `polygon_<name>`: the truncated records with background from each of
#'   `polygons` (e.g. `proposed`, `area_matched`, `environment_matched`:
#'   whether the geometry of a proposed area contributes beyond its size
#'   or environmental coverage);
#' * `full`: records and background from the whole `full` range (how much
#'   of the truncation-induced loss is recovered).
#'
#' **Evaluation.** Every treatment of a replicate is evaluated on the same
#' cells and regions: `within` (the truncated region), `transfer` (the
#' `projection` region) and `omitted` (the projection cells whose
#' environment lies outside the range of the truncated region on at least
#' one predictor), with the response recovery from `env`. A whole-map
#' improvement can coexist with failure exactly where truncation mattered,
#' so read the `omitted` region and the response separately. Pass the
#' result to [benchmark_diagnostics()] with `contrasts =
#' truncation_contrasts()`. Internal cross-validation is not used to judge
#' the treatments: it has been unreliable for identifying the benefit of
#' correction (Pili et al. 2025).
#'
#' **Correction.** `correct` takes the records (a data.frame with `x`, `y`
#' and the predictor values) and returns the rows to keep. The default is a
#' simple environmental thinning (one record per cell of a 10 x 10 x ...
#' grid over the predictors of the truncated records; preENM default, not
#' from the literature); give your own, e.g. a wrapper of
#' [thin_environment()].
#'
#' @param truth Occurrence probability ([terra::SpatRaster], 0-1).
#' @param env Predictors ([terra::SpatRaster]) on the grid of `truth`.
#' @param full,truncated,wide,projection Regions (polygons, logical rasters
#'   or one logical value per cell): the whole range sampled by the
#'   full-information fit, the truncated sampling region, the wide background
#'   domain, and the held-out projection region.
#' @param fit Your model: `function(presence, background, env)` returning
#'   a prediction (raster or vector over the cells of `truth`, 0-1).
#'   `presence` and `background` are data.frames with `x`, `y` and the
#'   predictor values.
#' @param correct Optional `function(records, env)` returning the rows of
#'   `records` to keep (see Details).
#' @param polygons Optional named list of regions (given in the same ways) to
#'   draw the background from, e.g. `list(proposed = ...,
#'   area_matched = ..., environment_matched = ...)`.
#' @param diagnose Optional `function(presence, background, env,
#'   prediction)` returning a named list of diagnostic rasters or vectors,
#'   with optional attributes `direction` and `support` (as in
#'   [benchmark_unit()]).
#' @param n_presence,n_background Records and background points per
#'   treatment.
#' @param supplement_share Share of the records replaced by records from
#'   the omitted segment in `supplemented_wide`.
#' @param replicates Number of realisations.
#' @param scenario Name of the scenario (call once per species-landscape
#'   scenario, with different names).
#' @param prevalence_target Optional target prevalence, recorded.
#' @param seed Seed.
#' @return A list of [benchmark_unit()]s, with attribute `omitted_share`
#'   (the share of the projection cells in the omitted segment).
#' @references Pili, A.N., Leroy, B., Zurell, D. (2025) Correcting
#'   environmental sampling bias improves transferability of species
#'   distribution models. *Ecography* 2025, e08002. \doi{10.1002/ecog.08002}
#'
#'   Chevalier, M., Broennimann, O., Cornuault, J., Guisan, A. (2021) Data
#'   integration methods to account for spatial niche truncation effects in
#'   regional projections of species distribution. *Ecological
#'   Applications* 31, e02427. \doi{10.1002/eap.2427}
#' @seealso [benchmark_diagnostics()], [truncation_contrasts()],
#'   [truncation_remedy()]
#' @export
#' @examples
#' \donttest{
#' sim <- simulate_enm_data(seed = 1)
#' x <- terra::init(sim$truth, "x")
#' # an envelope model (1 inside the range of the records' predictors)
#' envelope <- function(presence, background, env) {
#'   v <- terra::values(env)
#'   r <- apply(presence[names(env)], 2, range)
#'   inside <- rep(TRUE, nrow(v))
#'   for (k in colnames(v)) inside <- inside & v[, k] >= r[1, k] &
#'     v[, k] <= r[2, k]
#'   as.numeric(inside)
#' }
#' units <- truncation_scenario_set(sim$truth, sim$env, full = x > 0,
#'                                  truncated = x < 19, wide = x < 21,
#'                                  projection = x >= 19, fit = envelope,
#'                                  replicates = 3)
#' b <- benchmark_diagnostics(units, split = NULL,
#'                            contrasts = truncation_contrasts(),
#'                            n_boot = 200)
#' b$contrasts[, c("contrast", "use", "difference")]
#' }
truncation_scenario_set <- function(truth, env, full, truncated, wide,
                                    projection, fit, correct = NULL,
                                    polygons = NULL, diagnose = NULL,
                                    n_presence = 100, n_background = 1000,
                                    supplement_share = 0.2, replicates = 5,
                                    scenario = "truncation",
                                    prevalence_target = NA_real_, seed = 1) {
  if (!inherits(truth, "SpatRaster")) {
    stop("`truth` must be a SpatRaster.", call. = FALSE)
  }
  if (!is.function(fit)) stop("`fit` must be a function: your model.",
                              call. = FALSE)
  e <- as_grid(env)
  if (!terra::compareGeom(e, truth, stopOnError = FALSE)) {
    stop("`env` must be on the grid of `truth`.", call. = FALSE)
  }
  n <- terra::ncell(truth)
  tv <- terra::values(truth[[1]])[, 1]
  ev <- terra::values(e)
  xy <- terra::xyFromCell(truth, seq_len(n))
  reg <- function(r, what) {
    v <- bench_region(r, truth[[1]], what, n)
    !is.na(v) & v != 0 & !is.na(tv) & stats::complete.cases(ev)
  }
  R_full <- reg(full, "full")
  R_trunc <- reg(truncated, "truncated")
  R_wide <- reg(wide, "wide")
  R_proj <- reg(projection, "projection")
  if (!any(R_trunc) || !any(R_proj)) {
    stop("The truncated and projection regions must not be empty.",
         call. = FALSE)
  }
  rng <- apply(ev[R_trunc, , drop = FALSE], 2, range)
  outside <- rep(FALSE, n)
  for (k in seq_len(ncol(ev))) {
    outside <- outside | ev[, k] < rng[1, k] | ev[, k] > rng[2, k]
  }
  outside[is.na(outside)] <- FALSE
  R_omit <- R_proj & outside
  if (!any(R_omit)) {
    warning("No projection cell lies outside the environment of the ",
            "truncated region: the truncation omits nothing.", call. = FALSE)
  }
  pol <- NULL
  if (!is.null(polygons)) {
    if (!is.list(polygons) || is.null(names(polygons))) {
      stop("`polygons` must be a named list of regions.", call. = FALSE)
    }
    pol <- lapply(names(polygons), function(k) reg(polygons[[k]], k))
    names(pol) <- names(polygons)
  }
  if (is.null(correct)) correct <- env_grid_thin
  rows_of <- function(cells) {
    data.frame(x = xy[cells, 1], y = xy[cells, 2], ev[cells, , drop = FALSE],
               check.names = FALSE)
  }
  draw <- function(pool, k) {
    pool <- which(pool)
    if (!length(pool)) return(integer(0))
    if (length(pool) <= k) return(pool)
    pool[sample.int(length(pool), k)]
  }
  eval_cells <- which(!is.na(tv) & stats::complete.cases(ev))
  regions <- list(within = R_trunc, transfer = R_proj, omitted = R_omit)
  units <- list()
  keep_random_state()
  for (r in seq_len(replicates)) {
    set.seed(seed + r)
    occ <- stats::rbinom(n, 1, ifelse(is.na(tv), 0, tv))
    P_tr <- draw(R_trunc & occ == 1, n_presence)
    if (length(P_tr) < n_presence) {
      message("Replicate ", r, ": only ", length(P_tr), " occupied cells ",
              "in the truncated region.")
    }
    P_full <- draw(R_full & occ == 1, n_presence)
    n_sup <- round(supplement_share * length(P_tr))
    S <- draw(R_full & outside & occ == 1, n_sup)
    P_sup <- c(P_tr[seq_len(length(P_tr) - length(S))], S)
    keep <- correct(rows_of(P_tr), e)
    if (is.logical(keep)) keep <- which(keep)
    P_cor <- P_tr[keep]
    P_rnd <- P_tr[sort(sample.int(length(P_tr), length(P_cor)))]
    B_narrow <- draw(R_trunc, n_background)
    B_wide <- draw(R_wide, n_background)
    B_full <- draw(R_full, n_background)
    design <- list(
      truncated_narrow = list(P_tr, B_narrow),
      truncated_wide = list(P_tr, B_wide),
      supplemented_wide = list(P_sup, B_wide),
      corrected_wide = list(P_cor, B_wide),
      random_deletion_wide = list(P_rnd, B_wide),
      full = list(P_full, B_full))
    if (!is.null(pol)) {
      for (k in names(pol)) {
        design[[paste0("polygon_", k)]] <- list(P_tr, draw(pol[[k]],
                                                           n_background))
      }
    }
    for (tr in names(design)) {
      pr <- rows_of(design[[tr]][[1]])
      bg <- rows_of(design[[tr]][[2]])
      pred <- fit(pr, bg, e)
      pv <- bench_values(pred, truth[[1]], "the prediction of `fit`", n)
      dg <- NULL
      dir <- NULL
      sup <- NULL
      if (!is.null(diagnose)) {
        dg <- diagnose(pr, bg, e, pred)
        dir <- attr(dg, "direction")
        sup <- attr(dg, "support")
      }
      units[[length(units) + 1]] <- benchmark_unit(
        scenario, truth = truth[[1]], prediction = pv, diagnostics = dg,
        replicate = r, treatment = tr, direction = dir, support = sup,
        records = pr, background = bg, occurrence = occ,
        regions = regions, env = e, prevalence_target = prevalence_target,
        pb_ratio = nrow(pr) / max(nrow(bg), 1), cells = eval_cells,
        seed = seed + r)
    }
  }
  structure(units, omitted_share = sum(R_omit) / sum(R_proj))
}

# Default correction (internal): one record per cell of a 10-bin grid over
# each predictor of the records
env_grid_thin <- function(records, env) {
  v <- records[, names(env), drop = FALSE]
  key <- do.call(paste, lapply(v, function(z) {
    r <- range(z, na.rm = TRUE)
    if (diff(r) == 0) return(rep(1L, length(z)))
    pmin(10L, 1L + floor((z - r[1]) / diff(r) * 10))
  }))
  which(!duplicated(key))
}
