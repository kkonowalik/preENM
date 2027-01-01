# How many runs and background sets are enough? ---------------------------------

#' How many runs and background sets are enough?
#'
#' **In plain words.** You fitted your models with 3 background
#' (pseudo-absence) sets and 5 runs each and averaged them. Would 10 sets
#' have given a different map? Would 100 runs? An ensemble of replicates
#' is an average, and an average of a few noisy replicates is itself
#' noisy: redraw the background sets or the runs and the map changes a
#' little. `replicate_sufficiency()` measures how much, from the models you
#' already have, and works out how many sets and runs would make that
#' noise smaller than a tolerance you choose, at the least cost. Use it
#' before the full run, on a small pilot fitted with more sets and runs
#' than you think you need (e.g. 5 x 5): preENM fits nothing, so the pilot
#' is fitted with your modelling software.
#'
#' More replicates do not make any single model better; they make the
#' *average* over replicates, and the spread around it, less noisy. The
#' question "how many are enough" is therefore the question of the Monte
#' Carlo error of the ensemble (Koehler et al. 2009): the standard error of
#' the mean of the replicates, which shrinks as one over the square root of
#' their number.
#'
#' **Method.** Background sets and runs are nested: each set is a new draw
#' of background points, and each run within a set is a new partition,
#' bootstrap or seed. In every cell (or variable, or metric) a nested
#' analysis of variance of the pilot models splits the variance of the
#' predictions into a part between sets (`var_set`) and a part between runs
#' within a set (`var_run`) (Searle et al. 1992). The Monte Carlo error of
#' the mean of `B` sets with `R` runs each is then
#' `sqrt(var_set / B + var_run / (B * R))`. More runs only shrink the second
#' term: when most of the noise is between sets, 100 runs of 3 sets are
#' worse than 3 runs of 10 sets. With a cost per set and per run, the
#' cheapest design that reaches the tolerance follows (the optimal
#' allocation of two-stage sampling, Cochran 1977): about
#' `sqrt(cost_set / cost_run * var_run / var_set)` runs per set, computed
#' here exactly over whole numbers of sets and runs.
#'
#' **Few sets.** The variance between sets in one cell rests on `B - 1`
#' degrees of freedom, so with 3-5 sets the per-cell estimates are noisy,
#' and their upper quantile overstates the need. With `moderate = TRUE`
#' (default) they are shrunk towards a common value by empirical Bayes
#' (Smyth 2004), as far as their spread exceeds what sampling noise alone
#' would give. A bootstrap of the sets gives an interval of the number of
#' sets needed.
#'
#' **Several algorithms.** The ensemble is built per set and run as the
#' (weighted) mean of the algorithms, so background sets shared by all
#' algorithms are handled correctly. Each algorithm is also judged on its
#' own: one algorithm (often a random forest or a boosted tree) may need
#' many more replicates than another. Its noise enters the ensemble scaled
#' by its weight, so the ensemble may be precise while a map of that
#' algorithm alone is not.
#'
#' **What can be judged.** Use `what` to choose the output:
#'
#' * `"map"` (default): predictions in cells. Targets: the ensemble mean
#'   map (always), the binary map at `threshold` (the share of cells
#'   expected on the other side of the threshold than with infinitely many
#'   replicates, from the normal approximation of the error in each cell),
#'   and the map of the standard deviation between models (`sd_map = TRUE`;
#'   its error is estimated by resampling sets and runs of the pilot, and
#'   extrapolated as one over the number of sets; approximate).
#' * `"importance"`: variable importance, normalised to shares in every
#'   model. The error of each variable's mean share, and whether the order
#'   of neighbouring variables is resolved (their difference larger than
#'   twice its error, computed on the paired differences).
#' * `"evaluation"`: evaluation scores of the runs (e.g. TSS, AUC on the
#'   held-out folds). The error of each algorithm's mean score, and whether
#'   the order of algorithms is resolved. This is the question of how many
#'   runs are needed to compare algorithms, which may differ from how many
#'   are needed for the maps.
#'
#' **Input.** Any software: a [terra::SpatRaster] of predictions, one layer
#' per model (read only at a random sample of `n_cells` cells), a matrix or
#' data.frame with one column per model and one row per cell, or a long
#' table (one row per model and unit, with `value` and `id`), as biomod2's
#' `get_evaluations()` and `get_variables_importance()` return. `design`
#' gives the set, run and algorithm of each model; without it, model names
#' in biomod2's format (`species_PA1_RUN2_GLM`) are read. Full models
#' (biomod2's `allRun`) are a different kind of model from the runs: when
#' both are present, `full_models` chooses which to judge.
#'
#' **Status, assumptions and limits.** The variance components and the
#' error of the mean are established (Searle et al. 1992; Cochran 1977;
#' Koehler et al. 2009); their use to choose the number of background sets
#' and runs of distribution models is a preENM method. Assumptions: the
#' sets and runs of the pilot are random draws of the kind you would add
#' (the same number of background points, the same partitioning); the
#' error then shrinks as one over the square root of their number, which
#' holds for means and is approximate for the SD map and the binary map.
#' The variance between sets rests on `B - 1` degrees of freedom: with 3-5
#' sets the advice is rough, and the printout gives a bootstrap interval of
#' the number of sets needed. The error measured is the noise of
#' replication only, not the bias of the models: a precise ensemble can be
#' precisely wrong. Barbet-Massin et al. (2012) advised repeating the draw
#' of pseudo-absences and averaging the runs when few pseudo-absences are
#' drawn; this function says how many repetitions your models need.
#' **Defaults** (`tolerance` 0.01 on the 0-1 scale, the 90% of cells,
#' `binary_tolerance` 1% of the cells, twice the error to call an order
#' resolved) are preENM defaults, not from the literature.
#'
#' **What to vary.** `tolerance` and `quantile` (how precise, and in how
#' much of the area), `cost` (the cost of a set relative to a run, see
#' below), the target (mean, binary, SD, importance, evaluation) and the
#' pilot (more sets make the advice firmer).
#'
#' **Cost.** `cost = c(set = 0, run = 1)` (default) treats every model as
#' equally costly. When each set carries an extra cost (e.g. full models
#' projected to every period for every set, while the runs are only
#' evaluated), give it in units of one run, e.g. `c(set = 20, run = 1)`.
#'
#' @param x Predictions of the individual models of the pilot (one per set,
#'   run and algorithm; never an ensemble, which has already averaged the
#'   replicates): a [terra::SpatRaster] (or files) with one layer per
#'   model, e.g. biomod2's `get_predictions()` of a `BIOMOD_Projection()`
#'   with `models.chosen = "all"`, a matrix or data.frame with one column per model (columns `x`
#'   and `y` are kept as coordinates), or a long data.frame (give `value`).
#' @param design Optional data.frame with one row per model (in the order of
#'   the layers or columns, or with a column `model` or `layer` naming
#'   them) and columns for the set, run and algorithm. Without it, biomod2
#'   model names are read.
#' @param what `"map"`, `"importance"` or `"evaluation"` (see Details).
#' @param set,run,algorithm Column names of the set, run and algorithm in
#'   `design` or in the long table. By default the usual names are found
#'   (`set`/`PA`, `run`/`RUN`/`replicate`/`fold`, `algorithm`/`algo`). A
#'   missing set column means one set; a missing run column, one run per
#'   model; a missing algorithm column, one algorithm.
#' @param id,value For a long table: the column naming the unit (cell,
#'   variable or metric; default `variable`/`expl.var` for importance,
#'   `metric`/`metric.eval` for evaluation) and the column of values
#'   (default `importance`/`var.imp` or `validation`/`value`). Repeated
#'   rows of a model and unit (e.g. permutation repeats) are averaged.
#' @param model Optional column of the long table naming the model (e.g.
#'   `full.name`), used to read biomod2 names when the set, run and
#'   algorithm columns are absent.
#' @param tolerance Largest acceptable Monte Carlo error (one standard
#'   error) of the mean: 0.01 by default (0-1 scale; for importance, shares;
#'   for evaluation, the units of the metric).
#' @param quantile Share of the cells whose error must be within the
#'   tolerance (default 0.9 for maps, 1, every row, for importance and
#'   evaluation).
#' @param cost Cost of one set and of one run, named `set` and `run`.
#' @param threshold Optional threshold of the binary map (`what = "map"`): a
#'   number (on 0-1, or on the scale of the predictions) or a [thresholds()]
#'   result.
#' @param binary_tolerance Acceptable share of cells on the other side of
#'   the threshold than with infinitely many replicates.
#' @param sd_map Also judge the map of the standard deviation between models.
#' @param weights Optional weights of the algorithms in the ensemble, named.
#' @param full_models When both runs and full models (`allRun`, `full`) are
#'   present: `"drop"` the full models or keep `"only"` them.
#' @param normalise For importance: normalise to shares in every model.
#' @param moderate Moderate the per-unit variances by empirical Bayes.
#' @param max_sets,max_runs Largest numbers of sets and runs considered.
#' @param n_cells Cells sampled from a raster.
#' @param n_boot Bootstrap resamples of the sets for the interval of the
#'   number of sets needed (0 to skip).
#' @param n_resample Resamples per subset size for the SD map.
#' @param rescale Bring map predictions to the 0-1 scale, with one scale for
#'   all models (`TRUE`, `FALSE` or the scale as a number, e.g. 1000); see
#'   *Prediction scales* in [extract_predictions()].
#' @param seed Random seed.
#' @return An object of class `replicate_sufficiency`: `pilot` (sets, runs,
#'   algorithms, models, units), `units` (per cell, variable or metric: the
#'   mean, `sd_set`, `sd_run`, the error now and, for maps, coordinates and
#'   the probability of changing class), `algorithms` (per algorithm and
#'   the ensemble: noise, error now, the cheapest design), `designs` (for
#'   every number of runs per set, the sets needed and the cost),
#'   `recommended`, `interval` (bootstrap interval of the sets needed),
#'   `binary`, `sd_map`, `ranks` (importance) or `comparisons`
#'   (evaluation), and `settings`. See [plot_replicate_sufficiency()] and
#'   [write_replicate_sufficiency()].
#' @references Koehler, E., Brown, E., Haneuse, S.J.-P.A. (2009) On the
#'   assessment of Monte Carlo error in simulation-based statistical
#'   analyses. *The American Statistician* 63, 155-162.
#'   \doi{10.1198/tast.2009.0030}
#'
#'   Searle, S.R., Casella, G., McCulloch, C.E. (1992) *Variance
#'   Components*. Wiley, New York. \doi{10.1002/9780470316856}
#'
#'   Smyth, G.K. (2004) Linear models and empirical Bayes methods for
#'   assessing differential expression in microarray experiments.
#'   *Statistical Applications in Genetics and Molecular Biology* 3, 3.
#'   \doi{10.2202/1544-6115.1027}
#'
#'   Cochran, W.G. (1977) *Sampling Techniques*, 3rd edn. Wiley, New York
#'   (chapter 10, two-stage sampling).
#'
#'   Barbet-Massin, M., Jiguet, F., Albert, C.H., Thuiller, W. (2012)
#'   Selecting pseudo-absences for species distribution models: how, where
#'   and how many? *Methods in Ecology and Evolution* 3, 327-338.
#'   \doi{10.1111/j.2041-210X.2011.00172.x}
#' @seealso [background_sufficiency()] (how many background points),
#'   [partition_uncertainty()] (which factor dominates),
#'   [importance_stability()], [cv_sensitivity()], [ensemble_models()]
#' @export
#' @examples
#' # A pilot of 4 background sets x 3 runs x 2 algorithms, simulated so
#' # that the background sets matter more than the runs
#' set.seed(1)
#' sim <- simulate_enm_data(seed = 1)
#' base <- terra::values(sim$models[["GLM"]], mat = FALSE)
#' cells <- sample(which(!is.na(base)), 2000)
#' design <- expand.grid(run = 1:3, set = 1:4, algorithm = c("GLM", "RF"))
#' set_eff <- matrix(stats::rnorm(2000 * 4, 0, 0.04), 2000)
#' pred <- sapply(seq_len(nrow(design)), function(i) {
#'   d <- design[i, ]
#'   noise <- if (d$algorithm == "RF") 0.08 else 0.02
#'   pmin(1, pmax(0, base[cells] + set_eff[, d$set] +
#'                  stats::rnorm(2000, 0, noise)))
#' })
#' rs <- replicate_sufficiency(pred, design, threshold = 0.5)
#' rs
#' plot_replicate_sufficiency(rs)
#'
#' # The same question for variable importance (a long table)
#' imp <- expand.grid(variable = c("temp", "prec", "soil"), run = 1:3,
#'                    set = 1:4, algorithm = "GLM", stringsAsFactors = FALSE)
#' imp$importance <- c(temp = 0.5, prec = 0.3, soil = 0.2)[imp$variable] +
#'   stats::rnorm(nrow(imp), 0, 0.05)
#' replicate_sufficiency(imp, what = "importance", value = "importance")
replicate_sufficiency <- function(x, design = NULL,
                                  what = c("map", "importance", "evaluation"),
                                  set = NULL, run = NULL, algorithm = NULL,
                                  id = NULL, value = NULL, model = NULL,
                                  tolerance = 0.01, quantile = NULL,
                                  cost = c(set = 0, run = 1),
                                  threshold = NULL, binary_tolerance = 0.01,
                                  sd_map = FALSE, weights = NULL,
                                  full_models = c("drop", "only"),
                                  normalise = TRUE, moderate = TRUE,
                                  max_sets = 100,
                                  max_runs = 50, n_cells = 5000, n_boot = 200,
                                  n_resample = 30, rescale = TRUE, seed = 1) {
  what <- match.arg(what)
  full_models <- match.arg(full_models)
  if (!is.numeric(tolerance) || length(tolerance) != 1 || tolerance <= 0) {
    stop("`tolerance` must be one positive number.", call. = FALSE)
  }
  if (is.null(quantile)) quantile <- if (what == "map") 0.9 else 1
  if (quantile <= 0 || quantile > 1) {
    stop("`quantile` must be in (0, 1].", call. = FALSE)
  }
  cost <- rs_cost(cost)
  if (is.null(x)) {
    stop("`x` is NULL", switch(what,
      evaluation = paste0(": it holds no evaluation scores. biomod2 computes ",
                          "them only when BIOMOD_Modeling() gets ",
                          "`metric.eval`, e.g. c(\"TSS\", \"AUCroc\")"),
      importance = paste0(": it holds no variable importance. biomod2 ",
                          "computes it only when BIOMOD_Modeling() gets ",
                          "`var.import`, e.g. 3")), ".", call. = FALSE)
  }
  if (!is.null(threshold) && what != "map") {
    stop("`threshold` applies to maps (what = \"map\").", call. = FALSE)
  }
  keep_random_state()
  set.seed(seed)
  inp <- rs_input(x, design, what, set, run, algorithm, id, value, model,
                  n_cells)
  Y <- inp$Y
  D <- inp$D
  # full models against runs
  full <- grepl("^(allrun|full|all)$", tolower(D$run))
  if (full_models == "only" && !any(full)) {
    stop("No full models among the predictions (biomod2 calls their run ",
         "allRun): leave out `full_models = \"only\"` to judge the runs.",
         call. = FALSE)
  }
  if (any(full) && !all(full)) {
    keep <- if (full_models == "drop") !full else full
    message(sum(!keep), " ", if (full_models == "drop") "full models" else
      "runs", " left out (full_models = \"", full_models, "\"): full ",
      "models and runs are different kinds of replicate.")
    Y <- Y[, keep, drop = FALSE]
    D <- D[keep, , drop = FALSE]
  }
  # incomplete units
  bad <- rowSums(!is.finite(Y)) > 0
  if (any(bad)) {
    if (all(bad)) stop("No unit has values for every model.", call. = FALSE)
    message(sum(bad), " ", inp$unit, "(s) without values in every model ",
            "left out.")
    Y <- Y[!bad, , drop = FALSE]
    inp$U <- inp$U[!bad, , drop = FALSE]
  }
  divisor <- 1
  if (what == "map" && (is.numeric(rescale) || max(Y) > scale_tolerance)) {
    # one scale for all replicates
    h <- harmonise_scales(stats::setNames(as.data.frame(Y), colnames(Y)),
                          rescale, "predictions", group = "all")
    divisor <- unique(unname(h$divisor))
    if (any(divisor != 1)) Y <- sweep(Y, 2, unname(h$divisor), "/")
  }
  if (what == "importance" && normalise) {
    Y <- pmax(Y, 0)
    cs <- colSums(Y)
    cs[cs == 0] <- NA
    Y <- sweep(Y, 2, cs, "/")
    Y[!is.finite(Y)] <- 0
  }
  D$set <- as.character(D$set)
  D$run <- as.character(D$run)
  D$algorithm <- as.character(D$algorithm)
  algs <- unique(D$algorithm)
  if (is.null(weights)) {
    weights <- stats::setNames(rep(1, length(algs)), algs)
  } else {
    if (is.null(names(weights)) || !all(algs %in% names(weights))) {
      stop("`weights` must be named by the algorithms: ",
           paste(algs, collapse = ", "), ".", call. = FALSE)
    }
    weights <- weights[algs]
  }
  weights <- weights / sum(weights)
  set_lv <- unique(D$set)

  # components: every algorithm, and the ensemble (or, for evaluation, the
  # combination "every algorithm")
  comps <- lapply(algs, function(a) {
    j <- D$algorithm == a
    rs_comp(Y[, j, drop = FALSE], D$set[j], D$run[j], moderate)
  })
  names(comps) <- algs
  ens_name <- if (length(algs) == 1) {
    if (algs == "all") "replicate" else algs
  } else
    if (what == "evaluation") "every algorithm" else "ensemble"
  if (length(algs) > 1 && what != "evaluation") {
    E <- rs_ensemble(Y, D, weights)
    comps[["ensemble"]] <- rs_comp(E$Y, E$set, E$run, moderate)
  }
  main <- if (length(algs) == 1) algs else
    if (what == "evaluation") NULL else "ensemble"

  # designs: for every component, then the target
  des <- lapply(comps, rs_search, q = quantile, tol = tolerance,
                cost = cost, max_sets = max_sets, max_runs = max_runs)
  target <- if (is.null(main)) rs_combine(des, cost) else des[[main]]
  best <- rs_best(target)
  cp_main <- if (is.null(main)) NULL else comps[[main]]
  pilot <- rs_pilot(comps, D, inp, Y)
  now_err <- if (is.null(main)) {
    max(vapply(comps, function(cp) rs_q(sqrt(rs_se2(cp)), quantile),
               numeric(1)))
  } else rs_q(sqrt(rs_se2(cp_main)), quantile)

  # algorithm table
  atab <- do.call(rbind, lapply(names(comps), function(a) {
    cp <- comps[[a]]
    se2 <- rs_se2(cp)
    b <- rs_best(des[[a]])
    vs <- rs_known(cp)
    now_r <- des[[a]][des[[a]]$runs == min(max(1, round(cp$R)),
                                           max(des[[a]]$runs)), ]
    data.frame(
      algorithm = a,
      weight = if (a %in% names(weights)) unname(weights[a]) else NA_real_,
      sets = cp$B, runs = round(cp$R, 2),
      sd_set = if (vs$sets) stats::median(sqrt(cp$sB2)) else NA_real_,
      sd_run = if (vs$runs) stats::median(sqrt(cp$sW2)) else NA_real_,
      error_now = rs_q(sqrt(se2), quantile),
      share_set = rs_share(cp),
      sets_needed = now_r$sets[1],
      best_sets = b$sets, best_runs = b$runs, best_cost = b$cost,
      stringsAsFactors = FALSE)
  }))
  rownames(atab) <- NULL
  spread <- do.call(rbind, lapply(names(comps), function(a) {
    cp <- comps[[a]]
    k <- rs_known(cp)
    qs <- function(v, ok) if (!ok) c(NA_real_, NA_real_) else
      stats::quantile(sqrt(v), c(0.25, 0.75), na.rm = TRUE, names = FALSE)
    data.frame(algorithm = a,
               source = c("set", "run"),
               median = c(if (k$sets) stats::median(sqrt(cp$sB2)) else NA,
                          if (k$runs) stats::median(sqrt(cp$sW2)) else NA),
               rbind(qs(cp$sB2, k$sets), qs(cp$sW2, k$runs)),
               stringsAsFactors = FALSE)
  }))
  names(spread)[4:5] <- c("q25", "q75")

  # units
  U <- inp$U
  if (!is.null(main)) {
    U$mean <- cp_main$mean
    U$sd_set <- if (rs_known(cp_main)$sets) sqrt(cp_main$sB2) else NA_real_
    U$sd_run <- if (rs_known(cp_main)$runs) sqrt(cp_main$sW2) else NA_real_
    U$error_now <- sqrt(rs_se2(cp_main))
  } else {
    for (a in algs) {
      U[[paste0("mean_", a)]] <- comps[[a]]$mean
      U[[paste0("error_", a)]] <- sqrt(rs_se2(comps[[a]]))
    }
  }

  # bootstrap interval of the sets needed at the recommended runs
  interval <- NULL
  if (pilot$sets >= 3 && n_boot > 0 && !is.null(best$runs) &&
      !is.na(best$runs)) {
    interval <- rs_boot(comps, main, set_lv, best$runs, quantile, tolerance,
                        max_sets, n_boot)
  }

  # binary map
  binary <- NULL
  threshold <- scale_threshold(threshold_of(threshold), max(divisor))
  if (!is.null(threshold) && !is.null(main)) {
    binary <- rs_binary(cp_main, threshold, binary_tolerance, cost, max_sets,
                        max_runs)
    U$flip_now <- binary$flip_cells
    binary$flip_cells <- NULL
  }
  # SD map
  sdm <- NULL
  if (sd_map && what == "map") {
    sdm <- rs_sdmap(Y, D, quantile, tolerance, cost, max_sets, max_runs,
                    n_resample)
    if (!is.null(sdm$error_cells)) U$sd_map_error <- sdm$error_cells
    sdm$error_cells <- NULL
  }
  ranks <- NULL
  comparisons <- NULL
  if (what == "importance") {
    ranks <- rs_ranks(if (length(algs) > 1) E else
                        list(Y = Y, set = D$set, run = D$run),
                      U$id, cp_main$R)
  }
  if (what == "evaluation" && length(algs) > 1) {
    comparisons <- rs_compare(Y, D, U$id)
  }
  trivial <- all(vapply(comps, function(cp) {
    all(c(cp$sB2, cp$sW2) <= 1e-12, na.rm = TRUE)
  }, logical(1)))
  if (trivial) {
    warning("The replicates agree exactly: there is no Monte Carlo error ",
            "to judge (are the runs really different draws?).",
            call. = FALSE)
  }
  structure(list(pilot = pilot, units = U, algorithms = atab,
                 spread = spread,
                 designs = target, designs_by_algorithm = des,
                 recommended = best, error_now = now_err,
                 interval = interval, binary = binary, sd_map = sdm,
                 ranks = ranks, comparisons = comparisons,
                 settings = list(what = what, tolerance = tolerance,
                                 quantile = quantile, cost = cost,
                                 threshold = threshold,
                                 binary_tolerance = binary_tolerance,
                                 weights = weights, max_sets = max_sets,
                                 max_runs = max_runs, divisor = divisor,
                                 target = if (is.null(main)) ens_name
                                 else main, label = ens_name,
                                 unit = inp$unit,
                                 trivial = trivial)),
            class = "replicate_sufficiency")
}

# Internals ----------------------------------------------------------------------

rs_cost <- function(cost) {
  if (!is.numeric(cost) || length(cost) != 2 || any(cost < 0)) {
    stop("`cost` must be two non-negative numbers named `set` and `run`.",
         call. = FALSE)
  }
  if (is.null(names(cost))) names(cost) <- c("set", "run")
  if (!all(c("set", "run") %in% names(cost))) {
    stop("`cost` must be named `set` and `run`.", call. = FALSE)
  }
  if (cost[["run"]] <= 0) stop("The cost of a run must be positive.",
                               call. = FALSE)
  cost[c("set", "run")]
}

rs_q <- function(v, q) {
  v <- v[is.finite(v)]
  if (!length(v)) return(NA_real_)
  stats::quantile(v, q, names = FALSE, type = 7)
}

rs_pick <- function(nm, cand, given, what) {
  if (!is.null(given)) {
    if (!given %in% nm) stop("Column `", given, "` not found in ", what, ".",
                             call. = FALSE)
    return(given)
  }
  hit <- cand[cand %in% nm]
  if (length(hit)) hit[1] else NULL
}

# biomod2 model names: species_PA1_RUN2_GLM, species_allData_allRun_RF
rs_parse_biomod2 <- function(nm) {
  re <- "^(.*)_(PA[0-9]+|allData)_(RUN[0-9]+|allRun)_(.+)$"
  ok <- grepl(re, nm)
  if (!all(ok)) return(NULL)
  data.frame(set = sub(re, "\\2", nm), run = sub(re, "\\3", nm),
             algorithm = sub(re, "\\4", nm), stringsAsFactors = FALSE)
}

rs_design <- function(design, models, set, run, algorithm) {
  if (is.null(design)) {
    D <- rs_parse_biomod2(models)
    if (is.null(D)) {
      stop("Give `design` (the set, run and algorithm of every model): the ",
           "model names are not in biomod2's format ",
           "(species_PA1_RUN1_GLM).", call. = FALSE)
    }
    return(D)
  }
  design <- as.data.frame(design, stringsAsFactors = FALSE)
  key <- intersect(c("model", "layer"), names(design))
  if (length(key)) {
    i <- match(models, as.character(design[[key[1]]]))
    if (anyNA(i)) {
      stop("Models not in `design`: ",
           paste(utils::head(models[is.na(i)], 5), collapse = ", "), ".",
           call. = FALSE)
    }
    design <- design[i, , drop = FALSE]
  } else if (nrow(design) != length(models)) {
    stop("`design` has ", nrow(design), " rows for ", length(models),
         " models.", call. = FALSE)
  }
  nm <- names(design)
  sc <- rs_pick(nm, c("set", "PA", "pa", "background", "bg"), set, "design")
  rc <- rs_pick(nm, c("run", "RUN", "replicate", "rep", "fold", "dataset"),
                run, "design")
  ac <- rs_pick(nm, c("algorithm", "algo", "model_type", "method"),
                algorithm, "design")
  D <- data.frame(set = if (is.null(sc)) "1" else design[[sc]],
                  algorithm = if (is.null(ac)) "all" else design[[ac]],
                  stringsAsFactors = FALSE)
  D$run <- if (is.null(rc)) {
    stats::ave(seq_len(nrow(D)), D$set, D$algorithm, FUN = seq_along)
  } else design[[rc]]
  D[c("set", "run", "algorithm")]
}

rs_input <- function(x, design, what, set, run, algorithm, id, value, model,
                     n_cells) {
  unit <- switch(what, map = "cell", importance = "variable",
                 evaluation = "metric")
  if (inherits(x, "enm_ensemble")) {
    stop("An ensemble has already averaged its replicates: give the maps of ",
         "the single models.", call. = FALSE)
  }
  if (is_map_list(x) && length(x) && what == "map") x <- as_grid(x)
  if (inherits(x, c("SpatRaster", "RasterLayer", "RasterStack",
                    "RasterBrick")) || is.character(x)) {
    if (what != "map") stop("Rasters are predictions: use what = \"map\".",
                            call. = FALSE)
    r <- if (is.character(x)) terra::rast(x) else as_grid(x)
    nm <- names(r)
    if (terra::ncell(r) <= n_cells) {
      s <- terra::as.data.frame(r, xy = TRUE, na.rm = TRUE)
    } else {
      s <- terra::spatSample(r, size = n_cells, method = "random",
                             na.rm = TRUE, xy = TRUE, values = TRUE)
    }
    Y <- as.matrix(s[, -(1:2), drop = FALSE])
    colnames(Y) <- nm
    U <- data.frame(id = seq_len(nrow(Y)), x = s[[1]], y = s[[2]])
    attr(U, "crs") <- terra::crs(r)
    return(list(Y = Y, D = rs_design(design, nm, set, run, algorithm), U = U,
                unit = unit))
  }
  if (is.data.frame(x) && (!is.null(value) || what != "map")) {
    nm <- names(x)
    vc <- rs_pick(nm, switch(what,
                             importance = c("importance", "var.imp", "value"),
                             evaluation = c("validation", "value", "score"),
                             map = "value"), value, "`x`")
    ic <- rs_pick(nm, switch(what,
                             importance = c("variable", "expl.var"),
                             evaluation = c("metric", "metric.eval"),
                             map = c("cell", "id")), id, "`x`")
    if (is.null(vc) || is.null(ic)) {
      stop("Name the columns of the values (`value`) and of the ", unit,
           "s (`id`).", call. = FALSE)
    }
    sc <- rs_pick(nm, c("set", "PA", "pa", "background", "bg"), set, "`x`")
    rc <- rs_pick(nm, c("run", "RUN", "replicate", "rep", "fold", "dataset"),
                  run, "`x`")
    ac <- rs_pick(nm, c("algorithm", "algo", "model_type", "method"),
                  algorithm, "`x`")
    mc <- if (!is.null(model)) rs_pick(nm, NULL, model, "`x`") else
      rs_pick(nm, "full.name", NULL, "`x`")
    if (is.null(sc) && is.null(rc) && is.null(ac) && !is.null(mc)) {
      P <- rs_parse_biomod2(unique(as.character(x[[mc]])))
      if (is.null(P)) stop("Give the set, run and algorithm columns.",
                           call. = FALSE)
      P$model <- unique(as.character(x[[mc]]))
      i <- match(as.character(x[[mc]]), P$model)
      x$.set <- P$set[i]
      x$.run <- P$run[i]
      x$.alg <- P$algorithm[i]
      sc <- ".set"
      rc <- ".run"
      ac <- ".alg"
    }
    S <- if (is.null(sc)) rep("1", nrow(x)) else as.character(x[[sc]])
    A <- if (is.null(ac)) rep("all", nrow(x)) else as.character(x[[ac]])
    Rn <- if (is.null(rc)) {
      if (is.null(mc)) {
        stop("Give the run column (`run`) or the model column (`model`).",
             call. = FALSE)
      }
      as.character(x[[mc]])
    } else as.character(x[[rc]])
    key <- paste(S, Rn, A, sep = "\r")
    v <- as.numeric(x[[vc]])
    ok <- is.finite(v)
    if (anyDuplicated(paste(key, x[[ic]])[ok])) {
      message("Repeated rows of a model and ", unit, " were averaged.")
    }
    M <- tapply(v[ok], list(as.character(x[[ic]])[ok], key[ok]), mean)
    keys <- colnames(M)
    parts <- do.call(rbind, strsplit(keys, "\r", fixed = TRUE))
    D <- data.frame(set = parts[, 1], run = parts[, 2],
                    algorithm = parts[, 3], stringsAsFactors = FALSE)
    if (is.null(rc)) {
      D$run <- stats::ave(seq_len(nrow(D)), D$set, D$algorithm,
                          FUN = seq_along)
    }
    Y <- unclass(M)
    dimnames(Y) <- list(rownames(M), keys)
    U <- data.frame(id = rownames(M), stringsAsFactors = FALSE)
    return(list(Y = Y, D = D, U = U, unit = unit))
  }
  if (is.data.frame(x)) {
    xy <- intersect(c("x", "y"), names(x))
    U <- if (length(xy) == 2) data.frame(id = seq_len(nrow(x)), x = x$x,
                                        y = x$y) else
      data.frame(id = seq_len(nrow(x)))
    x <- x[setdiff(names(x), xy)]
    num <- vapply(x, is.numeric, logical(1))
    Y <- as.matrix(x[num])
  } else if (is.matrix(x)) {
    Y <- x
    U <- data.frame(id = seq_len(nrow(Y)))
  } else {
    stop("`x` must be a SpatRaster, a matrix or a data.frame.", call. = FALSE)
  }
  storage.mode(Y) <- "double"
  nm <- colnames(Y)
  if (is.null(nm)) nm <- paste0("model", seq_len(ncol(Y)))
  colnames(Y) <- nm
  if (!is.null(rownames(Y)) && what != "map") U$id <- rownames(Y)
  list(Y = Y, D = rs_design(design, nm, set, run, algorithm), U = U,
       unit = unit)
}

# Nested components of one matrix (units x models) with set labels
rs_comp <- function(Y, set, run, moderate = TRUE) {
  g <- factor(set, levels = unique(set))
  nb <- tabulate(g, nlevels(g))
  S <- rowsum(t(Y), g, reorder = FALSE)
  M <- t(S / nb)
  dev <- Y - M[, as.integer(g), drop = FALSE]
  ssw <- t(rowsum(t(dev^2), g, reorder = FALSE))
  cp <- rs_comp_from(M, ssw, nb, moderate)
  cp$moderate <- moderate
  cp$M <- M
  cp$ssw <- ssw
  cp$nb <- nb
  cp$levels <- levels(g)
  cp
}

rs_comp_from <- function(M, ssw, nb, moderate = TRUE, boot = FALSE) {
  B <- length(nb)
  N <- sum(nb)
  gm <- as.vector(M %*% nb) / N
  ssb <- as.vector(((M - gm)^2) %*% nb)
  dfw <- N - B
  sW2 <- if (dfw > 0) rowSums(ssw) / dfw else rep(NA_real_, nrow(M))
  raw_w <- mean(sW2)
  if (moderate && dfw > 0) sW2 <- rs_moderate(sW2, dfw)
  msb <- n0 <- NULL
  raw_b <- NA_real_
  if (B > 1) {
    msb <- ssb / (B - 1)
    # resampling sets with replacement shrinks their variance by (B-1)/B
    if (boot) msb <- msb * B / (B - 1)
    raw_b <- mean(msb)
    if (moderate) msb <- rs_moderate(msb, B - 1)
    n0 <- (N - sum(nb^2) / N) / (B - 1)
    sB2 <- if (dfw > 0) pmax(0, (msb - sW2) / n0) else msb
  } else {
    sB2 <- rep(NA_real_, nrow(M))
  }
  list(mean = gm, sB2 = sB2, sW2 = sW2, B = B, N = N,
       R = B / sum(1 / nb), msb = msb, n0 = n0, raw_b = raw_b,
       raw_w = raw_w)
}

# Empirical Bayes moderation of variances estimated with `df` degrees of
# freedom in many units (Smyth 2004): each is shrunk towards a common
# value, by as much as the spread of the estimates exceeds what their
# sampling noise alone gives. Exact zeros (constant units) are kept.
rs_moderate <- function(s2, df) {
  ok <- is.finite(s2) & s2 > 0
  if (sum(ok) < 10 || !is.finite(df) || df <= 0) return(s2)
  e <- log(s2[ok]) - digamma(df / 2) + log(df / 2)
  em <- mean(e)
  ev <- stats::var(e) - trigamma(df / 2)
  out <- s2
  if (ev > 0) {
    d0 <- 2 * rs_trigamma_inverse(ev)
    s0 <- exp(em + digamma(d0 / 2) - log(d0 / 2))
    out[ok] <- (d0 * s0 + df * s2[ok]) / (d0 + df)
  } else {
    out[ok] <- exp(em)
  }
  out
}

rs_trigamma_inverse <- function(y) {
  if (y > 1e7) return(1 / sqrt(y))
  if (y < 1e-6) return(1 / y)
  x <- 0.5 + 1 / y
  for (i in seq_len(50)) {
    tri <- trigamma(x)
    dif <- tri * (1 - tri / y) / psigamma(x, deriv = 2)
    x <- x + dif
    if (-dif / x < 1e-8) break
  }
  x
}

rs_known <- function(cp) list(sets = cp$B > 1, runs = cp$N > cp$B)

rs_parts <- function(cp) {
  k <- rs_known(cp)
  list(b = if (k$sets) cp$sB2 else 0 * cp$mean,
       w = if (k$runs) cp$sW2 else 0 * cp$mean)
}

# squared error of the pilot mean, per unit
rs_se2 <- function(cp) {
  p <- rs_parts(cp)
  p$b / cp$B + p$w / (cp$B * cp$R)
}

# share of the error of the pilot due to sets (pooled over units)
rs_share <- function(cp) {
  k <- rs_known(cp)
  if (!k$sets || !k$runs) return(NA_real_)
  p <- rs_parts(cp)
  tot <- sum(p$b / cp$B + p$w / (cp$B * cp$R))
  if (tot <= 0) return(NA_real_)
  sum(p$b / cp$B) / tot
}

# for every number of runs per set: the sets needed, models, cost
rs_search <- function(cp, q, tol, cost, max_sets, max_runs) {
  k <- rs_known(cp)
  p <- rs_parts(cp)
  Rs <- if (k$runs) seq_len(max_runs) else 1L
  a <- vapply(Rs, function(R) rs_q(sqrt(p$b + p$w / R), q), numeric(1))
  if (k$sets) {
    Bn <- pmax(1, ceiling((a / tol)^2 - 1e-9))
    ok <- Bn <= max_sets
  } else {
    Bn <- rep(1, length(Rs))
    ok <- a <= tol
  }
  Bn[!ok] <- NA
  data.frame(runs = Rs, sets = Bn, models = Bn * Rs,
             cost = Bn * (cost[["set"]] + Rs * cost[["run"]]),
             error_one_set = a,
             error = ifelse(is.na(Bn), NA_real_, a / sqrt(Bn)),
             sets_known = k$sets)
}

# the design that needs every algorithm within the tolerance
rs_combine <- function(des, cost) {
  Rs <- Reduce(intersect, lapply(des, `[[`, "runs"))
  out <- des[[1]][match(Rs, des[[1]]$runs), , drop = FALSE]
  S <- matrix(sapply(des, function(d) d$sets[match(Rs, d$runs)]),
              nrow = length(Rs))
  A <- matrix(sapply(des, function(d) d$error_one_set[match(Rs, d$runs)]),
              nrow = length(Rs))
  out$sets <- apply(S, 1, function(v) if (anyNA(v)) NA_real_ else max(v))
  out$error_one_set <- apply(A, 1, max)
  out$models <- out$sets * out$runs
  out$cost <- out$sets * (cost[["set"]] + out$runs * cost[["run"]])
  out$error <- ifelse(is.na(out$sets), NA_real_,
                      out$error_one_set / sqrt(out$sets))
  out
}

rs_best <- function(d) {
  d <- d[!is.na(d$sets), , drop = FALSE]
  if (!nrow(d)) {
    return(list(sets = NA_real_, runs = NA_real_, models = NA_real_,
                cost = NA_real_, error = NA_real_))
  }
  d <- d[order(d$cost, d$models, d$sets), , drop = FALSE]
  as.list(d[1, c("sets", "runs", "models", "cost", "error")])
}

rs_ensemble <- function(Y, D, weights) {
  key <- paste(D$set, D$run, sep = "\r")
  keys <- unique(key)
  W <- matrix(0, ncol(Y), length(keys))
  W[cbind(seq_len(ncol(Y)), match(key, keys))] <- weights[D$algorithm]
  W <- sweep(W, 2, colSums(W), "/")
  parts <- do.call(rbind, strsplit(keys, "\r", fixed = TRUE))
  list(Y = Y %*% W, set = parts[, 1], run = parts[, 2])
}

rs_pilot <- function(comps, D, inp, Y) {
  list(sets = length(unique(D$set)),
       runs = round(mean(table(paste(D$set, D$algorithm))), 2),
       algorithms = length(unique(D$algorithm)),
       models = ncol(Y), units = nrow(Y), unit = inp$unit,
       algorithm_names = unique(D$algorithm))
}

# bootstrap of the sets: interval of the sets needed at `runs`. Each
# resample of the sets rescales the (moderated) variances of the pilot by
# the ratio of its mean variances to those of the pilot: the uncertainty
# that comes from which sets were drawn, shared by all units.
rs_boot <- function(comps, main, set_lv, runs, q, tol, max_sets, n_boot) {
  use <- if (is.null(main)) setdiff(names(comps), "ensemble") else main
  need <- vapply(seq_len(n_boot), function(i) {
    idx <- sample(set_lv, length(set_lv), replace = TRUE)
    if (length(unique(idx)) < 2) return(NA_real_)
    max(vapply(use, function(a) {
      cp <- comps[[a]]
      j <- match(idx, cp$levels)
      j <- j[!is.na(j)]
      if (length(unique(j)) < 2) return(NA_real_)
      c2 <- rs_comp_from(cp$M[, j, drop = FALSE],
                         cp$ssw[, j, drop = FALSE], cp$nb[j],
                         moderate = FALSE, boot = TRUE)
      fb <- if (cp$raw_b > 0) c2$raw_b / cp$raw_b else 1
      fw <- if (is.finite(cp$raw_w) && cp$raw_w > 0) c2$raw_w / cp$raw_w
            else 1
      w <- if (rs_known(cp)$runs) cp$sW2 * fw else 0 * cp$mean
      b <- if (rs_known(cp)$runs) pmax(0, (cp$msb * fb - w) / cp$n0) else
        cp$msb * fb
      a1 <- rs_q(sqrt(b + w / runs), q)
      max(1, ceiling((a1 / tol)^2 - 1e-9))
    }, numeric(1)))
  }, numeric(1))
  need <- need[is.finite(need)]
  if (length(need) < 10) return(NULL)
  qs <- stats::quantile(need, c(0.05, 0.5, 0.95), names = FALSE, type = 1)
  list(runs = runs, lower = qs[1], median = qs[2], upper = qs[3],
       beyond = mean(need > max_sets), n = length(need))
}

rs_binary <- function(cp, thr, btol, cost, max_sets, max_runs) {
  k <- rs_known(cp)
  p <- rs_parts(cp)
  d <- abs(cp$mean - thr)
  flip <- function(se) {
    f <- stats::pnorm(-d / se)
    f[se <= 0] <- 0
    f
  }
  now_cells <- flip(sqrt(rs_se2(cp)))
  Rs <- if (k$runs) seq_len(max_runs) else 1L
  Bs <- if (k$sets) seq_len(max_sets) else 1L
  Bn <- vapply(Rs, function(R) {
    a <- sqrt(p$b + p$w / R)
    for (B in Bs) {
      if (mean(flip(a / sqrt(B))) <= btol) return(B)
    }
    NA_real_
  }, numeric(1))
  tab <- data.frame(runs = Rs, sets = Bn, models = Bn * Rs,
                    cost = Bn * (cost[["set"]] + Rs * cost[["run"]]))
  list(threshold = thr, tolerance = btol, flip_now = mean(now_cells),
       near = mean(d < 2 * sqrt(rs_se2(cp))),
       suitable_now = mean(cp$mean >= thr), designs = tab,
       recommended = rs_best(transform(tab, error = NA_real_)),
       flip_cells = now_cells)
}

# SD between models: error by resampling sets (with all their runs) and
# runs within sets, extrapolated as k / B
rs_sdmap <- function(Y, D, q, tol, cost, max_sets, max_runs, n_resample) {
  rowsd <- function(Z) {
    if (ncol(Z) < 2) return(rep(NA_real_, nrow(Z)))
    m <- rowMeans(Z)
    sqrt(rowSums((Z - m)^2) / (ncol(Z) - 1))
  }
  sets <- unique(D$set)
  B <- length(sets)
  runs_by_set <- lapply(sets, function(s) unique(D$run[D$set == s]))
  R <- min(lengths(runs_by_set))
  full <- rowsd(Y)
  slope <- function(V, x) rowSums(sweep(V, 2, x, "*")) / sum(x^2)
  kS <- NULL
  if (B >= 2) {
    bs <- unique(round(seq(1, B - 1, length.out = min(4, B - 1))))
    bs <- bs[vapply(bs, function(b) b * R * length(unique(D$algorithm)) >= 2,
                    logical(1))]
    if (length(bs)) {
      V <- sapply(bs, function(b) {
        S <- sapply(seq_len(n_resample), function(i) {
          rowsd(Y[, D$set %in% sample(sets, b), drop = FALSE])
        })
        apply(S, 1, stats::var)
      })
      kS <- slope(matrix(V, nrow = nrow(Y)), 1 / bs - 1 / B)
    }
  }
  if (is.null(kS)) {
    return(list(available = FALSE, note = paste0(
      "The SD map needs at least two background sets to judge.")))
  }
  kR <- 0 * kS
  if (R >= 2) {
    rr <- unique(round(seq(1, R - 1, length.out = min(4, R - 1))))
    V <- sapply(rr, function(r) {
      S <- sapply(seq_len(n_resample), function(i) {
        pick <- unlist(lapply(seq_along(sets), function(k) {
          which(D$set == sets[k] &
                  D$run %in% sample(runs_by_set[[k]], r))
        }))
        rowsd(Y[, pick, drop = FALSE])
      })
      apply(S, 1, stats::var)
    })
    kR <- pmax(0, slope(matrix(V, nrow = nrow(Y)), (1 / rr - 1 / R) / B))
  }
  cp <- list(mean = full, sB2 = pmax(0, kS - kR / R), sW2 = kR, B = B,
             N = if (R >= 2) B * R else B, R = R)
  des <- rs_search(cp, q, tol, cost, max_sets, max_runs)
  list(available = TRUE, error_now = rs_q(sqrt(rs_se2(cp)), q),
       median_sd = stats::median(full), designs = des,
       recommended = rs_best(des), error_cells = sqrt(rs_se2(cp)))
}

# importance: are neighbouring variables in the ranking resolved?
rs_ranks <- function(E, ids, R) {
  Y <- E$Y
  if (nrow(Y) < 2) return(NULL)
  m <- rowMeans(Y)
  o <- order(m, decreasing = TRUE)
  do.call(rbind, lapply(seq_len(length(o) - 1), function(k) {
    i <- o[k]
    j <- o[k + 1]
    cp <- rs_comp(matrix(Y[i, ] - Y[j, ], 1), E$set, E$run)
    se <- sqrt(rs_se2(cp))
    p <- rs_parts(cp)
    dlt <- abs(cp$mean)
    need <- if (dlt > 0) ceiling(4 * (p$b + p$w / max(1, round(cp$R))) /
                                   dlt^2) else Inf
    data.frame(rank = k, variable = ids[i], next_variable = ids[j],
               share = m[i], difference = cp$mean, error = se,
               resolved = dlt > 2 * se,
               sets_needed = if (rs_known(cp)$sets || rs_known(cp)$runs)
                 max(1, need) else NA_real_,
               stringsAsFactors = FALSE)
  }))
}

# evaluation: are neighbouring algorithms resolved, metric by metric?
rs_compare <- function(Y, D, ids) {
  algs <- unique(D$algorithm)
  key <- paste(D$set, D$run, sep = "\r")
  out <- list()
  for (u in seq_len(nrow(Y))) {
    m <- vapply(algs, function(a) mean(Y[u, D$algorithm == a]), numeric(1))
    o <- order(m, decreasing = TRUE)
    for (k in seq_len(length(o) - 1)) {
      a <- algs[o[k]]
      b <- algs[o[k + 1]]
      ka <- key[D$algorithm == a]
      kb <- key[D$algorithm == b]
      common <- intersect(ka, kb)
      if (length(common) < 2) next
      diffs <- Y[u, D$algorithm == a][match(common, ka)] -
        Y[u, D$algorithm == b][match(common, kb)]
      parts <- do.call(rbind, strsplit(common, "\r", fixed = TRUE))
      cp <- rs_comp(matrix(diffs, 1), parts[, 1], parts[, 2])
      se <- sqrt(rs_se2(cp))
      p <- rs_parts(cp)
      dlt <- abs(cp$mean)
      need <- if (dlt > 0) ceiling(4 * (p$b + p$w / max(1, round(cp$R))) /
                                     dlt^2) else Inf
      out[[length(out) + 1]] <- data.frame(
        metric = ids[u], better = a, worse = b, score_better = m[[a]],
        score_worse = m[[b]], difference = cp$mean, error = se,
        resolved = dlt > 2 * se, sets_needed = max(1, need),
        stringsAsFactors = FALSE)
    }
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# Printing -----------------------------------------------------------------------

#' @export
print.replicate_sufficiency <- function(x, digits = 3, ...) {
  p <- x$pilot
  s <- x$settings
  b <- x$recommended
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  num <- function(v) {
    if (is.na(v)) return("NA")
    formatC(signif(v, 2), format = "fg", digits = 2)
  }
  pct <- function(v) {
    z <- 100 * v
    paste0(formatC(z, format = "f", digits = if (z > 0 && z < 1) 1 else 0),
           "%")
  }
  dsg <- function(B, R) paste0(B, " set", if (B != 1) "s", " x ", R, " run",
                               if (R != 1) "s")
  qtxt <- if (s$quantile >= 1) {
    paste0("in every ", s$unit)
  } else paste0("in ", pct(s$quantile), " of the ", s$unit, "s")
  what_txt <- switch(s$what,
                     map = paste0("the ", s$label, " mean map"),
                     importance = paste0("the mean variable importance (",
                                         s$label, ")"),
                     evaluation = "the mean evaluation score of each algorithm")
  cat("Replicate sufficiency of ", what_txt, ": ", p$sets,
      " background set", if (p$sets != 1) "s", " x ", p$runs, " run",
      if (p$runs != 1) "s", " x ", p$algorithms, " algorithm",
      if (p$algorithms != 1) "s", " (", p$models, " models), ", p$units, " ",
      s$unit, "s\n\nIN SHORT\n", sep = "")
  if (isTRUE(s$trivial)) {
    say("The replicates agree exactly, so there is no Monte Carlo error to judge: check that the runs and sets are really different draws.")
  }
  main_row <- x$algorithms[x$algorithms$algorithm == s$target, ]
  sets_known <- p$sets > 1
  runs_known <- p$runs > 1
  ok_now <- isTRUE(x$error_now <= s$tolerance)
  head_txt <- paste0("With ", dsg(p$sets, p$runs), ", the Monte Carlo error ",
                     "of ", what_txt, " is at most ", num(x$error_now), " ",
                     qtxt, ", ")
  if (ok_now) {
    say(paste0(head_txt, "within the tolerance of ", s$tolerance,
               ": the replicates you have are enough for this target.",
               if (!is.na(b$cost) && b$models < p$sets * p$runs)
                 paste0(" Fewer would also do: ", dsg(b$sets, b$runs), ".")
               else ""))
  } else if (!is.na(b$sets)) {
    say(paste0(head_txt, "above the tolerance of ", s$tolerance,
               ". The cheapest design that reaches it is ",
               dsg(b$sets, b$runs), " (", b$models, " models",
               if (p$algorithms > 1) " per algorithm", if (s$cost[["set"]] > 0)
                 paste0(", cost ", b$cost, " with a set costing ",
                        s$cost[["set"]], " runs extra"), ")."))
  } else {
    say(paste0(head_txt, "above the tolerance of ", s$tolerance,
               ", and no design within ", s$max_sets, " sets and ",
               s$max_runs, " runs reaches it. Accept a larger tolerance or ",
               "reduce the noise of the models themselves."))
  }
  if (!sets_known) {
    say(paste0("There is one background set, so the variation between sets ",
               "is unknown and the advice holds for this background only. ",
               "Draw at least two sets (better 3 or more) to judge it."))
  } else if (!runs_known) {
    say(paste0("Each set has one run, so the noise of sets and of runs ",
               "cannot be told apart: the advice is about the number of ",
               "sets of one run each."))
  } else if (nrow(main_row) && !is.na(main_row$share_set)) {
    sh <- main_row$share_set
    say(paste0("Background sets cause ", pct(sh), " of this error and runs ",
               "within a set ", pct(1 - sh), ". ",
               if (sh >= 0.5) paste0("More runs cannot reduce the part due ",
                                     "to the sets: add sets rather than runs.")
               else paste0("More runs per set reduce it almost as well as ",
                           "more sets, and are cheaper when a set is ",
                           "costly.")))
  }
  if (!is.null(x$interval)) {
    iv <- x$interval
    say(paste0("Resampling the ", p$sets, " sets, the number of sets needed ",
               "at ", iv$runs, " run", if (iv$runs != 1) "s",
               " per set ", if (iv$lower == iv$upper) paste("is", iv$lower)
               else paste("ranges from", iv$lower, "to", iv$upper),
               " (90% of ", iv$n, " bootstrap resamples)",
               if (p$sets < 10) paste0(": with ", p$sets, " sets the ",
                                       "variation between sets is ",
                                       "known only roughly") else "",
               "."))
  }
  if (p$algorithms > 1) {
    at <- x$algorithms[x$algorithms$algorithm %in% p$algorithm_names, ]
    o <- order(-at$error_now)
    at <- at[o, ]
    over <- at$algorithm[at$error_now > s$tolerance]
    txt <- paste0(at$algorithm, " ", ifelse(is.na(at$best_sets),
                                            "more than the limits allow",
                                            paste0(at$best_sets, " sets x ",
                                                   at$best_runs, " run",
                                                   ifelse(at$best_runs == 1,
                                                          "", "s"))))
    txt <- if (length(txt) > 1) paste0(paste(txt[-length(txt)],
                                             collapse = ", "), " and ",
                                       txt[length(txt)]) else txt
    say(paste0("The algorithms differ: on its own, ", txt,
               " would reach the tolerance at the least cost. ",
               if (length(over) == nrow(at)) "All are above it with the pilot design. "
               else if (length(over)) paste0(paste(over, collapse = ", "),
                                             if (length(over) == 1) " is" else
                                               " are",
                                             " above it with the pilot ",
                                             "design. ")
               else "",
               if (s$what != "evaluation") paste0(
                 "In the ensemble each algorithm's noise is scaled by its ",
                 "weight, so the ensemble needs fewer replicates than its ",
                 "noisiest member; a map of one algorithm needs its own row.")
               else ""))
  }
  if (!is.null(x$binary)) {
    bn <- x$binary
    br <- bn$recommended
    say(paste0("Binary map at ", bn$threshold, ": with the pilot, ",
               pct(bn$flip_now), " of the cells are expected on the other ",
               "side of the threshold than with infinitely many replicates ",
               "(tolerance ", pct(bn$tolerance), ")",
               if (bn$flip_now <= bn$tolerance) "; enough." else if
               (!is.na(br$sets)) paste0("; ", dsg(br$sets, br$runs),
                                        " would reach it.") else
                 "; no design within the limits reaches it.",
               " Cells close to the threshold change class most easily: ",
               pct(bn$near), " lie within two errors of it."))
  }
  if (!is.null(x$sd_map)) {
    sm <- x$sd_map
    if (!isTRUE(sm$available)) say(sm$note) else {
      r <- sm$recommended
      say(paste0("Map of the SD between models (median ", num(sm$median_sd),
                 "): its error is at most ", num(sm$error_now), " ", qtxt,
                 if (sm$error_now <= s$tolerance) ", within the tolerance."
                 else if (!is.na(r$sets)) paste0("; ", dsg(r$sets, r$runs),
                                                 " would reach the tolerance.")
                 else "; no design within the limits reaches the tolerance.",
                 " (Approximate: from resampling the pilot.)"))
    }
  }
  if (!is.null(x$ranks)) {
    rk <- x$ranks
    unres <- rk[!rk$resolved, , drop = FALSE]
    if (!nrow(unres)) {
      say("The order of the variables is resolved: every neighbour in the ranking differs by more than twice the error of the difference.")
    } else {
      say(paste0("The order of ", paste0(unres$variable, " and ",
                                         unres$next_variable,
                                         collapse = ", "),
                 " is not resolved (difference below twice its error). ",
                 "Separating ", if (nrow(unres) == 1) "them" else
                   "the first pair", " would need about ", unres$sets_needed[1],
                 " sets at the present runs per set; a difference this small ",
                 "may not matter for interpretation."))
    }
  }
  if (!is.null(x$comparisons)) {
    cm <- x$comparisons
    unres <- cm[!cm$resolved, , drop = FALSE]
    if (!nrow(unres)) {
      say("The order of the algorithms is resolved in every metric: each differs from the next by more than twice the error of the difference.")
    } else {
      say(paste0("Not resolved (difference below twice its error): ",
                 paste0(unres$better, " vs ", unres$worse, " in ",
                        unres$metric, collapse = "; "),
                 ". Choosing between them on these scores would rest on ",
                 "noise; telling them apart needs about ",
                 min(unres$sets_needed), "-", max(unres$sets_needed),
                 " sets at the present runs per set."))
    }
  }
  cat("\nDesigns that reach the tolerance (sets needed for each number of",
      "runs per set):\n")
  d <- x$designs
  show_r <- sort(unique(c(1, 2, 3, 5, 10, 20, 50, round(p$runs), b$runs)))
  show_r <- show_r[show_r %in% d$runs]
  dd <- d[d$runs %in% show_r, c("runs", "sets", "models", "cost", "error")]
  dd$error <- round(dd$error, digits + 1)
  print(dd, row.names = FALSE)
  cat("\nPer algorithm", if (p$algorithms > 1 && s$what != "evaluation")
    " and the ensemble", ":\n", sep = "")
  at <- x$algorithms
  num_cols <- vapply(at, is.numeric, logical(1))
  at[num_cols] <- lapply(at[num_cols], function(v) round(v, digits + 1))
  print(at, row.names = FALSE)
  if (!is.null(x$ranks)) {
    cat("\nRanking of the variables:\n")
    rk <- x$ranks
    rk[c("share", "difference", "error")] <-
      lapply(rk[c("share", "difference", "error")], round, digits + 1)
    print(rk, row.names = FALSE)
  }
  if (!is.null(x$comparisons)) {
    cat("\nNeighbouring algorithms, metric by metric:\n")
    cm <- x$comparisons
    nc <- vapply(cm, is.numeric, logical(1))
    cm[nc] <- lapply(cm[nc], function(v) round(v, digits + 1))
    print(cm, row.names = FALSE)
  }
  cat("", strwrap(paste0(
    "Monte Carlo error = one standard error of the mean of the replicates, ",
    "sqrt(var_set / B + var_run / (B R)) per ", s$unit, ", with var_set and ",
    "var_run from a nested analysis of variance of the pilot (sd_set and ",
    "sd_run are their square roots, medians over ", s$unit, "s); ",
    "share_set = part of the error now due to the sets; sets_needed = sets ",
    "needed at the present runs per set; best_ = the cheapest design. ",
    "Cost = sets x (", s$cost[["set"]], " + runs x ", s$cost[["run"]],
    "). The tolerance (", s$tolerance, "), the ", pct(s$quantile), " of ",
    s$unit, "s", if (!is.null(s$threshold)) paste0(", the ",
                                                   pct(s$binary_tolerance),
                                                   " of cells changing class")
    else "", " and the factor 2 for a resolved order are preENM defaults, ",
    "not from the literature. The error is the noise of replication, not ",
    "the bias of the models."), width = 76), sep = "\n")
  sensitivity_footer("the number of runs and background sets")
  invisible(x)
}

# Plot ------------------------------------------------------------------------

#' Plot how the Monte Carlo error falls with more runs and background sets
#'
#' Figures of [replicate_sufficiency()]:
#'
#' * `"designs"`: the Monte Carlo error of the target (the quantile of the
#'   error over cells, or its largest value over variables or metrics)
#'   against the number of background sets, one line per number of runs
#'   per set, with the tolerance (dashed), the pilot (circle) and the
#'   cheapest design that reaches the tolerance (diamond). With
#'   `algorithms = TRUE`, one panel per algorithm as well.
#' * `"components"`: the standard deviation between background sets and
#'   between runs within a set, per algorithm and for the ensemble (median
#'   over units, bars from the 25th to the 75th percentile).
#' * `"map"`: the error of the pilot ensemble mean in every sampled cell
#'   (needs coordinates, as from a raster), or with `layer = "flip"` the
#'   probability that the cell would change class.
#'
#' @param x A `replicate_sufficiency` object.
#' @param type `"designs"`, `"components"` or `"map"`.
#' @param algorithms For `"designs"`: one panel per algorithm too.
#' @param layer For `"map"`: `"error"` or `"flip"`.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to; the format follows the
#'   extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @references Koehler, E., Brown, E., Haneuse, S.J.-P.A. (2009) On the
#'   assessment of Monte Carlo error in simulation-based statistical
#'   analyses. *The American Statistician* 63, 155-162.
#'   \doi{10.1198/tast.2009.0030}
#' @export
#' @examples
#' # see ?replicate_sufficiency
plot_replicate_sufficiency <- function(x, type = c("designs", "components",
                                                   "map"),
                                       algorithms = FALSE,
                                       layer = c("error", "flip"),
                                       base_size = 11, file = NULL,
                                       width = 2100, height = 1500) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "replicate_sufficiency")) {
    stop("`x` must come from replicate_sufficiency().", call. = FALSE)
  }
  type <- match.arg(type)
  layer <- match.arg(layer)
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  s <- x$settings
  p <- x$pilot
  qlab <- if (s$quantile >= 1) paste0("largest over ", s$unit, "s") else
    paste0(round(100 * s$quantile), "th percentile over ", s$unit, "s")
  if (type == "designs") {
    sets_known <- p$sets > 1
    panels <- list()
    panels[[s$label]] <- x$designs
    if (algorithms && p$algorithms > 1) {
      for (a in p$algorithm_names) panels[[a]] <- x$designs_by_algorithm[[a]]
    }
    b <- x$recommended
    marks <- data.frame(panel = s$label, pilot = x$error_now,
                        sets = b$sets, runs = b$runs, error = b$error)
    if (length(panels) > 1) {
      at <- x$algorithms
      for (a in p$algorithm_names) {
        r <- at[at$algorithm == a, ]
        dd <- x$designs_by_algorithm[[a]]
        marks <- rbind(marks, data.frame(
          panel = a, pilot = r$error_now, sets = r$best_sets,
          runs = r$best_runs,
          error = dd$error[match(r$best_runs, dd$runs)]))
      }
    }
    rr <- sort(unique(c(1, 2, 5, 10, round(p$runs),
                        if (!is.na(b$runs)) b$runs)))
    rr <- rr[rr <= max(x$designs$runs)]
    if (!sets_known) rr <- 1
    bmax <- max(10, 2 * p$sets, 1.15 * marks$sets, na.rm = TRUE)
    bmax <- min(ceiling(bmax), s$max_sets)
    if (!sets_known) bmax <- 1
    lines <- do.call(rbind, lapply(names(panels), function(nm) {
      d <- panels[[nm]]
      do.call(rbind, lapply(rr, function(R) {
        a <- d$error_one_set[match(R, d$runs)]
        Bs <- seq_len(bmax)
        data.frame(panel = nm, runs = R, sets = Bs, error = a / sqrt(Bs))
      }))
    }))
    if (!sets_known) {
      lines <- do.call(rbind, lapply(names(panels), function(nm) {
        d <- panels[[nm]]
        data.frame(panel = nm, runs = d$runs, sets = d$runs,
                   error = d$error_one_set)
      }))
    }
    run_lab <- function(r) paste(r, ifelse(r == 1, "run per set",
                                            "runs per set"))
    lines$Runs <- factor(run_lab(lines$runs), run_lab(rr))
    lines$panel <- factor(lines$panel, names(panels))
    marks$panel <- factor(marks$panel, names(panels))
    pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
             "#e6ab02", "#a6761d")
    pal <- stats::setNames(rep(pal, length.out = length(rr)), run_lab(rr))
    pil <- data.frame(panel = marks$panel,
                      sets = if (sets_known) p$sets else p$runs,
                      error = marks$pilot)
    g <- ggplot2::ggplot(lines, ggplot2::aes(.data$sets, .data$error)) +
      ggplot2::geom_hline(yintercept = s$tolerance, linetype = "dashed",
                          colour = muted)
    if (sets_known) {
      g <- g + ggplot2::geom_line(ggplot2::aes(colour = .data$Runs),
                                  linewidth = 0.7) +
        ggplot2::scale_colour_manual(values = pal, name = NULL)
    } else {
      g <- g + ggplot2::geom_line(colour = pal[1], linewidth = 0.7)
    }
    g <- g + ggplot2::geom_point(data = pil, shape = 21, size = 3,
                                 fill = "white", colour = ink, stroke = 1)
    rec <- marks[!is.na(marks$sets), , drop = FALSE]
    if (nrow(rec)) {
      rec$x <- if (sets_known) rec$sets else rec$runs
      g <- g + ggplot2::geom_point(data = rec,
                                   ggplot2::aes(.data$x, .data$error),
                                   shape = 23, size = 3.2, fill = ink,
                                   colour = ink)
    }
    if (length(panels) > 1) {
      g <- g + ggplot2::facet_wrap(~panel, scales = "free_y")
    }
    sub <- paste0("Lines: error for each number of runs per set; dashed: ",
                  "tolerance ", s$tolerance, "\ncircle: pilot (",
                  p$sets, " sets x ", p$runs, " runs)\ndiamond: cheapest ",
                  "design reaching the tolerance",
                  if (!is.na(b$sets)) paste0(" (", s$label, ": ", b$sets,
                                             " x ", b$runs, ")") else "")
    return(g + ggplot2::scale_y_continuous(limits = c(0, NA)) +
             ggplot2::labs(
               x = if (sets_known) "Number of background sets" else
                 "Number of runs (one background set)",
               y = paste0("Monte Carlo error (", qlab, ")"),
               title = paste0("Monte Carlo error of the ", s$label,
                              " mean against the number of replicates"),
               subtitle = sub) +
             theme_enm(base_size, ink, muted) +
             ggplot2::theme(legend.position = "bottom"))
  }
  if (type == "components") {
    cl <- c("Between background sets", "Between runs within a set")
    d <- x$spread
    d$source <- factor(cl[match(d$source, c("set", "run"))], cl)
    d <- d[!is.na(d$median), , drop = FALSE]
    if (!nrow(d)) stop("No component can be estimated (one set and one run).",
                       call. = FALSE)
    d$algorithm <- factor(d$algorithm, rev(x$algorithms$algorithm))
    pal <- stats::setNames(c("#d95f02", "#1b9e77"), cl)
    dodge <- ggplot2::position_dodge(width = 0.5)
    return(ggplot2::ggplot(d, ggplot2::aes(.data$median, .data$algorithm,
                                           colour = .data$source,
                                           group = .data$source)) +
             ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$q25,
                                                 xmax = .data$q75),
                                    width = 0.2, colour = muted,
                                    orientation = "y", position = dodge) +
             ggplot2::geom_point(size = 2.6, position = dodge) +
             ggplot2::scale_colour_manual(values = pal, name = NULL) +
             ggplot2::scale_x_continuous(limits = c(0, NA)) +
             ggplot2::labs(x = paste0("Standard deviation between replicates",
                                      " (median over ", p$units, " ", s$unit,
                                      "s)"), y = NULL,
                           title = "Where the noise between replicates comes from",
                           subtitle = paste0(
                             p$sets, " sets x ", p$runs, " runs per ",
                             "algorithm; bars: 25th-75th percentile over ",
                             s$unit, "s")) +
             theme_enm(base_size, ink, muted) +
             ggplot2::theme(legend.position = "bottom"))
  }
  U <- x$units
  if (is.null(U$x)) {
    stop("The map needs coordinates: give a raster, or columns x and y.",
         call. = FALSE)
  }
  if (layer == "flip" && is.null(U$flip_now)) {
    stop("No threshold was given: use layer = \"error\".", call. = FALSE)
  }
  v <- if (layer == "flip") U$flip_now else U$error_now
  d <- data.frame(x = U$x, y = U$y, v = v)
  cr <- attr(U, "crs")
  if (is.null(cr)) cr <- ""
  ll <- nzchar(cr) && isTRUE(sf::st_is_longlat(sf::st_crs(cr)))
  over <- sum(U$error_now > s$tolerance, na.rm = TRUE)
  ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y, colour = .data$v)) +
    ggplot2::geom_point(size = 0.8) +
    ggplot2::scale_colour_distiller(
      palette = "YlOrRd", direction = 1,
      name = if (layer == "flip") "Probability of\nchanging class" else
        "Monte Carlo\nerror") +
    point_coord(d$x, d$y, ll, cr) +
    ggplot2::labs(x = NULL, y = NULL,
                  title = if (layer == "flip") paste0(
                    "Probability of changing class at ", s$threshold) else
                      paste0("Monte Carlo error of the ", s$label, " mean"),
                  subtitle = paste0(p$units, " sampled cells, ", p$sets,
                                    " sets x ", p$runs, " runs",
                                    if (layer == "error") paste0(
                                      "; above ", s$tolerance, ": ", over,
                                      " cells (",
                                      formatC(100 * over / p$units,
                                              format = "f", digits =
                                                if (over / p$units < 0.01)
                                                  1 else 0), "%)") else "")) +
    theme_enm(base_size, ink, muted)
}

#' Write the result of replicate_sufficiency() to CSV files
#'
#' Writes the designs (sets needed for each number of runs per set), the
#' table of algorithms, the units (cells, variables or metrics) and, where
#' present, the binary designs, the ranking of variables or the comparison
#' of algorithms, as CSV files in `dir`.
#'
#' @param x A `replicate_sufficiency` object.
#' @param dir Folder (created if needed).
#' @param prefix Start of the file names.
#' @return The file names, invisibly.
#' @export
#' @examples
#' set.seed(1)
#' design <- expand.grid(run = 1:3, set = 1:3)
#' pred <- sapply(seq_len(nrow(design)), function(i) {
#'   stats::runif(50, 0.4, 0.6)
#' })
#' rs <- replicate_sufficiency(pred, design, n_boot = 0)
#' write_replicate_sufficiency(rs, tempdir())
write_replicate_sufficiency <- function(x, dir, prefix = "replicates") {
  if (!inherits(x, "replicate_sufficiency")) {
    stop("`x` must come from replicate_sufficiency().", call. = FALSE)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  tabs <- list(designs = x$designs, algorithms = x$algorithms,
               units = x$units,
               binary = if (!is.null(x$binary)) x$binary$designs,
               ranks = x$ranks, comparisons = x$comparisons)
  tabs <- tabs[!vapply(tabs, is.null, logical(1))]
  f <- file.path(dir, paste0(prefix, "_", names(tabs), ".csv"))
  for (i in seq_along(tabs)) utils::write.csv(tabs[[i]], f[i],
                                              row.names = FALSE)
  invisible(f)
}
