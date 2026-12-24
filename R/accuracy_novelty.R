# Accuracy of a model by class of novelty ----------------------------------------

#' How far into novel or poorly surveyed conditions does a model still work?
#'
#' **In plain words.** A novelty map says where a projection leaves the known
#' conditions, but not whether that matters: some models still rank sites
#' well in fairly new conditions, others fail at once. A single AUC does not
#' tell either, because most evaluation points lie in familiar conditions and
#' hide what happens at the edge. `accuracy_by_novelty()` sorts the
#' evaluation points into classes from the best supported to the most novel
#' conditions, computes the accuracy in each class, and finds the limit up to
#' which the model works. It then maps the area on each side of that limit,
#' and keeps apart the places where the model fails from the places where
#' nobody can tell because there are too few records.
#'
#' Any measure of novelty or support can define the classes: the survey
#' `coverage`, the dissimilarity index, MOP or Shape of
#' [extrapolation_risk()], the ignorance of [ignorance_map()], or a raster
#' or column of your own (distance to the training records, time since the
#' last survey, ...). The limit found is a threshold derived from the data,
#' for this model and this measure, instead of a convention such as the 95th
#' percentile.
#'
#' **What is computed in each class.**
#'
#' * All metrics use the points of the class only. `TSS`, `sensitivity` and
#'   `specificity` use one threshold for all classes (`threshold`, by default
#'   the one that maximises TSS over all points), because a map is cut at one
#'   threshold. The maximum TSS of each class separately would hide a shift
#'   of the predictions.
#' * Other metrics can be added by name (`"MAE"`, `"bias"`, `"brier"`,
#'   `"calibration_slope"`, `"calibration_intercept"`, `"MAEbal"`,
#'   `"Boyce_smooth"`) or as your own functions.
#' * Intervals come from a stratified bootstrap of the points in the class, or
#'   of whole blocks (`boot_blocks`) when the points are clustered.
#' * A class with fewer than `min_presence` presences or `min_absence`
#'   absences or background points gets no value: it *cannot be judged*.
#'
#' **How each class is graded.** For every metric in `limits`, the class
#' *works* or *fails* when the whole interval lies on one side of the limit,
#' and *probably works* or *probably fails* when only the estimate does. The
#' model is usable up to the last class that meets the limit before the
#' first one that does not. The default limits, AUC 0.7 and TSS 0.6, are
#' conventions used by Bennion et al. (2027), not properties of your data:
#' with stricter or more lenient ones (0.8 and 0.7, or 0.6 and 0.5) their
#' limits of coverage moved too. TSS at one fixed threshold is a stricter
#' test than the maximum TSS.
#'
#' **Several taxa** (`taxon`). Each taxon is judged separately, and the
#' result counts, in every cell, for how many taxa the predictions fail and
#' for how many they cannot be judged: a map of where new surveys would help
#' most. Following Bennion et al. (2027), a *spatial* gap is where the taxa
#' fail on average, whichever they are; a *taxonomic* gap is a taxon that
#' already fails in conditions where the taxa on average still work.
#'
#' **Status.** Adapted from Bennion et al. (2027), who compute AUC and TSS in
#' ten blocks of environmental coverage. Different here (preENM choices): any
#' measure of novelty and any metric; intervals and graded verdicts; classes
#' with too few records are set apart instead of scored as 0; one threshold
#' for all classes; and cells more novel than every evaluation point are
#' mapped as not judged. The minimum of 10 presences and 10 absences per
#' class is a preENM default, not from the literature.
#'
#' **Assumptions and limits.**
#'
#' * Use predictions for points that were **not** used to fit the model:
#'   cross-validation predictions, best from spatial or environmental folds
#'   ([spatial_folds()]), or independent data. For the training points every
#'   class looks better than it is. preENM cannot see the difference.
#' * Accuracy within a class also depends on how varied its conditions are:
#'   where presences and absences share nearly the same environment, a good
#'   model has a low AUC too (Lobo et al. 2008). Compare classes of similar
#'   width, and look at `sensitivity` and calibration beside AUC.
#' * Predictions pooled over folds come from several models; differences
#'   between the folds lower the pooled AUC a little.
#' * The limit describes conditions like those of the evaluation points. It
#'   says nothing about novelty beyond them, nor about another period in
#'   which the species may respond differently.
#'
#' **What to vary.** The number of classes (`breaks`; fewer with few
#' presences), the measure of novelty, the `limits`, and the metric. A limit
#' that moves a lot between them is not firm.
#'
#' [worst_fold()] asks a related question about a single model: which fold
#' is worst, and how error grows with the distance to the training data. Use
#' `accuracy_by_novelty()` for a limit, a map, or several models or taxa.
#'
#' @param data Evaluation points: a data.frame with the observations and
#'   predictions, best from cross-validation. For a novelty raster it also
#'   needs coordinates, or must come from [extract_predictions()], which
#'   remembers the points it read.
#' @param novelty The measure that defines the classes: an
#'   [extrapolation_risk()] or [ignorance_map()] result, a raster or file, the
#'   name of a column of `data`, or one value per row of `data`. With a raster
#'   or a result object the classes are also mapped.
#' @param layer Layer of `novelty`. Default: for [extrapolation_risk()] the
#'   first of `coverage`, `di` and `mop` that was computed, else the first
#'   layer.
#' @param higher What larger values mean: `"novel"` (e.g. a distance) or
#'   `"supported"` (e.g. survey coverage, number of records). Known for the
#'   layers of preENM; otherwise taken as `"novel"`, with a message.
#' @param obs,pred Columns with the observations (1 presence, 0 absence or
#'   background) and the predictions. Several names in `pred` are several
#'   models. Default of `pred`: the column `pred`, or all models of a table of
#'   [extract_predictions()].
#' @param model Column that names the model, used when `data` has it.
#' @param taxon Optional column that names the taxon, for several taxa (one
#'   model each).
#' @param breaks Number of classes, or their boundaries in the units of
#'   `novelty`.
#' @param style Boundaries when `breaks` is a number: `"quantile"` (equal
#'   numbers of points), `"equal"` (equal width) or `"auto"`: equal width for
#'   `coverage` and `ignorance`, which have a fixed 0-1 scale, else quantiles.
#' @param metrics Metrics to compute: names, or a list of names and named
#'   functions(obs, pred).
#' @param limits Named limits of acceptable accuracy, e.g. `c(AUC = 0.7)`. For
#'   metrics where lower is better the limit is a maximum, for `bias` and the
#'   calibration metrics the largest distance from their ideal value.
#' @param criteria For your own metrics in `limits`: which direction is
#'   better, e.g. `c(omission = "min")` (`"max"`, `"min"`, `"zero"`, `"one"`).
#' @param threshold Threshold for `TSS`, `sensitivity` and `specificity`: one
#'   number, one per model or taxon, named, or the result of [thresholds()].
#'   Default: the threshold that maximises TSS over all points of the model.
#' @param min_presence,min_absence Smallest numbers in a class to judge it.
#' @param n_boot Bootstrap replicates (0 = no intervals).
#' @param conf Confidence level.
#' @param boot_blocks For clustered points: a block size in km, or one block
#'   per row of `data`, resampled as a whole.
#' @param novelty_values Novelty of the points, one value per row of `data`,
#'   when it should not be read from the map in `novelty`, e.g. because the
#'   points date from another period.
#' @param data_type What the zeros are, for the printout; see
#'   [evaluate_models()].
#' @param rescale Bring predictions on a 0-100 or 0-1000 scale to 0-1; see
#'   [evaluate_models()].
#' @param coords,points_crs Coordinate columns and coordinate system of
#'   `data`.
#' @param n_summary Cells sampled for the shares of the area.
#' @param filename,overwrite Optional output file of the maps.
#' @param seed Seed of the bootstrap and the sample of cells.
#' @return An object of class `accuracy_by_novelty`:
#'   * `classes`: per model or taxon and class, from the best supported to the
#'     most novel: the range of novelty, numbers of points, each metric with
#'     its interval, and `status_<metric>` for the metrics in `limits`;
#'   * `limits`: per metric, `usable_to` (the novelty up to which the limit is
#'     met), the first class that fails and, for several taxa, the kind of
#'     `gap`;
#'   * `change`: the change of each metric from the best supported to the most
#'     novel class that can be judged, with its interval;
#'   * `taxa`: for several taxa, per class the mean and the numbers judged and
#'     failing;
#'   * `raster`: `class`, and `status_<metric>` (1 works, 2 probably works, 3
#'     probably fails, 4 fails, 5 cannot be judged; one layer per model), or
#'     for several taxa `n_fail_<metric>` and `n_unjudged`;
#'   * `area`: the share of the mapped area by status;
#'   * `settings`.
#' @references Bennion, M., Lundquist, C., Stephenson, F., Kelly, M., Mills,
#'   S., Brough, T. (2027) Examining the predictive performance of species
#'   distribution models in poorly sampled spaces to support communication of
#'   uncertainty. *Ecological Modelling* 525, 111960.
#'   \doi{10.1016/j.ecolmodel.2026.111960}
#'
#'   Lobo, J.M., Jimenez-Valverde, A., Real, R. (2008) AUC: a misleading
#'   measure of the performance of predictive distribution models. *Global
#'   Ecology and Biogeography* 17, 145-151.
#'   \doi{10.1111/j.1466-8238.2007.00358.x}
#' @seealso [plot_accuracy_by_novelty()], [write_accuracy_by_novelty()],
#'   [extrapolation_risk()], [ignorance_map()], [worst_fold()],
#'   [reliability_report()], [evaluate_cv()]
#' @export
#' @examples
#' # held-out predictions of a model that works up to a novelty of 0.5
#' set.seed(1)
#' d <- data.frame(obs = rbinom(1500, 1, 0.3), novelty = runif(1500))
#' d$pred <- plogis(ifelse(d$novelty < 0.5, 2.5, 0) * (d$obs - 0.5) +
#'                    rnorm(1500))
#' a <- accuracy_by_novelty(d, "novelty", n_boot = 100)
#' a
#' plot_accuracy_by_novelty(a)
#'
#' # classes of survey coverage, with a map
#' sim <- simulate_enm_data(seed = 1)
#' sites <- terra::spatSample(sim$env, 400, na.rm = TRUE, xy = TRUE)
#' sites <- sites[sites$x < 19, c("x", "y")]          # only the west surveyed
#' ex <- extrapolation_risk(sim$env, sim$env, survey = sites, n_ref = 1000)
#' tab <- extract_predictions(sim$models["GLM"], sim$presence, sim$absence)
#' a2 <- accuracy_by_novelty(tab, ex, pred = "GLM", breaks = 4, n_boot = 100)
#' a2
#' plot_accuracy_by_novelty(a2, "map")
#' # keep the predictions where the AUC limit is met
#' ok <- terra::ifel(a2$raster$status_AUC <= 2, sim$models[["GLM"]], NA)
accuracy_by_novelty <- function(data, novelty, layer = NULL, higher = NULL,
                                obs = "obs", pred = NULL, model = "model",
                                taxon = NULL, breaks = 5,
                                style = c("auto", "quantile", "equal"),
                                metrics = c("AUC", "TSS", "sensitivity",
                                            "specificity", "Boyce"),
                                limits = c(AUC = 0.7, TSS = 0.6),
                                criteria = NULL, threshold = NULL,
                                min_presence = 10, min_absence = 10,
                                n_boot = 200, conf = 0.95,
                                boot_blocks = NULL, novelty_values = NULL,
                                data_type = c("background", "absence",
                                              "pseudo_absence"),
                                rescale = TRUE, coords = NULL,
                                points_crs = "EPSG:4326", n_summary = 1e5,
                                filename = "", overwrite = FALSE, seed = 1) {
  style <- match.arg(style)
  data_type <- match.arg(data_type)
  xy <- attr(data, "xy")
  lonlat <- isTRUE(attr(data, "lonlat"))
  xy_crs <- attr(data, "crs")
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  if (is.null(pred)) {
    # one column `pred`, or the models of extract_predictions()
    pred <- if ("pred" %in% names(data) || is.null(xy)) "pred" else
      setdiff(names(data), obs)
  }
  miss <- setdiff(c(obs, pred, taxon), names(data))
  if (length(miss)) {
    stop("Columns not found in `data`: ", paste(miss, collapse = ", "), ".",
         call. = FALSE)
  }
  if (!all(data[[obs]] %in% c(0, 1))) {
    stop("`", obs, "` must contain only 0 and 1.", call. = FALSE)
  }
  if (!is.null(xy) && NROW(xy) != nrow(data)) xy <- NULL
  mets <- novelty_metrics(metrics, limits, criteria)

  # novelty of the points, and its direction
  nv <- novelty_source(novelty, layer, higher, data, xy, novelty_values,
                       coords, points_crs, xy_crs)
  if (is.null(xy)) {
    xy <- nv$xy
    lonlat <- nv$lonlat
  }
  sgn <- if (nv$higher == "novel") 1 else -1

  # one row per model and point
  mod_col <- if (length(pred) == 1 && !is.null(model) &&
                 model %in% names(data)) as.character(data[[model]]) else NULL
  d <- do.call(rbind, lapply(pred, function(p) {
    data.frame(model = if (length(pred) > 1) p else
      if (is.null(mod_col)) "model" else mod_col,
      taxon = if (is.null(taxon)) "" else as.character(data[[taxon]]),
      obs = as.numeric(data[[obs]]), pred = as.numeric(data[[p]]),
      score = sgn * nv$values, row = seq_len(nrow(data)),
      stringsAsFactors = FALSE)
  }))
  several <- length(pred) > 1 || !is.null(mod_col)
  if (!is.null(taxon) &&
      any(tapply(d$model, d$taxon, function(v) length(unique(v))) > 1)) {
    stop("With `taxon`, give the predictions of one model per taxon (e.g. of ",
         "the ensemble); for several models leave `taxon` out.",
         call. = FALSE)
  }
  blocks <- if (is.null(boot_blocks)) NULL else {
    stub <- data
    attr(stub, "xy") <- xy
    attr(stub, "lonlat") <- lonlat
    boot_block_ids(boot_blocks, stub)
  }
  ok <- !is.na(d$pred) & is.finite(d$score)
  if (any(!ok)) {
    lost <- length(unique(d$row[!ok]))
    message(lost, " of ", nrow(data), " points have no prediction or no ",
            "novelty and were left out.")
    d <- d[ok, , drop = FALSE]
  }
  if (!nrow(d)) stop("No points with a prediction and a novelty value.",
                     call. = FALSE)
  h <- harmonise_scales(split(d$pred, d$model), rescale)
  div <- h$divisor[d$model]
  d$pred <- d$pred / div

  # classes, from the best supported to the most novel
  if (style == "auto") {
    style <- if (nv$layer %in% c("coverage", "ignorance")) "equal" else
      "quantile"
  }
  br <- novelty_breaks(d$score, breaks, style, sgn, nv$layer)
  given <- length(breaks) > 1
  if (given) style <- "given"
  K <- length(br) - 1
  d$class <- pmin(pmax(findInterval(d$score, br, left.open = TRUE), 1), K)
  lab <- novelty_labels(br, sgn)

  group <- if (is.null(taxon)) d$model else d$taxon
  groups <- unique(group)
  thr <- novelty_threshold(threshold, d, group, groups, div)
  classes <- list()
  boots <- list()
  for (g in groups) {
    i <- group == g
    res <- class_metrics(d[i, , drop = FALSE], K, mets, thr[[g]],
                         min_presence, min_absence, n_boot, conf,
                         if (is.null(blocks)) NULL else blocks[d$row[i]],
                         seed)
    boots[[g]] <- res$boot
    tab <- data.frame(class = seq_len(K), label = lab$label, from = lab$from,
                      to = lab$to, res$table, check.names = FALSE,
                      stringsAsFactors = FALSE)
    for (m in names(mets$limits)) {
      tab[[paste0("status_", m)]] <- limit_status(
        tab[[m]], tab[[paste0(m, "_lower")]], tab[[paste0(m, "_upper")]],
        mets$limits[[m]], mets$directions[[m]])
    }
    if (!is.null(taxon)) tab <- cbind(taxon = g, tab,
                                      stringsAsFactors = FALSE) else
      if (several) tab <- cbind(model = g, tab, stringsAsFactors = FALSE)
    classes[[g]] <- tab
  }
  key <- if (!is.null(taxon)) "taxon" else if (several) "model" else NULL
  bind <- function(l) {
    out <- do.call(rbind, l)
    rownames(out) <- NULL
    out
  }
  lim <- bind(lapply(groups, function(g) {
    x <- novelty_limits(classes[[g]], mets, sgn)
    if (!is.null(key)) x <- cbind(stats::setNames(data.frame(g), key), x)
    x
  }))
  change <- bind(lapply(groups, function(g) {
    x <- novelty_change(classes[[g]], boots[[g]], names(mets$funs), conf)
    if (!is.null(key) && nrow(x)) {
      x <- cbind(stats::setNames(data.frame(rep(g, nrow(x))), key), x)
    }
    x
  }))
  classes <- bind(classes[groups])

  taxa <- NULL
  if (!is.null(taxon)) {
    taxa <- taxa_by_class(classes, mets, K)
    # taxonomic gap: fails where the taxa on average still work
    lim$gap <- NA_character_
    for (m in names(mets$limits)) {
      tm <- taxa[taxa$metric == m, , drop = FALSE]
      first <- tm$class[tm$meets %in% FALSE][1]
      i <- lim$metric == m & !is.na(lim$failing_class)
      lim$gap[i] <- ifelse(is.na(first) | lim$failing_class[i] < first,
                           "taxonomic", "spatial")
    }
  }
  maps <- if (is.null(nv$raster)) NULL else
    novelty_maps(nv$raster, br, sgn, lab$label, classes, taxa, mets, key,
                 groups, n_summary, filename, overwrite, seed)
  structure(list(classes = classes, limits = lim, change = change,
                 taxa = taxa, raster = maps$raster, area = maps$area,
                 settings = list(
                   layer = nv$layer, higher = nv$higher, style = style,
                   breaks = sort(sgn * br), n_classes = K, key = key,
                   groups = groups, metrics = names(mets$funs),
                   limits = mets$limits, directions = mets$directions,
                   threshold = thr, threshold_given = !is.null(threshold),
                   min_presence = min_presence, min_absence = min_absence,
                   n_boot = n_boot, conf = conf,
                   blocks = !is.null(boot_blocks), data_type = data_type,
                   n = length(unique(d$row)))),
            class = "accuracy_by_novelty")
}

# Metrics by name or function, their limits and directions (internal)
novelty_metrics <- function(metrics, limits, criteria) {
  known <- c(builtin_metrics(), optional_metrics())
  at_threshold <- c("TSS", "sensitivity", "specificity")
  known[at_threshold] <- list(NULL)               # need the threshold
  all_names <- c("AUC", at_threshold, setdiff(names(known), c("AUC", "TSS")))
  known <- known[setdiff(names(known), at_threshold)]
  if (is.function(metrics)) {
    stop("`metrics` must be names or a *named list* of functions.",
         call. = FALSE)
  }
  metrics <- as.list(metrics)
  nm <- names(metrics)
  if (is.null(nm)) nm <- rep("", length(metrics))
  chr <- vapply(metrics, is.character, logical(1))
  if (any(!chr & nm == "") ||
      !all(vapply(metrics[!chr], is.function, logical(1)))) {
    stop("`metrics` must be names or a *named list* of functions(obs, pred).",
         call. = FALSE)
  }
  own <- metrics[!chr]
  if (length(limits) && (is.null(names(limits)) || !is.numeric(limits) ||
                         any(names(limits) == ""))) {
    stop("`limits` must be named numbers, e.g. c(AUC = 0.7).", call. = FALSE)
  }
  ord <- ifelse(chr, vapply(metrics, function(v) {
    if (is.character(v)) v[1] else ""
  }, ""), nm)
  ord <- unique(c(ord, names(limits)))
  bad <- setdiff(ord, c(all_names, names(own)))
  if (length(bad)) {
    stop("Unknown metric(s): ", paste(bad, collapse = ", "),
         ". Available: ", paste(all_names, collapse = ", "),
         "; give your own as named functions(obs, pred).", call. = FALSE)
  }
  dirs <- c(default_directions, sensitivity = "max", specificity = "max")
  if (length(criteria)) {
    if (is.null(names(criteria)) ||
        !all(criteria %in% c("max", "min", "zero", "one"))) {
      stop("`criteria` must be named with values \"max\", \"min\", \"zero\" ",
           "or \"one\".", call. = FALSE)
    }
    dirs[names(criteria)] <- criteria
  }
  replaced <- setdiff(intersect(names(own), names(dirs)), names(criteria))
  dirs <- dirs[setdiff(names(dirs), replaced)]
  nod <- setdiff(names(limits), names(dirs))
  if (length(nod)) {
    stop("A limit for your own metric needs its direction, e.g. criteria = c(",
         nod[1], " = \"min\").", call. = FALSE)
  }
  funs <- stats::setNames(lapply(ord, function(m) {
    if (m %in% names(own)) own[[m]] else known[[m]]   # NULL = at threshold
  }), ord)
  list(funs = funs, limits = as.list(limits), directions = dirs)
}

# Metrics as functions once the threshold is known (internal)
metrics_at <- function(funs, thr) {
  for (m in names(funs)) {
    if (!is.null(funs[[m]])) next
    funs[[m]] <- switch(m,
      TSS = function(obs, pred) {
        as.numeric(tss_score(obs, pred, threshold = thr))
      },
      sensitivity = function(obs, pred) mean(pred[obs == 1] >= thr),
      specificity = function(obs, pred) mean(pred[obs == 0] < thr))
  }
  funs
}

# Layers of preENM whose larger values mean better supported conditions
# (internal)
supported_layers <- c("coverage", "nt1", "lpd", "aoa")
novel_layers <- c("nt2", "mop", "n_outside", "di", "shape", "ignorance",
                  "novelty")

# Novelty at the points, its raster and direction (internal)
novelty_source <- function(novelty, layer, higher, data, xy, values, coords,
                           points_crs, xy_crs = NULL) {
  r <- NULL
  if (inherits(novelty, c("extrapolation_risk", "ignorance_map"))) {
    r <- novelty$raster
    if (is.null(layer)) {
      layer <- intersect(if (inherits(novelty, "ignorance_map"))
        "ignorance" else c("coverage", "di", "mop"), names(r))[1]
      if (is.na(layer)) layer <- names(r)[1]
    }
  } else if (is.numeric(novelty) && is.null(dim(novelty))) {
    if (length(novelty) != nrow(data)) {
      stop("`novelty` must have one value per row of `data` (", nrow(data),
           ").", call. = FALSE)
    }
    values <- novelty
    if (is.null(layer)) layer <- "novelty"
  } else if (is.character(novelty) && length(novelty) == 1 &&
             novelty %in% names(data)) {
    values <- as.numeric(data[[novelty]])
    layer <- novelty
  } else if (is.character(novelty) && !all(file.exists(novelty))) {
    stop("`novelty` is neither a column of `data` nor a file: ",
         paste(novelty, collapse = ", "), ".", call. = FALSE)
  } else {
    r <- as_grid(novelty)
    if (is.null(layer)) layer <- names(r)[1]
  }
  if (!is.null(r)) {
    if (length(layer) != 1 || !layer %in% names(r)) {
      stop("`novelty` has no layer '", paste(layer, collapse = ", "),
           "'. Available: ", paste(names(r), collapse = ", "), ".",
           call. = FALSE)
    }
    r <- r[[layer]]
  }
  if (is.null(higher)) {
    higher <- if (layer %in% supported_layers) "supported" else "novel"
    if (!layer %in% c(supported_layers, novel_layers)) {
      message("Larger values of `", layer, "` are taken as more novel; give ",
              "higher = \"supported\" if they mean better supported ",
              "conditions.")
    }
  }
  higher <- match.arg(higher, c("novel", "supported"))
  pts <- NULL
  if (is.null(values)) {
    if (is.null(xy) || length(coords)) {
      rp <- read_points(data, coords, points_crs)
      p <- rp$points
      if (nzchar(terra::crs(p)) && nzchar(terra::crs(r)) &&
          !terra::same.crs(p, r)) p <- terra::project(p, terra::crs(r))
      pts <- terra::crds(p)
      values <- per_row(terra::extract(r, pts)[, 1], rp)
      if (length(rp$kept) < rp$n) pts <- NULL
    } else {
      # points of extract_predictions(): coordinates in the CRS of the points
      p <- terra::vect(as.matrix(xy), crs = if (is.null(xy_crs)) "" else
        xy_crs)
      if (nzchar(terra::crs(p)) && nzchar(terra::crs(r)) &&
          !terra::same.crs(p, r)) p <- terra::project(p, terra::crs(r))
      values <- terra::extract(r, terra::crds(p))[, 1]
    }
  } else if (length(values) != nrow(data)) {
    stop("`novelty_values` must have one value per row of `data` (",
         nrow(data), ").", call. = FALSE)
  }
  list(values = as.numeric(values), raster = r, layer = layer,
       higher = higher, xy = pts,
       lonlat = !is.null(r) && isTRUE(terra::is.lonlat(r)))
}

# Class boundaries on the novelty score, larger = more novel (internal)
novelty_breaks <- function(score, breaks, style, sgn, layer) {
  rng <- range(score)
  if (length(breaks) > 1) {
    br <- sort(unique(sgn * as.numeric(breaks)))
    if (length(br) < 3 || anyNA(br)) {
      stop("`breaks` needs at least three different boundaries, or the number ",
           "of classes.", call. = FALSE)
    }
    # points beyond the outer boundaries belong to the outer classes
    br[1] <- min(br[1], rng[1])
    br[length(br)] <- max(br[length(br)], rng[2])
    return(br)
  }
  if (!is.numeric(breaks) || !is.finite(breaks) || breaks < 2) {
    stop("`breaks` must be at least 2 classes.", call. = FALSE)
  }
  if (diff(rng) <= 0) {
    stop("`", layer, "` does not vary between the points: no classes.",
         call. = FALSE)
  }
  if (style == "equal") {
    if (layer %in% c("coverage", "ignorance")) rng <- sort(sgn * c(0, 1))
    return(seq(rng[1], rng[2], length.out = breaks + 1))
  }
  # a value shared by many points at either end (e.g. 0 = within all ranges,
  # or never surveyed) is a class of its own
  at_min <- score == rng[1]
  at_max <- score == rng[2]
  own_min <- mean(at_min) > 1 / breaks
  own_max <- mean(at_max) > 1 / breaks && breaks - own_min > 1
  rest <- score[!(own_min & at_min) & !(own_max & at_max)]
  n_rest <- breaks - own_min - own_max
  br <- if (!length(rest)) numeric(0) else if (n_rest < 1) max(rest) else
    unique(unname(stats::quantile(rest, seq(0, 1, length.out = n_rest + 1))))
  # a boundary given twice is a class with that single value
  br <- c(if (own_min) rng[c(1, 1)], if (own_min) br[-1] else br,
          if (own_max) rng[2])
  if (length(br) < breaks + 1) {
    message("Many points share a value of `", layer, "`: ", length(br) - 1,
            " classes instead of ", breaks, ".")
  }
  br
}

# Ranges and labels of the classes in the units of the novelty (internal)
novelty_labels <- function(br, sgn) {
  lo <- br[-length(br)]
  hi <- br[-1]
  from <- if (sgn > 0) lo else -hi
  to <- if (sgn > 0) hi else -lo
  # drop negative zeros
  from <- from + 0
  to <- to + 0
  for (dg in 2:7) {
    f <- function(v) trimws(formatC(v, digits = dg, format = "g"))
    if (length(unique(f(br))) == length(unique(br))) break
  }
  list(from = from, to = to,
       label = ifelse(from == to, f(from), paste0(f(from), " to ", f(to))))
}

# Threshold of each group (internal)
novelty_threshold <- function(threshold, d, group, groups, div) {
  if (is.null(threshold)) {
    return(stats::setNames(vapply(groups, function(g) {
      i <- group == g
      t <- attr(tss_score(d$obs[i], d$pred[i]), "threshold")
      if (is.null(t)) NA_real_ else as.numeric(t)
    }, numeric(1)), groups))
  }
  threshold <- thresholds_of(threshold)
  if (!is.numeric(threshold) || anyNA(threshold)) {
    stop("`threshold` must be numeric, or the result of thresholds().",
         call. = FALSE)
  }
  # one threshold for all, unless it is named as that of one of several models
  if (length(threshold) == 1 &&
      !(length(groups) > 1 && any(names(threshold) %in% groups))) {
    threshold <- stats::setNames(rep(unname(threshold), length(groups)),
                                 groups)
  }
  miss <- setdiff(groups, names(threshold))
  if (length(miss)) {
    stop("`threshold` needs one number, or one named for each of: ",
         some_names(groups), ".", call. = FALSE)
  }
  t <- threshold[groups]
  # a threshold on the scale of the predictions is divided like them
  dv <- vapply(groups, function(g) unname(div[group == g][1]), numeric(1))
  stats::setNames(vapply(seq_along(t), function(i) {
    scale_threshold(t[[i]], dv[i])
  }, numeric(1)), names(t))
}

# Metrics of each class of one model, with bootstrap intervals (internal)
class_metrics <- function(d, K, mets, thr, min1, min0, n_boot, conf, blocks,
                          seed) {
  funs <- metrics_at(mets$funs, thr)
  nm <- names(funs)
  n1 <- vapply(seq_len(K), function(k) sum(d$obs == 1 & d$class == k),
               numeric(1))
  n0 <- vapply(seq_len(K), function(k) sum(d$obs == 0 & d$class == k),
               numeric(1))
  judged <- n1 >= min1 & n0 >= min0
  score <- function(i) suppressWarnings(compute_metrics(d$obs[i], d$pred[i],
                                                        funs))
  est <- matrix(NA_real_, K, length(nm), dimnames = list(NULL, nm))
  for (k in which(judged)) est[k, ] <- score(which(d$class == k))
  boot <- NULL
  if (n_boot > 0) {
    boot <- array(NA_real_, c(n_boot, K, length(nm)),
                  dimnames = list(NULL, NULL, nm))
    with_seed(seed, {
      if (is.null(blocks)) {
        for (k in which(judged)) {
          p <- which(d$class == k & d$obs == 1)
          a <- which(d$class == k & d$obs == 0)
          for (b in seq_len(n_boot)) {
            boot[b, k, ] <- score(c(p[sample.int(length(p), replace = TRUE)],
                                    a[sample.int(length(a), replace = TRUE)]))
          }
        }
      } else {
        members <- split(seq_len(nrow(d)), blocks)
        for (b in seq_len(n_boot)) {
          i <- unlist(members[sample.int(length(members), replace = TRUE)],
                      use.names = FALSE)
          for (k in which(judged)) {
            j <- i[d$class[i] == k]
            if (sum(d$obs[j] == 1) > 1 && sum(d$obs[j] == 0) > 1) {
              boot[b, k, ] <- score(j)
            }
          }
        }
      }
    })
  }
  out <- data.frame(n = n1 + n0, n_presence = n1, n_absence = n0)
  a <- (1 - conf) / 2
  for (m in nm) {
    out[[m]] <- est[, m]
    q <- if (is.null(boot)) matrix(NA_real_, 2, K) else
      vapply(seq_len(K), function(k) {
        v <- boot[, k, m]
        if (sum(is.finite(v)) < 10) return(c(NA_real_, NA_real_))
        unname(stats::quantile(v[is.finite(v)], c(a, 1 - a)))
      }, numeric(2))
    out[[paste0(m, "_lower")]] <- q[1, ]
    out[[paste0(m, "_upper")]] <- q[2, ]
  }
  list(table = out, boot = boot)
}

novelty_status <- c("works", "probably works", "probably fails", "fails",
                    "cannot be judged")

# Does a value meet a limit? (internal)
meets_limit <- function(v, limit, dir) {
  switch(dir, max = v >= limit, min = v <= limit, zero = abs(v) <= limit,
         one = abs(v - 1) <= limit)
}

# Grade of each class against a limit (internal)
limit_status <- function(est, lower, upper, limit, dir) {
  e <- meets_limit(est, limit, dir)
  lo <- meets_limit(lower, limit, dir)
  up <- meets_limit(upper, limit, dir)
  # both ends beyond the limit on the same side of the ideal value
  same <- switch(dir, zero = lower * upper > 0,
                 one = (lower - 1) * (upper - 1) > 0, TRUE)
  out <- ifelse(e, ifelse(lo & up, 1, 2), ifelse(!lo & !up & same, 4, 3))
  out[is.na(out) & e %in% TRUE] <- 2
  out[is.na(out) & e %in% FALSE] <- 3
  out[is.na(e)] <- 5
  novelty_status[out]
}

# Up to which novelty is each limit met? (internal)
novelty_limits <- function(cl, mets, sgn) {
  if (!length(mets$limits)) {
    return(data.frame(metric = character(0), limit = numeric(0),
                      usable_to = numeric(0), first_failing = character(0),
                      failing_class = integer(0), judged = integer(0),
                      again = logical(0)))
  }
  far <- if (sgn > 0) cl$to else cl$from
  do.call(rbind, lapply(names(mets$limits), function(m) {
    s <- match(cl[[paste0("status_", m)]], novelty_status)
    fail <- which(s %in% 3:4)
    good <- which(s %in% 1:2)
    first <- if (length(fail)) fail[1] else NA_integer_
    before <- if (is.na(first)) good else good[good < first]
    data.frame(metric = m, limit = mets$limits[[m]],
               usable_to = if (length(before)) far[max(before)] else NA_real_,
               first_failing = if (is.na(first)) NA_character_ else
                 cl$label[first],
               failing_class = first, judged = sum(s < 5),
               again = !is.na(first) && any(good > first),
               stringsAsFactors = FALSE)
  }))
}

# Change from the best supported to the most novel class judged (internal)
novelty_change <- function(cl, boot, metrics, conf) {
  a <- (1 - conf) / 2
  do.call(rbind, lapply(metrics, function(m) {
    k <- which(is.finite(cl[[m]]))
    if (length(k) < 2) return(NULL)
    i <- k[1]
    j <- k[length(k)]
    q <- c(NA_real_, NA_real_)
    if (!is.null(boot)) {
      v <- boot[, j, m] - boot[, i, m]
      v <- v[is.finite(v)]
      if (length(v) >= 10) q <- unname(stats::quantile(v, c(a, 1 - a)))
    }
    data.frame(metric = m, from_class = cl$label[i], to_class = cl$label[j],
               from = cl[[m]][i], to = cl[[m]][j],
               change = cl[[m]][j] - cl[[m]][i], lower = q[1], upper = q[2],
               stringsAsFactors = FALSE)
  })) -> out
  if (is.null(out)) {
    out <- data.frame(metric = character(0), from_class = character(0),
                      to_class = character(0), from = numeric(0),
                      to = numeric(0), change = numeric(0),
                      lower = numeric(0), upper = numeric(0))
  }
  out
}

# Taxa judged and failing per class (internal)
taxa_by_class <- function(classes, mets, K) {
  do.call(rbind, lapply(names(mets$limits), function(m) {
    do.call(rbind, lapply(seq_len(K), function(k) {
      d <- classes[classes$class == k, , drop = FALSE]
      s <- match(d[[paste0("status_", m)]], novelty_status)
      mu <- if (any(s < 5)) mean(d[[m]][s < 5]) else NA_real_
      data.frame(metric = m, class = k, label = d$label[1], from = d$from[1],
                 to = d$to[1], taxa = nrow(d), taxa_judged = sum(s < 5),
                 taxa_failing = sum(s %in% 3:4), mean = mu,
                 meets = meets_limit(mu, mets$limits[[m]],
                                     mets$directions[[m]]),
                 stringsAsFactors = FALSE)
    }))
  }))
}

# Maps of the classes and their grades, and shares of the area (internal)
novelty_maps <- function(r, br, sgn, labels, classes, taxa, mets, key, groups,
                         n_summary, filename, overwrite, seed) {
  K <- length(labels)
  top <- br[K + 1]
  tol <- 1e-6 * max(abs(br), 1e-12)               # rasters are single precision
  cls <- terra::app(r, function(v) {
    v <- sgn * as.numeric(v)
    k <- findInterval(v - tol, br, left.open = TRUE)
    k <- pmin(pmax(k, 1), K)
    ifelse(is.finite(v), ifelse(v > top + tol, K + 1, k), NA)
  })
  names(cls) <- "class"
  layers <- list(cls)
  # value of each class in every layer; the last one is beyond all points
  look <- list()
  lm <- names(mets$limits)
  if (!is.null(taxa)) {
    for (m in lm) {
      look[[paste0("n_fail_", m)]] <-
        c(taxa$taxa_failing[taxa$metric == m], 0)
    }
    if (length(lm)) {
      t1 <- taxa[taxa$metric == lm[1], , drop = FALSE]
      look$n_unjudged <- c(t1$taxa - t1$taxa_judged, t1$taxa[1])
    }
  } else {
    for (g in groups) for (m in lm) {
      s <- classes[[paste0("status_", m)]]
      if (!is.null(key)) s <- s[classes[[key]] == g]
      nm <- paste0("status_", m, if (length(groups) > 1) paste0("_", g))
      look[[nm]] <- c(match(s, novelty_status), 5)
    }
  }
  for (nm in names(look)) {
    x <- terra::classify(cls, cbind(seq_len(K + 1), look[[nm]]))
    names(x) <- nm
    layers[[length(layers) + 1]] <- x
  }
  out <- do.call(c, layers)
  if (nzchar(filename)) {
    out <- terra::writeRaster(out, filename, overwrite = overwrite)
  }
  # shares of the area, from a sample of the cells
  nc <- terra::ncell(out)
  cells <- if (nc <= n_summary) seq_len(nc) else
    sort(with_seed(seed, sample.int(nc, n_summary)))
  k <- terra::extract(out[["class"]], cells)[, 1]
  w <- cell_weights(out, cells)
  use <- !is.na(k)
  w_class <- vapply(seq_len(K + 1), function(i) sum(w[use & k == i]),
                    numeric(1))
  w_class <- w_class / max(sum(w_class), 1e-12)
  share <- function(code) vapply(1:5, function(s) sum(w_class[code == s]),
                                 numeric(1))
  area <- if (!is.null(taxa)) {
    do.call(rbind, lapply(lm, function(m) {
      ok <- taxa$meets[taxa$metric == m]
      code <- c(ifelse(is.na(ok), 5, ifelse(ok, 1, 4)), 5)
      data.frame(metric = m, status = novelty_status[c(1, 4, 5)],
                 share = share(code)[c(1, 4, 5)], stringsAsFactors = FALSE)
    }))
  } else {
    do.call(rbind, lapply(names(look), function(nm) {
      g <- if (length(groups) > 1) {
        hit <- vapply(groups, function(g) {
          nm %in% paste0("status_", lm, "_", g)
        }, logical(1))
        groups[hit][1]
      } else groups
      m <- lm[vapply(lm, function(m) {
        nm == paste0("status_", m, if (length(groups) > 1) paste0("_", g))
      }, logical(1))][1]
      out <- data.frame(metric = m, status = novelty_status,
                        share = share(look[[nm]]), stringsAsFactors = FALSE)
      if (!is.null(key)) {
        out <- cbind(stats::setNames(data.frame(rep(g, 5)), key), out)
      }
      out
    }))
  }
  # labels of the classes and grades
  levels(out[[1]]) <- data.frame(id = seq_len(K + 1), class = c(
    labels, "more novel than any point"))
  for (nm in grep("^status_", names(out), value = TRUE)) {
    i <- match(nm, names(out))
    levels(out[[i]]) <- stats::setNames(
      data.frame(id = 1:5, novelty_status), c("id", nm))
  }
  list(raster = out, area = area, class_share = w_class)
}

#' @export
print.accuracy_by_novelty <- function(x, digits = 2, ...) {
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  f <- function(v) formatC(round(v, digits) + 0, digits = digits, format = "f")
  g3 <- function(v) format(signif(v, 3), trim = TRUE)
  reach <- function(v) paste0(g3(v), if (s$higher == "novel") " or less" else
    " or more")
  what <- if (is.null(s$key)) "" else if (s$key == "taxon")
    paste0(length(s$groups), " taxa; ") else
      paste0(length(s$groups), " models; ")
  cat("Accuracy by class of ", s$layer, ": ", what, s$n,
      " evaluation points in ", s$n_classes, " classes, from the best ",
      "supported to the most novel\n\nIN SHORT\n", sep = "")
  cl <- x$classes
  grp <- if (is.null(s$key)) rep("", nrow(cl)) else cl[[s$key]]
  few <- cl$n_presence < s$min_presence | cl$n_absence < s$min_absence
  ci <- function(r, m) {
    lo <- r[[paste0(m, "_lower")]]
    if (is.na(lo)) return("")
    paste0(" (", round(100 * s$conf), "% interval ", f(lo), " to ",
           f(r[[paste0(m, "_upper")]]), ")")
  }
  if (!is.null(x$taxa)) {
    for (m in names(s$limits)) {
      t <- x$taxa[x$taxa$metric == m, , drop = FALSE]
      bad <- which(t$meets %in% FALSE)[1]
      ok <- which(t$meets %in% TRUE)
      ok <- if (is.na(bad)) ok else ok[ok < bad]
      far <- if (s$higher == "novel") t$to else t$from
      say(paste0(m, " (limit ", s$limits[[m]], "): ", if (is.na(bad))
        paste0("the mean of the taxa meets the limit in every class judged",
               if (length(ok)) paste0(", the most novel of them ",
                                      t$label[max(ok)])) else
        if (length(ok)) paste0("on average the taxa meet the limit at a ",
          s$layer, " of ", reach(far[max(ok)]), " and miss it from class ",
          t$label[bad], " on (mean ", f(t$mean[bad]), ")") else
          paste0("the mean of the taxa misses the limit already in the best ",
                 "supported class judged (mean ", f(t$mean[bad]), ")"), "."))
      l <- x$limits[x$limits$metric == m & x$limits$gap %in% "taxonomic", ,
                    drop = FALSE]
      if (nrow(l)) {
        say(paste0("Taxonomic gaps by ", m, ", taxa that fail where the ",
                   "taxa on average still work: ",
                   some_names(paste0(l$taxon, " (from ", l$first_failing,
                                     ")")), "."))
      }
    }
    n5 <- tapply(few, grp, sum)
    if (any(few)) {
      say(paste0("Too few records to judge: ", sum(few), " of ", length(few),
                 " combinations of taxon and class, in ", sum(n5 > 0),
                 " taxa. There the accuracy is unknown, which is not the ",
                 "same as poor."))
    }
  } else {
    gaps <- vapply(unique(grp), function(g) {
      b <- cl[grp == g & few, , drop = FALSE]
      if (!nrow(b)) return("")
      paste0(b$label, " (", ifelse(b$n == 0, "no points", paste0(
        b$n_presence, " presences, ", b$n_absence, " absences")), ")",
        collapse = "; ")
    }, "")
    same <- length(gaps) > 1 && length(unique(gaps)) == 1
    unknown <- function(pre, txt) say(paste0(
      pre, "classes that cannot be judged: ", txt, ". The accuracy there is ",
      "unknown, which is not the same as poor."))
    for (g in unique(grp)) {
      d <- cl[grp == g, , drop = FALSE]
      pre <- if (nzchar(g)) paste0(g, ", ") else ""
      for (m in names(s$limits)) {
        l <- x$limits[x$limits$metric == m & (if (nzchar(g))
          x$limits[[s$key]] == g else TRUE), ]
        k <- l$failing_class
        txt <- if (!l$judged) {
          "no class has enough records: the question cannot be answered"
        } else if (l$judged == 1) {
          paste0("only one class has enough records (", d$label[
            is.finite(d[[m]])], ", ", m, " ", f(d[[m]][is.finite(d[[m]])]),
            "): these data cannot show how accuracy changes with ", s$layer)
        } else if (is.na(k)) {
          last <- max(which(is.finite(d[[m]])))
          paste0("the limit is met in every class that can be judged, the ",
                 "most novel of them ", d$label[last], " (", f(d[[m]][last]),
                 ")")
        } else if (is.na(l$usable_to)) {
          paste0("the limit is missed already in the best supported class ",
                 "judged (", d$label[k], ": ", f(d[[m]][k]), ci(d[k, ], m),
                 "), so novelty is not the main problem of this model")
        } else {
          paste0("the limit is met at a ", s$layer, " of ",
                 reach(l$usable_to), ". The first class that misses it is ",
                 d$label[k], ": ", f(d[[m]][k]), ci(d[k, ], m), ", ",
                 d[[paste0("status_", m)]][k])
        }
        say(paste0(pre, m, " (limit ", s$limits[[m]], "): ", txt, "."))
        if (isTRUE(l$again)) {
          say(paste0(pre, m, " meets the limit again in a more novel class: ",
                     "accuracy does not fall steadily with ", s$layer,
                     ", so the limit is not firm."))
        }
      }
      ch <- x$change[x$change$metric %in% names(s$limits) & (if (nzchar(g))
        x$change[[s$key]] == g else TRUE), , drop = FALSE]
      ch <- ch[!is.na(ch$lower), , drop = FALSE]
      for (i in seq_len(min(1, nrow(ch)))) {
        c1 <- ch[i, ]
        clear <- c1$lower > 0 || c1$upper < 0
        say(paste0(pre, "from the best supported to the most novel class ",
                   "judged, ", c1$metric, " changes by ", f(c1$change), " (",
                   round(100 * s$conf), "% interval ", f(c1$lower), " to ",
                   f(c1$upper), ")", if (!clear)
                     ": no clear change with novelty" else "", "."))
      }
      if (!same && nzchar(gaps[[match(g, unique(grp))]])) {
        unknown(pre, gaps[[match(g, unique(grp))]])
      }
    }
    if (same && nzchar(gaps[1])) unknown("all models, ", gaps[1])
  }
  if (!is.null(x$area)) {
    a <- x$area
    ag <- if (is.null(s$key) || !s$key %in% names(a)) rep("", nrow(a)) else
      a[[s$key]]
    for (g in unique(ag)) for (m in names(s$limits)) {
      b <- a[ag == g & a$metric == m & a$share > 0, , drop = FALSE]
      if (!is.null(x$taxa)) {
        b$status <- c(works = "where the taxa meet the limit on average",
                      fails = "where they miss it",
                      "cannot be judged" = "cannot be judged")[b$status]
      }
      say(paste0("Mapped area", if (nzchar(g)) paste0(", ", g), ", by ", m,
                 ": ", paste0(vapply(b$share, share_label, ""), " ", b$status,
                              collapse = ", "), "."))
    }
  }
  say(paste0("This holds for points that were not used to fit the model. If ",
             "these are its training points, every class looks better than it ",
             "is."))
  cat("\nClasses", if (!is.null(x$taxa))
    " (per taxon in x$classes, limits per taxon in x$limits)", ":\n", sep = "")
  if (is.null(x$taxa)) {
    show <- cl[intersect(c(s$key, "label", "n_presence", "n_absence",
                           s$metrics), names(cl))]
    for (m in names(s$limits)) show[[paste0("by_", m)]] <-
      cl[[paste0("status_", m)]]
    cols <- s$metrics
  } else {
    show <- x$taxa[c("metric", "label", "taxa_judged", "taxa_failing",
                     "mean")]
    cols <- "mean"
  }
  num <- vapply(show, is.double, logical(1)) & names(show) %in% cols
  show[num] <- lapply(show[num], round, digits + 1)
  print(show, row.names = FALSE)
  thr <- s$threshold[is.finite(s$threshold)]
  cat("", strwrap(paste0(
    "Data: ", data_type_note(s$data_type), " Classes: ", switch(s$style,
      quantile = "equal numbers of points", equal = "equal width",
      given = "as given"), "; larger ", s$layer, " = ",
    if (s$higher == "novel") "more novel" else "better supported",
    ". TSS, sensitivity and specificity at one threshold in all classes",
    if (length(thr) == 1) paste0(" (", g3(thr), if (!s$threshold_given)
      ", the maxTSS of all points", ")") else if (!s$threshold_given)
        " (the maxTSS of all points of each)", ". Works / fails: the whole ",
    round(100 * s$conf), "% interval on one side of the limit; probably: ",
    "only the estimate", if (s$n_boot == 0) " (no intervals were computed)",
    ". The limits are conventions (AUC 0.7 and TSS 0.6: Bennion et al. ",
    "2027). At least ", s$min_presence, " presences and ", s$min_absence,
    " absences per class (preENM default, not from the literature)."),
    width = 78), sep = "\n")
  invisible(x)
}

#' Plot the accuracy of a model by class of novelty
#'
#' `type = "classes"`: each metric against the classes, from the best
#' supported to the most novel, with its interval and the limit (dashed);
#' the axis gives the numbers of presences and absences. For several taxa,
#' one grey line per taxon and their mean. `type = "map"`: where the
#' predictions meet the limit, miss it, or cannot be judged; for several taxa,
#' the number of taxa for which they fail or cannot be judged.
#'
#' @param x An [accuracy_by_novelty()] result.
#' @param type `"classes"` or `"map"`.
#' @param metrics Metrics shown. Default: for `"classes"` all, for `"map"` the
#'   first one with a limit.
#' @param max_cells Largest number of cells drawn.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to; the format follows the
#'   extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @references Bennion, M., Lundquist, C., Stephenson, F., Kelly, M., Mills,
#'   S., Brough, T. (2027) Examining the predictive performance of species
#'   distribution models in poorly sampled spaces to support communication of
#'   uncertainty. *Ecological Modelling* 525, 111960.
#'   \doi{10.1016/j.ecolmodel.2026.111960}
#' @seealso [accuracy_by_novelty()]
#' @export
#' @examples
#' set.seed(1)
#' d <- data.frame(obs = rbinom(900, 1, 0.3), novelty = runif(900))
#' d$pred <- plogis((1 - d$novelty) * 4 * (d$obs - 0.5) + rnorm(900))
#' a <- accuracy_by_novelty(d, "novelty", n_boot = 50)
#' plot_accuracy_by_novelty(a, metrics = c("AUC", "sensitivity"))
plot_accuracy_by_novelty <- function(x, type = c("classes", "map"),
                                     metrics = NULL, max_cells = 2e5,
                                     base_size = 11, file = NULL,
                                     width = 2700, height = 1650) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  type <- match.arg(type)
  if (!inherits(x, "accuracy_by_novelty")) {
    stop("`x` must come from accuracy_by_novelty().", call. = FALSE)
  }
  s <- x$settings
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  taxa <- !is.null(x$taxa)
  if (is.null(metrics)) {
    metrics <- if (type == "classes") s$metrics else names(s$limits)[1]
  }
  bad <- setdiff(metrics, if (type == "map") names(s$limits) else s$metrics)
  if (length(bad)) {
    stop("Not available for this plot: ", paste(bad, collapse = ", "), ".",
         call. = FALSE)
  }
  if (type == "map") {
    return(plot_novelty_map(x, metrics, max_cells, base_size, ink, muted))
  }
  cl <- x$classes
  one <- is.null(s$key) || length(s$groups) == 1
  ax <- if (one) {
    paste0(cl$label, "\n", cl$n_presence, " / ", cl$n_absence)
  } else cl$label
  ax <- factor(ax, unique(ax[order(cl$class)]))
  long <- do.call(rbind, lapply(metrics, function(m) {
    data.frame(x = ax, class = cl$class,
               group = if (is.null(s$key)) "model" else cl[[s$key]],
               metric = m, value = cl[[m]], lower = cl[[paste0(m, "_lower")]],
               upper = cl[[paste0(m, "_upper")]], stringsAsFactors = FALSE)
  }))
  long$metric <- factor(long$metric, metrics)
  seen <- long[is.finite(long$value), , drop = FALSE]
  hl <- intersect(metrics, names(s$limits))
  hl <- data.frame(metric = factor(hl, metrics),
                   limit = as.numeric(unlist(s$limits[hl])))
  p <- ggplot2::ggplot(seen, ggplot2::aes(.data$x, .data$value)) +
    ggplot2::scale_x_discrete(drop = FALSE, limits = levels(ax))
  if (nrow(hl)) {
    p <- p + ggplot2::geom_hline(data = hl,
                                 ggplot2::aes(yintercept = .data$limit),
                                 linetype = "dashed", colour = "#b2182b",
                                 linewidth = 0.4)
  }
  if (taxa) {
    mu <- stats::aggregate(value ~ x + metric, seen, mean)
    p <- p +
      ggplot2::geom_line(ggplot2::aes(group = .data$group),
                         colour = "#bdbdbd", linewidth = 0.35) +
      ggplot2::geom_point(colour = "#969696", size = 1) +
      ggplot2::geom_line(data = mu, ggplot2::aes(group = 1),
                         colour = "#2166ac", linewidth = 0.9) +
      ggplot2::geom_point(data = mu, colour = "#2166ac", size = 2.2)
    sub <- paste0("Grey: ", length(s$groups), " taxa; blue: their mean")
  } else if (!one) {
    dodge <- ggplot2::position_dodge(width = 0.45)
    pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
             "#e6ab02", "#a6761d", "#666666")
    seen$group <- factor(seen$group, s$groups)
    p$data <- seen
    p <- p +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower,
                                          ymax = .data$upper,
                                          group = .data$group),
                             position = dodge, width = 0.2,
                             colour = muted, na.rm = TRUE) +
      ggplot2::geom_point(ggplot2::aes(colour = .data$group),
                          position = dodge, size = 2.2) +
      ggplot2::scale_colour_manual(
        values = rep_len(pal, length(s$groups)), name = NULL)
    sub <- paste0(length(s$groups), " models")
  } else {
    p <- p +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower,
                                          ymax = .data$upper), width = 0.18,
                             colour = "#e08214", na.rm = TRUE) +
      ggplot2::geom_line(ggplot2::aes(group = 1), colour = "#2166ac",
                         linewidth = 0.4) +
      ggplot2::geom_point(colour = "#2166ac", size = 2.2)
    sub <- "Below each class: presences / absences or background points"
  }
  sub <- paste0(sub, if (nrow(hl)) ". Dashed: limit", if (s$n_boot > 0 &&
    !taxa) paste0(". Bars: ", round(100 * s$conf), "% bootstrap intervals"),
    ".", if (any(!is.finite(long$value))) paste0(
      "\nNo point: fewer than ", s$min_presence, " presences or ",
      s$min_absence, " absences in the class."))
  p + ggplot2::facet_wrap(~metric, scales = "free_y",
                          ncol = min(3, length(metrics))) +
    ggplot2::labs(x = paste0(s$layer, " (left: best supported; right: most ",
                             "novel)"), y = NULL,
                  title = "Accuracy by class of novelty", subtitle = sub) +
    theme_enm(base_size, ink, muted) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(
      size = ggplot2::rel(0.8), angle = if (s$n_classes * min(
        3, length(metrics)) > 10) 45 else 0,
      hjust = if (s$n_classes * min(3, length(metrics)) > 10) 1 else 0.5))
}

# Maps of plot_accuracy_by_novelty() (internal)
plot_novelty_map <- function(x, metrics, max_cells, base_size, ink, muted) {
  s <- x$settings
  if (is.null(x$raster)) {
    stop("No map: `novelty` was given as values. Give a raster or an ",
         "extrapolation_risk() result.", call. = FALSE)
  }
  r <- x$raster
  if (terra::ncell(r) > max_cells) {
    r <- terra::spatSample(r, max_cells, method = "regular",
                           as.raster = TRUE)
  }
  crd <- if (isTRUE(terra::is.lonlat(r))) ggplot2::coord_quickmap() else
    ggplot2::coord_equal()
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  v <- terra::values(r)
  base <- function(d, facet) {
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y,
                                         fill = .data$value)) +
      ggplot2::geom_raster() + crd + theme_enm(base_size, ink, muted)
    if (facet) p <- p + ggplot2::facet_wrap(~panel)
    p
  }
  if (!is.null(x$taxa)) {
    ly <- c(paste0("n_fail_", metrics), "n_unjudged")
    lab <- c(paste0(metrics, " below the limit"), "Too few records to judge")
    ab <- s$directions[metrics] != "max"
    lab[which(ab)] <- paste0(metrics[ab], " beyond the limit")
    d <- do.call(rbind, lapply(seq_along(ly), function(i) {
      data.frame(x = xy[, 1], y = xy[, 2], panel = lab[i],
                 value = v[, ly[i]])
    }))
    d <- d[!is.na(d$value), , drop = FALSE]
    d$panel <- factor(d$panel, lab)
    return(base(d, TRUE) +
      ggplot2::scale_fill_distiller(palette = "YlOrRd", direction = 1,
                                    limits = c(0, length(s$groups)),
                                    name = "Number\nof taxa") +
      ggplot2::labs(x = NULL, y = NULL,
                    title = "Taxa by accuracy in the conditions of the cell",
                    subtitle = paste0("Number of ", length(s$groups),
                                      " taxa, by class of ", s$layer, ".")))
  }
  pal <- stats::setNames(c("#2c7bb6", "#abd9e9", "#fdae61", "#d7191c",
                           "#bdbdbd"), novelty_status)
  several <- length(s$groups) > 1
  ly <- unlist(lapply(metrics, function(m) {
    paste0("status_", m, if (several) paste0("_", s$groups))
  }))
  lab <- unlist(lapply(metrics, function(m) {
    if (several) paste0(s$groups, ", ", m) else m
  }))
  d <- do.call(rbind, lapply(seq_along(ly), function(i) {
    data.frame(x = xy[, 1], y = xy[, 2], panel = lab[i],
               value = novelty_status[v[, ly[i]]], stringsAsFactors = FALSE)
  }))
  d <- d[!is.na(d$value), , drop = FALSE]
  d$panel <- factor(d$panel, lab)
  d$value <- factor(d$value, novelty_status)
  labs <- stats::setNames(novelty_status, novelty_status)
  if (length(ly) == 1) {
    a <- x$area[x$area$metric == metrics, , drop = FALSE]
    labs[a$status] <- paste0(a$status, " (", vapply(a$share, share_label, ""),
                             ")")
  }
  base(d, length(ly) > 1) +
    ggplot2::scale_fill_manual(values = pal, labels = labs, drop = TRUE,
                               name = paste0("Limit of ",
                                             paste(metrics, collapse = ", "))) +
    ggplot2::labs(x = NULL, y = NULL,
                  title = "Accuracy in the conditions of each cell",
                  subtitle = paste0(
                    "By class of ", s$layer, "; limit: ",
                    paste0(metrics, " ", unlist(s$limits[metrics]),
                           collapse = ", "), if (length(ly) == 1)
                      ". Shares of the mapped area.", ""))
}

#' Write the results of accuracy_by_novelty() to files
#'
#' The tables as CSV and, when there is a map, the layers as GeoTIFF.
#'
#' @param x An [accuracy_by_novelty()] result.
#' @param dir Folder, created if needed.
#' @param prefix Start of the file names.
#' @return The file names, invisibly.
#' @seealso [accuracy_by_novelty()]
#' @export
#' @examples
#' set.seed(1)
#' d <- data.frame(obs = rbinom(500, 1, 0.3), novelty = runif(500))
#' d$pred <- plogis((1 - d$novelty) * 4 * (d$obs - 0.5) + rnorm(500))
#' a <- accuracy_by_novelty(d, "novelty", n_boot = 0)
#' write_accuracy_by_novelty(a, tempdir())
write_accuracy_by_novelty <- function(x, dir, prefix = "accuracy_novelty") {
  if (!inherits(x, "accuracy_by_novelty")) {
    stop("`x` must come from accuracy_by_novelty().", call. = FALSE)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  tabs <- x[c("classes", "limits", "change", "taxa", "area")]
  tabs <- tabs[!vapply(tabs, is.null, logical(1))]
  f <- file.path(dir, paste0(prefix, "_", names(tabs), ".csv"))
  for (i in seq_along(tabs)) {
    utils::write.csv(tabs[[i]], f[i], row.names = FALSE)
  }
  if (!is.null(x$raster)) {
    t <- file.path(dir, paste0(prefix, ".tif"))
    terra::writeRaster(x$raster, t, overwrite = TRUE)
    f <- c(f, t)
  }
  invisible(f)
}
