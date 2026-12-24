# Extrapolation risk of a projection ---------------------------------------------

#' Where does a projection leave the conditions of the calibration data?
#'
#' **In plain words.** A model learns how a species responds to the
#' conditions in its training data. Projected to 2070 or to another
#' continent, it meets places that are hotter, drier, or combine climates
#' in ways it never saw, and there its predictions are guesses that follow
#' the shape of the fitted curves, not data. `extrapolation_risk()` maps
#' those places: where a single variable is outside the training range,
#' where the combination is new although each variable is familiar, how far
#' each place is from the training data, and whether a place lies inside
#' the area where the model can be applied (the area of applicability).
#' Mask such places, or read the predictions there with caution. The
#' measures answer slightly different questions and are compared on the
#' same projection, so you can see where they agree.
#'
#' Maps how far the conditions of a projection (another period, scenario or
#' region) are from those the model was calibrated on, with several
#' measures that answer different questions, and compares them on the same
#' projection, so that predictions there can be masked or read with
#' caution.
#'
#' **From the calibration conditions** (`reference`, always):
#'
#' | Layer | Meaning |
#' |---|---|
#' | `nt1` | ExDet novelty of single variables: 0 inside the reference range of every variable, negative outside (the sum over variables of the distance beyond the range, in units of the range) |
#' | `nt2` | ExDet novelty of combinations: Mahalanobis distance to the reference centre divided by the largest such distance in the reference; above 1 = a combination of values that the reference lacks, even if each value is within range |
#' | `mop` | mobility-oriented parity: mean distance, in standardised units, to the nearest `mop_share` of the reference; larger = less similar |
#' | `n_outside` | number of variables outside the reference range |
#' | `most_novel` | the variable farthest outside its reference range (its position in `names(reference)`; `NA` where none is outside) |
#'
#' `nt1` and `n_outside` show strict extrapolation; `nt2` detects new
#' combinations (e.g. warm and wet where the reference has warm and dry),
#' which MESS and range checks miss; `mop` grades similarity also inside
#' the reference range. [niche_truncation()] summarises the same question
#' per variable in a table; this function maps it. As in the detailed
#' results of the extended MOP of Cobos et al. (2024), `outside` gives, for
#' every variable, the share of cells below and above its reference range,
#' and `detail = TRUE` adds two maps per variable, `<variable>_low` and
#' `<variable>_high` (1 where the cell is beyond that end), so that each
#' cell shows which variables are out of range and towards which end.
#'
#' This per-variable, per-end view is what is needed to decide, in your
#' modelling software, how the model extrapolates at each tail of each
#' variable: Pinilla-Buitrago et al. (2026) choose clamping or unconstrained
#' extrapolation separately for each variable and tail, from the marginal
#' response curves and the density of non-analogue cells, and in a Last
#' Glacial Maximum hindcast for a Mexican mouse this custom clamping avoided
#' unrealistically high suitability in non-analogue environments.
#' Combinations of predictors that are new although each predictor is within
#' its range (`nt2`) are easily overlooked when model behaviour is inspected;
#' Zurell et al. (2012) proposed visualisations for them and suggested they
#' may explain why methods differ in transferability.
#'
#' **From the training data** (`training`: the predictor values at the
#' points used to fit the model, with a presence column `obs`):
#'
#' | Layer | Meaning |
#' |---|---|
#' | `di` | dissimilarity index (Meyer & Pebesma 2021): distance to the nearest training point in the space of the standardised predictors, each multiplied by its importance (`weights`), divided by the mean distance between training points |
#' | `aoa` | area of applicability: 1 where `di` is at most the threshold, 0 outside |
#' | `lpd` | local training data point density (Schumacher et al. 2025): the number of training points within the threshold distance; 0 outside the AOA |
#' | `shape` | Shape (Velazco et al. 2024): Mahalanobis distance to the nearest training point, divided by the mean Mahalanobis distance of the training points to their centroid, x 100 |
#'
#' The threshold of the AOA is the one published by Meyer & Pebesma
#' (2021): the outlier-removed maximum of the dissimilarity index of the
#' training points, each measured against the training points of the other
#' cross-validation folds (`folds`; without folds, against all other
#' training points), i.e. the upper whisker of a boxplot, `min(Q3 + 1.5 x
#' IQR, max)`, as in their CAST package. It is not the 0.95 quantile of the
#' training dissimilarity used in the 2020 preprint. LPD tells a location
#' supported by one isolated training point from one supported by many,
#' which a distance alone cannot; under clustered sampling it tracked areas
#' of high error better than the dissimilarity index alone (Schumacher et
#' al. 2025). Shape has the largest comparative evaluation in this family
#' (760 virtual species, judged by whether truncating projections improved
#' predictions; Velazco et al. 2024); `shape_threshold` (default 50, as in
#' their flexsdm package) sets which values count as extrapolation, and the
#' result depended on it.
#'
#' **Which training points count** (`support`). With `"presence"` (the
#' default) the dissimilarity index, the AOA, LPD and Shape are computed
#' from the presences (`obs == 1`): support from recorded occurrences.
#' With `"all"`, also from the background or absence points: then they
#' partly measure the design of the background (how many points, where),
#' not the data on the species. The two are different diagnostics, and no
#' study has shown which better predicts ecological error. flexsdm computes
#' Shape from all training rows (`"all"`). The output names the set used.
#'
#' **From surveys** (`survey`: where anything was recorded, e.g. the records
#' of the target group, not only of the species):
#'
#' | Layer | Meaning |
#' |---|---|
#' | `coverage` | how well the conditions of the cell were surveyed, 0-1: 0 = no survey site has similar conditions, 0.5 = surveyed in proportion to how common the conditions are in `reference`, towards 1 = surveyed more than their share |
#'
#' `coverage` is the density of the surveyed sites divided by the sum of the
#' densities of surveyed sites and available conditions, both from the
#' nearest neighbours in the space of the standardised predictors. It is the
#' environmental coverage of Bennion et al. (2027), who estimate it with a
#' boosted regression tree of sampled against random sites; here no model is
#' fitted (a preENM adaptation), so the values are comparable but not
#' identical. It measures recording effort, not the data on one species, and is
#' the natural classification for [accuracy_by_novelty()]: does the model
#' still work where little was surveyed? Give the predictors of the model and
#' no others: every predictor in `reference` weighs the same. With few sites
#' the neighbourhoods are wide and only broad differences can be seen. As in
#' [ignorance_map()], low coverage is ignorance, not an error.
#'
#' **Different questions, so expect disagreement.** A value outside a
#' range (strict departure), a new combination within the ranges (ExDet
#' NT2), similarity to the nearest share of the reference (MOP), an
#' importance-weighted distance to the nearest training point (AOA), the
#' number of training points nearby (LPD) and a distance relative to the
#' spread of the training data (Shape) are different questions. A cell can
#' be within every range but far from the training points (sparse or
#' clustered records), or outside the range of a variable that matters
#' little to the model (outside by ExDet, inside the AOA). Disagreement
#' between them is informative, not a sign that one is wrong: the printout
#' and `disagreement` say where it is largest.
#'
#' **Support, not a validated error domain.** Meyer & Pebesma derived the
#' AOA threshold from cross-validated distances in predictor space, not from
#' an error threshold, and neither the AOA nor LPD has been validated for
#' presence-background models: without true absences, the cross-validated
#' error that the threshold stands for is not the same quantity. Failures
#' also occur inside the AOA, when responses differ although the
#' distributions of the predictors are the same (Chen et al. 2026). Read
#' AOA, LPD and Shape as diagnostics of environmental support by the
#' training points named in the output, not as the area where the model is
#' right.
#'
#' **A clustered reference.** MOP measures the distance to the nearest
#' tenth of the reference points, so a reference made of clustered records
#' makes everything far from the clusters look novel: in the validation in
#' `validation/validate_mop.R` (an area sampled evenly or 20 times more
#' densely in one corner), MOP distances nearly doubled and the two maps
#' correlated at 0.79, while ExDet novelty agreed in 98% of cells. Use an
#' even sample of the calibration area (the raster, or the background
#' points) as `reference`, not the records alone.
#'
#' **Novelty is not uncertainty.** These maps show environmental novelty
#' and support: how far conditions lie outside the reference or training
#' data. A novel cell can still get similar predictions from all models, and
#' models can disagree in familiar conditions. Model disagreement is mapped
#' by [ensemble_models()] and its sources by [partition_uncertainty()];
#' neither covers ecological uncertainty such as adaptation or new biotic
#' interactions.
#'
#' **Status and what to vary.** ExDet, MOP, the AOA, LPD and Shape are
#' established methods (references below); the comparison of their flags,
#' and the flag of MOP (above the 95th percentile of the MOP of the
#' reference itself), are preENM's, as is the estimate of `coverage` without
#' a model. Vary `weights` (importance from
#' different algorithms), `folds`, `support` and `shape_threshold`.
#'
#' @param reference The calibration conditions: the rasters of the
#'   calibration area (M), from which `n_ref` cells are sampled, or a
#'   matrix or data.frame of values (e.g. at the records and background
#'   points used for fitting).
#' @param projection Rasters to project to, with the same layer names.
#' @param mop_share Share of the reference used as nearest neighbours of
#'   `mop` (Owens et al. used 0.1).
#' @param n_ref Number of reference cells sampled from a raster.
#' @param seed Seed for the samples.
#' @param filename Optional output file for the layers.
#' @param overwrite Overwrite `filename`.
#' @param training Optional predictor values at the points used to fit the
#'   model (a data.frame with the layer names of `reference`, and a column
#'   `obs`: 1 presence, 0 background or absence), for `di`, `aoa`, `lpd` and
#'   `shape`.
#' @param obs Column of `training` with 1 for presences.
#' @param folds Optional cross-validation folds of the training points: a
#'   vector with one value per row of `training`, or a column name (e.g.
#'   from [spatial_folds()]).
#' @param weights Importance of the predictors for the dissimilarity index:
#'   an [importance_stability()] result (its mean share of importance) or
#'   named non-negative numbers. Without, all predictors weigh the same
#'   (with a message).
#' @param support Training points that count: `"presence"` (default) or
#'   `"all"` (presences and background or absences); see Details.
#' @param shape_threshold Shape value above which a cell counts as
#'   extrapolated.
#' @param n_summary Cells of the projection sampled for the comparison of
#'   the methods and for `outside`.
#' @param detail Add two layers per variable: 1 where the cell lies below
#'   (`<variable>_low`) or above (`<variable>_high`) the reference range.
#' @param survey Optional sites surveyed, for `coverage`: records with
#'   coordinates (e.g. all records of the target group; each cell of
#'   `reference` counts once), or a table with the predictor values at the
#'   sites (one row per site). Records need a raster `reference`.
#' @param coords,points_crs Coordinate columns and coordinate system of
#'   `survey` given as records.
#' @return An object of class `extrapolation_risk`: `raster` (a
#'   [terra::SpatRaster] with the layers above), `summary` (one row per
#'   method: what it flags and the share of cells flagged), `disagreement`
#'   (share of cells flagged by one method but not the other, for ExDet
#'   novelty, MOP, AOA and Shape), `outside` (per variable, the share of
#'   cells below and above its reference range) and `settings` (the AOA
#'   threshold, the
#'   training dissimilarity, the support set and weights used). Until
#'   version 2.64 the function returned the raster alone: use `x$raster`.
#'   See [plot_extrapolation_risk()].
#' @references Bennion, M., Lundquist, C., Stephenson, F., Kelly, M., Mills,
#'   S., Brough, T. (2027) Examining the predictive performance of species
#'   distribution models in poorly sampled spaces to support communication of
#'   uncertainty. *Ecological Modelling* 525, 111960.
#'   \doi{10.1016/j.ecolmodel.2026.111960}
#'
#'   Mesgaran, M.B., Cousens, R.D., Webber, B.L. (2014) Here be
#'   dragons: a tool for quantifying novelty due to covariate range and
#'   correlation change when projecting species distribution models.
#'   *Diversity and Distributions* 20, 1147-1159. \doi{10.1111/ddi.12209}
#'
#'   Owens, H.L., Campbell, L.P., Dornak, L.L., Saupe, E.E., Barve, N.,
#'   Soberon, J., Ingenloff, K., Lira-Noriega, A., Hensz, C.M., Myers, C.E.,
#'   Peterson, A.T. (2013) Constraints on interpretation of ecological niche
#'   models by limited environmental ranges on calibration areas.
#'   *Ecological Modelling* 263, 10-18.
#'   \doi{10.1016/j.ecolmodel.2013.04.011}
#'
#'   Cobos, M.E., Owens, H.L., Soberon, J., Peterson, A.T. (2024) Detailed
#'   multivariate comparisons of environments with mobility oriented
#'   parity. *Frontiers of Biogeography* 17, e132916.
#'   \doi{10.21425/fob.17.132916}
#'
#'   Meyer, H., Pebesma, E. (2021) Predicting into unknown space?
#'   Estimating the area of applicability of spatial prediction models.
#'   *Methods in Ecology and Evolution* 12, 1620-1633.
#'   \doi{10.1111/2041-210X.13650}
#'
#'   Schumacher, F.L., Knoth, C., Ludwig, M., Meyer, H. (2025) Estimation
#'   of local training data point densities to support the assessment of
#'   spatial prediction uncertainty. *Geoscientific Model Development* 18,
#'   10185-10202. \doi{10.5194/gmd-18-10185-2025}
#'
#'   Velazco, S.J.E., Rose, M.B., De Marco, P., Regan, H.M., Franklin, J.
#'   (2024) How far can I extrapolate my species distribution model?
#'   Exploring Shape, a novel method. *Ecography* 2024, e06992.
#'   \doi{10.1111/ecog.06992}
#'
#'   Chen, X., Zhu, X., Ouyang, G., Ma, L., Liu, W., Yuan, X., Wang, Q.
#'   (2026) Inside the area of applicability: feature-space reliability
#'   diagnostics can miss failures in a grassland biomass map. *IEEE
#'   Transactions on Geoscience and Remote Sensing* 64, 4418217.
#'   \doi{10.1109/TGRS.2026.3738126}
#'
#'   Pinilla-Buitrago, G., Kass, J.M., Anderson, R.P. (2026) Extrapolation
#'   strategy matters when transferring ecological niche models: new
#'   visualization tools for informed decisions. *Ecography* 2026, e08590.
#'   \doi{10.1002/ecog.08590}
#'
#'   Zurell, D., Elith, J., Schroeder, B. (2012) Predicting to new
#'   environments: tools for visualizing model behaviour and impacts on
#'   mapped distributions. *Diversity and Distributions* 18, 628-634.
#'   \doi{10.1111/j.1472-4642.2012.00887.x}
#' @seealso [plot_extrapolation_risk()], [accuracy_by_novelty()],
#'   [niche_truncation()], [environment_shift()], [importance_stability()]
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' m <- terra::crop(sim$env, terra::ext(14, 20, 49, 55))    # calibration area
#' ex <- extrapolation_risk(m, sim$env)
#' ex
#' terra::plot(ex$raster[[c("nt1", "nt2", "mop")]])
#'
#' # with the training points: AOA, LPD and Shape
#' pres <- terra::extract(m, sim$presence[sim$presence$lon < 20, 1:2],
#'                        ID = FALSE)
#' bg <- terra::spatSample(m, 300, na.rm = TRUE)
#' tr <- rbind(cbind(pres, obs = 1), cbind(bg, obs = 0))
#' tr <- tr[stats::complete.cases(tr), ]
#' ex2 <- extrapolation_risk(m, sim$env, training = tr,
#'                           weights = c(env1 = 2, env2 = 1))
#' ex2
#' plot_extrapolation_risk(ex2)
#'
#' # which conditions were surveyed? (records of the target group)
#' set.seed(1)
#' sites <- terra::spatSample(m, 400, na.rm = TRUE, xy = TRUE)
#' sites <- sites[sites$x < 17, c("x", "y")]          # only the west surveyed
#' ex3 <- extrapolation_risk(m, sim$env, survey = sites)
#' terra::plot(ex3$raster$coverage)
extrapolation_risk <- function(reference, projection, mop_share = 0.1,
                               n_ref = 5000, seed = 1, filename = "",
                               overwrite = FALSE, training = NULL,
                               obs = "obs", folds = NULL, weights = NULL,
                               support = c("presence", "all"),
                               shape_threshold = 50, n_summary = 1e5,
                               detail = FALSE, survey = NULL, coords = NULL,
                               points_crs = "EPSG:4326") {
  support <- match.arg(support)
  proj <- as_grid(projection)
  if (is.matrix(reference) || is.data.frame(reference)) {
    R <- as.matrix(reference[, vapply(as.data.frame(reference), is.numeric,
                                      logical(1)), drop = FALSE])
  } else {
    ref <- as_grid(reference)
    valid <- valid_cells(ref)
    s <- with_seed(seed, sort(valid[sample.int(length(valid),
                                               min(length(valid), n_ref))]))
    R <- read_cells(ref, s)
    colnames(R) <- names(ref)
  }
  R <- R[stats::complete.cases(R), , drop = FALSE]
  vars <- colnames(R)
  miss <- setdiff(vars, names(proj))
  if (is.null(vars) || length(miss)) {
    stop("`projection` lacks layer(s) of the reference: ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  if (nrow(R) < 10) stop("Fewer than 10 reference rows with values.",
                         call. = FALSE)
  if (mop_share <= 0 || mop_share > 1) {
    stop("`mop_share` must be between 0 and 1.", call. = FALSE)
  }
  lo <- apply(R, 2, min)
  hi <- apply(R, 2, max)
  span <- ifelse(hi > lo, hi - lo, 1)
  mu <- colMeans(R)
  sdv <- apply(R, 2, stats::sd)
  sdv[sdv == 0] <- 1
  Rs <- sweep(sweep(R, 2, mu, "-"), 2, sdv, "/")
  k <- max(1, ceiling(mop_share * nrow(R)))
  S <- tryCatch(solve(stats::cov(R)), error = function(e) NULL)
  if (is.null(S)) {
    warning("The reference variables are perfectly collinear: `nt2` is NA.",
            call. = FALSE)
  } else {
    d_max <- sqrt(max(stats::mahalanobis(R, mu, S, inverted = TRUE)))
  }
  # MOP of the reference cells themselves (to the other reference cells),
  # for the comparison of the methods
  k_self <- min(k, nrow(Rs) - 1)
  mop_ref <- rowMeans(dbscan::kNN(Rs, k = k_self)$dist)
  mop_limit <- unname(stats::quantile(mop_ref, 0.95))

  # training data: dissimilarity index and AOA (Meyer & Pebesma 2021),
  # local training data point density (Schumacher et al. 2025) and Shape
  # (Velazco et al. 2024)
  tr <- if (is.null(training)) NULL else
    support_space(training, vars, obs, folds, weights, support)
  # surveyed against available conditions (after Bennion et al. 2027)
  sv <- if (is.null(survey)) NULL else {
    X <- survey_conditions(survey, vars,
                           if (is.matrix(reference) || is.data.frame(reference))
                             NULL else ref[[vars]], coords, points_crs)
    n_sites <- nrow(X)
    if (n_sites > n_ref) {
      X <- X[with_seed(seed, sort(sample.int(n_sites, n_ref))), , drop = FALSE]
    }
    c(survey_space(sweep(sweep(X, 2, mu, "-"), 2, sdv, "/"), Rs),
      list(n_sites = n_sites))
  }

  nv <- length(vars)
  i_cov <- if (is.null(tr)) 6 else 10
  n_base <- i_cov - is.null(sv)
  n_out <- n_base + if (detail) 2 * nv else 0
  measure <- function(m) {
    out <- matrix(NA_real_, nrow(m), n_out)
    ok <- which(stats::complete.cases(m))
    if (!length(ok)) return(out)
    P <- m[ok, , drop = FALSE]
    below <- sweep(sweep(P, 2, lo, "-"), 2, span, "/")       # < 0 = below
    above <- sweep(-sweep(P, 2, hi, "-"), 2, span, "/")      # < 0 = above
    beyond <- pmin(below, above, 0)
    out[ok, 1] <- rowSums(beyond)
    if (!is.null(S)) {
      out[ok, 2] <- sqrt(stats::mahalanobis(P, mu, S, inverted = TRUE)) / d_max
    }
    Ps <- sweep(sweep(P, 2, mu, "-"), 2, sdv, "/")
    # in blocks, so that the neighbour table stays small
    size <- max(1L, floor(2e6 / k))
    mop <- numeric(length(ok))
    for (s in seq(1L, length(ok), by = size)) {
      i <- s:min(s + size - 1L, length(ok))
      mop[i] <- rowMeans(dbscan::kNN(Rs, k = k,
                                     query = Ps[i, , drop = FALSE])$dist)
    }
    out[ok, 3] <- mop
    out[ok, 4] <- rowSums(beyond < 0)
    worst <- max.col(-beyond, ties.method = "first")
    out[ok, 5] <- ifelse(out[ok, 4] > 0, worst, NA)
    if (!is.null(tr)) {
      Pt <- sweep(sweep(P, 2, tr$center, "-"), 2, tr$scale, "/")
      Pw <- sweep(Pt, 2, tr$weights, "*")
      di <- dbscan::kNN(tr$Xw, k = 1, query = Pw)$dist[, 1] / tr$avg_mean
      out[ok, 6] <- di
      out[ok, 7] <- as.numeric(di <= tr$threshold)
      out[ok, 8] <- lengths(dbscan::frNN(
        tr$Xw, eps = tr$threshold * tr$avg_mean * (1 + 1e-12),
        query = Pw)$id)
      if (!is.null(tr$Z)) {
        Pz <- Pt %*% t(tr$W)
        out[ok, 9] <- dbscan::kNN(tr$Z, k = 1, query = Pz)$dist[, 1] /
          tr$shape_base * 100
      }
    }
    if (!is.null(sv)) out[ok, i_cov] <- survey_coverage(Ps, sv)
    if (detail) {
      # every variable below or above its reference range (extended MOP)
      out[ok, n_base + seq_len(nv)] <- (below < 0) * 1
      out[ok, n_base + nv + seq_len(nv)] <- (above < 0) * 1
    }
    out
  }
  res <- terra::app(proj[[vars]], measure)
  names(res) <- c("nt1", "nt2", "mop", "n_outside", "most_novel",
                  if (!is.null(tr)) c("di", "aoa", "lpd", "shape"),
                  if (!is.null(sv)) "coverage",
                  if (detail) c(paste0(vars, "_low"), paste0(vars, "_high")))
  if (nzchar(filename)) {
    res <- terra::writeRaster(res, filename, overwrite = overwrite)
  }

  # compare the methods on a sample of the projection's cells
  # (most_novel is NA wherever nothing is out of range: sample all cells
  # and keep those with values)
  cells <- if (terra::ncell(res) <= n_summary) seq_len(terra::ncell(res))
    else sort(with_seed(seed, sample.int(terra::ncell(res), n_summary)))
  smp <- terra::extract(res, cells)
  pv <- as.matrix(terra::extract(proj[[vars]], cells))
  keep <- stats::complete.cases(smp[c("nt1", "mop")])
  smp <- smp[keep, , drop = FALSE]
  pv <- pv[keep, , drop = FALSE]
  # which variables are out of range, and towards which end (the detailed
  # results of the extended MOP, Cobos et al. 2024)
  outside <- data.frame(
    variable = vars,
    below = colMeans(sweep(pv, 2, lo, "<")),
    above = colMeans(sweep(pv, 2, hi, ">")),
    stringsAsFactors = FALSE)
  outside$outside <- outside$below + outside$above
  outside <- outside[order(-outside$outside), , drop = FALSE]
  rownames(outside) <- NULL
  flags <- data.frame(
    range = smp$n_outside > 0,
    combination = smp$n_outside == 0 & !is.na(smp$nt2) & smp$nt2 > 1,
    mop = smp$mop > mop_limit)
  if (!is.null(tr)) {
    flags$aoa <- smp$aoa == 0
    flags$single_point <- smp$aoa == 1 & smp$lpd <= 1
    if (!all(is.na(smp$shape))) flags$shape <- smp$shape > shape_threshold
  }
  if (!is.null(sv)) flags$survey <- smp$coverage == 0
  question <- c(
    range = "a value outside the range of the reference (ExDet NT1)",
    combination = "a new combination of values within the ranges (ExDet NT2 > 1)",
    mop = paste0("far from the nearest reference conditions (MOP above the ",
                 "95th percentile of the reference itself)"),
    aoa = paste0("far from every training point, weighted by importance ",
                 "(outside the AOA)"),
    single_point = paste0("inside the AOA but supported by one training ",
                          "point only (LPD = 1)"),
    shape = paste0("far from the nearest training point relative to the ",
                   "spread of the training data (Shape > ", shape_threshold,
                   ")"),
    survey = "conditions without a survey site among their neighbours (coverage 0)")
  summ <- data.frame(method = names(flags), question = question[names(flags)],
                     share = vapply(flags, mean, numeric(1), na.rm = TRUE),
                     stringsAsFactors = FALSE)
  rownames(summ) <- NULL
  # disagreement between the flags that can overlap: ExDet novelty (either
  # kind), MOP, AOA and Shape (range and combination exclude each other by
  # definition, as do aoa and single_point)
  cmp <- list(exdet = flags$range | flags$combination, mop = flags$mop)
  if (!is.null(flags$aoa)) cmp$aoa <- flags$aoa
  if (!is.null(flags$shape)) cmp$shape <- flags$shape
  nm <- names(cmp)
  agr <- matrix(NA_real_, length(nm), length(nm), dimnames = list(nm, nm))
  for (a in nm) for (b in nm) {
    agr[a, b] <- mean(cmp[[a]] != cmp[[b]], na.rm = TRUE)
  }
  structure(list(raster = res, summary = summ, disagreement = agr,
                 outside = outside,
                 settings = list(
                   n_reference = nrow(R), mop_share = mop_share,
                   mop_limit = mop_limit, cells_compared = nrow(smp),
                   training = !is.null(tr),
                   support = if (is.null(tr)) NULL else tr$support,
                   n_support = if (is.null(tr)) NULL else nrow(tr$Xw),
                   weights = if (is.null(tr)) NULL else tr$weights,
                   weights_given = if (is.null(tr)) NULL else tr$weights_given,
                   folds = if (is.null(tr)) NULL else tr$folds,
                   threshold = if (is.null(tr)) NULL else tr$threshold,
                   train_di = if (is.null(tr)) NULL else tr$train_di,
                   shape_threshold = shape_threshold, vars = vars,
                   n_survey = sv$n_sites, survey_k = sv$k,
                   coverage_quantiles = if (is.null(sv)) NULL else
                     stats::quantile(smp$coverage, c(0.25, 0.5, 0.75),
                                     na.rm = TRUE))),
            class = "extrapolation_risk")
}

# Predictor values at the survey sites (internal): given as values, or taken
# from the calibration rasters at records, one site per cell
survey_conditions <- function(survey, vars, ref, coords, points_crs) {
  is_tab <- is.matrix(survey) || is.data.frame(survey)
  if (is_tab && all(vars %in% colnames(survey))) {
    X <- as.matrix(as.data.frame(survey)[vars])
  } else {
    if (is.null(ref)) {
      stop("`survey` given as records needs a raster `reference` to read ",
           "the conditions from; or give a table with the predictors ",
           paste(vars, collapse = ", "), ".", call. = FALSE)
    }
    p <- tryCatch(as_points(survey, coords, points_crs),
                  error = function(e) {
      stop("`survey` must be records with coordinates, or a table with the ",
           "predictors ", paste(vars, collapse = ", "), " (",
           conditionMessage(e), ").", call. = FALSE)
    })
    if (nzchar(terra::crs(p)) && nzchar(terra::crs(ref)) &&
        !terra::same.crs(p, ref)) p <- terra::project(p, terra::crs(ref))
    cell <- unique(terra::cellFromXY(ref, terra::crds(p)))
    cell <- sort(cell[!is.na(cell)])
    X <- env_at_cells(ref, cell)
  }
  X <- X[stats::complete.cases(X), , drop = FALSE]
  if (nrow(X) < 10) {
    stop("Fewer than 10 survey sites with values of the predictors.",
         call. = FALSE)
  }
  if (nrow(X) < 50) {
    warning("Only ", nrow(X), " survey sites: `coverage` can tell only ",
            "broad differences.", call. = FALSE)
  }
  X
}

# Surveyed and available conditions pooled in one standardised space, with
# the number of neighbours compared (internal). The neighbourhood is at least
# the square root of the pooled number and holds 15 sites where surveys follow
# the available conditions; its radius is capped at what is usual among the
# pooled points, so that conditions far from all of them have no neighbours.
survey_space <- function(S, A) {
  X <- rbind(S, A)
  n <- nrow(X)
  k <- ceiling(max(sqrt(n), 15 * n / nrow(S)))
  k <- min(k, max(10, floor(n / 3)))
  d <- numeric(n)
  size <- max(1L, floor(2e6 / k))
  for (s in seq(1L, n, by = size)) {
    i <- s:min(s + size - 1L, n)
    d[i] <- dbscan::kNN(X, k = k, query = X[i, , drop = FALSE])$dist[, k]
  }
  list(X = X, n_s = nrow(S), n_a = nrow(A), k = k,
       cap = unname(stats::quantile(d, 0.99)))
}

# Coverage of conditions by surveys (internal): the density of the sites over
# the sum of the densities of sites and available conditions, from the shares
# of both among the nearest neighbours
survey_coverage <- function(Q, sv) {
  size <- max(1L, floor(2e6 / sv$k))
  out <- numeric(nrow(Q))
  for (s in seq(1L, nrow(Q), by = size)) {
    i <- s:min(s + size - 1L, nrow(Q))
    nn <- dbscan::kNN(sv$X, k = sv$k, query = Q[i, , drop = FALSE])
    near <- nn$dist <= sv$cap
    site <- nn$id <= sv$n_s
    ds <- rowSums(near & site) / sv$n_s
    da <- rowSums(near & !site) / sv$n_a
    out[i] <- ifelse(ds > 0, ds / (ds + da), 0)
  }
  out
}

# The space of the training (support) points for DI, AOA, LPD and Shape
# (internal): standardised by the support points, weighted by importance;
# the training DI (cross-validated when folds are given) and the AOA
# threshold of Meyer & Pebesma (2021), as in CAST
support_space <- function(training, vars, obs, folds, weights, support) {
  td <- as.data.frame(training, stringsAsFactors = FALSE)
  miss <- setdiff(vars, names(td))
  if (length(miss)) {
    stop("`training` lacks the predictor(s): ", paste(miss, collapse = ", "),
         call. = FALSE)
  }
  fo <- if (is.character(folds) && length(folds) == 1 &&
            folds %in% names(td)) td[[folds]] else folds
  if (!is.null(fo) && length(fo) != nrow(td)) {
    stop("`folds` must have one value per row of `training`.", call. = FALSE)
  }
  keep <- rep(TRUE, nrow(td))
  label <- "all training points"
  if (support == "presence") {
    if (!is.null(obs) && obs %in% names(td)) {
      keep <- as.numeric(td[[obs]]) == 1
      keep[is.na(keep)] <- FALSE
      label <- "presences only"
    } else {
      message("No `", obs, "` column in `training`: every row is used as ",
              "support, as with support = \"all\".")
      label <- "all training points (no presence column)"
    }
  } else if (!is.null(obs) && obs %in% names(td)) {
    label <- "presences and background"
  }
  X <- as.matrix(td[keep, vars, drop = FALSE])
  if (!is.null(fo)) fo <- fo[keep]
  ok <- stats::complete.cases(X)
  X <- X[ok, , drop = FALSE]
  if (!is.null(fo)) fo <- fo[ok]
  if (nrow(X) < 5) {
    stop("Fewer than 5 support points with values in `training`.",
         call. = FALSE)
  }
  # importance weights
  given <- !is.null(weights)
  if (!given) {
    message("No `weights`: every predictor weighs the same in the ",
            "dissimilarity index (give an importance_stability() result or ",
            "named weights).")
    w <- stats::setNames(rep(1, length(vars)), vars)
  } else {
    if (inherits(weights, "importance_stability")) {
      v <- weights$variables
      weights <- stats::setNames(v$mean_share, v$variable)
    }
    if (!is.numeric(weights) || is.null(names(weights))) {
      stop("`weights` must be named numbers or an importance_stability() ",
           "result.", call. = FALSE)
    }
    mw <- setdiff(vars, names(weights))
    if (length(mw)) {
      stop("`weights` lacks the predictor(s): ", paste(mw, collapse = ", "),
           call. = FALSE)
    }
    w <- weights[vars]
    if (any(is.na(w) | w < 0) || all(w == 0)) {
      stop("`weights` must be non-negative and not all zero.", call. = FALSE)
    }
  }
  center <- colMeans(X)
  scl <- apply(X, 2, stats::sd)
  scl[!is.finite(scl) | scl == 0] <- 1
  Xs <- sweep(sweep(X, 2, center, "-"), 2, scl, "/")
  Xw <- sweep(Xs, 2, w, "*")
  # distances between training points, in blocks: the mean distance of each
  # to all others, and the smallest distance to a point of another fold
  # (or to any other point without folds)
  n <- nrow(Xw)
  sq <- rowSums(Xw^2)
  min_d <- numeric(n)
  avg_d <- numeric(n)
  size <- max(1L, floor(4e6 / n))
  for (s in seq(1L, n, by = size)) {
    i <- s:min(s + size - 1L, n)
    D <- sqrt(pmax(outer(sq[i], sq, "+") - 2 * Xw[i, , drop = FALSE] %*%
                     t(Xw), 0))
    D[cbind(seq_along(i), i)] <- NA
    avg_d[i] <- rowMeans(D, na.rm = TRUE)
    if (!is.null(fo)) D[outer(fo[i], fo, "==")] <- NA
    min_d[i] <- suppressWarnings(apply(D, 1, min, na.rm = TRUE))
  }
  min_d[!is.finite(min_d)] <- NA
  avg_mean <- mean(avg_d)
  if (!is.finite(avg_mean) || avg_mean <= 0) {
    stop("The support points do not differ: no dissimilarity index.",
         call. = FALSE)
  }
  train_di <- min_d / avg_mean
  thr <- unname(min(stats::quantile(train_di, 0.75, na.rm = TRUE) +
                      1.5 * stats::IQR(train_di, na.rm = TRUE),
                    max(train_di, na.rm = TRUE)))
  # Shape: Mahalanobis distance in the standardised space, as whitened
  # Euclidean distance; relativised by the mean distance to the centroid
  C <- stats::cov(Xs)
  W <- tryCatch(chol(solve(C)), error = function(e) NULL)
  Z <- NULL
  base <- NA_real_
  if (is.null(W)) {
    warning("The training predictors are collinear: no Shape.",
            call. = FALSE)
  } else {
    Z <- Xs %*% t(W)
    base <- mean(sqrt(stats::mahalanobis(Xs, colMeans(Xs), C)))
  }
  list(Xw = Xw, center = center, scale = scl, weights = w,
       weights_given = given, avg_mean = avg_mean, train_di = train_di,
       threshold = thr, folds = !is.null(fo), support = label,
       Z = Z, W = W, shape_base = base)
}

#' @export
print.extrapolation_risk <- function(x, digits = 2, ...) {
  s <- x$settings
  sm <- x$summary
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  sh <- stats::setNames(sm$share, sm$method)
  cat("Extrapolation risk: ", length(s$vars), " predictors; ",
      s$n_reference, " reference rows", if (s$training) paste0(
        "; ", s$n_support, " support points (", s$support, ")"),
      "\n\nIN SHORT\n", sep = "")
  say(paste0(share_label(sh[["range"]]), " of the projected cells have a ",
             "value outside the range of the reference and ",
             share_label(sh[["combination"]]), " a new combination of ",
             "values within the ranges (ExDet); ", share_label(sh[["mop"]]),
             " are far from the nearest reference conditions (MOP)."))
  ou <- x$outside
  if (!is.null(ou) && any(ou$outside > 0)) {
    o <- ou[ou$outside > 0, , drop = FALSE]
    o <- o[seq_len(min(4, nrow(o))), , drop = FALSE]
    dir <- ifelse(o$below > 0 & o$above > 0,
                  paste0("below in ", vapply(o$below, share_label, ""),
                         ", above in ", vapply(o$above, share_label, "")),
                  ifelse(o$below > 0,
                         paste0("below in ", vapply(o$below, share_label, "")),
                         paste0("above in ", vapply(o$above, share_label, ""))))
    say(paste0("Out of range most often: ", paste0(o$variable, " (", dir,
                                                   ")", collapse = "; "),
               " of the cells (x$outside", if (any(grepl("_low$",
                 names(x$raster)))) "; maps per variable in x$raster" else
                 "; detail = TRUE maps each variable and end", ")."))
  }
  if (s$training) {
    say(paste0(share_label(sh[["aoa"]]), " lie outside the area of ",
               "applicability (dissimilarity above ", round(s$threshold, 3),
               ", the outlier-removed maximum of the training ",
               if (s$folds) "cross-validated " else "", "dissimilarity)",
               if ("single_point" %in% names(sh)) paste0(
                 ", and ", share_label(sh[["single_point"]]), " lie inside ",
                 "it on a single training point (LPD = 1)") else "",
               if ("shape" %in% names(sh)) paste0("; Shape flags ",
                 share_label(sh[["shape"]]), " (above ", s$shape_threshold,
                 ")") else "", "."))
    if (!s$weights_given) {
      say(paste0("No importance weights were given: every predictor ",
                 "weighs the same in the dissimilarity index."))
    }
  }
  if ("survey" %in% names(sh)) {
    q <- round(s$coverage_quantiles, 2)
    say(paste0(share_label(sh[["survey"]]), " of the projected cells have ",
               "conditions that were never surveyed (coverage 0), from ",
               s$n_survey, " surveyed sites. The median coverage is ", q[2],
               " (middle half ", q[1], " to ", q[3], "); 0.5 = surveyed in ",
               "proportion to how common the conditions are."))
  }
  # where the methods disagree most
  d <- x$disagreement
  if (nrow(d) > 1) {
    pr <- which(upper.tri(d), arr.ind = TRUE)
    v <- d[pr]
    o <- order(-v)
    o <- o[v[o] > 0.01][seq_len(min(3, sum(v > 0.01)))]
    o <- o[!is.na(o)]
    if (length(o)) {
      say(paste0("Where they disagree most (share of cells flagged by one ",
                 "but not the other): ", paste0(
                   rownames(d)[pr[o, 1]], " vs ", colnames(d)[pr[o, 2]], " ",
                   share_label(v[o]), collapse = "; "),
                 ". Disagreement is expected: they answer different ",
                 "questions (below), and none is the right one."))
    } else {
      say("The methods flag nearly the same cells.")
    }
  }
  if (s$training) {
    say(paste0("AOA, LPD and Shape describe environmental support by the ",
               s$support, ": they are not a validated error domain, least ",
               "of all for presence-background models."))
  }
  cat("\nCells flagged by each method, and what it asks:\n")
  for (i in seq_len(nrow(sm))) {
    cat(strwrap(paste0(sm$method[i], " (", share_label(sm$share[i]), "): ",
                       sm$question[i]), width = 76, initial = "  ",
                exdent = 4), sep = "\n")
  }
  cat("\nDisagreement (share of cells flagged by one method but not the ",
      "other):\n", sep = "")
  print(round(x$disagreement, digits))
  cat("", strwrap(paste0(
    "\nShares over ", s$cells_compared, " sampled cells of the projection; ",
    "exdet = range or combination. ",
    "range: outside the range of a variable in the reference; combination: ",
    "within all ranges but NT2 > 1; mop: MOP above the 95th percentile of ",
    "the reference's own MOP (a preENM default, not from the literature)",
    if (s$training) paste0(
      "; aoa: dissimilarity index above the AOA threshold (Meyer & Pebesma ",
      "2021); single_point: local training data point density 1 ",
      "(Schumacher et al. 2025); shape: Shape extrapolation above ",
      s$shape_threshold, " (Velazco et al. 2024)") else "",
    ". Layers in x$raster; disagreement between flags in x$disagreement."),
    width = 78), sep = "\n")
  invisible(x)
}

#' Plot the extrapolation flags of a projection
#'
#' One map per method of [extrapolation_risk()]: the cells it flags (outside
#' a range, a new combination, far by MOP, outside the area of
#' applicability, supported by a single training point, Shape above its
#' threshold, never surveyed), and a map of how many methods flag each cell, so that the
#' methods can be compared on the same projection.
#'
#' @param x An `extrapolation_risk` object.
#' @param max_cells Largest number of cells drawn.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to; the format follows the
#'   extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @references Meyer, H., Pebesma, E. (2021) Predicting into unknown space?
#'   Estimating the area of applicability of spatial prediction models.
#'   *Methods in Ecology and Evolution* 12, 1620-1633.
#'   \doi{10.1111/2041-210X.13650}
#' @seealso [extrapolation_risk()]
#' @export
#' @examples
#' # see ?extrapolation_risk
plot_extrapolation_risk <- function(x, max_cells = 2e5, base_size = 11,
                                    file = NULL, width = 3000,
                                    height = 2000) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "extrapolation_risk")) {
    stop("`x` must come from extrapolation_risk().", call. = FALSE)
  }
  r <- x$raster
  if (terra::ncell(r) > max_cells) {
    r <- terra::spatSample(r, max_cells, method = "regular",
                           as.raster = TRUE)
  }
  d <- terra::as.data.frame(r, xy = TRUE, na.rm = FALSE)
  d <- d[!is.na(d$nt1), , drop = FALSE]
  s <- x$settings
  fl <- list(
    range = d$n_outside > 0,
    combination = d$n_outside == 0 & !is.na(d$nt2) & d$nt2 > 1,
    mop = d$mop > s$mop_limit)
  if (s$training) {
    fl$aoa <- d$aoa == 0
    fl$single_point <- d$aoa == 1 & d$lpd <= 1
    if (!all(is.na(d$shape))) fl$shape <- d$shape > s$shape_threshold
  }
  if (!is.null(d$coverage)) fl$survey <- d$coverage == 0
  lab <- c(range = "Outside a range (NT1)",
           combination = "New combination (NT2)",
           mop = "Far by MOP",
           aoa = "Outside the AOA",
           single_point = "One training point (LPD = 1)",
           shape = paste0("Shape > ", s$shape_threshold),
           survey = "Never surveyed (coverage = 0)")
  nflag <- Reduce(`+`, lapply(fl, function(v) as.integer(v %in% TRUE)))
  strip <- vapply(names(fl), function(k) {
    paste0(lab[[k]], ": ", share_label(mean(fl[[k]], na.rm = TRUE)))
  }, character(1))
  long <- do.call(rbind, lapply(names(fl), function(k) {
    data.frame(x = d$x, y = d$y, panel = strip[[k]],
               value = ifelse(fl[[k]] %in% TRUE, "flagged", "not flagged"))
  }))
  long$panel <- factor(long$panel, strip)
  long$value <- factor(long$value, c("not flagged", "flagged"))
  crd <- if (terra::is.lonlat(r)) ggplot2::coord_quickmap() else
    ggplot2::coord_equal()
  ggplot2::ggplot(long, ggplot2::aes(.data$x, .data$y,
                                     fill = .data$value)) +
    ggplot2::geom_raster() +
    ggplot2::facet_wrap(~panel) +
    ggplot2::scale_fill_manual(values = c("not flagged" = "#d9d9d9",
                                          flagged = "#b2182b"),
                               name = NULL) +
    crd +
    ggplot2::labs(x = NULL, y = NULL,
                  title = "Extrapolation flags of a projection",
                  subtitle = paste0(
                    "Cells flagged by each method (share in the panel ",
                    "title); ", max(nflag), " of ", length(fl),
                    " methods flag the most novel cells.")) +
    theme_enm(base_size, "#3a3a38", "#8a8a86")
}
