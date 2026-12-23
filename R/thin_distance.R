# Thinning by distance between records

#' Thin records so that no two are closer than a distance
#'
#' Spatial thinning in geographic space, the most widely used correction
#' for clustered records: records are removed until no two kept records
#' lie within `dist_km` of each other. As in spThin (Aiello-Lammens et al.
#' 2015), the record with the most neighbours within `dist_km` is removed
#' first (ties at random), which keeps more records than removing them in
#' random order. The solution depends on the random tie-breaks, so the
#' thinning is repeated `n_rep` times: the run that keeps the most records
#' is returned (as in spThin), and all runs are kept in `replicates`, so
#' that a model can be fitted to several and the spread of the predictions
#' compared, e.g. with [coordinate_spread()].
#'
#' **Status, assumptions and limits.** An established method
#' (Aiello-Lammens et al. 2015). Distances are great-circle (chord)
#' distances for longitude/latitude and Euclidean in projected
#' coordinates. Thinning by distance evens out records in geographic, not
#' environmental, space: it may remove the records of rare conditions and
#' of the limits of the niche (in the simulations of `validation/`, 7-25%
#' of the records holding the minimum or maximum of a variable), which
#' [thin_environment()] keeps by design. Whether thinning improves models
#' is debated (Ten Caten & Dallas 2023; Lamboley & Fourcade 2024), and no
#' distance is best in general.
#'
#' **What to vary.** `dist_km` (e.g. the grain of the predictors, and two to
#' five times it), compared with other designs in [bias_sensitivity()];
#' `n_rep` and the spread among `replicates`. [bias_sensitivity()] also
#' compares each distance with random removal of the same number of
#' records: a thinning that does not beat it has removed records without
#' adding information.
#'
#' @param points Records: a data.frame with coordinates, a CSV path, an `sf`
#'   object or a [terra::SpatVector]. Records without coordinates are left out,
#'   with a message. Results of a filter or thinning are taken as they are (see
#'   [step_results]).
#' @param dist_km Minimum distance (km) between kept records.
#' @param n_rep Number of thinning runs.
#' @param seed Seed for the tie-breaks (`NULL` for none).
#' @param coords,points_crs Coordinate columns and their CRS when `points`
#'   is a table.
#' @return An object of class `distance_thinning`: `data` (the records with
#'   a logical column `kept`, from the run that keeps the most),
#'   `replicates` (a list of the row numbers kept in each run), `summary`
#'   (records kept per run) and `settings`.
#' @seealso [thin_environment()], [thin_by_cell()], [bias_sensitivity()]
#' @references Aiello-Lammens, M.E., Boria, R.A., Radosavljevic, A.,
#'   Vilela, B., Anderson, R.P. (2015) spThin: an R package for spatial
#'   thinning of species occurrence records for use in ecological niche
#'   models. *Ecography* 38, 541-545. \doi{10.1111/ecog.01132}
#'
#'   Ten Caten, C., Dallas, T. (2023) Thinning occurrence points does not
#'   improve species distribution model performance. *Ecosphere* 14,
#'   e4703. \doi{10.1002/ecs2.4703}
#'
#'   Lamboley, Q., Fourcade, Y. (2024) No optimal spatial filtering distance
#'   for mitigating sampling bias in ecological niche models. *Journal of
#'   Biogeography* 51, 1783-1794. \doi{10.1111/jbi.14854}
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 150)
#' th <- thin_distance(sim$presence, dist_km = 20, n_rep = 5)
#' th
#' kept <- th$data[th$data$kept, ]
#' @export
thin_distance <- function(points, dist_km, n_rep = 10, seed = 1,
                          coords = NULL, points_crs = "EPSG:4326") {
  if (!is.numeric(dist_km) || length(dist_km) != 1 || !(dist_km > 0)) {
    stop("`dist_km` must be one positive number (km).", call. = FALSE)
  }
  n_rep <- max(1L, as.integer(n_rep))
  rp <- read_points(points, coords, points_crs)
  v <- rp$points
  df <- rp$data
  xy <- terra::crds(v)
  X <- if (terra::is.lonlat(v)) km_space(xy[, 1], xy[, 2]) else xy / 1000
  runs <- with_seed(seed, lapply(seq_len(n_rep), function(i) {
    sort(thin_dist_idx(X, dist_km))
  }))
  n_kept <- lengths(runs)
  best <- which.max(n_kept)
  if (is.null(rp$coords)) {
    # points given as a spatial object: keep where they are
    ll <- lonlat_of(v)
    df$lon <- ll[, 1]
    df$lat <- ll[, 2]
    rp$coords <- c("lon", "lat")
    rp$crs <- "EPSG:4326"
  }
  df$kept <- seq_len(nrow(df)) %in% runs[[best]]
  rownames(df) <- NULL
  structure(list(data = df, replicates = runs,
                 summary = data.frame(run = seq_len(n_rep), kept = n_kept),
                 settings = list(dist_km = dist_km, n_rep = n_rep,
                                 n_records = nrow(df), best = best,
                                 distinct = length(unique(runs)),
                                 coords = rp$coords, points_crs = rp$crs)),
            class = "distance_thinning")
}

# Distance thinning as in spThin (internal): while two records are closer
# than d, remove a record with the most neighbours within d (ties at
# random). Returns the indices of the kept records.
thin_dist_idx <- function(X, d) {
  n <- nrow(X)
  if (n < 2) return(seq_len(n))
  nb <- dbscan::frNN(X, eps = d)$id
  cnt <- lengths(nb)
  alive <- rep(TRUE, n)
  repeat {
    m <- max(cnt[alive])
    if (m == 0) break
    cand <- which(alive & cnt == m)
    cand <- cand[sample.int(length(cand))]
    for (i in cand) {
      # counts only fall, so a candidate still at m still has the most
      if (!alive[i] || cnt[i] != m) next
      alive[i] <- FALSE
      j <- nb[[i]]
      cnt[j] <- cnt[j] - 1L
      cnt[i] <- 0L
    }
  }
  which(alive)
}

#' @rdname kept
#' @export
kept.distance_thinning <- function(x) {
  d <- x$data[x$data$kept, , drop = FALSE]
  rownames(d) <- NULL
  d
}

#' @rdname kept
#' @export
removed.distance_thinning <- function(x) {
  d <- x$data[!x$data$kept, , drop = FALSE]
  rownames(d) <- NULL
  d
}

#' @export
print.distance_thinning <- function(x, ...) {
  s <- x$settings
  k <- x$summary$kept
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Thinning by distance: ", s$n_records, " records, ", s$dist_km,
      " km, ", s$n_rep, " run(s)\n\nIN SHORT\n", sep = "")
  say(paste0("Kept ", max(k), " of ", s$n_records, " records (",
             share_label(max(k) / s$n_records), ") so that no two are ",
             "closer than ", s$dist_km, " km."))
  if (s$n_rep > 1) {
    say(paste0("The ", s$n_rep, " runs kept ", min(k), " to ", max(k),
               " records and gave ", s$distinct, " different set(s) of ",
               "records; `replicates` holds them all, to fit a model to ",
               "several and compare the predictions."))
  }
  if (max(k) == s$n_records) {
    say("No two records were closer than the distance: nothing was removed.")
  }
  cat("\nThe record with the most neighbours within the distance is removed",
      "first, ties at\nrandom (Aiello-Lammens et al. 2015); the run that",
      "keeps the most records is\nreturned.\n")
  if (s$n_rep > 1) sensitivity_footer("which records survive thinning")
  invisible(x)
}

#' Weights for records inversely proportional to their local density
#'
#' The alternative to thinning that discards nothing: every record is kept
#' and weighted by the inverse of the number of records around it, so a
#' cluster of densely recorded records counts about as much as one record
#' would after thinning, while isolated records keep their full weight.
#' Most modelling software accepts case weights for presences (e.g. the
#' `weights` of a GLM, GAM or boosted tree); a weighted presence sample
#' corrects for uneven recording in the same direction as thinning or a
#' bunched background ([sample_background()] with `"thickening"`), which
#' is useful when a sample is too small to thin (Vollering et al. 2019).
#'
#' With `kernel = "uniform"` (default) the density of a record is the
#' number of records within `dist_km` (itself included), so a cluster of k
#' records within the distance shares a total weight of about 1, as
#' [thin_distance()] at the same distance would keep about one. With
#' `"gaussian"`, neighbours count by `exp(-d^2 / (2 dist_km^2))` (within
#' three times the distance). Weights are scaled to a mean of 1; the
#' effective sample size (Kish 1965), `sum(w)^2 / sum(w^2)`, says how many
#' equally weighted records they are worth.
#'
#' **Status, assumptions and limits.** A preENM helper: weighting by
#' inverse sampling density is a common idea, but there is no standard
#' implementation to follow, and whether reducing the influence of dense
#' records improves models is debated (Ten Caten & Dallas 2023). The
#' weights assume that local density reflects recording, not abundance or
#' habitat: a species that is truly aggregated loses weight in its
#' strongholds. They do not change the background; with a bias-corrected
#' background as well, the correction is applied twice.
#'
#' **What to vary.** `dist_km` (as for [thin_distance()]), `kernel`, and
#' compare models fitted with and without the weights.
#'
#' @inheritParams thin_distance
#' @param dist_km Distance (km) within which records count as neighbours
#'   (uniform kernel) or the bandwidth (Gaussian kernel).
#' @param kernel `"uniform"` or `"gaussian"`.
#' @return An object of class `record_weights`: `data` (the records with
#'   `density`, the number of records around each, and `weight`),
#'   `summary` (records, effective sample size, the range of the weights)
#'   and `settings`.
#' @seealso [thin_distance()], [thin_environment()], [sample_background()]
#' @references Kish, L. (1965) *Survey Sampling*. Wiley, New York.
#'
#'   Ten Caten, C., Dallas, T. (2023) Thinning occurrence points does not
#'   improve species distribution model performance. *Ecosphere* 14,
#'   e4703. \doi{10.1002/ecs2.4703}
#'
#'   Vollering, J., Halvorsen, R., Auestad, I., Rydgren, K. (2019) Bunching
#'   up the background betters bias in species distribution models.
#'   *Ecography* 42, 1717-1727. \doi{10.1111/ecog.04503}
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 150)
#' rw <- record_weights(sim$presence, dist_km = 20)
#' rw
#' head(rw$data$weight)
#' @export
record_weights <- function(points, dist_km, kernel = c("uniform", "gaussian"),
                           coords = NULL, points_crs = "EPSG:4326") {
  kernel <- match.arg(kernel)
  if (!is.numeric(dist_km) || length(dist_km) != 1 || !(dist_km > 0)) {
    stop("`dist_km` must be one positive number (km).", call. = FALSE)
  }
  rp <- read_points(points, coords, points_crs)
  v <- rp$points
  df <- rp$data
  xy <- terra::crds(v)
  X <- if (terra::is.lonlat(v)) km_space(xy[, 1], xy[, 2]) else xy / 1000
  if (kernel == "uniform") {
    dens <- 1 + lengths(dbscan::frNN(X, eps = dist_km)$id)
  } else {
    nb <- dbscan::frNN(X, eps = 3 * dist_km)
    dens <- 1 + vapply(nb$dist, function(d) {
      sum(exp(-d^2 / (2 * dist_km^2)))
    }, numeric(1))
  }
  w <- 1 / dens
  w <- w / mean(w)
  df$density <- dens
  df$weight <- w
  rownames(df) <- NULL
  ess <- sum(w)^2 / sum(w^2)
  structure(list(data = df,
                 summary = data.frame(records = nrow(df),
                                      effective_n = ess,
                                      sum_inverse_density = sum(1 / dens),
                                      min_weight = min(w),
                                      max_weight = max(w)),
                 settings = list(dist_km = dist_km, kernel = kernel)),
            class = "record_weights")
}

#' @export
print.record_weights <- function(x, ...) {
  s <- x$summary
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Record weights by inverse local density (", x$settings$kernel,
      " kernel, ", x$settings$dist_km, " km)\n\nIN SHORT\n", sep = "")
  say(paste0("All ", s$records, " records are kept; weighted, they are ",
             "worth about ", round(s$effective_n), " equally weighted ",
             "records (effective sample size)."))
  if (s$max_weight / s$min_weight < 1.5) {
    say(paste0("The weights hardly differ (", round(s$min_weight, 2), " to ",
               round(s$max_weight, 2), "): the records are about evenly ",
               "spread at this distance, and weighting changes little."))
  } else {
    say(paste0("Weights range from ", round(s$min_weight, 2), " (records in ",
               "dense clusters) to ", round(s$max_weight, 2), " (isolated ",
               "records); mean 1."))
  }
  if (x$settings$kernel == "uniform") {
    say(paste0("At this distance, thinning would keep about ",
               round(s$sum_inverse_density), " records; weighting keeps ",
               "all of them with the same total influence."))
  }
  cat("\nWeights are 1 / (records within the distance), scaled to a mean of",
      "1. Pass them\nas case weights of the presences in your modelling",
      "software.\n")
  invisible(x)
}
