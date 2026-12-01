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
#' `n_rep` and the spread among `replicates`.
#'
#' @param points Records: a data.frame with coordinates, an `sf` object or
#'   a [terra::SpatVector].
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
  v <- as_points(points, coords, points_crs)
  df <- if (is.data.frame(points) && !inherits(points, "sf")) {
    xy0 <- if (is.null(coords)) guess_coords(names(points)) else coords
    ok <- stats::complete.cases(as.numeric(points[[xy0[1]]]),
                                as.numeric(points[[xy0[2]]]))
    as.data.frame(points)[ok, , drop = FALSE]
  } else as.data.frame(v)
  xy <- terra::crds(v)
  X <- if (terra::is.lonlat(v)) km_space(xy[, 1], xy[, 2]) else xy / 1000
  runs <- with_seed(seed, lapply(seq_len(n_rep), function(i) {
    sort(thin_dist_idx(X, dist_km))
  }))
  n_kept <- lengths(runs)
  best <- which.max(n_kept)
  df$kept <- seq_len(nrow(df)) %in% runs[[best]]
  rownames(df) <- NULL
  structure(list(data = df, replicates = runs,
                 summary = data.frame(run = seq_len(n_rep), kept = n_kept),
                 settings = list(dist_km = dist_km, n_rep = n_rep,
                                 n_records = nrow(df), best = best,
                                 distinct = length(unique(runs)))),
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
  invisible(x)
}
