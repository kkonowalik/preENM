# Community (site x species) matrices for joint species distribution models --

#' Build a site-by-species matrix for joint models from occurrence records
#'
#' **In plain words.** A joint species distribution model (JSDM), such as
#' Hmsc, models several species at once and needs a table with one row per
#' site and one column per species: 1 where the species was found, 0 where
#' it was looked for and not found. Occurrence records from GBIF or
#' herbaria give the 1s, but not the 0s: a species missing from a cell may
#' be absent, or nobody looked for it. `community_matrix()` keeps only the
#' cells whose inventory looks complete, where a missing species is
#' probably absent, and builds the matrix from them. It can read and merge
#' several files at once, e.g. a few GBIF downloads. Use it before
#' [to_hmsc()].
#'
#' **What it does.**
#' 1. Reads and merges the records: one data.frame, or several files or
#'    tables (`records = c("download1.zip", "download2.zip")` or a list).
#'    GBIF downloads (`.zip`, or their tab-delimited table) are read with
#'    [read_gbif()], other files as CSV. Records found in more than one
#'    input are counted once (by `gbifID` when every input has it,
#'    otherwise by species, coordinates and date).
#' 2. Puts every record in a cell of `template` (the grid of the predictors:
#'    one cell, one site).
#' 3. Estimates the completeness of the inventory of each cell from the
#'    records of all species in it, or from a wider `reference` group
#'    (e.g. all trees or all vascular plants: a richer group shows better
#'    how well a cell was searched). The sampling unit is a visit, i.e. a
#'    distinct date (`date_col`); without dates, every record is one unit.
#'    * `"chao2"` (default): observed species / species estimated with the
#'      bias-corrected Chao2 estimator, `S_obs + (m - 1) / m * Q1 (Q1 - 1) /
#'      (2 (Q2 + 1))`, where `m` is the number of visits and `Q1`, `Q2` the
#'      species seen on one and on two visits (Chao 1987). This is the
#'      completeness of the bdvis package (Barve & Otegui 2016) used by
#'      Romera-Romera & Nieto-Lugilde (2025) and Romera-Romera et al.
#'      (2026).
#'    * `"slope"`: `1 - f1 / N`, one minus the final slope of the species
#'      accumulation curve over the `N` species-visits, `f1` of them of
#'      species seen once; the completeness of [record_ignorance()]
#'      (Tessarolo et al. 2021).
#'
#'    A cell needs `min_records` records and at least two visits to be
#'    judged; with one visit Chao2 has no information and would return 1,
#'    so such cells are left out (a preENM choice).
#' 4. Keeps the cells whose completeness reaches `threshold` and writes 1
#'    for every species of `species` recorded there, 0 for the others.
#'
#' **How complete is complete enough?** Romera-Romera & Nieto-Lugilde
#' (2025) degraded complete community data and fitted Hmsc: with half of
#' the presences missing, the models still estimated niches and
#' distributions well, but the matrix of residual co-occurrences between
#' species needed at least 75% of the presences. The printout grades the
#' chosen `threshold` against these two values, and `sensitivity` shows
#' how the number of sites and the presences of each species change with
#' the threshold.
#'
#' **Rare species.** Rare species may have few or no records in complete
#' cells. `keep_cells_with` keeps the cells of the species named, whatever
#' their completeness (as Romera-Romera et al. 2026 did for two rare
#' conifers). The 0s of the other species in those cells are then not
#' supported by a complete inventory; such sites are marked in
#' `sites$reason`.
#'
#' **Sites where all species are assumed absent.** `absence_sites` adds
#' sites (coordinates) where every species gets 0, e.g. points in
#' environments none of the species can live in, so that the model sees
#' those conditions. Because all species are absent there together, such
#' sites push the residual correlations between species towards positive
#' values (Romera-Romera et al. 2026 noted this for their pseudo-absences):
#' read the residual associations of a model with them with that in mind.
#'
#' **Status, assumptions and limits.** Adapted from Romera-Romera &
#' Nieto-Lugilde (2025) and Romera-Romera et al. (2026), with the Chao2
#' completeness of bdvis; the `"slope"` option, the two-visit rule, the
#' sensitivity table and the merging of files are preENM additions. A
#' complete inventory makes a 0 likely, not certain: detection differs
#' between species, and a cell can be completely searched for common
#' species while a cryptic one is missed. Completeness depends on the grain
#' (a larger cell gathers more records) and on the group used as
#' reference. The matrix describes the present-day sites; whether its
#' associations hold elsewhere or at other times is an assumption of the
#' model, not something the data can show.
#'
#' **What to vary.** `threshold` (see `sensitivity`), `completeness`,
#' `min_records`, the `reference` group and the grain of `template`.
#'
#' @param records Occurrence records of the species to model: a data.frame,
#'   `sf` or [terra::SpatVector]; a path to a GBIF download (`.zip` or its
#'   tab-delimited table) or a CSV; or several of these, as a character vector
#'   of paths or a list, which are merged. Results of a filter or thinning are
#'   taken as they are (see [step_results]).
#' @param template A [terra::SpatRaster] whose cells are the sites (e.g. one
#'   layer of the predictors). Only cell numbers are used, no values are
#'   read.
#' @param species Species to make columns of (default: every species in
#'   `records`). Records of other species still count for completeness.
#' @param reference Optional records of a wider group (same forms as
#'   `records`) used only to estimate completeness, together with
#'   `records`.
#' @param completeness `"chao2"` or `"slope"`.
#' @param threshold Lowest completeness of a cell to be a site.
#' @param min_records Fewest records in a cell for its completeness to be
#'   estimated (10 in bdvis).
#' @param keep_cells_with Species whose cells are kept whatever their
#'   completeness.
#' @param absence_sites Optional coordinates (data.frame, `sf` or
#'   [terra::SpatVector], in `points_crs`) of sites where every species is
#'   set to 0.
#' @param min_presences Species with fewer presences in the matrix are
#'   flagged (a preENM default, not from the literature).
#' @param species_col,date_col,coords Column names of the species, the date
#'   of the visit and the coordinates (default: detected, e.g. `species`,
#'   `eventDate`, `decimalLongitude`/`decimalLatitude`).
#' @param points_crs CRS of the coordinates of the records.
#' @return An object of class `community_matrix`:
#'   * `Y`: the matrix, sites x species (0/1), row names = site ids;
#'   * `sites`: one row per site: `site`, `cell`, `x`, `y` (cell centre or
#'     the given coordinates, in the CRS of `template`), `n_records`,
#'     `n_visits`, `n_species`, `completeness`, `reason` (`"complete"`,
#'     `"kept for <species>"` or `"assumed absent"`);
#'   * `cells`: completeness of every cell with records (also those not
#'     kept);
#'   * `species`: per species, `records`, `cells` (cells with records),
#'     `presences` (in the matrix), `retained` (presences / cells) and
#'     `prevalence`;
#'   * `sensitivity`: per threshold, the number of complete sites and the
#'     presences of the rarest species;
#'   * `inputs` (records per input and duplicates removed) and `settings`.
#'
#'   See [plot_community_matrix()], [write_community_matrix()] and
#'   [to_hmsc()].
#' @references Romera-Romera, D., Nieto-Lugilde, D. (2025) Should we exploit
#'   opportunistic databases with joint species distribution models?
#'   Artificial and real data suggest it depends on the sampling
#'   completeness. *Ecography* 2025, e07340. \doi{10.1111/ecog.07340}
#'
#'   Romera-Romera, D., Alba-Sanchez, F., Abel-Schaad, D., Svenning, J.-C.,
#'   Nieto-Lugilde, D. (2026) Accounting for co-occurrences improves
#'   projections of species dynamics from the LGM into the future.
#'   *Journal of Biogeography* 53, e70440. \doi{10.1111/jbi.70440}
#'
#'   Chao, A. (1987) Estimating the population size for capture-recapture
#'   data with unequal catchability. *Biometrics* 43, 783-791.
#'   \doi{10.2307/2531532}
#'
#'   Barve, V., Otegui, J. (2016) bdvis: visualizing biodiversity data in R.
#'   *Bioinformatics* 32, 3049-3050. \doi{10.1093/bioinformatics/btw333}
#'
#'   Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F., Hortal, J.
#'   (2021) Using maps of biogeographical ignorance to reveal the
#'   uncertainty in distributional data hidden in species distribution
#'   models. *Ecography* 44, 1743-1755. \doi{10.1111/ecog.05793}
#' @seealso [to_hmsc()], [record_ignorance()]
#' @export
#' @examples
#' # 12 species on a 10 x 10 grid; the west is rarely visited, and on each
#' # visit a species present in the cell is recorded with probability 0.4
#' set.seed(1)
#' r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 40,
#'                  ymax = 50, crs = "EPSG:4326")
#' xy <- terra::xyFromCell(r, 1:100)
#' sp <- paste0("sp_", letters[1:12])
#' present <- matrix(runif(1200) < rep(seq(0.9, 0.2, length.out = 12),
#'                                     each = 100), 100, 12,
#'                   dimnames = list(NULL, sp))
#' visits <- rpois(100, ifelse(xy[, 1] < 4, 2, 12))
#' rec <- do.call(rbind, lapply(which(visits > 0), function(k) {
#'   v <- rep(seq_len(visits[k]), each = 12)
#'   seen <- rep(present[k, ], visits[k]) & runif(length(v)) < 0.4
#'   data.frame(species = rep(sp, visits[k])[seen], lon = unname(xy[k, 1]),
#'              lat = unname(xy[k, 2]),
#'              eventDate = as.character(as.Date("2020-01-01") + v[seen]))
#' }))
#' cm <- community_matrix(rec, r, threshold = 0.75)
#' cm
#' head(cm$Y)
#' plot_community_matrix(cm)
#' plot_community_matrix(cm, type = "threshold")
#' # several sources at once, e.g. two GBIF downloads:
#' # community_matrix(c("0001234-zip.zip", "0005678-zip.zip"), r)
community_matrix <- function(records, template, species = NULL,
                             reference = NULL,
                             completeness = c("chao2", "slope"),
                             threshold = 0.75, min_records = 10,
                             keep_cells_with = NULL, absence_sites = NULL,
                             min_presences = 10, species_col = NULL,
                             date_col = NULL, coords = NULL,
                             points_crs = "EPSG:4326") {
  completeness <- match.arg(completeness)
  if (!is.numeric(threshold) || length(threshold) != 1 || threshold <= 0 ||
      threshold > 1) {
    stop("`threshold` must be one number in (0, 1].", call. = FALSE)
  }
  template <- as_grid(template)
  rec <- cm_merge(records, species_col, date_col, coords, points_crs,
                  template, "records")
  ref <- if (is.null(reference)) NULL else
    cm_merge(reference, species_col, date_col, coords, points_crs, template,
             "reference")
  if (is.null(species)) species <- sort(unique(rec$data$species))
  miss <- setdiff(species, rec$data$species)
  if (length(miss)) {
    stop("No records of: ", paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  bad_keep <- setdiff(keep_cells_with, species)
  if (length(bad_keep)) {
    stop("`keep_cells_with` names species not in `species`: ",
         paste(bad_keep, collapse = ", "), ".", call. = FALSE)
  }

  # completeness of every cell, from the records and the reference group
  pool <- rec$data
  if (!is.null(ref)) {
    # a record in both counts once
    pool <- rbind(pool, ref$data)
    pool <- pool[!duplicated(pool[c("species", "lon", "lat", "date")]), ,
                 drop = FALSE]
  }
  cells <- cm_completeness(pool, completeness, min_records)
  xy_c <- terra::xyFromCell(template, cells$cell)
  cells$x <- xy_c[, 1]
  cells$y <- xy_c[, 2]
  cells$complete <- !is.na(cells$completeness) &
    cells$completeness >= threshold - 1e-12

  # the sites: complete cells, cells kept for rare species, absence sites
  pres <- unique(rec$data[rec$data$species %in% species,
                          c("species", "cell")])
  site_cells <- cells$cell[cells$complete]
  reason <- rep("complete", length(site_cells))
  for (sp in keep_cells_with) {
    extra <- setdiff(pres$cell[pres$species == sp], site_cells)
    site_cells <- c(site_cells, extra)
    reason <- c(reason, rep(paste("kept for", sp), length(extra)))
  }
  sites <- data.frame(cell = site_cells, reason = reason,
                      stringsAsFactors = FALSE)
  m <- match(sites$cell, cells$cell)
  xy_s <- terra::xyFromCell(template, sites$cell)
  sites$x <- xy_s[, 1]
  sites$y <- xy_s[, 2]
  for (k in c("n_records", "n_visits", "n_species", "completeness")) {
    sites[[k]] <- cells[[k]][m]
  }
  n_cnt <- tabulate(match(pool$cell, sites$cell), nbins = nrow(sites))
  sites$n_records[is.na(m)] <- n_cnt[is.na(m)]
  Y <- matrix(0L, nrow(sites), length(species),
              dimnames = list(NULL, species))
  hit <- match(pres$cell, sites$cell)
  ok <- !is.na(hit)
  Y[cbind(hit[ok], match(pres$species[ok], species))] <- 1L
  if (!is.null(absence_sites)) {
    v <- as_points(absence_sites, coords, points_crs)
    if (!terra::same.crs(v, template)) v <- terra::project(v, template)
    axy <- terra::crds(v)
    ab <- data.frame(cell = terra::cellFromXY(template, axy),
                     reason = "assumed absent", x = axy[, 1], y = axy[, 2],
                     n_records = 0L, n_visits = 0L, n_species = 0L,
                     completeness = NA_real_, stringsAsFactors = FALSE)
    sites <- rbind(sites[names(ab)], ab)
    Y <- rbind(Y, matrix(0L, nrow(ab), length(species),
                         dimnames = list(NULL, species)))
  }
  sites <- sites[c("cell", "x", "y", "n_records", "n_visits", "n_species",
                   "completeness", "reason")]
  sites <- cbind(site = sprintf("site_%04d", seq_len(nrow(sites))), sites,
                 stringsAsFactors = FALSE)
  rownames(Y) <- sites$site
  rownames(sites) <- NULL

  # species summary
  n_cells <- vapply(species, function(sp) sum(pres$species == sp),
                    numeric(1))
  n_rec <- vapply(species, function(sp) sum(rec$data$species == sp),
                  numeric(1))
  sp_tab <- data.frame(species = species, records = as.integer(n_rec),
                       cells = as.integer(n_cells),
                       presences = as.integer(colSums(Y)),
                       stringsAsFactors = FALSE)
  sp_tab$retained <- ifelse(sp_tab$cells > 0, sp_tab$presences / sp_tab$cells,
                            NA_real_)
  sp_tab$prevalence <- if (nrow(Y)) sp_tab$presences / nrow(Y) else NA_real_
  rownames(sp_tab) <- NULL

  # how the matrix changes with the threshold
  ths <- sort(unique(c(seq(0.5, 0.95, by = 0.05), threshold)))
  sens <- do.call(rbind, lapply(ths, function(t) {
    cc <- cells$cell[!is.na(cells$completeness) &
                       cells$completeness >= t - 1e-12]
    pp <- vapply(species, function(sp) {
      sum(pres$cell[pres$species == sp] %in% cc)
    }, numeric(1))
    data.frame(threshold = t, sites = length(cc),
               rarest = species[which.min(pp)],
               rarest_presences = as.integer(min(pp)),
               species_below_min = as.integer(sum(pp < min_presences)))
  }))

  out <- list(Y = Y, sites = sites, cells = cells, species = sp_tab,
              sensitivity = sens,
              inputs = list(records = rec$summary,
                            reference = if (is.null(ref)) NULL else
                              ref$summary),
              settings = list(completeness = completeness,
                              threshold = threshold,
                              min_records = min_records,
                              keep_cells_with = keep_cells_with,
                              n_absence_sites = if (is.null(absence_sites))
                                0L else sum(sites$reason == "assumed absent"),
                              min_presences = min_presences,
                              reference = !is.null(ref),
                              dated = rec$dated,
                              crs = terra::crs(template),
                              lonlat = terra::is.lonlat(template),
                              res = terra::res(template)))
  class(out) <- "community_matrix"
  out
}

# Read one input of records (internal): a data.frame, sf, SpatVector, a
# result of a filter or thinning, or a file (GBIF download or CSV). Returns
# the table, its coordinate columns and their CRS.
cm_read_one <- function(x, coords, points_crs) {
  if (is.character(x) && length(x) == 1) x <- read_any_csv(x)
  if (!is.data.frame(x) && !inherits(x, c("SpatVector", record_results))) {
    stop("Records must be data.frames, sf, SpatVector or file paths.",
         call. = FALSE)
  }
  table_source(x, coords, points_crs)
}

# Read, standardise, merge and place records in cells (internal)
cm_merge <- function(x, species_col, date_col, coords, points_crs, template,
                     what) {
  xs <- if (is.character(x)) as.list(x) else if (is.data.frame(x) ||
    inherits(x, c("sf", "SpatVector", record_results))) list(x) else x
  if (!is.list(xs) || !length(xs)) stop("No `", what, "` given.",
                                        call. = FALSE)
  nm <- names(xs)
  if (is.null(nm)) nm <- rep("", length(xs))
  nm[!nzchar(nm)] <- vapply(which(!nzchar(nm)), function(i) {
    if (is.character(xs[[i]])) basename(xs[[i]]) else paste0("input_", i)
  }, character(1))
  parts <- list()
  summ <- list()
  dated <- TRUE
  all_ids <- TRUE
  for (i in seq_along(xs)) {
    src <- cm_read_one(xs[[i]], coords, points_crs)
    d <- src$data
    cols <- names(d)
    sc <- if (!is.null(species_col)) species_col else
      find_column(cols, c("species", "scientificName", "scientific_name",
                          "taxon", "acceptedScientificName"))
    if (is.na(sc) || !sc %in% cols) {
      stop(what, " ", nm[i], ": no species column; give `species_col`.",
           call. = FALSE)
    }
    xy <- src$coords
    if (!all(xy %in% cols)) {
      stop(what, " ", nm[i], ": coordinate columns not found.",
           call. = FALSE)
    }
    dc <- if (!is.null(date_col)) date_col else
      find_column(cols, c("eventDate", "date", "year"))
    id <- find_column(cols, "gbifID")
    lon <- as_number(d[[xy[1]]])
    lat <- as_number(d[[xy[2]]])
    sp <- trimws(as.character(d[[sc]]))
    ok <- !is.na(lon) & !is.na(lat) & !is.na(sp) & nzchar(sp)
    date <- if (is.na(dc) || !dc %in% cols) {
      dated <- FALSE
      rep(NA_character_, nrow(d))
    } else substr(as.character(d[[dc]]), 1, 10)
    if (is.na(id)) all_ids <- FALSE
    if (any(ok) && !identical(src$crs, points_crs)) {
      v <- terra::vect(cbind(lon[ok], lat[ok]), crs = src$crs)
      if (!terra::same.crs(v, points_crs)) v <- terra::project(v, points_crs)
      lon[ok] <- terra::crds(v)[, 1]
      lat[ok] <- terra::crds(v)[, 2]
    }
    parts[[i]] <- data.frame(
      species = sp[ok], lon = lon[ok], lat = lat[ok], date = date[ok],
      id = if (is.na(id)) rep(NA_character_, sum(ok)) else
        as.character(d[[id]][ok]),
      input = rep(nm[i], sum(ok)), stringsAsFactors = FALSE)
    summ[[i]] <- data.frame(input = nm[i], rows = nrow(d),
                            with_coordinates = sum(ok))
  }
  dat <- do.call(rbind, parts)
  key <- if (all_ids) dat$id else
    paste(dat$species, dat$lon, dat$lat, dat$date, sep = "\r")
  # only records repeated across inputs are duplicates; repeats within one
  # input (e.g. two specimens of one visit) are kept
  first_input <- tapply(dat$input, key, `[`, 1)
  dup <- duplicated(key) & dat$input != first_input[key]
  n_dup <- tapply(dup, factor(dat$input, levels = nm), sum)
  dat <- dat[!dup, , drop = FALSE]
  v <- terra::vect(cbind(dat$lon, dat$lat), crs = points_crs)
  if (!terra::same.crs(v, template)) v <- terra::project(v, template)
  dat$cell <- terra::cellFromXY(template, terra::crds(v))
  outside <- sum(is.na(dat$cell))
  dat <- dat[!is.na(dat$cell), , drop = FALSE]
  if (!nrow(dat)) stop("No ", what, " fall on `template`.", call. = FALSE)
  # the sampling unit: a visit (date) to a cell, or each record
  dat$unit <- if (all(is.na(dat$date))) paste0("r", seq_len(nrow(dat))) else
    ifelse(is.na(dat$date), paste0("r", seq_len(nrow(dat))), dat$date)
  s <- do.call(rbind, summ)
  s$duplicates_removed <- as.integer(n_dup)
  list(data = dat, summary = s, dated = dated && !all(is.na(dat$date)),
       outside = outside)
}

# Completeness of the inventory of every cell (internal)
cm_completeness <- function(d, method, min_records) {
  inc <- unique(d[c("cell", "species", "unit")])
  cells <- sort(unique(d$cell))
  n_rec <- tabulate(match(d$cell, cells), nbins = length(cells))
  res <- lapply(split(inc, factor(inc$cell, levels = cells)), function(z) {
    m <- length(unique(z$unit))
    freq <- table(z$species)
    s_obs <- length(freq)
    q1 <- sum(freq == 1)
    q2 <- sum(freq == 2)
    c(m, s_obs, q1, q2, nrow(z))
  })
  mat <- do.call(rbind, res)
  out <- data.frame(cell = cells, n_records = n_rec,
                    n_visits = as.integer(mat[, 1]),
                    n_species = as.integer(mat[, 2]),
                    q1 = as.integer(mat[, 3]), q2 = as.integer(mat[, 4]))
  m <- mat[, 1]
  if (method == "chao2") {
    s_est <- mat[, 2] + ((m - 1) / m) * mat[, 3] * (mat[, 3] - 1) /
      (2 * (mat[, 4] + 1))
    comp <- mat[, 2] / s_est
  } else {
    comp <- 1 - mat[, 3] / mat[, 5]
  }
  judged <- n_rec >= min_records & m >= 2
  out$completeness <- ifelse(judged, comp, NA_real_)
  rownames(out) <- NULL
  out
}

#' @export
print.community_matrix <- function(x, digits = 2, ...) {
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  pct <- function(v) paste0(round(100 * v), "%")
  cl <- x$cells
  judged <- sum(!is.na(cl$completeness))
  n_comp <- sum(cl$complete)
  Y <- x$Y
  cat("Community matrix: ", nrow(Y), " sites x ", ncol(Y), " species ",
      "(completeness ", s$completeness, ", threshold ", s$threshold,
      ")\n\nIN SHORT\n", sep = "")
  say(paste0(nrow(cl), " cells hold records; ", judged, " have enough ",
             "records and visits to judge their inventory (at least ",
             s$min_records, " records and 2 visits), and ", n_comp,
             if (judged) paste0(" (", pct(n_comp / judged), ")") else "",
             " of these are at least ", pct(s$threshold), " complete."))
  extra <- sum(grepl("^kept for", x$sites$reason))
  say(paste0("The matrix has ", nrow(Y), " sites: ", n_comp, " complete",
             if (extra) paste0(", ", extra, " kept for rare species"),
             if (s$n_absence_sites) paste0(", ", s$n_absence_sites,
                                           " where all species are assumed ",
                                           "absent"), "."))
  if (!nrow(Y)) {
    say(paste0("The matrix is empty, so there is nothing to model. Use a ",
               "coarser grid, a lower `threshold` or fewer `min_records`; ",
               "x$sensitivity shows how many sites other thresholds keep."))
  } else if (s$threshold >= 0.75) {
    say(paste0("At this completeness Hmsc recovered niches, distributions ",
               "and residual co-occurrences in the tests of Romera-Romera ",
               "& Nieto-Lugilde (2025), which needed at least 50% for the ",
               "first two and 75% for co-occurrences."))
  } else if (s$threshold >= 0.5) {
    say(paste0("Enough for niches and distributions but below the 75% ",
               "that residual co-occurrences needed in the tests of ",
               "Romera-Romera & Nieto-Lugilde (2025): do not read the ",
               "associations between species from this matrix."))
  } else {
    say(paste0("Warning: below the 50% at which Hmsc still recovered ",
               "niches and distributions in the tests of Romera-Romera & ",
               "Nieto-Lugilde (2025); many 0s may be species that were ",
               "missed."))
  }
  sp <- x$species
  low <- sp[nrow(Y) > 0 & sp$presences < s$min_presences, , drop = FALSE]
  if (nrow(low)) {
    say(paste0("Warning: fewer than ", s$min_presences, " presences in ",
               "the matrix for ", paste0(low$species, " (", low$presences,
                                          ")", collapse = ", "),
               ". Their estimates rest on few sites; consider ",
               "`keep_cells_with`, a lower threshold or leaving them out."))
  }
  if (extra) {
    say(paste0("Warning: in the ", extra, " sites kept for rare species ",
               "the 0s of the other species are not backed by a complete ",
               "inventory (sites$reason)."))
  }
  if (s$n_absence_sites) {
    say(paste0("Warning: sites where all species are absent together push ",
               "the residual correlations between species towards ",
               "positive values; read the associations with that in mind."))
  }
  if (!s$dated) {
    say(paste0("No dates: every record counts as one visit, which ",
               "overstates the number of visits where several records ",
               "come from one."))
  }
  rr <- x$inputs$records
  if (nrow(rr) > 1) {
    say(paste0(nrow(rr), " inputs merged; ", sum(rr$duplicates_removed),
               " duplicate record(s) counted once."))
  }
  cat("\n")
  show <- sp
  show$retained <- round(show$retained, digits)
  show$prevalence <- round(show$prevalence, digits)
  print(show, row.names = FALSE)
  cat("", strwrap(paste0(
    "completeness = observed / estimated species of a cell (",
    if (s$completeness == "chao2") "bias-corrected Chao2 over visits, as in bdvis"
    else "1 - share of species-visits by species seen once",
    "); records = records of the species; cells = cells with records; ",
    "presences = 1s in the matrix; retained = presences / cells; ",
    "prevalence = presences / sites. The 50% and 75% limits are from ",
    "Romera-Romera & Nieto-Lugilde (2025); min_presences = ",
    s$min_presences, " and the two-visit rule are preENM defaults, not ",
    "from the literature. x$sensitivity shows the matrix at other ",
    "thresholds."), width = 76), sep = "\n")
  invisible(x)
}

#' Plot the completeness of the cells and the matrix it gives
#'
#' `type = "map"`: the completeness of every cell that can be judged, with
#' the cells kept as sites outlined. `type = "threshold"`: how the number of
#' sites and the presences of the rarest species change with the
#' completeness threshold, with the 50% and 75% of Romera-Romera &
#' Nieto-Lugilde (2025) marked.
#'
#' @param x A `community_matrix` from [community_matrix()].
#' @param type `"map"` or `"threshold"`.
#' @param base_size Base font size.
#' @param file Optional file name(s) to save the figure; the format follows
#'   the extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels.
#' @return A ggplot object (invisibly the saved file names when `file` is
#'   given).
#' @references Romera-Romera, D., Nieto-Lugilde, D. (2025) Should we exploit
#'   opportunistic databases with joint species distribution models?
#'   Artificial and real data suggest it depends on the sampling
#'   completeness. *Ecography* 2025, e07340. \doi{10.1111/ecog.07340}
#' @export
#' @examples
#' # see ?community_matrix
plot_community_matrix <- function(x, type = c("map", "threshold"),
                                  base_size = 11, file = NULL, width = 2400,
                                  height = 1700) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "community_matrix")) {
    stop("`x` must come from community_matrix().", call. = FALSE)
  }
  type <- match.arg(type)
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  s <- x$settings
  if (type == "map") {
    all_c <- x$cells
    cl <- all_c[!is.na(all_c$completeness), , drop = FALSE]
    nj <- all_c[is.na(all_c$completeness), , drop = FALSE]
    site <- x$sites[x$sites$reason != "assumed absent", , drop = FALSE]
    n_all <- nrow(all_c)
    share <- function(k) {
      z <- 100 * k / n_all
      formatC(z, digits = if (z > 0 && z < 1) 1 else 0, format = "f")
    }
    lab_kept <- paste0("Sites of the matrix (", nrow(site), " cells)")
    lab_nj <- paste0("Too few records or visits to judge (", nrow(nj),
                     " cells, ", share(nrow(nj)), "%)")
    p <- ggplot2::ggplot(cl, ggplot2::aes(.data$x, .data$y))
    if (nrow(nj)) {
      p <- p + ggplot2::geom_tile(data = nj, ggplot2::aes(colour = lab_nj),
                                  fill = "#d9d9d9", width = s$res[1],
                                  height = s$res[2], linewidth = 0)
    }
    p <- p +
      ggplot2::geom_tile(ggplot2::aes(fill = .data$completeness),
                         width = s$res[1], height = s$res[2]) +
      ggplot2::geom_tile(data = site, ggplot2::aes(colour = lab_kept),
                         fill = NA, width = s$res[1], height = s$res[2],
                         linewidth = 0.35) +
      ggplot2::scale_fill_distiller(palette = "YlGnBu", direction = 1,
                                    limits = c(min(0, min(cl$completeness)),
                                               1),
                                    name = paste0("Completeness\n(",
                                                  nrow(cl), " cells judged,\n",
                                                  share(nrow(cl)), "%)")) +
      ggplot2::scale_colour_manual(
        values = stats::setNames(c("#cb181d", "#bdbdbd"),
                                 c(lab_kept, lab_nj)),
        breaks = c(lab_kept, if (nrow(nj)) lab_nj), name = NULL,
        guide = ggplot2::guide_legend(override.aes = list(
          fill = c(NA, if (nrow(nj)) "#d9d9d9"),
          linewidth = c(0.6, if (nrow(nj)) 0)), ncol = 1)) +
      border_layer(c(range(all_c$x), range(all_c$y)) +
                     c(-1, 1, -1, 1) * rep(s$res / 2, each = 2), s$crs) +
      (if (isTRUE(s$lonlat)) ggplot2::coord_quickmap() else
        ggplot2::coord_equal()) +
      ggplot2::labs(x = NULL, y = NULL,
                    title = "Completeness of the inventory per cell",
                    subtitle = paste0(n_all, " cells with records; judged ",
                                      "with at least ", s$min_records,
                                      " records and 2 visits;\nthreshold ",
                                      s$threshold)) +
      theme_enm(base_size, ink, muted) +
      ggplot2::theme(legend.position = "bottom")
    return(p)
  }
  sv <- x$sensitivity
  lv <- c("Sites (complete cells)", "Presences of the rarest species")
  d <- rbind(data.frame(threshold = sv$threshold, value = sv$sites,
                        what = lv[1]),
             data.frame(threshold = sv$threshold,
                        value = sv$rarest_presences, what = lv[2]))
  d$what <- factor(d$what, lv)
  ggplot2::ggplot(d, ggplot2::aes(.data$threshold, .data$value)) +
    ggplot2::annotate("rect", xmin = 0.5, xmax = 0.75, ymin = -Inf,
                      ymax = Inf, fill = "#fee391", alpha = 0.35) +
    ggplot2::annotate("rect", xmin = 0.75, xmax = 1, ymin = -Inf,
                      ymax = Inf, fill = "#a1d99b", alpha = 0.35) +
    ggplot2::geom_vline(xintercept = s$threshold, colour = "#252525",
                        linetype = "dashed") +
    ggplot2::geom_line(colour = "#2171b5", linewidth = 0.8) +
    ggplot2::geom_point(colour = "#2171b5", size = 1.8) +
    ggplot2::facet_wrap(~what, scales = "free_y") +
    ggplot2::scale_y_continuous(breaks = function(l) {
      b <- unique(round(pretty(l)))
      b[b >= l[1] & b <= l[2]]
    }) +
    ggplot2::labs(x = "Completeness threshold", y = NULL,
                  title = "The matrix at other completeness thresholds",
                  subtitle = paste0(
                    "Yellow: 50-75%, green: 75-100% (limits of ",
                    "Romera-Romera & Nieto-Lugilde 2025);\ndashed: the ",
                    "threshold used (", s$threshold, ")")) +
    theme_enm(base_size, ink, muted)
}

#' Write a community matrix to CSV files
#'
#' Writes the matrix (sites x species, with the site ids), the sites (with
#' their coordinates, completeness and why they were kept), the species
#' summary and the completeness of every cell.
#'
#' @param x A `community_matrix` from [community_matrix()].
#' @param dir Output folder (created if needed).
#' @param prefix File name prefix.
#' @return The paths of the written files, invisibly.
#' @export
#' @examples
#' # see ?community_matrix
write_community_matrix <- function(x, dir, prefix = "community") {
  if (!inherits(x, "community_matrix")) {
    stop("`x` must come from community_matrix().", call. = FALSE)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  f <- file.path(dir, paste0(prefix, c("_matrix.csv", "_sites.csv",
                                       "_species.csv", "_cells.csv")))
  utils::write.csv(data.frame(site = rownames(x$Y), x$Y, check.names = FALSE),
                   f[1], row.names = FALSE)
  utils::write.csv(x$sites, f[2], row.names = FALSE)
  utils::write.csv(x$species, f[3], row.names = FALSE)
  utils::write.csv(x$cells, f[4], row.names = FALSE)
  invisible(f)
}
