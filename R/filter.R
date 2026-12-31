# Rule-based filtering of occurrence records ------------------------------------

#' Filter occurrence records with transparent, ordered rules
#'
#' Removes records that are unsuitable for niche modelling: cultivated
#' plants, rounded or default coordinates, atlas-grid cell centres, points in
#' towns, car parks or the sea, records far outside the known range and
#' climatic or geographic outliers. It is designed especially for **GBIF
#' downloads** (it uses GBIF columns such as `issue`, `basisOfRecord`,
#' `datasetKey` and `coordinateUncertaintyInMeters`), but works on any table
#' with coordinates: tests whose columns are missing are skipped.
#'
#' Every test can be switched on or off and every threshold changed (see
#' [filter_settings()]). Nothing is removed silently: each record keeps the
#' **first** test it failed in the `reason` column, and is kept only if it
#' passes every active test. Tests that need a layer (range polygon,
#' shoreline, climate, land cover) run only when the layer is supplied through
#' [filter_layers()].
#'
#' @section Tests, in the order they run:
#' **Names** (need the columns added by [match_names()]; skipped otherwise)
#' * `name_unmatched`: the name does not resolve to the backbone, or only
#'   to a rank above the genus (optionally also fuzzy matches and low match
#'   confidence: reasons `fuzzy_name`, `low_name_confidence`).
#' * `name_synonym_conflict`: the record resolves to an accepted name other
#'   than `target_taxon` (e.g. a synonym that now belongs to another
#'   species), or is a hybrid name (`hybrid_name`).
#' * `rank_conflict`: identified only to a rank coarser than `target_rank`
#'   (e.g. the genus), or to an infraspecific taxon out of scope
#'   (`infraspecific_excluded`), or, with `aggregates_in_scope = FALSE`, an
#'   aggregate (`aggregate_name`).
#'
#' **Records and metadata**
#' * `invalid_coordinates` (always): missing or impossible coordinates.
#' * `absence_record` (always): the species was looked for and not found
#'   (`occurrenceStatus` `ABSENT`, or `NOT_DETECTED` in GBIF downloads since
#'   November 2026) in presence-only data. The absences of surveys (see
#'   `data_type` in [merge_occurrences()]) stay.
#' * `duplicate`: same species at the same location (rounded to
#'   `dedup_digits` decimals).
#' * `grid_cell_centre`: coordinate uncertainty equal to half the diagonal of
#'   an atlas grid square (e.g. 707.1 m for 1 km squares, as in BSBI monads):
#'   the point is a cell centre, not a locality.
#' * `gbif_issue`, `basis_of_record`, `establishment_means`: GBIF flags,
#'   living or fossil specimens, cultivated or introduced plants.
#' * `coord_uncertainty`: uncertainty above `max_coord_unc_m` (and, with
#'   `drop_na_uncertainty`, records without one: `no_coord_uncertainty`).
#' * `coarse_decimals`: both coordinates written with few decimals.
#' * `garden_text`, `settlement_text`: gardens, car parks, campsites, etc.
#'   mentioned in locality, habitat or remarks.
#' * `locality_is_country`: the locality is only a country name (a default
#'   position). Needs the `countrycode` package.
#' * `too_old`: before `min_year`.
#' * `manual_exclude`, `excluded_dataset`: your own lists.
#'
#' **Gridded datasets** (computed per GBIF `datasetKey`, before duplicates
#' are removed, because repeated coordinates are the signal)
#' * `grid_uncertainty_block`, `lattice_dataset`, `stacked_dataset`: atlas or
#'   grid data recognised from a block of identical large uncertainties, a
#'   regular mesh of coordinates, or many records stacked on few locations.
#'   A mesh is recognised in longitude and latitude and, from the constant
#'   distance between neighbouring places, in any projection. This finds
#'   portals that move sensitive records to the centres of a coarse grid but
#'   still state a small uncertainty.
#'
#' **CoordinateCleaner** (needs the `CoordinateCleaner` package; please cite
#' Zizka et al. 2019)
#' * `country_mismatch`: outside the stated country, with a tolerance buffer
#'   (`CoordinateCleaner::cc_coun()` against Natural Earth `iso_a3_eh`).
#' * `coordinatecleaner`: `CoordinateCleaner::clean_coordinates()` with the
#'   tests in `cc_tests` (country centroids, identical lon/lat, GBIF
#'   headquarters, institutions, zeros, urban areas).
#'
#' **Layers**
#' * `outside_range`: farther than `range_buffer_km` from the range polygon.
#' * `at_sea`: farther from land than allowed by the coordinate uncertainty,
#'   measured to detailed land polygons; with only a water raster, the coarse
#'   fallback reason is `on_water`.
#' * `no_climate_data`: no value in the climate raster.
#' * `built_up`, `cropland`, `ghs_dense`, `ghs_building_nearby`: settlements
#'   and fields.
#'
#' **Isolation and climate** (run last, on records that passed everything
#' else; records inside the range polygon are exempt from the isolation tests
#' when `protect_in_range = TRUE`)
#' * `isolated_climate_outlier`: beyond `isolation_climate` and with fewer
#'   than `min_support` other records within `support_radius_km`.
#' * `small_isolated_cluster`: clusters of fewer than `min_cluster_n`
#'   records (chained closer than `cluster_eps_km`).
#' * `climate_limit`: beyond the hard `climate_limit`.
#' * `climate_soft_limit`: beyond `climate_soft_limit` with no cell within
#'   `refuge_limit` in `refuge_radius_km` (e.g. a warm valley floor is kept
#'   when cold mountains are nearby; a lowland park is not).
#'
#' **Absences.** With a `response` column (from [merge_occurrences()]),
#' records with response 0 (survey sites where the species was not found)
#' are exempt from the tests that judge whether a presence is plausible
#' (`outside_range`, the isolation and the climate tests), and do not
#' count as support or cluster members for presences; a presence and an
#' absence at the same place are not duplicates.
#'
#' Finally, records in `keep_ids` are kept whatever they failed (the reason is
#' moved to `reason_overridden`).
#'
#' **Status and limits.** The individual tests follow the literature and
#' CoordinateCleaner (Zizka et al. 2019); their combination, their order and
#' the tests for atlas-grid data are preENM's. Each test trusts its column:
#' a missing or wrong `coordinateUncertaintyInMeters`, `basisOfRecord` or
#' `issue` lets errors through, and thresholds tuned for one region or group
#' can remove good records elsewhere, e.g. distance-to-range tests for a
#' species that is expanding. **What to vary.** The thresholds of the tests
#' that remove most records: [filter_sensitivity()] shows how many records
#' each value would remove; report the settings used.
#'
#' A strict limit on the coordinate uncertainty costs records, and records with
#' a moderate error can be worth more than a smaller sample (Moudry et al.
#' 2026 and the studies they cite). How much error is tolerable depends on how
#' fast the predictors change within that distance and on the error of the
#' predictors themselves: [uncertainty_environment()] compares the three, and
#' [jitter_uncertainty()] shows what the error does to the models. This is no
#' licence for inaccurate data; keep the error as low as the sample allows.
#'
#' @param x Occurrence records: a data.frame (e.g. from [read_gbif()] or
#'   [merge_occurrences()]), a path to a GBIF download or a CSV file, points as
#'   `sf` or [terra::SpatVector], or the result of a thinning function (see
#'   [step_results]).
#' @param settings A [filter_settings()] object (default: the strict
#'   preset), or a list of them named by data type (the `data_type` column
#'   of [merge_occurrences()]), e.g. `list(presence_only =
#'   filter_settings("strict"), presence_absence =
#'   filter_settings("lenient", drop_tests = "coarse_decimals"))`; an
#'   element `default` applies to the types not named. Each data type is
#'   then filtered on its own: a structured survey need not pass the
#'   coordinate-precision tests of a herbarium record.
#' @param layers A [filter_layers()] object with the optional spatial layers.
#' @param exclude_ids,keep_ids Record IDs (values of the `id` column, GBIF
#'   `gbifID`) to remove or to keep regardless of any test.
#' @param exclude_datasets GBIF `datasetKey` values to remove.
#' @param exclude_label_regex Regular expression on the dataset label
#'   (institution code or `occurrenceID` prefix), e.g. `"SIVIM|INFOFLORA"`.
#' @param cols Named character vector to override the column names, e.g.
#'   `c(lon = "x", lat = "y", uncertainty = "unc_m")`. Roles and their GBIF
#'   defaults: `id` (gbifID), `dataset` (datasetKey), `occurrence_id`,
#'   `institution` (institutionCode), `issue`, `basis` (basisOfRecord),
#'   `establishment` (establishmentMeans), `country` (countryCode, ISO2),
#'   `uncertainty` (coordinateUncertaintyInMeters), `year`, `locality`,
#'   `habitat`, `remarks` (occurrenceRemarks), `species`, `lon`
#'   (decimalLongitude), `lat` (decimalLatitude). Matching is
#'   case-insensitive.
#' @param verbose Print progress and the number of records each test removes.
#' @return An object of class `occ_filter`: a list with `data` (all records,
#'   with `reason` = `NA` for kept records and diagnostic columns such as
#'   `climate`, `built_pct`, `dist_land_m`), `log` (records removed per test,
#'   and skipped tests with the reason), `datasets` (one row per dataset with
#'   the gridded-data diagnostics) and `settings`. Use [kept()], [removed()],
#'   [filter_report()], [filter_sensitivity()] and [write_filter_results()].
#' @references Zizka, A. et al. (2019) CoordinateCleaner: standardized
#'   cleaning of occurrence records from biological collection databases.
#'   *Methods in Ecology and Evolution* 10, 744-751.
#'   \doi{10.1111/2041-210X.13152}
#'
#'   Moudry, V., Martini, M., Di Musciano, M., et al. (2026) The cumulative
#'   effect of errors in environmental and species occurrence data on
#'   ecological niche models: not all errors are additive. *Biodiversity
#'   Informatics* 20, 236-253. \doi{10.17161/bi.v20i1.25139}
#' @export
#' @examples
#' occ <- data.frame(
#'   gbifID = as.character(1:6), species = "Dryas octopetala",
#'   decimalLongitude = c("10.12345", "10.12345", "11.2", "12.54321",
#'                        "13.11111", "14.22222"),
#'   decimalLatitude = c("46.12345", "46.12345", "47.1", "46.54321",
#'                       "47.11111", "46.33333"),
#'   coordinateUncertaintyInMeters = c("30", "30", "50", "707.1", "5000", NA),
#'   basisOfRecord = c(rep("HUMAN_OBSERVATION", 5), "LIVING_SPECIMEN"))
#' # (the default CoordinateCleaner tests include "urban", which downloads
#' #  Natural Earth urban areas; here only offline tests are used)
#' st <- filter_settings("strict", cc_tests = c("centroids", "equal", "zeros"))
#' res <- filter_occurrences(occ, st)
#' res
#' kept(res)
filter_occurrences <- function(x, settings = filter_settings(),
                               layers = filter_layers(),
                               exclude_ids = NULL, keep_ids = NULL,
                               exclude_datasets = NULL,
                               exclude_label_regex = NULL,
                               cols = NULL, verbose = TRUE) {
  if (!inherits(settings, "filter_settings") && is.list(settings) &&
      length(settings) && !is.null(names(settings)) &&
      all(vapply(settings, inherits, logical(1), "filter_settings"))) {
    return(filter_by_type(x, settings, layers, exclude_ids, keep_ids,
                          exclude_datasets, exclude_label_regex, cols,
                          verbose))
  }
  if (!inherits(settings, "filter_settings")) {
    stop("`settings` must come from filter_settings(), or be a list of ",
         "them named by data type.", call. = FALSE)
  }
  if (!inherits(layers, "filter_layers")) {
    stop("`layers` must come from filter_layers().", call. = FALSE)
  }
  src <- filter_source(x, cols)
  x <- src$data
  cols <- src$cols
  st <- settings
  cn <- resolve_columns(x, cols)
  if (is.na(cn[["lon"]]) || is.na(cn[["lat"]])) {
    stop("Longitude/latitude columns not found. Give them with ",
         "`cols = c(lon = \"...\", lat = \"...\")`.", call. = FALSE)
  }
  n <- nrow(x)
  say <- function(...) if (verbose) message(...)
  get_chr <- function(role) {
    if (is.na(cn[[role]])) NULL else as.character(x[[cn[[role]]]])
  }

  # --- bookkeeping ----------------------------------------------------------
  reason <- rep(NA_character_, n)
  # absences (response 0, e.g. survey sites where the species was not
  # found) are exempt from the tests that judge whether a presence is
  # ecologically plausible
  resp <- if ("response" %in% names(x)) {
    suppressWarnings(as.numeric(x$response))
  } else rep(NA_real_, n)
  absent <- !is.na(resp) & resp == 0
  # among presence-only records an absence is removed; the absences of surveys
  # are data
  no_find <- if ("data_type" %in% names(x)) {
    absent & x$data_type %in% "presence_only"
  } else if (!"response" %in% names(x) &&
             !is.na(k <- find_column(names(x), "occurrenceStatus"))) {
    status_to01(x[[k]]) %in% 0
  } else rep(FALSE, n)
  presence_tests <- c("outside_range", "isolated_climate_outlier",
                      "small_isolated_cluster", "climate_limit",
                      "climate_soft_limit")
  log <- list()
  add_log <- function(test, rsn, k, status, note = "") {
    log[[length(log) + 1]] <<- data.frame(test = test, reason = rsn,
                                          removed = k, status = status,
                                          note = note,
                                          stringsAsFactors = FALSE)
  }
  flag <- function(bad, rsn, test = rsn) {
    bad <- !is.na(bad) & bad
    if (test %in% presence_tests) bad <- bad & !absent
    new <- is.na(reason) & bad
    reason[new] <<- rsn
    add_log(test, rsn, sum(new), "run")
    say(sprintf("  %-26s removed: %7d", rsn, sum(new)))
  }
  skip <- function(test, note) {
    if (test %in% st$tests) {
      add_log(test, test, NA_integer_, "skipped", note)
      say(sprintf("  %-26s skipped: %s", test, note))
    }
  }
  on <- function(test) test %in% st$tests
  alive <- function() is.na(reason)

  # --- coordinates, uncertainty, decimals ------------------------------------
  # (a decimal comma is read as a decimal point)
  lon_txt <- sub(",", ".", trimws(get_chr("lon")), fixed = TRUE)
  lat_txt <- sub(",", ".", trimws(get_chr("lat")), fixed = TRUE)
  lon <- as_number(lon_txt)
  lat <- as_number(lat_txt)
  valid <- !is.na(lon) & !is.na(lat) & abs(lon) <= 180 & abs(lat) <= 90
  unc_chr <- get_chr("uncertainty")
  unc <- if (is.null(unc_chr)) rep(NA_real_, n) else
    as_number(unc_chr)
  n_dec <- function(t) {
    t[is.na(t)] <- ""
    ifelse(grepl("\\.", t), nchar(sub("^[^.]*\\.", "", t)), 0L)
  }
  # decimals as written: numbers have lost the zeros at their end, which GBIF's
  # own columns, kept beside `lon` and `lat` in merged records, still have
  as_written <- function(txt, v, nm) {
    k <- find_column(names(x), nm)
    if (is.na(k)) return(txt)
    t <- sub(",", ".", trimws(as.character(x[[k]])), fixed = TRUE)
    ifelse((as_number(t) == v) %in% TRUE, t, txt)
  }
  out <- x
  out$lat_decimals <- n_dec(as_written(lat_txt, lat, "decimalLatitude"))
  out$lon_decimals <- n_dec(as_written(lon_txt, lon, "decimalLongitude"))

  say("Filtering ", n, " records (preset: ", st$preset, ")")
  flag(!valid, "invalid_coordinates")
  if (any(no_find)) flag(no_find, "absence_record")

  # --- dataset diagnostics (before duplicates are removed) -------------------
  digits <- if (is.na(st$dedup_digits)) 4 else st$dedup_digits
  lat_r <- round(lat, digits)
  lon_r <- round(lon, digits)
  ds <- get_chr("dataset")
  ds_stats <- NULL
  if (!is.null(ds)) {
    inst <- get_chr("institution")
    occid <- get_chr("occurrence_id")
    lab <- if (!is.null(inst)) inst else rep(NA_character_, n)
    if (!is.null(occid)) {
      lab <- ifelse(is.na(lab), sub("[-:_/ ]*[0-9].*$", "", occid), lab)
    }
    out$dataset_label <- substr(lab, 1, 40)
    unc_key <- ifelse(is.na(unc), "NA", format(unc, scientific = FALSE))
    ds_key <- ifelse(is.na(ds), "NA", ds)
    out$block_n <- group_size(ds_key, unc_key)
    basis <- get_chr("basis")
    if (any(valid)) {
      ds_stats <- dataset_diagnostics(
        ds_key[valid], out$dataset_label[valid], lat_r[valid], lon_r[valid],
        unc[valid], if (is.null(basis)) NULL else basis[valid], st,
        lat = lat[valid], lon = lon[valid])
    }
    out$lattice_dataset <- ds_stats$lattice[match(ds_key, ds_stats$dataset)]
    out$stacked_dataset <- ds_stats$stacked[match(ds_key, ds_stats$dataset)]
  }

  # --- 0. names (columns from match_names()) ---------------------------------
  name_tests <- c("name_unmatched", "name_synonym_conflict", "rank_conflict")
  if (any(name_tests %in% st$tests)) {
    if (!"name_match_type" %in% names(x)) {
      for (tt in name_tests) skip(tt, "no name columns: run match_names()")
    } else {
      name_filter(x, st, on, flag, skip)
    }
  }

  # --- 1. duplicates ----------------------------------------------------------
  if (on("duplicate")) {
    if (is.na(st$dedup_digits)) {
      skip("duplicate", "dedup_digits is NA")
    } else {
      sp <- get_chr("species")
      key <- paste(if (is.null(sp)) "" else sp, lat_r, lon_r, resp)
      dup <- rep(FALSE, n)
      dup[valid] <- duplicated(key[valid])
      flag(dup, "duplicate")
    }
  }

  # --- 2. metadata --------------------------------------------------------------
  has_unc <- !is.null(unc_chr)
  if (on("grid_cell_centre")) {
    if (!has_unc) skip("grid_cell_centre", "no uncertainty column") else {
      h <- st$grid_cell_sizes_m * sqrt(2) / 2
      gc <- Reduce(`|`, lapply(h, function(v) {
        !is.na(unc) & abs(unc - v) <= pmax(0.6, 0.003 * v)
      }))
      out$grid_centre <- gc
      flag(gc, "grid_cell_centre")
    }
  }
  test_values <- function(test, role, values, rsn = test, upper = FALSE) {
    if (!on(test)) return(invisible())
    v <- get_chr(role)
    if (is.null(v)) return(skip(test, paste0("no ", role, " column")))
    if (upper) v <- toupper(v)
    flag(v %in% values, rsn, test)
  }
  if (on("gbif_issue")) {
    iss <- get_chr("issue")
    if (is.null(iss)) skip("gbif_issue", "no issue column") else
      flag(grepl(paste(st$bad_issues, collapse = "|"), iss), "gbif_issue")
  }
  test_values("basis_of_record", "basis", st$bad_basis, upper = TRUE)
  test_values("establishment_means", "establishment", st$bad_establishment,
              upper = TRUE)
  if (on("coord_uncertainty")) {
    if (!has_unc) skip("coord_uncertainty", "no uncertainty column") else {
      flag(!is.na(unc) & unc > st$max_coord_unc_m, "coord_uncertainty")
      if (isTRUE(st$drop_na_uncertainty)) {
        flag(is.na(unc), "no_coord_uncertainty", "coord_uncertainty")
      }
    }
  }
  if (on("coarse_decimals")) {
    if (st$min_coord_decimals <= 0) skip("coarse_decimals", "set to 0") else
      flag(out$lat_decimals < st$min_coord_decimals &
             out$lon_decimals < st$min_coord_decimals, "coarse_decimals")
  }
  text <- NULL
  txt_cols <- Filter(Negate(is.null), lapply(c("locality", "habitat",
                                               "remarks"), get_chr))
  if (length(txt_cols)) {
    txt_cols <- lapply(txt_cols, function(v) ifelse(is.na(v), "", v))
    text <- do.call(paste, txt_cols)
  }
  for (tt in c("garden_text", "settlement_text")) {
    if (!on(tt)) next
    if (is.null(text)) {
      skip(tt, "no locality, habitat or remarks column")
    } else {
      rx <- if (tt == "garden_text") st$garden_regex else st$settlement_regex
      flag(grepl(rx, text, ignore.case = TRUE), tt)
    }
  }
  if (on("locality_is_country")) {
    loc <- get_chr("locality")
    if (is.null(loc)) {
      skip("locality_is_country", "no locality column")
    } else if (!requireNamespace("countrycode", quietly = TRUE)) {
      skip("locality_is_country", "install the countrycode package")
    } else {
      flag(normalise_text(loc) %in% country_names(), "locality_is_country")
    }
  }
  if (on("too_old")) {
    yr <- get_chr("year")
    if (is.na(st$min_year)) skip("too_old", "min_year is NA") else
      if (is.null(yr)) skip("too_old", "no year column") else
        flag(suppressWarnings(as.numeric(yr)) < st$min_year, "too_old")
  }
  ids <- get_chr("id")
  if (on("manual_exclude") && length(exclude_ids)) {
    if (is.null(ids)) skip("manual_exclude", "no id column") else
      flag(ids %in% as.character(exclude_ids), "manual_exclude")
  }
  if (on("excluded_dataset") &&
      (length(exclude_datasets) || !is.null(exclude_label_regex))) {
    if (is.null(ds)) skip("excluded_dataset", "no dataset column") else {
      flag(ds %in% exclude_datasets, "excluded_dataset")
      if (!is.null(exclude_label_regex)) {
        flag(grepl(exclude_label_regex, out$dataset_label,
                   ignore.case = TRUE), "excluded_label", "excluded_dataset")
      }
    }
  }

  # --- 3. gridded datasets --------------------------------------------------------
  for (tt in c("grid_uncertainty_block", "lattice_dataset",
               "stacked_dataset")) {
    if (!on(tt)) next
    if (is.null(ds)) {
      skip(tt, "no dataset column")
      next
    }
    bad <- switch(tt,
      grid_uncertainty_block = !is.na(unc) & unc >= st$grid_min_unc_m &
        out$block_n >= st$grid_block_n,
      lattice_dataset = out$lattice_dataset,
      stacked_dataset = out$stacked_dataset)
    flag(bad, tt)
  }

  # --- 4. CoordinateCleaner -------------------------------------------------------
  if (on("country_mismatch")) {
    run_country_check(get_chr("country"), lon, lat, alive() & valid, st,
                      flag, skip)
  }
  if (on("coordinatecleaner")) {
    run_cc(lon, lat, alive() & valid, st, layers$urban, flag, skip, say)
  }

  # --- 5. range polygon -------------------------------------------------------------
  in_core <- rep(FALSE, n)
  if (!is.null(layers$range)) {
    rr <- range_membership(lon, lat, valid, layers$range, st)
    in_core <- rr$core
    out$in_range <- rr$core
    out$in_range_zone <- rr$zone
    say("  range polygon: ", sum(rr$core, na.rm = TRUE), " records inside, ",
        sum(rr$zone, na.rm = TRUE), " inside + ", st$range_buffer_km, " km")
    if (on("outside_range")) flag(valid & !rr$zone, "outside_range")
  } else {
    skip("outside_range", "no range polygon in layers")
  }

  # --- 6. sea, climate, settlement --------------------------------------------------
  if (on("at_sea")) {
    if (is.null(layers$land) && is.null(layers$water)) {
      skip("at_sea", "no land polygons or water raster in layers")
    } else {
      sea <- sea_test(lon, lat, unc, valid & alive(), layers, st, say)
      out$water_near_max <- sea$water_max
      out$land_near_pct <- sea$land_max
      out$dist_land_m <- sea$dist
      if (!is.null(layers$land)) {
        flag(!is.na(sea$dist) &
               sea$dist > pmax(st$sea_unc_factor * ifelse(is.na(unc), 0, unc),
                               st$sea_tol_m), "at_sea")
      }
      if (!is.null(layers$water)) {
        flag(is.na(sea$dist) & !is.na(sea$land_max) &
               sea$land_max < st$sea_land_pct, "on_water", "at_sea")
      }
    }
  }
  clim <- NULL
  if (!is.null(layers$climate)) {
    clim <- rep(NA_real_, n)
    clim[valid] <- extract_at(layers$climate, lon[valid], lat[valid])
    out$climate <- clim
  }
  if (on("no_climate_data")) {
    if (is.null(clim)) skip("no_climate_data", "no climate layer") else
      if (isTRUE(st$drop_na_climate)) flag(valid & is.na(clim),
                                           "no_climate_data")
  }
  ras_pct <- function(r, what) {
    v <- rep(NA_real_, n)
    v[valid] <- extract_at(r, lon[valid], lat[valid])
    as_percent(v, what, say, r, st$layer_units)
  }
  if (!is.null(layers$built)) out$built_pct <- ras_pct(layers$built, "built")
  if (!is.null(layers$cropland)) {
    out$crop_pct <- ras_pct(layers$cropland, "cropland")
  }
  if (!is.null(layers$ghs_mean)) {
    v <- rep(NA_real_, n)
    v[valid] <- extract_at(layers$ghs_mean, lon[valid], lat[valid])
    out$ghs_mean_pct <- v / 100       # m2 per 10,000 m2 (100 m cell) -> %
  }
  if (!is.null(layers$ghs_max)) {
    v <- rep(NA_real_, n)
    v[valid] <- extract_at(layers$ghs_max, lon[valid], lat[valid])
    out$ghs_max_m2 <- v
  }
  layer_test <- function(test, col, limit, lay) {
    if (!on(test)) return(invisible())
    if (is.null(out[[col]])) return(skip(test, paste("no", lay, "layer")))
    flag(out[[col]] >= limit, test)
  }
  layer_test("built_up", "built_pct", st$max_built_pct, "built")
  layer_test("cropland", "crop_pct", st$max_crop_pct, "cropland")
  layer_test("ghs_dense", "ghs_mean_pct", st$ghs_mean_pct, "ghs_mean")
  layer_test("ghs_building_nearby", "ghs_max_m2", st$ghs_max_m2, "ghs_max")

  # --- 7. isolation ------------------------------------------------------------------
  sgn <- if (st$climate_direction == "above") 1 else -1
  exempt <- if (isTRUE(st$protect_in_range)) in_core & !is.na(in_core) else
    rep(FALSE, n)
  if (on("isolated_climate_outlier")) {
    if (is.null(clim)) {
      skip("isolated_climate_outlier", "no climate layer")
    } else if (is.na(st$isolation_climate)) {
      skip("isolated_climate_outlier", "isolation_climate is NA")
    } else {
      a <- which(alive() & valid & !absent)
      nb <- neighbour_counts(lon[a], lat[a], st$support_radius_km)
      bad <- rep(FALSE, n)
      bad[a] <- !is.na(clim[a]) & sgn * clim[a] > sgn * st$isolation_climate &
        nb < st$min_support & !exempt[a]
      flag(bad, "isolated_climate_outlier")
    }
  }
  if (on("small_isolated_cluster")) {
    a <- which(alive() & valid & !absent)
    if (length(a)) {
      sz <- cluster_sizes(lon[a], lat[a], st$cluster_eps_km)
      bad <- rep(FALSE, n)
      bad[a] <- sz < st$min_cluster_n & !exempt[a]
      flag(bad, "small_isolated_cluster")
    }
  }

  # --- 8. climate limits (last) ------------------------------------------------------
  if (on("climate_limit")) {
    if (is.null(clim)) skip("climate_limit", "no climate layer") else
      if (is.na(st$climate_limit)) skip("climate_limit", "climate_limit is NA")
    else flag(sgn * clim > sgn * st$climate_limit, "climate_limit")
  }
  if (on("climate_soft_limit")) {
    if (is.null(clim)) {
      skip("climate_soft_limit", "no climate layer")
    } else if (is.na(st$climate_soft_limit) || is.na(st$refuge_limit)) {
      skip("climate_soft_limit", "climate_soft_limit or refuge_limit is NA")
    } else {
      cand <- which(alive() & !is.na(clim) &
                      sgn * clim > sgn * st$climate_soft_limit)
      near <- rep(NA_real_, n)
      say("  records beyond the soft limit, searched for a refuge within ",
          st$refuge_radius_km, " km: ", length(cand))
      if (length(cand)) {
        near[cand] <- vapply(cand, function(i) {
          window_extreme(layers$climate, lon[i], lat[i], st$refuge_radius_km,
                         if (sgn > 0) min else max)
        }, numeric(1))
      }
      out$climate_near <- near
      bad <- rep(FALSE, n)
      bad[cand] <- is.na(near[cand]) |
        sgn * near[cand] > sgn * st$refuge_limit
      flag(bad, "climate_soft_limit")
    }
  }

  # --- 9. manual keep list -------------------------------------------------------------
  out$reason_overridden <- NA_character_
  if (length(keep_ids)) {
    if (is.null(ids)) {
      warning("`keep_ids` given but no id column found.", call. = FALSE)
    } else {
      k <- ids %in% as.character(keep_ids) & valid
      out$reason_overridden[k] <- reason[k]
      say("  kept by hand: ", sum(k), " (", sum(k & !is.na(reason)),
          " would otherwise have been removed)")
      reason[k] <- NA_character_
    }
  }
  out$reason <- reason

  res <- list(data = out, log = do.call(rbind, log), datasets = ds_stats,
              settings = st, columns = cn)
  class(res) <- "occ_filter"
  say("Kept ", sum(is.na(reason)), " of ", n, " records")
  res
}

# filter_occurrences() with different settings per data type (internal):
# each data type is filtered on its own and the results are combined in the
# original order of the records
filter_by_type <- function(x, settings, layers, exclude_ids, keep_ids,
                           exclude_datasets, exclude_label_regex, cols,
                           verbose) {
  src <- filter_source(x, cols)
  x <- src$data
  cols <- src$cols
  if (!"data_type" %in% names(x)) {
    stop("Settings per data type need a `data_type` column (see ",
         "merge_occurrences()).", call. = FALSE)
  }
  dt <- ifelse(is.na(x$data_type), "presence_only", x$data_type)
  types <- unique(dt)
  unknown <- setdiff(names(settings), c(types, "default"))
  if (length(unknown)) {
    warning("Settings for data type(s) not in the data: ",
            paste(unknown, collapse = ", "), call. = FALSE)
  }
  # the coordinates in the same columns for every type
  xy <- resolve_columns(x, cols)[c("lon", "lat")]
  if (!anyNA(xy)) cols[c("lon", "lat")] <- xy
  x$.row <- seq_len(nrow(x))
  parts <- lapply(types, function(k) {
    st <- if (k %in% names(settings)) settings[[k]] else
      if ("default" %in% names(settings)) settings[["default"]] else
        filter_settings()
    if (verbose) message("--- data type: ", k)
    filter_occurrences(x[dt == k, , drop = FALSE], st, layers,
                       exclude_ids = exclude_ids, keep_ids = keep_ids,
                       exclude_datasets = exclude_datasets,
                       exclude_label_regex = exclude_label_regex,
                       cols = cols, verbose = verbose)
  })
  names(parts) <- types
  bind <- function(lst) {
    lst <- Filter(Negate(is.null), lst)
    if (!length(lst)) return(NULL)
    all_cols <- unique(unlist(lapply(lst, names)))
    lst <- lapply(lst, function(d) {
      d[setdiff(all_cols, names(d))] <- NA
      d[all_cols]
    })
    do.call(rbind, lst)
  }
  d <- bind(lapply(parts, `[[`, "data"))
  d <- d[order(d$.row), , drop = FALSE]
  d$.row <- NULL
  rownames(d) <- NULL
  lg <- bind(lapply(types, function(k) {
    l <- parts[[k]]$log
    if (is.null(l)) NULL else cbind(data_type = k, l,
                                    stringsAsFactors = FALSE)
  }))
  ds <- bind(lapply(types, function(k) {
    l <- parts[[k]]$datasets
    if (is.null(l)) NULL else cbind(data_type = k, l,
                                    stringsAsFactors = FALSE)
  }))
  st <- lapply(parts, `[[`, "settings")
  res <- list(data = d, log = lg, datasets = ds, settings = st,
              columns = parts[[1]]$columns)
  class(res) <- "occ_filter"
  if (verbose) message("Kept ", sum(is.na(d$reason)), " of ", nrow(d),
                       " records")
  res
}

# The three name tests on the columns of match_names() (internal)
name_filter <- function(x, st, on, flag, skip) {
  canon <- function(v) {
    out <- rep(NA_character_, length(v))
    ok <- !is.na(v)
    out[ok] <- tolower(parse_names(v[ok])$canonical)
    out
  }
  lv <- rank_level(x$name_rank)
  mt <- as.character(x$name_match_type)
  if (on("name_unmatched")) {
    # not resolved, or only to a rank above the genus
    flag(mt %in% c("none", NA) | (!is.na(lv) & lv < 7), "name_unmatched")
    if (!isTRUE(st$accept_fuzzy)) {
      flag(x$name_fuzzy %in% TRUE, "fuzzy_name", "name_unmatched")
    }
    if (st$min_name_confidence > 0) {
      flag(!is.na(x$name_confidence) &
             x$name_confidence < st$min_name_confidence,
           "low_name_confidence", "name_unmatched")
    }
  }
  if (on("name_synonym_conflict")) {
    if (all(is.na(st$target_taxon))) {
      skip("name_synonym_conflict", "target_taxon is NA")
    } else {
      tgt <- canon(st$target_taxon)
      sp <- canon(x$name_accepted_species)
      acc <- canon(x$name_accepted)
      # a record of species rank or finer whose accepted name (or its
      # species) is not the target
      fine <- !is.na(lv) & lv >= 8
      other <- fine & !(sp %in% tgt | acc %in% tgt)
      if (!isTRUE(st$hybrids_in_scope)) {
        flag(x$name_hybrid %in% TRUE, "hybrid_name", "name_synonym_conflict")
      }
      flag(other, "name_synonym_conflict")
    }
  }
  if (on("rank_conflict")) {
    want <- rank_level(st$target_rank)
    if (is.na(want)) stop("Unknown target_rank: ", st$target_rank,
                          call. = FALSE)
    flag(!is.na(lv) & lv < want, "rank_conflict")
    infra <- !is.na(lv) & lv > 8
    names_rec <- cbind(canon(x$name_matched), canon(x$name_accepted))
    listed <- function(set) {
      set <- canon(set[!is.na(set)])
      names_rec[, 1] %in% set | names_rec[, 2] %in% set
    }
    if (length(st$infraspecific_exclude)) {
      flag(infra & listed(st$infraspecific_exclude),
           "infraspecific_excluded", "rank_conflict")
    }
    if (!all(is.na(st$infraspecific_include))) {
      flag(infra & !listed(st$infraspecific_include),
           "infraspecific_excluded", "rank_conflict")
    }
    if (!isTRUE(st$aggregates_in_scope)) {
      flag(x$name_aggregate %in% TRUE, "aggregate_name", "rank_conflict")
    }
  }
}

# Records in any form as a table with longitude and latitude, and the roles of
# its columns (internal). Points that are not a table in degrees get the
# columns `lon` and `lat`, which are then the ones used.
filter_source <- function(x, cols) {
  if (is.character(x) && length(x) == 1) x <- read_any_csv(x)
  s <- records_in(x)
  own <- !is.null(s$crs) && !terra::same.crs(terra::rast(crs = s$crs),
                                             "EPSG:4326")
  if (inherits(s$data, c("sf", "sfc", "SpatVector"))) {
    d <- record_table(s$data)
    new <- TRUE
  } else if (own) {
    # a thinned table with coordinates in another CRS
    d <- as.data.frame(s$data, stringsAsFactors = FALSE)
    rp <- read_points(d, s$coords, s$crs)
    xy <- lonlat_of(rp$points)
    d$lon <- per_row(xy[, 1], rp)
    d$lat <- per_row(xy[, 2], rp)
    new <- TRUE
  } else {
    d <- as.data.frame(s$data, stringsAsFactors = FALSE)
    new <- FALSE
    if (!is.null(s$coords)) {
      cols <- c(cols, stats::setNames(s$coords, c("lon", "lat"))[
        setdiff(c("lon", "lat"), names(cols))])
    }
  }
  if (new) cols <- c(cols[setdiff(names(cols), c("lon", "lat"))],
                     lon = "lon", lat = "lat")
  list(data = d, cols = cols)
}

# GBIF default column names and user overrides -> actual column names
resolve_columns <- function(x, cols = NULL) {
  roles <- c(id = "gbifID", dataset = "datasetKey",
             occurrence_id = "occurrenceID", institution = "institutionCode",
             issue = "issue", basis = "basisOfRecord",
             establishment = "establishmentMeans", country = "countryCode",
             uncertainty = "coordinateUncertaintyInMeters", year = "year",
             locality = "locality", habitat = "habitat",
             remarks = "occurrenceRemarks", species = "species",
             lon = "decimalLongitude", lat = "decimalLatitude")
  if (!is.null(cols)) {
    unknown <- setdiff(names(cols), names(roles))
    if (length(unknown)) {
      stop("Unknown column role(s) in `cols`: ",
           paste(unknown, collapse = ", "), ". Roles: ",
           paste(names(roles), collapse = ", "), call. = FALSE)
    }
    roles[names(cols)] <- cols
  }
  out <- vapply(roles, function(nm) find_column(names(x), nm), character(1))
  if (is.na(out[["lon"]]) || is.na(out[["lat"]])) {
    xy <- tryCatch(guess_coords(names(x)), error = function(e) NULL)
    if (!is.null(xy)) out[c("lon", "lat")] <- xy
  } else if (!any(c("lon", "lat") %in% names(cols))) {
    # merged records keep GBIF's columns, which are empty for the other
    # sources: then `lon` and `lat` hold the coordinates of all of them
    all_xy <- vapply(c("lon", "lat"), function(k) find_column(names(x), k), "")
    num <- function(k) as_number(sub(",", ".", x[[k]], fixed = TRUE))
    if (!anyNA(all_xy) &&
        any((is.na(num(out[["lon"]])) | is.na(num(out[["lat"]]))) &
              !is.na(num(all_xy[["lon"]])) & !is.na(num(all_xy[["lat"]])))) {
      out[c("lon", "lat")] <- all_xy
    }
  }
  out
}

# Per-dataset statistics for the gridded-data tests (internal)
dataset_diagnostics <- function(ds, label, lat_r, lon_r, unc, basis, st,
                                lat = lat_r, lon = lon_r) {
  idx <- split(seq_along(ds), ds)
  rows <- lapply(names(idx), function(k) {
    i <- idx[[k]]
    u <- unc[i]
    tu <- table(u)
    g <- grid_spacing(lon[i], lat[i], st$lattice_min_coords)
    # at full precision: rounded coordinates repeat in any dense local survey
    p <- unique(round(cbind(lat[i], lon[i]), 5))
    data.frame(
      dataset = k,
      label = label[i][!is.na(label[i])][1],
      n_records = length(i),
      n_coords = nrow(unique(cbind(lat_r[i], lon_r[i]))),
      n_lat = length(unique(p[, 1])),
      n_lon = length(unique(p[, 2])),
      n_places = nrow(p),
      coarse_share = mean(is.na(u) | u >= st$grid_min_unc_m),
      specimen_share = if (is.null(basis)) NA_real_ else
        mean(basis[i] %in% "PRESERVED_SPECIMEN"),
      modal_unc = if (length(tu)) as.numeric(names(tu)[which.max(tu)]) else
        NA_real_,
      modal_unc_share = if (length(tu)) max(tu) / length(i) else NA_real_,
      grid_km = g[["km"]], grid_share = g[["share"]],
      stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, rows)
  d$lattice <- d$n_coords >= st$lattice_min_coords &
    d$n_lat / d$n_places <= st$lattice_ratio &
    d$n_lon / d$n_places <= st$lattice_ratio
  # a projected grid: places at a constant distance, in cells too large for
  # the accepted uncertainty (half the diagonal of a cell)
  d$grid <- (d$grid_share >= st$lattice_share &
               d$grid_km * 1000 * sqrt(2) / 2 > st$max_coord_unc_m) %in% TRUE
  d$lattice <- d$lattice | d$grid
  spec_ok <- is.na(d$specimen_share) |
    d$specimen_share < st$stack_max_specimen_share
  d$stacked <- d$n_records >= st$stack_min_records &
    d$n_records / d$n_coords >= st$stack_ratio &
    d$coarse_share >= st$stack_coarse_share & spec_ok
  d[order(-d$n_records), , drop = FALSE]
}

# Lower case, no accents or punctuation (internal)
normalise_text <- function(x) {
  x <- if (requireNamespace("stringi", quietly = TRUE)) {
    stringi::stri_trans_general(x, "Latin-ASCII")
  } else {
    iconv(x, "UTF-8", "ASCII//TRANSLIT", sub = "")
  }
  x <- tolower(x)
  trimws(gsub(" +", " ", gsub("[^a-z ]", " ", x)))
}

# Country names in many languages, normalised (internal; needs countrycode)
country_names <- function() {
  cl <- countrycode::codelist
  cols <- grep("^(country\\.name|cldr\\.(name|short))\\.", names(cl),
               value = TRUE)
  cols <- cols[!grepl("regex", cols)]
  nm <- normalise_text(unlist(cl[cols], use.names = FALSE))
  unique(nm[!is.na(nm) & nzchar(nm)])
}

# Convert 0-1 fractions to percent (internal): `v` are the values of the
# layer `r` at the records
as_percent <- function(v, label, say = message, r = NULL, units = "auto") {
  if (!any(is.finite(v))) {
    warning(label, ": every extracted value is NA; that test cannot work.",
            call. = FALSE)
    return(v)
  }
  f <- percent_factor(v, r, units)
  if (f == 100) {
    say("  ", label, if (identical(units, "fraction")) ": fractions" else
      ": values look like 0-1 fractions",
      ", converted to percent")
  }
  v * f
}

# What a fraction or percentage layer is multiplied by to give percent
# (internal): 100 for fractions, 1 for percentages. Records of plants on
# natural ground can all have 1% built-up land or less, so the values at the
# records do not tell the unit: the largest value of the whole layer does.
# It is read from the file, or from a sample of cells, and computed over all
# cells only when neither settles it.
percent_factor <- function(v, r = NULL, units = "auto") {
  if (identical(units, "fraction")) return(100)
  if (identical(units, "percent")) return(1)
  above <- function(x) any(is.finite(x)) && max(x[is.finite(x)]) > 1 + 1e-6
  if (above(v)) return(1)
  if (is.null(r)) return(100)
  if (terra::hasMinMax(r)[1]) {
    return(if (above(layer_ranges(r)[1, "max"])) 1 else 100)
  }
  s <- terra::spatSample(r, 1e5, method = "regular", as.df = FALSE)
  if (above(s) || above(layer_ranges(r, compute = TRUE)[1, "max"])) 1 else 100
}

# Number of rows with the same combination of values. stats::ave() with
# several grouping vectors builds every possible combination of their values,
# which took gigabytes for large downloads.
group_size <- function(...) {
  key <- paste(..., sep = "\r")
  k <- match(key, unique(key))
  tabulate(k)[k]
}

# Spacing of a dataset that lies on a regular grid: the distance (km) that
# most places have to their nearest neighbour, and the share of places at that
# distance (within 1%). Atlas grids reach 0.3 to 1, other data stay below 0.25.
grid_spacing <- function(lon, lat, min_coords) {
  none <- c(km = NA_real_, share = NA_real_)
  p <- unique(round(cbind(lon, lat), 5))
  p <- p[stats::complete.cases(p), , drop = FALSE]
  if (nrow(p) < max(min_coords, 3)) return(none)
  rad <- pi / 180
  xyz <- 6371 * cbind(cos(p[, 2] * rad) * cos(p[, 1] * rad),
                      cos(p[, 2] * rad) * sin(p[, 1] * rad),
                      sin(p[, 2] * rad))
  nn <- sort(dbscan::kNN(xyz, k = 1)$dist[, 1])
  last <- findInterval(nn * 1.02, nn)
  k <- last - seq_along(nn) + 1
  k[nn < 0.9] <- 0                   # rounded coordinates, not a grid
  i <- which.max(k)
  if (!k[i]) return(c(km = NA_real_, share = 0))
  c(km = stats::median(nn[i:last[i]]), share = k[i] / length(nn))
}
