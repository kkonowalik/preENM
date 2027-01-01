# Working with filtering results ------------------------------------------------

#' @export
print.occ_filter <- function(x, ...) {
  d <- x$data
  n <- nrow(d)
  k <- sum(is.na(d$reason))
  by_type <- "data_type" %in% names(x$log)
  preset <- if (by_type) {
    paste(names(x$settings), vapply(x$settings, `[[`, "", "preset"),
          sep = ": ", collapse = "; ")
  } else x$settings$preset
  cat("Occurrence filtering (preset", if (by_type) "s", ": ", preset, "): ",
      n, " records -> ", k, " kept (", round(100 * k / max(n, 1), 1),
      "%)\n", sep = "")
  in_short(short_filter(x))
  if ("data_type" %in% names(d) && length(unique(d$data_type)) > 1) {
    t <- table(d$data_type, ifelse(is.na(d$reason), "kept", "removed"))
    cat("By data type:\n")
    print(data.frame(data_type = rownames(t), records = rowSums(t),
                     kept = if ("kept" %in% colnames(t)) t[, "kept"] else 0,
                     row.names = NULL), row.names = FALSE)
    cat("\n")
  }
  lg <- x$log
  keep_cols <- c(if (by_type) "data_type", "reason", "removed")
  run <- lg[lg$status == "run" & lg$removed > 0, keep_cols, drop = FALSE]
  if (nrow(run)) {
    cat("Removed, by the first test failed (in test order):\n")
    print(run, row.names = FALSE)
  }
  sk <- lg[lg$status == "skipped", c(if (by_type) "data_type", "test",
                                     "note"), drop = FALSE]
  if (nrow(sk)) {
    cat("\nSkipped tests:\n")
    print(sk, row.names = FALSE, right = FALSE)
  }
  ov <- sum(!is.na(d$reason_overridden))
  if (ov) cat("\nKept by hand despite failing a test:", ov, "\n")
  invisible(x)
}

#' Kept or removed records of a filtering or thinning run
#'
#' The functions that take records also take these objects themselves and
#' use their kept records, so `kept()` is only needed to look at the records,
#' to write them out or to change them.
#'
#' @param x An `occ_filter` object from [filter_occurrences()], an
#'   `env_thinning` from [thin_environment()] or a `distance_thinning` from
#'   [thin_distance()]; or a `var_selection` from [select_variables()].
#' @return A data.frame: the original columns plus the diagnostic columns
#'   added by the filtering (`reason`, `climate`, `built_pct`, ...) and, when
#'   the records have no such columns yet, the coordinates as numbers in
#'   `lon` and `lat`; or the columns added by the
#'   thinning (`env_*`, `ax_*`, `bin`, `block`, `keep_reason`). For a
#'   variable selection, the names of the variables of the set it suggests, i.e.
#'   the best set of the largest size that passes, as printed (or of the other
#'   variables for `removed()`), as in
#'   `env[[kept(vs)]]`.
#' @export
#' @examples
#' occ <- data.frame(decimalLongitude = c(10.123, 10.123, 0),
#'                   decimalLatitude = c(46.123, 46.123, 0))
#' res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
#'                            verbose = FALSE)
#' kept(res)
#' removed(res)
kept <- function(x) UseMethod("kept")

#' @rdname kept
#' @export
removed <- function(x) UseMethod("removed")

#' @export
kept.default <- function(x) {
  stop("`x` must come from filter_occurrences(), thin_environment(), ",
       "thin_distance() or select_variables().", call. = FALSE)
}

#' @export
removed.default <- kept.default

#' @rdname kept
#' @export
kept.occ_filter <- function(x) {
  d <- x$data[is.na(x$data$reason), , drop = FALSE]
  # numbers beside the texts of the download, for models and maps
  co <- x$columns
  if (!is.null(co) && !any(c("lon", "lat") %in% names(d)) &&
      all(co[c("lon", "lat")] %in% names(d))) {
    d$lon <- as_number(d[[co[["lon"]]]])
    d$lat <- as_number(d[[co[["lat"]]]])
  }
  rownames(d) <- NULL
  d
}

#' @rdname kept
#' @export
removed.occ_filter <- function(x) {
  d <- x$data[!is.na(x$data$reason), , drop = FALSE]
  rownames(d) <- NULL
  d
}

check_filter <- function(x) {
  if (!inherits(x, "occ_filter")) {
    stop("`x` must be the output of filter_occurrences().", call. = FALSE)
  }
}

#' Summary tables of a filtering run
#'
#' Counts records per outcome (the reason of removal, or `KEPT`), optionally
#' split by a grouping column such as `countryCode`. Use it to see which tests
#' remove records where, e.g. whether one country loses far more than others.
#'
#' @param x An `occ_filter` object.
#' @param by Optional column name to split by (e.g. `"countryCode"`).
#' @return A data.frame: with `by = NULL`, columns `outcome` and `n`
#'   (and, when the records have several data types, one column per data
#'   type); otherwise one row per group, the largest first, with the number of
#'   `records`, the `distinct` ones among them (without the duplicates
#'   removed), the share of these that was kept (`share_kept`) and one column
#'   per outcome. A group with a much lower share than the others deserves a
#'   look: the filter may remove it for the way its data were published.
#' @export
#' @examples
#' \donttest{
#' # the country check buffers the world map of countries (several seconds)
#' occ <- data.frame(decimalLongitude = c(10.123, 10.123, 0, 11.456),
#'                   decimalLatitude = c(46.123, 46.123, 0, 46.789),
#'                   countryCode = c("AT", "AT", "IT", "IT"))
#' res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
#'                           verbose = FALSE)
#' filter_report(res)
#' filter_report(res, by = "countryCode")
#' }
filter_report <- function(x, by = NULL) {
  check_filter(x)
  d <- x$data
  outcome <- ifelse(is.na(d$reason), "KEPT", d$reason)
  lev <- c("KEPT", intersect(x$log$reason, unique(outcome)))
  outcome <- factor(outcome, levels = unique(c(lev, outcome)))
  if (is.null(by)) {
    t <- table(outcome)
    out <- data.frame(outcome = names(t), n = as.integer(t),
                      stringsAsFactors = FALSE)
    # one column per data type when there are several
    if ("data_type" %in% names(d) && length(unique(d$data_type)) > 1) {
      tt <- table(outcome, d$data_type)
      for (k in colnames(tt)) out[[k]] <- as.integer(tt[out$outcome, k])
    }
    return(out)
  }
  if (!by %in% names(d)) stop("Column not found: ", by, call. = FALSE)
  t <- table(d[[by]], outcome, useNA = "ifany")
  grp <- rownames(t)
  grp[is.na(grp)] <- "NA"
  out <- as.data.frame(unclass(t), check.names = FALSE)
  total <- as.integer(rowSums(out))
  stay <- if ("KEPT" %in% names(out)) out$KEPT else 0
  distinct <- total - if ("duplicate" %in% names(out)) out$duplicate else 0L
  out <- cbind(stats::setNames(data.frame(grp, stringsAsFactors = FALSE), by),
               records = total, distinct = distinct,
               share_kept = round(ifelse(distinct > 0, stay / distinct, NA),
                                  3), out)
  out <- out[order(-out$records), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' How many records would a threshold remove?
#'
#' A sensitivity table to choose thresholds: for each candidate threshold,
#' the number of records it would remove among those that passed every other
#' test (records kept, plus those removed only by the tests that use this
#' column).
#'
#' **Status and limits.** A preENM tool. It counts records, not their effect
#' on a model: a threshold that removes few records can still remove those
#' at the edge of the niche, so check where the removed records lie (see
#' [record_fate()]). Whether the records a threshold removes carry
#' information beyond their number: pass the records it keeps to
#' [bias_sensitivity()] as a `custom` design, which compares it with random
#' removal of the same number of records.
#'
#' @param x An `occ_filter` object.
#' @param column Diagnostic column, e.g. `"climate"`, `"built_pct"`,
#'   `"crop_pct"`, `"ghs_mean_pct"`, `"ghs_max_m2"`, `"dist_land_m"`, or any other
#'   column of numbers, such as the coordinate uncertainty or the year.
#' @param thresholds Numeric vector of thresholds to try.
#' @param direction `"above"`: values at or above the threshold would be
#'   removed (default); `"below"`: values at or below.
#' @param by Optional grouping column (e.g. `"countryCode"`): counts are
#'   then also given per group.
#' @param reasons Removal reasons whose records are also counted (default:
#'   the tests that use `column`).
#' @return A data.frame (class `filter_sensitivity`) with `threshold`,
#'   `removed` and one column per group; printing it leads with the range
#'   of records removed across the thresholds, out of the records not
#'   removed by other tests.
#' @references Zizka, A., Silvestro, D., Andermann, T., et al. (2019)
#'   CoordinateCleaner: standardized cleaning of occurrence records from
#'   biological collection databases. *Methods in Ecology and Evolution* 10,
#'   744-751. \doi{10.1111/2041-210X.13152}
#' @export
#' @examples
#' occ <- data.frame(decimalLongitude = c(10, 11, 12), decimalLatitude = 46,
#'                   built = c(0.5, 4, 20))
#' res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
#'                            verbose = FALSE)
#' res$data$built_pct <- res$data$built     # normally added by a built layer
#' filter_sensitivity(res, "built_pct", c(1, 5, 10))
filter_sensitivity <- function(x, column, thresholds, direction = c("above",
                                                                    "below"),
                               by = NULL, reasons = NULL) {
  check_filter(x)
  direction <- match.arg(direction)
  d <- x$data
  if (!column %in% names(d)) {
    stop("Column not found: ", column, ". Was its layer supplied?",
         call. = FALSE)
  }
  if (is.null(reasons)) {
    reasons <- switch(column,
      climate = c("climate_limit", "climate_soft_limit",
                  "isolated_climate_outlier", "no_climate_data"),
      built_pct = "built_up", crop_pct = "cropland",
      ghs_mean_pct = "ghs_dense", ghs_max_m2 = "ghs_building_nearby",
      dist_land_m = "at_sea", land_near_pct = "on_water", character(0))
    if (column %in% x$columns[["uncertainty"]]) reasons <- "coord_uncertainty"
    if (column %in% x$columns[["year"]]) reasons <- "too_old"
  }
  pool <- is.na(d$reason) | d$reason %in% reasons
  # columns read by read_gbif() are text
  v <- as_number(d[[column]])
  if (all(is.na(v)) && !all(is.na(d[[column]]))) {
    stop("The column ", column, " holds no numbers.", call. = FALSE)
  }
  rows <- lapply(thresholds, function(th) {
    hit <- pool & !is.na(v) & (if (direction == "above") v >= th else v <= th)
    r <- data.frame(threshold = th, removed = sum(hit))
    if (!is.null(by)) {
      t <- table(factor(d[[by]][hit], levels = sort(unique(d[[by]][pool]))))
      r <- cbind(r, as.data.frame(as.list(t), check.names = FALSE))
    }
    r
  })
  out <- do.call(rbind, rows)
  structure(out, class = c("filter_sensitivity", "data.frame"),
            column = column, direction = direction, n_records = sum(pool))
}

#' @export
print.filter_sensitivity <- function(x, ...) {
  n <- attr(x, "n_records")
  cat("Records removed by `", attr(x, "column"), "` under ", nrow(x),
      " thresholds\n\nIN SHORT\n", sep = "")
  how <- if (identical(attr(x, "direction"), "below")) "at or below" else
    "at or above"
  span <- if (min(x$removed) == max(x$removed)) {
    paste0(min(x$removed), " at every threshold")
  } else {
    paste0(min(x$removed), " to ", max(x$removed))
  }
  txt <- if (n == 0) {
    "Every record was removed by other tests: there is nothing to judge."
  } else {
    paste0("Removing values ", how, " the threshold would remove ", span,
           " of the ", n, " records not removed by other tests.")
  }
  cat(strwrap(txt, width = 76, initial = "- ", exdent = 2), sep = "\n")
  cat("\n")
  print(as.data.frame(unclass(x), check.names = FALSE), row.names = FALSE,
        ...)
  sensitivity_footer("the filter threshold")
  invisible(x)
}

#' Fate of selected records
#'
#' Shows whether chosen records were kept or which test removed them, with
#' their diagnostic values. Useful to check records you know well.
#'
#' @param x An `occ_filter` object.
#' @param ids Record IDs (values of the id column, GBIF `gbifID`).
#' @return A data.frame with the id, `fate` (`KEPT` or the reason) and the
#'   diagnostic columns; IDs not found are reported in a message (they may
#'   have been merged as duplicates).
#' @export
#' @examples
#' occ <- data.frame(gbifID = c("1", "2"), decimalLongitude = c(10.123, 0),
#'                   decimalLatitude = c(46.123, 0))
#' record_fate(filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
#'                            verbose = FALSE), c("1", "2", "9"))
record_fate <- function(x, ids) {
  check_filter(x)
  idc <- x$columns[["id"]]
  if (is.na(idc)) stop("No id column in the data.", call. = FALSE)
  d <- x$data
  i <- which(as.character(d[[idc]]) %in% as.character(ids))
  diag_cols <- intersect(c("data_type", "response", "reason_overridden",
                           "name_query",
                           "name_accepted", "name_match_type", "name_rank",
                           "climate", "climate_near",
                           "built_pct", "crop_pct", "ghs_mean_pct",
                           "ghs_max_m2", "land_near_pct", "dist_land_m",
                           "grid_centre", "in_range"), names(d))
  out <- data.frame(id = d[[idc]][i],
                    fate = ifelse(is.na(d$reason[i]), "KEPT", d$reason[i]),
                    d[i, diag_cols, drop = FALSE], stringsAsFactors = FALSE)
  miss <- setdiff(as.character(ids), as.character(d[[idc]]))
  if (length(miss)) message("Not found: ", paste(miss, collapse = ", "))
  rownames(out) <- NULL
  out
}

#' Write the results of a filtering run to CSV files
#'
#' Writes `<prefix>_kept.csv` (records that passed every test),
#' `<prefix>_removed.csv` (the rest, with the `reason`),
#' `<prefix>_log.csv` (records removed per test and skipped tests) and, for
#' GBIF data, `<prefix>_datasets.csv` (gridded-data diagnostics per dataset).
#'
#' @param x An `occ_filter` object.
#' @param dir Output folder (created if needed).
#' @param prefix File name prefix, e.g. the species and preset.
#' @return The paths of the written files, invisibly.
#' @export
#' @examples
#' occ <- data.frame(decimalLongitude = c(10.123, 0), decimalLatitude = c(46.1, 0))
#' res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
#'                            verbose = FALSE)
#' write_filter_results(res, tempdir(), "example")
write_filter_results <- function(x, dir, prefix = "occurrences") {
  check_filter(x)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  f <- function(s) file.path(dir, paste0(prefix, "_", s, ".csv"))
  paths <- c(kept = f("kept"), removed = f("removed"), log = f("log"))
  utils::write.csv(kept(x), paths[["kept"]], row.names = FALSE)
  utils::write.csv(removed(x), paths[["removed"]], row.names = FALSE)
  utils::write.csv(x$log, paths[["log"]], row.names = FALSE)
  if (!is.null(x$datasets)) {
    paths[["datasets"]] <- f("datasets")
    utils::write.csv(x$datasets, paths[["datasets"]], row.names = FALSE)
  }
  invisible(paths)
}
