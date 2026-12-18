# Fossil records from Neotoma ----------------------------------------------------

#' Download Neotoma samples
#'
#' Fetches the full downloads of Neotoma datasets (package `neotoma2`) and
#' returns their samples, one row per sample and taxon, all columns as text.
#' Find the dataset IDs in the Neotoma Explorer (export, column
#' `datasetid`). Process the result with [neotoma_records()].
#'
#' @param dataset_ids Neotoma dataset IDs.
#' @param chunk Datasets per request.
#' @param cache Optional `.rds` file that keeps the downloads: datasets it
#'   holds are read from it, missing ones are downloaded and added (delete
#'   it to download everything again).
#' @return A data.frame of the samples of `dataset_ids`.
#' @references Williams, J.W., Grimm, E.C., Blois, J.L., et al. (2018) The
#'   Neotoma Paleoecology Database, a multiproxy, international, community-
#'   curated data resource. *Quaternary Research* 89, 156-177.
#'   \doi{10.1017/qua.2017.105}
#' @export
#' @examples
#' \dontrun{
#' smp <- download_neotoma(c(1435, 1436), cache = "neotoma_downloads.rds")
#' rec <- neotoma_records(smp, taxon_regex = "^Dryas")
#' }
download_neotoma <- function(dataset_ids, chunk = 25, cache = NULL) {
  ids <- sort(unique(as.integer(dataset_ids)))
  if (!length(ids)) stop("No dataset IDs given.", call. = FALSE)
  d <- NULL
  held <- integer(0)
  if (!is.null(cache) && file.exists(cache)) {
    d <- readRDS(cache)
    if (!"datasetid" %in% names(d)) {
      stop("The cache ", cache, " has no column `datasetid`, so the datasets ",
           "it holds are unknown: delete it to download again.",
           call. = FALSE)
    }
    # datasets without samples leave no row, so the IDs are kept as well
    held <- unique(c(attr(d, "dataset_ids"), as.integer(d$datasetid)))
  }
  need <- setdiff(ids, held)
  if (length(need)) {
    if (length(held)) {
      message(length(ids) - length(need), " dataset(s) in the cache, ",
              length(need), " to download")
    }
    # first dataset without error catching, so a real problem stops here
    new <- list(neotoma_fetch(need[1]))
    got <- need[1]
    parts <- split(need[-1], ceiling(seq_along(need[-1]) / chunk))
    errs <- character(0)
    for (k in seq_along(parts)) {
      message("Downloading chunk ", k, "/", length(parts))
      s <- tryCatch(neotoma_fetch(parts[[k]]), error = function(e) {
        errs <<- c(errs, conditionMessage(e))
        NULL
      })
      if (is.null(s)) next
      new <- c(new, list(s))
      got <- c(got, parts[[k]])
    }
    all <- Filter(Negate(is.null), c(list(d), new))
    cols <- unique(unlist(lapply(all, names)))
    d <- do.call(rbind, lapply(all, function(x) {
      for (m in setdiff(cols, names(x))) x[[m]] <- rep(NA_character_, nrow(x))
      x[cols]
    }))
    if (length(errs)) {
      warning(length(errs), " chunk(s) failed (first error: ", errs[1],
              "); ", length(setdiff(need, got)), " dataset(s) are missing. ",
              "Re-run to fetch them",
              if (is.null(cache)) " (with `cache` only these)", ".",
              call. = FALSE)
    }
    if (!is.null(cache)) {
      attr(d, "dataset_ids") <- sort(c(held, got))
      saveRDS(d, cache)
      log_source(cache, "Neotoma Paleoecology Database (neotoma2)",
                 NA_character_, "https://api.neotomadb.org",
                 paste(length(held) + length(got), "dataset(s)"))
    }
  }
  attr(d, "dataset_ids") <- NULL
  d <- d[as.integer(d$datasetid) %in% ids, , drop = FALSE]
  rownames(d) <- NULL
  d
}

# The samples of some datasets, all columns as text (internal)
neotoma_fetch <- function(ids) {
  if (!requireNamespace("neotoma2", quietly = TRUE)) {
    stop("Install neotoma2: install.packages(\"neotoma2\")", call. = FALSE)
  }
  s <- as.data.frame(neotoma2::samples(
    neotoma2::get_downloads(as.numeric(ids))))
  s[] <- lapply(s, as.character)
  s
}
#' Prepare fossil samples from Neotoma for temporal validation
#'
#' Turns Neotoma samples (from [download_neotoma()] or any table with the
#' same columns) into dated records of your taxon: each sample with its
#' **own** age, an age window for matching it to climate time slices, and a
#' flag explaining why a sample is not usable. Uncalibrated radiocarbon ages
#' are calibrated with IntCal20 (package `rintcal`; see
#' [calibrate_radiocarbon()]).
#'
#' **Age window.** The stated older/younger bounds, or +/- `age_unc_default`
#' years, never narrower than +/- `age_unc_min`. The window is converted to
#' climate time slices by `slice_fun` (default: the century IDs of
#' CHELSA-TraCE21k, see [trace21k_id()]).
#'
#' **Flags:** `ok`, `outside_area` (outside `area`, e.g. M, which also
#' removes regions where other taxa of the genus occur), `zero_value`,
#' `no_age`, `not_calendar_age`, `older_than_max`.
#'
#' @param samples Sample table (columns found case-insensitively: siteid,
#'   sitename, lat, long/lon, datasetid, datasettype, sampleid, depth,
#'   variablename/taxonname, elementtype, value, units, age, ageolder,
#'   ageyounger, agetype).
#' @param taxon_regex Regular expression for the taxon names kept, e.g.
#'   `"^Dryas"`.
#' @param area Optional area: a raster (cells with values = inside) or
#'   polygons (`sf`, [terra::SpatVector] or path).
#' @param min_value Samples with `value <= min_value` are flagged.
#' @param age_unc_default,age_unc_min Age half-window (years) when none is
#'   stated, and its minimum.
#' @param max_age Oldest age covered by the climate data (cal BP; 22000 for
#'   CHELSA-TraCE21k).
#' @param calibrate_c14 Calibrate radiocarbon ages (needs `rintcal`).
#' @param c14_err_default Laboratory error (14C years) when none is given.
#' @param slice_fun Function converting ages (cal BP) to time-slice IDs.
#' @return A data.frame, one row per sample, with `SITEID`, `SITENAME`,
#'   `LAT`, `LON`, `DATASETID`, `DATASETTYPE`, `SAMPLEID`, `DEPTH`, `TAXON`,
#'   `ELEMENT`, `VALUE`, `UNITS`, `AGE`, `AGE_OLDER`, `AGE_YOUNGER`,
#'   `AGETYPE`, `AGE_SOURCE`, `AGE_MIN`, `AGE_MAX`, `SLICE`, `SLICE_MIN`,
#'   `SLICE_MAX`, `RECORD_TYPE` (pollen / macrofossil) and `FLAG`.
#' @references Williams, J.W., Grimm, E.C., Blois, J.L., et al. (2018) The
#'   Neotoma Paleoecology Database, a multiproxy, international, community-
#'   curated data resource. *Quaternary Research* 89, 156-177.
#'   \doi{10.1017/qua.2017.105}
#' @export
#' @examples
#' smp <- data.frame(siteid = c("1", "1", "2"), sitename = c("A", "A", "B"),
#'                   lat = c(47, 47, 60), long = c(11, 11, 10),
#'                   datasetid = "9", datasettype = "pollen",
#'                   variablename = c("Dryas", "Betula", "Dryas octopetala"),
#'                   value = c(3, 10, 1), age = c(12500, 12500, 25000),
#'                   agetype = "Calendar years BP")
#' neotoma_records(smp, taxon_regex = "^Dryas", calibrate_c14 = FALSE)
neotoma_records <- function(samples, taxon_regex, area = NULL, min_value = 0,
                            age_unc_default = 500, age_unc_min = 100,
                            max_age = 22000, calibrate_c14 = TRUE,
                            c14_err_default = 100, slice_fun = trace21k_id) {
  s <- as.data.frame(samples, stringsAsFactors = FALSE)
  pick <- function(c) find_column(names(s), c)
  col <- list(siteid = pick("siteid"), sitename = pick("sitename"),
              lat = pick(c("lat", "latitude")),
              lon = pick(c("long", "lon", "longitude")),
              datasetid = pick("datasetid"),
              datasettype = pick("datasettype"),
              sampleid = pick("sampleid"), depth = pick("depth"),
              taxon = pick(c("variablename", "taxonname")),
              element = pick(c("elementtype", "element")),
              value = pick("value"), units = pick("units"),
              age = pick("age"), older = pick(c("ageolder", "age_older")),
              younger = pick(c("ageyounger", "age_younger")),
              agetype = pick("agetype"))
  need <- c("siteid", "lat", "lon", "taxon", "value", "age")
  miss <- need[vapply(col[need], is.na, logical(1))]
  if (length(miss)) {
    stop("Required columns not found: ", paste(miss, collapse = ", "),
         ". Columns are: ", paste(names(s), collapse = ", "), call. = FALSE)
  }
  g <- function(k) if (is.na(col[[k]])) rep(NA_character_, nrow(s)) else
    as.character(s[[col[[k]]]])
  num <- function(k) suppressWarnings(as.numeric(g(k)))
  d <- data.frame(SITEID = g("siteid"), SITENAME = g("sitename"),
                  LAT = num("lat"), LON = num("lon"),
                  DATASETID = g("datasetid"), DATASETTYPE = g("datasettype"),
                  SAMPLEID = g("sampleid"), DEPTH = num("depth"),
                  TAXON = g("taxon"), ELEMENT = g("element"),
                  VALUE = num("value"), UNITS = g("units"), AGE = num("age"),
                  AGE_OLDER = num("older"), AGE_YOUNGER = num("younger"),
                  AGETYPE = g("agetype"), stringsAsFactors = FALSE)
  d <- d[grepl(taxon_regex, d$TAXON, ignore.case = TRUE), , drop = FALSE]
  if (!nrow(d)) {
    warning("No samples of taxa matching '", taxon_regex, "'.", call. = FALSE)
    return(d)
  }
  d$AGE_SOURCE <- ifelse(is.na(d$AGE), NA_character_, "neotoma")

  # radiocarbon ages -> calendar ages (IntCal20)
  is_c14 <- !is.na(d$AGE) & !is.na(d$AGETYPE) &
    d$AGETYPE == "Radiocarbon years BP"
  if (calibrate_c14 && any(is_c14)) {
    if (!requireNamespace("rintcal", quietly = TRUE)) {
      message("Package rintcal not installed: radiocarbon ages are NOT ",
              "calibrated (install.packages(\"rintcal\")).")
    } else {
      idx <- which(is_c14)
      err <- ifelse(!is.na(d$AGE_OLDER[idx]) & !is.na(d$AGE_YOUNGER[idx]),
                    pmax((d$AGE_OLDER[idx] - d$AGE_YOUNGER[idx]) / 2, 1),
                    c14_err_default)
      cal <- calibrate_radiocarbon(d$AGE[idx], err)
      okc <- !is.na(cal$age)
      d$AGE[idx[okc]] <- cal$age[okc]
      d$AGE_OLDER[idx[okc]] <- cal$older[okc]
      d$AGE_YOUNGER[idx[okc]] <- cal$younger[okc]
      d$AGETYPE[idx[okc]] <- "Calendar years BP (IntCal20, calibrated by preENM)"
      d$AGE_SOURCE[idx[okc]] <- "IntCal20"
      message("Radiocarbon ages calibrated with IntCal20: ", sum(okc), " of ",
              length(idx))
    }
  }
  half <- pmax(ifelse(!is.na(d$AGE_OLDER) & !is.na(d$AGE_YOUNGER),
                      (d$AGE_OLDER - d$AGE_YOUNGER) / 2, age_unc_default),
               age_unc_min)
  now_bp <- 1950 - as.integer(format(Sys.Date(), "%Y"))
  d$AGE_MIN <- pmax(d$AGE - half, now_bp)
  d$AGE_MAX <- d$AGE + half
  d$SLICE <- slice_fun(d$AGE)
  d$SLICE_MIN <- slice_fun(d$AGE_MAX)          # older age = lower ID
  d$SLICE_MAX <- slice_fun(d$AGE_MIN)
  d$RECORD_TYPE <- ifelse(grepl("pollen|spore", paste(d$ELEMENT,
                                                      d$DATASETTYPE),
                                ignore.case = TRUE), "pollen", "macrofossil")

  inside <- rep(TRUE, nrow(d))
  if (!is.null(area)) {
    okxy <- !is.na(d$LON) & !is.na(d$LAT)
    inside[] <- FALSE
    if (any(okxy)) {
      if (inherits(area, "SpatRaster") ||
          (is.character(area) && grepl("\\.(tif|tiff|asc|grd|nc)$", area,
                                       ignore.case = TRUE))) {
        r <- as_grid(area)[[1]]
        inside[okxy] <- !is.na(extract_xy(r, cbind(d$LON[okxy],
                                                   d$LAT[okxy]), "EPSG:4326"))
      } else {
        g2 <- as_sfc(area, "area")
        p <- sf::st_as_sf(data.frame(x = d$LON[okxy], y = d$LAT[okxy]),
                          coords = c("x", "y"), crs = 4326)
        inside[okxy] <- lengths(sf::st_intersects(
          sf::st_transform(p, sf::st_crs(g2)), g2)) > 0
      }
    }
  }
  cal_age <- is.na(d$AGETYPE) | grepl("calendar|cal", d$AGETYPE,
                                      ignore.case = TRUE)
  d$FLAG <- ifelse(!inside, "outside_area",
            ifelse(is.na(d$VALUE) | d$VALUE <= min_value, "zero_value",
            ifelse(is.na(d$AGE), "no_age",
            ifelse(!cal_age, "not_calendar_age",
            ifelse(d$AGE_MIN > max_age, "older_than_max", "ok")))))
  rownames(d) <- NULL
  d
}

#' Calibrate radiocarbon ages with IntCal20
#'
#' The probability of every calendar age (5-year grid) given a radiocarbon
#' age and its error, using the IntCal20 curve (package `rintcal`, or a
#' curve you supply); returns the median and the 95% range.
#'
#' **Limits.** The default is the Northern Hemisphere curve; supply SHCal20
#' for the Southern Hemisphere or Marine20 for marine samples as `curve`.
#' Reservoir effects are not corrected.
#'
#' @param c14 Radiocarbon ages (14C years BP).
#' @param err Their 1-sigma laboratory errors.
#' @param curve Optional calibration curve: a matrix with calendar age BP,
#'   14C age and its 1-sigma error (default `rintcal::ccurve(1)`, IntCal20).
#' @return A data.frame with `age` (median, cal BP), `older` and `younger`
#'   (95% range). Ages of 0 or below (post-bomb) are returned unchanged.
#' @references Reimer, P.J., Austin, W.E.N., Bard, E., et al. (2020) The
#'   IntCal20 Northern Hemisphere radiocarbon age calibration curve (0-55
#'   cal kBP). *Radiocarbon* 62, 725-757. \doi{10.1017/RDC.2020.41}
#' @export
#' @examples
#' curve <- cbind(0:20000, 0:20000 * 0.9, 20)   # a toy curve
#' calibrate_radiocarbon(c(9000, 10800), c(50, 100), curve = curve)
calibrate_radiocarbon <- function(c14, err, curve = NULL) {
  if (is.null(curve)) {
    if (!requireNamespace("rintcal", quietly = TRUE)) {
      stop("Install rintcal or give a `curve`.", call. = FALSE)
    }
    curve <- rintcal::ccurve(1)
  }
  cc <- as.matrix(curve)[, 1:3]
  grid <- seq(0, max(cc[, 1]), by = 5)
  mu <- stats::approx(cc[, 1], cc[, 2], grid)$y
  sg <- stats::approx(cc[, 1], cc[, 3], grid)$y
  err <- rep_len(err, length(c14))
  res <- t(vapply(seq_along(c14), function(i) {
    if (is.na(c14[i])) return(c(NA_real_, NA_real_, NA_real_))
    if (c14[i] <= 0) return(c(c14[i], NA_real_, NA_real_))
    p <- stats::dnorm(c14[i], mu, sqrt(err[i]^2 + sg^2))
    p[!is.finite(p)] <- 0
    if (sum(p) == 0) return(c(NA_real_, NA_real_, NA_real_))
    cp <- cumsum(p) / sum(p)
    grid[c(which(cp >= 0.5)[1], which(cp >= 0.975)[1],
           which(cp >= 0.025)[1])]
  }, numeric(3)))
  data.frame(age = res[, 1], older = res[, 2], younger = res[, 3])
}

#' Probability of each climate slice from the age of a record
#'
#' **In plain words.** A fossil dated to "about 6,000 years ago" may in
#' truth be from 5,700 or 6,300 years ago, and the past climate changed in
#' between. To compare it with the climate of the right time, it is fairer
#' to let it count partly for each plausible century, in proportion to how
#' likely its age falls there. `age_slice_weights()` computes these shares
#' from the age and its error (calibrating radiocarbon ages first).
#'
#' A dated record is rarely certain to belong to one climate time slice:
#' its age has an error, and a radiocarbon age becomes an irregular
#' calendar-age distribution after calibration. `age_slice_weights()` gives,
#' for every record, the probability that its true age falls in each slice,
#' to be used as `weight` in [temporal_validation()] so that each plausible
#' slice counts by how likely it is (rather than a single slice, or all
#' slices of a bin equally).
#'
#' Calendar ages (`age`, `sd`) are taken as normal; radiocarbon ages (`c14`,
#' `err`) are calibrated as in [calibrate_radiocarbon()] (IntCal20 by
#' default, or `curve`). The calendar-age density is evaluated on a grid of
#' `step` years, each grid age is assigned to its slice with `slice_fun`
#' (by default the 100-year slices of CHELSA-TraCE21k, [trace21k_id()]),
#' and the probabilities of the slices are summed and normalised to 1.
#' Slices with a probability below `min_weight` are dropped (and the rest
#' renormalised).
#'
#' **Status and limits.** Calibration follows Reimer et al. (2020); the
#' weighting of slices is a preENM addition to [temporal_validation()]. It
#' covers dating uncertainty only, not identification or reworking of the
#' fossil. **What to vary.** `min_weight`, and compare with equal weights.
#'
#' @param age,sd Calendar ages (years BP) and their standard deviations.
#' @param c14,err Radiocarbon ages and errors (instead of `age`, `sd`).
#' @param curve Calibration curve for `c14` (columns: calendar age BP,
#'   radiocarbon age, error); default IntCal20 from the `rintcal` package.
#' @param slice_fun Function giving the slice of a calendar age.
#' @param step Grid step (years) of the calendar-age density.
#' @param min_weight Smallest slice probability kept.
#' @return A data.frame with `id` (the position of the age in the input),
#'   `slice` and `weight` (summing to 1 for each `id`).
#' @references Reimer, P.J., Austin, W.E.N., Bard, E., et al. (2020) The
#'   IntCal20 Northern Hemisphere radiocarbon age calibration curve (0-55
#'   cal kBP). *Radiocarbon* 62, 725-757. \doi{10.1017/RDC.2020.41}
#' @seealso [temporal_validation()], [site_bin_slices()]
#' @examples
#' # an age of 12000 +/- 100 years spreads over three 100-year slices
#' age_slice_weights(age = 12000, sd = 100)
#' @export
age_slice_weights <- function(age = NULL, sd = NULL, c14 = NULL, err = NULL,
                              curve = NULL, slice_fun = trace21k_id,
                              step = 5, min_weight = 0.01) {
  if (!is.null(c14)) {
    if (is.null(curve)) {
      if (!requireNamespace("rintcal", quietly = TRUE)) {
        stop("Install rintcal or give a `curve`.", call. = FALSE)
      }
      curve <- rintcal::ccurve(1)
    }
    cc <- as.matrix(curve)[, 1:3]
    grid <- seq(0, max(cc[, 1]), by = step)
    mu <- stats::approx(cc[, 1], cc[, 2], grid)$y
    sg <- stats::approx(cc[, 1], cc[, 3], grid)$y
    err <- rep_len(err, length(c14))
    dens <- lapply(seq_along(c14), function(i) {
      stats::dnorm(c14[i], mu, sqrt(err[i]^2 + sg^2))
    })
  } else {
    if (is.null(age) || is.null(sd)) {
      stop("Give `age` and `sd`, or `c14` and `err`.", call. = FALSE)
    }
    sd <- rep_len(sd, length(age))
    dens <- lapply(seq_along(age), function(i) {
      lo <- max(0, age[i] - 5 * sd[i])
      g <- seq(lo, age[i] + 5 * sd[i], by = step)
      attr(g, "p") <- stats::dnorm(g, age[i], sd[i])
      g
    })
    grid <- NULL
  }
  out <- lapply(seq_along(dens), function(i) {
    if (is.null(grid)) {
      g <- as.vector(dens[[i]])
      p <- attr(dens[[i]], "p")
    } else {
      g <- grid
      p <- dens[[i]]
    }
    p[!is.finite(p)] <- 0
    if (sum(p) == 0) return(NULL)
    w <- tapply(p, slice_fun(g), sum)
    w <- w / sum(w)
    w <- w[w >= min_weight]
    data.frame(id = i, slice = as.numeric(names(w)), weight = unname(w / sum(w)))
  })
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

#' CHELSA-TraCE21k time-slice ID of an age
#'
#' The century IDs of CHELSA-TraCE21k: ID 20 = 1900-1990 CE (0 ka BP),
#' ID 0 = 100-1 BCE (2 ka BP), ID -200 = 22 ka BP; i.e.
#' `ID = round((2000 - age) / 100)`, limited to -200..20.
#'
#' @param age_bp Ages in calendar years BP.
#' @return Integer time-slice IDs.
#' @references Karger, D.N., Nobis, M.P., Normand, S., Graham, C.H.,
#'   Zimmermann, N.E. (2023) CHELSA-TraCE21k - high-resolution (1 km)
#'   downscaled transient temperature and precipitation data since the Last
#'   Glacial Maximum. *Climate of the Past* 19, 439-456.
#'   \doi{10.5194/cp-19-439-2023}
#' @export
#' @examples
#' trace21k_id(c(0, 2000, 12000, 30000))
trace21k_id <- function(age_bp) {
  as.integer(pmax(-200, pmin(20, round((2000 - age_bp) / 100))))
}

#' One fossil record per site and time bin
#'
#' Summarises usable samples (`FLAG == "ok"`) into site x time-bin records
#' (e.g. per millennium), so that one long core does not dominate a
#' validation score. Each record keeps its age window and time-slice range;
#' expand them to one row per slice with [site_bin_slices()] for
#' [temporal_validation()].
#'
#' @param records Output of [neotoma_records()].
#' @param bin_years Width of the time bins (years).
#' @param periods Upper age limits of named periods (see [age_to_period()]).
#' @return A data.frame with `RECORD` (site_bin id), `SITEID`, `SITENAME`,
#'   `LAT`, `LON`, `BIN`, `N_SAMPLES`, `RECORD_TYPE` (macrofossil if any
#'   sample is), `TAXA`, `AGE_MEAN`, `AGE_MIN`, `AGE_MAX`, `SLICE_MIN`,
#'   `SLICE_MAX`, `MAX_VALUE` and `PERIOD`.
#' @export
#' @examples
#' smp <- data.frame(siteid = "1", sitename = "A", lat = 47, long = 11,
#'                   variablename = "Dryas", value = c(2, 5, 1),
#'                   age = c(12100, 12600, 15400),
#'                   agetype = "Calendar years BP")
#' fossil_site_bins(neotoma_records(smp, "^Dryas", calibrate_c14 = FALSE))
fossil_site_bins <- function(records, bin_years = 1000,
                             periods = c(Holocene = 11700,
                                         Lateglacial = 14700,
                                         Glacial = Inf)) {
  ok <- records[records$FLAG %in% "ok", , drop = FALSE]
  if (!nrow(ok)) stop("No usable records (FLAG == \"ok\").", call. = FALSE)
  ok$BIN <- floor(ok$AGE / bin_years) * bin_years
  key <- paste(ok$SITEID, ok$BIN, sep = "_")
  out <- do.call(rbind, lapply(split(seq_len(nrow(ok)), key), function(i) {
    x <- ok[i, , drop = FALSE]
    data.frame(RECORD = paste(x$SITEID[1], x$BIN[1], sep = "_"),
               SITEID = x$SITEID[1], SITENAME = x$SITENAME[1],
               LAT = x$LAT[1], LON = x$LON[1], BIN = x$BIN[1],
               N_SAMPLES = nrow(x),
               RECORD_TYPE = if (any(x$RECORD_TYPE == "macrofossil"))
                 "macrofossil" else "pollen",
               TAXA = paste(sort(unique(x$TAXON)), collapse = "; "),
               AGE_MEAN = mean(x$AGE), AGE_MIN = min(x$AGE_MIN),
               AGE_MAX = max(x$AGE_MAX), SLICE_MIN = min(x$SLICE_MIN),
               SLICE_MAX = max(x$SLICE_MAX), MAX_VALUE = max(x$VALUE),
               stringsAsFactors = FALSE)
  }))
  out$PERIOD <- age_to_period(out$AGE_MEAN, periods)
  out <- out[order(-out$BIN, out$SITEID), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Expand fossil site-bins to one row per climate time slice
#'
#' Each site-bin covers the time slices from `SLICE_MIN` to `SLICE_MAX`; the
#' result has one row per record and slice, ready to receive model
#' predictions under each slice's climate for [temporal_validation()].
#'
#' @param site_bins Output of [fossil_site_bins()].
#' @return A data.frame with `record`, `slice`, `lon`, `lat` and `period`.
#' @export
#' @examples
#' sb <- data.frame(RECORD = "s1_12000", LON = 11, LAT = 47, SLICE_MIN = -105,
#'                  SLICE_MAX = -102, PERIOD = "Lateglacial")
#' site_bin_slices(sb)
site_bin_slices <- function(site_bins) {
  rows <- lapply(seq_len(nrow(site_bins)), function(i) {
    sl <- seq(site_bins$SLICE_MIN[i], site_bins$SLICE_MAX[i])
    data.frame(record = site_bins$RECORD[i], slice = sl,
               lon = site_bins$LON[i], lat = site_bins$LAT[i],
               period = if ("PERIOD" %in% names(site_bins))
                 site_bins$PERIOD[i] else NA_character_,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
