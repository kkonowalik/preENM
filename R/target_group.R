# Does a target group share the focal species' observation process?

#' Does the target group share the focal species' observation process?
#'
#' A target-group background corrects sampling bias only if the records of
#' the target group were collected in the same way as those of the focal
#' species: in the same places, in the same years, by the same kind of
#' recording (Phillips et al. 2009). A group recorded mostly as herbarium
#' specimens is a poor target for citizen-science observations, and a group
#' recorded mainly before 1950 for recent records. `target_group_check()`
#' compares the two sets of records on the three accounts:
#'
#' * **Space:** the share of focal records whose grid cell (`grid_km`, in
#'   an equal-area projection) also holds target records, and the distance
#'   from each focal record to the nearest target record.
#' * **Time** (`year`): the Kolmogorov-Smirnov distance between the
#'   distributions of years, and the share of focal records within the 5th
#'   to 95th percentile of the target's years.
#' * **Kind of record** (`basis`, e.g. GBIF `basisOfRecord`): the total
#'   variation distance between the shares of each kind (0 = the same mix,
#'   1 = no kind in common).
#'
#' **Status and limits.** A preENM check of an assumption of the
#' target-group method (Phillips et al. 2009). It compares where, when and
#' how records were made, not who made them or with what effort; matching
#' on these three does not prove the same observation process, but a clear
#' mismatch shows a different one. The grades (space: at least 90% / 70% of
#' focal records in cells with target records; time: KS distance at most
#' 0.2 / 0.4; kind of record: distance at most 0.2 / 0.4) are preENM
#' defaults, not from the literature. **What to vary.** `grid_km` (a
#' coarse grid hides gaps that a fine one shows) and the definition of the
#' target group (genus, family, recorders).
#'
#' @param focal,target Records of the focal species and of the target group:
#'   data frames with coordinates (and optionally year and basis columns),
#'   CSV paths, `sf` or `SpatVector`. The focal records may be part of the
#'   target group.
#' @param year,basis Column names of the year and the kind of record (set
#'   to `NULL` to skip a comparison; skipped when a column is missing).
#' @param grid_km Cell size (km) of the grid for the spatial comparison.
#' @param coords Coordinate columns (guessed if `NULL`).
#' @param points_crs CRS of the coordinates.
#' @return An object of class `target_group_check`: `summary` (one row per
#'   account: `measure`, `value`, `grade`), `years` and `basis` (the
#'   distributions compared, or `NULL`), `distance_km` (nearest target
#'   record for each focal record) and `settings`.
#' @seealso [sample_background()] with `method = "target_group"`,
#'   [gbif_target_group_sql()]
#' @references Phillips, S.J., Dudik, M., Elith, J., Graham, C.H.,
#'   Lehmann, A., Leathwick, J., Ferrier, S. (2009) Sample selection bias and
#'   presence-only distribution models: implications for background and
#'   pseudo-absence data. *Ecological Applications* 19, 181-197.
#'   \doi{10.1890/07-2153.1}
#' @examples
#' set.seed(1)
#' target <- data.frame(lon = runif(2000, 10, 20), lat = runif(2000, 45, 50),
#'                      year = sample(1950:2020, 2000, replace = TRUE),
#'                      basisOfRecord = sample(c("HUMAN_OBSERVATION",
#'                                               "PRESERVED_SPECIMEN"), 2000,
#'                                             replace = TRUE))
#' focal <- target[sample(2000, 150), ]
#' target_group_check(focal, target)
#' # a focal species recorded recently by observers only
#' focal2 <- focal
#' focal2$year <- sample(2010:2024, 150, replace = TRUE)
#' focal2$basisOfRecord <- "HUMAN_OBSERVATION"
#' tg <- target_group_check(focal2, target)
#' tg
#' plot_target_group(tg)
#' @export
target_group_check <- function(focal, target, year = "year",
                               basis = "basisOfRecord", grid_km = 10,
                               coords = NULL, points_crs = "EPSG:4326") {
  read <- function(x) {
    if (is.character(x) && length(x) == 1) x <- read_any_csv(x)
    if (inherits(x, c("sf", "SpatVector"))) {
      v <- as_points(x, coords, points_crs)
      d <- as.data.frame(v)
      xy <- terra::crds(terra::project(v, "EPSG:4326"))
    } else {
      d <- as.data.frame(x)
      v <- as_points(d, coords, points_crs)
      cc <- if (is.null(coords)) guess_coords(names(d)) else coords
      ok <- !is.na(as_number(d[[cc[1]]])) & !is.na(as_number(d[[cc[2]]]))
      d <- d[ok, , drop = FALSE]
      xy <- terra::crds(terra::project(v, "EPSG:4326"))
    }
    list(d = d, xy = xy)
  }
  f <- read(focal)
  g <- read(target)
  if (nrow(f$xy) < 2 || nrow(g$xy) < 2) {
    stop("Both sets need at least two records with coordinates.",
         call. = FALSE)
  }
  # space: cells of one grid for both sets, and the nearest target record
  all_xy <- rbind(f$xy, g$xy)
  km <- to_km(all_xy, TRUE)
  cells <- paste(floor(km[, 1] / grid_km), floor(km[, 2] / grid_km))
  fc <- cells[seq_len(nrow(f$xy))]
  gc <- cells[-seq_len(nrow(f$xy))]
  in_target <- fc %in% gc
  nn <- nearest_km(km[seq_len(nrow(f$xy)), , drop = FALSE],
                   km[-seq_len(nrow(f$xy)), , drop = FALSE])
  grade <- function(v, good, fair, higher = TRUE) {
    if (is.na(v)) return(NA_character_)
    if (higher) {
      if (v >= good) "same" else if (v >= fair) "partly the same" else
        "different"
    } else {
      if (v <= good) "same" else if (v <= fair) "partly the same" else
        "different"
    }
  }
  rows <- list(data.frame(
    account = "space", measure = "share of focal records in cells with target records",
    value = mean(in_target), grade = grade(mean(in_target), 0.9, 0.7)))
  years <- NULL
  if (!is.null(year) && year %in% names(f$d) && year %in% names(g$d)) {
    fy <- as_number(f$d[[year]])
    gy <- as_number(g$d[[year]])
    fy <- fy[is.finite(fy)]
    gy <- gy[is.finite(gy)]
    if (length(fy) >= 2 && length(gy) >= 2) {
      ks <- suppressWarnings(stats::ks.test(fy, gy)$statistic[[1]])
      q <- stats::quantile(gy, c(0.05, 0.95), names = FALSE)
      rows[[2]] <- data.frame(
        account = "time", measure = "Kolmogorov-Smirnov distance of years",
        value = ks, grade = grade(ks, 0.2, 0.4, higher = FALSE))
      years <- list(focal = fy, target = gy,
                    within_target_range = mean(fy >= q[1] & fy <= q[2]),
                    median = c(focal = stats::median(fy),
                               target = stats::median(gy)))
    }
  }
  basis_tab <- NULL
  if (!is.null(basis) && basis %in% names(f$d) && basis %in% names(g$d)) {
    fb <- as.character(f$d[[basis]])
    gb <- as.character(g$d[[basis]])
    fb[is.na(fb) | !nzchar(fb)] <- "unknown"
    gb[is.na(gb) | !nzchar(gb)] <- "unknown"
    lev <- sort(unique(c(fb, gb)))
    pf <- as.vector(table(factor(fb, lev))) / length(fb)
    pg <- as.vector(table(factor(gb, lev))) / length(gb)
    tvd <- 0.5 * sum(abs(pf - pg))
    rows[[length(rows) + 1]] <- data.frame(
      account = "kind of record",
      measure = "total variation distance of record kinds",
      value = tvd, grade = grade(tvd, 0.2, 0.4, higher = FALSE))
    basis_tab <- data.frame(basis = lev, focal = pf, target = pg)
  }
  structure(list(summary = do.call(rbind, rows), years = years,
                 basis = basis_tab, distance_km = nn,
                 settings = list(n_focal = nrow(f$xy), n_target = nrow(g$xy),
                                 grid_km = grid_km)),
            class = "target_group_check")
}

#' @export
print.target_group_check <- function(x, digits = 2, ...) {
  s <- x$settings
  sm <- x$summary
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Target group check: ", s$n_focal, " focal and ", s$n_target,
      " target records\n\nIN SHORT\n", sep = "")
  bad <- sm[sm$grade == "different", , drop = FALSE]
  mid <- sm[sm$grade == "partly the same", , drop = FALSE]
  if (!nrow(bad) && !nrow(mid)) {
    say(paste0("The target group was recorded where, when and how the ",
               "focal species was: a target-group background can correct ",
               "the focal species' sampling bias."))
  } else {
    if (nrow(bad)) {
      say(paste0("The target group was recorded differently in ",
                 paste(bad$account, collapse = " and "), ": its records ",
                 "do not show the focal species' observation process, and ",
                 "a target-group background may add a bias instead of ",
                 "removing one. Choose a group recorded like the focal ",
                 "species, or compare with other backgrounds."))
    }
    if (nrow(mid)) {
      say(paste0("Partly different in ", paste(mid$account,
                                                collapse = " and "),
                 ": check the details below."))
    }
  }
  sp <- sm$value[sm$account == "space"]
  say(paste0(round(100 * sp), "% of the focal records lie in ", s$grid_km,
             " km cells with target records; median distance to the ",
             "nearest target record ",
             signif(stats::median(x$distance_km), 2), " km."))
  if (!is.null(x$years)) {
    say(paste0("Median year: focal ", x$years$median[1], ", target ",
               x$years$median[2], "; ",
               round(100 * x$years$within_target_range), "% of the focal ",
               "records fall within the target's 5th-95th percentile of ",
               "years."))
  }
  cat("\n")
  show <- sm
  show$value <- round(show$value, digits)
  print(show, row.names = FALSE)
  cat("", strwrap(paste0(
    "Grades: space same at >= 90% of focal records in cells with target ",
    "records, partly at >= 70%; time and kind of record same at a distance ",
    "<= 0.2, partly at <= 0.4. preENM defaults, not from the literature. ",
    "Matching where, when and how does not prove the same observation ",
    "process; a mismatch shows a different one."), width = 76), sep = "\n")
  invisible(x)
}

#' Plot a target group check
#'
#' The years of the focal and the target records (`type = "years"`) or the
#' shares of each kind of record (`type = "basis"`).
#'
#' @param x A `target_group_check` object.
#' @param type `"years"` or `"basis"`.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
#'   `c("fig.png", "fig.pdf")`; the format follows the extension, and a
#'   name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @seealso [target_group_check()]
#' @references Phillips, S.J., Dudik, M., Elith, J., Graham, C.H.,
#'   Lehmann, A., Leathwick, J., Ferrier, S. (2009) Sample selection bias and
#'   presence-only distribution models: implications for background and
#'   pseudo-absence data. *Ecological Applications* 19, 181-197.
#'   \doi{10.1890/07-2153.1}
#' @examples
#' # see ?target_group_check
#' @export
plot_target_group <- function(x, type = c("years", "basis"), base_size = 11,
                              file = NULL, width = 2100, height = 1200) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "target_group_check")) {
    stop("`x` must come from target_group_check().", call. = FALSE)
  }
  type <- match.arg(type)
  s <- x$settings
  col <- c(focal = "#d95f02", target = "#1b9e77")
  if (type == "years") {
    if (is.null(x$years)) stop("No years were compared.", call. = FALSE)
    d <- rbind(data.frame(set = "focal", year = x$years$focal),
               data.frame(set = "target", year = x$years$target))
    lab <- c(focal = sprintf("focal (n = %s)", length(x$years$focal)),
             target = sprintf("target group (n = %s)",
                              length(x$years$target)))
    return(ggplot2::ggplot(d, ggplot2::aes(x = .data$year,
                                           colour = .data$set)) +
      ggplot2::geom_density(linewidth = 0.8) +
      ggplot2::scale_colour_manual(values = col, labels = lab, name = NULL) +
      ggplot2::labs(x = "Year", y = "Density",
                    title = "Years of the focal and the target records") +
      theme_enm(base_size, "#2b2b2b", "#6b6b6b") +
      ggplot2::theme(legend.position = "bottom"))
  }
  if (is.null(x$basis)) stop("No kinds of record were compared.",
                             call. = FALSE)
  b <- x$basis
  d <- rbind(data.frame(set = "focal", basis = b$basis, share = b$focal),
             data.frame(set = "target", basis = b$basis, share = b$target))
  d$label <- share_label(d$share)
  lab <- c(focal = sprintf("focal (n = %s)", s$n_focal),
           target = sprintf("target group (n = %s)", s$n_target))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$share, y = .data$basis,
                                  fill = .data$set)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8),
                      width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label),
                       position = ggplot2::position_dodge(width = 0.8),
                       hjust = -0.1, size = base_size / 3.5) +
    ggplot2::scale_fill_manual(values = col, labels = lab, name = NULL) +
    ggplot2::scale_x_continuous(labels = function(v) paste0(100 * v, "%"),
                                expand = ggplot2::expansion(c(0, 0.15))) +
    ggplot2::labs(x = "Share of records", y = NULL,
                  title = "Kinds of record of the focal and the target group") +
    theme_enm(base_size, "#2b2b2b", "#6b6b6b") +
    ggplot2::theme(legend.position = "bottom")
}
