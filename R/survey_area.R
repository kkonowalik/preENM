# Where was the species looked for? The survey area of a target group -----------

#' Where was the species looked for? The survey area of a target group
#'
#' **In plain words.** Background points and pseudo-absences say "the
#' species could have been recorded here but was not". That is only true
#' where someone looked. The records of a target group (related taxa
#' recorded in the same way, by the same people) show where people looked.
#' `survey_area()` draws the area they cover, so that M, and the background
#' drawn in it, can be kept to ground that was demonstrably surveyed.
#'
#' **Method.** The records of the target group (and, with `focal`, those of
#' the species, which are evidence of survey too) are thinned to one per
#' `thin_km` cell and buffered:
#'
#' * `"spacing"` (default): around every record, a circle as wide as the
#'   distance to its `k`-th nearest record, so the area follows where the
#'   group was recorded densely and reaches beyond its edge only by the
#'   local spacing of the records. A record with fewer than `k` others
#'   within `link_km` is isolated and keeps only a small circle
#'   (`min_km`): it shows that its own spot was visited, not the area
#'   around it. (A preENM method, in the spirit of Barbosa 2026.)
#'
#' or with the spatially adaptive buffers of Barbosa (2026), around
#' clusters of records linked at `link_km`:
#'
#' * `"adaptive"` (cluster mean distance): around each cluster, a buffer
#'   whose radius is the mean distance between its records, so extensive,
#'   well-recorded clusters reach further and isolated records keep only a
#'   small circle (`min_km`).
#' * `"adaptive_width"` (cluster width): the radius is half the width of
#'   the cluster, the narrowest band that holds its records; for elongated
#'   clusters along coasts, rivers or mountain ranges.
#' * `"adaptive_invdist"` (inverse distance): a buffer around every record
#'   whose radius grows with how close the other records are, needing no
#'   clusters.
#'
#' Barbosa's radii grow with the extent of a whole cluster (or of all the
#' records), and a target group usually forms one large cluster: its
#' buffer then reaches hundreds of kilometres beyond the records and
#' shows hardly any ground as unsurveyed. Use them for sparse target groups
#' or to compare; `"spacing"` stays close to the records.
#'
#' With `barrier`, clusters do not reach across barriers and the area is
#' cut at them (see [delimit_m()]). Holes are kept: an unrecorded hole
#' inside the area is not shown to be surveyed.
#'
#' **Why a target group.** Barbosa (2026) infers survey from the species'
#' own records. Ground that was surveyed but where the species was not
#' found is then left out, although it is exactly the background that shows
#' where the species is absent, so the background comes to resemble the
#' presences. The records of a target group show survey wherever it
#' happened, whether or not the species was found.
#'
#' **Status, assumptions and limits.** The adaptive buffers follow Barbosa
#' (2026); using them on a target group, and intersecting the result with
#' M ([delimit_m()] with `survey`), is a preENM method. It assumes that the
#' target group was recorded where and how the species would have been: check
#' it with [target_group_check()]. A target group recorded far more widely
#' than the species (e.g. common, conspicuous taxa) shows survey where the
#' species would not have been noticed. The clustering distance `link_km`
#' sets the scale: 100 km is the default of `fuzzySim::getRegion()`, not an
#' estimate from the data; [delimit_m()] uses the species' linking distance
#' L instead.
#'
#' **What to vary.** `method`, `link_km`, `mult` and the target group itself
#' (e.g. stricter or looser groups of taxa), and `k`: a larger `k` asks
#' for more records nearby before a record counts as part of surveyed
#' ground, and widens the circles where it does (`k = 5` is a preENM
#' default, not from the literature).
#'
#' @param target Records of the target group: a data.frame with coordinates
#'   (lon/lat or detected column names), a CSV path, an `sf` object or a
#'   [terra::SpatVector] of points.
#' @param focal Optional records of the species, added as evidence of
#'   survey (so that all of them lie inside the area).
#' @param method `"spacing"`, `"adaptive"`, `"adaptive_width"` or
#'   `"adaptive_invdist"`.
#' @param k For `"spacing"`: the neighbour whose distance sets the radius.
#' @param link_km Distance (km) within which records form one cluster (for
#'   `"spacing"`: within which a record needs `k` others not to count as
#'   isolated); `NULL` derives it from the records as the linking distance
#'   L of [linking_distance()].
#' @param thin_km Thinning cell size (km); 0 = no thinning.
#' @param mult Multiplier of the radii.
#' @param min_km Smallest radius (km), that of isolated records.
#' @param weight Scale each cluster's radius by its number of records
#'   relative to the largest cluster (not for `"adaptive_invdist"`).
#' @param barrier,barrier_km Optional barriers and the width given to
#'   barrier lines, as in [delimit_m()].
#' @param extent Optional `c(xmin, xmax, ymin, ymax)` in longitude/latitude.
#' @param crs Equal-area projection, or `"auto"` (as in [delimit_m()]).
#' @param coords,points_crs Coordinate columns and their CRS when `target`
#'   is a table.
#' @return An object of class `survey_area`: `area` (the surveyed area,
#'   `sfc` in `crs`), `m` (the underlying `m_area` object, with the thinned
#'   records and their clusters), `summary` (records, clusters, area) and
#'   `settings`. Use it with [delimit_m()] (`survey = `), [crop_to_m()]
#'   (`m = x$area`), [plot_survey_area()] and [write_m_area()] (`x$m`).
#' @references Barbosa, A.M. (2026) Spatially adaptive background
#'   delimitation strategies for species distribution models with unevenly
#'   surveyed occurrences. *Biodiversity Informatics* 20, 81-88.
#'   \doi{10.17161/bi.v20i1.25045}
#'
#'   Phillips, S.J., Dudik, M., Elith, J., Graham, C.H., Lehmann, A.,
#'   Leathwick, J., Ferrier, S. (2009) Sample selection bias and
#'   presence-only distribution models: implications for background and
#'   pseudo-absence data. *Ecological Applications* 19, 181-197.
#'   \doi{10.1890/07-2153.1}
#' @seealso [delimit_m()], [target_group_check()], [sample_background()]
#' @export
#' @examples
#' # a target group recorded well in the west, a few records in the east
#' set.seed(1)
#' target <- rbind(data.frame(lon = runif(300, 10, 14), lat = runif(300, 48, 52)),
#'                 data.frame(lon = runif(5, 18, 22), lat = runif(5, 48, 52)))
#' focal <- data.frame(lon = runif(40, 11, 13), lat = runif(40, 49, 51))
#' sv <- survey_area(target, focal = focal, link_km = 100, thin_km = 5)
#' sv
#' plot_survey_area(sv)
#' # M of the species cut to the surveyed area
#' m <- delimit_m(focal, link_km = 150, thin_km = 5, method = "buffer",
#'                buffer_km = 200, survey = sv)
#' m
survey_area <- function(target, focal = NULL,
                        method = c("spacing", "adaptive", "adaptive_width",
                                   "adaptive_invdist"),
                        k = 5, link_km = 100, thin_km = 10, mult = 1,
                        min_km = 1,
                        weight = FALSE, barrier = NULL, barrier_km = 1,
                        extent = NULL, crs = "auto", coords = NULL,
                        points_crs = "EPSG:4326") {
  method <- match.arg(method)
  tg <- lonlat_of(target, coords, points_crs)
  df <- data.frame(lon = tg[, 1], lat = tg[, 2], source = "target",
                   stringsAsFactors = FALSE)
  n_focal <- 0L
  if (!is.null(focal)) {
    fc <- lonlat_of(focal, NULL, points_crs)
    n_focal <- nrow(fc)
    df <- rbind(df, data.frame(lon = fc[, 1], lat = fc[, 2],
                               source = "focal", stringsAsFactors = FALSE))
  }
  prep <- m_prepare(df, extent = extent, exclude = NULL, thin_km = thin_km,
                    group = NULL, priority = NULL, priority_col = "source",
                    crs = crs, coords = c("lon", "lat"),
                    points_crs = "EPSG:4326")
  lk <- suppressWarnings(m_linking(prep, link_km = link_km,
                                   link_search = c(100, 600),
                                   link2_max_km = 1000,
                                   link_fallback = "upper"))
  m <- m_build(prep, lk, method = method,
               adaptive = list(mult = mult, weight = weight, min_km = min_km,
                               k = k),
               closing_km = 0, fill_holes = FALSE, barrier = barrier,
               barrier_km = barrier_km)
  cl <- m$points$cluster
  sz <- tabulate(cl)
  summ <- list(n_target = nrow(tg), n_focal = n_focal,
               n_thinned = nrow(m$points), n_clusters = max(cl),
               largest_share = max(sz) / sum(sz),
               singletons = sum(sz == 1),
               area_km2 = geom_area(m$m) / 1e6, L = lk$L,
               L_source = lk$L_source)
  if (method == "spacing") {
    rad <- spacing_radii(m$points$x, m$points$y, k = k, max_km = lk$L)
    summ$singletons <- sum(rad == 0)
    summ$median_radius_km <- if (any(rad > 0)) stats::median(rad[rad > 0]) /
      1000 else 0
  }
  structure(list(area = m$m, m = m, summary = summ,
                 settings = list(method = method, k = k, link_km = link_km,
                                 thin_km = thin_km, mult = mult,
                                 min_km = min_km, weight = weight,
                                 barrier = !is.null(barrier),
                                 crs = prep$crs)),
            class = "survey_area")
}

# Longitude and latitude of points given in any supported form (internal)
lonlat_of <- function(x, coords = NULL, points_crs = "EPSG:4326") {
  if (is.character(x) && length(x) == 1) x <- read_any_csv(x)
  v <- if (is.data.frame(x) && !inherits(x, "sf")) {
    xy <- if (is.null(coords)) guess_coords(names(x)) else coords
    lon <- as_number(x[[xy[1]]])
    lat <- as_number(x[[xy[2]]])
    ok <- !is.na(lon) & !is.na(lat)
    terra::vect(cbind(lon[ok], lat[ok]), crs = points_crs)
  } else as_points(x, coords, points_crs)
  if (!nrow(v)) stop("No records with coordinates.", call. = FALSE)
  terra::crds(terra::project(v, "EPSG:4326"))
}

# Is `x` a set of points (records) rather than polygons? (internal)
is_point_input <- function(x) {
  if (is.data.frame(x) && !inherits(x, "sf")) return(TRUE)
  if (is.character(x) && length(x) == 1 && grepl("\\.csv$", x)) return(TRUE)
  if (inherits(x, "SpatVector")) return(terra::geomtype(x) == "points")
  if (inherits(x, c("sf", "sfc"))) {
    return(all(as.character(sf::st_geometry_type(x)) %in%
                 c("POINT", "MULTIPOINT")))
  }
  FALSE
}

# The survey area for delimit_m(survey = ) (internal): a survey_area
# object, target-group records (clustered at the species' L) or polygons
survey_input <- function(survey, prep, lk, method, crs, barrier,
                         barrier_km) {
  if (inherits(survey, "survey_area")) {
    return(list(area = union_geom(sf::st_transform(survey$area, crs)),
                 source = "survey_area object", object = survey))
  }
  if (is_point_input(survey)) {
    obj <- survey_area(survey, focal = prep$all[c("lon", "lat")],
                       method = method, link_km = lk$L,
                       thin_km = prep$thin_km, crs = crs, barrier = barrier,
                       barrier_km = barrier_km)
    return(list(area = obj$area, source = "target-group records",
                object = obj))
  }
  list(area = union_geom(sf::st_transform(as_sfc(survey, "survey"), crs)),
       source = "polygons", object = NULL)
}

#' @export
print.survey_area <- function(x, ...) {
  s <- x$summary
  st <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  f <- function(v) formatC(round(v), format = "d", big.mark = " ")
  pct <- function(v) paste0(formatC(100 * v, format = "f",
                                    digits = if (v < 0.01) 1 else 0), "%")
  cat("Survey area of a target group (", st$method, ")\n\nIN SHORT\n",
      sep = "")
  rec_txt <- paste0(f(s$n_target), " records", if (s$n_focal) paste0(
    " and ", f(s$n_focal), " of the species"), ", ", f(s$n_thinned),
    " ", thin_label(st$thin_km))
  if (st$method == "spacing") {
    say(paste0("The target group shows survey over ", f(s$area_km2),
               " km2: ", rec_txt, ". Each record covers the distance to ",
               "its ", st$k, "th nearest record (median ",
               round(s$median_radius_km), " km); ", s$singletons,
               " isolated record", if (s$singletons != 1) "s", ", with ",
               "fewer than ", st$k, " others within ", round(s$L), " km, ",
               "keep only a circle of ", st$min_km, " km."))
  } else {
    say(paste0("The target group shows survey over ", f(s$area_km2),
               " km2: ", rec_txt, ", in ", s$n_clusters, " cluster",
               if (s$n_clusters != 1) "s", " of records within ",
               round(s$L), " km of one another. The largest cluster holds ",
               pct(s$largest_share), " of them, and ", s$singletons,
               " isolated record", if (s$singletons != 1) "s",
               " keep only a circle of ", st$min_km, " km."))
    if (s$largest_share > 0.8) {
      say(paste0("Most records form one cluster, whose radius grows with its ",
                 "whole extent: the area may reach far beyond the records. ",
                 "method = \"spacing\" stays close to them."))
    }
  }
  if (s$n_focal) {
    say("The species' own records were added as evidence of survey, so all of them lie inside the area.")
  }
  if (s$n_thinned < 20) {
    say(paste0("With only ", s$n_thinned, " thinned records the survey area ",
               "rests on little evidence: a larger or longer-recorded ",
               "target group would show survey better."))
  }
  say(paste0("Use it with delimit_m(survey = ) to keep the part of M that ",
             "was surveyed, so that background points are drawn only where ",
             "the species could have been recorded. Check first that the ",
             "target group was recorded like the species ",
             "(target_group_check())."))
  cat("\n")
  cat("", strwrap(paste0(
    if (st$method == "spacing") "Isolated: fewer than k records within " else
      "Clusters: records linked at ", round(s$L), " km",
    if (identical(s$L_source, "user") && isTRUE(st$link_km == 100))
      " (the default clustering distance of fuzzySim::getRegion(), not an estimate from the data)"
    else "", ". Radii: ",
    switch(st$method,
           spacing = paste0("the distance to the ", st$k, "th nearest record (k = ", st$k, ", a preENM default, not from the literature)"),
           adaptive = "the mean distance between the records of a cluster",
           adaptive_width = "half the width of a cluster (the narrowest band holding its records)",
           adaptive_invdist = "each record's proximity to the others times the mean distance between records"),
    if (st$mult != 1) paste0(", times ", st$mult) else "",
    if (st$method == "spacing") "; a preENM method in the spirit of the adaptive buffers of Barbosa (2026)" else "; spatially adaptive buffers after Barbosa (2026), applied to a target group",
    ". Holes are kept: they were not shown to be surveyed."),
    width = 76), sep = "\n")
  invisible(x)
}

#' Plot the survey area of a target group
#'
#' The area shown to be surveyed by [survey_area()], with the thinned
#' records of the target group and of the species, and optionally the
#' outline of an accessible area M.
#'
#' @param x A `survey_area` object.
#' @param m Optional `m_area` object from [delimit_m()], drawn as an
#'   outline.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to; the format follows the
#'   extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @references Barbosa, A.M. (2026) Spatially adaptive background
#'   delimitation strategies for species distribution models with unevenly
#'   surveyed occurrences. *Biodiversity Informatics* 20, 81-88.
#'   \doi{10.17161/bi.v20i1.25045}
#' @export
#' @examples
#' # see ?survey_area
plot_survey_area <- function(x, m = NULL, base_size = 11, file = NULL,
                             width = 2100, height = 1800) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "survey_area")) {
    stop("`x` must come from survey_area().", call. = FALSE)
  }
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  crs <- x$settings$crs
  pts <- x$m$points
  n_t <- sum(pts$source == "target")
  n_f <- sum(pts$source == "focal")
  lv <- c(paste0("Target group (", n_t, " thinned records)"),
          paste0("Species (", n_f, " thinned records)"))
  pts$who <- factor(ifelse(pts$source == "focal", lv[2], lv[1]), lv)
  ps <- sf::st_as_sf(pts[c("x", "y", "who")], coords = c("x", "y"),
                     crs = crs)
  area_lab <- paste0("Surveyed area (",
                     formatC(round(x$summary$area_km2), format = "d",
                             big.mark = " "), " km2)")
  g <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = sf::st_sf(what = area_lab, geometry = x$area),
                     ggplot2::aes(fill = .data$what), colour = "#1b7837",
                     linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = stats::setNames("#d9f0d3",
                                                        area_lab),
                               name = NULL)
  if (!is.null(m)) {
    check_m(m)
    g <- g + ggplot2::geom_sf(data = sf::st_sf(
      what = "M", geometry = sf::st_transform(m$m, crs)),
      fill = NA, colour = ink, linetype = "dashed", linewidth = 0.5)
  }
  g + ggplot2::geom_sf(data = ps, ggplot2::aes(colour = .data$who),
                       size = 0.9) +
    ggplot2::scale_colour_manual(values = stats::setNames(
      c("#7570b3", "#d95f02"), lv), name = NULL, drop = FALSE) +
    ggplot2::labs(title = "Area shown to be surveyed by a target group",
                  subtitle = paste0(
                    if (x$settings$method == "spacing") paste0(
                      "Circles to the ", x$settings$k, "th nearest record; ",
                      x$summary$singletons, " isolated records") else
                      paste0(x$summary$n_clusters, " clusters of records ",
                             "within ", round(x$summary$L), " km; ",
                             x$settings$method, " buffers"),
                    if (!is.null(m)) "\ndashed: accessible area M" else "")) +
    theme_enm(base_size, ink, muted) +
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
}
