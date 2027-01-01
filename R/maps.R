# Maps: borders on every map, a simple map of any raster, and a map of the
# records before and after filtering

#' Draw borders on the maps of preENM
#'
#' **In plain words.** A map of coloured cells is hard to read without
#' something that you recognise. Call `map_borders()` once with the outlines
#' of countries, coasts or regions, and every map that preENM draws
#' afterwards shows them, in the coordinate system of the map.
#'
#' @param land Polygons or lines to draw: an `sf` or `SpatVector` object, or
#'   the path of a spatial file, e.g. the countries from
#'   `geodata::world(path = tempdir())`. `NULL` stops drawing borders.
#' @param colour,linewidth Colour and width of the lines.
#' @return The former setting, invisibly, so that it can be put back with
#'   `map_borders(old)`. The setting lasts until the end of the R session.
#' @section Status:
#' A utility for drawing; it changes no result.
#' @section Assumptions and limits:
#' Borders are drawn on maps whose coordinate system is known. They show
#' where things are and make no statement on the legal status of a border.
#' @seealso [plot_map()].
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' # two simple "countries" that meet in the middle of the map
#' e <- as.vector(terra::ext(sim$env))
#' mid <- mean(e[1:2])
#' west <- terra::as.polygons(terra::ext(e[1], mid, e[3], e[4]),
#'                            crs = terra::crs(sim$env))
#' east <- terra::as.polygons(terra::ext(mid, e[2], e[3], e[4]),
#'                            crs = terra::crs(sim$env))
#' old <- map_borders(rbind(west, east))
#' plot_map(sim$env[[1]])
#' map_borders(old)
map_borders <- function(land, colour = "#4d4d4d", linewidth = 0.25) {
  old <- .preenm_env$borders
  if (is.null(land)) {
    .preenm_env$borders <- NULL
    return(invisible(old))
  }
  if (inherits(land, "map_borders")) {
    .preenm_env$borders <- land
    return(invisible(old))
  }
  g <- as_sfc(land, "land")
  g <- sf::st_transform(g, 4326)
  old_s2 <- suppressMessages(sf::sf_use_s2(FALSE))
  on.exit(suppressMessages(sf::sf_use_s2(old_s2)), add = TRUE)
  ty <- as.character(sf::st_geometry_type(g))
  poly <- ty %in% c("POLYGON", "MULTIPOLYGON", "GEOMETRYCOLLECTION")
  lines <- if (any(poly)) {
    p <- g[poly]
    if (any(ty == "GEOMETRYCOLLECTION")) {
      p <- sf::st_collection_extract(p, "POLYGON")
    }
    sf::st_cast(p, "MULTILINESTRING")
  }
  other <- g[ty %in% c("LINESTRING", "MULTILINESTRING")]
  if (length(other)) {
    other <- sf::st_cast(other, "MULTILINESTRING")
    lines <- if (is.null(lines)) other else c(lines, other)
  }
  if (!length(lines)) {
    stop("`land` must hold polygons or lines.", call. = FALSE)
  }
  .preenm_env$borders <- structure(list(land = g, lines = lines,
                                        colour = colour,
                                        linewidth = linewidth),
                                   class = "map_borders")
  invisible(old)
}

# The borders inside an extent (xmin, xmax, ymin, ymax) of a coordinate
# system, as a table of paths; NULL without borders (internal)
border_paths <- function(e, crs) {
  b <- .preenm_env$borders
  if (is.null(b) || !nzchar(crs) || any(!is.finite(e))) return(NULL)
  tryCatch(suppressWarnings(suppressMessages({
    old <- sf::sf_use_s2(FALSE)
    on.exit(suppressMessages(sf::sf_use_s2(old)), add = TRUE)
    crs <- sf::st_crs(crs)
    box <- sf::st_as_sfc(sf::st_bbox(c(xmin = e[[1]], ymin = e[[3]],
                                       xmax = e[[2]], ymax = e[[4]]),
                                     crs = crs))
    same <- isTRUE(sf::st_is_longlat(crs))
    l <- if (same) sf::st_set_crs(b$lines, NA) else {
      bb <- sf::st_bbox(sf::st_transform(
        sf::st_segmentize(box, max(e[2] - e[1], e[4] - e[3]) / 50), 4326))
      near <- sf::st_crop(b$lines, bb + c(-1, -1, 1, 1))
      near <- sf::st_segmentize(sf::st_set_crs(near, NA), 0.5)
      sf::st_set_crs(sf::st_transform(sf::st_set_crs(near, 4326), crs), NA)
    }
    l <- sf::st_crop(l, sf::st_bbox(sf::st_set_crs(box, NA)))
    l <- l[!sf::st_is_empty(l)]
    if (!length(l)) return(NULL)
    l <- sf::st_cast(l, "MULTILINESTRING")
    xy <- sf::st_coordinates(l)
    data.frame(x = xy[, 1], y = xy[, 2],
               part = paste(xy[, "L1"], xy[, "L2"]))
  })), error = function(err) NULL)
}

# A layer with the borders for a map in the given extent (internal);
# `unit` divides the coordinates (1000 for maps in km)
border_layer <- function(e, crs, unit = 1) {
  d <- border_paths(e, crs)
  if (is.null(d)) return(NULL)
  d$x <- d$x / unit
  d$y <- d$y / unit
  b <- .preenm_env$borders
  ggplot2::geom_path(data = d, ggplot2::aes(.data$x, .data$y,
                                            group = .data$part),
                     inherit.aes = FALSE, colour = b$colour,
                     linewidth = b$linewidth, show.legend = FALSE)
}

# Borders and coordinate system for the map of a raster (internal)
map_coord <- function(r, ...) {
  list(border_layer(as.vector(terra::ext(r)), terra::crs(r)),
       if (isTRUE(terra::is.lonlat(r))) ggplot2::coord_quickmap(...) else
         ggplot2::coord_equal(...))
}

# The same for a map drawn with geom_sf(): `...` are the geometries shown, all
# in the coordinate system of the map (internal)
border_around <- function(...) {
  g <- list(...)
  g <- g[!vapply(g, is.null, TRUE)]
  b <- vapply(g, function(v) as.numeric(sf::st_bbox(v)), numeric(4))
  e <- c(min(b[1, ]), max(b[3, ]), min(b[2, ]), max(b[4, ]))
  pad <- 0.05 * max(e[2] - e[1], e[4] - e[3])
  border_layer(e + c(-pad, pad, -pad, pad), sf::st_crs(g[[1]])$wkt)
}

# The same for a map of points (internal)
point_coord <- function(x, y, lonlat, crs = if (lonlat) "EPSG:4326" else "") {
  pad <- function(v) {
    r <- range(v, na.rm = TRUE)
    r + c(-1, 1) * 0.04 * max(diff(r), 1e-9)
  }
  list(border_layer(c(pad(x), pad(y)), crs),
       if (lonlat) ggplot2::coord_quickmap() else ggplot2::coord_equal())
}

# The land to draw below a map: that of the user, else that of map_borders()
# (internal)
land_or_borders <- function(land) {
  if (is.null(land) && !is.null(.preenm_env$borders)) {
    return(.preenm_env$borders$land)
  }
  land
}

#' A simple map
#'
#' **In plain words.** Draws any raster as a map: a prediction, a predictor, a
#' difference between two predictions or a map of classes. Points can be added
#' on top, and the borders given to [map_borders()] are drawn too. Several
#' layers become several panels.
#'
#' @param x A `SpatRaster` with one or more layers.
#' @param points Optional points to add: a data.frame with coordinates, an
#'   `sf` or `SpatVector` object, or a result of [filter_occurrences()] or
#'   [thin_by_cell()].
#'   Points beyond the edge of the raster are not drawn. A named list of
#'   several sets of points, e.g. two backgrounds, gives one panel per set on
#'   the same (single-layer) map.
#' @param group Optional name of a column of `points` that sets their colour
#'   and shape.
#' @param type `"value"` for a scale from low to high, `"difference"` for a
#'   scale with its middle at zero (e.g. future minus today: brown is less,
#'   green is more).
#' @param title,subtitle,legend Title, subtitle and name of the colour scale.
#' @param labels Names of the panels; the names of the layers by default.
#' @param common `TRUE`: all panels share one colour scale, so that colours
#'   can be compared. `FALSE`: each panel has its own, for layers in different
#'   units.
#' @param colours Optional colours, from low to high (or one per class).
#' @param limits Optional lowest and highest value of the colour scale; values
#'   beyond them get the colour of the limit.
#' @param grey Optional `SpatRaster` on the same grid that is `TRUE` (or 1)
#'   where the cells are drawn in grey instead of their value, e.g. where a
#'   projection meets conditions that the models have not seen. One layer, or
#'   one per layer of `x`. Say in the `subtitle` what grey means.
#' @param max_cells Largest number of cells drawn per layer; larger rasters
#'   are drawn from a regular sample.
#' @param point_size Size of the points.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"`; the
#'   format follows the extension, and a name without extension is saved as
#'   PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at 300
#'   pixels per inch).
#' @return A ggplot object; for several layers with `common = FALSE`,
#'   invisibly a list of them, drawn side by side.
#' @section Status:
#' A utility for drawing.
#' @seealso [map_borders()] to add borders to all maps.
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' plot_map(sim$models[[1]], points = sim$presence, legend = "Suitability")
#' # the difference between two models
#' plot_map(sim$models[[1]] - sim$models[[2]], type = "difference")
plot_map <- function(x, points = NULL, group = NULL,
                     type = c("value", "difference"), title = NULL,
                     subtitle = NULL, legend = NULL, labels = NULL,
                     common = TRUE, colours = NULL, limits = NULL,
                     grey = NULL, max_cells = 5e5, point_size = 0.8, base_size = 11,
                     file = NULL, width = 2100, height = 1650) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "SpatRaster")) {
    stop("`x` must be a SpatRaster.", call. = FALSE)
  }
  type <- match.arg(type)
  if (!is.null(grey)) {
    if (!inherits(grey, "SpatRaster") ||
        !terra::compareGeom(x, grey, stopOnError = FALSE) ||
        !terra::nlyr(grey) %in% c(1, terra::nlyr(x))) {
      stop("`grey` must be a SpatRaster on the grid of `x`, with one layer or ",
           "as many as `x`.", call. = FALSE)
    }
  }
  point_sets <- is.list(points) && !is.data.frame(points) &&
    is.null(attr(points, "class"))
  if (point_sets) {
    if (!length(points) || is.null(names(points)) ||
        any(!nzchar(names(points))) || anyDuplicated(names(points))) {
      stop("Give each set of points its own name, e.g. list(even = bg1, ",
           "effort = bg2).", call. = FALSE)
    }
    if (terra::nlyr(x) > 1) {
      stop("Several sets of points need a raster with one layer.",
           call. = FALSE)
    }
    x <- x[[rep(1, length(points))]]
    if (is.null(labels)) labels <- names(points)
  }
  n <- terra::nlyr(x)
  if (is.null(labels)) labels <- names(x)
  if (length(labels) != n) {
    stop("`labels` needs one name per layer (", n, ").", call. = FALSE)
  }
  labels <- make.unique(as.character(labels))
  if (n > 1 && !common) {
    p <- lapply(seq_len(n), function(i) {
      plot_map(x[[i]], if (point_sets) points[[i]] else points, group, type,
               title = labels[i], subtitle = subtitle, legend = legend,
               colours = colours, limits = limits,
               grey = if (is.null(grey)) NULL else
                 grey[[min(i, terra::nlyr(grey))]], max_cells = max_cells,
               point_size = point_size, base_size = base_size)
    })
    names(p) <- labels
    print_side_by_side(p)
    return(invisible(p))
  }
  classes <- all(terra::is.factor(x))
  if (terra::ncell(x) > max_cells) {
    x <- terra::spatSample(x, max_cells, method = "regular", as.raster = TRUE)
    if (!is.null(grey)) grey <- terra::resample(grey, x, method = "near")
  }
  xy <- terra::xyFromCell(x, seq_len(terra::ncell(x)))
  lev <- if (classes) unique(unlist(lapply(terra::cats(x), function(k) {
    as.character(k[[2]])
  })))
  d <- do.call(rbind, lapply(seq_len(n), function(i) {
    v <- if (classes) {
      as.character(terra::as.data.frame(x[[i]], na.rm = FALSE)[[1]])
    } else terra::values(x[[i]], mat = FALSE)
    d <- data.frame(x = xy[, 1], y = xy[, 2], layer = labels[i], value = v)
    d <- d[!is.na(v), , drop = FALSE]
    if (!is.null(grey)) {
      g <- terra::values(grey[[min(i, terra::nlyr(grey))]], mat = FALSE)
      d$value[g[!is.na(v)] %in% 1] <- NA
    }
    d
  }))
  if (!nrow(d)) stop("`x` has no cell with a value.", call. = FALSE)
  d$layer <- factor(d$layer, labels)
  if (classes) {
    d$value <- factor(d$value, lev)
  } else {
    d$value <- as.numeric(d$value)
    if (type == "difference" && is.null(limits)) {
      limits <- c(-1, 1) * max(abs(d$value), 1e-12, na.rm = TRUE)
    }
  }
  squish <- function(v, range, ...) pmin(pmax(v, range[1]), range[2])
  fill <- if (classes) {
    if (is.null(colours)) {
      colours <- if (length(lev) <= 8) c("#66c2a5", "#fc8d62", "#8da0cb",
                                         "#e78ac3", "#a6d854", "#ffd92f",
                                         "#e5c494", "#b3b3b3") else
        grDevices::hcl.colors(length(lev), "Set 3")
    }
    ggplot2::scale_fill_manual(values = stats::setNames(
      rep_len(colours, length(lev)), lev), name = legend, drop = FALSE,
      na.value = "#d2d2d0", na.translate = FALSE)
  } else if (!is.null(colours)) {
    ggplot2::scale_fill_gradientn(colours = colours, limits = limits,
                                  oob = squish, name = legend, na.value = "#d2d2d0")
  } else if (type == "difference") {
    ggplot2::scale_fill_distiller(palette = "BrBG", direction = 1,
                                  limits = limits, oob = squish,
                                  name = legend, na.value = "#d2d2d0")
  } else {
    ggplot2::scale_fill_distiller(palette = "YlGnBu", direction = 1,
                                  limits = limits, oob = squish,
                                  name = legend, na.value = "#d2d2d0")
  }
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y,
                                       fill = .data$value)) +
    geom_cells() + fill
  if (point_sets) {
    if (!is.null(group)) {
      stop("`group` needs a single set of points.", call. = FALSE)
    }
    for (i in seq_len(n)) {
      l <- map_points(points[[i]], NULL, x, point_size)
      l$data$layer <- factor(labels[i], labels)
      p <- p + l
    }
  } else if (!is.null(points)) {
    p <- p + map_points(points, group, x, point_size)
  }
  p <- p + map_coord(x) +
    ggplot2::labs(x = NULL, y = NULL, title = title, subtitle = subtitle) +
    theme_enm(base_size, "#3a3a38", "#8a8a86")
  if (n > 1) p <- p + ggplot2::facet_wrap(~layer)
  if (!isTRUE(terra::is.lonlat(x)) &&
      isTRUE(terra::linearUnits(x) == 1)) {
    km <- function(v) format(v / 1000, big.mark = " ", trim = TRUE,
                             scientific = FALSE)
    p <- p + ggplot2::scale_x_continuous(labels = km) +
      ggplot2::scale_y_continuous(labels = km) + ggplot2::labs(x = "km",
                                                               y = "km")
  }
  p
}

# Points on a map, in the coordinate system of the raster (internal)
map_points <- function(points, group, r, size) {
  src <- read_points(points)
  v <- src$points
  xy <- terra::crds(to_crs_of(v, r))
  e <- as.vector(terra::ext(r))
  on <- xy[, 1] >= e[1] & xy[, 1] <= e[2] & xy[, 2] >= e[3] & xy[, 2] <= e[4]
  if (!any(on)) stop("No point lies on the map.", call. = FALSE)
  xy <- xy[on, , drop = FALSE]
  d <- data.frame(x = xy[, 1], y = xy[, 2])
  if (is.null(group)) {
    return(ggplot2::geom_point(data = d, ggplot2::aes(.data$x, .data$y),
                               inherit.aes = FALSE, size = size,
                               colour = "#b2182b"))
  }
  if (!group %in% names(src$data)) {
    stop("Column not found in `points`: ", group, ".", call. = FALSE)
  }
  g <- src$data[[group]][on]
  cnt <- if (is.factor(g)) table(g) else sort(table(g), decreasing = TRUE)
  lab <- paste0(names(cnt), " (", as.vector(cnt), ")")
  d$group <- factor(lab[match(as.character(g), names(cnt))], lab)
  o <- outcome_symbols(length(lab))
  list(ggplot2::geom_point(data = d[order(d$group), , drop = FALSE],
                           ggplot2::aes(.data$x, .data$y,
                                        colour = .data$group,
                                        shape = .data$group),
                           inherit.aes = FALSE, size = size * 1.5),
       ggplot2::scale_colour_manual(values = stats::setNames(o$colour, lab),
                                    name = group),
       ggplot2::scale_shape_manual(values = stats::setNames(o$shape, lab),
                                   name = group))
}

# Colours (ColorBrewer Set1 and Dark2) and shapes for groups of points
outcome_symbols <- function(n) {
  list(colour = rep_len(c("#e41a1c", "#377eb8", "#4daf4a", "#984ea3",
                          "#ff7f00", "#a65628", "#f781bf", "#1b9e77",
                          "#e6ab02", "#666666"), n),
       shape = rep_len(c(16, 17, 15, 18, 3, 4, 8, 6, 1, 2), n))
}

#' Map of the records before and after filtering
#'
#' **In plain words.** Shows which records [filter_occurrences()] removed and
#' why. In the map "before", the records that stay are grey, and the removed
#' ones have a colour and a symbol for each reason. The map "after" holds only
#' the records that stay. Look at whether one region lost nearly all of its
#' records: a filter can remove a whole country because of the way its data
#' were published.
#'
#' @param x A result of [filter_occurrences()].
#' @param type `"both"` (side by side), `"before"` or `"after"`.
#' @param n_reasons Number of reasons shown one by one, the most frequent
#'   first; the rest is drawn as "other reasons".
#' @param duplicates Draw removed duplicates too? By default they are only
#'   counted in the subtitle, because each lies on a record that stays.
#' @param land Optional polygons of land or countries drawn below the points.
#'   By default those of [map_borders()], or the countries of `rnaturalearth`
#'   when that package is installed.
#' @param extent Optional `c(xmin, xmax, ymin, ymax)` in degrees to draw only
#'   a part of the map.
#' @param point_size Size of the points.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to; the format follows the
#'   extension, and a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at 300
#'   pixels per inch).
#' @return A ggplot object, or for `type = "both"` invisibly a list of two.
#' @section Status:
#' A utility for drawing. The reasons are those of [filter_occurrences()]; a
#' record that fails several tests is shown under the first.
#' @seealso [filter_report()] for the numbers, [filter_sensitivity()] for the
#'   effect of a limit.
#' @export
#' @examples
#' occ <- data.frame(
#'   gbifID = 1:6, species = "Aus bus",
#'   decimalLongitude = c("10.12345", "10.12345", "11.2", "12.54321",
#'                        "11.87654", "10.77777"),
#'   decimalLatitude = c("47.12345", "47.12345", "47.5", "47.65432",
#'                       "47.33333", "47.88888"),
#'   coordinateUncertaintyInMeters = c(10, 10, 20, 30, 25000, 15))
#' res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
#'                           verbose = FALSE)
#' plot_filter_results(res, type = "before")
plot_filter_results <- function(x, type = c("both", "before", "after"),
                                n_reasons = 8, duplicates = FALSE,
                                land = NULL, extent = NULL,
                                point_size = 0.9, base_size = 11,
                                file = NULL, width = NULL, height = 1650) {
  check_filter(x)
  type <- match.arg(type)
  if (!is.null(file)) {
    if (is.null(width)) width <- if (type == "both") 3900 else 2400
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  d <- x$data
  co <- x$columns[c("lon", "lat")]
  n_all <- nrow(d)
  reason <- d$reason
  p <- data.frame(lon = as_number(d[[co[1]]]), lat = as_number(d[[co[2]]]),
                  reason = reason)
  cnt <- sort(table(reason[!is.na(reason) &
                             (duplicates | !reason %in% "duplicate")]),
              decreasing = TRUE)
  n_dup <- sum(reason %in% "duplicate")
  off <- !is.finite(p$lon) | !is.finite(p$lat)
  p <- p[!off & (duplicates | !p$reason %in% "duplicate"), , drop = FALSE]
  if (!nrow(p)) stop("No record has coordinates to draw.", call. = FALSE)
  keep <- p[is.na(p$reason), , drop = FALSE]
  out <- p[!is.na(p$reason), , drop = FALSE]
  n_reasons <- max(1, min(n_reasons, 9))
  top <- utils::head(names(cnt), n_reasons)
  rest <- sum(cnt) - sum(cnt[top])
  big <- function(k) format(k, big.mark = " ", trim = TRUE)
  say <- function(nm, k) {
    paste0(nm, " (", big(k), ifelse(k / n_all < 0.0005, "", paste0(
      ", ", share_label(k / n_all))), ")")
  }
  lab <- c(if (length(top)) say(top, as.vector(cnt[top])),
           if (rest) say("other reasons", rest))
  i <- match(out$reason, top)
  i[is.na(i)] <- length(top) + 1
  out$outcome <- factor(lab[i], lab)
  out <- out[order(out$outcome), , drop = FALSE]
  if (is.null(extent)) {
    grow <- function(r) r + c(-1, 1) * max(0.04 * diff(r), 0.25)
    extent <- c(grow(range(p$lon)), grow(range(p$lat)))
  }
  xl <- extent[1:2]
  yl <- extent[3:4]
  bg <- basemap(land_or_borders(land), xl, yl, 4326)
  base <- function(title, sub) {
    g <- ggplot2::ggplot()
    if (!is.null(bg)) {
      g <- g + ggplot2::geom_sf(data = bg, fill = "#f3f2ee",
                                colour = "#a8a7a1", linewidth = 0.2)
    }
    list(g = g, end = list(
      ggplot2::coord_sf(crs = 4326, xlim = xl, ylim = yl, expand = FALSE),
      ggplot2::labs(x = NULL, y = NULL, title = title, subtitle = sub),
      theme_enm(base_size, "#3a3a38", "#8a8a86"),
      ggplot2::theme(legend.position = "bottom",
                     legend.direction = "vertical")))
  }
  n_kept <- sum(is.na(reason))
  note <- c(if (n_dup && !duplicates)
    paste0(big(n_dup), " duplicates not drawn"),
    if (any(off)) paste0(big(sum(off)), " records without coordinates"))
  b <- base("Before filtering", paste0(
    big(n_all), " records; grey: the ", big(n_kept), " that stay",
    if (length(note)) paste0("\n", paste(note, collapse = "; "))))
  sy <- outcome_symbols(length(lab))
  if (rest) {
    sy$colour[length(lab)] <- "#1a1a1a"
    sy$shape[length(lab)] <- 1
  }
  before <- b$g +
    ggplot2::geom_point(data = keep, ggplot2::aes(.data$lon, .data$lat),
                        colour = "#b0afa9", size = point_size * 0.7) +
    (if (nrow(out)) list(
      ggplot2::geom_point(data = out, ggplot2::aes(
        .data$lon, .data$lat, colour = .data$outcome,
        shape = .data$outcome), size = point_size * 1.3),
      ggplot2::scale_colour_manual(values = stats::setNames(sy$colour, lab),
                                   name = "Removed because", drop = FALSE),
      ggplot2::scale_shape_manual(values = stats::setNames(sy$shape, lab),
                                  name = "Removed because", drop = FALSE),
      ggplot2::guides(colour = ggplot2::guide_legend(
        ncol = 2, override.aes = list(size = 2.2))))) +
    b$end
  a <- base("After filtering", paste0(big(n_kept), " records, ",
                                      share_label(n_kept / n_all),
                                      " of all"))
  after <- a$g +
    ggplot2::geom_point(data = keep, ggplot2::aes(.data$lon, .data$lat),
                        colour = "#225ea8", size = point_size * 0.7) + a$end
  if (type == "before") return(before)
  if (type == "after") return(after)
  both <- list(before = before, after = after)
  print_side_by_side(both)
  invisible(both)
}
