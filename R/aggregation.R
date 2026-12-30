# Spatial aggregation of records at several grains

#' Spatial aggregation of records at several grains
#'
#' Records are clustered for two reasons that a single map cannot tell
#' apart: the species may be fragmented (patchy habitat, isolated
#' populations), or recording may be uneven (some areas surveyed often,
#' others never). `sampling_aggregation()` measures the aggregation of the
#' records at a series of grains, with Morisita's index (Morisita 1962): the
#' area is cut into square cells of each grain and
#' \deqn{I_\delta = Q \sum n_i (n_i - 1) / (N (N - 1))}
#' over the `Q` cells, with `n_i` records in cell `i` and `N` in all
#' (1 = random, above 1 = aggregated). The same is computed for `n_null`
#' sets of random points in the area, so that the shape of the area does
#' not count as aggregation; `ratio` is the index of the records divided by
#' the median of the random sets.
#'
#' With `target`, the records of a target group recorded in the same way
#' (e.g. the genus or family, see [target_group_check()]) give the
#' aggregation of recording itself. If the focal records are about as
#' aggregated as the target group, their clustering follows the recording;
#' if clearly more, the species itself is patchier than the recording, as
#' in a fragmented distribution.
#'
#' **Status and limits.** Morisita's index is established; its use at
#' several grains, against random points in the area and against a target
#' group, is preENM's. The grades (records aggregated when the index is
#' above all random sets; focal against target: "follows recording" for a
#' ratio of ratios between 0.67 and 1.5, "patchier than recording" above
#' 1.5) are preENM defaults, not from the literature. The index depends on
#' the number of records at fine grains, where most cells are empty.
#' **What to vary.** `grains`, and the target group.
#'
#' @param points Records of the focal species (data frame with coordinates, CSV
#'   path, `sf` or `SpatVector`). Results of a filter or thinning are taken as
#'   they are (see [step_results]).
#' @param area The study area as a raster (e.g. the predictors cropped to
#'   M); cells with values in the first layer form the area.
#' @param target Optional records of a target group.
#' @param grains Cell sizes (km) of the grids.
#' @param n_null Number of random point sets.
#' @param n_area Number of cells of `area` sampled to represent it.
#' @param coords,points_crs Coordinate columns and CRS of the points.
#' @param seed Random seed.
#' @return An object of class `sampling_aggregation`: `table` (one row per
#'   grain: `cells`, `index`, `null_median`, `null_max`, `ratio`,
#'   `aggregated`, and with `target` `target_index`, `target_ratio`,
#'   `focal_vs_target`, `reading`) and `settings`.
#' @seealso [target_group_check()], [bias_sensitivity()],
#'   [record_ignorance()]
#' @references Morisita, M. (1962) I-sigma-index, a measure of dispersion
#'   of individuals. *Researches on Population Ecology* 4, 1-7.
#'   \doi{10.1007/BF02533903}
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 200)
#' sa <- sampling_aggregation(sim$presence, sim$env, grains = c(10, 25, 50),
#'                            n_null = 9)
#' sa
#' plot_sampling_aggregation(sa)
#' @export
sampling_aggregation <- function(points, area, target = NULL,
                                 grains = c(5, 10, 25, 50, 100),
                                 n_null = 19, n_area = 1e5, coords = NULL,
                                 points_crs = "EPSG:4326", seed = 1) {
  r <- as_grid(area)[[1]]
  valid <- valid_cells(r)
  if (!length(valid)) stop("`area` has no cells with values.", call. = FALSE)
  cells <- with_seed(seed, valid[sample.int(length(valid),
                                            min(length(valid), n_area))])
  axy <- terra::xyFromCell(r, cells)
  # random points fall in proportion to the area of the cells
  aw <- if (terra::is.lonlat(r)) cell_weights(r, cells)
  getp <- function(x) {
    p <- as_points(x, coords, points_crs)
    if (!terra::same.crs(p, r)) p <- terra::project(p, r)
    terra::crds(p)
  }
  fxy <- getp(points)
  txy <- if (is.null(target)) NULL else getp(target)
  # one projection for all, centred on the area
  all <- rbind(axy, fxy, if (!is.null(txy)) txy)
  km <- to_km(all, terra::is.lonlat(r), unit_m(r))
  ia <- seq_len(nrow(axy))
  ifc <- nrow(axy) + seq_len(nrow(fxy))
  it <- if (is.null(txy)) integer(0) else
    nrow(axy) + nrow(fxy) + seq_len(nrow(txy))
  N <- length(ifc)
  if (N < 5) stop("At least five records are needed.", call. = FALSE)
  morisita <- function(key_pts, key_area) {
    n <- table(factor(key_pts, levels = unique(key_area)))
    n <- as.vector(n)
    tot <- sum(n)
    if (tot < 2) return(NA_real_)
    length(n) * sum(n * (n - 1)) / (tot * (tot - 1))
  }
  tab <- do.call(rbind, lapply(grains, function(g) {
    key <- paste(floor(km[, 1] / g), floor(km[, 2] / g))
    ka <- key[ia]
    inside <- key[ifc] %in% ka
    idx <- morisita(key[ifc][inside], ka)
    null <- with_seed(seed, vapply(seq_len(n_null), function(i) {
      morisita(ka[sample.int(length(ka), sum(inside), replace = TRUE,
                             prob = aw)], ka)
    }, numeric(1)))
    row <- data.frame(grain_km = g, cells = length(unique(ka)),
                      index = idx, null_median = stats::median(null),
                      null_max = max(null),
                      ratio = idx / stats::median(null),
                      aggregated = idx > max(null))
    if (length(it)) {
      tin <- key[it] %in% ka
      ti <- morisita(key[it][tin], ka)
      tnull <- with_seed(seed + 1, vapply(seq_len(n_null), function(i) {
        morisita(ka[sample.int(length(ka), sum(tin), replace = TRUE,
                               prob = aw)], ka)
      }, numeric(1)))
      row$target_index <- ti
      row$target_ratio <- ti / stats::median(tnull)
      row$focal_vs_target <- row$ratio / row$target_ratio
      row$reading <- ifelse(!row$aggregated, "not aggregated",
                            ifelse(row$focal_vs_target > 1.5,
                                   "patchier than recording",
                                   ifelse(row$focal_vs_target >= 1 / 1.5,
                                          "follows recording",
                                          "less aggregated than recording")))
    }
    row
  }))
  structure(list(table = tab,
                 settings = list(n_records = N,
                                 n_target = length(it), n_null = n_null,
                                 grains = grains)),
            class = "sampling_aggregation")
}

#' @export
print.sampling_aggregation <- function(x, digits = 2, ...) {
  s <- x$settings
  t <- x$table
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Spatial aggregation of ", s$n_records, " records at ",
      length(s$grains), " grains", if (s$n_target) paste0(" (target group: ",
                                                          s$n_target,
                                                          " records)"),
      "\n\nIN SHORT\n", sep = "")
  ag <- t$grain_km[t$aggregated %in% TRUE]
  if (!length(ag)) {
    say("The records are not more aggregated than random points in the area at any grain.")
  } else {
    say(paste0("The records are aggregated at ",
               if (length(ag) == nrow(t)) "every grain" else
                 paste0(paste(ag, collapse = ", "), " km"),
               " (Morisita's index up to ", signif(max(t$ratio, na.rm = TRUE),
                                                   2), " times that of ",
               "random points)."))
  }
  if ("reading" %in% names(t)) {
    rd <- t[t$aggregated %in% TRUE, , drop = FALSE]
    if (nrow(rd)) {
      say(paste0("Against the target group: ",
                 paste0(rd$grain_km, " km ", rd$reading, collapse = "; "),
                 ". Where the clustering follows recording, it says little ",
                 "about the species; where the records are patchier than ",
                 "recording, the species itself is."))
    }
  } else if (length(ag)) {
    say(paste0("Without a target group this cannot be told apart from ",
               "uneven recording; give `target` (records of a group ",
               "recorded in the same way)."))
  }
  cat("\n")
  show <- t
  num <- vapply(show, is.double, logical(1))
  show[num] <- lapply(show[num], signif, digits + 1)
  print(show, row.names = FALSE)
  cat("", strwrap(paste0(
    "index = Morisita's I (1 = random); ratio = index / median of ",
    s$n_null, " random sets in the area; aggregated = above all of them. ",
    "focal_vs_target = ratio of the records / ratio of the target group: ",
    "0.67-1.5 follows recording, above 1.5 patchier than recording; ",
    "preENM defaults, not from the literature."), width = 76), sep = "\n")
  invisible(x)
}

#' Plot the spatial aggregation of records across grains
#'
#' Morisita's index of the records relative to random points in the area
#' (`ratio`, 1 = random) at each grain, and of the target group when given.
#'
#' @param x A `sampling_aggregation` object.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
#'   `c("fig.png", "fig.pdf")`; the format follows the extension, and a
#'   name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @seealso [sampling_aggregation()]
#' @references Morisita, M. (1962) I-sigma-index, a measure of dispersion
#'   of individuals. *Researches on Population Ecology* 4, 1-7.
#'   \doi{10.1007/BF02533903}
#' @examples
#' # see ?sampling_aggregation
#' @export
plot_sampling_aggregation <- function(x, base_size = 11, file = NULL,
                                      width = 1800, height = 1200) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "sampling_aggregation")) {
    stop("`x` must come from sampling_aggregation().", call. = FALSE)
  }
  t <- x$table
  s <- x$settings
  d <- data.frame(grain_km = t$grain_km, ratio = t$ratio,
                  set = sprintf("focal records (n = %d)", s$n_records))
  if ("target_ratio" %in% names(t)) {
    d <- rbind(d, data.frame(grain_km = t$grain_km, ratio = t$target_ratio,
                             set = sprintf("target group (n = %d)",
                                           s$n_target)))
  }
  ggplot2::ggplot(d, ggplot2::aes(x = .data$grain_km, y = .data$ratio,
                                  colour = .data$set)) +
    ggplot2::geom_hline(yintercept = 1, colour = "#7f7f7f",
                        linetype = "dashed") +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_colour_manual(values = c("#d95f02", "#1b9e77"),
                                 name = NULL) +
    ggplot2::labs(x = "Grain (km, log scale)",
                  y = "Morisita index / random",
                  title = "Aggregation of records across grains",
                  subtitle = "Dashed: random points in the area") +
    theme_enm(base_size, "#2b2b2b", "#6b6b6b") +
    ggplot2::theme(legend.position = "bottom")
}
