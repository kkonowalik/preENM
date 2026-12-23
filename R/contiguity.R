# Niche contiguity with the available climate (Chevalier et al. 2024) ------------------

#' Is the niche cut by the climate available today? Niche contiguity in two
#' dimensions
#'
#' **In plain words.** Suppose a plant is recorded up to the warmest places
#' that exist on its continent today. Its warm limit may then be set by the
#' climate available, not by the plant: it might tolerate warmer conditions
#' if they existed. A model fitted to today's records cannot know, and its
#' projections to a warmer future, where such conditions appear, may
#' underestimate where the plant can live. Chevalier et al. (2024) call
#' such a niche contiguous with the available climate, and found it in
#' about half of 24,944 species. `niche_contiguity()` checks a species for
#' it: it places the records and every climate available today in one
#' two-dimensional climatic space, outlines the niche, and measures how
#' much of its outline touches the edge of the available climate, and on
#' which variables. With projected climates, it says whether that edge
#' faces conditions that will appear (where a pre-adapted species might
#' expand) or disappear.
#'
#' [niche_truncation()] asks the related question variable by variable,
#' and for the calibration area of a model rather than all the climate
#' available.
#'
#' **Method** (after Chevalier et al. 2024):
#' 1. The available climate (`env`, sampled at `n` cells) and the records
#'    are placed in a two-dimensional space: the first two principal
#'    components of the available climate (on the correlation matrix), or
#'    two variables named in `vars`.
#' 2. The space is cut into a `grid` x `grid` lattice; a cell is available
#'    when at least one sampled cell of `env` falls in it (the grid approach
#'    of Chevalier et al. 2024, who used 250 x 250 for the globe). Gaps of one
#'    cell between sampled cells are closed (one dilation and one erosion),
#'    and holes inside the available space are filled, so only its outer
#'    limit counts; the printout warns when the closing adds more than 10%
#'    of the space, a sign that the grid is too fine for the sample.
#' 3. The niche is the region of a Gaussian kernel density of the records
#'    that contains `level` (99%) of them. The kernel extends slightly
#'    beyond the records, so the niche can touch or overlap the limit of
#'    the available climate.
#' 4. The contiguity magnitude is the share of the niche perimeter (niche
#'    cells next to non-niche cells) that touches or overlaps the limit of
#'    the available climate (perimeter cells that are not available, or
#'    that have an unavailable neighbour). 0 = the niche lies inside the
#'    available climate; contiguity above 0 means that part of the niche
#'    limit may be set by the climate available, not by the species.
#' 5. The direction: for the contiguous part of the perimeter, the
#'    variables whose high or low end it faces (from the principal
#'    component loadings).
#' 6. With `projections` (the same layers in other periods or scenarios),
#'    the conditions that appear (available in the projection, not today)
#'    and those that disappear; the share of the contiguous perimeter that
#'    faces appearing conditions (where a pre-adapted species could expand)
#'    and that faces disappearing ones; and the contiguity magnitude with
#'    the projected climate as the available one (the niche held fixed). An
#'    increase means that the available climate retreats from the niche, a
#'    decrease that it opens beyond the current limit (Chevalier et al.
#'    2024).
#'
#' **Differences from Chevalier et al. (2024).** They used a multivariate plug-in
#' bandwidth for the kernel; this function uses the normal reference
#' bandwidth on axes rescaled to 0-1 (as ecospat and [niche_overlap()]).
#' They delimited the niche from range polygons; here it is from records,
#' so sampling bias in the records shapes the niche (thin them first:
#' [thin_by_cell()], [thin_environment()]).
#'
#' **Limits.** Contiguity shows that the niche *may* be truncated by the
#' available climate, not that it is: a species may truly end where the
#' available climate ends. Two axes omit the variation of the others (the
#' printout gives the variance they explain); repeat with `vars` on the
#' variables that matter. The magnitude depends on `grid`, on `level` and
#' on how much of the world `env` covers: the available climate should be
#' everything the species could have met, and the same `grid` must be used
#' to compare periods. For one variable at a time, and for the calibration
#' area of a model, use [niche_truncation()].
#'
#' **Status and what to vary.** Adapted from Chevalier et al. (2024) to
#' records and to any region. Vary `grid` (e.g. 50, 100, 250), `level` and
#' the axes (`vars`).
#'
#' @param points Records: a data.frame, CSV path, `sf` or [terra::SpatVector].
#'   Results of a filter or thinning are taken as they are (see
#'   [step_results]).
#' @param env Layers of the available climate: everything the species could
#'   have met, e.g. the continent or the globe ([terra::SpatRaster] or file
#'   paths).
#' @param projections Optional named list of rasters with the same layers
#'   (other periods or scenarios), e.g. `list(ssp585_2070 = env_2070)`; the
#'   names label the results.
#' @param vars Two layer names to use as the axes instead of principal
#'   components; with more than two, the components are computed from these
#'   layers. The result of [select_variables()] stands for its best set.
#' @param grid Number of cells per axis of the climatic space.
#' @param level Share of the records within the niche.
#' @param n Number of cells sampled from `env` and from each projection.
#' @param coords Names of the coordinate columns, if not recognised.
#' @param points_crs CRS of the coordinates.
#' @param seed Seed for the cell samples.
#' @return A list of class `niche_contiguity`: `magnitude` (the contiguity
#'   magnitude), `direction` (per variable: the mean change towards the
#'   contiguous perimeter, positive = its high end), `projections` (per
#'   projection: shares of the space appearing and disappearing, share of
#'   the contiguous perimeter facing each, and the projected magnitude),
#'   `grid` (the cells of the space: axis values, `available`, `niche`,
#'   `perimeter`, `contiguous`, and per projection `available_<name>`),
#'   `records` and `available` (scores, the records with `contiguous` for
#'   those in contiguous cells), `pca` (loadings and variance explained, or
#'   `NULL` with `vars`) and `settings`. See [plot_niche_contiguity()].
#' @references Chevalier, M., Broennimann, O., Guisan, A. (2024) Climate
#'   change may reveal currently unavailable parts of species' ecological
#'   niches. *Nature Ecology & Evolution* 8, 1298-1310.
#'   \doi{10.1038/s41559-024-02426-4}
#'
#'   Broennimann, O., Fitzpatrick, M.C., Pearman, P.B., Petitpierre, B.,
#'   Pellissier, L., Yoccoz, N.G., Thuiller, W., Fortin, M.-J., Randin, C.,
#'   Zimmermann, N.E., Graham, C.H., Guisan, A. (2012) Measuring
#'   ecological niche overlap from occurrence and spatial environmental
#'   data. *Global Ecology and Biogeography* 21, 481-497.
#'   \doi{10.1111/j.1466-8238.2011.00698.x}
#' @seealso [niche_truncation()] for one variable at a time and the
#'   calibration area.
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' nc <- niche_contiguity(sim$presence, sim$env)
#' nc
#' plot_niche_contiguity(nc)
niche_contiguity <- function(points, env, projections = NULL, vars = NULL,
                             grid = 100, level = 0.99, n = 1e5,
                             coords = NULL, points_crs = "EPSG:4326",
                             seed = 1) {
  r <- as_grid(env)
  lay <- names(r)
  vars <- vars_of(vars, lay)
  if (length(vars) > 2) {
    r <- pick_layers(r, vars)
    lay <- names(r)
    vars <- NULL
  }
  if (!is.null(vars)) {
    if (length(vars) != 2 || !all(vars %in% lay)) {
      stop("`vars` must name two layers of `env`.", call. = FALSE)
    }
  } else if (length(lay) < 2) {
    stop("`env` needs at least two layers.", call. = FALSE)
  }
  if (!is.numeric(grid) || grid < 10) stop("`grid` must be at least 10.",
                                          call. = FALSE)
  if (level <= 0 || level > 1) stop("`level` must be in (0, 1].",
                                    call. = FALSE)
  if (is.character(points) && length(points) == 1) {
    points <- read_any_csv(points)
  }
  p <- as_points(points, coords, points_crs)
  if (!terra::same.crs(p, r)) p <- terra::project(p, r)
  R <- as.matrix(terra::extract(r, p, ID = FALSE))
  n_places <- length(unique(terra::cellFromXY(r, terra::crds(p))[
    stats::complete.cases(R)]))
  R <- R[stats::complete.cases(R), , drop = FALSE]
  if (nrow(R) < 5) {
    stop("Fewer than 5 records have values in `env` (Chevalier et al. ",
         "2024 discarded such species).", call. = FALSE)
  }
  A <- with_seed(seed, sample_complete(r, n))
  if (!is.null(projections)) {
    if (!is.list(projections) || is.null(names(projections)) ||
        any(names(projections) == "")) {
      stop("`projections` must be a named list of rasters.", call. = FALSE)
    }
    P <- lapply(names(projections), function(nm) {
      pr <- as_grid(projections[[nm]])
      if (!all(lay %in% names(pr))) {
        stop("Projection '", nm, "' lacks layers: ",
             paste(setdiff(lay, names(pr)), collapse = ", "), call. = FALSE)
      }
      with_seed(seed, sample_complete(pr[[lay]], n))
    })
    names(P) <- names(projections)
  } else P <- list()

  # the two axes
  if (is.null(vars)) {
    pca <- safe_pca(A, center = TRUE, scale. = TRUE)
    to_axes <- function(X) stats::predict(pca, X[, lay, drop = FALSE])[, 1:2,
                                                                      drop = FALSE]
    load <- pca$rotation[, 1:2, drop = FALSE]
    ve <- pca$sdev^2 / sum(pca$sdev^2)
    pc <- list(loadings = load, variance = stats::setNames(ve[1:2],
                                                           c("PC1", "PC2")))
    ax_names <- c("PC1", "PC2")
  } else {
    to_axes <- function(X) X[, vars, drop = FALSE]
    load <- diag(2)
    dimnames(load) <- list(vars, vars)
    pc <- NULL
    ax_names <- vars
  }
  SA <- to_axes(A)
  SR <- to_axes(R)
  SP <- lapply(P, to_axes)
  ext <- range_ext(c(list(SA, SR), SP))
  pad <- 0.1 * c(diff(ext[1:2]), diff(ext[3:4]))
  ext <- ext + c(-pad[1], pad[1], -pad[2], pad[2])

  occ_cells <- function(S) {
    m <- matrix(FALSE, grid, grid)
    i <- 1 + round((S[, 1] - ext[1]) / (ext[2] - ext[1]) * (grid - 1))
    j <- 1 + round((S[, 2] - ext[3]) / (ext[4] - ext[3]) * (grid - 1))
    m[cbind(i, j)] <- TRUE
    m
  }
  raw <- occ_cells(SA)
  avail <- fill_holes(close_cells(raw))
  closed_share <- (sum(avail) - sum(raw)) / max(sum(avail), 1)
  dens <- kernel_grid(SR, ext, grid)
  th <- stats::quantile(at_points(dens, SR, ext, grid), 1 - level,
                        names = FALSE, type = 1)
  niche <- dens >= th
  perim <- niche & !inner_cells(niche)
  contig_cells <- function(av) {
    edge_av <- av & !inner_cells(av)
    perim & (!av | edge_av)
  }
  cont <- contig_cells(avail)
  mag <- if (any(perim)) sum(cont) / sum(perim) else NA_real_

  # direction towards the contiguous perimeter, on standardised axes
  gx <- seq(ext[1], ext[2], length.out = grid)
  gy <- seq(ext[3], ext[4], length.out = grid)
  cen <- c(sum(dens * gx[row(dens)]), sum(dens * gy[col(dens)])) / sum(dens)
  direction <- NULL
  if (any(cont)) {
    idx <- which(cont, arr.ind = TRUE)
    d <- cbind(gx[idx[, 1]] - cen[1], gy[idx[, 2]] - cen[2])
    sdv <- apply(SA, 2, stats::sd)
    d <- sweep(d, 2, sdv, "/")
    d <- d / pmax(sqrt(rowSums(d^2)), 1e-12)
    md <- colMeans(d)
    v <- if (is.null(vars)) drop(load %*% md) else
      stats::setNames(md, vars)
    direction <- data.frame(variable = names(v), towards = unname(v),
                            end = ifelse(v > 0, "high", "low"),
                            stringsAsFactors = FALSE)
    direction <- direction[order(-abs(direction$towards)), ]
    rownames(direction) <- NULL
  }

  g <- expand.grid(i = seq_len(grid), j = seq_len(grid))
  gtab <- data.frame(axis1 = gx[g$i], axis2 = gy[g$j],
                     available = avail[cbind(g$i, g$j)],
                     niche = niche[cbind(g$i, g$j)],
                     perimeter = perim[cbind(g$i, g$j)],
                     contiguous = cont[cbind(g$i, g$j)])
  proj <- NULL
  if (length(SP)) {
    proj <- do.call(rbind, lapply(names(SP), function(nm) {
      fut <- fill_holes(close_cells(occ_cells(SP[[nm]])))
      gtab[[paste0("available_", nm)]] <<- fut[cbind(g$i, g$j)]
      appear <- fut & !avail
      vanish <- avail & !fut
      near <- function(m) dilate_cells(m)
      cf <- contig_cells(fut)
      data.frame(projection = nm,
                 share_appearing = sum(appear) / sum(avail | fut),
                 share_disappearing = sum(vanish) / sum(avail | fut),
                 contiguous_facing_appearing = if (any(cont))
                   sum(cont & near(appear)) / sum(cont) else NA_real_,
                 contiguous_facing_disappearing = if (any(cont))
                   sum(cont & near(vanish)) / sum(cont) else NA_real_,
                 magnitude_projected = if (any(perim)) sum(cf) / sum(perim)
                 else NA_real_,
                 stringsAsFactors = FALSE)
    }))
  }
  ri <- 1 + round((SR[, 1] - ext[1]) / (ext[2] - ext[1]) * (grid - 1))
  rj <- 1 + round((SR[, 2] - ext[3]) / (ext[4] - ext[3]) * (grid - 1))
  rec <- data.frame(R, axis1 = SR[, 1], axis2 = SR[, 2],
                    contiguous = dilate_cells(cont)[cbind(ri, rj)],
                    check.names = FALSE)
  av <- data.frame(A, axis1 = SA[, 1], axis2 = SA[, 2], check.names = FALSE)
  structure(list(
    magnitude = mag, direction = direction, projections = proj,
    grid = gtab, records = rec, available = av, pca = pc,
    settings = list(axes = ax_names, vars = vars, grid = grid,
                    level = level, n_records = nrow(R),
                    n_places = n_places,
                    n_available = nrow(A), layers = lay,
                    n_perimeter = sum(perim), n_contiguous = sum(cont),
                    closed_share = closed_share)),
    class = "niche_contiguity")
}

# Cells whose four neighbours are all TRUE (internal); cells on the border
# of the matrix are not inner
inner_cells <- function(m) {
  nr <- nrow(m)
  nc <- ncol(m)
  up <- rbind(FALSE, m[-nr, , drop = FALSE])
  down <- rbind(m[-1, , drop = FALSE], FALSE)
  left <- cbind(FALSE, m[, -nc, drop = FALSE])
  right <- cbind(m[, -1, drop = FALSE], FALSE)
  m & up & down & left & right
}

# Available space without holes (internal): unavailable cells that cannot
# be reached from the border of the grid through unavailable cells are
# gaps of the cell sample inside the available climate, not its limit
fill_holes <- function(m) {
  out <- !m
  border <- matrix(FALSE, nrow(m), ncol(m))
  border[c(1, nrow(m)), ] <- TRUE
  border[, c(1, ncol(m))] <- TRUE
  reach <- out & border
  repeat {
    grow <- reach
    nr <- nrow(m)
    nc <- ncol(m)
    grow[-1, ] <- grow[-1, ] | reach[-nr, ]
    grow[-nr, ] <- grow[-nr, ] | reach[-1, ]
    grow[, -1] <- grow[, -1] | reach[, -nc]
    grow[, -nc] <- grow[, -nc] | reach[, -1]
    grow <- grow & out
    if (sum(grow) == sum(reach)) break
    reach <- grow
  }
  !reach
}

# Morphological closing (internal): one dilation then one erosion over the
# eight neighbours, which closes gaps of one cell between sampled cells
close_cells <- function(m) {
  !dilate_cells(!dilate_cells(m))
}

# Cells that are TRUE or have a TRUE neighbour among the eight (internal)
dilate_cells <- function(m) {
  nr <- nrow(m)
  nc <- ncol(m)
  out <- m
  for (di in -1:1) for (dj in -1:1) {
    if (di == 0 && dj == 0) next
    s <- matrix(FALSE, nr, nc)
    ri <- max(1, 1 + di):min(nr, nr + di)
    rj <- max(1, 1 + dj):min(nc, nc + dj)
    s[ri - di, rj - dj] <- m[ri, rj]
    out <- out | s
  }
  out
}

#' @export
print.niche_contiguity <- function(x, digits = 2, ...) {
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  pc <- function(z) paste0(formatC(100 * z, digits = if (z > 0 && z < 0.01)
    1 else 0, format = "f"), "%")
  cat("Niche contiguity: ", s$n_records, " records in the space of ",
      paste(s$axes, collapse = " and "), " (", s$grid, " x ", s$grid,
      " cells)\n\nIN SHORT\n", sep = "")
  if (isTRUE(s$n_places < 5)) {
    say(paste0("The ", s$n_records, " records lie in only ", s$n_places,
               " cell(s) of `env`: too few to judge the limits of the ",
               "niche (Chevalier et al. 2024 discarded species with fewer ",
               "than 5 records)."))
  } else if (is.na(x$magnitude)) {
    say("The niche has no perimeter on this grid; nothing can be judged.")
  } else if (x$magnitude == 0) {
    say(paste0("The niche lies inside the available climate: no part of ",
               "its limit touches the limit of the climate available in ",
               "`env`, so in this space its limits are set by the species, ",
               "not by the climate available."))
  } else {
    d <- x$direction
    top <- utils::head(d[abs(d$towards) >= 0.2 * max(abs(d$towards)), ], 3)
    say(paste0(pc(x$magnitude), " of the niche perimeter touches the limit ",
               "of the available climate (contiguity magnitude), facing ",
               paste(paste0("the ", top$end, " end of ", top$variable),
                     collapse = ", "), ". There the niche limit may be set ",
               "by the climate available rather than by the species, so ",
               "projections towards those conditions may underestimate ",
               "it."))
  }
  if (!is.null(x$projections)) {
    for (k in seq_len(nrow(x$projections))) {
      z <- x$projections[k, ]
      say(paste0("Projected climate '", z$projection, "': ",
                 pc(z$share_appearing), " of the climatic space is new ",
                 "(not available today) and ", pc(z$share_disappearing),
                 " of today's disappears. ",
                 if (!is.na(z$contiguous_facing_appearing))
                   paste0(pc(z$contiguous_facing_appearing), " of the ",
                          "contiguous perimeter faces appearing conditions ",
                          "(where a pre-adapted species could expand) and ",
                          pc(z$contiguous_facing_disappearing),
                          " disappearing ones. ") else "",
                 "Contiguity with the projected climate: ",
                 pc(z$magnitude_projected), if (!is.na(x$magnitude)) {
                   if (z$magnitude_projected > x$magnitude)
                     " (higher: the available climate retreats from the niche)"
                   else if (z$magnitude_projected < x$magnitude)
                     " (lower: the climate opens beyond the current limit)"
                   else " (unchanged)"
                 }, "."))
    }
  }
  if (!is.null(s$closed_share) && s$closed_share > 0.1) {
    say(paste0("Warning: closing the gaps between sampled cells added ",
               pc(s$closed_share), " of the available space (more than ",
               "10%, preENM default, not from the literature): the grid is ",
               "fine for the sample. Lower `grid` or raise `n`."))
  }
  if (s$n_available < 1000) {
    say(paste0("Warning: only ", s$n_available, " cells of available ",
               "climate; the limit of the available space is coarse."))
  }
  cat("\n")
  say(paste0("Contiguity shows that the niche may be truncated by the ",
             "climate available, not that it is. The niche holds ",
             100 * s$level, "% of the records (Chevalier et al. 2024); ",
             if (!is.null(x$pca)) paste0("the two axes explain ",
                                         pc(sum(x$pca$variance)),
                                         " of the variance. ") else "",
             "The magnitude depends on the grid, the level and the extent ",
             "of `env`."))
  invisible(x)
}

#' Plot niche contiguity
#'
#' `type = "space"`: the climatic space of [niche_contiguity()], with the
#' available climate, the limit of the niche, the part of that limit
#' contiguous with the limit of the available climate and, for a `projection`, the conditions that
#' appear and disappear; the legend gives the number and share of cells of
#' each class, and the records are drawn on top. `type = "variables"`: each
#' variable against the first (or `axis`) principal component, for the
#' available climate and the records, with the records in contiguous cells
#' marked, which shows which variables carry the contiguity.
#'
#' @param x A [niche_contiguity()] result.
#' @param type `"space"` or `"variables"`.
#' @param projection For `type = "space"`, the projection whose appearing
#'   and disappearing conditions are drawn (default: the first, if any).
#' @param axis For `type = "variables"`, the axis (1 or 2) on the x axis.
#' @param base_size Base font size.
#' @param file Optional file path(s) to save the figure; the format follows
#'   the extension, and a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (at 300 pixels
#'   per inch).
#' @return A ggplot object.
#' @references Chevalier, M., Broennimann, O., Guisan, A. (2024) Climate
#'   change may reveal currently unavailable parts of species' ecological
#'   niches. *Nature Ecology & Evolution* 8, 1298-1310.
#'   \doi{10.1038/s41559-024-02426-4}
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' nc <- niche_contiguity(sim$presence, sim$env)
#' plot_niche_contiguity(nc)
#' plot_niche_contiguity(nc, type = "variables")
plot_niche_contiguity <- function(x, type = c("space", "variables"),
                                  projection = NULL, axis = 1,
                                  base_size = 11, file = NULL, width = 2400,
                                  height = 1800) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "niche_contiguity")) {
    stop("`x` must come from niche_contiguity().", call. = FALSE)
  }
  type <- match.arg(type)
  s <- x$settings
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  if (type == "space") {
    g <- x$grid
    if (is.null(projection) && !is.null(x$projections)) {
      projection <- x$projections$projection[1]
    }
    lev <- c("Available climate", "Niche limit",
             "Niche limit contiguous with the available limit")
    k <- ifelse(g$available, lev[1], NA_character_)
    if (!is.null(projection)) {
      col <- paste0("available_", projection)
      if (!col %in% names(g)) stop("Unknown projection: ", projection,
                                   call. = FALSE)
      app <- "Appearing in the projected climate"
      dis <- "Disappearing in the projected climate"
      k[g[[col]] & !g$available] <- app
      k[!g[[col]] & g$available] <- dis
      lev <- c("Available today and in the projected climate", dis, app,
               lev[2:3])
      k[!is.na(k) & k == "Available climate"] <- lev[1]
    }
    k[g$perimeter] <- lev[length(lev) - 1]
    k[g$contiguous] <- lev[length(lev)]
    cnt <- table(factor(k, lev))
    share <- 100 * as.numeric(cnt) / sum(cnt)
    pct <- vapply(share, function(z) formatC(z, digits = if (z > 0 && z < 1)
      1 else 0, format = "f"), character(1))
    lab <- paste0(lev, "  (", as.numeric(cnt), " cells, ", pct, "%)")
    keep <- cnt > 0
    g$k <- factor(k, lev[keep], lab[keep])
    pal <- stats::setNames(c("#d9d9d9", "#2171b5", "#cb181d"),
                           c(lev[1], "Niche limit",
                             "Niche limit contiguous with the available limit"))
    if (!is.null(projection)) {
      pal <- c(pal, stats::setNames(c("#fdae6b", "#9e9ac8"), c(app, dis)))
    }
    pal <- stats::setNames(pal[lev[keep]], lab[keep])
    p <- ggplot2::ggplot(g, ggplot2::aes(.data$axis1, .data$axis2)) +
      ggplot2::geom_raster(ggplot2::aes(fill = .data$k), na.rm = TRUE) +
      ggplot2::geom_point(data = x$records, size = 0.8, colour = "#08306b",
                          alpha = 0.7) +
      ggplot2::scale_fill_manual(values = pal, name = NULL, na.value = NA,
                                 na.translate = FALSE) +
      ggplot2::labs(x = s$axes[1], y = s$axes[2],
                    title = "Niche and the available climate",
                    subtitle = paste0("Niche limit: kernel density region ",
                                      "with ", 100 * s$level, "% of the ",
                                      s$n_records, " records (points)",
                                      if (!is.null(projection))
                                        paste0("\nProjected climate: ",
                                               projection))) +
      theme_enm(base_size, ink, muted) +
      ggplot2::theme(panel.grid.major = ggplot2::element_blank())
    return(p)
  }
  if (!axis %in% 1:2) stop("`axis` must be 1 or 2.", call. = FALSE)
  ax <- paste0("axis", axis)
  lay <- s$layers
  av <- x$available
  if (nrow(av) > 5000) av <- av[seq(1, nrow(av), length.out = 5000), ]
  rec <- x$records
  long <- function(d, what) {
    if (!nrow(d)) return(NULL)
    do.call(rbind, lapply(lay, function(v) {
      data.frame(variable = v, score = d[[ax]], value = d[[v]],
                 what = what, stringsAsFactors = FALSE)
    }))
  }
  nr <- nrow(rec)
  nc <- sum(rec$contiguous)
  lab_a <- paste0("Available climate (", nrow(x$available), " cells)")
  lab_r <- paste0("Records (", nr - nc, ")")
  lab_c <- paste0("Records in contiguous cells (", nc, ", ",
                  formatC(100 * nc / max(nr, 1), digits = 1, format = "f"),
                  "%)")
  d <- rbind(long(av, lab_a), long(rec[!rec$contiguous, ], lab_r),
             long(rec[rec$contiguous, ], lab_c))
  d$what <- factor(d$what, c(lab_a, lab_r, lab_c))
  pal <- stats::setNames(c("#bdbdbd", "#2171b5", "#cb181d"),
                         c(lab_a, lab_r, lab_c))
  ggplot2::ggplot(d, ggplot2::aes(.data$score, .data$value,
                                  colour = .data$what)) +
    ggplot2::geom_point(size = 0.7, alpha = 0.7) +
    ggplot2::facet_wrap(~variable, scales = "free_y") +
    ggplot2::scale_colour_manual(values = pal, name = NULL, drop = FALSE) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 2.5, alpha = 1))) +
    ggplot2::labs(x = s$axes[axis], y = NULL,
                  title = paste0("Each variable against ", s$axes[axis]),
                  subtitle = "Available climate and records") +
    theme_enm(base_size, ink, muted) +
    ggplot2::theme(legend.position = "bottom")
}
