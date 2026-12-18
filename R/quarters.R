# Which quarter do the quarter-selected bioclimatic variables use? ----------

#' Where do the quarter-selected bioclimatic variables switch quarters?
#'
#' A check before modelling for bio8, bio9, bio18 and bio19 (and, given
#' monthly PET, the four ENVIREM variables PET of the wettest, driest,
#' warmest and coldest quarter): for every cell, which quarter the
#' variable uses, by how much that quarter won, and how often and how far
#' neighbouring cells disagree. Where two quarters are nearly equally wet or
#' warm, neighbouring cells pick different ones and the variable jumps
#' along a line without climatic meaning (Booth 2022). This function turns
#' those jumps into numbers for your own area, so that you can decide
#' whether the four variables are safe there, as Booth advises doing by
#' eye.
#'
#' **What is computed.** Quarters are any three consecutive months, also
#' across the year's end, as in WorldClim; a quarter is named by its months
#' (e.g. `"JJA"`) and numbered by its first month (1-12). Each variable
#' selects a quarter by one quantity and summarises another over it:
#'
#' | Index | Selects the quarter by | Summarises |
#' |---|---|---|
#' | `bio8` | highest precipitation | mean temperature |
#' | `bio9` | lowest precipitation | mean temperature |
#' | `bio18` | highest mean temperature | precipitation (sum) |
#' | `bio19` | lowest mean temperature | precipitation (sum) |
#' | `pet_wettest_quarter` | highest precipitation | mean monthly PET |
#' | `pet_driest_quarter` | lowest precipitation | mean monthly PET |
#' | `pet_warmest_quarter` | highest mean temperature | mean monthly PET |
#' | `pet_coldest_quarter` | lowest mean temperature | mean monthly PET |
#'
#' The PET variables are ENVIREM's `PETWettestQuarter`, `PETDriestQuarter`,
#' `PETWarmestQuarter` and `PETColdestQuarter` (Title & Bemmels 2018).
#' They select by one quantity and report another that responds to
#' temperature and radiation rather than rain, so a switch caused by a
#' small difference in rain can make a large jump in PET.
#'
#' The **margin** of a cell is how far the selected quarter leads the best
#' quarter that does not overlap it (whose first month is at least three
#' months away), in the units of the selecting quantity (mm for
#' precipitation, degrees for temperature). Overlapping quarters are left
#' out because they always come close to the winner; the competitor that
#' matters is another season. The **relative margin** divides it by the
#' range of the 12 quarters: 0 is an exact tie between two seasons, 1 a
#' clear single season. A cell is a **near tie** when its relative margin
#' is below `tie_margin` (0.1 by default: preENM default, not from the
#' literature); there the quarter may switch with another climate product,
#' period or calculation scheme (Merkenschlager et al. 2023; Bede-Fazekas &
#' Somodi 2024).
#'
#' Neighbours are compared in a sample of cells (all cells if the raster
#' has at most `n_sample`): for each sampled cell its 4 (rook) or 8 (queen)
#' neighbours with values. A pair **switches** when the two cells use
#' different quarters; its **shift** is the distance between the two
#' quarters on the annual circle, 1 to 6 months; its **jump** is the
#' absolute difference of the variable between the two cells. The jumps are
#' compared with those between neighbours that use the same quarter, which
#' reflect the ordinary gradient of the climate. A cell is on a
#' **boundary** when one of its queen neighbours uses another quarter.
#'
#' **Status and limits.** The measurements (selected quarter, margin, share
#' of switching neighbours, shift and jump) are a preENM method; the
#' problem they measure is established (Booth 2022), and its dependence on
#' the calculation scheme, the data set and the period is documented by
#' Merkenschlager et al. (2023) and Bede-Fazekas & Somodi (2020, 2024).
#' The shares depend on the resolution: finer grids have more cells
#' between two seasons, so fewer of their pairs switch but the jumps stay
#' as large. They describe one climate product and period; run it for each
#' product and period you use, cut to your M (e.g. with [crop_rasters()])
#' or with M among `regions`. Ties take the first quarter, as in WorldClim.
#' The grading of the boundary share (none, below 0.1%, below 1%, below 5%,
#' above) is a preENM default, not from the literature. To test it, vary
#' `tie_margin`, the climate product and the period, and compare the maps
#' of [plot_bioclim_quarters()] with those of the variables themselves.
#'
#' The smooth substitutes of [climate_indices()] (`temp_wet_weighted`,
#' `temp_dry_weighted`, `prec_warm_weighted`, `prec_cold_weighted`, and
#' `pet_wet_weighted` to `pet_cold_weighted` for the PET variables) choose
#' no quarter and cannot switch.
#'
#' @param tmean,prec Monthly mean temperature and precipitation: 12-layer
#'   [terra::SpatRaster]s (January to December) or 12 file paths each, on
#'   the same grid. Without monthly mean temperature use
#'   `(tmax + tmin) / 2`. Values are used in their own units.
#' @param indices Which variables: any of `"bio8"`, `"bio9"`, `"bio18"`,
#'   `"bio19"`, `"pet_wettest_quarter"`, `"pet_driest_quarter"`,
#'   `"pet_warmest_quarter"` and `"pet_coldest_quarter"`. Default: the four
#'   bioclimatic variables, and the four PET variables when `pet` is given.
#' @param pet Optional monthly potential evapotranspiration (12 layers or
#'   files, mm per month), e.g. the monthly PET of ENVIREM, for the PET
#'   variables.
#' @param regions Optional regions for separate summaries: polygons (`sf`,
#'   [terra::SpatVector] or a path) with names in `region_col`, or a list of
#'   tile breaks, e.g. `list(x = c(-30, 5, 30), y = c(30, 60, 90))`, as in
#'   [sample_environment()].
#' @param region_col Column with the region names (default: the first text
#'   column).
#' @param n_sample Number of cells whose neighbours are compared; all cells
#'   when the raster has no more.
#' @param tie_margin Relative margin below which a cell is a near tie.
#' @param seed Seed of the sample (`NULL` for none).
#' @param path Optional folder: the rasters of selected quarters and
#'   margins are written there as `<prefix>quarter_<index>.tif` and
#'   `<prefix>margin_<index>.tif` (recommended for large areas).
#' @param prefix File name prefix.
#' @param overwrite Overwrite existing files. With `FALSE`, existing files
#'   of these names are read instead of computed, even if `tmean` or `prec`
#'   have changed since; a message names them.
#' @return An object of class `bioclim_quarters`: a list with `quarter` (a
#'   categorical [terra::SpatRaster], one layer per index, values 1-12 =
#'   first month of the selected quarter, labelled by the months), `margin`
#'   (margin in the units of the selecting quantity), `relative_margin`
#'   (0-1), `value` (the variable itself), `summary` (one row per index and
#'   region: `cells` sampled, `pairs_rook`, `switch_rook` and `switch_queen`
#'   (shares of neighbour pairs that switch), `boundary` (share of cells on
#'   a boundary), `near_tie` (share of near ties), `shift_median` (months),
#'   `jump_median` and `jump_q90` across switches, `same_median` (median
#'   jump between neighbours on the same quarter), `jump_ratio`
#'   (`jump_median / same_median`) and `grade`), `shifts` (rook pairs that
#'   switch, by shift in months, with counts and shares), `jumps` (one row
#'   per switching rook pair: index, region, shift and jump),
#'   `quarter_shares` (sampled cells per selected quarter) and `settings`.
#' @references Bede-Fazekas, A., Somodi, I. (2020) The way bioclimatic
#'   variables are calculated has impact on potential distribution models.
#'   *Methods in Ecology and Evolution* 11, 1559-1570.
#'   \doi{10.1111/2041-210X.13488}
#'
#' Bede-Fazekas, A., Somodi, I. (2024) Precipitation and temperature
#'   timings underlying bioclimatic variables rearrange under climate change
#'   globally. *Global Change Biology* 30, e17496. \doi{10.1111/gcb.17496}
#'
#' Booth, T.H. (2022) Checking bioclimatic variables that combine
#'   temperature and precipitation data before their use in species
#'   distribution models. *Austral Ecology* 47, 1506-1514.
#'   \doi{10.1111/aec.13234}
#'
#' Merkenschlager, C., Bangelesa, F., Paeth, H., Hertig, E. (2023)
#'   Blessing and curse of bioclimatic variables: a comparison of different
#'   calculation schemes and datasets for species distribution modeling
#'   within the extended Mediterranean area. *Ecology and Evolution* 13,
#'   e10553. \doi{10.1002/ece3.10553}
#'
#' Title, P.O., Bemmels, J.B. (2018) ENVIREM: an expanded set of
#'   bioclimatic and topographic variables increases flexibility and
#'   improves performance of ecological niche modeling. *Ecography* 41,
#'   291-307. \doi{10.1111/ecog.02880}
#' @seealso [plot_bioclim_quarters()]; [climate_indices()] for the
#'   variables and their smooth substitutes.
#' @export
#' @examples
#' # two rainy seasons, spring and late summer, whose sizes change from
#' # west to east: the wettest quarter switches in the middle
#' r <- terra::rast(nrows = 20, ncols = 30, xmin = 0, xmax = 12, ymin = 40,
#'                  ymax = 48, nlyrs = 12)
#' x <- terra::init(r[[1]], "x") / 12
#' y <- terra::init(r[[1]], "y")
#' season <- sin((1:12 - 4) / 12 * 2 * pi)
#' tmean <- terra::rast(lapply(1:12, function(m) 29 - 1.5 * (y - 40) +
#'                               11 * season[m]))
#' spring <- exp(-((1:12 - 3)^2) / 2)
#' summer <- exp(-((1:12 - 8)^2) / 2)
#' prec <- terra::rast(lapply(1:12, function(m) {
#'   20 + 90 * (1 - x) * spring[m] + 90 * x * summer[m]
#' }))
#' bq <- bioclim_quarters(tmean, prec, indices = "bio8")
#' bq
#' plot_bioclim_quarters(bq, "bio8")
bioclim_quarters <- function(tmean, prec, indices = NULL, pet = NULL,
                             regions = NULL, region_col = NULL,
                             n_sample = 1e5, tie_margin = 0.1, seed = 1,
                             path = NULL, prefix = "", overwrite = FALSE) {
  defs <- quarter_index_table()
  if (is.null(indices)) {
    indices <- defs$index[defs$summarise != "pet" | !is.null(pet)]
  }
  bad <- setdiff(indices, defs$index)
  if (length(bad)) {
    stop("Unknown index: ", paste(bad, collapse = ", "), ". Available: ",
         paste(defs$index, collapse = ", "), call. = FALSE)
  }
  defs <- defs[match(indices, defs$index), , drop = FALSE]
  if (any(defs$summarise == "pet") && is.null(pet)) {
    stop("The PET variables need monthly PET in `pet`.", call. = FALSE)
  }
  if (!is.numeric(tie_margin) || length(tie_margin) != 1 ||
      tie_margin < 0 || tie_margin > 1) {
    stop("`tie_margin` must be one number between 0 and 1.", call. = FALSE)
  }
  monthly <- function(x, what) {
    if (is.character(x)) x <- terra::rast(x)
    if (!inherits(x, "SpatRaster") || terra::nlyr(x) != 12) {
      stop("`", what, "` must be 12 monthly layers (January to December).",
           call. = FALSE)
    }
    x
  }
  tmean <- monthly(tmean, "tmean")
  prec <- monthly(prec, "prec")
  if (!is.null(pet)) pet <- monthly(pet, "pet")
  for (o in list(prec, pet)) {
    if (!is.null(o) && !terra::compareGeom(tmean, o, stopOnError = FALSE)) {
      stop("tmean, prec and pet must be on the same grid.", call. = FALSE)
    }
  }
  if (!is.null(path) && !dir.exists(path)) dir.create(path, recursive = TRUE)

  # the 12 quarters (first month 1-12) of each quantity
  q <- function(m) ((m - 1 + 0:2) %% 12) + 1
  need <- unique(c(defs$select_by, defs$summarise))
  stacks <- list()
  if ("tmean" %in% need) {
    stacks$tmean <- terra::rast(lapply(1:12, function(m)
      terra::mean(tmean[[q(m)]])))
  }
  if ("prec" %in% need) {
    stacks$prec <- terra::rast(lapply(1:12, function(m) sum(prec[[q(m)]])))
  }
  if ("pet" %in% need) {
    stacks$pet <- terra::rast(lapply(1:12, function(m)
      terra::mean(pet[[q(m)]])))
  }

  reused <- character(0)
  write_or_keep <- function(r, name) {
    names(r) <- name
    if (is.null(path)) return(r)
    f <- file.path(path, paste0(prefix, name, ".tif"))
    if (file.exists(f) && !overwrite) {
      reused <<- c(reused, basename(f))
      return(terra::rast(f))
    }
    terra::writeRaster(r, f, overwrite = TRUE, gdal = "COMPRESS=DEFLATE")
  }
  labs <- quarter_labels()
  quarter <- margin <- relm <- value <- list()
  for (i in seq_len(nrow(defs))) {
    d <- defs[i, ]
    crit <- stacks[[d$select_by]]
    if (d$pick == "min") crit <- -crit
    w <- terra::which.max(crit)
    best <- max(crit)
    # the best quarter that does not overlap the winner
    alt <- terra::rast(lapply(1:12, function(k) {
      dk <- abs(w - k)
      dk <- terra::ifel(dk > 6, 12 - dk, dk)
      terra::ifel(dk >= 3, crit[[k]], NA)
    }))
    mg <- best - max(alt, na.rm = TRUE)
    rng <- best - min(crit)
    rm <- terra::ifel(rng > 0, mg / rng, 0)
    # quarter sums of precipitation, quarter means of temperature and PET
    val <- terra::selectRange(stacks[[d$summarise]], w)
    w <- write_or_keep(w, paste0("quarter_", d$index))
    levels(w) <- data.frame(id = 1:12, quarter = labs)
    names(w) <- d$index
    quarter[[d$index]] <- w
    mg <- write_or_keep(mg, paste0("margin_", d$index))
    names(mg) <- d$index
    margin[[d$index]] <- mg
    names(rm) <- names(val) <- d$index
    relm[[d$index]] <- rm
    value[[d$index]] <- val
  }
  if (length(reused)) {
    message("Read from existing files instead of computed (overwrite = TRUE ",
            "computes them again): ", paste(reused, collapse = ", "))
  }
  quarter <- terra::rast(quarter)
  margin <- terra::rast(margin)
  relm <- terra::rast(relm)
  value <- terra::rast(value)

  # the sample of cells and their neighbours
  first <- quarter[[1]]
  cells <- if (terra::ncell(first) <= n_sample) {
    terra::cells(first)
  } else {
    with_seed(seed, terra::spatSample(first, n_sample, method = "random",
                                      na.rm = TRUE, cells = TRUE))$cell
  }
  cells <- sort(unique(cells))
  if (length(cells) < 2) {
    stop("Fewer than two cells with values.", call. = FALSE)
  }
  rook <- terra::adjacent(first, cells, directions = "rook", pairs = TRUE)
  queen <- terra::adjacent(first, cells, directions = "queen", pairs = TRUE)
  all_cells <- sort(unique(c(cells, queen[, 2])))
  num <- function(r) {
    v <- terra::extract(r, all_cells)
    v <- as.matrix(v[, names(r), drop = FALSE])
    storage.mode(v) <- "numeric"
    v
  }
  qv <- num(terra::as.int(quarter))
  vv <- num(value)
  mv <- num(relm)
  pos <- function(cl) match(cl, all_cells)
  reg <- rep("all", length(cells))
  regs <- "all"
  if (!is.null(regions)) {
    xy <- terra::xyFromCell(first, cells)
    lab <- assign_regions(data.frame(.x = xy[, 1], .y = xy[, 2]), regions,
                          region_col, first)
    reg <- lab
    regs <- c("all", sort(unique(stats::na.omit(lab))))
  }
  in_region <- function(rg, from) {
    if (rg == "all") rep(TRUE, length(from)) else
      !is.na(reg[match(from, cells)]) & reg[match(from, cells)] == rg
  }

  summ <- list()
  shifts <- list()
  jumps <- list()
  shares <- list()
  for (k in seq_len(nrow(defs))) {
    ix <- defs$index[k]
    qa <- qv[, ix]
    va <- vv[, ix]
    pair_info <- function(pr) {
      a <- pos(pr[, 1])
      b <- pos(pr[, 2])
      ok <- !is.na(qa[a]) & !is.na(qa[b])
      dd <- abs(qa[a] - qa[b])
      data.frame(from = pr[, 1], ok = ok, shift = pmin(dd, 12 - dd),
                 jump = abs(va[a] - va[b]))
    }
    pr <- pair_info(rook)
    pq <- pair_info(queen)
    for (rg in regs) {
      sel_c <- if (rg == "all") rep(TRUE, length(cells)) else
        !is.na(reg) & reg == rg
      cs <- cells[sel_c]
      qc <- qa[pos(cs)]
      cs <- cs[!is.na(qc)]
      qc <- qc[!is.na(qc)]
      r1 <- pr[pr$ok & in_region(rg, pr$from), ]
      q1 <- pq[pq$ok & in_region(rg, pq$from), ]
      sw <- r1[r1$shift > 0, ]
      same <- r1[r1$shift == 0, ]
      bnd <- unique(q1$from[q1$shift > 0])
      rmc <- mv[pos(cs), ix]
      jm <- if (nrow(sw)) stats::median(sw$jump) else NA_real_
      sm <- if (nrow(same)) stats::median(same$jump) else NA_real_
      bshare <- if (length(cs)) mean(cs %in% bnd) else NA_real_
      summ[[length(summ) + 1]] <- data.frame(
        index = ix, region = rg, cells = length(cs),
        pairs_rook = nrow(r1),
        switch_rook = if (nrow(r1)) mean(r1$shift > 0) else NA_real_,
        switch_queen = if (nrow(q1)) mean(q1$shift > 0) else NA_real_,
        boundary = bshare,
        near_tie = if (length(rmc)) mean(rmc < tie_margin, na.rm = TRUE)
                   else NA_real_,
        shift_median = if (nrow(sw)) stats::median(sw$shift) else NA_real_,
        jump_median = jm,
        jump_q90 = if (nrow(sw)) unname(stats::quantile(sw$jump, 0.9))
                   else NA_real_,
        same_median = sm,
        jump_ratio = if (!is.na(jm) && !is.na(sm) && sm > 0) jm / sm
                     else NA_real_,
        grade = quarter_grade(bshare, length(cs)),
        stringsAsFactors = FALSE)
      tb <- tabulate(sw$shift, nbins = 6)
      shifts[[length(shifts) + 1]] <- data.frame(
        index = ix, region = rg, shift = 1:6, pairs = tb,
        share = if (sum(tb)) tb / sum(tb) else 0, stringsAsFactors = FALSE)
      if (nrow(sw)) {
        jumps[[length(jumps) + 1]] <- data.frame(
          index = ix, region = rg, shift = sw$shift, jump = sw$jump,
          stringsAsFactors = FALSE)
      }
      tq <- tabulate(qc, nbins = 12)
      shares[[length(shares) + 1]] <- data.frame(
        index = ix, region = rg, quarter = labs, first_month = 1:12,
        cells = tq, share = if (sum(tq)) tq / sum(tq) else 0,
        stringsAsFactors = FALSE)
    }
  }
  bind <- function(l, empty) {
    out <- if (length(l)) do.call(rbind, l) else empty
    rownames(out) <- NULL
    out
  }
  structure(list(
    quarter = quarter, margin = margin, relative_margin = relm,
    value = value,
    summary = bind(summ, NULL),
    shifts = bind(shifts, NULL),
    jumps = bind(jumps, data.frame(index = character(0),
                                   region = character(0),
                                   shift = numeric(0), jump = numeric(0))),
    quarter_shares = bind(shares, NULL),
    settings = list(indices = defs, n_sample = n_sample,
                    sampled = length(cells),
                    all_cells = terra::ncell(first) <= n_sample,
                    tie_margin = tie_margin, seed = seed,
                    regions = !is.null(regions))),
    class = "bioclim_quarters")
}

#' @export
print.bioclim_quarters <- function(x, ...) {
  s <- x$summary
  st <- x$settings
  say <- function(...) cat(strwrap(paste0(...), width = 76,
                                   initial = "- ", prefix = "  "), sep = "\n")
  pct <- function(p) ifelse(is.na(p), "NA", share_label(p))
  num <- function(v) formatC(v, format = "fg", digits = 2)
  cat("Quarters selected by ", paste(st$indices$index, collapse = ", "),
      ": ", st$sampled, " cells", if (st$all_cells) " (all)" else
        " (a sample)", "\n\n", sep = "")
  cat("IN SHORT\n")
  a <- s[s$region == "all", ]
  for (i in seq_len(nrow(a))) {
    r <- a[i, ]
    sub <- quarter_substitute(r$index)
    if (r$cells < 100) {
      say(r$index, ": too few cells (", r$cells, ") to judge.")
      next
    }
    if (is.na(r$switch_rook) || r$switch_rook == 0) {
      say(r$index, ": no neighbouring cells in the sample use different ",
          "quarters, so the variable does not jump here",
          if (r$near_tie > 0) paste0("; but ", pct(r$near_tie), " of the ",
                                     "cells are near ties and may switch ",
                                     "with another climate product or ",
                                     "period") else "",
          ".")
      next
    }
    common <- x$shifts[x$shifts$index == r$index &
                         x$shifts$region == "all", ]
    top <- common$shift[which.max(common$pairs)]
    say(r$index, ": ", pct(r$boundary), " of the cells lie on a boundary ",
        "where the quarter changes (", r$grade, "); ", pct(r$switch_rook),
        " of neighbouring pairs use different quarters, most often ", top,
        " month", if (top > 1) "s", " apart. Across a boundary the value ",
        "jumps by a median of ", num(r$jump_median),
        if (!is.na(r$jump_ratio)) paste0(", ", num(r$jump_ratio),
                                         " times the step between ",
                                         "neighbours on the same quarter")
        else "",
        ". ", pct(r$near_tie), " of the cells are near ties.",
        if (r$grade != "negligible") paste0(
          " Check the map of ", r$index, " there",
          if (!is.na(sub)) paste0(", or use ", sub, ", which chooses no ",
                                  "quarter") else "", ".") else "")
  }
  if (st$regions) {
    w <- s[s$region != "all", ]
    w <- w[!is.na(w$boundary), ]
    if (nrow(w)) {
      m <- w[which.max(w$boundary), ]
      say("Most boundaries: ", m$index, " in ", m$region, " (",
          pct(m$boundary), " of its cells).")
    }
  }
  cat("\n")
  out <- s[c("index", "region", "cells", "boundary", "switch_rook",
             "near_tie", "shift_median", "jump_median", "same_median",
             "jump_ratio", "grade")]
  if (!st$regions) out$region <- NULL
  for (cl in c("boundary", "switch_rook", "near_tie")) {
    out[[cl]] <- pct(out[[cl]])
  }
  for (cl in c("jump_median", "same_median", "jump_ratio")) {
    out[[cl]] <- num(out[[cl]])
  }
  print(out, row.names = FALSE)
  cat("\n")
  cat(strwrap(paste0(
    "boundary = share of cells with a queen neighbour on another quarter; ",
    "switch_rook = share of neighbour pairs (4 neighbours) on different ",
    "quarters (8 neighbours: switch_queen in $summary); near_tie = relative margin below ",
    st$tie_margin, " (the best non-overlapping quarter within that share ",
    "of the range of the 12 quarters); shift_median = months between the ",
    "quarters of switching pairs (1-6); jump = absolute difference of the ",
    "variable across a switch, in its units; same_median = the same between ",
    "neighbours on the same quarter; jump_ratio = jump_median / ",
    "same_median. Grades of the boundary share: none, negligible (below ",
    "0.1%), local (below 1%), noticeable (below 5%), widespread: preENM ",
    "defaults, not from the literature. Shares depend on the resolution; ",
    "see ?bioclim_quarters."), width = 76), sep = "\n")
  invisible(x)
}

#' Map the quarters selected by bioclimatic variables
#'
#' Maps from [bioclim_quarters()]: the quarter a variable uses in each cell,
#' with the boundaries where neighbouring cells use different quarters, and
#' the relative margin by which the quarter won (0 = an exact tie between
#' two seasons). The boundaries are drawn on the map of quarters only, so
#' that the low margins along them stay visible on the other.
#'
#' Large rasters are drawn from a regular sample of at most `max_cells`
#' cells, and the boundaries are found on that sample, so on a coarse
#' sample they are approximate. The legend gives the cells of each quarter
#' in the sample of [bioclim_quarters()], with their share.
#'
#' @param x A result of [bioclim_quarters()].
#' @param index The variable to map (default: the first).
#' @param type `"both"` (side by side), `"quarter"` or `"margin"`.
#' @param boundaries Draw the boundaries in black on the map of quarters.
#' @param max_cells Largest number of cells drawn.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
#'   `c("fig.png", "fig.pdf")`; the format follows the extension, and a
#'   name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot, or for `type = "both"` invisibly a list of two.
#' @references Booth, T.H. (2022) Checking bioclimatic variables that
#'   combine temperature and precipitation data before their use in species
#'   distribution models. *Austral Ecology* 47, 1506-1514.
#'   \doi{10.1111/aec.13234}
#' @export
#' @examples
#' r <- terra::rast(nrows = 20, ncols = 30, xmin = 0, xmax = 12, ymin = 40,
#'                  ymax = 48, nlyrs = 12)
#' x <- terra::init(r[[1]], "x") / 12
#' y <- terra::init(r[[1]], "y")
#' season <- sin((1:12 - 4) / 12 * 2 * pi)
#' tmean <- terra::rast(lapply(1:12, function(m) 29 - 1.5 * (y - 40) +
#'                               11 * season[m]))
#' spring <- exp(-((1:12 - 3)^2) / 2)
#' summer <- exp(-((1:12 - 8)^2) / 2)
#' prec <- terra::rast(lapply(1:12, function(m) {
#'   20 + 90 * (1 - x) * spring[m] + 90 * x * summer[m]
#' }))
#' bq <- bioclim_quarters(tmean, prec, indices = "bio8")
#' plot_bioclim_quarters(bq, type = "quarter")
plot_bioclim_quarters <- function(x, index = NULL,
                                  type = c("both", "quarter", "margin"),
                                  boundaries = TRUE, max_cells = 5e5,
                                  base_size = 11, file = NULL, width = NULL,
                                  height = NULL) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file,
                     if (is.null(width)) {
                       if (match.arg(type) == "both") 3750 else 1950
                     } else width,
                     if (is.null(height)) 1650 else height))
  }
  if (!inherits(x, "bioclim_quarters")) {
    stop("`x` must come from bioclim_quarters().", call. = FALSE)
  }
  type <- match.arg(type)
  if (is.null(index)) index <- names(x$quarter)[1]
  if (length(index) != 1 || !index %in% names(x$quarter)) {
    stop("`index` must be one of ", paste(names(x$quarter), collapse = ", "),
         ".", call. = FALSE)
  }
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  qr <- terra::as.int(x$quarter[[index]])
  mr <- x$relative_margin[[index]]
  r <- c(qr, mr)
  names(r) <- c("quarter", "margin")
  if (terra::ncell(r) > max_cells) {
    r <- terra::spatSample(r, max_cells, method = "regular",
                           as.raster = TRUE)
  }
  bnd <- NULL
  if (boundaries) {
    hi <- terra::focal(r[["quarter"]], 3, "max", na.rm = TRUE)
    lo <- terra::focal(r[["quarter"]], 3, "min", na.rm = TRUE)
    b <- terra::ifel(!is.na(r[["quarter"]]) & hi != lo, 1, NA)
    bnd <- terra::as.data.frame(b, xy = TRUE, na.rm = TRUE)
  }
  d <- terra::as.data.frame(r, xy = TRUE, na.rm = TRUE)
  crd <- if (terra::is.lonlat(r)) ggplot2::coord_quickmap() else
    ggplot2::coord_equal()
  labs <- quarter_labels()
  sh <- x$quarter_shares[x$quarter_shares$index == index &
                           x$quarter_shares$region == "all", ]
  present <- sh$first_month[sh$cells > 0]
  present <- sort(union(present, unique(d$quarter)))
  lv <- labs[present]
  d$quarter <- factor(labs[d$quarter], lv)
  cnt <- sh$cells[match(present, sh$first_month)]
  cnt[is.na(cnt)] <- 0
  leg <- paste0(lv, ": ", cnt, " (", share_label(cnt / max(1, sum(cnt))),
                ")")
  pal <- quarter_palette()[present]
  bnd_layer <- if (!is.null(bnd) && nrow(bnd)) {
    ggplot2::geom_tile(data = bnd, ggplot2::aes(.data$x, .data$y),
                       inherit.aes = FALSE, fill = "black")
  }
  def <- x$settings$indices
  def <- def[def$index == index, ]
  nb <- if (!is.null(bnd)) nrow(bnd) else 0
  sub_b <- if (boundaries) paste0("\nBlack: cells next to a cell on another ",
                                  "quarter (", nb, " drawn).") else ""
  p_q <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y,
                                         fill = .data$quarter)) +
    ggplot2::geom_raster() + bnd_layer +
    ggplot2::scale_fill_manual(values = stats::setNames(pal, lv),
                               labels = leg, name = "Quarter (cells)",
                               drop = FALSE) +
    crd +
    ggplot2::labs(x = NULL, y = NULL,
                  title = paste0(index, ": selected quarter"),
                  subtitle = paste0("The quarter with the ", def$criterion,
                                    ".", sub_b)) +
    theme_enm(base_size, ink, muted)
  p_m <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y,
                                         fill = .data$margin)) +
    ggplot2::geom_raster() +
    ggplot2::scale_fill_viridis_c(limits = c(0, 1),
                                  name = "Relative\nmargin") +
    crd +
    ggplot2::labs(x = NULL, y = NULL,
                  title = paste0(index, ": margin of the selected quarter"),
                  subtitle = paste0("Lead over the best non-overlapping ",
                                    "quarter / range of the 12 quarters;\n",
                                    "0 = two seasons tie, 1 = one clear ",
                                    "season.")) +
    theme_enm(base_size, ink, muted)
  switch(type,
         quarter = p_q,
         margin = p_m,
         both = {
           print_side_by_side(list(p_q, p_m))
           invisible(list(p_q, p_m))
         })
}

# The quarter-selected variables (internal)
quarter_index_table <- function() {
  data.frame(
    index = c("bio8", "bio9", "bio18", "bio19", "pet_wettest_quarter",
              "pet_driest_quarter", "pet_warmest_quarter",
              "pet_coldest_quarter"),
    select_by = c("prec", "prec", "tmean", "tmean", "prec", "prec",
                  "tmean", "tmean"),
    pick = c("max", "min", "max", "min", "max", "min", "max", "min"),
    summarise = c("tmean", "tmean", "prec", "prec", "pet", "pet", "pet",
                  "pet"),
    stat = c("mean", "mean", "sum", "sum", "mean", "mean", "mean", "mean"),
    criterion = c("highest precipitation", "lowest precipitation",
                  "highest mean temperature", "lowest mean temperature",
                  "highest precipitation", "lowest precipitation",
                  "highest mean temperature", "lowest mean temperature"),
    stringsAsFactors = FALSE)
}

# Names of the 12 quarters by their months, e.g. "JFM" (internal)
quarter_labels <- function() {
  m <- c("J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D")
  vapply(1:12, function(i) paste(m[((i - 1 + 0:2) %% 12) + 1],
                                 collapse = ""), character(1))
}

# Colours of the 12 quarters: ColorBrewer Paired, ordered round the year
# so that neighbouring quarters differ (internal)
quarter_palette <- function() {
  c("#1f78b4", "#a6cee3", "#33a02c", "#b2df8a", "#ff7f00", "#fdbf6f",
    "#e31a1c", "#fb9a99", "#6a3d9a", "#cab2d6", "#b15928", "#ffff99")
}

# Grade of the share of cells on a boundary (internal; preENM defaults)
quarter_grade <- function(p, n) {
  if (is.na(p) || n == 0) return(NA_character_)
  if (p == 0) "none" else if (p < 0.001) "negligible" else
    if (p < 0.01) "local" else if (p < 0.05) "noticeable" else "widespread"
}

# Smooth substitute of a quarter-selected variable (internal)
quarter_substitute <- function(index) {
  s <- c(bio8 = "temp_wet_weighted", bio9 = "temp_dry_weighted",
         bio18 = "prec_warm_weighted", bio19 = "prec_cold_weighted",
         pet_wettest_quarter = "pet_wet_weighted",
         pet_driest_quarter = "pet_dry_weighted",
         pet_warmest_quarter = "pet_warm_weighted",
         pet_coldest_quarter = "pet_cold_weighted")
  unname(s[index])
}
