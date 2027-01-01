# Spatial scaling of niche breadth and shape ----------------------------------

#' How niche breadth and shape change with grain
#'
#' In plain words: the same records describe a wider or narrower niche
#' depending on the cell size of the climate layers they are matched to.
#' A record placed in a 1 km cell gets the climate of that cell; in a
#' 100 km cell it gets the average of a large area, and records that fall
#' in the same coarse cell become one. `niche_scaling()` measures the
#' breadth and the shape of the niche occupied by the records at a series
#' of coarser grains and says how much they change. Lu & Jetz (2026) did
#' this for 1810 bird species and found that a quarter of them had a niche
#' breadth twice as large (or half as large) at a 100 times coarser grain,
#' and that which species count as niche specialists depends on the grain.
#' Use it to see whether the grain of the predictors matters for a niche
#' estimate, before choosing the grain or comparing niche breadths between
#' species or studies that used different grains. It fits no model.
#'
#' **At each grain** (the native resolution times each of `factors`):
#' 1. The layers are aggregated with GDAL to the mean (`method`) of the
#'    native cells, as in [grain_sensitivity()], but only over the coarse
#'    cells that hold records, so that a global 30 arc-second layer is not
#'    averaged as a whole. The records keep their coordinates, as in Lu &
#'    Jetz (2026): this mimics records that are only accurate to that grain.
#' 2. With `dedupe = TRUE` (default, as in Lu & Jetz 2026) the records that
#'    fall in the same cell count once.
#' 3. The covariance matrix S of the variables at the records gives the
#'    **niche breadth**, the generalized variance det(S) (Lu et al. 2021).
#'    It is the product of the **univariate breadths** (the variance of
#'    each variable) and the **niche shape**, det(R), the determinant of the
#'    correlation matrix: 1 - rho^2 for two variables, 1 for a round niche
#'    and close to 0 for an elongated one, whose variables change together.
#'
#' **Thinning replicates.** With `thin_km`, the records are first thinned by
#' distance [thin_distance()] `n_rep` times; every metric is computed for
#' each thinned set, and the median per grain is reported, with the 2.5%
#' and 97.5% quantiles (Lu & Jetz 2026 used 100 sets).
#'
#' **Scale dependence.** For the breadth, each univariate breadth and the
#' shape: `fold`, the value at the coarsest grain divided by the value at
#' the finest; `range_fold`, the largest value divided by the smallest;
#' `cv`, the coefficient of variation (SD / mean) across grains, the scale
#' variability of Lu & Jetz (2026); `slope_km`, the slope of log2(value) on
#' the cell size in km, their scale slope (positive: larger at coarser
#' grains); and `slope_doubling`, the slope of log2(value) on log2(cell
#' size), i.e. the change in log2 units per doubling of the cell, which,
#' unlike `slope_km`, does not depend on the grains chosen. Because the
#' breadth is the product of its parts, its log2 fold change is the sum of
#' the log2 fold changes of the univariate breadths and of the shape
#' (exactly without thinning replicates, nearly so with them, as medians
#' are taken per part): `contribution` says which variable drives the
#' change. All these measures are unit-free: rescaling a variable (e.g. mm
#' to cm) changes the breadth by a constant factor at every grain and
#' leaves them unchanged.
#'
#' **Status, assumptions and limits.** Adapted from Lu & Jetz (2026), with
#' the generalized variance and its partition from Lu et al. (2021).
#' `slope_doubling`, `range_fold` and `contribution` are preENM additions.
#' The breadth describes the realized niche occupied by the records, not
#' the fundamental niche, and is sensitive to sampling bias: thin the
#' records first, or give `thin_km`. The generalized variance needs no
#' normal distribution, but one far record can widen it, so remove outliers
#' first (e.g. with the outlier tests of [filter_occurrences()]). Removing
#' duplicates at coarse grains gives isolated records in rare conditions
#' more weight, and can widen the niche at coarse grains (Lu & Jetz 2026); `dedupe = FALSE` shows how much
#' of the change comes from that. The covariance needs records: fewer than
#' `min_records` at a grain are flagged. Averaging smooths extremes, so fine
#' structure such as cold summits is lost at coarse grains, which is part
#' of what is measured. Lu & Jetz (2026) studied birds with two variables;
#' how general their figures are for other groups is not known. The rank of
#' species is less sensitive than the values: across 20, 40 and 80 km cells,
#' Rahimi & Jung (2026) found the breadths of climatic niches of range maps
#' correlated at rho = 0.99 (40 km) and 0.95 (80 km) with those at 20 km.
#'
#' **What to vary.** `factors` (grains up to the accuracy of the records
#' and to the grain the model will use), `vars` (the effect differs between
#' variables: temperature changed more than precipitation in Lu & Jetz
#' 2026), `dedupe`, and `thin_km` and `n_rep`.
#'
#' @param records Presence records: a data.frame with coordinates, a CSV path,
#'   an `sf` object or a [terra::SpatVector]. Results of a filter or thinning
#'   are taken as they are (see [step_results]).
#' @param env Predictor layers at their native grain: a [terra::SpatRaster]
#'   or file paths.
#' @param vars Names of the variables that span the niche (at least two;
#'   default: all layers), or the result of [select_variables()]. Lu & Jetz (2026) used temperature and
#'   precipitation.
#' @param factors Aggregation factors (whole numbers, 1 = native grain).
#'   The default spans a 128-fold change, as in Lu & Jetz (2026).
#' @param method GDAL resampling method for aggregation: `"average"`
#'   (default), `"med"` (median) or `"near"`.
#' @param dedupe Count records that fall in the same cell once at each
#'   grain.
#' @param thin_km Optional minimum distance (km) for thinning the records
#'   before the analysis, repeated `n_rep` times ([thin_distance()]).
#' @param n_rep Number of thinning runs when `thin_km` is given.
#' @param min_records Fewest records at a grain for a covariance worth
#'   reading (a preENM default, not from the literature).
#' @param coords,points_crs Coordinate columns and their CRS when `records`
#'   is a table.
#' @param seed Random seed for the thinning (`NULL` for none).
#' @param file Optional file name(s): the plot of the scaling
#'   ([plot_niche_scaling()]) is saved there.
#' @param width,height Size of the saved figure in pixels.
#' @param verbose Print progress.
#' @return An object of class `niche_scaling`:
#'   * `table`: one row per grain: `factor`, `cell_km` (side of a square
#'     cell of the same area at the records' median latitude), `records`
#'     (records used, median over thinning runs), `breadth`, one column per
#'     variable (its variance), `shape`, `breadth_all` (the breadth with
#'     the duplicates in a cell kept, equal to `breadth` when `dedupe =
#'     FALSE`), and with thinning replicates the 2.5% and 97.5% quantiles
#'     of each measure (`_lo`, `_hi`);
#'   * `scaling`: one row per measure (`breadth`, each variable, `shape`)
#'     with `finest`, `coarsest`, `fold`, `log2_fold`, `range_fold`, `cv`,
#'     `slope_km`, `slope_doubling` and `contribution` (share of the log2
#'     fold change of the breadth, for the variables and the shape);
#'   * `replicates`: the metrics for every thinning run and grain;
#'   * `ellipses`: per grain, the mean and covariance of the first two
#'     variables in the first run, for [plot_niche_scaling()];
#'   * `records`: values of the first two variables at the records used at
#'     the finest grain (first run);
#'   * `notes` and `settings`.
#'
#'   See [plot_niche_scaling()] and [write_niche_scaling()].
#' @references Lu, M., Jetz, W. (2026) The spatial scaling of species'
#'   climatic niche geometry. *Global Ecology and Biogeography* 35, e70350.
#'   \doi{10.1111/geb.70350}
#'
#'   Lu, M., Winner, K., Jetz, W. (2021) A unifying framework for
#'   quantifying and comparing n-dimensional hypervolumes. *Methods in
#'   Ecology and Evolution* 12, 1953-1968. \doi{10.1111/2041-210X.13665}
#'
#'   Lu, M., Jetz, W. (2023) Scale-sensitivity in the measurement and
#'   interpretation of environmental niches. *Trends in Ecology & Evolution*
#'   38, 554-567. \doi{10.1016/j.tree.2023.01.003}
#'
#'   Rahimi, E., Jung, C. (2026) A global dataset of climatic niche grid
#'   space for biodiversity. *Scientific Data*, article in press.
#'   \doi{10.1038/s41597-026-08979-2}
#' @seealso [grain_sensitivity()] for the effect of grain on the choice of
#'   variables, [niche_overlap()] for niche breadth in a grid of
#'   environmental space.
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 300)
#' ns <- niche_scaling(sim$presence, sim$env, factors = c(1, 2, 4, 8),
#'                     verbose = FALSE)
#' ns
#' plot_niche_scaling(ns)
#' plot_niche_scaling(ns, type = "ellipses")
niche_scaling <- function(records, env, vars = NULL,
                          factors = c(1, 2, 4, 8, 16, 32, 64, 128),
                          method = c("average", "med", "near"),
                          dedupe = TRUE, thin_km = NULL, n_rep = 100,
                          min_records = 20, coords = NULL,
                          points_crs = "EPSG:4326", seed = 1, file = NULL,
                          width = 2400, height = 1600, verbose = TRUE) {
  method <- match.arg(method)
  say <- function(...) if (verbose) message(...)
  factors <- sort(unique(as.integer(round(factors))))
  if (!length(factors) || any(factors < 1)) {
    stop("`factors` must be whole numbers of at least 1.", call. = FALSE)
  }
  env <- as_grid(env)
  vars <- vars_of(vars, names(env))
  if (is.null(vars)) vars <- names(env)
  miss <- setdiff(vars, names(env))
  if (length(miss)) stop("Not in `env`: ", paste(miss, collapse = ", "),
                         call. = FALSE)
  if (length(vars) < 2) {
    stop("Give at least two variables: breadth and shape need a ",
         "covariance matrix.", call. = FALSE)
  }
  env <- env[[vars]]
  if (is.character(records) && length(records) == 1) {
    records <- read_any_csv(records)
  }
  p <- as_points(records, coords, points_crs)
  lat0 <- stats::median(terra::crds(terra::project(p, "EPSG:4326"))[, 2])
  p <- terra::project(p, terra::crs(env))
  xy <- terra::crds(p)

  # records with values at the native grain
  v1 <- terra::extract(env, xy)
  ok <- stats::complete.cases(v1)
  if (sum(ok) < length(vars) + 1) {
    stop("Too few records with values in `env` (", sum(ok), ").",
         call. = FALSE)
  }
  notes <- character(0)
  if (any(!ok)) {
    notes <- c(notes, paste0(sum(!ok), " record(s) without values at the ",
                             "native grain were left out"))
  }
  xy <- xy[ok, , drop = FALSE]
  n <- nrow(xy)

  # thinning runs (indices into xy)
  if (is.null(thin_km)) {
    runs <- list(seq_len(n))
  } else {
    pll <- terra::crds(terra::project(terra::vect(xy, crs = terra::crs(env)),
                                      "EPSG:4326"))
    th <- thin_distance(data.frame(lon = pll[, 1], lat = pll[, 2]),
                        dist_km = thin_km, n_rep = n_rep, seed = seed,
                        coords = c("lon", "lat"))
    runs <- th$replicates
  }

  cell_km <- function(r) {
    rs <- terra::res(r)
    if (terra::is.lonlat(r)) {
      sqrt(rs[1] * 111.32 * cos(lat0 * pi / 180) * rs[2] * 111.32)
    } else {
      sqrt(prod(rs)) * unit_m(r) / 1000
    }
  }
  tmp <- tempfile("preENM_scaling")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  win <- terra::ext(terra::vect(xy, crs = terra::crs(env)))
  metric_names <- c("breadth", vars, "shape")
  reps <- list()
  ell <- list()
  km <- numeric(0)
  for (f in factors) {
    say(sprintf("Grain x%d ...", f))
    eg <- if (f == 1) env else suppressWarnings(aggregate_on_disk(
      env, f, method, file.path(tmp, paste0("x", f)), window = win))
    km[as.character(f)] <- cell_km(eg)
    vals <- as.matrix(terra::extract(eg, xy)[, vars, drop = FALSE])
    cell <- terra::cellFromXY(eg, xy)
    for (r in seq_along(runs)) {
      all <- runs[[r]]
      all <- all[stats::complete.cases(vals[all, , drop = FALSE])]
      idx <- if (dedupe) all[!duplicated(cell[all])] else all
      X <- vals[idx, , drop = FALSE]
      m <- niche_geometry(X)
      # the breadth with duplicates kept, to see what removing them does
      b_all <- if (dedupe) niche_geometry(vals[all, , drop = FALSE])[[1]]
        else m[[1]]
      reps[[length(reps) + 1]] <- data.frame(
        run = r, factor = f, cell_km = km[[as.character(f)]],
        records = length(idx), t(m), breadth_all = b_all,
        check.names = FALSE)
      if (r == 1) {
        ell[[as.character(f)]] <- list(
          mean = colMeans(X[, 1:2, drop = FALSE]),
          cov = if (nrow(X) > 2) stats::cov(X[, 1:2, drop = FALSE]) else NULL,
          n = nrow(X))
        if (f == factors[1]) first <- as.data.frame(X[, 1:2, drop = FALSE])
      }
    }
    if (f > 1) unlink(file.path(tmp, paste0("x", f)), recursive = TRUE)
  }
  reps <- do.call(rbind, reps)
  rownames(reps) <- NULL

  # medians (and quantiles) per grain
  per <- split(reps, reps$factor)
  tab <- do.call(rbind, lapply(per, function(d) {
    o <- data.frame(factor = d$factor[1], cell_km = d$cell_km[1],
                    records = stats::median(d$records))
    for (m in c(metric_names, "breadth_all")) {
      o[[m]] <- stats::median(d[[m]], na.rm = TRUE)
    }
    if (length(runs) > 1) {
      for (m in metric_names) {
        q <- stats::quantile(d[[m]], c(0.025, 0.975), na.rm = TRUE,
                             names = FALSE)
        o[[paste0(m, "_lo")]] <- q[1]
        o[[paste0(m, "_hi")]] <- q[2]
      }
    }
    o
  }))
  tab <- tab[order(tab$factor), , drop = FALSE]
  rownames(tab) <- NULL
  tab[c(metric_names, "breadth_all")] <- lapply(
    tab[c(metric_names, "breadth_all")], function(z) {
    z[!is.finite(z)] <- NA_real_
    z
  })

  sc <- scaling_metrics(tab, metric_names)
  few <- tab$factor[tab$records < min_records]
  if (length(few)) {
    notes <- c(notes, paste0("fewer than ", min_records, " records at grain",
                             if (length(few) > 1) "s", " x",
                             paste(few, collapse = ", x"), ": the covariance ",
                             "there is unreliable"))
  }

  out <- list(table = tab, scaling = sc, replicates = reps, ellipses = ell,
              records = first, notes = notes,
              settings = list(vars = vars, factors = factors,
                              method = method, dedupe = dedupe,
                              thin_km = thin_km, n_rep = length(runs),
                              n_records = n, min_records = min_records,
                              native_res = terra::res(env),
                              lonlat = terra::is.lonlat(env)))
  class(out) <- "niche_scaling"
  if (!is.null(file)) {
    save_figure(plot_niche_scaling(out), file, width, height)
  }
  out
}

# Generalized variance and its partition (internal): det(S), the variances
# and det(R) = det(S) / prod(var). NA when there are too few rows or a
# variable is constant.
niche_geometry <- function(X) {
  k <- ncol(X)
  out <- stats::setNames(rep(NA_real_, k + 2),
                         c("breadth", colnames(X), "shape"))
  if (nrow(X) < k + 1) return(out)
  S <- stats::cov(X)
  v <- diag(S)
  out[colnames(X)] <- v
  if (any(!is.finite(v)) || any(v <= 0)) return(out)
  sh <- det(stats::cov2cor(S))
  sh <- min(max(sh, 0), 1)
  out["shape"] <- sh
  out["breadth"] <- prod(v) * sh
  out
}

# Scale dependence of each measure across grains (internal)
scaling_metrics <- function(tab, metric_names) {
  rows <- lapply(metric_names, function(m) {
    y <- tab[[m]]
    g <- tab$cell_km
    ok <- is.finite(y) & y > 0
    if (sum(ok) < 2) {
      return(data.frame(measure = m, finest = y[1], coarsest = y[length(y)],
                        fold = NA_real_, log2_fold = NA_real_,
                        range_fold = NA_real_, cv = NA_real_,
                        slope_km = NA_real_, slope_doubling = NA_real_))
    }
    yo <- y[ok]
    go <- g[ok]
    ly <- log2(yo)
    slope <- function(x) {
      if (stats::var(x) == 0) return(NA_real_)
      unname(stats::coef(stats::lm(ly ~ x))[2])
    }
    data.frame(measure = m, finest = yo[1], coarsest = yo[length(yo)],
               fold = yo[length(yo)] / yo[1],
               log2_fold = ly[length(ly)] - ly[1],
               range_fold = max(yo) / min(yo),
               cv = stats::sd(yo) / mean(yo),
               slope_km = slope(go), slope_doubling = slope(log2(go)))
  })
  sc <- do.call(rbind, rows)
  b <- sc$log2_fold[1]
  sc$contribution <- if (is.finite(b) && abs(b) > 1e-12) {
    c(NA_real_, sc$log2_fold[-1] / b)
  } else NA_real_
  rownames(sc) <- NULL
  sc
}

# Graded reading of a fold change (internal): limits 1.25 (preENM default)
# and 2 (the twofold difference counted by Lu & Jetz 2026)
fold_grade <- function(f) {
  if (!is.finite(f)) return("cannot be judged")
  a <- abs(log2(f))
  if (a < log2(1.25)) "little" else if (a < 1) "moderately" else "strongly"
}

#' @export
print.niche_scaling <- function(x, digits = 3, ...) {
  t <- x$table
  s <- x$settings
  sc <- x$scaling
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  km <- function(v) paste0(if (v < 10) signif(v, 2) else round(v), " km")
  # a factor in words: "1.52 times", "250 000 times", "1/3 200 of"
  big <- function(v) format(signif(v, 2), big.mark = " ", scientific = FALSE,
                            trim = TRUE)
  fx <- function(f) {
    if (is.finite(f) && f > 0 && f < 0.1) return(paste0("1/", big(1 / f), " of"))
    if (is.finite(f) && f >= 100) return(paste(big(f), "times"))
    paste0(formatC(f, digits = 2, format = "f"), " times")
  }
  n <- nrow(t)
  cat("Niche scaling: ", length(s$vars), " variables (",
      paste(s$vars, collapse = ", "), "), ", n, " grain(s) from ",
      km(t$cell_km[1]), " to ", km(t$cell_km[n]), "; ", s$n_records,
      " records", if (s$n_rep > 1) paste0(", ", s$n_rep, " thinning runs at ",
                                         s$thin_km, " km"),
      "\n\nIN SHORT\n", sep = "")
  b <- sc[sc$measure == "breadth", ]
  if (n < 2) {
    say("Only one grain was examined: nothing to compare. Give several `factors`.")
  } else if (!is.finite(b$fold)) {
    say(paste0("The niche breadth cannot be compared between grains: too ",
               "few records or a constant variable at some grains."))
  } else {
    g <- fold_grade(b$fold)
    dir <- if (b$fold >= 1) "wider" else "narrower"
    say(paste0("The niche breadth depends ", g, " on the grain: at ",
               km(t$cell_km[n]), " it is ", fx(b$fold), " the breadth at ",
               km(t$cell_km[1]), if (g != "little") paste0(" (", dir, ")"),
               "; across all grains the largest is ", fx(b$range_fold),
               " the smallest."))
    v <- sc[sc$measure %in% s$vars, ]
    if (any(is.finite(v$contribution)) && g != "little") {
      j <- which.max(abs(v$contribution))
      say(paste0("The change comes mostly from ", v$measure[j], " (",
                 round(100 * v$contribution[j]), "% of the log change of ",
                 "the breadth). Its variance becomes ", fx(v$fold[j]),
                 " the value at the finest grain."))
    }
    sh <- sc[sc$measure == "shape", ]
    if (is.finite(sh$fold)) {
      differs <- abs(sh$fold - 1) >= 0.2
      say(paste0("The niche shape changes by ", if (differs) "20% or more" else
        "less than 20%", " (", formatC(sh$finest, digits = 2, format = "f"),
        " to ", formatC(sh$coarsest, digits = 2, format = "f"), ")",
        if (differs) paste0(": the variables are ", if (sh$coarsest <
          sh$finest) "more" else "less", " correlated at the coarsest ",
          "grain") else "", "."))
    }
    if (s$dedupe && n >= 2) {
      fa <- t$breadth_all[n] / t$breadth_all[1]
      if (is.finite(fa) && is.finite(b$fold) &&
          abs(log2(b$fold)) >= log2(1.25)) {
        share <- log2(fa) / log2(b$fold)
        say(paste0("With the duplicates in a cell kept, the breadth becomes ",
                   fx(fa), " the value at the finest grain instead: ", if (share < 0.5) paste0(
                     "most of the change comes from counting the records ",
                     "of a cell once (", t$records[1], " records at the ",
                     "finest grain, ", t$records[n], " at the coarsest), ",
                     "which gives isolated records in rare conditions more ",
                     "weight.") else paste0(
                       "the change comes mostly from the averaging of the ",
                       "climate, not from counting the records of a cell ",
                       "once.")))
      }
    }
    if (g == "strongly") {
      say(paste0("Niche breadths estimated at different grains are not ",
                 "comparable here: estimate breadth at a grain matched to ",
                 "the accuracy of the records, and compare species or ",
                 "studies only at the same grain."))
    } else if (g == "moderately") {
      say(paste0("Report the grain with the niche breadth, and compare ",
                 "breadths between species or studies at the same grain."))
    } else {
      say("Over these grains the niche estimate hardly depends on the grain.")
    }
  }
  for (nt in x$notes) say(paste0("Warning: ", nt, "."))
  cat("\n")
  show <- t[c("factor", "cell_km", "records", "breadth", s$vars, "shape",
              if (s$dedupe) "breadth_all")]
  num <- vapply(show, is.double, logical(1))
  show[num] <- lapply(show[num], signif, digits)
  print(show, row.names = FALSE)
  cat("\n")
  ss <- sc
  ss[-1] <- lapply(ss[-1], signif, digits)
  print(ss, row.names = FALSE)
  cat("", strwrap(paste0(
    "breadth = generalized variance det(S) of the variables at the records ",
    "(Lu et al. 2021); the columns named after the variables are their ",
    "variances; shape = det(R), the determinant of the correlation matrix ",
    "(1 - rho^2 for two variables); breadth_all = breadth with the ",
    "duplicates in a cell kept. ", if (s$n_rep > 1) paste0(
      "Values are medians of ", s$n_rep, " thinning runs. ") else "",
    "fold = coarsest / finest; range_fold = largest / smallest; cv = ",
    "SD / mean across grains (scale variability) and slope_km = slope of ",
    "log2(value) on cell size in km (scale slope), both as Lu & Jetz ",
    "(2026); slope_doubling = change of log2(value) per doubling of the ",
    "cell; contribution = share of the log2 fold change of the breadth. ",
    "The twofold limit for a strong change is the difference Lu & Jetz ",
    "(2026) counted (a quarter of 1810 bird species over a 100-fold change ",
    "of grain); 1.25 for a moderate change, 20% for the shape (after their ",
    "figures) and min_records = ", s$min_records, " are preENM defaults, ",
    "not from the literature."), width = 76), sep = "\n")
  sensitivity_footer("the grain of the rasters")
  invisible(x)
}

#' Plot how niche breadth and shape change with grain
#'
#' `type = "scaling"`: the niche breadth, the univariate breadths and the
#' shape at each grain, relative to the finest grain (1 = no change), on
#' log2 axes. A dotted line shows the breadth with the duplicates in a cell
#' kept, when `niche_scaling()` removed them. With thinning replicates,
#' bands show the 2.5-97.5% range of the runs. `type = "ellipses"`: the niche at each grain in the space of
#' the first two variables, drawn as the ellipse that holds 95% of a
#' normal distribution with the covariance of the records, over the
#' records at the finest grain.
#'
#' @param x A `niche_scaling` from [niche_scaling()].
#' @param type `"scaling"` or `"ellipses"`.
#' @param base_size Base font size.
#' @param file Optional file name(s) to save the figure; the format follows
#'   the extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object (invisibly the saved file names when `file` is
#'   given).
#' @references Lu, M., Jetz, W. (2026) The spatial scaling of species'
#'   climatic niche geometry. *Global Ecology and Biogeography* 35, e70350.
#'   \doi{10.1111/geb.70350}
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 300)
#' ns <- niche_scaling(sim$presence, sim$env, factors = c(1, 2, 4, 8),
#'                     verbose = FALSE)
#' plot_niche_scaling(ns)
#' plot_niche_scaling(ns, type = "ellipses")
plot_niche_scaling <- function(x, type = c("scaling", "ellipses"),
                               base_size = 11, file = NULL, width = 2400,
                               height = 1600) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "niche_scaling")) {
    stop("`x` must come from niche_scaling().", call. = FALSE)
  }
  type <- match.arg(type)
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  t <- x$table
  s <- x$settings
  kmlab <- function(v) ifelse(v < 10, format(signif(v, 2)),
                              format(round(v)))
  if (type == "scaling") {
    ms <- c("breadth", s$vars, "shape")
    labs <- c("Niche breadth", paste0("Breadth of ", s$vars), "Niche shape")
    fold <- x$scaling$fold[match(ms, x$scaling$measure)]
    if (s$dedupe && "breadth_all" %in% names(t)) {
      ms <- c(ms, "breadth_all")
      labs <- c(labs, "Niche breadth, duplicates kept")
      fold <- c(fold, t$breadth_all[nrow(t)] / t$breadth_all[1])
    }
    labs <- paste0(labs, "  (x", formatC(fold, digits = 2, format = "f"),
                   ")")
    d <- do.call(rbind, lapply(seq_along(ms), function(i) {
      m <- ms[i]
      ref <- t[[m]][1]
      data.frame(measure = labs[i], cell_km = t$cell_km,
                 value = t[[m]] / ref,
                 lo = if (paste0(m, "_lo") %in% names(t))
                   t[[paste0(m, "_lo")]] / ref else NA_real_,
                 hi = if (paste0(m, "_hi") %in% names(t))
                   t[[paste0(m, "_hi")]] / ref else NA_real_)
    }))
    d <- d[is.finite(d$value) & d$value > 0, , drop = FALSE]
    d$measure <- factor(d$measure, labs)
    dark2 <- c("#d95f02", "#7570b3", "#1b9e77", "#e7298a", "#66a61e",
               "#e6ab02", "#a6761d")
    extra <- length(labs) - length(s$vars) - 2
    pal <- stats::setNames(c("#252525", rep_len(dark2, length(s$vars)),
                             "#737373", rep("#252525", extra)), labs)
    lty <- stats::setNames(c("solid", rep("solid", length(s$vars)),
                             "dashed", rep("dotted", extra)), labs)
    rng <- range(c(d$value, d$lo, d$hi, 1), na.rm = TRUE)
    if (rng[2] / rng[1] < 4) {
      # a small range: plain breaks such as 0.8, 1, 1.2, 1.4
      br <- pretty(rng, n = 6)
      br <- br[br > 0]
      ylab <- paste0("x", format(br, trim = TRUE))
    } else {
      e <- seq(floor(log2(rng[1])), ceiling(log2(rng[2])))
      if (length(e) > 9) e <- unique(round(seq(min(e), max(e),
                                               length.out = 7)))
      br <- 2^e
      ylab <- vapply(br, function(v) if (v >= 1) paste0("x", format(v)) else
        paste0("x1/", format(1 / v)), character(1))
    }
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$cell_km, .data$value,
                                         colour = .data$measure)) +
      ggplot2::geom_hline(yintercept = 1, colour = muted, linewidth = 0.4)
    if (any(is.finite(d$lo))) {
      p <- p + ggplot2::geom_ribbon(
        data = d[is.finite(d$lo) & is.finite(d$hi), , drop = FALSE],
        ggplot2::aes(ymin = .data$lo, ymax = .data$hi, fill = .data$measure),
        colour = NA, alpha = 0.15) +
        ggplot2::scale_fill_manual(values = pal, guide = "none")
    }
    cap <- paste0("Records per grain: ", paste0(
      kmlab(t$cell_km), " km: ", round(t$records), collapse = "; "))
    p + ggplot2::geom_line(ggplot2::aes(linetype = .data$measure),
                           linewidth = 0.8) +
      ggplot2::geom_point(size = 1.8) +
      ggplot2::scale_colour_manual(values = pal, name = NULL) +
      ggplot2::scale_linetype_manual(values = lty, name = NULL) +
      ggplot2::scale_x_continuous(trans = "log2", breaks = t$cell_km,
                                  labels = kmlab(t$cell_km)) +
      ggplot2::scale_y_continuous(trans = "log2", breaks = br,
                                  labels = ylab) +
      ggplot2::labs(
        x = "Cell size (km)", y = "Relative to the finest grain",
        title = "Niche breadth and shape across grains",
        subtitle = paste0(
          "Values relative to the ", kmlab(t$cell_km[1]), " km grain; ",
          "in brackets the change at the coarsest grain",
          if (s$n_rep > 1) paste0("\nLines: median of ", s$n_rep,
                                  " thinning runs; bands: 2.5-97.5%")),
        caption = paste(strwrap(cap, 90), collapse = "\n")) +
      theme_enm(base_size, ink, muted) +
      ggplot2::theme(plot.caption = ggplot2::element_text(colour = muted),
                     plot.caption.position = "plot")
  } else {
    q <- sqrt(stats::qchisq(0.95, 2))
    a <- seq(0, 2 * pi, length.out = 120)
    keys <- names(x$ellipses)
    lab <- vapply(seq_along(keys), function(i) {
      paste0(kmlab(t$cell_km[i]), " km  (", x$ellipses[[i]]$n, " records)")
    }, character(1))
    d <- do.call(rbind, lapply(seq_along(keys), function(i) {
      el <- x$ellipses[[i]]
      if (is.null(el$cov) || any(!is.finite(el$cov))) return(NULL)
      ev <- eigen(el$cov, symmetric = TRUE)
      L <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)))
      xy <- t(L %*% rbind(cos(a), sin(a))) * q
      data.frame(grain = lab[i], x = xy[, 1] + el$mean[1],
                 y = xy[, 2] + el$mean[2])
    }))
    d$grain <- factor(d$grain, lab)
    ylgnbu <- c("#c7e9b4", "#7fcdbb", "#41b6c4", "#1d91c0", "#225ea8",
                "#253494", "#081d58")
    pal <- grDevices::colorRampPalette(ylgnbu)(length(lab))
    pal <- stats::setNames(pal, lab)
    rec <- x$records
    names(rec) <- c("x", "y")
    ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) +
      ggplot2::geom_point(data = rec, colour = "#bdbdbd", size = 0.8) +
      ggplot2::geom_path(ggplot2::aes(colour = .data$grain),
                         linewidth = 0.8) +
      ggplot2::scale_colour_manual(values = pal, name = "Cell size") +
      ggplot2::labs(x = s$vars[1], y = s$vars[2],
                    title = "Niche at each grain",
                    subtitle = paste0(
                      "Ellipses: 95% of a normal distribution with the ",
                      "covariance of the records\nPoints: records at the ",
                      kmlab(t$cell_km[1]), " km grain",
                      if (s$n_rep > 1) " (first thinning run)")) +
      theme_enm(base_size, ink, muted)
  }
}

#' Write the scaling of niche breadth and shape to CSV files
#'
#' Writes three tables: the metrics per grain, the scale dependence per
#' measure, and the metrics of every thinning run.
#'
#' @param x A `niche_scaling` from [niche_scaling()].
#' @param dir Output folder (created if needed).
#' @param prefix File name prefix.
#' @return The paths of the written files, invisibly.
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 200)
#' ns <- niche_scaling(sim$presence, sim$env, factors = c(1, 2, 4),
#'                     verbose = FALSE)
#' write_niche_scaling(ns, tempdir())
write_niche_scaling <- function(x, dir, prefix = "niche_scaling") {
  if (!inherits(x, "niche_scaling")) {
    stop("`x` must come from niche_scaling().", call. = FALSE)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  f <- file.path(dir, paste0(prefix, c("_grains.csv", "_scaling.csv",
                                       "_runs.csv")))
  utils::write.csv(x$table, f[1], row.names = FALSE)
  utils::write.csv(x$scaling, f[2], row.names = FALSE)
  utils::write.csv(x$replicates, f[3], row.names = FALSE)
  invisible(f)
}
