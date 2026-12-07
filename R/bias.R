# Sensitivity of the data design to sampling-bias corrections -------------------

#' How do sampling-bias corrections change the data you will model?
#'
#' preENM offers several corrections of sampling bias (thinning in
#' geographic or environmental space, one record per cell, and backgrounds
#' weighted by environment, effort or a target group), and the literature
#' gives no rule for choosing among them: there is no optimal spatial
#' filtering distance (Lamboley & Fourcade 2024), thinning often does no
#' better than removing the same number of records at random (Ten Caten &
#' Dallas 2023), the best correction depends on the structure of the bias
#' and can even make predictions worse for narrow niches (Inman et al.
#' 2021), and without independent test data the effect of a correction on
#' model performance cannot be judged reliably; results with and without
#' correction should be presented (Baker et al. 2024).
#'
#' `bias_sensitivity()` therefore makes a statement about the *data*, not
#' about a model: it applies a grid of corrections and reports how each
#' changes the design. It fits nothing and reports no predictive
#' performance.
#'
#' **Records** (each thinning design):
#' * `n`, `n_share`: records kept, and their share of all records.
#' * `env_coverage`: the share of the environmental bins of M (a PCA of
#'   `ref_n` cells of M, cut into about `total_bins` bins) that hold a
#'   record; `niche_kept`: the share of the bins occupied by all records
#'   that are still occupied.
#' * `null_coverage`: the same coverage for random subsets of the same size
#'   (`n_null` draws), and `coverage_gain` = `env_coverage` -
#'   `null_coverage`: does the thinning keep more of the environment than
#'   losing the same number of records at random? (The matched control
#'   below extends this to every measure.)
#' * `nn_km`, `clark_evans`: mean nearest-neighbour distance and its ratio
#'   to the expectation for random points in M (Clark-Evans ratio; below 1
#'   clustered, about 1 random, above 1 regular).
#' * `range_kept`: the smallest share, over the layers, of the range of the
#'   records' values that the kept records still span; `gap_max`,
#'   `n_truncated`: the largest gap between the records and the limits of M
#'   and the number of truncated ends, as [niche_truncation()] reports them.
#' * `shift`: 1 - Schoener's D between the environmental bins of the kept
#'   and of all records: 0 = the same distribution in environmental space,
#'   1 = no overlap. How far the design moved from the uncorrected one.
#' * `niche_intact`: `range_kept` and `niche_kept` both at least
#'   `intact_limit` (default 0.95; a preENM default, not from the literature).
#'
#' **Matched random control** (`matched_control = TRUE`, the default).
#' Every design keeps a different number of records, so its apparent
#' benefit is confounded with how many records it discarded: sample size
#' has outweighed spatial bias in some virtual-species experiments, and
#' thinning often did no better than removing the same number of records
#' at random (Ten Caten & Dallas 2023). Beside each design, therefore, the
#' uncorrected records are reduced at random to the number the design
#' keeps, `n_null` times (the draws of `null_coverage`), and every measure
#' is averaged over the draws. These rows are labelled `"<design> |
#' random"` (`thin_method = "random"`, `control_of` = the design), and
#' `matched` compares design and control measure by measure: the
#' difference, the SD over the draws, and a verdict ("better", "no
#' different", "worse") in the direction that serves a correction (more
#' environment, more of the niche and of the layers' range, a higher
#' Clark-Evans ratio, fewer truncated ends, a smaller gap; `shift` has no
#' direction). A difference counts when it exceeds both a minimum (0.01 for
#' shares, 0.02 for the Clark-Evans ratio, 0.5 truncated ends) and twice
#' the SD of the draws: preENM defaults, not from the literature.
#'
#' The comparison that matters is the design against random removal at the
#' same number of records, not the design against all records: the latter
#' mixes what the design adds with what it loses by keeping fewer. A design
#' that does not beat its own matched random control on any measure has
#' removed records without adding information. Designs of your own (e.g.
#' the records a filter keeps, or a thinning made elsewhere) can be added
#' with `custom` and are compared in the same way. The control costs
#' `n_null` evaluations of the record measures per distinct number of
#' records kept (no model is fitted); `matched_control = FALSE` skips it.
#'
#' The control matters because sample size can outweigh spatial bias: in
#' virtual species recorded with real-world sampling biases, sample size and
#' the modelling method mattered more for predictive performance than the
#' bias itself (Gaul et al. 2020).
#'
#' **Backgrounds** (each strategy and size, drawn with
#' [sample_background()]): `bg_coverage` (bins of M covered), `bg_shift`
#' (1 - D against a uniform background of the same size: how far the
#' strategy moves the background) and, for each combination with a
#' thinning design, `overlap` (Schoener's D between the kept records and
#' the background in environmental space: a corrected background that
#' carries the records' sampling bias overlaps them more).
#'
#' **Status.** A preENM method: it compares the data designs that bias
#' corrections produce, not the models fitted to them.
#'
#' @param records Presence records: a data.frame with coordinates, a CSV
#'   path, `sf` or [terra::SpatVector].
#' @param env Predictor layers clipped to M ([terra::SpatRaster] or files).
#' @param thin Thinning methods: `"none"` (the uncorrected records),
#'   `"cell"` (one per raster cell, [thin_by_cell()]), `"distance"`
#'   (spatial filtering: no two records closer than each of `thin_km`, as
#'   in [thin_distance()] and spThin, Aiello-Lammens et al. 2015) and
#'   `"environment"` ([thin_environment()] on the cell-thinned records, at
#'   each of `env_mult`).
#' @param thin_km Filtering distances (km) for `"distance"`.
#' @param env_mult Bin-width multipliers for `"environment"` (its
#'   `width_mult`).
#' @param background Named list of background strategies: each a list of
#'   arguments for [sample_background()], e.g. `list(uniform = list(),
#'   target = list(method = "target_group", target = tg))`.
#' @param bg_n Background sizes.
#' @param ref_n Cells sampled from M for its environmental space.
#' @param total_bins Approximate number of environmental bins.
#' @param n_null Random subsets per thinning design for the null and the
#'   matched random control.
#' @param matched_control Add, for every design, the uncorrected records
#'   reduced at random to the same number (see Details).
#' @param custom Optional designs of your own: a named list, each element
#'   the records kept, as a logical vector over `records` or row numbers of
#'   `records` (e.g. `th$data$kept` of a [thin_distance()] made from the
#'   same records, in the same order). Records without coordinates or
#'   values are dropped from every design.
#' @param intact_limit Limit of `range_kept` and `niche_kept` for an intact
#'   niche.
#' @param env_thin_args Further arguments for [thin_environment()].
#' @param coords,points_crs Coordinate columns and their CRS.
#' @param seed Random seed.
#' @param verbose Print progress.
#' @return An object of class `bias_sensitivity`: `designs` (one row per
#'   thinning design and background: the measures above), `thinning` (one
#'   row per thinning design, each followed by its matched random control,
#'   whose `control_of` names the design), `backgrounds` (one row per
#'   background), `effects` (how much each choice changes each measure;
#'   designs only), `matched` (one row per design and measure: the design's
#'   value, the mean and SD of its random control, the difference and the
#'   verdict; `NULL` when `matched_control = FALSE`), `records` (the kept
#'   records of each thinning design) and `settings`. See
#'   [plot_bias_sensitivity()].
#' @references Aiello-Lammens, M.E., Boria, R.A., Radosavljevic, A.,
#'   Vilela, B., Anderson, R.P. (2015) spThin: an R package for spatial
#'   thinning of species occurrence records for use in ecological niche
#'   models. *Ecography* 38, 541-545. \doi{10.1111/ecog.01132}
#'
#'   Baker, D.J., Maclean, I.M.D., Gaston, K.J. (2024) Effective
#'   strategies for correcting spatial sampling bias in species
#'   distribution models without independent test data. *Diversity and
#'   Distributions* 30, e13802. \doi{10.1111/ddi.13802}
#'
#'   Inman, R., Franklin, J., Esque, T., Nussear, K. (2021) Comparing sample
#'   bias correction methods for species distribution modeling using
#'   virtual species. *Ecosphere* 12, e03422. \doi{10.1002/ecs2.3422}
#'
#'   Ten Caten, C., Dallas, T. (2023) Thinning occurrence points does not
#'   improve species distribution model performance. *Ecosphere* 14,
#'   e4703. \doi{10.1002/ecs2.4703}
#'
#'   Lamboley, Q., Fourcade, Y. (2024) No optimal spatial filtering distance
#'   for mitigating sampling bias in ecological niche models. *Journal of
#'   Biogeography* 51, 1783-1794. \doi{10.1111/jbi.14854}
#'
#'   Gaul, W., Sadykova, D., White, H.J., Leon-Sanchez, L., Caplat, P.,
#'   Emmerson, M.C., Yearsley, J.M. (2020) Data quantity is more important
#'   than its spatial bias for predictive species distribution modelling.
#'   *PeerJ* 8, e10411. \doi{10.7717/peerj.10411}
#' @seealso [thin_by_cell()], [thin_environment()], [sample_background()],
#'   [niche_truncation()], [m_scenarios()]
#' @export
#' @examples
#' \donttest{
#' sim <- simulate_enm_data(seed = 1, n_presence = 300)
#' bs <- bias_sensitivity(sim$presence, sim$env, thin_km = c(10, 30),
#'                        env_mult = 1, bg_n = 1000, n_null = 3,
#'                        total_bins = 400, seed = 1, verbose = FALSE)
#' bs
#' plot_bias_sensitivity(bs)
#' }
bias_sensitivity <- function(records, env,
                             thin = c("none", "cell", "distance",
                                      "environment"),
                             thin_km = c(5, 10, 25, 50), env_mult = c(1, 2),
                             background = list(uniform = list()),
                             bg_n = c(1000, 10000), ref_n = 1e5,
                             total_bins = 1000, n_null = 10,
                             matched_control = TRUE, custom = NULL,
                             intact_limit = 0.95, env_thin_args = list(),
                             coords = NULL, points_crs = "EPSG:4326",
                             seed = 1, verbose = TRUE) {
  thin <- match.arg(thin, c("none", "cell", "distance", "environment"),
                    several.ok = TRUE)
  if (!"none" %in% thin) thin <- c("none", thin)
  say <- function(...) if (verbose) message(...)
  quiet <- function(expr) suppressWarnings(suppressMessages(expr))
  r <- as_grid(env)
  if (is.null(names(background)) || any(!nzchar(names(background)))) {
    stop("`background` must be a named list of sample_background() ",
         "argument lists.", call. = FALSE)
  }
  # records with values, in the raster's CRS
  if (is.character(records) && length(records) == 1) {
    records <- read_any_csv(records)
  }
  p <- if (is.data.frame(records) && !inherits(records, "sf")) {
    df <- as.data.frame(records, stringsAsFactors = FALSE)
    xy <- if (is.null(coords)) guess_coords(names(df)) else coords
    x <- as_number(df[[xy[1]]])
    y <- as_number(df[[xy[2]]])
    ok <- !is.na(x) & !is.na(y)
    n_input <- nrow(df)
    orig <- which(ok)
    terra::vect(cbind(x[ok], y[ok]), crs = points_crs)
  } else {
    v <- as_points(records, coords, points_crs)
    n_input <- nrow(v)
    orig <- seq_len(n_input)
    v
  }
  ll <- terra::crds(terra::project(p, "EPSG:4326"))
  pr <- if (terra::same.crs(p, r)) p else terra::project(p, r)
  cell <- terra::cellFromXY(r, terra::crds(pr))
  E_all <- env_at_cells(r, cell)
  ok <- stats::complete.cases(E_all)
  if (sum(ok) < 10) stop("Fewer than 10 records with values in all layers.",
                         call. = FALSE)
  base <- data.frame(lon = ll[ok, 1], lat = ll[ok, 2], cell = cell[ok])
  base_orig <- orig[ok]
  E_all <- E_all[ok, , drop = FALSE]
  vars <- colnames(E_all)
  N <- nrow(base)

  # environment of M
  say("Sampling the environment of M")
  ref <- quiet(sample_background(r, n = ref_n, seed = seed))
  R <- env_at_cells(r, ref$cell)
  R <- R[stats::complete.cases(R), , drop = FALSE]
  sp <- env_space(R, total_bins)
  ref_bins <- unique(sp$ref_bin)
  m_area_km2 <- terra::expanse(r[[1]], unit = "km")$area
  rec_bin <- sp$bin_of(E_all)
  all_bins <- unique(rec_bin)
  schoener <- function(b1, b2) {
    u <- union(b1, b2)
    p1 <- tabulate(match(b1, u), length(u)) / length(b1)
    p2 <- tabulate(match(b2, u), length(u)) / length(b2)
    1 - 0.5 * sum(abs(p1 - p2))
  }
  rng_all <- apply(E_all, 2, function(v) diff(range(v)))
  geo <- terra::is.lonlat(r)

  # thinning designs: indices of the kept records
  say("Thinning")
  designs <- list(none = seq_len(N))
  if ("cell" %in% thin || "environment" %in% thin) {
    cl <- which(!duplicated(base$cell))
    if ("cell" %in% thin) designs$cell <- cl
  }
  if ("distance" %in% thin) {
    X3 <- km_space(base$lon, base$lat)
    for (d in sort(thin_km)) {
      designs[[paste0("distance_", d, "km")]] <-
        with_seed(seed, thin_dist_idx(X3, d))
    }
  }
  if ("environment" %in% thin) {
    ea <- env_thin_args
    if (is.null(ea$radius_km) && is.null(ea$window)) {
      # records at cell resolution: accurate to about one cell
      rs <- terra::res(r)
      ea$radius_km <- if (geo) {
        sqrt(rs[1] * 111.32 * cos(stats::median(base$lat) * pi / 180) *
               rs[2] * 111.32)
      } else sqrt(prod(rs)) / 1000
    }
    for (k in env_mult) {
      th <- tryCatch(quiet(do.call(thin_environment, c(list(
        points = base[cl, c("lon", "lat")], env = r, width_mult = k,
        seed = seed, verbose = FALSE), ea))),
        error = function(e) {
          warning("thin_environment() failed at width_mult = ", k, ": ",
                  conditionMessage(e), call. = FALSE)
          NULL
        })
      if (!is.null(th)) {
        designs[[paste0("environment_x", k)]] <- cl[th$data$kept]
      }
    }
  }

  # designs of your own: the records kept, by row of `records`
  custom_names <- character(0)
  if (!is.null(custom)) {
    if (!is.list(custom) || is.null(names(custom)) ||
        any(!nzchar(names(custom))) ||
        any(names(custom) %in% names(designs))) {
      stop("`custom` must be a named list of the records each design keeps ",
           "(logical vectors or row numbers of `records`), with names ",
           "other than those of the built-in designs.", call. = FALSE)
    }
    for (k in names(custom)) {
      v <- custom[[k]]
      if (is.logical(v)) {
        if (length(v) != n_input) {
          stop("`custom$", k, "` has ", length(v), " values for ", n_input,
               " records.", call. = FALSE)
        }
        v <- which(v %in% TRUE)
      } else if (is.numeric(v)) {
        v <- unique(as.integer(v))
        if (any(is.na(v) | v < 1 | v > n_input)) {
          stop("`custom$", k, "` holds row numbers outside 1 to ", n_input,
               ".", call. = FALSE)
        }
      } else {
        stop("`custom$", k, "` must be logical or row numbers.",
             call. = FALSE)
      }
      idx <- which(base_orig %in% v)
      if (length(idx) < 2) {
        stop("`custom$", k, "` keeps fewer than two records with values.",
             call. = FALSE)
      }
      designs[[k]] <- idx
      custom_names <- c(custom_names, k)
    }
  }

  rec_measures <- function(idx) {
    E <- E_all[idx, , drop = FALSE]
    b <- rec_bin[idx]
    n <- length(idx)
    nn <- if (n > 1) {
      X <- km_space(base$lon[idx], base$lat[idx])
      mean(dbscan::kNN(X, k = 1)$dist[, 1])
    } else NA_real_
    expct <- 0.5 * sqrt(m_area_km2 / n)
    tr <- tryCatch(quiet(niche_truncation(base[idx, c("lon", "lat")], r,
                                          n = min(ref_n, 2e4),
                                          seed = seed)$variables),
                   error = function(e) NULL)
    rng <- apply(E, 2, function(v) diff(range(v)))
    data.frame(
      n = n, n_share = n / N,
      env_coverage = mean(ref_bins %in% b),
      niche_kept = mean(all_bins %in% b),
      nn_km = nn, clark_evans = nn / expct,
      range_kept = min(ifelse(rng_all > 0, rng / rng_all, 1)),
      gap_max = if (is.null(tr)) NA_real_ else
        max(tr$gap_low, tr$gap_high),
      n_truncated = if (is.null(tr)) NA_integer_ else
        sum(tr$truncated_low) + sum(tr$truncated_high),
      shift = 1 - schoener(b, rec_bin))
  }
  null_coverage <- function(n) {
    if (n >= N) return(mean(ref_bins %in% rec_bin))
    mean(vapply(seq_len(n_null), function(i) {
      s <- with_seed(seed + i, sample.int(N, n))
      mean(ref_bins %in% rec_bin[s])
    }, numeric(1)))
  }
  thin_tab <- do.call(rbind, lapply(names(designs), function(k) {
    m <- rec_measures(designs[[k]])
    m$null_coverage <- null_coverage(m$n)
    m$coverage_gain <- m$env_coverage - m$null_coverage
    own <- k %in% custom_names
    cbind(thinning = k,
          thin_method = if (own) "custom" else sub("_.*", "", k),
          thin_level = if (own || !grepl("_", k)) "" else
            sub("^[^_]*_", "", k),
          control_of = NA_character_,
          m, stringsAsFactors = FALSE)
  }))

  # matched-retention control: the uncorrected records reduced at random
  # to the number each design keeps (the draws of null_coverage), so that
  # what a design adds can be told from what it loses by keeping fewer
  ctrl_draws <- list()
  matched <- NULL
  if (matched_control) {
    say("Matched random controls")
    cache <- list()
    ctrl_rows <- list()
    # (the uncorrected records are their own control)
    for (k in setdiff(names(designs), "none")) {
      n <- length(designs[[k]])
      key <- as.character(n)
      if (is.null(cache[[key]])) {
        dr <- if (n >= N) list(seq_len(N)) else
          lapply(seq_len(n_null), function(i) with_seed(seed + i,
                                                       sample.int(N, n)))
        cache[[key]] <- list(draws = dr,
                             m = do.call(rbind, lapply(dr, rec_measures)))
      }
      ctrl_draws[[k]] <- cache[[key]]$draws
      ms <- cache[[key]]$m
      mn <- as.data.frame(lapply(ms, function(v) mean(v, na.rm = TRUE)))
      sdv <- vapply(ms, function(v) if (length(v) > 1)
        stats::sd(v, na.rm = TRUE) else 0, numeric(1))
      mn$null_coverage <- NA_real_
      mn$coverage_gain <- NA_real_
      ctrl_rows[[k]] <- cbind(thinning = paste0(k, " | random"),
                              thin_method = "random", thin_level = "",
                              control_of = k, mn, stringsAsFactors = FALSE)
      dv <- thin_tab[thin_tab$thinning == k, ]
      matched <- rbind(matched, do.call(rbind, lapply(
        names(matched_direction), function(ms_name) {
          dif <- dv[[ms_name]] - mn[[ms_name]]
          dir <- matched_direction[[ms_name]]
          tol <- max(matched_tol[[ms_name]], 2 * sdv[[ms_name]], na.rm = TRUE)
          verdict <- if (is.na(dif)) NA_character_ else
            if (dir == 0) "" else
              if (dir * dif > tol) "better" else
                if (dir * dif < -tol) "worse" else "no different"
          data.frame(design = k, n = n, measure = ms_name,
                     design_value = dv[[ms_name]], random_mean = mn[[ms_name]],
                     random_sd = sdv[[ms_name]], difference = dif,
                     verdict = verdict, stringsAsFactors = FALSE)
        })))
    }
    # each control after its design
    ord <- unlist(lapply(seq_len(nrow(thin_tab)), function(i) {
      k <- thin_tab$thinning[i]
      if (k == "none") k else c(k, paste0(k, " | random"))
    }))
    thin_tab <- rbind(thin_tab, do.call(rbind, ctrl_rows))
    thin_tab <- thin_tab[match(ord, thin_tab$thinning), , drop = FALSE]
    rownames(matched) <- NULL
  }
  thin_tab$niche_intact <- thin_tab$range_kept >= intact_limit &
    thin_tab$niche_kept >= intact_limit

  # backgrounds
  say("Drawing backgrounds")
  bg_bins <- list()
  bg_rows <- list()
  unif_bins <- list()
  for (n in bg_n) {
    u <- quiet(sample_background(r, n = n, seed = seed + 7))
    unif_bins[[as.character(n)]] <- sp$bin_of(env_at_cells(r, u$cell))
  }
  for (nm in names(background)) for (n in bg_n) {
    args <- background[[nm]]
    args$n <- n
    if (is.null(args$seed)) args$seed <- seed + 7
    bg <- quiet(do.call(sample_background, c(list(raster = r), args)))
    B <- env_at_cells(r, bg$cell)
    B <- B[stats::complete.cases(B), , drop = FALSE]
    b <- sp$bin_of(B)
    key <- paste0(nm, "_n", n)
    bg_bins[[key]] <- b
    bg_rows[[key]] <- data.frame(
      background = key, bg_method = nm, bg_n = n, bg_drawn = nrow(B),
      bg_coverage = mean(ref_bins %in% b),
      bg_shift = 1 - schoener(b, unif_bins[[as.character(n)]]),
      stringsAsFactors = FALSE)
  }
  bg_tab <- do.call(rbind, bg_rows)
  rownames(bg_tab) <- NULL

  # every combination
  des <- merge(thin_tab, bg_tab, by = NULL)
  des$overlap <- mapply(function(t, ctl, b) {
    if (is.na(ctl)) return(schoener(rec_bin[designs[[t]]], bg_bins[[b]]))
    mean(vapply(ctrl_draws[[ctl]], function(s) {
      schoener(rec_bin[s], bg_bins[[b]])
    }, numeric(1)))
  }, des$thinning, des$control_of, des$background)
  des$design <- paste(des$thinning, des$background, sep = " | ")
  des <- des[c("design", setdiff(names(des), "design"))]

  # how much each choice changes each measure: the range of the measure
  # over the levels of the choice, with the other choices held fixed,
  # relative to its range over all designs; each choice only over the
  # measures it can change
  rec_m <- c("n", "env_coverage", "niche_kept", "clark_evans", "range_kept",
             "shift", "overlap")
  bg_m <- c("bg_coverage", "bg_shift", "overlap")
  effect <- function(label, d, level, group, ms) {
    if (!nrow(d) || length(unique(level)) < 2) return(NULL)
    do.call(rbind, lapply(ms, function(m) {
      # mean of the measure per level within each group, then its range
      v <- tapply(d[[m]], list(group, level), mean, na.rm = TRUE)
      rg <- apply(v, 1, function(z) {
        z <- z[!is.na(z)]
        if (length(z) < 2) NA_real_ else diff(range(z))
      })
      sc <- diff(range(des[[m]], na.rm = TRUE))
      ch <- mean(rg, na.rm = TRUE)
      data.frame(choice = label, measure = m, change = ch,
                 relative = if (is.finite(sc) && sc > 0 && is.finite(ch))
                   ch / sc else 0, stringsAsFactors = FALSE)
    }))
  }
  # (the designs only, not their random controls)
  all_des <- des
  des <- des[is.na(des$control_of), , drop = FALSE]
  bgkey <- paste(des$bg_method, des$bg_n)
  thk <- des$thin_level != ""
  eff <- rbind(
    effect("thinning method", des, des$thin_method, bgkey, rec_m),
    effect("thinning radius / width", des[thk, , drop = FALSE],
           des$thin_level[thk],
           paste(des$thin_method[thk], bgkey[thk]), rec_m),
    effect("background strategy", des, des$bg_method,
           paste(des$thinning, des$bg_n), bg_m),
    effect("background size", des, as.character(des$bg_n),
           paste(des$thinning, des$bg_method), bg_m))
  des <- all_des
  rownames(des) <- NULL
  rownames(thin_tab) <- NULL
  structure(list(designs = des, thinning = thin_tab, backgrounds = bg_tab,
                 effects = eff, matched = matched,
                 records = lapply(designs, function(i) base[i, ]),
                 settings = list(n_records = N, thin = thin,
                                 thin_km = thin_km, env_mult = env_mult,
                                 bg_n = bg_n, background = names(background),
                                 total_bins = total_bins,
                                 bins = length(ref_bins),
                                 intact_limit = intact_limit,
                                 n_null = n_null,
                                 matched_control = matched_control,
                                 custom = custom_names,
                                 m_area_km2 = m_area_km2)),
            class = "bias_sensitivity")
}

# Measures compared with the matched random control, the direction in which
# a design does better (1 higher, -1 lower, 0 no direction) and the smallest
# difference that counts (preENM defaults; also at least twice the SD of
# the random draws) (internal)
matched_direction <- c(env_coverage = 1, niche_kept = 1, range_kept = 1,
                       clark_evans = 1, n_truncated = -1, gap_max = -1,
                       shift = 0)
matched_tol <- c(env_coverage = 0.01, niche_kept = 0.01, range_kept = 0.01,
                 clark_evans = 0.02, n_truncated = 0.5, gap_max = 0.01,
                 shift = 0)

# Longitude/latitude as 3-D coordinates in km (chord distances, close to
# great-circle distances at the scale of thinning) (internal)
km_space <- function(lon, lat) {
  lo <- lon * pi / 180
  la <- lat * pi / 180
  cbind(cos(la) * cos(lo), cos(la) * sin(lo), sin(la)) * 6371.0088
}

#' @export
print.bias_sensitivity <- function(x, digits = 2, ...) {
  t_all <- x$thinning
  t <- if (is.null(t_all$control_of)) t_all else
    t_all[is.na(t_all$control_of), , drop = FALSE]
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  pct <- function(v) share_label(v)
  cat("Bias-correction sensitivity: ", nrow(t), " thinning design(s) x ",
      nrow(x$backgrounds), " background(s); ", s$n_records,
      " records\n\nIN SHORT\n", sep = "")
  u <- t[t$thinning == "none", ]
  say(paste0("Uncorrected: ", u$n, " records covering ",
             pct(u$env_coverage), " of the environmental bins of M ",
             "(Clark-Evans ratio ", round(u$clark_evans, 2),
             if (u$clark_evans < 0.8) ", clustered" else
               if (u$clark_evans > 1.2) ", regular" else ", near random",
             ")."))
  ef <- x$effects
  if (!is.null(ef) && nrow(ef)) {
    agg <- tapply(ef$relative, ef$choice, mean, na.rm = TRUE)
    agg <- sort(agg, decreasing = TRUE)
    say(paste0("The choice that changes the design most is the ",
               names(agg)[1], if (length(agg) > 1) paste0(
                 "; the one that matters least, the ", names(agg)[length(agg)])
               else "", " (mean relative change over the measures: ",
               paste0(names(agg), " ", round(agg, 2), collapse = ", "),
               ")."))
    small <- names(agg)[agg < 0.1]
    if (length(small)) {
      say(paste0("Barely matters here: ", paste(small, collapse = ", "),
                 "."))
    }
  }
  th <- t[t$thinning != "none", , drop = FALSE]
  if (nrow(th)) {
    intact <- th$thinning[th$niche_intact]
    broken <- th$thinning[!th$niche_intact]
    say(paste0(if (length(intact)) paste0(
      "Leave the niche intact (range and occupied bins kept at least ",
      s$intact_limit * 100, "%): ", paste(intact, collapse = ", "), ". ")
      else "No thinning design leaves the niche fully intact. ",
      if (length(broken)) paste0("Cut the niche: ", paste0(
        broken, " (range ", pct(th$range_kept[!th$niche_intact]),
        ", bins ", pct(th$niche_kept[!th$niche_intact]), ")",
        collapse = "; "), ".") else ""))
    none_removed <- th$thinning[th$n >= s$n_records]
    th2 <- th[th$n < s$n_records, , drop = FALSE]
    better <- th2$thinning[th2$coverage_gain > 0.01]
    worse <- th2$thinning[th2$coverage_gain < -0.01]
    same <- setdiff(th2$thinning, c(better, worse))
    if (length(none_removed)) {
      say(paste0("Removed no record: ", paste(none_removed, collapse = ", "),
                 if (all(none_removed == "cell"))
                   " (the records are already one per cell)" else "",
                 "."))
    }
    mt <- x$matched
    if (!is.null(mt) && nrow(th2)) {
      lab <- c(env_coverage = "keeps more of the environment of M",
               niche_kept = "keeps more of the records' niche",
               range_kept = "keeps more of the range of the layers",
               clark_evans = "spreads the records more evenly",
               n_truncated = "truncates fewer ends",
               gap_max = "leaves a smaller gap to the limits of M")
      labw <- c(env_coverage = "less of the environment of M",
                niche_kept = "less of the records' niche",
                range_kept = "less of the range of the layers",
                clark_evans = "less evenly spread",
                n_truncated = "more truncated ends",
                gap_max = "a larger gap to the limits of M")
      and_list <- function(v) if (length(v) < 2) v else
        paste(paste(v[-length(v)], collapse = ", "), "and", v[length(v)])
      gains <- character(0)
      empty <- character(0)
      for (k in th2$thinning) {
        mk <- mt[mt$design == k, , drop = FALSE]
        b <- mk$measure[mk$verdict %in% "better"]
        w <- mk$measure[mk$verdict %in% "worse"]
        if (length(b) || length(w)) {
          gains <- c(gains, paste0(k, if (length(b)) paste0(
            " ", and_list(lab[b])) else "",
            if (length(w)) paste0(if (length(b)) ", but with " else
              " has ", and_list(labw[w])) else ""))
        }
        if (!length(b)) empty <- c(empty, k)
      }
      say(paste0("Against random removal of the same number of records (",
                 s$n_null, " draws each, shown as '| random' rows): ",
                 if (length(gains)) paste(gains, collapse = "; ") else
                   "no design differs from it on any measure", "."))
      if (length(empty)) {
        say(paste0("No better than random removal on any measure: ",
                   paste(empty, collapse = ", "), ". ",
                   if (length(empty) > 1) "These designs have" else
                     "This design has",
                   " removed records without adding information."))
      }
    } else if (nrow(th2)) {
      say(paste0("Against random removal of the same number of records: ",
                 if (length(better)) paste0("more environment kept by ",
                                            paste(better, collapse = ", "))
                 else "no design keeps more environment",
                 if (length(same)) paste0("; no different from random: ",
                                          paste(same, collapse = ", "))
                 else "",
                 if (length(worse)) paste0("; less than random: ",
                                           paste(worse, collapse = ", "))
                 else "", "."))
    }
  }
  say(paste0("This describes the data, not model performance: no ",
             "correction can be recommended from first principles (no ",
             "optimal filtering distance, Lamboley & Fourcade 2024; ",
             "thinning often no better than random removal, Ten Caten & ",
             "Dallas 2023; the best correction depends on the bias, Inman ",
             "et al. 2021). Without independent test data, fit models with ",
             "and without correction and report both (Baker et al. 2024)."))
  cat("\nThinning designs", if (!is.null(x$matched))
    " (each followed by random removal of the same number of records)",
    ":\n", sep = "")
  show <- t_all[c("thinning", "n", "env_coverage", "niche_kept",
              "coverage_gain", "clark_evans", "range_kept", "gap_max",
              "n_truncated", "shift", "niche_intact")]
  num <- vapply(show, is.double, logical(1))
  show[num] <- lapply(show[num], round, digits)
  print(show, row.names = FALSE)
  cat("\nBackgrounds:\n")
  b <- x$backgrounds
  b$bg_coverage <- round(b$bg_coverage, digits)
  b$bg_shift <- round(b$bg_shift, digits)
  print(b, row.names = FALSE)
  cat("", strwrap(paste0(
    "env_coverage = share of the ", s$bins, " environmental bins of M ",
    "holding a record; niche_kept = share of the bins of all records still ",
    "occupied; coverage_gain = env_coverage minus that of random subsets ",
    "of the same size (", s$n_null, " draws); clark_evans = mean ",
    "nearest-neighbour distance / its expectation for random points in M ",
    "(below 1 clustered); range_kept = smallest share of a layer's range ",
    "still spanned; gap_max, n_truncated as in niche_truncation(); shift = ",
    "1 - Schoener's D between kept and all records in environmental space; ",
    "bg_shift = 1 - D between the background and a uniform one of the same ",
    "size; overlap (in x$designs) = D between kept records and background. ",
    if (!is.null(x$matched)) paste0(
      "'| random' rows: means over the random draws of the same size; a ",
      "design beats them on a measure when the difference exceeds both a ",
      "minimum (0.01 for shares, 0.02 for clark_evans, 0.5 truncated ends) ",
      "and twice the SD of the draws (x$matched). ") else "",
    "The limits (", s$intact_limit, " for an intact niche, 0.01 for a gain, ",
    "0.1 for a choice that barely matters, and those against random ",
    "removal) are preENM defaults, not from the literature."),
    width = 76), sep = "\n")
  sensitivity_footer("the thinning and background design")
  invisible(x)
}

#' Plot the designs of a bias-correction sensitivity analysis
#'
#' One point per design (thinning x background) on two chosen measures,
#' coloured by thinning method and shaped by background, with the
#' uncorrected design ringed: the designs side by side, as
#' [plot_m_area()] shows the scenarios of [m_scenarios()]. The matched
#' random control of each design that removed records is drawn as a grey
#' cross joined to it: the reference level that the design has to beat.
#'
#' @param x A `bias_sensitivity` from [bias_sensitivity()].
#' @param x_axis,y_axis Measures to plot (columns of `x$designs`), e.g.
#'   `"n"`, `"env_coverage"`, `"niche_kept"`, `"clark_evans"`,
#'   `"range_kept"`, `"shift"`, `"overlap"`, `"bg_coverage"`.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to; the format follows the
#'   extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @references Baker, D.J., Maclean, I.M.D., Gaston, K.J. (2024) Effective
#'   strategies for correcting spatial sampling bias in species
#'   distribution models without independent test data. *Diversity and
#'   Distributions* 30, e13802. \doi{10.1111/ddi.13802}
#' @export
#' @examples
#' # see ?bias_sensitivity
plot_bias_sensitivity <- function(x, x_axis = "n", y_axis = "env_coverage",
                                  base_size = 11, file = NULL, width = 2250,
                                  height = 1650) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "bias_sensitivity")) {
    stop("`x` must come from bias_sensitivity().", call. = FALSE)
  }
  d <- x$designs
  for (a in c(x_axis, y_axis)) {
    if (!a %in% names(d) || !is.numeric(d[[a]])) {
      stop("Not a numeric measure of the designs: ", a, call. = FALSE)
    }
  }
  # the matched random controls are drawn as a reference, not as designs
  ctrl <- if (is.null(d$control_of)) d[0, , drop = FALSE] else
    d[!is.na(d$control_of), , drop = FALSE]
  if (!is.null(d$control_of)) d <- d[is.na(d$control_of), , drop = FALSE]
  lab <- c(n = "Records kept", n_share = "Share of records kept",
           env_coverage = "Environmental bins of M with records (share)",
           niche_kept = "Bins of all records still occupied (share)",
           coverage_gain = "Coverage gain over random removal",
           clark_evans = "Clark-Evans ratio (below 1 clustered)",
           nn_km = "Mean nearest-neighbour distance (km)",
           range_kept = "Smallest share of a layer's range kept",
           shift = "Shift from all records (1 - D)",
           overlap = "Overlap of records and background (D)",
           bg_coverage = "Environmental bins of M with background (share)",
           bg_shift = "Background shift from uniform (1 - D)",
           gap_max = "Largest gap to the limit of M")
  nice <- function(a) if (a %in% names(lab)) lab[[a]] else a
  meth <- unique(x$thinning$thin_method)
  bg_dep0 <- c("overlap", "bg_coverage", "bg_shift", "bg_n", "bg_drawn")
  dd <- if (any(c(x_axis, y_axis) %in% bg_dep0)) d else
    d[!duplicated(d$thinning), , drop = FALSE]
  cnt <- table(factor(dd$thin_method, meth))
  # ColorBrewer Dark2
  pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
           "#e6ab02")[seq_along(meth)]
  ml <- paste0(meth, " (", as.integer(cnt), " design",
               ifelse(as.integer(cnt) == 1, "", "s"), ")")
  d$method <- factor(d$thin_method, meth, ml)
  d$bg <- factor(d$background, unique(d$background))
  shp <- c(16, 17, 15, 18, 3, 4, 8, 1, 2, 0)[seq_along(levels(d$bg))]
  # measures of the records alone are the same for every background: one
  # point per thinning design then
  bg_dep <- c("overlap", "bg_coverage", "bg_shift", "bg_n", "bg_drawn")
  by_bg <- any(c(x_axis, y_axis) %in% bg_dep)
  if (!by_bg) {
    d <- d[!duplicated(d$thinning), , drop = FALSE]
    ctrl <- ctrl[!duplicated(ctrl$thinning), , drop = FALSE]
  }
  # each design joined to its control (same background), controls that
  # differ from their design only
  if (nrow(ctrl)) {
    key_d <- paste(d$thinning, if (by_bg) d$background else "")
    key_c <- paste(ctrl$control_of, if (by_bg) ctrl$background else "")
    j <- match(key_c, key_d)
    ctrl$x_end <- d[[x_axis]][j]
    ctrl$y_end <- d[[y_axis]][j]
    ctrl <- ctrl[!is.na(j) & d$n[j] < x$settings$n_records, , drop = FALSE]
  }
  u <- d[d$thin_method == "none", , drop = FALSE]
  p <- ggplot2::ggplot(d, ggplot2::aes(.data[[x_axis]], .data[[y_axis]])) +
    ggplot2::geom_point(data = u, shape = 21, size = 5, stroke = 0.8,
                        colour = "#3a3a38", fill = NA) +
    (if (nrow(ctrl)) ggplot2::geom_segment(
      data = ctrl, ggplot2::aes(xend = .data$x_end, yend = .data$y_end),
      colour = "#9a9a96", linewidth = 0.4)) +
    (if (nrow(ctrl)) ggplot2::geom_point(data = ctrl, shape = 4, size = 2.4,
                                         stroke = 0.9, colour = "#6a6a66")) +
    (if (by_bg) ggplot2::geom_point(ggplot2::aes(colour = .data$method,
                                                 shape = .data$bg),
                                    size = 2.6) else
      ggplot2::geom_point(ggplot2::aes(colour = .data$method), size = 2.8)) +
    labels_layer(d[d$thin_level != "", , drop = FALSE], base_size) +
    ggplot2::scale_colour_manual(values = stats::setNames(pal, ml),
                                 name = "Thinning") +
    ggplot2::labs(x = nice(x_axis), y = nice(y_axis),
                  title = "Data designs under sampling-bias corrections",
                  subtitle = paste0(
                    nrow(d), if (by_bg) " designs" else " thinning designs",
                    "; ringed: uncorrected records; labels: radius or ",
                    "width", if (nrow(ctrl)) paste0(
                      "\ncrosses: random removal of the same number of ",
                      "records (mean of ", x$settings$n_null, " draws)")
                    else "")) +
    theme_enm(base_size, "#3a3a38", "#8a8a86")
  if (by_bg) {
    p <- p + ggplot2::scale_shape_manual(values = stats::setNames(
      shp, levels(d$bg)), name = "Background")
  }
  p
}

# Labels of the radius or width of each design, kept apart with ggrepel
# when it is installed (internal)
labels_layer <- function(d, base_size) {
  if (!nrow(d)) return(NULL)
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_text_repel(data = d, ggplot2::aes(label = .data$thin_level),
                             size = base_size / 3.6, colour = "#3a3a38",
                             min.segment.length = 0.2, seed = 1,
                             max.overlaps = Inf)
  } else {
    ggplot2::geom_text(data = d, ggplot2::aes(label = .data$thin_level),
                       size = base_size / 3.6, vjust = -1.1,
                       colour = "#3a3a38", check_overlap = TRUE)
  }
}
