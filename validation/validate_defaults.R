# Validation of two defaults (version 2.92.0)
#
# A. Uniform background on a longitude/latitude raster: cells drawn in
#    proportion to their area (area_weighted = TRUE) or every cell equally
#    likely (FALSE, the default before 2.92.0). Virtual species with a known
#    number of individuals per km2 as a function of temperature and moisture;
#    temperature falls with latitude. Records arise in three ways:
#    * "per area": records in proportion to the individuals in a cell, i.e.
#      density times area;
#    * "saturated": a thoroughly recorded species kept once per cell, so that
#      a cell counts as occupied with probability 1 - exp(-c x density x
#      area), c giving 3 expected records in the best cell;
#    * "per cell": in proportion to density alone, whatever the area of the
#      cell (as virtual species are often sampled). This one favours equal
#      cells by construction and shows when the new default is the wrong one.
#    Models: a quadratic point-process GLM and Maxent (maxnet, linear and
#    quadratic features), fitted to the same records with each background.
#    Measures against the truth, lower is better: RMSE of the log relative
#    density where the species lives (density > 1% of its maximum); error of
#    the predicted change of the suitable area at +3 degrees (percentage
#    points of the suitable area of today; threshold: the 10th percentile of
#    the values at the records, for the truth as for the model); error of the
#    temperature optimum (degrees, GLM).
#
# B. The same choice in null_occurrences(): records that fall at random over
#    the land hold no signal of a niche, so a test at the 5% level should
#    call 5% of such sets different from its null sets.
#
# C. niche_truncation(): the flag (edge_* >= 1, the default), the stricter
#    "truncated" verdict and other cut-offs, against species whose limit
#    (5% of the maximum density) is known to lie inside or beyond M, and the
#    error of a GLM projected beyond that end.
#
# Decision rules, set before the results were seen:
# A, B: the new default stays if its error is lower (95% interval of the
#    paired difference below 0) where records arise per area on wide and
#    global rasters, and is not clearly higher for regional ones; and if the
#    false alarms of B are closer to 5%.
# C: the default flag changes only if the strict verdict has the higher
#    balanced accuracy (mean of the share of truncated ends found and of the
#    share of other ends left alone).
#
# Run from the package root: Rscript validation/validate_defaults.R
# (needs maxnet; optional arguments: replicates of A, B and C, cores)

arg <- as.numeric(commandArgs(TRUE))
n_a <- if (length(arg) > 0) arg[1] else 100
n_b <- if (length(arg) > 1) arg[2] else 200
n_c <- if (length(arg) > 2) arg[3] else 1000
cores <- if (length(arg) > 3) arg[4] else 6
pkg <- normalizePath(".", "/")

cl <- parallel::makeCluster(cores)
parallel::clusterExport(cl, "pkg")
invisible(parallel::clusterEvalQ(cl, {
  suppressMessages(devtools::load_all(pkg, quiet = TRUE))
  library(maxnet)

  # a smooth random field: the sum of 30 waves, mean 0 and SD 1
  field <- function(xy, scale) {
    z <- 0
    for (i in 1:30) {
      a <- runif(1, 0, 2 * pi)
      k <- 2 * pi / (scale * exp(rnorm(1, 0, 0.5)))
      z <- z + cos(k * (xy[, 1] * cos(a) + xy[, 2] * sin(a)) +
                     runif(1, 0, 2 * pi))
    }
    as.vector(scale(z))
  }
  landscape <- function(extent) {
    r <- switch(extent,
      global = terra::rast(xmin = -180, xmax = 180, ymin = -60, ymax = 80,
                           resolution = 1, crs = "EPSG:4326"),
      wide = terra::rast(xmin = -10, xmax = 60, ymin = 30, ymax = 75,
                         resolution = 0.25, crs = "EPSG:4326"),
      regional = terra::rast(xmin = 14, xmax = 24, ymin = 49, ymax = 55,
                             resolution = 0.05, crs = "EPSG:4326"))
    xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
    width <- diff(range(xy[, 2])) / 2
    list(r = terra::setValues(r, 1),
         t = 28 - 0.55 * abs(xy[, 2]) + 3 * field(xy, width),
         p = field(xy, width), area = cos(xy[, 2] * pi / 180))
  }
  cells_of <- function(L, n, by_area, seed) {
    suppressMessages(sample_background(L$r, n, seed = seed,
                                       area_weighted = by_area))$cell
  }
  # quadratic point-process GLM (infinitely weighted logistic regression)
  fit_glm <- function(tp, pp, tb, pb) {
    ct <- mean(tb)
    st <- sd(tb)
    X <- function(t, p) {
      z <- (t - ct) / st
      cbind(1, z, z^2, p, p^2)
    }
    y <- rep(1:0, c(length(tp), length(tb)))
    b <- suppressWarnings(glm.fit(X(c(tp, tb), c(pp, pb)), y,
                                  weights = ifelse(y == 1, 1, 1000),
                                  family = binomial()))$coefficients
    list(opt = if (b[3] < 0) ct - st * b[2] / (2 * b[3]) else NA,
         pred = function(t, p) exp(as.vector(X(t, p) %*% b) - b[1]))
  }
  fit_maxnet <- function(tp, pp, tb, pb) {
    y <- rep(1:0, c(length(tp), length(tb)))
    d <- data.frame(t = c(tp, tb), p = c(pp, pb))
    m <- suppressWarnings(maxnet(y, d, maxnet.formula(y, d, "lq")))
    list(opt = NA, pred = function(t, p) {
      as.vector(predict(m, data.frame(t = t, p = p), type = "exponential"))
    })
  }

  one_a <- function(job) {
    set.seed(job$seed)
    L <- landscape(job$extent)
    q <- quantile(L$t, c(0.15, 0.85))
    mu <- c(runif(1, q[1], q[2]), runif(1, -1, 1))
    s <- c(runif(1, 0.1, 0.25) * diff(range(L$t)), runif(1, 0.5, 1.5))
    dens <- function(t, p) {
      exp(-(t - mu[1])^2 / (2 * s[1]^2) - (p - mu[2])^2 / (2 * s[2]^2))
    }
    d <- dens(L$t, L$p)
    n <- length(d)
    occ <- switch(job$records,
      "per area" = sample.int(n, 200, TRUE, d * L$area),
      "per cell" = sample.int(n, 200, TRUE, d),
      saturated = {
        k <- which(runif(n) < 1 - exp(-3 * d * L$area / max(d * L$area)))
        k[sample.int(length(k), min(200, length(k)))]
      })
    fut <- dens(L$t + 3, L$p)
    live <- d > 0.01 * max(d)
    change <- function(now, then) {
      th <- quantile(now[occ], 0.1)
      a <- sum(L$area[now >= th])
      100 * (sum(L$area[then >= th]) - a) / a
    }
    out <- NULL
    for (by_area in c(FALSE, TRUE)) {
      bg <- cells_of(L, 2400, by_area, job$seed)
      for (alg in c("GLM", "Maxent")) {
        f <- (if (alg == "GLM") fit_glm else fit_maxnet)(
          L$t[occ], L$p[occ], L$t[bg], L$p[bg])
        p <- f$pred(L$t, L$p)
        e <- log(pmax(p[live], 1e-12)) - log(d[live])
        # weights: the area of the cells, or none where cells are the unit
        w <- if (job$records == "per cell") rep(1, sum(live)) else
          L$area[live]
        e <- e - weighted.mean(e, w)
        out <- rbind(out, data.frame(
          job, algorithm = alg, by_area = by_area,
          rmse = sqrt(weighted.mean(e^2, w)),
          change = abs(change(p, f$pred(L$t + 3, L$p)) - change(d, fut)),
          opt = abs(f$opt - mu[1])))
      }
    }
    out
  }

  one_b <- function(job) {
    set.seed(job$seed)
    L <- landscape(job$extent)
    n <- length(L$t)
    bg <- cells_of(L, 2400, TRUE, job$seed)
    at <- sample.int(n, 2000, prob = L$area)
    stat <- function(k) {
      f <- fit_glm(L$t[k], L$p[k], L$t[bg], L$p[bg])
      now <- f$pred(L$t[at], L$p[at])
      then <- f$pred(L$t[at] + 3, L$p[at])
      mean(then / (then + mean(now)) - now / (now + mean(now)))
    }
    obs <- stat(sample.int(n, 100, prob = L$area))
    p <- vapply(c(FALSE, TRUE), function(by_area) {
      sets <- null_occurrences(L$r, n = 100, n_sets = 99, seed = job$seed,
                               area_weighted = by_area)
      v <- vapply(sets, function(x) {
        stat(terra::cellFromXY(L$r, as.matrix(x)))
      }, numeric(1))
      min(1, 2 * min(1 + sum(v >= obs), 1 + sum(v <= obs)) / 100)
    }, numeric(1))
    data.frame(job, p_old = p[1], p_new = p[2])
  }

  one_c <- function(job) {
    set.seed(job$seed)
    r <- terra::rast(nrows = 100, ncols = 120, xmin = 4e6, xmax = 4.6e6,
                     ymin = 3e6, ymax = 3.5e6, crs = "EPSG:3035")
    xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
    u <- rank(xy[, 1] / 6e5 + 0.1 * field(xy, 2e5)) / nrow(xy)
    # M holds its conditions 0-1 evenly, or mostly the middle ones
    e1 <- if (job$climate == "even") u else qbeta(u, 3, 3)
    env <- c(terra::setValues(r, e1), terra::setValues(r, field(xy, 2e5)))
    names(env) <- c("limiting", "indifferent")
    opt <- runif(1, 0.1, 0.9)
    reach <- runif(1, 0.1, 1.2)          # from the optimum to 5% density
    s <- reach / sqrt(-2 * log(0.05))
    dens <- function(e) exp(-(e - opt)^2 / (2 * s^2))
    occ <- sample.int(nrow(xy), job$n, prob = dens(e1))
    v <- niche_truncation(data.frame(x = xy[occ, 1], y = xy[occ, 2]), env,
                          points_crs = "EPSG:3035", n = 12000)$variables
    # error of a GLM on the variable, projected beyond each end
    bg <- sample.int(nrow(xy), 2000)
    y <- rep(1:0, c(job$n, 2000))
    z <- c(e1[occ], e1[bg])
    b <- suppressWarnings(glm.fit(cbind(1, z, z^2), y,
                                  weights = ifelse(y == 1, 1, 1000),
                                  family = binomial()))$coefficients
    lp <- function(e) exp(b[2] * e + b[3] * e^2)
    k <- mean(dens(e1)) / mean(lp(e1))
    err <- function(e) mean(abs(pmin(k * lp(e), 1) - dens(e)))
    data.frame(job, variable = rep(v$layer, 2),
               end = rep(c("low", "high"), each = 2),
               truth = c(opt - reach < 0, NA, opt + reach > 1, NA),
               edge = c(v$edge_low, v$edge_high),
               verdict = c(v$verdict_low, v$verdict_high),
               error = c(err(seq(-0.5, 0, 0.01)), NA,
                         err(seq(1, 1.5, 0.01)), NA))
  }
}))

run <- function(jobs, what) {
  jobs$seed <- seq_len(nrow(jobs))
  l <- lapply(seq_len(nrow(jobs)), function(i) jobs[i, , drop = FALSE])
  parallel::clusterExport(cl, "what", envir = environment())
  x <- parallel::parLapplyLB(cl, l, function(j) {
    tryCatch(get(what)(j), error = function(e) conditionMessage(e))
  })
  bad <- vapply(x, is.character, logical(1))
  if (any(bad)) message(what, ": ", sum(bad), " failed, e.g. ", x[bad][[1]])
  d <- do.call(rbind, x[!bad])
  rownames(d) <- NULL
  d
}
jobs <- function(...) {
  d <- expand.grid(..., stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  d[names(d) != "rep"]
}
A <- run(jobs(rep = seq_len(n_a), extent = c("regional", "wide", "global"),
              records = c("per area", "saturated", "per cell")), "one_a")
B <- run(jobs(rep = seq_len(n_b), extent = c("regional", "wide", "global")),
         "one_b")
C <- run(jobs(rep = seq_len(n_c), n = c(30, 60, 150, 500),
              climate = c("even", "mostly middle")), "one_c")
parallel::stopCluster(cl)

# A: paired differences, new minus old
tab_a <- do.call(rbind, lapply(
  split(A, list(A$algorithm, A$extent, A$records), drop = TRUE),
  function(d) {
    old <- d[!d$by_area, ]
    new <- d[d$by_area, ]
    new <- new[match(old$seed, new$seed), ]
    do.call(rbind, lapply(c("rmse", "change", "opt"), function(m) {
      df <- new[[m]] - old[[m]]
      ok <- is.finite(df)
      if (sum(ok) < 3) return(NULL)
      ci <- mean(df[ok]) + c(-1, 1) * qt(0.975, sum(ok) - 1) *
        sd(df[ok]) / sqrt(sum(ok))
      data.frame(records = d$records[1], extent = d$extent[1],
                 algorithm = d$algorithm[1], measure = m, runs = sum(ok),
                 old = mean(old[[m]][ok]), new = mean(new[[m]][ok]),
                 difference = mean(df[ok]), low = ci[1], high = ci[2],
                 new_better_pct = 100 * mean(df[ok] < 0),
                 result = if (ci[2] < 0) "new better" else if (ci[1] > 0)
                   "old better" else "no clear difference")
    }))
  }))
tab_b <- do.call(rbind, lapply(split(B, B$extent), function(d) {
  ci <- function(x) {
    k <- binom.test(sum(x <= 0.05), length(x))$conf.int
    sprintf("%.1f (%.1f-%.1f)", 100 * mean(x <= 0.05), 100 * k[1],
            100 * k[2])
  }
  data.frame(extent = d$extent[1], runs = nrow(d), old_pct = ci(d$p_old),
             new_pct = ci(d$p_new))
}))

# C: every rule on the same species
rules <- list(
  "flag, edge >= 1 (default)" = function(d) d$edge >= 1,
  "strict, verdict \"truncated\"" = function(d) d$verdict == "truncated",
  "edge >= 1.5" = function(d) d$edge >= 1.5,
  "edge >= 0.5" = function(d) d$edge >= 0.5,
  "edge >= 0.25" = function(d) d$edge >= 0.25,
  "any verdict but \"inside M\"" = function(d) d$verdict != "inside M")
L <- C[C$variable == "limiting", ]
I <- C[C$variable == "indifferent", ]
score <- function(d, i) {
  do.call(rbind, lapply(names(rules), function(k) {
    f <- rules[[k]](d)
    found <- mean(f[d$truth])
    left <- mean(!f[!d$truth])
    data.frame(rule = k, truncated_found = 100 * found,
               inside_flagged = 100 * (1 - left),
               balanced_accuracy = 100 * (found + left) / 2,
               indifferent_flagged = 100 * mean(rules[[k]](i)),
               error_if_not_flagged = mean(d$error[!f], na.rm = TRUE))
  }))
}
tab_c <- score(L, I)
tab_cn <- do.call(rbind, lapply(sort(unique(L$n)), function(n) {
  cbind(records = n, score(L[L$n == n, ], I[I$n == n, ]))
}))
tab_v <- do.call(rbind, lapply(
  c("inside M", "probably inside M", "possibly truncated", "truncated"),
  function(v) {
    d <- L[L$verdict == v, ]
    data.frame(verdict = v, ends = nrow(d),
               truly_truncated_pct = 100 * mean(d$truth),
               projection_error = mean(d$error, na.rm = TRUE))
  }))

md <- function(d) {
  d[] <- lapply(d, function(x) if (is.numeric(x)) {
    ifelse(x == round(x), sprintf("%.0f", x), sprintf("%.3f", x))
  } else as.character(x))
  c(paste0("| ", paste(names(d), collapse = " | "), " |"),
    paste0("|", strrep("---|", ncol(d))),
    apply(d, 1, function(x) paste0("| ", paste(x, collapse = " | "), " |")))
}
# all runs, to look closer: set PREENM_RAW to a file name
raw <- Sys.getenv("PREENM_RAW")
if (nzchar(raw)) saveRDS(list(A = A, B = B, C = C), raw)
out <- c("# Validation of the defaults of sample_background() and niche_truncation()",
         "", paste0("preENM ", read.dcf("DESCRIPTION", "Version")[1], "; ", n_a,
                    " species per case in A, ", n_b, " in B, ", n_c, " in C"),
         "", "## A. Uniform background: error against the truth", "",
         "old = every cell equally likely, new = in proportion to area; low",
         "and high: 95% interval of the difference", "", md(tab_a), "",
         "## B. False alarms (%) of a test at the 5% level", "",
         "Records at random over the land, 95% interval in parentheses", "",
         md(tab_b), "", "## C. Truncation rules", "", md(tab_c), "",
         "By number of records:", "", md(tab_cn), "",
         "What the verdicts mean:", "", md(tab_v))
dir.create("validation/results", showWarnings = FALSE)
writeLines(out, "validation/results/validate_defaults.md")
cat(out, sep = "\n")
