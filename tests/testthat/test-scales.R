# One scale per model: the same maps written on 0-1, 0-100 and 0-1000 must
# give the same results, also when one layer (a poor future) is so low that it
# would be taken for a finer scale on its own.

quietly <- function(expr) suppressMessages(suppressWarnings(expr))

# two periods of one model; the second reaches `f` of the first
two_maps <- function(f = 0.09) {
  b <- simulate_enm_data(seed = 1)$models[[1]]
  b <- b / terra::minmax(b)[2, 1]                    # largest value exactly 1
  r <- c(b, b * f)
  names(r) <- c("now", "future")
  r
}

# result of `fun` for the maps on every scale; `f` = 0.09 gives a second layer
# below 10% of the first, 0.009 one that stays below 1 on 0-100
same_on_all_scales <- function(fun, tolerance = 1e-5) {
  for (f in c(0.09, 0.009)) {
    r <- two_maps(f)
    ref <- quietly(fun(r, 1))
    for (k in c(100, 1000)) {
      expect_equal(quietly(fun(r * k, k)), ref, tolerance = tolerance,
                   info = paste("scale", k, "share", f))
    }
  }
}

test_that("guess_scale() reads the scale from the largest value", {
  expect_equal(guess_scale(0, 1), 1)
  expect_equal(guess_scale(0, 1.02), 1)
  expect_equal(guess_scale(0, 1.5), 1)
  expect_equal(guess_scale(0, 1.6), 100)
  expect_equal(guess_scale(0, 100), 100)
  expect_equal(guess_scale(0, 100.00001), 100)       # float rounding
  expect_equal(guess_scale(0, 101), 1000)
  expect_equal(guess_scale(0, 1000), 1000)
  expect_true(is.na(guess_scale(0, 1500)))
  expect_true(is.na(guess_scale(-1, 1)))
  expect_true(is.na(guess_scale(NA, NA)))
})

test_that("range_metrics() gives one range whatever the scale", {
  skip_on_cran()
  same_on_all_scales(function(r, k) {
    range_metrics(r, thresholds = c(a = 0.5, b = 0.05))$metrics
  })
  # nothing is suitable when the future reaches 9% and the threshold is 50%
  m <- quietly(range_metrics(two_maps() * 1000, thresholds = 0.5))$metrics
  expect_gt(m$area_km2[1], 0)
  expect_equal(m$area_km2[2], 0)
})

test_that("velocities and trends do not depend on the scale", {
  skip_on_cran()
  same_on_all_scales(function(r, k) {
    v <- biotic_velocity(r, times = c(0, 50), thresholds = 0.05)
    list(v$velocity, v$positions)
  })
  same_on_all_scales(function(r, k) {
    suitability_velocity(r, times = c(0, 50), levels = 8)$summary
  })
  same_on_all_scales(function(r, k) {
    s <- suitability_trend(r, times = c(0, 50), threshold = 0.05)
    list(s$summary, s$suitable, s$median_change)
  })
})

test_that("partition_uncertainty(): one scale per algorithm", {
  skip_on_cran()
  s <- simulate_enm_data(seed = 1)$models
  base <- s[[1:2]] / terra::minmax(s[[1:2]])[2, ]
  d <- expand.grid(algorithm = c("A", "B"), scenario = c("s1", "s2"))
  proj <- function(f) {
    p <- c(base, base * f)
    names(p) <- paste0("l", 1:4)
    p
  }
  for (f in c(0.09, 0.009)) {
    ref <- quietly(partition_uncertainty(proj(f), d))$shares
    for (k in c(100, 1000)) {
      x <- quietly(partition_uncertainty(proj(f) * k, d))
      expect_equal(x$shares, ref, tolerance = 1e-4)
      expect_equal(x$scales$divided_by, rep(k, 4))
    }
  }
  # algorithms on different scales: A on 0-1000, B on 0-1
  p <- proj(0.09)
  mix <- c(p[[1]] * 1000, p[[2]], p[[3]] * 1000, p[[4]])
  x <- quietly(partition_uncertainty(mix, d))
  expect_equal(x$scales$divided_by, c(1000, 1, 1000, 1))
  expect_equal(x$shares, quietly(partition_uncertainty(p, d))$shares,
               tolerance = 1e-4)
  # without a column that names the algorithm: one scale for all
  d2 <- stats::setNames(d, c("gcm", "scenario"))
  x <- quietly(partition_uncertainty(p * 1000, d2))
  expect_equal(x$scales$divided_by, rep(1000, 4))
  expect_equal(projection_models(d2), "all")
})

test_that("coordinate_spread() and replicate_sufficiency() use one scale", {
  skip_on_cran()
  b <- two_maps()[[1]]
  reps <- function(f) {
    r <- c(b, b * 0.9, b * f)
    names(r) <- paste0("r", 1:3)
    r
  }
  for (f in c(0.09, 0.009)) {
    ref <- quietly(coordinate_spread(reps(f)))$summary
    for (k in c(100, 1000)) {
      x <- quietly(coordinate_spread(reps(f) * k))
      expect_equal(x$summary, ref, tolerance = 1e-5)
      expect_equal(x$scales$divided_by, rep(k, 3))
    }
  }
  set.seed(1)
  d <- expand.grid(run = 1:3, set = 1:3)
  Y <- matrix(stats::runif(200 * 9), 200)
  Y[, 9] <- Y[, 9] * 0.009
  colnames(Y) <- paste0("m", 1:9)
  ref <- quietly(replicate_sufficiency(Y, d, n_boot = 0))$error_now
  for (k in c(100, 1000)) {
    expect_equal(quietly(replicate_sufficiency(Y * k, d, n_boot = 0))$error_now,
                 ref)
    expect_equal(quietly(replicate_sufficiency(Y * k, d, n_boot = 0,
                                               rescale = k))$error_now, ref)
  }
})

test_that("transfer_bias_test(): null models on the scale of the observed", {
  skip_on_cran()
  nul <- function(r) lapply(1:5, function(i) {
    z <- c(r[[1]] * 0.09, r[[2]] * (0.03 + 0.01 * i))
    names(z) <- names(r)
    z
  })
  for (f in c(0.5, 0.09)) {
    r <- two_maps(f)
    ref <- quietly(transfer_bias_test(r, nul(r), threshold = 0.3,
                                      verbose = FALSE))$summary
    for (k in c(100, 1000)) {
      x <- quietly(transfer_bias_test(r * k, lapply(nul(r), `*`, k),
                                      threshold = 0.3 * k, verbose = FALSE))
      expect_equal(x$summary, ref, tolerance = 1e-5)
    }
  }
  # a null model that shows that the real one was read on a finer scale
  r <- two_maps(0.5)
  n <- 0
  fit <- function(p) {
    n <<- n + 1
    if (n == 1) r * 90 else r * 900
  }
  pts <- data.frame(x = 1:3, y = 1:3)
  expect_warning(
    suppressMessages(transfer_bias_test(fit = fit, points = pts,
                                        null_points = list(pts, pts),
                                        points_crs = terra::crs(r),
                                        verbose = FALSE)),
    "beyond the 0-100 scale")
  n <- 0
  x <- transfer_bias_test(fit = fit, points = pts, null_points = list(pts, pts),
                          points_crs = terra::crs(r), verbose = FALSE,
                          rescale = 1000)
  expect_equal(x$summary$null_mean[1] / x$summary$observed[1], 10,
               tolerance = 1e-5)
})

test_that("recalibrate() and predict() use the scale of the fit", {
  skip_on_cran()
  set.seed(1)
  p <- c(stats::runif(1998), 0, 1)
  y <- stats::rbinom(2000, 1, p)
  for (top in c(0.09, 0.009)) {
    z <- stats::runif(500, 0, top)
    for (m in c("isotonic", "platt")) {
      r0 <- recalibrate(y, p, newdata = z, method = m)
      for (k in c(100, 1000)) {
        r1 <- quietly(recalibrate(y, p * k, newdata = z * k, method = m))
        expect_equal(r1$predictions, r0$predictions)
        expect_equal(quietly(predict(r1, z * k)), r0$predictions)
        expect_equal(predict(r1, c(0.2, 0.7) * k), predict(r0, c(0.2, 0.7)))
      }
    }
  }
  # rasters, in recalibrate() and in predict()
  r <- two_maps()[["future"]]
  a <- terra::values(recalibrate(y, p, newdata = r)$predictions)
  rk <- quietly(recalibrate(y, p * 1000, newdata = r * 1000))
  expect_equal(terra::values(rk$predictions), a, tolerance = 1e-5)
  expect_equal(terra::values(quietly(predict(rk, r * 1000))), a,
               tolerance = 1e-5)
  # fitted on 0-1 (e.g. from extract_predictions()), applied to a raw map
  ra <- quietly(recalibrate(y, p, newdata = r * 1000, rescale = 1000))
  expect_equal(terra::values(ra$predictions), a, tolerance = 1e-5)
  expect_equal(ra$settings$divisor, 1)
  expect_equal(terra::values(predict(ra, r * 1000)), a, tolerance = 1e-5)
  # a doubtful guess is said, and can be overruled
  expect_warning(predict(rk, c(0.1, 0.5)), "have no value above")
  expect_equal(predict(rk, c(0.1, 0.5), rescale = 1),
               predict(recalibrate(y, p), c(0.1, 0.5)))
  expect_s3_class(plot_recalibrate(rk), "ggplot")
  expect_equal(plot_recalibrate(rk)$layers[[2]]$data$observed,
               plot_recalibrate(ra)$layers[[2]]$data$observed)
})

test_that("a 0-1 model slightly above 1 is kept", {
  sim <- simulate_enm_data(seed = 1)
  m <- sim$models[[1:2]]
  m[[1]] <- m[[1]] / terra::minmax(m[[1]])[2, 1] * 1.02
  expect_message(tab <- extract_predictions(m, sim$presence, sim$absence),
                 "above 1")
  expect_equal(attr(tab, "scales")$divided_by, c(1, 1))
  ref <- extract_predictions(m, sim$presence, sim$absence, rescale = 1)
  expect_equal(tab[[2]], ref[[2]])
  e <- quietly(ensemble_models(m, method = "mean"))
  expect_equal(e$scales$divided_by, c(1, 1))
  expect_false(is.null(e$area))
})

test_that("the stored range of a raster counts, not only the values read", {
  # 0-1000 map whose points all have values below 100
  sim <- simulate_enm_data(seed = 1)
  m <- sim$models[[1]] / terra::minmax(sim$models[[1]])[2, 1] * 1000
  v <- terra::extract(m, as.matrix(sim$absence[c("lon", "lat")]))[[1]]
  low <- sim$absence[!is.na(v) & v < 90, ]
  expect_gt(nrow(low), 4)
  tab <- quietly(extract_predictions(m, low[1:2, ], low[3:nrow(low), ]))
  expect_lt(max(tab[[2]]), 0.09)
  expect_equal(attr(tab, "scales")$divided_by, 1000)
  r <- layer_ranges(c(m, m / 10))
  expect_equal(unname(r[, "max"]), c(1000, 100), tolerance = 1e-5)
  # a file without a stored range (ESRI ASCII grid)
  f <- tempfile(fileext = ".asc")
  writeLines(c("ncols 10", "nrows 10", "xllcorner 0", "yllcorner 0",
               "cellsize 1", apply(matrix(1:100, 10), 1, paste,
                                   collapse = " ")), f)
  a <- terra::rast(f)
  expect_false(terra::hasMinMax(a))
  expect_silent(r <- layer_ranges(a))
  expect_true(is.na(r[1, "max"]))
  expect_equal(unname(layer_ranges(a, compute = TRUE)[1, ]), c(1, 100))
  # beside a layer with one
  b <- a * 2
  expect_silent(r <- layer_ranges(c(a, b)))
  expect_equal(unname(r[2, ]), c(2, 200))
})

test_that("the scale can be stated", {
  skip_on_cran()
  r <- two_maps()
  ref <- range_metrics(r, thresholds = 0.05)$metrics
  for (how in list(1000, c(1000, 1000), c(future = 1000, now = 1000))) {
    expect_equal(range_metrics(r * 1000, thresholds = 0.05,
                               rescale = how)$metrics, ref, tolerance = 1e-5)
  }
  # layers of one model on different scales, stated one by one
  mix <- c(r[[1]] * 100, r[[2]])
  expect_warning(suppressMessages(range_metrics(mix, thresholds = 0.05)),
                 "All were taken for one scale")
  expect_silent(x <- suppressMessages(
    range_metrics(mix, thresholds = 0.05, rescale = c(100, 1))))
  expect_equal(x$metrics, ref, tolerance = 1e-5)
  expect_error(range_metrics(r, thresholds = 0.5, rescale = "yes"),
               "must be TRUE, FALSE")
  expect_error(range_metrics(r, thresholds = 0.5, rescale = c(1, 1, 1)),
               "one for each")
  expect_error(range_metrics(r, thresholds = 0.5, rescale = c(now = 1)),
               "missing: future")
  expect_warning(range_metrics(r * 1000, thresholds = 0.05, rescale = 100),
                 "exceed the scale")
})

test_that("models on 0-100 beside models on 0-1000 are reported", {
  sim <- simulate_enm_data(seed = 1)
  m <- sim$models[[1:3]] / terra::minmax(sim$models[[1:3]])[2, ]
  names(m) <- c("a", "b", "c")
  low <- c(m[[1]], m[[2]], m[[3]] * 0.09) * 1000     # c is a poor model
  expect_warning(suppressMessages(e <- ensemble_models(low, method = "mean")),
                 "c were taken for 0-100")
  expect_equal(e$scales$divided_by, c(1000, 1000, 100))
  x <- ensemble_models(low, method = "mean", rescale = 1000)
  ref <- ensemble_models(low / 1000, method = "mean")
  expect_equal(terra::values(x$raster), terra::values(ref$raster),
               tolerance = 1e-5)
})

test_that("a table already rescaled is not divided twice", {
  sim <- simulate_enm_data(seed = 1)
  raw <- sim$models * 1000
  tab <- extract_predictions(sim$models, sim$presence, sim$absence)
  big <- extract_predictions(raw, sim$presence, sim$absence, rescale = 1000)
  ref <- evaluate_models(data = tab)
  expect_equal(evaluate_models(data = big, rescale = 1000)$MAE, ref$MAE,
               tolerance = 1e-5)
  # the pool of raw maps is divided like the table was
  a <- null_model_test(tab, sim$models, n_null = 9, seed = 1)
  expect_equal(null_model_test(big, raw, n_null = 9, seed = 1), a,
               tolerance = 1e-5)
  expect_equal(null_model_test(big, raw, n_null = 9, seed = 1,
                               rescale = 1000), a, tolerance = 1e-5)
})

test_that("ensemble_scenarios() scores the points on the scale of the maps", {
  sim <- simulate_enm_data(seed = 1)
  f <- function(m, ...) {
    ensemble_scenarios(m, presence = sim$presence, absence = sim$absence,
                       threshold = 0.5, methods = c("median", "mean"), ...)
  }
  ref <- f(sim$models)
  m <- sim$models
  m[[1]] <- m[[1]] * 1000
  x <- suppressMessages(f(m))
  expect_equal(x$methods, ref$methods, tolerance = 1e-5)
})

test_that("evaluate_cv() divides thresholds on the scale of the model", {
  set.seed(1)
  d <- data.frame(model = "m", fold = rep(1:4, 50),
                  obs = rep(0:1, each = 100))
  d$pred <- c(stats::rbeta(100, 2, 4), stats::rbeta(100, 4, 2))
  d$thr <- 0.5
  ref <- evaluate_cv(d, threshold = "thr")
  for (k in c(100, 1000)) {
    x <- transform(d, pred = pred * k, thr = thr * k)
    expect_equal(suppressMessages(evaluate_cv(x, threshold = "thr"))$TSS,
                 ref$TSS)
    # thresholds already on 0-1 stay
    x$thr <- 0.5
    expect_equal(suppressMessages(evaluate_cv(x, threshold = "thr"))$TSS,
                 ref$TSS)
  }
})

test_that("temporal_validation() by types accepts a stated scale", {
  bg <- expand.grid(model = "m", taxon = c("a", "b"), cell = 1:20, slice = 1)
  bg$pred <- seq(0.1, 0.9, length.out = nrow(bg))
  st <- data.frame(model = "m", taxon = c("a", "b"), record = rep(1:3, each = 2),
                   slice = 1, pred = c(0.8, 0.2, 0.7, 0.3, 0.9, 0.5),
                   found = "AB")
  f <- function(k, ...) temporal_validation(
    transform(st, pred = pred * k), transform(bg, pred = pred * k),
    types = c(a = "AB", b = "AB"), taxon = "taxon", record_type = "found", ...)
  expect_equal(f(1000, rescale = 1000)$temporal_AUC, f(1)$temporal_AUC)
})

test_that("rescale = FALSE keeps the values and warns", {
  skip_on_cran()
  r <- two_maps() * 1000
  expect_warning(x <- range_metrics(r, thresholds = 500, rescale = FALSE),
                 "not on the 0-1 scale")
  expect_equal(x$metrics$area_km2,
               range_metrics(two_maps(), thresholds = 0.5)$metrics$area_km2)
})

test_that("a threshold means the same on every scale, in every function", {
  sim <- simulate_enm_data(seed = 3)
  r <- sim$models[["GLM"]]
  s <- c(r, r * 0.8, r * 0.5)
  names(s) <- c("t1", "t2", "t3")
  at <- function(p) terra::extract(r, p[1:2], ID = FALSE)[[1]]
  pres <- at(sim$presence)
  abs <- at(sim$absence)
  th <- thresholds(pres, abs)
  # biomod2 writes 0-1000; its thresholds come out on 0-1
  th1000 <- suppressMessages(thresholds(pres * 1000, abs * 1000))
  expect_equal(th1000$threshold, th$threshold)
  t1 <- th$threshold[th$rule == "maxSSS"]
  q <- function(e) suppressMessages(suppressWarnings(e))
  vals <- function(x) as.vector(terra::values(x))
  same <- function(f, label) {
    ref <- q(f(1, 1))
    expect_gt(sum(!is.na(unlist(ref))), 0, label = label)
    expect_equal(q(f(1000, 1)), ref, tolerance = 1e-5,
                 info = paste(label, "map 0-1000, threshold 0-1"))
    expect_equal(q(f(1000, 1000)), ref, tolerance = 1e-5,
                 info = paste(label, "map and threshold 0-1000"))
  }
  th_on <- function(k) {
    out <- th
    out$threshold <- out$threshold * k
    out
  }
  same(function(m, k) vals(threshold_agreement(r * m, th_on(k))$count),
       "threshold_agreement")
  same(function(m, k) range_metrics(s * m, th_on(k))$metrics$area_km2,
       "range_metrics")
  same(function(m, k) {
    x <- biotic_velocity(s * m, 1:3, th_on(k))$positions
    x[vapply(x, is.numeric, logical(1))]
  },
       "biotic_velocity")
  same(function(m, k) vals(suitability_trend(s * m, 1:3,
                                             threshold = t1 * k)$raster),
       "suitability_trend")
  effort <- terra::ifel(r > 0.3, 5, 0)
  same(function(m, k) vals(ignorance_map(effort, suitability = r * m,
                                         suitability_threshold = t1 *
                                           k)$raster), "ignorance_map")
  same(function(m, k) ensemble_scenarios(c(r, s[[2]]) * m, use = "all",
                                         threshold = t1 *
                                           k)$methods$suitable_share,
       "ensemble_scenarios")
  same(function(m, k) {
    x <- transfer_bias_test(observed = s[[1:2]] * m,
                            null = list(s[[c(1, 3)]] * m, s[[2:3]] * m),
                            threshold = t1 * k, maps = FALSE)
    x$summary[vapply(x$summary, is.numeric, logical(1))]
  }, "transfer_bias_test")
  sites <- data.frame(model = "GLM", record = seq_along(pres), slice = 1,
                      pred = pres)
  bg <- data.frame(model = "GLM", slice = 1, pred = abs)
  on <- function(d, m) transform(d, pred = pred * m)
  same(function(m, k) temporal_validation(on(sites, m), on(bg, m),
                                          thresholds = c(GLM = t1 * k)),
       "temporal_validation")
  d <- data.frame(model = "GLM", fold = rep(1:2, length.out = 400)[
    seq_len(length(pres) + length(abs))],
    obs = rep(1:0, c(length(pres), length(abs))), pred = c(pres, abs))
  same(function(m, k) {
    x <- on(d, m)
    x$t <- t1 * k
    evaluate_cv(x, threshold = "t")$TSS
  }, "evaluate_cv")
})
