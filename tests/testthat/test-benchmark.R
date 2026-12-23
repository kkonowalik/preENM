# scenarios of simulated data with an oracle (the true local error), noise,
# and a second, independent noise
bench_units <- function(n = 8, control = FALSE, env = FALSE) {
  lapply(seq_len(n), function(s) {
    sim <- simulate_enm_data(seed = s)
    pred <- sim$models[["GLM"]]
    err <- abs(pred - sim$truth)
    set.seed(100 + s)
    noise <- terra::init(err, fun = function(k) stats::runif(k))
    noise2 <- terra::init(err, fun = function(k) stats::runif(k))
    benchmark_unit(paste0("s", s), truth = sim$truth, prediction = pred,
                   diagnostics = list(oracle = err, noise = noise,
                                      noise2 = noise2),
                   env = if (env) sim$env else NULL, control = control)
  })
}

test_that("a diagnostic equal to the true error wins on both endpoints", {
  skip_on_cran()
  b <- benchmark_diagnostics(bench_units(), split = NULL, n_boot = 300)
  s <- b$summary
  o <- s[s$diagnostic == "oracle", ]
  expect_equal(o$error_prediction, 1)
  expect_gt(o$decision_lower, 0)
  # the oracle keeps the lowest errors: no diagnostic removes more
  d <- b$decision[b$decision$retained == 0.5, ]
  best <- tapply(d$improvement, d$unit, max)
  orc <- d$improvement[d$diagnostic == "oracle"]
  expect_equal(as.numeric(orc), as.numeric(best))
  pw <- b$pairwise
  z <- pw[pw$first == "noise" & pw$second == "oracle", ]
  expect_lt(z$error_prediction_upper, 0)
  expect_lt(z$decision_upper, 0)
  expect_output(print(b), "oracle 1.00")
})

test_that("a diagnostic that is pure noise shows no paired improvement", {
  skip_on_cran()
  b <- benchmark_diagnostics(bench_units(), split = NULL, n_boot = 300)
  n <- b$summary[b$summary$diagnostic == "noise", ]
  expect_lte(n$error_prediction_lower, 0)
  expect_gte(n$error_prediction_upper, 0)
  expect_lte(n$decision_lower, 0)
  expect_gte(n$decision_upper, 0)
  pw <- b$pairwise
  z <- pw[pw$first == "noise" & pw$second == "noise2", ]
  expect_lte(z$error_prediction_lower, 0)
  expect_gte(z$error_prediction_upper, 0)
  expect_output(print(b), "No evidence that these predict local error")
})

test_that("matched retention: random exclusions of the same area score alike", {
  # two diagnostics that flag 30% of the cells at random: at 70% retained
  # both remove a random 30%
  sim <- simulate_enm_data(seed = 1)
  pred <- sim$models[["GLM"]]
  n <- terra::ncell(pred)
  units <- lapply(1:6, function(s) {
    set.seed(s)
    a <- as.numeric(seq_len(n) %in% sample.int(n, 0.3 * n))
    b <- as.numeric(seq_len(n) %in% sample.int(n, 0.3 * n))
    benchmark_unit(paste0("s", s), sim$truth, pred,
                   diagnostics = list(a = a, b = b), seed = s)
  })
  bd <- benchmark_diagnostics(units, split = NULL, retention = 0.7,
                              n_boot = 300)
  pw <- bd$pairwise
  expect_lte(pw$decision_lower, 0)
  expect_gte(pw$decision_upper, 0)
  # with a constant error the results are exactly equal
  flat <- lapply(1:3, function(s) {
    set.seed(s)
    benchmark_unit(paste0("s", s), truth = rep(0.5, 100),
                   prediction = rep(0.7, 100),
                   diagnostics = list(a = sample(rep(0:1, c(70, 30))),
                                      b = sample(rep(0:1, c(70, 30)))))
  })
  fd <- benchmark_diagnostics(flat, split = NULL, retention = 0.7,
                              n_boot = 100)
  da <- fd$decision[fd$decision$diagnostic == "a", "error_kept"]
  db <- fd$decision[fd$decision$diagnostic == "b", "error_kept"]
  expect_equal(da, db)
  expect_equal(fd$decision$improvement, rep(0, nrow(fd$decision)))
})

test_that("a scenario that straddles the split is refused", {
  u <- bench_units(4)
  u2 <- u
  u2[[1]] <- benchmark_unit("s2", truth = u[[1]]$data$truth,
                            prediction = u[[1]]$data$prediction,
                            replicate = 2,
                            diagnostics = list(noise = u[[1]]$data$diag_noise))
  expect_error(benchmark_diagnostics(u2, split = c("development",
                                                   "evaluation",
                                                   "evaluation",
                                                   "development"),
                                     n_boot = 50),
               "both sides of the development/evaluation split")
  # split by scenario name, and automatic split by scenario
  sp <- c(s1 = "development", s2 = "development", s3 = "evaluation",
          s4 = "evaluation")
  b <- benchmark_diagnostics(u, split = sp, n_boot = 50)
  expect_equal(b$units$split, unname(sp))
  a <- benchmark_diagnostics(u, split = "auto", n_boot = 50)
  expect_equal(sum(a$units$split == "development"), 2)
})

test_that("pairing is enforced", {
  u <- bench_units(2)
  expect_error(benchmark_diagnostics(list(u[[1]], u[[1]]), n_boot = 50),
               "Put all diagnostics of one realisation in one unit")
  # treatments of one replicate must share the evaluation set
  sim <- simulate_enm_data(seed = 1)
  a <- benchmark_unit("s", sim$truth, sim$models[["GLM"]],
                      treatment = "narrow")
  b <- benchmark_unit("s", sim$truth, sim$models[["GLM"]],
                      treatment = "wide",
                      regions = list(within = terra::init(sim$truth,
                                                          "x") > 18))
  expect_error(benchmark_diagnostics(list(a, b), n_boot = 50),
               "different evaluation sets")
  expect_error(benchmark_unit("s", sim$truth, sim$models[["GLM"]],
                              diagnostics = list(sim$truth)), "named list")
  expect_error(benchmark_unit("s", sim$truth,
                              terra::aggregate(sim$models[["GLM"]], 2)),
               "not on the grid")
  expect_error(benchmark_unit("s", sim$truth * 2, sim$models[["GLM"]]),
               "probability")
})

test_that("the combined layer is tested against the best component on development data", {
  skip_on_cran()
  u <- bench_units(10)
  # a combination that is mostly noise loses to the oracle
  u <- lapply(u, function(x) {
    x$data$diag_mixed <- x$data$diag_oracle + 5 * x$data$diag_noise
    x$diagnostics <- rbind(x$diagnostics, data.frame(
      diagnostic = "mixed", direction = "higher_worse", support = NA))
    x
  })
  b <- benchmark_diagnostics(u, combined = "mixed",
                             components = c("oracle", "noise"), n_boot = 300)
  ct <- b$combined_test
  expect_equal(ct$best_component, "oracle")
  expect_equal(ct$chosen_on, "development")
  expect_equal(ct$verdict, "combination worse")
  # a combination equal to the oracle is no worse
  r <- benchmark_diagnostics(bench_units(10), combined = "c",
                             combine = "dev_weighted",
                             components = c("oracle", "noise"), n_boot = 300)
  expect_true(r$settings$weights[["oracle"]] > r$settings$weights[["noise"]])
  expect_output(print(r), "Combined layer")
  expect_error(benchmark_diagnostics(bench_units(4), combined = "zzz",
                                     n_boot = 50), "not a diagnostic")
})

test_that("uses are scored separately, including the response", {
  sim <- simulate_enm_data(seed = 1)
  x <- terra::init(sim$truth, "x")
  u <- lapply(1:4, function(s) {
    s2 <- simulate_enm_data(seed = s)
    err <- abs(s2$models[["GLM"]] - s2$truth)
    benchmark_unit(paste0("s", s), s2$truth, s2$models[["GLM"]],
                   diagnostics = list(oracle = err),
                   regions = list(within = x < 19, transfer = x >= 19),
                   env = s2$env)
  })
  b <- benchmark_diagnostics(u, split = NULL, n_boot = 100)
  expect_setequal(unique(b$error_prediction$use),
                  c("within", "transfer", "response"))
  expect_setequal(unique(b$model$use), c("within", "transfer", "response"))
  # decision value is per region, not for the response
  expect_false("response" %in% b$decision$use)
})

test_that("negative controls are reported apart", {
  ordinary <- bench_units(4)
  sim <- simulate_enm_data(seed = 9)
  east <- terra::init(sim$truth, "x") > 19
  nc_truth <- negative_control_truth(sim$truth, east)
  expect_equal(terra::values(nc_truth)[terra::values(east)[, 1] == 1, 1],
               1 - terra::values(sim$truth)[terra::values(east)[, 1] == 1, 1])
  # a feature-space diagnostic: distance from the centre of the predictors
  fs <- abs(sim$env[[1]] - 0.5) + abs(sim$env[[2]] - 0.5)
  ctl <- benchmark_unit("control", nc_truth, sim$models[["GLM"]],
                        diagnostics = list(oracle = fs, noise = fs * 0,
                                           noise2 = fs), control = TRUE)
  b <- benchmark_diagnostics(c(ordinary, list(ctl)), split = NULL,
                             n_boot = 100)
  expect_false("control" %in% b$error_prediction$scenario[
    !b$error_prediction$control])
  expect_true(!is.null(b$controls))
  expect_true(all(c("error_prediction", "kept_error_ratio") %in%
                    names(b$controls)))
  expect_equal(max(b$summary$scenarios), 4)
  expect_output(print(b), "Negative control")
})

test_that("model scores: F-measures, calibration and achieved prevalence", {
  set.seed(1)
  p <- stats::runif(400)
  occ <- stats::rbinom(400, 1, p)
  u <- benchmark_unit("s", truth = p, prediction = occ, occurrence = occ,
                      prevalence_target = 0.9, pb_ratio = 0.1)
  b <- benchmark_diagnostics(list(u), split = NULL, n_boot = 10)
  expect_equal(b$model$sorensen, 1)
  expect_equal(b$model$jaccard, 1)
  expect_false("TSS" %in% names(b$model))
  expect_equal(b$units$prevalence_realised, mean(occ))
  expect_equal(b$units$prevalence_truth, mean(p))
  expect_equal(b$units$pb_ratio, 0.1)
  expect_output(print(b), "achieved prevalence differs from the target")
  # a calibrated prediction: bias 0, slope 1
  v <- benchmark_unit("s", truth = p, prediction = p)
  bv <- benchmark_diagnostics(list(v), split = NULL, n_boot = 10)
  expect_equal(bv$model$calibration_bias, 0)
  expect_equal(bv$model$calibration_slope, 1)
})

test_that("truth from virtualspecies and from simulated data", {
  tr <- benchmark_truth(simulate_enm_data(seed = 1))
  expect_s4_class(tr$truth, "SpatRaster")
  expect_null(tr$occurrence)
  expect_error(benchmark_truth(list()), "virtualspecies")
  # the fields of a virtualspecies object
  r <- terra::rast(nrows = 5, ncols = 5)
  vs <- structure(list(probability.of.occurrence = terra::init(r, 0.3),
                       pa.raster = terra::init(r, 1)),
                  class = c("virtualspecies", "list"))
  t1 <- benchmark_truth(vs)
  expect_equal(unique(terra::values(t1$truth)[, 1]), 0.3)
  expect_message(benchmark_truth(structure(list(
    suitab.raster = terra::init(r, 0.4)),
    class = c("virtualspecies", "list"))), "suitability is taken")
  skip_if_not_installed("virtualspecies")
  env <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 1, ymin = 0,
                     ymax = 1)
  env <- c(terra::init(env, "x"), terra::init(env, "y"))
  names(env) <- c("a", "b")
  pars <- virtualspecies::formatFunctions(
    a = c(fun = "dnorm", mean = 0.5, sd = 0.2),
    b = c(fun = "dnorm", mean = 0.5, sd = 0.2))
  set.seed(1)
  vs <- suppressMessages(virtualspecies::generateSpFromFun(
    env, parameters = pars, plot = FALSE))
  pa <- suppressMessages(virtualspecies::convertToPA(vs, plot = FALSE,
                                                    beta = 0.5,
                                                    alpha = -0.05))
  t2 <- benchmark_truth(pa)
  expect_s4_class(t2$occurrence, "SpatRaster")
  expect_true(all(terra::values(t2$occurrence) %in% c(0, 1)))
})

test_that("plots", {
  skip_on_cran()
  b <- benchmark_diagnostics(bench_units(4), split = NULL, n_boot = 100)
  expect_s3_class(plot_benchmark_diagnostics(b), "ggplot")
  expect_s3_class(plot_benchmark_diagnostics(b, "error"), "ggplot")
  expect_error(plot_benchmark_diagnostics(b, "contrasts"), "No contrasts")
  expect_error(plot_benchmark_diagnostics(b, use = "x"), "No decision")
  f <- tempfile(fileext = ".png")
  plot_benchmark_diagnostics(b, file = f)
  expect_true(file.exists(f))
})

test_that("prediction stability across replicates has known answers", {
  skip_on_cran()
  sim <- simulate_enm_data(seed = 1)
  p <- sim$models[["GLM"]]
  # scenario k: two replicates that differ by 2 * a_k in every cell, and
  # whose error grows with a_k
  a <- c(0.01, 0.02, 0.04, 0.06, 0.08, 0.1)
  units <- unlist(lapply(seq_along(a), function(k) {
    lapply(1:2, function(r) {
      pr <- terra::clamp(sim$truth + (if (r == 1) -1 else 1) * a[k], 0, 1)
      benchmark_unit(paste0("s", k), sim$truth, pr, replicate = r,
                     diagnostics = list(noise = terra::init(p, "cell") %% 7))
    })
  }), recursive = FALSE)
  b <- benchmark_diagnostics(units, split = NULL, n_boot = 200)
  st <- b$stability
  expect_equal(nrow(st), length(a))
  expect_true(all(st$replicates == 2))
  # SD of two values 2a apart is a * sqrt(2), except where clamping at 0
  # or 1 shrinks it
  d1 <- units[[1]]$data
  inside <- d1$truth >= a[1] & d1$truth <= 1 - a[1]
  expect_equal(units[[1]]$data$diag_replicate_sd, NULL)
  sd1 <- b$data[[1]]$data$diag_replicate_sd
  expect_equal(sd1[inside], rep(a[1] * sqrt(2), sum(inside)),
               tolerance = 1e-8)
  expect_true("replicate_sd" %in% b$summary$diagnostic)
  # less stable scenarios are less accurate: rho = 1
  expect_equal(b$stability_test$rho, 1)
  expect_gt(b$stability_test$lower, 0)
  expect_true(any(grepl("Prediction stability", capture.output(print(b)))))
  # identical replicates: correlation 1, SD 0
  same <- lapply(1:2, function(r) benchmark_unit("same", sim$truth, p,
                                                 replicate = r))
  bs <- benchmark_diagnostics(same, split = NULL, n_boot = 20)
  expect_equal(bs$stability$stability_cor, 1)
  expect_equal(bs$stability$stability_sd, 0)
  # no replicates, or switched off: nothing added
  b1 <- benchmark_diagnostics(units[c(1, 3)], split = NULL, n_boot = 20)
  expect_null(b1$stability)
  expect_false("replicate_sd" %in% b1$summary$diagnostic)
  b0 <- benchmark_diagnostics(units, split = NULL, n_boot = 20,
                              stability = FALSE)
  expect_null(b0$stability_test)
  bad <- lapply(1:2, function(r) benchmark_unit(
    "x", sim$truth, p, replicate = r, diagnostics = list(replicate_sd = p)))
  expect_error(benchmark_diagnostics(bad, split = NULL), "already called")
})

test_that("regions are polygons, an M or rasters alike", {
  sim <- simulate_enm_data(seed = 1)
  e <- terra::ext(sim$truth)
  mid <- (e$xmin + e$xmax) / 2
  west <- terra::init(sim$truth, "x") < mid
  box <- terra::as.polygons(terra::ext(e$xmin, mid, e$ymin, e$ymax),
                            crs = "EPSG:4326")
  unit <- function(r) {
    benchmark_unit("s", truth = sim$truth, prediction = sim$models[[1]],
                   diagnostics = list(d = sim$env[[1]]),
                   regions = list(within = r))
  }
  a <- unit(west)
  expect_identical(unit(box)$data, a$data)
  expect_identical(unit(sf::st_as_sf(box))$data, a$data)
  expect_identical(unit(structure(list(m = sf::st_geometry(sf::st_as_sf(box))),
                                  class = "m_area"))$data, a$data)
  expect_equal(terra::values(negative_control_truth(sim$truth, box)),
               terra::values(negative_control_truth(sim$truth, west)))
  expect_error(unit("west"), "polygons")
})
