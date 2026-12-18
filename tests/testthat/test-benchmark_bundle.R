test_that("the bundle is complete and its evaluation script reproduces the results", {
  skip_on_cran()
  sim <- simulate_enm_data(seed = 1)
  x <- terra::init(sim$truth, "x")
  units <- lapply(1:3, function(s) {
    s2 <- simulate_enm_data(seed = s)
    err <- abs(s2$models[["GLM"]] - s2$truth)
    set.seed(s)
    bin <- as.numeric(terra::values(err)[, 1] > stats::median(
      terra::values(err)[, 1]))
    benchmark_unit(paste0("s", s), s2$truth, s2$models[["GLM"]],
                   diagnostics = list(oracle = err, lpd = -err, bin = bin),
                   direction = c(lpd = "higher_better"),
                   records = s2$presence, background = s2$absence,
                   regions = list(within = x < 19, transfer = x >= 19),
                   env = s2$env)
  })
  d <- file.path(tempdir(), "bundle_test")
  unlink(d, recursive = TRUE)
  b <- benchmark_diagnostics(units, split = NULL, n_boot = 50, bundle = d)
  expect_true(all(file.exists(file.path(d, c(
    "README.md", "manifest.csv", "split.csv", "diagnostics.csv",
    "settings.csv", "code/evaluate.R", "results/error_prediction.csv",
    "results/decision.csv", "units/u0001/cells.csv",
    "units/u0001/records.csv", "units/u0001/background.csv")))))
  man <- utils::read.csv(file.path(d, "manifest.csv"))
  expect_equal(nrow(man), 3)
  # the stand-alone script, without preENM
  rs <- file.path(R.home("bin"), "Rscript")
  out <- system2(rs, c(file.path(d, "code", "evaluate.R"), d),
                 stdout = TRUE, stderr = TRUE)
  chk <- utils::read.csv(file.path(d, "check", "error_prediction.csv"))
  res <- utils::read.csv(file.path(d, "results", "error_prediction.csv"))
  m <- merge(chk, res, by = c("unit", "diagnostic", "use"))
  expect_equal(nrow(m), nrow(res))
  expect_equal(m$score.x, m$score.y, tolerance = 1e-10)
  ck <- utils::read.csv(file.path(d, "check", "decision.csv"))
  rd <- utils::read.csv(file.path(d, "results", "decision.csv"))
  m2 <- merge(ck, rd, by = c("unit", "diagnostic", "use", "retained"))
  expect_equal(nrow(m2), nrow(rd))
  expect_equal(m2$error_kept.x, m2$error_kept.y, tolerance = 1e-10)
  # higher_better is oriented: lpd = -oracle scores as the oracle
  s <- b$summary
  expect_equal(s$error_prediction[s$diagnostic == "lpd"],
               s$error_prediction[s$diagnostic == "oracle"])
  expect_error(write_benchmark_bundle(list(), d), "benchmark_diagnostics")
})

test_that("the bundle reproduces the stability diagnostic", {
  skip_on_cran()
  units <- unlist(lapply(1:2, function(s) {
    s2 <- simulate_enm_data(seed = s)
    lapply(1:2, function(r) {
      pr <- terra::clamp(s2$models[["GLM"]] + 0.02 * r * s, 0, 1)
      benchmark_unit(paste0("s", s), s2$truth, pr, replicate = r,
                     diagnostics = list(err = abs(pr - s2$truth)))
    })
  }), recursive = FALSE)
  d <- file.path(tempdir(), "bundle_stability")
  unlink(d, recursive = TRUE)
  b <- benchmark_diagnostics(units, split = NULL, n_boot = 20, bundle = d)
  rs <- file.path(R.home("bin"), "Rscript")
  system2(rs, c(file.path(d, "code", "evaluate.R"), d), stdout = TRUE,
          stderr = TRUE)
  chk <- utils::read.csv(file.path(d, "check", "error_prediction.csv"))
  res <- utils::read.csv(file.path(d, "results", "error_prediction.csv"))
  m <- merge(chk, res, by = c("unit", "diagnostic", "use"))
  expect_true("replicate_sd" %in% m$diagnostic)
  expect_equal(nrow(m), nrow(res))
  expect_equal(m$score.x, m$score.y, tolerance = 1e-10)
})
