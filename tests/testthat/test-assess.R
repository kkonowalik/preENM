test_that("assess_enm_data reads the verdicts of the results", {
  ss_bad <- data.frame(check = c("number of records", "records per predictor"),
                       value = c(30, 5), required = c(14, 10),
                       ok = c(TRUE, FALSE))
  ss_ok <- ss_bad
  ss_ok$ok <- TRUE
  env <- terra::rast(nrows = 50, ncols = 100, xmin = 0, xmax = 100, ymin = 0,
                     ymax = 50, crs = "EPSG:3035")
  a <- terra::init(env, "x")
  b <- terra::init(env, "y")
  m <- c(a, b)
  names(m) <- c("a", "b")
  set.seed(1)
  occ <- data.frame(x = runif(300, 80, 100), y = runif(300, 10, 40))
  tr <- niche_truncation(occ, m, coords = c("x", "y"),
                         points_crs = "EPSG:3035")
  occ2 <- data.frame(x = runif(300, 30, 70), y = runif(300, 15, 35))
  tr_ok <- niche_truncation(occ2, m, coords = c("x", "y"),
                            points_crs = "EPSG:3035")
  x <- assess_enm_data(size = ss_bad, size_ok = ss_ok, trunc = tr,
                       trunc_ok = tr_ok, other = list(1))
  t <- x$table
  st <- stats::setNames(t$status, t$name)
  expect_equal(st[["size"]], "issue")
  expect_equal(st[["size_ok"]], "ok")
  expect_equal(st[["trunc"]], "issue")          # truncated at every margin
  expect_equal(st[["trunc_ok"]], "ok")
  expect_equal(st[["other"]], "not assessed")
  # issues first, then review, ok, info, not assessed
  expect_equal(t$status, c("issue", "issue", "ok", "ok", "not assessed"))
  expect_output(print(x), "2 issue")
  expect_output(print(x), "no overall score")
  expect_error(assess_enm_data(), "one or more")
})

test_that("stability, aggregation and target-group verdicts are carried over", {
  tg <- structure(list(summary = data.frame(
    account = c("space", "time"), measure = "m", value = c(1, 0.5),
    grade = c("same", "different"))), class = "target_group_check")
  imp <- expand.grid(variable = c("a", "b", "c"), run = 1:4,
                     stringsAsFactors = FALSE)
  imp$importance <- c(a = 3, b = 2, c = 1)[imp$variable]
  st <- importance_stability(imp)
  g <- structure(list(AUC = 0.9, by_fold = data.frame(fold = 1, AUC = 0.9)),
                 class = "geographic_null")
  x <- assess_enm_data(tg, st, g)
  s <- stats::setNames(x$table$status, x$table$area)
  expect_equal(s[["background"]], "issue")
  expect_equal(s[["variable importance"]], "ok")
  expect_equal(s[["validation design"]], "review")
})

test_that("assess_enm_data takes named slots and further results in dots", {
  ss <- data.frame(check = "number of records", value = 30, required = 14,
                   ok = TRUE)
  x <- assess_enm_data(sample_size = ss, extra = ss)
  expect_equal(sort(x$table$name), c("extra", "sample_size"))
  expect_true(all(x$table$area == "sample size"))
  expect_true("truncation" %in% names(formals(assess_enm_data)))
})

test_that("the result of filter_occurrences() is understood as documented", {
  occ <- data.frame(decimalLongitude = c(10.1234, 10.2345, 0, NA),
                    decimalLatitude = c(50.1234, 50.2345, 0, 50),
                    basisOfRecord = "HUMAN_OBSERVATION")
  st <- filter_settings("lenient", cc_tests = c("zeros"))
  res <- suppressWarnings(filter_occurrences(occ, st, verbose = FALSE))
  kept_share <- nrow(kept(res)) / 4
  a <- assess_enm_data(records = res)
  expect_equal(a$table$area, "records")
  expect_equal(a$table$status, "info")
  expect_match(a$table$finding, paste0(round(100 * kept_share), "% of 4"))
  expect_equal(assess_enm_data(records = res$data)$table$finding,
               a$table$finding)
  sim <- simulate_enm_data(seed = 1, n_presence = 30)
  sim$presence$coordinateUncertaintyInMeters <- 500
  u <- uncertainty_environment(sim$presence, sim$env, verbose = FALSE)
  expect_equal(assess_enm_data(uncertainty = u)$table$status, "info")
})
