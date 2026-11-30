mk_target <- function(n = 2000, seed = 1) {
  set.seed(seed)
  data.frame(lon = stats::runif(n, 10, 20), lat = stats::runif(n, 45, 50),
             year = sample(1950:2020, n, replace = TRUE),
             basisOfRecord = sample(c("HUMAN_OBSERVATION",
                                      "PRESERVED_SPECIMEN"), n,
                                    replace = TRUE))
}

test_that("a random part of the target group shares its observation process", {
  tg <- mk_target()
  set.seed(2)
  focal <- tg[sample(nrow(tg), 200), ]
  x <- target_group_check(focal, tg)
  expect_equal(x$summary$value[1], 1)          # every focal cell has targets
  expect_true(all(x$summary$grade == "same"))
  expect_equal(unname(x$distance_km), rep(0, 200))
  expect_output(print(x), "can correct")
})

test_that("mismatches in space, time and kind of record are found", {
  tg <- mk_target()
  set.seed(3)
  # recorded elsewhere, recently, by observers only
  focal <- data.frame(lon = stats::runif(100, 25, 30),
                      lat = stats::runif(100, 45, 50),
                      year = sample(2015:2024, 100, replace = TRUE),
                      basisOfRecord = "HUMAN_OBSERVATION")
  x <- target_group_check(focal, tg)
  g <- stats::setNames(x$summary$grade, x$summary$account)
  expect_equal(unname(g), rep("different", 3))
  expect_equal(x$summary$value[1], 0)
  # half of the target is specimens: distance 0.5 from observations only
  expect_equal(x$summary$value[3], 0.5, tolerance = 0.03)
  expect_gt(min(x$distance_km), 300)
  expect_output(print(x), "recorded differently")
  expect_s3_class(plot_target_group(x), "ggplot")
  expect_s3_class(plot_target_group(x, "basis"), "ggplot")
  # comparisons are skipped when the columns are missing
  y <- target_group_check(focal[c("lon", "lat")], tg, year = NULL)
  expect_equal(y$summary$account, "space")
  expect_error(plot_target_group(y), "No years")
})
