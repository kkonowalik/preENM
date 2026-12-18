area <- function() {
  r <- terra::rast(nrows = 100, ncols = 100, xmin = 0, xmax = 500000,
                   ymin = 0, ymax = 500000, crs = "EPSG:3035")
  terra::values(r) <- 1
  r
}

test_that("random points are not aggregated; clusters are", {
  skip_on_cran()
  r <- area()
  set.seed(1)
  rnd <- data.frame(x = stats::runif(300, 0, 5e5), y = stats::runif(300, 0, 5e5))
  a <- sampling_aggregation(rnd, r, grains = c(25, 50, 100), n_null = 19,
                            points_crs = "EPSG:3035")
  expect_false(any(a$table$aggregated))
  expect_true(all(abs(a$table$ratio - 1) < 0.3))
  centres <- cbind(stats::runif(8, 5e4, 4.5e5), stats::runif(8, 5e4, 4.5e5))
  cl <- do.call(rbind, lapply(1:8, function(i) {
    data.frame(x = centres[i, 1] + stats::rnorm(40, 0, 3000),
               y = centres[i, 2] + stats::rnorm(40, 0, 3000))
  }))
  b <- sampling_aggregation(cl, r, grains = c(25, 50, 100), n_null = 19,
                            points_crs = "EPSG:3035")
  expect_true(all(b$table$aggregated))
  expect_gt(min(b$table$ratio), 3)
  expect_output(print(b), "cannot be told apart")
  # target with the same clusters: aggregation follows recording
  tg <- do.call(rbind, lapply(1:8, function(i) {
    data.frame(x = centres[i, 1] + stats::rnorm(200, 0, 3000),
               y = centres[i, 2] + stats::rnorm(200, 0, 3000))
  }))
  c1 <- sampling_aggregation(cl, r, target = tg, grains = c(25, 50, 100),
                             n_null = 19, points_crs = "EPSG:3035")
  expect_true(all(c1$table$reading == "follows recording"))
  # target spread at random: the species is patchier than recording
  tr <- data.frame(x = stats::runif(1500, 0, 5e5),
                   y = stats::runif(1500, 0, 5e5))
  c2 <- sampling_aggregation(cl, r, target = tr, grains = c(25, 50, 100),
                             n_null = 19, points_crs = "EPSG:3035")
  expect_true(all(c2$table$reading == "patchier than recording"))
  expect_output(print(c2), "patchier than recording")
  expect_s3_class(plot_sampling_aggregation(c2), "ggplot")
})

test_that("Morisita's index has its known values", {
  r <- area()
  # all 10 records in one 250 km cell of a 2 x 2 grid: I = Q = 4
  pts <- data.frame(x = rep(1e5, 10), y = rep(1e5, 10))
  a <- sampling_aggregation(pts, r, grains = 250, n_null = 5,
                            points_crs = "EPSG:3035")
  expect_equal(a$table$index, 4)
  expect_equal(a$table$cells, 4)
})
