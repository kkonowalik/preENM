# two climates as gradients over a square: every combination is available
square_env <- function() {
  r <- terra::rast(nrows = 100, ncols = 100, xmin = 0, xmax = 10, ymin = 0,
                   ymax = 10, crs = "EPSG:4326")
  e <- c(terra::init(r, "x") / 10, terra::init(r, "y") / 10)
  names(e) <- c("a", "b")
  e
}
records_in <- function(a, b, n = 60, seed = 1) {
  set.seed(seed)
  data.frame(decimalLongitude = stats::runif(n, a[1], a[2]) * 10,
             decimalLatitude = stats::runif(n, b[1], b[2]) * 10)
}

test_that("a niche in the middle of the available climate is not contiguous", {
  env <- square_env()
  nc <- niche_contiguity(records_in(c(0.35, 0.65), c(0.35, 0.65)), env,
                         vars = c("a", "b"), grid = 50)
  expect_equal(nc$magnitude, 0)
  expect_null(nc$direction)
  expect_output(print(nc), "lies inside the available climate")
})

test_that("a niche against the high end of one variable is contiguous there", {
  env <- square_env()
  nc <- niche_contiguity(records_in(c(0.8, 1), c(0.4, 0.6)), env,
                         vars = c("a", "b"), grid = 50)
  expect_gt(nc$magnitude, 0)
  expect_lt(nc$magnitude, 1)
  expect_equal(nc$direction$variable[1], "a")
  expect_equal(nc$direction$end[1], "high")
  expect_output(print(nc), "high end of a")
  # the records near the limit are marked
  expect_true(any(nc$records$contiguous))
  # the same with principal components: the direction is in the variables
  pc <- niche_contiguity(records_in(c(0.8, 1), c(0.4, 0.6)), env, grid = 50)
  expect_gt(pc$magnitude, 0)
  expect_equal(nrow(pc$pca$loadings), 2)
})

test_that("projections: the front faces appearing or disappearing climate", {
  env <- square_env()
  warm <- env
  warm[["a"]] <- env[["a"]] + 0.2
  hi <- niche_contiguity(records_in(c(0.8, 1), c(0.4, 0.6)), env,
                         projections = list(warm = warm),
                         vars = c("a", "b"), grid = 50)
  z <- hi$projections
  expect_equal(z$projection, "warm")
  # the high end of a: the warmer climate opens beyond the limit
  expect_gt(z$contiguous_facing_appearing, 0)
  expect_equal(z$contiguous_facing_disappearing, 0)
  expect_lt(z$magnitude_projected, hi$magnitude)
  expect_output(print(hi), "opens beyond the current limit")
  lo <- niche_contiguity(records_in(c(0, 0.2), c(0.4, 0.6)), env,
                         projections = list(warm = warm),
                         vars = c("a", "b"), grid = 50)
  # the low end of a: that climate disappears
  expect_gt(lo$projections$contiguous_facing_disappearing, 0)
  expect_equal(lo$projections$contiguous_facing_appearing, 0)
  expect_gt(lo$projections$magnitude_projected, lo$magnitude)
  expect_output(print(lo), "retreats from the niche")
  expect_true("available_warm" %in% names(lo$grid))
})

test_that("gaps of the cell sample are not limits", {
  m <- matrix(TRUE, 7, 7)
  m[1, ] <- m[7, ] <- m[, 1] <- m[, 7] <- FALSE
  m[4, 4] <- FALSE
  # a hole inside is filled, the outside stays out
  f <- fill_holes(m)
  expect_true(f[4, 4])
  expect_false(f[1, 1])
  # a gap of one cell that reaches the outside is closed
  g <- matrix(TRUE, 9, 9)
  g[c(1, 9), ] <- g[, c(1, 9)] <- FALSE
  g[2:8, 5] <- FALSE
  g[1:9, 5] <- FALSE
  closed <- close_cells(g)
  expect_true(all(closed[3:7, 5]))
})

test_that("plots, files and bad input", {
  env <- square_env()
  warm <- env
  warm[["a"]] <- env[["a"]] + 0.2
  nc <- niche_contiguity(records_in(c(0.8, 1), c(0.4, 0.6)), env,
                         projections = list(warm = warm), grid = 40)
  expect_s3_class(plot_niche_contiguity(nc), "ggplot")
  expect_s3_class(plot_niche_contiguity(nc, "variables"), "ggplot")
  expect_s3_class(plot_niche_contiguity(nc, "variables", axis = 2), "ggplot")
  expect_error(plot_niche_contiguity(nc, projection = "x"), "Unknown")
  expect_error(plot_niche_contiguity(nc, "variables", axis = 3), "axis")
  f <- tempfile(fileext = ".png")
  plot_niche_contiguity(nc, file = f)
  expect_true(file.exists(f))
  expect_error(niche_contiguity(records_in(c(0, 1), c(0, 1)), env,
                                vars = "a"), "two layers")
  expect_error(niche_contiguity(records_in(c(0, 1), c(0, 1), n = 3), env),
               "Fewer than 5")
  expect_error(niche_contiguity(records_in(c(0, 1), c(0, 1)), env, grid = 5),
               "grid")
  expect_error(niche_contiguity(records_in(c(0, 1), c(0, 1)), env,
                                projections = list(env)), "named list")
})

test_that("the variables plot works when no record is in a contiguous cell", {
  env <- square_env()
  nc <- niche_contiguity(records_in(c(0.35, 0.65), c(0.35, 0.65)), env,
                         grid = 50)
  expect_false(any(nc$records$contiguous))
  expect_s3_class(plot_niche_contiguity(nc, "variables"), "ggplot")
})
