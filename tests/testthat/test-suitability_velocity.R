# a ramp of suitability: 0.005 per 10 km row northward
ramp <- function(r0) terra::init(r0, "y") / 2e6

test_that("gradient: a uniform rise on a ramp moves the iso-lines at the known speed", {
  r0 <- make_velocity_grid()
  a <- ramp(r0)
  # +0.025 in 25 years over a gradient of 0.0005 per km: 2 km per year
  v <- suitability_velocity(c(a, a + 0.025), times = c(0, 25),
                            method = "gradient")
  expect_equal(v$summary$p5, 2)
  expect_equal(v$summary$p95, 2)
  expect_equal(range(terra::values(v$maps), na.rm = TRUE), c(2, 2))
  expect_equal(names(v$maps), "gradient_0-25")
  expect_output(print(v), "iso-lines of suitability move")
})

test_that("gradient: change on flat suitability is infinite, no change is zero", {
  r0 <- make_velocity_grid()
  flat <- terra::init(r0, 0.3)
  v <- suitability_velocity(c(flat, flat * 0.5), times = c(0, 10),
                            method = "gradient")
  expect_equal(v$summary$share_inf, 1)
  expect_output(print(v), "infinite velocity")
  w <- suitability_velocity(c(ramp(r0), ramp(r0)), times = c(0, 10),
                            method = "gradient")
  expect_equal(w$summary$share_zero, 1)
})

test_that("levels: a falling ramp needs the known distance north", {
  r0 <- make_velocity_grid()
  a <- ramp(r0)
  # suitability falls by 5.5 rows' worth: a cell at least as suitable lies
  # 6 rows (60 km) north, 2.4 km per year in 25 years
  b <- a - 0.0275
  b[b < 0] <- 0
  v <- suitability_velocity(c(a, b), times = c(0, 25), levels = 1000)
  fw <- terra::values(v$maps[["forward_0-25"]])[, 1]
  rows <- terra::rowFromCell(r0, seq_len(terra::ncell(r0)))
  # rows 7-100 (from the top) have a cell at least as suitable 6 rows north
  expect_true(all(fw[rows >= 7 & a[] > 0] == 2.4))
  # the 6 northern rows are more suitable than anything later
  expect_true(all(is.infinite(fw[rows <= 6])))
  # backward: every later cell is matched in place
  expect_equal(v$summary$share_zero[2], 1)
})

test_that("levels: a uniform band behaves as the binary velocity", {
  r0 <- make_velocity_grid()
  x <- c(band(r0, 60) * 0.6, band(r0, 55) * 0.6)
  v <- suitability_velocity(x, times = c(2000, 2025))
  b <- biotic_velocity(x > 0, times = c(2000, 2025), maps = TRUE)
  expect_equal(terra::values(v$maps[[1]])[band(r0, 60)[] > 0, 1],
               terra::values(b$maps[[1]])[band(r0, 60)[] > 0, 1])
  expect_equal(v$summary$p95[1], 2)
  expect_equal(v$summary$share_zero[1], 6 / 11)
})

test_that("levels: an unchanged map has zero velocity", {
  r0 <- make_velocity_grid()
  x <- c(blob(r0, 50), blob(r0, 50))
  v <- suitability_velocity(x, times = c(0, 10))
  expect_equal(v$summary$share_zero, c(1, 1))
  expect_equal(v$summary$p95, c(0, 0))
})

test_that("auto levels converge towards the exact answer", {
  r0 <- make_velocity_grid()
  x <- c(blob(r0, 60), blob(r0, 52))
  auto <- suitability_velocity(x, times = c(0, 20))
  exact <- suitability_velocity(x, times = c(0, 20), levels = 10000)
  cv <- auto$convergence
  expect_true(all(diff(cv$levels) > 0))
  expect_equal(cv$levels[1], 8)
  # coarse levels underestimate: the median does not fall as levels are
  # added
  expect_true(all(diff(cv$median) >= -1e-9))
  expect_equal(auto$summary$p50[1], exact$summary$p50[1], tolerance = 0.05)
  expect_output(print(auto), "chosen by convergence")
  few <- suitability_velocity(x, times = c(0, 20), levels = 2)
  expect_lte(few$summary$p50[1], exact$summary$p50[1])
  capped <- suitability_velocity(x, times = c(0, 20), max_levels = 8)
  expect_output(print(capped), "maximum\\s+\\(8\\)\\s+was\\s+reached")
})

test_that("series, files, plots and bad input", {
  skip_on_cran()
  r0 <- make_velocity_grid()
  x <- c(blob(r0, 60), blob(r0, 56), blob(r0, 50))
  f <- tempfile(fileext = ".tif")
  v <- suitability_velocity(x, times = c(0, 10, 20), filename = f)
  expect_true(file.exists(f))
  expect_equal(unique(v$summary$pair), c("0-10", "10-20", "0-20"))
  expect_equal(terra::nlyr(v$maps), 6)
  expect_s3_class(plot_suitability_velocity(v), "ggplot")
  expect_s3_class(plot_suitability_velocity(v, layers = "forward_0-10"),
                  "ggplot")
  expect_error(plot_suitability_velocity(v, layers = "x"), "Unknown layer")
  g <- tempfile(fileext = ".png")
  plot_suitability_velocity(v, file = g)
  expect_true(file.exists(g))
  expect_error(suitability_velocity(x[[1]], times = 1), "two layers")
  expect_error(suitability_velocity(x, times = c(3, 2, 1)), "increase")
  expect_error(suitability_velocity(x, times = 1:3, levels = 0), "levels")
  expect_error(suitability_velocity(x - 1, times = 1:3), "negative")
})

test_that("layers that share a name are named by their times", {
  r0 <- make_velocity_grid()
  a <- ramp(r0)
  names(a) <- "y"
  v <- suitability_velocity(c(a, a + 0.025), times = c(0, 25),
                            method = "gradient")
  expect_equal(names(v$maps), "gradient_0-25")
  b <- biotic_velocity(c(a > 0.2, a > 0.25), times = c(1990, 2050))
  expect_equal(b$settings$periods, c("1990", "2050"))
})

test_that("the convergence plot", {
  r0 <- make_velocity_grid()
  x <- c(blob(r0, 60), blob(r0, 52))
  v <- suitability_velocity(x, times = c(0, 20))
  p <- plot_suitability_velocity(v, type = "convergence")
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 2 * nrow(v$convergence))
  g <- suitability_velocity(x, times = c(0, 20), method = "gradient")
  expect_error(plot_suitability_velocity(g, type = "convergence"),
               "No convergence")
  expect_s3_class(plot_suitability_velocity(v, style = "classes"), "ggplot")
})

test_that("the number of levels does not stop at a coarse, wrong zero", {
  # suitability along a temperature gradient that moves 3 km per year, in
  # steps of ten years: the median velocity must not be 0 for any of them
  r <- terra::rast(nrows = 120, ncols = 60, xmin = 0, xmax = 6e5, ymin = 0,
                   ymax = 1.2e6, crs = "EPSG:32633")
  temp <- 20 - terra::init(r, "y") / 1e5
  years <- seq(2000, 2100, 10)
  s <- terra::rast(lapply(years, function(k) {
    exp(-(temp + 0.03 * (k - 2000) - 15)^2 / (2 * 1.2^2))
  }))
  v <- suitability_velocity(s, years)
  last <- v$convergence[!duplicated(v$convergence$pair, fromLast = TRUE), ]
  expect_equal(nrow(last), 11)
  expect_true(all(last$median >= 2 & last$median <= 3))
  # a map that does not move is still 0
  still <- suitability_velocity(c(s[[1]], s[[1]]), c(0, 10))
  expect_equal(unique(still$convergence$median), 0)
})
