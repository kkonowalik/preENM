# a gradient of 1 unit per 100 km northward; cell centres on bin centres
gradient <- function(r0) {
  g <- (terra::init(r0, "y") - 5000) / 1e5
  names(g) <- "temp"
  g
}

test_that("a warming gradient moves its isotherms at the known speed", {
  r0 <- make_velocity_grid()
  now <- gradient(r0)
  # +1 unit in 50 years: every isotherm moves 100 km, 2 km per year
  cv <- climate_velocity(now, now + 1, interval = 50, width = 0.1)
  s <- cv$summary
  expect_equal(s$direction, c("forward", "backward"))
  expect_equal(s$p5, c(2, 2))
  expect_equal(s$p95, c(2, 2))
  # the 10 coldest rows have no future analogue, the 10 warmest present
  # climates of the future no present one
  expect_equal(s$share_no_analogue, c(0.1, 0.1))
  fw <- terra::as.matrix(cv$maps[["forward"]], wide = TRUE)
  bw <- terra::as.matrix(cv$maps[["backward"]], wide = TRUE)
  expect_true(all(is.infinite(fw[91:100, ])))
  expect_true(all(fw[1:90, ] == 2))
  expect_true(all(is.infinite(bw[1:10, ])))
  expect_true(all(bw[11:100, ] == 2))
  expect_true(terra::compareGeom(cv$maps, r0))
  expect_output(print(cv), "median 2.00 km per year")
})

test_that("an unchanged climate has zero velocity", {
  r0 <- make_velocity_grid()
  now <- gradient(r0)
  cv <- climate_velocity(now, now, interval = 30, width = 0.1)
  expect_equal(cv$summary$share_zero, c(1, 1))
  expect_equal(cv$summary$p95, c(0, 0))
  expect_output(print(cv), "keeps its bin")
})

test_that("wider bins lower the velocity, as in Hamann et al.", {
  r0 <- make_velocity_grid()
  now <- gradient(r0)
  narrow <- climate_velocity(now, now + 0.5, interval = 50, width = 0.1)
  wide <- climate_velocity(now, now + 0.5, interval = 50, width = 1)
  expect_gt(narrow$summary$p50[1], wide$summary$p50[1])
})

test_that("several variables are matched together", {
  r0 <- make_velocity_grid()
  now <- c(gradient(r0), terra::init(r0, "x") / 1e5)
  names(now) <- c("temp", "prec")
  fut <- now
  fut[["temp"]] <- now[["temp"]] + 1
  # without PCA, each variable in its own bins: prec is unchanged, so the
  # analogue lies due north, 100 km away
  cv <- climate_velocity(now, fut, interval = 50, pca = FALSE,
                         width = c(0.1, 0.1))
  expect_equal(cv$summary$p50, c(2, 2))
  expect_null(cv$pca)
  # with PCA (default for several layers)
  cp <- climate_velocity(now, fut, interval = 50, bins = 50)
  expect_true(cp$settings$pca)
  expect_equal(dim(cp$pca$loadings), c(2, 2))
  expect_equal(sum(cp$pca$variance), 1)
  expect_output(print(cp), "principal components of 2 variables")
})

test_that("on the sphere a shift of one degree is 111 km", {
  r0 <- make_velocity_grid(lonlat = TRUE)
  now <- terra::init(r0, "y")
  names(now) <- "temp"
  cv <- climate_velocity(now, now + 1, interval = 1, width = 0.1)
  expect_equal(cv$summary$p50[1], 6371.0088 * pi / 180, tolerance = 1e-6)
})

test_that("a sampled grid, files and plots", {
  r0 <- make_velocity_grid()
  now <- gradient(r0)
  cv <- climate_velocity(now, now + 1, interval = 50, width = 0.1,
                         n_sample = 1500)
  expect_equal(dim(cv$maps)[1:2], c(50, 30))
  expect_equal(cv$settings$spacing_km, 20)
  expect_s3_class(plot_climate_velocity(cv), "ggplot")
  expect_s3_class(plot_climate_velocity(cv, "forward"), "ggplot")
  f <- tempfile(fileext = ".png")
  plot_climate_velocity(cv, file = f)
  expect_true(file.exists(f))
  out <- write_climate_velocity(cv, tempfile())
  expect_true(all(file.exists(out)))
  g <- tempfile(fileext = ".tif")
  climate_velocity(now, now + 1, interval = 50, width = 0.1, filename = g)
  expect_true(file.exists(g))
})

test_that("bad input is refused", {
  r0 <- make_velocity_grid()
  now <- gradient(r0)
  other <- now
  names(other) <- "prec"
  expect_error(climate_velocity(now, other, interval = 10), "same layers")
  expect_error(climate_velocity(now, now, interval = -1), "positive")
  expect_error(climate_velocity(now, terra::aggregate(now, 2), interval = 1),
               "same grid")
  expect_error(climate_velocity(now, now, interval = 1, width = -1),
               "positive")
  expect_error(plot_climate_velocity(list()), "climate_velocity")
})
