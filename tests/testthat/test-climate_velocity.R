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
  skip_on_cran()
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
  skip_on_cran()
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

test_that("bin sensitivity: coarse bins keep cells in place, fine bins give the known speed", {
  r0 <- make_velocity_grid()
  now <- gradient(r0)
  # 0-9.9 today, 1-10.9 later: a bin of 25 units holds every value
  s <- climate_velocity_sensitivity(now, now + 1, interval = 50,
                                    width = c(25, 0.1))
  t <- s$table
  fw <- t[t$direction == "forward", ]
  expect_equal(fw$share_zero[fw$width == 25], 1)
  # bins of 0.1 match exactly: 2 km per year, as climate_velocity()
  expect_equal(fw$p50[fw$width == 0.1], 2)
  cv <- climate_velocity(now, now + 1, interval = 50, width = 0.1)
  expect_equal(fw$p50[fw$width == 0.1],
               cv$summary$p50[cv$summary$direction == "forward"])
  expect_output(print(s), "A preENM sensitivity analysis")
  expect_output(print(s), "keeps its bin")
  b <- climate_velocity_sensitivity(now, now + 1, interval = 50,
                                    bins = c(2, 5, 20))
  expect_equal(sort(unique(round(b$table$bins))), c(2, 5, 20))
  # finer bins never lower the median here
  bf <- b$table[b$table$direction == "forward", ]
  expect_true(all(diff(bf$p50[order(bf$bins)]) >= 0))
  expect_s3_class(plot_climate_velocity_sensitivity(b), "ggplot")
  f <- tempfile(fileext = ".png")
  plot_climate_velocity_sensitivity(b, file = f)
  expect_true(file.exists(f))
  expect_error(climate_velocity_sensitivity(now, now, 10, bins = 0), "bins")
  expect_error(plot_climate_velocity_sensitivity(list()), "sensitivity")
})

test_that("map styles: continuous with zero and no-analogue cells apart, or classes", {
  r0 <- make_velocity_grid()
  now <- gradient(r0)
  cv <- climate_velocity(now, now + 1, interval = 50, width = 0.1)
  p <- plot_climate_velocity(cv)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$caption, "Black: no analogue in the extent")
  # every sign of the legend exists in the fonts of a PDF
  f <- tempfile(fileext = ".pdf")
  expect_no_warning(plot_climate_velocity(cv, file = f))
  pc <- plot_climate_velocity(cv, style = "classes")
  expect_s3_class(pc, "ggplot")
  same <- climate_velocity(now, now, interval = 50, width = 0.1)
  expect_match(plot_climate_velocity(same)$labels$caption, "Light grey")
})

test_that("headings and subtitle of narrow maps are wrapped to fit", {
  tall <- terra::rast(nrows = 60, ncols = 30, xmin = 0, xmax = 3e5, ymin = 0,
                      ymax = 6e5, crs = "EPSG:32633")
  a <- terra::init(tall, "y") / 1e5
  names(a) <- "t"
  p <- plot_climate_velocity(climate_velocity(a, a + 0.5, interval = 100))
  longest <- function(x) max(nchar(strsplit(x, "\n")[[1]]))
  lab <- p$facet$params$labeller(data.frame(layer = levels(p$data$layer)))
  expect_lte(max(vapply(unlist(lab), longest, 1)), 24)
  expect_lte(longest(p$labels$subtitle), 60)
})
