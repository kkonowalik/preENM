st_grid <- function() {
  terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3, ymin = 0, ymax = 3)
}

test_that("a straight series gives its slope, change and r2 of 1", {
  r <- st_grid()
  times <- c(0, 10, 30, 60)                     # unevenly spaced
  # cell values 0.2 + 0.005 * t everywhere
  s <- terra::rast(lapply(times, function(t) terra::init(r, 0.2 + 0.005 * t)))
  tr <- suitability_trend(s, times, per = 10)
  v <- terra::values(tr$raster)
  expect_equal(unique(round(v[, "slope"], 10)), 0.05)       # per 10 units
  expect_equal(unique(round(v[, "change"], 10)), 0.3)       # 0.005 * 60
  expect_equal(unique(round(v[, "difference"], 10)), 0.3)
  expect_equal(unique(round(v[, "r2"], 10)), 1)
  expect_equal(unique(v[, "class"]), 3)                     # gain
  expect_equal(tr$summary$cells, c(0, 0, 9))
  # the same as lm() on one cell
  y <- 0.2 + 0.005 * times + c(0.01, -0.02, 0.015, -0.005)
  s2 <- terra::rast(lapply(seq_along(times), function(i) terra::init(r, y[i])))
  t2 <- suitability_trend(s2, times)
  expect_equal(terra::values(t2$raster)[1, "slope"],
               unname(coef(lm(y ~ times))[2]), ignore_attr = TRUE)
  expect_equal(terra::values(t2$raster)[1, "r2"],
               summary(lm(y ~ times))$r.squared, ignore_attr = TRUE)
})

test_that("a rise and fall has no slope; never-suitable cells are left out", {
  r <- st_grid()
  times <- 1:5
  y <- c(0.2, 0.5, 0.8, 0.5, 0.2)                       # symmetric
  s <- terra::rast(lapply(times, function(i) {
    v <- rep(y[i], 9)
    v[1] <- 0.1                                         # never above 0.3
    terra::setValues(r, v)
  }))
  tr <- suitability_trend(s, times, threshold = 0.3)
  v <- terra::values(tr$raster)
  expect_equal(round(v[2, "slope"], 12), 0, ignore_attr = TRUE)
  expect_equal(round(v[2, "r2"], 12), 0, ignore_attr = TRUE)
  expect_equal(v[2, "class"], 2, ignore_attr = TRUE)    # little change
  expect_true(is.na(v[1, "class"]))
  expect_equal(sum(tr$summary$cells), 8)
  expect_equal(tr$suitable$suitable_cells, c(0, 8, 8, 8, 0))
  expect_output(print(tr), "changed little in 100%")
})

test_that("rescaling, plots, files and errors", {
  skip_on_cran()
  r <- st_grid()
  times <- c(0, 1, 2)
  s <- terra::rast(lapply(times, function(t) terra::init(r, 200 + 300 * t)))
  tr <- suppressMessages(suitability_trend(s, times))
  expect_equal(tr$settings$divisor, 1000)
  expect_equal(unique(round(terra::values(tr$raster)[, "change"], 10)), 0.6)
  for (l in c("change", "slope", "difference", "r2", "class")) {
    expect_s3_class(plot_suitability_trend(tr, l), "ggplot")
  }
  f <- write_suitability_trend(tr, tempfile(fileext = ".tif"))
  expect_equal(names(terra::rast(f)), names(tr$raster))
  expect_error(suitability_trend(s, 1:2), "a number for each")
  expect_error(suitability_trend(s, c(2, 1, 0)), "increase")
  expect_error(suitability_trend(s[[1]], 1), "at least two")
})

test_that("shares of gain and loss are shares of the area", {
  r <- terra::rast(nrows = 80, ncols = 10, xmin = 0, xmax = 10, ymin = 0,
                   ymax = 80, crs = "EPSG:4326")
  north <- terra::init(r, "y") > 60
  x <- c(north * 0, north * 1)
  tr <- suitability_trend(x, c(0, 1))
  s <- tr$summary
  expect_equal(s$cells[3], 200)
  expect_equal(s$share[3], 1 - sin(pi / 3) / sin(80 * pi / 180),
               tolerance = 0.01)
  expect_equal(sum(s$share), 1)
})

test_that("maps with empty columns are drawn in place and without a warning", {
  r <- terra::rast(nrows = 6, ncols = 10, xmin = 0, xmax = 10, ymin = 40,
                   ymax = 46, crs = "EPSG:4326", vals = 0.2)
  x <- terra::init(r, "x")
  r <- terra::mask(r, x > 3 & x < 6, maskvalues = 1)        # columns 4 to 6
  tr <- suitability_trend(c(r, r + 0.2, r + 0.4), times = c(1, 2, 3))
  p <- plot_suitability_trend(tr, "change")
  expect_no_warning(b <- ggplot2::ggplot_build(p))
  d <- ggplot2::layer_data(p, length(p$layers))
  expect_equal(sort(unique(round(d$x, 6))), c(1:3, 7:10) - 0.5)
  expect_equal(unique(round(d$xmax - d$xmin, 6)), 1)
  g <- ggplot2::layer_grob(p, length(p$layers))[[1]]
  expect_equal(colSums(!is.na(as.matrix(g$raster))), c(6, 6, 6, 0, 0, 0, 6, 6, 6, 6))
})
