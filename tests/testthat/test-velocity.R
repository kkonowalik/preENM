test_that("a rigid northward translation gives its velocity, due north", {
  r0 <- make_velocity_grid()
  # 5 rows of 10 km = 50 km in 25 years = 2 km per year
  v <- biotic_velocity(c(band(r0, 60), band(r0, 55)), times = c(2000, 2025))
  z <- v$velocity
  expect_equal(z$centroid_km, 50)
  expect_equal(z$centroid_velocity, 2)
  expect_equal(z$bearing, 0)
  expect_equal(z$direction, "north")
  expect_equal(z$north_velocity, 2)
  expect_equal(z$east_velocity, 0)
  expect_equal(z$north_margin_velocity, 2)
  expect_equal(z$south_margin_velocity, 2)
  # analog: 6 of 11 rows stay suitable; the farthest cell is 50 km away
  expect_equal(z$stayed, 6 / 11)
  expect_equal(z$forward_median, 0)
  expect_equal(z$forward_p95, 2)
  expect_equal(z$backward_p95, 2)
})

test_that("a continuous translation gives the same velocity", {
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(blob(r0, 60), blob(r0, 52)), times = c(0, 20))
  z <- v$velocity
  expect_equal(z$weighting, "continuous")
  expect_equal(z$centroid_km, 80)
  expect_equal(z$centroid_velocity, 4)
  expect_equal(z$bearing, 0)
  expect_equal(z$north_margin_velocity, 4)
  expect_equal(z$south_margin_velocity, 4)
  expect_false("forward_median" %in% names(z) && !is.na(z$forward_median))
})

test_that("an eastward translation has bearing 90 and east-west margins", {
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(band(r0, 40, cols = 10:20),
                         band(r0, 40, cols = 13:23)),
                       times = c(0, 10), axis = "east")
  z <- v$velocity
  expect_equal(z$centroid_velocity, 3)
  expect_equal(z$bearing, 90)
  expect_equal(z$direction, "east")
  expect_equal(z$east_margin_velocity, 3)
  expect_equal(z$west_margin_velocity, 3)
})

test_that("a translation in longitude/latitude is measured on the sphere", {
  r0 <- make_velocity_grid(lonlat = TRUE)
  # 10 rows of 0.1 degree = 1 degree of latitude
  v <- biotic_velocity(c(band(r0, 50), band(r0, 40)), times = c(0, 50))
  z <- v$velocity
  one_degree <- 6371.0088 * pi / 180
  expect_equal(z$north_margin_velocity, one_degree / 50, tolerance = 1e-9)
  expect_equal(z$centroid_km, one_degree, tolerance = 0.002)
  expect_lt(abs(z$bearing - 0) %% 360, 0.1)
  expect_true(v$settings$lonlat)
})

test_that("an unchanged raster gives zero velocity and no bearing", {
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(band(r0, 50), band(r0, 50)), times = c(0, 30))
  z <- v$velocity
  expect_equal(z$centroid_velocity, 0)
  expect_true(is.na(z$bearing))
  expect_equal(z$north_margin_velocity, 0)
  expect_equal(z$south_margin_velocity, 0)
  expect_equal(z$stayed, 1)
  expect_equal(z$forward_p95, 0)
  expect_output(print(v), "did not move")
})

test_that("a symmetric expansion: centroid still, margins opposite", {
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(band(r0, 45), band(r0, 40, n = 21)),
                       times = c(0, 10))
  z <- v$velocity
  expect_equal(z$centroid_velocity, 0)
  expect_lt(z$south_margin_velocity, 0)
  expect_gt(z$north_margin_velocity, 0)
  expect_equal(z$north_margin_velocity, -z$south_margin_velocity)
  expect_output(print(v), "expanded about a stable centre")
  # the reverse is a contraction
  w <- biotic_velocity(c(band(r0, 40, n = 21), band(r0, 45)),
                       times = c(0, 10))
  expect_output(print(w), "contracted about a stable centre")
})

test_that("a series gives consecutive velocities and acceleration", {
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(band(r0, 60), band(r0, 55), band(r0, 40)),
                       times = c(2000, 2025, 2050))
  z <- v$velocity
  cons <- z[z$pair == "consecutive", ]
  expect_equal(cons$centroid_velocity, c(2, 6))
  expect_equal(cons$change, c(NA, 4))
  ov <- z[z$pair == "overall", ]
  expect_equal(ov$centroid_velocity, 4)
  expect_equal(c(ov$from, ov$to), c("2000", "2050"))
  expect_output(print(v), "accelerating")
})

test_that("elevational velocity follows a known slope", {
  r0 <- make_velocity_grid()
  # elevation rises 10 m per km northward
  dem <- terra::init(r0, "y") / 100
  v <- biotic_velocity(c(band(r0, 60), band(r0, 55)), times = c(0, 25),
                       elevation = dem)
  z <- v$velocity
  # 50 km north = 500 m up in 25 years
  expect_equal(z$elevation_velocity, 20)
  expect_equal(z$elevation_lower_velocity, 20)
  expect_equal(z$elevation_upper_velocity, 20)
  expect_output(print(v), "Elevation: the weighted mean moved up 20")
})

test_that("thresholds give one binary weighting per rule, plus continuous", {
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(blob(r0, 60), blob(r0, 52)), times = c(0, 20),
                       thresholds = c(low = 0.2, high = 0.6))
  z <- v$velocity
  expect_equal(z$weighting, c("low", "high", "continuous"))
  expect_equal(z$centroid_velocity, c(4, 4, 4))
  expect_false(anyNA(z$forward_median[1:2]))
  expect_true(is.na(z$forward_median[3]))
  expect_output(print(v), "depends on the thresholding")
  w <- biotic_velocity(c(blob(r0, 60), blob(r0, 52)), times = c(0, 20),
                       thresholds = c(low = 0.2), continuous = FALSE)
  expect_equal(w$velocity$weighting, "low")
})

test_that("predictions on 0-100 are rescaled", {
  r0 <- make_velocity_grid()
  expect_message(v <- biotic_velocity(c(blob(r0, 60), blob(r0, 52)) * 100,
                                      times = c(0, 20),
                                      thresholds = c(half = 0.5)),
                 "divided by")
  expect_equal(v$settings$divisor, c(100, 100))
  expect_equal(v$velocity$centroid_velocity[1], 4)
})

test_that("a margin at the edge of the extent is flagged", {
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(band(r0, 5), band(r0, 1)), times = c(0, 10))
  expect_false(v$positions$edge_upper[1])
  expect_true(v$positions$edge_upper[2])
  expect_output(print(v), "reaches the edge of the extent")
})

test_that("an empty period gives NA, and infinite forward velocity", {
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(band(r0, 50), terra::init(r0, 0)), times = c(0, 10))
  z <- v$velocity
  expect_true(is.na(z$centroid_velocity))
  expect_equal(z$forward_median, Inf)
  expect_output(print(v), "cannot be computed")
})

test_that("a sampled grid gives the same answer at its spacing", {
  r0 <- make_velocity_grid()
  # 1500 cells: every second row and column (20 km spacing); a 10-row
  # shift is a whole number of sampled rows
  v <- biotic_velocity(c(band(r0, 60), band(r0, 50)), times = c(0, 50),
                       n_sample = 1500)
  expect_equal(v$settings$spacing_km, 20)
  expect_equal(v$settings$n_cells, 1500)
  expect_equal(v$velocity$centroid_velocity, 2)
})

test_that("bad input is refused", {
  r0 <- make_velocity_grid()
  x <- c(band(r0, 60), band(r0, 55))
  expect_error(biotic_velocity(x[[1]], times = 1), "two layers")
  expect_error(biotic_velocity(x, times = 1:3), "number for each")
  expect_error(biotic_velocity(x, times = c(2, 1)), "increase")
  expect_error(biotic_velocity(x, times = 1:2, margins = c(0.9, 0.1)),
               "margins")
  expect_error(biotic_velocity(x * -1 + 0.5, times = 1:2), "negative")
})

test_that("plots and files", {
  skip_on_cran()
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(band(r0, 60), band(r0, 55, 15), band(r0, 40, 20)),
                       times = c(2000, 2025, 2050))
  expect_s3_class(plot_biotic_velocity(v), "ggplot")
  expect_s3_class(plot_biotic_velocity(v, type = "velocity"), "ggplot")
  expect_s3_class(plot_biotic_velocity(v, type = "track"), "ggplot")
  w <- biotic_velocity(c(blob(r0, 60), blob(r0, 52)), times = c(0, 20),
                       thresholds = c(low = 0.2))
  expect_s3_class(plot_biotic_velocity(w), "ggplot")
  expect_s3_class(plot_biotic_velocity(w, weighting = "low"), "ggplot")
  expect_error(plot_biotic_velocity(w, weighting = "x"), "Unknown")
  f <- tempfile(fileext = ".png")
  plot_biotic_velocity(v, file = f)
  expect_true(file.exists(f))
  out <- write_biotic_velocity(v, tempfile())
  expect_true(all(file.exists(out)))
  expect_equal(nrow(utils::read.csv(out[["velocity"]])), 3)
})

test_that("maps of forward and backward velocity have known values", {
  skip_on_cran()
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(band(r0, 60), band(r0, 55)), times = c(2000, 2025),
                       maps = TRUE)
  m <- v$maps
  expect_equal(names(m), c("forward_2000-2025", "backward_2000-2025"))
  expect_true(terra::compareGeom(m, r0))
  fw <- terra::values(m[[1]])[, 1]
  bw <- terra::values(m[[2]])[, 1]
  # the 11 x 21 cells suitable in 2000: 6 rows stay, 5 rows are 10-50 km
  # from the nearest cell suitable in 2025
  expect_equal(sum(!is.na(fw)), 11 * 21)
  expect_equal(sum(fw == 0, na.rm = TRUE), 6 * 21)
  expect_equal(sort(unique(fw[!is.na(fw)])), c(0, 0.4, 0.8, 1.2, 1.6, 2))
  expect_equal(range(bw, na.rm = TRUE), c(0, 2))
  # the maps agree with the summary
  expect_equal(stats::median(fw, na.rm = TRUE), v$velocity$forward_median)
  expect_output(print(v), "x\\$maps")
  expect_s3_class(plot_biotic_velocity(v, type = "map"), "ggplot")
  expect_s3_class(plot_biotic_velocity(v, type = "map",
                                       layers = "forward_2000-2025"),
                  "ggplot")
  expect_error(plot_biotic_velocity(v, type = "map", layers = "x"),
               "Unknown layer")
  out <- write_biotic_velocity(v, tempfile())
  expect_true(file.exists(out[["maps"]]))
  f <- tempfile(fileext = ".tif")
  w <- biotic_velocity(c(band(r0, 60), band(r0, 55)), times = c(0, 25),
                       maps = TRUE, filename = f)
  expect_true(file.exists(f))
})

test_that("maps on a sampled grid are aligned with the raster", {
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(band(r0, 60), band(r0, 50)), times = c(0, 50),
                       maps = TRUE, n_sample = 1500)
  expect_equal(dim(v$maps)[1:2], c(50, 30))
  expect_equal(as.vector(terra::ext(v$maps)), as.vector(terra::ext(r0)))
  expect_equal(terra::res(v$maps), c(2e4, 2e4))
})

test_that("maps per rule, and none for continuous weighting alone", {
  r0 <- make_velocity_grid()
  x <- c(blob(r0, 60), blob(r0, 52))
  v <- biotic_velocity(x, times = c(0, 20), maps = TRUE,
                       thresholds = c(low = 0.2, high = 0.6))
  expect_equal(names(v$maps), c("forward_0-20_low", "backward_0-20_low",
                                "forward_0-20_high", "backward_0-20_high"))
  expect_message(w <- biotic_velocity(x, times = c(0, 20), maps = TRUE),
                 "need binary maps")
  expect_null(w$maps)
  expect_error(plot_biotic_velocity(w, type = "map"), "No maps")
})

test_that("no suitable cell later gives infinite forward velocity", {
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(band(r0, 50), terra::init(r0, 0)), times = c(0, 10),
                       maps = TRUE)
  fw <- terra::values(v$maps[[1]])[, 1]
  expect_true(all(is.infinite(fw[!is.na(fw)])))
  expect_true(all(is.na(terra::values(v$maps[[2]]))))
})

test_that("an unnamed sequence of thresholds, and the threshold plot", {
  r0 <- make_velocity_grid()
  v <- biotic_velocity(c(blob(r0, 60), blob(r0, 52)), times = c(0, 20),
                       thresholds = c(0.2, 0.5, 0.8))
  expect_equal(names(v$settings$rules), c("0.2", "0.5", "0.8"))
  # a rigid translation moves every threshold's range by the same 4 km/yr
  z <- v$velocity[v$velocity$weighting != "continuous", ]
  expect_equal(z$centroid_velocity, c(4, 4, 4))
  p <- plot_biotic_velocity(v, type = "thresholds")
  expect_s3_class(p, "ggplot")
  expect_equal(sort(unique(p$data$threshold)), c(0.2, 0.5, 0.8))
  b <- biotic_velocity(c(band(r0, 60), band(r0, 55)), times = c(0, 10))
  expect_error(plot_biotic_velocity(b, type = "thresholds"),
               "at least two")
  m <- biotic_velocity(c(band(r0, 60), band(r0, 55)), times = c(0, 10),
                       maps = TRUE)
  expect_s3_class(plot_biotic_velocity(m, type = "map", style = "classes"),
                  "ggplot")
})

test_that("the track leaves out labels that would lie on each other", {
  env <- terra::rast(nrows = 100, ncols = 100, xmin = 0, xmax = 1e6, ymin = 0,
                     ymax = 1e6, crs = "EPSG:32633")
  y <- terra::init(env, "y")
  # one long step, then two of 10 km
  at <- c(2e5, 6e5, 6.1e5, 6.2e5)
  s <- terra::rast(lapply(at, function(k) abs(y - k) < 5e4)) * 1
  v <- biotic_velocity(s, times = c(0, 100, 200, 300))
  p <- plot_biotic_velocity(v, type = "track")
  rows <- vapply(p$layers, function(l)
    if (is.data.frame(l$data)) nrow(l$data) else NA_integer_, 1L)
  expect_equal(unname(rows[3:4]), c(2L, 1L))   # first and last; the long step
  expect_match(p$labels$subtitle, "short steps without a label")
})
