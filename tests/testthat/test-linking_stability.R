grid_pts <- function(step_km, gap_km = 400, nx = 8, ny = 8) {
  a <- expand.grid(x = (0:(nx - 1)) * step_km, y = (0:(ny - 1)) * step_km)
  b <- a
  b$x <- b$x + max(a$x) + gap_km
  p <- rbind(a, b) * 1000 + 4e6
  data.frame(x = p$x, y = p$y)
}

test_that("a regular range gives the same L at every setting", {
  skip_on_cran()
  p <- grid_pts(30)
  st <- linking_stability(p, thin_km = c(5, 10, 20),
                          link_search = list(c(20, 600), c(25, 700),
                                             c(28, 800)),
                          n_rep = 5, crs = "EPSG:3035",
                          points_crs = "EPSG:3035")
  expect_equal(st$base_L, 30, tolerance = 1e-6)
  expect_true(all(abs(st$settings$L - 30) < 1e-6))
  expect_equal(l_grade((st$settings$L - 30) / 30), "stable")
  expect_true(all(st$subsamples$L >= 30 - 1e-6, na.rm = TRUE))
  expect_equal(nrow(st$subsamples), 10)
  expect_output(print(st), "stable")
})

test_that("an L that follows the thinning grain is flagged", {
  skip_on_cran()
  p <- grid_pts(8, gap_km = 300, nx = 12, ny = 12)
  st <- linking_stability(p, thin_km = c(5, 20, 40),
                          link_search = list(c(5, 500)), n_rep = 3,
                          crs = "EPSG:3035", points_crs = "EPSG:3035")
  expect_gt(max(st$settings$L) / min(st$settings$L), 2)
  expect_output(print(st), "unstable")
  # a search range without links gives no L, and says so
  st2 <- linking_stability(p, thin_km = 5,
                           link_search = list(c(5, 500), c(1000, 2000)),
                           base = list(thin_km = 5, link_search = c(5, 500)),
                           n_rep = 2, crs = "EPSG:3035",
                           points_crs = "EPSG:3035")
  expect_true(is.na(st2$settings$L[2]))
  expect_output(print(st2), "No L at")
  expect_s3_class(plot_linking_stability(st), "ggplot")
  f <- tempfile(fileext = ".png")
  plot_linking_stability(st, file = f)
  expect_true(file.exists(f))
  expect_error(linking_stability(p, drop = 1), "between 0 and 1")
})
