
test_that("the old name crs still works, with a deprecation warning", {
  sim <- simulate_enm_data(seed = 1, n_presence = 60)
  expect_warning(f <- spatial_folds(sim$presence, k = 2, block_size = 100,
                                    crs = "EPSG:4326", seed = 1),
                 "deprecated in spatial_folds\\(\\)")
  f2 <- spatial_folds(sim$presence, k = 2, block_size = 100,
                      points_crs = "EPSG:4326", seed = 1)
  expect_identical(f, f2)
})

test_that("extract_predictions says which class of points is missing", {
  sim <- simulate_enm_data(seed = 1, n_presence = 60)
  expect_error(extract_predictions(sim$models, sim$presence,
                                   sim$presence[0, ]),
               "No absence or background points")
  expect_error(extract_predictions(sim$models, sim$presence[0, ],
                                   sim$absence), "No presence points")
})

# Reading points: 5 points, the 2nd and 4th without coordinates
pts5 <- function() {
  data.frame(id = letters[1:5], lon = c("10,5", NA, "12.5", "13", "14,25"),
             lat = c("50", "51", "52,5", "", "54"), v = c(1, 2, 3, 4, 5))
}
xy5 <- cbind(x = c(10.5, 12.5, 14.25), y = c(50, 52.5, 54))

test_that("read_points keeps points, rows and indices together", {
  expect_message(rp <- read_points(pts5()), "2 of 5 points have no coord")
  expect_equal(terra::crds(rp$points), xy5, ignore_attr = TRUE)
  expect_identical(rp$kept, c(1L, 3L, 5L))
  expect_identical(rp$data$id, c("a", "c", "e"))
  expect_equal(rp$n, 5)
  # factors are read by their labels, not their codes
  d <- pts5()
  d$lon <- factor(d$lon)
  expect_equal(terra::crds(suppressMessages(as_points(d))), xy5,
               ignore_attr = TRUE)
  expect_silent(read_points(pts5()[c(1, 3, 5), ]))
})

test_that("read_points reads a semicolon CSV and sf with empty points", {
  f <- tempfile(fileext = ".csv")
  utils::write.table(pts5(), f, sep = ";", row.names = FALSE, quote = FALSE,
                     na = "")
  rp <- suppressMessages(read_points(f))
  expect_equal(terra::crds(rp$points), xy5, ignore_attr = TRUE)
  expect_equal(rp$data$v, c(1, 3, 5))
  s <- sf::st_sf(id = 1:3, geometry = sf::st_sfc(
    sf::st_point(c(10, 50)), sf::st_point(), sf::st_point(c(12, 52)),
    crs = 4326))
  expect_message(rs <- read_points(s), "1 of 3")
  expect_equal(rs$kept, c(1, 3))
  expect_equal(rs$data$id, c(1, 3))
  expect_equal(terra::crds(rs$points), cbind(c(10, 12), c(50, 52)),
               ignore_attr = TRUE)
})

test_that("values given per row or per kept point end at the right point", {
  rp <- suppressMessages(read_points(pts5()))
  expect_equal(per_point(1:5, rp, "x"), c(1, 3, 5))
  expect_equal(per_point(7:9, rp, "x"), 7:9)
  expect_error(per_point(1:4, rp, "x"), "`x` must have one value per point")
  expect_equal(per_row(7:9, rp), c(7, NA, 8, NA, 9))
})

test_that("presences and absences may be in different CRSs", {
  sim <- simulate_enm_data(seed = 1)
  m <- sim$models[[1:2]]
  right <- extract_predictions(m, sim$presence, sim$absence)
  to <- function(d) sf::st_transform(sf::st_as_sf(
    d, coords = c("lon", "lat"), crs = 4326), 3035)
  expect_equal(extract_predictions(m, to(sim$presence), sim$absence), right,
               ignore_attr = TRUE)
  expect_equal(extract_predictions(m, sim$presence, to(sim$absence)), right,
               ignore_attr = TRUE)
})

test_that("extract_predictions counts points without coordinates", {
  sim <- simulate_enm_data(seed = 1)
  p <- sim$presence
  p$lon[1:20] <- NA
  expect_message(x <- extract_predictions(sim$models[[1:2]], p, sim$absence),
                 paste("20 of", nrow(p), "points have no coordinates"))
  expect_equal(attr(x, "n_no_coords"), 20)
  expect_equal(sum(x$obs), nrow(p) - 20)
})

test_that("points without any attribute are read as rows without columns", {
  v <- terra::vect(cbind(10:14, 50), crs = "EPSG:4326")
  rp <- read_points(v)
  expect_equal(nrow(rp$data), 5)
  expect_equal(nrow(read_points(sf::st_geometry(sf::st_as_sf(v)))$data), 5)
  # about 72 km apart: thinning to 100 km keeps every second one
  th <- thin_distance(v, 100, n_rep = 20, seed = 1)
  expect_equal(max(th$summary$kept), 3)
  expect_equal(nrow(kept(th)), 3)
  e <- terra::rast(xmin = 9, xmax = 15, ymin = 48, ymax = 52, res = 0.5,
                   vals = seq_len(96), names = "a")
  expect_equal(nrow(suppressMessages(thin_by_cell(v, e))), 5)
})
