test_that("thin_distance keeps no two records closer than the distance", {
  sim <- simulate_enm_data(seed = 1, n_presence = 150)
  th <- thin_distance(sim$presence, dist_km = 25, n_rep = 5)
  expect_s3_class(th, "distance_thinning")
  k <- th$data[th$data$kept, ]
  X <- km_space(k$lon, k$lat)
  d <- stats::dist(X)
  expect_gte(min(d), 25)
  expect_equal(nrow(th$summary), 5)
  expect_equal(sum(th$data$kept), max(th$summary$kept))
  expect_output(print(th), "IN SHORT")
})

test_that("thin_distance removes the most crowded record first", {
  # a star: one centre with four neighbours 10 km away, which are 14 km
  # from each other; at 12 km removing the centre keeps four records,
  # removing in random order could keep only the centre
  pts <- data.frame(x = c(0, 10, -10, 0, 0) * 1000,
                    y = c(0, 0, 0, 10, -10) * 1000)
  th <- thin_distance(pts, dist_km = 12, n_rep = 3, coords = c("x", "y"),
                      points_crs = "EPSG:3035")
  expect_equal(which(th$data$kept), 2:5)
  # records farther apart than the distance are all kept
  far <- thin_distance(pts, dist_km = 5, coords = c("x", "y"),
                       points_crs = "EPSG:3035")
  expect_true(all(far$data$kept))
  expect_output(print(far), "nothing was removed")
})

test_that("thin_distance checks the distance and drops rows without coordinates", {
  pts <- data.frame(x = c(0, 1000, NA), y = c(0, 0, 5))
  th <- thin_distance(pts, 5, coords = c("x", "y"), points_crs = "EPSG:3035")
  expect_equal(nrow(th$data), 2)
  expect_error(thin_distance(pts, -1, coords = c("x", "y")), "positive")
})
