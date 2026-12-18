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

test_that("record_weights gives a cluster the weight of one record", {
  # four records within 1 km and one isolated record 100 km away
  pts <- data.frame(x = c(0, 500, 0, 500, 1e5), y = c(0, 0, 500, 500, 0))
  rw <- record_weights(pts, dist_km = 5, coords = c("x", "y"),
                       points_crs = "EPSG:3035")
  expect_s3_class(rw, "record_weights")
  expect_equal(rw$data$density, c(4, 4, 4, 4, 1))
  # raw weights 1/4 each and 1, scaled to mean 1
  raw <- c(rep(0.25, 4), 1)
  expect_equal(rw$data$weight, raw / mean(raw))
  # the cluster together weighs as much as the isolated record
  expect_equal(sum(rw$data$weight[1:4]), rw$data$weight[5])
  expect_equal(rw$summary$sum_inverse_density, 2)
  expect_equal(rw$summary$effective_n, sum(raw)^2 / sum(raw^2))
  expect_output(print(rw), "thinning would keep about 2")
  g <- record_weights(pts, dist_km = 5, kernel = "gaussian",
                      coords = c("x", "y"), points_crs = "EPSG:3035")
  expect_lt(g$data$weight[1], g$data$weight[5])
  expect_error(record_weights(pts, 0, coords = c("x", "y")), "positive")
})

test_that("a CSV path gives the same result as its table", {
  sim <- simulate_enm_data(seed = 1, n_presence = 80)
  d <- cbind(id = seq_len(80), sim$presence)
  f <- tempfile(fileext = ".csv")
  utils::write.csv(d, f, row.names = FALSE)
  a <- thin_distance(d, 30, n_rep = 2)
  b <- thin_distance(f, 30, n_rep = 2)
  expect_equal(b$data, a$data)
  expect_equal(record_weights(f, 30)$data, record_weights(d, 30)$data)
})
