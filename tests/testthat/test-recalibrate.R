recal_data <- function(n = 4000, seed = 1) {
  set.seed(seed)
  p <- runif(n)
  list(p = p, y = rbinom(n, 1, p))
}

test_that("isotonic recalibration recovers a monotone distortion", {
  d <- recal_data()
  q <- d$p^3                              # too low everywhere
  i <- 1:2000
  rc <- recalibrate(d$y[i], q[i], newdata = q[-i])
  # the recalibrated values come back close to the true probabilities
  expect_lt(mean(abs(rc$predictions - d$p[-i])), 0.05)
  expect_gt(mean(abs(q[-i] - d$p[-i])), 0.15)
  expect_lt(rc$after$summary$reliability, rc$before$summary$reliability)
  # Platt fixes the slope and intercept of a logistic distortion
  z <- plogis(2 * qlogis(pmin(pmax(d$p, 1e-4), 1 - 1e-4)) - 1)
  rp <- recalibrate(d$y[i], z[i], newdata = z[-i], method = "platt")
  expect_lt(mean(abs(rp$predictions - d$p[-i])), 0.03)
  expect_equal(rp$mapping$slope, 0.5, tolerance = 0.1)
})

test_that("an already calibrated prediction changes negligibly", {
  d <- recal_data(seed = 2)
  i <- 1:2000
  rc <- recalibrate(d$y[i], d$p[i], newdata = d$p[-i])
  expect_lt(mean(abs(rc$predictions - d$p[-i])), 0.04)
  rp <- recalibrate(d$y[i], d$p[i], newdata = d$p[-i], method = "platt")
  expect_equal(rp$mapping$slope, 1, tolerance = 0.1)
  expect_equal(rp$mapping$intercept, 0, tolerance = 0.1)
  expect_lt(max(abs(rp$predictions - d$p[-i])), 0.05)
})

test_that("discrimination is kept: exactly by Platt, up to ties by isotonic", {
  d <- recal_data(seed = 3)
  q <- d$p^2
  i <- 1:2000
  j <- -i
  rc <- recalibrate(d$y[i], q[i], newdata = q[j])
  a0 <- auc_score(d$y[j], q[j])
  a1 <- auc_score(d$y[j], rc$predictions)
  expect_lt(abs(a1 - a0), 0.01)
  # the isotonic mapping never reverses the order
  o <- order(q[j])
  expect_true(all(diff(rc$predictions[o]) >= -1e-12))
  rp <- recalibrate(d$y[i], q[i], newdata = q[j], method = "platt")
  expect_equal(auc_score(d$y[j], rp$predictions), a0)
  out <- gsub("\\s+", " ", paste(capture.output(print(rc)), collapse = " "))
  expect_match(out, "AUC does not show whether it worked", fixed = TRUE)
  expect_match(out, "optimistic", fixed = TRUE)
})

test_that("fitting and applying on the same records is refused", {
  d <- recal_data(n = 500)
  expect_error(recalibrate(d$y, d$p, newdata = d$p), "same records")
  # with folds, the withheld records are recalibrated out-of-fold
  rc <- recalibrate(d$y, d$p^2, folds = rep(1:5, 100))
  expect_true(rc$settings$cv)
  ins <- recalibrate(d$y, d$p^2)
  expect_false(isTRUE(all.equal(rc$withheld$recalibrated,
                                ins$withheld$recalibrated)))
  # out-of-fold: each fold recalibrated by the mapping of the others
  k <- rep(1:5, 100)
  m1 <- recal_fit(d$y[k != 1], (d$p^2)[k != 1], "isotonic")
  expect_equal(rc$withheld$recalibrated[k == 1],
               recal_apply(m1, (d$p^2)[k == 1]))
  expect_error(recalibrate(d$y, d$p, folds = 1:3), "one value")
  expect_error(recalibrate(rep(1, 10), runif(10)), "presences and zeros")
  expect_error(recalibrate(d$y, d$p, newdata = list(1)), "SpatRaster")
})

test_that("rasters, reapplication, scales and the plot", {
  d <- recal_data(n = 1000, seed = 5)
  sim <- simulate_enm_data(seed = 1)
  rc <- recalibrate(d$y, d$p^2, newdata = sim$models[[1]])
  v0 <- terra::values(sim$models[[1]])[, 1]
  v1 <- terra::values(rc$predictions)[, 1]
  expect_equal(v1, predict(rc, v0))
  expect_equal(terra::values(predict(rc, sim$models[[1]]))[, 1], v1)
  # predictions on 0-100 are brought to 0-1
  expect_message(r100 <- recalibrate(d$y, 100 * d$p^2), "divided by 100")
  expect_equal(r100$mapping$y, rc$mapping$y)
  expect_s3_class(plot_recalibrate(rc), "ggplot")
  f <- tempfile(fileext = ".png")
  plot_recalibrate(rc, file = f)
  expect_true(file.exists(f))
})
