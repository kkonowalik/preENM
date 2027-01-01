# a region in which presence is decided by `a` alone; `b` is noise
um_env <- function() {
  r <- terra::rast(nrows = 40, ncols = 40, xmin = 10, xmax = 14, ymin = 48,
                   ymax = 52, crs = "EPSG:4326")
  set.seed(1)
  e <- c(terra::init(r, "x"), terra::setValues(r, stats::runif(1600)))
  names(e) <- c("a", "b")
  e
}
um_glm <- function(train, new) {
  m <- suppressWarnings(stats::glm(obs ~ a, stats::binomial, train))
  stats::predict(m, new, type = "response")
}

test_that("training_data joins presences, background and predictors", {
  e <- um_env()
  p <- data.frame(decimalLongitude = c("13.05", "13.55", "20"),
                  decimalLatitude = c("50.05", "50.05", "50"))
  b <- data.frame(lon = c(10.05, 11.05), lat = c(49.05, 49.05))
  expect_message(d <- training_data(p, b, e), "1 presence")
  expect_equal(names(d), c("lon", "lat", "obs", "a", "b"))
  expect_equal(d$obs, c(1, 1, 0, 0))
  expect_equal(d$lon, c(13.05, 13.55, 10.05, 11.05))
  expect_equal(d$a, c(13.05, 13.55, 10.05, 11.05), tolerance = 1e-6)
  # coordinates come back as longitude and latitude for a projected stack
  ep <- terra::project(e, "EPSG:32633")
  dp <- suppressMessages(training_data(p[1:2, ], b, ep))
  expect_equal(dp$lon, c(13.05, 13.55, 10.05, 11.05), tolerance = 1e-6)
  expect_error(training_data(p[3, ], b, e), "No presence")
  expect_error(training_data(p, b, "x"), "env")
})

test_that("cross_validate predicts each record once, from the other folds", {
  d <- data.frame(lon = 1:8, lat = 1, obs = rep(0:1, 4), a = 1:8)
  k <- rep(1:2, each = 4)
  # a "model" that returns the mean of the training records
  mean_a <- function(train, new) rep(mean(train$a), nrow(new))
  cv <- cross_validate(d, k, list(M = mean_a, N = function(train, new) new$a))
  expect_equal(nrow(cv), 16)
  m <- cv[cv$model == "M", ]
  expect_equal(unique(m$pred[m$fold == 1]), mean(5:8))
  expect_equal(unique(m$pred[m$fold == 2]), mean(1:4))
  expect_equal(cv$pred[cv$model == "N"], cv$a[cv$model == "N"])
  # points without a fold are used neither for training nor for testing
  k2 <- c(NA, k[-1])
  m2 <- cross_validate(d, k2, mean_a)
  expect_equal(nrow(m2), 7)
  expect_equal(unique(m2$pred[m2$fold == 2]), mean(2:4))
  # the models see only obs and the chosen variables
  seen <- NULL
  invisible(cross_validate(cbind(d, z = 1), k, function(train, new) {
    seen <<- list(names(train), names(new))
    new$a
  }, vars = "a"))
  expect_equal(seen, list(c("obs", "a"), "a"))
})

test_that("cross_validate feeds evaluate_cv, and a good model is found", {
  e <- um_env()
  set.seed(2)
  xy <- data.frame(lon = stats::runif(600, 10, 14),
                   lat = stats::runif(600, 48, 52))
  pr <- xy[xy$lon > 12, ]
  ab <- xy[xy$lon <= 12, ]
  d <- suppressMessages(training_data(pr, ab, e))
  k <- rep_len(1:5, nrow(d))
  noise <- function(train, new) new$b
  cv <- cross_validate(d, k, list(good = um_glm, noise = noise))
  ev <- evaluate_cv(cv)
  expect_gt(ev$AUC[ev$model == "good"], 0.99)
  expect_lt(abs(ev$AUC[ev$model == "noise"] - 0.5), 0.1)
})

test_that("random models are repeatable and leave the session's seed alone", {
  d <- data.frame(obs = rep(0:1, 10), a = 1:20)
  k <- rep_len(1:4, 20)
  rnd <- function(train, new) stats::runif(nrow(new))
  set.seed(5)
  a <- cross_validate(d, k, rnd)
  u <- stats::runif(1)
  b <- cross_validate(d, k, rnd)
  expect_equal(a$pred, b$pred)
  set.seed(5)
  expect_equal(u, stats::runif(1))
})

test_that("wrong models are named in the error", {
  d <- data.frame(obs = rep(0:1, 10), a = 1:20)
  k <- rep_len(1:4, 20)
  expect_error(cross_validate(d, k, list(short = function(train, new) 1)),
               "short.*one value per row")
  expect_error(cross_validate(d, k, list(bad = function(train, new)
    stop("no luck"))), "bad.*fold 1.*no luck")
  expect_error(cross_validate(d, k, list(txt = function(train, new)
    rep("a", nrow(new)))), "txt.*numbers")
  expect_error(cross_validate(d, k, list(one = function(x) x)), "train, new")
  expect_error(cross_validate(d, 1:3, um_glm), "folds")
  expect_error(cross_validate(d, k, list(um_glm, um_glm)), "name")
  expect_error(cross_validate(d[1], k, um_glm), "predictor")
  expect_error(cross_validate(d["a"], k, um_glm), "obs")
})

test_that("predict_maps maps each model, for one or several climates", {
  e <- um_env()
  e[1:5] <- NA
  d <- data.frame(lon = 1, lat = 1, obs = rep(0:1, 20),
                  a = seq(10, 14, length.out = 40), b = 0.5)
  value <- function(train, new) new$a
  m <- predict_maps(d, e, list(A = value, B = function(train, new) new$b))
  expect_equal(names(m), c("A", "B"))
  expect_equal(terra::values(m$A, mat = FALSE),
               terra::values(e$a, mat = FALSE))
  expect_true(all(is.na(m$A[1:5])))
  # several climates: the model is fitted once, each map has its climate
  n <- 0
  count <- function(train, new) {
    n <<- n + 1
    new$a
  }
  warm <- e
  warm$a <- e$a + 2
  l <- predict_maps(d, list(now = e, later = warm), list(A = count),
                    vars = "a")
  expect_equal(n, 1)
  expect_equal(names(l), c("now", "later"))
  expect_equal(terra::values(l$later$A - l$now$A, mat = FALSE)[6:20],
               rep(2, 15), tolerance = 1e-6)
  expect_error(predict_maps(d, e["a"], list(A = value)), "b")
})

test_that("permutation_importance finds the only variable that matters", {
  set.seed(3)
  d <- data.frame(obs = rep(0:1, 100), a = stats::rnorm(200),
                  b = stats::rnorm(200))
  f <- function(train, new) new$a
  im <- permutation_importance(d, rep_len(1:4, 200), list(F = f))
  expect_equal(nrow(im), 8)
  expect_equal(im$importance[im$variable == "b"], rep(0, 4))
  expect_true(all(im$importance[im$variable == "a"] > 0.6))
  s <- importance_stability(im)
  expect_s3_class(s, "importance_stability")
})

test_that("background points with the conditions of a record are reported", {
  # 4 cells, each with a record and a background point
  d <- data.frame(obs = rep(1:0, each = 4), a = rep(1:4, 2))
  apart <- c(1, 1, 2, 2, 2, 2, 1, 1)
  together <- c(1, 1, 2, 2, 1, 1, 2, 2)
  expect_equal(twin_share(d, apart, "a"), 1)
  expect_equal(twin_share(d, together, "a"), 0)
  expect_equal(twin_share(d, c(1, 1, 2, 2, 2, 1, 2, 2), "a"), 0.25)
  # a point without a fold is not counted
  expect_equal(twin_share(d, c(1, 1, 2, 2, NA, 2, 2, 2), "a"), 1 / 3)
  f <- function(train, new) new$a
  expect_message(cross_validate(d, apart, f), "100% of the background points")
  expect_no_message(cross_validate(d, together, f))
})
