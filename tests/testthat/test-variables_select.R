
test_that("a variable constant in one data set does not hide its other pairs", {
  set.seed(1)
  r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 4, ymin = 0,
                   ymax = 4, crs = "EPSG:4326")
  f <- function(v, n) {
    x <- terra::setValues(r, v)
    names(x) <- n
    x
  }
  a <- stats::rnorm(1600)
  b <- stats::rnorm(1600)
  # a and b are independent now, almost the same in the past, where there is
  # no snow anywhere
  now <- c(f(a, "a"), f(b, "b"), f(stats::rnorm(1600), "snow"))
  past <- c(f(a, "a"), f(a + stats::rnorm(1600, sd = 0.05), "b"),
            f(0, "snow"))
  es <- sample_environment(list(now = now, past = past), n = 1600, seed = 1,
                           verbose = FALSE)
  expect_message(vs <- suppressWarnings(select_variables(es, sizes = 2)),
                 "snow")
  p <- vs$pairs[vs$pairs$var1 == "a" & vs$pairs$var2 == "b", ]
  expect_gt(p$max_abs, 0.9)
  expect_false(p$compatible)
  expect_match(p$driver, "past")
  # a pair with the constant variable is judged where it varies
  q <- vs$pairs[vs$pairs$var2 == "snow", ]
  expect_true(all(q$compatible))
  # constant everywhere: named in the error
  flat <- c(f(a, "a"), f(b, "b"), f(1, "snow"))
  e2 <- sample_environment(list(now = flat), n = 1600, seed = 1,
                           verbose = FALSE)
  expect_error(select_variables(e2, sizes = 2), "snow")
})
