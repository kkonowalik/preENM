test_that("to_biomod2 builds the response, pseudo-absence and CV tables", {
  env <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 40,
                     ymax = 50, crs = "EPSG:4326", vals = 1)
  env <- c(env, terra::init(env, "x"))
  names(env) <- c("a", "b")
  pres <- data.frame(lon = c(1.5, 2.5, 3.5), lat = c(41.5, 42.5, 43.5))
  abs <- data.frame(lon = 9.5, lat = 49.5)
  bg <- data.frame(set = c(1, 1, 2, 2), lon = c(5.5, 6.5, 7.5, 8.5),
                   lat = c(45.5, 46.5, 47.5, 48.5))
  b2 <- to_biomod2(pres, env, background = bg, absence = abs,
                   folds = c(1, 2, 1, 2, 1, 2, 1, 2), resp_name = "sp")
  expect_s3_class(b2, "biomod2_input")
  f <- b2$formating
  # presences 1, absences 0, background NA, in this order
  expect_equal(f$resp.var, c(1, 1, 1, 0, NA, NA, NA, NA))
  expect_equal(unname(f$resp.xy[1, ]), c(1.5, 41.5))
  expect_equal(f$PA.strategy, "user.defined")
  # each pseudo-absence set: all records plus its own background points
  expect_equal(names(f$PA.user.table), c("PA1", "PA2"))
  expect_equal(f$PA.user.table$PA1, c(TRUE, TRUE, TRUE, TRUE,
                                      TRUE, TRUE, FALSE, FALSE))
  expect_equal(f$PA.user.table$PA2, c(TRUE, TRUE, TRUE, TRUE,
                                      FALSE, FALSE, TRUE, TRUE))
  # one run per fold and set; TRUE = calibration (not in the test fold)
  cv <- b2$modeling$CV.user.table
  expect_equal(names(cv), c("_PA1_RUN1", "_PA1_RUN2", "_PA2_RUN1",
                            "_PA2_RUN2"))
  expect_equal(cv[["_PA1_RUN1"]], c(FALSE, TRUE, FALSE, TRUE,
                                    FALSE, TRUE, FALSE, TRUE))
  expect_equal(b2$modeling$CV.strategy, "user.defined")
  expect_output(print(b2), "IN SHORT")
  # without background: no pseudo-absences, allData runs
  b3 <- to_biomod2(pres, env, absence = abs, folds = c(1, 1, 2, 2))
  expect_null(b3$formating$PA.strategy)
  expect_equal(names(b3$modeling$CV.user.table),
               c("_allData_RUN1", "_allData_RUN2"))
  # a folds function receives the points table
  b4 <- to_biomod2(pres, env, absence = abs,
                   folds = function(p) rep(1:2, length.out = nrow(p)))
  expect_equal(b4$summary$folds, 2)
  expect_error(to_biomod2(pres, env, folds = c(1, 2)), "one fold per point")
})

test_that("biomod2 accepts the arguments", {
  skip_on_cran()
  skip_if_not_installed("biomod2")
  skip_if_not_installed("R.utils") # biomod2 needs it to format the data
  sim <- simulate_enm_data(seed = 1, n_presence = 60)
  bg <- sample_background(sim$env, n = 200, n_sets = 2, seed = 1)
  b2 <- to_biomod2(sim$presence, sim$env, background = bg,
                   folds = function(p) rep(1:3, length.out = nrow(p)),
                   dir_name = tempdir())
  dat <- suppressMessages(suppressWarnings(utils::capture.output(
    d <- do.call(biomod2::BIOMOD_FormatingData, b2$formating))))
  expect_true(methods::is(d, "BIOMOD.formated.data"))
  cv <- utils::capture.output(cl <- biomod2::bm_CrossValidation(
    d, strategy = "user.defined", user.table = b2$modeling$CV.user.table))
  expect_equal(ncol(cl), 6)
})
