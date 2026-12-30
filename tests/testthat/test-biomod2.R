test_that("to_biomod2 builds the response, pseudo-absence and CV tables", {
  env <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 40,
                     ymax = 50, crs = "EPSG:4326", vals = 1)
  env <- c(env, terra::init(env, "x"))
  names(env) <- c("a", "b")
  pres <- data.frame(lon = c(1.5, 2.5, 3.5), lat = c(41.5, 42.5, 43.5))
  abs <- data.frame(lon = 9.5, lat = 49.5)
  bg <- data.frame(set = c(1, 1, 2, 2), lon = c(5.5, 6.5, 7.5, 8.5),
                   lat = c(45.5, 46.5, 47.5, 48.5))
  b2 <- to_biomod2(rbind(pres, abs), env, background = bg,
                   folds = c(1, 2, 1, 2, 1, 2, 1, 2), resp_name = "sp")
  expect_s3_class(b2, "biomod2_input")
  f <- b2$formating
  # presences 1, background NA, in this order
  expect_equal(f$resp.var, c(1, 1, 1, 1, NA, NA, NA, NA))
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
  expect_equal(b3$formating$resp.var, c(1, 1, 1, 0))
  expect_equal(names(b3$modeling$CV.user.table),
               c("_allData_RUN1", "_allData_RUN2"))
  # a folds function receives the points table
  b4 <- to_biomod2(pres, env, absence = abs,
                   folds = function(p) rep(1:2, length.out = nrow(p)))
  expect_equal(b4$summary$folds, 2)
  expect_error(to_biomod2(pres, env, folds = c(1, 2)), "one fold per point")
  # biomod2 refuses true absences beside pseudo-absences
  expect_error(to_biomod2(pres, env, background = bg, absence = abs),
               "either .*absence.* or .*background")
})

# a design of 4 presences and 2 background sets of 2 points
b2_design <- function(...) {
  env <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 40,
                     ymax = 50, crs = "EPSG:4326", vals = 1)
  env <- c(env, terra::init(env, "x"))
  names(env) <- c("a", "b")
  to_biomod2(data.frame(lon = c(1.5, 2.5, 3.5, 9.5),
                        lat = c(41.5, 42.5, 43.5, 49.5)), env,
             background = data.frame(set = c(1, 1, 2, 2),
                                     lon = c(5.5, 6.5, 7.5, 8.5),
                                     lat = c(45.5, 46.5, 47.5, 48.5)),
             folds = c(1, 2, 1, 2, 1, 2, 1, 2), ...)
}

test_that("full models get their own column of the CV table on request", {
  cv <- b2_design(full_models = TRUE)$modeling$CV.user.table
  expect_equal(names(cv), c("_PA1_RUN1", "_PA1_RUN2", "_PA1_allRun",
                            "_PA2_RUN1", "_PA2_RUN2", "_PA2_allRun"))
  expect_true(all(cv[["_PA1_allRun"]]))
  expect_false(any(grepl("allRun", names(b2_design()$modeling$CV.user.table))))
})

test_that("biomod2_cv finds the held-out points and their coordinates", {
  b2 <- b2_design()
  # as get_predictions() of the fitted models: `points` counts the rows of
  # each pseudo-absence set, here 6; the prediction names set, run and point
  g <- expand.grid(points = 1:6, run = c("RUN1", "RUN2", "allRun"),
                   PA = c("PA1", "PA2"), stringsAsFactors = FALSE)
  g$algo <- "GLM"
  g$full.name <- paste("sp", g$PA, g$run, g$algo, sep = "_")
  g$pred <- 100 * match(g$PA, c("PA1", "PA2")) + g$points
  d <- biomod2_cv(g, b2)
  # full models have no held-out points; 6 points x 2 sets, each held out once
  expect_equal(nrow(d), 12)
  expect_setequal(d$fold, 1:2)
  # set 2: rows 1-4 (records) and 7-8 (its background) of the points
  s2 <- d[d$set == "PA2", ]
  s2 <- s2[order(s2$pred), ]
  expect_equal(s2$pred, 201:206)
  expect_equal(s2$x, c(1.5, 2.5, 3.5, 9.5, 7.5, 8.5))
  expect_equal(s2$fold, c(1, 2, 1, 2, 1, 2))
  expect_equal(s2$obs, c(1, 1, 1, 1, 0, 0))
  expect_equal(unique(d$model), "GLM")
  # wrong input
  expect_error(biomod2_cv(g[1:3], b2), "full.name|algo")
  expect_error(biomod2_cv(transform(g, points = points + 50), b2),
               "do not belong")
  expect_error(biomod2_cv(g, "x"), "to_biomod2")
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

# fits GLMs with biomod2 on a design and compares what comes back
expect_biomod2_agrees <- function(b2, env, n_full) {
  # BIOMOD_Modeling() finds its tables only when biomod2 is attached
  if (!"package:biomod2" %in% search()) {
    suppressPackageStartupMessages(library(biomod2))
    on.exit(detach("package:biomod2"))
  }
  id <- basename(tempfile("run"))
  utils::capture.output(suppressMessages(suppressWarnings({
    d <- do.call(biomod2::BIOMOD_FormatingData, b2$formating)
    mod <- do.call(biomod2::BIOMOD_Modeling,
                   c(list(bm.format = d, modeling.id = id, models = "GLM",
                          CV.do.full.models = TRUE, seed.val = 1,
                          metric.eval = c("TSS", "AUCroc")),
                     b2$modeling))
    prj <- biomod2::BIOMOD_Projection(bm.mod = mod, proj.name = id,
                                      new.env = env, models.chosen = "all")
  })))
  r <- biomod2::get_predictions(prj)
  expect_equal(sum(grepl("allRun", names(r))), n_full)
  long <- biomod2_cv(mod, b2)
  # every held-out prediction is the value of the map of its model there
  nm <- paste("species", long$set, paste0("RUN", long$fold), long$model,
              sep = "_")
  v <- terra::extract(r, as.matrix(long[c("x", "y")]))
  v <- as.matrix(v)[cbind(seq_len(nrow(long)), match(nm, names(v)))]
  expect_equal(long$pred, v, tolerance = 0.01)
  # and the AUC per run is that of biomod2
  runs <- attr(evaluate_cv(long, set = "set", rescale = 1000), "runs")
  be <- biomod2::get_evaluations(mod)
  be <- be[be$metric.eval == "AUCroc" & be$run != "allRun", ]
  expect_equal(nrow(be), 3 * n_full)
  i <- match(paste(be$PA, be$run), paste0(runs$set, " RUN", runs$fold))
  expect_equal(be$validation, runs$AUC[i], tolerance = 0.01)
}

test_that("models of biomod2 come back with the right points and scores", {
  skip_on_cran()
  skip_if_not_installed("biomod2", "4.3.4") # its name for the AUC, "AUCroc"
  skip_if_not_installed("R.utils")
  sim <- simulate_enm_data(seed = 1, n_presence = 80)
  bg <- suppressMessages(sample_background(sim$env, n = 300, n_sets = 2,
                                           seed = 1))
  f3 <- function(p) rep(1:3, length.out = nrow(p))
  # biomod2 4.3-4-8 makes the folder of a projection in the working directory,
  # whatever its `dir.name`: run there
  old <- setwd(new_dir())
  on.exit(setwd(old))
  expect_biomod2_agrees(
    to_biomod2(sim$presence, sim$env, background = bg, folds = f3,
               full_models = TRUE), sim$env, 2)
  # true absences instead of a background: one set, "allData"
  expect_biomod2_agrees(
    to_biomod2(sim$presence, sim$env, absence = sim$absence, folds = f3,
               full_models = TRUE), sim$env, 1)
})

test_that("to_biomod2 names the layers that biomod2's models cannot read", {
  sim <- simulate_enm_data(seed = 1, n_presence = 30)
  bg <- suppressMessages(sample_background(sim$env, n = 100, seed = 1))
  env <- sim$env
  # as the files of CHELSA are called, and a number
  names(env) <- c("CHELSA_bio1_1981-2010_V.2.1", "2")
  expect_warning(to_biomod2(sim$presence, env, background = bg),
                 "biomod2.*CHELSA_bio1_1981-2010_V.2.1, 2.*make.names")
  names(env) <- make.names(names(env))
  expect_no_warning(b2 <- to_biomod2(sim$presence, env, background = bg))
  expect_equal(names(b2$formating$expl.var),
               c("CHELSA_bio1_1981.2010_V.2.1", "X2"))
})
