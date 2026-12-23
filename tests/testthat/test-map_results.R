# Maps of one step as the input of the next: ensembles, recalibrated maps,
# lists, files and folders

mr <- local({
  out <- NULL
  function() {
    if (is.null(out)) {
      sim <- simulate_enm_data(seed = 11)
      m <- sim$models[[c("GLM", "GBM", "BIOCLIM")]]
      tab <- extract_predictions(m, sim$presence, sim$absence)
      out <<- list(sim = sim, m = m, tab = tab, ens = ensemble_models(m),
                   rc = recalibrate(tab$obs, tab$GLM, newdata = m[["GLM"]],
                                    method = "platt"))
    }
    out
  }
})
lay <- function(r) terra::values(r, mat = FALSE)

test_that("an ensemble or a recalibrated map is read as its map", {
  w <- mr()
  e <- w$ens$raster[["ensemble"]]
  expect_equal(range_metrics(w$ens, thresholds = 0.5)$metrics,
               range_metrics(e, thresholds = 0.5)$metrics)
  expect_equal(extract_predictions(w$ens, w$sim$presence, w$sim$absence),
               extract_predictions(e, w$sim$presence, w$sim$absence))
  expect_equal(
    extract_predictions(list(mean = w$ens, GLM = w$m[["GLM"]]),
                        w$sim$presence, w$sim$absence)$mean,
    extract_predictions(e, w$sim$presence, w$sim$absence)$ensemble)
  expect_equal(
    range_metrics(w$rc, thresholds = 0.4)$metrics$area_km2,
    range_metrics(w$rc$predictions, thresholds = 0.4)$metrics$area_km2)
  expect_equal(prediction_overlap(list(a = w$ens, b = w$m[["GLM"]]))$D,
               prediction_overlap(c(e, w$m[["GLM"]]))$D)
  r2 <- recalibrate(w$tab$obs, w$tab$GLM, newdata = w$ens, method = "platt")
  expect_equal(lay(r2$predictions), lay(recalibrate(
    w$tab$obs, w$tab$GLM, newdata = e, method = "platt")$predictions))
})

test_that("an ensemble goes into the null-model test and the ignorance map", {
  w <- mr()
  tab <- extract_predictions(w$ens, w$sim$presence, w$sim$absence)
  f <- function(pool) null_model_test(tab, pool, n_null = 19, n_pool = 500,
                                      seed = 1)
  expect_equal(f(w$ens), f(w$ens$raster[["ensemble"]]))
  eff <- w$m[[1]] * 0 + 5
  names(eff) <- "n_records"
  i1 <- ignorance_map(eff, suitability = w$ens)
  i2 <- ignorance_map(eff, suitability = w$ens$raster[["ensemble"]])
  expect_equal(lay(i1$raster[[2]]), lay(i2$raster[[2]]))
})

test_that("a result without a map says so", {
  w <- mr()
  rc <- recalibrate(w$tab$obs, w$tab$GLM, method = "platt")
  expect_error(range_metrics(rc, thresholds = 0.5), "newdata")
  m <- suppressMessages(delimit_m(w$sim$presence, link_km = 100))
  expect_error(null_occurrences(m, n = 10, n_sets = 2), "crop_to_m")
})

test_that("evaluation and ensembles take the same lists, files and folders", {
  w <- mr()
  d <- new_dir()
  f <- file.path(d, c("a.tif", "b.tif", "c.tif"))
  for (i in 1:3) terra::writeRaster(w$m[[i]], f[i])
  l <- list(GLM = w$m[["GLM"]], GBM = f[2], BIOCLIM = w$m[["BIOCLIM"]])
  named <- stats::setNames(f, c("GLM", "GBM", "BIOCLIM"))
  ev <- evaluate_models(w$m, w$sim$presence, w$sim$absence)
  for (x in list(l, named)) {
    e2 <- evaluate_models(x, w$sim$presence, w$sim$absence)
    expect_equal(e2$AUC, ev$AUC, tolerance = 1e-5)
    ens <- ensemble_models(x, e2, use = "all")
    expect_setequal(ens$models, c("GLM", "GBM", "BIOCLIM"))
    expect_equal(lay(ens$raster[["ensemble"]]),
                 lay(w$ens$raster[["ensemble"]]), tolerance = 1e-5)
  }
  e3 <- evaluate_models(d, w$sim$presence, w$sim$absence)
  expect_setequal(e3$model, c("a", "b", "c"))
  expect_setequal(ensemble_models(d, e3, use = "all")$models,
                  c("a", "b", "c"))
})

test_that("every layer of a file with several models is a model", {
  w <- mr()
  f <- file.path(new_dir(), "proj.tif")
  terra::writeRaster(w$m, f)
  tab <- expect_silent(extract_predictions(f, w$sim$presence, w$sim$absence))
  expect_named(tab, c("obs", "GLM", "GBM", "BIOCLIM"))
  expect_equal(tab$BIOCLIM, w$tab$BIOCLIM, tolerance = 1e-5)
  # the same layer names in two files: told apart by the file or list name
  tab <- extract_predictions(list(now = w$m, new = w$m), w$sim$presence,
                             w$sim$absence)
  expect_named(tab, c("obs", paste0("now_", names(w$m)),
                      paste0("new_", names(w$m))))
})

test_that("rasters that do not fit together are named as such", {
  w <- mr()
  s <- terra::aggregate(w$m[["GBM"]], 2)
  expect_error(ensemble_models(list(GLM = w$m[["GLM"]], GBM = s)),
               "same grid")
  # points can be read from different grids
  expect_named(extract_predictions(list(GLM = w$m[["GLM"]], GBM = s),
                                   w$sim$presence, w$sim$absence),
               c("obs", "GLM", "GBM"))
})

test_that("a list of ensembles is a set of projections", {
  w <- mr()
  later <- ensemble_models(w$m * 0.6)
  r <- range_metrics(list(present = w$ens, future = later), thresholds = 0.5)
  expect_equal(r$metrics$projection, c("present", "future"))
  expect_equal(r$metrics$area_km2[2],
               range_metrics(later, thresholds = 0.5)$metrics$area_km2)
  expect_error(replicate_sufficiency(w$ens), "already averaged")
})

test_that("a raster inside a zip file, or one file under two names, is read", {
  w <- mr()
  d <- new_dir()
  terra::writeRaster(w$m[["GLM"]], file.path(d, "glm.tif"))
  old <- setwd(d)
  on.exit(setwd(old))
  skip_if(utils::zip("a.zip", "glm.tif", flags = "-q") != 0, "no zip program")
  f <- paste0("/vsizip/", file.path(d, "a.zip"), "/glm.tif")
  tab <- extract_predictions(c(GLM = f), w$sim$presence, w$sim$absence)
  expect_equal(tab$GLM, w$tab$GLM, tolerance = 1e-5)
  two <- extract_predictions(c(a = "glm.tif", b = "glm.tif"),
                             w$sim$presence, w$sim$absence)
  expect_named(two, c("obs", "a", "b"))
  expect_error(extract_predictions("none.tif", w$sim$presence, w$sim$absence),
               "Not found: none.tif")
})
