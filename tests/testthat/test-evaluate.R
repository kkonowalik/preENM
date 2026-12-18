sim <- simulate_enm_data(seed = 7, n_presence = 60, n_absence = 150)

test_that("evaluate_models runs end to end on rasters and data.frames", {
  res <- evaluate_models(sim$models, sim$presence, sim$absence)
  expect_s3_class(res, "enm_evaluation")
  expect_equal(nrow(res), terra::nlyr(sim$models))
  expect_true(all(c("AUC", "MAE", "bias", "pareto_front", "rank") %in%
                    names(res)))
  expect_true(any(res$pareto_front == 1))
  # the random model must be clearly worse than the others
  expect_lt(res$AUC[res$model == "Random"], 0.65)
  expect_equal(sort(res$rank), seq_len(nrow(res)))
})

test_that("results equal the original 2021 script logic", {
  tab <- extract_predictions(sim$models, sim$presence, sim$absence)
  res <- evaluate_models(data = tab)
  g <- res[res$model == "GLM", ]
  expect_equal(g$MAE, mean(abs(tab$obs - tab$GLM)))
  expect_equal(g$bias, mean(tab$obs - tab$GLM))
})

test_that("bootstrap adds intervals and Pareto probabilities", {
  res <- evaluate_models(sim$models, sim$presence, sim$absence,
                         n_boot = 30, seed = 1)
  expect_true(all(c("AUC_lower", "AUC_upper", "p_pareto") %in% names(res)))
  expect_true(all(res$AUC_lower <= res$AUC_upper))
  expect_true(all(res$p_pareto >= 0 & res$p_pareto <= 1))
  expect_equal(nrow(attr(res, "bootstrap")), 30 * nrow(res))
  res2 <- evaluate_models(sim$models, sim$presence, sim$absence,
                          n_boot = 30, seed = 1)
  expect_equal(res$p_pareto, res2$p_pareto)
})

test_that("inputs: file paths, CSV, sf, projected CRS", {
  skip_on_cran()
  td <- tempfile("enm"); dir.create(td)
  on.exit(unlink(td, recursive = TRUE))
  f <- file.path(td, paste0(names(sim$models), ".tif"))
  for (i in seq_along(f)) terra::writeRaster(sim$models[[i]], f[i])
  csv_p <- file.path(td, "pres.csv"); csv_a <- file.path(td, "abs.csv")
  utils::write.csv(data.frame(id = 1, Longitude = sim$presence$lon,
                              Latitude = sim$presence$lat), csv_p)
  utils::write.csv(data.frame(id = 1, Longitude = sim$absence$lon,
                              Latitude = sim$absence$lat), csv_a)
  ref <- evaluate_models(sim$models, sim$presence, sim$absence)
  res <- evaluate_models(f, csv_p, csv_a)
  expect_equal(res$AUC[match(ref$model, res$model)], ref$AUC)

  # rasters in a projected CRS, points in WGS84 -> reprojected automatically
  proj <- terra::project(sim$models, "EPSG:3035", method = "near")
  res_p <- evaluate_models(proj, sim$presence, sim$absence)
  expect_equal(nrow(res_p), nrow(ref))

  skip_if_not_installed("sf")
  p_sf <- sf::st_as_sf(sim$presence, coords = c("lon", "lat"), crs = 4326)
  a_sf <- sf::st_as_sf(sim$absence, coords = c("lon", "lat"), crs = 4326)
  res_sf <- evaluate_models(sim$models, p_sf, a_sf)
  expect_equal(res_sf$AUC[match(ref$model, res_sf$model)], ref$AUC)
})

test_that("informative errors", {
  expect_error(evaluate_models(), "Supply")
  expect_error(evaluate_models(sim$models, data.frame(a = 1, b = 2),
                               sim$absence), "coordinate columns")
  expect_error(evaluate_models(data = data.frame(obs = c(1, 2), m = 1:2)),
               "only 0")
})

test_that("plot_pareto returns a ggplot", {
  res <- evaluate_models(sim$models, sim$presence, sim$absence, n_boot = 10,
                         seed = 2)
  expect_s3_class(plot_pareto(res), "ggplot")
  tab <- extract_predictions(sim$models, sim$presence, sim$absence)
  expect_s3_class(plot_pareto(evaluate_models(data = tab)), "ggplot")
  expect_error(plot_pareto(data.frame()), "evaluate_models")
})

test_that("fronts and distances stay attached to the right model", {
  res <- evaluate_models(sim$models, sim$presence, sim$absence)
  # brute force: a model is on front 1 iff no other model dominates it
  dominated <- vapply(seq_len(nrow(res)), function(i) {
    any(res$AUC >= res$AUC[i] & res$MAE <= res$MAE[i] &
          (res$AUC > res$AUC[i] | res$MAE < res$MAE[i]))
  }, logical(1))
  expect_equal(res$pareto_front == 1, !dominated)
  ref <- pareto_rank(as.data.frame(res)[c("model", "AUC", "MAE")])
  expect_equal(res$distance, ref$distance[match(res$model, ref$model)])
})

test_that("predictions on 0-100 and 0-1000 are rescaled per model", {
  sim <- simulate_enm_data(seed = 1)
  tab <- extract_predictions(sim$models, sim$presence, sim$absence)
  big <- tab
  big$GLM <- big$GLM * 100
  big$GBM <- big$GBM * 1000
  expect_warning(expect_message(ev <- evaluate_models(data = big),
                                "divided by 100 or 1000"),
                 "GLM were taken for 0-100")
  ref <- evaluate_models(data = tab)
  expect_equal(ev$MAE[match(ref$model, ev$model)], ref$MAE)
  sc <- prediction_scales(big[-1])
  expect_equal(sc$scale[match(c("GLM", "GBM", "BIOCLIM"), sc$model)],
               c(100, 1000, 1))
  expect_warning(evaluate_models(data = big, rescale = FALSE),
                 "not on the 0-1 scale")
  # rasters: a layer written on 0-100
  m <- sim$models
  m[["GLM"]] <- m[["GLM"]] * 100
  expect_message(t2 <- extract_predictions(m, sim$presence, sim$absence),
                 "GLM")
  expect_equal(t2$GLM, tab$GLM)
  # evaluate_cv: per model in long format
  d <- data.frame(model = rep(c("a", "b"), each = 100),
                  fold = rep(rep(1:4, each = 25), 2),
                  obs = rep(rep(0:1, 50), 2), pred = c(runif(100),
                                                       runif(100) * 100))
  expect_message(cv <- evaluate_cv(d), "b (0-100", fixed = TRUE)
  expect_lte(max(attr(cv, "runs")$MAE), 1)
})

test_that("the block bootstrap treats duplicated points as one", {
  skip_on_cran()
  set.seed(3)
  n1 <- 40
  n0 <- 200
  base <- data.frame(obs = rep(1:0, c(n1, n0)),
                     A = c(stats::runif(n1, 0.3, 1), stats::runif(n0, 0, 0.7)),
                     B = c(stats::runif(n1, 0.2, 1), stats::runif(n0, 0, 0.8)))
  # every point ten times at the same place: no new information
  dup <- base[rep(seq_len(nrow(base)), each = 10), ]
  id <- rep(seq_len(nrow(base)), each = 10)
  e_base <- evaluate_models(data = base, n_boot = 400, seed = 1)
  e_pts <- evaluate_models(data = dup, n_boot = 400, seed = 1)
  e_blk <- evaluate_models(data = dup, n_boot = 400, seed = 1,
                           boot_blocks = id)
  sd_of <- function(e) e$AUC_sd[match(c("A", "B"), e$model)]
  # blocks recover the uncertainty of the original data ...
  expect_equal(sd_of(e_blk), sd_of(e_base), tolerance = 0.25)
  # ... the point bootstrap of the duplicates is about sqrt(10) too narrow
  expect_lt(max(sd_of(e_pts) / sd_of(e_base)), 0.5)
  expect_equal(attr(e_blk, "boot_blocks"), nrow(base))
  expect_output(print(e_blk), "spatial blocks")
  expect_output(print(e_pts), "use boot_blocks")
  # a block size in km needs coordinates
  expect_error(evaluate_models(data = base, n_boot = 10, boot_blocks = 50),
               "coordinates")
  expect_error(evaluate_models(data = base, n_boot = 10, boot_blocks = 1:3),
               "one block id per")
  expect_warning(evaluate_models(data = base, n_boot = 10,
                                 boot_blocks = rep(1:5, length.out = 240)),
                 "unreliable")
})

test_that("block size in km, data type and front-only ranking", {
  sim <- simulate_enm_data(seed = 1)
  e <- evaluate_models(sim$models, sim$presence, sim$absence, n_boot = 20,
                       seed = 1, boot_blocks = 100)
  expect_gt(attr(e, "boot_blocks"), 10)
  expect_output(print(e), "background points")
  ea <- evaluate_models(sim$models, sim$presence, sim$absence,
                        data_type = "absence")
  expect_output(print(ea), "recorded absences")
  # without bootstrap, all models of the first front share rank 1
  ef <- evaluate_models(sim$models, sim$presence, sim$absence,
                        rank_by = "front")
  expect_true(all(ef$rank[ef$pareto_front == 1] == 1))
  expect_true(all(ef$rank[ef$pareto_front == 2] ==
                    sum(ef$pareto_front == 1) + 1))
  expect_output(print(ef), "share a rank")
  ec <- evaluate_models(sim$models, sim$presence, sim$absence)
  expect_equal(sort(ec$rank), seq_len(nrow(ec)))
  # the numbers do not depend on data_type
  expect_equal(ea$AUC, ec$AUC)
})
