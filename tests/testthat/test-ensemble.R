# Ensembles of model predictions

make_stack <- function() {
  r <- terra::rast(nrows = 20, ncols = 30, xmin = 10, xmax = 13, ymin = 50,
                   ymax = 52, crs = "EPSG:4326")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  base <- plogis((xy[, 1] - 11.5) * 2)
  s <- c(terra::rast(r, vals = base),
         terra::rast(r, vals = base^2),
         terra::rast(r, vals = sqrt(base)),
         terra::rast(r, vals = 1 - base))
  names(s) <- c("A", "B", "C", "D")
  s
}

test_that("identical rasters give zero disagreement", {
  s <- make_stack()
  same <- c(s[["A"]], s[["A"]], s[["A"]])
  names(same) <- c("m1", "m2", "m3")
  for (m in c("median", "mean", "pcam")) {
    e <- if (m == "pcam") {
      # PCA of identical columns is degenerate but all loadings are equal
      suppressWarnings(tryCatch(ensemble_models(same, method = m),
                                error = function(e) NULL))
    } else ensemble_models(same, method = m)
    if (is.null(e)) next
    v <- terra::values(e$raster)
    expect_equal(v[, "ensemble"], terra::values(s[["A"]])[, 1])
    expect_true(all(v[, "sd"] == 0))
  }
  e <- ensemble_models(same)
  expect_equal(max(e$departure$mean_abs_diff), 0)
  expect_output(print(e), "agree closely")
})

test_that("equal weights equal the unweighted mean; median and mean", {
  s <- make_stack()
  ew <- ensemble_models(s, method = "weighted",
                        weights = c(A = 2, B = 2, C = 2, D = 2))
  em <- ensemble_models(s, method = "mean")
  expect_equal(terra::values(ew$raster[["ensemble"]]),
               terra::values(em$raster[["ensemble"]]))
  v <- terra::values(s)
  expect_equal(terra::values(em$raster[["ensemble"]])[, 1], rowMeans(v))
  emed <- ensemble_models(s, method = "median")
  expect_equal(terra::values(emed$raster[["ensemble"]])[, 1],
               apply(v, 1, stats::median))
  expect_equal(terra::values(em$raster[["sd"]])[, 1], apply(v, 1, stats::sd))
  # unequal weights by hand
  ww <- ensemble_models(s, method = "weighted",
                        weights = c(A = 3, B = 1, C = 0, D = 0))
  expect_equal(terra::values(ww$raster[["ensemble"]])[, 1],
               0.75 * v[, "A"] + 0.25 * v[, "B"])
})

test_that("the selection is respected and dominated models are ignored", {
  s <- make_stack()
  sel <- data.frame(model = c("A", "B", "C", "D"),
                    selected = c(TRUE, TRUE, FALSE, FALSE))
  # two models: the default PCAm falls back to the median
  expect_message(e <- ensemble_models(s, sel), "median is used")
  expect_equal(e$method, "median")
  expect_equal(e$models, c("A", "B"))
  expect_equal(sort(e$left_out), c("C", "D"))
  expect_equal(terra::values(e$raster[["ensemble"]])[, 1],
               apply(terra::values(s[[c("A", "B")]]), 1, stats::median))
  expect_equal(ensemble_models(s, sel, use = "all")$models,
               c("A", "B", "C", "D"))
  # evaluate_models() output: only the Pareto front
  ev <- data.frame(model = c("A", "B", "C", "D"), AUC = c(0.9, 0.8, 0.7, 0.85),
                   MAE = c(0.3, 0.2, 0.4, 0.1), pareto_front = c(1, 1, 2, 1))
  attr(ev, "criteria") <- c(AUC = "max", MAE = "min")
  e2 <- ensemble_models(s, ev, method = "weighted")
  expect_equal(e2$models, c("A", "B", "D"))
  # weights: compromise score 1 - distance, normalised
  d <- pareto_core(to_minimise(ev, c(AUC = "max", MAE = "min")))$distance
  w <- (1 - d[c(1, 2, 4)]) / sum(1 - d[c(1, 2, 4)])
  expect_equal(unname(e2$weights), w)
  expect_output(print(e2), "Zhu et al. 2021")
  expect_error(ensemble_models(s, data.frame(model = "Z", selected = TRUE)),
               "No raster")
})

test_that("PCAm keeps the models on the consensus axis", {
  s <- make_stack()
  # D runs against A, B, C: it loads opposite on PC1 and is left out
  e <- ensemble_models(s, method = "pcam")
  expect_false("D" %in% e$members)
  expect_length(e$members, 2)
  expect_equal(terra::values(e$raster[["ensemble"]])[, 1],
               apply(terra::values(s[[e$members]]), 1, stats::median))
  expect_error(ensemble_models(s[[1:2]], method = "pcam"), "three")
})

test_that("files on disk, filename and plot", {
  skip_on_cran()
  s <- make_stack()
  dir <- file.path(tempdir(), "ens_in")
  dir.create(dir, showWarnings = FALSE)
  for (n in names(s)) terra::writeRaster(s[[n]], file.path(dir, paste0(n, ".tif")),
                                          overwrite = TRUE)
  out <- tempfile(fileext = ".tif")
  e <- ensemble_models(dir, method = "mean", filename = out)
  expect_true(file.exists(out))
  # macOS resolves /var to /private/var: compare normalised paths
  expect_equal(normalizePath(terra::sources(e$raster)), normalizePath(out))
  expect_equal(names(terra::rast(out)), c("ensemble", "sd", "cv"))
  expect_equal(sort(e$models), c("A", "B", "C", "D"))
  expect_true(is.list(plot_ensemble(e)))
  expect_s3_class(plot_ensemble(e, type = "disagreement",
                                disagreement = "cv"), "ggplot")
  f <- tempfile(fileext = ".png")
  plot_ensemble(e, file = f)
  expect_true(file.exists(f))
})

test_that("PCAm is the default; models on other scales are rescaled", {
  s <- make_stack()
  expect_equal(ensemble_models(s)$method, "pcam")
  # B written on 0-100, C on 0-1000: rescaled to 0-1 with a message
  s2 <- s
  s2[["B"]] <- s[["B"]] * 100
  s2[["C"]] <- s[["C"]] * 1000
  expect_warning(expect_message(e2 <- ensemble_models(s2, method = "mean"),
                                "divided by 100 or 1000"),
                 "B were taken for 0-100")
  e1 <- ensemble_models(s, method = "mean")
  expect_equal(terra::values(e2$raster), terra::values(e1$raster))
  expect_equal(e2$scales$divided_by, c(1, 100, 1000, 1))
  # without rescaling: a warning, and the values are kept
  expect_warning(ensemble_models(s2, method = "mean", rescale = FALSE),
                 "not on the 0-1 scale")
  # unknown scale (negative values)
  s3 <- s
  s3[["D"]] <- s[["D"]] - 5
  expect_warning(ensemble_models(s3, method = "mean"), "cannot be recognised")
})

test_that("ensemble methods agree for identical models, and PCAm is explained", {
  sim <- simulate_enm_data(seed = 1)
  m1 <- sim$models[[1]]
  same <- c(m1, m1, m1)
  names(same) <- c("a", "b", "c")
  es <- suppressMessages(ensemble_scenarios(same, n_sample = 2000))
  expect_equal(es$pairs$mean_abs_diff, rep(0, nrow(es$pairs)))
  expect_equal(es$methods$method, c("pcam", "median", "mean"))
  expect_output(print(es), "negligible")
  ens <- ensemble_models(same)
  expect_equal(ens$pc_share[1], 1, tolerance = 1e-9)
  expect_equal(sum(ens$pc_share), 1, tolerance = 1e-9)
  expect_s3_class(plot_ensemble_pca(ens), "ggplot")
  expect_error(plot_ensemble_pca(ensemble_models(same, method = "mean")),
               "pcam")
})

test_that("ensemble_scenarios matches ensemble_models and hand computations", {
  sim <- simulate_enm_data(seed = 1)
  ev <- evaluate_models(sim$models, sim$presence, sim$absence)
  es <- ensemble_scenarios(sim$models, ev, use = "all", threshold = 0.5,
                           presence = sim$presence, absence = sim$absence,
                           n_sample = 3000)
  ens <- ensemble_models(sim$models, ev, use = "all", n_sample = 3000)
  expect_setequal(es$settings$members, ens$members)
  expect_equal(es$methods$method, c("pcam", "median", "mean", "weighted"))
  # the mean ensemble is the row mean of the models at the sampled cells
  smp <- with_seed(1, sample_complete(sim$models, 3000))
  expect_equal(unname(es$sample[, "mean"]), unname(rowMeans(smp)))
  expect_equal(es$methods$suitable_share[es$methods$method == "mean"],
               mean(rowMeans(smp) >= 0.5))
  # AUC of the median ensemble at the points, by hand
  tab <- extract_predictions(sim$models, sim$presence, sim$absence)
  med <- apply(as.matrix(tab[-1]), 1, stats::median)
  expect_equal(es$methods$AUC[es$methods$method == "median"],
               auc_score(tab$obs, med))
  expect_gt(max(es$pairs$mean_abs_diff), 0)
  expect_s3_class(plot_ensemble_scenarios(es), "ggplot")
  expect_output(print(es), "AUC at the independent points")
})

test_that("a weak consensus axis asks for a comparison, not a switch", {
  # six independent models: no common trend, so PC1 holds about a sixth of
  # the variance; identical models: PC1 holds all of it
  r <- terra::rast(nrows = 40, ncols = 40, nlyrs = 6)
  set.seed(3)
  terra::values(r) <- runif(terra::ncell(r) * 6)
  names(r) <- letters[1:6]
  ens <- ensemble_models(r, n_sample = 1600)
  expect_lt(ens$pc_share[1], 0.5)
  expect_identical(ens$method, "pcam")
  out <- gsub("\\s+", " ", paste(capture.output(print(ens)), collapse = " "))
  expect_match(out, "not to abandon PCAm", fixed = TRUE)
  expect_match(out, "29.9%", fixed = TRUE)
  expect_match(out, "preENM default, not from the literature", fixed = TRUE)
  same <- c(r[[1]], r[[1]], r[[1]])
  names(same) <- c("a", "b", "c")
  out1 <- paste(capture.output(print(ensemble_models(same))), collapse = " ")
  expect_false(grepl("abandon", out1))
  # the limit is the user's: below it no warning, in print() or at creation
  expect_identical(ens$pc_warn, 0.5)
  expect_false(grepl("abandon", paste(capture.output(
    print(ens, pc_warn = 0.1)), collapse = " ")))
  ens01 <- ensemble_models(r, n_sample = 1600, pc_warn = 0.1)
  expect_false(grepl("abandon", paste(capture.output(print(ens01)),
                                      collapse = " ")))
  out9 <- gsub("\\s+", " ", paste(capture.output(print(ens01, pc_warn = 0.9)),
                                   collapse = " "))
  expect_match(out9, "The limit of 90% is set by pc_warn.", fixed = TRUE)
  expect_error(ensemble_models(r, pc_warn = 2), "between 0 and 1")
  expect_error(print(ens, pc_warn = "a"), "between 0 and 1")
})

test_that("sample_complete() samples the whole raster, not its northern part", {
  r <- terra::rast(nrows = 200, ncols = 100, xmin = 0, xmax = 100, ymin = 0,
                   ymax = 200, crs = "EPSG:3035")
  y <- terra::init(r, "y")
  names(y) <- "y"
  set.seed(1)
  v <- sample_complete(y, 4000)
  expect_equal(nrow(v), 4000)
  # each tenth of the rows gets about a tenth of the sample
  tab <- table(cut(v[, 1], seq(0, 200, 20)))
  expect_true(all(abs(tab - 400) < 80))
  # also with gaps, where a second round of cells is drawn
  gap <- terra::ifel(terra::init(r, "x") < 60, NA, y)
  names(gap) <- "y"
  g <- sample_complete(gap, 3000)
  tab <- table(cut(g[, 1], seq(0, 200, 20)))
  expect_true(all(abs(tab - 300) < 70))
  # the cells are those of the values
  expect_equal(unname(y[attr(g, "cells")][, 1]), unname(g[, 1]))
})
