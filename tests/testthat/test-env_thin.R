clim <- make_climate()$present[[c("bio01", "bio04", "bio12", "bio15")]]
clim$bio12 <- (clim$bio12 - terra::global(clim$bio12, "min")[[1]]) * 1000

# clustered records: many in one corner, few spread over the rest
make_pts <- function(seed = 1) {
  set.seed(seed)
  rbind(data.frame(lon = runif(250, 5, 12), lat = runif(250, 44, 48)),
        data.frame(lon = runif(60, -9, 34), lat = runif(60, 41, 69)))
}

test_that("thin_environment evens density without truncating ranges", {
  pts <- make_pts()
  th <- thin_environment(pts, clim, radius_km = 30, block_km = 200,
                         seed = 1, verbose = FALSE)
  expect_s3_class(th, "env_thinning")
  k <- kept(th)
  expect_lt(nrow(k), nrow(pts))
  expect_gt(nrow(k), 10)
  expect_equal(nrow(k) + nrow(removed(th)), nrow(th$data))
  rg <- th$report$ranges
  expect_equal(rg$min_all, rg$min_kept)
  expect_equal(rg$max_all, rg$max_kept)
  # the dense corner loses a larger share than the rest
  dense <- th$data$lon >= 5 & th$data$lon <= 12 & th$data$lat <= 48
  expect_lt(mean(th$data$kept[dense]), mean(th$data$kept[!dense]))
  # every removed record has a kept one within a bin on every axis
  expect_lte(unname(th$report$removed_distance["100%"]),
             sqrt(th$settings$n_axes) + 1e-9)
  expect_true(all(th$data$keep_reason[th$data$kept] %in%
                    c("protected", "extreme_minmax", "extreme_tail",
                      "isolated", "hull",
                      "env_bin", "block_quota")))
  expect_true("bio12" %in% th$settings$log_vars)
  expect_output(print(th), "kept")
})

test_that("one record per bin and the block quota", {
  pts <- make_pts(2)
  th <- thin_environment(pts, clim, radius_km = 30, block_min = 0,
                         protect_minmax = FALSE, protect_hull = FALSE,
                         verbose = FALSE)
  expect_equal(sum(th$data$kept), length(unique(th$data$bin)))
  expect_equal(max(table(th$data$bin[th$data$kept])), 1)
  thq <- thin_environment(pts, clim, radius_km = 30, block_km = 300,
                          block_min = 3, verbose = FALSE)
  expect_equal(thq$report$blocks_below_quota, 0)
  b <- thq$report$blocks
  expect_true(all(b$n_kept >= pmin(b$n_all, 3)))
})

test_that("protected records, raw axes, templates and errors", {
  pts <- make_pts(3)
  pts$source <- ifelse(seq_len(nrow(pts)) %in% 1:20, "sNMF", "GBIF")
  th <- thin_environment(pts, clim, radius_km = 30,
                         protect = list(source = "sNMF"), verbose = FALSE)
  expect_true(all(th$data$kept[th$data$source == "sNMF"]))
  expect_true(all(th$data$keep_reason[th$data$source == "sNMF"] ==
                    "protected"))
  raw <- thin_environment(pts, clim, axes = "raw", radius_km = 30,
                          verbose = FALSE)
  expect_equal(raw$settings$n_axes, 4)
  sub <- thin_environment(pts[1:100, ], clim, template = th, verbose = FALSE)
  expect_equal(sub$bin_widths, th$bin_widths)
  fixed <- thin_environment(pts, clim, radius_km = NA, window = 1,
                            verbose = FALSE)
  expect_s3_class(fixed, "env_thinning")
  # a 1 km radius on ~50 km cells: the window is widened to the 3 x 3
  # cells, as with the fixed window of one cell
  expect_message(w1 <- thin_environment(pts, clim, radius_km = 1,
                                        verbose = FALSE), "3 x 3 cells")
  expect_true(all(w1$bin_widths > 0))
  r1 <- thin_environment(pts, clim, radius_km = 30, pick = "random",
                         seed = 5, verbose = FALSE)
  r2 <- thin_environment(pts, clim, radius_km = 30, pick = "random",
                         seed = 5, verbose = FALSE)
  expect_equal(r1$data$kept, r2$data$kept)
  expect_error(thin_environment(pts[1, ], clim, verbose = FALSE), "Fewer")
  expect_error(thin_environment(pts, clim, max_per_bin = 0, verbose = FALSE),
               "max_per_bin")
  expect_error(kept(list()), "must come from")
})

test_that("plot and write the thinning", {
  th <- thin_environment(make_pts(), clim, radius_km = 30, verbose = FALSE)
  expect_s3_class(plot_env_thinning(th), "ggplot")
  d <- tempfile("envthin")
  f <- write_env_thinning(th, d, "dryas")
  expect_true(all(file.exists(f)))
  out <- utils::read.csv(file.path(d, "dryas.csv"))
  expect_equal(nrow(out), sum(th$data$kept))
  tpl <- readRDS(file.path(d, "dryas_pca.rds"))
  again <- thin_environment(make_pts(), clim, template = tpl, verbose = FALSE)
  expect_equal(again$data$kept, th$data$kept)
})

test_that("records in varied surroundings have a larger uncertainty and are kept more", {
  r <- terra::rast(nrows = 100, ncols = 100, xmin = 0, xmax = 1e5,
                   ymin = 0, ymax = 1e5, crs = "EPSG:3035")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  set.seed(1)
  rough <- xy[, 1] > 5e4
  a <- xy[, 1] / 1e4 + ifelse(rough, stats::rnorm(nrow(xy), 0, 1), 0)
  b <- xy[, 2] / 1e4 + ifelse(rough, stats::rnorm(nrow(xy), 0, 1), 0)
  env <- c(terra::rast(r, vals = a), terra::rast(r, vals = b))
  names(env) <- c("a", "b")
  pts <- data.frame(x = c(stats::runif(150, 5e3, 45e3),
                          stats::runif(150, 55e3, 95e3)),
                    y = stats::runif(300, 5e3, 95e3))
  th <- thin_environment(pts, env, axes = "raw", radius_km = 3,
                         block_km = 1000, seed = 1, verbose = FALSE,
                         points_crs = "EPSG:3035", coords = c("x", "y"))
  right <- th$data$x > 5e4
  expect_gt(stats::median(th$data$env_uncertainty[right]),
            2 * stats::median(th$data$env_uncertainty[!right]))
  u <- th$report$uncertainty
  expect_equal(u$uncertainty, c("low", "mid", "high"))
  expect_gt(u$kept_share[3], u$kept_share[1])
  expect_gt(mean(th$data$kept[right]), mean(th$data$kept[!right]))
  expect_output(print(th), "thinned more gently")
})

test_that("protect_rare keeps records with isolated combinations", {
  # three axes: a record with a combination absent elsewhere, inside every
  # marginal range and inside the hull of every pair of axes
  r <- terra::rast(nrows = 60, ncols = 60, xmin = 0, xmax = 6e5, ymin = 0,
                   ymax = 6e5, crs = "EPSG:3035")
  set.seed(2)
  vals <- matrix(stats::runif(3600 * 3), ncol = 3)
  env <- terra::rast(lapply(1:3, function(j) terra::rast(r, vals = vals[, j])))
  names(env) <- c("a", "b", "c")
  pts <- as.data.frame(terra::xyFromCell(r, sample(3600, 400)))
  th0 <- thin_environment(pts, env, axes = "raw", radius_km = NA, window = 1, block_min = 0,
                          protect_hull = FALSE, protect_minmax = FALSE,
                          seed = 1, verbose = FALSE, coords = c("x", "y"),
                          points_crs = "EPSG:3035")
  th1 <- thin_environment(pts, env, axes = "raw", radius_km = NA, window = 1, block_min = 0,
                          protect_hull = FALSE, protect_minmax = FALSE,
                          protect_rare = 0.05, seed = 1, verbose = FALSE,
                          coords = c("x", "y"), points_crs = "EPSG:3035")
  iso <- th1$data$keep_reason %in% "isolated"
  expect_equal(sum(iso), ceiling(0.05 * nrow(pts)), tolerance = 2)
  expect_true(all(th1$data$kept[iso]))
  expect_gte(sum(th1$data$kept), sum(th0$data$kept))
})

test_that("replicate runs keep the extremes and vary within bins", {
  pts <- make_pts()
  th <- thin_environment(pts, clim, radius_km = 30, block_km = 200,
                         seed = 1, verbose = FALSE, n_rep = 4)
  expect_length(th$replicates, 4)
  one <- thin_environment(pts, clim, radius_km = 30, block_km = 200,
                          seed = 1, verbose = FALSE)
  expect_identical(th$data$kept, one$data$kept)       # main run unchanged
  ext <- which(th$data$keep_reason %in% "extreme_minmax")
  for (k in th$replicates) {
    expect_true(all(ext %in% k))                       # extremes always kept
    expect_equal(length(k), sum(th$data$kept), tolerance = 0.1)
  }
  # random picks within bins: the runs differ
  expect_gt(length(unique(th$replicates)), 1)
  expect_output(print(th), "replicate runs")
})

test_that("coarse rasters, few records and identical records are handled", {
  sim <- simulate_enm_data(seed = 1, n_presence = 60)
  # 1 km accuracy on ~10 km cells: the window becomes the 3 x 3 cells
  expect_message(th <- thin_environment(sim$presence, sim$env,
                                        verbose = FALSE),
                 "3 x 3 cells")
  expect_gt(sum(th$data$kept), 1)
  # twenty records in the same place: one bin, kept by the bin and quota
  same <- sim$presence[rep(1, 20), ]
  th2 <- suppressMessages(thin_environment(same, sim$env, verbose = FALSE))
  expect_lt(sum(th2$data$kept), 20)
  expect_gte(sum(th2$data$kept), 1)
})

test_that("the legend of the thinning plot names only groups that exist", {
  sim <- simulate_enm_data(seed = 1, n_presence = 200)
  th <- thin_environment(sim$presence, sim$env, radius_km = 15, seed = 1)
  p <- plot_env_thinning(th)
  shown <- ggplot2::ggplot_build(p)$plot$scales$get_scales("colour")$get_limits()
  expect_setequal(shown, as.character(unique(p$data$group)))
})
