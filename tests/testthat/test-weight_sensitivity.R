# two seasons of rain, in the cold season in the west and in the warm
# season in the east
ws_climate <- function(nr = 10, nc = 12) {
  r <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 12, ymin = 36,
                   ymax = 48, nlyrs = 12)
  x <- terra::init(r[[1]], "x") / 12
  y <- terra::init(r[[1]], "y")
  season <- sin((1:12 - 4) / 12 * 2 * pi)
  tmax <- terra::rast(lapply(1:12, function(m) 34 - 1.5 * (y - 36) +
                               11 * season[m]))
  prec <- terra::rast(lapply(1:12, function(m) {
    20 + 80 * (1 - x) * pmax(-season[m], 0) + 80 * x * pmax(season[m], 0)
  }))
  list(tmax = tmax, tmin = tmax - 10, prec = prec)
}

test_that("the linear weights reproduce climate_indices()", {
  skip_on_cran()
  g <- ws_climate()
  ix <- c("temp_wet_weighted", "temp_dry_departure", "prec_warm_weighted",
          "prec_cold_departure", "pet_wet_weighted", "pet_cold_weighted")
  ws <- weight_sensitivity(g$tmax, g$tmin, g$prec, indices = ix)
  ci <- climate_indices(g$tmax, g$tmin, g$prec, indices = ix)
  ref <- terra::extract(ci, cbind(ws$values$x, ws$values$y))
  for (i in ix) {
    expect_equal(ws$values[[paste0(i, ".linear")]], ref[[i]],
                 tolerance = 1e-6)
  }
})

test_that("rank, inverse and threshold weights match hand computations", {
  skip_on_cran()
  g <- ws_climate(4, 4)
  ws <- weight_sensitivity(g$tmax, g$tmin, g$prec,
                           indices = c("temp_wet_weighted",
                                       "temp_dry_weighted",
                                       "prec_warm_departure",
                                       "prec_cold_weighted"))
  for (cell in c(1, 7, 16)) {
    tm <- as.numeric((g$tmax[cell] + g$tmin[cell]) / 2)
    p <- as.numeric(g$prec[cell])
    v <- function(i, s) ws$values[[paste0(i, ".", s)]][cell]
    wm <- function(x, w) sum(x * w) / sum(w)
    expect_equal(v("temp_wet_weighted", "rank"), wm(tm, rank(p) - 1),
                 tolerance = 1e-9)
    expect_equal(v("temp_dry_weighted", "inverse"), wm(tm, 1 / (p + 10)),
                 tolerance = 1e-9)
    expect_equal(v("temp_dry_weighted", "threshold"), mean(tm[p < mean(p)]),
                 tolerance = 1e-9)
    expect_equal(v("prec_warm_departure", "threshold"),
                 3 * (mean(p[tm > mean(tm)]) - mean(p)), tolerance = 1e-9)
    expect_equal(v("prec_cold_weighted", "inverse"),
                 3 * wm(p, 1 / (tm - min(tm) + 1)), tolerance = 1e-9)
  }
})

test_that("weights equal to the linear ones change nothing", {
  g <- ws_climate()
  same <- function(x, high) if (high) x else max(x) - x
  ws <- weight_sensitivity(g$tmax, g$tmin, g$prec, schemes = character(0),
                           custom = list(same = same),
                           indices = c("temp_wet_weighted",
                                       "temp_dry_departure"))
  expect_equal(ws$summary$spearman, c(1, 1))
  expect_equal(ws$summary$mad, c(0, 0))
  expect_equal(ws$indices$grade, c("robust", "robust"))
})

test_that("rain with the heat gives positive departures under every scheme", {
  r <- terra::rast(nrows = 3, ncols = 4, xmin = 0, xmax = 4, ymin = 40,
                   ymax = 43, nlyrs = 12)
  y <- terra::init(r[[1]], "y")
  x <- terra::init(r[[1]], "x")
  s <- cos(2 * pi * ((1:12) - 7) / 12)
  tmax <- terra::rast(lapply(1:12, function(m) 20 - (y - 40) + 10 * s[m]))
  prec <- terra::rast(lapply(1:12, function(m) 50 + (5 + x * 5) * s[m]))
  ws <- weight_sensitivity(tmax, tmax - 8, prec,
                           indices = c("temp_wet_departure",
                                       "prec_warm_departure",
                                       "temp_dry_departure"))
  v <- ws$values
  for (sc in c("linear", "rank", "inverse", "threshold")) {
    expect_true(all(v[[paste0("temp_wet_departure.", sc)]] > 0))
    expect_true(all(v[[paste0("prec_warm_departure.", sc)]] > 0))
    expect_true(all(v[[paste0("temp_dry_departure.", sc)]] < 0))
  }
  # a climate without a season of rain: no departure, nothing to judge
  flat <- terra::rast(lapply(1:12, function(m) 50 + 0 * y))
  wf <- weight_sensitivity(tmax, tmax - 8, flat,
                           indices = "temp_wet_departure")
  expect_true(all(abs(wf$values[, grep("departure", names(wf$values))]) <
                    1e-12))
  expect_true(is.na(wf$indices$grade))
  out <- gsub("\\s+", " ", paste(capture.output(print(wf)), collapse = " "))
  expect_match(out, "Cannot be judged", fixed = TRUE)
})

test_that("regions, samples, printout, plot and errors", {
  skip_on_cran()
  g <- ws_climate(20, 24)
  ws <- weight_sensitivity(g$tmax, g$tmin, g$prec, n_sample = 100, seed = 2,
                           regions = list(x = c(0, 6, 12), y = c(36, 48)))
  ws2 <- weight_sensitivity(g$tmax, g$tmin, g$prec, n_sample = 100,
                            seed = 2,
                            regions = list(x = c(0, 6, 12), y = c(36, 48)))
  expect_equal(ws$summary, ws2$summary)
  expect_equal(ws$settings$sampled, 100)
  expect_setequal(ws$indices$region, c("all", "x1_y1", "x2_y1"))
  out <- gsub("\\s+", " ", paste(capture.output(print(ws)), collapse = " "))
  expect_match(out, "IN SHORT", fixed = TRUE)
  expect_match(out, "depends on the weight function", fixed = TRUE)
  expect_match(out, "preENM defaults, not from the literature", fixed = TRUE)
  expect_s3_class(plot_weight_sensitivity(ws), "ggplot")
  f <- tempfile(fileext = ".png")
  expect_message(plot_weight_sensitivity(ws, file = f), "Saved")
  expect_true(file.exists(f))
  expect_error(weight_sensitivity(g$tmax, g$tmin, g$prec, schemes = "x"),
               "Unknown scheme")
  expect_error(weight_sensitivity(g$tmax, g$tmin, g$prec,
                                  indices = "bio8"), "Unknown index")
  expect_error(weight_sensitivity(g$tmax, g$tmin, g$prec,
                                  custom = list(function(x, high) x)),
               "named list")
  expect_error(weight_sensitivity(g$tmax, g$tmin, g$prec,
                                  custom = list(neg = function(x, high) -x)),
               "at least 0")
  expect_error(weight_sensitivity(NULL, NULL, g$prec,
                                  tmean = (g$tmax + g$tmin) / 2,
                                  indices = "pet_wet_weighted"), "PET")
  # without tmax and tmin, from the mean temperature
  wt <- weight_sensitivity(NULL, NULL, g$prec, tmean = (g$tmax + g$tmin) / 2,
                           indices = "temp_wet_weighted")
  expect_equal(wt$values$temp_wet_weighted.linear,
               weight_sensitivity(
                 g$tmax, g$tmin, g$prec,
                 indices = "temp_wet_weighted")$values$temp_wet_weighted.linear)
})
