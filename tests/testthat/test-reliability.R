# small rasters wrapped as the results of the functions they come from
rr_layer <- function(vals, nr = 5, nc = 6) {
  r <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = nc, ymin = 0,
                   ymax = nr, crs = "EPSG:4326")
  terra::values(r) <- vals
  r
}
as_ens <- function(r) {
  s <- c(r * 0, r, r * 0)
  names(s) <- c("ensemble", "sd", "cv")
  structure(list(raster = s), class = "enm_ensemble")
}
as_ex <- function(r) structure(list(raster = stats::setNames(r, "mop")),
                               class = "extrapolation_risk")
as_ign <- function(r) structure(list(raster = stats::setNames(r,
                                                              "ignorance")),
                                class = "ignorance_map")

test_that("one component: the index is that component rescaled", {
  set.seed(1)
  v <- runif(30)
  rr <- reliability_report(ensemble = as_ens(rr_layer(v)), index = TRUE)
  idx <- terra::values(rr$raster$index)[, 1]
  expect_equal(idx, stats::ecdf(v)(v))
  expect_equal(rr$supplied, "models")
  expect_setequal(rr$missing, c("coordinates", "novelty", "ignorance",
                                "partition"))
  expect_null(rr$correlation)
  expect_false("dominant" %in% names(rr$raster))
  # quantile rescaling: linear between the clip quantiles
  rq <- reliability_report(ensemble = as_ens(rr_layer(v)), index = TRUE,
                           rescale = "quantile", clip = c(0.1, 0.9))
  q <- quantile(v, c(0.1, 0.9), names = FALSE)
  expect_equal(terra::values(rq$raster$index)[, 1],
               pmin(1, pmax(0, (v - q[1]) / (q[2] - q[1]))))
})

test_that("two identical components: correlation 1, index equals either", {
  set.seed(2)
  v <- runif(30)
  rr <- reliability_report(ensemble = as_ens(rr_layer(v)),
                           novelty = as_ex(rr_layer(v)), index = TRUE)
  expect_equal(rr$correlation["models", "novelty"], 1)
  expect_true(rr$pairs$same_story)
  expect_equal(terra::values(rr$raster$index)[, 1], stats::ecdf(v)(v))
  out <- gsub("\\s+", " ", paste(capture.output(print(rr)), collapse = " "))
  expect_match(out, "tell much the same story", fixed = TRUE)
  expect_match(out, "Not supplied: coordinates, ignorance, partition",
               fixed = TRUE)
})

test_that("the dominant source is the argmax of the rescaled components", {
  set.seed(3)
  a <- runif(30)
  b <- runif(30)
  cc <- runif(30)
  rr <- reliability_report(ensemble = as_ens(rr_layer(a)),
                           novelty = as_ex(rr_layer(b)),
                           ignorance = as_ign(rr_layer(cc)))
  R <- cbind(stats::ecdf(a)(a), stats::ecdf(b)(b), stats::ecdf(cc)(cc))
  hand <- c("models", "novelty", "ignorance")[max.col(R, "first")]
  dl <- terra::cats(rr$raster$dominant)[[1]]
  got <- dl$dominant[match(terra::values(rr$raster$dominant)[, 1], dl$id)]
  expect_equal(got, hand)
  expect_equal(sum(rr$dominant$share), 1)
  expect_equal(rr$dominant$share[rr$dominant$component == "novelty"],
               mean(hand == "novelty"))
  # without index = TRUE there is no index layer
  expect_false("index" %in% names(rr$raster))
})

test_that("absent components do not shift the result", {
  set.seed(4)
  a <- runif(30)
  b <- runif(30)
  two <- reliability_report(ensemble = as_ens(rr_layer(a)),
                            novelty = as_ex(rr_layer(b)), index = TRUE)
  idx <- terra::values(two$raster$index)[, 1]
  # the mean of the two, not diluted by the three not supplied
  expect_equal(idx, (stats::ecdf(a)(a) + stats::ecdf(b)(b)) / 2)
  again <- reliability_report(ensemble = as_ens(rr_layer(a)),
                              novelty = as_ex(rr_layer(b)), index = TRUE,
                              spread = NULL, partition = NULL)
  expect_equal(terra::values(again$raster), terra::values(two$raster))
  # weights
  w <- reliability_report(ensemble = as_ens(rr_layer(a)),
                          novelty = as_ex(rr_layer(b)), index = TRUE,
                          weights = c(models = 3, novelty = 1))
  expect_equal(terra::values(w$raster$index)[, 1],
               0.75 * stats::ecdf(a)(a) + 0.25 * stats::ecdf(b)(b))
})

test_that("grids are aligned, regions summarised, inputs checked", {
  set.seed(5)
  fine <- rr_layer(runif(120), nr = 10, nc = 12)
  coarse <- terra::aggregate(fine, 2)
  rr <- reliability_report(ensemble = as_ens(fine),
                           ignorance = as_ign(coarse),
                           region = sf::st_as_sfc(sf::st_bbox(c(
                             xmin = 0, xmax = 6, ymin = 0, ymax = 10),
                             crs = 4326)))
  expect_equal(terra::ncell(rr$raster), 120)
  expect_setequal(unique(rr$summary$where), c("area", "region"))
  expect_equal(rr$summary$cells[rr$summary$where == "region"][1], 60)
  expect_s3_class(plot_reliability_report(rr), "ggplot")
  expect_s3_class(plot_reliability_report(rr, "dominant"), "ggplot")
  expect_error(plot_reliability_report(rr, "index"), "index = TRUE")
  f <- tempfile(fileext = ".png")
  plot_reliability_report(rr, "components", file = f)
  expect_true(file.exists(f))
  expect_error(reliability_report(), "at least one")
  expect_error(reliability_report(ensemble = as_ign(fine)), "ensemble_models")
  expect_error(reliability_report(ensemble = as_ens(fine), weights = c(a = 1)),
               "weights")
  tf <- tempfile(fileext = ".tif")
  rf <- reliability_report(ensemble = as_ens(fine), filename = tf)
  expect_true(file.exists(tf))
})
