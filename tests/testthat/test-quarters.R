# Monthly layers from one precipitation and one temperature cycle per cell
# (rows of the matrices are cells, columns the 12 months)
months_raster <- function(m, ncol) {
  r <- terra::rast(nrows = 1, ncols = ncol, xmin = 0, xmax = ncol, ymin = 0,
                   ymax = 1, nlyrs = 12, crs = "EPSG:3857")
  terra::values(r) <- m
  r
}

# two rainy seasons whose sizes change from west to east
two_seasons <- function(nr = 10, nc = 20) {
  r <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 12, ymin = 40,
                   ymax = 48, nlyrs = 12)
  x <- terra::init(r[[1]], "x") / 12
  y <- terra::init(r[[1]], "y")
  season <- sin((1:12 - 4) / 12 * 2 * pi)
  tmean <- terra::rast(lapply(1:12, function(m) 29 - 1.5 * (y - 40) +
                                11 * season[m]))
  spring <- exp(-((1:12 - 3)^2) / 2)
  summer <- exp(-((1:12 - 8)^2) / 2)
  prec <- terra::rast(lapply(1:12, function(m) {
    20 + 90 * (1 - x) * spring[m] + 90 * x * summer[m]
  }))
  list(tmean = tmean, prec = prec)
}

test_that("two exactly equal seasons give a tie and a detected boundary", {
  # wettest quarters FMA (peak in March) and ASO (peak in September);
  # the middle cell has both exactly equal
  base <- c(10, 50, 100, 50, 10, 10, 10, 50, 100, 50, 10, 10)
  p <- rbind(replace(base, 3, 200), base, replace(base, 9, 200))
  t <- matrix(rep(10 + 10 * sin((1:12 - 4) / 12 * 2 * pi), 3), 3,
              byrow = TRUE)
  bq <- bioclim_quarters(months_raster(t, 3), months_raster(p, 3),
                         indices = "bio8")
  q <- terra::values(terra::as.int(bq$quarter))[, 1]
  # ties take the first quarter, as in WorldClim
  expect_equal(q, c(2, 2, 8))
  m <- terra::values(bq$margin)[, 1]
  expect_equal(m, c(100, 0, 100))
  expect_equal(unname(terra::values(bq$relative_margin)[2, 1]), 0)
  s <- bq$summary
  expect_gt(s$switch_rook, 0)
  expect_equal(s$boundary, 2 / 3)            # the middle and the east cell
  expect_equal(s$near_tie, 1 / 3)
  # FMA and ASO are six months apart
  expect_equal(unique(bq$jumps$shift), 6)
  expect_equal(bq$shifts$pairs[6], sum(bq$shifts$pairs))
})

test_that("a single rainy season gives no boundary", {
  skip_on_cran()
  g <- two_seasons()
  summer <- exp(-((1:12 - 7)^2) / 4)
  y <- terra::init(g$prec[[1]], "y")
  prec <- terra::rast(lapply(1:12, function(m) 10 + (y - 30) * 5 *
                               summer[m]))
  bq <- bioclim_quarters(g$tmean, prec)
  expect_true(all(bq$summary$switch_rook == 0))
  expect_true(all(bq$summary$boundary == 0))
  expect_true(all(bq$summary$grade == "none"))
  expect_equal(nrow(bq$jumps), 0)
  out <- paste(capture.output(print(bq)), collapse = " ")
  expect_match(out, "IN SHORT", fixed = TRUE)
  expect_match(gsub("\\s+", " ", out), "does not jump here", fixed = TRUE)
})

test_that("the gradient of two seasons switches once, by five months", {
  skip_on_cran()
  g <- two_seasons()
  bq <- bioclim_quarters(g$tmean, g$prec, indices = c("bio8", "bio18"))
  s <- bq$summary
  b8 <- s[s$index == "bio8", ]
  # spring peak in March -> FMA, summer peak in August -> JAS
  expect_setequal(unique(terra::values(terra::as.int(bq$quarter$bio8))),
                  c(2, 7))
  expect_equal(unique(bq$jumps$shift[bq$jumps$index == "bio8"]), 5)
  # one boundary between two columns: two of the 20 columns lie on it
  expect_equal(b8$boundary, 2 / 20)
  # the jump is far larger than the step between neighbours
  expect_gt(b8$jump_ratio, 5)
  # temperature has one season: bio18 does not switch
  expect_equal(s$switch_rook[s$index == "bio18"], 0)
  # margins are never negative, shifts never above 6
  expect_gte(min(terra::values(bq$margin), na.rm = TRUE), 0)
  rm <- terra::values(bq$relative_margin)
  expect_true(all(rm >= 0 & rm <= 1, na.rm = TRUE))
  expect_true(all(bq$jumps$shift >= 1 & bq$jumps$shift <= 6))
  out <- gsub("\\s+", " ", paste(capture.output(print(bq)), collapse = " "))
  expect_match(out, "temp_wet_weighted", fixed = TRUE)
})

test_that("values match the bioclimatic variables and PET by hand", {
  skip_on_cran()
  g <- two_seasons(6, 8)
  pet <- terra::rast(lapply(1:12, function(m) 50 + 3 * g$tmean[[m]]))
  bq <- bioclim_quarters(g$tmean, g$prec, pet = pet)
  expect_equal(names(bq$value),
               c("bio8", "bio9", "bio18", "bio19", "pet_wettest_quarter",
                 "pet_driest_quarter", "pet_warmest_quarter",
                 "pet_coldest_quarter"))
  ci <- suppressMessages(climate_indices(
    g$tmean + 5, g$tmean - 5, g$prec, tmean = g$tmean,
    indices = c("bio8", "bio9", "bio18", "bio19")))
  for (v in names(ci)) {
    expect_equal(terra::values(bq$value[[v]])[, 1],
                 terra::values(ci[[v]])[, 1], tolerance = 1e-6)
  }
  q <- function(m) ((m - 1 + 0:2) %% 12) + 1
  for (cell in c(1, 20, 48)) {
    p <- as.numeric(g$prec[cell])
    tm <- as.numeric(g$tmean[cell])
    pe <- as.numeric(pet[cell])
    pq <- vapply(1:12, function(m) sum(p[q(m)]), 1)
    tq <- vapply(1:12, function(m) mean(tm[q(m)]), 1)
    v <- function(i) bq$value[[i]][cell][[1]]
    expect_equal(v("pet_wettest_quarter"), mean(pe[q(which.max(pq))]),
                 tolerance = 1e-6)
    expect_equal(v("pet_driest_quarter"), mean(pe[q(which.min(pq))]),
                 tolerance = 1e-6)
    expect_equal(v("pet_coldest_quarter"), mean(pe[q(which.min(tq))]),
                 tolerance = 1e-6)
    # the margin: lead over the best quarter at least 3 months away
    w <- which.max(pq)
    far <- vapply(1:12, function(k) min(abs(k - w), 12 - abs(k - w)), 1) >= 3
    expect_equal(bq$margin$bio8[cell][[1]], max(pq) - max(pq[far]),
                 tolerance = 1e-6)
  }
})

test_that("samples, regions, files and errors", {
  skip_on_cran()
  g <- two_seasons(20, 30)
  bq <- bioclim_quarters(g$tmean, g$prec, indices = "bio8", n_sample = 50,
                         seed = 3,
                         regions = list(x = c(0, 6, 12), y = c(40, 48)))
  bq2 <- bioclim_quarters(g$tmean, g$prec, indices = "bio8", n_sample = 50,
                          seed = 3,
                          regions = list(x = c(0, 6, 12), y = c(40, 48)))
  expect_false(bq$settings$all_cells)
  expect_equal(bq$summary, bq2$summary)
  expect_setequal(bq$summary$region, c("all", "x1_y1", "x2_y1"))
  expect_equal(sum(bq$summary$cells[bq$summary$region != "all"]),
               bq$summary$cells[bq$summary$region == "all"])
  d <- tempfile("bq")
  bioclim_quarters(g$tmean, g$prec, indices = "bio9", path = d,
                   prefix = "x_")
  expect_true(all(file.exists(file.path(d, c("x_quarter_bio9.tif",
                                             "x_margin_bio9.tif")))))
  # files that exist are read, and named
  expect_message(bioclim_quarters(g$tmean, g$prec, indices = "bio9", path = d,
                                  prefix = "x_"), "x_quarter_bio9.tif")
  expect_no_message(bioclim_quarters(g$tmean, g$prec, indices = "bio9",
                                     path = d, prefix = "x_",
                                     overwrite = TRUE))
  expect_error(bioclim_quarters(g$tmean, g$prec,
                                indices = "pet_driest_quarter"), "PET")
  expect_error(bioclim_quarters(g$tmean, g$prec, indices = "bio1"),
               "Unknown index")
  expect_error(bioclim_quarters(g$tmean[[1:11]], g$prec), "12 monthly")
})

test_that("plot_bioclim_quarters draws and saves the maps", {
  skip_on_cran()
  g <- two_seasons()
  bq <- bioclim_quarters(g$tmean, g$prec, indices = c("bio8", "bio9"))
  p <- plot_bioclim_quarters(bq, "bio9", type = "quarter")
  expect_s3_class(p, "ggplot")
  expect_s3_class(plot_bioclim_quarters(bq, type = "margin"), "ggplot")
  f <- tempfile(fileext = ".png")
  expect_message(plot_bioclim_quarters(bq, file = f), "Saved")
  expect_true(file.exists(f))
  expect_error(plot_bioclim_quarters(bq, "bio18"), "must be one of")
})
