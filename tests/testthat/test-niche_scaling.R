# A projected 40 x 40 grid of 1 km cells (internal to these tests)
scaling_grid <- function() {
  terra::rast(nrows = 40, ncols = 40, xmin = 4e6, xmax = 4.04e6,
              ymin = 3e6, ymax = 3.04e6, crs = "EPSG:3035")
}

# Records at the centres of all cells
cell_records <- function(r) {
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  data.frame(x = xy[, 1], y = xy[, 2])
}

test_that("niche_geometry partitions the generalized variance", {
  set.seed(1)
  X <- cbind(a = rnorm(200), b = rnorm(200))
  X[, 2] <- X[, 2] + 0.6 * X[, 1]
  m <- niche_geometry(X)
  S <- cov(X)
  expect_equal(m[["breadth"]], det(S))
  expect_equal(m[["a"]], var(X[, 1]))
  expect_equal(m[["shape"]], 1 - cor(X)[1, 2]^2)
  expect_equal(m[["breadth"]], m[["a"]] * m[["b"]] * m[["shape"]])
  # three variables: breadth = product of variances times det(R)
  Y <- cbind(X, c = rnorm(200))
  g <- niche_geometry(Y)
  expect_equal(g[["breadth"]], det(cov(Y)))
  expect_equal(g[["shape"]], det(cor(Y)))
  # too few rows, or a constant variable
  expect_true(is.na(niche_geometry(X[1:2, ])[["breadth"]]))
  expect_true(is.na(niche_geometry(cbind(a = 1:5, b = 1))[["breadth"]]))
})

test_that("scaling_metrics gives fold, CV, slopes and contributions", {
  tab <- data.frame(cell_km = c(1, 2, 4), breadth = c(1, 2, 4),
                    v1 = c(1, 2, 2), v2 = c(1, 1, 2), shape = c(1, 1, 1))
  sc <- scaling_metrics(tab, c("breadth", "v1", "v2", "shape"))
  b <- sc[sc$measure == "breadth", ]
  expect_equal(b$fold, 4)
  expect_equal(b$log2_fold, 2)
  expect_equal(b$range_fold, 4)
  expect_equal(b$cv, sd(c(1, 2, 4)) / mean(c(1, 2, 4)))
  expect_equal(b$slope_doubling, 1)                 # doubles per doubling
  expect_equal(b$slope_km, unname(coef(lm(log2(c(1, 2, 4)) ~
                                             c(1, 2, 4)))[2]))
  # the parts sum to the breadth's log2 fold change
  expect_equal(sum(sc$contribution[-1]), 1)
  expect_equal(sc$contribution[sc$measure == "v1"], 0.5)
  expect_equal(sc$contribution[sc$measure == "shape"], 0)
})

test_that("a field constant within 2 x 2 blocks does not change at x2", {
  r <- scaling_grid()
  set.seed(2)
  blk <- function() {
    m <- matrix(rnorm(400), 20, 20)
    m[rep(1:20, each = 2), rep(1:20, each = 2)]
  }
  env <- c(terra::setValues(r, as.vector(t(blk()))),
           terra::setValues(r, as.vector(t(blk()))))
  names(env) <- c("t", "p")
  rec <- cell_records(r)
  ns <- niche_scaling(rec, env, factors = c(1, 2), dedupe = FALSE,
                      coords = c("x", "y"), points_crs = "EPSG:3035",
                      verbose = FALSE)
  expect_equal(ns$table$breadth[2], ns$table$breadth[1], tolerance = 1e-6)
  expect_equal(ns$scaling$fold[1], 1, tolerance = 1e-6)
  # with duplicates removed, one record per 2 x 2 block remains
  nd <- niche_scaling(rec, env, factors = c(1, 2), coords = c("x", "y"),
                      points_crs = "EPSG:3035", verbose = FALSE)
  expect_equal(nd$table$records, c(1600, 400))
  expect_equal(nd$table$breadth_all, ns$table$breadth, tolerance = 1e-6)
})

test_that("averaging removes fine-scale variation: known variances", {
  r <- scaling_grid()
  set.seed(3)
  b1 <- matrix(rnorm(400), 20, 20)[rep(1:20, each = 2), rep(1:20, each = 2)]
  # a checkerboard of +-1 that sums to zero in every 2 x 2 block
  cb <- outer(1:40, 1:40, function(i, j) ifelse((i + j) %% 2 == 0, 1, -1))
  f1 <- b1 + cb
  b2 <- matrix(rnorm(400), 20, 20)[rep(1:20, each = 2), rep(1:20, each = 2)]
  env <- c(terra::setValues(r, as.vector(t(f1))),
           terra::setValues(r, as.vector(t(b2))))
  names(env) <- c("t", "p")
  ns <- niche_scaling(cell_records(r), env, factors = c(1, 2),
                      dedupe = FALSE, coords = c("x", "y"),
                      points_crs = "EPSG:3035", verbose = FALSE)
  expect_equal(ns$table$t, c(var(as.vector(f1)), var(as.vector(b1))),
               tolerance = 1e-5)
  expect_equal(ns$table$p, rep(var(as.vector(b2)), 2), tolerance = 1e-5)
  # the whole change of the breadth beyond the shape comes from t
  sc <- ns$scaling
  expect_equal(sc$contribution[sc$measure == "p"], 0, tolerance = 1e-5)
  expect_lt(sc$fold[sc$measure == "t"], 1)
})

test_that("the windowed aggregation matches terra::aggregate at the records", {
  r <- scaling_grid()
  set.seed(4)
  env <- c(terra::setValues(r, runif(1600)), terra::setValues(r, runif(1600)))
  names(env) <- c("a", "b")
  # records in one corner of the grid only
  xy <- terra::xyFromCell(r, sample(terra::cellFromRowColCombine(r, 5:17,
                                                                 9:22), 60))
  d <- tempfile()
  w <- terra::ext(terra::vect(xy, crs = "EPSG:3035"))
  for (f in c(3, 4)) {
    g <- aggregate_on_disk(env, f, "average", file.path(d, f), window = w)
    a <- terra::aggregate(env, f, mean, na.rm = TRUE)
    expect_equal(as.matrix(terra::extract(g, xy)),
                 as.matrix(terra::extract(a, xy)), tolerance = 1e-6)
    expect_lt(terra::ncell(g), terra::ncell(a))
  }
  unlink(d, recursive = TRUE)
})

test_that("scale measures do not depend on the units of a variable", {
  sim <- simulate_enm_data(seed = 1, n_presence = 200)
  e2 <- sim$env
  e2[[1]] <- e2[[1]] * 1000
  a <- niche_scaling(sim$presence, sim$env, factors = c(1, 2, 4),
                     verbose = FALSE)
  b <- niche_scaling(sim$presence, e2, factors = c(1, 2, 4),
                     verbose = FALSE)
  expect_equal(a$scaling$fold, b$scaling$fold, tolerance = 1e-6)
  expect_equal(a$scaling$cv, b$scaling$cv, tolerance = 1e-6)
  expect_equal(a$table$shape, b$table$shape, tolerance = 1e-6)
  expect_equal(b$table$breadth / a$table$breadth, rep(1e6, 3),
               tolerance = 1e-6)
})

test_that("thinning runs, print, plots, writing and errors", {
  sim <- simulate_enm_data(seed = 1, n_presence = 200)
  ns <- niche_scaling(sim$presence, sim$env, factors = c(1, 2, 4),
                      thin_km = 15, n_rep = 5, verbose = FALSE)
  expect_s3_class(ns, "niche_scaling")
  expect_equal(nrow(ns$replicates), 5 * 3)
  expect_true(all(c("breadth_lo", "breadth_hi") %in% names(ns$table)))
  expect_true(all(ns$table$breadth_lo <= ns$table$breadth + 1e-12))
  # medians of the runs
  per <- tapply(ns$replicates$breadth, ns$replicates$factor, median)
  expect_equal(unname(ns$table$breadth), unname(as.numeric(per)))
  out <- capture.output(print(ns))
  expect_true(any(grepl("IN SHORT", out)))
  expect_true(any(grepl("not from the literature", out)))
  expect_s3_class(plot_niche_scaling(ns), "ggplot")
  # the caption is wrapped, so that it is not cut off beside the legend
  cap <- strsplit(plot_niche_scaling(ns)$labels$caption, "\n")[[1]]
  expect_true(all(nchar(cap) <= 90))
  expect_s3_class(plot_niche_scaling(ns, type = "ellipses"), "ggplot")
  f <- write_niche_scaling(ns, tempfile("ns"))
  expect_true(all(file.exists(f)))
  expect_equal(nrow(utils::read.csv(f[1])), 3)
  expect_error(niche_scaling(sim$presence, sim$env, vars = "env1"),
               "at least two")
  expect_error(niche_scaling(sim$presence, sim$env, vars = c("env1", "x")),
               "Not in")
  # few records at a coarse grain are flagged
  few <- niche_scaling(sim$presence[1:30, ], sim$env, factors = c(1, 8),
                       min_records = 40,
                       verbose = FALSE)
  expect_true(any(grepl("fewer than", few$notes)))
})

test_that("very large and very small changes are printed readably", {
  # white noise averages out quickly: its variance falls by the number of
  # cells averaged, here 256 per variable
  r <- terra::rast(nrows = 320, ncols = 320, xmin = 0, xmax = 4, ymin = 48,
                   ymax = 52, nlyrs = 2, crs = "EPSG:4326")
  set.seed(1)
  terra::values(r) <- matrix(stats::rnorm(2 * terra::ncell(r)), ncol = 2)
  names(r) <- c("a", "b")
  p <- data.frame(lon = stats::runif(400, 0, 4), lat = stats::runif(400, 48, 52))
  ns <- niche_scaling(p, r, factors = c(1, 4, 16), verbose = FALSE)
  out <- gsub("\\s+", " ", paste(capture.output(print(ns)), collapse = " "))
  short <- sub("factor cell_km.*", "", out)
  expect_false(grepl("0\\.00 times", short))
  expect_match(short, "it is 1/[0-9 ]+ of the breadth")
  expect_match(short, "Its variance becomes 1/[0-9 ]+ of the value")
})
