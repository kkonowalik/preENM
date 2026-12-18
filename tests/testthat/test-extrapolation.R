test_that("extrapolation_risk matches the definitions", {
  skip_on_cran()
  set.seed(1)
  ref <- cbind(a = runif(300), b = runif(300))
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6, ymin = 0,
                   ymax = 6, nlyrs = 2)
  P <- cbind(a = runif(36, -0.5, 1.5), b = runif(36, -0.5, 1.5))
  P[1, ] <- NA
  terra::values(r) <- P
  names(r) <- c("a", "b")
  ex <- extrapolation_risk(ref, r, mop_share = 0.1)$raster
  expect_equal(names(ex), c("nt1", "nt2", "mop", "n_outside", "most_novel"))
  v <- terra::values(ex)
  expect_true(all(is.na(v[1, ])))
  val <- function(i, k) unname(v[i, k])
  lo <- unname(apply(ref, 2, min))
  hi <- unname(apply(ref, 2, max))
  mu <- unname(colMeans(ref))
  sdv <- unname(apply(ref, 2, sd))
  S <- cov(ref)
  Rs <- scale(ref)
  for (i in 2:36) {
    p <- unname(P[i, ])
    under <- pmin((p - lo) / (hi - lo), 0)
    over <- pmin((hi - p) / (hi - lo), 0)
    expect_equal(val(i, "nt1"), sum(under + over))
    expect_equal(val(i, "n_outside"), sum(p < lo | p > hi))
    expect_equal(val(i, "nt2"), sqrt(mahalanobis(p, mu, S)) /
                   sqrt(max(mahalanobis(ref, mu, S))))
    d <- sqrt(colSums((t(Rs) - (p - mu) / sdv)^2))
    expect_equal(val(i, "mop"), mean(sort(d)[1:30]))
    worst <- unname(which.min(under + over))
    expect_equal(val(i, "most_novel"),
                 if (any(p < lo | p > hi)) worst else NA_real_)
  }
  expect_true(any(v[, "n_outside"] == 2, na.rm = TRUE))
  expect_true(any(v[, "n_outside"] == 0, na.rm = TRUE))
})

test_that("nt2 finds new combinations inside the ranges", {
  set.seed(2)
  a <- runif(500)
  ref <- cbind(a = a, b = a + rnorm(500, 0, 0.03))     # b follows a
  r <- terra::rast(nrows = 1, ncols = 2, nlyrs = 2)
  terra::values(r) <- rbind(c(0.5, 0.5), c(0.1, 0.9))  # usual, unusual
  names(r) <- c("a", "b")
  v <- terra::values(extrapolation_risk(ref, r)$raster)
  expect_equal(v[, "nt1"], c(0, 0))
  expect_lt(v[1, "nt2"], 1)
  expect_gt(v[2, "nt2"], 1)
  expect_gt(v[2, "mop"], v[1, "mop"])
})

test_that("extrapolation_risk takes rasters and checks its input", {
  sim <- simulate_enm_data(seed = 1)
  m <- terra::crop(sim$env, terra::ext(14, 21, 49, 55))
  f <- tempfile(fileext = ".tif")
  ex <- extrapolation_risk(m, sim$env, n_ref = 500, filename = f)$raster
  expect_true(file.exists(f))
  inside <- terra::values(terra::crop(ex$n_outside, m))
  expect_true(all(inside == 0))                 # M itself is not novel
  expect_gt(max(terra::values(ex$n_outside)), 0)
  expect_error(extrapolation_risk(m, sim$env[[1]]), "lacks layer")
  expect_error(extrapolation_risk(m, sim$env, mop_share = 0), "mop_share")
})

# training points on a unit square; a projection grid around it
aoa_fixture <- function(n = 60, seed = 1) {
  set.seed(seed)
  tr <- data.frame(a = runif(n), b = runif(n), obs = 1)
  g <- terra::rast(nrows = 30, ncols = 30, xmin = -1, xmax = 2, ymin = -1,
                   ymax = 2, nlyrs = 2)
  xy <- terra::xyFromCell(g, seq_len(terra::ncell(g)))
  terra::values(g) <- xy
  names(g) <- c("a", "b")
  list(tr = tr, g = g, xy = xy)
}

test_that("the dissimilarity index, its threshold and Shape match by hand", {
  f <- aoa_fixture()
  folds <- rep(1:4, length.out = nrow(f$tr))
  ex <- suppressMessages(extrapolation_risk(f$tr[1:2], f$g, training = f$tr,
                                            folds = folds))
  X <- scale(as.matrix(f$tr[1:2]))
  D <- as.matrix(dist(X))
  diag(D) <- NA
  avg <- mean(rowMeans(D, na.rm = TRUE))
  Dm <- D
  Dm[outer(folds, folds, "==")] <- NA
  tdi <- apply(Dm, 1, min, na.rm = TRUE) / avg
  thr <- min(quantile(tdi, 0.75) + 1.5 * IQR(tdi), max(tdi))
  expect_equal(ex$settings$train_di, unname(tdi))
  expect_equal(ex$settings$threshold, unname(thr))
  # DI and Shape of the projection cells
  P <- scale(f$xy, attr(X, "scaled:center"), attr(X, "scaled:scale"))
  dmin <- apply(P, 1, function(p) min(sqrt(colSums((t(X) - p)^2))))
  v <- terra::values(ex$raster)
  expect_equal(unname(v[, "di"]), dmin / avg, tolerance = 1e-8)
  expect_equal(unname(v[, "aoa"]), as.numeric(dmin / avg <= thr))
  C <- cov(X)
  mah <- function(p) min(sqrt(mahalanobis(X, p, C)))
  base <- mean(sqrt(mahalanobis(X, colMeans(X), C)))
  expect_equal(unname(v[, "shape"]), apply(P, 1, mah) / base * 100,
               tolerance = 1e-8)
})

test_that("equal weights: DI follows the plain multivariate distance", {
  f <- aoa_fixture()
  expect_message(ex <- extrapolation_risk(f$tr[1:2], f$g, training = f$tr),
                 "weighs the same")
  X <- scale(as.matrix(f$tr[1:2]))
  P <- scale(f$xy, attr(X, "scaled:center"), attr(X, "scaled:scale"))
  dmin <- apply(P, 1, function(p) min(sqrt(colSums((t(X) - p)^2))))
  di <- terra::values(ex$raster$di)[, 1]
  expect_equal(cor(di, dmin, method = "spearman"), 1)
  expect_equal(order(di), order(dmin))
})

test_that("a heavier predictor shrinks the AOA along its axis", {
  f <- aoa_fixture()
  eq <- extrapolation_risk(f$tr[1:2], f$g, training = f$tr,
                           weights = c(a = 1, b = 1))
  wa <- extrapolation_risk(f$tr[1:2], f$g, training = f$tr,
                           weights = c(a = 5, b = 1))
  a_eq <- terra::values(eq$raster$aoa)[, 1]
  a_wa <- terra::values(wa$raster$aoa)[, 1]
  # along a (b in the middle of the training range): fewer cells inside
  along_a <- abs(f$xy[, 2] - 0.5) < 0.1
  expect_lt(sum(a_wa[along_a]), sum(a_eq[along_a]))
  # the extent along a, from the cells inside
  span_a <- function(z) diff(range(f$xy[z == 1 & along_a, 1]))
  expect_lt(span_a(a_wa), span_a(a_eq))
  # an importance_stability() result gives the same as its mean shares
  imp <- data.frame(variable = rep(c("a", "b"), 3), importance = c(5, 1),
                    run = rep(1:3, each = 2))
  st <- importance_stability(imp)
  w <- stats::setNames(st$variables$mean_share, st$variables$variable)
  e1 <- extrapolation_risk(f$tr[1:2], f$g, training = f$tr, weights = st)
  e2 <- extrapolation_risk(f$tr[1:2], f$g, training = f$tr, weights = w)
  expect_equal(terra::values(e1$raster$di), terra::values(e2$raster$di))
  expect_error(extrapolation_risk(f$tr[1:2], f$g, training = f$tr,
                                  weights = c(a = 1)), "lacks")
  expect_error(extrapolation_risk(f$tr[1:2], f$g, training = f$tr,
                                  weights = c(a = -1, b = 1)),
               "non-negative")
})

test_that("the training conditions lie wholly inside the AOA", {
  f <- aoa_fixture(n = 49)
  r <- terra::rast(nrows = 7, ncols = 7, nlyrs = 2)
  terra::values(r) <- as.matrix(f$tr[1:2])
  names(r) <- c("a", "b")
  ex <- suppressMessages(extrapolation_risk(f$tr[1:2], r, training = f$tr))
  v <- terra::values(ex$raster)
  expect_true(all(v[, "aoa"] == 1))
  expect_true(all(v[, "di"] == 0))
  expect_true(all(v[, "lpd"] >= 1))
  expect_equal(ex$summary$share[ex$summary$method == "aoa"], 0)
})

test_that("LPD is 0 outside the AOA and counts duplicated points", {
  f <- aoa_fixture()
  ex <- suppressMessages(extrapolation_risk(f$tr[1:2], f$g, training = f$tr))
  v <- terra::values(ex$raster)
  expect_true(all(v[v[, "aoa"] == 0, "lpd"] == 0))
  expect_true(all(v[v[, "aoa"] == 1, "lpd"] >= 1))
  # three more copies of one training point, at a projection cell
  cell <- which.min(rowSums(abs(sweep(f$xy, 2, c(0.55, 0.45)))))
  p <- f$xy[cell, ]
  tr1 <- rbind(f$tr, data.frame(a = p[1], b = p[2], obs = 1))
  tr4 <- rbind(tr1, tr1[rep(nrow(tr1), 3), ])
  l1 <- suppressMessages(extrapolation_risk(f$tr[1:2], f$g, training = tr1))
  l4 <- suppressMessages(extrapolation_risk(f$tr[1:2], f$g, training = tr4))
  expect_gt(terra::values(l4$raster$lpd)[cell, 1],
            terra::values(l1$raster$lpd)[cell, 1])
  expect_gte(terra::values(l4$raster$lpd)[cell, 1], 4)
})

test_that("support: presences only, or with the background", {
  f <- aoa_fixture()
  set.seed(5)
  bg <- data.frame(a = runif(200, -0.5, 1.5), b = runif(200, -0.5, 1.5),
                   obs = 0)
  tr <- rbind(f$tr, bg)
  p <- suppressMessages(extrapolation_risk(f$tr[1:2], f$g, training = tr))
  a <- suppressMessages(extrapolation_risk(f$tr[1:2], f$g, training = tr,
                                           support = "all"))
  expect_equal(p$settings$n_support, 60)
  expect_equal(a$settings$n_support, 260)
  expect_equal(p$settings$support, "presences only")
  expect_equal(a$settings$support, "presences and background")
  # the background widens the support
  expect_gt(sum(terra::values(a$raster$aoa)), sum(terra::values(p$raster$aoa)))
  expect_message(extrapolation_risk(f$tr[1:2], f$g, training = f$tr[1:2],
                                    weights = c(a = 1, b = 1)),
                 "No `obs` column")
  out <- gsub("\\s+", " ", paste(capture.output(print(p)), collapse = " "))
  expect_match(out, "IN SHORT", fixed = TRUE)
  expect_match(out, "presences only", fixed = TRUE)
  expect_match(out, "not a validated error domain", fixed = TRUE)
  expect_match(out, "Disagreement", fixed = TRUE)
  expect_equal(dim(p$disagreement), c(4, 4))
  expect_true(all(diag(p$disagreement) == 0))
  expect_s3_class(plot_extrapolation_risk(p), "ggplot")
  fl <- tempfile(fileext = ".png")
  plot_extrapolation_risk(p, file = fl)
  expect_true(file.exists(fl))
  # without training: ExDet and MOP only
  e0 <- extrapolation_risk(f$tr[1:2], f$g)
  expect_equal(e0$summary$method, c("range", "combination", "mop"))
  expect_equal(dim(e0$disagreement), c(2, 2))
  expect_s3_class(plot_extrapolation_risk(e0), "ggplot")
  expect_error(extrapolation_risk(f$tr[1:2], f$g, training = f$tr[1]),
               "lacks")
})

test_that("every variable out of range, and towards which end", {
  ref <- cbind(a = c(0, 1, 0.5, 0.2, 0.8, 0.3, 0.7, 0.1, 0.9, 0.4, 0.6),
               b = c(0, 1, 0.5, 0.3, 0.7, 0.2, 0.8, 0.9, 0.1, 0.6, 0.4))
  r <- terra::rast(nrows = 1, ncols = 4, nlyrs = 2)
  # inside; a below; b above; a above and b below
  terra::values(r) <- rbind(c(0.5, 0.5), c(-1, 0.5), c(0.5, 2), c(3, -2))
  names(r) <- c("a", "b")
  ex <- extrapolation_risk(ref, r, detail = TRUE)
  v <- terra::values(ex$raster)
  expect_equal(unname(v[, "a_low"]), c(0, 1, 0, 0))
  expect_equal(unname(v[, "a_high"]), c(0, 0, 0, 1))
  expect_equal(unname(v[, "b_low"]), c(0, 0, 0, 1))
  expect_equal(unname(v[, "b_high"]), c(0, 0, 1, 0))
  o <- ex$outside
  expect_equal(o$below[o$variable == "a"], 0.25)
  expect_equal(o$above[o$variable == "a"], 0.25)
  expect_equal(o$below[o$variable == "b"], 0.25)
  expect_equal(o$above[o$variable == "b"], 0.25)
  out <- gsub("\\s+", " ", paste(capture.output(print(ex)), collapse = " "))
  expect_match(out, "Out of range most often", fixed = TRUE)
  # without detail: the table, not the maps
  ex0 <- extrapolation_risk(ref, r)
  expect_false(any(grepl("_low$", names(ex0$raster))))
  expect_equal(ex0$outside, o)
})
