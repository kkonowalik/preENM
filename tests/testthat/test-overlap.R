# Niche overlap

overlap_env <- function() {
  r <- terra::rast(nrows = 60, ncols = 60, xmin = 0, xmax = 6, ymin = 45,
                   ymax = 51, crs = "EPSG:4326")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  set.seed(1)
  env <- c(terra::rast(r, vals = xy[, 1] * 3),
           terra::rast(r, vals = xy[, 2] - 45),
           terra::rast(r, vals = xy[, 1] + xy[, 2] + rnorm(nrow(xy), 0, 0.2)))
  names(env) <- c("temp", "rain", "mix")
  env
}
pts <- function(n, x, y, group, seed) {
  set.seed(seed)
  data.frame(lon = runif(n, x[1], x[2]), lat = runif(n, y[1], y[2]),
             group = group)
}

test_that("identical record sets give D = 1 and no dynamics", {
  env <- overlap_env()
  a <- pts(80, c(0.5, 3), c(46, 49), "a", 1)
  rec <- rbind(a, transform(a, group = "b"))
  no <- niche_overlap(rec, env, n_rep = 0)
  expect_equal(no$pairs$D, 1)
  expect_equal(no$pairs$I, 1)
  expect_equal(no$pairs$expansion, 0)
  expect_equal(no$pairs$unfilling, 0)
  # a named list gives the same as a grouping column
  nl <- niche_overlap(list(a = a, b = a), env, n_rep = 0)
  expect_equal(nl$pairs$D, 1)
})

test_that("disjoint environments give D near 0; tests reject", {
  env <- overlap_env()
  rec <- rbind(pts(60, c(0.2, 1.2), c(45.2, 46.5), "cold_dry", 2),
               pts(60, c(4.8, 5.8), c(49.5, 50.8), "warm_wet", 3))
  no <- niche_overlap(rec, env, n_rep = 49, seed = 1)
  expect_lt(no$pairs$D, 0.05)
  expect_lt(no$pairs$eq_p_lower, 0.05)
  expect_lt(no$pairs$eq_ses, -2)
  # both are less similar than random points of the other's range
  expect_lt(no$pairs$sim12_p_lower, 0.05)
  expect_output(print(no), "not equivalent")
  expect_output(print(no), "no or very limited overlap")
})

test_that("a random split of one set is not rejected", {
  skip_on_cran()
  env <- overlap_env()
  rec <- pts(160, c(0.5, 4), c(46, 50), "x", 4)
  set.seed(5)
  rec$group <- sample(c("x", "y"), nrow(rec), replace = TRUE)
  no <- niche_overlap(rec, env, n_rep = 99, seed = 2)
  expect_gt(no$pairs$D, 0.6)
  # the test is calibrated: random splits are rejected about 5% of the time
  p <- vapply(1:20, function(k) {
    set.seed(100 + k)
    rec$group <- sample(c("x", "y"), nrow(rec), replace = TRUE)
    niche_overlap(rec, env, n_rep = 39, seed = k,
                  tests = "equivalency")$pairs$eq_p_lower
  }, numeric(1))
  expect_lte(mean(p < 0.05), 0.15)
})

test_that("breadth, expansion and unfilling move as expected", {
  env <- overlap_env()
  narrow <- pts(80, c(2, 3), c(47, 48), "narrow", 6)
  wide <- pts(80, c(0.5, 5.5), c(45.5, 50.5), "wide", 7)
  no <- niche_overlap(rbind(narrow, wide), env, n_rep = 0)
  g <- no$groups
  expect_gt(g$breadth_B2[g$group == "wide"],
            g$breadth_B2[g$group == "narrow"])
  # relative to the narrow group, the wide one expands; nothing is unfilled
  p <- no$pairs
  expect_equal(c(p$group1, p$group2), c("narrow", "wide"))
  expect_gt(p$expansion, 0.3)
  expect_lt(p$unfilling, 0.05)
  expect_equal(p$expansion + p$stability, 1)
  # Levins B2 by hand: uniform occupancy over n cells = 1, one cell = 0
  expect_equal(levins_b2(matrix(1, 3, 3), matrix(TRUE, 3, 3)), 1)
  expect_equal(levins_b2(diag(c(1, 0, 0)), matrix(TRUE, 3, 3)), 0)
})

test_that("raw space, backgrounds per group and prediction overlap", {
  skip_on_cran()
  env <- overlap_env()
  rec <- rbind(pts(50, c(0.5, 2.5), c(46, 48), "a", 8),
               pts(50, c(2, 4), c(47, 49), "b", 9))
  raw <- niche_overlap(rec, env, space = "raw", vars = c("temp", "rain"),
                       n_rep = 0)
  expect_equal(raw$space$axes, c("temp", "rain"))
  areas <- list(a = terra::vect("POLYGON ((0 45, 3 45, 3 49, 0 49, 0 45))",
                                crs = "EPSG:4326"),
                b = terra::vect("POLYGON ((1.5 46, 4.5 46, 4.5 50, 1.5 50, 1.5 46))",
                                crs = "EPSG:4326"))
  bg <- niche_overlap(rec, env, background = areas, n_rep = 0)
  expect_equal(bg$settings$background, "given")
  expect_true(all(bg$groups$n_background > 100))
  # geographic overlap of predictions: identical layers -> 1, 1, 1
  s <- c(env[["temp"]], env[["temp"]])
  names(s) <- c("a", "b")
  po <- prediction_overlap(s / 20)
  expect_equal(c(po$D, po$I, po$rho), c(1, 1, 1))
  # two cells by hand: p1 = (0.25, 0.75), p2 = (0.75, 0.25): D = 0.5
  r2 <- terra::rast(nrows = 1, ncols = 2, vals = c(1, 3))
  r3 <- terra::rast(nrows = 1, ncols = 2, vals = c(3, 1))
  po2 <- prediction_overlap(c(r2, r3))
  expect_equal(po2$D, 0.5)
  expect_equal(po2$I, 1 - 0.5 * 2 * (sqrt(0.75) - sqrt(0.25))^2)
  no <- niche_overlap(rec, env, n_rep = 0, predictions = s / 20)
  expect_equal(no$pairs$geo_D, 1)
  expect_s3_class(plot_niche_overlap(no), "ggplot")
  f <- tempfile(fileext = ".png")
  plot_niche_overlap(no, file = f)
  expect_true(file.exists(f))
  expect_error(niche_overlap(rec[rec$group == "a", ], env), "two groups")
})

test_that("overlap_scenarios reports robust and fragile verdicts", {
  skip_on_cran()
  env <- overlap_env()
  rec <- rbind(pts(60, c(0.2, 1.2), c(45.2, 46.5), "a", 10),
               pts(60, c(4.8, 5.8), c(49.5, 50.8), "b", 11))
  os <- overlap_scenarios(rec, env, thin_km = c(0, 20), grids = c(40, 80),
                          spaces = "pca", n_rep = 19, seed = 1)
  expect_equal(nrow(os$results), 4)
  expect_true(all(os$robustness$robust))
  expect_output(print(os), "robust to these choices")
  # a choice that decides the verdict is named
  near <- rbind(pts(60, c(1, 3), c(46, 48), "a", 12),
                pts(60, c(1.3, 3.3), c(46.3, 48.3), "b", 13))
  bgs <- list(whole = NULL,
              tiny = terra::vect("POLYGON ((1 46, 3.3 46, 3.3 48.3, 1 48.3, 1 46))",
                                 crs = "EPSG:4326"))
  os2 <- overlap_scenarios(near, env, backgrounds = bgs, spaces = "pca",
                           thin_km = 0, grids = 60, n_rep = 19, seed = 1)
  expect_equal(os2$settings$varying, "background")
  expect_error(overlap_scenarios(rec, env, backgrounds = list(NULL)),
               "named list")
})

test_that("records as sf without a CRS give the same scenarios", {
  skip_on_cran()
  env <- overlap_env()
  rec <- rbind(pts(60, c(0.2, 1.2), c(45.2, 46.5), "a", 10),
               pts(60, c(4.8, 5.8), c(49.5, 50.8), "b", 11))
  xy <- names(rec)[1:2]
  rec_sf <- sf::st_as_sf(rec, coords = xy)
  a <- overlap_scenarios(rec, env, thin_km = 0, grids = 40, spaces = "pca",
                         n_rep = 9, seed = 1)
  b <- overlap_scenarios(rec_sf, env, thin_km = 0, grids = 40,
                         spaces = "pca", n_rep = 9, seed = 1)
  expect_equal(b$results$D, a$results$D)
})

test_that("truncate: disjoint niches give D = 0; it lowers D of identical niches", {
  skip_on_cran()
  set.seed(1)
  Sb <- cbind(stats::runif(4000), stats::runif(4000))
  ext <- c(0, 1, 0, 1)
  box <- function(n, x0, x1) cbind(stats::runif(n, x0, x1),
                                   stats::runif(n, 0.2, 0.8))
  s1 <- box(60, 0.05, 0.35)
  s2 <- box(60, 0.65, 0.95)
  full <- overlap_DI(group_density(s1, Sb, ext, 80, 0.05),
                     group_density(s2, Sb, ext, 80, 0.05), TRUE)
  cut <- overlap_DI(group_density(s1, Sb, ext, 80, 0.05, TRUE),
                    group_density(s2, Sb, ext, 80, 0.05, TRUE), TRUE)
  expect_gt(full[["D"]], 0)
  expect_equal(cut[["D"]], 0)
  # the same distribution: truncation removes shared tails, so D falls
  d <- replicate(20, {
    a <- box(50, 0.2, 0.8)
    b <- box(50, 0.2, 0.8)
    c(overlap_DI(group_density(a, Sb, ext, 80, 0.05),
                 group_density(b, Sb, ext, 80, 0.05), TRUE)[["D"]],
      overlap_DI(group_density(a, Sb, ext, 80, 0.05, TRUE),
                 group_density(b, Sb, ext, 80, 0.05, TRUE), TRUE)[["D"]])
  })
  expect_lt(mean(d[2, ]), mean(d[1, ]))
  # niche_overlap() passes it on and reports it
  sim <- simulate_enm_data(seed = 1)
  pres <- sim$presence
  pres$group <- ifelse(pres$lon < 19, "west", "east")
  o0 <- niche_overlap(pres, sim$env, n_rep = 0, seed = 1)
  o1 <- niche_overlap(pres, sim$env, n_rep = 0, seed = 1, truncate = TRUE)
  expect_lte(o1$pairs$D, o0$pairs$D)
  expect_equal(o1$pairs$expansion, o0$pairs$expansion)
  expect_output(print(o1), "truncate = TRUE")
})

test_that("the subtitle of the niche plot is wrapped for long names", {
  sim <- simulate_enm_data(seed = 1)
  pres <- sim$presence
  pres$group <- ifelse(pres$lon < 19, "Abies alba subsp. apennina",
                       "Pinus cembra subsp. sibirica")
  no <- niche_overlap(pres, sim$env, n_rep = 0, seed = 1)
  lines <- strsplit(plot_niche_overlap(no)$labels$subtitle, "\n")[[1]]
  expect_true(all(nchar(lines) <= 70))
  expect_match(paste(lines, collapse = " "), "dashed", fixed = TRUE)
})

test_that("plot_niche_overlap() limits", {
  skip_on_cran()
  sim <- simulate_enm_data(seed = 1)
  pres <- sim$presence
  pres$group <- ifelse(pres$lon < 19, "west", "east")
  o <- niche_overlap(pres, sim$env, n_rep = 0, seed = 1)
  e <- o$space$extent
  lims <- function(p) {
    b <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
    c(b$x.range, b$y.range)
  }
  la <- lims(plot_niche_overlap(o))
  ln <- lims(plot_niche_overlap(o, limits = "niches", margin = 0))
  expect_lte(diff(ln[1:2]), diff(la[1:2]))
  expect_lte(diff(ln[3:4]), diff(la[3:4]))
  manual <- c(-0.5, 0.5, -0.4, 0.4)
  expect_equal(lims(plot_niche_overlap(o, limits = manual)), manual)
  expect_error(plot_niche_overlap(o, limits = "zoom"), "limits")
  # never beyond the grid of the densities
  lw <- lims(plot_niche_overlap(o, margin = 1))
  expect_true(lw[1] >= e[1] - 1e-9 && lw[2] <= e[2] + 1e-9)
})

test_that("prediction_overlap is reproducible whatever the random state", {
  sim <- simulate_enm_data(seed = 1)
  set.seed(10)
  a <- prediction_overlap(sim$models[[1:3]], n_sample = 500)
  set.seed(99)
  b <- prediction_overlap(sim$models[[1:3]], n_sample = 500)
  expect_equal(a, b)
})

test_that("overlap reads sf, projected and incomplete records alike", {
  skip_on_cran()
  sim <- simulate_enm_data(seed = 1, n_presence = 60, n_absence = 80)
  d <- rbind(cbind(sim$presence, group = "p"), cbind(sim$absence, group = "a"))
  s <- sf::st_as_sf(d, coords = c("lon", "lat"), crs = 4326)
  m <- sf::st_coordinates(sf::st_transform(s, 3035))
  no <- function(x, ...) suppressMessages(niche_overlap(
    x, sim$env, n_rep = 2, grid = 50, seed = 1, ...))$pairs
  right <- no(d)
  expect_equal(no(s), right)
  expect_equal(no(data.frame(x = m[, 1], y = m[, 2], group = d$group),
                  points_crs = "EPSG:3035"), right, tolerance = 1e-6)
  os <- function(x, ...) suppressMessages(overlap_scenarios(
    x, sim$env, n_rep = 2, grids = 50, spaces = "pca", thin_km = c(0, 20),
    seed = 1, ...))$results
  right <- os(d)
  expect_equal(right$D[1], no(d)$D[1])
  expect_equal(os(s), right)
  expect_equal(os(data.frame(x = m[, 1], y = m[, 2], group = d$group),
                  points_crs = "EPSG:3035"), right, tolerance = 1e-6)
  q <- d[c(1, seq_len(nrow(d))), ]
  q$lon[1] <- NA
  expect_equal(os(q), right)
})

# Bandwidth, stability and area (after Rahimi & Jung 2026) -----------------------

test_that("a common bandwidth smooths every group alike", {
  env <- overlap_env()
  rec <- rbind(pts(400, c(1, 4), c(46, 50), "many", 1),
               pts(12, c(1, 4), c(46, 50), "few", 2))
  own <- niche_overlap(rec, env, n_rep = 0, n_stability = 0)
  one <- niche_overlap(rec, env, n_rep = 0, n_stability = 0,
                       bandwidth = "common")
  g <- own$groups
  # the reference bandwidth of each group, on axes scaled to 0-1
  e <- own$space$extent
  href <- vapply(own$scores$records, function(S) {
    x <- (S[, 1] - e[1]) / (e[2] - e[1])
    y <- (S[, 2] - e[3]) / (e[4] - e[3])
    sqrt((var(x) + var(y)) / 2) * length(x)^(-1 / 6)
  }, numeric(1))
  expect_equal(g$bandwidth, unname(href))
  expect_gt(g$bandwidth[2], 1.5 * g$bandwidth[1])
  h <- one$groups$bandwidth
  expect_equal(h[1], h[2])
  expect_equal(h[1], exp(mean(log(unname(href)))))
  # a number is used as given
  num <- niche_overlap(rec, env, n_rep = 0, n_stability = 0,
                       bandwidth = 0.07)
  expect_equal(num$groups$bandwidth, c(0.07, 0.07))
  expect_error(niche_overlap(rec, env, n_rep = 0, bandwidth = -1),
               "bandwidth")
})

test_that("records at the edge of the environment do not explode", {
  # uniform environment and niche: the occupancy is about even
  set.seed(1)
  Sb <- cbind(runif(4000), runif(4000)) * 0.6 + 0.2
  So <- cbind(runif(25), runif(25)) * 0.6 + 0.2
  g <- group_density(So, Sb, c(0, 1, 0, 1), 60, 0.05)
  # corrected and uncorrected breadth agree when the environment is even
  expect_gt(levins_b2(g$z_cor, g$Z > 0), 0.5)
  # no environment is claimed far from the background points
  at <- which(g$Z > 0, arr.ind = TRUE)
  expect_true(all((at - 1) / 59 > 0.1 & (at - 1) / 59 < 0.9))
})

test_that("breadth_equal is fair to groups with few records", {
  env <- overlap_env()
  # the same true niche in both groups, 400 and 15 records
  g <- lapply(1:12, function(k) {
    rec <- rbind(pts(400, c(1, 4), c(46, 50), "many", k),
                 pts(15, c(1, 4), c(46, 50), "few", 100 + k))
    niche_overlap(rec, env, n_rep = 0, n_stability = 15, grid = 50,
                  seed = k)$groups
  })
  ratio <- function(v) mean(vapply(g, function(x) x[[v]][2] / x[[v]][1], 1))
  expect_equal(ratio("breadth_equal"), 1, tolerance = 0.08)
  # the smallest group keeps its own breadth
  expect_equal(g[[1]]$breadth_equal[2], g[[1]]$breadth_B2[2])
  # a niche twice as wide is still wider
  rec <- rbind(pts(300, c(1, 2), c(46, 47), "narrow", 1),
               pts(30, c(0.5, 5), c(45.5, 50.5), "wide", 2))
  no <- niche_overlap(rec, env, n_rep = 0, n_stability = 15, seed = 1)
  expect_gt(no$groups$breadth_equal[2], 1.5 * no$groups$breadth_equal[1])
})

test_that("pairs are compared at their own number of records", {
  env <- overlap_env()
  two <- rbind(pts(400, c(1, 4), c(46, 50), "many", 1),
               pts(60, c(1, 4), c(46, 50), "some", 2))
  no <- niche_overlap(two, env, n_rep = 0, n_stability = 40, seed = 1)
  p <- no$pairs
  # the same true niche: the interval holds a ratio of 1
  expect_lt(p$breadth_low, 1)
  expect_gt(p$breadth_high, 1)
  expect_equal(p$breadth_ratio, 1, tolerance = 0.25)
  # a third group with few records changes nothing between the first two
  three <- rbind(two, pts(12, c(2, 3), c(47, 48), "few", 3))
  n3 <- niche_overlap(three, env, n_rep = 0, n_stability = 40, seed = 1)
  cols <- c("breadth_ratio", "breadth_low", "breadth_high")
  expect_equal(n3$pairs[1, cols], p[1, cols])
  # its few records give a wide interval
  width <- log(n3$pairs$breadth_high / n3$pairs$breadth_low)
  expect_gt(width[2], 1.5 * width[1])
  # no interval below 10 records, and none without subsets
  few <- rbind(two[1:400, ], pts(7, c(1, 4), c(46, 50), "few", 4))
  n7 <- niche_overlap(few, env, n_rep = 0, n_stability = 20, seed = 1)
  expect_true(is.na(n7$pairs$breadth_low))
  expect_false(is.na(n7$pairs$breadth_ratio))
  off <- niche_overlap(two, env, n_rep = 0, n_stability = 0, seed = 1)
  expect_true(is.na(off$pairs$breadth_ratio))
})

test_that("a niche known to be broader is reported as broader", {
  env <- overlap_env()
  rec <- rbind(pts(300, c(1, 2), c(46, 47), "narrow", 1),
               pts(30, c(0.5, 5), c(45.5, 50.5), "wide", 2))
  no <- niche_overlap(rec, env, n_rep = 0, n_stability = 40, seed = 1)
  expect_lt(no$pairs$breadth_high, 1)
  expect_output(print(no), "wide\\s+is\\s+broader\\s+than\\s+that\\s+of\\s+narrow")
  same <- rbind(pts(300, c(1, 4), c(46, 50), "a", 5),
                pts(30, c(1, 4), c(46, 50), "b", 6))
  no <- niche_overlap(same, env, n_rep = 0, n_stability = 40, seed = 1)
  expect_output(print(no), "cannot\\s+be\\s+told\\s+apart\\s+in\\s+breadth")
})

test_that("breadth_adjusted uses all records and is less biased", {
  env <- overlap_env()
  g <- lapply(1:12, function(k) {
    rec <- rbind(pts(400, c(1, 4), c(46, 50), "many", k),
                 pts(15, c(1, 4), c(46, 50), "few", 100 + k))
    niche_overlap(rec, env, n_rep = 0, n_stability = 0, grid = 50,
                  seed = k)$groups
  })
  ratio <- function(v) mean(vapply(g, function(x) x[[v]][2] / x[[v]][1], 1))
  expect_lt(abs(log(ratio("breadth_adjusted"))),
            abs(log(ratio("breadth_B2"))) * 0.7)
  # the kernel keeps the variance of the records
  set.seed(1)
  S <- cbind(rnorm(20, 0.5, 0.06), rnorm(20, 0.5, 0.1))
  k <- kernel_grid(shrink_to_mean(S, c(0, 1, 0, 1), 0.08), c(0, 1, 0, 1),
                   200, 0.08)
  at <- seq(0, 1, length.out = 200)
  px <- rowSums(k) / sum(k)
  expect_equal(sum(px * at^2) - sum(px * at)^2, var(S[, 1]),
               tolerance = 0.01)
  # one place only: nothing to shrink
  expect_equal(shrink_to_mean(S[c(1, 1, 1), ], c(0, 1, 0, 1), 0.05),
               S[c(1, 1, 1), ])
})

test_that("the tests use the bandwidth chosen", {
  env <- overlap_env()
  rec <- rbind(pts(150, c(0.2, 1.2), c(45.2, 46.5), "a", 1),
               pts(15, c(4.8, 5.8), c(49.5, 50.8), "b", 2))
  no <- niche_overlap(rec, env, n_rep = 29, seed = 1, bandwidth = "common",
                      n_stability = 0)
  expect_lt(no$pairs$eq_p_lower, 0.05)
  # random splits of identical sets are not rejected
  same <- pts(120, c(1, 4), c(46, 50), "a", 3)
  set.seed(1)
  same$group <- sample(rep(c("a", "b"), c(100, 20)))
  ok <- niche_overlap(same, env, n_rep = 49, seed = 1, bandwidth = "common",
                      n_stability = 0)
  expect_gt(ok$pairs$eq_p_lower, 0.05)
})

test_that("stability and tier show how much of a niche is the kernel", {
  env <- overlap_env()
  rec <- rbind(pts(500, c(0.5, 5), c(45.5, 50.5), "wide", 1),
               pts(12, c(0.5, 5), c(45.5, 50.5), "few", 2),
               data.frame(lon = rep(2.05, 30), lat = rep(47.05, 30),
                          group = "one_cell"))
  no <- niche_overlap(rec, env, n_rep = 0, seed = 1, n_stability = 40)
  g <- no$groups
  v <- env[[1]]
  n_cell <- vapply(g$group, function(k) {
    d <- rec[rec$group == k, ]
    length(unique(terra::cellFromXY(v, as.matrix(d[1:2]))))
  }, numeric(1))
  expect_equal(g$cells, unname(n_cell))
  expect_equal(g$tier, c("A", "C", "D"))
  # one point: the niche is one kernel, and resampling does not change it
  expect_equal(g$kernel_ratio[3], 1, tolerance = 0.1)
  expect_equal(g$stability[3], 1)
  expect_gt(g$kernel_ratio[1], 4)
  expect_gt(g$stability[1], g$stability[2])
  expect_true(all(g$stability_low <= g$stability))
  expect_true(all(g$stability > 0 & g$stability <= 1))
  expect_output(print(no), "position")
  none <- niche_overlap(rec, env, n_rep = 0, n_stability = 0)
  expect_true(all(is.na(none$groups$stability)))
})

test_that("the background counts by area on longitude/latitude grids", {
  r <- terra::rast(nrows = 80, ncols = 40, xmin = 0, xmax = 40, ymin = 0,
                   ymax = 80, crs = "EPSG:4326")
  env <- c(terra::init(r, "y"), terra::init(r, "x"))
  names(env) <- c("lat", "lon")
  rec <- rbind(pts(50, c(5, 35), c(10, 70), "a", 1),
               pts(50, c(5, 35), c(10, 70), "b", 2))
  no <- niche_overlap(rec, env, space = "raw", n_rep = 5, seed = 1,
                      n_stability = 0, grid = 81)
  # mean latitude of the available environment, from the density
  Z <- rowSums(no$densities$a$Z)
  at <- seq(min(terra::values(env[[1]])), max(terra::values(env[[1]])),
            length.out = 81)
  y <- terra::values(env[[1]])[, 1]
  w <- cos(y * pi / 180)
  # (the kernel loses a little at the edge of the space)
  expect_equal(sum(Z * at) / sum(Z), sum(y * w) / sum(w), tolerance = 0.05)
  expect_gt(mean(y) - sum(y * w) / sum(w), 5)
  # an equal-area grid keeps every cell alike
  terra::crs(env) <- "EPSG:3035"
  np <- niche_overlap(rec, env, space = "raw", n_rep = 0, grid = 81,
                      n_stability = 0, points_crs = "EPSG:3035")
  Z <- rowSums(np$densities$a$Z)
  expect_equal(sum(Z * at) / sum(Z), mean(y), tolerance = 0.02)
})

test_that("overlap_scenarios can vary the bandwidth", {
  env <- overlap_env()
  rec <- rbind(pts(60, c(0.2, 1.2), c(45.2, 46.5), "a", 10),
               pts(20, c(4.8, 5.8), c(49.5, 50.8), "b", 11))
  os <- overlap_scenarios(rec, env, thin_km = 0, grids = 50, spaces = "pca",
                          bandwidths = c("group", "common"), n_rep = 19,
                          seed = 1)
  expect_equal(nrow(os$results), 2)
  expect_equal(os$settings$varying, "bandwidth")
  expect_equal(os$results$bandwidth, c("group", "common"))
  expect_output(print(os), "bandwidth")
})

test_that("background points without their group are refused by name", {
  sim <- simulate_enm_data(seed = 1)
  p <- data.frame(sim$presence, group = rep(c("a", "b"), 50))
  expect_error(suppressMessages(niche_overlap(
    p, sim$env, background = sim$absence, n_rep = 2)), "column `group`")
})

test_that("many pairs are summarised in a few sentences, in full on request", {
  # two gradients, one along each axis of the map; a and b share one niche,
  # c is shifted and d lies far from all the others
  r <- terra::rast(xmin = 0, xmax = 20, ymin = 40, ymax = 60, res = 0.2,
                   crs = "EPSG:4326")
  env <- c(terra::init(r, "x"), terra::init(r, "y"))
  names(env) <- c("e1", "e2")
  set.seed(1)
  mk <- function(g, at) data.frame(group = g, lon = rnorm(100, at, 0.8),
                                   lat = rnorm(100, 50, 2))
  occ <- rbind(mk("a", 5), mk("b", 5), mk("c", 7), mk("d", 16))
  no <- niche_overlap(occ, env, space = "raw", n_rep = 0, grid = 40, seed = 1)
  short <- function(...) {
    out <- capture.output(print(no, ...))
    i <- grep("IN SHORT", out)
    j <- which(out == "")
    out[i:(min(j[j > i]) - 1)]
  }
  brief <- paste(short(), collapse = " ")
  expect_lt(length(short()), 25)
  expect_match(brief, "6 pairs")
  expect_match(brief, "most alike are a and b", ignore.case = TRUE)
  expect_match(brief, "all_pairs = TRUE", fixed = TRUE)
  expect_match(brief, "broadest to narrowest", ignore.case = TRUE)
  full <- paste(short(all_pairs = TRUE), collapse = " ")
  expect_match(full, "a vs b")
  expect_match(full, "c vs d")
  expect_no_match(full, "6 pairs")
})
