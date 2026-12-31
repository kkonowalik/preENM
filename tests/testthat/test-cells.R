r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 40,
                 ymax = 50, vals = 1, crs = "EPSG:4326")
r2 <- r
r2[terra::cellFromXY(r2, cbind(5.5, 45.5))] <- NA
stack <- c(r, r2)

test_that("thin_by_cell keeps one record per cell and centres it", {
  pts <- data.frame(lon = c(0.2, 0.7, 3.3, 5.5, 20),
                    lat = c(40.2, 40.6, 43.3, 45.5, 45),
                    source = c("GBIF", "own", "GBIF", "GBIF", "GBIF"))
  th <- suppressMessages(thin_by_cell(pts, stack))
  expect_equal(nrow(th), 2)               # 0.2/0.7 share a cell; 5.5 NA; 20 out
  expect_equal(th$source[1], "GBIF")      # first in input order wins
  expect_equal(th$lon, c(0.5, 3.5))
  expect_equal(th$lat_orig, c(40.2, 43.3))
  thp <- suppressMessages(thin_by_cell(pts, stack, priority = c("own",
                                                                "GBIF")))
  expect_equal(thp$source[thp$cell == th$cell[1]], "own")
  expect_equal(thp$lon_orig[thp$source == "own"], 0.7)
  nc <- suppressMessages(thin_by_cell(pts, stack, centre = FALSE))
  expect_equal(nc$lon, c(0.2, 3.3))
  expect_error(suppressMessages(thin_by_cell(pts, r, priority = "own",
                                             priority_col = "x")), "not found")
})

test_that("thin_by_cell works per species and with projected rasters", {
  pts <- data.frame(species = c("a", "b", "a"), lon = c(0.2, 0.3, 0.4),
                    lat = c(40.2, 40.3, 40.4))
  th <- suppressMessages(thin_by_cell(pts, r))
  expect_equal(sort(th$species), c("a", "b"))
  rp <- terra::project(r, "EPSG:3035")
  thp <- suppressMessages(thin_by_cell(pts, rp))
  expect_true(all(abs(thp$lon) <= 180))    # output in lon/lat
  expect_equal(nrow(thp), 2)
})

test_that("sample_background draws valid, distinct, reproducible cells", {
  bg <- suppressMessages(sample_background(stack, n = 30, n_sets = 3,
                                           seed = 1))
  expect_equal(as.vector(table(bg$set)), c(30, 30, 30))
  expect_false(any(duplicated(bg[c("set", "cell")])))
  bad <- terra::cellFromXY(stack, cbind(5.5, 45.5))
  expect_false(bad %in% bg$cell)          # NA in one layer: never drawn
  bg2 <- suppressMessages(sample_background(stack, n = 30, n_sets = 3,
                                            seed = 1))
  expect_equal(bg, bg2)
  expect_false(identical(bg$cell[bg$set == 1], bg$cell[bg$set == 2]))
  # excluding presence cells, by thin_by_cell output or coordinates
  th <- suppressMessages(thin_by_cell(data.frame(lon = 0.5, lat = 40.5), r))
  b3 <- suppressMessages(sample_background(r, n = 99, exclude = th, seed = 2))
  expect_false(th$cell %in% b3$cell)
  b4 <- suppressMessages(sample_background(r, n = 99, seed = 2,
                                           exclude = data.frame(lon = 0.5,
                                                                lat = 40.5)))
  expect_equal(sort(b3$cell), sort(b4$cell))
  expect_warning(suppressMessages(sample_background(r, n = 500)),
                 "Fewer valid cells")
})

test_that("thin_by_cell handles merged tables with extra coordinate columns", {
  own <- data.frame(lon = c(0.4, 3.4), lat = c(40.4, 43.4))
  gb <- data.frame(decimalLongitude = c(0.45, 7.5), decimalLatitude = c(40.45, 47.5))
  m <- suppressMessages(merge_occurrences(own = own, GBIF = gb))
  th <- suppressMessages(thin_by_cell(m, r, priority = c("own", "GBIF")))
  expect_equal(nrow(th), 3)
  expect_equal(th$source, c("own", "own", "GBIF"))
  bad <- rbind(m[1, ], m)
  bad$lon[1] <- NA
  expect_message(thin_by_cell(bad, r), "Without coordinates: 1")
})

test_that("envstrat background evens the environmental bins", {
  # one gradient where 90% of the area has nearly the same climate
  g <- terra::rast(nrows = 100, ncols = 100, xmin = 0, xmax = 10, ymin = 40,
                   ymax = 50, crs = "EPSG:4326")
  x <- terra::crds(g, na.rm = FALSE)[, 1]
  v1 <- ifelse(x < 9, x / 100, x - 8)
  env <- c(terra::setValues(g, v1),
           terra::setValues(g, v1 + stats::rnorm(length(v1), 0, 0.001)))
  names(env) <- c("a", "b")
  uni <- suppressMessages(sample_background(env, n = 1000, seed = 1))
  es <- suppressMessages(sample_background(env, n = 1000, seed = 1,
                                           method = "envstrat",
                                           env_axes = 1, env_total_bins = 10,
                                           env_min_bin = 1))
  expect_true("bin" %in% names(es))
  expect_gt(mean(es$lon > 9), 2 * mean(uni$lon > 9))
  info <- attr(es, "background")
  expect_equal(info$method, "envstrat")
  expect_equal(info$n_axes, 1)
  es2 <- suppressMessages(sample_background(env, n = 1000, seed = 1,
                                            method = "envstrat",
                                            env_axes = 1, env_total_bins = 10,
                                            env_min_bin = 1))
  expect_equal(es$cell, es2$cell)
  expect_equal(anyDuplicated(es$cell), 0)
})

test_that("effort and enveffort backgrounds follow recording effort", {
  sim <- simulate_enm_data(seed = 1)
  eff <- terra::init(sim$env[[1]], "x")
  eff <- (eff - terra::global(eff, "min")[[1]])^3
  ux <- suppressMessages(sample_background(sim$env, n = 300, seed = 2))
  ef <- suppressMessages(sample_background(sim$env, n = 300, seed = 2,
                                           method = "effort", effort = eff,
                                           effort_floor = 0))
  expect_gt(mean(ef$lon), mean(ux$lon))
  ee <- suppressMessages(sample_background(sim$env, n = 300, seed = 2,
                                           method = "enveffort", effort = eff,
                                           env_axes = 2,
                                           env_total_bins = 100))
  es <- suppressMessages(sample_background(sim$env, n = 300, seed = 2,
                                           method = "envstrat", env_axes = 2,
                                           env_total_bins = 100))
  expect_true("bin" %in% names(ee))
  # within the same bins, cells with more effort are preferred
  set.seed(4)
  eff2 <- terra::init(sim$env[[1]], function(n) stats::rexp(n)^2)
  ee2 <- suppressMessages(sample_background(sim$env, n = 300, seed = 2,
                                            method = "enveffort",
                                            effort = eff2, env_axes = 2,
                                            env_total_bins = 100))
  e_of <- function(b) mean(terra::extract(eff2, cbind(b$lon, b$lat))[[1]])
  expect_gt(e_of(ee2), 1.5 * e_of(es))
  expect_equal(length(unique(ee2$bin)), length(unique(es$bin)),
               tolerance = 0.1)
  expect_error(suppressMessages(sample_background(sim$env, method = "effort")),
               "needs an `effort`")
})

test_that("target-group background reproduces the density of the records", {
  r <- terra::rast(nrows = 100, ncols = 100, xmin = 0, xmax = 10, ymin = 40,
                   ymax = 50, vals = 1)
  set.seed(1)
  tg <- data.frame(lon = 10 * stats::rbeta(3000, 1, 3),
                   lat = stats::runif(3000, 40, 50))
  bands <- function(v) as.vector(table(cut(v, 0:10)))
  bg <- suppressMessages(sample_background(r, n = 2000, seed = 1,
                                           method = "target_group",
                                           target = tg))
  expect_gt(stats::cor(bands(bg$lon), bands(tg$lon)), 0.95)
  # cells without target records are never drawn (bandwidth 0, floor 0)
  tc <- unique(terra::cellFromXY(r, as.matrix(tg)))
  expect_true(all(bg$cell %in% tc))
  # kernel smoothing keeps the gradient but reaches empty cells
  bg2 <- suppressMessages(sample_background(
    r, n = 2000, seed = 1, method = "target_group", target = tg,
    target_bandwidth_km = 30))
  expect_gt(stats::cor(bands(bg2$lon), bands(tg$lon)), 0.9)
  expect_equal(attr(bg2, "background")$target$bandwidth_km, 30)
  # a raster of counts works like records
  cnt <- terra::rasterize(as.matrix(tg), r, fun = "length", background = 0)
  bg3 <- suppressMessages(sample_background(
    r, n = 2000, seed = 1, method = "target_group", target = cnt))
  expect_gt(stats::cor(bands(bg3$lon), bands(tg$lon)), 0.95)
  expect_error(sample_background(r, n = 100, method = "target_group"),
               "target")
})

test_that("observer weighting follows the observers of the focal species", {
  r <- terra::rast(nrows = 50, ncols = 100, xmin = 0, xmax = 10, ymin = 45,
                   ymax = 50, vals = 1)
  set.seed(2)
  # observer A records only in the west, observer B only in the east
  tg <- data.frame(lon = c(stats::runif(500, 0, 5), stats::runif(500, 5, 10)),
                   lat = stats::runif(1000, 45, 50),
                   recordedBy = rep(c("A", "B"), each = 500))
  # the focal species was reported only by A
  pres <- data.frame(lon = stats::runif(20, 0, 5),
                     lat = stats::runif(20, 45, 50), recordedBy = "A")
  bg <- suppressMessages(sample_background(
    r, n = 500, seed = 1, method = "target_group", target = tg,
    target_observer = "recordedBy", presences = pres,
    target_bandwidth_km = 20))
  expect_gt(mean(bg$lon < 5.5), 0.95)
  expect_equal(attr(bg, "background")$target$observers, 1)
  expect_error(sample_background(r, n = 100, method = "target_group",
                                 target = tg, target_observer = "recordedBy"),
               "presences")
})

test_that("target density can be stratified by environment", {
  sim <- simulate_enm_data(seed = 1)
  set.seed(3)
  tg <- data.frame(lon = stats::runif(2000, 14, 24),
                   lat = stats::runif(2000, 49, 55))
  bg <- suppressMessages(sample_background(
    sim$env, n = 500, seed = 1, method = "target_group", target = tg,
    target_stratify = TRUE, env_total_bins = 100))
  expect_true("bin" %in% names(bg))
  expect_true(attr(bg, "background")$target$stratify)
})

test_that("aggregation background follows the presences in both spaces", {
  sim <- simulate_enm_data(seed = 1, n_presence = 60)
  pres <- sim$presence[sim$presence$lon < 17, ]
  bg <- suppressMessages(sample_background(sim$env, n = 500,
                                           method = "aggregation",
                                           presences = pres, seed = 1))
  u <- suppressMessages(sample_background(sim$env, n = 500, seed = 1))
  expect_gt(mean(bg$lon < 17), 2 * mean(u$lon < 17))
  expect_equal(attr(bg, "background")$aggregation$k, 1)
  expect_error(sample_background(sim$env, n = 10, method = "aggregation"),
               "presences")
  # k = 0: the weight depends on the environment only, so cells with the
  # same values get the same weight wherever they are
  r <- terra::rast(nrows = 10, ncols = 20, xmin = 0, xmax = 20, ymin = 40,
                   ymax = 50, crs = "EPSG:4326")
  v <- rep(c(1, 2), each = 100)           # north half 1, south half 2
  env <- c(terra::rast(r, vals = v), terra::rast(r, vals = v))
  names(env) <- c("a", "b")
  pres2 <- data.frame(lon = c(1.5, 2.5, 3.5), lat = c(48.5, 48.5, 47.5))
  cells <- terra::cellFromXY(r, cbind(c(1.5, 18.5), c(49.5, 49.5)))
  w0 <- aggregation_weights(env, cells, pres2, k = 0, r_km = NULL,
                            log_vars = character(0))$weight
  expect_equal(w0[1], w0[2])
  w1 <- aggregation_weights(env, cells, pres2, k = 1, r_km = NULL,
                            log_vars = character(0))$weight
  expect_gt(w1[1], w1[2])                 # nearer the presences
})

test_that("background thickening draws in proportion to presences nearby", {
  skip_on_cran()
  r <- terra::rast(nrows = 300, ncols = 300, xmin = 0, xmax = 3e5, ymin = 0,
                   ymax = 3e5, crs = "EPSG:3035")
  r <- c(terra::init(r, "x"), terra::init(r, "y"))
  names(r) <- c("a", "b")
  # nine presences at A, one at B, 250 km apart; radius 30 km: the cells
  # around A weigh nine times as much as those around B, none elsewhere
  pres <- terra::vect(data.frame(x = c(rep(6e4, 9), 2.4e5),
                                y = c(rep(6e4, 9), 2.4e5)),
                     geom = c("x", "y"), crs = "EPSG:3035")
  bg <- suppressMessages(sample_background(r, n = 400, method = "thickening",
                                           presences = pres,
                                           thickening_km = 30, seed = 1,
                                           crs = "EPSG:3035"))
  dA <- sqrt((bg$lon - 6e4)^2 + (bg$lat - 6e4)^2)
  dB <- sqrt((bg$lon - 2.4e5)^2 + (bg$lat - 2.4e5)^2)
  expect_true(all(dA <= 30500 | dB <= 30500))
  expect_equal(mean(dA <= 30500), 0.9, tolerance = 0.05)
  info <- attr(bg, "background")$thickening
  expect_equal(info$radius_km, 30)
  expect_equal(info$n_presences, 10)
  # default radius from the semivariograms of the layers
  bg2 <- suppressMessages(sample_background(r, n = 50, method = "thickening",
                                            presences = pres, seed = 1,
                                            crs = "EPSG:3035"))
  i2 <- attr(bg2, "background")$thickening
  expect_true(is.finite(i2$radius_km) && i2$radius_km > 0)
  expect_match(i2$radius_from, "semivariogram")
  expect_error(sample_background(r, 10, method = "thickening"), "presences")
})

test_that("sample_background asks for a positive number of points", {
  sim <- simulate_enm_data(seed = 1)
  expect_error(sample_background(sim$env, n = 0), "positive number")
})

test_that("observer weights ignore presences without coordinates", {
  sim <- simulate_enm_data(seed = 1, n_presence = 40)
  p <- cbind(sim$presence, recordedBy = rep(c("a", "b"), c(10, 30)))
  tg <- cbind(sim$absence, recordedBy = rep(c("a", "b"), length.out =
                                              nrow(sim$absence)))
  r <- sim$env[[1]]
  dens <- function(d) target_density(r, valid_cells(r), tg, 0, "recordedBy",
                                     d)$density
  q <- rbind(p[rep(1, 25), ], p)
  q$lon[1:25] <- NA
  expect_equal(dens(q), dens(p))
})

test_that("a missing species column is reported", {
  sim <- simulate_enm_data(seed = 1, n_presence = 40)
  d <- rbind(cbind(sim$presence, Species = "a"),
             cbind(sim$presence, Species = "b"))
  q <- function(...) suppressMessages(thin_by_cell(...))
  expect_warning(x <- q(d, sim$env), "use by = \"Species\"")
  one <- suppressMessages(thin_by_cell(sim$presence, sim$env))
  expect_equal(nrow(x), nrow(one))
  expect_equal(nrow(q(d, sim$env, by = "Species")), 2 * nrow(one))
  expect_error(q(d, sim$env, by = "taxon"), "`taxon` \\(`by`\\) not found")
  expect_no_warning(q(d, sim$env, by = NULL))
  expect_message(thin_by_cell(sim$presence, sim$env), "as one species")
  # sf input gives the same records
  s <- sf::st_as_sf(d, coords = c("lon", "lat"), crs = 4326)
  expect_equal(q(s, sim$env, by = "Species")$cell,
               q(d, sim$env, by = "Species")$cell)
})

test_that("a uniform background follows the area of the cells", {
  r <- terra::rast(nrows = 160, ncols = 360, xmin = -180, xmax = 180,
                   ymin = -80, ymax = 80, crs = "EPSG:4326", vals = 1)
  # area above 60 degrees, on a sphere cut at 80 degrees
  truth <- 1 - sin(pi / 3) / sin(80 * pi / 180)
  high <- function(...) mean(abs(suppressMessages(
    sample_background(r, seed = 1, ...))$lat) > 60)
  expect_equal(high(n = 4000), truth, tolerance = 0.15)    # by rejection
  expect_equal(high(n = 8000), truth, tolerance = 0.15)    # by weights
  expect_equal(high(n = 4000, area_weighted = FALSE), 0.25, tolerance = 0.1)
  b <- suppressMessages(sample_background(r, n = 4000, seed = 1))
  expect_equal(anyDuplicated(b$cell), 0)
  expect_equal(nrow(b), 4000)
  # a projected raster: the points are those of equal cells
  p <- terra::rast(nrows = 50, ncols = 50, xmin = 0, xmax = 5e5, ymin = 0,
                   ymax = 5e5, crs = "EPSG:3035", vals = 1)
  expect_identical(
    suppressMessages(sample_background(p, 100, seed = 1))$cell,
    suppressMessages(sample_background(p, 100, seed = 1,
                                       area_weighted = FALSE))$cell)
})

test_that("an effort raster or target group is never ignored silently", {
  sim <- simulate_enm_data(seed = 1)
  west <- terra::init(sim$truth, "x") < 17
  effort <- west * 1000
  share <- function(b) mean(b$lon < 17)
  draw <- function(...) {
    suppressMessages(sample_background(sim$env, n = 500, seed = 1, ...))
  }
  # without `method`, the effort raster decides; all of it lies in the west
  expect_message(sample_background(sim$env, n = 500, effort = effort, seed = 1),
                 'method = "effort"', fixed = TRUE)
  expect_equal(draw(effort = effort), draw(effort = effort, method = "effort"))
  expect_gt(share(draw(effort = effort)), 0.95)
  expect_lt(share(draw()), 0.4)
  # the same for a target group
  target <- data.frame(lon = runif(300, 14.1, 16.9), lat = runif(300, 49.1, 54.9))
  expect_equal(draw(target = target),
               draw(target = target, method = "target_group"))
  # stated methods that cannot use what is given
  expect_warning(draw(effort = effort, method = "uniform"), "`effort` is not used")
  expect_warning(draw(target = target, method = "envstrat"),
                 "`target` is not used")
  expect_error(draw(effort = effort, target = target), "Choose `method`")
  expect_no_warning(draw(effort = effort, method = "enveffort"))
})

test_that("bias_sensitivity() reports the shift of an effort background", {
  sim <- simulate_enm_data(seed = 1)
  effort <- (terra::init(sim$truth, "x") < 17) * 1000
  bs <- bias_sensitivity(sim$presence, sim$env, thin = "none", bg_n = 500,
                         background = list(uniform = list(),
                                           effort = list(effort = effort)),
                         n_null = 0, total_bins = 400, seed = 1,
                         verbose = FALSE)
  b <- bs$backgrounds
  expect_equal(b$bg_shift[b$bg_method == "uniform"], 0)
  expect_gt(b$bg_shift[b$bg_method == "effort"], 0.4)
})

test_that("the default effort floor suits counts and shares alike", {
  sim <- simulate_enm_data(seed = 1)
  # accessibility between 0 and 1, high in the west
  share <- (terra::init(sim$truth, "x") < 17) * 0.9 + 0.001
  draw <- function(e, ...) {
    suppressMessages(sample_background(sim$env, n = 400, method = "effort",
                                       effort = e, seed = 1, ...))
  }
  west <- function(b) mean(b$lon < 17)
  # proportional sampling would put 99.7% in the west
  expect_gt(west(draw(share)), 0.95)
  expect_equal(attr(draw(share), "background")$effort[["floor"]], 0.00901,
               tolerance = 1e-6)
  # the unit of the layer hardly matters any more
  expect_gt(west(draw(share)) , west(draw(share * 100)) - 0.03)
  # counts keep the floor of 1, also when no cell has more than one record
  count <- (terra::init(sim$truth, "x") < 17) * 1
  expect_equal(attr(draw(count), "background")$effort[["floor"]], 1)
  expect_equal(attr(draw(count * 50), "background")$effort[["floor"]], 1)
  # a stated floor is used as given
  expect_equal(attr(draw(share, effort_floor = 1), "background")$effort[["floor"]], 1)
  expect_error(draw(share, effort_floor = -1), "effort_floor")
})
