# Accuracy by class of novelty (after Bennion et al. 2027) -----------------------

# predictions that rank presences above absences up to novelty `good_to` and
# are random beyond it
novelty_table <- function(n = 2000, good_to = 0.5, seed = 1, prev = 0.3) {
  set.seed(seed)
  nov <- stats::runif(n)
  obs <- stats::rbinom(n, 1, prev)
  signal <- ifelse(nov < good_to, 2.5, 0)
  data.frame(obs = obs, nov = nov,
             pred = stats::plogis(signal * (obs - 0.5) + stats::rnorm(n)))
}

test_that("the limit of a model that fails beyond a known novelty is found", {
  d <- novelty_table()
  a <- accuracy_by_novelty(d, "nov", breaks = c(0, 0.25, 0.5, 0.75, 1),
                           n_boot = 100, seed = 1, limits = c(AUC = 0.7))
  cl <- a$classes
  expect_equal(nrow(cl), 4)
  # Gaussian signal of 2.5 SD: AUC = pnorm(2.5 / sqrt(2)) = 0.961
  expect_equal(cl$AUC[1:2], rep(stats::pnorm(2.5 / sqrt(2)), 2),
               tolerance = 0.03)
  expect_equal(cl$AUC[3:4], c(0.5, 0.5), tolerance = 0.1)
  expect_equal(cl$status_AUC, c("works", "works", "fails", "fails"))
  expect_equal(a$limits$usable_to, 0.5)
  # the drop from the best supported to the most novel class
  ch <- a$change[a$change$metric == "AUC", ]
  expect_lt(ch$upper, -0.3)
  expect_output(print(a), "IN SHORT")
})

test_that("metrics of a class are those of its points", {
  d <- novelty_table(600, seed = 2)
  a <- accuracy_by_novelty(d, d$nov, breaks = c(0, 0.5, 1), n_boot = 0,
                           metrics = c("AUC", "TSS", "sensitivity",
                                       "specificity", "Boyce", "MAE", "brier"),
                           threshold = 0.6)
  i <- d$nov <= 0.5
  cl <- a$classes
  expect_equal(cl$n_presence[1], sum(d$obs[i] == 1))
  expect_equal(cl$AUC[1], auc_score(d$obs[i], d$pred[i]))
  expect_equal(cl$TSS[1],
               as.numeric(tss_score(d$obs[i], d$pred[i], threshold = 0.6)))
  expect_equal(cl$sensitivity[1], mean(d$pred[i & d$obs == 1] >= 0.6))
  expect_equal(cl$specificity[1], mean(d$pred[i & d$obs == 0] < 0.6))
  expect_equal(cl$Boyce[1], boyce_index(d$pred[i & d$obs == 1],
                                        d$pred[i & d$obs == 0]))
  expect_equal(cl$MAE[1], mae_score(d$obs[i], d$pred[i]))
  expect_equal(cl$brier[1], mean((d$obs[i] - d$pred[i])^2))
})

test_that("one threshold is used in all classes: the maxTSS of all points", {
  d <- novelty_table(600, seed = 3)
  a <- accuracy_by_novelty(d, "nov", breaks = c(0, 0.5, 1), n_boot = 0)
  thr <- attr(tss_score(d$obs, d$pred), "threshold")
  expect_equal(unname(a$settings$threshold), thr)
  i <- d$nov > 0.5
  expect_equal(a$classes$TSS[2],
               as.numeric(tss_score(d$obs[i], d$pred[i], threshold = thr)))
})

test_that("too few presences are not a failure", {
  d <- novelty_table(2000, good_to = 1)
  # only three presences in novel conditions
  p <- which(d$obs == 1 & d$nov > 0.75)
  d <- d[-p[-(1:3)], ]
  a <- accuracy_by_novelty(d, "nov", breaks = c(0, 0.25, 0.5, 0.75, 1),
                           n_boot = 50, seed = 1, limits = c(AUC = 0.7))
  expect_equal(a$classes$status_AUC,
               c("works", "works", "works", "cannot be judged"))
  expect_true(is.na(a$classes$AUC[4]))
  expect_equal(a$classes$n_presence[4], 3)
  expect_equal(a$limits$usable_to, 0.75)
  expect_true(is.na(a$limits$first_failing))
  expect_output(print(a), "cannot be judged")
})

test_that("coverage is read the other way round", {
  d <- novelty_table()
  d$cover <- 1 - d$nov
  a <- accuracy_by_novelty(d, "nov", breaks = c(0, 0.25, 0.5, 0.75, 1),
                           n_boot = 0, limits = c(AUC = 0.7))
  b <- accuracy_by_novelty(d, "cover", higher = "supported",
                           breaks = c(0, 0.25, 0.5, 0.75, 1), n_boot = 0,
                           limits = c(AUC = 0.7))
  expect_equal(b$classes$AUC, a$classes$AUC)
  expect_equal(b$classes$from[1], 0.75)
  expect_equal(b$classes$to[1], 1)
  expect_equal(b$limits$usable_to, 0.5)
  expect_output(print(b), "0.5 or more")
})

test_that("a model equally good everywhere shows no change", {
  d <- novelty_table(3000, good_to = 1, seed = 5)
  a <- accuracy_by_novelty(d, "nov", breaks = 4, n_boot = 200, seed = 1)
  ch <- a$change[a$change$metric == "AUC", ]
  expect_lt(ch$lower, 0)
  expect_gt(ch$upper, 0)
  # breaks = 4 gives classes of equal numbers of points
  expect_true(all(abs(a$classes$n - 750) <= 1))
})

test_that("a value shared by many points is a class of its own", {
  d <- novelty_table(1200, 1, 7)
  d$nov <- pmax(0, d$nov - 0.6)                  # 60% of the points at 0
  suppressMessages(
    a <- accuracy_by_novelty(d, "nov", breaks = 3, n_boot = 0))
  expect_equal(a$classes$n[1], sum(d$nov == 0))
  expect_equal(a$classes$label[1], "0")
  expect_equal(nrow(a$classes), 3)
  expect_lte(abs(a$classes$n[2] - a$classes$n[3]), 1)
  # the same at the novel end: coverage 0 = never surveyed
  suppressMessages(
    b <- accuracy_by_novelty(d, "nov", breaks = 3, n_boot = 0,
                             higher = "supported"))
  expect_equal(b$classes$n[3], sum(d$nov == 0))
  expect_equal(sum(b$classes$n), 1200)
})

test_that("the map shows the classes, and what was never evaluated", {
  r <- terra::rast(nrows = 10, ncols = 11, xmin = 0, xmax = 11, ymin = 0,
                   ymax = 10, crs = "EPSG:3035")
  r <- terra::init(r, "x")
  r <- (r - 0.5) / 10                            # novelty 0, 0.1, ... 1
  names(r) <- "nov"
  d <- novelty_table()
  d <- d[d$nov < 0.88, ]                         # nothing beyond 0.88
  a <- accuracy_by_novelty(d, r, novelty_values = d$nov, higher = "novel",
                           breaks = c(0, 0.25, 0.5, 0.75, 0.88),
                           n_boot = 100, seed = 1, limits = c(AUC = 0.7))
  v <- terra::values(a$raster)
  nov <- terra::values(r)[, 1]
  expect_equal(unname(v[, "class"]),
               ifelse(nov <= 0.25, 1, ifelse(nov <= 0.5, 2,
                      ifelse(nov <= 0.75, 3, ifelse(nov <= 0.88, 4, 5)))))
  # works = 1, fails = 4, cannot be judged = 5
  expect_equal(unname(v[, "status_AUC"]),
               ifelse(nov <= 0.5, 1, ifelse(nov <= 0.88, 4, 5)))
  ar <- a$area
  expect_equal(ar$share[ar$status == "works"], 6 / 11)
  expect_equal(ar$share[ar$status == "cannot be judged"], 2 / 11)
  expect_equal(sum(ar$share), 1)
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot_accuracy_by_novelty(a), "ggplot")
  expect_s3_class(plot_accuracy_by_novelty(a, "map"), "ggplot")
})

test_that("novelty is read from the map at the points", {
  r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0,
                   ymax = 40, crs = "EPSG:3035")
  r <- terra::init(r, "x") / 40
  set.seed(1)
  d <- data.frame(x = runif(1500, 0, 40), y = runif(1500, 0, 40))
  d$obs <- rbinom(1500, 1, 0.4)
  d$pred <- plogis((d$x < 20) * 3 * (d$obs - 0.5) + rnorm(1500))
  a <- accuracy_by_novelty(d, r, higher = "novel", breaks = c(0, 0.5, 1),
                           n_boot = 50, seed = 1, limits = c(AUC = 0.7),
                           points_crs = "EPSG:3035")
  expect_equal(a$classes$status_AUC, c("works", "fails"))
  expect_equal(a$classes$n[1], sum(d$x < 20))
  expect_error(accuracy_by_novelty(d[c("obs", "pred")], r, higher = "novel"),
               "coordinate|Coordinate")
})

test_that("extrapolation and ignorance maps bring their direction", {
  sim <- simulate_enm_data(seed = 1)
  m <- terra::crop(sim$env, terra::ext(14, 20, 49, 55))
  sites <- as.data.frame(terra::crds(terra::spatSample(
    m, 300, na.rm = TRUE, as.points = TRUE)))
  ex <- extrapolation_risk(m, sim$env, survey = sites)
  tab <- extract_predictions(sim$models[["GLM"]], sim$presence, sim$absence)
  xy <- attr(tab, "xy")
  d <- data.frame(lon = xy[, 1], lat = xy[, 2], tab)
  a <- accuracy_by_novelty(d, ex, pred = "GLM", n_boot = 0)
  expect_equal(a$settings$layer, "coverage")
  expect_equal(a$settings$higher, "supported")
  expect_equal(a$settings$style, "equal")
  b <- accuracy_by_novelty(d, ex, layer = "mop", pred = "GLM", n_boot = 0)
  expect_equal(b$settings$higher, "novel")
  expect_equal(b$settings$style, "quantile")
  g <- accuracy_by_novelty(d, ex, layer = "nt1", pred = "GLM", n_boot = 0,
                           breaks = 2)
  expect_equal(g$settings$higher, "supported")
  expect_error(accuracy_by_novelty(d, ex, layer = "di", pred = "GLM"), "di")
  eff <- terra::init(sim$env[[1]], "x") - terra::xmin(sim$env)
  names(eff) <- "n_records"
  ig <- ignorance_map(eff, half = 3)
  h <- accuracy_by_novelty(d, ig, pred = "GLM", n_boot = 0)
  expect_equal(h$settings$higher, "novel")
  expect_message(accuracy_by_novelty(d, sim$env[[1]], pred = "GLM",
                                     n_boot = 0), "higher")
})

test_that("several taxa give counts of failures per cell", {
  r <- terra::rast(nrows = 1, ncols = 4, xmin = 0, xmax = 4, ymin = 0,
                   ymax = 1, crs = "EPSG:3035",
                   vals = c(0.1, 0.4, 0.6, 0.9))
  a_ <- cbind(novelty_table(2000, 1, 1), sp = "always")
  b_ <- cbind(novelty_table(2000, 0.75, 2), sp = "to_075")
  c_ <- cbind(novelty_table(2000, 0.25, 3), sp = "to_025")
  few <- cbind(novelty_table(300, 1, 4), sp = "few")
  few <- few[few$obs == 0 | few$nov < 0.25, ]
  d <- rbind(a_, b_, c_, few)
  a <- accuracy_by_novelty(d, r, taxon = "sp", novelty_values = d$nov,
                           higher = "novel",
                           breaks = c(0, 0.25, 0.5, 0.75, 1), n_boot = 0,
                           limits = c(AUC = 0.7))
  v <- terra::values(a$raster)
  expect_equal(unname(v[, "n_fail_AUC"]), c(0, 1, 1, 2))
  expect_equal(unname(v[, "n_unjudged"]), c(0, 1, 1, 1))
  tx <- a$taxa
  expect_equal(tx$taxa_judged, c(4, 3, 3, 3))
  expect_equal(tx$taxa_failing, c(0, 1, 1, 2))
  i <- a$classes$class == 2 & a$classes$taxon != "few"
  expect_equal(tx$mean[2], mean(a$classes$AUC[i]))
  l <- a$limits
  expect_equal(l$usable_to[match(c("always", "to_075", "to_025", "few"),
                                 l$taxon)], c(1, 0.75, 0.25, 0.25))
  # one taxon fails where the taxa together still work: a taxonomic gap
  expect_equal(l$taxon[l$gap %in% "taxonomic"], "to_025")
  expect_output(print(a), "taxa")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot_accuracy_by_novelty(a), "ggplot")
  expect_s3_class(plot_accuracy_by_novelty(a, "map"), "ggplot")
  # two models per taxon cannot be stacked
  d$model <- rep(c("m1", "m2"), length.out = nrow(d))
  expect_error(accuracy_by_novelty(d, "nov", taxon = "sp"), "one model")
})

test_that("several models are kept apart, in long and wide tables", {
  g <- novelty_table(1500, 1, 1)
  p <- novelty_table(1500, 0.25, 1)
  wide <- data.frame(obs = g$obs, nov = g$nov, good = g$pred, poor = p$pred)
  long <- rbind(cbind(g, model = "good"), cbind(p, model = "poor"))
  a <- accuracy_by_novelty(wide, "nov", pred = c("good", "poor"), n_boot = 0,
                           breaks = c(0, 0.25, 1), limits = c(AUC = 0.7))
  b <- accuracy_by_novelty(long, "nov", n_boot = 0, breaks = c(0, 0.25, 1),
                           limits = c(AUC = 0.7))
  expect_equal(a$classes, b$classes)
  expect_equal(a$limits$usable_to, c(1, 0.25))
  expect_length(a$settings$threshold, 2)
})

test_that("limits work for metrics where lower is better, and own metrics", {
  d <- novelty_table()
  omission <- function(obs, pred) mean(pred[obs == 1] < 0.5)
  a <- accuracy_by_novelty(d, "nov", breaks = c(0, 0.5, 1), n_boot = 0,
                           metrics = list("AUC", omission = omission),
                           limits = c(AUC = 0.7, brier = 0.2))
  expect_true(all(c("AUC", "omission", "brier") %in% names(a$classes)))
  expect_equal(a$classes$status_brier, c("probably works", "probably fails"))
  expect_error(accuracy_by_novelty(d, "nov", limits = c(omission = 0.1),
                                   metrics = list(omission = omission)),
               "direction")
  b <- accuracy_by_novelty(d, "nov", breaks = c(0, 0.5, 1), n_boot = 0,
                           metrics = list(omission = omission),
                           limits = c(omission = 0.2),
                           criteria = c(omission = "min"))
  expect_equal(b$classes$status_omission,
               c("probably works", "probably fails"))
  expect_error(accuracy_by_novelty(d, "nov", metrics = "Kappa"), "Kappa")
})

test_that("points without novelty and wrong input are reported", {
  d <- novelty_table(500)
  d$nov[1:7] <- NA
  expect_message(a <- accuracy_by_novelty(d, "nov", n_boot = 0), "7")
  expect_equal(sum(a$classes$n), 493)
  expect_error(accuracy_by_novelty(d, "nope"), "nope")
  expect_error(accuracy_by_novelty(transform(d, obs = 2), "nov"), "0 and 1")
  expect_error(accuracy_by_novelty(transform(d, nov = 1), "nov"), "vary")
})

test_that("blocks widen the intervals of clustered points", {
  set.seed(1)
  # 40 clusters of 40 identical-ish points: little independent information
  cl <- rep(1:40, each = 40)
  obs <- rep(rep(0:1, 20), each = 40)
  shift <- rnorm(40)[cl]
  d <- data.frame(obs = obs, nov = runif(1600),
                  pred = plogis(0.8 * obs + shift + rnorm(1600, 0, 0.1)))
  a <- accuracy_by_novelty(d, "nov", breaks = 2, n_boot = 100, seed = 1)
  b <- accuracy_by_novelty(d, "nov", breaks = 2, n_boot = 100, seed = 1,
                           boot_blocks = cl)
  w <- function(x) mean(x$classes$AUC_upper - x$classes$AUC_lower)
  expect_gt(w(b), 2 * w(a))
})

test_that("results are written", {
  d <- novelty_table(500)
  a <- accuracy_by_novelty(d, "nov", n_boot = 0)
  dir <- tempfile()
  f <- write_accuracy_by_novelty(a, dir)
  expect_true(all(file.exists(f)))
  expect_equal(nrow(utils::read.csv(f[1])), nrow(a$classes))
})

test_that("points in degrees are read from a novelty map in metres", {
  sim <- simulate_enm_data(seed = 3)
  m <- sim$models[[c("GLM", "GBM")]]
  tab <- extract_predictions(m, sim$presence, sim$absence)
  nov <- m[["GLM"]]
  terra::values(nov) <- terra::xFromCell(nov, seq_len(terra::ncell(nov)))
  names(nov) <- "novelty"
  novp <- terra::project(nov, "EPSG:3035", method = "bilinear")
  f <- function(r) accuracy_by_novelty(tab, r, pred = "GLM", breaks = 3,
                                       n_boot = 0)
  a <- f(nov)
  b <- f(novp)
  # the same points in the same classes, but for those on a boundary
  expect_equal(b$classes$n_presence, a$classes$n_presence, tolerance = 0.05)
  expect_equal(b$classes$AUC, a$classes$AUC, tolerance = 0.03)
})

test_that("the table of extract_predictions() and thresholds() go in as they are", {
  sim <- simulate_enm_data(seed = 3)
  m <- sim$models[[c("GLM", "GBM")]]
  tab <- extract_predictions(m, sim$presence, sim$absence)
  nov <- seq_len(nrow(tab)) %% 7
  a <- accuracy_by_novelty(tab, nov, breaks = 2, n_boot = 0)
  expect_equal(a, accuracy_by_novelty(tab, nov, breaks = 2, n_boot = 0,
                                      pred = c("GLM", "GBM")))
  th <- thresholds(tab, rules = "maxSSS")
  t2 <- stats::setNames(th$threshold, th$model)
  expect_equal(
    accuracy_by_novelty(tab, nov, breaks = 2, n_boot = 0, threshold = th),
    accuracy_by_novelty(tab, nov, breaks = 2, n_boot = 0, threshold = t2))
  # several rules: maxSSS, with a message
  expect_message(b <- accuracy_by_novelty(tab, nov, breaks = 2, n_boot = 0,
                                          threshold = thresholds(tab)),
                 "maxSSS")
  expect_equal(b$settings$threshold[["GLM"]], t2[["GLM"]])
  expect_error(accuracy_by_novelty(tab, nov, threshold = th[th$model == "GLM", ],
                                   n_boot = 0), "GBM")
})
