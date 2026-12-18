bias_fixture <- function() {
  sim <- simulate_enm_data(seed = 1)
  r <- sim$env
  # clustered records: most in one corner, a few spread over M; one per
  # cell (so cell thinning removes nothing and random subsets of them are
  # cell-thinned sets)
  set.seed(4)
  cl <- data.frame(lon = stats::runif(500, 14.2, 16), lat = stats::runif(500,
                                                                         49.2, 50.5))
  sp <- data.frame(lon = stats::runif(40, 14, 24), lat = stats::runif(40, 49, 55))
  pts <- rbind(cl, sp)
  cells <- terra::cellFromXY(r, as.matrix(pts))
  pts <- pts[!duplicated(cells) & !is.na(cells), ]
  list(env = r, pts = pts)
}

test_that("a larger thinning radius keeps fewer records", {
  f <- bias_fixture()
  bs <- bias_sensitivity(f$pts, f$env, thin = c("none", "distance"),
                         thin_km = c(5, 10, 20, 40, 80), bg_n = 500,
                         n_null = 3, total_bins = 400, verbose = FALSE)
  t <- bs$thinning
  d <- t[t$thin_method == "distance", ]
  expect_equal(d$thin_level, paste0(c(5, 10, 20, 40, 80), "km"))
  expect_true(all(diff(d$n) <= 0))
  expect_lt(d$n[5], d$n[1])
  expect_equal(t$n[t$thinning == "none"], nrow(f$pts))
  # no two kept records closer than the radius
  k <- bs$records[["distance_40km"]]
  X <- km_space(k$lon, k$lat)
  expect_gte(min(dbscan::kNN(X, k = 1)$dist), 40)
  # spreading clustered records raises the Clark-Evans ratio
  expect_gt(d$clark_evans[5], t$clark_evans[t$thinning == "none"])
  expect_lt(t$clark_evans[t$thinning == "none"], 1)
})

test_that("environmental thinning keeps more environment than random removal", {
  f <- bias_fixture()
  bs <- bias_sensitivity(f$pts, f$env, thin = c("none", "cell",
                                                "environment"),
                         env_mult = 2, bg_n = 500, n_null = 10,
                         total_bins = 400, verbose = FALSE)
  t <- bs$thinning
  e <- t[t$thin_method == "environment", ]
  expect_equal(nrow(e), 1)
  expect_lt(e$n, nrow(f$pts))
  # a cell-thinned set of the same size (random subsets of the one-per-cell
  # records) covers less of the environment of M
  expect_gt(e$env_coverage, e$null_coverage)
  expect_gt(e$coverage_gain, 0)
  expect_true(e$niche_intact)
  expect_equal(t$n[t$thinning == "cell"], nrow(f$pts))
  expect_output(print(bs), "Removed no record: cell")
})

test_that("backgrounds, combinations, effects, print and plot", {
  skip_on_cran()
  f <- bias_fixture()
  ef <- terra::init(f$env[[1]], "x")
  ef <- ef - terra::global(ef, "min")[[1]]
  bs <- bias_sensitivity(f$pts, f$env, thin = c("none", "distance"),
                         thin_km = c(20, 60),
                         background = list(uniform = list(),
                                           effort = list(method = "effort",
                                                         effort = ef,
                                                         effort_floor = 0)),
                         bg_n = c(300, 1000), n_null = 3, total_bins = 400,
                         verbose = FALSE)
  expect_s3_class(bs, "bias_sensitivity")
  expect_equal(nrow(bs$backgrounds), 4)
  # 3 designs and 2 matched controls (the uncorrected records have none)
  expect_equal(sum(is.na(bs$designs$control_of)), 3 * 4)
  expect_equal(nrow(bs$designs), 5 * 4)
  b <- bs$backgrounds
  expect_equal(b$bg_shift[b$bg_method == "uniform"], c(0, 0))
  expect_true(all(b$bg_shift[b$bg_method == "effort"] > 0.1))
  expect_true(all(bs$designs$overlap >= 0 & bs$designs$overlap <= 1))
  expect_true(all(c("thinning method", "thinning radius / width",
                    "background strategy", "background size") %in%
                    bs$effects$choice))
  expect_output(print(bs), "IN SHORT")
  expect_s3_class(plot_bias_sensitivity(bs), "ggplot")
  expect_s3_class(plot_bias_sensitivity(bs, "bg_coverage", "overlap"),
                  "ggplot")
  expect_error(plot_bias_sensitivity(bs, "design"), "numeric")
  fl <- tempfile(fileext = ".png")
  plot_bias_sensitivity(bs, file = fl)
  expect_true(file.exists(fl))
  expect_error(bias_sensitivity(f$pts, f$env, background = list(list())),
               "named list")
})

test_that("matched random controls: same n, equal when nothing is removed", {
  f <- bias_fixture()
  bs <- bias_sensitivity(f$pts, f$env, thin = c("none", "cell", "distance"),
                         thin_km = c(20, 60), bg_n = 500, n_null = 5,
                         total_bins = 400, verbose = FALSE)
  t <- bs$thinning
  ctl <- t[!is.na(t$control_of), ]
  expect_setequal(ctl$control_of, c("cell", "distance_20km", "distance_60km"))
  expect_true(all(ctl$thin_method == "random"))
  expect_equal(ctl$thinning, paste0(ctl$control_of, " | random"))
  # the control keeps exactly as many records as its design
  expect_equal(ctl$n, t$n[match(ctl$control_of, t$thinning)])
  # the records are one per cell: cell thinning keeps everything, and its
  # control is then the records themselves, equal on every measure
  m <- c("n", "env_coverage", "niche_kept", "nn_km", "clark_evans",
         "range_kept", "gap_max", "n_truncated", "shift")
  expect_equal(unlist(ctl[ctl$control_of == "cell", m]),
               unlist(t[t$thinning == "cell", m]))
  mc <- bs$matched[bs$matched$design == "cell", ]
  expect_true(all(mc$difference == 0))
  expect_true(all(mc$verdict %in% c("no different", "")))
  d <- bs$designs
  expect_equal(d$overlap[d$thinning == "cell | random"],
               d$overlap[d$thinning == "cell"])
  # the control's coverage is the null coverage of the design
  e <- t[t$thinning == "distance_60km", ]
  expect_equal(ctl$env_coverage[ctl$control_of == "distance_60km"],
               e$null_coverage)
  # thinning clustered records spreads them more evenly than random removal
  m60 <- bs$matched[bs$matched$design == "distance_60km" &
                      bs$matched$measure == "clark_evans", ]
  expect_equal(m60$verdict, "better")
  # each control is ordered after its design
  expect_equal(which(t$thinning == "distance_20km | random"),
               which(t$thinning == "distance_20km") + 1)
  # switched off: no control rows, no comparison
  bs0 <- bias_sensitivity(f$pts, f$env, thin = c("none", "cell"),
                          bg_n = 500, n_null = 2, total_bins = 400,
                          matched_control = FALSE, verbose = FALSE)
  expect_null(bs0$matched)
  expect_true(all(is.na(bs0$thinning$control_of)))
  expect_output(print(bs0), "IN SHORT")
  expect_s3_class(plot_bias_sensitivity(bs0), "ggplot")
})

test_that("a design that removes records at random equals its control", {
  skip_on_cran()
  f <- bias_fixture()
  n <- nrow(f$pts)
  set.seed(11)
  half <- sample(n, n %/% 2)
  keep <- seq_len(n) %in% sample(n, round(0.7 * n))
  bs <- bias_sensitivity(f$pts, f$env, thin = "none", bg_n = 500,
                         n_null = 20, total_bins = 400, verbose = FALSE,
                         custom = list(random_half = half,
                                       random_70 = keep))
  t <- bs$thinning
  expect_equal(t$thin_method[t$thinning %in% c("random_half", "random_70")],
               c("custom", "custom"))
  expect_equal(t$n[t$thinning == "random_half"], n %/% 2)
  expect_equal(t$n[t$thinning == "random_70"], sum(keep))
  mt <- bs$matched[bs$matched$design %in% c("random_half", "random_70"), ]
  # within sampling error of the matched control on every measure
  expect_true(all(abs(mt$difference) <= 3 * mt$random_sd + 0.02))
  expect_true(all(mt$verdict %in% c("no different", "")))
  out <- gsub("\\s+", " ", paste(capture.output(print(bs)), collapse = " "))
  expect_match(out, "removed records without adding information",
               fixed = TRUE)
  expect_match(out, "random_half | random", fixed = TRUE)
  p <- plot_bias_sensitivity(bs)
  expect_s3_class(p, "ggplot")
  # errors
  expect_error(bias_sensitivity(f$pts, f$env, custom = list(half),
                                verbose = FALSE),
               "named list")
  expect_error(bias_sensitivity(f$pts, f$env, custom = list(a = c(TRUE)),
                                verbose = FALSE),
               "values for")
  expect_error(bias_sensitivity(f$pts, f$env, custom = list(a = n + 1),
                                verbose = FALSE),
               "outside")
  expect_error(bias_sensitivity(f$pts, f$env, custom = list(cell = 1:5),
                                verbose = FALSE),
               "named list")
})
