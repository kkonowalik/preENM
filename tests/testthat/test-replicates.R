# Replicate sufficiency: how many runs and background sets?

sim_nested <- function(B, R, n = 3000, sb = 0.04, sr = 0.06, seed = 1) {
  set.seed(seed)
  base <- stats::runif(n, 0.3, 0.7)
  d <- expand.grid(run = 1:R, set = 1:B)
  se <- matrix(stats::rnorm(n * B, 0, sb), n)
  Y <- sapply(seq_len(nrow(d)), function(i) {
    base + se[, d$set[i]] + stats::rnorm(n, 0, sr)
  })
  list(Y = Y, d = d)
}

test_that("the nested analysis of variance matches a hand calculation", {
  # set 1: 1, 3; set 2: 5, 7 -> MSW = 2, MSB = 16, var_set = 7, var_run = 2
  Y <- matrix(c(1, 3, 5, 7), 1)
  d <- data.frame(set = c(1, 1, 2, 2), run = c(1, 2, 1, 2))
  r <- replicate_sufficiency(Y, d, what = "evaluation", tolerance = 1,
                             rescale = FALSE, n_boot = 0)
  expect_equal(r$algorithms$sd_set, sqrt(7))
  expect_equal(r$algorithms$sd_run, sqrt(2))
  # error now: sqrt(7 / 2 + 2 / 4) = 2
  expect_equal(r$error_now, 2)
  expect_equal(r$algorithms$share_set, (7 / 2) / 4)
})

test_that("the cheapest design follows the variance components and cost", {
  Y <- matrix(c(1, 3, 5, 7), 1)
  d <- data.frame(set = c(1, 1, 2, 2), run = c(1, 2, 1, 2))
  # equal cost: sets = ceiling(7 + 2 / R); R = 1 -> 9 models is cheapest
  r <- replicate_sufficiency(Y, d, what = "evaluation", tolerance = 1,
                             n_boot = 0, max_runs = 10)
  expect_equal(r$designs$sets[1:4], c(9, 8, 8, 8))
  expect_equal(unlist(r$recommended[c("sets", "runs")]),
               c(sets = 9, runs = 1))
  # a set costing 20 runs: cost = sets * (20 + R) is smallest at R = 2
  # (8 * 22 = 176), as sqrt(20 * 2 / 7) = 2.4 runs per set suggests
  r2 <- replicate_sufficiency(Y, d, what = "evaluation", tolerance = 1,
                              cost = c(set = 20, run = 1), n_boot = 0,
                              max_runs = 10)
  expect_equal(unlist(r2$recommended[c("sets", "runs", "cost")]),
               c(sets = 8, runs = 2, cost = 176))
})

test_that("simulated components and the number of sets are recovered", {
  # var_set = 0.04^2, var_run = 0.06^2: with equal cost, one run per set
  # and (0.0016 + 0.0036) / 0.01^2 = 52 sets
  for (B in c(3, 5)) {
    s <- sim_nested(B, 5)
    r <- replicate_sufficiency(s$Y, s$d, n_boot = 50)
    expect_equal(r$recommended$runs, 1)
    expect_lt(abs(r$recommended$sets - 52), 6)
    expect_lt(abs(r$algorithms$sd_set - 0.04), 0.004)
    expect_lt(abs(r$algorithms$sd_run - 0.06), 0.003)
    expect_true(r$interval$lower <= r$recommended$sets &&
                  r$interval$upper >= r$recommended$sets)
  }
  # without moderation the 90th percentile of noisy estimates overstates
  s <- sim_nested(3, 5)
  raw <- replicate_sufficiency(s$Y, s$d, moderate = FALSE, n_boot = 0)
  expect_gt(raw$recommended$sets, 60)
  # a costly set calls for several runs per set: sqrt(20 * 36 / 16) = 6.7
  s <- sim_nested(10, 5)
  r <- replicate_sufficiency(s$Y, s$d, cost = c(set = 20, run = 1),
                             n_boot = 0)
  expect_true(r$recommended$runs %in% 5:9)
})

test_that("moderation shrinks noisy variances towards the truth", {
  set.seed(2)
  s2 <- 4 * stats::rchisq(5000, 3) / 3
  m <- preENM:::rs_moderate(s2, 3)
  expect_lt(mean((m - 4)^2), mean((s2 - 4)^2) / 5)
  expect_equal(trigamma(preENM:::rs_trigamma_inverse(0.7)), 0.7)
  # exact zeros stay zero
  expect_equal(preENM:::rs_moderate(c(0, s2), 3)[1], 0)
})

test_that("one run per set, or one set, limits what can be judged", {
  s <- sim_nested(6, 1)
  r <- replicate_sufficiency(s$Y, s$d, n_boot = 0)
  expect_equal(r$designs$runs, 1)
  expect_true(is.na(r$algorithms$sd_run))
  # sets needed = variance of single models / tol^2 = 0.0052 / 1e-4
  expect_lt(abs(r$recommended$sets - 52), 8)
  expect_output(print(r), "cannot be told")
  s1 <- sim_nested(1, 20, sb = 0, sr = 0.02)
  r1 <- replicate_sufficiency(s1$Y, s1$d, n_boot = 0)
  expect_true(is.na(r1$algorithms$sd_set))
  expect_equal(unique(r1$designs$sets[!is.na(r1$designs$sets)]), 1)
  # 0.02^2 / R <= 0.01^2 -> R = 4 (90th percentile of a noisy estimate)
  expect_true(r1$recommended$runs %in% 4:6)
  expect_output(print(r1), "one background set")
})

test_that("algorithms are judged on their own and in the ensemble", {
  set.seed(3)
  n <- 2000
  base <- stats::runif(n, 0.3, 0.7)
  d <- expand.grid(run = 1:4, set = 1:5, algorithm = c("GLM", "RF"),
                   stringsAsFactors = FALSE)
  se <- matrix(stats::rnorm(n * 5, 0, 0.02), n)
  Y <- sapply(seq_len(nrow(d)), function(i) {
    base + se[, d$set[i]] +
      (d$algorithm[i] == "RF") * stats::rnorm(n, 0, 0.1)
  })
  r <- replicate_sufficiency(Y, d, n_boot = 0)
  a <- r$algorithms
  expect_equal(a$algorithm, c("GLM", "RF", "ensemble"))
  # GLM has no run noise; RF has; the set effect is shared
  expect_lt(a$sd_run[1], 0.002)
  expect_lt(abs(a$sd_run[2] - 0.1), 0.005)
  expect_lt(abs(a$sd_set[3] - 0.02), 0.003)
  # the ensemble halves RF's noise: run sd 0.05
  expect_lt(abs(a$sd_run[3] - 0.05), 0.004)
  expect_gt(a$best_cost[2], a$best_cost[3])
  expect_gt(a$best_cost[3], a$best_cost[1])
  # weights: RF weighted 0 leaves GLM alone
  r0 <- replicate_sufficiency(Y, d, weights = c(GLM = 1, RF = 0),
                              n_boot = 0)
  expect_lt(r0$algorithms$sd_run[3], 0.002)
})

test_that("biomod2 names are read and full models are left out", {
  s <- sim_nested(3, 3, n = 500)
  nm <- c(paste0("sp_PA", s$d$set, "_RUN", s$d$run, "_GLM"),
          paste0("sp_PA", 1:3, "_allRun_GLM"))
  Y <- cbind(s$Y, s$Y[, 1:3])
  colnames(Y) <- nm
  expect_message(r <- replicate_sufficiency(Y, n_boot = 0), "full models")
  expect_equal(r$pilot$models, 9)
  expect_equal(r$pilot$sets, 3)
  r2 <- suppressMessages(replicate_sufficiency(Y, full_models = "only",
                                               n_boot = 0))
  expect_equal(r2$pilot$models, 3)
  expect_equal(r2$designs$runs, 1)
  expect_error(replicate_sufficiency(unname(Y)), "design")
})

test_that("predictions on 0-1000 are rescaled", {
  s <- sim_nested(4, 3, n = 500)
  r1 <- replicate_sufficiency(s$Y, s$d, n_boot = 0)
  expect_message(r2 <- replicate_sufficiency(s$Y * 1000, s$d, n_boot = 0),
                 "0-1000")
  expect_equal(r2$error_now, r1$error_now)
})

test_that("evaluation scores: is the order of the algorithms resolved?", {
  set.seed(4)
  ev <- expand.grid(algo = c("GLM", "GAM", "RF"), run = paste0("RUN", 1:5),
                    PA = paste0("PA", 1:4), metric.eval = c("TSS", "ROC"),
                    stringsAsFactors = FALSE)
  mu <- c(GLM = 0.60, GAM = 0.605, RF = 0.75)
  ev$validation <- mu[ev$algo] + stats::rnorm(nrow(ev), 0, 0.03)
  r <- replicate_sufficiency(ev, what = "evaluation", n_boot = 0)
  cm <- r$comparisons
  expect_equal(nrow(cm), 4)
  expect_true(all(cm$resolved[cm$better == "RF"]))
  # GLM and GAM differ by 0.005: far more sets are needed to tell them apart
  expect_true(all(cm$sets_needed[cm$better != "RF"] >
                    max(cm$sets_needed[cm$better == "RF"])))
  expect_true(any(!cm$resolved))
  expect_output(print(r), "Not resolved")
  expect_false("ensemble" %in% r$algorithms$algorithm)
})

test_that("importance: shares, ranks and repeated rows", {
  set.seed(5)
  imp <- expand.grid(expl.var = c("a", "b", "c"), rand = 1:2, run = 1:3,
                     PA = 1:4, algo = c("GLM", "RF"),
                     stringsAsFactors = FALSE)
  imp$var.imp <- c(a = 6, b = 3, c = 2.98)[imp$expl.var] +
    stats::rnorm(nrow(imp), 0, 0.3)
  expect_message(r <- replicate_sufficiency(imp, what = "importance",
                                            n_boot = 0), "averaged")
  expect_equal(r$ranks$variable, c("a", "b"))
  expect_true(r$ranks$resolved[1])
  expect_false(r$ranks$resolved[2])
  # shares: means close to 6, 3, 2.9 over 11.9
  expect_lt(abs(r$units$mean[r$units$id == "a"] - 6 / 11.98), 0.01)
})

test_that("binary map: cells at the threshold change class half the time", {
  set.seed(6)
  n <- 1000
  base <- c(rep(0.5, n / 2), rep(0.85, n / 2))
  d <- expand.grid(run = 1:3, set = 1:4)
  Y <- sapply(seq_len(nrow(d)), function(i) {
    base + stats::rnorm(n, 0, 0.02)
  })
  r <- replicate_sufficiency(Y, d, threshold = 0.5, n_boot = 0,
                             binary_tolerance = 0.02)
  fl <- r$units$flip_now
  expect_lt(max(fl[(n / 2 + 1):n]), 1e-6)
  # |pilot mean - threshold| is half-normal with the error as its scale,
  # so the mean probability is E[pnorm(-|Z|)] = 0.25
  expect_lt(abs(mean(fl[1:(n / 2)]) - 0.25), 0.03)
  expect_gt(r$binary$recommended$models, 12)
})

test_that("rasters, the SD map, plots and files", {
  skip_on_cran()
  s <- sim_nested(4, 3, n = 400)
  layers <- lapply(seq_len(ncol(s$Y)), function(j) {
    terra::rast(matrix(s$Y[, j], 20, 20), extent = terra::ext(0, 20, 0, 20),
                crs = "local")
  })
  r <- terra::rast(layers)
  names(r) <- paste0("sp_PA", s$d$set, "_RUN", s$d$run, "_GLM")
  rs <- replicate_sufficiency(r, n_cells = 200, threshold = 0.5,
                              sd_map = TRUE, n_boot = 20)
  expect_equal(rs$pilot$units, 200)
  expect_true(all(c("x", "y", "flip_now", "sd_map_error") %in%
                    names(rs$units)))
  expect_true(rs$sd_map$available)
  expect_s3_class(plot_replicate_sufficiency(rs), "ggplot")
  expect_s3_class(plot_replicate_sufficiency(rs, "components"), "ggplot")
  expect_s3_class(plot_replicate_sufficiency(rs, "map"), "ggplot")
  expect_s3_class(plot_replicate_sufficiency(rs, "map", layer = "flip"),
                  "ggplot")
  f <- write_replicate_sufficiency(rs, tempdir(), prefix = "rs_test")
  expect_true(all(file.exists(f)))
  png <- tempfile(fileext = ".png")
  plot_replicate_sufficiency(rs, file = png)
  expect_true(file.exists(png))
})

test_that("identical replicates are flagged", {
  Y <- matrix(rep(stats::runif(100), 6), 100)
  d <- expand.grid(run = 1:2, set = 1:3)
  expect_warning(r <- replicate_sufficiency(Y, d, n_boot = 0), "agree")
  expect_output(print(r), "agree exactly")
})

test_that("asking for full models that are not there is an error", {
  x <- matrix(stats::runif(60), 10,
              dimnames = list(NULL, paste0("sp_PA1_RUN", 1:6, "_GLM")))
  expect_error(replicate_sufficiency(x, full_models = "only"),
               "No full models")
})

test_that("missing evaluation scores are named as the cause", {
  # get_evaluations() returns NULL when biomod2 got no `metric.eval`
  expect_error(replicate_sufficiency(NULL, what = "evaluation"),
               "no evaluation scores.*metric.eval")
  expect_error(replicate_sufficiency(NULL, what = "importance"),
               "no variable importance.*var.import")
  expect_error(replicate_sufficiency(NULL), "NULL")
})
