# four folds in four quadrants; `temp` and `prec` as predictor columns
wf_data <- function(shift = 0, poor = NULL, n = 400, seed = 1) {
  set.seed(seed)
  d <- data.frame(lon = runif(n, 10, 20), lat = runif(n, 45, 55))
  d$fold <- 1 + (d$lon > 15) + 2 * (d$lat > 50)
  d$temp <- rnorm(n)
  d$prec <- rnorm(n)
  d$temp[d$fold == 4] <- d$temp[d$fold == 4] + shift
  d$obs <- rbinom(n, 1, 0.4)
  d$pred <- plogis(4 * d$obs - 2 + rnorm(n, 0, 0.6))
  if (!is.null(poor)) {
    i <- d$fold %in% poor
    d$pred[i] <- runif(sum(i))
  }
  d
}

test_that("a fold in a distinct environment is found and characterised", {
  d <- wf_data(shift = 2, poor = 4)
  wf <- worst_fold(d, vars = c("temp", "prec"))
  expect_equal(wf$worst$fold, "4")
  expect_equal(wf$worst$pattern, "concentrated")
  e <- wf$effects
  expect_equal(e$variable[1], "temp")
  expect_equal(e$direction[1], "higher")
  expect_gt(e$d[1], 1.5)
  expect_lt(abs(e$d[e$variable == "prec"]), 0.5)
  expect_equal(wf$worst$most_separated, "4")
  expect_true(wf$worst$gap_mean < 0 && wf$worst$gap_best < 0)
  expect_equal(wf$folds$rank[wf$folds$fold == "4"], 1)
  out <- gsub("\\s+", " ", paste(capture.output(print(wf)), collapse = " "))
  expect_match(out, "concentrated in this fold", fixed = TRUE)
  expect_match(out, "temp higher", fixed = TRUE)
  expect_match(out, "A poor fold is not a diagnosis", fixed = TRUE)
  # the worst fold under the other discrimination metrics too
  expect_equal(wf$by_metric$worst_fold[wf$by_metric$metric == "TSS"], "4")
})

test_that("homogeneous folds: nothing distinctive, failure not concentrated", {
  d <- wf_data(seed = 3)
  wf <- worst_fold(d, vars = c("temp", "prec"))
  expect_true(all(wf$folds$max_d < 0.5))
  expect_lt(max(abs(wf$effects$d)), 0.5)
  out <- gsub("\\s+", " ", paste(capture.output(print(wf)), collapse = " "))
  expect_match(out, "not distinctive", fixed = TRUE)
  # all folds equally poor: spread, not concentrated
  dp <- wf_data(seed = 4, poor = 1:4)
  wp <- worst_fold(dp, vars = c("temp", "prec"))
  expect_equal(wp$worst$pattern, "spread")
})

test_that("discrimination and calibration can fail in different folds", {
  d <- wf_data(seed = 5)
  # fold 2 ranks well but is squashed towards 0.5: badly calibrated
  i <- d$fold == 2
  d$pred[i] <- 0.45 + 0.1 * d$pred[i]
  # fold 3 is calibrated but ranks poorly
  j <- d$fold == 3
  d$pred[j] <- ifelse(runif(sum(j)) < 0.5, d$pred[j], runif(sum(j)))
  wf <- worst_fold(d)
  bm <- wf$by_metric
  expect_equal(bm$worst_fold[bm$metric == "AUC"], "3")
  expect_equal(bm$worst_fold[bm$metric == "calibration_slope"], "2")
  out <- gsub("\\s+", " ", paste(capture.output(print(wf)), collapse = " "))
  expect_match(out, "fail in different folds", fixed = TRUE)
  expect_null(wf$effects)
})

test_that("error profile against distance from the training records", {
  # far records predicted poorly: AUC falls with distance
  set.seed(6)
  n <- 600
  d <- data.frame(lon = c(runif(500, 10, 12), runif(100, 30, 32)),
                  lat = runif(n, 45, 47))
  d$fold <- c(sample(1:4, 500, TRUE), rep(5, 100))
  d$obs <- rbinom(n, 1, 0.4)
  d$pred <- plogis(4 * d$obs - 2 + rnorm(n, 0, 0.6))
  d$pred[501:600] <- runif(100)
  wf <- worst_fold(d, n_bins = 4)
  pr <- wf$profile[wf$profile$kind == "geographic", ]
  expect_equal(nrow(pr), 4)
  expect_true(all(diff(pr$distance) > 0))
  expect_lt(pr$AUC[4], pr$AUC[1] - 0.2)
  expect_equal(sum(pr$n), n)
  expect_s3_class(plot_worst_fold(wf, "profile"), "ggplot")
  # importance computed elsewhere, profiled over distance
  imp <- data.frame(variable = rep(c("a", "b"), each = 3),
                    distance = rep(c(10, 100, 1000), 2),
                    importance = c(0.6, 0.4, 0.2, 0.4, 0.6, 0.8))
  wi <- worst_fold(d, importance = imp)
  expect_equal(nrow(wi$importance_profile), 6)
  expect_s3_class(plot_worst_fold(wi, "importance"), "ggplot")
  expect_error(worst_fold(d, importance = imp[1:2]), "distance")
  # each record keeps its row of `data`, also when rows are dropped
  d2 <- d
  d2$pred[c(3, 10)] <- NA
  w2 <- worst_fold(d2)
  expect_equal(nrow(w2$points), n - 2)
  expect_false(any(w2$points$row %in% c(3, 10)))
  expect_equal(w2$points$pred, d2$pred[w2$points$row])
})

test_that("errors by stratum, inside and outside the applicability domain", {
  d <- wf_data(seed = 7, n = 800)
  d$veg <- sample(c("forest", "grassland", "bog"), nrow(d), TRUE)
  d$inside <- rbinom(nrow(d), 1, 0.7)
  # bog inside the AOA is predicted at random
  bad <- d$veg == "bog" & d$inside == 1
  d$pred[bad] <- runif(sum(bad))
  wf <- worst_fold(d, strata = "veg", aoa = "inside")
  st <- wf$strata
  expect_setequal(unique(st$part), c("inside AOA", "outside AOA"))
  ins <- st[st$part == "inside AOA", ]
  expect_equal(ins$stratum[which.min(ins$AUC)], "bog")
  expect_lt(min(ins$AUC), attr(st, "pooled")$AUC[
    attr(st, "pooled")$part == "inside AOA"])
  out <- gsub("\\s+", " ", paste(capture.output(print(wf)), collapse = " "))
  expect_match(out, "lowest in bog", fixed = TRUE)
  expect_match(out, "candidate partitions", fixed = TRUE)
  expect_s3_class(plot_worst_fold(wf, "strata"), "ggplot")
  expect_error(worst_fold(d, strata = "nothing"), "strata")
})

test_that("plots, the highlighted fold and input checks", {
  skip_on_cran()
  d <- wf_data(shift = 2, poor = 4)
  wf <- worst_fold(d, vars = c("temp", "prec"))
  expect_s3_class(plot_worst_fold(wf, "effects"), "ggplot")
  expect_error(plot_worst_fold(wf, "strata"), "strata")
  fr <- fold_report(d[c("lon", "lat")], d$fold, occ = d$obs)
  p <- plot_folds(fr, highlight = wf)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$subtitle, "ringed: fold 4", fixed = TRUE)
  expect_s3_class(plot_folds(fr, highlight = 2), "ggplot")
  expect_error(plot_folds(fr, highlight = 9), "No fold")
  f <- tempfile(fileext = ".png")
  plot_worst_fold(wf, "effects", file = f)
  expect_true(file.exists(f))
  expect_error(worst_fold(d, metric = "R2"), "must be one of")
  expect_error(worst_fold(d[d$fold == 1, ]), "two folds")
  # several models: the first, with a message
  d2 <- rbind(cbind(d, model = "a"), cbind(d, model = "b"))
  expect_message(worst_fold(d2), "Auditing model a")
  expect_equal(worst_fold(d2, which_model = "b")$settings$model, "b")
})

test_that("worst_fold leaves out a record without coordinates", {
  set.seed(1)
  d <- data.frame(obs = rbinom(300, 1, 0.5), fold = rep(1:3, 100),
                  lon = runif(300, 10, 20), lat = runif(300, 45, 55))
  d$pred <- plogis(rnorm(300) + d$obs * 2)
  q <- d
  q$lon[5] <- NA
  a <- worst_fold(d[-5, ])
  expect_message(b <- worst_fold(q), "1 of 300 points have no coordinates")
  expect_equal(b$folds, a$folds)
})
