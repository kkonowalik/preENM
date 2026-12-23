df <- data.frame(model = c("GLM", "GBM", "RF", "SRE"),
                 AUC = c(0.86, 0.88, 0.87, 0.71),
                 TSS = c(0.62, 0.65, 0.66, 0.38),
                 MAE = c(0.30, 0.27, 0.24, 0.41))

test_that("threshold rule keeps all models above the minimum values", {
  s <- select_models(df)
  expect_s3_class(s, "enm_selection")
  expect_setequal(s$model[s$selected], c("GLM", "GBM", "RF"))
  expect_equal(s$model[s$selected], s$model[seq_len(3)])   # selected first
  expect_false(s$pass[s$model == "SRE"])
})

test_that("Pareto rule and tolerance", {
  s <- select_models(df, rule = "pareto")
  expect_setequal(s$model[s$selected], c("GBM", "RF"))
  s2 <- select_models(df, rule = "pareto", criteria = c(AUC = "max"),
                      tol = 0.025)
  expect_setequal(s2$model[s2$selected], c("GBM", "RF", "GLM"))
})

test_that("fallback, override, missing metrics", {
  expect_warning(s <- select_models(df, min_metrics = c(AUC = 0.95)),
                 "Pareto front is selected")
  expect_setequal(s$model[s$selected], c("GBM", "RF"))
  s <- select_models(df, override = "SRE")
  expect_equal(s$model[s$selected], "SRE")
  expect_error(select_models(df, override = "XX"), "Unknown")
  expect_message(select_models(df, min_metrics = c(AUC = 0.8, Boyce = 0.5)),
                 "Boyce")
  df$AUC[2] <- NA            # missing metric: never passes, worst in Pareto
  s <- select_models(df)
  expect_false(s$selected[s$model == "GBM"])
})

test_that("plot_selection returns a ggplot", {
  s <- select_models(df)
  expect_s3_class(plot_selection(s), "ggplot")
  expect_s3_class(plot_selection(s, x_metric = "TSS"), "ggplot")
  expect_error(plot_selection(df), "select_models")
  expect_error(plot_selection(s, x_metric = "nope"), "not found")
})

test_that("maximum values for lower-is-better metrics", {
  df <- data.frame(model = c("A", "B", "C"), AUC = c(0.9, 0.92, 0.91),
                   TSS = 0.7, MAEbal = c(0.21, 0.33, 0.22))
  s <- select_models(df, max_metrics = c(MAEbal = 0.3), plot = FALSE)
  expect_equal(sort(s$model[s$selected]), c("A", "C"))
  expect_equal(attr(s, "max_metrics"), c(MAEbal = 0.3))
  expect_output(print(s), "MAEbal <= 0.3")
  expect_message(select_models(df, max_metrics = c(x = 1), plot = FALSE),
                 "ignored")
  p <- plot_selection(s, "MAEbal", "AUC")
  expect_match(p$labels$subtitle, "required values")
})

test_that("select_variables() warns when a flagged variable is selected", {
  sim <- simulate_enm_data(seed = 1)
  e1 <- sim$env[["env1"]]
  e2 <- sim$env[["env2"]]
  now <- c(e1, e2)
  names(now) <- c("bio1", "bio18")
  es <- sample_environment(list(present = now), n = 1000, seed = 1,
                           verbose = FALSE)
  expect_warning(select_variables(es, sizes = 2), "Booth")
})

test_that("compatible sets are exactly the subsets that pass the pair check", {
  set.seed(4)
  n <- 12
  Cmp <- matrix(stats::runif(n * n) > 0.4, n)
  Cmp[lower.tri(Cmp)] <- t(Cmp)[lower.tri(Cmp)]
  diag(Cmp) <- TRUE
  for (k in 1:5) {
    brute <- utils::combn(n, k)
    ok <- apply(brute, 2, function(i) all(Cmp[i, i]))
    got <- compatible_sets(Cmp, k, 1e6)
    key <- function(m) sort(apply(m, 2, paste, collapse = "-"))
    expect_equal(key(got), key(brute[, ok, drop = FALSE]))
  }
  # above the limit: NULL (the caller stops with advice)
  full <- matrix(TRUE, 10, 10)
  expect_null(compatible_sets(full, 5, 100))
  expect_equal(ncol(compatible_sets(full, 5, 1e4)), choose(10, 5))
  # no compatible pair at all: no sets of 2
  none <- diag(4) == 1
  expect_equal(ncol(compatible_sets(none, 2, 10)), 0)
})

test_that("a single model can be selected", {
  d <- data.frame(model = c("A", "B"), AUC = c(0.9, 0.7), TSS = c(0.7, 0.3),
                  MAE = c(0.2, 0.4))
  x <- select_models(d[1, ], plot = FALSE)
  expect_equal(x$rank_mean, 1)
  expect_true(x$selected && x$pareto && x$pass)
  expect_output(print(x), "SELECTED: A (1 of 1 models)", fixed = TRUE)
  expect_warning(y <- select_models(d[2, ], plot = FALSE), "Pareto front")
  expect_true(y$selected)
})

test_that("the criteria of the evaluation are kept", {
  tab <- data.frame(obs = rep(1:0, each = 50))
  set.seed(4)
  for (k in c("a", "b", "c", "d")) {
    tab[[k]] <- stats::plogis(stats::rnorm(1, 0, 1) + 2 * (tab$obs - 0.5) +
                                stats::rnorm(100, 0, stats::runif(1, 0.5, 2)))
  }
  crit <- c(Boyce = "max", MAEbal = "min")
  ev <- evaluate_models(data = tab, criteria = crit, tol = 0.02)
  s <- select_models(ev, rule = "pareto", plot = FALSE)
  expect_equal(attr(s, "criteria"), crit)
  expect_setequal(s$model[s$pareto], ev$model[ev$pareto_front == 1])
  # given criteria win, and a plain table has the usual ones
  s <- select_models(ev, rule = "pareto", criteria = c(AUC = "max"),
                     plot = FALSE)
  expect_equal(names(attr(s, "criteria")), "AUC")
  s <- select_models(as.data.frame(unclass(ev)), plot = FALSE)
  expect_equal(attr(s, "criteria"), c(AUC = "max", MAE = "min"))
})
