test_that("group and temporal folds have the known sizes", {
  g <- rep(letters[1:6], times = 6:1)
  expect_equal(as.vector(group_folds(g)), match(g, letters[1:6]))
  f <- group_folds(g, k = 3)
  expect_equal(as.vector(table(f)), c(7, 7, 7))   # 6+1, 5+2, 4+3
  expect_equal(length(unique(paste(g, f))), 6)     # a group stays in one fold
  y <- seq(1950, 2020, by = 10)
  expect_equal(as.vector(temporal_folds(y, k = 4)), rep(1:4, each = 2))
  expect_equal(attr(temporal_folds(y, k = 4), "years"),
               c("1950-1960", "1970-1980", "1990-2000", "2010-2020"))
  yy <- c(rep(2000, 5), 2001:2005)                 # a year never splits
  ft <- temporal_folds(yy, k = 2)
  expect_equal(length(unique(ft[yy == 2000])), 1)
  expect_error(temporal_folds(c(2000, 2001), k = 3), "distinct years")
  expect_error(group_folds(rep("a", 3)), "two groups")
})

test_that("buffer_exclusion drops the training points near the test fold", {
  # points along the x axis, 10 km apart (projected, metres)
  pts <- data.frame(x = c(0, 10, 20, 30, 100) * 1000, y = 0)
  fold <- c(1, 2, 2, 2, 2)
  ex <- buffer_exclusion(pts, fold, buffer_km = 15, points_crs = "EPSG:3035")
  # fold 1 = point 1: points 2 (10 km) is dropped, 3 (20 km) is not
  expect_equal(ex[, 1], c(FALSE, TRUE, FALSE, FALSE, FALSE))
  # fold 2 = points 2-5: point 1 is 10 km from point 2, dropped
  expect_equal(ex[, 2], c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(unname(attr(ex, "share_dropped")), c(1 / 4, 1))
})

test_that("spatial_folds can shift its grid", {
  sim <- simulate_enm_data(seed = 1, n_presence = 150, n_absence = 600)
  pts <- rbind(cbind(sim$presence, occ = 1), cbind(sim$absence, occ = 0))
  f0 <- spatial_folds(pts, k = 4, block_size = 100, occ = pts$occ, seed = 1)
  f0b <- spatial_folds(pts, k = 4, block_size = 100, occ = pts$occ, seed = 1,
                       shift = FALSE)
  expect_equal(f0, f0b)
  f1 <- spatial_folds(pts, k = 4, block_size = 100, occ = pts$occ, seed = 1,
                      shift = TRUE)
  f2 <- spatial_folds(pts, k = 4, block_size = 100, occ = pts$occ, seed = 2,
                      shift = TRUE)
  expect_false(identical(attr(f1, "block"), attr(f2, "block")))
})

test_that("cv_sensitivity reports changes of metric and ranking", {
  mk <- function(auc) structure(data.frame(model = c("A", "B", "C"),
                                           AUC = auc),
                                class = c("enm_cv", "data.frame"))
  cs <- cv_sensitivity(random = mk(c(0.92, 0.90, 0.85)),
                       blocks = mk(c(0.80, 0.83, 0.74)))
  expect_equal(cs$best, c(random = "A", blocks = "B"))
  expect_equal(cs$by_model$range, c(0.12, 0.07, 0.11), tolerance = 1e-9)
  # ranks A,B,C = 1,2,3 and 2,1,3: Spearman 0.5
  expect_equal(cs$rank_agreement$spearman, 0.5)
  expect_output(print(cs), "depends on the design")
  expect_s3_class(plot_cv_sensitivity(cs), "ggplot")
  same <- cv_sensitivity(list(a = mk(c(0.9, 0.8, 0.7)),
                              b = mk(c(0.9, 0.8, 0.7))))
  expect_output(print(same), "same under every design")
  expect_error(cv_sensitivity(a = mk(c(0.9, 0.8, 0.7))), "two or more")
})

test_that("the geographic-distance null rewards closeness to records", {
  # fold 2 holds a presence 1 km from training presences, background far
  pts <- data.frame(x = c(0, 1, 500, 501, 1, 300) * 1000, y = 0)
  occ <- c(1, 1, 1, 1, 1, 0)
  fold <- c(1, 1, 3, 3, 2, 2)
  g <- geographic_null(pts, fold, occ, points_crs = "EPSG:3035")
  expect_equal(g$by_fold$AUC[g$by_fold$fold == 2], 1)
  # reversed: the background next to the records, the presence far away
  occ2 <- c(1, 1, 1, 1, 0, 1)
  g2 <- geographic_null(pts, fold, occ2, points_crs = "EPSG:3035")
  expect_equal(g2$by_fold$AUC[g2$by_fold$fold == 2], 0)
  # folds without both classes give NA
  expect_true(is.na(g$by_fold$AUC[g$by_fold$fold == 1]))
  cv <- data.frame(model = c("m1", "m2"), AUC = c(0.95, 1.01))
  g3 <- geographic_null(pts, fold, occ, cv = cv, points_crs = "EPSG:3035")
  expect_equal(g3$models$above_null, c(FALSE, TRUE))
  expect_output(print(g3), "Not above the null: m1")
})

test_that("points without coordinates are never used for training", {
  p <- data.frame(lon = c(10, NA, 10.05, 10.5, 11, 12), lat = 50)
  f <- c(1, 1, 2, 2, 1, 2)
  a <- buffer_exclusion(p[-2, ], f[-2], buffer_km = 10)
  b <- suppressMessages(buffer_exclusion(p, f, buffer_km = 10))
  expect_equal(b[-2, ], a[, ])
  expect_true(all(b[2, ]))
  expect_equal(attr(b, "share_dropped"), attr(a, "share_dropped"))
})

test_that("cv_sensitivity ranks the shared models only, and reports ties", {
  a <- data.frame(model = c("a", "b", "c"), AUC = c(0.9, 0.8, 0.7))
  b <- data.frame(model = c("b", "c"), AUC = c(0.85, 0.8))
  expect_message(x <- cv_sensitivity(A = a, B = b), "Left out.*: a")
  expect_equal(unname(x$best), c("b", "b"))
  expect_equal(x$table$rank, c(1, 2, 1, 2))
  tie <- data.frame(model = c("a", "b", "c"), AUC = 0.8)
  y <- cv_sensitivity(A = tie, B = a)
  out <- paste(utils::capture.output(print(y)), collapse = " ")
  expect_match(out, "cannot be judged")
  expect_false(grepl("Inf", out))
})
