rs_curve <- function(g, v, x, y) {
  data.frame(group = g, variable = v, value = x, suitability = y)
}
rs_data <- function(ranges, n = 300, seed = 1) {
  set.seed(seed)
  do.call(rbind, lapply(names(ranges), function(g) {
    d <- data.frame(group = rep(g, n))
    for (v in names(ranges[[g]])) {
      d[[v]] <- runif(n, ranges[[g]][[v]][1], ranges[[g]][[v]][2])
    }
    d
  }))
}

test_that("identical curves give zero divergence", {
  x <- seq(0, 10, length.out = 51)
  cv <- rbind(rs_curve("a", "t", x, dnorm(x, 5, 2)),
              rs_curve("b", "t", x, dnorm(x, 5, 2)))
  d <- rs_data(list(a = list(t = c(0, 10)), b = list(t = c(0, 10))))
  rs <- response_stability(cv, d)
  expect_equal(rs$pairs$divergence, 0)
  expect_false(rs$pairs$sign_change)
  expect_equal(rs$ranking$grade, "stable")
  # identical shapes at different heights: equal once standardised
  cv2 <- rbind(rs_curve("a", "t", x, dnorm(x, 5, 2)),
               rs_curve("b", "t", x, 0.3 * dnorm(x, 5, 2)))
  expect_equal(response_stability(cv2, d)$pairs$divergence, 0)
  expect_gt(response_stability(cv2, d, standardise = "none")$pairs$divergence,
            0)
})

test_that("a difference only where one group has no data is not instability", {
  x <- seq(0, 30, length.out = 121)
  ya <- plogis((x - 10) / 2)
  yb <- ifelse(x <= 20, ya, ya * (1 - (x - 20) / 10))   # falls above 20
  cv <- rbind(rs_curve("a", "t", x, ya), rs_curve("b", "t", x, yb))
  # a sampled 0-20 only; b the whole gradient
  d <- rs_data(list(a = list(t = c(0, 20)), b = list(t = c(0, 30))))
  rs <- response_stability(cv, d)
  p <- rs$pairs
  expect_lt(p$shared_high, 20.01)
  expect_lt(p$divergence, 0.01)
  expect_false(p$sign_change)
  expect_gt(p$outside_share, 0.3)
  expect_gt(p$divergence_outside, 0.1)
  expect_equal(rs$ranking$grade, "stable")
  out <- gsub("\\s+", " ", paste(capture.output(print(rs)), collapse = " "))
  expect_match(out, "only outside the shared support", fixed = TRUE)
  # with the support of the curves only, this cannot be told: a message
  expect_message(response_stability(cv), "No `data`")
})

test_that("a reversal of direction inside the shared support is flagged", {
  x <- seq(0, 10, length.out = 101)
  cv <- rbind(rs_curve("a", "t", x, plogis(x - 5)),
              rs_curve("b", "t", x, plogis(5 - x)))
  d <- rs_data(list(a = list(t = c(0, 10)), b = list(t = c(0, 10))))
  rs <- response_stability(cv, d)
  expect_true(rs$pairs$sign_change)
  expect_gt(rs$pairs$reversed_share, 0)
  out <- gsub("\\s+", " ", paste(capture.output(print(rs)), collapse = " "))
  expect_match(out, "reverses within the shared support for t", fixed = TRUE)
  # a curve that only gets steeper does not reverse
  cv2 <- rbind(rs_curve("a", "t", x, plogis(x - 5)),
               rs_curve("b", "t", x, plogis(2 * (x - 5))))
  expect_false(response_stability(cv2, d)$pairs$sign_change)
})

test_that("the ranking follows the divergence computed by hand", {
  x <- seq(0, 1, length.out = 101)
  base <- 0.5 + 0.5 * x
  shifts <- c(p1 = 0.02, p2 = 0.3, p3 = 0.1)
  cv <- do.call(rbind, lapply(names(shifts), function(v) {
    rbind(rs_curve("a", v, x, base),
          rs_curve("b", v, x, base * (1 - shifts[[v]] * x)))
  }))
  d <- rs_data(list(a = list(p1 = c(0, 1), p2 = c(0, 1), p3 = c(0, 1)),
                    b = list(p1 = c(0, 1), p2 = c(0, 1), p3 = c(0, 1))))
  rs <- response_stability(cv, d, support_q = c(0, 1))
  hand <- vapply(names(shifts), function(v) {
    sh <- rs$pairs[rs$pairs$variable == v, ]
    xg <- seq(sh$shared_low, sh$shared_high, length.out = 100)
    a <- approx(x, base / max(base), xg)$y
    yb <- base * (1 - shifts[[v]] * x)
    b <- approx(x, yb / max(yb), xg)$y
    mean(abs(a - b))
  }, numeric(1))
  expect_equal(rs$ranking$variable, names(sort(hand, decreasing = TRUE)))
  expect_equal(rs$ranking$divergence, unname(sort(hand, decreasing = TRUE)),
               tolerance = 1e-8)
  expect_equal(rs$ranking$rank, 1:3)
})

test_that("curves from fitted values, transfer, several groups and plots", {
  set.seed(4)
  n <- 300
  fv <- data.frame(group = rep(c("a", "b", "c"), each = n),
                   t = runif(3 * n, 0, 10))
  fv$pred <- ifelse(fv$group == "c", plogis(5 - fv$t), plogis(fv$t - 5)) +
    rnorm(3 * n, 0, 0.02)
  rs <- response_stability(fv)
  expect_true(rs$settings$derived)
  expect_equal(nrow(rs$pairs), 3)
  expect_equal(rs$ranking$pair, "a vs c")
  out <- gsub("\\s+", " ", paste(capture.output(print(rs)), collapse = " "))
  expect_match(out, "derived by a loess smoother", fixed = TRUE)
  ab <- rs$pairs[rs$pairs$group_a == "a" & rs$pairs$group_b == "b", ]
  expect_lt(ab$divergence, 0.05)
  # transfer between the groups: from records, and as AUC
  tr <- data.frame(from = rep(c("a", "c"), each = 100), to = "b",
                   obs = rep(c(1, 0), 100))
  tr$pred <- ifelse(tr$from == "a", ifelse(tr$obs == 1, 0.8, 0.2),
                    runif(200))
  r2 <- response_stability(fv, transfer = tr)
  expect_equal(r2$transfer$AUC[r2$transfer$from == "a"], 1)
  expect_equal(r2$pairs$AUC_a_to_b[r2$pairs$group_a == "a" &
                                      r2$pairs$group_b == "b"], 1)
  r3 <- response_stability(fv, transfer = data.frame(from = "a", to = "c",
                                                     AUC = 0.6))
  expect_equal(r3$pairs$AUC_a_to_b[r3$pairs$group_b == "c" &
                                      r3$pairs$group_a == "a"], 0.6)
  expect_s3_class(plot_response_stability(rs), "ggplot")
  f <- tempfile(fileext = ".png")
  plot_response_stability(rs, file = f)
  expect_true(file.exists(f))
  expect_error(plot_response_stability(rs, "zz"), "Unknown")
  expect_error(response_stability(fv[fv$group == "a", ]), "two groups")
  expect_error(response_stability(data.frame(group = 1, x = 1)), "needs")
  expect_error(response_stability(fv, transfer = data.frame(a = 1)), "from")
})
