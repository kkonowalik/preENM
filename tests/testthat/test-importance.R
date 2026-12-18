test_that("identical rankings give W = 1 and the known summaries", {
  imp <- expand.grid(variable = c("a", "b", "c", "d"), run = 1:6,
                     stringsAsFactors = FALSE)
  imp$importance <- c(a = 40, b = 30, c = 20, d = 10)[imp$variable]
  st <- importance_stability(imp)
  expect_equal(st$agreement$W[1], 1)
  expect_equal(st$variables$variable, c("a", "b", "c", "d"))
  expect_equal(st$variables$mean_share, c(0.4, 0.3, 0.2, 0.1))
  expect_equal(st$variables$mean_rank, 1:4)
  expect_equal(st$variables$sd_rank, rep(0, 4))
  expect_equal(st$variables$top_share, c(1, 0, 0, 0))
  expect_output(print(st), "strongly")
})

test_that("Kendall's W matches its formula; groups and algorithms", {
  # three runs ranking three variables: hand computation of W
  imp <- data.frame(run = rep(1:3, each = 3),
                    variable = rep(c("x", "y", "z"), 3),
                    importance = c(3, 2, 1,  3, 1, 2,  2, 3, 1))
  st <- importance_stability(imp)
  ranks <- rbind(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3))
  Rj <- colSums(ranks)
  W <- 12 * sum((Rj - mean(Rj))^2) / (3^2 * (3^3 - 3))
  expect_equal(st$agreement$W[1], W)
  # the top variable differs between regions
  g <- expand.grid(variable = c("t", "p"), run = 1:3,
                   region = c("north", "south"), algorithm = c("A", "B"),
                   stringsAsFactors = FALSE)
  g$importance <- ifelse(g$region == "north",
                         ifelse(g$variable == "t", 9, 1),
                         ifelse(g$variable == "t", 1, 9))
  sg <- importance_stability(g, group = "region")
  expect_equal(sg$groups$top_variable, c("t", "p"))
  expect_output(print(sg), "differs between groups")
  # each variable is first in one region: mean ranks tie (1.5) in both
  # algorithms, so their rank correlation is undefined
  expect_true(is.na(sg$algorithms$spearman))
  # the printout says so instead of a correlation of Inf, without warning
  expect_warning(out <- capture.output(print(sg)), NA)
  out <- gsub("\\s+", " ", paste(out, collapse = " "))
  expect_match(out, "cannot be judged", fixed = TRUE)
  expect_no_match(out, "Inf", fixed = TRUE)
  expect_s3_class(plot_importance_stability(sg), "ggplot")
  expect_error(importance_stability(g, group = "zone"), "not found")
})

test_that("one run or missing values give a plain statement", {
  one <- data.frame(variable = c("a", "b", "c"), importance = c(5, 3, 2))
  st <- importance_stability(one)
  said <- function(x) gsub(" +", " ", paste(
    utils::capture.output(print(x)), collapse = " "))
  out <- said(st)
  expect_match(out, "cannot be judged from one run")
  expect_false(grepl("computed|W = NA", out))
  expect_match(out, "a is the most important on average (50% of", fixed = TRUE)
  expect_no_match(ggplot2::ggplot_build(
    plot_importance_stability(st))$plot$labels$subtitle, "NA")
  one$importance <- NA_real_
  expect_output(print(importance_stability(one)), "nothing to rank")
  # one algorithm and one group without any value
  two <- expand.grid(variable = c("a", "b"), algorithm = c("G", "R"),
                     stringsAsFactors = FALSE)
  two$importance <- c(2, 1, NA, NA)
  two$region <- two$algorithm
  x <- importance_stability(two, group = "region")
  expect_equal(x$groups$top_variable, c("a", NA))
  expect_match(said(x), "only one run has a value for every variable")
})
