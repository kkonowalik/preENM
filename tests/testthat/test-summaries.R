# Every main result opens with an "IN SHORT" summary in plain words

short <- function(x) {
  out <- capture.output(print(x))
  i <- match("IN SHORT", out)
  expect_false(is.na(i))
  end <- which(out == "" & seq_along(out) > i)
  end <- if (length(end)) end[1] - 1 else length(out)
  gsub("\\s+", " ", paste(out[(i + 1):end], collapse = " "))
}

test_that("an evaluation names the best trade-offs and the first model", {
  d <- data.frame(obs = rep(1:0, each = 50),
                  good = c(rep(0.9, 45), rep(0.2, 5), rep(0.1, 45), rep(0.8, 5)),
                  poor = rep(c(0.4, 0.6), 50))
  ev <- evaluate_models(data = d)
  s <- short(ev)
  expect_match(s, "trade-offs? between AUC and MAE: good")
  expect_match(s, "First in the ranking: good \\(AUC 0.9")
  expect_no_match(s, "0.7")
  # no model separates the classes
  s <- short(evaluate_models(data = d[c("obs", "poor")]))
  expect_match(s, "Only one model")
  expect_match(s, "AUC is 0.5")
})

test_that("a selection says what was selected and why", {
  df <- data.frame(model = c("A", "B", "C"), AUC = c(0.9, 0.85, 0.6),
                   TSS = c(0.7, 0.65, 0.2), MAE = c(0.2, 0.3, 0.4))
  expect_match(short(select_models(df, plot = FALSE)),
               "SELECTED: A, B \\(2 of 3 models\\).*required values")
  expect_match(short(select_models(df, rule = "pareto", plot = FALSE)),
               "SELECTED: A \\(1 of 3 models\\).*Pareto front")
  s <- suppressWarnings(select_models(df, min_metrics = c(AUC = 0.95),
                                      plot = FALSE))
  expect_match(short(s), "No model reaches the required values")
  expect_match(short(select_models(df, override = "C", plot = FALSE)),
               "by hand")
})

test_that("a cross-validation says whether the folds separate the models", {
  set.seed(1)
  n <- 600
  d <- data.frame(fold = rep(1:3, n / 3), obs = rep(1:0, each = n / 2))
  long <- rbind(
    data.frame(d, model = "good", pred = stats::plogis(
      3 * (d$obs - 0.5) + stats::rnorm(n))),
    data.frame(d, model = "poor", pred = stats::runif(n)))
  s <- short(evaluate_cv(long))
  expect_match(s, "good has the highest mean AUC")
  expect_match(s, "larger than")
  twin <- long[long$model == "good", ]
  twin$model <- "twin"
  twin$pred <- twin$pred + stats::rnorm(n, 0, 1e-4)
  twin$pred <- pmin(pmax(twin$pred, 0), 1)
  expect_match(short(evaluate_cv(rbind(long[long$model == "good", ], twin))),
               "do not tell them apart")
})

test_that("records: filter, thinning, block size, relevance", {
  sim <- simulate_enm_data(seed = 1)
  p <- sim$presence
  names(p)[1:2] <- c("lon", "lat")
  p <- rbind(p, p[1:5, ], data.frame(p[1, ], row.names = NULL))
  f <- suppressMessages(filter_occurrences(p, verbose = FALSE))
  n <- nrow(kept(f))
  s <- short(f)
  expect_match(s, paste0(n, " of ", nrow(p), " records are kept"))
  expect_match(s, "duplicate \\(6\\)")
  expect_match(s, "tests did not run")
  th <- suppressMessages(thin_environment(sim$presence, sim$env, seed = 1,
                                          verbose = FALSE))
  s <- short(th)
  expect_match(s, paste0(sum(th$data$kept), " of ", nrow(sim$presence)))
  expect_match(s, "range of every layer is unchanged")
  b <- suppressMessages(suggest_block_size(sim$env, 300))
  expect_match(short(b), paste0("blocks of about ", b$block_size_km, " km"))
  v <- suppressMessages(variable_relevance(sim$presence, sim$env, n_null = 9,
                                           n_bg = 300))
  s <- short(v)
  for (l in v$layer[v$relevant]) expect_match(s, l)
})

test_that("areas: M, the linking distance and the scenarios", {
  sim <- simulate_enm_data(seed = 1)
  m <- suppressMessages(delimit_m(sim$presence, link_km = 120))
  s <- short(m)
  km2 <- m$report$area_km2[m$report$part == "M"]
  expect_match(s, formatC(round(km2), format = "d", big.mark = " "))
  expect_match(s, "all records")
  l <- suppressMessages(linking_distance(sim$presence, link_km = 100))
  expect_match(short(l), "100 km apart.*2 clusters")
  sc <- suppressMessages(m_scenarios(sim$presence, link_km = 120))
  expect_match(short(sc), "smallest.*largest")
})

test_that("truncation and the shift of conditions", {
  sim <- simulate_enm_data(seed = 1)
  tr <- suppressMessages(niche_truncation(sim$presence, sim$env, n = 1000))
  expect_match(short(tr), "not truncated on any layer")
  hi <- terra::extract(sim$env, sim$presence[1:2], ID = FALSE)[[1]]
  cut <- terra::mask(sim$env, sim$env[[1]] < stats::median(hi, na.rm = TRUE),
                     maskvalues = 0)
  tr <- suppressMessages(suppressWarnings(
    niche_truncation(sim$presence, cut, n = 1000)))
  expect_match(short(tr), "env1 \\(high end\\)")
  expect_match(short(environment_shift(sim$env, sim$env)), "little change")
  # only new conditions: the sentence about them starts with a capital
  es <- environment_shift(sim$env, sim$env)
  es$disappearing[] <- 0.01
  es$novel[] <- 0.5
  expect_match(short(es), "new ones\\. Predictions in the new")
  es$disappearing[] <- 0.2
  expect_match(short(es), "records; predictions in the new")
})
