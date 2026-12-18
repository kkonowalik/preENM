envelope <- function(presence, background, env) {
  v <- terra::values(env)
  r <- apply(presence[names(env)], 2, range)
  inside <- rep(TRUE, nrow(v))
  for (k in colnames(v)) inside <- inside & v[, k] >= r[1, k] & v[, k] <= r[2, k]
  as.numeric(inside) * 0.8
}

test_that("the truncation set crosses the treatments on one evaluation set", {
  sim <- simulate_enm_data(seed = 1)
  x <- terra::init(sim$truth, "x")
  units <- truncation_scenario_set(sim$truth, sim$env, full = x > 0,
                                   truncated = x < 19, wide = x < 21,
                                   projection = x >= 19, fit = envelope,
                                   replicates = 3, n_presence = 60)
  tr <- vapply(units, function(u) u$treatment, character(1))
  expect_setequal(unique(tr), c("truncated_narrow", "truncated_wide",
                                "supplemented_wide", "corrected_wide",
                                "random_deletion_wide", "full"))
  # one evaluation set per replicate
  fe <- vapply(units, function(u) u$fingerprint[["evaluation"]], "")
  rp <- vapply(units, function(u) u$replicate, 1)
  expect_true(all(tapply(fe, rp, function(z) length(unique(z))) == 1))
  # the same records in the truncated treatments; same number when
  # supplemented; random deletion matches the correction
  u1 <- units[rp == 1]
  names(u1) <- tr[rp == 1]
  expect_identical(u1$truncated_narrow$records, u1$truncated_wide$records)
  expect_equal(nrow(u1$supplemented_wide$records),
               nrow(u1$truncated_wide$records))
  expect_equal(nrow(u1$random_deletion_wide$records),
               nrow(u1$corrected_wide$records))
  expect_identical(u1$truncated_wide$background,
                   u1$supplemented_wide$background)
  # x is env1: every projection cell is outside the truncated environment
  expect_equal(attr(units, "omitted_share"), 1)
})

test_that("contrasts have known answers with an envelope model", {
  skip_on_cran()
  sim <- simulate_enm_data(seed = 1)
  x <- terra::init(sim$truth, "x")
  units <- truncation_scenario_set(sim$truth, sim$env, full = x > 0,
                                   truncated = x < 19, wide = x < 21,
                                   projection = x >= 19, fit = envelope,
                                   replicates = 3, n_presence = 60)
  b <- benchmark_diagnostics(units, split = NULL,
                             contrasts = truncation_contrasts(), n_boot = 50)
  cn <- b$contrasts
  # the envelope ignores the background: widening it changes nothing
  bg <- cn[cn$contrast == "background_expansion", ]
  expect_true(all(bg$difference == 0))
  # records from the omitted segment reduce the error there
  oc <- cn[cn$contrast == "occurrence_coverage" & cn$use == "omitted", ]
  expect_lt(oc$difference, 0)
  # every treatment is compared with the full-information fit
  vf <- cn[grepl("_vs_full$", cn$contrast), ]
  expect_true(all(vf$second == "full"))
  expect_setequal(unique(vf$first), c("truncated_narrow", "truncated_wide",
                                      "supplemented_wide", "corrected_wide",
                                      "random_deletion_wide"))
  expect_s3_class(plot_benchmark_diagnostics(b, "contrasts"), "ggplot")
  expect_output(print(b), "occurrence_coverage")
})

test_that("polygons, diagnostics and bad input", {
  sim <- simulate_enm_data(seed = 2)
  x <- terra::init(sim$truth, "x")
  dg <- function(presence, background, env, prediction) {
    out <- list(dist = abs(env[[1]] - mean(presence[[names(env)[1]]])))
    attr(out, "direction") <- c(dist = "higher_worse")
    attr(out, "support") <- c(dist = "presence")
    out
  }
  units <- truncation_scenario_set(
    sim$truth, sim$env, full = x > 0, truncated = x < 19, wide = x < 21,
    projection = x >= 19, fit = envelope, diagnose = dg, replicates = 2,
    n_presence = 40,
    polygons = list(proposed = x < 20, area_matched = x > 15,
                    environment_matched = x < 20.5))
  tr <- unique(vapply(units, function(u) u$treatment, ""))
  expect_true(all(c("polygon_proposed", "polygon_area_matched",
                    "polygon_environment_matched") %in% tr))
  expect_equal(units[[1]]$diagnostics$support, "presence")
  expect_equal(names(truncation_contrasts(TRUE))[5:6],
               c("polygon_vs_area", "polygon_vs_environment"))
  expect_error(truncation_scenario_set(sim$truth, sim$env, x > 0, x < 19,
                                       x < 21, x >= 19, fit = 1),
               "function")
  expect_error(truncation_scenario_set(sim$truth, sim$env, x > 0, x < 0,
                                       x < 21, x >= 19, fit = envelope),
               "must not be empty")
})
