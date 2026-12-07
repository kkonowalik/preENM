test_that("the sensitivity family is documented and its printouts say so", {
  expect_output(sensitivity_footer("the grain"),
                "how much the result depends on the grain")
  # every function of the help page exists and is exported
  fns <- c("filter_sensitivity", "m_scenarios", "linking_stability",
           "climate_source_compare", "jitter_uncertainty",
           "coordinate_spread", "thin_distance", "thin_environment",
           "background_sufficiency", "bias_sensitivity", "grain_sensitivity",
           "importance_stability", "cv_sensitivity", "ensemble_scenarios",
           "thresholds", "range_metrics", "transfer_bias_test",
           "partition_uncertainty", "overlap_scenarios", "m_minimal",
           "niche_truncation", "evaluate_models", "weight_sensitivity",
           "response_stability", "collector_sensitivity", "biotic_velocity",
           "climate_velocity_sensitivity")
  expect_true(all(fns %in% getNamespaceExports("preENM")))
  imp <- expand.grid(variable = c("a", "b", "c"), run = 1:4,
                     stringsAsFactors = FALSE)
  imp$importance <- c(a = 3, b = 2, c = 1)[imp$variable]
  expect_output(print(importance_stability(imp)),
                "A preENM sensitivity analysis")
})

test_that("printouts name the choice only when alternatives were run", {
  foot <- "A preENM sensitivity analysis"
  sim <- simulate_enm_data(seed = 1, n_presence = 60)
  # thinning: replicate runs are a sensitivity analysis, a single run is not
  expect_output(print(thin_distance(sim$presence, dist_km = 25, n_rep = 3,
                                    seed = 1)), "depends on which records")
  expect_false(any(grepl(foot, capture.output(print(
    thin_distance(sim$presence, dist_km = 25, n_rep = 1, seed = 1))))))
  # thresholds: several rules, or a single one
  tab <- extract_predictions(sim$models[["GLM"]], sim$presence, sim$absence)
  expect_output(print(thresholds(tab, rules = c("maxSSS", "p10"))),
                "depends on the threshold")
  expect_false(any(grepl(foot, capture.output(print(
    thresholds(tab, rules = "p10"))))))
  # evaluation: only with the bootstrap
  ev <- evaluate_models(sim$models, sim$presence, sim$absence,
                        data_type = "absence")
  expect_false(any(grepl(foot, capture.output(print(ev)))))
  evb <- evaluate_models(sim$models, sim$presence, sim$absence,
                         data_type = "absence", n_boot = 20, seed = 1)
  expect_output(print(evb), "behind the ranking of models")
  # filter thresholds: still a data.frame, printed with the closing line
  occ <- data.frame(decimalLongitude = c(10.1234, 11.2345, 12.3456),
                    decimalLatitude = 46.4321, built = c(0.5, 4, 20))
  res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
                            verbose = FALSE)
  res$data$built_pct <- res$data$built
  res$data$reason <- NA      # as if no other test had removed a record
  fs <- filter_sensitivity(res, "built_pct", c(1, 5, 10))
  expect_s3_class(fs, "data.frame")
  expect_equal(fs$removed, c(2, 1, 1))
  out <- gsub("\\s+", " ", paste(capture.output(print(fs)), collapse = " "))
  expect_match(out, "remove 1 to 2 of the 3 records")
  expect_match(out, "depends on the filter threshold")
  res$data$reason <- "at_sea"
  expect_output(print(filter_sensitivity(res, "built_pct", 5)),
                "nothing to judge")
})
