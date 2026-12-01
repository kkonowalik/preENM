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
           "partition_uncertainty", "overlap_scenarios")
  expect_true(all(fns %in% getNamespaceExports("preENM")))
  imp <- expand.grid(variable = c("a", "b", "c"), run = 1:4,
                     stringsAsFactors = FALSE)
  imp$importance <- c(a = 3, b = 2, c = 1)[imp$variable]
  expect_output(print(importance_stability(imp)),
                "A preENM sensitivity analysis")
})
