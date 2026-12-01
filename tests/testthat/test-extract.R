
test_that("the old name crs still works, with a deprecation warning", {
  sim <- simulate_enm_data(seed = 1, n_presence = 60)
  expect_warning(f <- spatial_folds(sim$presence, k = 2, block_size = 100,
                                    crs = "EPSG:4326", seed = 1),
                 "deprecated in spatial_folds\\(\\)")
  f2 <- spatial_folds(sim$presence, k = 2, block_size = 100,
                      points_crs = "EPSG:4326", seed = 1)
  expect_identical(f, f2)
})

test_that("extract_predictions says which class of points is missing", {
  sim <- simulate_enm_data(seed = 1, n_presence = 60)
  expect_error(extract_predictions(sim$models, sim$presence,
                                   sim$presence[0, ]),
               "No absence or background points")
  expect_error(extract_predictions(sim$models, sim$presence[0, ],
                                   sim$absence), "No presence points")
})
