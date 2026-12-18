test_that("a seed leaves the user's random numbers alone", {
  set.seed(42)
  before <- .Random.seed
  a <- simulate_enm_data(seed = 1)
  expect_identical(.Random.seed, before)
  expect_identical(simulate_enm_data(seed = 1)$presence, a$presence)
  simulate_enm_data()                        # without a seed it draws on
  expect_false(identical(.Random.seed, before))
})
