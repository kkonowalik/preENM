rmm_value <- function(rm, field) rm$value[rm$field == field]

test_that("rmm_table fills the fields from the workflow objects", {
  sim <- simulate_enm_data(seed = 1, n_presence = 150)
  th <- thin_distance(sim$presence, dist_km = 10, n_rep = 3)
  bg <- sample_background(sim$env, 500, seed = 1)
  ev <- evaluate_models(sim$models, sim$presence, sim$absence)
  folds <- rep(1:4, length.out = 150)
  rm <- rmm_table(spatial_thinning = th, records = sim$presence,
                  background = bg, env = sim$env, evaluation = ev,
                  folds = folds)
  expect_equal(rmm_value(rm, "data$occurrence$presenceSampleSize"), "150")
  expect_equal(rmm_value(rm, "data$occurrence$backgroundSampleSizeSet"),
               "500")
  expect_match(rmm_value(rm, "dataPrep$geographic$spatialThin$rule"),
               paste0("10 km.*", sum(th$data$kept), " of 150 kept"))
  expect_equal(rmm_value(rm, "data$environment$variableNames"),
               paste(names(sim$env), collapse = ", "))
  expect_equal(rmm_value(rm, "data$environment$resolution"),
               paste(signif(terra::res(sim$env), 7), collapse = ", "))
  # independent evaluation data go to evaluationDataStats
  expect_equal(rmm_value(rm, "assessment$evaluationDataStats$AUC"),
               paste(signif(ev$AUC, 4), collapse = ", "))
  expect_equal(rmm_value(rm, "assessment$evaluationDataStats$boyce"),
               paste(signif(ev$Boyce, 4), collapse = ", "))
  expect_equal(rmm_value(rm, "assessment$testingDataStats$AUC"), "")
  expect_equal(rmm_value(rm, "model$partition$numberFolds"), "4")
  expect_true(all(rm$filled_by[rm$value == ""] == ""))
  expect_true(all(rm$value[rm$filled_by != ""] != ""))
  expect_equal(rmm_value(rm, "code$software$packages"),
               paste0("preENM ", utils::packageVersion("preENM")))
})

test_that("cleaning tests go to the right RMMS fields", {
  f <- rmm_cleaning_field(c("duplicate", "at_sea", "climate_limit",
                            "name_unmatched", "too_old", "something_new"))
  expect_equal(f, c("dataPrep$biological$duplicateRemoval$rule",
                    "dataPrep$geographic$pointInPolygon$rule",
                    "dataPrep$environmental$environmentalOutlierRemoval$rule",
                    "dataPrep$biological$taxonomicHarmonization$rule",
                    "dataPrep$biological$questionablePointRemoval$rule",
                    "dataPrep$biological$questionablePointRemoval$rule"))
  expect_true(all(f %in% rmm_fields()$field))
})

test_that("thresholds, user fields, files and errors", {
  sim <- simulate_enm_data(seed = 1, n_presence = 150)
  p <- terra::extract(sim$models[[1]], sim$presence[c("lon", "lat")])[, 2]
  b <- terra::extract(sim$models[[1]], sim$absence[c("lon", "lat")])[, 2]
  th <- thresholds(p, b)
  rm <- rmm_table(thresholds = th, threshold_rule = "maxTSS",
                  records = sim$presence,
                  fields = list("data$occurrence$taxon" = "Species x",
                                "data$occurrence$presenceSampleSize" = 99,
                                "model$algorithm$maxent$featureSet" =
                                  c("L", "Q")))
  expect_equal(rmm_value(rm, "prediction$binary$thresholdSet"),
               as.character(signif(th$threshold[th$rule == "maxTSS"], 4)))
  expect_equal(rmm_value(rm, "prediction$binary$thresholdRule"), "maxTSS")
  expect_equal(rmm_value(rm, "data$occurrence$taxon"), "Species x")
  # the user's entry replaces the automatic one
  expect_equal(rmm_value(rm, "data$occurrence$presenceSampleSize"), "99")
  expect_equal(rm$filled_by[rm$field ==
                              "data$occurrence$presenceSampleSize"], "user")
  expect_equal(rmm_value(rm, "model$algorithm$maxent$featureSet"), "L, Q")
  expect_error(rmm_table(fields = list("data$occurrence$colour" = 1)),
               "Unknown RMMS field")
  expect_error(rmm_table(thresholds = th, threshold_rule = "none"),
               "No threshold")
  expect_error(rmm_table(spatial_thinning = 1), "thin_distance")
  f <- tempfile(fileext = ".csv")
  rmm_table(records = sim$presence, file = f)
  expect_equal(nrow(utils::read.csv(f)), nrow(rmm_fields()))
})

test_that("rmm_table returns an RMM object with numbers as numbers", {
  skip_if_not_installed("rangeModelMetadata")
  sim <- simulate_enm_data(seed = 1, n_presence = 150)
  bg <- sample_background(sim$env, 500, seed = 1)
  r <- rmm_table(records = sim$presence, background = bg, env = sim$env,
                 fields = list("data$occurrence$taxon" = "Species x"),
                 object = TRUE)
  expect_s3_class(r, "RMM")
  expect_identical(r$data$occurrence$presenceSampleSize, 150)
  expect_equal(r$data$environment$resolution, terra::res(sim$env))
  expect_equal(r$data$occurrence$taxon, "Species x")
})

test_that("every field that preENM can fill has its place in the RMM object", {
  skip_if_not_installed("rangeModelMetadata")
  rm <- rmm_fields()
  rm$value <- ifelse(rm$numeric, "1", "x")
  rm$filled_by <- "preENM"
  rm <- rbind(rm, data.frame(field = "model$algorithm$maxent$featureSet",
                             numeric = FALSE, value = "L", filled_by = "user"))
  r <- rmm_object(rm)
  expect_s3_class(r, "RMM")
  got <- vapply(strsplit(rm$field, "$", fixed = TRUE), function(p) {
    as.character(Reduce(`[[`, p, unclass(r)))
  }, character(1))
  expect_equal(got, rm$value)
  # and from a workflow with a filter, whose fields the template lacks
  f <- filter_occurrences(make_fake_gbif(), verbose = FALSE)
  r <- rmm_table(filter = f, object = TRUE)
  expect_match(r$dataPrep$biological$duplicateRemoval$rule, "duplicate \\(")
})
