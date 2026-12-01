test_that("download_regions checks its arguments before downloading", {
  expect_error(download_regions("hydrobasins", path = tempdir()),
               "hydrobasins_region")
  expect_error(download_regions("hydrobasins", path = tempdir(),
                                hydrobasins_region = "eu",
                                hydrobasins_level = 13), "1 to 12")
  expect_error(download_regions("nonsense"), "should be one of")
})

test_that("download_regions fetches TDWG botanical countries", {
  skip_on_cran()
  skip_on_ci()
  skip_if_offline("raw.githubusercontent.com")
  p <- file.path(tempdir(), "regions_test")
  x <- download_regions("wgsrpd3", path = p, extent = c(14, 24, 49, 55))
  expect_s3_class(x, "sf")
  expect_true("Poland" %in% x$LEVEL3_NAM)          # wholly inside
  expect_false("Spain" %in% x$LEVEL3_NAM)          # outside the extent
  log <- utils::read.csv(file.path(p, "preENM_sources.csv"))
  expect_match(log$source[1], "TDWG")
})
