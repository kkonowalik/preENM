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

test_that("aggregate_ghs gives the mean and the maximum of the fine cells", {
  # 100 m cells in Mollweide, 50 m2 built in each and one fully built cell
  g <- terra::rast(xmin = 1e6, xmax = 1.02e6, ymin = 5e6, ymax = 5.02e6,
                   resolution = 100, crs = "ESRI:54009", vals = 50)
  g[100, 100] <- 10000
  f <- tempfile(fileext = ".tif")
  terra::writeRaster(g, f)
  xy <- terra::xyFromCell(g, terra::cellFromRowCol(g, 100, 100))
  p <- terra::project(terra::vect(xy, crs = "ESRI:54009"), "EPSG:4326")
  ll <- as.vector(terra::crds(p))
  d <- tempfile("ghs")
  out <- suppressMessages(aggregate_ghs(
    f, d, extent = c(ll[1] - 0.045, ll[2] - 0.035, ll[1] + 0.045,
                     ll[2] + 0.035), res = 0.01))
  expect_named(out, c("mean", "max"))
  expect_true(all(file.exists(out)))
  mx <- terra::rast(out[["max"]])
  mn <- terra::rast(out[["mean"]])
  expect_equal(terra::extract(mx, p, ID = FALSE)[[1]], 10000)
  expect_equal(min(terra::values(mn)), 50, tolerance = 1e-6)
  expect_gt(terra::extract(mn, p, ID = FALSE)[[1]], 50)
  expect_lt(terra::extract(mn, p, ID = FALSE)[[1]], 1000)
  expect_error(aggregate_ghs("nofile.tif", d), "File not found")
})

test_that("download_shoreline reuses its file and explains a failure", {
  d <- tempfile("coast")
  shp <- file.path(d, "GSHHS_shp", "l", "GSHHS_l_L1.shp")
  gone <- paste0("file:///", tempfile("none"), ".zip")
  expect_error(suppressMessages(download_shoreline(d, "l", urls = gone)),
               "by hand")
  dir.create(dirname(shp), recursive = TRUE)
  file.create(shp)
  expect_equal(download_shoreline(d, "l", urls = gone), shp)
  expect_match(formals(download_shoreline)$urls[[2]], "^https://.*[.]zip$")
})

test_that("download_landcover asks geodata and logs the source", {
  skip_if_not_installed("geodata")
  d <- tempfile("lc")
  asked <- NULL
  local_mocked_bindings(landcover = function(var, path, ...) {
    asked <<- var
    f <- file.path(path, paste0("WorldCover_", var, "_30s.tif"))
    terra::writeRaster(terra::rast(nrows = 2, ncols = 2, vals = 1:4), f)
    terra::rast(f)
  }, .package = "geodata")
  x <- download_landcover("cropland", d)
  expect_equal(asked, "cropland")
  expect_s4_class(x, "SpatRaster")
  log <- utils::read.csv(file.path(d, "preENM_sources.csv"))
  expect_match(log$source, "WorldCover")
  expect_equal(log$note, "variable cropland")
})

test_that("download_chelsa_monthly picks the files of each month and keeps them", {
  src <- tempfile("src")
  dir.create(src)
  nm <- sprintf("CHELSA_%s_%02d_1981-2010_V.2.1.tif",
                rep(c("tas", "tasmax"), each = 12), 1:12)
  for (f in nm) writeLines(f, file.path(src, f))
  local_mocked_bindings(
    chelsa_base = paste0("file:///", normalizePath(src, "/")),
    chelsa_list = function(prefix) {
      expect_equal(prefix, "GLOBAL/climatologies/1981-2010/tas/")
      nm
    })
  d <- tempfile("chelsa")
  out <- suppressMessages(download_chelsa_monthly(d, vars = "tas"))
  expect_equal(basename(out), nm[1:12])
  expect_equal(readLines(out[3]), nm[3])
  expect_equal(monthly_files(d, "tas"), out)
  # files that exist are not downloaded again
  expect_no_message(download_chelsa_monthly(d, vars = "tas"))
  expect_error(download_chelsa_monthly(d, period = "2071-2100"), "gcm")
})
