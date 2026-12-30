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
    f, d, extent = c(xmin = ll[1] - 0.045, ymin = ll[2] - 0.035,
                     xmax = ll[1] + 0.045, ymax = ll[2] + 0.035),
    res = 0.01))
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

# a small raster as the GHS files are: Mollweide, 100 m cells
fake_ghs <- function(d, name, res = 100) {
  f <- file.path(d, name)
  terra::writeRaster(terra::rast(xmin = 1.005e6, xmax = 1.025e6, ymin = 4.89e6,
                                 ymax = 4.92e6, resolution = res,
                                 crs = "ESRI:54009", vals = 50), f)
  f
}

test_that("aggregate_ghs takes only the built-up surface", {
  d <- new_dir()
  smod <- fake_ghs(d, "GHS_SMOD_E2030_GLOBE_R2023A_54009_1000_V2_0.tif", 1000)
  pop <- fake_ghs(d, "GHS_POP_E2030_GLOBE_R2023A_54009_100_V1_0.tif")
  e <- c(xmin = 12, ymin = 41, xmax = 12.1, ymax = 41.1)
  expect_error(aggregate_ghs(smod, d, extent = e), "settlement classes")
  expect_error(aggregate_ghs(pop, d, extent = e), "people per cell")
  km <- fake_ghs(d, "GHS_BUILT_S_E2030_GLOBE_R2023A_54009_1000_V1_0.tif", 1000)
  expect_warning(suppressMessages(aggregate_ghs(km, d, extent = e)),
                 "1000 m")
})

test_that("aggregate_ghs keeps to the cell far east and west in Mollweide", {
  # there the cells of longitude and latitude are slanted: a town that fills
  # one of them belongs to this cell alone
  for (lon in c(-100, 10, 140)) {
    at <- terra::project(cbind(lon, 50), "EPSG:4326", "ESRI:54009")
    at <- round(at / 100) * 100
    g <- terra::rast(xmin = at[1] - 1e4, xmax = at[1] + 1e4,
                     ymin = at[2] - 1e4, ymax = at[2] + 1e4,
                     resolution = 100, crs = "ESRI:54009")
    ll <- terra::project(terra::crds(g, na.rm = FALSE), "ESRI:54009",
                         "EPSG:4326")
    # the cell in the middle of 5 x 5 cells of 0.01 degrees
    terra::values(g) <- ifelse(abs(ll[, 1] - lon) < 0.005 &
                                 abs(ll[, 2] - 50) < 0.005, 5000, 0)
    f <- tempfile(fileext = ".tif")
    terra::writeRaster(g, f, datatype = "INT2U")
    out <- suppressMessages(aggregate_ghs(f, new_dir(), extent = c(
      xmin = lon - 0.025, xmax = lon + 0.025, ymin = 49.975, ymax = 50.025),
      res = 0.01))
    mn <- terra::as.matrix(terra::rast(out[["mean"]]), wide = TRUE)
    mx <- terra::as.matrix(terra::rast(out[["max"]]), wide = TRUE)
    expect_equal(dim(mn), c(5, 5))
    expect_gt(mn[3, 3], 4500)
    expect_equal(mx[3, 3], 5000)
    expect_lt(max(mn[-3, ], mn[, -3]), 500)        # shared cells at the edge
    expect_equal(max(mx[c(1, 5), ], mx[, c(1, 5)]), 0)
  }
})

test_that("aggregate_ghs builds layers of an earlier version again", {
  d <- new_dir()
  f <- fake_ghs(d, "GHS_BUILT_S_E2030_GLOBE_R2023A_54009_100_V1_0.tif")
  e <- c(xmin = 12, ymin = 41, xmax = 12.1, ymax = 41.1)
  # as gdalwarp wrote them: no name of the layer
  r <- terra::rast(xmin = 12, xmax = 12.1, ymin = 41, ymax = 41.1,
                   resolution = 1 / 120, vals = 7)
  old <- file.path(d, c("ghs_built_mean_30as.tif", "ghs_built_max_30as.tif"))
  for (o in old) terra::writeRaster(stats::setNames(r, basename(o)), o)
  expect_message(a <- aggregate_ghs(f, d, extent = e), "earlier version")
  expect_equal(unique(terra::values(terra::rast(a[["mean"]]))[, 1]), 50)
  expect_no_message(aggregate_ghs(f, d, extent = e))
})

test_that("aggregate_ghs does not return layers of another region", {
  d <- new_dir()
  f <- fake_ghs(d, "GHS_BUILT_S_E2030_GLOBE_R2023A_54009_100_V1_0.tif")
  e <- c(xmin = 12, ymin = 41, xmax = 12.1, ymax = 41.1)
  a <- suppressMessages(aggregate_ghs(f, d, extent = e))
  expect_equal(aggregate_ghs(f, d, extent = e), a)          # used again
  expect_error(aggregate_ghs(f, d, extent = c(xmin = 5, ymin = 45, xmax = 5.1,
                                                ymax = 45.1)),
               "another region")
  # an extent object or a raster needs no order of the numbers
  b <- suppressMessages(aggregate_ghs(f, new_dir(),
                                      extent = terra::ext(12, 12.1, 41, 41.1)))
  expect_equal(as.vector(terra::ext(terra::rast(b[["mean"]]))),
               as.vector(terra::ext(terra::rast(a[["mean"]]))))
  expect_message(aggregate_ghs(f, new_dir(), extent = e),
                 "longitude 12 to 12.1, latitude 41 to 41.1")
  # nor do named numbers
  n <- suppressMessages(aggregate_ghs(f, new_dir(), extent = c(
    xmin = 12, xmax = 12.1, ymin = 41, ymax = 41.1)))
  expect_equal(terra::values(terra::rast(n[["mean"]])),
               terra::values(terra::rast(a[["mean"]])))
  expect_error(aggregate_ghs(f, new_dir(), extent = c(12, 41, 5, 45)),
               "xmin, ymin, xmax, ymax")
})

test_that("aggregate_ghs says when the file does not cover the region", {
  d <- new_dir()
  f <- fake_ghs(d, "GHS_BUILT_S_E2030_GLOBE_R2023A_54009_100_V1_0_R5_C20.tif")
  expect_error(suppressMessages(aggregate_ghs(f, d, extent = c(
    xmin = 30, ymin = 41, xmax = 30.1, ymax = 41.1))), "no values in this region")
  expect_false(any(grepl("ghs_built", list.files(d))))
  # beside a tile without a NoData value there is no value, not 0 m2
  g <- file.path(d, "GHS_BUILT_S_E2030_GLOBE_R2023A_54009_100_V1_0_R5_C21.tif")
  sf::gdal_utils("translate", f, g, options = c("-ot", "UInt16", "-a_nodata",
                                                "none"))
  a <- suppressMessages(aggregate_ghs(g, d, extent = c(
    xmin = 12, ymin = 41, xmax = 14, ymax = 41.1)))
  mn <- terra::rast(a[["mean"]])
  expect_equal(terra::extract(mn, cbind(c(12.05, 13.9), 41.05))[[1]], c(50, NA))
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
  # NOAA's copy is gone; the Internet Archive has it
  expect_match(gshhg_urls[2],
               "^https://web[.]archive[.]org/web/[0-9]{14}/.*[.]zip$")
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
  # used again: no second row
  local_mocked_bindings(landcover = function(var, path, ...) x,
                        .package = "geodata")
  download_landcover("cropland", d)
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

test_that("a region of CHELSA keeps 0 mm and does not turn it into missing", {
  src <- tempfile("src")
  dir.create(src)
  f <- file.path(src, "CHELSA_pr_07_1981-2010_V.2.1.tif")
  v <- matrix(rep(c(0, 0, 120, 335), length.out = 100), 10, 10)
  write_odd_nodata(f, v)                        # raw values, scale 0.1
  url <- paste0("file:///", sub("^/", "", normalizePath(f, "/")))
  d <- tempfile("chelsa")
  dir.create(d)
  out <- file.path(d, basename(f))
  got <- suppressMessages(download_rasters(url, out, c(2, 6, 3, 8)))
  expect_equal(got, out)
  r <- terra::rast(out)
  expect_equal(as.vector(terra::ext(r)), c(2, 6, 3, 8), ignore_attr = TRUE)
  expect_equal(terra::as.matrix(r, wide = TRUE), v[3:7, 3:6] / 10,
               ignore_attr = TRUE)
  expect_equal(as.vector(terra::scoff(r)), c(0.1, 0))

  # a file cut before 2.95.0 says that 0 is missing: it is downloaded again
  bad <- file.path(d, "old.tif")
  sf::gdal_utils("translate", out, bad, options = c("-a_nodata", "0"))
  file.rename(bad, out)
  expect_true(anyNA(terra::values(terra::rast(out))))
  expect_message(download_rasters(url, out, c(2, 6, 3, 8)), "0 as missing")
  expect_equal(terra::as.matrix(terra::rast(out), wide = TRUE),
               v[3:7, 3:6] / 10, ignore_attr = TRUE)
  expect_silent(download_rasters(url, out, c(2, 6, 3, 8)))
})

test_that("aggregate_ghs asks for names when the order of `extent` is open", {
  d <- new_dir()
  f <- fake_ghs(d, "GHS_BUILT_S_E2030_GLOBE_R2023A_54009_100_V1_0.tif")
  expect_warning(suppressMessages(aggregate_ghs(
    f, new_dir(), extent = c(12, 41, 12.1, 41.1))), "xmin = 12, ymin = 41")
  expect_no_warning(suppressMessages(aggregate_ghs(
    f, new_dir(), extent = c(xmin = 12, ymin = 41, xmax = 12.1,
                             ymax = 41.1))))
})

test_that("download_regions crops a saved file to the polygons of the region", {
  d <- tempfile("eco")
  ex <- file.path(d, "Ecoregions2017")
  dir.create(ex, recursive = TRUE)
  file.create(file.path(d, "Ecoregions2017.zip"))        # already there
  box <- function(x0, y0, x1, y1) sf::st_polygon(list(rbind(
    c(x0, y0), c(x1, y0), c(x1, y1), c(x0, y1), c(x0, y0))))
  g <- sf::st_sf(ECO_NAME = c("around", "beside", "far", "crossing"),
                 geometry = sf::st_sfc(
                   box(0, 40, 20, 60), box(20, 40, 30, 60),
                   box(100, 0, 110, 10), box(10.5, 46.5, 40, 70), crs = 4326))
  sf::st_write(g, file.path(ex, "Ecoregions2017.shp"), quiet = TRUE)
  x <- download_regions("ecoregions", d, extent = c(9, 11, 46, 47))
  expect_setequal(x$ECO_NAME, c("around", "crossing"))
  expect_equal(as.numeric(sf::st_bbox(x)), c(9, 46, 11, 47))
  expect_equal(nrow(download_regions("ecoregions", d)), 4)
})

# a small zip that holds the coarse shoreline and a region shapefile
small_zip <- function(name) {
  d <- tempfile("zip")
  dir.create(file.path(d, "GSHHS_shp", "l"), recursive = TRUE)
  p <- sf::st_sf(ECO_NAME = "a", BIOME_NAME = "b", REALM = "c",
                 geometry = sf::st_as_sfc(sf::st_bbox(
                   c(xmin = 0, ymin = 0, xmax = 2, ymax = 2), crs = 4326)))
  sf::st_write(p, file.path(d, "GSHHS_shp", "l", "GSHHS_l_L1.shp"),
               quiet = TRUE)
  old <- setwd(d)
  on.exit(setwd(old))
  utils::zip(name, "GSHHS_shp", flags = "-r9Xq")
  file.path(d, name)
}

test_that("a download that was cut off is not taken for the whole file", {
  skip_if(!nzchar(Sys.which("zip")), "no zip program")
  good <- small_zip("gshhg-shp-2.3.7.zip")
  url <- paste0("file:///", sub("^/", "", normalizePath(good, "/")))
  cut_off <- readBin(good, "raw", 300)
  # what an interrupted run left behind is downloaded again
  d <- tempfile("coast")
  dir.create(d)
  writeBin(cut_off, file.path(d, basename(good)))
  expect_message(shp <- download_shoreline(d, "l", urls = url),
                 "Downloading")
  expect_equal(nrow(sf::st_read(shp, quiet = TRUE)), 1)
  expect_length(list.files(d, "part$"), 0)
  # a source that gives only a part of the file is not kept, the next is used
  bad <- tempfile(fileext = ".zip")
  writeBin(cut_off, bad)
  bad <- paste0("file:///", sub("^/", "", normalizePath(bad, "/")))
  d <- tempfile("coast")
  expect_error(suppressMessages(download_shoreline(d, "l", urls = bad)),
               "by hand")
  expect_length(list.files(d), 0)
  shp <- suppressMessages(download_shoreline(d, "l", urls = c(bad, url)))
  expect_true(file.exists(shp))
  # the same for regions
  d <- tempfile("regions")
  dir.create(d)
  writeBin(cut_off, file.path(d, "Ecoregions2017.zip"))
  local_mocked_bindings(ecoregions_url = url)
  x <- suppressMessages(download_regions("ecoregions", path = d))
  expect_equal(nrow(x), 1)
  # kept and not downloaded again
  expect_no_message(download_regions("ecoregions", path = d))
})
