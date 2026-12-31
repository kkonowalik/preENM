# Range metrics

laea <- paste("+proj=laea +lat_0=52 +lon_0=10 +x_0=0 +y_0=0 +datum=WGS84",
              "+units=m +no_defs")
# a 30 x 30 km landscape of 1 km cells, with `blocks` of suitable cells
landscape <- function(blocks) {
  r <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30000, ymin = 0,
                   ymax = 30000, crs = laea, vals = 0)
  for (b in blocks) {
    rc <- expand.grid(row = b$rows, col = b$cols)
    r[terra::cellFromRowCol(r, rc$row, rc$col)] <- 1
  }
  r
}

test_that("EOO, AOO, area and landscape metrics of a known geometry", {
  # one 10 x 10 km block in rows/cols 3-12
  r <- landscape(list(list(rows = 3:12, cols = 3:12)))
  m <- range_metrics(r, equal_area = laea, threat_km = 10)$metrics
  expect_equal(m$area_km2, 100)
  expect_equal(m$EOO_km2, 100)
  # 2 km grid placed to give the fewest cells: 5 x 5 cells
  expect_equal(m$AOO_km2, 100)
  expect_equal(m$locations, 1)
  expect_equal(m$n_patches, 1)
  expect_equal(m$largest_patch_index, 100 * 100 / 900)
  # perimeter 40 km = 40000 m over 900 km2 = 90000 ha
  expect_equal(m$edge_density, 40000 / 90000)
  # two 2 x 2 km blocks, 6 km apart (cols 1-2 and 9-10, rows 1-2):
  # hull = rectangle 10 x 2 km
  r2 <- landscape(list(list(rows = 1:2, cols = 1:2),
                       list(rows = 1:2, cols = 9:10)))
  m2 <- range_metrics(r2, equal_area = laea, threat_km = 10)$metrics
  expect_equal(m2$area_km2, 8)
  expect_equal(m2$EOO_km2, 20)
  expect_equal(m2$AOO_km2, 8)
  expect_equal(m2$n_patches, 2)
  # edge to edge 6 km
  expect_equal(m2$mean_nn_km, 6)
  # EOO is never smaller than AOO (IUCN): a single cell
  r3 <- landscape(list(list(rows = 5, cols = 5)))
  m3 <- range_metrics(r3, equal_area = laea)$metrics
  expect_equal(m3$AOO_km2, 4)
  expect_equal(m3$EOO_km2, 4)
})

test_that("AOO subdivides coarse cells; projection and CRS handling", {
  # 10 km cells: one suitable cell covers 25 AOO cells
  r <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 30000, ymin = 0,
                   ymax = 30000, crs = laea, vals = c(1, 0, 0, 0, 0, 0, 0, 0, 0))
  expect_equal(range_metrics(r, equal_area = laea)$metrics$AOO_km2, 100)
  # longitude/latitude: computed in an equal-area projection, with a message
  g <- terra::rast(nrows = 10, ncols = 10, xmin = 10, xmax = 11, ymin = 50,
                   ymax = 51, crs = "EPSG:4326", vals = 1)
  expect_message(mg <- range_metrics(g)$metrics, "equal-area")
  expect_equal(mg$area_km2, terra::expanse(g, unit = "km")$area,
               tolerance = 1e-6)
  expect_equal(mg$AOO_km2, mg$area_km2, tolerance = 0.1)
  # no CRS: a warning
  terra::crs(g) <- ""
  expect_warning(suppressMessages(range_metrics(g)), "no CRS")
})

test_that("strict thresholds give smaller ranges; change; occupied", {
  r <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30000, ymin = 0,
                   ymax = 30000, crs = laea)
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  terra::values(r) <- exp(-((xy[, 1] - 15000)^2 + (xy[, 2] - 15000)^2) / 8e7)
  th <- c(lenient = 0.2, strict = 0.7)
  m <- range_metrics(r, th, equal_area = laea)$metrics
  s <- m[m$rule == "strict", ]
  l <- m[m$rule == "lenient", ]
  for (v in c("area_km2", "EOO_km2", "AOO_km2", "locations")) {
    expect_lt(s[[v]], l[[v]])
  }
  expect_gt(s$mean_patch_suitability, l$mean_patch_suitability)
  # a shrinking future: negative change under both rules
  fut <- r * 0.8
  x <- c(r, fut)
  names(x) <- c("now", "later")
  rm <- range_metrics(x, th, equal_area = laea)
  ch <- rm$change[rm$change$metric == "area_km2", ]
  expect_true(all(ch$change < 0))
  expect_output(print(rm), "uncertain in both directions")
  # occupied: of two patches, only the one with a record is kept
  r2 <- landscape(list(list(rows = 1:2, cols = 1:2),
                       list(rows = 1:2, cols = 9:10)))
  occ <- data.frame(x = 1500, y = 28500)            # in the first block
  mo <- range_metrics(r2, equal_area = laea, occurrences = occ,
                      occupied = TRUE, points_crs = laea)$metrics
  expect_equal(mo$area_km2, 4)
  expect_equal(mo$n_patches, 1)
})

test_that("Red List thresholds and their sensitivity to the rule", {
  skip_on_cran()
  expect_equal(iucn_class(c(5, 50, 1000, 3000, NA), c(10, 500, 2000)),
               c("CR", "EN", "VU", "none", NA))
  r <- terra::rast(nrows = 60, ncols = 60, xmin = 0, xmax = 60000, ymin = 0,
                   ymax = 60000, crs = laea)
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  terra::values(r) <- exp(-((xy[, 1] - 30000)^2 + (xy[, 2] - 30000)^2) /
                            3e8)
  # AOO about 2700 km2 (no VU) vs about 300 km2 (EN)
  rm <- range_metrics(r, c(lenient = 0.1, strict = 0.8), equal_area = laea)
  expect_equal(rm$categories$B2_AOO, c("none", "EN"))
  expect_output(print(rm), "The threshold rule changes the Red List")
  expect_error(range_metrics(r), "must be binary")
  f <- write_range_metrics(rm, tempfile())
  expect_true(all(file.exists(f)))
  expect_s3_class(plot_range_metrics(rm), "ggplot")
  # no suitable area is not a category
  z <- range_metrics(r, c(never = 2), equal_area = laea)
  expect_equal(z$categories$B2_AOO, "no suitable area")
})

test_that("a concave EOO is smaller than the convex one for a disjunct range", {
  # two 4 x 4 km blocks in opposite corners: the convex polygon spans the
  # empty diagonal, the concave hull hugs the blocks
  r <- landscape(list(list(rows = 1:4, cols = 1:4),
                      list(rows = 27:30, cols = 27:30)))
  m <- range_metrics(r, equal_area = laea, eoo_concave = 0.1)$metrics
  expect_equal(m$AOO_km2, 32)
  expect_gt(m$EOO_km2, 200)                    # spans the empty diagonal
  expect_lt(m$EOO_concave_km2, m$EOO_km2)
  expect_gte(m$EOO_concave_km2, m$AOO_km2)
  # one compact block: both hulls are the block
  r1 <- landscape(list(list(rows = 3:12, cols = 3:12)))
  m1 <- range_metrics(r1, equal_area = laea, eoo_concave = 0.1)$metrics
  expect_equal(m1$EOO_concave_km2, m1$EOO_km2, tolerance = 0.05)
  # not asked: no column
  expect_false("EOO_concave_km2" %in% names(
    range_metrics(r1, equal_area = laea)$metrics))
})

test_that("the concave EOO is printed when computed", {
  r <- landscape(list(list(rows = 1:4, cols = 1:4),
                      list(rows = 27:30, cols = 27:30)))
  expect_output(print(range_metrics(r, equal_area = laea, eoo_concave = 0.1)),
                "concave")
})

test_that("the EOO of the records is the convex polygon of the occurrences", {
  r <- landscape(list(list(rows = 3:12, cols = 3:12)))
  # three records forming a right triangle with 10 km legs: 50 km2
  occ <- data.frame(x = c(5000, 15000, 5000), y = c(5000, 5000, 15000))
  m <- range_metrics(r, equal_area = laea, occurrences = occ,
                     points_crs = laea)
  expect_equal(m$settings$EOO_records_km2, 50)
  expect_output(print(m), "EOO of the records")
  expect_null(range_metrics(r, equal_area = laea)$settings$EOO_records_km2)
})

test_that("change within each rule is proportional, and the rule spread is not an interval", {
  r <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30000, ymin = 0,
                   ymax = 30000, crs = laea)
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  terra::values(r) <- exp(-((xy[, 1] - 15000)^2 + (xy[, 2] - 15000)^2) / 8e7)
  x <- c(r, r * 0.8)
  names(x) <- c("now", "later")
  th <- c(lenient = 0.2, strict = 0.7)
  rm <- range_metrics(x, th, equal_area = laea)
  # the relative change is the change within one rule over its own baseline
  m <- rm$metrics
  ch <- rm$change[rm$change$metric == "area_km2", ]
  for (ru in names(th)) {
    a0 <- m$area_km2[m$projection == "now" & m$rule == ru]
    a1 <- m$area_km2[m$projection == "later" & m$rule == ru]
    expect_equal(ch$relative[ch$rule == ru], (a1 - a0) / a0)
  }
  out <- gsub("\\s+", " ", paste(capture.output(print(rm)), collapse = " "))
  expect_match(out, "Each change is computed within one rule", fixed = TRUE)
  expect_match(out, "not an uncertainty interval", fixed = TRUE)
  expect_match(out, "not how close they are to the true range", fixed = TRUE)
  # one rule: no spread over rules to misread
  out1 <- paste(capture.output(print(range_metrics(x, c(only = 0.5),
                                                   equal_area = laea))),
                collapse = " ")
  expect_false(grepl("within one rule", out1))
  expect_false(grepl("true range", out1))
})

test_that("a rule without suitable area at the baseline is named", {
  skip_on_cran()
  r0 <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1e5, ymin = 0,
                    ymax = 1e5, crs = "EPSG:3035")
  r <- c(terra::setValues(r0, rep(c(0.5, 0.1), each = 50)),
         terra::setValues(r0, rep(c(0.9, 0.1), c(75, 25))))
  names(r) <- c("now", "future")
  x <- suppressMessages(range_metrics(r, c(low = 0.3, high = 0.7)))
  ch <- x$change[x$change$metric == "area_km2", ]
  expect_equal(ch$relative, c(0.5, NA), tolerance = 1e-3)
  out <- paste(utils::capture.output(print(x)), collapse = " ")
  out <- gsub(" +", " ", out)
  expect_match(out, "suitable area changes by +50%", fixed = TRUE)
  expect_match(out, "no percentage change can be given under high")
  y <- suppressMessages(range_metrics(r, c(high = 0.7)))
  expect_output(print(y), "no percentage change can be given: no area")
})

test_that("a raster in metres without CRS is measured in its own metres", {
  skip_on_cran()
  # 60 x 80 cells of 10 km, half of them suitable: 2400 x 100 km2
  r <- terra::rast(nrows = 60, ncols = 80, xmin = 3e6, xmax = 3.8e6,
                   ymin = 3e6, ymax = 3.6e6, crs = "")
  terra::values(r) <- rep(0:1, each = 40, times = 60)
  expect_warning(x <- range_metrics(r), "no CRS")
  m <- x$metrics
  expect_equal(m$area_km2, 240000, tolerance = 1e-3)
  expect_equal(m$EOO_km2, 240000, tolerance = 1e-2)
  expect_equal(m$n_patches, 1)
  expect_equal(m$largest_patch_index, 50, tolerance = 1e-3)
  p <- data.frame(lon = 10, lat = 50)
  expect_error(suppressWarnings(range_metrics(r, occurrences = p)),
               "Without a CRS")
  # the projection stated by the user is taken as that of the raster
  z <- suppressWarnings(range_metrics(r, equal_area = "EPSG:3035"))
  expect_equal(z$metrics$area_km2, 240000, tolerance = 1e-3)
})

test_that("a raster in an equal-area projection keeps its own grid", {
  r <- terra::rast(xmin = 2600000, xmax = 5800000, ymin = 1500000,
                   ymax = 4500000, res = 10000, crs = "EPSG:3035", vals = 0)
  # a block of 50 x 50 km in the far south-west of the projection
  r[terra::cellFromXY(r, as.matrix(expand.grid(2705000 + 1e4 * (1:5),
                                               1705000 + 1e4 * (1:5))))] <- 1
  m <- range_metrics(r)$metrics
  expect_equal(m$AOO_km2, 2500)
  expect_equal(m$locations, 25)
  expect_equal(m$EOO_km2, 2500, tolerance = 1e-6)
  # another projection only when asked for
  m2 <- range_metrics(r, equal_area = paste(
    "+proj=laea +lat_0=50 +lon_0=20 +datum=WGS84 +units=m"))$metrics
  expect_gt(m2$AOO_km2, 2500)
})

test_that("an equal-area raster in kilometres or feet gives the same range", {
  # the block of 50 x 50 km above, on axes in other units
  for (u in list(c("km", 1000), c("us-ft", 1200 / 3937))) {
    per <- as.numeric(u[2])
    r <- terra::rast(xmin = -1e6 / per, xmax = 1e6 / per, ymin = -1e6 / per,
                     ymax = 1e6 / per, res = 1e4 / per, vals = 0,
                     crs = paste0("+proj=laea +lat_0=52 +lon_0=10 ",
                                  "+datum=WGS84 +units=", u[1]))
    at <- as.matrix(expand.grid((5000 + 1e4 * (-60:-56)) / per,
                                (5000 + 1e4 * (30:34)) / per))
    r[terra::cellFromXY(r, at)] <- 1
    rec <- terra::vect(at, crs = terra::crs(r))
    m <- range_metrics(r, occurrences = rec)
    expect_equal(m$metrics$AOO_km2, 2500)
    expect_equal(m$metrics$EOO_km2, 2500, tolerance = 1e-6)
    expect_equal(m$metrics$locations, 25)
    expect_equal(m$metrics$area_km2, 2500, tolerance = 1e-2)
    # the polygon around the centres of the outer cells: 40 x 40 km
    z <- range_metrics(r, occurrences = rec,
                       equal_area = paste("+proj=laea +lat_0=52 +lon_0=10",
                                          "+datum=WGS84 +units=m"))
    expect_equal(m$metrics, z$metrics, tolerance = 1e-6)
  }
})

test_that("thresholds that differ are printed as different", {
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 2, ymin = 50,
                   ymax = 52, crs = "EPSG:4326")
  terra::values(r) <- seq(0, 1, length.out = 400)
  out <- capture.output(print(range_metrics(
    r, data.frame(rule = c("maxTSS", "p10"), threshold = c(0.512, 0.467)))))
  expect_true(any(grepl("maxTSS +0.512", out)))
  expect_true(any(grepl("p10 +0.467", out)))
})
