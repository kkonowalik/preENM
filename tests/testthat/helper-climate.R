# Synthetic bio-like climate for a present, a second present source and an
# LGM on one grid (Europe-like extent), built from three latent gradients
make_climate <- function(seed = 1, nr = 60, nc = 90) {
  set.seed(seed)
  r <- terra::rast(nrows = nr, ncols = nc, xmin = -10, xmax = 35, ymin = 40,
                   ymax = 70, crs = "EPSG:4326")
  xy <- terra::crds(r, na.rm = FALSE)
  lon <- (xy[, 1] + 10) / 45
  lat <- (xy[, 2] - 40) / 30
  topo <- sin(lon * 9) * cos(lat * 7) + stats::rnorm(nrow(xy), 0, 0.3)
  build <- function(Tm, Co, Pr) {
    v <- cbind(
      bio01 = Tm,
      bio04 = Co,
      bio05 = Tm + 0.6 * Co + stats::rnorm(nrow(xy), 0, 0.05),
      bio06 = Tm - 0.8 * Co + stats::rnorm(nrow(xy), 0, 0.05),
      bio10 = Tm + 0.4 * Co + stats::rnorm(nrow(xy), 0, 0.02),
      bio11 = Tm - 0.5 * Co + stats::rnorm(nrow(xy), 0, 0.02),
      bio12 = Pr,
      bio14 = 0.4 * Pr - 0.6 * Co + stats::rnorm(nrow(xy), 0, 0.1),
      bio15 = Co + 0.5 * stats::rnorm(nrow(xy)),
      scd = -Tm + 0.3 * topo + stats::rnorm(nrow(xy), 0, 0.1))
    out <- terra::rast(r, nlyrs = ncol(v))
    terra::values(out) <- v
    names(out) <- colnames(v)
    out
  }
  Tm <- 1 - lat - 0.5 * topo
  Co <- lon + 0.2 * stats::rnorm(nrow(xy))
  Pr <- 1 - lon + 0.5 * topo + 0.2 * stats::rnorm(nrow(xy))
  present <- build(Tm, Co, Pr)
  trace <- build(Tm + 0.1, Co * 1.05, Pr + stats::rnorm(nrow(xy), 0, 0.1))
  lgm <- build(Tm - 1.2 - 0.6 * lat, Co * 1.6, Pr * 0.6)
  # ice sheet: no values in the north-west in the LGM
  ice <- xy[, 2] > 62 & xy[, 1] < 20
  lgm[ice] <- NA
  regions <- sf::st_as_sf(data.frame(
    name = c("Alps", "Scandinavia"),
    wkt = c("POLYGON ((5 44, 17 44, 17 49, 5 49, 5 44))",
            "POLYGON ((5 58, 30 58, 30 70, 5 70, 5 58))")),
    wkt = "wkt", crs = 4326)
  list(present = present, trace = trace, lgm = lgm, regions = regions)
}

# Prediction maps that move by known amounts (for biotic_velocity): a grid
# of 10 km cells in UTM (metres) or of 0.1 degree cells in longitude/
# latitude; `band()` puts a block of suitable cells in rows top..top+n-1,
# `blob()` a cone of suitability centred on a row (exactly 0 beyond
# `radius` cells, so a shifted cone is a rigid translation)
make_velocity_grid <- function(lonlat = FALSE) {
  if (lonlat) {
    terra::rast(nrows = 100, ncols = 60, xmin = 10, xmax = 16, ymin = 40,
                ymax = 50, crs = "EPSG:4326")
  } else {
    terra::rast(nrows = 100, ncols = 60, xmin = 0, xmax = 6e5, ymin = 0,
                ymax = 1e6, crs = "EPSG:32633")
  }
}
band <- function(r0, top, n = 11, cols = 20:40) {
  r <- terra::init(r0, 0)
  r[top:(top + n - 1), cols] <- 1
  r
}
blob <- function(r0, row, col = 30, radius = 12) {
  rc <- terra::rowColFromCell(r0, seq_len(terra::ncell(r0)))
  d <- sqrt((rc[, 1] - row)^2 + (rc[, 2] - col)^2)
  r <- terra::init(r0, 0)
  terra::values(r) <- pmax(0, 1 - d / radius)
  r
}

# A GeoTIFF of unsigned 16-bit integers whose NoData value does not fit the
# type, as in the CHELSA files (written byte by byte: GDAL would correct it)
write_odd_nodata <- function(f, v, nodata = "-2147483647", scale = 0.1,
                             x0 = 0, y0 = 10, res = 1) {
  nr <- nrow(v); nc <- ncol(v)
  con <- file(f, "wb"); on.exit(close(con))
  i2 <- function(x) writeBin(as.integer(x), con, size = 2, endian = "little")
  i4 <- function(x) writeBin(as.integer(x), con, size = 4, endian = "little")
  f8 <- function(x) writeBin(as.numeric(x), con, size = 8, endian = "little")
  txt <- function(s) writeBin(c(charToRaw(s), as.raw(0)), con)
  meta <- paste0("<GDALMetadata><Item name=\"OFFSET\" sample=\"0\" ",
                 "role=\"offset\">0</Item><Item name=\"SCALE\" sample=\"0\" ",
                 "role=\"scale\">", scale, "</Item></GDALMetadata>")
  n_tag <- 14
  at <- 8 + 2 + n_tag * 12 + 4
  len <- c(scale = 24, tie = 48, key = 32, meta = nchar(meta) + 1,
           nodata = nchar(nodata) + 1)
  pos <- at + c(0, cumsum(len))
  names(pos) <- c(names(len), "data")
  tag <- function(id, type, n, value) {
    i2(c(id, type)); i4(n)
    if (type == 3 && n == 1) i2(c(value, 0)) else i4(value)
  }
  writeBin(charToRaw("II"), con); i2(42); i4(8)
  i2(n_tag)
  tag(256, 3, 1, nc); tag(257, 3, 1, nr); tag(258, 3, 1, 16)
  tag(259, 3, 1, 1); tag(262, 3, 1, 1); tag(273, 4, 1, pos[["data"]])
  tag(277, 3, 1, 1); tag(278, 3, 1, nr); tag(279, 4, 1, nr * nc * 2)
  tag(33550, 12, 3, pos[["scale"]]); tag(33922, 12, 6, pos[["tie"]])
  tag(34735, 3, 16, pos[["key"]]); tag(42112, 2, len[["meta"]], pos[["meta"]])
  tag(42113, 2, len[["nodata"]], pos[["nodata"]])
  i4(0)
  f8(c(res, res, 0)); f8(c(0, 0, 0, x0, y0, 0))
  i2(c(1, 1, 0, 3, 1024, 0, 1, 2, 1025, 0, 1, 1, 2048, 0, 1, 4326))
  txt(meta); txt(nodata)
  i2(t(v))
  invisible(f)
}
