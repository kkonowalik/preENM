# Optional downloads of filtering layers ------------------------------------------

#' Download ~1 km land-cover layers (built-up, cropland, water)
#'
#' Downloads global ~1 km (30 arc-second) fractions of built-up area,
#' cropland or open water derived from ESA WorldCover, via
#' `geodata::landcover()` (needs the `geodata` package and internet; files are
#' cached in `path`). Use them in [filter_layers()] as `built`, `cropland`
#' and `water`.
#'
#' @param var One of `"built"`, `"cropland"`, `"water"` (or any other
#'   `geodata::landcover()` variable).
#' @param path Folder where the file is stored (and re-used next time); geodata
#'   puts it into a folder `landuse` there.
#' @return A [terra::SpatRaster].
#' @references Zanaga, D., Van De Kerchove, R., Daems, D., et al. (2022) ESA
#'   WorldCover 10 m 2021 v200. Zenodo. \doi{10.5281/zenodo.7254221}
#' @export
#' @examples
#' \dontrun{
#' built <- download_landcover("built", "data")
#' water <- download_landcover("water", "data")
#' }
download_landcover <- function(var = c("built", "cropland", "water"), path) {
  if (!requireNamespace("geodata", quietly = TRUE)) {
    stop("Install the geodata package: install.packages(\"geodata\")",
         call. = FALSE)
  }
  var <- var[1]
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
  out <- geodata::landcover(var, path = path)
  # logged in `path` (geodata keeps the file in a folder of its own there),
  # once and not each time the file is used again
  f <- basename(terra::sources(out)[1])
  f <- file.path(path, if (nzchar(f)) f else paste0("WorldCover_", var,
                                                    "_30s.tif"))
  if (is.na(source_note(f))) {
    log_source(f, "ESA WorldCover land cover via geodata",
               NA_character_, NA_character_, paste("variable", var))
  }
  out
}

#' Download a detailed shoreline (GSHHG land polygons)
#'
#' Downloads the Global Self-consistent, Hierarchical, High-resolution
#' Geography (GSHHG) shoreline v2.3.7 (about 150 MB, once) and unzips the
#' land polygons (level 1) at the chosen resolution. The result is the
#' `land` layer of [filter_layers()] for the `at_sea` test. Any other land
#' polygon file (e.g. OpenStreetMap land polygons) works too.
#'
#' @param path Folder for the download (re-used next time).
#' @param resolution `"h"` high (~200 m, default), `"f"` full, `"i"`
#'   intermediate, `"l"` low or `"c"` crude.
#' @param urls Download addresses tried in turn; by default that of the
#'   authors and a copy in the Internet Archive.
#' @return The path of the land-polygon shapefile.
#' @references Wessel, P., Smith, W.H.F. (1996) A global, self-consistent,
#'   hierarchical, high-resolution shoreline database. *Journal of
#'   Geophysical Research* 101, 8741-8743.
#' @export
#' @examples
#' \dontrun{
#' land <- download_shoreline("data/coast")
#' lay <- filter_layers(land = land)
#' }
download_shoreline <- function(path, resolution = c("h", "f", "i", "l", "c"),
                               urls = NULL) {
  resolution <- match.arg(resolution)
  if (is.null(urls)) urls <- gshhg_urls
  shp <- file.path(path, "GSHHS_shp", resolution,
                   paste0("GSHHS_", resolution, "_L1.shp"))
  if (file.exists(shp)) return(shp)
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
  zip <- file.path(path, "gshhg-shp-2.3.7.zip")
  ok <- is_whole(zip)
  from <- NA_character_                       # downloaded by hand
  for (u in urls) {
    if (ok) break
    message("Downloading the GSHHG shoreline (~150 MB, once) from ", u)
    ok <- fetch_file(u, zip)
    if (ok) from <- u
  }
  if (!ok) {
    stop("Download failed. Download gshhg-shp-2.3.7.zip by hand from one of ",
         paste(urls, collapse = " or "), ", put it in ", path,
         " and run this again.", call. = FALSE)
  }
  nm <- utils::unzip(zip, list = TRUE)$Name
  utils::unzip(zip, files = grep(paste0("GSHHS_shp/", resolution, "/"), nm,
                                 value = TRUE), exdir = path)
  if (!file.exists(shp)) stop("Unexpected archive content in ", zip,
                              call. = FALSE)
  log_source(zip, "GSHHG shoreline", "2.3.7", from,
             paste("resolution", resolution))
  shp
}

#' Aggregate GHS-BUILT-S to ~1 km settlement layers
#'
#' The JRC Global Human Settlement Layer GHS-BUILT-S (built-up surface, m2
#' per 100 m cell; e.g.
#' `GHS_BUILT_S_E2030_GLOBE_R2023A_54009_100_V1_0.tif`, ~2.8 GB, from
#' <https://ghsl.jrc.ec.europa.eu>) is too large to query directly. This
#' builds, once, two ~1 km (30 arc-second) layers in longitude/latitude:
#' the **mean** built-up m2 per 100 m cell (settlement density; divided by
#' 100 it is the built-up %) and the **maximum** (the most built 100 m cell,
#' i.e. a building nearby). Use them as `ghs_mean` and `ghs_max` in
#' [filter_layers()]. A country takes seconds, an area as large as Europe about
#' ten minutes, the whole world hours, so give the `extent` you need.
#'
#' **Method.** The file is in the Mollweide projection, in which cells of
#' longitude and latitude are slanted, the more the farther they lie from
#' Greenwich. The file is therefore read at a dense grid of points in degrees, at
#' most half a cell (50 m) apart, and the points inside each output cell are
#' summarised (preENM's implementation of a zonal mean and maximum). The mean
#' differs a little from the exact share of the area, because a 100 m cell that
#' lies across an edge is counted by its points (in six regions tested with the
#' file of 2030 the median difference was 4 to 7%, without a bias). Before preENM
#' 2.95.0 the summary of GDAL was used, which reads a rectangle between two
#' corners of the cell: in Siberia, eastern Asia and South America it reached
#' beside the cell, and in North America and Australia it left out part of it.
#' Layers built then are built again.
#'
#' **Limits.** Only the built-up surface makes sense here: other products of the
#' Global Human Settlement Layer hold people per cell (GHS-POP) or class codes
#' (GHS-SMOD), whose mean is not a density of buildings, and are refused. The
#' values are per cell of the file, so take the file of 100 m cells: with
#' another cell size the limits of [filter_settings()] do not apply, and a
#' warning says so.
#'
#' @param ghs_file Path to the GHS-BUILT-S GeoTIFF (the global file, or a tile
#'   that covers the region).
#' @param path Output folder. Layers of the same region already there are used
#'   again; layers of another region stop the function.
#' @param extent Region to cover; restrict it to yours to save time and space.
#'   A raster, `sf` object or [terra::ext()] in degrees, or four numbers in
#'   degrees by name (`xmin`, `xmax`, `ymin`, `ymax`). Numbers without names are
#'   read in the order `c(xmin, ymin, xmax, ymax)`, which differs from the other
#'   functions of preENM, with a warning.
#' @param res Output resolution in degrees (default 30 arc-seconds).
#' @return A named character vector with the paths of the `mean` and `max`
#'   layers.
#' @references Pesaresi, M., Politis, P. (2023) GHS-BUILT-S R2023A - GHS
#'   built-up surface grid, derived from Sentinel2 composite and Landsat,
#'   multitemporal (1975-2030). European Commission, Joint Research Centre
#'   (JRC). \doi{10.2905/9F06F36F-4B11-47EC-ABB0-4F8B7B1D72EA}
#' @export
#' @examples
#' \dontrun{
#' ghs <- aggregate_ghs("GHS_BUILT_S_E2030_GLOBE_R2023A_54009_100_V1_0.tif",
#'                      "data", extent = c(xmin = -25, xmax = 45,
#'                                         ymin = 35, ymax = 72))
#' lay <- filter_layers(ghs_mean = ghs[["mean"]], ghs_max = ghs[["max"]])
#' }
aggregate_ghs <- function(ghs_file, path,
                          extent = c(xmin = -180, ymin = -60, xmax = 180,
                                     ymax = 85), res = 1 / 120) {
  if (!file.exists(ghs_file)) stop("File not found: ", ghs_file, call. = FALSE)
  extent <- ghs_extent(extent)
  check_ghs(ghs_file)
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
  out <- c(mean = file.path(path, "ghs_built_mean_30as.tif"),
           max = file.path(path, "ghs_built_max_30as.tif"))
  todo <- character(0)
  for (k in names(out)) {
    if (file.exists(out[[k]])) {
      r <- terra::rast(out[[k]])
      if (any(abs(as.vector(terra::ext(r))[c(1, 3, 2, 4)] - extent) > res) ||
          abs(terra::res(r)[1] - res) > res / 100) {
        stop(out[[k]], " covers another region or has other cells. Give ",
             "another `path`, or delete the file to build it again.",
             call. = FALSE)
      }
      if (names(r)[1] == paste0("ghs_built_", k)) next
      message(basename(out[[k]]), " was built by an earlier version of preENM, ",
              "which took buildings outside a cell for those inside; ",
              "building it again.")
    }
    todo <- c(todo, k)
  }
  if (length(todo)) {
    message("Building ", paste(basename(out[todo]), collapse = " and "),
            " for longitude ", extent[1], " to ", extent[3], ", latitude ",
            extent[2], " to ", extent[4], " (once; may take minutes) ...")
    ghs_aggregate(ghs_file, out[todo], extent, res)
  }
  out
}

# Mean and maximum of the GHS cells within each cell in degrees (internal);
# `out`: the files, named by the function. The file is in Mollweide, where cells
# of longitude and latitude are slanted, the more the farther from Greenwich.
# GDAL's own mean and maximum read a rectangle drawn through two corners of such
# a cell: too wide in the north-east and south-west of the map, too narrow in the
# north-west and south-east. So the file is read at a grid of points in degrees,
# twice as dense as its cells, and the points of each cell are summarised, some
# rows at a time. GDAL reads the points into a temporary file, much faster than
# terra::project(); a virtual raster instead crashes R on macOS.
ghs_aggregate <- function(f, out, extent, res) {
  x <- terra::rast(f)[[1]]
  step <- terra::res(x)[1]
  if (!isTRUE(terra::is.lonlat(x))) step <- step / 111320
  k <- max(1, ceiling(2 * res / step))
  n <- pmax(1, round(c(extent[3] - extent[1], extent[4] - extent[2]) / res))
  part <- stats::setNames(paste0(out, ".part.tif"), names(out))
  r <- lapply(names(out), function(i) {
    terra::rast(xmin = extent[1], xmax = extent[1] + n[1] * res,
                ymin = extent[4] - n[2] * res, ymax = extent[4],
                ncols = n[1], nrows = n[2], crs = "EPSG:4326",
                names = paste0("ghs_built_", i))
  })
  names(r) <- names(out)
  points <- NULL
  writing <- TRUE
  on.exit({
    if (writing) for (i in names(out)) try(terra::writeStop(r[[i]]), silent = TRUE)
    unlink(c(part, points))
  }, add = TRUE)
  for (i in names(out)) {
    terra::writeStart(r[[i]], part[[i]], overwrite = TRUE, datatype = "FLT4S",
                      gdal = c("COMPRESS=LZW", "TILED=YES"))
  }
  rows <- max(1, floor(2e7 / (n[1] * k^2)))
  any_value <- FALSE
  for (top in seq(0, n[2] - 1, by = rows)) {
    m <- min(rows, n[2] - top)
    points <- tempfile(fileext = ".tif")
    sf::gdal_utils("warp", source = f, destination = points, quiet = TRUE,
                   options = c("-t_srs", "EPSG:4326",
                               "-te", num_arg(c(extent[1],
                                                extent[4] - (top + m) * res,
                                                extent[1] + n[1] * res,
                                                extent[4] - top * res)),
                               "-ts", num_arg(c(n[1], m) * k), "-r", "near",
                               "-ovr", "NONE", "-ot", "Float32",
                               "-dstnodata", "nan"))
    y <- terra::rast(points)[[1]]
    for (i in names(out)) {
      v <- terra::values(terra::aggregate(y, k, i, na.rm = TRUE), mat = FALSE)
      v[!is.finite(v)] <- NA
      any_value <- any_value || !all(is.na(v))
      terra::writeValues(r[[i]], v, top + 1, m)
    }
    unlink(points)
  }
  for (i in names(out)) terra::writeStop(r[[i]])
  writing <- FALSE
  if (!any_value) {
    stop(basename(f), " holds no values in this region (is it a tile of ",
         "another place?).", call. = FALSE)
  }
  for (i in names(out)) {
    if (file.exists(out[[i]])) unlink(out[[i]])
    if (!file.rename(part[[i]], out[[i]])) {
      stop("Cannot write ", out[[i]], ".", call. = FALSE)
    }
  }
  invisible(out)
}

# Addresses of the shoreline (internal): NOAA's copy is gone
gshhg_urls <- c(
  "https://www.soest.hawaii.edu/pwessel/gshhg/gshhg-shp-2.3.7.zip",
  paste0("https://web.archive.org/web/20241211222937/https://www.ngdc.noaa.",
         "gov/mgg/shorelines/data/gshhg/latest/gshhg-shp-2.3.7.zip"))

# The last note log_source() wrote for a file, NA without one (internal)
source_note <- function(file) {
  log <- file.path(dirname(file), "preENM_sources.csv")
  if (!file.exists(log)) return(NA_character_)
  d <- tryCatch(utils::read.csv(log, colClasses = "character"),
                error = function(e) NULL)
  d <- d$note[d$file %in% basename(file)]
  if (length(d)) d[length(d)] else NA_character_
}

# Stop because kept files hold another region (internal)
other_region <- function(files, note = NULL) {
  stop(basename(files[1]), if (length(files) > 1) paste0(
    " and ", length(files) - 1, " more"), " in ", dirname(files[1]),
    " hold another region", if (length(note)) paste0(" (", note[1], ")"),
    ". Give another `path`, or `overwrite = TRUE` to download them again.",
    call. = FALSE)
}

# Region of aggregate_ghs() as c(xmin, ymin, xmax, ymax) (internal)
ghs_extent <- function(extent) {
  sides <- c("xmin", "ymin", "xmax", "ymax")
  if (is.numeric(extent) && !inherits(extent, "SpatExtent")) {
    e <- if (all(sides %in% names(extent))) extent[sides] else extent
    if (length(e) != 4 || anyNA(e) || e[1] >= e[3] || e[2] >= e[4]) {
      stop("`extent` must be c(xmin, ymin, xmax, ymax), in degrees.",
           call. = FALSE)
    }
    if (!all(sides %in% names(extent))) {
      warning("`extent` is read as c(", paste(sides, "=", e, collapse = ", "),
              "), an order that differs from other functions: name the numbers ",
              "to be sure.", call. = FALSE)
    }
    return(unname(e))
  }
  unname(lonlat_window(extent))[c(1, 3, 2, 4)]
}

# Is the file the built-up surface, in cells of 100 m? (internal) The JRC
# files carry the product in their name; a renamed file is not judged by it.
check_ghs <- function(f) {
  n <- basename(f)
  what <- if (grepl("GHS_SMOD", n, ignore.case = TRUE)) {
    "settlement classes (codes, which have no mean)"
  } else if (grepl("GHS_POP", n, ignore.case = TRUE)) {
    "people per cell"
  }
  if (!is.null(what)) {
    stop(n, " holds ", what, ", not the built-up surface. Download ",
         "GHS-BUILT-S (GHS_BUILT_S_..., 100 m) from ",
         "https://ghsl.jrc.ec.europa.eu.", call. = FALSE)
  }
  r <- terra::rast(f)
  m <- terra::res(r)[1] * if (isTRUE(terra::is.lonlat(r))) 111320 else 1
  if (m < 50 || m > 150) {
    warning("The cells of ", n, " are ", signif(m, 3), " m wide, not 100 m. ",
            "The values are m2 per cell of the file, so the limits of ",
            "filter_settings() for `ghs_mean` and `ghs_max` do not apply.",
            call. = FALSE)
  }
}

ecoregions_url <- "https://storage.googleapis.com/teow2016/Ecoregions2017.zip"

# Download a file; it gets its name only when it is complete, so an interrupted
# download is not taken for the file the next time (internal). TRUE when it
# arrived.
fetch_file <- function(url, dest) {
  old <- options(timeout = max(3600, getOption("timeout")))
  part <- paste0(dest, ".part")
  on.exit({
    options(old)
    unlink(part)
  })
  no <- function(e) FALSE
  ok <- tryCatch(utils::download.file(url, part, mode = "wb",
                                      quiet = TRUE) == 0,
                 error = no, warning = no)
  if (!ok || !is_whole(part, zip = grepl("[.]zip$", dest))) return(FALSE)
  unlink(dest)
  file.rename(part, dest)
}

# Is the file there and, if a zip, complete (its table of contents is at the
# end)? (internal)
is_whole <- function(file, zip = grepl("[.]zip$", file)) {
  if (!file.exists(file) || !file.size(file)) return(FALSE)
  no <- function(e) FALSE
  !zip || tryCatch(nrow(utils::unzip(file, list = TRUE)) > 0, error = no,
                   warning = no)
}

# Provenance of downloaded data (internal): one row per file in
# <dir>/preENM_sources.csv, so that a study can state exactly which data
# (source, version, address, date) it used. Rows are appended; a file
# downloaded again gets a new row.
log_source <- function(file, source, version = NA_character_,
                       url = NA_character_, note = NA_character_) {
  if (!length(file)) return(invisible(NULL))
  dir <- dirname(file[1])
  log <- file.path(dir, "preENM_sources.csv")
  row <- data.frame(file = basename(file), source = source,
                    version = version, url = url,
                    retrieved_utc = format(Sys.time(), "%Y-%m-%d %H:%M:%S",
                                           tz = "UTC"),
                    preENM = as.character(utils::packageVersion("preENM")),
                    note = note, stringsAsFactors = FALSE)
  tryCatch(utils::write.table(row, log, sep = ",", row.names = FALSE,
                              col.names = !file.exists(log),
                              append = file.exists(log), qmethod = "double"),
           error = function(e) NULL)
  invisible(log)
}

#' Download biogeographic regions for an accessible area
#'
#' Polygons for [delimit_m()] with `method = "regions"`, in which M is the
#' set of biogeographic units that hold records (Barve et al. 2011):
#'
#' * `"ecoregions"`: the 846 terrestrial ecoregions of RESOLVE Ecoregions
#'   2017 (Dinerstein et al. 2017), the update of the WWF terrestrial
#'   ecoregions (Olson et al. 2001); about 150 MB, downloaded once.
#' * `"biomes"`, `"realms"`: the 14 biomes and 8 biogeographic realms,
#'   dissolved from the same ecoregions (realms are the usual large units
#'   for animals as well as plants).
#' * `"wgsrpd1"` to `"wgsrpd4"`: the World Geographical Scheme for Recording
#'   Plant Distributions (Brummitt 2001): continents, regions, "botanical
#'   countries" and basic recording units, used by floras and by Plants of
#'   the World Online; from the TDWG repository (simplified outlines).
#' * `"hydrobasins"`: river basins of HydroBASINS (Lehner & Grill 2013) for
#'   freshwater taxa, at Pfafstetter `hydrobasins_level` (1 = largest, 12 =
#'   smallest) for one `hydrobasins_region` (`"af"`, `"ar"`, `"as"`, `"au"`,
#'   `"eu"`, `"gr"`, `"na"`, `"sa"`, `"si"`).
#'
#' Not downloaded automatically, but usable as `regions` once saved: the
#' zoogeographic regions and realms of Holt et al. (2013) for vertebrates
#' (<https://macroecology.ku.dk/resources/wallace>), the freshwater
#' ecoregions (Abell et al. 2008, <https://www.feow.org>) and the marine
#' ecoregions (Spalding et al. 2007); the original WWF ecoregion file sits
#' behind a browser check and cannot be fetched by a script.
#'
#' Each download is logged in `preENM_sources.csv` in `path`. Cite the
#' dataset you use.
#'
#' @param set Which regions (see Details).
#' @param path Folder for the downloaded files.
#' @param extent Optional `c(xmin, xmax, ymin, ymax)` in longitude/latitude
#'   (the order of [delimit_m()]): the regions are cropped to it, which
#'   also makes dissolving biomes and realms much faster.
#' @param hydrobasins_region,hydrobasins_level For `"hydrobasins"`.
#' @param overwrite Download again even if the file exists.
#' @return An `sf` object of polygons in longitude/latitude (EPSG:4326)
#'   with the attributes of the source (e.g. `ECO_NAME`, `BIOME_NAME`,
#'   `REALM`; `LEVEL3_NAM`, `LEVEL3_COD`; `HYBAS_ID`).
#' @seealso [delimit_m()], [m_scenarios()]
#' @references Barve, N., Barve, V., Jimenez-Valverde, A., et al. (2011) The
#'   crucial role of the accessible area in ecological niche modeling and
#'   species distribution modeling. *Ecological Modelling* 222, 1810-1819.
#'   \doi{10.1016/j.ecolmodel.2011.02.011}
#'
#'   Dinerstein, E., Olson, D., Joshi, A., et al. (2017) An ecoregion-based
#'   approach to protecting half the terrestrial realm. *BioScience* 67,
#'   534-545. \doi{10.1093/biosci/bix014}
#'
#'   Olson, D.M., Dinerstein, E., Wikramanayake, E.D., et al. (2001)
#'   Terrestrial ecoregions of the world: a new map of life on Earth.
#'   *BioScience* 51, 933-938.
#'   \doi{10.1641/0006-3568(2001)051[0933:TEOTWA]2.0.CO;2}
#'
#'   Brummitt, R.K. (2001) *World Geographical Scheme for Recording Plant
#'   Distributions*, 2nd edn. Hunt Institute for Botanical Documentation,
#'   Pittsburgh (TDWG).
#'
#'   Lehner, B., Grill, G. (2013) Global river hydrography and network
#'   routing: baseline data and new approaches to study the world's large
#'   river systems. *Hydrological Processes* 27, 2171-2186.
#'   \doi{10.1002/hyp.9740}
#'
#'   Holt, B.G., Lessard, J.-P., Borregaard, M.K., et al. (2013) An update
#'   of Wallace's zoogeographic regions of the world. *Science* 339, 74-78.
#'   \doi{10.1126/science.1228282}
#'
#'   Abell, R., Thieme, M.L., Revenga, C., et al. (2008) Freshwater
#'   ecoregions of the world: a new map of biogeographic units for
#'   freshwater biodiversity conservation. *BioScience* 58, 403-414.
#'   \doi{10.1641/B580507}
#'
#'   Spalding, M.D., Fox, H.E., Allen, G.R., et al. (2007) Marine ecoregions
#'   of the world: a bioregionalization of coastal and shelf areas.
#'   *BioScience* 57, 573-583. \doi{10.1641/B570707}
#' @examples
#' \donttest{
#' # botanical countries of the TDWG scheme (about 2 MB)
#' bc <- download_regions("wgsrpd3", path = tempdir(),
#'                        extent = c(10, 30, 45, 55))
#' # M from the botanical countries that hold records
#' # m <- delimit_m(pres, method = "regions", regions = bc, region_min = 3)
#' }
#' @export
download_regions <- function(set = c("ecoregions", "biomes", "realms",
                                     "wgsrpd1", "wgsrpd2", "wgsrpd3",
                                     "wgsrpd4", "hydrobasins"),
                             path = ".", extent = NULL,
                             hydrobasins_region = NULL,
                             hydrobasins_level = 6, overwrite = FALSE) {
  set <- match.arg(set)
  if (set == "hydrobasins") {
    regs <- c("af", "ar", "as", "au", "eu", "gr", "na", "sa", "si")
    if (is.null(hydrobasins_region) || !hydrobasins_region %in% regs) {
      stop("`hydrobasins_region` must be one of ",
           paste(regs, collapse = ", "), ".", call. = FALSE)
    }
    if (!hydrobasins_level %in% 1:12) {
      stop("`hydrobasins_level` must be 1 to 12.", call. = FALSE)
    }
  }
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  fetch <- function(url, file, source, version) {
    dest <- file.path(path, file)
    if (overwrite || !is_whole(dest)) {
      message("Downloading ", url)
      if (!fetch_file(url, dest)) {
        stop("Download failed: ", url, call. = FALSE)
      }
      log_source(dest, source, version, url)
    }
    dest
  }
  read_zip <- function(zip) {
    ex <- file.path(path, sub("\\.zip$", "", basename(zip)))
    if (overwrite || !dir.exists(ex)) {
      part <- paste0(ex, ".part")
      unlink(c(part, ex), recursive = TRUE)
      utils::unzip(zip, exdir = part)
      file.rename(part, ex)
    }
    shp <- list.files(ex, pattern = "\\.shp$", recursive = TRUE,
                      full.names = TRUE)
    if (!length(shp)) stop("No shapefile in ", zip, call. = FALSE)
    sf::st_read(shp[1], quiet = TRUE)
  }
  x <- switch(set,
    ecoregions = , biomes = , realms = read_zip(fetch(
      ecoregions_url,
      "Ecoregions2017.zip", "RESOLVE Ecoregions 2017", "2017")),
    hydrobasins = read_zip(fetch(
      sprintf(paste0("https://data.hydrosheds.org/file/hydrobasins/",
                     "standard/hybas_%s_lev%02d_v1c.zip"),
              hydrobasins_region, hydrobasins_level),
      sprintf("hybas_%s_lev%02d_v1c.zip", hydrobasins_region,
              hydrobasins_level), "HydroBASINS", "1c")),
    {
      lv <- sub("wgsrpd", "", set)
      sf::st_read(fetch(
        paste0("https://raw.githubusercontent.com/tdwg/wgsrpd/master/",
               "geojson/level", lv, ".geojson"),
        paste0("wgsrpd_level", lv, ".geojson"),
        "TDWG World Geographical Scheme for Recording Plant Distributions",
        "2nd edition"), quiet = TRUE)
    })
  x <- sf::st_transform(x, 4326)
  old_s2 <- suppressMessages(sf::sf_use_s2(FALSE))
  on.exit(suppressMessages(sf::sf_use_s2(old_s2)), add = TRUE)
  if (!is.null(extent)) {
    e <- unname(lonlat_window(extent))
    # only polygons whose box touches the region: repairing and cropping those
    # of the whole world takes minutes
    b <- vapply(sf::st_geometry(x), function(g) as.numeric(sf::st_bbox(g)),
                numeric(4))
    x <- x[which(b[1, ] <= e[2] & b[3, ] >= e[1] & b[2, ] <= e[4] &
                   b[4, ] >= e[3]), ]
  }
  x <- suppressWarnings(sf::st_make_valid(x))
  if (!is.null(extent)) {
    x <- suppressMessages(suppressWarnings(sf::st_crop(
      x, c(xmin = e[1], xmax = e[2], ymin = e[3], ymax = e[4]))))
    x <- x[!sf::st_is_empty(x), ]
  }
  if (set %in% c("biomes", "realms")) {
    by <- if (set == "biomes") "BIOME_NAME" else "REALM"
    x <- x[x[[by]] != "N/A", ]
    g <- split(sf::st_geometry(x), x[[by]])
    x <- sf::st_sf(stats::setNames(data.frame(names(g)), by),
                   geometry = do.call(c, lapply(g, function(p) {
                     suppressMessages(sf::st_union(sf::st_make_valid(p)))
                   })))
  }
  x
}
