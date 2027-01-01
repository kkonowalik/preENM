# Recording effort from GBIF ----------------------------------------------------

#' SQL query for a GBIF recording-effort layer
#'
#' Builds the GBIF SQL download that counts, per grid cell of the study
#' extent: all records of a reference group (`n_records`, default vascular
#' plants), the number of recorded species (`n_species`, less inflated by a
#' few huge atlas datasets: the recommended effort proxy) and the records of
#' a target group of companion species (`n_target`, for a target-group
#' background). GBIF aggregates on its side, so the result is one small
#' table, not millions of records. Run it with [download_gbif_effort()] and
#' turn the table into rasters with [gbif_effort_rasters()]; use a layer as
#' `effort` in [sample_background()].
#'
#' @param extent Study extent `c(xmin, xmax, ymin, ymax)` in degrees. Or
#'   anything with an extent: a raster, polygons, an `m_area`.
#' @param cell Cell size in degrees (default 0.1).
#' @param taxon_filter SQL condition defining the reference group (default
#'   vascular plants: `"phylum = 'Tracheophyta'"`). Since October 2026 GBIF
#'   reads names and keys by the Catalogue of Life.
#' @param target Optional species names of the target group (e.g. companions
#'   with the same habitat and recorders, without your species itself), as
#'   accepted by the Catalogue of Life.
#' @param max_uncertainty_m Records with a larger stated uncertainty are
#'   left out.
#' @param basis Accepted `basisOfRecord` values.
#' @return The SQL query (a single string).
#' @export
#' @examples
#' cat(gbif_effort_sql(c(-32, 75, 34, 82),
#'                     target = c("Silene acaulis", "Salix herbacea")))
gbif_effort_sql <- function(extent, cell = 0.1,
                            taxon_filter = "phylum = 'Tracheophyta'",
                            target = NULL, max_uncertainty_m = 10000,
                            basis = c("HUMAN_OBSERVATION",
                                      "PRESERVED_SPECIMEN", "OBSERVATION",
                                      "OCCURRENCE", "MATERIAL_SAMPLE")) {
  e <- unname(lonlat_window(extent))
  if (length(e) != 4 || e[1] >= e[2] || e[3] >= e[4]) {
    stop("`extent` must be c(xmin, xmax, ymin, ymax).", call. = FALSE)
  }
  k <- 1 / cell
  if (abs(k - round(k)) > 1e-9) stop("`cell` must divide 1 degree, e.g. 0.1, ",
                                     "0.25 or 0.5.", call. = FALSE)
  k <- round(k)
  quote_sql <- function(x) paste0("'", gsub("'", "''", x), "'",
                                  collapse = ", ")
  tgt <- if (length(target)) {
    sprintf("SUM(CASE WHEN species IN (%s) THEN 1 ELSE 0 END) AS n_target",
            quote_sql(target))
  } else "0 AS n_target"
  paste(
    sprintf(paste("SELECT FLOOR(decimalLatitude * %d) AS lat_bin,",
                  "FLOOR(decimalLongitude * %d) AS lon_bin,"), k, k),
    "COUNT(*) AS n_records, COUNT(DISTINCT speciesKey) AS n_species,", tgt,
    "FROM occurrence",
    "WHERE", taxon_filter,
    "AND hasCoordinate = TRUE AND hasGeospatialIssues = FALSE",
    "AND occurrenceStatus = 'DETECTED'",
    sprintf("AND basisOfRecord IN (%s)", quote_sql(basis)),
    sprintf(paste("AND (coordinateUncertaintyInMeters IS NULL OR",
                  "coordinateUncertaintyInMeters <= %d)"),
            as.integer(max_uncertainty_m)),
    sprintf(paste("AND decimalLatitude >= %s AND decimalLatitude < %s",
                  "AND decimalLongitude >= %s AND decimalLongitude < %s"),
            num_arg(e[3]), num_arg(e[4]), num_arg(e[1]), num_arg(e[2])),
    sprintf(paste("GROUP BY FLOOR(decimalLatitude * %d),",
                  "FLOOR(decimalLongitude * %d)"), k, k))
}

#' SQL query for a GBIF target-group download
#'
#' A target-group background draws background points where records of a
#' group of related or similarly recorded species were made, so that the
#' background has the same sampling bias as the presences (Barber et al.
#' 2021). `gbif_target_group_sql()` builds the GBIF SQL download of such a
#' group: e.g. the other species of the genus or the family, without your
#' own species. Run it with [download_gbif_effort()] and give the result as
#' `target` in [sample_background()] (`method = "target_group"`).
#'
#' * `cell = NULL` (default): one row per record, with coordinates, year
#'   and `recordedBy` (GBIF stores observers as a list; the text is kept
#'   as written), for kernel smoothing and observer weighting in
#'   [sample_background()].
#' * `cell` given: records counted per grid cell (like
#'   [gbif_effort_sql()]); turn the table into a raster with
#'   [gbif_effort_rasters()] and give its `n_records` layer as `target`.
#'
#' @param extent Study extent `c(xmin, xmax, ymin, ymax)` in degrees. Or
#'   anything with an extent: a raster, polygons, an `m_area`.
#' @param group The target group: a named value such as `c(genus = "Dryas")`
#'   or `c(family = "Rosaceae")` (any of `kingdom`, `phylum`, `class`,
#'   `order`, `family`, `genus`, or their `...Key`), several values for one
#'   rank (`c(genus = "Salix", genus = "Betula")`), or an SQL condition. GBIF
#'   reads names by the Catalogue of Life. Its keys are text
#'   (`c(classKey = "V2")`); keys given as numbers (`c(classKey = 212)`) are
#'   those of the old GBIF backbone and are looked up there.
#' @param exclude_species Species names to leave out (your own species), as
#'   accepted by the Catalogue of Life.
#' @param cell Optional cell size (degrees) to count records per cell.
#' @param years Optional range of years, e.g. `c(1980, 2025)`.
#' @inheritParams gbif_effort_sql
#' @return The SQL query (a single string).
#' @references Barber, R.A., Ball, S.G., Morris, R.K.A., Gilbert, F. (2021)
#'   Target-group backgrounds prove effective at correcting sampling bias in
#'   Maxent models. *Diversity and Distributions* 28, 128-141.
#'   \doi{10.1111/ddi.13442}
#' @seealso [sample_background()], [gbif_effort_sql()]
#' @export
#' @examples
#' cat(gbif_target_group_sql(c(5, 17, 43, 48), c(genus = "Dryas"),
#'                           exclude_species = "Dryas octopetala"))
#' cat(gbif_target_group_sql(c(5, 17, 43, 48), c(family = "Rosaceae"),
#'                           cell = 0.1, years = c(1980, 2025)))
gbif_target_group_sql <- function(extent, group, exclude_species = NULL,
                                  cell = NULL, years = NULL,
                                  max_uncertainty_m = 10000,
                                  basis = c("HUMAN_OBSERVATION",
                                            "PRESERVED_SPECIMEN",
                                            "OBSERVATION", "OCCURRENCE",
                                            "MATERIAL_SAMPLE")) {
  e <- unname(lonlat_window(extent))
  if (length(e) != 4 || e[1] >= e[2] || e[3] >= e[4]) {
    stop("`extent` must be c(xmin, xmax, ymin, ymax).", call. = FALSE)
  }
  quote_sql <- function(x) paste0("'", gsub("'", "''", x), "'",
                                  collapse = ", ")
  ranks <- c("kingdom", "phylum", "class", "order", "family", "genus",
             "species")
  cond <- if (is.null(names(group))) {
    if (length(group) != 1) stop("Give `group` as a named value, e.g. ",
                                 "c(genus = \"Dryas\"), or one SQL ",
                                 "condition.", call. = FALSE)
    paste0("(", group, ")")
  } else {
    nm <- names(group)
    base <- sub("key$", "", tolower(nm))
    if (!all(base %in% ranks)) {
      stop("Unknown rank(s) in `group`: ",
           paste(nm[!base %in% ranks], collapse = ", "), call. = FALSE)
    }
    parts <- vapply(unique(nm), function(k) {
      v <- unname(group[nm == k])
      col <- if (grepl("key$", tolower(k))) paste0(sub("key$", "",
                                                       tolower(k)), "Key")
      else tolower(k)
      if (col == "order") col <- "\"order\""
      if (grepl("Key$", col) && is.numeric(v)) {
        # keys of the old backbone, which GBIF keeps in columns of their own
        sprintf("occurrence.gbif_classification.%s IN (%s)", tolower(col),
                quote_sql(sprintf("%.0f", v)))
      } else sprintf("%s IN (%s)", col, quote_sql(v))
    }, character(1))
    paste0("(", paste(parts, collapse = " OR "), ")")
  }
  if (length(exclude_species)) {
    cond <- paste0(cond, " AND (species IS NULL OR species NOT IN (",
                   quote_sql(exclude_species), "))")
  }
  if (!is.null(years)) {
    cond <- paste0(cond, sprintf(" AND \"year\" >= %d AND \"year\" <= %d",
                                 as.integer(years[1]), as.integer(years[2])))
  }
  if (!is.null(cell)) {
    return(gbif_effort_sql(extent, cell = cell, taxon_filter = cond,
                           max_uncertainty_m = max_uncertainty_m,
                           basis = basis))
  }
  paste(
    "SELECT gbifID, species, decimalLongitude, decimalLatitude,",
    "coordinateUncertaintyInMeters, \"year\", basisOfRecord, recordedBy",
    "FROM occurrence",
    "WHERE", cond,
    "AND hasCoordinate = TRUE AND hasGeospatialIssues = FALSE",
    "AND occurrenceStatus = 'DETECTED'",
    sprintf("AND basisOfRecord IN (%s)", quote_sql(basis)),
    sprintf(paste("AND (coordinateUncertaintyInMeters IS NULL OR",
                  "coordinateUncertaintyInMeters <= %d)"),
            as.integer(max_uncertainty_m)),
    sprintf(paste("AND decimalLatitude >= %s AND decimalLatitude < %s",
                  "AND decimalLongitude >= %s AND decimalLongitude < %s"),
            num_arg(e[3]), num_arg(e[4]), num_arg(e[1]), num_arg(e[2])))
}

#' Download a GBIF recording-effort table
#'
#' Runs the SQL query of [gbif_effort_sql()] as a GBIF download (package
#' `rgbif` >= 3.8). **A GBIF account is needed**, and its credentials must be
#' stored as environment variables, never in your scripts: run
#' `file.edit("~/.Renviron")` (or `usethis::edit_r_environ()`), add the three
#' lines
#' ```
#' GBIF_USER=your_user_name
#' GBIF_PWD=your_password
#' GBIF_EMAIL=your_email
#' ```
#' and restart R. SQL downloads are marked experimental by GBIF; if your
#' account is refused, download the target-group species normally and count
#' records per cell instead. Large extents can take an hour or more. If the
#' connection is lost meanwhile, run the same call again: it goes on with the
#' download that GBIF already prepares. The function stops when GBIF returns a
#' table without rows. **Cite the DOI** written to `effort_download_DOI.txt`.
#'
#' Queries made with preENM before 2.95.0 ask for `occurrenceStatus =
#' 'PRESENT'`, which GBIF renamed to `DETECTED` in November 2026, so they find
#' nothing; they are sent with the new word.
#'
#' @param sql Query from [gbif_effort_sql()] or [gbif_target_group_sql()].
#' @param path Folder for the download and the table (re-used: an existing
#'   `effort_table.csv` is returned without downloading again, unless the
#'   `effort_query.sql` saved beside it is another query, which stops).
#' @param wait Wait for GBIF to finish (status checked every minute). With
#'   `FALSE`, run the same call later with `wait = TRUE` to get the table.
#' @return The path of `effort_table.csv` (or, with `wait = FALSE`, the
#'   download key).
#' @export
#' @examples
#' \dontrun{
#' q <- gbif_effort_sql(c(-32, 75, 34, 82), target = c("Silene acaulis"))
#' tab <- download_gbif_effort(q, "gbif_effort")
#' eff <- gbif_effort_rasters(tab, c(-32, 75, 34, 82))
#' }
download_gbif_effort <- function(sql, path, wait = TRUE) {
  f_tab <- file.path(path, "effort_table.csv")
  f_sql <- file.path(path, "effort_query.sql")
  f_key <- file.path(path, "effort_download_key.txt")
  asked <- sql
  sql <- current_status(paste(sql, collapse = "\n"))
  is_query <- function(lines) {
    identical(current_status(paste(lines, collapse = "\n")), sql)
  }
  if (file.exists(f_tab) && has_rows(f_tab)) {
    if (file.exists(f_sql) && !is_query(readLines(f_sql, warn = FALSE))) {
      stop(f_tab, " is the result of another query (", basename(f_sql),
           " beside it). Give another `path`, or delete the table to ",
           "download again.", call. = FALSE)
    }
    return(f_tab)
  }
  if (!requireNamespace("rgbif", quietly = TRUE) ||
      utils::packageVersion("rgbif") < "3.8") {
    stop("Install rgbif >= 3.8: install.packages(\"rgbif\")", call. = FALSE)
  }
  miss <- c("GBIF_USER", "GBIF_PWD", "GBIF_EMAIL")[
    !nzchar(Sys.getenv(c("GBIF_USER", "GBIF_PWD", "GBIF_EMAIL")))]
  if (length(miss)) {
    stop("GBIF credentials missing: ", paste(miss, collapse = ", "),
         ". Add them to ~/.Renviron (see ?download_gbif_effort) and restart R.",
         call. = FALSE)
  }
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
  # a download that GBIF already prepares for this query (key, then query)
  begun <- if (file.exists(f_key)) readLines(f_key, warn = FALSE)
  if (length(begun) > 1 && is_query(begun[-1])) {
    dl <- begun[1]
    message("Going on with GBIF download ", dl)
  } else {
    if (!identical(paste(asked, collapse = "\n"), sql)) {
      message("GBIF renamed the status PRESENT to DETECTED in November 2026; ",
              "the query is sent with the new word.")
    }
    rgbif::occ_download_sql_prep(sql)      # validation: stops if GBIF rejects it
    dl <- as.character(rgbif::occ_download_sql(sql))
    writeLines(c(dl, sql), f_key)
    message("GBIF download key: ", dl)
  }
  if (!wait) return(dl)
  st <- rgbif::occ_download_wait(dl, status_ping = 60)$status
  if (isTRUE(toupper(st) %in% c("KILLED", "CANCELLED", "FAILED"))) {
    unlink(f_key)
    stop("GBIF ended the download ", dl, " with the status ", st, ": see ",
         "https://www.gbif.org/occurrence/download/", dl, call. = FALSE)
  }
  z <- rgbif::occ_download_get(dl, path = path, overwrite = TRUE)
  tab <- as.data.frame(rgbif::occ_download_import(z))
  unlink(f_key)
  if (!nrow(tab)) unlink(file.path(path, paste0(dl, ".zip")))
  tab <- effort_rows(tab, dl)
  log_source(f_tab, "GBIF SQL download", dl,
             paste0("https://www.gbif.org/occurrence/download/", dl),
             "cite the download DOI from gbif.org")
  utils::write.csv(tab, f_tab, row.names = FALSE)
  writeLines(sql, f_sql)
  doi <- tryCatch(rgbif::occ_download_meta(dl)$doi, error = function(e) NA)
  writeLines(paste0("https://doi.org/", doi),
             file.path(path, "effort_download_DOI.txt"))
  message("Cite this download: https://doi.org/", doi)
  f_tab
}

# A query with GBIF's present word for a presence (internal): PRESENT became
# DETECTED in November 2026 and matches nothing since then
current_status <- function(sql) {
  gsub("(occurrenceStatus *= *)'PRESENT'", "\\1'DETECTED'", sql,
       ignore.case = TRUE)
}

# Does a saved table have rows? (internal)
has_rows <- function(f) {
  nrow(tryCatch(utils::read.csv(f, nrows = 1),
                error = function(e) data.frame())) > 0
}

# The table of a GBIF download; stops when it is empty (internal), because an
# empty table would become a map without any recording effort
effort_rows <- function(tab, key) {
  if (!nrow(tab)) {
    stop("GBIF returned a table with no rows (download ", as.character(key),
         "), and nothing was saved: no record matches the query. Check the ",
         "region on gbif.org. Names and keys follow the Catalogue of Life ",
         "since October 2026, and a value that GBIF no longer uses matches ",
         "nothing.", call. = FALSE)
  }
  names(tab) <- tolower(names(tab))
  tab
}

# An effort table from a CSV, or from the zip of a GBIF SQL download, whose
# columns are separated by tabs (internal)
read_effort_table <- function(file) {
  if (!file.exists(file)) stop("File not found: ", file, call. = FALSE)
  if (grepl("\\.zip$", file, ignore.case = TRUE)) {
    inside <- utils::unzip(file, list = TRUE)$Name
    tab <- inside[grepl("\\.(csv|tsv|txt)$", inside)][1]
    if (is.na(tab)) stop("No table found in ", file, call. = FALSE)
    td <- tempfile("effort")
    dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)
    utils::unzip(file, files = tab, exdir = td)
    file <- file.path(td, tab)
  }
  head <- readLines(file, n = 1, warn = FALSE)
  utils::read.table(file, header = TRUE, quote = "\"", comment.char = "",
                    sep = if (grepl("\t", head)) "\t" else ",")
}

#' Recording-effort rasters from a GBIF effort table
#'
#' @param table The effort table with `lat_bin`, `lon_bin` and count columns:
#'   a data.frame, the path of `effort_table.csv`, or the zip file that GBIF
#'   delivers for the query of [gbif_effort_sql()].
#' @param extent,cell The extent and cell size used in [gbif_effort_sql()].
#' @param path Optional folder to write `effort_<layer>.tif`.
#' @return A [terra::SpatRaster] with layers `n_records`, `n_species`,
#'   `n_target` (those present); cells without records are 0.
#' @export
#' @examples
#' tab <- data.frame(lat_bin = c(450, 451), lon_bin = c(100, 101),
#'                   n_records = c(10, 3), n_species = c(8, 2),
#'                   n_target = c(1, 0))
#' eff <- gbif_effort_rasters(tab, c(9.5, 10.5, 44.5, 45.5))
#' eff
gbif_effort_rasters <- function(table, extent, cell = 0.1, path = NULL) {
  if (is.character(table)) table <- read_effort_table(table)
  names(table) <- tolower(names(table))
  if (!all(c("lat_bin", "lon_bin") %in% names(table))) {
    stop("The table needs lat_bin and lon_bin columns.", call. = FALSE)
  }
  e <- unname(extent)
  k <- round(1 / cell)
  r0 <- terra::rast(xmin = e[1], xmax = e[2], ymin = e[3], ymax = e[4],
                    resolution = cell, crs = "EPSG:4326", vals = 0)
  cl <- terra::cellFromXY(r0, cbind((table$lon_bin + 0.5) / k,
                                    (table$lat_bin + 0.5) / k))
  ok <- !is.na(cl)
  if (!any(ok)) {
    warning(if (!length(cl)) "The table has no rows" else
      "No row of the table lies in `extent`", ": the effort is 0 everywhere.",
      call. = FALSE)
  }
  lays <- intersect(c("n_records", "n_species", "n_target"), names(table))
  if (!length(lays)) {
    stop("The table needs at least one column of counts: n_records, ",
         "n_species or n_target.", call. = FALSE)
  }
  out <- lapply(lays, function(v) {
    r <- r0
    vv <- terra::values(r, mat = FALSE)
    vv[cl[ok]] <- table[[v]][ok]
    terra::values(r) <- vv
    names(r) <- v
    if (!is.null(path)) {
      if (!dir.exists(path)) dir.create(path, recursive = TRUE)
      terra::writeRaster(r, file.path(path, paste0("effort_", v, ".tif")),
                         overwrite = TRUE)
    }
    r
  })
  terra::rast(out)
}

# Biogeographical ignorance ---------------------------------------------------------

#' Map of biogeographical ignorance from recording effort
#'
#' Where few records of any species have been made, the absence of records
#' of your species says little, and a model's prediction there rests on
#' extrapolation from elsewhere. A map of biogeographical ignorance shows
#' this uncertainty of the data next to the prediction (Tessarolo et al.
#' 2021), so that low-confidence areas of a projection can be flagged.
#'
#' **Ignorance score.** The effort of each cell (records of a reference
#' group, e.g. from [gbif_effort_rasters()]) is turned into a score from 0
#' (well recorded) to 1 (nothing recorded), with one of the algorithms of
#' Ruete (2015), on which maps of biogeographical ignorance build:
#'
#' * `"half"` (default): `I = O / (N + O)`, where `N` is the effort and `O`
#'   (`half`) the effort that halves ignorance; it does not depend on the
#'   most recorded cell. With `O = 1` one record already halves it; for a
#'   whole plant or bird group, a larger `O` (e.g. 10 or 50) is more
#'   realistic.
#' * `"log"`: `I = 1 - log(N + 1) / log(Nmax + 1)`; relative to the most
#'   recorded cell, separating "few" from "enough" records.
#' * `"linear"`: `I = 1 - N / Nmax`; only for effort without a long tail.
#'
#' With `index = TRUE` the effort is the species observation index
#' `n_records / n_species` (records per species; Ruete 2015), less
#' inflated where a few species are recorded very often. `radius_km`
#' spreads the effort of each cell to its neighbours within that distance
#' before scoring (information decays with distance; Tessarolo et al.
#' 2021 used the range of spatial autocorrelation of the predictors, which
#' [suggest_block_size()] estimates).
#'
#' **Limits.** The full maps of Tessarolo et al. (2021) also weigh each
#' record by its taxonomic reliability, its age and the completeness of the
#' inventory of the cell, and interpolate between cells in geographic and
#' environmental space. That needs the records, not counts per cell: this
#' function uses the effort counts only, and [record_ignorance()] builds
#' the full map from the records, with each component as a map of its own.
#'
#' **With a suitability raster** (`suitability`), the ignorance is brought
#' to its grid and the result adds `suitability_known` (the suitability
#' where ignorance is at most `threshold`, `NA` elsewhere) and `class`: the
#' four combinations of suitable / unsuitable (at `suitability_threshold`)
#' and known / ignorant (at `threshold`), as in the joint maps of
#' prediction and ignorance of Tessarolo et al. (2021).
#'
#' @param effort Effort raster(s), e.g. from [gbif_effort_rasters()], or a
#'   path.
#' @param layer The layer with the effort (default `"n_records"`, else the
#'   first).
#' @param method `"half"`, `"log"` or `"linear"`.
#' @param half The effort `O` that halves ignorance (`method = "half"`).
#' @param index Use the species observation index `n_records / n_species`
#'   (needs both layers).
#' @param radius_km Optional distance (km) within which effort counts for
#'   neighbouring cells.
#' @param suitability Optional suitability raster (or a path, or the result of
#'   [ensemble_models()]) to annotate.
#' @param threshold Ignorance above which a cell counts as not known.
#' @param suitability_threshold Suitability at or above which a cell counts
#'   as suitable (for `class`): a number, or a [thresholds()] result. Maps on
#'   0-100 or 0-1000 are brought to 0-1 first.
#' @return A list of class `ignorance_map`: `raster` (layer `ignorance`
#'   and, with `suitability`, `suitability`, `suitability_known` and
#'   `class`), `summary` (share of cells and of the suitable area above the
#'   ignorance threshold) and `settings`.
#' @references Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F.,
#'   Hortal, J. (2021) Using maps of biogeographical ignorance to reveal the
#'   uncertainty in distributional data hidden in species distribution
#'   models. *Ecography* 44, 1743-1755. \doi{10.1111/ecog.05793}
#'
#'   Ruete, A. (2015) Displaying bias in sampling effort of data accessed
#'   from biodiversity databases using ignorance maps. *Biodiversity Data
#'   Journal* 3, e5361. \doi{10.3897/BDJ.3.e5361}
#' @seealso [gbif_effort_rasters()], [plot_ignorance()]
#' @export
#' @examples
#' tab <- data.frame(lat_bin = rep(445:454, each = 10),
#'                   lon_bin = rep(95:104, 10),
#'                   n_records = rpois(100, 20) * rep(0:1, 50),
#'                   n_species = 5, n_target = 0)
#' eff <- gbif_effort_rasters(tab, c(9.5, 10.5, 44.5, 45.5))
#' ig <- ignorance_map(eff, half = 10)
#' ig
#' suit <- terra::init(eff[[1]], "x") - 9.5
#' ig2 <- ignorance_map(eff, half = 10, suitability = suit)
#' plot_ignorance(ig2)
ignorance_map <- function(effort, layer = "n_records",
                          method = c("half", "log", "linear"), half = 1,
                          index = FALSE, radius_km = NULL,
                          suitability = NULL, threshold = 0.5,
                          suitability_threshold = 0.5) {
  method <- match.arg(method)
  if (is.character(effort)) effort <- terra::rast(effort)
  if (!inherits(effort, "SpatRaster")) {
    stop("`effort` must be a SpatRaster or a raster path.", call. = FALSE)
  }
  if (!is.numeric(half) || half <= 0) stop("`half` must be positive.",
                                           call. = FALSE)
  if (index) {
    if (!all(c("n_records", "n_species") %in% names(effort))) {
      stop("index = TRUE needs layers n_records and n_species.",
           call. = FALSE)
    }
    N <- terra::ifel(effort[["n_species"]] > 0,
                     effort[["n_records"]] / effort[["n_species"]], 0)
  } else {
    N <- if (layer %in% names(effort)) effort[[layer]] else effort[[1]]
  }
  if (isTRUE(terra::global(N, "min", na.rm = TRUE)[1, 1] < 0)) {
    stop("Effort cannot be negative.", call. = FALSE)
  }
  if (!is.null(radius_km) && radius_km > 0) {
    N <- terra::focal(N, radius_kernel(N, radius_km), fun = "sum",
                      na.rm = TRUE)
  }
  ign <- switch(method,
    half = half / (N + half),
    log = {
      nmax <- terra::global(N, "max", na.rm = TRUE)[1, 1]
      if (!is.finite(nmax) || nmax <= 0) N * 0 + 1 else
        1 - log(N + 1) / log(nmax + 1)
    },
    linear = {
      nmax <- terra::global(N, "max", na.rm = TRUE)[1, 1]
      if (!is.finite(nmax) || nmax <= 0) N * 0 + 1 else 1 - N / nmax
    })
  names(ign) <- "ignorance"
  ignorance_object(ign, suitability, threshold, suitability_threshold,
                   list(method = method, half = half, index = index,
                        radius_km = radius_km))
}

# Ignorance raster, optionally with a suitability raster, as an
# `ignorance_map` object (internal; shared by ignorance_map() and
# record_ignorance())
ignorance_object <- function(ign, suitability, threshold,
                             suitability_threshold, settings) {
  out <- ign
  suit_summary <- NULL
  if (!is.null(suitability)) {
    one <- one_scale(as_grid(suitability)[[1]])
    s <- one$raster
    suitability_threshold <- scale_threshold(
      threshold_of(suitability_threshold), one$divisor)
    g <- if (isTRUE(terra::compareGeom(ign, s, stopOnError = FALSE))) ign
      else terra::project(ign, s, method = "near")
    known <- terra::ifel(g <= threshold, s, NA)
    cls <- (s >= suitability_threshold) * 2 + (g > threshold) + 1
    levels(cls) <- data.frame(id = 1:4, class = c(
      "unsuitable, known", "unsuitable, ignorant", "suitable, known",
      "suitable, ignorant"))
    out <- c(g, s, known, cls)
    names(out) <- c("ignorance", "suitability", "suitability_known",
                    "class")
    fr <- terra::freq(cls)
    cnt <- stats::setNames(rep(0, 4), c("unsuitable, known",
                                        "unsuitable, ignorant",
                                        "suitable, known",
                                        "suitable, ignorant"))
    if (!is.null(fr) && nrow(fr)) cnt[as.character(fr$value)] <- fr$count
    suit_summary <- data.frame(class = names(cnt), cells = as.vector(cnt),
                               share = as.vector(cnt) / max(1, sum(cnt)))
  }
  v <- terra::freq(ign > threshold)
  n_ig <- if (!is.null(v) && any(v$value == 1)) v$count[v$value == 1] else 0
  n_all <- if (!is.null(v)) sum(v$count) else 0
  settings$threshold <- threshold
  settings$suitability_threshold <- suitability_threshold
  structure(list(raster = out,
                 summary = list(share_ignorant = n_ig / max(1, n_all),
                                cells = n_all, classes = suit_summary),
                 settings = settings),
            class = "ignorance_map")
}

# Circular moving window of `radius_km` as a 0/1 matrix of cells (internal);
# for longitude/latitude the cell size is taken at the middle latitude
radius_kernel <- function(r, radius_km) {
  res <- terra::res(r)
  if (terra::is.lonlat(r)) {
    lat <- mean(c(terra::ymin(r), terra::ymax(r))) * pi / 180
    dx <- res[1] * 111.32 * cos(lat)
    dy <- res[2] * 110.57
  } else {
    dx <- res[1] * unit_m(r) / 1000
    dy <- res[2] * unit_m(r) / 1000
  }
  # a radius of whole cells stays whole in spite of rounding
  radius_km <- radius_km * (1 + 1e-6)
  nx <- floor(radius_km / dx)
  ny <- floor(radius_km / dy)
  if (2 * nx + 1 > 1001 || 2 * ny + 1 > 1001) {
    stop("`radius_km` spans more than 500 cells; aggregate the effort ",
         "raster first.", call. = FALSE)
  }
  g <- outer((-ny:ny) * dy, (-nx:nx) * dx, function(a, b) sqrt(a^2 + b^2))
  (g <= radius_km) * 1
}

#' @export
print.ignorance_map <- function(x, ...) {
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  how <- switch(s$method, half = paste0("half-ignorance, O = ", s$half),
                log = "log-normalised", linear = "normalised",
                records = paste0("from ", s$n_records, " records: ",
                                 paste(s$components, collapse = ", ")))
  cat("Biogeographical ignorance (", how, if (isTRUE(s$index))
    "; records per species", if (!is.null(s$radius_km))
      paste0(if (s$method == "records") "; interpolated within " else
        "; effort within ", s$radius_km, " km"), ")\n\nIN SHORT\n",
    sep = "")
  sh <- x$summary$share_ignorant
  if (sh == 0) {
    say(paste0("No cell has an ignorance above ", s$threshold, ": with this ",
               "effort and `half`, the whole area counts as recorded. Check ",
               "that `half` suits the group (a larger value is stricter)."))
  } else if (sh == 1) {
    say(paste0("Every cell has an ignorance above ", s$threshold, ": the ",
               "effort layer may be empty, or `half` too large for the ",
               "group."))
  } else {
    say(paste0(share_label(sh), " of the cells have an ignorance above ",
               s$threshold, ": there, the records of the reference group ",
               "are few", if (s$method == "records")
                 ", old, imprecise or from incomplete inventories", ", so ",
               "missing records of the species say little."))
  }
  if (!is.null(x$components) && sh > 0) {
    ig_v <- terra::values(x$raster[["ignorance"]])[, 1]
    lim <- terra::values(x$components[["limiting"]])[, 1]
    src <- terra::values(x$components[["source"]])[, 1]
    lv <- terra::cats(x$components[["limiting"]])[[1]]
    hi <- which(ig_v > s$threshold)
    if (length(x$settings$components) > 1) {
      tb <- table(factor(lim[hi], lv$id, lv$limiting))
      tb <- tb[tb > 0]
      if (length(tb)) {
        tb <- sort(tb, decreasing = TRUE)
        say(paste0("Where ignorance is high, the weakest component is ",
                   paste0(names(tb), " in ", share_label(
                     as.vector(tb) / length(hi)), collapse = ", "),
                   " of the cells", if (sum(is.na(lim[hi])))
                     paste0(" (the rest lie beyond ", s$radius_km,
                            " km of any record)") else "", "."))
      }
    }
    n_far <- sum(src == 4, na.rm = TRUE)
    n_int <- sum(src == 3, na.rm = TRUE)
    say(paste0(share_label(n_int / max(1, sum(!is.na(src)))),
               " of the cells are interpolated from cells with records and ",
               share_label(n_far / max(1, sum(!is.na(src)))),
               " lie beyond ", s$radius_km, " km of any record (ignorance ",
               "1); the components are in x$components."))
  }
  rs <- s$reliability_source
  if (!is.null(rs) && grepl("^proxy", rs)) {
    say(paste0("Taxonomic reliability is approximated (", rs, "): a ",
               "preENM proxy, not validated against identification errors. ",
               "Identifier classes coded by an expert would be better; ",
               "compare the map with and without it."))
  }
  cl <- x$summary$classes
  if (!is.null(cl)) {
    suitable <- cl$cells[3] + cl$cells[4]
    if (suitable == 0) {
      say("No cell is predicted suitable at this threshold.")
    } else if (cl$cells[4] == 0) {
      say("Every cell predicted suitable lies where ignorance is low.")
    } else {
      say(paste0("Of the cells predicted suitable (suitability >= ",
                 s$suitability_threshold, "), ",
                 share_label(cl$cells[4] / suitable), " lie where ignorance ",
                 "is high: those predictions rest on few records and should ",
                 "be flagged as low confidence."))
    }
  }
  cat("", strwrap(paste0(
    "Ignorance 0 = well recorded, 1 = nothing recorded",
    if (s$method == "records") paste0(
      " (Tessarolo et al. 2021: per record, the components are added and ",
      "rescaled to 0-1 over all records; a cell takes its best record of ",
      "the focal species, or the mean over the other species; empty cells ",
      "are interpolated within ", s$radius_km, " km).") else
      " (Ruete 2015).", " The threshold of ", s$threshold,
    " is a preENM default, not from the literature.", if (s$method != "records") paste0(
      " Effort counts only: taxonomic reliability, age of records and ",
      "completeness (Tessarolo et al. 2021) can be added from the records ",
      "with record_ignorance().")), width = 78), sep = "\n")
  invisible(x)
}

#' Plot a map of biogeographical ignorance
#'
#' The ignorance map and, when a suitability raster was given to
#' [ignorance_map()], the joint map of suitability and ignorance (suitable
#' or not, known or ignorant). Legend entries give the number and share of
#' cells in each class.
#'
#' @param x A result of [ignorance_map()].
#' @param type `"both"` (side by side, when there is a joint map),
#'   `"ignorance"`, `"joint"`, or `"components"` (for [record_ignorance()]:
#'   a map of each component, 1 = best, beside the component that limits
#'   each cell).
#' @param max_cells Largest number of cells drawn.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to, e.g. `"fig.pdf"` or
#'   `c("fig.png", "fig.pdf")`; the format follows the extension, and a
#'   name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot, or for `type = "both"` and `"components"` invisibly a
#'   list of two.
#' @references Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F.,
#'   Hortal, J. (2021) Using maps of biogeographical ignorance to reveal the
#'   uncertainty in distributional data hidden in species distribution
#'   models. *Ecography* 44, 1743-1755. \doi{10.1111/ecog.05793}
#' @export
#' @examples
#' tab <- data.frame(lat_bin = rep(445:454, each = 10),
#'                   lon_bin = rep(95:104, 10),
#'                   n_records = rpois(100, 20) * rep(0:1, 50),
#'                   n_species = 5, n_target = 0)
#' eff <- gbif_effort_rasters(tab, c(9.5, 10.5, 44.5, 45.5))
#' plot_ignorance(ignorance_map(eff, half = 10))
plot_ignorance <- function(x, type = c("both", "ignorance", "joint",
                                      "components"),
                           max_cells = 5e5, base_size = 11, file = NULL,
                           width = NULL, height = NULL) {
  if (!inherits(x, "ignorance_map")) {
    stop("`x` must come from ignorance_map().", call. = FALSE)
  }
  type <- match.arg(type)
  joint <- "class" %in% names(x$raster)
  if (type == "joint" && !joint) {
    stop("No suitability was given to ignorance_map().", call. = FALSE)
  }
  if (type == "components") {
    if (is.null(x$components)) {
      stop("Component maps come from record_ignorance().", call. = FALSE)
    }
    p <- plot_ignorance_components(x, max_cells, base_size)
    if (!is.null(file)) save_figure(p, file, if (is.null(width)) 3750 else
      width, if (is.null(height)) 1650 else height)
    print_side_by_side(p)
    return(invisible(p))
  }
  if (type == "both" && !joint) type <- "ignorance"
  if (is.null(width)) width <- if (type == "both") 3750 else 1950
  if (is.null(height)) height <- 1650
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  r <- x$raster
  if (terra::ncell(r) > max_cells) {
    r <- terra::spatSample(r, max_cells, method = "regular",
                           as.raster = TRUE)
  }
  d <- terra::as.data.frame(r, xy = TRUE, na.rm = FALSE)
  crd <- map_coord(r)
  s <- x$settings
  p_ig <- ggplot2::ggplot(d[!is.na(d$ignorance), ],
                          ggplot2::aes(.data$x, .data$y,
                                       fill = .data$ignorance)) +
    ggplot2::geom_raster() +
    ggplot2::scale_fill_distiller(palette = "YlOrBr", direction = 1,
                                  limits = c(0, 1), name = "Ignorance") +
    crd +
    ggplot2::labs(x = NULL, y = NULL, title = "Biogeographical ignorance",
                  subtitle = paste0(switch(s$method,
                    half = paste0("Half-ignorance score, O = ", s$half),
                    log = "Log-normalised effort",
                    linear = "Normalised effort",
                    records = paste0("From records (", paste(s$components,
                                                            collapse = ", "),
                                     ")")),
                    ";\n0 = well recorded, 1 = nothing recorded.")) +
    theme_enm(base_size, ink, muted)
  p_j <- NULL
  if (joint) {
    dj <- d[!is.na(d$class), ]
    lv <- c("unsuitable, known", "unsuitable, ignorant", "suitable, known",
            "suitable, ignorant")
    dj$class <- factor(as.character(dj$class), lv)
    cl <- x$summary$classes
    lab <- paste0(lv, ": ", cl$cells, " (", share_label(cl$share), ")")
    pal <- c("#d9d9d9", "#fdd0a2", "#2171b5", "#a50f15")
    p_j <- ggplot2::ggplot(dj, ggplot2::aes(.data$x, .data$y,
                                            fill = .data$class)) +
      ggplot2::geom_raster() +
      ggplot2::scale_fill_manual(values = stats::setNames(pal, lv),
                                 labels = lab, drop = FALSE, name = NULL) +
      crd +
      ggplot2::labs(x = NULL, y = NULL,
                    title = "Suitability and ignorance",
                    subtitle = paste0("Suitable: suitability >= ",
                                      s$suitability_threshold,
                                      "; ignorant: ignorance > ",
                                      s$threshold, ".")) +
      theme_enm(base_size, ink, muted)
  }
  p <- switch(type, ignorance = p_ig, joint = p_j,
              list(ignorance = p_ig, joint = p_j))
  if (!is.null(file)) save_figure(p, file, width, height)
  if (type == "both") {
    print_side_by_side(p)
    return(invisible(p))
  }
  p
}

# The component maps of record_ignorance(), each 0-1 (1 = best), and the
# component that limits each cell (internal)
plot_ignorance_components <- function(x, max_cells, base_size) {
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  cm <- x$components
  if (terra::ncell(cm) > max_cells) {
    cm <- terra::spatSample(cm, max_cells, method = "regular",
                            as.raster = TRUE)
  }
  nm <- setdiff(names(cm), c("limiting", "source"))
  d <- terra::as.data.frame(cm[[nm]], xy = TRUE, na.rm = FALSE)
  long <- do.call(rbind, lapply(nm, function(k) {
    data.frame(x = d$x, y = d$y, component = k, value = d[[k]])
  }))
  long <- long[!is.na(long$value), , drop = FALSE]
  long$component <- factor(long$component, nm)
  crd <- map_coord(cm)
  p_c <- ggplot2::ggplot(long, ggplot2::aes(.data$x, .data$y,
                                            fill = .data$value)) +
    ggplot2::geom_raster() +
    ggplot2::facet_wrap(~component, ncol = if (length(nm) > 2) 2 else
                          length(nm)) +
    ggplot2::scale_fill_viridis_c(limits = c(0, 1), name = "Quality") +
    crd +
    ggplot2::labs(x = NULL, y = NULL, title = "Components of ignorance",
                  subtitle = paste0("1 = best; cells beyond ",
                                    x$settings$radius_km,
                                    " km of any record are blank.")) +
    theme_enm(base_size, ink, muted)
  lv <- terra::cats(cm[["limiting"]])[[1]]
  dl <- terra::as.data.frame(cm[["limiting"]], xy = TRUE, na.rm = TRUE)
  dl$limiting <- factor(as.character(dl$limiting), lv$limiting)
  cnt <- table(dl$limiting)
  lab <- paste0(names(cnt), ": ", as.vector(cnt), " (",
                share_label(as.vector(cnt) / max(1, sum(cnt))), ")")
  # ColorBrewer Set2
  pal <- c("#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3")[seq_along(lv$limiting)]
  p_l <- ggplot2::ggplot(dl, ggplot2::aes(.data$x, .data$y,
                                          fill = .data$limiting)) +
    geom_cells() +
    ggplot2::scale_fill_manual(values = stats::setNames(pal, lv$limiting),
                               labels = lab, drop = FALSE, name = NULL) +
    crd +
    ggplot2::labs(x = NULL, y = NULL, title = "Weakest component",
                  subtitle = "The component with the lowest value per cell.") +
    theme_enm(base_size, ink, muted)
  list(components = p_c, limiting = p_l)
}

#' Map of biogeographical ignorance from occurrence records
#'
#' **In plain words.** Where many naturalists have recorded many species,
#' the lack of a record of your species probably means it is absent; where
#' hardly anyone has looked, it means nothing. `record_ignorance()` turns
#' the records of a reference group (e.g. all vascular plants of a GBIF
#' download) into a map of how little is known in each cell: how complete
#' the inventory is, how old the records are, and how reliable their
#' identifications. Use it to read a prediction with caution where
#' ignorance is high, or to decide where surveys would add most.
#'
#' Builds a map of biogeographical ignorance from the records themselves
#' (e.g. a GBIF download of the reference group), following the components
#' of Tessarolo et al. (2021). Each record gets a quality from the
#' components available:
#'
#' * **Completeness** of the inventory of its cell, from the species
#'   accumulation curve: `1 - f1 / N`, where `N` is the number of records of
#'   the group in the cell and `f1` the number of species recorded only
#'   once. `f1 / N` is the expected slope at the end of a randomised
#'   accumulation curve, the quantity Tessarolo et al. averaged over 100
#'   randomisations. Cells with fewer than `min_records` records have
#'   completeness 0 (Tessarolo et al. used 50 individuals). The same
#'   completeness, or the Chao2 estimator, picks the cells whose 0s can be
#'   trusted when a community matrix for joint models is built from
#'   records ([community_matrix()]; Romera-Romera & Nieto-Lugilde 2025).
#' * **Age** (`year`): a Gaussian decay with the time since the record, 1
#'   for the most recent record; `half_life` is the age at which it falls
#'   to 0.5 (default: half of the period spanned by the records, so the
#'   oldest records are the least informative, as in Tessarolo et al.).
#' * **Taxonomic reliability** (`reliability`): a value from 0 to 1 per
#'   record, e.g. by identifier class (Tessarolo et al. used 1, 0.9 and 0.75
#'   for taxonomists, experts and amateurs). Give a column, or a named
#'   vector translating the values of a column (e.g. `basisOfRecord` or a
#'   class of identifier), or one weight per species from the taxonomic
#'   complexity of its name ([taxon_complexity()]: the number of synonyms
#'   and of subspecies and varieties in World Flora Online or another
#'   backbone), or one weight per record approximated from what a GBIF
#'   download holds ([record_reliability()]: specimen or observation, GBIF
#'   flags of uncertain name matches, and optionally taxonomic complexity).
#'   These proxies are not published or validated: the printout says so
#'   when one is used, and identifier classes are better when you have
#'   them.
#' * **Precision** (`uncertainty`, e.g. `coordinateUncertaintyInMeters`):
#'   not in Tessarolo et al.; `min(1, (cell size / (2 x uncertainty))^2)`,
#'   roughly the share of the uncertainty circle that falls in the cell.
#'
#' As in Tessarolo et al., the components of each record are added and
#' rescaled to 0-1 over all records, and ignorance is 1 minus that. A cell
#' with records of the focal `species` takes the ignorance of its best one;
#' a cell with records of other species only, the mean over species of
#' their best record (records of the group there make an absence of the
#' focal species informative). Cells without records are interpolated by
#' inverse squared distance from the cells with records within
#' `radius_km` (Tessarolo et al. used the range of spatial autocorrelation
#' of the predictors, see [suggest_block_size()]); farther cells get
#' ignorance 1. The distance is geographic or, with `env`, the
#' spatio-environmental distance of Tessarolo et al. (geographic and
#' environmental distances, each rescaled to 0-1, combined as
#' `space^0.5 x environment^0.5`), so that records from similar
#' environments inform an empty cell more. As in Tessarolo et al., when a
#' focal `species` is given, the cells with its records carry half of the
#' weight.
#'
#' **Which component drives ignorance where.** `components` holds a map of
#' each component (0-1, 1 = best): in a cell with records, the components
#' of the record(s) that set its value; in an empty cell, the components
#' interpolated with the same weights as the ignorance. They therefore add
#' up to the ignorance exactly: `ignorance = 1 - (sum of components - lo)
#' / span`, with `lo` and `span` in `settings$scale` (cells beyond
#' `radius_km` have ignorance 1 and no components). The layer `limiting`
#' names the component with the lowest value in each cell, and `source`
#' says whether the value comes from records of the species, records of
#' the group, interpolation, or nothing within `radius_km`. See
#' `plot_ignorance(x, "components")`.
#'
#' Each component can be left out: `year = FALSE`, `uncertainty = FALSE`
#' and no `reliability`. A `half_life` of `Inf` gives every record the same
#' age weight, the same map as `year = FALSE`. Completeness is always used.
#'
#' **Limits.** Completeness uses the expected final slope of the
#' accumulation curve (`f1 / N`) instead of the mean over 100 randomised
#' curves of Tessarolo et al.; the two agree in expectation. The classes of
#' identifiers behind taxonomic quality are rarely in GBIF downloads;
#' [record_reliability()] and [taxon_complexity()] approximate them, but
#' the proxies are not validated, and expert-coded classes are better.
#' Interpolation is by inverse squared distance within `radius_km`, as in
#' Tessarolo et al., so cells farther from every record have ignorance 1.
#'
#' **What to vary.** `half_life`, `min_records` and the reliability weights:
#' read the broad pattern of the map, which should be stable across them.
#'
#' @param records Records of the reference group (including the focal species):
#'   a data.frame or CSV path (e.g. a GBIF download), with coordinates and the
#'   other columns named below. Results of a filter or thinning are taken as
#'   they are (see [step_results]).
#' @param template A raster defining the grid (e.g. 10 km cells; the result
#'   has one value per cell). Keep it coarse: every cell is interpolated.
#' @param species Optional name of the focal species (a value of the
#'   species column).
#' @param species_col Column with species names (default: `species`, else
#'   `scientificName`).
#' @param year Column with the year of collection (default `year` if
#'   present; `NULL` or `FALSE` to ignore age).
#' @param half_life Age (years) at which the age component falls to 0.5.
#' @param reliability Optional taxonomic reliability: a column with values
#'   0-1, a named vector translating the values of `reliability_col`, one
#'   value per record (e.g. from [record_reliability()]), or a
#'   [taxon_complexity()] result (one weight per species, from its number of
#'   synonyms and infraspecific taxa).
#' @param reliability_col Column translated by a named `reliability`.
#' @param uncertainty Column with the coordinate uncertainty in metres
#'   (default `coordinateUncertaintyInMeters` if present; `FALSE` to
#'   ignore).
#' @param min_records Fewest records in a cell for its completeness.
#' @param radius_km Distance within which empty cells are interpolated.
#' @param env Optional predictor rasters: empty cells are then interpolated
#'   with the spatio-environmental distance of Tessarolo et al. (2021):
#'   geographic and environmental (standardised predictors) distances, each
#'   divided by its largest value in the area, combined as
#'   `space^0.5 x environment^0.5`.
#' @inheritParams ignorance_map
#' @param coords,points_crs Coordinate columns and their CRS (detected by
#'   default).
#' @param crs Deprecated: the former name of `points_crs`, still accepted
#'   with a warning.
#' @return An `ignorance_map` (see [ignorance_map()]); `settings` lists the
#'   components used and their `scale`, `records` the quality of each
#'   record, and `components` a [terra::SpatRaster] with one layer per
#'   component, `limiting` (the weakest component per cell) and `source`
#'   (see Details).
#' @references Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F.,
#'   Hortal, J. (2021) Using maps of biogeographical ignorance to reveal the
#'   uncertainty in distributional data hidden in species distribution
#'   models. *Ecography* 44, 1743-1755. \doi{10.1111/ecog.05793}
#'
#'   Romera-Romera, D., Nieto-Lugilde, D. (2025) Should we exploit
#'   opportunistic databases with joint species distribution models?
#'   Artificial and real data suggest it depends on the sampling
#'   completeness. *Ecography* 2025, e07340. \doi{10.1111/ecog.07340}
#' @seealso [ignorance_map()], [plot_ignorance()]
#' @export
#' @examples
#' set.seed(1)
#' rec <- data.frame(lon = runif(600, 10, 12), lat = runif(600, 50, 51),
#'                   species = sample(paste0("sp", 1:30), 600, TRUE),
#'                   year = sample(1950:2020, 600, TRUE))
#' rec <- rec[rec$lon < 11.5, ]                  # the east is unrecorded
#' grid <- terra::rast(xmin = 10, xmax = 12, ymin = 50, ymax = 51,
#'                     resolution = 0.1, crs = "EPSG:4326")
#' ig <- record_ignorance(rec, grid, species = "sp1", min_records = 5,
#'                        radius_km = 20)
#' ig
#' plot_ignorance(ig)
record_ignorance <- function(records, template, species = NULL,
                             species_col = NULL, year = NULL,
                             half_life = NULL, reliability = NULL,
                             reliability_col = NULL, uncertainty = NULL,
                             min_records = 50, radius_km = 50, env = NULL,
                             suitability = NULL, threshold = 0.5,
                             suitability_threshold = 0.5, coords = NULL,
                             points_crs = "EPSG:4326", crs = NULL) {
  points_crs <- crs_alias(crs, points_crs)
  src <- table_source(records, coords, points_crs)
  df <- src$data
  coords <- src$coords
  points_crs <- src$crs
  # reliability given per record (e.g. record_reliability()): kept with
  # the records through the filtering below
  rel_source <- NULL
  if (is.numeric(reliability) && is.null(names(reliability))) {
    if (length(reliability) != nrow(df)) {
      stop("`reliability` has ", length(reliability), " values for ",
           nrow(df), " records.", call. = FALSE)
    }
    rel_source <- if (inherits(reliability, "record_reliability")) {
      paste0("proxy from ", paste(attr(reliability, "sources"),
                                  collapse = ", "), " (record_reliability())")
    } else "values given per record"
    df$.reliability_in <- as.numeric(reliability)
    reliability <- ".reliability_in"
  }
  r <- as_grid(template)[[1]]
  if (terra::ncell(r) > 5e6) {
    warning("The template has ", terra::ncell(r), " cells; ignorance is ",
            "interpolated cell by cell, so a coarser grid (e.g. 10 km) is ",
            "faster and closer to the scale of recording.", call. = FALSE)
  }
  nms <- names(df)
  sp_col <- if (is.null(species_col)) {
    find_column(nms, c("species", "scientificName", "taxon"))
  } else species_col
  if (is.na(sp_col) || !sp_col %in% nms) {
    stop("No species column; give `species_col`.", call. = FALSE)
  }
  xy_cols <- if (is.null(coords)) guess_coords(nms) else coords
  lon <- as_number(df[[xy_cols[1]]])
  lat <- as_number(df[[xy_cols[2]]])
  ok <- !is.na(lon) & !is.na(lat) & !is.na(df[[sp_col]])
  df <- df[ok, , drop = FALSE]
  p <- terra::vect(cbind(lon[ok], lat[ok]), crs = points_crs)
  if (!terra::same.crs(p, r)) p <- terra::project(p, r)
  df$.cell <- terra::cellFromXY(r, terra::crds(p))
  df <- df[!is.na(df$.cell), , drop = FALSE]
  if (!nrow(df)) stop("No record falls on the template.", call. = FALSE)
  sp <- as.character(df[[sp_col]])
  comp <- list()

  # completeness of each cell: 1 - f1 / N (expected final slope of the
  # randomised species accumulation curve)
  cell_n <- tabulate(match(df$.cell, unique(df$.cell)))
  ucell <- unique(df$.cell)
  f1 <- vapply(ucell, function(cc) {
    t <- table(sp[df$.cell == cc])
    sum(t == 1)
  }, numeric(1))
  compl <- ifelse(cell_n >= min_records, 1 - f1 / cell_n, 0)
  comp$completeness <- compl[match(df$.cell, ucell)]

  # age
  yr_col <- if (is.null(year)) find_column(nms, "year") else if
    (isFALSE(year)) NA_character_ else year
  if (!is.na(yr_col) && yr_col %in% nms) {
    yr <- as_number(df[[yr_col]])
    if (any(!is.na(yr))) {
      age <- max(yr, na.rm = TRUE) - yr
      if (!is.null(half_life) && (!is.numeric(half_life) ||
                                  length(half_life) != 1 ||
                                  is.na(half_life) || half_life <= 0)) {
        stop("`half_life` must be one positive number of years (Inf for ",
             "no decay).", call. = FALSE)
      }
      hl <- if (is.null(half_life)) max(1, diff(range(yr, na.rm = TRUE)) / 2)
        else half_life
      w <- exp(-log(2) * (age / hl)^2)
      w[is.na(w)] <- 0
      comp$age <- w
    }
  }

  # taxonomic reliability
  if (!is.null(reliability)) {
    if (is.data.frame(reliability)) {
      # taxon_complexity(): one weight per species name
      if (!all(c("name", "reliability") %in% names(reliability))) {
        stop("A data.frame `reliability` needs columns name and ",
             "reliability (see taxon_complexity()).", call. = FALSE)
      }
      rel_source <- "proxy from taxonomic complexity (taxon_complexity())"
      rel <- reliability$reliability[match(sp, reliability$name)]
      if (any(is.na(rel))) {
        message(sum(is.na(rel)), " record(s) of species not found in the ",
                "backbone get reliability 1.")
        rel[is.na(rel)] <- 1
      }
    } else if (is.character(reliability) && length(reliability) == 1 &&
        reliability %in% nms) {
      if (is.null(rel_source)) rel_source <- paste0("column ", reliability)
      rel <- as_number(df[[reliability]])
    } else if (is.numeric(reliability) && !is.null(names(reliability))) {
      if (is.null(reliability_col) || !reliability_col %in% nms) {
        stop("A named `reliability` needs `reliability_col`.",
             call. = FALSE)
      }
      rel_source <- paste0("weights per value of ", reliability_col)
      rel <- unname(reliability[as.character(df[[reliability_col]])])
    } else {
      stop("`reliability` must be a column name or a named vector.",
           call. = FALSE)
    }
    if (any(rel < 0 | rel > 1, na.rm = TRUE)) {
      stop("Reliability values must lie between 0 and 1.", call. = FALSE)
    }
    rel[is.na(rel)] <- 0
    comp$reliability <- rel
  }

  # precision of the coordinates
  un_col <- if (is.null(uncertainty)) {
    find_column(nms, c("coordinateUncertaintyInMeters", "uncertainty"))
  } else if (isFALSE(uncertainty)) NA_character_ else uncertainty
  if (!is.na(un_col) && un_col %in% nms) {
    u <- as_number(df[[un_col]])
    if (any(!is.na(u))) {
      cs <- sqrt(stats::median(terra::extract(terra::cellSize(
        terra::rast(r), unit = "m"), unique(df$.cell))[[1]], na.rm = TRUE))
      prec <- pmin(1, (cs / (2 * u))^2)
      prec[is.na(prec)] <- 1          # no stated uncertainty: not penalised
      comp$precision <- prec
    }
  }

  # record quality: components added, rescaled 0-1; ignorance = 1 - that
  tot <- Reduce(`+`, comp)
  rg <- range(tot)
  q <- if (diff(rg) > 0) (tot - rg[1]) / diff(rg) else rep(1, length(tot))
  ig_rec <- 1 - q

  # one value per cell with records
  if (!is.null(species) && !species %in% sp) {
    warning("No record of `species` (", species, "); every cell uses the ",
            "records of the other species.", call. = FALSE)
  }
  cell_val <- vapply(ucell, function(cc) {
    i <- which(df$.cell == cc)
    if (!is.null(species) && any(sp[i] == species)) {
      return(min(ig_rec[i][sp[i] == species]))
    }
    mean(tapply(ig_rec[i], sp[i], min))
  }, numeric(1))
  # the components of the records that set each cell's value (the best
  # record of the focal species, or the mean over species of their best
  # record), so that ignorance = 1 - (sum of components - lo) / span
  CM <- as.matrix(as.data.frame(comp))
  cell_comp <- t(vapply(ucell, function(cc) {
    i <- which(df$.cell == cc)
    if (!is.null(species) && any(sp[i] == species)) {
      j <- i[sp[i] == species]
      return(CM[j[which.min(ig_rec[j])], ])
    }
    best <- vapply(split(i, sp[i]), function(j) j[which.min(ig_rec[j])],
                   integer(1))
    colMeans(CM[best, , drop = FALSE])
  }, numeric(ncol(CM))))
  if (ncol(CM) == 1) cell_comp <- t(cell_comp)
  colnames(cell_comp) <- colnames(CM)

  # interpolation of empty cells (Tessarolo et al. 2021, eq. 1-2): inverse
  # squared distance to the cells with records within the radius; the
  # distance is geographic, or spatio-environmental with `env`
  v <- rep(NA_real_, terra::ncell(r))
  v[ucell] <- cell_val
  cv <- matrix(NA_real_, terra::ncell(r), ncol(cell_comp))
  cv[ucell, ] <- cell_comp
  # where each value comes from: 1 focal records, 2 records of the group,
  # 3 interpolated, 4 beyond `radius_km` (ignorance 1)
  src <- rep(NA_integer_, terra::ncell(r))
  src[ucell] <- 2L
  empty <- setdiff(seq_len(terra::ncell(r)), ucell)
  focal_cell <- if (is.null(species)) rep(FALSE, length(ucell)) else
    vapply(ucell, function(cc) any(sp[df$.cell == cc] == species),
           logical(1))
  E <- NULL
  if (!is.null(env)) {
    er <- as_grid(env)
    pe_all <- terra::vect(terra::xyFromCell(r, seq_len(terra::ncell(r))),
                          crs = terra::crs(r))
    if (!terra::same.crs(pe_all, er)) pe_all <- terra::project(pe_all, er)
    E <- as.matrix(terra::extract(er, pe_all, ID = FALSE))
    sdv <- apply(E, 2, stats::sd, na.rm = TRUE)
    sdv[!is.finite(sdv) | sdv == 0] <- 1
    E <- sweep(E, 2, sdv, "/")
    e_max <- sqrt(sum(apply(E, 2, function(z) diff(range(z, na.rm = TRUE)))^2))
    if (!is.finite(e_max) || e_max <= 0) e_max <- 1
  }
  if (length(empty)) {
    pc <- terra::vect(terra::xyFromCell(r, ucell), crs = terra::crs(r))
    pe <- terra::vect(terra::xyFromCell(r, empty), crs = terra::crs(r))
    Xc <- dist_space(pc)
    Xe <- dist_space(pe)
    k <- min(50, length(ucell))
    if (length(ucell) > k) {
      nn <- dbscan::kNN(Xc$X, k = k, query = Xe$X)
    } else {
      # few cells with records: all distances
      dd <- outer(rowSums(Xe$X^2), rowSums(Xc$X^2), "+") -
        2 * Xe$X %*% t(Xc$X)
      dd[] <- sqrt(pmax(dd, 0))
      nn <- list(dist = dd, id = matrix(seq_along(ucell), nrow(dd),
                                        length(ucell), byrow = TRUE))
    }
    d <- matrix(nn$dist, nrow = length(empty))
    if (Xc$lonlat) d[] <- 2 * 6371.0088 * asin(pmin(d / (2 * 6371.0088), 1))
    # cells at the radius itself count, in spite of rounding
    inside <- d <= radius_km * (1 + 1e-6)
    if (!is.null(E)) {
      # both distances rescaled to 0-1 by their largest value in the area,
      # combined as space^0.5 * environment^0.5
      ext <- as.vector(terra::ext(r))
      corners <- terra::vect(rbind(ext[c(1, 3)], ext[c(2, 4)]),
                             crs = terra::crs(r))
      cx <- dist_space(corners)
      s_max <- nn_km(cx$X[1, , drop = FALSE], cx$X[2, , drop = FALSE],
                     cx$lonlat)$dist
      ec <- E[ucell, , drop = FALSE]
      ee <- E[empty, , drop = FALSE]
      de <- matrix(NA_real_, nrow(d), ncol(d))
      for (j in seq_len(ncol(d))) {
        de[, j] <- sqrt(rowSums((ee - ec[nn$id[, j], , drop = FALSE])^2))
      }
      h <- sqrt(d / s_max) * sqrt(de / e_max)
      h[is.na(h)] <- Inf
    } else {
      h <- d
    }
    w <- inside / pmax(h, 1e-9)^2
    # cells with the focal species carry half of the weight
    if (any(focal_cell)) {
      f <- matrix(focal_cell[nn$id], nrow = length(empty))
      nf <- !f
      wf <- rowSums(w * f)
      wo <- rowSums(w * nf)
      both <- wf > 0 & wo > 0
      w[both, ] <- 0.5 * (w[both, ] * f[both, ]) / wf[both] +
        0.5 * (w[both, ] * nf[both, ]) / wo[both]
    }
    val <- matrix(cell_val[nn$id], nrow = length(empty))
    sw <- rowSums(w)
    v[empty] <- ifelse(sw > 0, rowSums(w * val) / sw, 1)
    # the components interpolated with the same weights
    for (k in seq_len(ncol(cell_comp))) {
      ck <- matrix(cell_comp[nn$id, k], nrow = length(empty))
      cv[empty, k] <- ifelse(sw > 0, rowSums(w * ck) / sw, NA_real_)
    }
    src[empty] <- ifelse(sw > 0, 3L, 4L)
  }
  if (any(focal_cell)) src[ucell[focal_cell]] <- 1L
  ign <- terra::rast(r)
  terra::values(ign) <- v
  if (terra::hasValues(r)) ign <- terra::mask(ign, r)    # e.g. land only
  names(ign) <- "ignorance"
  out <- ignorance_object(ign, suitability, threshold, suitability_threshold,
                          list(method = "records", components = names(comp),
                               n_records = nrow(df), radius_km = radius_km,
                               species = species, index = FALSE))
  out$records <- data.frame(cell = df$.cell, species = sp,
                            as.data.frame(comp), ignorance = ig_rec,
                            stringsAsFactors = FALSE)
  # component maps, the component that limits each cell and the source
  cr <- terra::rast(r, nlyrs = ncol(cv))
  terra::values(cr) <- cv
  names(cr) <- colnames(cell_comp)
  lim <- terra::rast(r)
  terra::values(lim) <- if (ncol(cv) > 1) {
    apply(cv, 1, function(z) if (all(is.na(z))) NA_integer_ else
      which.min(z))
  } else ifelse(is.na(cv[, 1]), NA_integer_, 1L)
  levels(lim) <- data.frame(id = seq_len(ncol(cv)),
                            limiting = colnames(cell_comp))
  names(lim) <- "limiting"
  so <- terra::rast(r)
  terra::values(so) <- src
  levels(so) <- data.frame(id = 1:4, source = c(
    "records of the species", "records of the group", "interpolated",
    "beyond radius"))
  names(so) <- "source"
  comps <- c(cr, lim, so)
  if (terra::hasValues(r)) comps <- terra::mask(comps, r)
  out$components <- comps
  out$settings$scale <- c(lo = rg[1], span = diff(rg))
  out$settings$reliability_source <- rel_source
  out
}

#' Recording effort as a covariate, to fit and then hold constant
#'
#' **In plain words.** Records pile up near roads, towns and research
#' stations, and a model fitted to them learns partly where people go.
#' Instead of throwing records away, you can tell the model how much
#' recording effort each place received: it then attributes the clustering
#' of records to effort, and the map you draw with effort set equal
#' everywhere shows where the species is rather than where people looked.
#' `effort_layers()` prepares the effort layer for fitting and the constant
#' layer for predicting; the model is fitted in your software.
#'
#' Model-based control of observer bias (Warton et al. 2013): recording
#' effort enters the model as a further predictor, so that the model
#' separates where the species is from where people recorded; for the map
#' of the species, the model is then predicted with effort set to the same
#' value everywhere. Unlike thinning or a biased background, no record is
#' discarded, which matters most for small samples. The method follows the
#' point-process view of presence-only models (Renner et al. 2015), of
#' which Maxent is a special case (Renner & Warton 2013), and was compared
#' with other corrections by Stolar & Nielsen (2015).
#'
#' preENM prepares the two layers; the model is fitted in any software:
#'
#' 1. Fit the model with the predictors and `effort` (the layer returned).
#' 2. Predict with the predictors and `effort_constant` in place of
#'    `effort` (same name in the model: rename it to `effort` before
#'    predicting).
#'
#' **Status, assumptions and limits.** An established method (Warton et
#' al. 2013); preENM aligns the effort raster to the predictors,
#' transforms it and chooses the constant. The correction assumes that
#' effort acts on the recording of the species and not on its occurrence,
#' that the model can represent its effect (e.g. additively on the link
#' scale, without interactions with the environment), and that effort is
#' not strongly correlated with the predictors: if it is, the model cannot
#' tell the two apart, and part of the environmental response is removed
#' with the bias. The correlations are reported, and a warning is given
#' above `max_cor` (0.7, a preENM default, not from the literature).
#' Predicting at the maximum effort (as in Warton et al. 2013) extrapolates
#' beyond most of the data where effort is rarely that high; a high
#' quantile is the more conservative choice.
#'
#' **What to vary.** `predict_at` (maximum, a high quantile), `transform`,
#' and compare the result with design-based corrections (thinning, a
#' target-group background) in [bias_sensitivity()].
#'
#' @param effort Recording effort: a [terra::SpatRaster] (or path) whose
#'   first layer is effort per cell in any unit, e.g. the records of a
#'   target group from [gbif_effort_rasters()], or an accessibility surface
#'   (higher = more effort).
#' @param env Predictor rasters: the grid the layers are aligned to.
#' @param transform `"log1p"` (default; effort counts are strongly skewed),
#'   `"none"` or `"rank"` (the empirical quantile of each cell, 0-1).
#' @param predict_at `"max"` or `"quantile"`: the value effort is held at
#'   for prediction.
#' @param q The quantile for `predict_at = "quantile"`.
#' @param fill Effort in cells of `env` where `effort` has no value
#'   (default 0: not recorded).
#' @param max_cor Correlation with a predictor above which a warning is
#'   given.
#' @param n_sample Number of cells sampled for the quantiles and
#'   correlations (values are read only at these cells).
#' @param seed Seed for the sample.
#' @return An object of class `effort_layers`: `layers` (a
#'   [terra::SpatRaster] with `effort`, to fit, and `effort_constant`, to
#'   predict), `value` (the constant, on the transformed scale),
#'   `correlation` (Pearson correlation of effort with each predictor) and
#'   `settings`.
#' @seealso [gbif_effort_rasters()], [coordinate_layers()],
#'   [bias_sensitivity()], [sample_background()]
#' @references Warton, D.I., Renner, I.W., Ramp, D. (2013) Model-based
#'   control of observer bias for the analysis of presence-only data in
#'   ecology. *PLoS ONE* 8, e79168. \doi{10.1371/journal.pone.0079168}
#'
#'   Stolar, J., Nielsen, S.E. (2015) Accounting for spatially biased
#'   sampling effort in presence-only species distribution modelling.
#'   *Diversity and Distributions* 21, 595-608. \doi{10.1111/ddi.12279}
#'
#'   Renner, I.W., Warton, D.I. (2013) Equivalence of MAXENT and Poisson
#'   point process models for species distribution modeling in ecology.
#'   *Biometrics* 69, 274-281. \doi{10.1111/j.1541-0420.2012.01824.x}
#'
#'   Renner, I.W., Elith, J., Baddeley, A., et al. (2015) Point process
#'   models for presence-only analysis. *Methods in Ecology and Evolution*
#'   6, 366-379. \doi{10.1111/2041-210X.12352}
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' # an effort surface: recording falls off from the west
#' eff <- terra::init(sim$env[[1]], "x")
#' eff <- max(terra::values(eff), na.rm = TRUE) - eff
#' el <- effort_layers(eff, sim$env, predict_at = "quantile", q = 0.95)
#' el
#' names(el$layers)
#' @export
effort_layers <- function(effort, env, transform = c("log1p", "none", "rank"),
                          predict_at = c("max", "quantile"), q = 0.95,
                          fill = 0, max_cor = 0.7, n_sample = 1e5,
                          seed = 1) {
  transform <- match.arg(transform)
  predict_at <- match.arg(predict_at)
  env <- as_grid(env)
  effort <- as_grid(effort)[[1]]
  r <- env[[1]]
  if (!terra::same.crs(effort, r)) effort <- terra::project(effort, r)
  coarser <- prod(terra::res(effort)) >= prod(terra::res(r))
  if (!terra::compareGeom(effort, r, stopOnError = FALSE)) {
    effort <- terra::resample(effort, r, method = if (coarser) "near" else
      "average")
  }
  effort <- terra::ifel(is.na(effort), fill, effort)
  effort <- terra::mask(effort, r)
  if (any(terra::minmax(effort)[1, ] < 0, na.rm = TRUE)) {
    stop("`effort` has negative values; give effort per cell (>= 0).",
         call. = FALSE)
  }
  smp <- with_seed(seed, sample_complete(c(effort, env), n_sample))
  e_raw <- smp[, 1]
  if (transform == "log1p") {
    effort <- log1p(effort)
    e_s <- log1p(e_raw)
  } else if (transform == "rank") {
    br <- unique(stats::quantile(e_raw, seq(0, 1, by = 0.001), names = FALSE))
    if (length(br) < 2) br <- c(br, br + 1)
    m <- cbind(br[-length(br)], br[-1],
               seq(0, 1, length.out = length(br))[-1])
    effort <- terra::classify(effort, m, include.lowest = TRUE)
    e_s <- stats::approx(br, seq(0, 1, length.out = length(br)), e_raw,
                         rule = 2, ties = "ordered")$y
  } else {
    e_s <- e_raw
  }
  value <- if (predict_at == "max") max(terra::minmax(effort)[2, ]) else
    stats::quantile(e_s, q, names = FALSE)
  const <- terra::mask(terra::init(r, value), r)
  out <- c(effort, const)
  names(out) <- c("effort", "effort_constant")
  cr <- vapply(seq_len(ncol(smp) - 1), function(j) {
    suppressWarnings(stats::cor(e_s, smp[, j + 1]))
  }, numeric(1))
  cor_tab <- data.frame(layer = colnames(smp)[-1], r = cr)
  high <- cor_tab$layer[abs(cor_tab$r) > max_cor & !is.na(cor_tab$r)]
  if (length(high)) {
    warning("Effort is correlated with ", paste(high, collapse = ", "),
            " (|r| > ", max_cor, "): the model cannot separate recording ",
            "from the environment there.", call. = FALSE)
  }
  structure(list(layers = out, value = value, correlation = cor_tab,
                 settings = list(transform = transform,
                                 predict_at = predict_at, q = q,
                                 fill = fill, max_cor = max_cor,
                                 share_zero = mean(e_raw == 0),
                                 n_sample = nrow(smp))),
            class = "effort_layers")
}

#' @export
print.effort_layers <- function(x, ...) {
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cr <- x$correlation
  hi <- cr[abs(cr$r) > s$max_cor & !is.na(cr$r), , drop = FALSE]
  cat("Recording effort as a covariate (transform ", s$transform,
      ")\n\nIN SHORT\n", sep = "")
  say(paste0("Fit the model with the predictors and the layer `effort`; ",
             "predict with `effort_constant` (renamed to `effort`), which ",
             "holds effort at ", if (s$predict_at == "max") "its maximum" else
               paste0("its ", 100 * s$q, "% quantile"), " (",
             signif(x$value, 3), ") everywhere."))
  if (nrow(hi)) {
    say(paste0("Effort is correlated with ", paste0(hi$layer, " (r = ",
               sprintf("%.2f", hi$r), ")", collapse = ", "), ": the model ",
               "cannot fully separate recording from the environment along ",
               "these predictors, and part of their effect may be removed ",
               "with the bias."))
  } else {
    say(paste0("Effort is not strongly correlated with any predictor ",
               "(largest |r| = ", sprintf("%.2f", max(abs(cr$r), na.rm = TRUE)),
               "), so the model can separate the two."))
  }
  if (s$share_zero > 0.5) {
    say(paste0(share_label(s$share_zero), " of the cells have no recorded ",
               "effort; consider a smoother effort surface (e.g. kernel ",
               "density of the target group)."))
  }
  if (s$predict_at == "max") {
    say(paste0("The maximum may lie far beyond most cells; a high ",
               "quantile is the more conservative constant."))
  }
  cat("\nCorrelation of effort with the predictors (", s$n_sample,
      " sampled cells):\n", sep = "")
  print(data.frame(layer = cr$layer, r = round(cr$r, 2)), row.names = FALSE)
  cat("\nMethod: Warton et al. (2013). The limit of |r| = ", s$max_cor,
      " is a preENM default, not from the literature.\n", sep = "")
  invisible(x)
}

#' Recording effort from accessibility: roads, paths, settlements, water
#'
#' Where no record of a target group is available (herbarium data,
#' national databases, historical records), recording effort can be
#' estimated from how accessible each place is. Following Monsarrat et al.
#' (2018), who mapped the accessibility of a region as the mean of the
#' proximities to settlements and fresh water and found it predicted where
#' historical records came from, `accessibility_effort()` turns the
#' distance of each cell to the nearest road (or path, track, railway),
#' settlement and water body into a proximity, `exp(-distance / scale_km)`
#' (1 on the source, 0.37 at `scale_km`), and combines the proximities by
#' their mean (or maximum).
#'
#' **Sources.** Each of `roads`, `settlements` and `water` can be lines,
#' points or polygons (`sf`, [terra::SpatVector] or a path, e.g. a
#' shapefile) or a raster whose cells above `source_min` are sources (e.g.
#' the built-up layer of [aggregate_ghs()]). Roads and paths are best taken
#' from OpenStreetMap: national extracts (e.g. from Geofabrik,
#' <https://download.geofabrik.de>) include tracks and mountain paths,
#' which matter for remote terrain. With `country` and no `roads` or
#' `settlements`, the main roads ("highways") and places of OpenStreetMap
#' are downloaded per country with `geodata::osm()` (needs the geodata
#' package and internet), and the files are logged in
#' `preENM_sources.csv`. Recording a century ago followed the roads,
#' rivers and settlements of that time: for historical records use
#' historical sources if available.
#'
#' **Use.** The result goes to [sample_background()] (`method = "effort"`)
#' or [effort_layers()] as the effort raster, and to [delimit_m()]
#' (`effort`) for the gap test.
#'
#' **Status, assumptions and limits.** Adapted from Monsarrat et al.
#' (2018); the exponential decay and `scale_km = 5` are preENM defaults,
#' not from the literature. Fernandez & Nakamura (2015) instead estimated
#' effort from presence-only records and accessibility with a fitted
#' model, which preENM does not do. Distances are straight lines, not
#' travel time: terrain, rivers and borders that slow access are ignored,
#' and OpenStreetMap is incomplete in places. Accessibility is often
#' correlated with the environment (valleys, lowlands, coasts); check this
#' with [effort_layers()] before using it as a covariate. Distances need
#' the whole grid, so use rasters cropped to the study area, not global
#' layers.
#'
#' **What to vary.** `scale_km` (e.g. 1, 5 and 20 km: how far recorders
#' walk from a road), `combine`, the sources, and compare backgrounds drawn
#' with it in [bias_sensitivity()].
#'
#' @param env Predictor rasters: the grid the result is computed on.
#' @param roads,settlements,water Sources of access (see Details); `NULL`
#'   to leave one out.
#' @param country With `roads` or `settlements` missing: country names or
#'   ISO3 codes whose OpenStreetMap roads and places are downloaded with
#'   `geodata::osm()`.
#' @param path Folder for downloads.
#' @param scale_km Distance (km) at which the proximity falls to 1/e; one
#'   value, or one per source in the order roads, settlements, water.
#' @param combine `"mean"` (Monsarrat et al. 2018) or `"max"` of the
#'   proximities.
#' @param source_min For raster sources: cells above this value are
#'   sources.
#' @param n_sample Number of cells sampled for the summary.
#' @param seed Seed for the sample.
#' @return An object of class `accessibility_effort`: `layer` (a
#'   [terra::SpatRaster] `accessibility`, 0-1), `components` (the proximity
#'   to each source), `summary` (per source: source cells, median distance
#'   in km over a sample of cells) and `settings`. It can be passed wherever
#'   an effort raster is expected.
#' @seealso [effort_layers()], [sample_background()], [aggregate_ghs()],
#'   [gbif_effort_rasters()]
#' @references Monsarrat, S., Boshoff, A.F., Kerley, G.I.H. (2019)
#'   Accessibility maps as a tool to predict sampling bias in historical
#'   biodiversity occurrence records. *Ecography* 42, 125-136.
#'   \doi{10.1111/ecog.03944}
#'
#'   Fernandez, D., Nakamura, M. (2015) Estimation of spatial sampling
#'   effort based on presence-only data and accessibility. *Ecological
#'   Modelling* 299, 147-155. \doi{10.1016/j.ecolmodel.2014.12.017}
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' road <- terra::vect("LINESTRING (15 50, 23 54)", crs = "EPSG:4326")
#' town <- terra::vect("POINT (18 52)", crs = "EPSG:4326")
#' acc <- accessibility_effort(terra::aggregate(sim$env, 4), roads = road,
#'                             settlements = town, scale_km = 20)
#' acc
#' \donttest{
#' # OpenStreetMap main roads and places of a country (internet)
#' # acc <- accessibility_effort(env, country = "POL", path = "data")
#' }
#' @export
accessibility_effort <- function(env, roads = NULL, settlements = NULL,
                                 water = NULL, country = NULL,
                                 path = tempdir(), scale_km = 5,
                                 combine = c("mean", "max"), source_min = 0,
                                 n_sample = 1e4, seed = 1) {
  combine <- match.arg(combine)
  r <- as_grid(env)[[1]]
  if (!is.null(country) && (is.null(roads) || is.null(settlements))) {
    if (!requireNamespace("geodata", quietly = TRUE)) {
      stop("Install the geodata package: install.packages(\"geodata\")",
           call. = FALSE)
    }
    osm_get <- function(var) {
      v <- lapply(country, function(cn) geodata::osm(cn, var, path))
      v <- Filter(Negate(is.null), v)
      if (!length(v)) {
        stop("No OpenStreetMap ", var, " could be downloaded for ",
             paste(country, collapse = ", "), ".", call. = FALSE)
      }
      f <- list.files(path, pattern = paste0("_", var, "\\.gpkg$"),
                      recursive = TRUE, full.names = TRUE)
      log_source(f, "OpenStreetMap via geodata::osm()", format(Sys.Date()),
                 "https://geodata.ucdavis.edu",
                 paste(var, "for", paste(country, collapse = ", ")))
      do.call(rbind, v)
    }
    if (is.null(roads)) roads <- osm_get("highways")
    if (is.null(settlements)) settlements <- osm_get("places")
  }
  srcs <- Filter(Negate(is.null), list(roads = roads,
                                       settlements = settlements,
                                       water = water))
  if (!length(srcs)) {
    stop("Give `roads`, `settlements` or `water` (or `country`).",
         call. = FALSE)
  }
  sc <- rep_len(scale_km, 3)
  names(sc) <- c("roads", "settlements", "water")
  if (any(!(sc > 0))) stop("`scale_km` must be positive.", call. = FALSE)
  dists <- lapply(names(srcs), function(nm) {
    g <- access_sources(srcs[[nm]], r, source_min)
    n_src <- sum(!is.na(terra::values(g, mat = FALSE)))
    if (!n_src) {
      warning("No ", nm, " within the grid: its proximity is 0 everywhere.",
              call. = FALSE)
      return(list(d = terra::mask(terra::init(r, Inf), r), n = 0))
    }
    d <- on_grid(terra::distance(in_metres(g)) / 1000, r)
    list(d = terra::mask(d, r), n = n_src)
  })
  names(dists) <- names(srcs)
  comp <- terra::rast(lapply(names(srcs), function(nm) {
    exp(-dists[[nm]]$d / sc[[nm]])
  }))
  names(comp) <- names(srcs)
  acc <- if (combine == "mean") terra::mean(comp) else max(comp)
  names(acc) <- "accessibility"
  smp <- with_seed(seed, sample_complete(terra::rast(lapply(dists,
                                                             `[[`, "d")),
                                         n_sample))
  summ <- data.frame(source = names(srcs),
                     source_cells = vapply(dists, `[[`, numeric(1), "n"),
                     scale_km = unname(sc[names(srcs)]),
                     median_km = apply(smp, 2, stats::median),
                     share_within_scale = vapply(seq_along(srcs), function(j) {
                       mean(smp[, j] <= sc[[names(srcs)[j]]])
                     }, numeric(1)))
  rownames(summ) <- NULL
  structure(list(layer = acc, components = comp, summary = summ,
                 settings = list(combine = combine, source_min = source_min,
                                 country = country, n_sample = nrow(smp))),
            class = "accessibility_effort")
}

# Cells of the grid `r` that hold a source of a raster in another projection,
# 1, else NA (internal): those with the centre of a source cell in them, and
# those whose own centre lies in a source cell (a coarse raster). GDAL's "max"
# reads a rectangle between two corners of a cell that is slanted in the
# projection of the raster, so it takes values from beside the cell or misses
# some in it. Only the part of the raster under the grid is read, by blocks.
project_sources <- function(x, r, source_min) {
  hit <- which(terra::values(terra::project(x, r, method = "near"),
                             mat = FALSE) > source_min)
  # the grid on the map of the raster
  e <- as.vector(terra::ext(r))
  p <- terra::project(as.matrix(expand.grid(
    x = seq(e[1], e[2], length.out = 101),
    y = seq(e[3], e[4], length.out = 101))),
    from = terra::crs(r), to = terra::crs(x))
  p <- p[is.finite(p[, 1]) & is.finite(p[, 2]), , drop = FALSE]
  span <- function(v, size) range(v) + c(-1, 1) * (diff(range(v)) / 50 + size)
  bx <- span(p[, 1], terra::xres(x))
  by <- span(p[, 2], terra::yres(x))
  cols <- which(abs(terra::xFromCol(x, seq_len(terra::ncol(x))) -
                      mean(bx)) <= diff(bx) / 2)
  rows <- which(abs(terra::yFromRow(x, seq_len(terra::nrow(x))) -
                      mean(by)) <= diff(by) / 2)
  if (length(cols) && length(rows)) {
    nc <- length(cols)
    step <- max(1, floor(4e6 / nc))
    terra::readStart(x)
    on.exit(terra::readStop(x))
    for (r0 in seq(rows[1], rows[length(rows)], by = step)) {
      v <- terra::readValues(x, r0, min(step, rows[length(rows)] - r0 + 1),
                             cols[1], nc)
      w <- which(v > source_min)
      if (!length(w)) next
      xy <- cbind(terra::xFromCol(x, cols[1] + (w - 1) %% nc),
                  terra::yFromRow(x, r0 + (w - 1) %/% nc))
      xy <- terra::project(xy, from = terra::crs(x), to = terra::crs(r))
      hit <- unique(c(hit, stats::na.omit(terra::cellFromXY(r, xy))))
    }
  }
  v <- rep(NA_real_, terra::ncell(r))
  v[hit] <- 1
  terra::setValues(terra::rast(r[[1]]), v)
}

# Cells of the grid holding a source of access, 1, else NA (internal)
access_sources <- function(x, r, source_min) {
  if (is.character(x) && length(x) == 1 &&
      grepl("\\.(tif|tiff|grd|nc|asc|img|vrt)$", tolower(x))) {
    x <- terra::rast(x)
  }
  if (inherits(x, "SpatRaster")) {
    x <- x[[1]]
    if (!terra::same.crs(x, r)) return(project_sources(x, r, source_min))
    if (!terra::compareGeom(x, r, stopOnError = FALSE)) {
      fine <- prod(terra::res(x)) < prod(terra::res(r))
      x <- terra::resample(x, r, method = if (fine) "max" else "near")
    }
    return(terra::ifel(x > source_min, 1, NA))
  }
  if (is.character(x)) x <- terra::vect(x)
  if (inherits(x, "sf") || inherits(x, "sfc")) x <- terra::vect(x)
  if (!inherits(x, "SpatVector")) {
    stop("Sources must be sf, SpatVector, a file path or a SpatRaster.",
         call. = FALSE)
  }
  if (!terra::same.crs(x, r)) x <- terra::project(x, r)
  terra::rasterize(x, r, field = 1, touches = TRUE, background = NA)
}

#' @export
print.accessibility_effort <- function(x, ...) {
  s <- x$summary
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Recording effort from accessibility (", x$settings$combine,
      " of the proximities)\n\nIN SHORT\n", sep = "")
  say(paste0("Accessibility from ", paste(s$source, collapse = ", "),
             ": 1 on a source, falling to 0.37 at ",
             paste0(s$scale_km, " km (", s$source, ")", collapse = ", "),
             "."))
  for (i in seq_len(nrow(s))) {
    say(paste0(s$source[i], ": median distance ", round(s$median_km[i], 1),
               " km; ", share_label(s$share_within_scale[i]),
               " of the cells within ", s$scale_km[i], " km."))
  }
  if (any(s$source_cells == 0)) {
    say(paste0("No source inside the grid for ",
               paste(s$source[s$source_cells == 0], collapse = ", "),
               ": check the extent and CRS."))
  }
  cat("\nUse `x$layer` (or `x` itself) as the effort raster in",
      "sample_background(),\neffort_layers() and delimit_m(). Distances",
      "are straight lines, not travel time;\nthe decay and its scale are",
      "preENM defaults, not from the literature.\n")
  invisible(x)
}
