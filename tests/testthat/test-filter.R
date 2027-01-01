offline <- c("country_mismatch", "coordinatecleaner", "locality_is_country")
# scenario tests below use few points with round coordinates: switch off the
# decimals rule and the cluster rule (tested on their own)
scen <- c(offline, "coarse_decimals", "small_isolated_cluster")

run_fake <- function(settings, ...) {
  x <- make_fake_gbif()
  L <- make_fake_layers()
  filter_occurrences(
    x, settings,
    filter_layers(range = L$range, land = L$land, climate = L$climate,
                  built = L$built),
    exclude_ids = "13", keep_ids = "19", verbose = FALSE, ...)
}

test_that("settings: presets, overrides, test selection", {
  s <- filter_settings("strict")
  l <- filter_settings("lenient")
  expect_s3_class(s, "filter_settings")
  expect_lt(s$max_coord_unc_m, l$max_coord_unc_m)
  expect_true("small_isolated_cluster" %in% s$tests)
  expect_false("small_isolated_cluster" %in% l$tests)
  expect_true(is.na(s$climate_limit))              # species-specific: off
  s2 <- filter_settings("strict", max_coord_unc_m = 500,
                        drop_tests = "duplicate")
  expect_equal(s2$max_coord_unc_m, 500)
  expect_false("duplicate" %in% s2$tests)
  s3 <- filter_settings("lenient", add_tests = "small_isolated_cluster")
  expect_equal(s3$tests, filter_tests()[filter_tests() %in% s3$tests])
  expect_error(filter_settings(max_unc = 5), "Unknown setting")
  expect_error(filter_settings(drop_tests = "nope"), "Unknown test")
  expect_output(print(s), "preset: strict")
  # accented words in the (ASCII-escaped) patterns still match
  expect_true(all(grepl(s$garden_regex, c("Jard\u00edn bot\u00e1nico",
                                          "ogr\u00f3d", "Tr\u00e4dg\u00e5rd"),
                        ignore.case = TRUE)))
  expect_false(grepl(s$garden_regex, "rocky slope above the lake"))
})

test_that("every rule removes its record, with the first reason kept", {
  st <- filter_settings("strict", climate_limit = 22, min_year = 1900,
                        drop_tests = offline)
  res <- run_fake(st)
  fate <- record_fate(res, as.character(1:19))
  expected <- c("invalid_coordinates", "duplicate", "grid_cell_centre",
                "gbif_issue", "basis_of_record", "establishment_means",
                "coord_uncertainty", "coarse_decimals", "garden_text",
                "settlement_text", "KEPT", "too_old", "manual_exclude",
                "KEPT", "outside_range", "at_sea", "built_up",
                "climate_limit", "KEPT")
  expect_equal(fate$fate[order(as.integer(fate$id))], expected)
  # the gridded atlas dataset is recognised as a lattice
  atlas <- res$data$datasetKey == "ds-atlas"
  expect_true(all(res$data$reason[atlas] == "lattice_dataset"))
  expect_true(res$datasets$lattice[res$datasets$dataset == "ds-atlas"])
  expect_equal(nrow(kept(res)), 60 + 3)       # good records + 11, 14, 19
  expect_equal(nrow(kept(res)) + nrow(removed(res)), nrow(res$data))
  expect_output(print(res), "kept")
})

test_that("the original duplicate is kept, its copy removed", {
  res <- run_fake(filter_settings("strict", drop_tests = offline))
  d <- res$data
  first <- d$gbifID == "1001"
  expect_true(is.na(d$reason[first]))
  expect_equal(d$reason[d$gbifID == "2"], "duplicate")
})

test_that("keep_ids override any test and keep the old reason", {
  st <- filter_settings("strict", max_coord_unc_m = 10, drop_tests = offline)
  res <- run_fake(st)
  r19 <- res$data[res$data$gbifID == "19", ]
  expect_true(is.na(r19$reason))
  expect_equal(r19$reason_overridden, "coord_uncertainty")
})

test_that("tests without their data are skipped, not silently passed", {
  x <- make_fake_gbif()
  res <- filter_occurrences(x, filter_settings("strict", drop_tests = offline),
                            verbose = FALSE)
  sk <- res$log$test[res$log$status == "skipped"]
  expect_true(all(c("outside_range", "at_sea", "built_up", "climate_limit")
                  %in% sk))
  y <- x[c("decimalLongitude", "decimalLatitude")]
  res2 <- filter_occurrences(y, filter_settings(drop_tests = offline),
                             verbose = FALSE)
  sk2 <- res2$log$test[res2$log$status == "skipped"]
  expect_true(all(c("gbif_issue", "coord_uncertainty", "lattice_dataset")
                  %in% sk2))
})

test_that("custom column names and numeric coordinates work", {
  d <- data.frame(x = c(14.123456, 14.123456, 14.5), y = c(47.1, 47.1, 47.2),
                  unc = c(10, 10, 5000))
  res <- filter_occurrences(d, filter_settings(drop_tests = scen),
                            cols = c(lon = "x", lat = "y", uncertainty = "unc"),
                            verbose = FALSE)
  expect_equal(res$data$reason, c(NA, "duplicate", "coord_uncertainty"))
  expect_equal(res$data$lon_decimals, c(6L, 6L, 1L))
  expect_error(filter_occurrences(d["unc"], verbose = FALSE), "Longitude")
  expect_error(filter_occurrences(d, cols = c(longitude = "x"),
                                  verbose = FALSE), "Unknown column role")
})

test_that("lenient and strict differ as documented", {
  d <- data.frame(decimalLongitude = c(14.11111, 14.22222),
                  decimalLatitude = c(47.11111, 47.22222),
                  coordinateUncertaintyInMeters = c(1500, 30))
  s <- filter_occurrences(d, filter_settings("strict", drop_tests = scen),
                          verbose = FALSE)
  l <- filter_occurrences(d, filter_settings("lenient", drop_tests = scen),
                          verbose = FALSE)
  expect_equal(s$data$reason[1], "coord_uncertainty")
  expect_true(is.na(l$data$reason[1]))
})

test_that("grid block and stacked datasets are recognised", {
  n <- 120
  d <- data.frame(
    datasetKey = rep(c("block", "stack"), c(25, n)),
    decimalLongitude = sprintf("%.5f", c(runif(25, 14, 15),
                                         rep(c(14.11111, 14.22222), n / 2))),
    decimalLatitude = sprintf("%.5f", c(runif(25, 47, 48),
                                        rep(c(47.11111, 47.22222), n / 2))),
    coordinateUncertaintyInMeters = c(rep("1800", 25), rep(NA, n)),
    gbifID = as.character(seq_len(25 + n)))
  st <- filter_settings("lenient", dedup_digits = NA, drop_tests = scen)
  res <- filter_occurrences(d, st, verbose = FALSE)
  expect_true(all(res$data$reason[1:25] == "grid_uncertainty_block"))
  expect_true(all(res$data$reason[26:(25 + n)] == "stacked_dataset"))
})

test_that("isolation tests: small clusters and climate outliers", {
  set.seed(3)
  d <- data.frame(decimalLongitude = c(runif(30, 14, 14.5), 20, 20.01),
                  decimalLatitude = c(runif(30, 47, 47.5), 50, 50.01))
  st <- filter_settings("strict", drop_tests = c(offline, "coarse_decimals"))
  res <- filter_occurrences(d, st, verbose = FALSE)
  expect_equal(res$data$reason[31:32], rep("small_isolated_cluster", 2))
  expect_true(all(is.na(res$data$reason[1:30])))
  # protected when inside the range polygon
  rng <- terra::vect("POLYGON ((19 49, 21 49, 21 51, 19 51, 19 49))",
                     crs = "EPSG:4326")
  res2 <- filter_occurrences(d, st, filter_layers(range = rng), verbose = FALSE)
  expect_true(is.na(res2$data$reason[31]))
  # warm and isolated
  clim <- terra::rast(xmin = 13, xmax = 21, ymin = 46, ymax = 51, res = 0.05,
                      vals = 10, crs = "EPSG:4326")
  clim[terra::cellFromXY(clim, cbind(c(20, 20.01), c(50, 50.01)))] <- 20
  st3 <- filter_settings("strict", isolation_climate = 14, min_support = 5,
                         drop_tests = scen)
  res3 <- filter_occurrences(d, st3, filter_layers(climate = clim),
                             verbose = FALSE)
  expect_equal(res3$data$reason[31:32], rep("isolated_climate_outlier", 2))
})

test_that("soft climate limit keeps records with a cold refuge nearby", {
  clim <- terra::rast(xmin = 13, xmax = 16, ymin = 46, ymax = 48, res = 0.01,
                      vals = 20, crs = "EPSG:4326")
  clim[terra::cellFromXY(clim, cbind(14.05, 47))] <- 5     # cold peak
  d <- data.frame(decimalLongitude = c(14, 15.5), decimalLatitude = c(47, 47))
  st <- filter_settings("strict", climate_soft_limit = 16, refuge_limit = 11,
                        refuge_radius_km = 10, drop_tests = scen)
  res <- filter_occurrences(d, st, filter_layers(climate = clim),
                            verbose = FALSE)
  expect_equal(res$data$reason, c(NA, "climate_soft_limit"))
  expect_equal(res$data$climate_near, c(5, 20))
  # direction "below": too cold is bad, a warm refuge saves the record
  st2 <- filter_settings("strict", climate_direction = "below",
                         climate_limit = 0, drop_tests = scen)
  clim2 <- terra::init(clim, -5)
  res2 <- filter_occurrences(d, st2, filter_layers(climate = clim2),
                             verbose = FALSE)
  expect_equal(res2$data$reason, rep("climate_limit", 2))
})

test_that("water raster fallback flags records on water", {
  w <- terra::rast(xmin = 13, xmax = 16, ymin = 46, ymax = 48, res = 0.01,
                   vals = 0, crs = "EPSG:4326")
  w[terra::cellFromXY(w, cbind(15, 47))] <- 1      # open water
  w[terra::cellFromXY(w, cbind(14, 47))] <- 1
  w[terra::cellFromXY(w, cbind(14.01, 47))] <- 0.5  # lake shore nearby
  d <- data.frame(decimalLongitude = c(15, 14, 14.5),
                  decimalLatitude = c(47, 47, 47),
                  coordinateUncertaintyInMeters = c(10, 2000, 10))
  # lenient: uncertainty up to 2000 m, so the 2000 m record reaches the test;
  # its larger uncertainty widens the window to 3x3 cells, which reach land
  res <- filter_occurrences(d, filter_settings("lenient", drop_tests = scen),
                            filter_layers(water = w), verbose = FALSE)
  expect_equal(res$data$reason, c("on_water", NA, NA))
  expect_equal(res$data$land_near_pct, c(0, 100, 100))
})

test_that("GHS and cropland layers", {
  r <- terra::rast(xmin = 13, xmax = 16, ymin = 46, ymax = 48, res = 0.01,
                   vals = 0, crs = "EPSG:4326")
  gmean <- r
  gmax <- r
  crop <- r
  gmean[terra::cellFromXY(r, cbind(14, 47))] <- 300   # 3 % built
  gmax[terra::cellFromXY(r, cbind(14.5, 47))] <- 5000
  crop[terra::cellFromXY(r, cbind(15, 47))] <- 0.9
  d <- data.frame(decimalLongitude = c(14, 14.5, 15, 15.5), decimalLatitude = 47)
  res <- filter_occurrences(d, filter_settings("strict", drop_tests = scen),
                            filter_layers(ghs_mean = gmean, ghs_max = gmax,
                                          cropland = crop), verbose = FALSE)
  expect_equal(res$data$reason, c("ghs_dense", "ghs_building_nearby",
                                  "cropland", NA))
  expect_equal(res$data$ghs_mean_pct[1], 3)
})

test_that("distance to land and projection choice", {
  land <- terra::vect("POLYGON ((13.3 46, 18 46, 18 49, 13.3 49, 13.3 46))",
                      crs = "EPSG:4326")
  d <- distance_to_land(c(13.1, 14, 11), c(47.5, 47.5, 47.5), land)
  expect_equal(d[1], 0.2 * 111.32 * cos(47.5 * pi / 180) * 1000,
               tolerance = 0.01)
  expect_equal(d[2], 0)
  expect_equal(d[3], Inf)
  circ <- terra::vect("POLYGON ((-179 60, 179 60, 179 80, -179 80, -179 60))",
                      crs = "EPSG:4326")
  expect_match(buffer_crs(c(-170, 170), c(65, 70), circ, "auto"),
               "lat_0=90")
  small <- terra::vect("POLYGON ((10 45, 12 45, 12 47, 10 47, 10 45))",
                       crs = "EPSG:4326")
  expect_match(buffer_crs(c(10, 12), c(45, 47), small, "auto"), "lat_0=46")
})

test_that("reports, sensitivity, fate and files", {
  res <- run_fake(filter_settings("strict", climate_limit = 22,
                                  drop_tests = offline))
  rep <- filter_report(res)
  expect_equal(sum(rep$n), nrow(res$data))
  expect_equal(rep$outcome[1], "KEPT")
  byc <- filter_report(res, by = "countryCode")
  expect_true("KEPT" %in% names(byc))
  # the largest group first, with its records and the share kept
  expect_equal(names(byc)[1:4], c("countryCode", "records", "distinct",
                                  "share_kept"))
  expect_equal(sum(byc$records), nrow(res$data))
  expect_false(is.unsorted(-byc$records))
  expect_equal(byc$distinct, byc$records - byc$duplicate)
  expect_equal(byc$share_kept, round(byc$KEPT / byc$distinct, 3))
  # numeric coordinates, ready for maps
  k <- kept(res)
  expect_equal(k$lon, as.numeric(k$decimalLongitude))
  expect_equal(k$lat, as.numeric(k$decimalLatitude))
  sens <- filter_sensitivity(res, "climate", c(15, 30))
  expect_equal(sens$removed, c(1, 0))     # the 25 degree record only
  expect_error(filter_sensitivity(res, "nope", 1), "not found")
  td <- tempfile()
  paths <- write_filter_results(res, td, "dryas")
  expect_true(all(file.exists(paths)))
  expect_equal(nrow(utils::read.csv(paths[["kept"]])), nrow(kept(res)))
  expect_message(record_fate(res, c("1", "999")), "Not found")
  expect_error(kept(data.frame()), "filter_occurrences")
})

test_that("CoordinateCleaner tests (when installed)", {
  skip_if_not_installed("CoordinateCleaner")
  skip_if_not_installed("countrycode")
  skip_if_not_installed("rnaturalearthdata")
  skip_on_cran()
  st <- filter_settings("strict", cc_tests = c("zeros", "equal", "gbif"))
  x <- make_fake_gbif()
  extra <- x[1, ]
  extra$gbifID <- "77"
  extra$decimalLongitude <- "15.00000"
  extra$decimalLatitude <- "15.00000"
  extra$countryCode <- NA
  res <- filter_occurrences(rbind(x, extra), st, keep_ids = "19",
                            verbose = FALSE)
  f <- record_fate(res, c("11", "14", "19", "77"))
  expect_equal(f$fate[f$id == "14"], "country_mismatch")    # stated IT
  expect_equal(f$fate[f$id == "11"], "locality_is_country")
  expect_equal(f$fate[f$id == "77"], "coordinatecleaner")   # lon == lat
  expect_equal(f$reason_overridden[f$id == "19"], "country_mismatch")
})

test_that("locality names in other languages are recognised", {
  skip_if_not_installed("countrycode")
  nm <- country_names()
  expect_true(all(normalise_text(c("Osterreich", "Norway", "Polska")) %in%
                    nm))
  expect_false("rocky slope" %in% nm)
})

test_that("name tests come first in filter_tests()", {
  ft <- filter_tests()
  expect_equal(ft[1:4], c("name_unmatched", "name_synonym_conflict",
                          "rank_conflict", "duplicate"))
})

test_that("name tests remove the right records and are reported", {
  occ <- data.frame(
    gbifID = as.character(1:9),
    decimalLongitude = c("10.1234", "10.2234", "10.3234", "10.4234",
                         "10.5234", "10.6234", "10.7234", "10.8234",
                         "10.9234"),
    decimalLatitude = "46.1234",
    scientificName = c("Aus bus", "Aus dus", "Aus buss", "Aus sp.",
                       "Aus bus subsp. eus", "Zus bus", "Aus cus",
                       "Aus bus subsp. fus", "Aus bus x cus"))
  m <- match_names(occ, backbone = name_backbone(), verbose = FALSE)
  st <- filter_settings(cc_tests = "zeros", target_taxon = "Aus bus",
                        infraspecific_exclude = "Aus bus subsp. fus",
                        drop_tests = "small_isolated_cluster")
  r <- filter_occurrences(m, st, verbose = FALSE)
  fate <- record_fate(r, as.character(1:9))
  expect_equal(fate$fate, c("KEPT", "KEPT", "KEPT", "rank_conflict", "KEPT",
                            "name_unmatched", "name_synonym_conflict",
                            "infraspecific_excluded", "hybrid_name"))
  expect_true(all(c("name_accepted", "name_match_type") %in% names(fate)))
  rep <- filter_report(r)
  # reported in the order of the tests
  expect_equal(rep$outcome, c("KEPT", "name_unmatched", "hybrid_name",
                              "name_synonym_conflict", "rank_conflict",
                              "infraspecific_excluded"))
  expect_equal(rep$n, c(4, 1, 1, 1, 1, 1))
  # in scope: only the listed infraspecific taxa
  st2 <- filter_settings(cc_tests = "zeros", target_taxon = "Aus bus",
                         infraspecific_include = "Aus bus subsp. fus",
                         hybrids_in_scope = TRUE, accept_fuzzy = FALSE,
                         drop_tests = "small_isolated_cluster")
  f2 <- record_fate(filter_occurrences(m, st2, verbose = FALSE),
                    as.character(1:9))$fate
  expect_equal(f2[c(3, 5, 8)], c("fuzzy_name", "infraspecific_excluded",
                                 "KEPT"))
  # a coarser target rank keeps genus-only records
  st3 <- filter_settings(cc_tests = "zeros", target_rank = "genus",
                         drop_tests = "small_isolated_cluster")
  expect_equal(record_fate(filter_occurrences(m, st3, verbose = FALSE),
                           "4")$fate, "KEPT")
})

test_that("name tests are skipped without match_names() columns", {
  occ <- data.frame(decimalLongitude = c(10.1234, 11.1234),
                    decimalLatitude = c(46.1234, 47.1234))
  r <- filter_occurrences(occ, filter_settings(cc_tests = "zeros",
                                               target_taxon = "Aus bus"),
                          verbose = FALSE)
  sk <- r$log[r$log$status == "skipped", ]
  expect_true(all(c("name_unmatched", "name_synonym_conflict",
                    "rank_conflict") %in% sk$test))
  expect_match(sk$note[sk$test == "name_unmatched"], "match_names")
})

test_that("data_type survives filtering; per-type settings hit the right records", {
  gb <- data.frame(lon = c(10.12, 10.52, 11.2), lat = c(46.1, 46.52, 46.9),
                   gbifID = c("g1", "g2", "g3"))       # 2 decimals: coarse
  sv <- data.frame(lon = c(10.12, 10.5234, 10.6234, 10.7234),
                   lat = c(46.1, 46.5234, 46.6234, 46.7234),
                   present = c(1, 0, 1, 0), gbifID = c("s1", "s2", "s3", "s4"))
  m <- suppressMessages(merge_occurrences(
    GBIF = gb, survey = sv, data_type = c(survey = "presence_absence")))
  st <- list(presence_only = filter_settings(cc_tests = "zeros",
                                             drop_tests = "small_isolated_cluster"),
             presence_absence = filter_settings(
               cc_tests = "zeros", drop_tests = c("coarse_decimals",
                                                  "small_isolated_cluster")))
  r <- filter_occurrences(m, st, verbose = FALSE)
  expect_s3_class(r, "occ_filter")
  expect_equal(nrow(r$data), 7)
  expect_equal(r$data$gbifID, m$gbifID)                 # original order
  expect_equal(r$data$data_type, m$data_type)
  f <- record_fate(r, c("g1", "s1", "s2"))
  # the coarse-decimal test removes GBIF records, not the survey site
  # with the same coarse coordinates
  expect_equal(f$fate, c("coarse_decimals", "KEPT", "KEPT"))
  expect_equal(f$data_type, c("presence_only", "presence_absence",
                              "presence_absence"))
  expect_equal(f$response, c(1, 1, 0))
  rep <- filter_report(r)
  expect_true(all(c("presence_only", "presence_absence") %in% names(rep)))
  expect_equal(rep$presence_only[rep$outcome == "coarse_decimals"], 3)
  expect_equal(rep$presence_absence[rep$outcome == "KEPT"], 4)
  expect_equal(unique(r$log$data_type), c("presence_only",
                                          "presence_absence"))
  expect_output(print(r), "By data type")
  expect_true(all(kept(r)$data_type == "presence_absence"))
  # one settings object: data_type still carried through
  r1 <- filter_occurrences(m, filter_settings(cc_tests = "zeros"),
                           verbose = FALSE)
  expect_equal(r1$data$data_type, m$data_type)
  # a default for types not named
  r2 <- filter_occurrences(m, list(default = filter_settings(
    cc_tests = "zeros", drop_tests = "coarse_decimals")), verbose = FALSE)
  expect_equal(sum(r2$data$reason %in% "coarse_decimals"), 0)
  expect_error(filter_occurrences(gb, st, verbose = FALSE), "data_type")
})

test_that("absences are exempt from the presence-plausibility tests", {
  # an isolated absence must not be removed as a small cluster, and a
  # presence and an absence at one place are not duplicates
  sv <- data.frame(lon = c(10.1234, 10.1334, 10.1434, 20.1234, 10.1234),
                   lat = c(46.1234, 46.1334, 46.1434, 50.1234, 46.1234),
                   present = c(1, 1, 1, 0, 0), gbifID = paste0("s", 1:5))
  m <- suppressMessages(merge_occurrences(
    survey = sv, data_type = "presence_absence"))
  r <- filter_occurrences(m, filter_settings(cc_tests = "zeros",
                                             min_cluster_n = 3),
                          verbose = FALSE)
  expect_equal(record_fate(r, paste0("s", 1:5))$fate, rep("KEPT", 5))
})

test_that("a decimal comma in the coordinates is read as a point", {
  skip_on_cran()
  x <- make_fake_gbif()
  y <- x
  for (k in c("decimalLongitude", "decimalLatitude")) {
    y[[k]] <- sub(".", ",", y[[k]], fixed = TRUE)
  }
  a <- filter_occurrences(x, verbose = FALSE)
  b <- filter_occurrences(y, verbose = FALSE)
  expect_identical(b$data$reason, a$data$reason)
  expect_identical(b$data$lon_decimals, a$data$lon_decimals)
})

test_that("the unit of a layer does not depend on the records", {
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 10, xmax = 11, ymin = 47,
                   ymax = 48, crs = "EPSG:4326")
  pct <- terra::setValues(r, c(rep(0.6, 50), rep(40, 50)))
  frac <- pct / 100
  v <- c(0.6, 0.6)                       # both records at 0.6 percent
  quiet <- function(...) NULL
  expect_equal(as_percent(v, "built", quiet, pct), v)
  expect_equal(as_percent(v / 100, "built", quiet, frac), v)
  # a layer with at most 1% everywhere needs the unit stated
  low <- terra::setValues(r, 0.6)
  expect_equal(as_percent(v, "built", quiet, low), v * 100)
  expect_equal(as_percent(v, "built", quiet, low, "percent"), v)
  expect_equal(filter_settings(layer_units = "percent")$layer_units,
               "percent")
  expect_error(filter_settings(layer_units = "permille"))
  # range not stored in the file: found in the cells
  f <- tempfile(fileext = ".tif")
  terra::writeRaster(pct, f)
  unlink(paste0(f, ".aux.xml"))
  expect_equal(percent_factor(v, terra::rast(f)), 1)
})

test_that("records near little built-up land or water keep their values", {
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 10, xmax = 11, ymin = 47,
                   ymax = 48, crs = "EPSG:4326")
  low <- terra::setValues(r, c(rep(0.9, 50), rep(95, 50)))
  d <- data.frame(decimalLongitude = c("10.12345", "10.54321"),
                  decimalLatitude = c("47.81234", "47.91234"),
                  species = "Aus bus", year = 2001)
  res <- suppressWarnings(filter_occurrences(
    d, filter_settings(cc_tests = "zeros"), verbose = FALSE,
    layers = filter_layers(built = low, water = low)))
  expect_equal(res$data$built_pct, c(0.9, 0.9))
  expect_false(any(res$data$reason %in% c("built_up", "at_sea", "on_water")))
  expect_equal(res$data$water_near_max[2], 0.9)
})

test_that("merged records keep their coordinates, also beside GBIF's columns", {
  gbif <- data.frame(gbifID = 1:4, species = "Aus bus", datasetKey = "k1",
                     decimalLongitude = c("10.12000", "10.23456", "10.5", "0"),
                     decimalLatitude = c("46.12000", "46.23456", "46.5", "95"),
                     year = "2000")
  own <- data.frame(species = "Aus bus", lon = 11 + 1:4 / 7, lat = 47 + 1:4 / 7)
  plots <- data.frame(species = "Aus bus", lon = 12 + 1:4 / 7,
                      lat = 47 + 1:4 / 7, present = c(1, 0, 1, 0))
  occ <- suppressMessages(merge_occurrences(
    GBIF = gbif, own = own, survey = plots,
    data_type = c(survey = "presence_absence")))
  st <- filter_settings("strict", min_coord_decimals = 4,
                        drop_tests = "small_isolated_cluster")
  r <- suppressMessages(filter_occurrences(occ, st, verbose = FALSE))
  # only GBIF's record with one decimal goes; its impossible one was dropped
  # when merging, and the trailing zeros of 10.12000 count as decimals
  expect_equal(which(!is.na(r$data$reason)), 3)
  expect_equal(r$data$reason[3], "coarse_decimals")
  expect_equal(unname(r$columns[c("lon", "lat")]), c("lon", "lat"))
  # each data type on its own: the same records, read from the same columns
  r2 <- suppressMessages(filter_occurrences(
    occ, list(presence_only = st, presence_absence = st), verbose = FALSE))
  expect_equal(r2$data$reason, r$data$reason)
  expect_equal(r2$columns[["lon"]], "lon")
  # and the next step reads the coordinates of every source
  expect_equal(nrow(thin_distance(r, dist_km = 0.001, seed = 1)$data), 10)
})

test_that("GBIF's columns stay in use when they are complete", {
  d <- data.frame(decimalLongitude = c("10.12345", "11.12345"),
                  decimalLatitude = "46.12345", lon = c(1, 2), lat = 3)
  r <- filter_occurrences(d, verbose = FALSE)
  expect_equal(r$columns[["lon"]], "decimalLongitude")
})

test_that("a table without any valid record is filtered, not an error", {
  d <- data.frame(decimalLongitude = c(NA, "200"), decimalLatitude = "46.1",
                  datasetKey = "k")
  r <- filter_occurrences(d, verbose = FALSE)
  expect_equal(r$data$reason, rep("invalid_coordinates", 2))
})

test_that("records of absence do not pass as presences", {
  x <- data.frame(species = "Aus bus", decimalLongitude = c(10.123, 11.234,
                                                            12.345),
                  decimalLatitude = 50.123,
                  occurrenceStatus = c("DETECTED", "NOT_DETECTED", "PRESENT"))
  st <- filter_settings("lenient")
  r <- filter_occurrences(x, st, verbose = FALSE)
  expect_equal(r$data$reason, c(NA, "absence_record", NA))
  # merged as presence-only records: the same
  m <- suppressMessages(merge_occurrences(GBIF = x))
  r <- filter_occurrences(m, st, verbose = FALSE)
  expect_equal(r$data$reason, c(NA, "absence_record", NA))
  # the absences of a survey are data
  m <- suppressMessages(merge_occurrences(survey = x, data_type =
                                            "presence_absence"))
  r <- filter_occurrences(m, st, verbose = FALSE)
  expect_equal(r$data$reason, rep(NA_character_, 3))
  # no line in the log when there is none
  r <- filter_occurrences(x[c(1, 3), ], st, verbose = FALSE)
  expect_false("absence_record" %in% r$log$reason)
})

test_that("points well inside their stated country are recognised at once", {
  skip_if_not_installed("rnaturalearth")
  skip_if_not_installed("rnaturalearthdata")
  # Warsaw, Warsaw stated as Germany, the open Atlantic, Paris (France has
  # no ISO code in one of the columns of Natural Earth), missing coordinates
  expect_equal(
    inside_country(c(21, 21, -30, 2.35, NA), c(52.2, 52.2, 40, 48.85, 10),
                   c("POL", "DEU", "PRT", "FRA", "POL")),
    c(TRUE, FALSE, FALSE, TRUE, FALSE))
})

test_that("the quick country test changes no answer of CoordinateCleaner", {
  skip_on_cran()
  skip_if_not_installed("CoordinateCleaner")
  skip_if_not_installed("countrycode")
  skip_if_not_installed("rnaturalearthdata")
  set.seed(1)
  n <- 150
  lon <- runif(n, 5, 25)
  lat <- runif(n, 44, 55)
  iso2 <- sample(c("PL", "DE", "CZ", "AT"), n, replace = TRUE)
  got <- NULL
  st <- list(country_check_skip = character(0), country_buffer_m = 20000)
  run <- function() {
    run_country_check(iso2, lon, lat, rep(TRUE, n), st,
                      function(bad, reason) got <<- bad,
                      function(...) stop("skipped"))
    got
  }
  quick <- run()
  local_mocked_bindings(inside_country = function(lon, lat, iso3)
    rep(FALSE, length(lon)))
  expect_equal(quick, run())
  expect_true(any(quick) && !all(quick))
})

test_that("filter_sensitivity() compares numbers, also when read as text", {
  x <- make_fake_gbif()
  x$coordinateUncertaintyInMeters <-
    as.character(x$coordinateUncertaintyInMeters)       # as read_gbif() gives
  res <- filter_occurrences(
    x, filter_settings("strict", drop_tests = offline), verbose = FALSE)
  # one record is 5000 m uncertain and was removed by the limit of the preset
  expect_equal(sum(res$data$reason %in% "coord_uncertainty"), 1)
  fs <- filter_sensitivity(res, "coordinateUncertaintyInMeters",
                           c(20, 1000, 10000))
  pool <- is.na(res$data$reason) | res$data$reason == "coord_uncertainty"
  expect_equal(fs$removed, c(sum(pool), 1, 0))
  expect_error(filter_sensitivity(res, "countryCode", 5), "numbers")
})

test_that("the country check takes repeated places once and in portions", {
  skip_if_not_installed("CoordinateCleaner")
  skip_if_not_installed("countrycode")
  skip_if_not_installed("rnaturalearth")
  skip_if_not_installed("rnaturalearthdata")
  set.seed(3)
  # 40 places near the Polish-German border, each recorded 50 times
  lon <- rep(runif(40, 13, 16), each = 50)
  lat <- rep(runif(40, 51, 54), each = 50)
  iso2 <- rep(c("PL", "DE"), each = 1000)
  st <- filter_settings()
  real <- CoordinateCleaner::cc_coun
  run <- function(chunk) {
    got <- NULL
    run_country_check(iso2, lon, lat, rep(TRUE, 2000), st,
                      function(bad, reason) got <<- bad,
                      function(...) stop("skipped"), chunk = chunk)
    got
  }
  local_mocked_bindings(inside_country = function(lon, lat, iso3)
    rep(FALSE, length(lon)))
  sizes <- integer()
  local_mocked_bindings(cc_coun = function(x, ...) {
    sizes <<- c(sizes, nrow(x))
    real(x, ...)
  }, .package = "CoordinateCleaner")
  whole <- run(3000)
  expect_equal(sizes, 40)
  sizes <- integer()
  expect_equal(run(15), whole)
  expect_equal(sizes, c(15, 15, 10))
  # every record of a place gets the answer of that place
  expect_true(all(tapply(whole, rep(1:40, each = 50),
                         function(x) length(unique(x))) == 1))
  expect_true(any(whole) && !all(whole))
})

test_that("group_size() counts the rows of each combination", {
  expect_equal(group_size(c("a", "a", "b", "a"), c("1", "1", "1", "2")),
               c(2L, 2L, 1L, 1L))
  expect_equal(group_size(character(), character()), integer())
  # 40 000 x 40 000 possible combinations, only 40 000 of them present
  i <- rep(seq_len(40000), 2)
  expect_equal(group_size(i, rev(i) * 0 + i), rep(2L, 80000))
})

# records of a portal that moved them to the centres of a projected grid
projected_grid <- function(size, n = 8) {
  g <- expand.grid(x = 5e5 + (0:(n - 1)) * size, y = 5.4e6 + (0:(n - 1)) * size)
  xy <- terra::crds(terra::project(
    terra::vect(as.matrix(g), crs = "EPSG:25832"), "EPSG:4326"))
  data.frame(gbifID = seq_len(nrow(xy)), decimalLongitude = xy[, 1],
             decimalLatitude = xy[, 2], coordinateUncertaintyInMeters = 250,
             datasetKey = "portal")
}
lattice_only <- function(occ, ...) {
  st <- filter_settings(...)
  st$tests <- c("lattice_dataset")
  filter_occurrences(occ, st, verbose = FALSE)
}

test_that("an undeclared grid is recognised from the spacing of its places", {
  occ <- projected_grid(25000)
  # tilted in longitude/latitude: hardly any coordinate repeats
  expect_gt(length(unique(round(occ$decimalLatitude, 4))), 0.3 * nrow(occ))
  res <- lattice_only(occ, "strict", max_coord_unc_m = 10000)
  expect_equal(nrow(kept(res)), 0)
  ds <- res$datasets
  expect_equal(ds$grid_km, 25, tolerance = 0.01)
  expect_equal(ds$grid_share, 1)
  out <- gsub("\\s+", " ", paste(capture.output(print(res)), collapse = " "))
  expect_match(out, "regular grid of about 25 km")
  # a 1 km sampling grid is precise enough for the limit: it stays
  plots <- lattice_only(projected_grid(1000), "strict",
                        max_coord_unc_m = 10000)
  expect_equal(nrow(kept(plots)), 64)
  expect_equal(plots$datasets$grid_km, 1, tolerance = 0.01)
  # half the diagonal of 25 km cells is 17.7 km: a limit of 20 km allows it
  expect_equal(nrow(kept(lattice_only(occ, "strict",
                                      max_coord_unc_m = 20000))), 64)
  # scattered places are no grid
  set.seed(1)
  occ$decimalLongitude <- runif(64, 8, 12)
  occ$decimalLatitude <- runif(64, 48, 51)
  free <- lattice_only(occ, "strict", max_coord_unc_m = 10000)
  expect_equal(nrow(kept(free)), 64)
  expect_lt(free$datasets$grid_share, 0.25)
})

test_that("a dense local survey is not taken for a lattice", {
  set.seed(1)
  # 10 000 trees mapped one by one in a town of 10 x 10 km: rounded to four
  # decimals their coordinates repeat, exactly they hardly do
  occ <- data.frame(gbifID = 1:10000, decimalLongitude = runif(10000, 21, 21.14),
                    decimalLatitude = runif(10000, 52.2, 52.29),
                    coordinateUncertaintyInMeters = 5, datasetKey = "trees")
  res <- lattice_only(occ, "strict")
  expect_false(res$datasets$lattice)
  expect_equal(nrow(kept(res)), 10000)
  # the same number of records on a mesh of 0.05 degrees is one
  occ$decimalLongitude <- round(runif(10000, 15, 20) * 20) / 20
  occ$decimalLatitude <- round(runif(10000, 50, 54) * 20) / 20
  expect_true(lattice_only(occ, "strict")$datasets$lattice)
})
