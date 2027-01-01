test_that("gbif_effort_sql builds a valid aggregation query", {
  q <- gbif_effort_sql(c(-32, 75, 34, 82), target = c("Silene acaulis",
                                                      "O'Brien"))
  expect_match(q, "FLOOR\\(decimalLatitude \\* 10\\) AS lat_bin")
  expect_match(q, "decimalLongitude >= -32 AND decimalLongitude < 75")
  expect_match(q, "'O''Brien'", fixed = TRUE)
  expect_match(q, "phylum = 'Tracheophyta'", fixed = TRUE)
  # GBIF renamed PRESENT in November 2026; the old value matches nothing
  expect_match(q, "occurrenceStatus = 'DETECTED'", fixed = TRUE)
  expect_false(grepl("PRESENT", q))
  expect_match(gbif_effort_sql(c(0, 1, 0, 1), cell = 0.25), "\\* 4\\)")
  expect_match(gbif_effort_sql(c(0, 1, 0, 1)), "0 AS n_target")
  expect_error(gbif_effort_sql(c(1, 0, 0, 1)), "extent")
  expect_error(gbif_effort_sql(c(0, 1, 0, 1), cell = 0.3), "divide")
})

test_that("gbif_effort_rasters places counts in the right cells", {
  tab <- data.frame(lat_bin = c(450, 451, 999), lon_bin = c(100, 101, 0),
                    n_records = c(10, 3, 5), n_species = c(8, 2, 5))
  e <- gbif_effort_rasters(tab, c(9.5, 10.5, 44.5, 45.5))
  expect_equal(names(e), c("n_records", "n_species"))
  expect_equal(terra::extract(e, cbind(10.05, 45.05))$n_records, 10)
  expect_equal(terra::extract(e, cbind(10.15, 45.15))$n_species, 2)
  expect_equal(terra::global(e, "sum")[[1]], c(13, 10))  # outside dropped
  d <- tempfile("eff")
  f <- tempfile(fileext = ".csv")
  utils::write.csv(tab, f, row.names = FALSE)
  e2 <- gbif_effort_rasters(f, c(9.5, 10.5, 44.5, 45.5), path = d)
  expect_true(file.exists(file.path(d, "effort_n_species.tif")))
  # the zip that GBIF delivers: columns separated by tabs
  old <- setwd(tempdir())
  on.exit(setwd(old))
  utils::write.table(tab, "0001-1.csv", sep = "\t", row.names = FALSE,
                     quote = FALSE)
  skip_if(!nzchar(Sys.which("zip")))
  utils::zip("0001-1.zip", "0001-1.csv", flags = "-q")
  e3 <- gbif_effort_rasters("0001-1.zip", c(9.5, 10.5, 44.5, 45.5))
  expect_equal(terra::values(e3), terra::values(e))
  expect_error(gbif_effort_rasters(data.frame(a = 1), c(0, 1, 0, 1)),
               "lat_bin")
})

test_that("download_gbif_effort asks for credentials and re-uses tables", {
  d <- tempfile("dl")
  dir.create(d)
  utils::write.csv(data.frame(lat_bin = 1, lon_bin = 1), file.path(d,
                   "effort_table.csv"), row.names = FALSE)
  expect_equal(download_gbif_effort("SELECT", d),
               file.path(d, "effort_table.csv"))
  # a table of another query is not returned for this one
  writeLines("SELECT 1", file.path(d, "effort_query.sql"))
  expect_equal(download_gbif_effort("SELECT 1", d),
               file.path(d, "effort_table.csv"))
  expect_error(download_gbif_effort("SELECT 2", d), "another query")
  skip_if_not_installed("rgbif", "3.8")
  withr_env <- Sys.getenv(c("GBIF_USER", "GBIF_PWD", "GBIF_EMAIL"),
                          unset = NA)
  on.exit(if (any(!is.na(withr_env))) {
    do.call(Sys.setenv, as.list(withr_env[!is.na(withr_env)]))
  })
  Sys.unsetenv(c("GBIF_USER", "GBIF_PWD", "GBIF_EMAIL"))
  expect_error(download_gbif_effort("SELECT", tempfile()), "Renviron")
})

test_that("ignorance_map is monotone decreasing in effort", {
  r <- terra::rast(nrows = 1, ncols = 6, xmin = 0, xmax = 6, ymin = 0,
                   ymax = 1, crs = "EPSG:4326")
  eff <- terra::rast(r, vals = c(0, 1, 5, 10, 50, 100))
  names(eff) <- "n_records"
  for (m in c("half", "log", "linear")) {
    v <- terra::values(ignorance_map(eff, method = m, half = 10)$raster)[, 1]
    expect_true(all(diff(v) < 0), info = m)
    expect_equal(v[1], 1, info = m)
  }
  # known values: O / (N + O); log and linear end at 0 for the maximum
  v <- terra::values(ignorance_map(eff, half = 10)$raster)[, 1]
  expect_equal(v, 10 / (c(0, 1, 5, 10, 50, 100) + 10))
  expect_equal(v[4], 0.5)
  vl <- terra::values(ignorance_map(eff, method = "log")$raster)[, 1]
  expect_equal(vl, 1 - log(c(0, 1, 5, 10, 50, 100) + 1) / log(101))
  # species observation index: records per species
  e2 <- c(eff, terra::rast(r, vals = c(0, 1, 5, 5, 5, 10)))
  names(e2) <- c("n_records", "n_species")
  vi <- terra::values(ignorance_map(e2, index = TRUE, half = 1)$raster)[, 1]
  expect_equal(vi, 1 / (c(0, 1, 1, 2, 10, 10) + 1))
})

test_that("ignorance_map annotates a suitability raster", {
  r <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 2, ymin = 0,
                   ymax = 2, crs = "EPSG:4326")
  eff <- terra::rast(r, vals = c(0, 100, 0, 100))
  suit <- terra::rast(r, vals = c(0.9, 0.9, 0.1, 0.1))
  ig <- ignorance_map(eff, half = 1, suitability = suit)
  v <- terra::values(ig$raster)
  expect_equal(v[, "suitability_known"], c(NA, 0.9, NA, 0.1))
  expect_equal(as.vector(v[, "class"]), c(4, 3, 2, 1))
  expect_equal(ig$summary$classes$cells, c(1, 1, 1, 1))
  expect_output(print(ig), "50% lie where")
  expect_true(is.list(plot_ignorance(ig)))
  expect_s3_class(plot_ignorance(ig, type = "ignorance"), "ggplot")
  # effort within a radius: a zero cell next to recorded cells gains
  big <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 0.5, ymin = 45,
                     ymax = 45.5, crs = "EPSG:4326", vals = 0)
  big[13] <- 100
  s <- ignorance_map(big, half = 1, radius_km = 12)
  vs <- terra::values(s$raster)[, 1]
  expect_lt(vs[12], 1)
  expect_equal(vs[1], 1)
  expect_error(ignorance_map(eff, half = 0), "positive")
})

test_that("record_ignorance: completeness, age, focal species, interpolation", {
  grid <- terra::rast(xmin = 0, xmax = 3, ymin = 0, ymax = 1,
                      resolution = 1, crs = "EPSG:4326")
  # cell 1: 10 records, 5 species, 2 singletons -> completeness 1 - 2/10
  rec <- data.frame(lon = 0.5, lat = 0.5,
                    species = c("a", "a", "b", "b", "c", "c", "c", "d", "e",
                                "a"),
                    year = 2020)
  # cell 2: 10 old records of one species (completeness 1 - 0/10)
  rec <- rbind(rec, data.frame(lon = rep(1.5, 10), lat = 0.5,
                               species = "f", year = 1900))
  ig <- record_ignorance(rec, grid, min_records = 5, year = FALSE,
                         uncertainty = FALSE, radius_km = 10)
  r <- ig$records
  expect_equal(unique(r$completeness[r$cell == 1]), 0.8)
  expect_equal(unique(r$completeness[r$cell == 2]), 1)
  v <- terra::values(ig$raster)[, 1]
  # completeness only: cell 2 best (0), cell 1 worst (1), cell 3 empty and
  # farther than 10 km from any record: 1
  expect_equal(v, c(1, 0, 1))
  # with age the old cell loses
  ig2 <- record_ignorance(rec, grid, min_records = 5, uncertainty = FALSE,
                          radius_km = 10)
  v2 <- terra::values(ig2$raster)[, 1]
  expect_lt(v2[1], v2[2])
  expect_equal(ig2$settings$components, c("completeness", "age"))
  # focal species: a cell takes its best record of the species
  ig3 <- record_ignorance(rec, grid, species = "c", min_records = 5,
                          uncertainty = FALSE, radius_km = 10)
  r3 <- ig3$records
  expect_equal(unname(terra::values(ig3$raster)[1, 1]),
               min(r3$ignorance[r3$cell == 1 & r3$species == "c"]))
  # interpolation: within the radius the empty cell takes a weighted value
  ig4 <- record_ignorance(rec, grid, min_records = 5, uncertainty = FALSE,
                          radius_km = 500)
  v4 <- terra::values(ig4$raster)[, 1]
  expect_true(v4[3] < 1 && v4[3] >= min(v4[1:2]))
  # reliability by class of identifier
  rec$who <- rep(c("taxonomist", "amateur"), length.out = nrow(rec))
  ig5 <- record_ignorance(rec, grid, min_records = 5, year = FALSE,
                          uncertainty = FALSE, radius_km = 10,
                          reliability = c(taxonomist = 1, amateur = 0.75),
                          reliability_col = "who")
  expect_equal(sort(unique(ig5$records$reliability)), c(0.75, 1))
  expect_warning(record_ignorance(rec, grid, species = "zz",
                                  min_records = 5, radius_km = 10),
                 "No record of")
  expect_output(print(ig5), "from 20 records")
})

test_that("record_ignorance: spatio-environmental interpolation", {
  grid <- terra::rast(xmin = 0, xmax = 3, ymin = 0, ymax = 1,
                      resolution = 1, crs = "EPSG:4326")
  # well-known cell 1, poorly known cell 3, empty cell 2 in between
  rec <- rbind(data.frame(lon = 0.5, lat = 0.5,
                          species = rep(c("a", "b"), 5), year = 2020),
               data.frame(lon = 2.5, lat = 0.5,
                          species = paste0("s", 1:10), year = 2020))
  base <- record_ignorance(rec, grid, min_records = 5, uncertainty = FALSE,
                           year = FALSE, radius_km = 500)
  v0 <- terra::values(base$raster)[, 1]
  # geographically halfway: the mean of both cells
  expect_equal(v0[2], mean(v0[c(1, 3)]), tolerance = 1e-6)
  # environment: cell 2 like cell 1 -> its value moves towards cell 1
  env <- terra::rast(grid, vals = c(0, 0.1, 5))
  e1 <- record_ignorance(rec, grid, min_records = 5, uncertainty = FALSE,
                         year = FALSE, radius_km = 500, env = env)
  v1 <- terra::values(e1$raster)[, 1]
  expect_lt(abs(v1[2] - v1[1]), abs(v0[2] - v0[1]))
  # environment like cell 3 instead -> towards cell 3
  env3 <- terra::rast(grid, vals = c(0, 4.9, 5))
  e3 <- record_ignorance(rec, grid, min_records = 5, uncertainty = FALSE,
                         year = FALSE, radius_km = 500, env = env3)
  v3 <- terra::values(e3$raster)[, 1]
  expect_lt(abs(v3[2] - v3[3]), abs(v0[2] - v0[3]))
})

test_that("record_ignorance: focal-species cells carry half of the weight", {
  grid <- terra::rast(xmin = 0, xmax = 4, ymin = 0, ymax = 1,
                      resolution = 1, crs = "EPSG:4326")
  # cell 1: species "f" (focal); cell 2: other species; cells 3, 4 empty
  rec <- rbind(data.frame(lon = 0.5, lat = 0.5, species = "f",
                          year = 2000:2004),
               data.frame(lon = 1.5, lat = 0.5, species = paste0("o", 1:5),
                          year = 2020))
  ig <- record_ignorance(rec, grid, species = "f", min_records = 5,
                         uncertainty = FALSE, radius_km = 1000)
  v <- terra::values(ig$raster)[, 1]
  # cell 3 is nearer to cell 2, but the focal cell 1 has half the weight
  expect_equal(v[3], mean(v[1:2]), tolerance = 1e-6)
  ig0 <- record_ignorance(rec, grid, min_records = 5, uncertainty = FALSE,
                          radius_km = 1000)
  v0 <- terra::values(ig0$raster)[, 1]
  # without a focal species, inverse squared distance favours cell 2
  w <- c(1 / 2^2, 1 / 1^2)
  expect_equal(v0[3], sum(w * v0[1:2]) / sum(w), tolerance = 1e-3)
})

test_that("gbif_target_group_sql() builds record and cell queries", {
  q <- gbif_target_group_sql(c(5, 17, 43, 48), c(genus = "Dryas",
                                                  genus = "Geum"),
                             exclude_species = "Dryas octopetala",
                             years = c(1980, 2025))
  expect_match(q, "genus IN \\('Dryas', 'Geum'\\)")
  expect_match(q, "NOT IN \\('Dryas octopetala'\\)")
  expect_match(q, "recordedBy")
  expect_match(q, "\"year\" >= 1980")
  expect_false(grepl("GROUP BY", q))
  q2 <- gbif_target_group_sql(c(5, 17, 43, 48), c(order = "Rosales"),
                              cell = 0.1)
  expect_match(q2, "\"order\" IN \\('Rosales'\\)")
  expect_match(q2, "GROUP BY")
  expect_match(q2, "occurrenceStatus = 'DETECTED'", fixed = TRUE)
  # keys of the Catalogue of Life are text, those of the old backbone numbers
  q3 <- gbif_target_group_sql(c(5, 17, 43, 48), c(classKey = "V2"))
  expect_match(q3, "classKey IN ('V2')", fixed = TRUE)
  q4 <- gbif_target_group_sql(c(5, 17, 43, 48), c(familyKey = 5015))
  expect_match(q4, "occurrence.gbif_classification.familykey IN ('5015')",
               fixed = TRUE)
  expect_error(gbif_target_group_sql(c(5, 17, 43, 48), c(tribe = "X")),
               "Unknown rank")
})

test_that("effort_layers aligns, transforms and holds effort constant", {
  env <- terra::rast(nrows = 20, ncols = 40, xmin = 0, xmax = 40, ymin = 0,
                     ymax = 20, crs = "EPSG:3035")
  a <- terra::init(env, "y")                 # predictor along y
  names(a) <- "a"
  # effort on a coarser grid, rising along x: independent of a
  ec <- terra::rast(nrows = 10, ncols = 20, xmin = 0, xmax = 40, ymin = 0,
                    ymax = 20, crs = "EPSG:3035")
  ec <- terra::init(ec, "x")
  el <- effort_layers(ec, a, transform = "none", predict_at = "max")
  expect_s3_class(el, "effort_layers")
  expect_equal(names(el$layers), c("effort", "effort_constant"))
  expect_true(terra::compareGeom(el$layers, a))
  expect_equal(el$value, 39)                  # coarse cell centres 1..39
  cv <- unique(terra::values(el$layers$effort_constant))
  expect_equal(as.vector(cv), 39)
  expect_lt(abs(el$correlation$r), 0.05)      # independent by construction
  expect_output(print(el), "IN SHORT")
  # log1p: the constant is the log of the maximum
  el2 <- effort_layers(ec, a, predict_at = "max")
  expect_equal(el2$value, log1p(39))
  # a quantile is at most the maximum
  el3 <- effort_layers(ec, a, transform = "none", predict_at = "quantile",
                       q = 0.5)
  expect_lt(el3$value, el$value)
  # effort that follows the predictor is flagged
  ea <- terra::init(env, "y")
  expect_warning(el4 <- effort_layers(ea, a, transform = "none"),
                 "correlated with a")
  expect_equal(el4$correlation$r, 1, tolerance = 1e-6)
  expect_error(effort_layers(ea - 100, a), "negative")
})

test_that("accessibility_effort decays with distance to the sources", {
  r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40000, ymin = 0,
                   ymax = 40000, crs = "EPSG:3035")
  r <- terra::init(r, 1)
  # a road along x = 10.5 km (the centre of column 11)
  road <- terra::vect("LINESTRING (10500 0, 10500 40000)", crs = "EPSG:3035")
  acc <- accessibility_effort(r, roads = road, scale_km = 5)
  expect_s3_class(acc, "accessibility_effort")
  v <- terra::extract(acc$layer, cbind(c(10500, 20500, 30500), 20500))[[1]]
  # 0, 10 and 20 km from the road: exp(0), exp(-2), exp(-4)
  expect_equal(v, exp(-c(0, 10, 20) / 5), tolerance = 1e-6)
  # a settlement raster: the mean of two proximities
  town <- terra::init(r, 0)
  town[terra::cellFromXY(town, cbind(30500, 20500))] <- 1000
  acc2 <- accessibility_effort(r, roads = road, settlements = town,
                               scale_km = 5)
  v2 <- terra::extract(acc2$layer, cbind(30500, 20500))[[1]]
  expect_equal(v2, mean(c(exp(-4), 1)), tolerance = 1e-6)
  acc3 <- accessibility_effort(r, roads = road, settlements = town,
                               scale_km = 5, combine = "max")
  expect_equal(terra::extract(acc3$layer, cbind(30500, 20500))[[1]], 1)
  expect_equal(acc2$summary$source_cells, c(40, 1))
  expect_output(print(acc2), "IN SHORT")
  # usable directly as an effort raster
  el <- suppressWarnings(effort_layers(acc2, r, transform = "none"))
  expect_equal(el$value, max(terra::values(acc2$layer), na.rm = TRUE))
  expect_error(accessibility_effort(r), "Give")
})

test_that("record_ignorance: component maps add up to the ignorance", {
  set.seed(1)
  rec <- data.frame(lon = runif(600, 10, 12), lat = runif(600, 50, 51),
                    species = sample(paste0("sp", 1:30), 600, TRUE),
                    year = sample(1950:2020, 600, TRUE),
                    rel = sample(c(1, 0.9, 0.75), 600, TRUE))
  rec <- rec[rec$lon < 11.5, ]
  grid <- terra::rast(xmin = 10, xmax = 12, ymin = 50, ymax = 51,
                      resolution = 0.1, crs = "EPSG:4326")
  ig <- record_ignorance(rec, grid, species = "sp1", min_records = 5,
                         radius_km = 20, reliability = "rel")
  cm <- ig$components
  expect_equal(names(cm), c("completeness", "age", "reliability",
                            "limiting", "source"))
  s <- ig$settings$scale
  back <- 1 - (sum(cm[[c("completeness", "age", "reliability")]]) -
                 s[["lo"]]) / s[["span"]]
  v <- terra::values(ig$raster$ignorance)[, 1]
  b <- terra::values(back)[, 1]
  ok <- !is.na(b)
  expect_equal(b[ok], v[ok], tolerance = 1e-10)
  # cells without components lie beyond the radius: ignorance 1
  src <- terra::values(cm$source)[, 1]
  expect_true(all(v[!ok] == 1))
  expect_true(all(src[!ok] == 4))
  expect_true(all(src[ok] %in% 1:3))
  # the limiting layer is the smallest component
  m <- terra::values(cm[[1:3]])
  lim <- terra::values(cm$limiting)[, 1]
  expect_equal(lim[ok], apply(m[ok, ], 1, which.min))
  out <- gsub("\\s+", " ", paste(capture.output(print(ig)), collapse = " "))
  expect_match(out, "the weakest component is", fixed = TRUE)
  expect_match(out, "x$components", fixed = TRUE)
  p <- plot_ignorance(ig, "components")
  expect_type(p, "list")
  expect_s3_class(p$limiting, "ggplot")
  expect_error(plot_ignorance(ignorance_map(terra::init(grid, 1)),
                              "components"), "record_ignorance")
})

test_that("record_ignorance: no decay with an infinite half-life", {
  set.seed(2)
  rec <- data.frame(lon = runif(300, 0, 3), lat = runif(300, 0, 1),
                    species = sample(letters[1:12], 300, TRUE),
                    year = sample(1900:2020, 300, TRUE))
  grid <- terra::rast(xmin = 0, xmax = 3, ymin = 0, ymax = 1,
                      resolution = 0.5, crs = "EPSG:4326")
  a <- record_ignorance(rec, grid, min_records = 5, uncertainty = FALSE,
                        half_life = Inf, radius_km = 100)
  b <- record_ignorance(rec, grid, min_records = 5, uncertainty = FALSE,
                        year = FALSE, radius_km = 100)
  expect_true(all(a$records$age == 1))
  expect_equal(terra::values(a$raster), terra::values(b$raster))
  # a finite half-life changes the map
  d <- record_ignorance(rec, grid, min_records = 5, uncertainty = FALSE,
                        half_life = 20, radius_km = 100)
  expect_false(isTRUE(all.equal(terra::values(d$raster),
                                terra::values(b$raster))))
  expect_error(record_ignorance(rec, grid, half_life = -1), "positive")
})

test_that("record_ignorance: a less reliable only record raises ignorance", {
  grid <- terra::rast(xmin = 0, xmax = 3, ymin = 0, ymax = 1,
                      resolution = 1, crs = "EPSG:4326")
  # cell 1: 10 records of 5 species; cell 2: 10 old records; cell 3: one
  # recent record, the only one in its cell
  rec <- rbind(
    data.frame(lon = 0.5, lat = 0.5, species = c("a", "a", "b", "b", "c",
                                                 "c", "c", "d", "e", "a"),
               year = 2000),
    data.frame(lon = 1.5, lat = 0.5, species = "f", year = 1900),
    data.frame(lon = 2.5, lat = 0.5, species = "g", year = 2020))
  rec$rel <- 1
  base <- record_ignorance(rec, grid, min_records = 5, uncertainty = FALSE,
                           reliability = "rel", radius_km = 10)
  rec$rel[nrow(rec)] <- 0.3
  low <- record_ignorance(rec, grid, min_records = 5, uncertainty = FALSE,
                          reliability = "rel", radius_km = 10)
  v0 <- terra::values(base$raster$ignorance)[, 1]
  v1 <- terra::values(low$raster$ignorance)[, 1]
  expect_lt(v0[3], 1)
  expect_gt(v1[3], v0[3])
  # its reliability map shows why
  expect_equal(unname(terra::values(low$components$reliability)[3, 1]), 0.3)
})

test_that("ignorance_map from effort counts is unchanged", {
  e <- terra::rast(nrows = 2, ncols = 2, vals = c(0, 1, 9, 99))
  ig <- ignorance_map(e, half = 1)
  expect_equal(terra::values(ig$raster)[, 1], 1 / (c(0, 1, 9, 99) + 1))
  expect_null(ig$components)
})

test_that("record_reliability approximates reliability and is reported", {
  rec <- data.frame(species = c("Aus bus", "Aus bus", "Aus cus", "Aus cus",
                                "Aus dus"),
                    basisOfRecord = c("PRESERVED_SPECIMEN",
                                      "HUMAN_OBSERVATION",
                                      "MACHINE_OBSERVATION", NA, "UNKNOWN"),
                    issue = c("", "TAXON_MATCH_FUZZY",
                              "COORDINATE_ROUNDED;TAXON_MATCH_HIGHERRANK",
                              NA, ""))
  w <- record_reliability(rec)
  # specimen 1; observation 0.9 x fuzzy 0.75; machine 0.75 x higher rank
  # 0.5; missing and unknown basis 0.9
  expect_equal(as.numeric(w), c(1, 0.9 * 0.75, 0.75 * 0.5, 0.9, 0.9))
  expect_equal(attr(w, "sources"), c("basis", "issue"))
  tc <- data.frame(name = c("Aus bus", "Aus cus"), reliability = c(0.5, 1))
  w2 <- record_reliability(rec, complexity = tc)
  expect_equal(as.numeric(w2), as.numeric(w) * c(0.5, 0.5, 1, 1, 1))
  out <- gsub("\\s+", " ", paste(capture.output(print(w)), collapse = " "))
  expect_match(out, "not validated", fixed = TRUE)
  expect_error(record_reliability(data.frame(x = 1)), "nothing")
  expect_error(record_reliability(rec, basis = c(a = 2)), "between 0 and 1")
  # used by record_ignorance(), which says it is a proxy
  set.seed(3)
  g <- data.frame(lon = runif(200, 0, 2), lat = runif(200, 0, 1),
                  species = sample(c("Aus bus", "Aus cus"), 200, TRUE),
                  basisOfRecord = sample(c("PRESERVED_SPECIMEN",
                                           "HUMAN_OBSERVATION"), 200, TRUE),
                  year = 2000)
  grid <- terra::rast(xmin = 0, xmax = 2, ymin = 0, ymax = 1,
                      resolution = 0.5, crs = "EPSG:4326")
  wg <- record_reliability(g)
  ig <- record_ignorance(g, grid, min_records = 5, uncertainty = FALSE,
                         reliability = wg, radius_km = 100)
  expect_equal(sort(unique(ig$records$reliability)), c(0.9, 1))
  expect_match(ig$settings$reliability_source, "^proxy from basis")
  o <- gsub("\\s+", " ", paste(capture.output(print(ig)), collapse = " "))
  expect_match(o, "approximated", fixed = TRUE)
  expect_error(record_ignorance(g, grid, reliability = c(1, 0.5)),
               "values for")
  # an expert-coded column is not called a proxy
  g$rel <- 1
  ig2 <- record_ignorance(g, grid, min_records = 5, uncertainty = FALSE,
                          reliability = "rel", radius_km = 100)
  expect_false(grepl("approximated", paste(capture.output(print(ig2)),
                                           collapse = " ")))
})

test_that("an effort table without counts is refused by name", {
  expect_error(gbif_effort_rasters(data.frame(lat_bin = 500, lon_bin = 100),
                                   c(9, 11, 49, 51)), "n_records")
})

test_that("an empty result of GBIF is not taken for no recording effort", {
  tab <- data.frame(lat_bin = numeric(0), lon_bin = numeric(0),
                    n_records = numeric(0))
  expect_error(effort_rows(tab, "0001-26"), "no rows.*0001-26")
  full <- data.frame(LAT_BIN = 450, LON_BIN = 100, N_RECORDS = 3)
  expect_equal(names(effort_rows(full, "k")), c("lat_bin", "lon_bin",
                                                "n_records"))
  expect_warning(r <- gbif_effort_rasters(tab, c(9.5, 10.5, 44.5, 45.5)),
                 "no rows")
  expect_equal(max(terra::values(r)), 0)
  full <- effort_rows(full, "k")
  expect_warning(gbif_effort_rasters(full, c(20, 21, 44.5, 45.5)),
                 "lies in `extent`")
  # an empty table left by an earlier version is not used again
  d <- tempfile("dl")
  dir.create(d)
  utils::write.csv(tab, file.path(d, "effort_table.csv"), row.names = FALSE)
  expect_false(has_rows(file.path(d, "effort_table.csv")))
  utils::write.csv(full, file.path(d, "effort_table.csv"), row.names = FALSE)
  expect_true(has_rows(file.path(d, "effort_table.csv")))
})

test_that("a GBIF download goes on after an interruption", {
  skip_if_not_installed("rgbif", "3.8")
  old <- Sys.getenv(c("GBIF_USER", "GBIF_PWD", "GBIF_EMAIL"), unset = NA)
  Sys.setenv(GBIF_USER = "u", GBIF_PWD = "p", GBIF_EMAIL = "e")
  on.exit({
    Sys.unsetenv(names(old))
    if (any(!is.na(old))) do.call(Sys.setenv, as.list(old[!is.na(old)]))
  })
  sent <- character(0)
  asked <- character(0)
  online <- FALSE
  rows <- data.frame(LAT_BIN = 450, LON_BIN = 100, N_RECORDS = 3)
  local_mocked_bindings(
    occ_download_sql_prep = function(q, ...) NULL,
    occ_download_sql = function(q, ...) {
      sent <<- c(sent, q)
      paste0("000", length(sent), "-26")
    },
    occ_download_wait = function(x, ...) {
      if (!online) stop("Could not resolve host")
      list(status = "SUCCEEDED")
    },
    occ_download_get = function(key, ...) {
      asked <<- c(asked, as.character(key))
      "zip"
    },
    occ_download_import = function(x, ...) rows,
    occ_download_meta = function(key, ...) list(doi = "10.15468/dl.x"),
    .package = "rgbif")
  d <- tempfile("gbif")
  q <- gbif_effort_sql(c(9.5, 10.5, 44.5, 45.5))
  # the connection is lost: the same call goes on with the same download
  expect_error(suppressMessages(download_gbif_effort(q, d)), "resolve host")
  online <- TRUE
  expect_message(f <- download_gbif_effort(q, d), "0001-26")
  expect_length(sent, 1)
  expect_equal(asked, "0001-26")
  expect_equal(utils::read.csv(f)$n_records, 3)
  log <- utils::read.csv(file.path(d, "preENM_sources.csv"))
  expect_equal(log$version, "0001-26")
  # a table made with GBIF's old word for a presence is the same table
  writeLines(sub("DETECTED", "PRESENT", q), file.path(d, "effort_query.sql"))
  expect_equal(download_gbif_effort(q, d), f)

  # without waiting, the next call fetches the result
  d <- tempfile("gbif")
  key <- suppressMessages(download_gbif_effort(q, d, wait = FALSE))
  expect_equal(key, "0002-26")
  suppressMessages(download_gbif_effort(q, d))
  expect_length(sent, 2)
  expect_equal(asked[2], "0002-26")

  # an old query is sent with GBIF's new word
  d <- tempfile("gbif")
  expect_message(download_gbif_effort(sub("DETECTED", "PRESENT", q), d),
                 "DETECTED")
  expect_equal(sent[3], q)

  # an empty result leaves nothing behind and is asked for anew
  rows <- rows[0, ]
  d <- tempfile("gbif")
  expect_error(suppressMessages(download_gbif_effort(q, d)), "no rows")
  expect_length(list.files(d), 0)
})

test_that("a raster of sources in another projection keeps every source", {
  # single built cells of 100 m in Mollweide, where cells of longitude and
  # latitude are slanted: each must mark the one cell of the grid it lies in
  for (lon in c(-100, 10, 140)) {
    r <- terra::rast(xmin = lon - 0.05, xmax = lon + 0.05, ymin = 49.95,
                     ymax = 50.05, resolution = 0.01, vals = 1)
    at <- cbind(lon + c(-0.035, 0.005, 0.025), 50 + c(0.015, -0.005, 0.035))
    m <- terra::project(at, "EPSG:4326", "ESRI:54009")
    e <- round(range(m[, 1]) / 100) * 100 + c(-1e4, 1e4)
    n <- round(range(m[, 2]) / 100) * 100 + c(-1e4, 1e4)
    x <- terra::rast(xmin = e[1], xmax = e[2], ymin = n[1], ymax = n[2],
                     resolution = 100, crs = "ESRI:54009", vals = 0)
    x[terra::cellFromXY(x, m)] <- 1
    s <- access_sources(x, r, 0)
    expect_setequal(which(!is.na(terra::values(s)[, 1])),
                    terra::cellFromXY(r, at))
  }
})

test_that("a source marks the cell that holds it and not its neighbours", {
  # built cells of 100 m near the edges of cells of 1/60 degree
  r <- terra::rast(xmin = 9, xmax = 10, ymin = 49, ymax = 50,
                   resolution = 1 / 60, vals = 1)
  x <- terra::rast(xmin = 6e5, xmax = 8e5, ymin = 57e5, ymax = 59e5,
                   resolution = 100, crs = "ESRI:54009", vals = 0)
  set.seed(1)
  at <- cbind(stats::runif(60, 9.02, 9.98), stats::runif(60, 49.02, 49.98))
  cl <- terra::cellFromXY(x, terra::project(at, "EPSG:4326", "ESRI:54009"))
  expect_false(anyNA(cl))
  x[cl] <- 1
  centre <- terra::project(terra::xyFromCell(x, cl), "ESRI:54009",
                           "EPSG:4326")
  s <- access_sources(x, r, 0)
  expect_setequal(which(!is.na(terra::values(s)[, 1])),
                  terra::cellFromXY(r, centre))
  # a coarse raster: every cell whose centre lies in a source cell
  z <- terra::rast(xmin = 6e5, xmax = 8e5, ymin = 57e5, ymax = 59e5,
                   resolution = 2e4, crs = "ESRI:54009", vals = 0)
  z[terra::cellFromXY(z, cbind(7e5 + 1, 58e5 + 1))] <- 1
  s <- access_sources(z, r, 0)
  v <- terra::extract(z, terra::project(terra::crds(r), "EPSG:4326",
                                        "ESRI:54009"))[, 1]
  expect_equal(which(!is.na(terra::values(s)[, 1])), which(v == 1))
  expect_gt(sum(v == 1, na.rm = TRUE), 50)
})
