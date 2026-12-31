# Results of one step as the input of the next

wf <- local({
  out <- NULL
  function() {
    if (!is.null(out)) return(out)
    sim <- simulate_enm_data(seed = 7, n_presence = 120)
    raw <- data.frame(species = "Genus epithet",
                      decimalLongitude = sim$presence[[1]],
                      decimalLatitude = sim$presence[[2]],
                      coordinateUncertaintyInMeters = 500,
                      year = 1990 + seq_len(120) %% 20,
                      basisOfRecord = "HUMAN_OBSERVATION")
    q <- function(e) suppressMessages(suppressWarnings(e))
    f <- q(filter_occurrences(raw, filter_settings(cc_tests = "zeros"),
                              verbose = FALSE))
    out <<- list(
      sim = sim, env = sim$env, raw = raw, filter = f,
      env_thin = q(thin_environment(raw, sim$env, seed = 1, verbose = FALSE)),
      dist_thin = q(thin_distance(raw, 20, n_rep = 2)),
      jitter = q(jitter_uncertainty(raw, sim$env, n = 2, seed = 1,
                                    verbose = FALSE)),
      m = q(delimit_m(raw, link_km = 100)),
      link = q(linking_distance(raw, link_search = c(20, 200))))
    out
  }
})

test_that("kept() and removed() work on every thinning and filter", {
  w <- wf()
  d <- w$dist_thin
  expect_equal(nrow(kept(d)), sum(d$data$kept))
  expect_equal(nrow(kept(d)) + nrow(removed(d)), nrow(w$raw))
  expect_named(kept(d), names(d$data))
  expect_error(kept(1:3), "thin_distance")
})

test_that("a filter or thinning result is read as its kept records", {
  w <- wf()
  for (k in c("filter", "env_thin", "dist_thin")) {
    x <- w[[k]]
    expect_gt(nrow(kept(x)), 20)
    a <- read_points(x)
    b <- read_points(kept(x))
    expect_equal(terra::crds(a$points), terra::crds(b$points), info = k)
    expect_equal(a$data, b$data, info = k)
  }
  # the step gives the same as with the records taken out by hand
  quiet <- function(e) suppressMessages(suppressWarnings(e))
  x <- w$env_thin
  expect_equal(quiet(niche_truncation(x, w$env))$variables,
               quiet(niche_truncation(kept(x), w$env))$variables)
  expect_equal(quiet(spatial_folds(x, 3, 100, seed = 1)),
               quiet(spatial_folds(kept(x), 3, 100, seed = 1)))
  expect_equal(quiet(evaluate_models(w$sim$models, x, w$sim$absence)),
               quiet(evaluate_models(w$sim$models, kept(x), w$sim$absence)))
  expect_equal(quiet(to_biomod2(x, w$env))$xy,
               quiet(to_biomod2(kept(x), w$env))$xy)
})

test_that("projected records keep their CRS through a thinning", {
  w <- wf()
  v <- terra::project(terra::vect(w$raw, geom = names(w$raw)[2:3],
                                  crs = "EPSG:4326"), "EPSG:3035")
  utm <- data.frame(E = terra::crds(v)[, 1], N = terra::crds(v)[, 2])
  xy <- c("E", "N")
  d <- thin_distance(utm, 20, n_rep = 2, coords = xy,
                     points_crs = "EPSG:3035")
  # columns and CRS need not be repeated in the next step
  p <- read_points(d)$points
  expect_true(terra::same.crs(p, "EPSG:3035"))
  expect_equal(unname(terra::crds(p)), unname(as.matrix(kept(d)[xy])))
  e <- suppressWarnings(thin_environment(utm, w$env, coords = xy, seed = 1,
                                         points_crs = "EPSG:3035",
                                         verbose = FALSE))
  ll <- lonlat_of(e)
  expect_true(all(ll[, 1] > -30 & ll[, 1] < 60 & ll[, 2] > 30))
  # columns named by the user still win
  expect_equal(unname(terra::crds(read_points(e, xy, "EPSG:3035")$points)),
               unname(as.matrix(kept(e)[xy])))
})

test_that("results that are not one set of records say what to do", {
  w <- wf()
  expect_error(read_points(w$jitter), "replicates")
  expect_error(read_points(w$m), "accessible area")
  expect_error(spatial_folds(w$jitter, 3, 100), "replicates")
})

test_that("one area is read in every form", {
  w <- wf()
  box <- sf::st_as_sfc(sf::st_bbox(c(xmin = 14, xmax = 20, ymin = 49,
                                     ymax = 55), crs = 4326))
  ref <- as.numeric(sf::st_area(box))
  forms <- list(sf::st_as_sf(box), terra::vect(box), terra::ext(14, 20, 49,
                                                                55))
  for (f in forms) {
    expect_equal(as.numeric(sum(sf::st_area(as_sfc(f, "m")))), ref,
                 tolerance = 1e-3)
  }
  expect_identical(as_sfc(w$m, "m"), sf::st_geometry(w$m$m))
  mm <- suppressWarnings(m_minimal(w$raw, w$env, steps = 4))
  if (!is.null(mm$m)) {
    expect_s3_class(as_sfc(mm, "m"), "sfc")
  }
  sc <- m_scenarios(w$raw, link_km = 100, scenarios = list(
    a = list(method = "buffer", buffer_km = 50)))
  expect_error(as_sfc(sc, "m"), "areas\\[\\[")
  # the region of an analysis can be M itself
  quiet <- function(e) suppressMessages(suppressWarnings(e))
  g <- sf::st_as_sf(sf::st_sfc(w$m$m))
  expect_equal(quiet(niche_coverage(w$raw, w$env, w$m, n_boot = 0,
                                    n_null = 0))$summary,
               quiet(niche_coverage(w$raw, w$env, g, n_boot = 0,
                                    n_null = 0))$summary)
  r <- w$env[[1]]
  expect_equal(terra::values(region_mask(w$m, r)),
               terra::values(region_mask(g, r)))
  s1 <- quiet(sample_environment(list(a = w$env), n = 100, seed = 1,
                                 keep = w$m, verbose = FALSE))
  s2 <- quiet(sample_environment(list(a = w$env), n = 100, seed = 1,
                                 keep = g, verbose = FALSE))
  expect_equal(s1$sets, s2$sets)
})

test_that("an extent is read from anything that has one", {
  w <- wf()
  e <- c(14, 20, 49, 55)
  box <- sf::st_as_sf(sf::st_as_sfc(sf::st_bbox(
    c(xmin = 14, xmax = 20, ymin = 49, ymax = 55), crs = 4326)))
  expect_equal(lonlat_window(e), e)
  expect_equal(unname(lonlat_window(box)), e)
  expect_equal(unname(lonlat_window(terra::ext(e))), e)
  expect_length(lonlat_window(w$m), 4)
  expect_identical(gbif_effort_sql(box), gbif_effort_sql(e))
  expect_equal(linking_distance(w$raw, link_km = 100, extent = box)$L, 100)
})

test_that("a linking distance and a block size are taken over", {
  w <- wf()
  L <- w$link$L
  expect_equal(delimit_m(w$raw, link_km = w$link)$linking$L, L)
  expect_equal(linking_distance(w$raw, link_km = w$m)$L, 100)
  bs <- suggest_block_size(w$env, n = 300, points = w$raw, n_null = 5)
  expect_equal(spatial_folds(w$raw, 3, bs, seed = 1),
               spatial_folds(w$raw, 3, bs$block_size_km, seed = 1))
  expect_error(link_of(list(1)), "link_km")
})

test_that("a variable selection gives the names of its best set", {
  w <- wf()
  s <- sample_environment(list(a = w$env), n = 500, seed = 1,
                          verbose = FALSE)
  vs <- suppressWarnings(select_variables(s, sizes = 2, thr_r = 1,
                                          thr_vif = 1e6,
                                          thr_r_regional = 1,
                                          thr_vif_regional = 1e6))
  best <- strsplit(best_sets(vs)$set[1], " ")[[1]]
  expect_equal(kept(vs), best)
  expect_setequal(c(kept(vs), removed(vs)), names(w$env))
  expect_equal(vars_of(vs), best)
  expect_equal(vars_of(best_sets(vs)), best)
  expect_equal(vars_of(paste(best, collapse = " ")), best)
  expect_equal(vars_of(c("a", "b")), c("a", "b"))
  expect_null(vars_of(NULL))
  expect_equal(niche_contiguity(w$raw, w$env, vars = vs)$magnitude,
               niche_contiguity(w$raw, w$env, vars = best)$magnitude)
})

test_that("a threshold table gives one threshold", {
  th <- thresholds(c(0.6, 0.7, 0.8, 0.9), c(0.1, 0.2, 0.3, 0.65))
  v <- th$threshold[th$rule == "maxSSS"]
  expect_message(expect_equal(threshold_of(th), v), "maxSSS")
  expect_equal(threshold_of(th[th$rule == "p10", ]),
               th$threshold[th$rule == "p10"])
  expect_equal(threshold_of(0.4), 0.4)
  expect_null(threshold_of(NULL))
  r <- terra::rast(nrows = 5, ncols = 5, vals = seq(0, 1, length.out = 25))
  s <- c(r, r / 2, r / 4)
  a <- suppressMessages(suitability_trend(s, 1:3, threshold = th))
  b <- suitability_trend(s, 1:3, threshold = v)
  expect_equal(terra::values(a$raster), terra::values(b$raster))
})

test_that("a fixed buffer needs no linking distance", {
  w <- wf()
  # the longest link is below the search range, so L cannot be derived
  expect_error(delimit_m(w$raw), "cannot be derived")
  m <- delimit_m(w$raw, method = "buffer", buffer_km = 60)
  expect_equal(m$linking$L_source, "unused")
  expect_equal(as.numeric(sf::st_area(m$m)), as.numeric(sf::st_area(
    delimit_m(w$raw, method = "buffer", buffer_km = 60, link_km = 100)$m)))
  expect_output(print(m), "not used by this method")
  sc <- m_scenarios(w$raw, scenarios = list(
    a = list(method = "buffer", buffer_km = 30),
    b = list(method = "adaptive_invdist")))
  expect_length(sc$areas, 2)
  # still needed where the method uses it
  expect_error(delimit_m(w$raw, method = "convex_hull"), "cannot be derived")
  expect_error(delimit_m(w$raw, method = "buffer"), "cannot be derived")
  expect_error(m_scenarios(w$raw, scenarios = list(
    a = list(method = "buffer", buffer_km = 30),
    b = list(method = "cluster_hull"))), "cannot be derived")
})

test_that("every reader of records takes a filter or thinning result", {
  w <- wf()
  q <- function(e) suppressMessages(suppressWarnings(e))
  env <- w$env
  target <- data.frame(species = rep(c("a b", "c d", "e f"), each = 100),
                       lon = rep(w$raw$decimalLongitude, length.out = 300),
                       lat = rep(w$raw$decimalLatitude, length.out = 300))
  num <- function(x) x[vapply(x, is.numeric, logical(1))]
  steps <- list(
    check_sample_size = function(P) check_sample_size(P, env,
                                                      n_predictors = 2),
    match_climate_period = function(P) match_climate_period(P,
                                                            verbose = FALSE),
    merge_occurrences = function(P) merge_occurrences(own = P),
    record_reliability = function(P) as.numeric(record_reliability(P)),
    record_ignorance = function(P) record_ignorance(
      P, env[[1]], min_records = 5)$summary,
    community_matrix = function(P) community_matrix(P, env[[1]])$Y,
    thin_by_cell = function(P) thin_by_cell(P, env[[1]]),
    thin_environment = function(P) kept(thin_environment(
      P, env, seed = 1, verbose = FALSE)),
    jitter_uncertainty = function(P) jitter_uncertainty(
      P, env, n = 2, seed = 1, verbose = FALSE)$replicates,
    uncertainty_environment = function(P) uncertainty_environment(
      P, env, verbose = FALSE)[],
    m_minimal = function(P) m_minimal(P, env, steps = 4)$extents,
    delimit_m = function(P) as.numeric(sf::st_area(delimit_m(
      P, link_km = 100)$m)),
    survey_area = function(P) survey_area(target, P)$summary,
    delimit_survey = function(P) as.numeric(sf::st_area(delimit_m(
      w$raw, link_km = 100, survey = P)$m)),
    variable_relevance = function(P) as.data.frame(variable_relevance(
      P, env, n_null = 9)),
    niche_truncation = function(P) niche_truncation(P, env)$variables)
  for (k in names(steps)) {
    for (s in c("filter", "env_thin", "dist_thin")) {
      x <- w[[s]]
      ref <- q(steps[[k]](kept(x)))
      expect_false(is.null(ref), info = k)
      expect_equal(q(steps[[k]](x)), ref, info = paste(k, s))
    }
  }
})

test_that("records as sf keep their coordinates in a returned table", {
  w <- wf()
  v <- sf::st_as_sf(w$raw, coords = c("decimalLongitude", "decimalLatitude"),
                    crs = 4326)
  same <- function(d, info) {
    xy <- guess_coords(names(d))
    expect_equal(as.numeric(d[[xy[1]]]), w$raw$decimalLongitude, info = info,
                 tolerance = 1e-6)
    expect_equal(as.numeric(d[[xy[2]]]), w$raw$decimalLatitude, info = info,
                 tolerance = 1e-6)
  }
  for (p in list(v, sf::st_transform(v, 3035), terra::vect(v))) {
    i <- class(p)[1]
    same(record_table(p), i)
    same(match_climate_period(p, verbose = FALSE), i)
    same(suppressMessages(merge_occurrences(own = p)), i)
    expect_equal(as.numeric(record_reliability(p)),
                 as.numeric(record_reliability(w$raw)))
  }
})

test_that("a survey area is read as the area it found", {
  w <- wf()
  sv <- suppressMessages(suppressWarnings(survey_area(w$raw,
                                                      link_km = w$link)))
  expect_equal(sv$settings$link_km, w$link$L)
  expect_equal(as.numeric(sum(sf::st_area(as_sfc(sv, "m")))),
               as.numeric(sum(sf::st_area(sv$area))))
  r <- suppressMessages(crop_to_m(w$env[[1]], sv))
  expect_s4_class(r, "SpatRaster")
})

test_that("later thinning is passed to the provenance of the records", {
  w <- wf()
  raw <- transform(w$raw, gbifID = seq_len(nrow(w$raw)), datasetKey = "d1")
  q <- function(e) suppressMessages(suppressWarnings(e))
  f <- q(filter_occurrences(raw, filter_settings(cc_tests = "zeros"),
                            verbose = FALSE))
  td <- q(thin_distance(f, 20, n_rep = 2))
  pv <- record_provenance(f, final = td)
  expect_equal(sum(pv$providers$retained), nrow(kept(td)))
  expect_equal(pv$providers, record_provenance(
    f, final = kept(td)$gbifID)$providers)
  td$data$gbifID <- NULL
  expect_error(record_provenance(f, final = td), "id column")
})

test_that("points without a CRS are read as longitude and latitude", {
  w <- wf()
  v <- sf::st_as_sf(w$raw, coords = c("decimalLongitude", "decimalLatitude"))
  p <- read_points(v)$points
  expect_true(terra::same.crs(p, "EPSG:4326"))
  q <- function(e) suppressMessages(suppressWarnings(e))
  expect_equal(q(m_minimal(v, w$env, steps = 4))$extents,
               q(m_minimal(w$raw, w$env, steps = 4))$extents)
  # metres cannot be degrees
  far <- sf::st_as_sf(data.frame(x = 4e6, y = 3e6), coords = c("x", "y"))
  expect_error(read_points(far), "set their CRS")
  # unless the CRS of the coordinates is stated
  expect_true(terra::same.crs(read_points(far, NULL, "EPSG:3035")$points,
                              "EPSG:3035"))
})

test_that("projected sf records come back in longitude and latitude", {
  w <- wf()
  v <- sf::st_transform(sf::st_as_sf(
    w$raw, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326),
    3035)
  xy <- as.matrix(w$raw[c("decimalLongitude", "decimalLatitude")])
  j <- jitter_uncertainty(v, w$env, n = 1, seed = 1, verbose = FALSE)
  d <- j$replicates[[1]]
  expect_equal(unname(as.matrix(d[c("lon_orig", "lat_orig")])), unname(xy),
               tolerance = 1e-6)
  # 500 m of uncertainty move a record by less than 0.01 degrees
  expect_lt(max(abs(as.matrix(d[c("lon", "lat")]) - xy)), 0.01)
  u <- uncertainty_environment(v, w$env, verbose = FALSE)
  expect_equal(unname(as.matrix(u[c("lon", "lat")])), unname(xy),
               tolerance = 1e-6)
  # inputs in different CRSs are merged in one
  a <- suppressMessages(community_matrix(list(a = v, b = w$raw),
                                         w$env[[1]]))
  b <- suppressMessages(community_matrix(list(a = w$raw, b = w$raw),
                                         w$env[[1]]))
  expect_equal(a$Y, b$Y)
  # records thinned in a projected CRS are merged in degrees
  utm <- data.frame(species = "a b", E = sf::st_coordinates(v)[, 1],
                    N = sf::st_coordinates(v)[, 2])
  td <- thin_distance(utm, 20, n_rep = 1, coords = c("E", "N"),
                      points_crs = "EPSG:3035")
  m <- suppressMessages(merge_occurrences(own = td))
  expect_equal(nrow(m), nrow(kept(td)))
  expect_true(all(m$lon > 13 & m$lon < 25))
})

test_that("an extent makes a valid polygon", {
  b <- area_in(terra::ext(14, 20, 49, 55))
  xy <- sf::st_coordinates(b)[, 1:2]
  expect_false(any(rowSums(abs(diff(xy))) == 0))
  expect_equal(xy[1, ], xy[nrow(xy), ])
  expect_gt(as.numeric(sf::st_area(b)), 0)
})

test_that("a variable with one value at the records does not hide the others", {
  r <- terra::rast(nrows = 50, ncols = 50, xmin = 0, xmax = 10, ymin = 0,
                   ymax = 10, crs = "EPSG:4326")
  xy <- terra::xyFromCell(r, 1:2500)
  env <- c(terra::setValues(r, xy[, 1]),                  # cut off at the high end
           terra::setValues(r, ifelse(xy[, 1] > 5, 1, xy[, 2] / 20)))
  names(env) <- c("cut", "one")
  set.seed(1)
  p <- data.frame(lon = runif(150, 7, 10), lat = runif(150, 0, 10))
  nt <- niche_truncation(p, env)
  v <- nt$variables
  expect_true(v$truncated_high[v$layer == "cut"])
  expect_equal(v$verdict_high[v$layer == "one"], "cannot be judged")
  out <- capture.output(print(nt))
  expect_match(grep("  Truncated:", out, value = TRUE), "cut (high end)",
               fixed = TRUE)
  expect_no_match(grep("Truncated", out, value = TRUE), "one (", fixed = TRUE)
})

test_that("records at one place are not judged as a niche", {
  w <- wf()
  same <- w$raw[rep(1, 12), ]
  expect_warning(nt <- niche_truncation(same, w$env), "only 1 cell")
  expect_output(print(nt), "too few to judge")
  expect_output(print(nt), "single value")
  expect_equal(unique(c(nt$variables$verdict_low, nt$variables$verdict_high)),
               "cannot be judged")
  expect_false(any(nt$variables$truncated_low, nt$variables$truncated_high))
  expect_equal(unique(nt$edge_stability$verdict), "cannot be judged")
  expect_output(print(nt), "Truncated: cannot be judged")
  nc <- niche_contiguity(same, w$env)
  expect_output(print(nc), "too few to judge")
  expect_false(any(grepl("lies inside", capture.output(print(nc)))))
  ma <- m_availability(w$env, same)
  expect_output(print(ma), "Nothing can be judged")
  expect_false(any(grepl("fairly evenly", capture.output(print(ma)))))
  expect_error(environmental_folds(same, w$env, 3), "only 1 different")
  expect_error(linking_stability(same, link_search = c(20, 200)),
               "at least 3")
})

test_that("a constant or missing layer is named in the error", {
  w <- wf()
  k <- w$env[[1]] * 0 + 1
  names(k) <- "snow"
  e <- c(w$env, k)
  bg <- data.frame(lon = 1, lat = 1)
  calls <- alist(
    thin_environment(w$raw, e, verbose = FALSE),
    environmental_folds(w$raw, e, 3),
    niche_contiguity(w$raw, e),
    sample_background(e, 100, method = "envstrat"),
    niche_coverage(w$raw, e, terra::ext(14, 20, 49, 55), n_boot = 0,
                   n_null = 0),
    niche_overlap(transform(w$raw, group = c("a", "b")), e, n_rep = 2,
                  n_stability = 0))
  for (cl in calls) {
    expect_error(suppressMessages(suppressWarnings(eval(cl))),
                 "snow. Leave out this layer")
  }
  expect_error(suppressMessages(niche_overlap(
    transform(w$raw, group = c("a", "b")), w$env[[1]])), "two layers")
})

test_that("an input without records is left out or named", {
  w <- wf()
  none <- w$raw[0, ]
  expect_message(m <- merge_occurrences(a = w$raw, b = none), "without records: b")
  expect_equal(unique(m$source), "a")
  expect_error(merge_occurrences(a = none), "No input has any records")
  expect_error(jitter_uncertainty(none, w$env), "No points with coordinates")
  a <- suppressMessages(community_matrix(list(a = w$raw, b = none),
                                         w$env[[1]]))
  expect_equal(a$inputs$records$with_coordinates[2], 0)
})

test_that("target records keep their columns and coordinates in any form", {
  w <- wf()
  set.seed(1)
  n <- 300
  tg <- data.frame(lon = stats::runif(n, 12, 20), lat = stats::runif(n, 48, 55),
                   count = rep(c(1, 9), n / 2), year = 2000,
                   basisOfRecord = "HUMAN_OBSERVATION")
  f <- function(x) sample_background(w$env, n = 50, method = "target_group",
                                     target = x, seed = 1)
  s <- sf::st_as_sf(tg, coords = c("lon", "lat"), crs = 4326)
  expect_equal(f(s), f(tg))
  # a thinned table in metres, with column names of its own
  p <- sf::st_transform(s, 3035)
  d <- data.frame(sf::st_drop_geometry(p), sf::st_coordinates(p))
  names(d)[names(d) %in% c("X", "Y")] <- c("east_m", "north_m")
  th <- suppressMessages(thin_distance(d, 0.001, coords = c("east_m", "north_m"),
                                       points_crs = "EPSG:3035"))
  expect_equal(nrow(f(th)), 50)
  a <- target_group_check(tg[1:60, ], tg)
  b <- target_group_check(tg[1:60, ], th)
  expect_equal(b$summary$value, a$summary$value, tolerance = 1e-6)
})

test_that("records can be filtered in any form", {
  w <- wf()
  st <- filter_settings(cc_tests = "zeros")
  f <- function(x) suppressWarnings(suppressMessages(
    filter_occurrences(x, st, verbose = FALSE)))
  n <- nrow(kept(w$filter))
  s <- sf::st_as_sf(w$raw, coords = c("decimalLongitude", "decimalLatitude"),
                    crs = 4326)
  expect_equal(nrow(kept(f(s))), n)
  expect_equal(nrow(kept(f(sf::st_transform(s, 3035)))), n)
  csv <- tempfile(fileext = ".csv")
  utils::write.csv(w$raw, csv, row.names = FALSE)
  expect_equal(nrow(kept(f(csv))), n)
  tsv <- tempfile(fileext = ".csv")                # as GBIF writes them
  utils::write.table(w$raw, tsv, sep = "\t", row.names = FALSE, quote = FALSE)
  expect_equal(nrow(kept(f(tsv))), n)
  expect_lte(nrow(kept(f(w$dist_thin))), nrow(kept(w$dist_thin)))
  expect_error(f(w$jitter), "replicates")
})

test_that("predictions of another pair of groups are named", {
  w <- wf()
  g <- transform(w$raw, group = rep(c("a", "b"), 60))
  m <- w$sim$models[[1:2]]
  expect_error(suppressMessages(niche_overlap(g, w$env, n_rep = 2,
                                              n_stability = 0,
                                              predictions = m)),
               "layer.*a, b")
})

test_that("a GBIF download is read by its path, as .csv with tabs or .zip", {
  sim <- simulate_enm_data(seed = 1, n_presence = 20)
  d <- data.frame(gbifID = 1:20, species = "Aus bus",
                  decimalLongitude = sim$presence$lon,
                  decimalLatitude = sim$presence$lat,
                  locality = rep(c("a, b", "it's \"x\""), 10))
  dir <- new_dir()
  f <- file.path(dir, "gbif.csv")
  write.table(d, f, sep = "\t", row.names = FALSE, quote = FALSE)
  expect_equal(nrow(read_any_csv(f)), 20)
  expect_equal(read_any_csv(f)$locality, d$locality)
  ref <- thin_distance(d, dist_km = 5, seed = 1)$data$kept
  expect_equal(thin_distance(f, dist_km = 5, seed = 1)$data$kept, ref)
  old <- setwd(dir)
  on.exit(setwd(old))
  skip_if(utils::zip("gbif.zip", "gbif.csv", flags = "-q") != 0, "no zip")
  expect_equal(thin_distance("gbif.zip", dist_km = 5, seed = 1)$data$kept, ref)
})

# The same map in metres, kilometres and US survey feet: only the numbers on
# its axes differ
in_units <- function(r) {
  lapply(c(m = "m", km = "km", ft = "us-ft"), function(u) {
    per <- c(m = 1, km = 1000, "us-ft" = 1200 / 3937)[[u]]
    out <- terra::rast(terra::ext(as.vector(terra::ext(r)) / per),
                       nrows = terra::nrow(r), ncols = terra::ncol(r),
                       nlyrs = terra::nlyr(r),
                       crs = paste0("+proj=laea +lat_0=52 +lon_0=18 ",
                                    "+datum=WGS84 +units=", u))
    terra::values(out) <- terra::values(r)
    names(out) <- names(r)
    out
  })
}

test_that("the unit of a projected map is read from its CRS", {
  r <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 2, ymin = 0,
                   ymax = 2, crs = "EPSG:3035", vals = 1)
  expect_equal(unname(vapply(in_units(r), unit_m, numeric(1))),
               c(1, 1000, 1200 / 3937))
  # longitude/latitude and no CRS: nothing to convert
  expect_equal(unit_m(terra::rast(crs = "EPSG:4326")), 1)
  expect_equal(unit_m(terra::rast(crs = "")), 1)
  expect_equal(unit_m("+proj=laea +units=km"), 1000)
})

# The same result on the three maps; returns that of the map in metres
same_in_units <- function(maps, f, tolerance = 1e-4) {
  out <- lapply(maps, function(e) suppressMessages(suppressWarnings(f(e))))
  expect_equal(out$km, out$m, tolerance = tolerance)
  expect_equal(out$ft, out$m, tolerance = tolerance)
  invisible(out$m)
}
unit_maps <- function() {
  in_units(terra::project(wf()$sim$env, paste(
    "+proj=laea +lat_0=52 +lon_0=18 +datum=WGS84 +units=m"), res = 20000))
}

test_that("cell sizes in km hold for a map in kilometres or feet", {
  maps <- unit_maps()
  rec <- wf()$raw[1:60, ]
  # cells of 20 km, then of 40 km
  expect_equal(same_in_units(maps, function(e) grain_sensitivity(
    rec, e, factors = c(1, 2), sizes = 1:2, size = 2, env_thin = FALSE,
    verbose = FALSE)$table$cell_km), c(20, 40))
  expect_equal(unique(same_in_units(maps, function(e) niche_scaling(
    rec, e, factors = c(1, 2), min_records = 5,
    verbose = FALSE)$table$cell_km)), c(20, 40))
  # 500 m of uncertainty touch at most the four cells around a corner
  expect_lte(max(same_in_units(maps, function(e) uncertainty_environment(
    rec, e, verbose = FALSE)$unc_cells), na.rm = TRUE), 4)
  same_in_units(maps, function(e) suggest_block_size(e, n = 200,
                                                     seed = 1)$block_size_km)
  same_in_units(maps, function(e) sampling_aggregation(rec, e,
                                                       n_null = 5)$table$cells)
})

test_that("environmental thinning works on a map in kilometres or feet", {
  maps <- unit_maps()
  rec <- wf()$raw[1:60, ]
  x_of <- function(...) kept(thin_environment(rec, ..., seed = 1,
                                              verbose = FALSE))[[2]]
  same_in_units(maps, function(e) x_of(e, radius_km = 20))
  same_in_units(maps, function(e) x_of(wf()$env, radius_km = 20,
                                       block_crs = terra::crs(e)))
})

test_that("proximity and topography hold for a map in kilometres or feet", {
  maps <- unit_maps()
  # a town in the middle: exp(-d / 50) at d km from the cell that holds it
  town <- terra::vect("POINT (18.1 52.1)", crs = "EPSG:4326")
  acc <- same_in_units(maps, function(e) terra::values(accessibility_effort(
    e, settlements = town, scale_km = 50)$layer)[, 1])
  xy <- terra::crds(maps$km, na.rm = FALSE)
  at <- xy[which.max(acc), ]
  d <- sqrt((xy[, 1] - at[1])^2 + (xy[, 2] - at[2])^2)
  ok <- !is.na(acc)
  expect_equal(acc[ok], exp(-d[ok] / 50), tolerance = 1e-6)
  # a radius of 60 km covers 28 cells of 20 km beside the one in the middle
  for (m in maps) expect_equal(sum(topo_window(m, 60, "km"), na.rm = TRUE), 28)
  # and 29 with it, where records are counted
  for (m in maps) expect_equal(sum(radius_kernel(m, 60)), 29)
  same_in_units(maps, function(e) terra::values(topo_indices(
    e[[1]] * 100, c("slope", "tri", "twi", "tpi"), radius = 60,
    radius_unit = "km")))
})

test_that("points in kilometres or feet keep their distances", {
  # a line of points 10 km apart: thinning to 15 km keeps every second one
  pts <- function(u, per) terra::vect(cbind(0:10 * 10000 / per, 0),
                                      crs = paste0("+proj=laea +lat_0=52 ",
                                                   "+lon_0=18 +units=", u))
  p <- list(pts("m", 1), pts("km", 1000), pts("us-ft", 1200 / 3937))
  for (v in p) {
    expect_equal(max(thin_distance(v, 15, n_rep = 20, seed = 1)$summary$kept),
                 6)
    # blocks of 25 km hold 2 or 3 of the points
    f <- suppressWarnings(spatial_folds(v, block_size = 25, k = 2, seed = 1))
    expect_equal(length(unique(attr(f, "block"))), 5)
  }
  jit <- lapply(p, function(v) {
    j <- jitter_uncertainty(v, uncertainty = 5000, n = 1, seed = 1,
                            verbose = FALSE)$replicates[[1]]
    terra::crds(terra::project(terra::vect(as.matrix(lonlat_of(j)[, 1:2]),
                                           crs = "EPSG:4326"), p[[1]]))
  })
  off <- sqrt((jit[[1]][, 1] - 0:10 * 10000)^2 + jit[[1]][, 2]^2)
  expect_true(all(off <= 5001) && max(off) > 500)
  expect_equal(jit[[2]], jit[[1]], tolerance = 1e-4)
  expect_equal(jit[[3]], jit[[1]], tolerance = 1e-4)
})

test_that("densities, windows and blocks hold for a map in kilometres or feet", {
  maps <- unit_maps()
  rec <- wf()$raw[1:60, ]
  p <- lapply(maps, function(e) terra::project(as_points(rec), e))
  pool <- valid_cells(maps$m)
  at <- function(f, ...) {
    out <- lapply(names(maps), function(u) f(maps[[u]], terra::crds(p[[u]])))
    expect_equal(out[[2]], out[[1]], ...)
    expect_equal(out[[3]], out[[1]], ...)
    out[[1]]
  }
  # records per km2, which sum to the number of records over a large area
  k <- at(function(e, xy) kernel_at(terra::crds(e, na.rm = FALSE), xy,
                                    rep(1, 60), 60, FALSE, unit_m(e)),
          tolerance = 1e-4)
  expect_equal(sum(k) * 400, 60, tolerance = 0.2)
  # the same share of cells lies within 100 km of a presence
  w <- at(function(e, xy) thickening_weights(e, pool, rec, 100)$w,
          tolerance = 1e-4)
  expect_true(any(w > 0))
  at(function(e, xy) with_seed(1, noise_at(e, 200, xy)), tolerance = 1e-3)
  at(function(e, xy) block_index(xy, FALSE, 100, unit = unit_m(e)))
  at(function(e, xy) window_extreme(e[[1]], 18, 52, 50), tolerance = 1e-6)
  at(function(e, xy) boot_block_ids(100, suppressMessages(
    extract_predictions(e[[1]], terra::vect(xy[1:30, ], crs = terra::crs(e)),
                        terra::vect(xy[31:60, ], crs = terra::crs(e)),
                        rescale = FALSE))))
  at(function(e, xy) terra::values(record_ignorance(
    rec, e, radius_km = 60)$raster)[, 1], tolerance = 1e-6)
  # 30 km beyond a polygon, whatever the projection for the buffer is
  poly <- terra::vect("POLYGON ((17 51, 19 51, 19 53, 17 53, 17 51))",
                      crs = "EPSG:4326")
  lon <- 19 + c(10, 25, 35, 60) / (111.32 * cos(52 * pi / 180))
  for (e in maps) {
    z <- range_membership(lon, rep(52, 4), rep(TRUE, 4), poly,
                          list(range_crs = terra::crs(e),
                               range_buffer_km = 30))
    expect_equal(z$zone, c(TRUE, TRUE, FALSE, FALSE))
  }
  # M is drawn in metres, so its projection must be
  expect_s3_class(suppressMessages(delimit_m(rec, link_km = 100,
                                             crs = terra::crs(maps$m))),
                  "m_area")
  expect_error(delimit_m(rec, link_km = 100, crs = terra::crs(maps$km)),
               "projection in metres; its unit is 1000 m")
})

test_that("kept() gives the set that the printout suggests, not the smallest", {
  w <- wf()
  third <- terra::init(w$env[[1]], c(0, 3, 1, 9, 2, 7, 5)) # no gradient
  names(third) <- "third"
  env <- c(w$env, third)
  s <- sample_environment(list(a = env), n = 500, seed = 1,
                          verbose = FALSE)
  vs <- suppressWarnings(select_variables(s, sizes = 2:3, thr_r = 1,
                                          thr_vif = 1e6,
                                          thr_r_regional = 1,
                                          thr_vif_regional = 1e6))
  expect_length(kept(vs), 3)
  said <- paste(recommend_sets(vs, print = FALSE), collapse = " ")
  expect_match(said, paste0("Suggested set: ", paste(kept(vs), collapse = " "),
                            " (3 variables"), fixed = TRUE)
  expect_equal(vars_of(best_sets(vs)), kept(vs))
  # one size asked for: the best set of that size
  expect_length(vars_of(best_sets(vs, size = 2)), 2)
})
