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
