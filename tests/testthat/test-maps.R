mp_land <- function() {
  sf::st_as_sf(data.frame(id = 1:2, wkt = c(
    "POLYGON ((0 40, 10 40, 10 50, 0 50, 0 40))",
    "POLYGON ((10 40, 20 40, 20 50, 10 50, 10 40))")), wkt = "wkt",
    crs = 4326)
}
mp_rast <- function(crs = "EPSG:4326") {
  r <- terra::rast(nrows = 20, ncols = 30, xmin = 5, xmax = 15, ymin = 42,
                   ymax = 48, crs = "EPSG:4326")
  r <- terra::init(r, "x")
  names(r) <- "v"
  if (crs != "EPSG:4326") r <- terra::project(r, crs)
  r
}
paths_of <- function(p) Filter(function(l) inherits(l$geom, "GeomPath") &&
                                 !inherits(l$geom, "GeomSf"), p$layers)

test_that("map_borders adds borders to the maps and removes them again", {
  r <- mp_rast()
  old <- map_borders(NULL)
  on.exit(map_borders(old))
  expect_length(paths_of(plot_map(r)), 0)
  map_borders(mp_land())
  p <- plot_map(r)
  b <- paths_of(p)
  expect_length(b, 1)
  # clipped to the map; the border between the two countries is at 10 degrees
  d <- b[[1]]$data
  expect_true(all(d$x >= 5 & d$x <= 15 & d$y >= 42 & d$y <= 48))
  expect_true(any(abs(d$x - 10) < 1e-9))
  # the other maps of preENM follow
  ens <- ensemble_models(c(a = r / 20, b = r / 25))
  expect_length(paths_of(plot_ensemble(ens, type = "ensemble")), 1)
  # the former setting is returned, so that it can be put back
  was <- map_borders(NULL)
  expect_false(is.null(was))
  expect_length(paths_of(plot_map(r)), 0)
  expect_error(map_borders(5), "land")
})

test_that("borders follow the projection of the map", {
  old <- map_borders(mp_land())
  on.exit(map_borders(old))
  r <- mp_rast("EPSG:3035")
  d <- paths_of(plot_map(r))[[1]]$data
  e <- as.vector(terra::ext(r))
  expect_true(all(d$x >= e[1] - 1 & d$x <= e[2] + 1))
  # 10 degrees east is the central meridian of EPSG:3035 (x = 4321000)
  expect_true(any(abs(d$x - 4321000) < 1))
})

test_that("plot_map draws layers, points, classes and differences", {
  r <- mp_rast()
  p <- plot_map(c(r, r * 2), title = "T", legend = "L")
  expect_s3_class(p, "ggplot")
  expect_equal(p$labels$title, "T")
  expect_equal(nlevels(p$data$layer), 2)
  pts <- data.frame(lon = c(6, 12), lat = c(45, 46), g = c("a", "b"))
  q <- plot_map(r, points = pts, group = "g")
  g <- Filter(function(l) inherits(l$geom, "GeomPoint"), q$layers)[[1]]
  expect_equal(nrow(g$data), 2)
  # points beyond the map are left out
  o <- plot_map(r, points = rbind(pts, data.frame(lon = 60, lat = 45,
                                                  g = "c")))
  g <- Filter(function(l) inherits(l$geom, "GeomPoint"), o$layers)[[1]]
  expect_equal(nrow(g$data), 2)
  # several sets of points: one panel each
  s <- plot_map(r, points = list(two = pts, one = pts[1, ]))
  g <- Filter(function(l) inherits(l$geom, "GeomPoint"), s$layers)
  expect_equal(unname(vapply(g, function(l) nrow(l$data), 1L)), 2:1)
  expect_equal(unname(vapply(g, function(l)
    as.character(l$data$layer[1]), "")), c("two", "one"))
  expect_equal(levels(s$data$layer), c("two", "one"))
  expect_error(plot_map(r, points = list(pts, pts)), "name")
  # a difference map is centred on zero
  d <- plot_map(r - 9, type = "difference")
  lim <- d$scales$get_scales("fill")$limits
  expect_equal(lim[1], -lim[2])
  # layers in their own units
  s <- plot_map(c(r, r * 100), common = FALSE)
  expect_length(s, 2)
  k <- terra::classify(r, cbind(c(0, 10), c(10, 20), c(1, 2)))
  levels(k) <- data.frame(id = 1:2, class = c("west", "east"))
  names(k) <- "class"
  expect_s3_class(plot_map(k), "ggplot")
  f <- tempfile(fileext = ".png")
  expect_message(plot_map(r, file = f), "Saved")
  expect_true(file.exists(f))
  expect_error(plot_map("x"), "SpatRaster")
  expect_error(plot_map(r * NA), "no cell")
})

test_that("plot_filter_results maps the records by outcome", {
  occ <- make_fake_gbif()
  res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
                            verbose = FALSE)
  p <- plot_filter_results(res, type = "before")
  n <- sum(!is.na(res$data$reason) & res$data$reason != "duplicate" &
             !is.na(suppressWarnings(as.numeric(
               res$data$decimalLongitude))))
  pts <- Filter(function(l) inherits(l$geom, "GeomPoint"), p$layers)
  # the records that stay lie below, the removed ones above
  expect_equal(nrow(pts[[1]]$data), nrow(kept(res)))
  expect_equal(nrow(pts[[2]]$data), n)
  lab <- levels(pts[[2]]$data$outcome)
  top <- sort(table(res$data$reason[res$data$reason != "duplicate"]),
              decreasing = TRUE)
  expect_match(lab[1], names(top)[1], fixed = TRUE)
  expect_match(lab[1], as.character(top[[1]]))
  few <- plot_filter_results(res, type = "before", n_reasons = 2)
  pf <- Filter(function(l) inherits(l$geom, "GeomPoint"), few$layers)
  expect_equal(nlevels(pf[[2]]$data$outcome), 3)
  k <- plot_filter_results(res, type = "after")
  pk <- Filter(function(l) inherits(l$geom, "GeomPoint"), k$layers)
  expect_equal(nrow(pk[[1]]$data), nrow(kept(res)))
  expect_error(plot_filter_results(occ), "filter_occurrences")
})

test_that("plot_map draws cells in grey where asked", {
  r <- terra::rast(nrows = 2, ncols = 3, xmin = 0, xmax = 3, ymin = 0, ymax = 2,
                   crs = "EPSG:4326", vals = c(1:5, NA))
  p <- plot_map(r, grey = r > 3)
  expect_equal(nrow(p$data), 5)              # the empty cell stays empty
  expect_equal(p$data$value, c(1, 2, 3, NA, NA))
  fill <- ggplot2::layer_data(p, 1)$fill
  expect_equal(toupper(fill[4:5]), rep("#D2D2D0", 2))
  expect_false(any(toupper(fill[1:3]) == "#D2D2D0"))
  # one mask per layer, also in separate panels
  q <- plot_map(c(r, r * 2), grey = c(r > 3, r > 4))
  expect_equal(as.vector(tapply(is.na(q$data$value), q$data$layer, sum)),
               c(2, 1))
  expect_error(plot_map(r, grey = terra::aggregate(r, 2)), "grid of `x`")
})

test_that("the base map of nearly the whole world keeps its continents", {
  sq <- function(x, y) sf::st_polygon(list(cbind(x + c(0, 10, 10, 0, 0),
                                                 y + c(0, 0, 10, 10, 0))))
  land <- sf::st_sfc(sq(-100, 30), sq(0, 40), sq(110, -30), crs = 4326)
  for (w in c(40, 120, 179)) {
    b <- basemap(land, c(-w, w), c(-60, 80), 4326)
    expect_equal(nrow(b), sum(c(-100, 0, 110) < w & c(-90, 10, 120) > -w))
  }
  area <- sum(sf::st_area(sf::st_set_crs(b, NA)))
  expect_equal(as.numeric(area), 300)
})

test_that("the other maps draw the borders of map_borders() too", {
  sim <- simulate_enm_data(seed = 1, n_presence = 400)
  west <- terra::as.polygons(terra::ext(14, 18, 49, 55), crs = "EPSG:4326")
  east <- terra::as.polygons(terra::ext(18, 24, 49, 55), crs = "EPSG:4326")
  two <- rbind(west, east)
  old <- map_borders(NULL)
  on.exit(map_borders(old), add = TRUE)
  p <- sim$presence[c("lon", "lat")]
  a <- suppressMessages(survey_area(p))
  inside <- p[p$lon < 18, ]
  nt <- suppressMessages(niche_truncation(
    inside, terra::crop(sim$env, west),
    projections = list(all = sim$env)))
  rem <- suppressMessages(truncation_remedy(nt, inside, sim$env, west))
  rec <- data.frame(p, species = rep(c("a", "b"), 200),
                    date = rep(1:20, 20))
  cm <- suppressMessages(community_matrix(
    rec, terra::aggregate(sim$env[[1]], 6), completeness = "chao",
    min_records = 1))
  tr <- biotic_velocity(c(sim$env[[1]], sqrt(sim$env[[1]])), times = c(0, 100))
  draw <- function() list(
    plot_survey_area(a), plot_truncation_remedy(rem),
    plot_community_matrix(cm), plot_biotic_velocity(tr, type = "track"))
  n <- function(p) length(p$layers)
  before <- vapply(draw(), n, 1L)
  # a third line crosses the small window around the track
  centre <- terra::as.polygons(terra::ext(20.3, 24, 49, 55), crs = "EPSG:4326")
  map_borders(rbind(two, centre))
  after <- draw()
  # the borders bring no axis titles with them
  g <- ggplot2::ggplotGrob(after[[1]])
  labs <- g$grobs[grepl("^[xy]lab", g$layout$name)]
  expect_true(all(vapply(labs, inherits, TRUE, "zeroGrob")))
  expect_equal(vapply(after, n, 1L), before + 1L)
  for (g in after) expect_no_error(ggplot2::ggplotGrob(g))
})
