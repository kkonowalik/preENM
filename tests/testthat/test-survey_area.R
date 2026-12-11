# The survey area of a target group

test_that("the survey area covers the clusters of the target group", {
  set.seed(1)
  west <- data.frame(lon = runif(300, 10, 14), lat = runif(300, 48, 52))
  east <- data.frame(lon = c(20, 21), lat = c(50, 50.5))
  sv <- survey_area(rbind(west, east), link_km = 100, thin_km = 5)
  expect_s3_class(sv, "survey_area")
  # every record inside; the isolated pair is not joined to the west
  p <- sf::st_transform(sf::st_as_sf(rbind(west, east),
                                     coords = c("lon", "lat"), crs = 4326),
                        sv$settings$crs)
  expect_true(all(lengths(sf::st_intersects(p, sv$area)) > 0))
  expect_equal(sv$summary$n_clusters, 2)
  # cluster mean distance: the two records d apart each get a radius d;
  # two discs of radius d whose centres are d apart cover
  # d^2 (4 pi / 3 + sqrt(3) / 2)
  g <- sf::st_geometry(p)
  d <- as.numeric(sf::st_distance(g[301], g[302])) / 1000
  mid <- sf::st_centroid(sf::st_union(g[301:302]))
  near <- sf::st_buffer(mid, 1.6 * d * 1000)
  a_pair <- geom_area(safe_intersection(sv$area, near)) / 1e6
  expect_equal(a_pair, d^2 * (4 * pi / 3 + sqrt(3) / 2), tolerance = 0.02)
  # focal records are evidence of survey
  focal <- data.frame(lon = c(16, 16.2), lat = c(45, 45.1))
  sf2 <- survey_area(west, focal = focal, link_km = 100, thin_km = 5)
  pf <- sf::st_transform(sf::st_as_sf(focal, coords = c("lon", "lat"),
                                      crs = 4326), sf2$settings$crs)
  expect_true(all(lengths(sf::st_intersects(pf, sf2$area)) > 0))
  expect_equal(sf2$summary$n_focal, 2)
  expect_output(print(sf2), "IN SHORT")
  expect_output(print(sf2), "fuzzySim")
})

test_that("methods, few records, plots and use as M", {
  set.seed(2)
  band <- data.frame(lon = runif(200, 10, 16), lat = runif(200, 50, 50.4))
  a <- survey_area(band, link_km = 100, thin_km = 5)
  w <- survey_area(band, method = "adaptive_width", link_km = 100,
                   thin_km = 5)
  expect_lt(w$summary$area_km2, a$summary$area_km2)
  few <- survey_area(band[1:8, ], link_km = 100, thin_km = 5)
  expect_output(print(few), "little evidence")
  expect_s3_class(plot_survey_area(a), "ggplot")
  m <- delimit_m(band, link_km = 100, thin_km = 5)
  expect_s3_class(plot_survey_area(a, m = m), "ggplot")
  png <- tempfile(fileext = ".png")
  plot_survey_area(a, file = png)
  expect_true(file.exists(png))
  expect_error(plot_survey_area(m), "survey_area")
  # a survey_area object as `survey`
  mm <- delimit_m(band, link_km = 100, thin_km = 5, survey = w)
  expect_equal(mm$survey$source, "survey_area object")
  expect_lte(geom_area(mm$m), geom_area(w$area) + 1)
})
