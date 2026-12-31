# The survey area of a target group

test_that("the survey area covers the clusters of the target group", {
  skip_on_cran()
  set.seed(1)
  west <- data.frame(lon = runif(300, 10, 14), lat = runif(300, 48, 52))
  east <- data.frame(lon = c(20, 21), lat = c(50, 50.5))
  sv <- survey_area(rbind(west, east), method = "adaptive", link_km = 100,
                    thin_km = 5)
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
  sf2 <- survey_area(west, focal = focal, method = "adaptive",
                     link_km = 100, thin_km = 5)
  pf <- sf::st_transform(sf::st_as_sf(focal, coords = c("lon", "lat"),
                                      crs = 4326), sf2$settings$crs)
  expect_true(all(lengths(sf::st_intersects(pf, sf2$area)) > 0))
  expect_equal(sf2$summary$n_focal, 2)
  expect_output(print(sf2), "IN SHORT")
  expect_output(print(sf2), "fuzzySim")
  expect_output(print(sf2), "one cluster")
})

test_that("local spacing: radii to the k-th record, isolated records small", {
  skip_on_cran()
  # a square lattice of 20 km: the 5th nearest record of an inner record is
  # at sqrt(2) * 20 km; a record 500 km away is isolated
  g <- expand.grid(x = (0:9) * 2e4, y = (0:9) * 2e4)
  x <- c(g$x, 5e5)
  y <- c(g$y, 5e5)
  r <- preENM:::spacing_radii(x, y, k = 5, max_km = 100)
  inner <- which(g$x > 0 & g$x < 18e4 & g$y > 0 & g$y < 18e4)
  expect_equal(r[inner], rep(sqrt(2) * 2e4, length(inner)))
  expect_equal(r[length(r)], 0)
  # in survey_area: dense west kept, the sparse east only as small circles
  set.seed(3)
  west <- data.frame(lon = runif(400, 10, 13), lat = runif(400, 48, 51))
  east <- data.frame(lon = c(16, 17.5, 19), lat = c(49, 50, 48.5))
  sv <- survey_area(rbind(west, east), link_km = 100, thin_km = 5,
                    min_km = 2)
  expect_equal(sv$settings$method, "spacing")
  expect_equal(sv$summary$singletons, 3)
  box_e <- sf::st_transform(sf::st_sfc(sf::st_polygon(list(rbind(
    c(15, 47), c(20, 47), c(20, 52), c(15, 52), c(15, 47)))), crs = 4326),
    sv$settings$crs)
  expect_lt(geom_area(safe_intersection(sv$area, box_e)) / 1e6,
            3 * pi * 2^2 * 1.05)
  # the area reaches beyond the records only by about the local spacing
  ad <- survey_area(rbind(west, east), method = "adaptive", link_km = 100,
                    thin_km = 5)
  expect_lt(sv$summary$area_km2, ad$summary$area_km2 * 0.7)
  expect_output(print(sv), "isolated")
})

test_that("methods, few records, plots and use as M", {
  skip_on_cran()
  set.seed(2)
  band <- data.frame(lon = runif(200, 10, 16), lat = runif(200, 50, 50.4))
  a <- survey_area(band, method = "adaptive", link_km = 100, thin_km = 5)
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

test_that("points in any form give longitude and latitude", {
  d <- data.frame(lon = c(10, 11, NA), lat = c(50, 51, 52))
  expect_message(ll <- preENM:::lonlat_of(d), "no coordinates")
  expect_equal(unname(ll), cbind(c(10, 11), c(50, 51)))
  # sf without a CRS: taken to be longitude and latitude already
  s0 <- sf::st_as_sf(d[1:2, ], coords = c("lon", "lat"))
  expect_equal(unname(preENM:::lonlat_of(s0)), cbind(c(10, 11), c(50, 51)))
  # projected sf: back to longitude and latitude
  s3 <- sf::st_transform(sf::st_set_crs(s0, 4326), 3035)
  expect_equal(unname(preENM:::lonlat_of(s3)), cbind(c(10, 11), c(50, 51)),
               tolerance = 1e-6)
  # survey_area() and delimit_m(survey = ) take such points
  set.seed(5)
  tg <- data.frame(lon = runif(100, 10, 12), lat = runif(100, 49, 51))
  sv <- survey_area(sf::st_as_sf(tg, coords = c("lon", "lat")),
                    link_km = 100, thin_km = 5)
  expect_s3_class(sv, "survey_area")
})

test_that("the legend has no entry for a species without records", {
  set.seed(1)
  target <- data.frame(lon = runif(60, 14, 18), lat = runif(60, 49, 51))
  labels <- function(p) {
    b <- ggplot2::ggplot_build(p)
    b$plot$scales$get_scales("colour")$get_labels()
  }
  alone <- plot_survey_area(survey_area(target))
  expect_length(labels(alone), 1)
  expect_match(labels(alone), "Target group (60", fixed = TRUE)
  both <- plot_survey_area(survey_area(target, focal = target[1:5, ] + 0.3))
  expect_length(labels(both), 2)
})
