test_that("coverage increases with n and saturates; n stable across seeds", {
  skip_on_cran()
  sim <- simulate_enm_data(seed = 1)
  ns <- c(100, 250, 500, 1000, 2500, 4000)
  recs <- vapply(1:3, function(s) {
    bs <- background_sufficiency(sim$env, ns = ns, n_rep = 4,
                                 total_bins = 400, seed = s)
    cv <- bs$summary$coverage
    expect_true(all(diff(cv) >= -1e-9))          # monotonic
    expect_gt(cv[length(cv)], 0.99)              # saturates
    expect_lt(cv[1], 0.5)
    expect_true(bs$saturated)
    expect_true(all(diff(bs$summary$ks_max) < 0.02))
    bs$recommended_n
  }, numeric(1))
  expect_equal(length(unique(recs)), 1)
  expect_equal(recs[1], 2500)
})

test_that("a biased background covers less and does not converge", {
  sim <- simulate_enm_data(seed = 1)
  ef <- terra::init(sim$env[[1]], "x")
  ef <- (ef - terra::global(ef, "min")[[1]])^3
  b <- background_sufficiency(sim$env, ns = c(250, 1000, 2500), n_rep = 2,
                              total_bins = 400, seed = 1, method = "effort",
                              effort = ef, effort_floor = 0)
  u <- background_sufficiency(sim$env, ns = c(250, 1000, 2500), n_rep = 2,
                              total_bins = 400, seed = 1)
  expect_true(all(b$summary$coverage < u$summary$coverage))
  expect_gt(min(b$summary$ks_max), 0.2)
  expect_equal(b$settings$method, "effort")
  expect_output(print(b), "biased on purpose")
})

test_that("not saturated within the range is reported; print and plot", {
  sim <- simulate_enm_data(seed = 1)
  bs <- background_sufficiency(sim$env, ns = c(50, 100, 200), n_rep = 2,
                               total_bins = 400, seed = 1,
                               n_presences = 100)
  expect_false(bs$saturated)
  expect_output(print(bs), "has not saturated")
  expect_output(print(bs), "per presence")
  expect_s3_class(plot_background_sufficiency(bs), "ggplot")
  # nothing is marked as enough, and the axis shows round numbers
  p <- plot_background_sufficiency(bs)
  expect_match(p$labels$subtitle, "still rises")
  expect_false(any(vapply(p$layers, function(l)
    inherits(l$geom, "GeomVline"), TRUE)))
  x <- 10^log10(c(500, 5000))
  expect_equal(whole_number(x), c("500", "5 000"))
  expect_equal(p$scales$get_scales("x")$labels(x), c("500", "5 000"))
  f <- tempfile(fileext = ".png")
  plot_background_sufficiency(bs, file = f)
  expect_true(file.exists(f))
  expect_error(background_sufficiency(sim$env, ns = 100), "two")
})

test_that("the n that represents nearly the whole area is given as a rule", {
  sim <- simulate_enm_data(seed = 1)
  bs <- background_sufficiency(sim$env, ns = c(50, 200, 800, 2500), n_rep = 3,
                               total_bins = 400, seed = 1)
  s <- bs$summary
  expect_equal(bs$n_area, s$n[which(s$coverage_area >= 0.99)[1]])
  lower <- background_sufficiency(sim$env, ns = c(50, 200, 800, 2500),
                                  n_rep = 3, total_bins = 400, seed = 1,
                                  area_share = 0.9)
  expect_lte(lower$n_area, bs$n_area)
  expect_output(print(lower), "90%")
  few <- background_sufficiency(sim$env, ns = c(20, 40), n_rep = 2,
                                total_bins = 400, seed = 1)
  expect_true(is.na(few$n_area))
  expect_output(print(few), "No n tested")
  # not saturated, but the rule is met: the line marks it
  few$n_area <- 40
  p <- plot_background_sufficiency(few)
  expect_match(p$labels$subtitle, "99% of the area")
  expect_error(background_sufficiency(sim$env, ns = c(20, 40),
                                      area_share = 2), "area_share")
})

test_that("background sets differ less as n grows, not at all with every cell", {
  sim <- simulate_enm_data(seed = 1)
  all_cells <- sum(!is.na(terra::values(sim$env[[1]], mat = FALSE)))
  bs <- suppressMessages(background_sufficiency(
    sim$env, ns = c(100, 1000, all_cells + 10), n_rep = 3, total_bins = 400,
    seed = 1))
  s <- bs$summary
  expect_true(all(diff(s$set_difference) < 0))
  expect_true(all(diff(s$set_overlap) > 0))
  # every draw takes every cell: identical sets
  expect_equal(s$set_overlap[nrow(s)], 1)
  expect_equal(s$set_difference[nrow(s)], 0)
  one <- background_sufficiency(sim$env, ns = c(100, 500), n_rep = 1,
                                total_bins = 400, seed = 1)
  expect_true(all(is.na(one$summary$set_difference)))
})

test_that("a small raster with one size left is reported as such", {
  sim <- simulate_enm_data(seed = 1)
  r <- terra::aggregate(sim$env, 6)
  x <- suppressMessages(background_sufficiency(r, n_rep = 2))
  expect_equal(nrow(x$summary), 1)
  expect_true(is.na(x$saturated))
  expect_output(print(x), "cannot be judged")
  expect_s3_class(plot_background_sufficiency(x), "ggplot")
})

test_that("a GBIF effort table as target group is recognised, also as a file", {
  sim <- simulate_enm_data(seed = 1)
  tab <- data.frame(lat_bin = 450:455, lon_bin = 100:105, n_records = 1:6)
  f <- tempfile(fileext = ".csv")
  utils::write.csv(tab, f, row.names = FALSE)
  for (x in list(tab, f)) {
    expect_error(sample_background(sim$env, n = 50, method = "target_group",
                                   target = x), "gbif_effort_rasters")
  }
})
