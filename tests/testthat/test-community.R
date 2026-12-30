# A 4 x 4 grid with known visits (internal to these tests)
cm_grid <- function() {
  terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4,
              crs = "EPSG:4326")
}
cm_visits <- function(lon, lat, visits) {
  # visits: list of character vectors, the species seen on each visit
  do.call(rbind, lapply(seq_along(visits), function(v) {
    data.frame(species = visits[[v]], lon = lon, lat = lat,
               eventDate = sprintf("2021-05-%02d", v),
               stringsAsFactors = FALSE)
  }))
}

test_that("completeness of a cell has the known Chao2 and slope values", {
  # 4 visits: A on all four, B and C on one, D on two
  d <- cm_visits(0.5, 3.5, list(c("A", "B"), c("A", "D"), c("A", "C", "D"),
                                "A"))
  cm <- community_matrix(d, cm_grid(), min_records = 5, threshold = 0.5)
  cl <- cm$cells
  expect_equal(nrow(cl), 1)
  expect_equal(cl$n_visits, 4)
  expect_equal(cl$n_species, 4)
  # S_est = 4 + 3/4 * 2 * 1 / (2 * (1 + 1)) = 4.375
  expect_equal(cl$completeness, 4 / 4.375)
  sl <- community_matrix(d, cm_grid(), min_records = 5, threshold = 0.5,
                         completeness = "slope")
  # 8 species-visits, 2 of species seen once: 1 - 2 / 8
  expect_equal(sl$cells$completeness, 0.75)
})

test_that("the matrix keeps complete cells only, with 1s and 0s", {
  g <- cm_grid()
  full <- rep(list(c("A", "B")), 6)          # 6 visits, both every time
  d <- rbind(cm_visits(0.5, 3.5, full),       # complete, A and B
             cm_visits(1.5, 3.5, rep(list("A"), 6)),  # complete, A only
             cm_visits(2.5, 3.5, list(c("A", "B", "C"))))  # one visit
  cm <- community_matrix(d, g, min_records = 5, min_presences = 1)
  expect_equal(nrow(cm$Y), 2)
  expect_equal(colnames(cm$Y), c("A", "B", "C"))
  expect_equal(unname(cm$Y[, "A"]), c(1L, 1L))
  expect_equal(unname(cm$Y[, "B"]), c(1L, 0L))
  expect_equal(unname(cm$Y[, "C"]), c(0L, 0L))
  # the cell visited once cannot be judged
  expect_true(is.na(cm$cells$completeness[cm$cells$n_visits == 1]))
  expect_equal(cm$sites$x, c(0.5, 1.5))
  sp <- cm$species
  expect_equal(sp$cells[sp$species == "C"], 1)
  expect_equal(sp$presences[sp$species == "C"], 0)
  expect_output(print(cm), "Warning: fewer than 1 presences|IN SHORT")
  # the cell of C kept on purpose, with its reason
  k <- community_matrix(d, g, min_records = 5, keep_cells_with = "C",
                        min_presences = 1)
  expect_equal(nrow(k$Y), 3)
  expect_equal(k$sites$reason[3], "kept for C")
  expect_equal(unname(k$Y[3, ]), c(1L, 1L, 1L))
  expect_output(print(k), "not backed by a complete")
  # sites where every species is assumed absent
  a <- community_matrix(d, g, min_records = 5, min_presences = 1,
                        absence_sites = data.frame(lon = 3.5, lat = 0.5))
  expect_equal(unname(a$Y[3, ]), c(0L, 0L, 0L))
  expect_equal(a$sites$reason[3], "assumed absent")
  expect_output(print(a), "towards positive")
  # the sensitivity table loses sites as the threshold rises
  expect_true(all(diff(cm$sensitivity$sites) <= 0))
  expect_error(community_matrix(d, g, species = "Z"), "No records of")
  expect_error(community_matrix(d, g, threshold = 2), "threshold")
})

test_that("several inputs and files are merged, duplicates counted once", {
  g <- cm_grid()
  d1 <- cm_visits(0.5, 3.5, rep(list(c("A", "B")), 6))
  d2 <- rbind(d1[1:4, ], cm_visits(1.5, 3.5, rep(list("A"), 6)))
  cm <- community_matrix(list(first = d1, second = d2), g, min_records = 5,
                         min_presences = 1)
  r <- cm$inputs$records
  expect_equal(r$input, c("first", "second"))
  expect_equal(r$duplicates_removed, c(0L, 4L))
  expect_equal(sum(cm$cells$n_records), 12 + 6)
  expect_output(print(cm), "2 inputs merged; 4 duplicate")
  # repeats within one input are kept (e.g. two specimens of one visit)
  one <- community_matrix(rbind(d1, d1[1, ]), g, min_records = 5)
  expect_equal(one$cells$n_records, 13)
  # files: a CSV and a tab-delimited GBIF-like table
  f1 <- tempfile(fileext = ".csv")
  utils::write.csv(d1, f1, row.names = FALSE)
  f2 <- tempfile(fileext = ".csv")
  gb <- data.frame(gbifID = seq_len(nrow(d2)), species = d2$species,
                   decimalLongitude = d2$lon, decimalLatitude = d2$lat,
                   eventDate = d2$eventDate)
  utils::write.table(gb, f2, sep = "\t", row.names = FALSE, quote = FALSE)
  ff <- community_matrix(c(f1, f2), g, min_records = 5, min_presences = 1)
  expect_equal(ff$inputs$records$duplicates_removed, c(0L, 4L))
  expect_equal(unname(ff$Y), unname(cm$Y))
})

test_that("a reference group sets completeness, not the columns", {
  g <- cm_grid()
  d <- cm_visits(0.5, 3.5, rep(list("A"), 6))
  # the reference adds singletons: the inventory looks less complete
  ref <- cm_visits(0.5, 3.5, list("X1", "X2", "X3", "X4", "A", "A"))
  cm <- community_matrix(d, g, reference = ref, min_records = 5,
                         threshold = 0.5, min_presences = 1)
  expect_equal(colnames(cm$Y), "A")
  expect_lt(cm$cells$completeness, 1)
  expect_equal(cm$cells$n_species, 5)
})

test_that("plots and files of a community matrix", {
  g <- cm_grid()
  d <- rbind(cm_visits(0.5, 3.5, rep(list(c("A", "B")), 6)),
             cm_visits(1.5, 3.5, rep(list("A"), 6)),
             cm_visits(2.5, 3.5, list("A")))
  cm <- community_matrix(d, g, min_records = 5, min_presences = 1)
  expect_s3_class(plot_community_matrix(cm), "ggplot")
  expect_s3_class(plot_community_matrix(cm, type = "threshold"), "ggplot")
  f <- write_community_matrix(cm, tempfile("cm"))
  expect_true(all(file.exists(f)))
  y <- utils::read.csv(f[1], check.names = FALSE)
  expect_equal(names(y), c("site", "A", "B"))
  expect_equal(nrow(y), 2)
})

test_that("a matrix without sites says so and is not handed on", {
  r <- cm_grid()
  one <- cm_visits(0.5, 0.5, list("a", "b"))
  cm <- community_matrix(one, r)
  expect_equal(nrow(cm$Y), 0)
  txt <- paste(utils::capture.output(print(cm)), collapse = " ")
  expect_match(txt, "The matrix is empty")
  expect_no_match(txt, "Hmsc recovered niches")
  env <- terra::init(r, "x")
  names(env) <- "east"
  expect_error(to_hmsc(cm, env), "no sites")
})
