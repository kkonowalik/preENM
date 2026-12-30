hm_case <- function() {
  set.seed(1)
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 40,
                   ymax = 50, crs = "EPSG:4326")
  env <- c(terra::init(r, "x"), terra::init(r, "y"))
  names(env) <- c("east", "north")
  xy <- terra::xyFromCell(r, 1:100)
  rec <- do.call(rbind, lapply(1:100, function(k) {
    sp <- c("sp_a", if (xy[k, 1] < 6) "sp_b", if (xy[k, 2] > 45) "sp_c")
    v <- rep(1:6, each = length(sp))
    data.frame(species = rep(sp, 6), lon = unname(xy[k, 1]),
               lat = unname(xy[k, 2]), eventDate = paste0("2020-01-0", v))
  }))
  list(r = r, env = env, cm = community_matrix(rec, r, min_records = 5))
}

test_that("to_hmsc gives Y, XData at the sites, km coordinates and folds", {
  h <- hm_case()
  hm <- to_hmsc(h$cm, h$env, folds = function(s) ifelse(s$x < 5, 1L, 2L),
                spatial = "nngp")
  expect_equal(nrow(hm$Y), 100)
  expect_equal(rownames(hm$Y), rownames(hm$XData))
  # predictor values are those at the cell centres
  expect_equal(hm$XData$east, h$cm$sites$x)
  expect_equal(hm$XData$north, h$cm$sites$y)
  expect_equal(deparse(hm$XFormula), "~east + north")
  expect_equal(hm$partition, ifelse(h$cm$sites$x < 5, 1L, 2L))
  # km coordinates: the distance between two sites as on the globe
  d_km <- sqrt(sum((unlist(hm$sData[1, ]) - unlist(hm$sData[100, ]))^2))
  p <- terra::vect(as.matrix(h$cm$sites[c(1, 100), c("x", "y")]),
                   crs = "EPSG:4326")
  d_true <- terra::distance(p)[1] / 1000
  expect_equal(d_km, d_true, tolerance = 0.01)
  expect_output(print(hm), "IN SHORT")
  expect_error(to_hmsc(h$cm, h$env, folds = 1:3), "one fold per site")
  expect_error(to_hmsc(list(), h$env), "community_matrix")
  f2 <- to_hmsc(h$cm, h$env, formula = ~ poly(east, 2, raw = TRUE))
  expect_equal(deparse(f2$XFormula), "~poly(east, 2, raw = TRUE)")
})

test_that("projected coordinates in metres become km", {
  h <- hm_case()
  rp <- terra::project(h$r, "EPSG:3035")
  envp <- terra::project(h$env, rp)
  pres <- terra::project(terra::vect(as.matrix(h$cm$sites[c("x", "y")]),
                                     crs = "EPSG:4326"), "EPSG:3035")
  set.seed(2)
  xy <- terra::crds(pres)
  rec <- do.call(rbind, lapply(seq_len(nrow(xy)), function(k) {
    data.frame(species = "sp_a", x = unname(xy[k, 1]), y = unname(xy[k, 2]),
               eventDate = paste0("2020-01-0", 1:6))
  }))
  cm <- community_matrix(rec, rp, min_records = 5, coords = c("x", "y"),
                         points_crs = "EPSG:3035", min_presences = 1)
  hm <- to_hmsc(cm, envp, spatial = "none")
  expect_equal(hm$sData$x, cm$sites$x[match(rownames(hm$sData),
                                            cm$sites$site)] / 1000)
})

test_that("hmsc_maps puts the mean of the posterior samples in the cells", {
  h <- hm_case()
  hm <- to_hmsc(h$cm, h$env, spatial = "none")
  g <- hmsc_grid(hm, h$env)
  expect_equal(length(g$cells), 100)
  expect_equal(names(g$XDataNew), c("east", "north"))
  expect_equal(nrow(g$sDataNew$site), 100)
  n <- length(g$cells)
  p1 <- matrix(0.2, n, 3, dimnames = list(NULL, colnames(hm$Y)))
  p2 <- matrix(0.6, n, 3, dimnames = list(NULL, colnames(hm$Y)))
  mp <- hmsc_maps(list(p1, p2), g)
  expect_equal(names(mp), colnames(hm$Y))
  expect_equal(unique(terra::values(mp)[, 1]), 0.4)
  sdv <- hmsc_maps(list(p1, p2), g, fun = "sd")
  expect_equal(unique(terra::values(sdv)[, 2]), stats::sd(c(0.2, 0.6)))
  # a mask keeps fewer cells
  poly <- terra::as.polygons(terra::ext(0, 5, 40, 50), crs = "EPSG:4326")
  gm <- hmsc_grid(hm, h$env, mask = poly)
  expect_equal(length(gm$cells), 50)
  expect_error(hmsc_maps(list(p1[1:5, ]), g), "sites")
  expect_error(hmsc_grid(hm, h$env[["east"]]), "lacks")
})

test_that("the arguments build an Hmsc model", {
  skip_if_not_installed("Hmsc")
  h <- hm_case()
  hm <- to_hmsc(h$cm, h$env, spatial = "nngp")
  m <- do.call(Hmsc::Hmsc, hm$args)
  expect_s3_class(m, "Hmsc")
  expect_equal(m$ns, 3)
  expect_equal(m$ny, 100)
  expect_equal(names(m$ranLevels), "site")
})

test_that("layer names that are not R names make a valid formula", {
  h <- hm_case()
  # names as in the files of CHELSA
  names(h$env) <- c("CHELSA_bio1_1981-2010_V.2.1", "2")
  hm <- to_hmsc(h$cm, h$env, spatial = "none")
  expect_equal(all.vars(hm$XFormula), names(h$env))
  X <- stats::model.matrix(hm$XFormula, hm$XData)
  expect_equal(unname(X[, 2]), h$cm$sites$x)
  skip_if_not_installed("Hmsc")
  expect_s3_class(do.call(Hmsc::Hmsc, hm$args), "Hmsc")
})
