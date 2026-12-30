sw_design <- function(n_sets = 1) {
  sim <- simulate_enm_data(seed = 1, n_presence = 60)
  bg <- suppressMessages(sample_background(sim$env, n = 200, n_sets = n_sets,
                                           seed = 1))
  list(sim = sim, bg = bg)
}
sw_folds <- function(p) rep(1:3, length.out = nrow(p))

test_that("the shared design keeps points, values and folds aligned", {
  d <- sw_design(n_sets = 2)
  dp <- design(d$sim$presence, d$sim$env, d$bg, NULL, sw_folds, 2, NULL,
               "EPSG:4326")
  expect_equal(sum(dp$points$resp %in% 1), 60)
  expect_equal(sum(is.na(dp$points$resp)), 200)        # set 2 only
  expect_true(all(dp$points$set[is.na(dp$points$resp)] == 2))
  # folds were made on all 460 points, then subset with the set
  all_f <- rep(1:3, length.out = 460)
  keep <- c(rep(TRUE, 60), d$bg$set == 2)
  expect_equal(dp$folds, all_f[keep])
  v <- terra::extract(d$sim$env, as.matrix(dp$points[c("x", "y")]))
  expect_equal(dp$values, v)
  expect_error(design(d$sim$presence, d$sim$env, d$bg, NULL, NULL, 5, NULL,
                      "EPSG:4326"), "not a background set")
  expect_error(design(d$sim$presence, d$sim$env, d$bg, NULL, 1:3, 1, NULL,
                      "EPSG:4326"), "one fold per point")
})

test_that("to_enmeval gives occs, bg and user groups", {
  skip_on_cran()
  d <- sw_design()
  en <- to_enmeval(d$sim$presence, d$sim$env, background = d$bg,
                   folds = sw_folds)
  a <- en$args
  expect_equal(nrow(a$occs), 60)
  expect_equal(nrow(a$bg), 200)
  expect_equal(a$partitions, "user")
  expect_equal(a$user.grp$occs.grp, rep(1:3, length.out = 260)[1:60])
  expect_equal(a$user.grp$bg.grp, rep(1:3, length.out = 260)[61:260])
  expect_equal(a$occs$x, terra::crds(as_points(d$sim$presence))[, 1])
  expect_output(print(en), "IN SHORT")
  skip_if_not_installed("ENMeval")
  skip_if_not_installed("maxnet")
  e <- suppressMessages(do.call(ENMeval::ENMevaluate, c(a, list(
    algorithm = "maxnet", tune.args = list(fc = "L", rm = 1), quiet = TRUE))))
  expect_equal(as.integer(as.character(e@occs.grp)), a$user.grp$occs.grp)
})

test_that("to_flexsdm gives pr_ab tables with partitions", {
  d <- sw_design()
  fx <- to_flexsdm(d$sim$presence, d$sim$env, background = d$bg,
                   absence = d$sim$absence[1:20, ], folds = sw_folds)
  expect_equal(sum(fx$data$pr_ab == 1), 60)
  expect_equal(sum(fx$data$pr_ab == 0), 20)               # true absences
  expect_equal(nrow(fx$background), 200)
  expect_true(all(fx$background$pr_ab == 0))
  expect_equal(nrow(fx$pseudo_absences), 260)
  expect_equal(fx$data$.part, rep(1:3, length.out = 280)[1:80])
  expect_equal(fx$predictors, names(d$sim$env))
  skip_if_not_installed("flexsdm")
  g <- suppressMessages(flexsdm::fit_glm(fx$pseudo_absences, "pr_ab",
                                         fx$predictors, partition = ".part"))
  expect_true("performance" %in% names(g))
})

test_that("to_predicts splits coordinates and values consistently", {
  d <- sw_design()
  pr <- to_predicts(d$sim$presence, d$sim$env, background = d$bg,
                    folds = sw_folds)
  expect_equal(nrow(pr$p), 60)
  expect_equal(nrow(pr$a), 200)
  expect_equal(pr$swd$p, c(rep(1L, 60), rep(0L, 200)))
  expect_equal(pr$swd$x, terra::extract(d$sim$env, rbind(pr$p, pr$a)))
  expect_equal(pr$p_fold, rep(1:3, length.out = 260)[1:60])
  expect_equal(length(pr$a_fold), 200)
})

test_that("to_sdm builds the full and per-fold sdmData arguments", {
  d <- sw_design()
  s <- to_sdm(d$sim$presence, d$sim$env, background = d$bg,
              folds = sw_folds)
  expect_equal(nrow(s$sdmdata$train), 60)
  expect_equal(nrow(s$sdmdata$bg), 200)
  f1 <- s$folds$fold_1
  f <- rep(1:3, length.out = 260)
  expect_equal(nrow(f1$train), sum(f[1:60] != 1))
  expect_equal(nrow(f1$bg), sum(f[61:260] != 1))
  expect_equal(nrow(f1$test), sum(f == 1))
  expect_equal(sum(f1$test$species == 0), sum(f[61:260] == 1))
  expect_equal(deparse(s$sdmdata$formula),
               "species ~ env1 + env2 + coords(x + y)")
  skip_if_not_installed("sdm")
  # sdmData() works only with sdm attached
  suppressPackageStartupMessages(library(sdm))
  on.exit(detach("package:sdm", unload = FALSE), add = TRUE)
  dd <- suppressMessages(do.call(sdm::sdmData, f1))
  expect_s4_class(dd, "sdmdata")
})

test_that("to_tidysdm gives presence-first classes and the folds as rset", {
  d <- sw_design()
  t <- to_tidysdm(d$sim$presence, d$sim$env, background = d$bg,
                  folds = sw_folds)
  expect_s3_class(t$data, "sf")
  expect_equal(levels(t$data$class), c("presence", "pseudoabs"))
  expect_equal(as.vector(table(t$data$class)), c(60, 200))
  expect_false("fold" %in% names(t$data))
  ta <- to_tidysdm(d$sim$presence, d$sim$env, absence = d$sim$absence,
                   folds = NULL)
  expect_equal(levels(ta$data$class), c("presence", "absence"))
  expect_error(to_tidysdm(d$sim$presence, d$sim$env, background = d$bg,
                          absence = d$sim$absence), "either")
  skip_if_not_installed("rsample")
  expect_equal(nrow(t$folds), 3)
  f <- rep(1:3, length.out = 260)
  a1 <- rsample::assessment(t$folds$splits[[1]])
  expect_equal(nrow(a1), sum(f == 1))
})

test_that("to_maxent writes SWD files, folds and grids", {
  d <- sw_design()
  dir <- file.path(tempdir(), "to_maxent_test")
  unlink(dir, recursive = TRUE)
  mx <- to_maxent(d$sim$presence, d$sim$env, background = d$bg,
                  folds = sw_folds, dir = dir, species = "sp one",
                  layers = FALSE, args = "betamultiplier=2")
  s <- utils::read.csv(file.path(dir, "samples.csv"))
  b <- utils::read.csv(file.path(dir, "background.csv"))
  expect_equal(names(s), c("species", "x", "y", "env1", "env2"))
  expect_equal(nrow(s), 60)
  expect_equal(unique(s$species), "sp one")
  expect_equal(nrow(b), 200)
  expect_equal(unique(b$species), "background")
  f <- rep(1:3, length.out = 260)
  tr1 <- utils::read.csv(file.path(dir, "folds", "train_1.csv"))
  te1 <- utils::read.csv(file.path(dir, "folds", "test_1.csv"))
  bg1 <- utils::read.csv(file.path(dir, "folds", "background_1.csv"))
  expect_equal(nrow(tr1), sum(f[1:60] != 1))
  expect_equal(nrow(te1), sum(f[1:60] == 1))
  expect_equal(nrow(bg1), sum(f[61:260] != 1))
  expect_equal(nrow(merge(tr1, te1)), 0)                 # disjoint
  expect_false(dir.exists(file.path(dir, "layers")))
  expect_match(mx$commands[["fold_2"]], paste0(
    "samplesfile=folds/train_2.csv environmentallayers=",
    "folds/background_2.csv testsamplesfile=folds/test_2.csv"))
  expect_match(mx$commands[["full"]], "betamultiplier=2 redoifexists autorun$")
  expect_true(file.exists(file.path(dir, "run_maxent.sh")))
  expect_error(to_maxent(d$sim$presence, d$sim$env, background = d$bg,
                         dir = dir, layers = FALSE), "exists")
  expect_error(to_maxent(d$sim$presence, d$sim$env, dir = dir),
               "background")
  # square cells: the grids hold the layer values, named as the columns
  sq <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20, ymin = 0,
                    ymax = 20, crs = "EPSG:4326")
  set.seed(1)
  sq <- c(terra::setValues(sq, round(runif(400), 4)),
          terra::setValues(sq, round(runif(400), 4)))
  names(sq) <- c("t1", "t2")
  d2 <- file.path(tempdir(), "to_maxent_grid")
  unlink(d2, recursive = TRUE)
  set.seed(2)
  pts <- data.frame(lon = runif(10, 1, 19), lat = runif(10, 1, 19))
  mg <- to_maxent(pts, sq, background = data.frame(lon = 1:15 + 0.5,
                                                   lat = 1:15 + 0.5),
                  dir = d2)
  g <- terra::rast(file.path(d2, "layers", "t1.asc"))
  expect_equal(terra::values(g)[, 1], terra::values(sq[[1]])[, 1],
               tolerance = 1e-6)
  expect_equal(names(utils::read.csv(file.path(d2, "samples.csv")))[4:5],
               c("t1", "t2"))
  expect_match(mg$commands[["full"]], "projectionlayers=layers")
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 20, ymin = 0,
                   ymax = 10, vals = 1)
  expect_error(to_maxent(data.frame(lon = 5, lat = 5), r,
                         background = data.frame(lon = 6, lat = 6),
                         dir = file.path(tempdir(), "mx2")), "square cells")
})

test_that("read_maxent reads results, importance and grids", {
  d <- file.path(tempdir(), "read_maxent_test")
  unlink(d, recursive = TRUE)
  dir.create(d)
  writeLines(c(paste0("Species,#Training samples,Regularized training gain,",
                      "Training AUC,#Test samples,Test AUC,",
                      "bio1 contribution,bio12 contribution,",
                      "bio1 permutation importance,",
                      "bio12 permutation importance"),
               "sp_0,80,1.2,0.85,20,0.81,70.5,29.5,65.2,34.8",
               "sp_1,80,1.1,0.84,20,0.79,60,40,55,45",
               "sp (average),80,1.15,0.845,20,0.80,65.25,34.75,60.1,39.9"),
             file.path(d, "maxentResults.csv"))
  r <- terra::rast(nrows = 5, ncols = 10, vals = 1:50)
  terra::writeRaster(r, file.path(d, "sp_0.asc"), filetype = "AAIGrid")
  mr <- read_maxent(d)
  expect_equal(nrow(mr$importance), 4)                  # average left out
  expect_equal(mr$importance$contribution[mr$importance$run == "sp_1" &
                                            mr$importance$variable == "bio1"],
               60)
  expect_equal(mr$importance$permutation_importance[1], 65.2)
  # the row "(average)" is no run
  expect_equal(mr$evaluation$test_auc, c(0.81, 0.79))
  expect_equal(nrow(mr$results), 3)
  expect_equal(terra::values(mr$predictions)[, 1], 1:50)
  expect_output(print(mr), "IN SHORT")
  st <- importance_stability(mr$importance, value = "contribution",
                             run = "model")
  expect_s3_class(st, "importance_stability")
  expect_error(read_maxent(tempdir()), "No maxentResults")
})

# a Maxent output folder with the grids `g` (values = position in `g`)
fake_maxent <- function(d, g) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  writeLines(c("Species,Training AUC,a contribution", "sp,0.8,100"),
             file.path(d, "maxentResults.csv"))
  for (i in seq_along(g)) {
    r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 40, ymin = 0,
                     ymax = 40, crs = "", vals = i)
    terra::writeRaster(r, file.path(d, paste0(g[i], ".asc")),
                       filetype = "AAIGrid")
  }
}

test_that("read_maxent takes only predictions, not Maxent's other grids", {
  d <- file.path(new_dir(), "out")
  fake_maxent(d, c("sp_layers", "sp_layers_clamping", "sp_layers_novel",
                   "sp_layers_novel_limiting"))
  expect_equal(names(read_maxent(d)$predictions), "out_sp_layers")
  # replicates: the runs, not their summaries
  d <- file.path(new_dir(), "out")
  fake_maxent(d, c("sp_0_layers", "sp_1_layers",
                   paste0("sp_layers_", c("avg", "max", "median", "min",
                                          "stddev"))))
  expect_equal(names(read_maxent(d)$predictions),
               c("out_sp_0_layers", "out_sp_1_layers"))
  # a species or layer folder that is merely called so
  d <- file.path(new_dir(), "out")
  fake_maxent(d, c("sp_max", "sp_novel"))
  expect_equal(terra::nlyr(read_maxent(d)$predictions), 2)
})

test_that("read_maxent gives the grids the CRS of the layers", {
  b <- new_dir()
  fake_maxent(file.path(b, "out"), "sp_layers")
  dir.create(file.path(b, "layers"))
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 40, ymin = 0,
                   ymax = 40, crs = "EPSG:3035", vals = 1)
  terra::writeRaster(r, file.path(b, "layers", "a.asc"), filetype = "AAIGrid")
  p <- read_maxent(file.path(b, "out"))$predictions
  # (a .prj file holds the projection without its EPSG code)
  expect_match(terra::crs(p, proj = TRUE), "proj=laea +lat_0=52 +lon_0=10",
               fixed = TRUE)
  p <- read_maxent(file.path(b, "out"), crs = "EPSG:2180")$predictions
  expect_true(terra::same.crs(p, "EPSG:2180"))
})

test_that("read_maxent joins the full model and the folds", {
  # Maxent writes the columns of the test records only for runs that have them
  b <- new_dir()
  w <- function(f, head, row) {
    dir.create(file.path(b, f))
    writeLines(c(head, row), file.path(b, f, "maxentResults.csv"))
  }
  w("output_full", "Species,#Training samples,Training AUC,a contribution",
    "sp,100,0.71,100")
  w("output_fold1", paste0("Species,#Training samples,Training AUC,",
                           "#Test samples,Test AUC,a contribution"),
    "sp,74,0.69,26,0.66,100")
  mr <- read_maxent(file.path(b, c("output_full", "output_fold1")))
  expect_equal(mr$evaluation$training_samples, c(100, 74))
  expect_equal(mr$evaluation$test_auc, c(NA, 0.66))
  expect_equal(mr$results[["Test AUC"]], c(NA, 0.66))
  expect_equal(mr$results$folder, c("output_full", "output_fold1"))
  expect_output(print(mr), "Test AUC reported by Maxent: 0.660")
})

test_that("to_maxent writes nothing when the cells are not square", {
  sim <- simulate_enm_data(seed = 1, n_presence = 40)
  bg <- suppressMessages(sample_background(sim$env, n = 100, seed = 1))
  d <- new_dir()
  expect_error(to_maxent(sim$presence, sim$env, background = bg, dir = d),
               "square cells")
  expect_length(list.files(d), 0)
})

test_that("to_maxent makes the output folders, which Maxent does not", {
  sim <- simulate_enm_data(seed = 1, n_presence = 40)
  bg <- suppressMessages(sample_background(sim$env, n = 100, seed = 1))
  d <- new_dir()
  mx <- to_maxent(sim$presence, sim$env, background = bg, dir = d,
                  folds = rep(1:2, length.out = 140), layers = FALSE)
  o <- sub(".*outputdirectory=(\\S+).*", "\\1", mx$commands)
  expect_length(o, 3)
  expect_true(all(dir.exists(file.path(d, o))))
})

test_that("to_wallace writes a new shapefile without a GDAL message", {
  sim <- simulate_enm_data(seed = 1, n_presence = 10)
  m <- sf::st_buffer(sf::st_sfc(sf::st_point(c(0, 45)), crs = 4326), 1e5)
  d <- new_dir()
  expect_no_warning(to_wallace(sim$presence, d, "Genus species", m = m))
  # and replaces it on request
  to_wallace(sim$presence, d, "Genus species", m = sf::st_buffer(m, 1e5),
             overwrite = TRUE)
  a <- as.numeric(sf::st_area(sf::st_read(file.path(d, "m.shp"),
                                          quiet = TRUE)))
  expect_equal(a, as.numeric(sf::st_area(sf::st_buffer(m, 1e5))),
               tolerance = 0.01)
})

test_that("to_wallace writes the files Wallace reads", {
  skip_on_cran()
  sim <- simulate_enm_data(seed = 1, n_presence = 40)
  m <- suppressMessages(delimit_m(sim$presence, link_km = 120, thin_km = 5))
  dir <- file.path(tempdir(), "to_wallace_test")
  unlink(dir, recursive = TRUE)
  w <- suppressWarnings(to_wallace(sim$presence, dir, "Genus species", m = m,
                                   env = sim$env))
  o <- utils::read.csv(file.path(dir, "Genus_species.csv"))
  expect_equal(names(o), c("scientific_name", "longitude", "latitude"))
  expect_equal(nrow(o), 40)
  mc <- utils::read.csv(file.path(dir, "m.csv"))
  expect_equal(unlist(mc[1, ]), unlist(mc[nrow(mc), ]))   # closed ring
  shp <- sf::st_read(file.path(dir, "m.shp"), quiet = TRUE)
  expect_true(all(sf::st_within(sf::st_as_sf(o, coords = 2:3, crs = 4326),
                                shp, sparse = FALSE)))
  expect_true(file.exists(file.path(dir, "envs", "env1.tif")))
  expect_error(to_wallace(sim$presence, dir, "species"), "Genus epithet")
  expect_output(print(w), "Wallace")
})

test_that("to_enmtools builds an enmtools.species with M as the range", {
  skip_on_cran()
  sim <- simulate_enm_data(seed = 1, n_presence = 60)
  bg <- suppressMessages(sample_background(sim$env, n = 200, seed = 1))
  m <- suppressMessages(delimit_m(sim$presence, link_km = 120, thin_km = 5))
  en <- to_enmtools(sim$presence, sim$env, species = "sim one",
                    background = bg, m = m)
  sp <- en$species
  expect_s3_class(sp, "enmtools.species")
  expect_equal(sp$species.name, "sim one")
  expect_equal(nrow(sp$presence.points), 60)
  expect_equal(nrow(sp$background.points), 200)
  expect_equal(terra::crds(sp$presence.points),
               terra::crds(as_points(sim$presence)), ignore_attr = TRUE)
  # every presence lies in M, so in a range cell of value 1
  v <- terra::extract(sp$range, sp$presence.points)[, 2]
  expect_true(all(v == 1))
  rv <- terra::values(sp$range)[, 1]
  expect_true(all(is.na(rv) | rv == 1))
  expect_lte(terra::ncell(sp$range), terra::ncell(sim$env))
  expect_output(print(en), "random share")
  expect_error(to_enmtools(sim$presence, sim$env), "species")
  skip_if_not_installed("ENMTools")
  mod <- suppressWarnings(suppressMessages(ENMTools::enmtools.glm(
    sp, sim$env, f = pres ~ env1 + env2, bg.source = "points",
    test.prop = 0.2)))
  expect_s4_class(mod$suitability, "SpatRaster")
})

test_that("to_volumodel samples each point in its depth slice", {
  skip_if_not_installed("voluModel")
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 0,
                   ymax = 10, crs = "EPSG:4326")
  # temperature is the slice number, salinity the column of the cell
  temp <- c(terra::setValues(r, 1), terra::setValues(r, 2),
            terra::setValues(r, 3))
  colv <- terra::values(terra::init(r, "col"))[, 1]
  sal <- c(terra::setValues(r, colv), terra::setValues(r, colv),
           terra::setValues(r, colv))
  names(temp) <- names(sal) <- c("0", "10", "50")
  env <- list(temp = temp, sal = sal)
  pres <- data.frame(longitude = c(0.5, 2.5, 4.5, 6.5),
                     latitude = c(5.5, 5.5, 5.5, 5.5),
                     depth = c(0, 10, 50, 5))
  bg <- data.frame(longitude = c(1.5, 3.5, 5.5, 7.5, 9.5, 8.5),
                   latitude = c(2.5, 2.5, 2.5, 2.5, 2.5, 7.5),
                   depth = c(30, 0, 60, 10, 0, 49))
  v <- to_volumodel(pres, env, background = bg,
                    folds = function(p) ifelse(p$x < 5, 1L, 2L))
  md <- v$maxent_df
  expect_equal(md$p, c(1, 1, 1, 1, 0, 0, 0, 0, 0, 0))
  # the slice of the nearest depth, the shallower on a tie (5 -> 0, 30 -> 10)
  expect_equal(md$temp, c(1, 2, 3, 1, 2, 1, 3, 2, 1, 3))
  expect_equal(md$sal, c(1, 3, 5, 7, 2, 4, 6, 8, 10, 9))
  # the folds of presences and background apart, as maxent_3D() takes them
  # since voluModel 0.2.4
  expect_equal(v$wanted_partition,
               list(occ_partitions = c(1, 1, 1, 2),
                    bg_partitions = c(1, 1, 2, 2, 2, 2)))
  expect_identical(v$args$wanted_partition, v$wanted_partition)
  expect_equal(v$points$fold, c(1, 1, 1, 2, 1, 1, 2, 2, 2, 2))
  expect_equal(v$depth_list, c(0, 10, 50))
  expect_equal(nrow(v$occs), 4)
  expect_equal(names(v$coord_df), c("longitude", "latitude", "depth"))
  expect_equal(names(v$args), c("maxent_df", "occs", "wanted_partition"))
  expect_output(print(v), "maxent_3D")
  expect_error(to_volumodel(pres, temp, background = bg), "named list")
  expect_error(to_volumodel(pres, env), "background")
  names(temp) <- c("a", "b", "c")
  expect_error(to_volumodel(pres, list(temp = temp), background = bg),
               "depth of each slice")
})

test_that("folds given per record stay with their record", {
  sim <- simulate_enm_data(seed = 1, n_presence = 40)
  g <- sample_background(sim$env, 60, seed = 1)
  f <- rep(1:4, 25)
  p <- sim$presence
  p$lon[3] <- NA
  x <- suppressMessages(to_enmeval(p, sim$env, g, folds = f))
  y <- to_enmeval(p[-3, ], sim$env, g, folds = f[-3])
  expect_equal(x$args, y$args)
})

test_that("the Maxent scripts make a missing output folder before the run", {
  sim <- simulate_enm_data(seed = 1, n_presence = 40)
  bg <- suppressMessages(sample_background(sim$env, n = 100, seed = 1))
  d <- new_dir()
  to_maxent(sim$presence, sim$env, background = bg, dir = d,
            folds = rep(1:2, length.out = 140), layers = FALSE)
  # empty folders are lost when the folder is zipped or synchronised
  out <- file.path(d, c("output_full", "output_fold1", "output_fold2"))
  unlink(out, recursive = TRUE)
  bat <- readLines(file.path(d, "run_maxent.bat"))
  for (o in basename(out)) {
    made <- which(bat == paste0("if not exist ", o, " mkdir ", o))
    run <- grep(paste0("outputdirectory=", o, " "), bat)
    expect_length(made, 1)
    expect_lt(made, run)
  }
  skip_on_os("windows")
  sh <- readLines(file.path(d, "run_maxent.sh"))
  writeLines(sub("^java .*", "true", sh), file.path(d, "dry.sh"))
  expect_equal(system2("sh", file.path(d, "dry.sh")), 0)
  expect_true(all(dir.exists(out)))
})

test_that("layer names that a program cannot read are named beforehand", {
  d <- sw_design()
  env <- d$sim$env
  # as the files of CHELSA are called
  names(env) <- c("CHELSA_bio1_1981-2010_V.2.1", "bio12")
  p <- d$sim$presence
  says <- "CHELSA_bio1_1981-2010_V.2.1.*make.names"
  # these always stop with such names
  expect_error(to_sdm(p, env, background = d$bg), says)
  expect_error(to_flexsdm(p, env, background = d$bg), says)
  # these stop in the models that use a formula
  expect_warning(to_enmeval(p, env, background = d$bg), says)
  skip_on_cran()
  expect_warning(to_enmtools(p, env, species = "a", background = d$bg), says)
  # and nothing is said about names that R can read
  expect_no_warning(to_enmeval(p, d$sim$env, background = d$bg))
})

test_that("read_maxent says which folders below hold the results", {
  d <- tempfile("mx")
  for (k in c("output_fold1", "output_full")) {
    dir.create(file.path(d, k), recursive = TRUE)
    file.create(file.path(d, k, "maxentResults.csv"))
  }
  expect_error(read_maxent(d), "output folder.*output_fold1, output_full")
  expect_error(read_maxent(tempfile("none")), "No maxentResults.csv")
})
