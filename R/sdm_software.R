# Hand preENM's data design to other modelling software -----------------------
#
# Shared internals: the points table of a data design (presences, absences,
# background) with the predictor values, and the folds of those points.

# Points of a data design (internal): presences (resp 1), absences (0) and
# background (NA, with its `set`), in the CRS of `env`, with the predictor
# values; points without values in all layers are dropped.
design_points <- function(presence, env, background = NULL, absence = NULL,
                          coords = NULL, points_crs = "EPSG:4326") {
  given <- NULL   # of every point given: does it have coordinates?
  b_set <- NULL
  xy_of <- function(p, what) {
    if (is.null(p)) return(NULL)
    rp <- read_points(p, coords, points_crs)
    v <- rp$points
    if (!terra::same.crs(v, env)) v <- terra::project(v, env)
    xy <- terra::crds(v)
    if (!nrow(xy)) stop("No ", what, " with coordinates.", call. = FALSE)
    given <<- c(given, seq_len(rp$n) %in% rp$kept)
    if (what == "background points") {
      b_set <<- if ("set" %in% names(rp$data)) as.integer(rp$data$set) else
        rep(1L, nrow(xy))
    }
    xy
  }
  p_xy <- xy_of(presence, "presences")
  a_xy <- xy_of(absence, "absences")
  b_xy <- xy_of(background, "background points")
  pts <- data.frame(
    x = c(p_xy[, 1], a_xy[, 1], b_xy[, 1]),
    y = c(p_xy[, 2], a_xy[, 2], b_xy[, 2]),
    resp = c(rep(1, nrow(p_xy)), rep(0, NROW(a_xy)),
             rep(NA_real_, NROW(b_xy))),
    set = c(rep(0L, nrow(p_xy) + NROW(a_xy)), b_set))
  vals <- terra::extract(env, as.matrix(pts[c("x", "y")]))
  ok <- stats::complete.cases(vals)
  pts <- pts[ok, , drop = FALSE]
  vals <- vals[ok, , drop = FALSE]
  rownames(pts) <- rownames(vals) <- NULL
  if (!any(pts$resp %in% 1)) {
    stop("No presence has values in all layers of `env`.", call. = FALSE)
  }
  list(points = pts, values = vals, ok = ok, given = given,
       dropped = sum(!ok), no_coords = sum(!given))
}

# Folds of the design points (internal): a vector (one per point given, one
# per point with coordinates or one per point used) or a function of the
# points table
design_folds <- function(folds, dp) {
  if (is.null(folds)) return(NULL)
  pts <- dp$points
  f <- if (is.function(folds)) folds(pts) else folds
  f <- as.vector(f)
  if (!is.function(folds)) {
    if (!is.null(dp$given) && length(f) == length(dp$given)) f <- f[dp$given]
    if (length(f) == length(dp$ok)) f <- f[dp$ok]
  }
  if (length(f) != nrow(pts)) {
    stop("`folds` must give one fold per point (", nrow(pts), ").",
         call. = FALSE)
  }
  if (length(unique(f[!is.na(f)])) < 2) {
    stop("`folds` must hold at least two folds.", call. = FALSE)
  }
  f
}

# The design for one program (internal): points, values and folds, then one
# background set. Folds are made on all points (every set), so that a vector
# or a function of the full points table can be given.
design <- function(presence, env, background, absence, folds, bg_set,
                   coords, points_crs) {
  dp <- design_points(presence, env, background, absence, coords,
                      points_crs)
  f <- design_folds(folds, dp)
  sets <- sort(unique(dp$points$set[is.na(dp$points$resp)]))
  if (length(sets) > 1) {
    if (!bg_set %in% sets) stop("`bg_set` ", bg_set, " is not a background ",
                                "set (", paste(sets, collapse = ", "), ").",
                                call. = FALSE)
    keep <- !is.na(dp$points$resp) | dp$points$set == bg_set
    dp$points <- dp$points[keep, , drop = FALSE]
    dp$values <- dp$values[keep, , drop = FALSE]
    if (!is.null(f)) f <- f[keep]
    rownames(dp$points) <- rownames(dp$values) <- NULL
  }
  dp$n_sets <- length(sets)
  dp$folds <- f
  dp
}

# Common summary of a design (internal)
design_summary <- function(dp, f, tool) {
  p <- dp$points
  data.frame(tool = tool, presences = sum(p$resp %in% 1),
             absences = sum(p$resp %in% 0), background = sum(is.na(p$resp)),
             background_sets = if (is.null(dp$n_sets)) 1L else dp$n_sets,
             predictors = ncol(dp$values),
             folds = if (is.null(f)) 0L else length(unique(f[!is.na(f)])),
             dropped = dp$dropped)
}

# Shared documentation of the converters ----------------------------------

#' Hand a preENM data design to other modelling software
#'
#' In plain words: preENM prepares the records, background points,
#' predictors and folds; the models are fitted elsewhere. These functions
#' turn that data design into exactly what each program expects, so that
#' the points and folds chosen with preENM are the ones the model uses,
#' without conversion by hand. Their predictions then come back into
#' [evaluate_models()], [ensemble_models()], [thresholds()] and the rest
#' of preENM (see the manual article "preENM with other modelling
#' software"); biomod2 has its own function, [to_biomod2()].
#'
#' * `to_maxent()` writes the files of the Maxent Java program (Phillips et
#'   al. 2006, 2017): presences and background in SWD format, the
#'   predictors as ESRI ASCII grids for projection, one pair of training
#'   and test files per fold, and a script with the command lines.
#'   [read_maxent()] reads the results back.
#' * `to_enmeval()`: the arguments of `ENMeval::ENMevaluate()` (Kass et al.
#'   2021) with `partitions = "user"` and the folds as `user.grp`.
#' * `to_flexsdm()`: the tables of flexsdm (Velazco et al. 2022), with
#'   `pr_ab` and the folds in `.part`, for `fit_*()` and `tune_*()`.
#' * `to_predicts()`: presences, background and folds for `predicts`
#'   (Hijmans et al.) and `dismo`, as coordinates with the rasters and as a
#'   table of values (samples with data).
#' * `to_sdm()`: the arguments of `sdm::sdmData()` (Naimi & Araujo 2016)
#'   for the full model and one set per fold with the held-out fold as
#'   independent test data.
#' * `to_tidysdm()`: an `sf` table with the factor `class` (`presence`
#'   first) for tidysdm (Leonardi et al. 2024), with the folds as an
#'   `rsample` resampling object when rsample is installed.
#' * `to_enmtools()`: an `enmtools.species` object of ENMTools (Warren et
#'   al. 2021), with the presences, the background and, from M, the range
#'   raster, for its models, niche breadth and overlap tests.
#' * `to_volumodel()`: the presences and background in three dimensions
#'   (longitude, latitude, depth) with their values in each depth slice and
#'   preENM's folds, for `voluModel::maxent_3D()` (Owens & Rahbek 2023).
#' * `to_wallace()` writes what the Wallace application (Kass et al. 2023)
#'   can upload: the records as a CSV, the accessible area as a polygon,
#'   the predictors as GeoTIFF files.
#'
#' The folds of [spatial_folds()], [environmental_folds()],
#' [group_folds()] or [temporal_folds()] can be given as a vector or as a
#' function of the points table (columns `x`, `y`, `resp` and `set`), so
#' that they are made for the same points the program receives. Background
#' points get folds too, as the programs evaluate held-out presences
#' against held-out background. With several background sets
#' ([sample_background()] with `n_sets`), the programs here take one set
#' (`bg_set`); call the function once per set to repeat the models.
#'
#' **Status and limits.** Utilities; preENM fits nothing and needs none of
#' these programs to run. The formats follow Maxent 3.4, ENMeval 2.0,
#' flexsdm 1.4, predicts 0.2 and dismo 1.3, sdm 1.2, tidysdm 1.0, ENMTools
#' 1.1, voluModel 0.2 and Wallace 2.2. Coordinates are given in the CRS of `env`. Points
#' without values in all layers of `env` are dropped, as the programs
#' would. ENMTools takes no user folds (it holds out a random share or
#' spatial blocks of its own), and Wallace neither user folds nor a user
#' background: it samples its own within the area.
#'
#' All were run with the programs themselves, `to_maxent()` and
#' [read_maxent()] with Maxent 3.4.4; for Wallace only the files were checked.
#' By default Maxent adds the training presences to the background, so it
#' reports more background points than the file holds and slightly lower AUCs
#' than [evaluate_cv()] gives for the same points;
#' `args = "addsamplestobackground=false"` keeps to the file.
#'
#' flexsdm and tidysdm have a `sample_background()` of their own, tidysdm also
#' `thin_by_cell()` and `niche_overlap()`, and maxnet `thresholds()`. When one
#' of them is attached after preENM, write `preENM::sample_background()` and so
#' on.
#'
#' @param presence Presence records: a data.frame with coordinates, an `sf`
#'   object or a [terra::SpatVector].
#' @param env Predictor rasters ([terra::SpatRaster] or file paths).
#' @param background Optional background points, e.g. from
#'   [sample_background()].
#' @param absence Optional true absences.
#' @param folds Optional folds: an integer vector with one fold per point
#'   (presences, absences, background, in that order), or a function that
#'   takes the points table and returns them, e.g. `function(p)
#'   spatial_folds(p, k = 4, block_size = 100, coords = c("x", "y"))`.
#' @param bg_set Which background set to use when `background` has several.
#' @param coords,points_crs Coordinate columns and their CRS when the
#'   points are tables.
#' @return An object of class `sdm_input` (`to_wallace()` and `to_maxent()`
#'   also write files): `tool`, the converted data or arguments (see each
#'   function), `points` (the points with `x`, `y`, `resp`, `set` and
#'   `fold`), and `summary`. Printing it says what the program gets and how
#'   to call it.
#' @references Phillips, S.J., Anderson, R.P., Schapire, R.E. (2006) Maximum
#'   entropy modeling of species geographic distributions. *Ecological
#'   Modelling* 190, 231-259. \doi{10.1016/j.ecolmodel.2005.03.026}
#'
#'   Phillips, S.J., Anderson, R.P., Dudik, M., Schapire, R.E., Blair, M.E.
#'   (2017) Opening the black box: an open-source release of Maxent.
#'   *Ecography* 40, 887-893. \doi{10.1111/ecog.03049}
#'
#'   Kass, J.M., Muscarella, R., Galante, P.J., Bohl, C.L., Pinilla-Buitrago,
#'   G.E., Boria, R.A., Soley-Guardia, M., Anderson, R.P. (2021) ENMeval
#'   2.0: redesigned for customizable and reproducible modeling of species'
#'   niches and distributions. *Methods in Ecology and Evolution* 12,
#'   1602-1608. \doi{10.1111/2041-210X.13628}
#'
#'   Velazco, S.J.E., Rose, M.B., de Andrade, A.F.A., Minoli, I., Franklin,
#'   J. (2022) flexsdm: an R package for supporting a comprehensive and
#'   flexible species distribution modelling workflow. *Methods in Ecology
#'   and Evolution* 13, 1661-1669. \doi{10.1111/2041-210X.13874}
#'
#'   Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R
#'   platform for species distribution modelling. *Ecography* 39, 368-375.
#'   \doi{10.1111/ecog.01881}
#'
#'   Leonardi, M., Colucci, M., Pozzi, A.V., Scerri, E.M.L., Manica, A.
#'   (2024) tidysdm: leveraging the flexibility of tidymodels for species
#'   distribution modelling in R. *Methods in Ecology and Evolution* 15,
#'   1789-1795. \doi{10.1111/2041-210X.14406}
#'
#'   Kass, J.M., Pinilla-Buitrago, G.E., Paz, A., Johnson, B.A.,
#'   Grisales-Betancur, V., Meenan, S.I., Attali, D., Broennimann, O.,
#'   Galante, P.J., Maitner, B.S., Owens, H.L., Varela, S., Aiello-Lammens,
#'   M.E., Merow, C., Blair, M.E., Anderson, R.P. (2023) wallace 2: a
#'   shiny app for modeling species niches and distributions redesigned to
#'   facilitate expansion via module contributions. *Ecography* 2023,
#'   e06547. \doi{10.1111/ecog.06547}
#'
#'   Owens, H.L., Rahbek, C. (2023) voluModel: modelling species
#'   distributions in three-dimensional space. *Methods in Ecology and
#'   Evolution* 14, 841-847. \doi{10.1111/2041-210X.14064}
#'
#'   Warren, D.L., Matzke, N.J., Cardillo, M., Baumgartner, J.B., Beaumont,
#'   L.J., Turelli, M., Glor, R.E., Huron, N.A., Simoes, M., Iglesias, T.L.,
#'   Piquet, J.C., Dinnage, R. (2021) ENMTools 1.0: an R package for
#'   comparative ecological biogeography. *Ecography* 44, 504-511.
#'   \doi{10.1111/ecog.05485}
#' @seealso [to_biomod2()], [read_maxent()], [sample_background()],
#'   [spatial_folds()], [evaluate_models()]
#' @name sdm_software
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 100)
#' bg <- sample_background(sim$env, n = 500, seed = 1)
#' blocks <- function(p) spatial_folds(p, k = 3, block_size = 150,
#'                                     coords = c("x", "y"), seed = 1)
#' en <- to_enmeval(sim$presence, sim$env, background = bg, folds = blocks)
#' en
#' fx <- to_flexsdm(sim$presence, sim$env, background = bg, folds = blocks)
#' head(fx$data)
#' # layers = FALSE: the simulated cells are not square, as ASCII grids need
#' mx <- to_maxent(sim$presence, sim$env, background = bg, folds = blocks,
#'                 dir = file.path(tempdir(), "maxent_in"), layers = FALSE,
#'                 overwrite = TRUE)
#' mx
#' \donttest{
#' if (requireNamespace("ENMeval", quietly = TRUE) &&
#'     requireNamespace("maxnet", quietly = TRUE)) {
#'   e <- do.call(ENMeval::ENMevaluate,
#'                c(en$args, list(algorithm = "maxnet",
#'                                tune.args = list(fc = "LQ", rm = 1:2))))
#' }
#' }
NULL

# The converters ------------------------------------------------------------

#' @rdname sdm_software
#' @param dir Folder for the files (created if needed).
#' @param species Name of the species in the files.
#' @param layers Write the predictors as ESRI ASCII grids (`layers/`), for
#'   Maxent to project onto. This converts every layer in full, file to
#'   file with GDAL; set `FALSE` if you project elsewhere.
#' @param maxent_jar Path of `maxent.jar` for the script.
#' @param memory Java memory for the script, e.g. `"2g"`.
#' @param args Further Maxent options for every run, e.g.
#'   `c("betamultiplier=2", "outputformat=cloglog")`.
#' @param overwrite Replace existing files.
#' @details `to_maxent()` writes `samples.csv` (species, x, y and the
#'   predictor values of the presences; Maxent's "samples with data"
#'   format) and `background.csv` (the same for the background, species
#'   `background`), and with `folds` the files
#'   `folds/train_<k>.csv`, `folds/test_<k>.csv` (the presences in and out
#'   of fold k) and `folds/background_<k>.csv` (the background outside fold
#'   k). `run_maxent.sh` and `run_maxent.bat` run the full model and one
#'   model per fold (`samplesfile`, `testsamplesfile`,
#'   `environmentallayers`, `projectionlayers`, `outputdirectory`). Maxent
#'   does not make its output folders and stops with "Output directory does
#'   not exist"; `to_maxent()` makes them (`output_full`, `output_fold<k>`),
#'   and so do the scripts if they are missing. The
#'   result holds the paths (`files`) and the command lines (`commands`).
#' @export
to_maxent <- function(presence, env, background = NULL, folds = NULL,
                      dir, species = "species", layers = TRUE, bg_set = 1,
                      maxent_jar = "maxent.jar", memory = "2g",
                      args = character(0), coords = NULL,
                      points_crs = "EPSG:4326", overwrite = FALSE) {
  env <- as_grid(env)
  if (is.null(background)) {
    stop("Maxent needs background points: give `background`, e.g. from ",
         "sample_background().", call. = FALSE)
  }
  # (checked before anything is written)
  if (layers) {
    rs <- terra::res(env)
    if (abs(rs[1] - rs[2]) > 1e-9 * max(rs)) {
      stop("ESRI ASCII grids need square cells (the layers have ",
           paste(signif(rs, 6), collapse = " x "), "): resample the layers, ",
           "or set `layers = FALSE`.", call. = FALSE)
    }
  }
  dp <- design(presence, env, background, NULL, folds, bg_set, coords,
               points_crs)
  f <- dp$folds
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  p <- dp$points
  swd <- function(i, name) {
    data.frame(species = name, x = signif(p$x[i], 10), y = signif(p$y[i], 10),
               dp$values[i, , drop = FALSE], check.names = FALSE)
  }
  write <- function(d, path) {
    if (file.exists(path) && !overwrite) {
      stop(path, " exists; set `overwrite = TRUE`.", call. = FALSE)
    }
    utils::write.csv(d, path, row.names = FALSE, quote = FALSE)
    path
  }
  isp <- which(p$resp %in% 1)
  ibg <- which(is.na(p$resp))
  files <- c(samples = write(swd(isp, species), file.path(dir, "samples.csv")),
             background = write(swd(ibg, "background"),
                                file.path(dir, "background.csv")))
  if (layers) {
    ld <- file.path(dir, "layers")
    dir.create(ld, showWarnings = FALSE)
    for (k in names(env)) {
      out <- file.path(ld, paste0(k, ".asc"))
      if (file.exists(out) && !overwrite) {
        stop(out, " exists; set `overwrite = TRUE`.", call. = FALSE)
      }
      terra::writeRaster(env[[k]], out, filetype = "AAIGrid", NAflag = -9999,
                         overwrite = TRUE)
      files[paste0("layer_", k)] <- out
    }
  }
  q <- function(x) if (grepl(" ", x)) paste0("\"", x, "\"") else x
  cmd <- function(samples, bg, out, test = NULL) {
    paste(c(paste0("java -mx", memory, " -jar ", q(maxent_jar)),
            paste0("samplesfile=", q(samples)),
            paste0("environmentallayers=", q(bg)),
            if (!is.null(test)) paste0("testsamplesfile=", q(test)),
            if (layers) "projectionlayers=layers",
            paste0("outputdirectory=", q(out)), args,
            "redoifexists", "autorun"), collapse = " ")
  }
  commands <- c(full = cmd("samples.csv", "background.csv", "output_full"))
  if (!is.null(f)) {
    fd <- file.path(dir, "folds")
    dir.create(fd, showWarnings = FALSE)
    for (k in sort(unique(f[!is.na(f)]))) {
      tr <- intersect(isp, which(f != k))
      te <- intersect(isp, which(f == k))
      bk <- intersect(ibg, which(is.na(f) | f != k))
      nm <- function(w) file.path("folds", paste0(w, "_", k, ".csv"))
      files[paste0("train_", k)] <- write(swd(tr, species), file.path(dir, nm("train")))
      files[paste0("test_", k)] <- write(swd(te, species), file.path(dir, nm("test")))
      files[paste0("background_", k)] <- write(swd(bk, "background"),
                                               file.path(dir, nm("background")))
      commands[paste0("fold_", k)] <- cmd(nm("train"), nm("background"),
                                          paste0("output_fold", k),
                                          test = nm("test"))
    }
  }
  # Maxent stops when the folder for its results does not exist; the scripts
  # make it too, as empty folders are lost when `dir` is zipped or synchronised
  out <- c("output_full", if (!is.null(f)) paste0(
    "output_fold", sort(unique(f[!is.na(f)]))))
  for (o in file.path(dir, out)) dir.create(o, showWarnings = FALSE)
  sh <- file.path(dir, "run_maxent.sh")
  writeLines(c("#!/bin/sh", "# Written by preENM::to_maxent(); run from this folder.",
               "cd \"$(dirname \"$0\")\"", paste("mkdir -p", out),
               commands), sh)
  bat <- file.path(dir, "run_maxent.bat")
  writeLines(c("REM Written by preENM::to_maxent(); run from this folder.",
               "cd /d %~dp0", paste("if not exist", out, "mkdir", out),
               commands), bat)
  files <- c(files, script_sh = sh, script_bat = bat)
  p$fold <- if (is.null(f)) NA_integer_ else f
  structure(list(tool = "maxent", files = files, commands = commands,
                 dir = dir, points = p,
                 summary = design_summary(dp, f, "Maxent")),
            class = "sdm_input")
}

# Layer names that are not R names, such as those of the files of CHELSA
# ("CHELSA_bio1_1981-2010_V.2.1"), break the formula that a program builds from
# them, with an error that does not say so (internal)
check_layer_names <- function(env, tool, signal) {
  nms <- names(env)
  odd <- nms[nms != make.names(nms)]
  if (length(odd)) {
    signal(tool, " cannot read these layer names: ",
           paste(utils::head(odd, 3), collapse = ", "),
           if (length(odd) > 3) paste0(" and ", length(odd) - 3, " more"),
           ". Change them first, also in the rasters you will predict to: ",
           "names(env) <- make.names(names(env)).", call. = FALSE)
  }
}

#' @rdname sdm_software
#' @details `to_enmeval()` returns `args`: `occs` and `bg` (the
#'   coordinates, longitude or x first), `envs`, and with `folds`
#'   `partitions = "user"` and `user.grp` (`occs.grp`, `bg.grp`). Pass them
#'   with `do.call(ENMeval::ENMevaluate, c(x$args, list(algorithm = ...,
#'   tune.args = ...)))`.
#' @export
to_enmeval <- function(presence, env, background = NULL, folds = NULL,
                       bg_set = 1, coords = NULL,
                       points_crs = "EPSG:4326") {
  env <- as_grid(env)
  check_layer_names(env, "The maxnet models of ENMeval", warning)
  dp <- design(presence, env, background, NULL, folds, bg_set, coords,
               points_crs)
  f <- dp$folds
  p <- dp$points
  isp <- which(p$resp %in% 1)
  ibg <- which(is.na(p$resp))
  xy <- function(i) data.frame(x = p$x[i], y = p$y[i])
  a <- list(occs = xy(isp), envs = env)
  if (length(ibg)) a$bg <- xy(ibg)
  if (!is.null(f)) {
    if (!length(ibg)) stop("User folds need the background points too.",
                           call. = FALSE)
    if (anyNA(f[c(isp, ibg)])) stop("Every point needs a fold.",
                                    call. = FALSE)
    a$partitions <- "user"
    a$user.grp <- list(occs.grp = as.integer(f[isp]),
                       bg.grp = as.integer(f[ibg]))
  }
  p$fold <- if (is.null(f)) NA_integer_ else f
  structure(list(tool = "enmeval", args = a, points = p,
                 summary = design_summary(dp, f, "ENMeval")),
            class = "sdm_input")
}

#' @rdname sdm_software
#' @details `to_flexsdm()` returns `data` (presences, and absences if
#'   given, with `pr_ab` 1/0, `x`, `y`, the predictor values and `.part`)
#'   and `background` (the background with `pr_ab` 0, the same columns),
#'   `pseudo_absences` (presences and background together, for the
#'   algorithms that take pseudo-absences as 0 in `data`), `response`
#'   (`"pr_ab"`), `predictors` and `partition` (`".part"`). For
#'   `fit_max()` and `fit_net()` give `data` and `background`; for the
#'   other `fit_*()` give `pseudo_absences` (or `data` with true absences).
#' @export
to_flexsdm <- function(presence, env, background = NULL, absence = NULL,
                       folds = NULL, bg_set = 1, coords = NULL,
                       points_crs = "EPSG:4326") {
  env <- as_grid(env)
  check_layer_names(env, "flexsdm", stop)
  dp <- design(presence, env, background, absence, folds, bg_set, coords,
               points_crs)
  f <- dp$folds
  p <- dp$points
  tab <- data.frame(pr_ab = ifelse(is.na(p$resp), 0L, as.integer(p$resp)),
                    x = p$x, y = p$y, dp$values, check.names = FALSE)
  if (!is.null(f)) tab$.part <- as.integer(f)
  isbg <- is.na(p$resp)
  out <- list(tool = "flexsdm", data = tab[!isbg, , drop = FALSE],
              background = if (any(isbg)) tab[isbg, , drop = FALSE] else NULL,
              pseudo_absences = if (any(isbg)) {
                tab[p$resp %in% 1 | isbg, , drop = FALSE]
              } else NULL,
              response = "pr_ab", predictors = names(dp$values),
              partition = if (is.null(f)) NULL else ".part")
  for (k in c("data", "background", "pseudo_absences")) {
    if (!is.null(out[[k]])) rownames(out[[k]]) <- NULL
  }
  p$fold <- if (is.null(f)) NA_integer_ else f
  out$points <- p
  out$summary <- design_summary(dp, f, "flexsdm")
  structure(out, class = "sdm_input")
}

#' @rdname sdm_software
#' @details `to_predicts()` returns `x` (the rasters), `p` and `a` (the
#'   coordinates of presences and background) for
#'   `predicts::MaxEnt(x, p, a)` or `dismo::maxent(x, p, a)`; `swd`, the
#'   same as a table of values with the response (`swd$x`, `swd$p`) for
#'   models fitted without rasters; and with `folds`, `p_fold` and
#'   `a_fold` to split them (`p[p_fold != k, ]` trains, `p[p_fold == k, ]`
#'   tests).
#' @export
to_predicts <- function(presence, env, background = NULL, folds = NULL,
                        bg_set = 1, coords = NULL,
                        points_crs = "EPSG:4326") {
  env <- as_grid(env)
  dp <- design(presence, env, background, NULL, folds, bg_set, coords,
               points_crs)
  f <- dp$folds
  p <- dp$points
  isp <- which(p$resp %in% 1)
  ibg <- which(is.na(p$resp))
  out <- list(tool = "predicts", x = env,
              p = as.matrix(p[isp, c("x", "y")]),
              a = if (length(ibg)) as.matrix(p[ibg, c("x", "y")]) else NULL,
              swd = list(x = dp$values[c(isp, ibg), , drop = FALSE],
                         p = c(rep(1L, length(isp)), rep(0L, length(ibg)))))
  rownames(out$p) <- NULL
  if (!is.null(out$a)) rownames(out$a) <- NULL
  rownames(out$swd$x) <- NULL
  if (!is.null(f)) {
    out$p_fold <- as.integer(f[isp])
    out$a_fold <- if (length(ibg)) as.integer(f[ibg]) else NULL
  }
  p$fold <- if (is.null(f)) NA_integer_ else f
  out$points <- p
  out$summary <- design_summary(dp, f, "predicts / dismo")
  structure(out, class = "sdm_input")
}

#' @rdname sdm_software
#' @details `to_sdm()` returns `sdmdata`, the arguments of
#'   `sdm::sdmData()` for the full model: `formula` (the species against
#'   the predictors, with the coordinates), `train` (presences and
#'   absences with `x`, `y` and the predictor values) and `bg` (the
#'   background with its values; the rasters are not passed, as sdmData()
#'   refuses them when the values are given); and with `folds`, `folds`:
#'   one such list per
#'   fold, training on the other folds and with the held-out presences,
#'   absences and background as independent `test` data.
#' @export
to_sdm <- function(presence, env, background = NULL, absence = NULL,
                   folds = NULL, bg_set = 1, species = "species",
                   coords = NULL, points_crs = "EPSG:4326") {
  env <- as_grid(env)
  check_layer_names(env, "sdm", stop)
  dp <- design(presence, env, background, absence, folds, bg_set, coords,
               points_crs)
  f <- dp$folds
  p <- dp$points
  tab <- data.frame(ifelse(is.na(p$resp), 0L, as.integer(p$resp)),
                    x = p$x, y = p$y, dp$values, check.names = FALSE)
  names(tab)[1] <- species
  isbg <- is.na(p$resp)
  fo <- stats::as.formula(paste0(
    formula_name(species), " ~ ", paste(names(dp$values), collapse = " + "),
    " + coords(x + y)"))
  args_of <- function(train, bg, test = NULL) {
    # the values are in the tables: sdmData() refuses rasters as well
    a <- list(formula = fo, train = tab[train, , drop = FALSE])
    if (any(bg)) a$bg <- tab[bg, -1, drop = FALSE]
    if (!is.null(test)) a$test <- tab[test, , drop = FALSE]
    for (k in c("train", "bg", "test")) {
      if (!is.null(a[[k]])) rownames(a[[k]]) <- NULL
    }
    a
  }
  out <- list(tool = "sdm", sdmdata = args_of(!isbg, isbg))
  if (!is.null(f)) {
    ks <- sort(unique(f[!is.na(f)]))
    out$folds <- lapply(ks, function(k) {
      held <- !is.na(f) & f == k
      args_of(!isbg & !held, isbg & !held, held)
    })
    names(out$folds) <- paste0("fold_", ks)
  }
  p$fold <- if (is.null(f)) NA_integer_ else f
  out$points <- p
  out$summary <- design_summary(dp, f, "sdm")
  structure(out, class = "sdm_input")
}

#' @rdname sdm_software
#' @details `to_tidysdm()` returns `data`, an `sf` table with `class` (a
#'   factor: `presence`, then `pseudoabs` for the background or `absence`
#'   for true absences, as tidysdm expects), the predictor values and the
#'   geometry; with `folds` and rsample installed, `folds` is an
#'   `rset` (`rsample::manual_rset()`) whose analysis sets are the other
#'   folds, for `tune::tune_grid(resamples = )` or
#'   `tidysdm::workflow_set` tuning.
#' @export
to_tidysdm <- function(presence, env, background = NULL, absence = NULL,
                       folds = NULL, bg_set = 1, coords = NULL,
                       points_crs = "EPSG:4326") {
  env <- as_grid(env)
  if (!is.null(background) && !is.null(absence)) {
    stop("tidysdm takes either pseudo-absences (background) or absences, ",
         "not both.", call. = FALSE)
  }
  dp <- design(presence, env, background, absence, folds, bg_set, coords,
               points_crs)
  f <- dp$folds
  p <- dp$points
  other <- if (is.null(absence)) "pseudoabs" else "absence"
  cls <- factor(ifelse(p$resp %in% 1, "presence", other),
                levels = c("presence", other))
  # no fold column: a recipe of class ~ . would take it as a predictor
  tab <- data.frame(class = cls, dp$values, check.names = FALSE)
  geo <- sf::st_as_sf(cbind(tab, x = p$x, y = p$y), coords = c("x", "y"),
                      crs = terra::crs(env))
  out <- list(tool = "tidysdm", data = geo)
  if (!is.null(f) && requireNamespace("rsample", quietly = TRUE)) {
    ks <- sort(unique(f[!is.na(f)]))
    splits <- lapply(ks, function(k) {
      rsample::make_splits(list(analysis = which(!is.na(f) & f != k),
                                assessment = which(!is.na(f) & f == k)),
                           data = geo)
    })
    out$folds <- rsample::manual_rset(splits, paste0("Fold", ks))
  }
  p$fold <- if (is.null(f)) NA_integer_ else f
  out$points <- p
  out$summary <- design_summary(dp, f, "tidysdm")
  structure(out, class = "sdm_input")
}

#' @rdname sdm_software
#' @param m Optional accessible area from [delimit_m()] (or an `sf` or
#'   [terra::SpatVector] polygon), written as the user background extent. Also
#'   a result of [delimit_m()], [m_minimal()] or [survey_area()], or an extent
#'   (see [step_results]).
#' @details `to_wallace()` writes `<species>.csv` (columns
#'   `scientific_name`, `longitude`, `latitude`, as Wallace's user
#'   occurrence upload requires; the species name must be "Genus
#'   epithet"), `m.shp` with its `.shx`, `.dbf` and `.prj` and `m.csv` (the
#'   vertices of the outer ring of the largest part; Wallace reads either
#'   as a user background extent) and `envs/<layer>.tif` (one single-band
#'   GeoTIFF per predictor). Upload them in Wallace's "Occ Data" (user
#'   CSV), "Env Data" (user-specified variables) and "Process Envs" (user
#'   polygon) steps. Records must be in longitude/latitude.
#' @export
to_wallace <- function(presence, dir, species, m = NULL, env = NULL,
                       coords = NULL, points_crs = "EPSG:4326",
                       overwrite = FALSE) {
  if (missing(species) || length(strsplit(trimws(species), " +")[[1]]) != 2) {
    stop("Wallace needs `species` as \"Genus epithet\" (two words).",
         call. = FALSE)
  }
  v <- as_points(presence, coords, points_crs)
  if (!terra::is.lonlat(v)) v <- terra::project(v, "EPSG:4326")
  xy <- terra::crds(v)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  chk <- function(path) {
    if (file.exists(path) && !overwrite) {
      stop(path, " exists; set `overwrite = TRUE`.", call. = FALSE)
    }
    path
  }
  occ <- chk(file.path(dir, paste0(gsub(" +", "_", trimws(species)),
                                   ".csv")))
  utils::write.csv(data.frame(scientific_name = trimws(species),
                              longitude = round(xy[, 1], 6),
                              latitude = round(xy[, 2], 6)), occ,
                   row.names = FALSE)
  files <- c(occurrences = occ)
  if (!is.null(m)) {
    poly <- sf::st_transform(sf::st_union(as_sfc(m, "m")), 4326)
    poly <- sf::st_sf(id = 1L, geometry = sf::st_sfc(poly))
    shp <- chk(file.path(dir, "m.shp"))
    sf::st_write(poly, shp, quiet = TRUE, delete_dsn = file.exists(shp))
    parts <- sf::st_cast(sf::st_geometry(poly), "POLYGON")
    big <- parts[[which.max(as.numeric(sf::st_area(parts)))]]
    ring <- big[[1]]
    mc <- chk(file.path(dir, "m.csv"))
    utils::write.csv(data.frame(longitude = ring[, 1], latitude = ring[, 2]),
                     mc, row.names = FALSE)
    files <- c(files, m_shp = shp, m_csv = mc)
    if (length(parts) > 1) {
      warning("The area has ", length(parts), " parts: m.shp holds all, ",
              "m.csv only the largest.", call. = FALSE)
    }
  }
  if (!is.null(env)) {
    env <- as_grid(env)
    ed <- file.path(dir, "envs")
    dir.create(ed, showWarnings = FALSE)
    for (k in names(env)) {
      out <- chk(file.path(ed, paste0(k, ".tif")))
      terra::writeRaster(env[[k]], out, overwrite = TRUE)
      files[paste0("env_", k)] <- out
    }
  }
  structure(list(tool = "wallace", files = files, dir = dir,
                 points = data.frame(x = xy[, 1], y = xy[, 2], resp = 1,
                                     set = 0L, fold = NA_integer_),
                 summary = data.frame(tool = "Wallace", presences = nrow(xy),
                                      absences = 0L, background = 0L,
                                      background_sets = 0L,
                                      predictors = if (is.null(env)) 0L else
                                        terra::nlyr(env),
                                      folds = 0L, dropped = 0L)),
            class = "sdm_input")
}

#' @rdname sdm_software
#' @details `to_enmtools()` returns `species`, a list of class
#'   `enmtools.species` (`presence.points` and `background.points` as
#'   [terra::SpatVector]s in the CRS of `env`, `range`, `species.name`,
#'   `models`), checked with `ENMTools::check.species()` when ENMTools is
#'   installed. With `m`, `range` is M rasterized on the grid of `env`
#'   (1 inside, `NA` outside, cropped to M), which ENMTools uses to draw
#'   background (`bg.source = "range"`) and in its range-based tests. Fit
#'   with `bg.source = "points"` to use preENM's background.
#' @export
to_enmtools <- function(presence, env, species, background = NULL,
                        m = NULL, bg_set = 1, coords = NULL,
                        points_crs = "EPSG:4326") {
  env <- as_grid(env)
  check_layer_names(env, "The models of ENMTools", warning)
  if (missing(species) || !nzchar(species)) {
    stop("Give the name of the species in `species`.", call. = FALSE)
  }
  dp <- design(presence, env, background, NULL, NULL, bg_set, coords,
               points_crs)
  p <- dp$points
  pts <- function(i) {
    if (!length(i)) return(NA)
    terra::vect(as.matrix(p[i, c("x", "y")]), crs = terra::crs(env))
  }
  rng <- NA
  if (!is.null(m)) {
    poly <- terra::vect(as_sfc(m, "m"))
    poly <- terra::project(poly, env)
    r0 <- terra::crop(env[[1]], poly, snap = "out")
    rng <- terra::rasterize(poly, r0, field = 1)
    names(rng) <- "range"
  }
  sp <- list(range = rng,
             presence.points = pts(which(p$resp %in% 1)),
             background.points = pts(which(is.na(p$resp))),
             models = NA, species.name = species)
  class(sp) <- c("list", "enmtools.species")
  if (requireNamespace("ENMTools", quietly = TRUE)) {
    sp <- ENMTools::check.species(sp, env = env)
  }
  p$fold <- NA_integer_
  structure(list(tool = "enmtools", species = sp, points = p,
                 summary = design_summary(dp, NULL, "ENMTools")),
            class = "sdm_input")
}

#' @rdname sdm_software
#' @param depth Name of the depth column of `presence` and `background`
#'   (positive, in the units of the layer names of `env`).
#' @details `to_volumodel()` works in three dimensions: `env` is a named
#'   list of [terra::SpatRaster]s, one per variable, whose layers are the
#'   depth slices, named by their depth (voluModel's format); `presence`
#'   and `background` carry a depth column. A point takes the values of
#'   the slice whose depth is nearest to its own, the shallower one on a
#'   tie (`voluModel::xyzSample()`, so voluModel is needed). The background
#'   comes from `voluModel::mSampling3D()`, e.g. within the accessible
#'   area of [delimit_m()]. The result holds `maxent_df` (`p` and the
#'   values), `coord_df` (`longitude`, `latitude`, `depth`), `occs` and,
#'   with `folds`, `wanted_partition` (a list with the folds of the
#'   presences, `occ_partitions`, and of the background, `bg_partitions`);
#'   `args` gathers them for `voluModel::maxent_3D()` (voluModel 0.2.4 or
#'   later), to which you add the feature classes,
#'   regularization, `projection_layers`
#'   (`voluModel::env_stack_transform()`) and `depth_list`. The folds are
#'   made on the points table (`x`, `y`, `depth`, `resp`), e.g. spatial
#'   blocks in longitude and latitude, which hold every depth of a place
#'   together. preENM's two-dimensional steps (thinning by cell,
#'   background, grain) do not apply in three dimensions: use voluModel's
#'   `downsample()` and `mSampling3D()` for those.
#' @export
to_volumodel <- function(presence, env, background, folds = NULL,
                         depth = "depth", coords = NULL,
                         points_crs = "EPSG:4326") {
  if (!requireNamespace("voluModel", quietly = TRUE)) {
    stop("Install voluModel: install.packages(\"voluModel\")",
         call. = FALSE)
  }
  if (inherits(env, "SpatRaster") || !is.list(env) || is.null(names(env)) ||
      any(!nzchar(names(env)))) {
    stop("`env` must be a named list of SpatRasters, one per variable, ",
         "with the depth slices as layers.", call. = FALSE)
  }
  env <- lapply(env, as_grid)
  depths <- suppressWarnings(as.numeric(names(env[[1]])))
  if (anyNA(depths)) {
    stop("Name the layers of `env` by the depth of each slice, e.g. ",
         "\"0\", \"10\", \"50\".", call. = FALSE)
  }
  if (missing(background) || is.null(background)) {
    stop("voluModel needs background points in three dimensions, e.g. ",
         "from voluModel::mSampling3D().", call. = FALSE)
  }
  xyz <- function(p, what) {
    if (!is.data.frame(p) || !depth %in% names(p)) {
      stop("`", what, "` must be a data.frame with a column `", depth,
           "`.", call. = FALSE)
    }
    rp <- read_points(p, coords, points_crs)
    v <- rp$points
    if (!terra::same.crs(v, env[[1]])) v <- terra::project(v, env[[1]])
    xy <- terra::crds(v)
    given <<- c(given, seq_len(rp$n) %in% rp$kept)
    data.frame(longitude = xy[, 1], latitude = xy[, 2],
               depth = as_number(rp$data[[depth]]))
  }
  given <- NULL
  occ <- xyz(presence, "presence")
  bg <- xyz(background, "background")
  pts <- rbind(cbind(occ, resp = 1), cbind(bg, resp = NA_real_))
  vals <- as.data.frame(lapply(env, function(r) {
    suppressMessages(voluModel::xyzSample(pts[c("longitude", "latitude",
                                                "depth")], r))
  }))
  names(vals) <- names(env)
  ok <- stats::complete.cases(vals) & !is.na(pts$depth)
  dp <- list(points = data.frame(x = pts$longitude[ok],
                                 y = pts$latitude[ok],
                                 depth = pts$depth[ok], resp = pts$resp[ok],
                                 set = ifelse(is.na(pts$resp[ok]), 1L, 0L)),
             values = vals[ok, , drop = FALSE], ok = ok, given = given,
             dropped = sum(!ok), no_coords = sum(!given))
  rownames(dp$values) <- NULL
  if (!any(dp$points$resp %in% 1)) {
    stop("No presence has values in all variables of `env`.", call. = FALSE)
  }
  f <- design_folds(folds, dp)
  p <- dp$points
  md <- data.frame(p = ifelse(is.na(p$resp), 0L, 1L), dp$values,
                   check.names = FALSE)
  cd <- data.frame(longitude = p$x, latitude = p$y, depth = p$depth)
  occs <- cd[md$p == 1, , drop = FALSE]
  rownames(occs) <- NULL
  a <- list(maxent_df = md, occs = occs)
  # maxent_3D() takes the folds of presences and background apart, as
  # partition_3D() returns them (voluModel 0.2.4 and later)
  if (!is.null(f)) {
    a$wanted_partition <- list(occ_partitions = as.integer(f[md$p == 1]),
                               bg_partitions = as.integer(f[md$p == 0]))
  }
  p$fold <- if (is.null(f)) NA_integer_ else f
  structure(list(tool = "volumodel", maxent_df = md, coord_df = cd,
                 occs = occs, wanted_partition = a$wanted_partition,
                 depth_list = depths, args = a, points = p,
                 summary = design_summary(dp, f, "voluModel")),
            class = "sdm_input")
}

# Coordinate columns of a table (internal)
coords_of <- function(p, coords) {
  if (is.null(coords)) guess_coords(names(p)) else coords
}

#' @export
print.sdm_input <- function(x, ...) {
  s <- x$summary
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Input for ", s$tool, "\n\nIN SHORT\n", sep = "")
  say(paste0(s$presences, " presences",
             if (s$absences) paste0(", ", s$absences, " absences"),
             if (s$background) paste0(", ", s$background,
                                      " background points"),
             if (s$predictors) paste0("; ", s$predictors, " predictors"),
             "."))
  if (s$background_sets > 1) {
    say(paste0("The background has ", s$background_sets, " sets; one is ",
               "used here (`bg_set`). Repeat the call for the others."))
  }
  if (s$folds) {
    say(paste0(s$folds, " folds from preENM, for presences and background ",
               "alike."))
  } else if (x$tool == "enmtools") {
    say(paste0("ENMTools takes no user folds: it holds out a random share ",
               "(test.prop) or spatial blocks (test.prop = \"block\")."))
  } else if (x$tool != "wallace") {
    say("No folds given: the program will make its own partition.")
  }
  if (s$dropped) {
    say(paste0(s$dropped, " point(s) without values in all predictors ",
               "were dropped."))
  }
  if (x$tool == "wallace") {
    say(paste0("Wallace takes no user folds or background: it samples its ",
               "own background within the uploaded area."))
  }
  use <- switch(
    x$tool,
    maxent = c(paste0("Files in ", x$dir, "; run run_maxent.sh (or .bat) ",
                      "with maxent.jar, then read_maxent() on each output ",
                      "folder.")),
    enmeval = c("e <- do.call(ENMeval::ENMevaluate, c(x$args,",
                "       list(algorithm = \"maxnet\",",
                "            tune.args = list(fc = c(\"L\", \"LQ\"), rm = 1:4))))"),
    flexsdm = c("m <- flexsdm::fit_max(x$data, response = x$response,",
                "       predictors = x$predictors, partition = x$partition,",
                "       background = x$background)",
                "g <- flexsdm::fit_glm(x$pseudo_absences, response = x$response,",
                "       predictors = x$predictors, partition = x$partition)"),
    predicts = c("m <- predicts::MaxEnt(x$x, x$p, x$a)   # or dismo::maxent()",
                 "k <- 1; mk <- predicts::MaxEnt(x$x, x$p[x$p_fold != k, ],",
                 "                               x$a[x$a_fold != k, ])"),
    sdm = c("library(sdm)   # sdmData() needs sdm attached",
            "d <- do.call(sdm::sdmData, x$sdmdata)",
            paste0("m <- sdm::sdm(", names(x$sdmdata$train)[1], " ~ ., ",
                   "data = d, methods = c(\"glm\", \"rf\"))"),
            "# per fold: do.call(sdm::sdmData, x$folds[[1]])"),
    tidysdm = c("rec <- recipes::recipe(x$data, formula = class ~ .)",
                "ws <- workflowsets::workflow_set(list(default = rec),",
                "        list(glm = tidysdm::sdm_spec_glm()))",
                "ws <- workflowsets::workflow_map(ws, \"fit_resamples\",",
                "        resamples = x$folds, metrics = tidysdm::sdm_metric_set())"),
    enmtools = c("m <- ENMTools::enmtools.glm(x$species, env,",
                 "       bg.source = \"points\", test.prop = 0.2)",
                 "b <- ENMTools::env.breadth(m, env)",
                 "# x$species also feeds identity.test() and background.test()"),
    volumodel = c("layers <- voluModel::env_stack_transform(env, names(env))",
                  "m <- do.call(voluModel::maxent_3D, c(x$args,",
                  "       list(wanted_fc = c(\"L\", \"LQ\"), wanted_rm = 1:3,",
                  "            projection_layers = layers,",
                  "            depth_list = x$depth_list)))"),
    wallace = c(paste0("Files in ", x$dir, ": upload the CSV in Occ Data, ",
                       "envs/ in Env Data, m.shp (or m.csv) in Process ",
                       "Envs.")))
  cat("\nUse:\n", paste0("  ", use, "\n"), sep = "")
  invisible(x)
}

#' Read the results of the Maxent Java program
#'
#' In plain words: after Maxent has run on the files of [to_maxent()] (or
#' any Maxent run), `read_maxent()` reads its summary table back into R in
#' the forms preENM uses: the variable importance of every run as a long
#' table for [importance_stability()], the AUCs Maxent reports, and the
#' prediction grids it wrote, ready for [evaluate_models()],
#' [ensemble_models()] and [thresholds()].
#'
#' **Status and limits.** A utility for Maxent 3.4 output
#' (`maxentResults.csv`, one row per run; with replicates, also one
#' `(average)` row, which only `results` keeps). Maxent's
#' own AUCs use its background, not independent absences; evaluate the
#' predictions with [evaluate_models()] on independent points where you
#' have them.
#'
#' @param dir One or more Maxent output folders (e.g. `output_full`,
#'   `output_fold1`, ... of [to_maxent()]).
#' @param read_predictions Read the prediction grids (`.asc`, or `.tif`)
#'   that Maxent wrote next to its results, as one [terra::SpatRaster]
#'   (named `<folder>_<file>`). Its other grids are left out: the effect of
#'   clamping, the novelty maps and, with replicates, the summaries over the
#'   runs (`_avg`, `_stddev`, ...), of which [ensemble_models()] gives its own.
#' @param crs CRS of the grids, which Maxent does not record. Default: that of
#'   the grids [to_maxent()] wrote to `layers/` beside the output folder; if
#'   there are none, the grids have no CRS.
#' @return A list of class `maxent_results`: `results` (the summary table,
#'   with a column `folder`), `importance` (long: `folder`, `run`, `model`
#'   (folder and run), `variable`, `contribution`,
#'   `permutation_importance`), `evaluation`
#'   (`folder`, `run`, training and test AUC and the numbers of samples),
#'   and `predictions` (a SpatRaster or `NULL`).
#' @references Phillips, S.J., Anderson, R.P., Dudik, M., Schapire, R.E.,
#'   Blair, M.E. (2017) Opening the black box: an open-source release of
#'   Maxent. *Ecography* 40, 887-893. \doi{10.1111/ecog.03049}
#' @seealso [to_maxent()], [importance_stability()]
#' @export
#' @examples
#' # a minimal maxentResults.csv as Maxent writes it
#' d <- file.path(tempdir(), "maxent_out")
#' dir.create(d, showWarnings = FALSE)
#' writeLines(c(paste0("Species,#Training samples,Training AUC,",
#'                     "#Test samples,Test AUC,bio1 contribution,",
#'                     "bio12 contribution,bio1 permutation importance,",
#'                     "bio12 permutation importance"),
#'              "species,80,0.85,20,0.81,70.5,29.5,65.2,34.8"),
#'            file.path(d, "maxentResults.csv"))
#' mr <- read_maxent(d, read_predictions = FALSE)
#' mr$importance
read_maxent <- function(dir, read_predictions = TRUE, crs = NULL) {
  res <- list()
  imp <- list()
  ev <- list()
  preds <- list()
  for (d in dir) {
    f <- file.path(d, "maxentResults.csv")
    if (!file.exists(f)) {
      below <- list.dirs(d, full.names = FALSE, recursive = FALSE)
      below <- below[file.exists(file.path(d, below, "maxentResults.csv"))]
      stop("No maxentResults.csv in ", d, ".", if (length(below)) paste0(
        " Give the output folder(s) in it: ", paste(below, collapse = ", "),
        "."), call. = FALSE)
    }
    r <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
    folder <- basename(normalizePath(d, mustWork = FALSE))
    run <- as.character(r[[1]])
    res[[d]] <- cbind(folder = folder, r)
    cc <- grep(" contribution$", names(r), value = TRUE)
    vars <- sub(" contribution$", "", cc)
    one <- !grepl("\\(average\\)$", run)
    for (v in vars) {
      pc <- paste0(v, " permutation importance")
      imp[[length(imp) + 1]] <- data.frame(
        folder = folder, run = run[one],
        model = paste0(folder, ":", run[one]), variable = v,
        contribution = as.numeric(r[[paste0(v, " contribution")]])[one],
        permutation_importance = if (pc %in% names(r))
          as.numeric(r[[pc]])[one] else NA_real_,
        stringsAsFactors = FALSE)
    }
    col <- function(k) if (k %in% names(r)) as.numeric(r[[k]]) else
      rep(NA_real_, nrow(r))
    ev[[d]] <- data.frame(folder = folder, run = run,
                          training_samples = col("#Training samples"),
                          training_auc = col("Training AUC"),
                          test_samples = col("#Test samples"),
                          test_auc = col("Test AUC"),
                          stringsAsFactors = FALSE)[one, , drop = FALSE]
    if (read_predictions) {
      g <- list.files(d, pattern = "\\.(asc|tif)$", full.names = TRUE)
      g <- g[is_maxent_prediction(tools::file_path_sans_ext(basename(g)))]
      cr <- if (is.null(crs)) maxent_crs(d) else crs
      for (k in g) {
        r1 <- terra::rast(k)
        # (terra takes a grid without a CRS for degrees if it could be)
        if (!is.null(cr) && !file.exists(sub("\\.[^.]*$", ".prj", k)) &&
            (grepl("asc$", k) || !nzchar(terra::crs(r1)))) {
          suppressWarnings(terra::crs(r1) <- cr)
        }
        names(r1) <- paste0(folder, "_", tools::file_path_sans_ext(
          basename(k)))
        preds[[length(preds) + 1]] <- r1
      }
    }
  }
  bind <- function(z) {
    if (!length(z)) return(NULL)
    # the full model has no columns on test records, the folds do
    all <- unique(unlist(lapply(z, names)))
    z <- lapply(z, function(d) {
      d[setdiff(all, names(d))] <- NA
      d[all]
    })
    o <- do.call(rbind, unname(z))
    rownames(o) <- NULL
    o
  }
  pr <- if (length(preds)) tryCatch(terra::rast(preds), error = function(e) {
    warning("The prediction grids are not on one grid; returned as a list.",
            call. = FALSE)
    preds
  }) else NULL
  structure(list(results = bind(res), importance = bind(imp),
                 evaluation = bind(ev), predictions = pr),
            class = "maxent_results")
}

# Which grids of a Maxent output folder are predictions? (internal) `x`: file
# names without extension. Maxent adds a suffix to the name of the prediction
# for its other grids, so a name counts as one of these only beside that
# prediction; the summaries over replicates always come together.
is_maxent_prediction <- function(x) {
  extra <- "_(clamping|novel|novel_limiting)$"
  extra <- grepl(extra, x) & sub(extra, "", x) %in% c(
    x, sub("_avg$", "", x))
  stats <- "_(avg|max|median|min|stddev)$"
  base <- sub(stats, "", x)
  stats <- grepl(stats, x) & paste0(base, "_avg") %in% x &
    paste0(base, "_stddev") %in% x
  !extra & !stats
}

# CRS of the layers written by to_maxent() beside an output folder (internal)
maxent_crs <- function(d) {
  l <- list.files(file.path(dirname(normalizePath(d, mustWork = FALSE)),
                            "layers"), pattern = "\\.asc$", full.names = TRUE)
  if (!length(l)) return(NULL)
  cr <- terra::crs(terra::rast(l[1]))
  if (nzchar(cr)) cr
}

#' @export
print.maxent_results <- function(x, ...) {
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  e <- x$evaluation
  cat("Maxent results: ", length(unique(e$folder)), " folder(s), ",
      nrow(e), " run(s)\n\nIN SHORT\n", sep = "")
  if (any(!is.na(e$test_auc))) {
    say(paste0("Test AUC reported by Maxent: ",
               paste(unique(fmt3(range(e$test_auc, na.rm = TRUE))),
                     collapse = " to "), " (against Maxent's background, not ",
               "independent absences)."))
  }
  if (!is.null(x$importance)) {
    m <- tapply(x$importance$contribution, x$importance$variable, mean)
    m <- sort(m, decreasing = TRUE)
    say(paste0("Mean percent contribution: ", paste0(
      names(m), " ", formatC(m, digits = 1, format = "f"), collapse = ", "),
      ". Check its stability with importance_stability(x$importance, ",
      "value = \"permutation_importance\", run = \"model\")."))
  }
  if (!is.null(x$predictions) && inherits(x$predictions, "SpatRaster")) {
    say(paste0(terra::nlyr(x$predictions), " prediction grid(s) in ",
               "x$predictions, for evaluate_models()."))
  }
  invisible(x)
}
