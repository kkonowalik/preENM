# Hand a community matrix to Hmsc, and its predictions back to maps --------

#' Arguments for Hmsc (joint species distribution models) from preENM
#'
#' **In plain words.** Hmsc (Hierarchical Modelling of Species
#' Communities; Ovaskainen et al. 2017; Tikhonov et al. 2020) fits one
#' model for many species at once: each species responds to the
#' predictors, as in an ordinary distribution model, and what the
#' predictors leave unexplained is shared between species through a few
#' "latent factors", from which the model estimates which species occur
#' together more (or less) often than their environments explain.
#' `to_hmsc()` turns a [community_matrix()] and the predictor rasters into
#' the arguments of `Hmsc::Hmsc()`, with preENM's folds for
#' `Hmsc::computePredictedValues()`. preENM fits nothing: you run Hmsc
#' (see Examples and the manual article "Joint species distribution
#' models with Hmsc"), and [hmsc_grid()] and [hmsc_maps()] prepare the
#' predictions to rasters, which then go to [evaluate_models()] and the
#' rest of preENM like those of any other model.
#'
#' **What the result holds.**
#' * `Y`: the presence-absence matrix (sites x species).
#' * `XData`: the predictor values at the sites (cell centres), one column
#'   per layer of `env`; sites without values in every layer are dropped,
#'   with a message.
#' * `XFormula`: `~ var1 + var2 + ...` (linear terms), or your `formula`,
#'   e.g. `~ poly(bio1, 2, raw = TRUE) + bio12` for a unimodal response.
#' * `studyDesign` and, with `spatial`, `ranLevels`: a spatial random level
#'   named `site`. It adds to each species a smooth surface over space for
#'   what the predictors miss (dispersal limitation, history, unmeasured
#'   conditions, uneven recording), estimated through the shared latent
#'   factors. `"nngp"` (nearest-neighbour Gaussian process, Tikhonov et al.
#'   2020b) is fast for hundreds or thousands of sites; `"full"` is exact
#'   but slow beyond a few hundred; `"none"` fits no spatial level, and the
#'   latent factors are then shared at the level of sites without spatial
#'   structure.
#' * `sData`: the coordinates of the sites for the spatial level, in km.
#'   Longitude and latitude are projected to a Lambert azimuthal
#'   equal-area projection centred on the sites, so that distances are in
#'   km; projected coordinates in metres are divided by 1000.
#' * `partition`: the fold of every site, from `folds`, for
#'   `Hmsc::computePredictedValues(m, partition = x$partition)`.
#' * `args`: the arguments of `Hmsc::Hmsc()`, for
#'   `do.call(Hmsc::Hmsc, x$args)`.
#'
#' **Projecting a model with a spatial random level.** When an Hmsc model
#' with a spatial level predicts to new sites, the latent factors there are
#' interpolated from those of the calibration sites (`prepareGradient()`
#' with `sDataNew`, `predictEtaMean = TRUE`). The prediction is then the
#' response to the predictors *plus* the residual spatial pattern of the
#' present-day data. In a projection to other times this residual pattern
#' stays as it is today, with the coordinates: where a species is absent
#' today for reasons the predictors miss (it never arrived, was cleared,
#' was never recorded), the model carries that absence into the past or
#' future too. This helps predictions of the present and can mislead
#' projections to other climates, all the more when the random level
#' explains much of the variance (see `Hmsc::computeVariancePartitioning()`).
#' To see how much of a projection comes from it, fit the same model with
#' `spatial = "none"` and compare the two projections (e.g. with
#' [transfer_bias_test()] or simply their difference).
#'
#' **Residual associations are not interactions.** The residual
#' correlations between species (`Hmsc::computeAssociations()`) show which
#' species occur together more or less than their environments explain.
#' They can come from interactions, but also from shared responses to
#' unmeasured conditions, shared dispersal history, how the sites were
#' chosen (e.g. sites where all species are assumed absent) and the grain
#' (Zurell et al. 2018; Blanchet et al. 2020; Poggiato et al. 2021).
#'
#' **Status and limits.** A utility: the formats follow Hmsc 3.3. preENM
#' does not choose priors, the number of latent factors or the MCMC
#' settings; check convergence in Hmsc (effective sample size and the
#' Gelman diagnostic of `Hmsc::convertToCodaObject()`) before using a
#' model.
#'
#' @param x A `community_matrix` from [community_matrix()].
#' @param env Predictor rasters ([terra::SpatRaster]); their values are
#'   read at the sites only.
#' @param folds Optional folds of the sites: an integer vector (one per site
#'   of `x`) or a function of the sites table (`x$sites`, with `x` and `y`
#'   in the CRS of the template), e.g. `function(s) spatial_folds(s, k = 4,
#'   block_size = 100, coords = c("x", "y"))`.
#' @param spatial `"nngp"`, `"full"` or `"none"`.
#' @param n_neighbours Neighbours of the NNGP spatial level.
#' @param formula Optional one-sided formula of the fixed effects.
#' @param distr Distribution of the response: `"probit"` for presence and
#'   absence.
#' @return An object of class `hmsc_input` (see *What the result holds*),
#'   with `sites` (the sites used, with their fold) and `settings`.
#' @references Ovaskainen, O., Tikhonov, G., Norberg, A., Blanchet, F.G.,
#'   Duan, L., Dunson, D., Roslin, T., Abrego, N. (2017) How to make more out
#'   of community data? A conceptual framework and its implementation as
#'   models and software. *Ecology Letters* 20, 561-576.
#'   \doi{10.1111/ele.12757}
#'
#'   Tikhonov, G., Opedal, O.H., Abrego, N., Lehikoinen, A., de Jonge,
#'   M.M.J., Oksanen, J., Ovaskainen, O. (2020) Joint species distribution
#'   modelling with the R-package Hmsc. *Methods in Ecology and Evolution*
#'   11, 442-447. \doi{10.1111/2041-210X.13345}
#'
#'   Tikhonov, G., Duan, L., Abrego, N., Newell, G., White, M., Dunson, D.,
#'   Ovaskainen, O. (2020b) Computationally efficient joint species
#'   distribution modeling of big spatial data. *Ecology* 101, e02929.
#'   \doi{10.1002/ecy.2929}
#'
#'   Warton, D.I., Blanchet, F.G., O'Hara, R.B., Ovaskainen, O., Taskinen,
#'   S., Walker, S.C., Hui, F.K.C. (2015) So many variables: joint modeling
#'   in community ecology. *Trends in Ecology & Evolution* 30, 766-779.
#'   \doi{10.1016/j.tree.2015.09.007}
#'
#'   Zurell, D., Pollock, L.J., Thuiller, W. (2018) Do joint species
#'   distribution models reliably detect interspecific interactions from
#'   co-occurrence data in homogenous environments? *Ecography* 41,
#'   1812-1819. \doi{10.1111/ecog.03315}
#'
#'   Blanchet, F.G., Cazelles, K., Gravel, D. (2020) Co-occurrence is not
#'   evidence of ecological interactions. *Ecology Letters* 23, 1050-1063.
#'   \doi{10.1111/ele.13525}
#'
#'   Poggiato, G., Munkemuller, T., Bystrova, D., Arbel, J., Clark, J.S.,
#'   Thuiller, W. (2021) On the interpretations of joint modeling in
#'   community ecology. *Trends in Ecology & Evolution* 36, 391-401.
#'   \doi{10.1016/j.tree.2021.01.002}
#' @seealso [community_matrix()], [hmsc_grid()], [hmsc_maps()],
#'   [evaluate_models()]
#' @export
#' @examples
#' set.seed(1)
#' r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 40,
#'                  ymax = 50, crs = "EPSG:4326")
#' env <- c(terra::init(r, "x"), terra::init(r, "y"))
#' names(env) <- c("east", "north")
#' xy <- terra::xyFromCell(r, 1:100)
#' rec <- do.call(rbind, lapply(1:100, function(k) {
#'   sp <- c("sp_a", if (xy[k, 1] < 6) "sp_b", if (xy[k, 2] > 45) "sp_c")
#'   v <- rep(1:6, each = length(sp))
#'   keep <- runif(length(v)) < 0.6
#'   data.frame(species = rep(sp, 6)[keep], lon = unname(xy[k, 1]),
#'              lat = unname(xy[k, 2]),
#'              eventDate = paste0("2020-01-0", v[keep]))
#' }))
#' cm <- community_matrix(rec, r, min_records = 5)
#' hm <- to_hmsc(cm, env, folds = function(s) spatial_folds(
#'   s, k = 3, block_size = 300, coords = c("x", "y"), seed = 1))
#' hm
#' \donttest{
#' if (requireNamespace("Hmsc", quietly = TRUE)) {
#'   m <- do.call(Hmsc::Hmsc, hm$args)
#'   m <- Hmsc::sampleMcmc(m, samples = 50, transient = 50, nChains = 1,
#'                         verbose = 0)       # far too short for real use
#'   g <- hmsc_grid(hm, env)
#'   gr <- Hmsc::prepareGradient(m, XDataNew = g$XDataNew,
#'                               sDataNew = g$sDataNew)
#'   pr <- predict(m, Gradient = gr, expected = TRUE, predictEtaMean = TRUE)
#'   maps <- hmsc_maps(pr, g)     # one layer per species, for preENM
#'   terra::plot(maps)
#' }
#' }
to_hmsc <- function(x, env, folds = NULL,
                    spatial = c("nngp", "full", "none"), n_neighbours = 10,
                    formula = NULL, distr = "probit") {
  if (!inherits(x, "community_matrix")) {
    stop("`x` must come from community_matrix().", call. = FALSE)
  }
  spatial <- match.arg(spatial)
  env <- as_grid(env)
  sites <- x$sites
  if (!nrow(sites)) {
    stop("The community matrix has no sites: no cell is complete enough. Use ",
         "a coarser grid, a lower `threshold` or fewer `min_records` in ",
         "community_matrix().", call. = FALSE)
  }
  if (!terra::same.crs(env, x$settings$crs)) {
    v <- terra::project(terra::vect(as.matrix(sites[c("x", "y")]),
                                    crs = x$settings$crs), env)
    exy <- terra::crds(v)
  } else {
    exy <- as.matrix(sites[c("x", "y")])
  }
  vals <- terra::extract(env, exy)
  ok <- stats::complete.cases(vals)
  if (any(!ok)) {
    message(sum(!ok), " site(s) without values in every layer of `env` ",
            "were dropped.")
  }
  f <- NULL
  if (!is.null(folds)) {
    f <- if (is.function(folds)) folds(sites) else folds
    f <- as.vector(f)
    if (length(f) != nrow(sites)) {
      stop("`folds` must give one fold per site (", nrow(sites), ").",
           call. = FALSE)
    }
    if (length(unique(f[ok & !is.na(f)])) < 2) {
      stop("`folds` must hold at least two folds.", call. = FALSE)
    }
    if (anyNA(f[ok])) stop("Every site needs a fold.", call. = FALSE)
  }
  sites <- sites[ok, , drop = FALSE]
  Y <- x$Y[ok, , drop = FALSE]
  XData <- as.data.frame(vals[ok, , drop = FALSE])
  rownames(XData) <- sites$site
  # coordinates for the spatial level, in km
  kmp <- hmsc_km_crs(x$settings$crs, sites)
  sxy <- hmsc_km(as.matrix(sites[c("x", "y")]), x$settings$crs, kmp)
  sData <- data.frame(x = sxy[, 1], y = sxy[, 2], row.names = sites$site)
  XFormula <- if (is.null(formula)) {
    stats::as.formula(paste("~", paste(formula_name(names(XData)),
                                       collapse = " + ")))
  } else formula
  sd <- data.frame(site = factor(sites$site, levels = sites$site))
  rl <- NULL
  if (spatial != "none" && requireNamespace("Hmsc", quietly = TRUE)) {
    rl <- if (spatial == "nngp") {
      Hmsc::HmscRandomLevel(sData = sData, sMethod = "NNGP",
                            nNeighbours = min(n_neighbours, nrow(sData) - 1))
    } else Hmsc::HmscRandomLevel(sData = sData, sMethod = "Full")
  } else if (spatial == "none" && requireNamespace("Hmsc", quietly = TRUE)) {
    rl <- Hmsc::HmscRandomLevel(units = sd$site)
  }
  args <- list(Y = Y, XData = XData, XFormula = XFormula,
               studyDesign = sd, distr = distr)
  if (!is.null(rl)) args$ranLevels <- list(site = rl)
  if (!is.null(f)) f <- as.integer(f[ok])
  sites$fold <- if (is.null(f)) NA_integer_ else f
  structure(list(Y = Y, XData = XData, XFormula = XFormula,
                 studyDesign = sd, ranLevels = args$ranLevels,
                 sData = sData, partition = f, args = args, sites = sites,
                 settings = list(spatial = spatial,
                                 n_neighbours = n_neighbours,
                                 distr = distr, km_crs = kmp,
                                 crs = x$settings$crs,
                                 layers = names(env),
                                 hmsc = requireNamespace("Hmsc",
                                                         quietly = TRUE),
                                 dropped = sum(!ok))),
            class = "hmsc_input")
}

# The CRS for spatial coordinates in km (internal): a Lambert azimuthal
# equal-area projection centred on the sites for longitude/latitude, the
# CRS itself (divided by 1000) otherwise
hmsc_km_crs <- function(crs, sites) {
  if (!terra::is.lonlat(terra::rast(crs = crs))) return(NA_character_)
  ll <- terra::crds(terra::project(terra::vect(
    as.matrix(sites[c("x", "y")]), crs = crs), "EPSG:4326"))
  sprintf("+proj=laea +lat_0=%.4f +lon_0=%.4f +datum=WGS84 +units=km",
          mean(range(ll[, 2])), mean(range(ll[, 1])))
}

# Coordinates in km (internal)
hmsc_km <- function(xy, crs, km_crs) {
  if (is.na(km_crs)) return(xy * unit_m(crs) / 1000)
  terra::crds(terra::project(terra::vect(xy, crs = crs), km_crs))
}

#' @export
print.hmsc_input <- function(x, ...) {
  s <- x$settings
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Input for Hmsc\n\nIN SHORT\n")
  say(paste0(nrow(x$Y), " sites x ", ncol(x$Y), " species, ",
             ncol(x$XData), " predictor(s): ",
             paste(names(x$XData), collapse = ", "), "; response ",
             s$distr, "."))
  say(switch(s$spatial,
             nngp = paste0("Spatial random level `site`: nearest-neighbour ",
                           "Gaussian process (", min(s$n_neighbours,
                                                     nrow(x$Y) - 1),
                           " neighbours) on coordinates in km."),
             full = "Spatial random level `site`: full Gaussian process on coordinates in km.",
             none = "Random level `site` without spatial structure."))
  if (!s$hmsc) {
    say("Hmsc is not installed: ranLevels are missing from x$args (install.packages(\"Hmsc\")).")
  }
  if (!is.null(x$partition)) {
    say(paste0(length(unique(x$partition)), " folds from preENM for ",
               "computePredictedValues(partition = x$partition)."))
  }
  if (s$dropped) say(paste0(s$dropped, " site(s) without predictor values ",
                            "were dropped."))
  if (s$spatial != "none") {
    say(paste0("In projections to other times the spatial level carries ",
               "today's residual pattern along: compare with a model ",
               "without it (spatial = \"none\"); see ?to_hmsc."))
  }
  cat("\nUse:\n",
      "  m <- do.call(Hmsc::Hmsc, x$args)\n",
      "  m <- Hmsc::sampleMcmc(m, thin = 10, samples = 250, transient = 2500,\n",
      "                        nChains = 4)\n",
      "  cv <- Hmsc::computePredictedValues(m, partition = x$partition)\n",
      "  Hmsc::evaluateModelFit(m, cv)\n", sep = "")
  invisible(x)
}

#' Prepare a grid for Hmsc predictions, and turn them into maps
#'
#' **In plain words.** To map an Hmsc model, it predicts at every cell of
#' a grid. `hmsc_grid()` reads the predictor values of the cells and their
#' coordinates in the same km units as the model's spatial level, ready for
#' `Hmsc::prepareGradient(m, XDataNew = g$XDataNew, sDataNew = g$sDataNew)`
#' and `predict()`. `hmsc_maps()` turns the predictions back into rasters,
#' one layer per species (the mean over posterior samples, or another
#' summary), so that they can be evaluated, combined and thresholded in
#' preENM like the predictions of any model.
#'
#' For a projection to another time or place, give the predictor rasters of
#' that time or place as `env` (same layer names as for the model). Read the
#' note on projections with a spatial random level in [to_hmsc()].
#'
#' **Memory.** Every cell with values in all layers is a new site for Hmsc,
#' and Hmsc predicts site by site: for a fine grid over a large area this is
#' slow and large. Use `mask` (e.g. the accessible area) or an aggregated
#' grid ([terra::aggregate()]).
#'
#' **Status and limits.** Utilities; they read and arrange values and
#' predict nothing.
#'
#' @param x An `hmsc_input` from [to_hmsc()].
#' @param env Predictor rasters for the predictions, with the layers used in
#'   the model.
#' @param mask Optional polygon ([terra::SpatVector], `sf`, or an `m_area`
#'   from [delimit_m()]) to predict within.
#' @param pred Predictions from `predict()` of Hmsc: a list of matrices
#'   (posterior samples, sites x species) or one matrix.
#' @param grid The result of `hmsc_grid()` used for the predictions.
#' @param fun Summary over posterior samples: `"mean"` (default), `"median"`
#'   or `"sd"` (the posterior uncertainty).
#' @return `hmsc_grid()`: a list with `XDataNew` (predictor values of the
#'   cells), `sDataNew` (a list with the km coordinates of the cells, for the
#'   level `site`), `cells` and `template`. `hmsc_maps()`: a
#'   [terra::SpatRaster] with one layer per species.
#' @references Tikhonov, G., Opedal, O.H., Abrego, N., Lehikoinen, A., de
#'   Jonge, M.M.J., Oksanen, J., Ovaskainen, O. (2020) Joint species
#'   distribution modelling with the R-package Hmsc. *Methods in Ecology
#'   and Evolution* 11, 442-447. \doi{10.1111/2041-210X.13345}
#' @seealso [to_hmsc()]
#' @export
#' @examples
#' # see ?to_hmsc
hmsc_grid <- function(x, env, mask = NULL) {
  if (!inherits(x, "hmsc_input")) {
    stop("`x` must come from to_hmsc().", call. = FALSE)
  }
  env <- as_grid(env)
  miss <- setdiff(names(x$XData), names(env))
  if (length(miss)) {
    stop("`env` lacks the layer(s) ", paste(miss, collapse = ", "),
         " used in the model.", call. = FALSE)
  }
  env <- env[[names(x$XData)]]
  if (!is.null(mask)) {
    poly <- terra::vect(as_sfc(mask, "mask"))
    poly <- terra::project(poly, env)
    env <- terra::mask(terra::crop(env, poly, snap = "out"), poly)
  }
  v <- terra::values(env, dataframe = TRUE)
  cells <- which(stats::complete.cases(v))
  if (!length(cells)) stop("No cell has values in every layer.",
                           call. = FALSE)
  xy <- terra::xyFromCell(env, cells)
  if (!terra::same.crs(env, x$settings$crs)) {
    xy <- terra::crds(terra::project(terra::vect(xy, crs = terra::crs(env)),
                                     x$settings$crs))
  }
  km <- hmsc_km(xy, x$settings$crs, x$settings$km_crs)
  nm <- paste0("cell_", cells)
  XDataNew <- v[cells, , drop = FALSE]
  rownames(XDataNew) <- nm
  sNew <- data.frame(x = km[, 1], y = km[, 2], row.names = nm)
  list(XDataNew = XDataNew, sDataNew = list(site = sNew), cells = cells,
       template = terra::rast(env[[1]]))
}

#' @rdname hmsc_grid
#' @export
hmsc_maps <- function(pred, grid, fun = c("mean", "median", "sd")) {
  fun <- match.arg(fun)
  if (is.matrix(pred)) pred <- list(pred)
  if (!is.list(pred) || !all(vapply(pred, is.matrix, logical(1)))) {
    stop("`pred` must be the list of matrices returned by predict(), or a ",
         "matrix.", call. = FALSE)
  }
  a <- simplify2array(pred)
  if (length(dim(a)) == 2) dim(a) <- c(dim(a), 1)
  if (dim(a)[1] != length(grid$cells)) {
    stop("`pred` has ", dim(a)[1], " sites, the grid ", length(grid$cells),
         ": predict on the gradient made from this grid.", call. = FALSE)
  }
  s <- apply(a, c(1, 2), switch(fun, mean = mean, median = stats::median,
                                sd = stats::sd))
  if (is.null(dim(s))) s <- matrix(s, ncol = 1)
  sp <- colnames(pred[[1]])
  if (is.null(sp)) sp <- paste0("species_", seq_len(ncol(s)))
  out <- terra::rast(grid$template, nlyrs = ncol(s))
  m <- matrix(NA_real_, terra::ncell(out), ncol(s))
  m[grid$cells, ] <- s
  out <- terra::setValues(out, m)
  names(out) <- sp
  out
}
