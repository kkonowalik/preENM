# Real sdm, flexsdm and Hmsc models from preENM's data design and back, on
# simulated data. Writes nothing outside R's temporary folder.
# Usage: Rscript validation/run_programs.R [steps, separated by commas]
base <- normalizePath(dirname(gsub("~+~", " ", sub("^--file=", "", grep(
  "^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)), "/")
a <- commandArgs(TRUE)
steps <- strsplit(if (length(a)) a[1] else "sdm,flexsdm,hmsc", ",")[[1]]
options(warn = 1)
suppressMessages(pkgload::load_all(dirname(base), quiet = TRUE))
v <- function(p) if (requireNamespace(p, quietly = TRUE))
  as.character(utils::packageVersion(p)) else "missing"
cat(R.version.string, "| sdm", v("sdm"), "| flexsdm", v("flexsdm"), "| Hmsc",
    v("Hmsc"), "\n")
setwd(tempdir())
step <- function(name, expr) {
  if (!name %in% steps) return(invisible())
  t0 <- Sys.time()
  ex <- substitute(expr)
  r <- tryCatch({
    suppressMessages(eval(ex, globalenv()))
    "ok"
  }, error = function(z) paste("ERROR:", conditionMessage(z)))
  cat(sprintf("== %-8s %s (%.0f s)\n", name, r,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
sim <- simulate_enm_data(seed = 1, n_presence = 120)
bg <- suppressMessages(sample_background(sim$env, n = 600, seed = 1))
blocks <- function(p) spatial_folds(p, k = 3, block_size = 60, seed = 1)
sc <- function(p) {
  e <- suppressWarnings(evaluate_models(p, sim$presence, sim$absence,
                                        data_type = "absence"))
  print(as.data.frame(e)[c("model", "AUC", "TSS", "Boyce")], digits = 3,
        row.names = FALSE)
}
step("sdm", {
  library(sdm)
  sd <- to_sdm(sim$presence, sim$env, background = bg, folds = blocks)
  d <- do.call(sdmData, sd$sdmdata)
  ms <- sdm(species ~ ., data = d, methods = c("glm", "brt", "rf"))
  sc(predict(ms, sim$env, filename = ""))
  for (k in seq_along(sd$folds)) {
    mf <- sdm(species ~ ., data = do.call(sdmData, sd$folds[[k]]),
              methods = c("glm", "rf"))
    e <- getEvaluation(mf, wtest = "test.indep", stat = c("AUC", "TSS"))
    cat("  fold", k, "held-out AUC", round(e$AUC, 2), "\n")
  }
})
step("flexsdm", {
  fx <- to_flexsdm(sim$presence, sim$env, background = bg, folds = blocks)
  mx <- flexsdm::fit_max(fx$data, response = fx$response,
                         predictors = fx$predictors, partition = fx$partition,
                         background = fx$background)
  gl <- flexsdm::fit_glm(fx$pseudo_absences, response = fx$response,
                         predictors = fx$predictors, partition = fx$partition)
  rf <- flexsdm::fit_raf(fx$pseudo_absences, response = fx$response,
                         predictors = fx$predictors, partition = fx$partition)
  for (m in list(mx, gl, rf)) cat("  held-out AUC", m$performance$model[1],
                                  round(m$performance$AUC_mean[1], 2), "\n")
  pr <- flexsdm::sdm_predict(models = list(mx, gl, rf), pred = sim$env)
  pr <- terra::rast(pr)
  sc(pr)
})
step("hmsc", {
  library(Hmsc)
  set.seed(1)
  env <- terra::aggregate(sim$env, 4)
  z <- terra::scale(env)
  b <- rbind(sp_a = c(2, 0), sp_b = c(-2, 0), sp_c = c(0, 2), sp_d = c(0, -2))
  truth <- terra::rast(lapply(rownames(b), function(k)
    stats::setNames(1 / (1 + exp(-(b[k, 1] * z[[1]] + b[k, 2] * z[[2]]))), k)))
  n <- terra::ncell(env)
  xy <- terra::xyFromCell(env, seq_len(n))
  tr <- terra::values(truth)
  rec <- do.call(rbind, lapply(rownames(b), function(k) {
    i <- which(stats::runif(n) < tr[, k])
    data.frame(species = k, x = rep(xy[i, 1], each = 4),
               y = rep(xy[i, 2], each = 4),
               eventDate = rep(paste0("2020-01-0", 1:4), length(i)))
  }))
  cm <- community_matrix(rec, env[[1]], coords = c("x", "y"), min_records = 4)
  print(cm)
  for (sp in c("none", "nngp")) {
    hm <- to_hmsc(cm, env, spatial = sp, n_neighbours = 6,
      folds = function(s) spatial_folds(s, k = 2, block_size = 60,
                                        coords = c("x", "y"), seed = 1))
    m <- sampleMcmc(do.call(Hmsc, hm$args), thin = 1, samples = 150,
                    transient = 150, nChains = 2, verbose = 0)
    fit <- evaluateModelFit(hM = m, predY = computePredictedValues(
      m, partition = hm$partition, verbose = FALSE))
    cat("  spatial =", sp, "| sites", nrow(cm$Y), "| held-out AUC",
        round(fit$AUC, 2), "\n")
    g <- hmsc_grid(hm, env)
    pr <- predict(m, Gradient = prepareGradient(m, g$XDataNew, g$sDataNew),
                  expected = TRUE, predictEtaMean = TRUE)
    maps <- hmsc_maps(pr, g)
    r <- vapply(names(truth), function(k) stats::cor(
      terra::values(maps[[k]])[, 1], tr[, k], use = "complete.obs"), 1)
    cat("  correlation of the maps with the true probability:", round(r, 2),
        "\n")
  }
})
