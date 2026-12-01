# Validation of environmental thinning (review items R15, R17)
#
# A virtual species with a known niche (Gaussian in two correlated
# variables) is recorded with a strong spatial bias: one corner of the
# area is recorded ten times as intensely. The records are thinned by
# thin_environment(), by geographic distance (records at least d km apart,
# d chosen to keep about as many records) and by random removal to the
# same number. Measures, over replicates:
# * niche coverage: share of the environmental bins of the true niche
#   (suitability > 0.1) that hold a kept record;
# * rare combinations: share of the records in the rare part of the niche
#   (an off-diagonal corner of the correlated variables) that are kept;
# * centroid bias: distance of the mean of the kept records from the true
#   optimum, in standard deviations of the niche;
# * geographic coverage: share of 50 km blocks with records that keep one;
# * extremes kept: share of the four records holding the minimum and
#   maximum of each variable that are kept; range kept: share of each
#   variable's range spanned by the kept records (mean of the two).
# Four scenarios: a smooth or a rugged landscape, crossed with recording
# bias in geographic space (one corner) or in environmental space.
#
# Run from the package root: Rscript validation/validate_thinning.R

suppressMessages(devtools::load_all(quiet = TRUE))
crs <- "EPSG:3035"
r <- terra::rast(nrows = 200, ncols = 200, xmin = 4e6, xmax = 5e6,
                 ymin = 2.5e6, ymax = 3.5e6, crs = crs)
xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
u <- (xy[, 1] - 4e6) / 1e6
v <- (xy[, 2] - 2.5e6) / 1e6
n_rep <- 10
scenario <- function(landscape, bias) {
set.seed(1)
noise <- function(sd) stats::rnorm(nrow(xy), 0, sd)
# rugged: an elevation-like field varying over 15-40 km, which both
# variables follow (as temperature and moisture follow relief)
relief <- 0
if (landscape == "rugged") {
  z <- terra::rast(r, vals = stats::rnorm(nrow(xy)))
  z <- terra::focal(z, w = 7, fun = "mean", na.rm = TRUE)
  z <- terra::focal(z, w = 5, fun = "mean", na.rm = TRUE)
  relief <- as.vector(scale(terra::values(z, mat = FALSE)))
}
a <- 10 * u + 2 * sin(6 * v) + 3 * relief + noise(0.3)
b <- 7 * u + 4 * v + 2 * cos(5 * u) + 2 * relief + noise(0.3)
env <- c(terra::rast(r, vals = a), terra::rast(r, vals = b))
names(env) <- c("a", "b")
# niche: Gaussian around (5, 5.5) with correlated axes
mu <- c(5, 5.5)
S <- matrix(c(4, 2.4, 2.4, 4), 2)
Si <- solve(S)
dz <- cbind(a - mu[1], b - mu[2])
suit <- exp(-0.5 * rowSums((dz %*% Si) * dz))
# rare combinations: high a with low b relative to the correlation
rare_cell <- suit > 0.1 & (dz[, 1] - 0.6 * dz[, 2]) > 1.8
# recording effort ten times more intense in one corner (geographic) or
# in the lowest third of variable a (environmental: e.g. valleys)
effort <- if (bias == "corner") ifelse(u < 0.35 & v > 0.65, 10, 1) else
  ifelse(a - 10 * u < stats::quantile(a - 10 * u, 1 / 3), 10, 1)
grid_a <- seq(min(a), max(a), length.out = 25)
grid_b <- seq(min(b), max(b), length.out = 25)
bin_of <- function(x, y) paste(findInterval(x, grid_a), findInterval(y, grid_b))
niche_bins <- unique(bin_of(a[suit > 0.1], b[suit > 0.1]))
one <- function(rep) {
  set.seed(rep)
  cells <- sample(seq_along(suit), 600, prob = suit * effort)
  pts <- data.frame(x = xy[cells, 1], y = xy[cells, 2])
  th <- suppressMessages(thin_environment(pts, env, radius_km = 10,
                                          block_km = 50, block_min = 1,
                                          seed = rep, verbose = FALSE,
                                          coords = c("x", "y"),
                                          points_crs = crs))
  keep_env <- which(th$data$kept)
  th2 <- suppressMessages(thin_environment(pts, env, radius_km = 10,
                                           block_km = 50, block_min = 1,
                                           protect_rare = 0.05, seed = rep,
                                           verbose = FALSE,
                                           coords = c("x", "y"),
                                           points_crs = crs))
  keep_rare <- which(th2$data$kept)
  k <- length(keep_env)
  # geographic thinning: the distance that keeps about k records
  X <- as.matrix(pts) / 1000
  d_try <- seq(2, 100, by = 1)
  n_at <- vapply(d_try, function(d) length(thin_dist_idx(X, d)), 1)
  d <- d_try[which.min(abs(n_at - k))]
  keep_geo <- thin_dist_idx(X, d)
  keep_rnd <- sample(nrow(pts), k)
  all_c <- cells
  ends <- c(which.min(a[all_c]), which.max(a[all_c]), which.min(b[all_c]),
            which.max(b[all_c]))
  meas <- function(i) {
    ci <- cells[i]
    data.frame(
      kept = length(i),
      extremes_kept = mean(ends %in% i),
      range_kept = mean(c(diff(range(a[ci])) / diff(range(a[all_c])),
                          diff(range(b[ci])) / diff(range(b[all_c])))),
      niche_coverage = mean(niche_bins %in% bin_of(a[ci], b[ci])),
      rare_kept = if (any(rare_cell[cells])) sum(rare_cell[ci]) /
        sum(rare_cell[cells]) else NA,
      centroid_bias_sd = sqrt(sum((c(mean(a[ci]), mean(b[ci])) - mu)^2 /
                                    diag(S))),
      geo_coverage = mean(unique(paste(floor(X[, 1] / 50),
                                       floor(X[, 2] / 50))) %in%
                            unique(paste(floor(X[i, 1] / 50),
                                         floor(X[i, 2] / 50)))))
  }
  rbind(cbind(method = "all records", meas(seq_along(cells))),
        cbind(method = "environmental", meas(keep_env)),
        cbind(method = "environmental + protect_rare 0.05", meas(keep_rare)),
        cbind(method = paste0("geographic"), meas(keep_geo)),
        cbind(method = "random", meas(keep_rnd)))
}
res <- do.call(rbind, lapply(seq_len(n_rep), one))
summ <- do.call(rbind, lapply(split(res, res$method), function(d) {
  data.frame(landscape = landscape, bias = bias,
             method = d$method[1], kept = stats::median(d$kept),
             niche_coverage = mean(d$niche_coverage),
             extremes_kept = mean(d$extremes_kept),
             range_kept = mean(d$range_kept),
             rare_kept = mean(d$rare_kept, na.rm = TRUE),
             centroid_bias_sd = mean(d$centroid_bias_sd),
             geo_coverage = mean(d$geo_coverage))
}))
summ[match(c("all records", "environmental",
             "environmental + protect_rare 0.05", "geographic",
             "random"), summ$method), ]
}
summ <- rbind(scenario("smooth", "corner"), scenario("smooth", "environment"),
              scenario("rugged", "corner"), scenario("rugged", "environment"))
out <- c("# Validation: environmental thinning (R15, R17)", "",
         paste0("Run ", format(Sys.time(), "%Y-%m-%d"), ", preENM ",
                utils::packageVersion("preENM"), ", ", n_rep,
                " replicates of 600 biased records per scenario. ",
                "Landscape smooth: both variables change gradually with ",
                "position; rugged: both also follow an elevation-like ",
                "field varying over 15-40 km. Bias corner: one corner ",
                "recorded 10x more; bias environment: the lowest third of ",
                "variable a relative to its trend (e.g. valleys) recorded ",
                "10x more. Geographic thinning and random removal keep ",
                "about as many records as environmental thinning."),
         "", "| landscape | bias | method | records kept | niche coverage | extremes kept | range kept | rare combinations kept | centroid bias (SD) | geographic coverage |",
         "|---|---|---|---|---|---|---|---|---|---|",
         sprintf("| %s | %s | %s | %.0f | %.2f | %.2f | %.3f | %.2f | %.2f | %.2f |",
                 summ$landscape, summ$bias, summ$method,
                 summ$kept, summ$niche_coverage, summ$extremes_kept,
                 summ$range_kept, summ$rare_kept,
                 summ$centroid_bias_sd, summ$geo_coverage),
         "", "Niche coverage is counted on a 25 x 25 grid of the two variables,",
         "finer than the bins of thin_environment(), so a thinned set covers",
         "fewer of these cells than all records even though every occupied",
         "bin of its own grid keeps a record.")
writeLines(out, "validation/results/validate_thinning.md")
cat(out, sep = "\n")
