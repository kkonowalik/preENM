# Figures of the articles that are made from simulated data.
# Run from the package root: Rscript dev/figures.R
# Each figure is written to man/figures/ and shown in the article named in
# the comment above it.

suppressMessages(devtools::load_all(quiet = TRUE))
out <- function(f) file.path("man", "figures", f)
base_png <- function(f, w = 2400, h = 1200, expr) {
  grDevices::png(out(f), width = w, height = h, res = 160)
  on.exit(grDevices::dev.off())
  expr
}
sim <- simulate_enm_data(seed = 1, n_presence = 200)

# 2. Accessible area: link lengths and clusters; stability of L; availability
lk <- linking_distance(sim$presence, thin_km = 5, link_search = c(20, 200))
plot_linking(lk, file = out("linking.png"), width = 2100, height = 1500)
st <- linking_stability(sim$presence, thin_km = c(2, 5, 10),
                        link_search = list(c(10, 100), c(20, 200),
                                           c(40, 300)), n_rep = 10)
plot_linking_stability(st, file = out("linking_stability.png"),
                       width = 2100, height = 1350)
skewed <- sim$env
skewed$env1 <- skewed$env1^6          # most of M at low values of env1
av <- m_availability(skewed, sim$presence)
plot_m_availability(av, file = out("m_availability.png"), width = 2400,
                    height = 1500)

# 2. Survey area: a target group recorded densely in the west only; the
# species is recorded across the whole range, sparsely in the east
set.seed(21)
target_sv <- rbind(data.frame(lon = runif(600, 8, 14), lat = runif(600, 47, 53)),
                   data.frame(lon = runif(12, 14, 19), lat = runif(12, 47, 53)))
focal_sv <- rbind(data.frame(lon = runif(60, 9, 13.5), lat = runif(60, 48, 52)),
                  data.frame(lon = runif(10, 14, 18), lat = runif(10, 48, 52)))
sv2 <- survey_area(target_sv, focal = focal_sv, link_km = 100, thin_km = 5)
m_sv <- delimit_m(focal_sv, link_km = 150, thin_km = 5)
plot_survey_area(sv2, m = m_sv, file = out("survey_area.png"), width = 2100, height = 1800)

# 4.2 Composite bioclim: bio8 switches quarters, temp_wet_weighted does not.
# Two rainy seasons, a cold early spring and a warm late summer, whose
# sizes change gradually from west to east: the wettest quarter switches
# from spring to summer in the middle. Temperature falls to the north.
r <- terra::rast(nrows = 80, ncols = 120, xmin = 0, xmax = 12, ymin = 40,
                 ymax = 48, nlyrs = 12)
x <- terra::init(r[[1]], "x") / 12
y <- terra::init(r[[1]], "y")
season <- sin((1:12 - 4) / 12 * 2 * pi)
tmax <- terra::rast(lapply(1:12, function(m) 34 - 1.5 * (y - 40) +
                               11 * season[m]))
tmin <- tmax - 10
spring <- exp(-((1:12 - 3)^2) / 2)
summer <- exp(-((1:12 - 8)^2) / 2)
prec <- terra::rast(lapply(1:12, function(m) {
  20 + 90 * (1 - x) * spring[m] + 90 * x * summer[m]
}))
ci <- climate_indices(tmax, tmin, prec, indices = c("bio8", "temp_wet_weighted"))
base_png("bio8_temp_wet_weighted.png", 2400, 1000, terra::plot(
  ci[[c("bio8", "temp_wet_weighted")]],
  main = c("bio8: mean temperature of the wettest quarter",
           "temp_wet_weighted: precipitation-weighted mean temperature")))
# where bio8 switches quarters, and by how much the quarter won
bq <- bioclim_quarters((tmax + tmin) / 2, prec, indices = "bio8")
plot_bioclim_quarters(bq, file = out("bioclim_quarters.png"), width = 3750,
                      height = 1650)
# how much the weighted indices depend on the weight function
ws <- weight_sensitivity(tmax, tmin, prec)
plot_weight_sensitivity(ws, file = out("weight_sensitivity.png"))

# 4.4 Terrain indices from real relief: the volcano data of R (Maunga
# Whau, Auckland; 10 m grid)
dem <- terra::rast(t(volcano)[ncol(volcano):1, ], crs = "EPSG:2193",
                   extent = terra::ext(0, 870, 0, 610))
ti <- topo_indices(dem, radius = c(3, 10))
base_png("terrain.png", 2700, 1500, terra::plot(
  c(dem, ti[[c("slope", "northness", "tpi_10", "twi", "hli")]]),
  main = c("elevation (m)", "slope (degrees)", "northness", "TPI (10 cells)",
           "wetness index", "heat load index"), nc = 3))

# 5. Imprecise records: replicates within each record's uncertainty
occ <- sim$presence[1:90, ]
occ$coordinateUncertaintyInMeters <- rep(c(0, 5000, 25000), 30)
j <- jitter_uncertainty(occ, sim$env, n = 10, seed = 1)
plot_jitter(j, file = out("jitter.png"), width = 2100, height = 1350)

# 8. Was the target group recorded like the focal species?
set.seed(1)
target <- data.frame(lon = runif(3000, 14, 24), lat = runif(3000, 49, 55),
                     year = sample(1950:2024, 3000, replace = TRUE),
                     basisOfRecord = sample(c("HUMAN_OBSERVATION",
                                              "PRESERVED_SPECIMEN"), 3000,
                                            replace = TRUE))
focal <- target[sample(3000, 200), ]
focal$year <- sample(2005:2024, 200, replace = TRUE)
focal$basisOfRecord <- "HUMAN_OBSERVATION"
tg <- target_group_check(focal, target)
plot_target_group(tg, file = out("target_group.png"), width = 2100,
                  height = 1200)

# 9. Aggregation of the records against random points
sa <- sampling_aggregation(sim$presence, sim$env,
                           grains = c(10, 25, 50, 100), n_null = 49)
plot_sampling_aggregation(sa, file = out("sampling_aggregation.png"),
                          width = 1800, height = 1200)

# 14. Where a projection extrapolates (calibration area: the west)
m <- terra::crop(sim$env, terra::ext(14, 20, 49, 55))
proj <- sim$env
proj$env1 <- proj$env1 + 0.1
ex <- extrapolation_risk(m, proj)
base_png("extrapolation.png", 2700, 950, terra::plot(
  ex$raster[[c("nt1", "nt2", "mop")]], nc = 3,
  main = c("NT1: outside the range (< 0)", "NT2: Mahalanobis (> 1 novel)",
           "MOP: distance to the reference")))

# 18.4 Stability of variable importance over runs and algorithms
set.seed(1)
imp <- expand.grid(variable = c("bio1", "bio12", "gdd", "slope", "soil_ph"),
                   run = 1:10, algorithm = c("GLM", "RF", "Maxent"),
                   stringsAsFactors = FALSE)
imp$importance <- c(bio1 = 35, bio12 = 30, gdd = 18, slope = 10,
                    soil_ph = 7)[imp$variable] +
  stats::rnorm(nrow(imp), 0, 7)
is <- importance_stability(imp, algorithm = "algorithm", run = "run")
plot_importance_stability(is, file = out("importance_stability.png"),
                          width = 2100, height = 1350)

# 19.2 How much the evaluation depends on the fold design
mk <- function(auc) structure(data.frame(model = c("GLM", "GAM", "RF",
                                                   "Maxent", "BRT"),
                                         AUC = auc),
                              class = c("enm_cv", "data.frame"))
cs <- cv_sensitivity(random = mk(c(0.90, 0.92, 0.95, 0.93, 0.94)),
                     blocks = mk(c(0.82, 0.85, 0.79, 0.86, 0.81)),
                     buffered = mk(c(0.80, 0.83, 0.75, 0.84, 0.78)),
                     environmental = mk(c(0.74, 0.78, 0.66, 0.77, 0.70)))
plot_cv_sensitivity(cs, file = out("cv_sensitivity.png"), width = 2100,
                    height = 1350)

# 25.1 Spread due to coordinate error against disagreement between models
reps <- c(sim$models[[1]], sim$models[[1]] * 0.95,
          sim$models[[1]] * 0.9 + 0.05, sim$models[[1]] * 0.98,
          sim$models[[1]] * 0.92 + 0.02)
sp <- coordinate_spread(reps, ensemble = ensemble_models(sim$models))
plot_coordinate_spread(sp, file = out("coordinate_spread.png"))

# 10. Bias-correction sensitivity: clustered records, each thinning design
# against random removal of the same number of records
sim <- simulate_enm_data(seed = 1)
set.seed(4)
pts <- rbind(data.frame(lon = runif(500, 14.2, 16), lat = runif(500, 49.2, 50.5)),
             data.frame(lon = runif(40, 14, 24), lat = runif(40, 49, 55)))
bs <- bias_sensitivity(pts, sim$env, thin_km = c(10, 25, 50), env_mult = 2,
                       bg_n = 1000, n_null = 10, total_bins = 400,
                       verbose = FALSE)
plot_bias_sensitivity(bs, "n", "env_coverage",
                      file = out("bias_sensitivity.png"))

# 26. Components of biogeographical ignorance from records: recording
# densest in the west, older in the north, doubtful identifications in a
# central band
set.seed(1)
n <- 6000
rec <- data.frame(lon = 10 + 1.5 * rbeta(n, 1, 2.5), lat = runif(n, 50, 51),
                  species = sample(paste0("sp", 1:40), n, TRUE,
                                   prob = 1 / (1:40)))
rec$year <- round(2020 - 60 * (rec$lat - 50) - abs(rnorm(n, 0, 10)))
rec$rel <- ifelse(abs(rec$lon - 10.8) < 0.15, 0.75, 1)
grid <- terra::rast(xmin = 10, xmax = 12, ymin = 50, ymax = 51,
                    resolution = 0.1, crs = "EPSG:4326")
ig <- record_ignorance(rec, grid, species = "sp1", min_records = 20,
                       radius_km = 20, reliability = "rel")
plot_ignorance(ig, "components", file = out("ignorance_components.png"))

# 14. Extrapolation flags of the methods on one projection (presences of
# the west as training points)
m <- terra::crop(sim$env, terra::ext(14, 20, 49, 55))
pres <- terra::extract(m, sim$presence[sim$presence$lon < 20, 1:2], ID = FALSE)
bg <- terra::spatSample(m, 500, na.rm = TRUE)
tr <- rbind(cbind(pres, obs = 1), cbind(bg, obs = 0))
tr <- tr[stats::complete.cases(tr), ]
set.seed(1)
ex <- extrapolation_risk(m, sim$env, training = tr,
                         folds = sample(1:5, nrow(tr), TRUE),
                         weights = c(env1 = 2, env2 = 1))
plot_extrapolation_risk(ex, file = out("extrapolation_flags.png"))

# 19.3 Error against distance from the training records: a far region
# predicted poorly
set.seed(6)
n <- 900
cvd <- data.frame(lon = c(runif(750, 14, 19), runif(150, 21, 24)),
                  lat = runif(n, 49, 55))
cvd$fold <- c(sample(1:4, 750, TRUE), rep(5, 150))
cvd$obs <- rbinom(n, 1, 0.4)
cvd$pred <- plogis(4 * cvd$obs - 2 + rnorm(n, 0, 0.8))
cvd$pred[751:900] <- plogis(1.5 * cvd$obs[751:900] - 0.5 + rnorm(150, 0, 1))
wf <- worst_fold(cvd, env = sim$env, n_bins = 6)
plot_worst_fold(wf, "profile", file = out("worst_fold_profile.png"))

# 14 Coverage of the environment by surveys, and 19.4 accuracy by coverage: a
# species predicted well where the conditions were surveyed (simulated)
set.seed(1)
sites <- terra::spatSample(sim$env, 400, na.rm = TRUE, xy = TRUE)
sites <- sites[sites$x < 19, c("x", "y")]
ex194 <- extrapolation_risk(sim$env, sim$env, survey = sites)
base_png("extrapolation_coverage.png", 1500, 1000, {
  terra::plot(ex194$raster[["coverage"]], main = "Coverage by surveys",
              col = grDevices::hcl.colors(50, "YlGnBu", rev = TRUE))
  graphics::points(sites, pch = 16, cex = 0.4)
})
taxon194 <- function(i, works) {
  set.seed(i)
  p <- terra::spatSample(ex194$raster[["coverage"]], 1200, na.rm = TRUE,
                         xy = TRUE)
  obs <- rbinom(nrow(p), 1, 0.2 * (0.15 + p$coverage) / 0.65)
  skill <- ifelse(p$coverage > works, 2.6, 0.2)
  data.frame(lon = p$x, lat = p$y, obs = obs,
             pred = plogis(skill * (obs - 0.5) + rnorm(nrow(p))),
             species = paste("species", i))
}
one194 <- accuracy_by_novelty(taxon194(3, 0.3), ex194, n_boot = 200)
plot_accuracy_by_novelty(one194, file = out("accuracy_novelty.png"))
plot_accuracy_by_novelty(one194, "map",
                         file = out("accuracy_novelty_map.png"))
works194 <- c(0, 0.1, 0.3, 0.3, 0.1, 0, 0.45, 0.3, 0.1, 0, 0.3, 0.2)
all194 <- do.call(rbind, Map(taxon194, seq_along(works194), works194))
gaps194 <- accuracy_by_novelty(all194, ex194, taxon = "species",
                               limits = c(AUC = 0.7), n_boot = 100)
plot_accuracy_by_novelty(gaps194, "map",
                         file = out("accuracy_novelty_taxa.png"))

# 27. All sources of uncertainty side by side: ensemble disagreement and
# novelty against a calibration area in the west
ens <- ensemble_models(sim$models, n_sample = 2000)
m27 <- terra::crop(sim$env, terra::ext(14, 20, 49, 55))
ex27 <- extrapolation_risk(m27, sim$env)
rr <- reliability_report(ensemble = ens, novelty = ex27, index = TRUE)
plot_reliability_report(rr, "both", file = out("reliability_report.png"))

# 18.5 Response curves of two regions with their shared support
x <- seq(0, 30, length.out = 61)
curves <- rbind(
  data.frame(group = "north", variable = "temp", value = x,
             suitability = dnorm(x, 15, 5)),
  data.frame(group = "south", variable = "temp", value = x,
             suitability = dnorm(x, 15, 5) * ifelse(x > 20, 1 - (x - 20) / 12, 1)),
  data.frame(group = "north", variable = "prec", value = x,
             suitability = plogis((x - 10) / 3)),
  data.frame(group = "south", variable = "prec", value = x,
             suitability = plogis((20 - x) / 3)))
set.seed(1)
rsd <- data.frame(group = rep(c("north", "south"), each = 200),
                  temp = c(runif(200, 0, 20), runif(200, 8, 30)),
                  prec = runif(400, 0, 30))
rs <- response_stability(curves, rsd)
plot_response_stability(rs, file = out("response_stability.png"))

# 18.1 Isotonic recalibration of a prediction that is too low
set.seed(1)
p18 <- runif(2000)
y18 <- rbinom(2000, 1, p18)
rc18 <- recalibrate(y18[1:1000], p18[1:1000]^3, newdata = p18[-(1:1000)]^3,
                    folds = rep(1:5, 200))
plot_recalibrate(rc18, file = out("recalibrate.png"))

# 23.1 Biotic velocity: a distribution whose northern margin advances faster
# than its southern margin retreats
r23 <- terra::rast(nrows = 120, ncols = 80, xmin = 5, xmax = 25, ymin = 40,
                   ymax = 70, crs = "EPSG:4326")
rc23 <- terra::rowColFromCell(r23, seq_len(terra::ncell(r23)))
map23 <- function(row, height, width = 14) {
  m <- terra::init(r23, 0)
  terra::values(m) <- as.numeric(abs(rc23[, 1] - row) <= height &
                                   abs(rc23[, 2] - 40) <= width)
  m
}
x23 <- c(map23(80, 12), map23(72, 16), map23(60, 22))
names(x23) <- c("1990", "2050", "2090")
bv <- biotic_velocity(x23, times = c(1990, 2050, 2090))
plot_biotic_velocity(bv, file = out("biotic_velocity.png"))

# 23.3 Climate velocity of a mountainous landscape: temperature falls with
# elevation (6.5 degrees per km) and northward, and warms by 2 degrees
set.seed(3)
r233 <- terra::rast(nrows = 300, ncols = 300, xmin = 0, xmax = 3e5,
                    ymin = 0, ymax = 3e5, crs = "EPSG:3035")
x233 <- terra::init(r233, "x") / 1e3
y233 <- terra::init(r233, "y") / 1e3
elev233 <- terra::init(r233, 200)
for (k in 1:25) {
  cx <- stats::runif(1, 0, 300)
  cy <- stats::runif(1, 0, 300)
  h <- stats::runif(1, 300, 1800)
  s <- stats::runif(1, 6, 30)
  elev233 <- elev233 + h * exp(-((x233 - cx)^2 + (y233 - cy)^2) / (2 * s^2))
}
noise233 <- terra::init(r233, fun = function(n) stats::rnorm(n, 0, 60))
elev233 <- elev233 + terra::focal(noise233, 9, mean, na.rm = TRUE)
temp233 <- 14 - 0.0065 * elev233 - y233 / 100
names(temp233) <- "temp"
cv233 <- climate_velocity(temp233, temp233 + 2, interval = 80, width = 0.2)
plot_climate_velocity(cv233, file = out("climate_velocity.png"),
                      height = 1500)

# 23.2 Suitability velocity: a range that retreats north and a new area of
# suitability in the north-east
r232s <- terra::rast(nrows = 100, ncols = 100, xmin = 0, xmax = 1e6,
                     ymin = 0, ymax = 1e6, crs = "EPSG:3035")
rc232s <- terra::rowColFromCell(r232s, seq_len(terra::ncell(r232s)))
cone232 <- function(row, col, h = 1) {
  m <- terra::init(r232s, 0)
  terra::values(m) <- h * pmax(0, 1 - sqrt((rc232s[, 1] - row)^2 +
                                             (rc232s[, 2] - col)^2) / 30)
  m
}
sv232 <- suitability_velocity(c(cone232(60, 50),
                                max(cone232(48, 50, 0.9),
                                    cone232(30, 70, 0.5))),
                              times = c(1990, 2090))
plot_suitability_velocity(sv232, file = out("suitability_velocity.png"))

# 11 Niche contiguity with the available climate, and a projected climate
sim11 <- simulate_enm_data(seed = 1)
future11 <- sim11$env
future11[[1]] <- future11[[1]] + 0.3
nc11 <- niche_contiguity(sim11$presence, sim11$env,
                         projections = list(future = future11), grid = 50)
plot_niche_contiguity(nc11, file = out("niche_contiguity.png"))

# 28 Benchmark of diagnostics: an ideal diagnostic (the true error), one
# with a weak signal, and noise
units28 <- lapply(1:8, function(s) {
  sim <- simulate_enm_data(seed = s)
  pred <- sim$models[["GLM"]]
  err <- abs(pred - sim$truth)
  set.seed(100 + s)
  noise <- terra::init(err, fun = function(k) stats::runif(k))
  benchmark_unit(paste0("s", s), sim$truth, pred,
                 diagnostics = list(ideal = err,
                                    weak = err + 0.3 * noise,
                                    noise = noise))
})
b28 <- benchmark_diagnostics(units28, split = NULL, n_boot = 500)
plot_benchmark_diagnostics(b28, file = out("benchmark_diagnostics.png"))

# 23.3 Sensitivity of climate velocity to the bins (the landscape above)
s233 <- climate_velocity_sensitivity(temp233, temp233 + 2, interval = 80,
                                     bins = c(10, 25, 50, 100, 200, 400))
plot_climate_velocity_sensitivity(s233,
                                  file = out("climate_velocity_sensitivity.png"))

# 13.1 Niche breadth and shape across grains (thinned 20 times at 10 km)
sim131 <- simulate_enm_data(seed = 1, n_presence = 300)
ns131 <- niche_scaling(sim131$presence, sim131$env, factors = c(1, 2, 4, 8),
                       thin_km = 10, n_rep = 20, verbose = FALSE)
plot_niche_scaling(ns131, file = out("niche_scaling.png"))

# Article "Joint species distribution models with Hmsc": completeness per
# cell (12 species, the west rarely visited)
set.seed(1)
rc <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 40,
                  ymax = 50, crs = "EPSG:4326")
xyc <- terra::xyFromCell(rc, 1:100)
spc <- paste0("sp_", letters[1:12])
presc <- matrix(runif(1200) < rep(seq(0.9, 0.2, length.out = 12), each = 100),
                100, 12, dimnames = list(NULL, spc))
visc <- rpois(100, ifelse(xyc[, 1] < 4, 2, 12))
recc <- do.call(rbind, lapply(which(visc > 0), function(k) {
  v <- rep(seq_len(visc[k]), each = 12)
  seen <- rep(presc[k, ], visc[k]) & runif(length(v)) < 0.4
  data.frame(species = rep(spc, visc[k])[seen], lon = unname(xyc[k, 1]),
             lat = unname(xyc[k, 2]),
             eventDate = as.character(as.Date("2020-01-01") + v[seen]))
}))
cmc <- community_matrix(recc, rc, threshold = 0.75)
plot_community_matrix(cmc, file = out("community_matrix.png"))

# 22. Thresholds: the mapped range under every rule (the example of
# ?thresholds)
set.seed(1)
th22 <- thresholds(rbeta(200, 5, 2), rbeta(2000, 2, 4))
plot_thresholds(th22, file = out("thresholds.png"))

# 23.4 Trend of suitability over ten time slices
rt <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 20, ymin = 0,
                  ymax = 20)
xt <- terra::init(rt, "x")
yt <- terra::init(rt, "y")
times_t <- seq(-9000, 0, by = 1000)
st <- terra::rast(lapply(seq_along(times_t), function(i) {
  terra::clamp(0.9 * exp(-((xt - 4 - 1.2 * i)^2 + (yt - 10)^2) / 40), 0, 1)
}))
tr234 <- suitability_trend(st, times_t, threshold = 0.3, per = 1000)
plot_suitability_trend(tr234, file = out("suitability_trend.png"))

# 15.1 How many runs and background sets? A pilot of 5 background sets x 5
# runs x 3 algorithms; each set shifts the predictions by a smooth field,
# and the runs of GBM are noisier than those of the other algorithms
algs_r <- c("GLM", "GBM", "Maxent_LQ")
set.seed(211)
field <- function(sd) {
  f <- terra::rast(sim$models[[1]])
  coarse <- terra::aggregate(f, 8)
  terra::values(coarse) <- stats::rnorm(terra::ncell(coarse), 0, sd)
  terra::resample(coarse, f, method = "bilinear")
}
set_fields <- lapply(1:5, function(k) field(0.05))
noise_sd <- c(GLM = 0.02, GBM = 0.07, Maxent_LQ = 0.03)
des211 <- expand.grid(run = 1:5, set = 1:5, algorithm = algs_r,
                      stringsAsFactors = FALSE)
pilot211 <- terra::rast(lapply(seq_len(nrow(des211)), function(i) {
  d <- des211[i, ]
  m <- sim$models[[d$algorithm]] + set_fields[[d$set]]
  m <- m + field(noise_sd[[d$algorithm]] / 2) +
    terra::init(m, function(n) stats::rnorm(n, 0, noise_sd[[d$algorithm]]))
  terra::clamp(m, 0, 1)
}))
names(pilot211) <- paste0("sp_PA", des211$set, "_RUN", des211$run, "_",
                          des211$algorithm)
rs211 <- replicate_sufficiency(pilot211, threshold = 0.5, seed = 1)
plot_replicate_sufficiency(rs211, file = out("replicate_designs.png"),
                           algorithms = TRUE, width = 2400, height = 1800)
plot_replicate_sufficiency(rs211, "components",
                           file = out("replicate_components.png"),
                           width = 2100, height = 1200)

# 29 Niche overlap: records west and east of the study area
pres29 <- sim$presence
pres29$group <- ifelse(pres29$lon < 19, "west", "east")
no29 <- niche_overlap(pres29, sim$env, n_rep = 0, seed = 1)
plot_niche_overlap(no29, file = out("niche_overlap.png"))
