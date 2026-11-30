# Validation of extrapolation diagnostics against a clustered reference
# (review item R37)
#
# MOP and ExDet compare each projected cell with the reference conditions.
# When the reference is a clustered set of records rather than an even
# sample of the calibration area, the nearest reference points are fewer
# and denser in some conditions. Here the same calibration area is
# described (1) by an even sample of its cells and (2) by records
# clustered in one part of it, of the same size, and the projection is a
# warmer version of the area. Measures: rank correlation of the MOP maps,
# share of cells flagged as novel (NT1 < 0 or NT2 > 1) under each, and
# their agreement.
#
# Run from the package root: Rscript validation/validate_mop.R

suppressMessages(devtools::load_all(quiet = TRUE))
crs <- "EPSG:3035"
r <- terra::rast(nrows = 120, ncols = 120, xmin = 4e6, xmax = 4.6e6,
                 ymin = 2.8e6, ymax = 3.4e6, crs = crs)
xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
u <- (xy[, 1] - 4e6) / 6e5
v <- (xy[, 2] - 2.8e6) / 6e5
set.seed(1)
t0 <- 15 - 10 * v + stats::rnorm(nrow(xy), 0, 0.5)
p0 <- 600 + 600 * u + stats::rnorm(nrow(xy), 0, 30)
ref_r <- c(terra::rast(r, vals = t0), terra::rast(r, vals = p0))
names(ref_r) <- c("temp", "prec")
proj_r <- ref_r
proj_r$temp <- ref_r$temp + 2.5
n <- 2000
res <- do.call(rbind, lapply(1:5, function(rep) {
  set.seed(rep)
  even <- sample(terra::ncell(r), n)
  # clustered: most records in the north-west third, as in a biased survey
  w <- ifelse(u < 0.4 & v > 0.6, 20, 1)
  clus <- sample(terra::ncell(r), n, prob = w)
  e_even <- extrapolation_risk(as.data.frame(ref_r[even]), proj_r, seed = rep)
  e_clus <- extrapolation_risk(as.data.frame(ref_r[clus]), proj_r, seed = rep)
  m1 <- terra::values(e_even$mop, mat = FALSE)
  m2 <- terra::values(e_clus$mop, mat = FALSE)
  nov <- function(e) terra::values(e$nt1, mat = FALSE) < 0 |
    terra::values(e$nt2, mat = FALSE) > 1
  n1 <- nov(e_even)
  n2 <- nov(e_clus)
  data.frame(rep = rep,
             mop_spearman = stats::cor(m1, m2, method = "spearman",
                                       use = "complete.obs"),
             mop_mean_even = mean(m1, na.rm = TRUE),
             mop_mean_clustered = mean(m2, na.rm = TRUE),
             novel_even = mean(n1, na.rm = TRUE),
             novel_clustered = mean(n2, na.rm = TRUE),
             novel_agreement = mean(n1 == n2, na.rm = TRUE))
}))
s <- colMeans(res[-1])
out <- c("# Validation: extrapolation diagnostics with a clustered reference (R37)",
         "", paste0("Run ", format(Sys.time(), "%Y-%m-%d"), ", preENM ",
                    utils::packageVersion("preENM"), ", 5 replicates; ",
                    n, " reference points, even or clustered (20x denser ",
                    "in one corner); projection 2.5 degrees warmer."), "",
         "| measure | mean over replicates |", "|---|---|",
         sprintf("| %s | %.3f |", names(s), s), "",
         "Reading: MOP measures similarity to the nearest tenth of the",
         "reference, so a clustered reference makes cells far from the",
         "cluster look less similar; ExDet flags novelty against the range",
         "and covariance of the reference, which a clustered sample narrows.",
         "Use the background points (an even sample of M) as the reference,",
         "not only the records, when the records are clustered.")
writeLines(out, "validation/results/validate_mop.md")
cat(out, sep = "\n")
