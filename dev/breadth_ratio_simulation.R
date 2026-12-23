# How well does niche_overlap() compare the breadth of niches known from
# different numbers of records (the numbers quoted in ?niche_overlap)?
#
# One group with 500 records and one with 10, 20, 50 or 200; the second has the
# same true niche or one 0.6 times as wide on both axes. An even and a
# bell-shaped niche in a bell-shaped environment; the true ratio of the
# breadths is known. Run from the package root, about a minute per seed:
#   for s in 1 2 3 4; do Rscript dev/breadth_ratio_simulation.R $s & done; wait
#   Rscript dev/breadth_ratio_simulation.R summary

arg <- c(commandArgs(TRUE), "1")[1]
out_dir <- Sys.getenv("OUT_DIR", "breadth_ratio_results")  # not committed
dir.create(out_dir, showWarnings = FALSE)
out_file <- function(s) file.path(out_dir, paste0("breadth_ratio_", s,
                                                  ".rds"))
if (arg == "summary") {
  o <- do.call(rbind, lapply(Sys.glob(out_file("*")), readRDS))
  o$covered <- o$low < o$true & o$high > o$true
  for (v in c("plain", "adjusted", "ratio")) {
    o[[paste0("err_", v)]] <- abs(log(o[[v]] / o$true))
    o[[v]] <- o[[v]] / o$true
  }
  a <- aggregate(cbind(plain, adjusted, ratio, err_plain, err_adjusted,
                       err_ratio, covered) ~ records + width + kind, o, mean)
  a[-(1:3)] <- round(a[-(1:3)], 2)
  print(a, row.names = FALSE)
  print(round(colMeans(o[c("err_plain", "err_adjusted", "err_ratio",
                           "covered")]), 3))
  cat(nrow(o), "comparisons\n")
  quit("no")
}
suppressMessages(devtools::load_all(quiet = TRUE))
set.seed(as.integer(arg))
grid <- 60
n_bg <- 4000
Sb <- cbind(rnorm(n_bg, 0.5, 0.17), rnorm(n_bg, 0.5, 0.17))
ext <- range_ext(list(Sb))
niche <- function(x, kind, w) {
  if (kind == "even") {
    as.numeric(abs(x[, 1] - 0.5) < 0.15 * w & abs(x[, 2] - 0.5) < 0.2 * w)
  } else dnorm(x[, 1], 0.45, 0.08 * w) * dnorm(x[, 2], 0.5, 0.1 * w)
}
records <- function(n, kind, w) {
  Sb[sample.int(n_bg, n, prob = niche(Sb, kind, w), replace = n > 200), ]
}
lattice <- as.matrix(expand.grid(seq(ext[1], ext[2], length.out = grid),
                                 seq(ext[3], ext[4], length.out = grid)))
dens <- function(S) group_density(S, Sb, ext, grid, 0.05)
adjusted <- function(S, d) {
  adjusted_breadth(S, d, ext, grid, 0.05, TRUE, FALSE, NULL)
}
out <- NULL
for (kind in c("even", "bell")) for (w in c(1, 0.6)) {
  d <- dens(records(50, kind, 1))
  truth <- function(w) levins_b2(niche(lattice, kind, w), d$Z > 0)
  for (n in c(10, 20, 50, 200)) for (k in 1:15) {
    a <- records(500, kind, 1)
    b <- records(n, kind, w)
    da <- dens(a)
    db <- dens(b)
    r <- breadth_ratio(b, a, db, da, ext, grid, 0.05, TRUE, 40, FALSE, NULL)
    out <- rbind(out, data.frame(
      kind, width = w, records = n, true = truth(w) / truth(1),
      plain = levins_b2(db$z_cor, db$Z > 0) / levins_b2(da$z_cor, da$Z > 0),
      adjusted = adjusted(b, db) / adjusted(a, da), ratio = r$breadth_ratio,
      low = r$breadth_low, high = r$breadth_high))
  }
}
saveRDS(out, out_file(arg))
