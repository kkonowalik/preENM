# How niche breadth and overlap depend on the number of records
# (the numbers quoted in ?niche_overlap).
#
# Two groups with the same true niche, one with 500 records and one with 10,
# 20, 50 or 200; a third group with the niche shifted by a known amount, for
# the error of D. An even and a bell-shaped niche in a bell-shaped environment.
# Run from the package root, about a minute per 25 replicates:
#   Rscript dev/overlap_breadth_simulation.R 1     (the seed; 1-3 in the help)

suppressMessages(devtools::load_all(quiet = TRUE))
seed <- as.integer(c(commandArgs(TRUE), 1)[1])
set.seed(seed)
grid <- 60
n_bg <- 4000
Sb <- cbind(rnorm(n_bg, 0.5, 0.17), rnorm(n_bg, 0.5, 0.17))
ext <- range_ext(list(Sb))
niche <- function(x, kind, shift = 0) {
  if (kind == "even") {
    as.numeric(x[, 1] > 0.35 + shift & x[, 1] < 0.65 + shift &
                 x[, 2] > 0.3 & x[, 2] < 0.7)
  } else dnorm(x[, 1], 0.42 + shift, 0.08) * dnorm(x[, 2], 0.5, 0.1)
}
records <- function(n, kind, shift = 0) {
  Sb[sample.int(n_bg, n, prob = niche(Sb, kind, shift), replace = n > 300), ]
}
lattice <- as.matrix(expand.grid(seq(ext[1], ext[2], length.out = grid),
                                 seq(ext[3], ext[4], length.out = grid)))
breadth <- function(d) levins_b2(d$z_cor, d$Z > 0)
D <- function(a, b) overlap_DI(a, b, TRUE)[["D"]]

out <- NULL
for (kind in c("even", "bell")) {
  p <- niche(lattice, kind)
  q <- niche(lattice, kind, 0.15)
  D_true <- 1 - 0.5 * sum(abs(p / sum(p) - q / sum(q)))
  for (n in c(10, 20, 50, 200)) for (k in 1:25) {
    big <- records(500, kind)
    small <- records(n, kind)
    shifted <- records(n, kind, 0.15)
    for (bw in c("group", "common")) {
      h <- if (bw == "common") exp(mean(log(c(ref_bandwidth(big, ext),
                                              ref_bandwidth(small, ext)))))
      g <- function(S) group_density(S, Sb, ext, grid, 0.05, h = h)
      a <- g(big)
      b <- g(small)
      equal <- equal_breadth(big, a, ext, grid, 0.05, TRUE, 10, FALSE, h, n)
      out <- rbind(out, data.frame(
        kind, records = n, bandwidth = bw,
        breadth_ratio = breadth(b) / breadth(a),
        breadth_ratio_equal = breadth(b) / equal,
        D_same_niche = D(a, b), D_error = abs(D(a, g(shifted)) - D_true)))
    }
  }
}
res <- aggregate(cbind(breadth_ratio, breadth_ratio_equal, D_same_niche,
                       D_error) ~ bandwidth + records + kind, out, mean)
res[-(1:3)] <- round(res[-(1:3)], 2)
print(res, row.names = FALSE)
