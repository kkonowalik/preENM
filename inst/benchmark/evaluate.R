# Stand-alone evaluation of a diagnostic benchmark bundle (base R only).
#
# Usage: Rscript evaluate.R <bundle folder> [error] [n_bins]
#
# Reads manifest.csv, diagnostics.csv, settings.csv and units/<id>/cells.csv,
# and writes check/error_prediction.csv and check/decision.csv: for every
# unit, diagnostic and region, the Spearman correlation between the oriented
# diagnostic and the local error of the prediction against the truth, and the
# mean error kept at each retained fraction (cells ranked by the diagnostic,
# ties broken by the stored column `tiebreak`). The response use bins cells
# along each predictor (columns env_*) into quantile bins. This is the
# evaluation code path of preENM::benchmark_diagnostics(), written so that it
# can be rerun, audited or reimplemented without preENM.

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args)) args[1] else "."
settings <- read.csv(file.path(dir, "settings.csv"), stringsAsFactors = FALSE)
get_set <- function(k) settings$value[settings$key == k]
error <- if (length(args) > 1) args[2] else get_set("error")
n_bins <- if (length(args) > 2) as.integer(args[3]) else
  as.integer(get_set("n_bins"))
retention <- as.numeric(strsplit(get_set("retention"), ";")[[1]])
manifest <- read.csv(file.path(dir, "manifest.csv"), stringsAsFactors = FALSE)
diags <- read.csv(file.path(dir, "diagnostics.csv"), stringsAsFactors = FALSE)

# errors and diagnostics are compared to 10 significant digits
local_error <- function(d) {
  signif(switch(error,
                absolute = abs(d$prediction - d$truth),
                squared = (d$prediction - d$truth)^2,
                rank = abs(rank(d$prediction) - rank(d$truth)) / nrow(d)),
         10)
}
spearman <- function(a, b) {
  ok <- !is.na(a) & !is.na(b)
  if (sum(ok) < 10 || sd(a[ok]) == 0 || sd(b[ok]) == 0) return(NA_real_)
  cor(a[ok], b[ok], method = "spearman")
}

ep <- list()
dec <- list()
for (i in seq_len(nrow(manifest))) {
  d <- read.csv(file.path(dir, "units", manifest$unit[i], "cells.csv"))
  e <- local_error(d)
  regions <- sub("^region_", "", grep("^region_", names(d), value = TRUE))
  envs <- grep("^env_", names(d), value = TRUE)
  for (k in sub("^diag_", "", grep("^diag_", names(d), value = TRUE))) {
    v <- signif(d[[paste0("diag_", k)]], 10)
    if (diags$direction[diags$diagnostic == k] == "higher_better") v <- -v
    for (use in regions) {
      sel <- as.logical(d[[paste0("region_", use)]])
      if (sum(sel) < 10) next
      dv <- v[sel]
      es <- e[sel]
      ok <- !is.na(dv) & !is.na(es)
      ep[[length(ep) + 1]] <- data.frame(unit = manifest$unit[i],
                                         diagnostic = k, use = use,
                                         score = spearman(dv, es))
      dv <- dv[ok]
      es <- es[ok]
      tie <- d$tiebreak[sel][ok]
      o <- order(dv, tie)
      cm <- cumsum(es[o])
      kk <- pmax(1, ceiling(round(retention * length(es), 8)))
      dec[[length(dec) + 1]] <- data.frame(
        unit = manifest$unit[i], diagnostic = k, use = use,
        retained = retention, error_kept = cm[kk] / kk,
        error_all = mean(es), improvement = mean(es) - cm[kk] / kk)
    }
    if (length(envs)) {
      bins <- list()
      for (ev in envs) {
        x <- d[[ev]]
        br <- unique(quantile(x[!is.na(x)], seq(0, 1, length.out = n_bins + 1),
                              names = FALSE))
        if (length(br) < 3) next
        b <- cut(x, br, include.lowest = TRUE)
        bins[[length(bins) + 1]] <- data.frame(
          err = as.numeric(abs(tapply(d$prediction, b, mean) -
                                 tapply(d$truth, b, mean))),
          diag = as.numeric(tapply(v, b, mean, na.rm = TRUE)))
      }
      bb <- do.call(rbind, bins)
      sc <- NA_real_
      if (!is.null(bb)) {
        ok <- !is.na(bb$err) & !is.na(bb$diag)
        if (sum(ok) >= 5 && sd(bb$diag[ok]) > 0 && sd(bb$err[ok]) > 0) {
          sc <- cor(bb$diag[ok], bb$err[ok], method = "spearman")
        }
      }
      ep[[length(ep) + 1]] <- data.frame(unit = manifest$unit[i],
                                         diagnostic = k, use = "response",
                                         score = sc)
    }
  }
}
dir.create(file.path(dir, "check"), showWarnings = FALSE)
write.csv(do.call(rbind, ep), file.path(dir, "check", "error_prediction.csv"),
          row.names = FALSE)
write.csv(do.call(rbind, dec), file.path(dir, "check", "decision.csv"),
          row.names = FALSE)
cat("Wrote", file.path(dir, "check"), "\n")
