# Reusable bundle of a diagnostic benchmark --------------------------------------------

#' Write a benchmark bundle
#'
#' Writes everything a [benchmark_diagnostics()] result rests on to a
#' documented folder, so that another implementation can test the same
#' claim without adopting preENM's functions:
#'
#' ```
#' <dir>/
#'   README.md          the structure and how to rerun the evaluation
#'   manifest.csv       one row per unit: scenario, replicate, treatment,
#'                      development/evaluation split, negative control,
#'                      target and achieved prevalence, presence:background
#'                      ratio, fingerprints of realisation and evaluation set
#'   split.csv          scenario -> development / evaluation
#'   diagnostics.csv    diagnostic, direction, support
#'   settings.csv       error, retention, bins, seed, combined layer
#'   units/<unit>/cells.csv       per evaluated cell: cell, x, y, truth
#'                                (generating probability), prediction,
#'                                tiebreak, occurrence (realised),
#'                                region_* (uses), env_* (predictors),
#'                                diag_* (diagnostics)
#'   units/<unit>/records.csv     the presence records of the realisation
#'   units/<unit>/background.csv  the background of the realisation
#'   results/*.csv      the tables of the result
#'   code/evaluate.R    stand-alone evaluation in base R
#' ```
#'
#' `Rscript code/evaluate.R <dir>` recomputes the error-prediction scores
#' and the decision values from the cells and writes them to `check/`; they
#' equal those of `results/`.
#'
#' @param x A [benchmark_diagnostics()] result.
#' @param dir Output folder.
#' @return The folder, invisibly.
#' @references Leroy, B., Delsol, R., Hugueny, B., Meynard, C.N.,
#'   Barhoumi, C., Barbet-Massin, M., Bellard, C. (2018) Without quality
#'   presence-absence data, discrimination metrics such as TSS can be
#'   misleading measures of model performance. *Journal of Biogeography* 45,
#'   1994-2002. \doi{10.1111/jbi.13402}
#' @export
#' @examples
#' units <- lapply(1:3, function(s) {
#'   sim <- simulate_enm_data(seed = s)
#'   err <- abs(sim$models[["GLM"]] - sim$truth)
#'   benchmark_unit(paste0("s", s), sim$truth, sim$models[["GLM"]],
#'                  diagnostics = list(oracle = err))
#' })
#' b <- benchmark_diagnostics(units, split = NULL, n_boot = 100)
#' d <- write_benchmark_bundle(b, file.path(tempdir(), "bundle"))
#' list.files(d)
write_benchmark_bundle <- function(x, dir) {
  if (!inherits(x, "benchmark_diagnostics")) {
    stop("`x` must come from benchmark_diagnostics().", call. = FALSE)
  }
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (sub in c("units", "results", "code")) {
    dir.create(file.path(dir, sub), showWarnings = FALSE)
  }
  u <- x$units
  ids <- sprintf("u%04d", u$unit)
  man <- cbind(unit = ids, u[setdiff(names(u), "unit")])
  utils::write.csv(man, file.path(dir, "manifest.csv"), row.names = FALSE)
  sp <- unique(u[c("scenario", "split")])
  utils::write.csv(sp, file.path(dir, "split.csv"), row.names = FALSE)
  utils::write.csv(x$settings$diagnostics, file.path(dir, "diagnostics.csv"),
                   row.names = FALSE)
  s <- x$settings
  set <- data.frame(
    key = c("error", "retention", "n_bins", "seed", "combined", "combine",
            "conf", "n_boot", "threshold"),
    value = c(s$error, paste(s$retention, collapse = ";"), s$n_bins, s$seed,
              if (is.null(s$combined)) "" else s$combined, s$combine, s$conf,
              s$n_boot, if (is.null(s$threshold)) "" else s$threshold))
  utils::write.csv(set, file.path(dir, "settings.csv"), row.names = FALSE)
  for (i in seq_along(x$data)) {
    un <- x$data[[i]]
    ud <- file.path(dir, "units", ids[i])
    dir.create(ud, showWarnings = FALSE)
    cd <- un$data
    num <- vapply(cd, is.double, logical(1))
    cd[num] <- lapply(cd[num], function(z) ifelse(is.na(z), NA,
                                                  sprintf("%.17g", z)))
    utils::write.csv(cd, file.path(ud, "cells.csv"), row.names = FALSE,
                     quote = FALSE)
    if (!is.null(un$records)) {
      utils::write.csv(un$records, file.path(ud, "records.csv"),
                       row.names = FALSE)
    }
    if (!is.null(un$background)) {
      utils::write.csv(un$background, file.path(ud, "background.csv"),
                       row.names = FALSE)
    }
  }
  tabs <- c("model", "error_prediction", "decision", "summary", "pairwise",
            "combined_test", "controls", "contrasts")
  for (t in tabs) {
    if (!is.null(x[[t]])) {
      tab <- x[[t]]
      if ("unit" %in% names(tab)) tab$unit <- ids[tab$unit]
      utils::write.csv(tab, file.path(dir, "results", paste0(t, ".csv")),
                       row.names = FALSE)
    }
  }
  file.copy(system.file("benchmark", "evaluate.R", package = "preENM"),
            file.path(dir, "code", "evaluate.R"), overwrite = TRUE)
  writeLines(bundle_readme(x), file.path(dir, "README.md"))
  invisible(dir)
}

# README of a bundle (internal)
bundle_readme <- function(x) {
  u <- x$units
  c("# Diagnostic benchmark bundle",
    "",
    paste0("Written by preENM ", utils::packageVersion("preENM"),
           " (benchmark_diagnostics()). ", length(unique(u$scenario)),
           " scenarios, ", nrow(u), " units, diagnostics: ",
           paste(x$settings$diagnostics$diagnostic, collapse = ", "), "."),
    "",
    "## Contents",
    "",
    "- `manifest.csv`: one row per unit (one realisation of one scenario",
    "  under one treatment), with the development/evaluation split, negative",
    "  controls, target and achieved prevalence, presence:background ratio and",
    "  MD5 fingerprints of the realisation and of the evaluation set.",
    "- `split.csv`: scenarios to development or evaluation. All replicates of a",
    "  scenario are on one side.",
    "- `diagnostics.csv`: each diagnostic, whether higher values mean less",
    "  (`higher_worse`) or more (`higher_better`) reliable, and its support",
    "  (`presence` or `all` of the training sample).",
    "- `settings.csv`: the local error, the retained fractions, bins and seed.",
    "- `units/<unit>/cells.csv`: per evaluated cell the truth (generating",
    "  probability), the prediction, a tie-breaking key, the realised",
    "  occurrence, the regions (`region_*`), the predictors (`env_*`) and the",
    "  diagnostics (`diag_*`). `records.csv` and `background.csv`: the",
    "  observation realisation the prediction was fitted to.",
    "- `results/`: the tables of the benchmark.",
    "- `code/evaluate.R`: the evaluation in base R.",
    "",
    "## Rerun the evaluation",
    "",
    "```",
    "Rscript code/evaluate.R .",
    "```",
    "",
    "writes `check/error_prediction.csv` and `check/decision.csv`, which equal",
    "the corresponding tables in `results/`.",
    "",
    "## Endpoints",
    "",
    "- Error prediction: Spearman correlation, within a unit, between the",
    "  diagnostic (oriented so that higher = less reliable) and the local error",
    "  of the prediction against the truth.",
    "- Decision value: mean error of the cells kept when the most reliable",
    "  fraction is kept, at matched retained fractions; the error of all cells",
    "  is what random exclusion of the same fraction leaves on average.",
    "- Headline statistics are means over scenarios (replicates averaged",
    "  within a scenario) with bootstrap intervals over scenarios.",
    "",
    "Independent Bernoulli occurrences omit dispersal and population",
    "processes (Grimmett et al. 2021, Ecography 44, 753-765): passing this",
    "benchmark does not establish robustness on field data.")
}
