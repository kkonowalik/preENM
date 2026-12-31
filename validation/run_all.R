# Runs all tests, or all examples of the help pages (also those that R CMD
# check leaves out as slow), eight at a time on a computer with 12 or more
# cores, and lists the exported functions that were really executed.
# Meant for a computer with the modelling programs installed. Results go to
# the output folder; run it again to continue, as what is done is skipped.
# It stops after about nine minutes. Needs callr, pkgload and testthat.
# Usage: Rscript validation/run_all.R tests|examples [output folder]
here <- normalizePath(dirname(gsub("~+~", " ", sub("^--file=", "", grep(
  "^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)), "/")
src <- dirname(here)
arg <- commandArgs(TRUE)
what <- match.arg(arg[1], c("tests", "examples"))
base <- if (length(arg) > 1) arg[2] else file.path(src, "dev", "run_all")
res <- file.path(base, what)
n_jobs <- max(1, min(8, parallel::detectCores() - 2, na.rm = TRUE))
t0 <- Sys.time()
age <- function() as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat("Version", read.dcf(file.path(src, "DESCRIPTION"), "Version"), "|",
    R.version.string, "\n")
dir.create(res, showWarnings = FALSE, recursive = TRUE)
res <- normalizePath(res, "/")
if (what == "tests") {
  f <- list.files(file.path(src, "tests/testthat"), "^test-.*[.]R$")
  f <- f[order(-file.size(file.path(src, "tests/testthat", f)))]
  m <- sub("^test-(.*)[.]R$", "\\1", f)
} else {
  m <- sub("[.]Rd$", "", list.files(file.path(src, "man"), "[.]Rd$"))
}
one <- function(m, src, res, what) {
  Sys.setenv(NOT_CRAN = "true")
  options(timeout = 600, warn = 1)
  suppressMessages(pkgload::load_all(src, quiet = TRUE))
  ns <- asNamespace("preENM")
  hits <- new.env()
  assign("preENM_hits", hits, envir = globalenv())
  for (f in getNamespaceExports(ns)) {
    g <- get(f, ns)
    if (!is.function(g) || is.primitive(g)) next
    b <- bquote({
      assign(.(f), 1, envir = get("preENM_hits", envir = globalenv()))
      .(body(g))
    })
    body(g, envir = environment(g)) <- b
    if (bindingIsLocked(f, ns)) unlockBinding(f, ns)
    assign(f, g, envir = ns)
  }
  env <- new.env(parent = ns)
  if (what == "tests") {
    r <- testthat::test_dir(file.path(src, "tests/testthat"),
      filter = paste0("^", m, "$"), reporter = "silent",
      stop_on_failure = FALSE, load_package = "none", env = env)
    txt <- unlist(lapply(r, function(t) lapply(t$results, function(e) {
      if (inherits(e, "expectation_success")) NULL else
        paste0("[", sub("expectation_", "", class(e)[1]), "] ", t$file, " | ",
               t$test, " | ", substr(gsub("\n", " ", conditionMessage(e)), 1,
                                     300))
    })))
    d <- colSums(as.data.frame(r)[c("passed", "failed", "error", "skipped",
                                    "warning")])
  } else {
    setwd(tempdir())
    grDevices::pdf(file.path(tempdir(), "plots.pdf"))
    ex <- tempfile(fileext = ".R")
    tools::Rd2ex(file.path(src, "man", paste0(m, ".Rd")), ex,
                 commentDontrun = TRUE, commentDonttest = FALSE)
    d <- c(passed = 0, failed = 0, error = 0, skipped = 0, warning = 0)
    txt <- NULL
    if (!file.exists(ex)) d["skipped"] <- 1 else {
      ok <- tryCatch(withCallingHandlers({
        source(ex, local = env, echo = FALSE, print.eval = TRUE)
        TRUE
      }, warning = function(w) {
        txt <<- c(txt, paste0("[warning] ", m, " | ",
                              substr(conditionMessage(w), 1, 300)))
        invokeRestart("muffleWarning")
      }), error = function(e) {
        txt <<- c(txt, paste0("[error] ", m, " | ", conditionMessage(e)))
        FALSE
      })
      d[if (ok) "passed" else "error"] <- 1
      d["warning"] <- sum(grepl("^.warning", txt))
    }
  }
  saveRDS(list(d = d, txt = txt, hits = ls(hits)),
          file.path(res, paste0(m, ".rds")))
}
todo <- m[!file.exists(file.path(res, paste0(m, ".rds")))]
jobs <- list()
while (length(todo) || length(jobs)) {
  while (length(jobs) < n_jobs && length(todo) && age() < 470) {
    k <- todo[1]
    todo <- todo[-1]
    jobs[[k]] <- callr::r_bg(one, list(m = k, src = src, res = res,
                                       what = what),
      stdout = file.path(res, paste0(k, ".log")), stderr = "2>&1")
  }
  if (age() > 570 || (age() >= 470 && !length(jobs))) break
  Sys.sleep(0.5)
  jobs <- jobs[vapply(jobs, function(p) p$is_alive(), NA)]
}
for (p in jobs) p$kill()
done <- m[file.exists(file.path(res, paste0(m, ".rds")))]
all <- lapply(file.path(res, paste0(done, ".rds")), readRDS)
cat(what, "done:", length(done), "of", length(m), "| missing:",
    setdiff(m, done), "\n")
print(colSums(do.call(rbind, lapply(all, `[[`, "d"))))
txt <- unlist(lapply(all, `[[`, "txt"))
w <- grepl("^.warning", txt)
cat(txt[!w], sep = "\n")
if (any(w)) {
  cat("\nWarnings, by text:\n")
  tb <- sort(table(substr(sub("^.*[|] ", "", txt[w]), 1, 130)), decreasing = TRUE)
  cat(paste0(tb, " x ", names(tb)), sep = "\n")
}
ex <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(",
  readLines(file.path(src, "NAMESPACE")), value = TRUE))
both <- lapply(c("tests", "examples"), function(k) unique(unlist(lapply(
  list.files(file.path(base, k), "[.]rds$", full.names = TRUE),
  function(f) readRDS(f)$hits))))
cat("\nExported functions:", length(ex), "| executed by tests:",
    sum(ex %in% both[[1]]), "| by examples:", sum(ex %in% both[[2]]),
    "\nNever executed so far:", setdiff(ex, unlist(both)), "\n")
cat("Minutes:", round(age() / 60, 1), "\n")
