# Builds the tutorials of the website. Each dev/tutorials/<name>.Rmd is run
# for real (GBIF records, climate layers) and written, with its output and
# figures, as vignettes/articles/<name>.Rmd, in which nothing is run any
# more: the website needs neither the data nor the modelling packages.
#
#   Rscript dev/tutorials/build.R <name> [folder with the data] [draft]
#
# The data folder defaults to dev/tutorials/data; the tutorials download
# what is not there yet. With "draft", chunks marked cache = TRUE are taken
# from the last draft when their code has not changed, and errors are shown
# in the page; without it everything is run again and an error stops the
# build.
args <- commandArgs(TRUE)
# names and places in any language are written as they are, not as <U+00F6>
invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))
name <- args[1]
root <- normalizePath(".")
stopifnot(file.exists(file.path(root, "DESCRIPTION")))
data_dir <- if (length(args) > 1) args[2] else
  file.path(root, "dev", "tutorials", "data")
draft <- length(args) > 2 && args[3] == "draft"
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
suppressMessages(pkgload::load_all(root, quiet = TRUE))

src <- file.path(root, "dev", "tutorials", paste0(name, ".Rmd"))
fig <- file.path(root, "man", "figures", paste0(name, "-"))
unlink(Sys.glob(paste0(fig, "*.png")))
# the downloads of GBIF lie in the subfolder gbif; a link beside the other
# data lets the tutorials read them by their plain names
for (z in list.files(file.path(data_dir, "gbif"), "[.]zip$")) {
  if (!file.exists(file.path(data_dir, z))) {
    file.symlink(file.path("gbif", z), file.path(data_dir, z))
  }
}
cache <- file.path(normalizePath(data_dir), paste0("cache_", name), "")
if (!draft) unlink(cache, recursive = TRUE)
knitr::opts_knit$set(root.dir = normalizePath(data_dir))
knitr::opts_chunk$set(
  comment = "#>", collapse = TRUE, message = TRUE, warning = FALSE,
  fig.path = fig, dev = "ragg_png", dpi = 130, fig.width = 7,
  fig.height = 5, fig.cap = "", cache = FALSE,
  cache.path = cache, autodep = TRUE, error = draft, timed = TRUE)
options(width = 80, digits = 3)
knitr::render_markdown()
knitr::knit_hooks$set(plot = function(x, options) {
  paste0("![", options$fig.cap, "](../reference/figures/", basename(x),
         ")\n")
})
chunk_start <- NULL
knitr::knit_hooks$set(timed = function(before, options, envir) {
  if (before) chunk_start <<- Sys.time() else
    message(sprintf("%-14s %6.1f s", options$label,
                    as.numeric(Sys.time() - chunk_start, units = "secs")))
  NULL
})
t0 <- Sys.time()
md <- knitr::knit(src, tempfile(fileext = ".md"), quiet = TRUE,
                  encoding = "UTF-8")
txt <- readLines(md, encoding = "UTF-8")
note <- paste0("<!-- Written by dev/tutorials/build.R from ",
               "dev/tutorials/", name, ".Rmd: edit that file, not this ",
               "one. -->")
end <- which(txt == "---")[2]
out <- c(txt[seq_len(end)], "", note, txt[-seq_len(end)])
if (any(grepl("<U+", out, fixed = TRUE))) warning("Escaped letters left.")
con <- file(file.path(root, "vignettes", "articles", paste0(name, ".Rmd")),
            open = "wb")
writeLines(enc2utf8(out), con, useBytes = TRUE)
close(con)
cat(name, "built in", round(difftime(Sys.time(), t0, units = "mins"), 1),
    "min;", length(Sys.glob(paste0(fig, "*.png"))), "figures\n")
