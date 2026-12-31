# Which exported functions does each tutorial call? Run from the package
# root: Rscript dev/tutorials/coverage.R
# Counts calls in the code chunks only, not mentions in the text.
exported <- sub("^export\\((.*)\\)$", "\\1",
                grep("^export\\(", readLines("NAMESPACE"), value = TRUE))
files <- sort(Sys.glob("dev/tutorials/tutorial-*.Rmd"))
calls <- lapply(files, function(f) {
  x <- readLines(f, encoding = "UTF-8")
  open <- grepl("^```\\{r", x)
  shut <- grepl("^```\\s*$", x)
  inside <- cumsum(open) > cumsum(shut)
  code <- parse(text = x[inside & !open], keep.source = TRUE)
  d <- utils::getParseData(code)
  intersect(exported, d$text[d$token %in% c("SYMBOL_FUNCTION_CALL", "SYMBOL")])
})
names(calls) <- sub("tutorial-(.*)\\.Rmd", "\\1", basename(files))
if (!interactive() && sys.nframe() == 0) {
  print(lengths(calls))
  left <- setdiff(exported, unlist(calls))
  cat(length(exported) - length(left), "of", length(exported),
      "functions are used; not used:\n")
  cat(strwrap(paste(left, collapse = ", "), 78), sep = "\n")
}
