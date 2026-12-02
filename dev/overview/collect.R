# Data for the function overview (deck and document): the rows of the
# README overview table and every exported function with its help title,
# grouped as in the reference index of _pkgdown.yml.
# Run from the package root: Rscript dev/overview/collect.R
yml <- yaml::read_yaml("_pkgdown.yml")
rd <- tools::Rd_db(dir = ".")
tag <- function(r, t) Filter(function(e) identical(attr(e, "Rd_tag"), t), r)
info <- lapply(rd, function(r) list(
  aliases = vapply(tag(r, "\\alias"), function(e) as.character(e[[1]]), ""),
  title = trimws(gsub("\\s+", " ", paste(unlist(tag(r, "\\title")[[1]]),
                                         collapse = "")))))
names(info) <- sub("\\.Rd$", "", names(rd))
ns <- readLines("NAMESPACE")
ns <- sort(sub("^export\\((.*)\\)$", "\\1", ns[grepl("^export\\(", ns)]))
topic <- function(f) {
  if (f %in% names(info)) return(info[[f]])
  for (i in info) if (f %in% i$aliases) return(i)
  NULL
}
groups <- lapply(yml$reference, function(g) {
  fs <- list()
  for (t in unlist(g$contents)) {
    i <- topic(t)
    if (is.null(i)) next
    for (a in intersect(i$aliases, ns)) fs[[a]] <- list(name = a, title = i$title)
  }
  list(title = g$title, desc = if (is.null(g$desc)) "" else g$desc,
       functions = unname(fs))
})
listed <- unlist(lapply(groups, function(g) vapply(g$functions, `[[`, "", "name")))
missing <- setdiff(ns, listed)
if (length(missing)) message("Not in the reference index: ",
                             paste(missing, collapse = ", "))
dups <- unique(listed[duplicated(listed)])
if (length(dups)) message("In two groups: ", paste(dups, collapse = ", "))
# README overview rows
rd_lines <- readLines("README.md")
rows <- grep("^\\| [A-Z][^|]* \\| \\[", rd_lines, value = TRUE)
sens <- grep("^\\| [A-Z][^|]* \\| `", rd_lines, value = TRUE)
split_row <- function(l) trimws(strsplit(sub("^\\|(.*)\\|$", "\\1", l),
                                         " \\| ")[[1]])
overview <- lapply(rows, function(l) {
  p <- split_row(l)
  sec <- sub("^\\[([^]]*)\\].*", "\\1", p[2])
  url <- sub(".*\\((.*)\\)$", "\\1", p[2])
  list(stage = p[1], section = sec, url = url, what = p[3],
       functions = regmatches(p[4], gregexpr("`[^`]*`", p[4]))[[1]])
})
sensitivity <- lapply(sens, function(l) {
  p <- split_row(l)
  list(choice = p[1],
       functions = regmatches(p[2], gregexpr("`[^`]*`", p[2]))[[1]],
       section = sub("^\\[([^]]*)\\].*", "\\1", p[3]))
})
version <- read.dcf("DESCRIPTION", fields = "Version")[1, 1]
jsonlite::write_json(list(version = version, n_functions = length(ns),
                          groups = groups, overview = overview,
                          sensitivity = sensitivity),
                     "dev/overview/overview.json", auto_unbox = TRUE,
                     pretty = TRUE)
cat(length(ns), "functions,", length(overview), "overview rows,",
    length(sensitivity), "sensitivity rows\n")
