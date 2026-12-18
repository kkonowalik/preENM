# Taxonomic complexity ----------------------------------------------------------------

#' Taxonomic complexity of species names
#'
#' Records of taxonomically difficult species are more often misidentified.
#' Tessarolo et al. (2021) weighted records by the class of their
#' identifier; when that is unknown, as in most GBIF downloads, the
#' taxonomic complexity of the name is a possible proxy: species with many
#' synonyms or many subspecies and varieties have been split, lumped and
#' re-identified more often. `taxon_complexity()` counts, for each name,
#' its synonyms and its accepted infraspecific taxa in a taxonomic backbone
#' (World Flora Online for plants, or any Darwin Core table such as the
#' GBIF backbone), and turns them into a reliability weight for
#' [record_ignorance()].
#'
#' **Counts.** The name is matched to an accepted taxon of the backbone
#' (by exact name, or with `WorldFlora::WFO.match()` when the WorldFlora
#' package is installed and `fuzzy = TRUE`; a matched synonym is followed
#' to its accepted name). `n_synonyms` is the number of names whose
#' `acceptedNameUsageID` is that taxon and whose status is any kind of
#' synonym (e.g. GBIF's homotypic, heterotypic and pro parte synonyms and
#' the ambiguous synonyms of the Catalogue of Life; misapplied names are
#' followed to the taxon meant, but not counted);
#' `n_infraspecific` the number of accepted subspecies, varieties and forms
#' whose `parentNameUsageID` is that taxon.
#'
#' **Weight.** `reliability = 1 / (1 + log(1 + n))`, with `n` the sum of
#' the counts chosen in `count`: 1 for a name without synonyms or
#' infraspecific taxa, 0.59 with 1, 0.36 with 5, 0.29 with 10, 0.20 with 50.
#' This is a preENM default, not a published or validated weighting:
#' synonymy also reflects how much a group has been studied, not only how
#' hard it is to identify. Use it as one option and say so.
#'
#' **Status and what to vary.** A preENM proposal, not a published or
#' validated weighting (see above): compare the ignorance map with and
#' without these weights.
#'
#' @param names Species names (e.g. the unique values of the species column
#'   of the records).
#' @param backbone A taxonomic backbone in Darwin Core form, with columns
#'   `taxonID`, `scientificName`, `taxonRank`, `taxonomicStatus`,
#'   `acceptedNameUsageID` and `parentNameUsageID`: e.g. the World Flora
#'   Online backbone (`WorldFlora::WFO.download()`, then
#'   `WorldFlora::WFO.remember()`), or a path to its `classification.csv`.
#' @param count What counts towards complexity: `"synonyms"`,
#'   `"infraspecific"` or both (default).
#' @param fuzzy Match names with `WorldFlora::WFO.match()` (needs the
#'   WorldFlora package) instead of exactly.
#' @return A data.frame with `name`, `matched` (the accepted name, `NA` if
#'   not found), `n_synonyms`, `n_infraspecific` and `reliability` (`NA`
#'   when the name was not found).
#' @references Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F.,
#'   Hortal, J. (2021) Using maps of biogeographical ignorance to reveal the
#'   uncertainty in distributional data hidden in species distribution
#'   models. *Ecography* 44, 1743-1755. \doi{10.1111/ecog.05793}
#'
#'   Kindt, R. (2020) WorldFlora: An R package for exact and fuzzy
#'   matching of plant names against the World Flora Online taxonomic
#'   backbone data. *Applications in Plant Sciences* 8, e11388.
#'   \doi{10.1002/aps3.11388}
#' @seealso [record_ignorance()]
#' @export
#' @examples
#' bb <- data.frame(
#'   taxonID = c("t1", "t2", "t3", "t4", "t5", "t6"),
#'   scientificName = c("Aus bus", "Aus cus", "Aus bus var. dus",
#'                      "Xus bus", "Yus bus", "Aus ecus"),
#'   taxonRank = c("species", "species", "variety", "species", "species",
#'                 "species"),
#'   taxonomicStatus = c("Accepted", "Accepted", "Accepted", "Synonym",
#'                       "Synonym", "Accepted"),
#'   acceptedNameUsageID = c("", "", "", "t1", "t1", ""),
#'   parentNameUsageID = c("", "", "t1", "", "", ""))
#' taxon_complexity(c("Aus bus", "Aus cus", "Xus bus"), bb)
taxon_complexity <- function(names, backbone,
                             count = c("synonyms", "infraspecific"),
                             fuzzy = FALSE) {
  count <- match.arg(count, c("synonyms", "infraspecific"),
                     several.ok = TRUE)
  if (is.character(backbone) && length(backbone) == 1) {
    backbone <- utils::read.delim(backbone, quote = "", encoding = "UTF-8",
                                  colClasses = "character")
  }
  bb <- as.data.frame(backbone, stringsAsFactors = FALSE)
  need <- c("taxonID", "scientificName", "taxonRank", "taxonomicStatus",
            "acceptedNameUsageID", "parentNameUsageID")
  miss <- setdiff(need, names(bb))
  if (length(miss)) {
    stop("`backbone` lacks the Darwin Core column(s) ",
         paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  bb[need] <- lapply(bb[need], function(v) {
    v <- as.character(v)
    v[is.na(v)] <- ""
    v
  })
  # the same status is written in several ways, e.g. "heterotypic synonym",
  # HETEROTYPIC_SYNONYM (GBIF) or "ambiguous synonym" (Catalogue of Life)
  status <- gsub("[^a-z]", "", tolower(bb$taxonomicStatus))
  rank <- tolower(bb$taxonRank)
  accepted <- status %in% c("accepted", "provisionallyaccepted", "valid")
  is_syn <- grepl("synonym$", status)
  nm <- unique(as.character(names))

  # match names to taxa of the backbone
  id <- if (fuzzy) {
    if (!requireNamespace("WorldFlora", quietly = TRUE)) {
      stop("Fuzzy matching needs WorldFlora: install.packages(",
           "\"WorldFlora\")", call. = FALSE)
    }
    m <- suppressMessages(WorldFlora::WFO.one(WorldFlora::WFO.match(
      spec.data = nm, WFO.data = bb, verbose = FALSE), verbose = FALSE))
    stats::setNames(as.character(m$taxonID), nm)
  } else {
    hit <- match(nm, bb$scientificName)
    # prefer an accepted name when a name occurs several times
    acc_hit <- match(nm, bb$scientificName[accepted])
    out <- ifelse(!is.na(acc_hit), bb$taxonID[accepted][acc_hit],
                  bb$taxonID[hit])
    stats::setNames(out, nm)
  }
  # follow synonyms (and misapplied names) to their accepted taxon
  row <- match(id, bb$taxonID)
  syn <- !is.na(row) & (is_syn[row] | status[row] == "misapplied") &
    nzchar(bb$acceptedNameUsageID[row])
  id[syn] <- bb$acceptedNameUsageID[row[syn]]
  row <- match(id, bb$taxonID)

  is_infra <- accepted & rank %in% c("subspecies", "variety", "form",
                                     "subvariety", "subform", "infraspecies")
  n_syn <- vapply(id, function(t) {
    if (is.na(t)) return(NA_real_)
    sum(is_syn & bb$acceptedNameUsageID == t)
  }, numeric(1))
  n_inf <- vapply(id, function(t) {
    if (is.na(t)) return(NA_real_)
    sum(is_infra & bb$parentNameUsageID == t)
  }, numeric(1))
  n <- (if ("synonyms" %in% count) n_syn else 0) +
    (if ("infraspecific" %in% count) n_inf else 0)
  data.frame(name = nm,
             matched = ifelse(is.na(row), NA_character_,
                              bb$scientificName[row]),
             n_synonyms = unname(n_syn), n_infraspecific = unname(n_inf),
             reliability = unname(1 / (1 + log1p(n))),
             stringsAsFactors = FALSE, row.names = NULL)
}

#' Approximate taxonomic reliability of records from what a GBIF download
#' holds
#'
#' **In plain words.** Some records are more trustworthy than others: a
#' herbarium specimen can be checked again, a photograph-less observation
#' cannot, and a name that GBIF could match only approximately may belong
#' to another species. `record_reliability()` gives every record a weight
#' between 0 and 1 from what a GBIF download says about it, for use where
#' records are weighted by their reliability (e.g. [record_ignorance()]).
#' The weights are rough proxies, stated as such; replace them with your
#' own knowledge of the identifiers where you have it.
#'
#' Where records come from structured citizen science, observer expertise can
#' be estimated from the data themselves: from the species accumulation
#' curves of observers (Kelling et al. 2015), a score that improved occupancy
#' models as a covariate of detectability (Johnston et al. 2018). Such a
#' score per record can be given to [record_ignorance()] as `reliability`.
#'
#' Tessarolo et al. (2021) weighted each record by the class of its
#' identifier (1, 0.9 and 0.75 for taxonomists, experts and amateurs). GBIF
#' downloads rarely say who identified a record, so `record_reliability()`
#' approximates the weight from what they do hold, and [record_ignorance()]
#' uses it like any other reliability:
#'
#' * **Verifiability** (`basisOfRecord`): a specimen can be re-examined and
#'   re-identified, an observation cannot. Specimens 1, observations and
#'   citations 0.9, machine observations (e.g. camera traps, acoustic
#'   recorders) 0.75, other or missing values 0.9 (`basis`).
#' * **Name matching** (`issue`): records whose name GBIF matched only
#'   fuzzily (`TAXON_MATCH_FUZZY`, 0.75) or only to a higher rank
#'   (`TAXON_MATCH_HIGHERRANK`, 0.5) (`issues`).
#' * **Taxonomic complexity of the species** (optional `complexity`, a
#'   [taxon_complexity()] result): its weight per species.
#'
#' The weight of a record is the product of those available. Every value
#' above is a preENM default, not from the literature: the classes only echo
#' the spacing of Tessarolo et al.'s, and none of these proxies has been
#' validated against identification errors. They are better than nothing
#' when nothing else is known; identifier classes coded by an expert, or
#' the verification status of a dataset, are better, and should replace
#' them when available.
#'
#' **Status and what to vary.** A preENM proxy, not validated. Compare the
#' ignorance map with and without it, and with other `basis` and `issues`
#' weights.
#'
#' @param records Records: a data.frame or CSV path (e.g. a GBIF download).
#' @param complexity Optional [taxon_complexity()] result.
#' @param basis Named weights per `basisOfRecord` value; `other` for any
#'   value not listed (and missing values). `NULL` to ignore the column.
#' @param issues Named weights per GBIF issue flag; a record takes the
#'   smallest weight of its flags. `NULL` to ignore the column.
#' @param species_col Column with species names, for `complexity` (default
#'   `species`, else `scientificName`).
#' @return A numeric vector of weights (0-1), one per record, with
#'   attributes `sources` (the proxies used) and `table` (the weights per
#'   source and record). Pass it as `reliability` to [record_ignorance()].
#' @references Tessarolo, G., Ladle, R.J., Lobo, J.M., Rangel, T.F.,
#'   Hortal, J. (2021) Using maps of biogeographical ignorance to reveal the
#'   uncertainty in distributional data hidden in species distribution
#'   models. *Ecography* 44, 1743-1755. \doi{10.1111/ecog.05793}
#'
#'   Kelling, S., Johnston, A., Hochachka, W.M., Iliff, M., Fink, D.,
#'   Gerbracht, J., Lagoze, C., La Sorte, F.A., et al. (2015) Can observation
#'   skills of citizen scientists be estimated using species accumulation
#'   curves? *PLoS ONE* 10, e0139600. \doi{10.1371/journal.pone.0139600}
#'
#'   Johnston, A., Fink, D., Hochachka, W.M., Kelling, S. (2018) Estimates of
#'   observer expertise improve species distributions from citizen science
#'   data. *Methods in Ecology and Evolution* 9, 88-97.
#'   \doi{10.1111/2041-210X.12838}
#' @seealso [taxon_complexity()], [record_ignorance()]
#' @export
#' @examples
#' rec <- data.frame(species = c("Aus bus", "Aus bus", "Aus cus"),
#'                   basisOfRecord = c("PRESERVED_SPECIMEN",
#'                                     "HUMAN_OBSERVATION",
#'                                     "MACHINE_OBSERVATION"),
#'                   issue = c("", "TAXON_MATCH_FUZZY", ""))
#' w <- record_reliability(rec)
#' w
#' attr(w, "table")
record_reliability <- function(records, complexity = NULL,
                               basis = c(PRESERVED_SPECIMEN = 1,
                                         MATERIAL_SAMPLE = 1,
                                         FOSSIL_SPECIMEN = 1,
                                         LIVING_SPECIMEN = 1,
                                         HUMAN_OBSERVATION = 0.9,
                                         OBSERVATION = 0.9,
                                         MATERIAL_CITATION = 0.9,
                                         OCCURRENCE = 0.9,
                                         MACHINE_OBSERVATION = 0.75,
                                         other = 0.9),
                               issues = c(TAXON_MATCH_FUZZY = 0.75,
                                          TAXON_MATCH_HIGHERRANK = 0.5),
                               species_col = NULL) {
  if (is.character(records) && length(records) == 1) {
    records <- read_any_csv(records)
  }
  df <- as.data.frame(records, stringsAsFactors = FALSE)
  n <- nrow(df)
  nms <- names(df)
  chk <- function(w, what) {
    if (!is.numeric(w) || is.null(names(w)) || any(w < 0 | w > 1)) {
      stop("`", what, "` must be named weights between 0 and 1.",
           call. = FALSE)
    }
  }
  tab <- data.frame(row = seq_len(n))
  if (!is.null(basis) && "basisOfRecord" %in% nms) {
    chk(basis, "basis")
    other <- if ("other" %in% names(basis)) basis[["other"]] else 0.9
    b <- as.character(df$basisOfRecord)
    w <- unname(basis[b])
    w[is.na(w)] <- other
    tab$basis <- w
  }
  if (!is.null(issues) && "issue" %in% nms) {
    chk(issues, "issues")
    iss <- as.character(df$issue)
    iss[is.na(iss)] <- ""
    tab$issue <- vapply(strsplit(iss, "[;,| ]+"), function(f) {
      w <- issues[f[f %in% names(issues)]]
      if (length(w)) min(w) else 1
    }, numeric(1))
  }
  if (!is.null(complexity)) {
    if (!is.data.frame(complexity) ||
        !all(c("name", "reliability") %in% names(complexity))) {
      stop("`complexity` must be a taxon_complexity() result.",
           call. = FALSE)
    }
    sp_col <- if (is.null(species_col)) {
      find_column(nms, c("species", "scientificName", "taxon"))
    } else species_col
    if (is.na(sp_col) || !sp_col %in% nms) {
      stop("No species column for `complexity`; give `species_col`.",
           call. = FALSE)
    }
    w <- complexity$reliability[match(as.character(df[[sp_col]]),
                                      complexity$name)]
    w[is.na(w)] <- 1
    tab$complexity <- w
  }
  src <- setdiff(names(tab), "row")
  if (!length(src)) {
    stop("None of basisOfRecord, issue or `complexity` is available: ",
         "nothing to approximate reliability from.", call. = FALSE)
  }
  out <- Reduce(`*`, tab[src])
  structure(out, sources = src, table = tab[src],
            class = c("record_reliability", "numeric"))
}

#' @export
print.record_reliability <- function(x, ...) {
  src <- attr(x, "sources")
  lab <- c(basis = "verifiability (basisOfRecord)",
           issue = "name matching (GBIF issue flags)",
           complexity = "taxonomic complexity of the species")
  v <- as.numeric(x)
  cat("Approximate taxonomic reliability of ", length(v), " records\n\n",
      "IN SHORT\n", sep = "")
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  say(paste0("From ", paste(lab[src], collapse = ", "), ": median ",
             format(round(stats::median(v), 2)), ", ", share_label(
               mean(v < 1)), " of the records below 1, lowest ",
             format(round(min(v), 2)), "."))
  say(paste0("A preENM proxy, not validated against identification ",
             "errors; the weights are preENM defaults, not from the ",
             "literature. Identifier classes coded by an expert (as in ",
             "Tessarolo et al. 2021) are better: use them when you have ",
             "them."))
  invisible(x)
}
