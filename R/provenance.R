# Provenance of the retained records ----------------------------------------------

#' Which providers do the retained records come from?
#'
#' [filter_occurrences()] records why each record was removed; this function
#' accounts for the removals by data provider (GBIF `datasetKey`, with its
#' institution where the download gives one). For every provider: the
#' records submitted, retained and removed, the retention rate, its share of
#' the raw and of the final data, and the tests at which its records were
#' lost. The composition of the providers matters beyond citation: when the
#' contributing institutions changed between two periods, and recorded
#' different habitats, contributor turnover confounded a temporal comparison
#' of recorded habitats (Mao et al. 2026). Filtering can change that
#' composition too, so the function reports whether the providers' shares
#' of the retained records differ from those of the raw download, and which
#' providers' shares changed most.
#'
#' **Measures.** `composition_change`: the share of the retained records
#' that would have to come from other providers for the retained set to
#' have the raw composition (total variation distance, half the sum of the
#' absolute differences of the shares). `cramers_v`: the association
#' between provider and fate (kept or removed), as in Mao et al. Graded:
#' negligible below 0.05, small below 0.15, large above (preENM defaults,
#' not from the literature). With `group` (e.g. a period or region column),
#' also the association between provider and group among the retained
#' records: Mao et al.'s diagnostic of contributor turnover, to check before
#' comparing the groups. With `final` (the records kept after later steps,
#' e.g. thinning), those steps are a further stage.
#'
#' **Status and limits.** A preENM summary of the filtering log. A change
#' in composition is a reason to check whether the providers differ in what
#' and where they record; it does not show that they do. Records without a
#' provider are grouped as `"(unknown)"`.
#'
#' @param x An `occ_filter` object from [filter_occurrences()].
#' @param final Optional records kept after later steps: a table of them with
#'   the id column (e.g. `gbifID`), as from [thin_by_cell()], the result of
#'   [thin_environment()] or [thin_distance()], a logical vector over the rows
#'   of `x$data`, or the ids of the records kept in the end.
#' @param provider `"dataset"` (GBIF `datasetKey`, default) or
#'   `"institution"` (`institutionCode`).
#' @param group Optional column of `x$data` (e.g. a period) for the
#'   association between provider and group among the retained records.
#' @param top Number of providers named in the printout.
#' @return An object of class `record_provenance`: `providers` (one row per
#'   provider), `stages` (records per provider and stage, in the order of the
#'   tests; each row sums to the records submitted), `composition` (the
#'   measures above) and `settings`. See [cite_occurrences()] and
#'   [write_provenance()].
#' @references Mao, L., Shen, Y., Cao, X., Dong, Q., Hu, W., Tian, D.,
#'   Zhang, K., Zou, Q. (2026) Contributor turnover confounds temporal
#'   comparison of recorded habitats: a voucher-based case study of three
#'   Lycoris species in China from 2010 to 2020. *Plants* 15, 2933.
#'   \doi{10.3390/plants15192933}
#'
#'   Feng, X., Park, D.S., Walker, C., Peterson, A.T., Merow, C., Papes, M.
#'   (2019) A checklist for maximizing reproducibility of ecological niche
#'   models. *Nature Ecology & Evolution* 3, 1382-1395.
#'   \doi{10.1038/s41559-019-0972-5}
#'
#'   Zurell, D., Franklin, J., Konig, C., et al. (2020) A standard protocol
#'   for reporting species distribution models. *Ecography* 43, 1261-1277.
#'   \doi{10.1111/ecog.04960}
#' @seealso [cite_occurrences()], [write_provenance()], [filter_report()],
#'   [odmap_table()]
#' @export
#' @examples
#' occ <- data.frame(
#'   gbifID = as.character(1:8), datasetKey = rep(c("ds-a", "ds-b"), 4),
#'   decimalLongitude = c(10.1, 10.2, 10.3, 0, 10.5, 0, 10.7, 0),
#'   decimalLatitude = c(46.1, 46.2, 46.3, 0, 46.5, 0, 46.7, 0))
#' res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
#'                           verbose = FALSE)
#' pv <- record_provenance(res)
#' pv
#' cite_occurrences(res, fetch = FALSE)
record_provenance <- function(x, final = NULL,
                              provider = c("dataset", "institution"),
                              group = NULL, top = 5) {
  check_filter(x)
  provider <- match.arg(provider)
  d <- x$data
  cn <- x$columns
  pcol <- cn[[provider]]
  alt <- cn[[if (provider == "dataset") "institution" else "dataset"]]
  if (is.null(pcol) || is.na(pcol) || !pcol %in% names(d)) {
    if (!is.null(alt) && !is.na(alt) && alt %in% names(d)) {
      message("No ", provider, " column; providers are the values of ",
              alt, ".")
      pcol <- alt
      alt <- NA
    } else {
      stop("The records have no datasetKey or institutionCode column.",
           call. = FALSE)
    }
  }
  prov <- as.character(d[[pcol]])
  prov[is.na(prov) | !nzchar(prov)] <- "(unknown)"
  stage <- ifelse(is.na(d$reason), "kept", d$reason)
  if (!is.null(final)) {
    if (inherits(final, c("env_thinning", "distance_thinning"))) {
      final <- kept(final)
    }
    if (is.data.frame(final)) {
      idc <- cn[["id"]]
      if (is.null(idc) || is.na(idc) || !idc %in% names(final)) {
        stop("The records in `final` need the id column of the filter ",
             "(e.g. gbifID).", call. = FALSE)
      }
      final <- final[[idc]]
    }
    keep_final <- if (is.logical(final)) {
      if (length(final) != nrow(d)) {
        stop("A logical `final` needs one value per row of x$data.",
             call. = FALSE)
      }
      final %in% TRUE
    } else {
      idc <- cn[["id"]]
      if (is.null(idc) || is.na(idc)) {
        stop("Ids in `final` need an id column (e.g. gbifID).",
             call. = FALSE)
      }
      ids <- as.character(d[[idc]]) %in% as.character(final)
      if (length(final) && !any(ids)) {
        stop("None of the ids in `final` is among the ids of the filtered ",
             "records (column ", idc, ").", call. = FALSE)
      }
      ids
    }
    stage[stage == "kept" & !keep_final] <- "later_steps"
  }
  order_st <- c(intersect(x$log$reason, unique(stage)),
                setdiff(unique(stage), c(x$log$reason, "later_steps", "kept")),
                intersect("later_steps", stage), "kept")
  st_tab <- table(factor(prov, sort(unique(prov))),
                  factor(stage, unique(order_st)))
  stages <- cbind(data.frame(provider = rownames(st_tab),
                             stringsAsFactors = FALSE),
                  as.data.frame.matrix(st_tab))
  stages$submitted <- rowSums(st_tab)
  rownames(stages) <- NULL
  kept_v <- stage == "kept"
  inst <- if (!is.null(alt) && !is.na(alt) && alt %in% names(d)) {
    vapply(rownames(st_tab), function(p) {
      v <- as.character(d[[alt]][prov == p])
      v <- v[!is.na(v) & nzchar(v)]
      if (length(v)) names(sort(table(v), decreasing = TRUE))[1] else
        NA_character_
    }, character(1))
  } else NA_character_
  sub <- as.vector(table(factor(prov, rownames(st_tab))))
  ret <- as.vector(table(factor(prov[kept_v], rownames(st_tab))))
  lost_cols <- setdiff(colnames(st_tab), "kept")
  lost_at <- vapply(seq_len(nrow(st_tab)), function(i) {
    if (!length(lost_cols)) return(NA_character_)
    r <- as.vector(st_tab[i, lost_cols, drop = FALSE])
    if (sum(r) == 0) NA_character_ else lost_cols[which.max(r)]
  }, character(1))
  pr <- data.frame(provider = rownames(st_tab), institution = unname(inst),
                   submitted = sub, retained = ret, removed = sub - ret,
                   retention = ifelse(sub > 0, ret / sub, NA_real_),
                   share_raw = sub / sum(sub),
                   share_retained = if (sum(ret) > 0) ret / sum(ret) else
                     rep(NA_real_, length(ret)),
                   lost_mostly_at = lost_at, stringsAsFactors = FALSE)
  pr$share_change <- pr$share_retained - pr$share_raw
  pr <- pr[order(-pr$submitted), , drop = FALSE]
  rownames(pr) <- NULL

  # composition of the retained records against the raw ones
  cramer <- function(tab) {
    tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
    if (min(dim(tab)) < 2) return(NA_real_)
    chi <- suppressWarnings(stats::chisq.test(tab, correct = FALSE))$statistic
    unname(sqrt(chi / (sum(tab) * (min(dim(tab)) - 1))))
  }
  tvd <- if (sum(ret) > 0) 0.5 * sum(abs(pr$share_retained - pr$share_raw))
    else NA_real_
  v_fate <- cramer(table(prov, kept_v))
  v_group <- NA_real_
  if (!is.null(group)) {
    if (!group %in% names(d)) stop("Column not found: ", group,
                                   call. = FALSE)
    gk <- as.character(d[[group]])[kept_v]
    v_group <- cramer(table(prov[kept_v], gk))
  }
  grade <- function(v) if (is.na(v)) NA_character_ else if (v < 0.05)
    "negligible" else if (v < 0.15) "small" else "large"
  comp <- list(n_providers = nrow(pr), submitted = sum(sub),
               retained = sum(ret), composition_change = tvd,
               composition_grade = grade(tvd), cramers_v = v_fate,
               cramers_v_grade = grade(v_fate), group = group,
               cramers_v_group = v_group,
               cramers_v_group_grade = grade(v_group),
               providers_lost = pr$provider[pr$retained == 0])
  structure(list(providers = pr, stages = stages, composition = comp,
                 settings = list(provider = pcol, final = !is.null(final),
                                 top = top)),
            class = "record_provenance")
}

#' @export
print.record_provenance <- function(x, digits = 3, ...) {
  p <- x$providers
  cm <- x$composition
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Provenance of the records: ", cm$submitted, " submitted by ",
      cm$n_providers, " provider(s) (", x$settings$provider, "); ",
      cm$retained, " retained\n\nIN SHORT\n", sep = "")
  if (cm$retained == 0) {
    say("No record was retained: there is no composition to compare.")
  } else if (cm$n_providers < 2) {
    say(paste0("One provider only: the composition cannot change."))
  } else {
    say(paste0("Filtering changed the composition of the providers ",
               "by ", share_label(cm$composition_change), " (",
               cm$composition_grade, "): the share of the retained ",
               "records that would have to come from other providers to ",
               "match the raw data. Provider and fate are associated with ",
               "Cramer's V = ", round(cm$cramers_v, 2), " (",
               cm$cramers_v_grade, ")."))
    ch <- p[!is.na(p$share_change), , drop = FALSE]
    ch <- ch[order(-abs(ch$share_change)), , drop = FALSE]
    ch <- ch[seq_len(min(x$settings$top, nrow(ch))), , drop = FALSE]
    ch <- ch[abs(ch$share_change) > 0.005, , drop = FALSE]
    if (nrow(ch)) {
      say(paste0("Shares that changed most: ", paste0(
        ch$provider, " ", vapply(ch$share_raw, share_label, ""), " -> ",
        vapply(ch$share_retained, share_label, ""), " (retention ",
        vapply(ch$retention, share_label, ""),
        ifelse(is.na(ch$lost_mostly_at), "", paste0(", lost mostly at ",
                                                    ch$lost_mostly_at)),
        ")", collapse = "; "), "."))
    }
  }
  if (length(cm$providers_lost)) {
    say(paste0(length(cm$providers_lost), " provider(s) lost every record: ",
               paste(utils::head(cm$providers_lost, x$settings$top),
                     collapse = ", "),
               if (length(cm$providers_lost) > x$settings$top) ", ..." else
                 "", ". They are not cited by cite_occurrences()."))
  }
  if (!is.null(cm$group) && !is.na(cm$cramers_v_group)) {
    say(paste0("Among the retained records, provider and ", cm$group,
               " are associated with Cramer's V = ",
               round(cm$cramers_v_group, 2), " (", cm$cramers_v_group_grade,
               "): ", if (cm$cramers_v_group_grade == "large") paste0(
                 "a comparison between the groups may reflect who recorded ",
                 "rather than what changed (Mao et al. 2026); compare ",
                 "within providers.") else
                 "the groups draw on similar providers."))
  }
  cat("\n")
  show <- p[c("provider", "institution", "submitted", "retained",
              "retention", "share_raw", "share_retained", "lost_mostly_at")]
  if (all(is.na(show$institution))) show$institution <- NULL
  num <- vapply(show, is.double, logical(1))
  show[num] <- lapply(show[num], round, digits)
  print(utils::head(show, 20), row.names = FALSE)
  if (nrow(show) > 20) cat("... ", nrow(show) - 20, " more in x$providers\n",
                           sep = "")
  cat("", strwrap(paste0(
    "retention = retained / submitted; share_raw and share_retained = the ",
    "provider's share of all and of the retained records; lost_mostly_at = ",
    "the test that removed most of its records (stages per provider in ",
    "x$stages). Grades of the change and of Cramer's V: negligible < 0.05, ",
    "small < 0.15, large above (preENM defaults, not from the literature)."),
    width = 78), sep = "\n")
  invisible(x)
}

#' Citations of the datasets behind the retained records
#'
#' The datasets that the records retained after filtering (and after later
#' steps, with `final`) come from, with the number of records from each, for
#' the reference list and for a GBIF derived dataset: GBIF asks that a
#' filtered subset of a download be cited through a derived dataset, which
#' is registered with exactly this table of dataset keys and counts.
#' Providers whose records were all removed are not listed. With `fetch =
#' TRUE` and the rgbif package installed, the title, DOI and citation of
#' each dataset are fetched from GBIF; otherwise (or offline) the keys and
#' counts are returned alone.
#'
#' occCite (Owens et al. 2021) queries GBIF and BIEN and builds the citation
#' list of the providers of a download; `cite_occurrences()` does it after
#' filtering, for the records actually used.
#'
#' @inheritParams record_provenance
#' @param fetch Fetch titles, DOIs and citations with rgbif.
#' @return A data.frame of class `occurrence_citations`: `datasetKey`,
#'   `records`, and with `fetch` `title`, `doi` and `citation`; ordered by
#'   the number of records.
#' @references Feng, X., Park, D.S., Walker, C., Peterson, A.T., Merow, C.,
#'   Papes, M. (2019) A checklist for maximizing reproducibility of
#'   ecological niche models. *Nature Ecology & Evolution* 3, 1382-1395.
#'   \doi{10.1038/s41559-019-0972-5}
#'
#'   Owens, H.L., Merow, C., Maitner, B.S., Kass, J.M., Barve, V., Guralnick,
#'   R.P. (2021) occCite: tools for querying and managing large biodiversity
#'   occurrence datasets. *Ecography* 44, 1228-1235. \doi{10.1111/ecog.05618}
#' @seealso [record_provenance()], [write_provenance()]
#' @export
#' @examples
#' # see ?record_provenance
cite_occurrences <- function(x, final = NULL, fetch = TRUE) {
  pv <- record_provenance(x, final = final, provider = "dataset")
  p <- pv$providers[pv$providers$retained > 0, , drop = FALSE]
  p <- p[order(-p$retained), , drop = FALSE]
  out <- data.frame(datasetKey = p$provider, records = p$retained,
                    stringsAsFactors = FALSE)
  fetched <- FALSE
  if (fetch) {
    if (!has_rgbif()) {
      message("rgbif is not installed: the datasets are listed by key. ",
              "Install rgbif: install.packages(\"rgbif\")")
    } else {
      info <- lapply(out$datasetKey, function(k) {
        tryCatch({
          z <- rgbif::dataset_get(k)
          cit <- z$citation
          txt <- if (!is.null(cit$text)) cit$text else
            if (is.list(cit) && length(cit) && !is.null(cit[[1]]$text))
              cit[[1]]$text else NA_character_
          c(title = if (is.null(z$title)) NA_character_ else z$title,
            doi = if (is.null(z$doi)) NA_character_ else z$doi,
            citation = txt)
        }, error = function(e) c(title = NA_character_, doi = NA_character_,
                                 citation = NA_character_))
      })
      info <- if (length(info)) do.call(rbind, info) else
        matrix(character(0), 0, 3,
               dimnames = list(NULL, c("title", "doi", "citation")))
      out <- cbind(out, as.data.frame(info, stringsAsFactors = FALSE))
      fetched <- any(!is.na(out$title))
      if (!fetched) {
        message("GBIF could not be reached: the datasets are listed by key.")
      }
    }
  }
  rownames(out) <- NULL
  structure(out, class = c("occurrence_citations", "data.frame"),
            fetched = fetched)
}

# rgbif available? (internal; a function so that tests can replace it)
has_rgbif <- function() requireNamespace("rgbif", quietly = TRUE)

#' @export
print.occurrence_citations <- function(x, ...) {
  cat("Datasets of the retained records: ", nrow(x), " datasets, ",
      sum(x$records), " records\n\n", sep = "")
  if (!isTRUE(attr(x, "fetched"))) {
    cat(strwrap(paste0("Keys and counts only (no titles fetched). This ",
                       "table is what GBIF asks for to register a derived ",
                       "dataset with its own DOI."), width = 76), sep = "\n")
    cat("\n")
  }
  print(as.data.frame(unclass(x), stringsAsFactors = FALSE),
        row.names = FALSE, right = FALSE)
  invisible(x)
}

#' Write the provenance of the records
#'
#' Writes the tables of [record_provenance()] (one row per provider, and the
#' records per provider and stage), the table of dataset keys and counts of
#' the retained records that GBIF asks for to register a derived dataset,
#' and, if given, the citations of [cite_occurrences()].
#'
#' @param x A `record_provenance` object.
#' @param dir Output folder (created if needed).
#' @param prefix File name prefix.
#' @param citations Optional result of [cite_occurrences()].
#' @return The paths of the written files, invisibly.
#' @seealso [record_provenance()], [cite_occurrences()]
#' @export
#' @examples
#' occ <- data.frame(gbifID = as.character(1:4),
#'                   datasetKey = c("ds-a", "ds-a", "ds-b", "ds-b"),
#'                   decimalLongitude = c(10.1, 10.2, 10.3, 0),
#'                   decimalLatitude = c(46.1, 46.2, 46.3, 0))
#' res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
#'                           verbose = FALSE)
#' write_provenance(record_provenance(res), tempdir(), "example")
write_provenance <- function(x, dir, prefix = "provenance",
                             citations = NULL) {
  if (!inherits(x, "record_provenance")) {
    stop("`x` must come from record_provenance().", call. = FALSE)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  f <- function(s) file.path(dir, paste0(prefix, "_", s, ".csv"))
  paths <- c(providers = f("providers"), stages = f("stages"),
             derived_dataset = f("derived_dataset"))
  utils::write.csv(x$providers, paths[["providers"]], row.names = FALSE)
  utils::write.csv(x$stages, paths[["stages"]], row.names = FALSE)
  p <- x$providers[x$providers$retained > 0, , drop = FALSE]
  utils::write.csv(data.frame(datasetKey = p$provider, count = p$retained),
                   paths[["derived_dataset"]], row.names = FALSE)
  if (!is.null(citations)) {
    paths[["citations"]] <- f("citations")
    utils::write.csv(as.data.frame(unclass(citations)),
                     paths[["citations"]], row.names = FALSE)
  }
  invisible(paths)
}
