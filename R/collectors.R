# Collector names: resolution and the sensitivity of observer weighting -------------

#' Resolve collector names into clusters of strings, with qualification levels
#'
#' **In plain words.** The same collector appears in the records as
#' "Smith, J.", "J. Smith", "John Smith" and "SMITH J", and several people
#' may share a surname. Before records can be grouped by the person who
#' made them (e.g. to weight a background by observer), these strings must
#' be resolved. `resolve_collectors()` cleans and groups the strings that
#' surely belong together, flags those that could belong to several people,
#' and grades how well each name identifies a person; it does not claim to
#' know who the people are, which needs biographical sources.
#'
#' Weighting a background by observer (the PW-OOA of Balej et al. 2025, in
#' [sample_background()] with `target_observer`) needs to know which records
#' were made by the same person, and collector names are the obstacle (Kass
#' et al. 2025). Parsing name strings is automatable, establishing who the
#' people are needs biographical context (Groom et al. 2022).
#' Establishing who the people are is done by linking collectors to
#' persistent identifiers (e.g. Wikidata or ORCID), as the European botanical
#' collections began to do (Guentsch et al. 2021); give such resolved names
#' in `known`.
#'
#' `resolve_collectors()` does the first part only and says how far it got:
#'
#' 1. **Agents.** A `recordedBy` value can list several people (GBIF
#'    separates them with `|`; labels use `&`, `;`, "and", "et", "y",
#'    "with", or commas between full names). The first is the principal
#'    collector, the others associated collectors, as in Schmidt et al.
#'    (2025), who analysed principal collectors only, since the principal
#'    collector usually records the field notes and deposits the specimens.
#' 2. **Normalisation.** Case, punctuation, accents (transliterated to
#'    ASCII), role words (`leg.`, `coll.`, `det.`), particles (van, von,
#'    de, del, der, da, di, du, la, le) and the order of surname and
#'    initials ("Smith, A.", "A. Smith", "SMITH A"): each agent becomes a
#'    surname, initials and, where written, a first name.
#' 3. **Clusters.** Within a surname and first initial, the strings whose
#'    initials and names agree form one cluster. A string that fits several
#'    clusters (e.g. "A. Smith" where both "Alan Smith" and "Anne Smith"
#'    occur) is not merged with any of them: it keeps its candidates, and
#'    counts as `low`. Two different first names are never joined, not even
#'    through a string that fits both ("James Smith", "J.A. Smith" and
#'    "John Smith" are two people and one ambiguous string).
#' 4. **Qualification**, the four identity levels of Arino et al. (2025,
#'    their Table S3), as far as the strings allow: `very low` (a single
#'    surname or first name, or initials alone: unresolvable, never
#'    guessed), `low` (a surname with initials, since no ancillary data are
#'    consulted), `medium` (a surname with a full first name, or two
#'    surnames) and `full` (a full name known in listings, literature or to
#'    curators: only for the names you confirm in `known`). They count
#'    `very low` and `low` as poor and `medium` and `full` as good
#'    attribution. The levels are categories, not probabilities. Separately,
#'    `ambiguous` marks a string that fits several clusters, with its
#'    `candidates`. Schmidt et al. (2025) excluded records with only
#'    initials, only a surname, or only a first initial and a surname
#'    (about 18% of their records): keeping `medium` or better reproduces
#'    their rule.
#'
#' **Is the result plausible?** The reduction (distinct strings in,
#' clusters out) can be compared with the 41.5% of Arino et al. (2025), who
#' reduced 5939 collector strings of 58 000 specimens to 3473; that figure
#' includes checks against outside sources and curators' knowledge, and
#' automated steps alone raised good attribution from 21% to 47% in one of
#' their collections, so string clustering should reduce less. Overall 57%
#' of their names reached good attribution (`medium` or `full`), and
#' attribution was worst where collectors contributed few specimens
#' (academic collections, 8 specimens per collector and 61% single-specimen
#' collectors, against 30 and 25% in historical ones).
#'
#' **Limits.** Identity beyond string clustering needs biographical context
#' and shared infrastructure such as Bionomia or Wikidata (Groom et al.
#' 2022); this function does not consult external authority files. Two
#' people with the same surname and initials are merged; one person written
#' with different first initials (e.g. a second name used) is split. The
#' unresolved share limits any correction that depends on collectors: see
#' [collector_sensitivity()].
#'
#' @param x Collector strings (a character vector) or a data.frame with the
#'   column `col`.
#' @param col Column with the collector strings (default `recordedBy`).
#' @param known Optional names confirmed from your own listings, literature
#'   or curators (clusters as named in `mapping`, e.g. `"smith alan"`, or
#'   original strings): their `medium` strings become `full`.
#' @return An object of class `collector_resolution`: `mapping` (one row per
#'   distinct agent string: surname, initials, first name, key, cluster,
#'   level, ambiguous, candidates, records as principal and as associated),
#'   `records`
#'   (one row per record: the principal string, its cluster and level, and
#'   the associated strings), `summary` (strings, clusters, reduction, shares
#'   by level and the unresolvable share of records) and `settings`.
#' @references Arino, A.H., Alvarez Fidalgo, P., Amezcua, A., et al. (2025)
#'   Untangling attribution in biodiversity data records. *Biodiversity
#'   Information Science and Standards* 9, e183199.
#'   \doi{10.3897/biss.9.183199}
#'
#'   Groom, Q., Brauchler, C., Cubey, R., et al. (2022) The disambiguation
#'   of people names in biological collections. *Biodiversity Data Journal*
#'   10, e86089. \doi{10.3897/BDJ.10.e86089}
#'
#'   Kass, J.M., Smith, A.B., Warren, D.L., et al. (2025) Achieving higher
#'   standards in species distribution modeling by leveraging the diversity
#'   of available software. *Ecography* 2025, e07346.
#'   \doi{10.1111/ecog.07346}
#'
#'   Balej, P., Moudry, V., Prajzlerova, D., Gabor, L., Sillero, N.,
#'   Rocchini, D., Simova, P. (2025) Species-observer link and kernel
#'   density estimation of background points allow for sampling bias
#'   correction in bird species distribution models. *Ecography* 2025,
#'   e08202. \doi{10.1002/ecog.08202}
#'
#'   Schmidt, R.J., Saban, K.E., Struwe, L., Davis, C.C. (2025) The
#'   collector practices that shape spatial, temporal, and taxonomic bias in
#'   herbaria. *New Phytologist* 251, 830-841. \doi{10.1111/nph.70297}
#'
#'   Guentsch, A., Groom, Q., Ernst, M., Holetschek, J., Plank, A., Roepert,
#'   D., Fichtmueller, D., Shorthouse, D.P., et al. (2021) A botanical
#'   demonstration of the potential of linking data using unique identifiers
#'   for people. *PLoS ONE* 16, e0261130. \doi{10.1371/journal.pone.0261130}
#' @seealso [collector_sensitivity()], [sample_background()],
#'   [match_names()]
#' @export
#' @examples
#' rc <- resolve_collectors(c("Smith, A.", "A. Smith", "SMITH A",
#'                            "Smith A. & Jones B.", "Smith", "Alan Smith",
#'                            "J. de la Cruz | P. Moreno"))
#' rc
#' rc$mapping
resolve_collectors <- function(x, col = "recordedBy", known = NULL) {
  x <- plain_records(x)
  s <- if (is.data.frame(x)) {
    if (!col %in% names(x)) stop("Column not found: ", col, call. = FALSE)
    as.character(x[[col]])
  } else as.character(x)
  agents <- lapply(s, split_agents)
  principal <- vapply(agents, function(a) if (length(a)) a[1] else
    NA_character_, character(1))
  associated <- vapply(agents, function(a) if (length(a) > 1)
    paste(a[-1], collapse = " | ") else NA_character_, character(1))
  all_str <- unique(unlist(agents))
  all_str <- all_str[!is.na(all_str) & nzchar(all_str)]
  if (!length(all_str)) stop("No collector strings to resolve.",
                             call. = FALSE)
  parsed <- do.call(rbind, lapply(all_str, parse_agent))
  parsed$string <- all_str
  mp <- cluster_agents(parsed)
  if (!is.null(known)) {
    kn <- tolower(trimws(as.character(known)))
    hit <- (tolower(mp$cluster) %in% kn | tolower(mp$string) %in% kn) &
      mp$level == "medium"
    mp$level[hit] <- "full"
  }
  n_pr <- table(factor(principal, all_str))
  n_as <- table(factor(unlist(lapply(agents, function(a) a[-1])), all_str))
  mp$as_principal <- as.vector(n_pr[mp$string])
  mp$as_associated <- as.vector(n_as[mp$string])
  rec <- data.frame(principal = principal,
                    cluster = mp$cluster[match(principal, mp$string)],
                    level = mp$level[match(principal, mp$string)],
                    associated = associated,
                    n_associated = lengths(agents) - (lengths(agents) > 0),
                    stringsAsFactors = FALSE)
  lv <- c("full", "medium", "low", "very low")
  n_clusters <- length(unique(mp$cluster[!is.na(mp$cluster)])) +
    sum(is.na(mp$cluster))
  summ <- list(
    records = length(s),
    records_without_collector = sum(is.na(principal)),
    strings = nrow(mp), clusters = n_clusters,
    reduction = 1 - n_clusters / nrow(mp),
    strings_by_level = table(factor(mp$level, lv)),
    records_by_level = table(factor(rec$level, lv)),
    unresolvable_records = mean(rec$level %in% "very low" &
                                  !is.na(rec$principal)),
    ambiguous_strings = sum(mp$ambiguous),
    good_attribution = mean(mp$level %in% c("full", "medium")))
  structure(list(mapping = mp, records = rec, summary = summ,
                 settings = list(col = col)),
            class = "collector_resolution")
}

# Split a recordedBy value into agents (internal)
split_agents <- function(v) {
  if (is.na(v) || !nzchar(trimws(v))) return(character(0))
  parts <- strsplit(v, paste0("\\s*\\|\\s*|\\s*;\\s*|\\s*&\\s*|",
                              "\\s+(and|et|y|with|und)\\s+|\\s+\\+\\s+"),
                    perl = TRUE)[[1]]
  parts <- unlist(lapply(parts, function(p) {
    # commas separate people only when every piece is a full name (two or
    # more tokens); "Smith, A." is one person
    pc <- trimws(strsplit(p, ",")[[1]])
    pc <- pc[nzchar(pc)]
    if (length(pc) > 1 &&
        all(vapply(strsplit(pc, "\\s+"), length, integer(1)) >= 2)) pc else p
  }))
  parts <- trimws(gsub("\\s+", " ", parts))
  parts[nzchar(parts)]
}

# Surname, initials and first name of one agent string (internal)
parse_agent <- function(a) {
  particles <- c("van", "von", "de", "del", "der", "den", "da", "di", "du",
                 "la", "le", "dos", "das", "ten", "ter", "zu")
  roles <- "\\b(leg|legit|coll|collector|collectors|det|ex|per|et al)\\b\\.?"
  t <- to_ascii(a)
  t <- gsub("[\\[\\]\\(\\)\\?\"']", " ", t)
  t <- gsub(roles, " ", t, ignore.case = TRUE)
  t <- trimws(gsub("\\s+", " ", t))
  empty <- data.frame(surname = NA_character_, initials = NA_character_,
                      first = NA_character_, kind = "nothing",
                      stringsAsFactors = FALSE)
  if (!nzchar(gsub("[^A-Za-z]", "", t))) return(empty)
  tok_of <- function(z) {
    z <- gsub("\\.", ". ", z)
    w <- strsplit(trimws(gsub("\\s+", " ", z)), " ")[[1]]
    w <- gsub("[^A-Za-z-]", "", w)
    w[nzchar(w)]
  }
  is_initial <- function(w) nchar(gsub("-", "", w)) == 1
  if (grepl(",", t)) {
    sp <- strsplit(t, ",")[[1]]
    sur <- tok_of(sp[1])
    giv <- tok_of(paste(sp[-1], collapse = " "))
    sur <- sur[!tolower(sur) %in% particles]
    caps_given <- character(0)
  } else {
    w <- tok_of(t)
    raw <- strsplit(gsub("\\.", ". ", t), "\\s+")[[1]]
    raw <- gsub("[^A-Za-z-]", "", raw)
    raw <- raw[nzchar(raw)]
    part <- tolower(w) %in% particles
    words <- which(!part & !is_initial(w))
    if (!length(words)) {
      return(data.frame(surname = NA_character_,
                        initials = tolower(paste(substr(w, 1, 1),
                                                 collapse = "")),
                        first = NA_character_, kind = "initials only",
                        stringsAsFactors = FALSE))
    }
    upper <- words[w[words] == toupper(w[words]) & nchar(w[words]) > 1]
    si <- if (length(words) > 1 && length(upper) == 1) upper else
      words[length(words)]
    sur <- w[si]
    giv <- w[-c(si, which(part))]
  }
  if (!length(sur)) return(empty)
  init <- tolower(paste(substr(giv, 1, 1), collapse = ""))
  full <- giv[!is_initial(giv)]
  data.frame(surname = tolower(paste(sur, collapse = " ")),
             initials = if (nzchar(init)) init else NA_character_,
             first = if (length(full)) tolower(full[1]) else NA_character_,
             kind = if (nzchar(init)) "name" else "surname only",
             stringsAsFactors = FALSE)
}

# Accents to ASCII (internal): stringi when installed, else iconv from
# UTF-8; characters that cannot be transliterated are dropped
to_ascii <- function(a) {
  t <- if (requireNamespace("stringi", quietly = TRUE)) {
    stringi::stri_trans_general(a, "Latin-ASCII")
  } else iconv(enc2utf8(a), from = "UTF-8", to = "ASCII//TRANSLIT")
  if (is.na(t)) t <- a
  gsub("[^ -~]", "", t)
}

# Clusters within each surname and first initial (internal)
cluster_agents <- function(p) {
  p$key <- ifelse(p$kind == "name",
                  paste(p$surname, substr(p$initials, 1, 1)), NA_character_)
  p$cluster <- NA_character_
  p$level <- "very low"
  p$ambiguous <- FALSE
  p$candidates <- NA_character_
  compatible <- function(i, j) {
    a <- p$initials[i]
    b <- p$initials[j]
    pre <- startsWith(a, b) || startsWith(b, a)
    nm <- is.na(p$first[i]) || is.na(p$first[j]) || p$first[i] == p$first[j]
    pre && nm
  }
  for (k in unique(p$key[!is.na(p$key)])) {
    idx <- which(p$key == k)
    # one representative per distinct combination of initials and first name
    sig <- paste(p$initials[idx], p$first[idx])
    u <- idx[!duplicated(sig)]
    ok <- vapply(u, function(i) vapply(u, function(j) compatible(i, j),
                                       logical(1)), logical(length(u)))
    # a person = a largest set of names that all agree with each other, so
    # two different first names are never joined through "J.A. Smith"
    sets <- agreeing_sets(matrix(ok, length(u)))
    n_in <- tabulate(unlist(sets), length(u))
    cl_name <- vapply(sets, function(g) {
      own <- if (any(n_in[g] == 1)) g[n_in[g] == 1] else g
      nm <- p$first[u[own]][!is.na(p$first[u[own]])]
      ini <- p$initials[u[own]]
      paste(p$surname[u[1]], if (length(nm)) nm[1] else
        ini[which.max(nchar(ini))])
    }, character(1))
    # "John A. Smith" and "John B. Smith": add the initials
    twice <- cl_name %in% cl_name[duplicated(cl_name)]
    cl_name[twice] <- paste0(cl_name[twice], " (", vapply(
      sets[twice], function(g) {
        ini <- p$initials[u[g]]
        ini[which.max(nchar(ini))]
      }, character(1)), ")")
    for (i in idx) {
      s <- match(sig[idx == i], sig[!duplicated(sig)])
      fits <- cl_name[vapply(sets, function(g) s %in% g, logical(1))]
      if (length(fits) == 1) {
        p$cluster[i] <- fits
        p$level[i] <- name_level(p$first[i], p$surname[i])
      } else {
        p$level[i] <- "low"
        p$ambiguous[i] <- TRUE
        p$candidates[i] <- paste(sort(fits), collapse = " | ")
      }
    }
  }  # a surname alone: candidates are the clusters of that surname
  so <- which(p$kind == "surname only")
  for (i in so) {
    cand <- unique(p$cluster[!is.na(p$cluster) & p$surname == p$surname[i]])
    if (length(cand)) {
      p$candidates[i] <- paste(sort(cand), collapse = " | ")
      p$ambiguous[i] <- TRUE
    }
  }
  p[c("string", "surname", "initials", "first", "key", "cluster", "level",
      "ambiguous", "candidates", "kind")]
}

# The largest sets of items that all agree with each other (internal): the
# maximal cliques of a logical matrix (Bron & Kerbosch 1973), each a vector
# of positions, in the order of their first item
agreeing_sets <- function(ok) {
  diag(ok) <- FALSE
  out <- list()
  grow <- function(r, p, x) {
    if (!length(p) && !length(x)) {
      out[[length(out) + 1]] <<- sort(r)
      return(invisible())
    }
    # only items that do not agree with the best connected one need a branch
    px <- c(p, x)
    pivot <- px[which.max(vapply(px, function(i) sum(ok[i, p]), numeric(1)))]
    for (i in p[!ok[pivot, p]]) {
      grow(c(r, i), p[ok[i, p]], x[ok[i, x]])
      p <- setdiff(p, i)
      x <- c(x, i)
    }
  }
  grow(integer(0), seq_len(nrow(ok)), integer(0))
  out[order(vapply(out, min, numeric(1)))]
}

# Level of a name with a surname, after Arino et al. (2025, Table S3)
# (internal): a full first name or two surnames is medium, initials low
name_level <- function(first, surname) {
  if (!is.na(first) || length(strsplit(surname, " ")[[1]]) >= 2) "medium"
  else "low"
}

#' @export
print.collector_resolution <- function(x, ...) {
  s <- x$summary
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Collector names: ", s$strings, " distinct strings in ", s$records,
      " records\n\nIN SHORT\n", sep = "")
  say(paste0("Normalisation and clustering reduced ", s$strings,
             " strings to ", s$clusters, " (", share_label(s$reduction),
             "). Arino et al. (2025) reached 41.5% with checks against ",
             "outside sources and curators; string clustering alone ",
             "usually reaches less."))
  say(paste0(share_label(s$good_attribution), " of the strings reached ",
             "good attribution (medium or full; 57% in Arino et al. 2025). ",
             share_label(s$unresolvable_records), " of the records have a ",
             "principal collector that cannot be resolved (a surname or ",
             "initials alone): a limit on any correction that depends on ",
             "collectors."))
  amb <- s$ambiguous_strings
  if (amb) {
    say(paste0(amb, " string(s) fit several clusters and were not merged; ",
               "collector_sensitivity() draws among their candidates."))
  }
  if (s$records_without_collector) {
    say(paste0(s$records_without_collector, " record(s) have no collector."))
  }
  cat("\nStrings by level:\n")
  print(s$strings_by_level)
  cat("", strwrap(paste0(
    "Levels after Arino et al. (2025, Table S3), from the strings: very ",
    "low = a surname, first name or initials alone, not resolved; low = ",
    "surname and initials; medium = surname and full first name, or two ",
    "surnames; full = confirmed in `known`. Categories, not probabilities. ",
    "Ambiguous strings fit several clusters. The mapping of every string ",
    "is in x$mapping."), width = 78), sep = "\n")
  invisible(x)
}

#' How much does the observer-weighted background depend on who the
#' collectors are?
#'
#' **In plain words.** A background weighted by observer depends on which
#' records were made by the same person, and names cannot always tell
#' ("Smith" may be two people). Rather than trusting one guess,
#' `collector_sensitivity()` repeats the construction of the background
#' under many plausible ways of assigning the uncertain names to people,
#' and maps where the background changes: where it does, the model built
#' on it depends on a guess about the collectors.
#'
#' The presence-weighted observer-oriented background (PW-OOA, Balej et al.
#' 2025; [sample_background()] with `target_observer`) weights the recording
#' effort of each collector by that collector's share of the records of the
#' species. It therefore depends on which records belong to the same
#' person, which [resolve_collectors()] can establish only in part. Instead
#' of treating one resolution as correct, `collector_sensitivity()` draws
#' `n_rep` plausible identity assignments and reports how much the
#' background design varies across them:
#'
#' * **Replicates.** Strings resolved to one cluster keep it; a string that
#'   fits several clusters (`ambiguous`) is assigned to one of its candidates at
#'   random; a surname alone to one of the clusters of that surname or to a
#'   person of its own; initials alone, to a person of their own. The draws
#'   are uniform (a preENM default, not from the literature): the levels are
#'   categories, not calibrated probabilities, so weighting a record by its
#'   level would be a sensitivity rule disguised as a correction.
#' * **Density spread.** In each replicate the observer-weighted density of
#'   the target records is computed at every cell (as in
#'   [sample_background()]) and scaled to sum 1; per cell, its standard
#'   deviation and coefficient of variation over the replicates, and the
#'   share of the background probability that moves between replicates.
#' * **Records up- and down-weighted.** A target record is up-weighted when
#'   its collector's weight gives it more than an even share of the density
#'   (1 / number of records), down-weighted otherwise; the agreement is the
#'   share of target records classified alike in every replicate.
#' * **Confident only.** One further scenario keeps only the records whose
#'   principal collector reached `confident` (default `"medium"`): how much
#'   the represented sampling effort differs from the full set (records,
#'   collectors, records per collector, single-record collectors) and how
#'   far its background moves. Dropping unresolved names is not neutral:
#'   attribution was worst where collectors contributed few specimens
#'   (Arino et al. 2025), so the confident set represents prolific
#'   collectors more. The default, `"medium"`, keeps names with a full first
#'   name or two surnames, the rule of Schmidt et al. (2025); `"full"`
#'   keeps only the names confirmed in `known` of [resolve_collectors()].
#' * `backgrounds`: the background points of each replicate and of the
#'   confident scenario, drawn by [sample_background()] with the same seed,
#'   so that they differ only through the identities.
#'
#' **What this is not.** No published study compares confident-only
#' filtering, confidence weighting and ordinary assignment of resolved names
#' in PW-OOA or TGOB+; this function reports sensitivity, it does not
#' correct a known bias. The unresolved share is a limit on any correction
#' based on collectors, not a detail. Identity beyond string clustering
#' needs biographical context (Groom et al. 2022) and infrastructure such as
#' Bionomia; no external authority file is consulted.
#'
#' **Status and what to vary.** A preENM sensitivity analysis of the
#' established PW-OOA (Balej et al. 2025). Vary `n_rep`,
#' `target_bandwidth_km` and `confident`.
#'
#' @param presences Records of your species, with coordinates and the
#'   collector column.
#' @param target Records of the target group, with coordinates and the
#'   collector column.
#' @param raster The study area (the grid of the background).
#' @param col Collector column (default `recordedBy`).
#' @param n_rep Number of identity assignments.
#' @param n Background points per replicate.
#' @param target_bandwidth_km Kernel bandwidth, as in [sample_background()]
#'   (0 = records per cell).
#' @param confident Lowest level kept in the confident-only scenario:
#'   `"medium"` (a full first name or two surnames; default) or `"full"`
#'   (names confirmed with `known` in [resolve_collectors()]).
#' @param resolution Optional [resolve_collectors()] result of the collector
#'   strings of both tables (computed when not given).
#' @param seed Seed for the identity draws and the background points.
#' @return An object of class `collector_sensitivity`: `raster` (layers
#'   `mean`, `sd` and `cv` of the scaled density over the replicates,
#'   `confident` and `difference` = confident minus mean), `summary` (the
#'   spread over the cells, the share of probability that moves, the
#'   agreement on records), `effort` (represented sampling effort of the full
#'   and the confident set), `records` (per target record: share of
#'   replicates in which it is up-weighted), `backgrounds`, `resolution` and
#'   `settings`. See [plot_collector_sensitivity()].
#' @references Balej, P., Moudry, V., Prajzlerova, D., Gabor, L., Sillero,
#'   N., Rocchini, D., Simova, P. (2025) Species-observer link and kernel
#'   density estimation of background points allow for sampling bias
#'   correction in bird species distribution models. *Ecography* 2025,
#'   e08202. \doi{10.1002/ecog.08202}
#'
#'   Arino, A.H., Alvarez Fidalgo, P., Amezcua, A., et al. (2025)
#'   Untangling attribution in biodiversity data records. *Biodiversity
#'   Information Science and Standards* 9, e183199.
#'   \doi{10.3897/biss.9.183199}
#'
#'   Groom, Q., Brauchler, C., Cubey, R., et al. (2022) The disambiguation
#'   of people names in biological collections. *Biodiversity Data Journal*
#'   10, e86089. \doi{10.3897/BDJ.10.e86089}
#'
#'   Schmidt, R.J., Saban, K.E., Struwe, L., Davis, C.C. (2025) The
#'   collector practices that shape spatial, temporal, and taxonomic bias in
#'   herbaria. *New Phytologist* 251, 830-841. \doi{10.1111/nph.70297}
#' @seealso [resolve_collectors()], [sample_background()],
#'   [bias_sensitivity()]
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 60)
#' set.seed(1)
#' who <- c("Smith, A.", "A. Smith", "Alan Smith", "Anne Smith", "Jones B.",
#'          "Smith", "B. Jones")
#' pres <- data.frame(sim$presence, recordedBy = sample(who, 60, TRUE))
#' tg <- data.frame(lon = runif(400, 14, 24), lat = runif(400, 49, 55),
#'                  recordedBy = sample(who, 400, TRUE))
#' cs <- collector_sensitivity(pres, tg, sim$env[[1]], n_rep = 5, n = 500)
#' cs
#' plot_collector_sensitivity(cs)
collector_sensitivity <- function(presences, target, raster,
                                  col = "recordedBy", n_rep = 10, n = 10000,
                                  target_bandwidth_km = 0,
                                  confident = c("medium", "full"),
                                  resolution = NULL, seed = 1) {
  confident <- match.arg(confident)
  n_rep <- max(1L, as.integer(n_rep))
  r <- as_grid(raster)[[1]]
  table_of <- function(x) {
    x <- plain_records(x)
    if (is.data.frame(x) && !inherits(x, "sf")) {
      return(as.data.frame(x, stringsAsFactors = FALSE))
    }
    rp <- read_points(x)
    xy <- lonlat_of(rp$points)
    d <- rp$data[!tolower(names(rp$data)) %in% c("lon", "lat")]
    data.frame(d, lon = xy[, 1], lat = xy[, 2], check.names = FALSE)
  }
  pr <- table_of(presences)
  tg <- table_of(target)
  for (d in list(pr, tg)) {
    if (!col %in% names(d)) {
      stop("Column not found in `presences` or `target`: ", col,
           call. = FALSE)
    }
  }
  rc <- if (is.null(resolution)) {
    resolve_collectors(c(as.character(pr[[col]]), as.character(tg[[col]])))
  } else resolution
  if (!inherits(rc, "collector_resolution")) {
    stop("`resolution` must come from resolve_collectors().", call. = FALSE)
  }
  mp <- rc$mapping
  p_str <- vapply(as.character(pr[[col]]), function(v) {
    a <- split_agents(v)
    if (length(a)) a[1] else NA_character_
  }, character(1), USE.NAMES = FALSE)
  t_str <- vapply(as.character(tg[[col]]), function(v) {
    a <- split_agents(v)
    if (length(a)) a[1] else NA_character_
  }, character(1), USE.NAMES = FALSE)
  strs <- unique(c(p_str, t_str))
  strs <- strs[!is.na(strs)]
  m <- match(strs, mp$string)
  if (any(is.na(m))) {
    stop("`resolution` lacks some collector strings: resolve the strings ",
         "of both tables together.", call. = FALSE)
  }
  info <- mp[m, , drop = FALSE]
  draw_ids <- function() {
    vapply(seq_along(strs), function(i) {
      cl <- info$cluster[i]
      if (!is.na(cl)) return(cl)
      cand <- if (is.na(info$candidates[i])) character(0) else
        strsplit(info$candidates[i], " | ", fixed = TRUE)[[1]]
      own <- paste0("[", strs[i], "]")
      opts <- switch(info$kind[i],
                     "surname only" = c(cand, own),
                     name = cand,
                     own)
      if (!length(opts)) own else if (length(opts) == 1) opts else
        sample(opts, 1)
    }, character(1))
  }
  ids <- with_seed(seed, lapply(seq_len(n_rep), function(k) draw_ids()))
  pool <- valid_cells(r)
  run <- function(id, keep_p = TRUE, keep_t = TRUE) {
    pp <- pr[keep_p, , drop = FALSE]
    tt <- tg[keep_t, , drop = FALSE]
    pp$.collector <- id[match(p_str[keep_p], strs)]
    tt$.collector <- id[match(t_str[keep_t], strs)]
    td <- target_density(r, pool, tt, target_bandwidth_km, ".collector", pp)
    dens <- td$density
    dens <- if (sum(dens) > 0) dens / sum(dens) else dens
    bg <- suppressMessages(sample_background(
      r, n = n, method = "target_group", target = tt,
      target_bandwidth_km = target_bandwidth_km,
      target_observer = ".collector", presences = pp, seed = seed))
    # weight of each target record: its collector's weight shared by the
    # collector's target records (records in one cell count once)
    up <- record_weights_pwooa(pp, tt, r)
    list(density = dens, background = bg, up = up)
  }
  reps <- lapply(ids, run)
  D <- do.call(cbind, lapply(reps, `[[`, "density"))
  mean_d <- rowMeans(D)
  sd_d <- if (n_rep > 1) apply(D, 1, stats::sd) else rep(0, nrow(D))
  cv_d <- ifelse(mean_d > 0, sd_d / mean_d, NA_real_)
  moved <- if (n_rep > 1) {
    pr_ <- utils::combn(n_rep, 2)
    mean(apply(pr_, 2, function(z) 0.5 * sum(abs(D[, z[1]] - D[, z[2]]))))
  } else 0
  U <- do.call(cbind, lapply(reps, `[[`, "up"))
  agree <- if (n_rep > 1) mean(apply(U, 1, function(z) all(z == z[1]))) else 1

  # the confident-only scenario
  lv_ok <- if (confident == "full") "full" else c("full", "medium")
  ok_str <- strs[info$level %in% lv_ok]
  keep_p <- p_str %in% ok_str
  keep_t <- t_str %in% ok_str
  conf <- if (sum(keep_p) && sum(keep_t)) {
    run(ids[[1]], keep_p, keep_t)
  } else NULL
  eff <- function(id, keep) {
    who <- id[match(t_str[keep], strs)]
    who <- who[!is.na(who)]
    tab <- table(who)
    data.frame(target_records = length(who), collectors = length(tab),
               records_per_collector = if (length(tab)) mean(tab) else NA,
               single_record_collectors = if (length(tab))
                 mean(tab == 1) else NA)
  }
  effort <- rbind(cbind(set = "all records", eff(ids[[1]],
                                                 rep(TRUE, nrow(tg)))),
                  cbind(set = paste0(confident, " or better"),
                        eff(ids[[1]], keep_t)))
  effort$share_of_records <- effort$target_records / effort$target_records[1]
  conf_d <- if (is.null(conf)) rep(NA_real_, length(pool)) else conf$density
  conf_moved <- if (is.null(conf)) NA_real_ else
    0.5 * sum(abs(conf_d - mean_d))

  mk <- function(v) {
    x <- terra::rast(r)
    vals <- rep(NA_real_, terra::ncell(r))
    vals[pool] <- v
    terra::values(x) <- vals
    x
  }
  out <- c(mk(mean_d), mk(sd_d), mk(cv_d), mk(conf_d), mk(conf_d - mean_d))
  names(out) <- c("mean", "sd", "cv", "confident", "difference")
  pos <- mean_d > 0
  summ <- list(n_rep = n_rep,
               ambiguous_strings = sum(is.na(info$cluster)),
               ambiguous_records = mean(is.na(info$cluster[match(t_str, strs)])),
               cells = sum(pos),
               median_cv = if (any(pos)) stats::median(cv_d[pos]) else NA,
               cells_cv_above = if (any(pos)) mean(cv_d[pos] > 0.25) else NA,
               moved = moved, agreement = agree,
               confident_moved = conf_moved,
               confident_cor = if (is.null(conf)) NA_real_ else
                 suppressWarnings(stats::cor(conf_d, mean_d,
                                             method = "spearman")))
  bgs <- lapply(reps, `[[`, "background")
  names(bgs) <- paste0("replicate_", seq_len(n_rep))
  if (!is.null(conf)) bgs$confident <- conf$background
  structure(list(raster = out, summary = summ, effort = effort,
                 records = data.frame(record = seq_len(nrow(tg)),
                                      collector = t_str,
                                      up_weighted = rowMeans(U)),
                 backgrounds = bgs, resolution = rc,
                 settings = list(confident = confident, n = n,
                                 target_bandwidth_km = target_bandwidth_km,
                                 seed = seed)),
            class = "collector_sensitivity")
}

# Is each target record up-weighted by PW-OOA relative to an even share?
# (internal): the collector's weight (share of presences, one per cell) is
# spread over the collector's target records
record_weights_pwooa <- function(pp, tt, r) {
  rp <- suppressMessages(read_points(pp))
  ppt <- rp$points
  if (!terra::same.crs(ppt, r)) ppt <- terra::project(ppt, r)
  pc <- terra::cellFromXY(r, terra::crds(ppt))
  from <- rp$data$.collector
  u <- !duplicated(paste(from, pc)) & !is.na(pc) & !is.na(from)
  w <- table(from[u])
  w <- w / sum(w)
  # target records without coordinates are not in the background
  rt <- suppressMessages(read_points(tt))
  who <- rt$data$.collector
  nt <- table(who)
  share <- ifelse(is.na(who) | !who %in% names(w), 0,
                  as.numeric(w[who]) / as.numeric(nt[who]))
  up <- rep(FALSE, rt$n)
  up[rt$kept] <- share > 1 / length(who)
  up
}

#' @export
print.collector_sensitivity <- function(x, digits = 2, ...) {
  s <- x$summary
  e <- x$effort
  say <- function(txt) cat(strwrap(txt, width = 76, initial = "- ",
                                   exdent = 2), sep = "\n")
  cat("Collector sensitivity of the observer-weighted background: ",
      s$n_rep, " identity assignment(s)\n\nIN SHORT\n", sep = "")
  if (s$ambiguous_strings == 0) {
    say(paste0("Every collector string resolved to one cluster: the ",
               "replicates are identical, so the background does not ",
               "depend on the identity assignment here."))
  } else {
    say(paste0(s$ambiguous_strings, " collector string(s) (",
               share_label(s$ambiguous_records), " of the target records) ",
               "could be more than one person. Across the assignments, ",
               share_label(s$moved), " of the background probability moves ",
               "between replicates; the median coefficient of variation of ",
               "a cell's density is ", round(s$median_cv, 2), " (",
               share_label(s$cells_cv_above), " of cells above 0.25)."))
    say(paste0(share_label(s$agreement), " of the target records are up- ",
               "or down-weighted alike in every replicate."))
  }
  if (nrow(e) == 2) {
    say(paste0("Keeping only ", e$set[2], " names keeps ",
               share_label(e$share_of_records[2]), " of the target records ",
               "and ", e$collectors[2], " of ", e$collectors[1],
               " collectors; records per collector ",
               round(e$records_per_collector[1], 1), " -> ",
               round(e$records_per_collector[2], 1), ", single-record ",
               "collectors ", share_label(e$single_record_collectors[1]),
               " -> ", share_label(e$single_record_collectors[2]),
               if (!is.na(s$confident_moved)) paste0("; ",
                 share_label(s$confident_moved), " of the background ",
                 "probability moves") else "",
               ". Dropping unresolved names is not neutral: ",
               if (isTRUE(e$records_per_collector[2] >
                          e$records_per_collector[1]) ||
                   isTRUE(e$single_record_collectors[2] <
                          e$single_record_collectors[1]))
                 "here it represents prolific collectors more." else
                 "it changes which collectors represent the effort."))
  }
  say(paste0("No study has compared confident-only filtering, confidence ",
             "weighting and ordinary assignment in PW-OOA or TGOB+: this is ",
             "a sensitivity analysis, not a correction of a known bias. The ",
             "unresolved share limits any correction based on collectors."))
  cat("\n")
  print(e, row.names = FALSE, digits = 3)
  cat("", strwrap(paste0(
    "Replicates: ambiguous strings assigned uniformly to one of their ",
    "candidates (a preENM default). Moves = half the summed absolute ",
    "difference of the scaled densities, averaged over pairs of replicates; ",
    "up-weighted = more than an even share of the density. The 0.25 limit ",
    "of the coefficient of variation is a preENM default, not from the ",
    "literature. Layers in x$raster, background points in x$backgrounds."),
    width = 78), sep = "\n")
  sensitivity_footer("the identity of the collectors")
  invisible(x)
}

#' Plot the collector sensitivity of a background
#'
#' `type = "spread"`: the coefficient of variation of each cell's
#' observer-weighted density over the identity assignments; `"confident"`:
#' the difference between the confident-only density and the mean over the
#' replicates (positive where the confident set records more).
#'
#' @param x A `collector_sensitivity` object.
#' @param type `"spread"` or `"confident"`.
#' @param max_cells Largest number of cells drawn.
#' @param base_size Base font size.
#' @param file Optional file(s) to save the plot to; the format follows the
#'   extension, a name without extension is saved as PNG and PDF.
#' @param width,height Size of the saved figure in pixels (PDF and SVG at
#'   300 pixels per inch).
#' @return A ggplot object.
#' @references Balej, P., Moudry, V., Prajzlerova, D., Gabor, L., Sillero,
#'   N., Rocchini, D., Simova, P. (2025) Species-observer link and kernel
#'   density estimation of background points allow for sampling bias
#'   correction in bird species distribution models. *Ecography* 2025,
#'   e08202. \doi{10.1002/ecog.08202}
#' @seealso [collector_sensitivity()]
#' @export
#' @examples
#' # see ?collector_sensitivity
plot_collector_sensitivity <- function(x, type = c("spread", "confident"),
                                       max_cells = 2e5, base_size = 11,
                                       file = NULL, width = 1950,
                                       height = 1650) {
  if (!is.null(file)) {
    return(save_call(match.call(), parent.frame(), file, width, height))
  }
  if (!inherits(x, "collector_sensitivity")) {
    stop("`x` must come from collector_sensitivity().", call. = FALSE)
  }
  type <- match.arg(type)
  r <- x$raster[[if (type == "spread") "cv" else "difference"]]
  if (terra::ncell(r) > max_cells) {
    r <- terra::spatSample(r, max_cells, method = "regular",
                           as.raster = TRUE)
  }
  # cells without a value stay in, drawn transparent, so that the grid
  # stays regular
  d <- terra::as.data.frame(r, xy = TRUE, na.rm = FALSE)
  names(d)[3] <- "v"
  crd <- if (terra::is.lonlat(r)) ggplot2::coord_quickmap() else
    ggplot2::coord_equal()
  ink <- "#3a3a38"
  muted <- "#8a8a86"
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y, fill = .data$v)) +
    ggplot2::geom_raster() + crd +
    theme_enm(base_size, ink, muted)
  if (type == "spread") {
    p + ggplot2::scale_fill_distiller(palette = "YlOrRd", direction = 1,
                                      name = "CV", na.value = "transparent") +
      ggplot2::labs(x = NULL, y = NULL,
                    title = "Spread of the background over collector identities",
                    subtitle = paste0("Coefficient of variation of each ",
                                      "cell's density over ",
                                      x$summary$n_rep, " assignments."))
  } else {
    lim <- max(abs(d$v), na.rm = TRUE)
    p + ggplot2::scale_fill_distiller(palette = "RdBu", direction = 1,
                                      limits = c(-lim, lim),
                                      name = "Difference",
                                      na.value = "transparent") +
      ggplot2::labs(x = NULL, y = NULL,
                    title = "Confident-only background against all records",
                    subtitle = paste0("Scaled density of ",
                                      x$settings$confident, "-or-better ",
                                      "names minus the mean of the ",
                                      "assignments."))
  }
}
