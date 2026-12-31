# Temporal (e.g. fossil) validation --------------------------------------------

#' Validate hindcasts against dated records (e.g. fossils)
#'
#' Tests whether models projected to past climates predict independent,
#' dated occurrences, e.g. fossil or pollen records. Records have no true
#' absences and each is matched to the climate of its own time, so instead of
#' a classical AUC each record is compared with **background cells of the
#' same time slice**:
#'
#' 1. For every record and every time slice it falls into, the score is the
#'    proportion of background cells of that slice with lower predicted
#'    suitability (ties count half). 0.5 = random, 1 = the record is more
#'    suitable than every background cell.
#' 2. A record that spans several slices (e.g. a 1000-year bin covering ten
#'    100-year climate slices) gets the mean of its slice scores, or, with
#'    `weight`, their weighted mean: the probability of each slice from the
#'    record's dating ([age_slice_weights()]), so that a record whose age is
#'    uncertain counts each plausible slice by how likely it is.
#' 3. The temporal AUC of a model is the mean over records. It equals the
#'    probability that a record is more suitable than a random background
#'    cell of its time, which is the definition of AUC.
#'
#' Optionally the score is also given per period (e.g. Holocene,
#' Lateglacial, Glacial) and for groups of periods (`combine`). Older periods
#' are usually what hindcasts are about, while the far more numerous recent
#' records dominate the overall mean. Further options: an "analog" score that
#' ignores record-slices with climate outside the calibration range (`novel`,
#' see [outside_range()]), and sensitivity, the share of records predicted
#' above a present-day threshold (`thresholds`, see [threshold_p10()]),
#' with the share of background predicted suitable (`area`) and their ratio
#' (`lift` = sensitivity / area; 1 = no better than chance, so a model cannot
#' gain sensitivity simply by predicting everything as suitable).
#'
#' **Records that cannot tell species apart (e.g. pollen types).** Pollen
#' is often identified to a type that holds several species (e.g. *Quercus
#' ilex*-type for *Q. ilex*, *Q. rotundifolia* and *Q. coccifera*). A record
#' of the type then says that at least one of its species was there, so the
#' predictions of the species models must be merged into one prediction per
#' type before they are compared with the record. Give `types` (which type
#' each taxon belongs to), the `taxon` column of `sites` and `background`
#' and the `record_type` column of `sites` (the type found at each record):
#' the predictions of the taxa of a type are merged with [combine_taxa()]
#' (`combine_taxa = "max"` or `"any"`; see there), each record is scored
#' with the merged prediction of its own type against the background of
#' that type, and the result has one row per model and type (column
#' `type`). This is how Romera-Romera et al. (2026) validated hindcasts of
#' twelve tree species against pollen types (with the maximum).
#'
#' **Uncertainty of fossil records.** Fossils carry their own uncertainty:
#' identification (a fossil taxon may not match the modern species concept),
#' position, dating, and preservation and collection bias. Palaeoclimate
#' simulations are model outputs too, and validating with records whose ages
#' or ranges were inferred with the same climate model is circular. Treat the
#' score as one line of evidence.
#'
#' @param sites Long data.frame of predictions at the records: one row per
#'   record x time slice x model (x run), with the columns named by `record`,
#'   `slice`, `model`, `pred` and optionally `run`, `period` and `novel`.
#' @param background Long data.frame of predictions at background cells: one
#'   row per cell x time slice x model (x run), with columns `slice`, `model`,
#'   `pred` (and `run`). Use the same cells in every slice and several hundred
#'   or more cells per slice.
#' @param model,run,record,slice,pred,period,novel Column names. `run` (e.g.
#'   the cross-validation model or background set) is optional: when given,
#'   scores are computed per run and then averaged per model, with an SD.
#'   `period` must be constant within a record; `novel` is logical (TRUE =
#'   non-analog climate).
#' @param thresholds Optional thresholds for sensitivity: a named numeric
#'   vector (names = models) or a data.frame with columns `model`, `run`
#'   (if used) and `threshold`, e.g. a [thresholds()] result for one rule. On
#'   0-1, as [thresholds()] writes them, or on the scale of the model.
#' @param combine Optional named list of period groups, e.g.
#'   `list(deep = c("Lateglacial", "Glacial"))`. Records of these periods are
#'   pooled (so periods with more records weigh more).
#' @param pool How the runs are combined (only with `run`). `TRUE`: the
#'   records of all runs are pooled and every metric is computed over them,
#'   so each record counts once. `FALSE`: the metric is computed per run and
#'   the run values are averaged. `NULL` (default): pooled when no record is
#'   scored by more than one run of a model, i.e. out-of-fold evaluation
#'   where each record belongs to one cross-validation fold; there, averaging
#'   fold means would give a few records of a small fold as much weight as
#'   many records of a large one. Otherwise (e.g. every record scored by
#'   every run or background set) the run values are averaged. The `_sd`
#'   columns are always the SD across runs.
#' @param n_boot Number of bootstrap resamples of the records (0 = none;
#'   1000-2000 for final results). See *Record bootstrap*.
#' @param conf Confidence level of the bootstrap intervals.
#' @param compare The metric (output column) for the paired comparison
#'   between models, e.g. `"fossil_AUC_deep"`. Default: the first `combine`
#'   group if given, otherwise `<prefix>_AUC`.
#' @param margin Smallest difference to the best model that matters (in
#'   units of `compare`, e.g. 0.02). A model is flagged `_worse` only if its
#'   gap to the best is larger than `margin` in the lower bound of the
#'   paired interval. Set it before looking at the results.
#' @param seed Optional random seed for the bootstrap.
#' @param prefix Prefix of the output columns, e.g. `"fossil"` gives
#'   `fossil_AUC`.
#' @section Record bootstrap:
#' With a few hundred records, differences between models of a few
#' hundredths may be noise. With `n_boot > 0` the records are resampled
#' with replacement, and **the same resampled records are scored for every
#' model**, so the comparison is paired: a record that is hard for one model
#' is usually hard for all, and a consistent gap shows up even when the
#' intervals of the models overlap. Records are matched between models by
#' their `record` id; each record's score is its pooled score (or its mean
#' over runs, when runs are averaged). The output gains, for every metric,
#' `_lower` and `_upper` (percentile interval), and for the `compare`
#' metric:
#' * `<compare>_diff`: the gap to the best model (best minus this model),
#'   with `_diff_lower` and `_diff_upper` (paired interval);
#' * `<compare>_p_best`: share of resamples in which the model is the best;
#' * `<compare>_p_worse`: share of resamples in which the best model is
#'   better than this one;
#' * `<compare>_worse`: `TRUE` if the gap exceeds `margin` with the
#'   confidence `conf` (`_diff_lower > margin`).
#'
#' A consistent gap is not necessarily an important one: with `margin = 0`
#' even tiny but consistent differences are flagged. Choose `margin` (the
#' difference you would consider meaningful) before looking at the results.
#' The replicates are in `attr(x, "bootstrap")`.
#'
#' @param rescale Bring the predictions of each model to the 0-1 scale, with
#'   one scale for its sites, background and slices (`TRUE`, `FALSE` or the
#'   scale as a number, e.g. 1000); `thresholds` given on the model's scale
#'   are divided by the same factor. See *Prediction scales* in
#'   [extract_predictions()].
#' @param types Optional mapping of taxa to the types the records resolve
#'   (e.g. pollen types): a named character vector (names = taxa, values =
#'   types) or a data.frame with columns `taxon` and `type`. See *Records
#'   that cannot tell species apart*.
#' @param taxon Column of `sites` and `background` naming the taxon whose
#'   model gave `pred` (with `types`).
#' @param record_type Column of `sites` naming the type found at each record
#'   (with `types`).
#' @param combine_taxa How the predictions of the taxa of a type are merged:
#'   `"max"` (default) or `"any"`; see [combine_taxa()].
#' @param weight Optional column of `sites` with the weight of each
#'   record-slice row, e.g. the probability of the slice from the dating of
#'   the record ([age_slice_weights()]); a record's score is then the
#'   weighted mean of its slice scores. `NULL` (default) weighs the slices
#'   of a record equally.
#' @return A data.frame with one row per model: `<prefix>_AUC`, per-period and
#'   combined columns `<prefix>_AUC_<period>`, `<prefix>_AUC_analog`,
#'   `<prefix>_sens`, `<prefix>_area`, `<prefix>_lift`, `<prefix>_n_records`,
#'   and with `run` the SD of each metric across runs (`_sd`) and
#'   `<prefix>_n_runs`; with `n_boot`, the bootstrap columns (see *Record
#'   bootstrap*). Per-run results are in `attr(x, "runs")`, the
#'   per-record scores in `attr(x, "records")` and whether runs were pooled
#'   in `attr(x, "pooled")`.
#' @references Nogues-Bravo, D. (2009) Predicting the past distribution of
#'   species climatic niches. *Global Ecology and Biogeography* 18, 521-531.
#'   \doi{10.1111/j.1466-8238.2009.00476.x}
#'
#'   Romera-Romera, D., Alba-Sanchez, F., Abel-Schaad, D., Svenning, J.-C.,
#'   Nieto-Lugilde, D. (2026) Accounting for co-occurrences improves
#'   projections of species dynamics from the LGM into the future.
#'   *Journal of Biogeography* 53, e70440. \doi{10.1111/jbi.70440}
#' @export
#' @examples
#' set.seed(1)
#' # 3 time slices, 500 background cells each, 40 records
#' bg <- expand.grid(cell = 1:500, slice = 1:3, model = c("good", "random"))
#' bg$pred <- runif(nrow(bg))
#' st <- expand.grid(record = 1:40, model = c("good", "random"))
#' st$slice <- sample(1:3, nrow(st), replace = TRUE)
#' st$pred <- ifelse(st$model == "good", rbeta(nrow(st), 5, 1),
#'                   runif(nrow(st)))
#' st$period <- ifelse(st$record <= 30, "Holocene", "Glacial")
#' temporal_validation(st, bg, period = "period", prefix = "fossil")
#'
#' # paired record bootstrap: is "random" really worse than "good"?
#' tv <- temporal_validation(st, bg, period = "period", prefix = "fossil",
#'                           n_boot = 200, margin = 0.02, seed = 1)
#' tv[c("model", "fossil_AUC", "fossil_AUC_lower", "fossil_AUC_upper",
#'      "fossil_AUC_diff", "fossil_AUC_p_best", "fossil_AUC_worse")]
#'
#' # pollen types: two oak species form one type, recorded at 40 records
#' types <- c("Quercus ilex" = "Quercus ilex-type",
#'            "Quercus coccifera" = "Quercus ilex-type")
#' bt <- expand.grid(cell = 1:300, slice = 1:3, model = "GLM",
#'                   taxon = names(types))
#' bt$pred <- runif(nrow(bt))
#' stx <- expand.grid(record = 1:40, model = "GLM", taxon = names(types))
#' stx$slice <- rep(sample(1:3, 40, replace = TRUE), 2)
#' stx$pred <- rbeta(nrow(stx), 3, 2)
#' stx$found <- "Quercus ilex-type"
#' temporal_validation(stx, bt, types = types, taxon = "taxon",
#'                     record_type = "found", prefix = "pollen")
temporal_validation <- function(sites, background, model = "model",
                                run = NULL, record = "record",
                                slice = "slice", pred = "pred",
                                period = NULL, novel = NULL,
                                thresholds = NULL, combine = NULL,
                                pool = NULL, n_boot = 0, conf = 0.95,
                                compare = NULL, margin = 0, seed = NULL,
                                prefix = "temporal", rescale = TRUE,
                                weight = NULL, types = NULL, taxon = NULL,
                                record_type = NULL,
                                combine_taxa = c("max", "any")) {
  if (!is.null(types)) {
    return(tv_by_type(environment()))
  }
  need_s <- c(model, run, record, slice, pred, period, novel, weight)
  need_b <- c(model, run, slice, pred)
  miss <- c(setdiff(need_s, names(sites)), setdiff(need_b, names(background)))
  if (length(miss)) {
    stop("Columns not found: ", paste(unique(miss), collapse = ", "),
         call. = FALSE)
  }
  # one scale per model (0-1, 0-100, 0-1000), for sites, background and
  # thresholds alike
  mods <- unique(c(as.character(sites[[model]]),
                   as.character(background[[model]])))
  h <- harmonise_scales(stats::setNames(lapply(mods, function(m) {
    c(sites[[pred]][as.character(sites[[model]]) == m],
      background[[pred]][as.character(background[[model]]) == m])
  }), mods), rescale)
  if (any(h$divisor != 1)) {
    sites[[pred]] <- sites[[pred]] / h$divisor[as.character(sites[[model]])]
    background[[pred]] <- background[[pred]] /
      h$divisor[as.character(background[[model]])]
    for (m in names(h$divisor)) {
      if (is.numeric(thresholds)) {
        i <- which(names(thresholds) == m)
        thresholds[i] <- scale_threshold(thresholds[i], h$divisor[m])
      } else if (is.data.frame(thresholds)) {
        i <- which(as.character(thresholds$model) == m)
        thresholds$threshold[i] <- scale_threshold(thresholds$threshold[i],
                                                   h$divisor[m])
      }
    }
  }
  run_s <- if (is.null(run)) rep("1", nrow(sites)) else as.character(sites[[run]])
  run_b <- if (is.null(run)) rep("1", nrow(background)) else
    as.character(background[[run]])
  gs <- paste(sites[[model]], run_s, sep = "\r")
  gb <- paste(background[[model]], run_b, sep = "\r")
  bg_by_group <- split(seq_len(nrow(background)), gb)
  if (!is.null(period)) {
    np <- tapply(sites[[period]], sites[[record]],
                 function(v) length(unique(v)))
    if (any(np > 1)) stop("`", period, "` must be constant within a record.",
                          call. = FALSE)
  }
  thr_lookup <- function(mod, rn) {
    if (is.null(thresholds)) return(NA_real_)
    if (is.numeric(thresholds)) {
      v <- thresholds[as.character(mod)]
      return(if (is.na(v)) NA_real_ else unname(v))
    }
    hit <- thresholds$model == mod
    if (!is.null(run) && "run" %in% names(thresholds)) {
      hit <- hit & as.character(thresholds$run) == rn
    }
    if (any(hit)) thresholds$threshold[which(hit)[1]] else NA_real_
  }
  p <- prefix
  empty_slices <- character(0)
  recs <- list()
  # metrics from a table of records (internal to this function)
  # w: optional record weights (bootstrap counts)
  wmean <- function(v, w, keep = TRUE) {
    k <- keep & !is.na(v) & w > 0
    if (!any(k)) return(NA_real_)
    sum(v[k] * w[k]) / sum(w[k])
  }
  record_metrics <- function(rt, w = rep(1, nrow(rt)), periods = NULL) {
    out <- list()
    out[[paste0(p, "_AUC")]] <- wmean(rt$score, w)
    if (!is.null(period)) {
      if (is.null(periods)) periods <- sort(unique(stats::na.omit(rt$period)))
      for (pp in periods) {
        out[[paste0(p, "_AUC_", pp)]] <- wmean(rt$score, w, rt$period %in% pp)
      }
      for (nm in names(combine)) {
        out[[paste0(p, "_AUC_", nm)]] <-
          wmean(rt$score, w, rt$period %in% combine[[nm]])
      }
    }
    if (!is.null(novel)) {
      out[[paste0(p, "_AUC_analog")]] <- wmean(rt$analog, w)
    }
    if (!is.null(thresholds)) {
      sens <- wmean(as.numeric(rt$above), w)
      area <- wmean(rt$area, w)
      out[[paste0(p, "_sens")]] <- sens
      out[[paste0(p, "_area")]] <- area
      out[[paste0(p, "_lift")]] <- sens / area
    }
    out[[paste0(p, "_n_records")]] <- sum(!is.na(rt$score) & w > 0)
    out
  }

  runs <- lapply(split(seq_len(nrow(sites)), gs), function(si) {
    g <- gs[si[1]]
    bi <- bg_by_group[[g]]
    if (is.null(bi)) {
      stop("No background predictions for model/run '",
           sub("\r", " / ", g), "'.", call. = FALSE)
    }
    bvals <- split(background[[pred]][bi], background[[slice]][bi])
    bvals <- lapply(bvals, function(v) sort(v[!is.na(v)]))
    x <- sites[[pred]][si]
    sl <- as.character(sites[[slice]][si])
    score <- rep(NA_real_, length(si))
    for (s in unique(sl)) {
      rows <- which(sl == s)
      v <- bvals[[s]]
      if (is.null(v) || !length(v)) {
        empty_slices <<- c(empty_slices, s)
        next
      }
      score[rows] <- (findInterval(x[rows], v, left.open = TRUE) +
                        findInterval(x[rows], v)) / (2 * length(v))
    }
    score[is.na(x)] <- NA
    rec <- as.character(sites[[record]][si])
    mod <- as.character(sites[[model]][si[1]])
    rn <- run_s[si[1]]
    # weight of each record-slice row (equal unless `weight` is given)
    wt <- if (is.null(weight)) rep(1, length(si)) else
      as.numeric(sites[[weight]][si])
    rec_mean <- function(v, keep = rep(TRUE, length(v))) {
      k <- keep & !is.na(v) & !is.na(wt) & wt > 0
      num <- tapply(v[k] * wt[k], rec[k], sum)
      den <- tapply(wt[k], rec[k], sum)
      out <- rep(NA_real_, length(rt$record))
      names(out) <- rt$record
      out[names(num)] <- num / den
      unname(out)
    }
    # one row per record: its score and what the metrics need
    rt <- data.frame(record = names(tapply(score, rec, length)),
                     stringsAsFactors = FALSE)
    rt$score <- rec_mean(score)
    rt$period <- if (is.null(period)) NA_character_ else
      as.vector(tapply(as.character(sites[[period]][si]), rec,
                       `[`, 1)[rt$record])
    rt$analog <- NA_real_
    if (!is.null(novel)) {
      an <- !as.logical(sites[[novel]][si])
      if (any(an)) rt$analog <- rec_mean(score, an)
    }
    rt$above <- rt$area <- NA_real_
    if (!is.null(thresholds)) {
      thr <- thr_lookup(mod, rn)
      if (!is.na(thr)) {
        rt$above <- rec_mean(x) >= thr
        # predicted area: share of background cells above the threshold in
        # each record's slices
        a_sl <- vapply(bvals, function(v) mean(v >= thr), numeric(1))
        rt$area <- rec_mean(unname(a_sl[sl]))
      }
    }
    rt[] <- lapply(rt, function(v) {
      if (is.numeric(v)) v[is.nan(v)] <- NA
      v
    })
    recs[[length(recs) + 1]] <<- cbind(model = mod, run = rn, rt,
                                       stringsAsFactors = FALSE)
    c(list(model = mod, run = rn), record_metrics(rt))
  })
  if (length(empty_slices)) {
    warning("No background cells for slice(s): ",
            paste(unique(empty_slices), collapse = ", "),
            ". Records in them were ignored.", call. = FALSE)
  }
  cols <- unique(unlist(lapply(runs, names)))
  runs <- do.call(rbind, lapply(runs, function(r) {
    r[setdiff(cols, names(r))] <- NA
    as.data.frame(r[cols], check.names = FALSE)
  }))
  rownames(runs) <- NULL
  nrec <- paste0(p, "_n_records")
  mets <- setdiff(cols, c("model", "run", nrec))
  runs[mets] <- lapply(runs[mets], function(v) {
    v[is.nan(v)] <- NA
    v
  })

  recs <- do.call(rbind, recs)
  rownames(recs) <- NULL
  if (is.null(pool)) {
    # pool when no record is scored by more than one run of a model
    # (out-of-fold evaluation: each record belongs to one fold)
    pool <- !is.null(run) &&
      !any(duplicated(recs[c("model", "record")]))
  }
  if (is.null(run)) {
    out <- runs[setdiff(names(runs), "run")]
  } else {
    out <- do.call(rbind, lapply(split(runs, factor(runs$model,
                                                    unique(runs$model))),
                                 function(r) {
      mn <- vapply(r[mets], mean, numeric(1), na.rm = TRUE)
      sdv <- vapply(r[mets], stats::sd, numeric(1), na.rm = TRUE)
      if (pool) {
        pooled <- record_metrics(recs[recs$model == r$model[1], ,
                                      drop = FALSE])
        mn[] <- vapply(names(mn), function(k) {
          if (is.null(pooled[[k]])) NA_real_ else pooled[[k]]
        }, numeric(1))
      }
      d <- data.frame(model = r$model[1], t(mn),
                      t(stats::setNames(sdv, paste0(mets, "_sd"))),
                      check.names = FALSE)
      d[[nrec]] <- if (pool) sum(r[[nrec]]) else max(r[[nrec]])
      d[[paste0(p, "_n_runs")]] <- nrow(r)
      d
    }))
    out[] <- lapply(out, function(v) {
      if (is.numeric(v)) v[is.nan(v)] <- NA
      v
    })
  }
  rownames(out) <- NULL

  boot <- NULL
  if (n_boot > 0) {
    bt <- temporal_bootstrap(out, recs, record_metrics, n_boot, conf, compare,
                             margin, seed, p, period, wmean)
    out <- bt$out
    boot <- bt$boot
  }
  attr(out, "runs") <- runs
  attr(out, "records") <- recs
  attr(out, "bootstrap") <- boot
  attr(out, "pooled") <- isTRUE(pool) && !is.null(run)
  out
}

# temporal_validation() per type of taxa (internal): rescale per model,
# merge the taxa of each type, score each type apart and stack the results
tv_by_type <- function(e) {
  a <- as.list(e)
  sites <- a$sites
  background <- a$background
  how <- match.arg(a$combine_taxa, c("max", "any"))
  if (is.null(a$taxon) || is.null(a$record_type)) {
    stop("With `types`, give the `taxon` column (of sites and background) ",
         "and the `record_type` column of sites.", call. = FALSE)
  }
  if (!is.null(a$thresholds)) {
    stop("`thresholds` are per model and taxon; with `types`, merge the ",
         "predictions with combine_taxa() first and give thresholds per ",
         "type.", call. = FALSE)
  }
  miss <- c(setdiff(c(a$taxon, a$record_type, a$model, a$pred), names(sites)),
            setdiff(c(a$taxon, a$model, a$pred), names(background)))
  if (length(miss)) {
    stop("Columns not found: ", paste(unique(miss), collapse = ", "),
         call. = FALSE)
  }
  # one scale per model before merging, as merging needs 0-1
  mods <- unique(c(as.character(sites[[a$model]]),
                   as.character(background[[a$model]])))
  h <- harmonise_scales(stats::setNames(lapply(mods, function(m) {
    c(sites[[a$pred]][as.character(sites[[a$model]]) == m],
      background[[a$pred]][as.character(background[[a$model]]) == m])
  }), mods), a$rescale)
  sites[[a$pred]] <- sites[[a$pred]] / h$divisor[as.character(sites[[a$model]])]
  background[[a$pred]] <- background[[a$pred]] /
    h$divisor[as.character(background[[a$model]])]
  by_s <- setdiff(names(sites), c(a$taxon, a$pred))
  by_b <- setdiff(names(background), c(a$taxon, a$pred))
  cs <- combine_taxa(sites, a$types, taxon = a$taxon, pred = a$pred,
                     by = by_s, method = how)
  cb <- combine_taxa(background, a$types, taxon = a$taxon, pred = a$pred,
                     by = by_b, method = how)
  cs <- cs[as.character(cs$type) == as.character(cs[[a$record_type]]), ,
           drop = FALSE]
  tps <- sort(unique(as.character(cs$type)))
  if (!length(tps)) {
    stop("No record's `", a$record_type, "` matches a type of `types`.",
         call. = FALSE)
  }
  args <- a[setdiff(names(a), c("sites", "background", "types", "taxon",
                                "record_type", "combine_taxa"))]
  if (is.numeric(args$rescale)) args$rescale <- 1        # already divided
  outs <- lapply(tps, function(tp) {
    s1 <- cs[cs$type == tp, setdiff(names(cs), "type"), drop = FALSE]
    b1 <- cb[cb$type == tp, setdiff(names(cb), "type"), drop = FALSE]
    if (!nrow(b1)) stop("No background predictions for type ", tp, ".",
                        call. = FALSE)
    o <- do.call(temporal_validation, c(list(sites = s1, background = b1),
                                        args))
    att <- attributes(o)[c("runs", "records", "bootstrap", "pooled")]
    o <- cbind(type = tp, o, stringsAsFactors = FALSE)
    for (k in c("runs", "records")) {
      if (!is.null(att[[k]])) att[[k]] <- cbind(type = tp, att[[k]],
                                                stringsAsFactors = FALSE)
    }
    list(out = o, att = att)
  })
  out <- do.call(rbind, lapply(outs, `[[`, "out"))
  rownames(out) <- NULL
  stack <- function(k) {
    z <- lapply(outs, function(o) o$att[[k]])
    if (all(vapply(z, is.null, logical(1)))) NULL else do.call(rbind, z)
  }
  attr(out, "runs") <- stack("runs")
  attr(out, "records") <- stack("records")
  attr(out, "bootstrap") <- stats::setNames(lapply(outs, function(o)
    o$att$bootstrap), tps)
  attr(out, "pooled") <- outs[[1]]$att$pooled
  attr(out, "combine_taxa") <- how
  out
}

#' Merge the predictions of taxa that records cannot tell apart
#'
#' In plain words: when a record identifies only a group of species, such
#' as a pollen type that holds several species of oak, it says that at
#' least one of them was there. The models, however, predict each species
#' separately. `combine_taxa()` merges the predictions of the species of
#' each group into one prediction per group, so that it can be compared
#' with the records, e.g. in [temporal_validation()] (argument `types`) or
#' [evaluate_models()] (with a table of values).
#'
#' The probability that at least one of the taxa of a type is present lies
#' between the largest of their probabilities and their sum (capped at 1),
#' whatever the dependence between the taxa. The two methods are:
#'
#' * `"max"` (default): the largest prediction, i.e. the lower bound, which
#'   holds whether the taxa occur together, exclude each other or are
#'   independent. Romera-Romera et al. (2026) used it to compare hindcasts
#'   of twelve tree species with pollen types.
#' * `"any"`: `1 - prod(1 - p)`, the probability that at least one is
#'   present if the taxa occurred independently of each other. It is
#'   higher than `"max"` wherever two or more taxa are likely, and too high
#'   for taxa that tend to replace each other.
#'
#' Both need probabilities on the 0-1 scale.
#'
#' **Status and limits.** `"max"` follows Romera-Romera et al. (2026);
#' `"any"` is the standard formula for independent events; offering both is
#' a preENM choice, so that the effect of the assumption can be seen. Neither
#' accounts for how the pollen of the taxa is produced or dispersed: a type
#' dominated by one abundant producer is better matched by that taxon
#' alone.
#'
#' @param x A long data.frame of predictions: one row per taxon and
#'   whatever else identifies a prediction (record or cell, time slice,
#'   model, run).
#' @param types A named character vector (names = taxa, values = types) or a
#'   data.frame with columns `taxon` and `type`. Taxa not listed are
#'   dropped, with a message.
#' @param taxon,pred Columns of `x` with the taxon and the prediction.
#' @param by Columns that identify one prediction apart from the taxon
#'   (default: all other columns).
#' @param method `"max"` or `"any"`.
#' @return A data.frame with the `by` columns, `type`, `pred` (named as the
#'   input column) and `n_taxa` (taxa merged; a type whose taxa are not all
#'   present in a group is merged from those present).
#' @references Romera-Romera, D., Alba-Sanchez, F., Abel-Schaad, D.,
#'   Svenning, J.-C., Nieto-Lugilde, D. (2026) Accounting for co-occurrences
#'   improves projections of species dynamics from the LGM into the future.
#'   *Journal of Biogeography* 53, e70440. \doi{10.1111/jbi.70440}
#' @seealso [temporal_validation()]
#' @export
#' @examples
#' x <- data.frame(record = c(1, 1, 2, 2),
#'                 taxon = c("Quercus ilex", "Quercus coccifera"),
#'                 pred = c(0.6, 0.5, 0.1, 0.2))
#' types <- c("Quercus ilex" = "Q. ilex-type", "Quercus coccifera" = "Q. ilex-type")
#' combine_taxa(x, types)                   # the larger: 0.6 and 0.2
#' combine_taxa(x, types, method = "any")   # 1 - 0.4 * 0.5 = 0.8, and 0.28
combine_taxa <- function(x, types, taxon = "taxon", pred = "pred",
                         by = NULL, method = c("max", "any")) {
  method <- match.arg(method)
  if (is.data.frame(types)) {
    if (!all(c("taxon", "type") %in% names(types))) {
      stop("`types` as a data.frame needs columns `taxon` and `type`.",
           call. = FALSE)
    }
    types <- stats::setNames(as.character(types$type),
                             as.character(types$taxon))
  }
  if (is.null(names(types)) || any(!nzchar(names(types)))) {
    stop("`types` must be named by taxon.", call. = FALSE)
  }
  miss <- setdiff(c(taxon, pred), names(x))
  if (length(miss)) stop("Columns not found: ", paste(miss, collapse = ", "),
                         call. = FALSE)
  if (is.null(by)) by <- setdiff(names(x), c(taxon, pred))
  x <- as.data.frame(x)
  tx <- as.character(x[[taxon]])
  out_of <- setdiff(unique(tx), names(types))
  if (length(out_of)) {
    message("Taxa without a type are left out: ",
            paste(out_of, collapse = ", "), ".")
  }
  x <- x[tx %in% names(types), , drop = FALSE]
  if (!nrow(x)) stop("No taxon of `x` is in `types`.", call. = FALSE)
  p <- as.numeric(x[[pred]])
  if (any(p < 0 | p > 1, na.rm = TRUE)) {
    stop("Predictions must be on the 0-1 scale (divide 0-100 or 0-1000 ",
         "predictions first).", call. = FALSE)
  }
  x$type <- unname(types[as.character(x[[taxon]])])
  key <- do.call(paste, c(lapply(c(by, "type"), function(k)
    as.character(x[[k]])), sep = "\r"))
  f <- switch(method,
              max = function(v) if (all(is.na(v))) NA_real_ else
                max(v, na.rm = TRUE),
              any = function(v) if (all(is.na(v))) NA_real_ else
                1 - prod(1 - v[!is.na(v)]))
  first <- !duplicated(key)
  out <- x[first, c(by, "type"), drop = FALSE]
  v <- tapply(p, key, f)
  n <- tapply(!is.na(p), key, sum)
  out[[pred]] <- as.numeric(v[key[first]])
  out$n_taxa <- as.integer(n[key[first]])
  rownames(out) <- NULL
  out
}

#' Assign ages to named periods
#'
#' @param age Numeric ages (e.g. calibrated years BP).
#' @param upper Named vector of the upper (oldest) age limit of each period,
#'   from youngest to oldest. The default follows the INTIMATE event
#'   stratigraphy: Holocene up to 11,700, Lateglacial up to 14,700, Glacial
#'   older.
#' @return Character vector of period names.
#' @export
#' @examples
#' age_to_period(c(500, 11700, 12000, 20000))
age_to_period <- function(age, upper = c(Holocene = 11700,
                                         Lateglacial = 14700,
                                         Glacial = Inf)) {
  if (is.null(names(upper)) || is.unsorted(upper)) {
    stop("`upper` must be a named, increasing vector of age limits.",
         call. = FALSE)
  }
  names(upper)[findInterval(age, c(-Inf, upper), left.open = TRUE)]
}

#' Past climate from present climate and a climate-model anomaly
#'
#' **In plain words.** Climate models simulate past (or future) climate at
#' a coarse resolution and with biases: a model may be 2 degrees too warm
#' everywhere. What it gets more reliably is the change between periods.
#' `anomaly_climate()` takes that change from the climate model and adds it
#' to a detailed present-day climate map (e.g. CHELSA or WorldClim), giving
#' a detailed map of the past (or future) without the model's own bias.
#'
#' The "delta" or anomaly method: the change simulated by a (coarse) climate
#' model between a past period and its own present is added to a
#' high-resolution present-day climatology (e.g. CHELSA or WorldClim). This
#' removes much of the climate model's bias. Temperature-like variables use
#' the difference (`current + past - present`); precipitation amounts use the
#' ratio (`current * (past + 1) / (present + 1)`, the +1 avoids division by
#' zero in dry cells), limited to `ratio_limits` to avoid extreme values.
#'
#' Works on matrices or data.frames of values at points (fast; no maps
#' needed) and on [terra::SpatRaster]s with layers of the same names.
#'
#' @param current Present-day high-resolution values.
#' @param past Climate model values for the past period.
#' @param present Climate model values for the present (the reference period
#'   of the same model).
#' @param ratio_vars Names of variables that use the ratio (e.g. the
#'   precipitation variables). Tip: `grep("^bio1[2-9]$", names(x),
#'   value = TRUE)` selects bioclim precipitation variables 12-19.
#' @param ratio_limits Lower and upper limits of the ratio.
#' @return An object like `current` with past values.
#' @references Maraun, D., Widmann, M. (2018) *Statistical Downscaling and
#'   Bias Correction for Climate Research*. Cambridge University Press,
#'   Cambridge. \doi{10.1017/9781107588783}
#' @export
#' @examples
#' cur  <- data.frame(bio1 = c(5, 10), bio12 = c(600, 900))
#' past <- data.frame(bio1 = c(-3, 2), bio12 = c(300, 500))
#' pres <- data.frame(bio1 = c(4, 9), bio12 = c(650, 850))
#' anomaly_climate(cur, past, pres, ratio_vars = "bio12")
anomaly_climate <- function(current, past, present, ratio_vars = NULL,
                            ratio_limits = c(0.1, 10)) {
  vars <- names(current)
  if (!identical(sort(vars), sort(names(past))) ||
      !identical(sort(vars), sort(names(present)))) {
    stop("`current`, `past` and `present` must have the same variable names.",
         call. = FALSE)
  }
  if (inherits(current, "SpatRaster")) {
    layers <- lapply(vars, function(v) {
      if (v %in% ratio_vars) {
        r <- (past[[v]] + 1) / (present[[v]] + 1)
        current[[v]] * terra::clamp(r, ratio_limits[1], ratio_limits[2],
                                    values = TRUE)
      } else {
        current[[v]] + past[[v]] - present[[v]]
      }
    })
    out <- terra::rast(layers)
    names(out) <- vars
    return(out)
  }
  out <- current
  for (v in vars) {
    out[, v] <- if (v %in% ratio_vars) {
      r <- (past[, v] + 1) / (present[, v] + 1)
      current[, v] * pmin(pmax(r, ratio_limits[1]), ratio_limits[2])
    } else {
      current[, v] + past[, v] - present[, v]
    }
  }
  out
}

#' Flag values outside the calibration range (non-analog climate)
#'
#' Models extrapolate when projected to climates absent from the calibration
#' data. This flags rows where at least one variable lies outside the range
#' found in `reference` (a simple univariate check, like the "clamping mask"
#' of Maxent and biomod2).
#'
#' @param x Matrix or data.frame of values to check.
#' @param reference Matrix or data.frame of calibration values (columns
#'   matched by name).
#' @return Logical vector, `TRUE` = outside the range of at least one
#'   variable.
#' @export
#' @examples
#' ref <- data.frame(t = c(0, 10), p = c(100, 900))
#' outside_range(data.frame(t = c(5, -2), p = c(500, 500)), ref)
outside_range <- function(x, reference) {
  vars <- intersect(colnames(x), colnames(reference))
  if (!length(vars)) stop("No common columns in `x` and `reference`.",
                          call. = FALSE)
  x <- as.matrix(x[, vars, drop = FALSE])
  rng <- apply(as.matrix(reference[, vars, drop = FALSE]), 2, range,
               na.rm = TRUE)
  rowSums(sweep(x, 2, rng[1, ], `<`) | sweep(x, 2, rng[2, ], `>`),
          na.rm = TRUE) > 0
}

# Paired bootstrap over records for temporal_validation() (internal)
temporal_bootstrap <- function(out, recs, record_metrics, n_boot, conf,
                               compare, margin, seed, p, period, wmean) {
  # one row per model and record (mean over runs when records repeat)
  key <- paste(recs$model, recs$record, sep = "\r")
  first <- !duplicated(key)
  agg <- function(v) as.vector(tapply(v, key, mean, na.rm = TRUE)[key[first]])
  rt <- recs[first, c("model", "record", "period"), drop = FALSE]
  rt$score <- agg(recs$score)
  rt$analog <- agg(recs$analog)
  rt$above <- agg(as.numeric(recs$above))
  rt$area <- agg(recs$area)
  rt[] <- lapply(rt, function(v) {
    if (is.numeric(v)) v[is.nan(v)] <- NA
    v
  })
  ids <- unique(rt$record)
  rt$id <- match(rt$record, ids)
  by_model <- split(rt, factor(rt$model, unique(out$model)))
  periods <- if (is.null(period)) NULL else
    sort(unique(stats::na.omit(rt$period)))
  mets <- setdiff(names(record_metrics(by_model[[1]], periods = periods)),
                  paste0(p, "_n_records"))
  mets <- intersect(mets, names(out))
  if (is.null(compare)) {
    cmb <- setdiff(mets, c(paste0(p, c("_AUC", "_AUC_analog", "_sens",
                                       "_area", "_lift")),
                           paste0(p, "_AUC_", periods)))
    compare <- if (length(cmb)) cmb[1] else paste0(p, "_AUC")
  }
  if (!compare %in% mets) {
    stop("`compare` must be one of: ", paste(mets, collapse = ", "),
         call. = FALSE)
  }
  higher <- !grepl("_area$", compare)
  reps <- with_seed(seed, lapply(seq_len(n_boot), function(b) {
    cnt <- tabulate(sample.int(length(ids), replace = TRUE), length(ids))
    # one row per model, one column per metric (also with a single metric)
    matrix(unlist(lapply(by_model, function(d) {
      m <- record_metrics(d, w = cnt[d$id], periods = periods)
      vapply(mets, function(k) {
        if (is.null(m[[k]])) NA_real_ else m[[k]]
      }, numeric(1))
    })), nrow = length(by_model), byrow = TRUE,
    dimnames = list(names(by_model), mets))
  }))
  boot <- do.call(rbind, lapply(seq_along(reps), function(b) {
    data.frame(replicate = b, model = names(by_model), reps[[b]],
               row.names = NULL, check.names = FALSE)
  }))
  alpha <- (1 - conf) / 2
  q <- function(v, pr) stats::quantile(v, pr, na.rm = TRUE, names = FALSE)
  for (k in mets) {
    M <- vapply(reps, function(r) r[, k], numeric(length(by_model)))
    M <- matrix(M, nrow = length(by_model))
    out[[paste0(k, "_lower")]] <- apply(M, 1, q, alpha)
    out[[paste0(k, "_upper")]] <- apply(M, 1, q, 1 - alpha)
  }
  M <- matrix(vapply(reps, function(r) r[, compare],
                     numeric(length(by_model))), nrow = length(by_model))
  est <- out[[compare]]
  best <- if (higher) which.max(est) else which.min(est)
  D <- if (higher) sweep(-M, 2, M[best, ], "+") else sweep(M, 2, M[best, ])
  win <- apply(M, 2, function(v) {
    if (all(is.na(v))) return(NA_integer_)
    if (higher) which.max(v) else which.min(v)
  })
  out[[paste0(compare, "_diff")]] <- if (higher) est[best] - est else
    est - est[best]
  out[[paste0(compare, "_diff_lower")]] <- apply(D, 1, q, alpha)
  out[[paste0(compare, "_diff_upper")]] <- apply(D, 1, q, 1 - alpha)
  out[[paste0(compare, "_p_best")]] <- vapply(seq_along(est), function(i) {
    mean(win == i, na.rm = TRUE)
  }, numeric(1))
  out[[paste0(compare, "_p_worse")]] <- rowMeans(D > 0, na.rm = TRUE)
  out[[paste0(compare, "_p_worse")]][best] <- 0
  out[[paste0(compare, "_worse")]] <-
    out[[paste0(compare, "_diff_lower")]] > margin
  out[[paste0(compare, "_worse")]][best] <- FALSE
  attr(out, "compare") <- c(metric = compare, best = out$model[best],
                            margin = margin)
  list(out = out, boot = boot)
}
