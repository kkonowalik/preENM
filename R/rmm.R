# Range model metadata (RMMS) filled from the objects of a workflow ----------

#' Fill the range model metadata standards (RMMS) from your preENM workflow
#'
#' In plain words: RMMS (Merow et al. 2019) is a dictionary of named fields
#' (such as `data$occurrence$presenceSampleSize` or
#' `dataPrep$geographic$spatialThin$rule`) that describe how a range model
#' was built, so that it can be cited, searched and repeated. Where
#' [odmap_table()] writes the ODMAP protocol, a text for a paper,
#' `rmm_table()` writes the same workflow as RMMS fields, a record for a
#' repository or a model database. It fills the fields that preENM steps
#' decide (which cleaning tests removed how many records, how the records
#' were thinned, how M was delimited, the background, the predictors, the
#' folds, the evaluation metrics, the thresholds) from the objects you
#' already have, and leaves the rest (authorship, the taxon, the algorithm
#' and its settings) for you to fill, or to give in `fields`. With
#' `object = TRUE` it returns an RMM object of the rangeModelMetadata
#' package, which that package can check and write.
#'
#' The cleaning tests of [filter_occurrences()] are sorted into the RMMS
#' cleaning fields: duplicates (`duplicateRemoval`), coordinates on
#' centroids, institutions or grid-cell centres (`centroidRemoval`),
#' records outside the range or at sea (`pointInPolygon`), small isolated
#' clusters (`geographicalOutlierRemoval`), climate outliers
#' (`environmentalOutlierRemoval`), names (`taxonomicHarmonization`) and
#' imprecise, old or excluded records (`questionablePointRemoval`).
#'
#' Every argument is optional: pass what your workflow used.
#'
#' **Status and limits.** A utility: it applies the RMMS dictionary (Merow et
#' al. 2019; the fields of rangeModelMetadata 0.1.5, without the
#' algorithm-specific and Wallace fields, which you can still give in
#' `fields`). The table is filled only from the objects given, and an
#' automatic entry is only as accurate as the object it comes from. RMMS
#' names the evaluation on data held out by cross-validation "testing" and
#' on independent data "evaluation": an `enm_cv` goes to
#' `assessment$testingDataStats`, an `enm_evaluation` to
#' `assessment$evaluationDataStats`; move it with `fields` if your
#' evaluation data were not independent.
#'
#' @inheritParams odmap_table
#' @param spatial_thinning A `distance_thinning` from [thin_distance()].
#' @param env The predictor layers ([terra::SpatRaster]): their resolution,
#'   CRS and extent (and range, where the file stores it; no values are
#'   read).
#' @param thresholds An `enm_thresholds` from [thresholds()].
#' @param threshold_rule The rule(s) of `thresholds` used for the binary
#'   maps (default: all in the table).
#' @param fields Named list of your own entries, named by RMMS field, e.g.
#'   `list("data$occurrence$taxon" = "...", "model$algorithms" = "Maxent")`.
#'   Your entry replaces the automatic one. Fields of the algorithms (e.g.
#'   `model$algorithm$maxent$featureSet`) are accepted too.
#' @param object Return an RMM object (a nested list of class `RMM`, made
#'   with the rangeModelMetadata package) instead of a table.
#' @param file Optional path of a CSV file to write the table to.
#' @return A data.frame with `field` (the RMMS path), `value` and
#'   `filled_by` (`"preENM"`, `"user"` or empty), one row per field, invisibly
#'   if written to a file; or, with `object = TRUE`, an RMM object with the
#'   filled fields (numbers as numbers).
#' @references Merow, C., Maitner, B.S., Owens, H.L., Kass, J.M., Enquist,
#'   B.J., Jetz, W., Guralnick, R. (2019) Species' range model metadata
#'   standards: RMMS. *Global Ecology and Biogeography* 28, 1912-1924.
#'   \doi{10.1111/geb.12993}
#'
#'   Zurell, D. et al. (2020) A standard protocol for reporting species
#'   distribution models. *Ecography* 43, 1261-1277.
#'   \doi{10.1111/ecog.04960}
#' @seealso [odmap_table()]
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1, n_presence = 150)
#' th <- thin_distance(sim$presence, dist_km = 10, n_rep = 3)
#' bg <- sample_background(sim$env, 500, seed = 1)
#' ev <- evaluate_models(sim$models, sim$presence, sim$absence)
#' rm <- rmm_table(spatial_thinning = th, records = sim$presence,
#'                 background = bg, env = sim$env, evaluation = ev,
#'                 fields = list("data$occurrence$taxon" = "a simulated species"))
#' rm[rm$filled_by != "", ]
rmm_table <- function(filter = NULL, uncertainty = NULL, m = NULL,
                      spatial_thinning = NULL, thinning = NULL,
                      records = NULL, background = NULL, env = NULL,
                      variables = NULL, predictors = NULL, truncation = NULL,
                      block_size = NULL, folds = NULL, evaluation = NULL,
                      selection = NULL, null_test = NULL, thresholds = NULL,
                      threshold_rule = NULL, fields = list(), object = FALSE,
                      file = NULL) {
  rm <- rmm_fields()
  rm$value <- ""
  rm$filled_by <- ""
  set <- function(field, value, append = TRUE) {
    i <- which(rm$field == field)
    if (length(i) != 1) stop("Internal: unknown RMMS field ", field,
                             call. = FALSE)
    txt <- paste(as.character(value), collapse = ", ")
    rm$value[i] <<- if (append && rm$value[i] != "") {
      paste(rm$value[i], txt, sep = "; ")
    } else txt
    rm$filled_by[i] <<- "preENM"
  }
  kv <- function(x) paste(names(x), unlist(x), sep = " = ", collapse = ", ")

  set("code$software$platform", R.version.string)
  set("code$software$packages", paste0("preENM ",
                                       utils::packageVersion("preENM")))

  if (!is.null(filter)) {
    check_filter(filter)
    d <- filter$data
    lg <- filter$log
    set("data$occurrence$presenceSampleSize", sum(is.na(d$reason)))
    cat_of <- rmm_cleaning_field(lg$test)
    run <- lg$status == "run" & !is.na(lg$removed)
    for (f in unique(cat_of[run])) {
      k <- run & cat_of == f
      set(f, paste0("Removed by preENM::filter_occurrences: ",
                    paste0(lg$test[k], " (", lg$removed[k], ")",
                           collapse = ", ")))
    }
    sk <- lg$status == "skipped"
    if (any(sk)) {
      set("dataPrep$dataPrepNotes", paste0(
        "Cleaning tests skipped: ", paste0(lg$test[sk], " [", lg$note[sk],
                                           "]", collapse = ", ")))
    }
  }
  if (!is.null(uncertainty)) {
    if (!"unc_ok" %in% names(uncertainty)) {
      stop("`uncertainty` must come from uncertainty_environment().",
           call. = FALSE)
    }
    set("data$occurrence$spatialAccuracy", paste0(
      "Coordinate uncertainty judged against the range of each predictor ",
      "within the uncertainty radius (preENM::uncertainty_environment): ",
      sum(uncertainty$unc_ok, na.rm = TRUE), " records usable, ",
      sum(!uncertainty$unc_ok, na.rm = TRUE), " too uncertain, ",
      sum(is.na(uncertainty$unc_ok)), " undecided"))
  }
  if (!is.null(m)) {
    if (!inherits(m, "m_area")) stop("`m` must come from delimit_m().",
                                     call. = FALSE)
    st <- m$settings
    area <- m$report$area_km2[m$report$part == "M"]
    set("data$environment$extentRule", paste0(
      "Accessible area (M) delimited with preENM::delimit_m, method ",
      st$method, if (!is.null(st$L)) paste0(", linking distance ",
                                            signif(st$L, 4), " km"),
      if (!is.null(st$buffer_km)) paste0(", buffer ", st$buffer_km, " km"),
      "; area ", format(round(area), big.mark = ","), " km2"))
    bb <- sf::st_bbox(sf::st_transform(sf::st_sfc(m$m), 4326))
    set("data$environment$extentSet",
        signif(unname(bb[c("xmin", "xmax", "ymin", "ymax")]), 7),
        append = FALSE)
  }
  if (!is.null(spatial_thinning)) {
    if (!inherits(spatial_thinning, "distance_thinning")) {
      stop("`spatial_thinning` must come from thin_distance().",
           call. = FALSE)
    }
    st <- spatial_thinning$settings
    set("dataPrep$geographic$spatialThin$rule", paste0(
      "Minimum distance ", st$dist_km, " km between records (preENM::",
      "thin_distance, most crowded record removed first; best of ",
      st$n_rep, " runs): ", sum(spatial_thinning$data$kept), " of ",
      st$n_records, " kept"))
  }
  if (!is.null(thinning)) {
    if (!inherits(thinning, "env_thinning")) {
      stop("`thinning` must come from thin_environment().", call. = FALSE)
    }
    st <- thinning$settings
    set("dataPrep$environmental$environmentalThin$rule", paste0(
      "Records thinned in environmental space (preENM::thin_environment): ",
      sum(thinning$data$kept), " of ", st$n_input, " kept; ",
      if (st$axes == "pca") paste0("PC1-PC", st$n_axes) else
        "standardised layers", " of ", paste(st$vars, collapse = ", "),
      "; at most ", st$max_per_bin, " per bin; extremes of every layer kept"))
  }
  if (!is.null(records)) {
    set("data$occurrence$presenceSampleSize", NROW(records), append = FALSE)
  }
  if (!is.null(background)) {
    info <- attr(background, "background")
    sets <- if ("set" %in% names(background)) length(unique(background$set))
            else 1
    set("data$occurrence$backgroundSampleSizeSet", NROW(background) / sets)
    set("data$occurrence$backgroundSampleSizeRule", paste0(
      "preENM::sample_background, method ",
      if (is.null(info$method)) "unknown" else info$method,
      if (sets > 1) paste0(", ", sets, " sets"),
      if (!is.null(info$effort)) paste0(", recording effort with ",
                                        kv(as.list(info$effort)))))
    if (!is.null(info$effort)) {
      set("model$samplingBias$notes", paste0(
        "Background points drawn in proportion to recording effort"))
    }
  }
  if (!is.null(env)) {
    env <- as_grid(env)
    set("data$environment$resolution", signif(terra::res(env), 7),
        append = FALSE)
    set("data$environment$projection", terra::crs(env, proj = TRUE),
        append = FALSE)
    if (is.null(m)) {
      set("data$environment$extentSet", signif(as.vector(terra::ext(env)), 7),
          append = FALSE)
    }
    if (all(terra::hasMinMax(env))) {
      mm <- terra::minmax(env, compute = FALSE)
      set("data$environment$minVal", signif(mm[1, ], 6), append = FALSE)
      set("data$environment$maxVal", signif(mm[2, ], 6), append = FALSE)
    }
    if (is.null(predictors)) predictors <- names(env)
  }
  if (!is.null(predictors)) {
    set("data$environment$variableNames", predictor_names(predictors),
        append = FALSE)
  }
  if (!is.null(variables)) {
    if (!inherits(variables, "var_selection")) {
      stop("`variables` must come from select_variables().", call. = FALSE)
    }
    st <- variables$settings
    set("dataPrep$environmental$notes", paste0(
      "Predictors pre-selected with preENM::select_variables: all subsets ",
      "of ", paste(range(st$sizes), collapse = " to "), " of ",
      nrow(variables$variables), " candidates with |Spearman r| < ",
      st$thr_r, " and VIF <= ", st$thr_vif, " in every dataset, ranked on ",
      kv(as.list(st$criteria))))
  }
  if (!is.null(truncation)) {
    if (!inherits(truncation, "niche_truncation")) {
      stop("`truncation` must come from niche_truncation().", call. = FALSE)
    }
    p <- truncation$projections
    if (!is.null(p)) {
      worst <- tapply(pmax(p$below_m, p$above_m), p$projection, max)
      set("prediction$transfer$extrapolation", paste0(
        "Largest share of cells outside the calibration range of any ",
        "predictor (preENM::niche_truncation): ",
        paste0(names(worst), " ", round(100 * worst, 1), "%",
               collapse = ", ")))
    }
  }
  if (!is.null(block_size)) {
    if (!inherits(block_size, "block_size")) {
      stop("`block_size` must come from suggest_block_size().", call. = FALSE)
    }
    set("model$partition$notes", paste0(
      "Range of spatial autocorrelation of the predictors ",
      "(preENM::suggest_block_size): ", block_size$block_size_km, " km"))
  }
  if (!is.null(folds)) {
    set("model$partition$numberFolds", length(unique(folds)),
        append = FALSE)
    set("model$partition$partitionSet", "spatial blocks", append = FALSE)
    set("model$partition$partitionRule", paste0(
      "preENM::spatial_folds", if (!is.null(attr(folds, "block_size_km")))
        paste0(", blocks of ", attr(folds, "block_size_km"), " km"),
      ", blocks assigned to folds so that presences and absences are ",
      "balanced"), append = FALSE)
  }
  if (!is.null(evaluation)) {
    cv <- inherits(evaluation, "enm_cv")
    grp <- if (cv) "assessment$testingDataStats" else
      "assessment$evaluationDataStats"
    map <- c(AUC = "AUC", TSS = "trueSkillStatistic", Boyce = "boyce")
    mets <- intersect(names(default_directions), names(evaluation))
    for (k in intersect(names(map), mets)) {
      f <- paste0(grp, "$", map[[k]])
      if (f %in% rm$field) set(f, signif(evaluation[[k]], 4), append = FALSE)
    }
    set(paste0(grp, "$metrics"), mets, append = FALSE)
    nf <- paste0(grp, "$notes")
    set(if (nf %in% rm$field) nf else "assessment$notes", paste0(
      "Models (in this order): ", paste(evaluation$model, collapse = ", "),
      if (cv) "; means over folds", " (preENM::",
      if (cv) "evaluate_cv" else "evaluate_models", ")"))
  }
  if (!is.null(selection)) {
    if (!inherits(selection, "enm_selection")) {
      stop("`selection` must come from select_models().", call. = FALSE)
    }
    set("model$selectionRules", paste0(
      "Rule: ", attr(selection, "rule"), "; Pareto front on ",
      kv(as.list(attr(selection, "criteria"))), "; selected: ",
      paste(selection$model[selection$selected], collapse = ", "),
      " (preENM::select_models)"))
  }
  if (!is.null(null_test)) {
    if (!all(c("model", "metric", "p_value") %in% names(null_test))) {
      stop("`null_test` must come from null_model_test().", call. = FALSE)
    }
    set("assessment$notes", paste0(
      "Significance against random locations (", attr(null_test, "n_null"),
      " replicates, preENM::null_model_test): ",
      paste0(null_test$model, " ", null_test$metric, " p = ",
             signif(null_test$p_value, 2), collapse = ", ")))
  }
  if (!is.null(thresholds)) {
    if (!inherits(thresholds, "enm_thresholds")) {
      stop("`thresholds` must come from thresholds().", call. = FALSE)
    }
    t <- thresholds
    if (!is.null(threshold_rule)) t <- t[t$rule %in% threshold_rule, ]
    if (!nrow(t)) stop("No threshold with the rule(s) given.", call. = FALSE)
    set("prediction$binary$thresholdSet", signif(t$threshold, 4),
        append = FALSE)
    set("prediction$binary$thresholdRule", paste0(
      if ("model" %in% names(t)) paste0(t$model, ": "), t$rule,
      collapse = ", "), append = FALSE)
  }

  # the user's entries replace the automatic ones
  for (nm in names(fields)) {
    i <- which(rm$field == nm)
    if (!length(i)) {
      if (!grepl("^model\\$algorithm\\$[A-Za-z]+\\$[A-Za-z]+$", nm)) {
        stop("Unknown RMMS field: ", nm, " (write the full path, e.g. ",
             "\"data$occurrence$taxon\").", call. = FALSE)
      }
      rm <- rbind(rm, data.frame(field = nm, numeric = FALSE, value = "",
                                 filled_by = ""))
      i <- nrow(rm)
    }
    rm$value[i] <- paste(as.character(fields[[nm]]), collapse = ", ")
    rm$filled_by[i] <- "user"
  }
  if (object) return(rmm_object(rm))
  rm$numeric <- NULL
  if (!is.null(file)) {
    utils::write.csv(rm, file, row.names = FALSE)
    return(invisible(rm))
  }
  rm
}

# The RMMS cleaning field of each filter test (internal)
rmm_cleaning_field <- function(test) {
  g <- "dataPrep$geographic$"
  b <- "dataPrep$biological$"
  e <- "dataPrep$environmental$"
  f <- c(duplicate = paste0(b, "duplicateRemoval$rule"),
         coordinatecleaner = paste0(g, "centroidRemoval$rule"),
         grid_cell_centre = paste0(g, "centroidRemoval$rule"),
         locality_is_country = paste0(g, "centroidRemoval$rule"),
         outside_range = paste0(g, "pointInPolygon$rule"),
         at_sea = paste0(g, "pointInPolygon$rule"),
         country_mismatch = paste0(g, "pointInPolygon$rule"),
         small_isolated_cluster = paste0(g, "geographicalOutlierRemoval$rule"),
         isolated_climate_outlier = paste0(e, "environmentalOutlierRemoval$rule"),
         climate_limit = paste0(e, "environmentalOutlierRemoval$rule"),
         climate_soft_limit = paste0(e, "environmentalOutlierRemoval$rule"),
         no_climate_data = paste0(e, "environmentalOutlierRemoval$rule"),
         name_unmatched = paste0(b, "taxonomicHarmonization$rule"),
         name_synonym_conflict = paste0(b, "taxonomicHarmonization$rule"),
         rank_conflict = paste0(b, "taxonomicHarmonization$rule"))
  out <- unname(f[test])
  out[is.na(out)] <- paste0(b, "questionablePointRemoval$rule")
  out
}

# An RMM object of the rangeModelMetadata package from the filled table
# (internal)
rmm_object <- function(rm) {
  if (!requireNamespace("rangeModelMetadata", quietly = TRUE)) {
    stop("Install rangeModelMetadata: ",
         "install.packages(\"rangeModelMetadata\")", call. = FALSE)
  }
  out <- rangeModelMetadata::rmmTemplate(family = "base")
  for (i in which(rm$filled_by != "")) {
    path <- strsplit(rm$field[i], "$", fixed = TRUE)[[1]]
    v <- rm$value[i]
    if (rm$numeric[i]) {
      n <- suppressWarnings(as.numeric(strsplit(v, ",\\s*")[[1]]))
      if (!anyNA(n)) v <- n
    }
    out <- set_in(out, path, v)
  }
  out
}

# A value at a path of a nested list, making the levels that the template
# lacks (internal)
set_in <- function(x, path, v) {
  if (length(path) > 1) {
    sub <- x[[path[1]]]
    v <- set_in(if (is.list(sub)) sub else list(), path[-1], v)
  }
  x[[path[1]]] <- v
  x
}

# The fields of the RMMS dictionary (rangeModelMetadata 0.1.5) without the
# algorithm-specific and Wallace fields (internal)
rmm_fields <- function() {
  p <- c(
    "authorship$rmmName", "authorship$names", "authorship$license",
    "authorship$contact", "authorship$relatedReferences",
    "authorship$authorNotes", "authorship$miscNotes", "authorship$doi",
    "studyObjective$purpose", "studyObjective$rangeType",
    "studyObjective$invasion", "studyObjective$transfer",
    "studyObjective$assumptions", "studyObjective$hypotheses",
    "studyObjective$workflow", "data$occurrence$samplingDesign",
    "data$occurrence$taxon", "data$occurrence$dataType",
    "data$occurrence$occurrenceType", "data$occurrence$yearMin",
    "data$occurrence$yearMax", "data$occurrence$sources",
    "data$occurrence$presenceSampleSize", "data$occurrence$absenceSampleSize",
    "data$occurrence$backgroundSampleSizeSet",
    "data$occurrence$backgroundSampleSizeRule",
    "data$occurrence$spatialAccuracy", "data$environment$variableNames",
    "data$environment$minVal", "data$environment$maxVal",
    "data$environment$yearMin", "data$environment$yearMax",
    "data$environment$extentSet", "data$environment$extentRule",
    "data$environment$resolution", "data$environment$projection",
    "data$environment$sources", "data$environment$notes",
    "data$observation$variableNames", "data$observation$minVal",
    "data$observation$maxVal", "data$transfer$environment1$minVal",
    "data$transfer$environment1$maxVal", "data$transfer$environment1$yearMin",
    "data$transfer$environment1$yearMax",
    "data$transfer$environment1$sources",
    "data$transfer$environment1$extentSet",
    "data$transfer$environment1$extentRule",
    "data$transfer$environment1$resolution",
    "data$transfer$environment1$notes", "data$dataNotes",
    "dataPrep$geographic$geographicStandardization$rule",
    "dataPrep$geographic$geographicStandardization$notes",
    "dataPrep$geographic$geographicalOutlierRemoval$rule",
    "dataPrep$geographic$geographicalOutlierRemoval$notes",
    "dataPrep$geographic$centroidRemoval$rule",
    "dataPrep$geographic$centroidRemoval$notes",
    "dataPrep$geographic$pointInPolygon$rule",
    "dataPrep$geographic$pointInPolygon$notes",
    "dataPrep$geographic$altitudeRemoval$rule",
    "dataPrep$geographic$spatialThin$rule",
    "dataPrep$geographic$spatialThin$notes",
    "dataPrep$biological$duplicateRemoval$rule",
    "dataPrep$biological$duplicateRemoval$notes",
    "dataPrep$biological$questionablePointRemoval$rule",
    "dataPrep$biological$questionablePointRemoval$notes",
    "dataPrep$biological$taxonomicHarmonization$rule",
    "dataPrep$biological$taxonomicHarmonization$notes",
    "dataPrep$biological$cultivatedRemoval$rule",
    "dataPrep$biological$cultivatedRemoval$notes",
    "dataPrep$biological$nonNativeRemoval$rule",
    "dataPrep$biological$nonNativeRemoval$notes",
    "dataPrep$environmental$environmentalOutlierRemoval$rule",
    "dataPrep$environmental$environmentalOutlierRemoval$notes",
    "dataPrep$environmental$environmentalThin$rule",
    "dataPrep$environmental$environmentalThin$notes",
    "dataPrep$environmental$notes", "dataPrep$dataPrepNotes",
    "model$algorithms", "model$algorithmCitation", "model$speciesCount",
    "model$covariateScaling", "model$occurrenceTreatedAs",
    "model$selectionRules", "model$finalModelSettings", "model$notes",
    "model$partition$occurrenceSubsampling", "model$partition$numberFolds",
    "model$partition$partitionSet", "model$partition$partitionRule",
    "model$partition$notes", "model$resampling$resamplingRule",
    "model$resampling$notes", "model$samplingBias$notes",
    "model$ensemble$algorithms", "model$ensemble$weighting",
    "model$ensemble$notes", "model$references",
    "model$justification$modelComplexity", "prediction$continuous$units",
    "prediction$continuous$minVal", "prediction$continuous$maxVal",
    "prediction$binary$thresholdSet", "prediction$binary$thresholdRule",
    "prediction$notes", "prediction$extrapolation",
    "prediction$transfer$environment1$units",
    "prediction$transfer$environment1$minVal",
    "prediction$transfer$environment1$maxVal",
    "prediction$transfer$environment1$thresholdSet",
    "prediction$transfer$environment1$thresholdRule",
    "prediction$transfer$environment1$extrapolation",
    "prediction$transfer$environment1$notes", "prediction$transfer$notes",
    "prediction$transfer$extrapolation", "prediction$uncertainty$units",
    "prediction$uncertainty$minVal", "prediction$uncertainty$maxVal",
    "prediction$uncertainty$algorithmic", "prediction$uncertainty$parameter",
    "prediction$uncertainty$scenario", "prediction$uncertainty$inputData",
    "prediction$uncertainty$extrapolation", "prediction$uncertainty$notes",
    "assessment$trainingDataStats$AUC",
    "assessment$trainingDataStats$pearsonCor",
    "assessment$trainingDataStats$cohensKappa",
    "assessment$trainingDataStats$trueSkillStatistic",
    "assessment$trainingDataStats$truePositiveRate",
    "assessment$trainingDataStats$trueNegativeRate",
    "assessment$trainingDataStats$falsePositiveRate",
    "assessment$trainingDataStats$falseNegativeRate",
    "assessment$trainingDataStats$boyce", "assessment$trainingDataStats$pAUC",
    "assessment$trainingDataStats$pAUCLoThreshold",
    "assessment$trainingDataStats$pAUCHiThreshold",
    "assessment$trainingDataStats$AIC", "assessment$trainingDataStats$BIC",
    "assessment$trainingDataStats$DIC", "assessment$testingDataStats$AUC",
    "assessment$testingDataStats$AUCDiff",
    "assessment$testingDataStats$pearsonCor",
    "assessment$testingDataStats$cohensKappa",
    "assessment$testingDataStats$trueSkillStatistic",
    "assessment$testingDataStats$truePositiveRate",
    "assessment$testingDataStats$trueNegativeRate",
    "assessment$testingDataStats$falsePositiveRate",
    "assessment$testingDataStats$falseNegativeRate",
    "assessment$testingDataStats$boyce",
    "assessment$testingDataStats$omissionRate",
    "assessment$testingDataStats$notes", "assessment$evaluationDataStats$AUC",
    "assessment$evaluationDataStats$pearsonCor",
    "assessment$evaluationDataStats$cohensKappa",
    "assessment$evaluationDataStats$trueSkillStatistic",
    "assessment$evaluationDataStats$truePositiveRate",
    "assessment$evaluationDataStats$trueNegativeRate",
    "assessment$evaluationDataStats$falsePositiveRate",
    "assessment$evaluationDataStats$falseNegativeRate",
    "assessment$evaluationDataStats$boyce",
    "assessment$trainingDataStats$metrics",
    "assessment$testingDataStats$metrics",
    "assessment$evaluationDataStats$metrics", "assessment$expertJudgement",
    "assessment$responseCurves", "assessment$references", "assessment$notes",
    "code$software$platform", "code$software$packages", "code$demoCodeLink",
    "code$vignetteCodeLink", "code$fullCodeLink", "code$demoDataLink",
    "code$vignetteDataLink", "code$fullDataLink", "code$codeNotes")
  numeric <- c(
    "data$occurrence$yearMin", "data$occurrence$yearMax",
    "data$occurrence$presenceSampleSize", "data$occurrence$absenceSampleSize",
    "data$occurrence$backgroundSampleSizeSet", "data$environment$minVal",
    "data$environment$maxVal", "data$environment$yearMin",
    "data$environment$yearMax", "data$environment$extentSet",
    "data$environment$resolution", "data$observation$minVal",
    "data$observation$maxVal", "data$transfer$environment1$minVal",
    "data$transfer$environment1$maxVal", "data$transfer$environment1$yearMin",
    "data$transfer$environment1$yearMax",
    "data$transfer$environment1$extentSet",
    "data$transfer$environment1$notes", "model$speciesCount",
    "model$partition$numberFolds", "prediction$continuous$minVal",
    "prediction$continuous$maxVal", "prediction$binary$thresholdSet",
    "prediction$binary$thresholdRule",
    "prediction$transfer$environment1$minVal",
    "prediction$transfer$environment1$maxVal",
    "prediction$transfer$environment1$thresholdSet",
    "prediction$transfer$environment1$thresholdRule",
    "prediction$uncertainty$minVal", "prediction$uncertainty$maxVal",
    "assessment$trainingDataStats$AUC",
    "assessment$trainingDataStats$pearsonCor",
    "assessment$trainingDataStats$cohensKappa",
    "assessment$trainingDataStats$trueSkillStatistic",
    "assessment$trainingDataStats$truePositiveRate",
    "assessment$trainingDataStats$trueNegativeRate",
    "assessment$trainingDataStats$falsePositiveRate",
    "assessment$trainingDataStats$falseNegativeRate",
    "assessment$trainingDataStats$boyce", "assessment$trainingDataStats$pAUC",
    "assessment$trainingDataStats$pAUCLoThreshold",
    "assessment$trainingDataStats$pAUCHiThreshold",
    "assessment$trainingDataStats$AIC", "assessment$trainingDataStats$BIC",
    "assessment$trainingDataStats$DIC", "assessment$testingDataStats$AUC",
    "assessment$testingDataStats$AUCDiff",
    "assessment$testingDataStats$pearsonCor",
    "assessment$testingDataStats$cohensKappa",
    "assessment$testingDataStats$trueSkillStatistic",
    "assessment$testingDataStats$truePositiveRate",
    "assessment$testingDataStats$trueNegativeRate",
    "assessment$testingDataStats$falsePositiveRate",
    "assessment$testingDataStats$falseNegativeRate",
    "assessment$testingDataStats$boyce",
    "assessment$testingDataStats$omissionRate",
    "assessment$evaluationDataStats$AUC",
    "assessment$evaluationDataStats$pearsonCor",
    "assessment$evaluationDataStats$cohensKappa",
    "assessment$evaluationDataStats$trueSkillStatistic",
    "assessment$evaluationDataStats$truePositiveRate",
    "assessment$evaluationDataStats$trueNegativeRate",
    "assessment$evaluationDataStats$falsePositiveRate",
    "assessment$evaluationDataStats$falseNegativeRate",
    "assessment$evaluationDataStats$boyce")
  data.frame(field = p, numeric = p %in% numeric, stringsAsFactors = FALSE)
}
