# The sensitivity analyses of preENM, as one family

#' How much does the result depend on the analyst's choices?
#'
#' Many steps of niche modelling rest on a choice that the data do not
#' settle: which records to keep, where M ends, which climate product,
#' grain, background, folds, ensemble or threshold to use. preENM answers
#' the same question for each of them: run the step under the reasonable
#' alternatives and report how much the result changes, and whether the
#' conclusion stays the same. These functions form one family; their
#' printouts end by naming the choice they test. Report them with the
#' result, so that a reader can see which choices mattered and which did
#' not.
#'
#' | Choice | Function | README |
#' |---|---|---|
#' | filter thresholds for the records | [filter_sensitivity()] | 1 |
#' | how M is delimited | [m_scenarios()] | 2 |
#' | records, grain and search range behind the linking distance L | [linking_stability()] | 2 |
#' | the climate data product | [climate_source_compare()] | 4.3 |
#' | where imprecise records really lie | [jitter_uncertainty()], [coordinate_spread()] | 5, 25.1 |
#' | which records survive thinning | [thin_distance()], `thin_environment(n_rep = )` | 7 |
#' | the number of background points | [background_sufficiency()] | 8 |
#' | the thinning and background design | [bias_sensitivity()] | 9 |
#' | the grain of the rasters | [grain_sensitivity()] | 13 |
#' | algorithm, run and region behind variable importance | [importance_stability()] | 18.4 |
#' | the cross-validation design | [cv_sensitivity()] | 19.2 |
#' | how the ensemble is built | [ensemble_scenarios()] | 21 |
#' | the threshold rule | [thresholds()], [range_metrics()] | 22, 23 |
#' | data versus study design in a projected change | [transfer_bias_test()] | 24 |
#' | data, algorithm, climate model and scenario in projections | [partition_uncertainty()] | 25 |
#' | background and environmental space of a niche comparison | [overlap_scenarios()] | 27 |
#'
#' The calibration area alone explained half of the variance of model
#' accuracy in the simulations of Luna et al. (2024), and no thinning
#' distance was best in general (Lamboley & Fourcade 2024): such choices
#' are part of the result, not technical details.
#'
#' @name sensitivity_analyses
#' @aliases sensitivity
#' @references Luna, S., Pena-Peniche, A., Mendoza-Alfaro, R. (2024)
#'   Species distribution model accuracy is strongly influenced by the
#'   choice of calibration area. *Biodiversity Informatics* 18, 43-55.
#'   \doi{10.17161/bi.v18i.22655}
#'
#'   Lamboley, Q., Fourcade, Y. (2024) No optimal spatial filtering distance
#'   for mitigating sampling bias in ecological niche models. *Journal of
#'   Biogeography* 51, 1783-1794. \doi{10.1111/jbi.14854}
NULL

# Closing line of the printouts of the sensitivity family (internal)
sensitivity_footer <- function(choice) {
  cat("", strwrap(paste0("A preENM sensitivity analysis: how much the ",
                         "result depends on ", choice, ". The others are ",
                         "listed in ?sensitivity_analyses."), width = 76),
      sep = "\n")
}
