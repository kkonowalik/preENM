# Input validation (review item R66)
#
# Calls the main functions with typical wrong inputs and records whether
# they stop early with a message that says what to correct ("clear") or
# with an error from deep inside the code ("cryptic").
#
# Run from the package root: Rscript validation/validate_inputs.R

suppressMessages(devtools::load_all(quiet = TRUE))
sim <- simulate_enm_data(seed = 1, n_presence = 60)
env <- sim$env
pres <- sim$presence
empty <- pres[0, ]
nocoord <- data.frame(a = 1:5, b = 1:5)
one <- pres[1, ]
nocrs <- env
terra::crs(nocrs) <- ""
allna <- env
terra::values(allna) <- NA
other_grid <- terra::aggregate(env, 2)
cases <- list(
  delimit_m = list(empty = quote(delimit_m(empty)),
                   no_coordinates = quote(delimit_m(nocoord)),
                   one_record = quote(delimit_m(one))),
  thin_by_cell = list(empty = quote(thin_by_cell(empty, env)),
                      no_coordinates = quote(thin_by_cell(nocoord, env)),
                      raster_without_crs = quote(thin_by_cell(pres, nocrs))),
  thin_environment = list(empty = quote(thin_environment(empty, env,
                                                         verbose = FALSE)),
                          all_na = quote(thin_environment(pres, allna,
                                                          verbose = FALSE))),
  niche_truncation = list(empty = quote(niche_truncation(empty, env)),
                          all_na = quote(niche_truncation(pres, allna))),
  sample_background = list(all_na = quote(sample_background(allna, 10))),
  evaluate_models = list(
    empty = quote(evaluate_models(sim$models, empty, sim$absence)),
    one_presence = quote(evaluate_models(sim$models, one, sim$absence))),
  check_sample_size = list(empty = quote(check_sample_size(empty, env))),
  sampling_aggregation = list(empty = quote(sampling_aggregation(empty, env)),
                              all_na = quote(sampling_aggregation(pres,
                                                                  allna))),
  target_group_check = list(empty = quote(target_group_check(empty, pres))),
  suggest_block_size = list(all_na = quote(suggest_block_size(allna))),
  extrapolation_risk = list(other_grid = quote(
    extrapolation_risk(env, other_grid[[1]]))),
  climate_indices = list(wrong_layers = quote(
    climate_indices(env, env, env)))
)
cryptic <- "subscript|argument of length 0|non-numeric|missing value where|object '|undefined columns|replacement has|arguments imply|cannot open|invalid 'type'|incorrect number of dimensions|NAs produced|$ operator"
rows <- do.call(rbind, lapply(names(cases), function(f) {
  do.call(rbind, lapply(names(cases[[f]]), function(k) {
    msg <- tryCatch({
      suppressWarnings(suppressMessages(eval(cases[[f]][[k]])))
      "(no error)"
    }, error = function(e) conditionMessage(e))
    data.frame(fun = f, input = k,
               verdict = if (msg == "(no error)") "ran" else
                 if (grepl(cryptic, msg)) "cryptic" else "clear",
               message = substr(gsub("\\s+", " ", msg), 1, 110))
  }))
}))
out <- c("# Validation: input checks (R66)", "",
         paste0("Run ", format(Sys.time(), "%Y-%m-%d"), ", preENM ",
                utils::packageVersion("preENM"), "."), "",
         "| function | wrong input | verdict | message |", "|---|---|---|---|",
         sprintf("| %s | %s | %s | %s |", rows$fun, rows$input, rows$verdict,
                 gsub("\\|", "/", rows$message)))
writeLines(out, "validation/results/validate_inputs.md")
cat(out, sep = "\n")
