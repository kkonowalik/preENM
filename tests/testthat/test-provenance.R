prov_filtered <- function() {
  x <- make_fake_gbif()
  suppressMessages(filter_occurrences(
    x, filter_settings(cc_tests = c("zeros", "duplicates")),
    verbose = FALSE))
}

test_that("counts add up to the records submitted at every stage", {
  skip_on_cran()
  res <- prov_filtered()
  pv <- record_provenance(res)
  st <- pv$stages
  stage_cols <- setdiff(names(st), c("provider", "submitted"))
  expect_equal(rowSums(st[stage_cols]), st$submitted)
  expect_equal(sum(st$submitted), nrow(res$data))
  # each test's column is what the log says it removed
  lg <- res$log[res$log$status == "run" & res$log$removed > 0, ]
  for (r in seq_len(nrow(lg))) {
    expect_equal(sum(st[[lg$reason[r]]]), lg$removed[r])
  }
  p <- pv$providers
  expect_equal(p$retained + p$removed, p$submitted)
  expect_equal(sum(p$retained), sum(is.na(res$data$reason)))
  expect_equal(sum(p$share_raw), 1)
  expect_equal(sum(p$share_retained), 1)
  # a later step (thinning) is a further stage, and the sums still hold
  kept_ids <- res$data$gbifID[is.na(res$data$reason)]
  pf <- record_provenance(res, final = kept_ids[1:40])
  expect_true("later_steps" %in% names(pf$stages))
  expect_equal(sum(pf$stages$later_steps), length(kept_ids) - 40)
  expect_equal(sum(pf$providers$retained), 40)
  sc <- setdiff(names(pf$stages), c("provider", "submitted"))
  expect_equal(rowSums(pf$stages[sc]), pf$stages$submitted)
  expect_error(record_provenance(res, final = c(TRUE, FALSE)), "one value")
})

test_that("a provider that lost every record: retention 0, not cited", {
  skip_on_cran()
  res <- prov_filtered()
  pv <- record_provenance(res)
  a <- pv$providers[pv$providers$provider == "ds-atlas", ]
  expect_equal(a$retention, 0)
  expect_equal(a$share_retained, 0)
  expect_equal(a$lost_mostly_at, "lattice_dataset")
  expect_equal(a$institution, "ATLAS")
  expect_equal(pv$composition$providers_lost, "ds-atlas")
  # raw shares 79/115 and 36/115; retained 100% and 0%: change = 36/115
  expect_equal(pv$composition$composition_change, 36 / 115)
  ct <- cite_occurrences(res, fetch = FALSE)
  expect_equal(ct$datasetKey, "ds-good")
  expect_false("ds-atlas" %in% ct$datasetKey)
  expect_equal(ct$records, sum(is.na(res$data$reason)))
  out <- gsub("\\s+", " ", paste(capture.output(print(pv)), collapse = " "))
  expect_match(out, "lost every record: ds-atlas", fixed = TRUE)
})

test_that("both work without rgbif, and say so", {
  skip_on_cran()
  res <- prov_filtered()
  local_mocked_bindings(has_rgbif = function() FALSE)
  expect_message(ct <- cite_occurrences(res), "rgbif is not installed")
  expect_equal(names(ct), c("datasetKey", "records"))
  expect_false(attr(ct, "fetched"))
  expect_s3_class(record_provenance(res), "record_provenance")
  out <- paste(capture.output(print(ct)), collapse = " ")
  expect_match(out, "derived dataset", fixed = TRUE)
})

test_that("proportional removal keeps the composition; turnover is found", {
  # two providers, every second record of each removed: no change
  set.seed(1)
  occ <- data.frame(gbifID = as.character(1:40),
                    datasetKey = rep(c("a", "b"), each = 20),
                    decimalLongitude = round(runif(40, 10, 11), 5),
                    decimalLatitude = round(runif(40, 46, 47), 5),
                    period = rep(c("early", "late"), each = 20))
  zero <- rep(c(TRUE, FALSE), 20)
  occ$decimalLongitude[zero] <- 0
  occ$decimalLatitude[zero] <- 0
  res <- suppressMessages(filter_occurrences(
    occ, filter_settings(cc_tests = "zeros"), verbose = FALSE))
  pv <- record_provenance(res, group = "period")
  expect_equal(pv$composition$composition_change, 0)
  expect_equal(pv$composition$cramers_v, 0)
  # provider and period fully confounded among the retained records
  expect_equal(pv$composition$cramers_v_group, 1)
  out <- gsub("\\s+", " ", paste(capture.output(print(pv)), collapse = " "))
  expect_match(out, "who recorded rather than what changed", fixed = TRUE)
  expect_error(record_provenance(res, group = "nothing"), "not found")
  # nothing retained: said, not graded
  occ0 <- occ
  occ0$decimalLongitude <- 0
  occ0$decimalLatitude <- 0
  r0 <- suppressMessages(filter_occurrences(
    occ0, filter_settings(cc_tests = "zeros"), verbose = FALSE))
  p0 <- record_provenance(r0)
  expect_output(print(p0), "No record was retained")
  expect_equal(nrow(cite_occurrences(r0, fetch = FALSE)), 0)
})

test_that("institutions as providers, and the files written", {
  skip_on_cran()
  res <- prov_filtered()
  pi <- record_provenance(res, provider = "institution")
  expect_setequal(pi$providers$provider, c("HERB", "ATLAS"))
  pv <- record_provenance(res)
  ct <- cite_occurrences(res, fetch = FALSE)
  paths <- write_provenance(pv, tempfile("prov"), citations = ct)
  expect_true(all(file.exists(paths)))
  dd <- utils::read.csv(paths[["derived_dataset"]])
  expect_equal(names(dd), c("datasetKey", "count"))
  expect_equal(dd$datasetKey, "ds-good")
  expect_error(write_provenance(list()), "record_provenance")
  expect_error(record_provenance(list()), "filter_occurrences")
})

test_that("titles are fetched from GBIF when online", {
  skip_on_cran()
  skip_on_ci()
  skip_if_offline()
  skip_if_not_installed("rgbif")
  occ <- data.frame(gbifID = as.character(1:3),
                    datasetKey = "50c9509d-22c7-4a22-a47d-8c48425ef4a7",
                    decimalLongitude = c(10.12345, 10.23456, 10.34567),
                    decimalLatitude = c(46.12345, 46.23456, 46.34567))
  res <- filter_occurrences(occ, filter_settings(cc_tests = "zeros"),
                            verbose = FALSE)
  ct <- cite_occurrences(res)
  expect_true(all(c("title", "doi", "citation") %in% names(ct)))
})

test_that("the final records can be given as a table, and must be found", {
  skip_on_cran()
  res <- prov_filtered()
  k <- kept(res)
  # known answer: the same as giving the ids of those rows
  ids <- record_provenance(res, final = k$gbifID[1:40])
  tab <- record_provenance(res, final = k[1:40, ])
  expect_equal(tab, ids)
  expect_equal(sum(tab$providers$retained), 40)
  expect_equal(sum(cite_occurrences(res, final = k[1:40, ],
                                    fetch = FALSE)$records), 40)
  expect_error(record_provenance(res, final = k[c("decimalLongitude")]),
               "id column")
  expect_error(record_provenance(res, final = c("no", "such id")),
               "None of the ids")
})
