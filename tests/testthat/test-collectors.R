test_that("name variants of one person form one cluster", {
  rc <- resolve_collectors(c("Smith, A.", "A. Smith", "SMITH A", "Smith A."))
  m <- rc$mapping
  expect_equal(length(unique(m$cluster)), 1)
  expect_equal(unique(m$cluster), "smith a")
  # a surname with initials, without ancillary data: low (Arino et al.)
  expect_true(all(m$level == "low"))
  expect_false(any(m$ambiguous))
  # accents and particles
  rc2 <- resolve_collectors(c("M\u00fcller, H.", "H. M\u00fcller",
                              "van der Berg, J.", "J. van der Berg"))
  expect_equal(length(unique(rc2$mapping$cluster)), 2)
  expect_setequal(rc2$mapping$cluster, c("muller h", "berg j"))
})

test_that("a surname or initials alone is unresolvable, not guessed", {
  rc <- resolve_collectors(c("Smith", "A. Smith", "A.B.", "Jones B."))
  m <- rc$mapping
  expect_equal(m$level[m$string == "Smith"], "very low")
  expect_true(is.na(m$cluster[m$string == "Smith"]))
  expect_equal(m$candidates[m$string == "Smith"], "smith a")
  expect_equal(m$level[m$string == "A.B."], "very low")
  expect_equal(rc$summary$unresolvable_records, 2 / 4)
  out <- gsub("\\s+", " ", paste(capture.output(print(rc)), collapse = " "))
  expect_match(out, "50% of the records have a principal collector that ",
               fixed = TRUE)
})

test_that("principal and associated collectors are separated", {
  rc <- resolve_collectors(c("Smith A. & Jones B.", "Brown, C. | Green, D.",
                             "White E., Black F."))
  r <- rc$records
  expect_equal(r$principal, c("Smith A.", "Brown, C.", "White E."))
  expect_equal(r$associated, c("Jones B.", "Green, D.", "Black F."))
  expect_equal(r$n_associated, c(1, 1, 1))
  m <- rc$mapping
  expect_equal(m$as_principal[m$string == "Smith A."], 1)
  expect_equal(m$as_associated[m$string == "Jones B."], 1)
})

test_that("the reduction matches a hand count, and ambiguity is kept", {
  rc <- resolve_collectors(c("Smith, A.", "A. Smith", "SMITH A", "Jones B.",
                             "B. Jones", "Smith"))
  # 6 strings -> smith a, jones b, and "Smith" unresolved: 3
  expect_equal(rc$summary$strings, 6)
  expect_equal(rc$summary$clusters, 3)
  expect_equal(rc$summary$reduction, 0.5)
  # with two full first names, the initial alone is not merged
  ra <- resolve_collectors(c("Alan Smith", "Anne Smith", "A. Smith"))
  m <- ra$mapping
  expect_true(is.na(m$cluster[m$string == "A. Smith"]))
  expect_equal(m$level[m$string == "A. Smith"], "low")
  expect_true(m$ambiguous[m$string == "A. Smith"])
  expect_equal(m$candidates[m$string == "A. Smith"],
               "smith alan | smith anne")
  # a full first name is medium; full only when confirmed in `known`
  expect_equal(m$level[m$string == "Alan Smith"], "medium")
  rk <- resolve_collectors(c("Alan Smith", "Anne Smith", "A. Smith"),
                           known = "smith alan")
  expect_equal(rk$mapping$level, c("full", "medium", "low"))
  # two surnames with an initial: medium
  expect_equal(resolve_collectors("Macias Guell, E.")$mapping$level,
               "medium")
  # one full first name: the initial joins it
  rb <- resolve_collectors(c("Alan Smith", "A. Smith"))
  expect_equal(unique(rb$mapping$cluster), "smith alan")
  expect_error(resolve_collectors(c(NA, "")), "No collector")
})

cs_fixture <- function(who_p, who_t, seed = 1) {
  sim <- simulate_enm_data(seed = 1, n_presence = 80)
  set.seed(seed)
  list(r = sim$env[[1]],
       pres = data.frame(sim$presence,
                         recordedBy = sample(who_p, 80, TRUE)),
       tg = data.frame(lon = runif(300, 14, 24), lat = runif(300, 49, 55),
                       recordedBy = sample(who_t, 300, TRUE)))
}

test_that("without ambiguity one replicate is sample_background() itself", {
  skip_on_cran()
  who <- c("A. Smith", "B. Jones", "C. Brown")
  f <- cs_fixture(who, who)
  cs <- collector_sensitivity(f$pres, f$tg, f$r, n_rep = 1, n = 300,
                              seed = 3)
  direct <- sample_background(f$r, n = 300, method = "target_group",
                              target = f$tg, target_observer = "recordedBy",
                              presences = f$pres, seed = 3)
  expect_equal(cs$backgrounds$replicate_1, direct)
  # several replicates: no spread at all
  cs5 <- collector_sensitivity(f$pres, f$tg, f$r, n_rep = 5, n = 300)
  expect_equal(max(terra::values(cs5$raster$sd), na.rm = TRUE), 0)
  expect_equal(cs5$summary$moved, 0)
  expect_equal(cs5$summary$agreement, 1)
  expect_equal(cs5$summary$ambiguous_strings, 0)
  out <- gsub("\\s+", " ", paste(capture.output(print(cs5)), collapse = " "))
  expect_match(out, "the replicates are identical", fixed = TRUE)
})

test_that("ambiguous names spread the background; confident-only effort", {
  skip_on_cran()
  who <- c("Alan Smith", "Anne Smith", "A. Smith", "B. Jones", "Smith")
  f <- cs_fixture(who, who)
  cs <- collector_sensitivity(f$pres, f$tg, f$r, n_rep = 8, n = 300)
  expect_gt(cs$summary$moved, 0)
  expect_gt(max(terra::values(cs$raster$sd), na.rm = TRUE), 0)
  expect_equal(cs$summary$ambiguous_strings, 2)
  # confident-only keeps names with a full first name (Schmidt et al.):
  # by hand
  keep <- f$tg$recordedBy %in% c("Alan Smith", "Anne Smith")
  e <- cs$effort
  expect_equal(e$target_records, c(300, sum(keep)))
  expect_equal(e$collectors[2], 2)
  expect_equal(e$records_per_collector[2], sum(keep) / 2)
  expect_length(cs$backgrounds, 9)
  # fewer target cells in the confident set: at most as many points
  expect_lte(nrow(cs$backgrounds$confident), 300)
  expect_gt(nrow(cs$backgrounds$confident), 0)
  expect_s3_class(plot_collector_sensitivity(cs), "ggplot")
  expect_s3_class(plot_collector_sensitivity(cs, "confident"), "ggplot")
  fl <- tempfile(fileext = ".png")
  plot_collector_sensitivity(cs, file = fl)
  expect_true(file.exists(fl))
  expect_error(collector_sensitivity(f$pres, f$tg[1:2], f$r), "not found")
  expect_error(collector_sensitivity(f$pres, f$tg, f$r,
                                     resolution = resolve_collectors("X Y")),
               "lacks")
})

test_that("up-weighted records stay with their collector", {
  sim <- simulate_enm_data(seed = 1, n_presence = 40)
  r <- sim$env[[1]]
  p <- cbind(sim$presence, .collector = rep(c("a", "b"), c(5, 35)))
  tt <- cbind(sim$absence[1:100, ], .collector = rep(c("a", "b"), 50))
  up <- record_weights_pwooa(p, tt, r)
  expect_equal(up, tt$.collector == "b")
  na <- function(d, n) {
    x <- d[rep(1, n), ]
    x$lon <- NA
    rbind(x, d)
  }
  expect_no_warning(x <- record_weights_pwooa(na(p, 30), na(tt, 7), r))
  expect_equal(x, c(rep(FALSE, 7), up))
})

test_that("different first names are never joined through initials", {
  cl <- function(x) {
    m <- resolve_collectors(x)$mapping
    stats::setNames(ifelse(m$ambiguous, paste0("? ", m$candidates),
                           m$cluster), m$string)[x]
  }
  expect_equal(unname(cl(c("James Smith", "J.A. Smith", "John Smith"))),
               c("smith james", "? smith james | smith john", "smith john"))
  # the order of the strings does not matter
  expect_equal(unname(cl(c("J.A. Smith", "John Smith", "James Smith"))),
               c("? smith james | smith john", "smith john", "smith james"))
  # second initials that differ are two people; what fits both is ambiguous
  expect_equal(unname(cl(c("John A. Smith", "John Smith", "John B. Smith"))),
               c("smith john (ja)", "? smith john (ja) | smith john (jb)",
                 "smith john (jb)"))
  expect_equal(unname(cl(c("J. Smith", "J.A. Smith", "J.B. Smith"))),
               c("? smith ja | smith jb", "smith ja", "smith jb"))
  # names that all agree are still one person
  expect_equal(unique(unname(cl(c("J. Smith", "J.A. Smith", "Smith, John")))),
               "smith john")
})

test_that("agreeing_sets finds every largest set", {
  m <- diag(4) == 1
  m[cbind(c(1, 2, 1, 3, 2, 3, 3, 4), c(2, 1, 3, 1, 3, 2, 4, 3))] <- TRUE
  expect_equal(agreeing_sets(m), list(1:3, 3:4))
  expect_equal(agreeing_sets(matrix(TRUE, 1, 1)), list(1))
})
