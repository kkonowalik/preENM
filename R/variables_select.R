#' Search all variable sets that pass collinearity limits in every period and region
#'
#' A systematic, transparent alternative to picking predictors by hand from a
#' correlation dendrogram. Every subset of the candidate variables is screened
#' for collinearity in *all* datasets (e.g. the present and the past or
#' future periods the model will be projected to) and, more leniently, inside
#' regions; the sets that pass are scored on transferability, and the best
#' trade-offs are reported, ranked, for you to choose from on ecological
#' grounds.
#'
#' **Screen.** A pair of variables is *compatible* when its |Spearman rho| is
#' below `thr_r` in every dataset (own cells and, for the non-reference
#' datasets, the common cells) and below `thr_r_regional` in every region. A set
#' passes when all its pairs are compatible, its rank-based VIF is at most
#' `thr_vif` in every dataset and `thr_vif_regional` in every region, and it
#' contains at least one variable of each group in `require_one_of` (e.g. a
#' temperature and a moisture variable). Because the dendrogram ("union tree"
#' of the largest |rho| over the datasets, complete linkage) puts every pair
#' with |rho| >= `thr_r` in one cluster, a passing set never holds two
#' variables of one cluster: choosing "one variable per cluster" is contained
#' in this search, but the pair check that cutting the tree alone does not
#' guarantee is enforced. A variable that is constant in one dataset or
#' region (e.g. snow in a warm one) is not collinear with anything there and is
#' judged from the others, with a message; one that is constant in all of them
#' stops the search.
#'
#' **Scores** (for each passing set):
#' * `novelty`: the share of cells of the target datasets (default: all but
#'   the reference) outside the reference conditions, by the multivariate
#'   environmental similarity surface (MESS < 0; Elith et al. 2010); the
#'   worst target counts, the others are in `novelty_<target>`. Lower is
#'   better: less extrapolation.
#' * `gradient_min`: the weakest rank correlation, between the paired
#'   datasets on the same cells, of any member: does each variable keep its
#'   spatial pattern through time? Higher is better.
#' * `agreement_min`: with `agreement = c(a, b)` (two data sources for the
#'   same period, e.g. CHELSA and TraCE21k present), the weakest agreement of
#'   any member. Higher is better.
#' * `worst_vif`, `regional_vif`: the largest rank-based VIF over the
#'   datasets and over the regions. Lower is better.
#'
#' There is no hand-made total score: within each set size the Pareto front
#' (sets no other set beats on all criteria) is marked and a transparent mean
#' rank over the criteria orders the sets.
#'
#' **What the result means.** A passing set meets the chosen collinearity
#' limits; its variables are not statistically independent, and no limit
#' marks the point where collinearity starts to matter: that depends on the
#' algorithm and on whether coefficients are interpreted. The VIF is computed
#' on ranks (Spearman), separately in every dataset (period, scenario) and
#' in every region, and the worst value counts; it is not the VIF of the raw
#' variables in one dataset. `gradient_min` and `agreement_min` describe the
#' environmental data, not the species: a variable that keeps its spatial
#' pattern may still matter less to the species elsewhere or later. The
#' ranking is a shortlist; choose among the sets on ecological grounds, and
#' prefer a set with a clear ecological rationale over a slightly better-
#' scoring one without.
#'
#' **Status.** A preENM method; the collinearity limits follow common
#' practice (Dormann et al. 2013).
#'
#' @param x An `env_sample` from [sample_environment()].
#' @param sizes Set sizes to search.
#' @param thr_r,thr_vif Collinearity limits in the datasets.
#' @param regional Use the regions (if the sample has them) in the screen.
#' @param thr_r_regional,thr_vif_regional Softer limits inside regions.
#' @param min_region_n Regions with fewer sampled cells are ignored.
#' @param skip_regions Regions to leave out of the regional screen: region
#'   names (skipped in every dataset) and/or `"dataset | region"` (as in
#'   the `regions` table), e.g. `"LGM | Scandes"` for a region that was
#'   under the ice at the Last Glacial Maximum.
#' @param screen_sets Datasets used in the screen (default: all).
#' @param require_one_of Optional named list of variable groups; every set
#'   must contain at least one variable of each group. A group of a single
#'   variable forces that variable into every set, e.g.
#'   `list(heat = "gdd")` for a predictor known to limit the species.
#' @param targets Datasets whose novelty is scored (default: all but the
#'   reference).
#' @param gradient_pairs List of dataset pairs compared on common cells for
#'   gradient stability (default: the reference with each target).
#' @param agreement Optional pair of datasets of the same period from
#'   different sources.
#' @param criteria Named vector of the scores used for the Pareto front and
#'   the mean rank, with `"min"` or `"max"`. Default: `novelty`,
#'   `gradient_min`, `agreement_min`, `worst_vif`, `regional_vif` (scores
#'   that cannot be computed are left out).
#' @param weights Optional named weights of the criteria in the mean rank.
#' @param reference_sets Optional named list of sets (e.g. your earlier
#'   choice) scored for comparison even if they fail the screen.
#' @param n_mess Target cells used for the novelty scores.
#' @param use_common Also screen the non-reference datasets on the common
#'   cells.
#' @param seed Seed for the subsample of cells (`n_mess`) used for novelty.
#' @param max_subsets Safety limit on the number of sets of one size that
#'   pass the pair check. Only such sets are enumerated (as cliques of the
#'   graph of compatible pairs), so the search stays exhaustive and fast
#'   when many variables are correlated, even if the number of all subsets
#'   is huge.
#' @return An object of class `var_selection`; see [best_sets()],
#'   [plot_variable_tree()], [plot_correlation()], [plot_variable_sets()] and
#'   [write_variable_selection()]. Its elements: `sets` (all passing sets with
#'   their scores, `pareto`, `mean_rank` and `rank` within the size; with
#'   regions also `regional_maxr`, the largest |rho| of the set inside a
#'   region, and `worst_region`, where it occurs),
#'   `counts` (sets surviving each filter), `pairs` (each pair: rho per
#'   dataset, largest and smallest |rho|, the dataset driving it, sign changes,
#'   regional maximum and the region where it occurs (`regional_driver`),
#'   `compatible`), `regions` (one row per dataset and region, see
#'   [correlation_by_region()]), `variables` (single-variable
#'   properties and cluster), `frequency` (how often each variable appears in
#'   passing, Pareto and top sets), `reference_sets`, `consistency` (the two
#'   `agreement` datasets compared per variable), `structure_agreement`
#'   (similarity of the correlation structure between datasets), `tree`,
#'   `rho` and `regional_rho`.
#' **Flagged variables.** A top-ranked set containing a composite
#' variable flagged in [climate_index_names()] (bio8, bio9, bio18, bio19,
#' `prec_warm_share`, `heat_rain_sync`, also under their former names
#' `sri` and `synchronicity`: temperature and precipitation over a period
#' that switches between cells) gives a warning (Booth 2022).
#'
#' @references Booth, T.H. (2022) Checking bioclimatic variables that
#'   combine temperature and precipitation data before their use in species
#'   distribution models. *Austral Ecology* 47, 1506-1514.
#'   \doi{10.1111/aec.13234}
#'
#'   Elith, J., Kearney, M., Phillips, S. (2010) The art of
#'   modelling range-shifting species. *Methods in Ecology and Evolution* 1,
#'   330-342. \doi{10.1111/j.2041-210X.2010.00036.x}
#'
#'   Dormann, C.F., Elith, J., Bacher, S., et al. (2013) Collinearity: a
#'   review of methods to deal with it and a simulation study evaluating
#'   their performance. *Ecography* 36, 27-46.
#'   \doi{10.1111/j.1600-0587.2012.07348.x}
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' e1 <- sim$env[["env1"]]
#' e2 <- sim$env[["env2"]]
#' now <- c(e1, e2, e1 + e2 + 0.05 * e1 * e2, e1 * e2, sqrt(e2))
#' names(now) <- c("t", "p", "tp", "txp", "sp")
#' past <- now - 0.2 * now[["t"]]
#' names(past) <- names(now)
#' es <- sample_environment(list(present = now, past = past), n = 3000,
#'                          seed = 1, verbose = FALSE)
#' vs <- select_variables(es, sizes = 2:3)
#' best_sets(vs)
select_variables <- function(x, sizes = 3:6, thr_r = 0.8, thr_vif = 5,
                             regional = TRUE, thr_r_regional = 0.85,
                             thr_vif_regional = 10, min_region_n = 1000,
                             skip_regions = NULL,
                             screen_sets = NULL, require_one_of = NULL,
                             targets = NULL, gradient_pairs = NULL,
                             agreement = NULL, criteria = NULL,
                             weights = NULL, reference_sets = NULL,
                             n_mess = 1e5, use_common = TRUE,
                             max_subsets = 2e6, seed = 1) {
  if (!inherits(x, "env_sample")) {
    stop("`x` must come from sample_environment().", call. = FALSE)
  }
  V <- x$vars
  nV <- length(V)
  ref <- x$reference
  if (is.null(screen_sets)) screen_sets <- names(x$sets)
  bad <- setdiff(c(screen_sets, targets, unlist(gradient_pairs), agreement),
                 names(x$sets))
  if (length(bad)) {
    stop("Unknown dataset(s): ", paste(bad, collapse = ", "), call. = FALSE)
  }
  if (max(sizes) > nV) stop("A set size exceeds the number of variables.",
                            call. = FALSE)
  for (g in require_one_of) {
    if (!all(g %in% V)) stop("`require_one_of` contains unknown variables.",
                             call. = FALSE)
  }
  # a variable that is constant in a dataset or region (e.g. snow in a warm
  # one) is not collinear with anything there: its correlations are 0, and the
  # other pairs are judged as usual
  spear <- function(d) {
    R <- suppressWarnings(stats::cor(d[V], method = "spearman"))
    dimnames(R) <- list(V, V)
    one <- V[vapply(d[V], function(v) diff(range(v)) == 0, logical(1))]
    R[one, ] <- 0
    R[, one] <- 0
    diag(R) <- 1
    attr(R, "constant") <- one
    R
  }

  # correlation matrices: datasets (own cells, + common cells) and regions
  rho <- lapply(x$sets[screen_sets], spear)
  if (use_common && !is.null(x$common)) {
    extra <- setdiff(intersect(screen_sets, names(x$common)),
                     c(ref, x$anomalies))
    for (k in extra) rho[[paste0(k, "@common")]] <- spear(x$common[[k]])
  }
  flat <- lapply(rho, attr, "constant")
  always <- Reduce(intersect, flat)
  if (length(always)) {
    stop("Constant in every dataset, so of no use as predictor(s): ",
         paste(always, collapse = ", "), ". Leave them out in ",
         "sample_environment().", call. = FALSE)
  }
  for (k in names(flat)[lengths(flat) > 0]) {
    message("Constant in ", k, ": ", paste(flat[[k]], collapse = ", "),
            " (judged from the other datasets).")
  }
  rho <- lapply(rho, function(R) {
    attr(R, "constant") <- NULL
    R
  })
  reg_rho <- list()
  # every region of every dataset, also those too small to be screened
  reg_info <- NULL
  if (regional && x$regions) {
    for (k in screen_sets) {
      d <- x$sets[[k]]
      for (rg in sort(unique(stats::na.omit(d$.region)))) {
        i <- which(d$.region == rg)
        used <- FALSE
        skipped <- paste(k, rg, sep = " | ") %in% skip_regions ||
          rg %in% skip_regions
        if (length(i) >= min_region_n && !skipped) {
          R <- spear(d[i, , drop = FALSE])
          if (length(attr(R, "constant")) < nV - 1) {
            attr(R, "constant") <- NULL
            reg_rho[[paste(k, rg, sep = " | ")]] <- R
            used <- TRUE
          }
        }
        reg_info <- rbind(reg_info, data.frame(
          data_set = k, region = as.character(rg), cells = length(i),
          screened = used,
          why_not = if (used) "" else if (skipped) "skipped" else
            if (length(i) < min_region_n) "too few cells" else
              "constant variables",
          stringsAsFactors = FALSE))
      }
    }
    if (!length(reg_rho)) {
      message("No region has ", min_region_n, " sampled cells: the regional ",
              "screen is skipped.")
    }
  }
  absmax <- function(Rl) {
    m <- Reduce(pmax, lapply(Rl, abs))
    dimnames(m) <- list(V, V)
    m
  }
  A <- absmax(rho)
  A_reg <- if (length(reg_rho)) absmax(reg_rho) else NULL

  # union tree: one cluster = variables collinear in at least one dataset
  tree <- stats::hclust(stats::as.dist(1 - A), method = "complete")
  cl <- stats::cutree(tree, h = 1 - thr_r)

  # pairs
  pr <- t(utils::combn(V, 2))
  pairs <- data.frame(var1 = pr[, 1], var2 = pr[, 2], stringsAsFactors = FALSE)
  rr <- vapply(rho, function(R) R[pr], numeric(nrow(pr)))
  rr <- matrix(rr, nrow = nrow(pr), dimnames = list(NULL, names(rho)))
  for (k in names(rho)) pairs[[paste0("rho_", k)]] <- round(rr[, k], 3)
  pairs$max_abs <- apply(abs(rr), 1, max)
  pairs$min_abs <- apply(abs(rr), 1, min)
  pairs$driver <- names(rho)[apply(abs(rr), 1, which.max)]
  pairs$sign_change <- apply(rr, 1, function(z) any(z > 0.3) && any(z < -0.3))
  pairs$collinear_only_in_some <- pairs$max_abs >= thr_r &
    pairs$min_abs < thr_r
  pairs$max_abs_regional <- if (is.null(A_reg)) NA_real_ else A_reg[pr]
  # the dataset and region in which the pair is most correlated
  pairs$regional_driver <- if (is.null(A_reg)) NA_character_ else {
    rg <- vapply(reg_rho, function(R) abs(R[pr]), numeric(nrow(pr)))
    rg <- matrix(rg, nrow = nrow(pr))
    names(reg_rho)[max.col(rg, ties.method = "first")]
  }
  pairs$compatible <- pairs$max_abs < thr_r &
    (is.null(A_reg) | is.na(pairs$max_abs_regional) |
       pairs$max_abs_regional < thr_r_regional)
  pairs <- pairs[order(-pairs$max_abs), ]
  rownames(pairs) <- NULL
  Cmp <- matrix(TRUE, nV, nV, dimnames = list(V, V))
  Cmp[cbind(pairs$var1, pairs$var2)] <- pairs$compatible
  Cmp[cbind(pairs$var2, pairs$var1)] <- pairs$compatible
  weighted_collinear_note(pairs[!pairs$compatible, , drop = FALSE])

  # per-variable ingredients: novelty, gradients, agreement
  if (is.null(targets)) targets <- setdiff(names(x$sets), ref)
  S <- list()
  for (t in targets) {
    d <- x$sets[[t]]
    i <- if (nrow(d) > n_mess) with_seed(seed, sample.int(nrow(d), n_mess)) else
      seq_len(nrow(d))
    S[[t]] <- lapply(stats::setNames(V, V), function(v) {
      mess_var(x$sets[[ref]][[v]], d[[v]][i])
    })
  }
  # Novelty of a set = share of target cells where at least one of its
  # variables lies outside the reference range (MESS < 0). Cells are grouped
  # once by which variables are novel there (few distinct patterns), so each
  # candidate set is scored on the patterns, not on every sampled cell.
  novel <- lapply(S, function(s) {
    out <- matrix(unlist(lapply(s, function(z) z < 0)), ncol = nV)
    if (anyNA(out)) return(NULL)             # scored cell by cell below
    key <- do.call(paste0, as.data.frame(out + 0L))
    first <- !duplicated(key)
    list(pattern = out[first, , drop = FALSE],
         n = tabulate(match(key, key[first])), total = nrow(out))
  })
  novelty <- function(t, idx) {
    nv <- novel[[t]]
    if (is.null(nv)) return(mean(Reduce(pmin, S[[t]][idx]) < 0))
    sum(nv$n[rowSums(nv$pattern[, idx, drop = FALSE]) > 0]) / nv$total
  }
  if (is.null(gradient_pairs)) {
    gradient_pairs <- lapply(intersect(targets, names(x$common)),
                             function(t) c(ref, t))
  }
  grad <- NULL
  if (length(gradient_pairs) && !is.null(x$common)) {
    grad <- vapply(gradient_pairs, function(p) {
      vapply(V, function(v) suppressWarnings(stats::cor(
        x$common[[p[1]]][[v]], x$common[[p[2]]][[v]], method = "spearman")),
        numeric(1))
    }, numeric(nV))
    grad <- matrix(grad, nrow = nV, dimnames = list(V, vapply(
      gradient_pairs, paste, character(1), collapse = "~")))
  }
  consistency <- NULL
  agr <- NULL
  if (!is.null(agreement)) {
    if (is.null(x$common)) {
      warning("`agreement` needs common cells; skipped.", call. = FALSE)
    } else {
      a <- x$common[[agreement[1]]]
      b <- x$common[[agreement[2]]]
      consistency <- data.frame(
        var = V,
        spearman = vapply(V, function(v) stats::cor(a[[v]], b[[v]],
                                                    method = "spearman"), 1),
        mean_a = vapply(V, function(v) mean(a[[v]]), 1),
        mean_b = vapply(V, function(v) mean(b[[v]]), 1),
        bias_b_minus_a = vapply(V, function(v) mean(b[[v]] - a[[v]]), 1),
        rmse = vapply(V, function(v) sqrt(mean((b[[v]] - a[[v]])^2)), 1),
        sd_ratio = vapply(V, function(v) stats::sd(b[[v]]) / stats::sd(a[[v]]),
                          1),
        std_bias = vapply(V, function(v) abs(mean(b[[v]] - a[[v]])) /
                            stats::sd(a[[v]]), 1),
        row.names = NULL)
      names(consistency)[3:4] <- paste0("mean_", agreement)
      agr <- stats::setNames(consistency$spearman, V)
    }
  }
  variables <- data.frame(var = V, cluster = as.integer(cl[V]),
                          vif_in_pool = vapply(V, function(v) {
                            max(vapply(rho, function(R) {
                              tryCatch(diag(solve(R))[[v]],
                                       error = function(e) Inf)
                            }, 1))
                          }, 1), row.names = NULL)
  for (t in names(S)) {
    variables[[paste0("novelty_alone_", t)]] <- vapply(S[[t]], function(s)
      mean(s < 0), 1)
  }
  if (!is.null(grad)) {
    for (k in colnames(grad)) variables[[paste0("gradient_", k)]] <- grad[, k]
  }
  if (!is.null(agr)) variables$agreement <- agr

  # enumerate all compatible subsets
  grp <- lapply(require_one_of, function(g) match(g, V))
  vif_max <- function(idx, Rl) {
    m <- 0
    for (R in Rl) {
      m <- max(m, tryCatch(max(diag(solve(R[idx, idx, drop = FALSE]))),
                           error = function(e) Inf))
    }
    m
  }
  maxr <- function(idx, Rl) {
    max(vapply(Rl, function(R) {
      m <- abs(R[idx, idx, drop = FALSE])
      diag(m) <- 0
      max(m)
    }, 1))
  }
  cand <- list()
  counts <- list()
  for (k in sizes) {
    nk <- choose(nV, k)
    # only sets whose pairs are all compatible can pass: enumerate them
    # directly as k-cliques of the compatibility graph, so the cost follows
    # the number of compatible sets, not choose(nV, k)
    cm <- compatible_sets(Cmp, k, max_subsets)
    if (is.null(cm)) {
      stop("More than ", format(max_subsets, big.mark = ","), " sets of ",
           k, " variables pass the pair check (of ",
           format(nk, big.mark = ","), " subsets): too many to score. ",
           "Lower `thr_r`, drop variables with no ecological rationale, use ",
           "smaller sizes, or raise `max_subsets`.", call. = FALSE)
    }
    ok <- rep(TRUE, ncol(cm))
    n_pair <- ncol(cm)
    for (g in grp) ok <- ok & colSums(matrix(cm %in% g, nrow = k)) >= 1
    n_role <- sum(ok)
    keep <- which(ok)
    keep <- keep[vapply(keep, function(j) vif_max(cm[, j], rho) <= thr_vif,
                        logical(1))]
    n_vif <- length(keep)
    if (length(reg_rho)) {
      keep <- keep[vapply(keep, function(j) {
        vif_max(cm[, j], reg_rho) <= thr_vif_regional
      }, logical(1))]
    }
    counts[[length(counts) + 1]] <- data.frame(
      size = k, all_subsets = nk, pairs_compatible = n_pair,
      with_required_groups = n_role, vif_ok = n_vif,
      regional_vif_ok = length(keep))
    for (j in keep) cand[[length(cand) + 1]] <- cm[, j]
  }
  counts <- do.call(rbind, counts)

  metrics <- function(idx) {
    m <- c(n_vars = length(idx), worst_maxr = maxr(idx, rho),
           worst_vif = vif_max(idx, rho),
           regional_maxr = if (length(reg_rho)) maxr(idx, reg_rho) else NA,
           regional_vif = if (length(reg_rho)) vif_max(idx, reg_rho) else NA)
    nov <- vapply(names(S), function(t) novelty(t, idx), 1)
    m["novelty"] <- if (length(nov)) max(nov) else NA
    if (length(nov)) m[paste0("novelty_", names(nov))] <- nov
    m["gradient_min"] <- if (is.null(grad)) NA else min(grad[idx, ])
    m["agreement_min"] <- if (is.null(agr)) NA else min(agr[idx])
    m["clusters_covered"] <- length(unique(cl[idx]))
    m
  }
  if (is.null(criteria)) {
    criteria <- c(novelty = "min", gradient_min = "max",
                  agreement_min = "max", worst_vif = "min",
                  regional_vif = "min")
  }
  check_criteria(criteria, names(metrics(1)))
  res <- NULL
  if (length(cand)) {
    res <- do.call(rbind, lapply(cand, metrics))
    res <- data.frame(set = vapply(cand, function(i) paste(V[i],
                                                           collapse = " "),
                                   character(1)),
                      res, row.names = NULL, check.names = FALSE)
    res$n_vars <- as.integer(res$n_vars)
    res$worst_region <- vapply(cand, worst_region, character(1), Rl = reg_rho)
    usable <- names(criteria)[vapply(names(criteria), function(k)
      !all(is.na(res[[k]])), logical(1))]
    dropped <- setdiff(names(criteria), usable)
    if (length(dropped)) {
      message("Criteria not available for these data (left out): ",
              paste(dropped, collapse = ", "))
    }
    criteria <- criteria[usable]
    w <- stats::setNames(rep(1, length(criteria)), names(criteria))
    if (!is.null(weights)) w[intersect(names(weights), names(w))] <-
      weights[intersect(names(weights), names(w))]
    res$pareto <- FALSE
    res$mean_rank <- NA_real_
    res$rank <- NA_integer_
    for (k in unique(res$n_vars)) {
      i <- which(res$n_vars == k)
      if (length(criteria)) {
        M <- to_minimise(res[i, , drop = FALSE], criteria)
        res$pareto[i] <- pareto_fronts(M) == 1
        rk <- apply(M, 2, rank, ties.method = "average")
        rk <- matrix(rk, nrow = length(i))
        res$mean_rank[i] <- as.vector(rk %*% w) / sum(w)
      } else {
        res$pareto[i] <- TRUE
        res$mean_rank[i] <- 1
      }
      res$rank[i] <- rank(res$mean_rank[i], ties.method = "min")
    }
    res <- res[order(res$n_vars, res$mean_rank), ]
    rownames(res) <- NULL
  } else {
    warning("No set passes the screen: relax thr_r / thr_vif, the sizes or ",
            "require_one_of.", call. = FALSE)
  }

  # how often each variable appears
  has <- function(r, v) if (is.null(r) || !nrow(r)) logical(0) else
    grepl(paste0("(^| )", v, "( |$)"), r$set)
  top <- if (is.null(res)) NULL else res[res$rank <= 10, , drop = FALSE]
  freq <- data.frame(var = V, cluster = as.integer(cl[V]),
                     in_passing_sets = vapply(V, function(v)
                       mean(has(res, v)), 1),
                     in_pareto_sets = vapply(V, function(v)
                       mean(has(res[res$pareto, , drop = FALSE], v)), 1),
                     in_top_ranked = vapply(V, function(v)
                       mean(has(top, v)), 1), row.names = NULL)
  freq[is.na(freq)] <- 0
  freq <- freq[order(-freq$in_pareto_sets, -freq$in_passing_sets), ]
  rownames(freq) <- NULL

  # reference sets under the same metrics
  refs <- NULL
  if (length(reference_sets)) {
    refs <- do.call(rbind, lapply(names(reference_sets), function(nm) {
      v <- reference_sets[[nm]]
      if (!all(v %in% V)) stop("Reference set '", nm, "' has unknown ",
                               "variables.", call. = FALSE)
      idx <- match(v, V)
      m <- metrics(idx)
      data.frame(name = nm, set = paste(v, collapse = " "), t(m),
                 worst_region = worst_region(idx, reg_rho),
                 check.names = FALSE, row.names = NULL)
    }))
    refs$passes <- refs$worst_maxr < thr_r & refs$worst_vif <= thr_vif &
      (is.na(refs$regional_vif) | refs$regional_vif <= thr_vif_regional)
  }

  # similarity of the correlation structure between datasets
  lt <- lower.tri(rho[[1]])
  agree <- outer(names(rho), names(rho), Vectorize(function(a, b) {
    stats::cor(abs(rho[[a]][lt]), abs(rho[[b]][lt]))
  }))
  dimnames(agree) <- list(names(rho), names(rho))

  # flagged composite variables in the best sets
  fl <- flagged_names(V)
  if (length(fl) && !is.null(res)) {
    top <- res$set[res$rank == 1]
    hit <- fl[vapply(fl, function(v) any(grepl(paste0("(^| )", v, "( |$)"),
                                                 top)), logical(1))]
    if (length(hit)) {
      warning("A top-ranked set contains ", paste(hit, collapse = ", "),
              ", which combine(s) temperature and precipitation over a ",
              "period that switches between cells (warmest/wettest ",
              "quarter or month) and can show spatial artefacts (Booth ",
              "2022). Check their maps, or use the smooth ",
              "temp_wet_weighted, temp_dry_weighted, prec_warm_weighted, ",
              "prec_cold_weighted and temp_prec_corr of climate_indices() ",
              "instead.",
              call. = FALSE)
    }
  }
  out <- list(sets = res, counts = counts, pairs = pairs,
              variables = variables, frequency = freq,
              reference_sets = refs, consistency = consistency,
              structure_agreement = agree, tree = tree,
              clusters = data.frame(var = V, cluster = as.integer(cl[V])),
              rho = rho, regional_rho = reg_rho, union = A,
              regions = if (is.null(reg_info)) NULL else
                region_rows(reg_info, reg_rho, V, thr_r_regional,
                            thr_vif_regional),
              settings = list(sizes = sizes, thr_r = thr_r, thr_vif = thr_vif,
                              thr_r_regional = thr_r_regional,
                              thr_vif_regional = thr_vif_regional,
                              criteria = criteria, targets = targets,
                              reference = ref, agreement = agreement,
                              require_one_of = require_one_of))
  class(out) <- "var_selection"
  out
}

# Why no set of these sizes passes: the filter at which the last sets
# were lost (internal)
why_no_sets <- function(x, sizes) {
  cn <- x$counts[x$counts$size %in% sizes, , drop = FALSE]
  if (!nrow(cn)) return("These sizes were not searched (see `sizes`).")
  s <- x$settings
  k <- length(unique(x$clusters$cluster))
  if (all(cn$pairs_compatible == 0)) {
    return(paste0(
      "Every combination of that size contains a pair with |rho| >= ",
      s$thr_r, " in a dataset", if (length(x$regional_rho))
        paste0(" or >= ", s$thr_r_regional, " in a region"),
      " (the variables form ", k, " cluster", if (k != 1) "s",
      " of collinear variables", if (length(x$regional_rho))
        "; see correlation_by_region() for the regions", ")."))
  }
  if (all(cn$with_required_groups == 0)) {
    return("No compatible combination has a variable of every group in `require_one_of`.")
  }
  if (all(cn$vif_ok == 0)) {
    return(paste0("All compatible combinations exceed VIF ", s$thr_vif, "."))
  }
  paste0("All remaining combinations exceed VIF ", s$thr_vif_regional,
         " in a region.")
}

# The region matrix in which the variables `idx` are most correlated
# (internal)
worst_region <- function(idx, Rl) {
  if (!length(Rl) || length(idx) < 2) return(NA_character_)
  m <- vapply(Rl, function(R) {
    a <- abs(R[idx, idx, drop = FALSE])
    diag(a) <- 0
    max(a)
  }, numeric(1))
  names(Rl)[which.max(m)]
}

# One row per dataset and region: the strongest correlation among the
# variables `vars`, the pair, and the largest VIF (internal)
region_rows <- function(info, Rl, vars, thr_r, thr_vif) {
  key <- paste(info$data_set, info$region, sep = " | ")
  add <- lapply(key, function(k) {
    R <- Rl[[k]]
    if (is.null(R) || length(vars) < 2) {
      return(data.frame(max_abs_rho = NA_real_, pair = NA_character_,
                        pairs_above = NA_integer_, max_vif = NA_real_,
                        passes = NA))
    }
    a <- abs(R[vars, vars, drop = FALSE])
    a[upper.tri(a, diag = TRUE)] <- 0
    w <- which(a == max(a), arr.ind = TRUE)[1, ]
    vif <- tryCatch(max(diag(solve(R[vars, vars, drop = FALSE]))),
                    error = function(e) Inf)
    data.frame(max_abs_rho = max(a),
               pair = paste(vars[w[2]], vars[w[1]], sep = " ~ "),
               pairs_above = sum(a >= thr_r), max_vif = vif,
               passes = max(a) < thr_r && vif <= thr_vif)
  })
  out <- cbind(info, do.call(rbind, add))
  rownames(out) <- NULL
  out
}

#' Correlation of the variables inside every region
#'
#' Shows each region of each dataset on its own line: how many sampled
#' cells it has, the strongest correlation among the variables and the
#' pair that has it, the number of pairs at or above the regional limit and
#' the largest VIF. Without `set` the table describes all candidate
#' variables (most regions then hold a collinear pair, which is why sets
#' are searched); with `set` it describes that set, e.g. the one you chose,
#' and `passes` says whether it keeps the regional limits there.
#'
#' @param x A `var_selection` from [select_variables()] run on a sample
#'   with regions (see [sample_environment()]).
#' @param set Optional variables (a character vector, or one string with
#'   names separated by spaces, as in [best_sets()]).
#' @return A data.frame with `data_set`, `region`, `cells`, `screened`
#'   (`FALSE` for regions with fewer than `min_region_n` cells, which are
#'   not used), `max_abs_rho`, `pair`, `pairs_above`, `max_vif` and
#'   `passes`; `NULL` when the selection has no regions.
#' @references Dormann, C.F., Elith, J., Bacher, S., et al. (2013)
#'   Collinearity: a review of methods to deal with it and a simulation
#'   study evaluating their performance. *Ecography* 36, 27-46.
#'   \doi{10.1111/j.1600-0587.2012.07348.x}
#' @export
#' @examples
#' sim <- simulate_enm_data(seed = 1)
#' e1 <- sim$env[["env1"]]
#' e2 <- sim$env[["env2"]]
#' now <- c(e1, e2, e1 + e2 + 0.05 * e1 * e2, e1 * e2, sqrt(e2))
#' names(now) <- c("t", "p", "tp", "txp", "sp")
#' past <- now - 0.2 * now[["t"]]
#' names(past) <- names(now)
#' # two regions: west and east of 19 degrees
#' es <- sample_environment(list(present = now, past = past), n = 3000,
#'                          regions = list(x = c(14, 19, 24), y = c(49, 55)),
#'                          seed = 1, verbose = FALSE)
#' vs <- select_variables(es, sizes = 2:3, min_region_n = 500)
#' correlation_by_region(vs)                          # all variables
#' correlation_by_region(vs, best_sets(vs)$set[1])    # the best set
correlation_by_region <- function(x, set = NULL) {
  if (!inherits(x, "var_selection")) {
    stop("`x` must come from select_variables().", call. = FALSE)
  }
  if (is.null(x$regions)) return(NULL)
  if (is.null(set)) return(x$regions)
  if (length(set) == 1) set <- strsplit(set, " ")[[1]]
  V <- x$variables$var
  if (!all(set %in% V)) {
    stop("Unknown variable(s): ", paste(setdiff(set, V), collapse = ", "),
         call. = FALSE)
  }
  s <- x$settings
  region_rows(x$regions[c("data_set", "region", "cells", "screened",
                          "why_not")],
              x$regional_rho, set, s$thr_r_regional, s$thr_vif_regional)
}

# MESS similarity of one variable (Elith et al. 2010): negative = outside
# the reference range
mess_var <- function(ref, p) {
  ref <- ref[!is.na(ref)]
  mn <- min(ref)
  mx <- max(ref)
  if (mx == mn) return(ifelse(p == mn, 100, -100))
  f <- stats::ecdf(ref)(p) * 100
  ifelse(p < mn, (p - mn) / (mx - mn) * 100,
         ifelse(p > mx, (mx - p) / (mx - mn) * 100,
                ifelse(f <= 50, 2 * f, 2 * (100 - f))))
}

#' The best variable sets of a selection
#'
#' @param x A `var_selection` from [select_variables()].
#' @param n Number of sets per size.
#' @param size Optional set size(s).
#' @param pareto_only Only sets on the Pareto front.
#' @return A data.frame of sets ordered by size and mean rank, with their
#'   scores. When no set of a requested size passes the screen, a message
#'   says at which filter the sets of that size were lost, and the
#'   data.frame has no rows for it.
#' @export
#' @examples
#' # see ?select_variables
best_sets <- function(x, n = 5, size = NULL, pareto_only = FALSE) {
  if (!inherits(x, "var_selection")) {
    stop("`x` must come from select_variables().", call. = FALSE)
  }
  r <- x$sets
  if (is.null(r)) {
    message("No set passes the screen. ", why_no_sets(x, x$counts$size))
    return(invisible(NULL))
  }
  cols <- c("set", "n_vars", "rank", "mean_rank", "pareto",
            names(x$settings$criteria), "worst_maxr", "regional_maxr",
            "worst_region")
  if (all(is.na(r$worst_region))) r$worst_region <- r$regional_maxr <- NULL
  if (!is.null(size)) {
    none <- setdiff(size, r$n_vars)
    if (length(none)) {
      message("No set of ", paste(none, collapse = ", "), " variables passes ",
              "the screen. ", why_no_sets(x, none), " Sizes with passing ",
              "sets: ", paste(sort(unique(r$n_vars)), collapse = ", "), ".")
    }
    r <- r[r$n_vars %in% size, , drop = FALSE]
  }
  if (pareto_only) r <- r[r$pareto, , drop = FALSE]
  r <- if (nrow(r)) do.call(rbind, lapply(split(r, r$n_vars), utils::head, n))
  else r
  r <- r[intersect(unique(cols), names(r))]
  rownames(r) <- NULL
  r
}

#' @rdname kept
#' @export
kept.var_selection <- function(x) {
  b <- suggested_set(x$sets)
  if (is.null(b)) {
    stop("The selection holds no set of variables.", call. = FALSE)
  }
  strsplit(b$set, " ")[[1]]
}

# The set suggested by a selection: the best one of the largest size in a
# table of sets, which holds the sets that pass, best first within a size;
# NULL without any (internal)
suggested_set <- function(sets) {
  if (is.null(sets) || !nrow(sets)) return(NULL)
  sets[which(sets$n_vars == max(sets$n_vars))[1], , drop = FALSE]
}

#' @rdname kept
#' @export
removed.var_selection <- function(x) {
  setdiff(as.character(x$variables$variable), kept(x))
}

# Layer names of the composite variables flagged in climate_index_table()
# (bio8, bio9, bio18, bio19 in any common spelling, prec_warm_share and
# heat_rain_sync, also under their former names sri and synchronicity)
# (internal)
flagged_names <- function(vars) {
  bio <- grepl("(^|[_.-])bio_?0?(8|9|18|19)([_.-]|$)", vars,
               ignore.case = TRUE)
  own <- grepl(paste0("(^|[_.-])(prec_warm_share|heat_rain_sync|sri|",
                      "synchronicity)([_.-]|$)"), vars)
  vars[bio | own]
}

# A message when a weighted seasonal index of climate_indices() cannot share
# a set with bio1 or bio12, of which it is the annual mean plus a synchrony
# term; its departure form keeps only that term (internal). `p`: the
# incompatible pairs (var1, var2, max_abs).
weighted_collinear_note <- function(p) {
  if (!nrow(p)) return(invisible(character(0)))
  base <- c(temp_wet_weighted = "1", temp_dry_weighted = "1",
            prec_warm_weighted = "12", prec_cold_weighted = "12")
  is_bio <- function(v, b) {
    grepl(paste0("(^|[_.-])bio_?0?", b, "([_.-]|$)"), v, ignore.case = TRUE)
  }
  has <- function(v, a) grepl(paste0("(^|[_.-])", a, "([_.-]|$)"), v)
  hit <- character(0)
  for (i in seq_len(nrow(p))) {
    for (a in names(base)) {
      w <- if (has(p$var1[i], a)) p$var2[i] else
        if (has(p$var2[i], a)) p$var1[i] else NA_character_
      if (!is.na(w) && is_bio(w, base[[a]])) {
        hit <- c(hit, sprintf("%s with %s (|rho| = %.2f; use %s)", a, w,
                              p$max_abs[i], sub("_weighted$", "_departure",
                                                a)))
      }
    }
  }
  if (length(hit)) {
    message("Too correlated to share a set: ", paste(hit, collapse = "; "),
            ". Each weighted seasonal index is the annual mean (bio1 or ",
            "bio12) plus a temperature-precipitation synchrony term; its ",
            "departure form keeps only that term and can stand beside bio1 ",
            "and bio12 (see ?climate_indices).")
  }
  invisible(hit)
}

# All sets of k variables whose pairs are all compatible: the k-cliques of
# the compatibility graph (internal). Depth-first extension with candidates
# compatible with every member, so incompatible sets are never visited.
# Returns a k x n matrix of variable indices, or NULL above `limit` sets.
compatible_sets <- function(Cmp, k, limit) {
  n <- nrow(Cmp)
  if (k > n) return(matrix(integer(0), nrow = k, ncol = 0))
  if (k == 1) return(matrix(seq_len(n), nrow = 1))
  out <- vector("list", 1024)
  m <- 0L
  grow <- function(set, cand) {
    if (length(set) == k) {
      m <<- m + 1L
      if (m > limit) stop("compatible_sets_limit")
      if (m > length(out)) length(out) <<- 2 * length(out)
      out[[m]] <<- set
      return(invisible())
    }
    need <- k - length(set)
    for (i in seq_along(cand)) {
      if (length(cand) - i + 1 < need) break
      v <- cand[i]
      rest <- cand[-seq_len(i)]
      grow(c(set, v), rest[Cmp[v, rest]])
    }
  }
  res <- tryCatch({
    grow(integer(0), seq_len(n))
    TRUE
  }, error = function(e) {
    if (identical(conditionMessage(e), "compatible_sets_limit")) FALSE else
      stop(e)
  })
  if (!res) return(NULL)
  if (!m) return(matrix(integer(0), nrow = k, ncol = 0))
  matrix(unlist(out[seq_len(m)]), nrow = k)
}

