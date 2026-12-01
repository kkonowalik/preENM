# Validation of the linking-distance M (review item R11)
#
# Synthetic ranges with a known accessible area. Landscape "near": A and B
# are 50 km apart (mutually accessible for a species dispersing 30 km, so
# one accessible unit). Landscape "far": A and B are 120 km apart, beyond
# twice the dispersal distance, so two units. Population C is 400 km away
# in both (a separate unit). The
# true accessible area is the union of the population ranges buffered by
# the dispersal distance. Records are drawn under three sampling designs
# and delimit_m() is run on each replicate. Measures: does M separate C,
# does it join A and B (as linked clusters and as parts of the M polygon),
# and how much does it overlap the true area (Jaccard index of areas)?
#
# Recording effort (the `effort` argument): without it; with the whole
# landscape recorded evenly by a target group ("gap recorded": a gap
# without records is real); the same with links shorter than 80 km (more
# than twice the dispersal distance, as if known) left untested; and with only the
# populations recorded ("gap not recorded": a gap may be a sampling gap).
#
# Run from the package root: Rscript validation/validate_m.R

suppressMessages(devtools::load_all(quiet = TRUE))
crs <- "EPSG:3035"
ell <- function(cx, cy, a, b) {
  t <- seq(0, 2 * pi, length.out = 120)
  sf::st_polygon(list(cbind(cx + a * cos(t), cy + b * sin(t))[c(1:120, 1), ]))
}
disp <- 30e3
landscape <- function(gap) {
  A <- ell(4.0e6, 3.0e6, 150e3, 90e3)
  B <- ell(4.0e6 + 150e3 + gap + 60e3, 3.0e6, 60e3, 60e3)
  C <- ell(4.0e6 + 150e3 + 400e3 + 260e3, 3.0e6, 70e3, 50e3)
  pops <- sf::st_sfc(A, B, C, crs = crs)
  list(A = A, B = B, C = C, pops = pops,
       truth = sf::st_union(sf::st_buffer(pops, disp)),
       joined = gap <= 2 * disp)
}
lands <- list(near = landscape(50e3), far = landscape(120e3))
draw <- function(poly, n) {
  p <- sf::st_sample(sf::st_sfc(poly, crs = crs), n)
  as.data.frame(sf::st_coordinates(p))
}
designs <- list(even = c(A = 200, B = 60, C = 50),
                uneven = c(A = 280, B = 15, C = 15),
                sparse = c(A = 40, B = 12, C = 10))
n_rep <- 20
efforts <- function(L0) {
  r <- terra::rast(xmin = 3.6e6, xmax = 5.3e6, ymin = 2.7e6, ymax = 3.3e6,
                   res = 5000, crs = crs)
  inside <- terra::rasterize(terra::vect(L0$pops), r, touches = TRUE,
                             background = 0)
  even <- terra::rast(r, vals = 1)
  list(none = list(effort = NULL),
       `gap recorded` = list(effort = even),
       `gap recorded, min 80 km` = list(effort = even, effort_min_km = 80),
       `gap not recorded` = list(effort = inside))
}
set.seed(1)
res <- do.call(rbind, lapply(names(lands), function(ln) {
 L0 <- lands[[ln]]
 A <- L0$A; B <- L0$B; C <- L0$C; pops <- L0$pops; truth <- L0$truth
 do.call(rbind, lapply(names(designs), function(dn) {
  n <- designs[[dn]]
  do.call(rbind, lapply(seq_len(n_rep), function(r) {
    pts <- rbind(cbind(draw(A, n["A"]), pop = "A"),
                 cbind(draw(B, n["B"]), pop = "B"),
                 cbind(draw(C, n["C"]), pop = "C"))
    names(pts)[1:2] <- c("x", "y")
    EF <- efforts(L0)
    do.call(rbind, lapply(names(EF), function(en) {
    m <- tryCatch(suppressMessages(suppressWarnings(
      do.call(delimit_m, c(list(pts, link_search = c(20, 600), thin_km = 5,
                                crs = crs, coords = c("x", "y"),
                                points_crs = crs), EF[[en]])))),
      error = function(e) NULL)
    if (is.null(m)) {
      return(data.frame(landscape = ln, design = dn, effort = en, rep = r,
                        L = NA, C_separate = NA, AB_correct = NA,
                        AB_correct_m = NA, jaccard = NA))
    }
    th <- m$points
    pp <- sf::st_as_sf(th, coords = c("x", "y"), crs = sf::st_crs(m$m))
    pop <- vapply(seq_len(nrow(pp)), function(i) {
      w <- which(lengths(sf::st_intersects(
        sf::st_transform(pops, sf::st_crs(m$m)), pp[i, ])) > 0)
      if (length(w)) c("A", "B", "C")[w[1]] else NA_character_
    }, character(1))
    cl <- th$cluster
    cA <- unique(cl[pop %in% "A"]); cB <- unique(cl[pop %in% "B"])
    cC <- unique(cl[pop %in% "C"])
    mm <- sf::st_transform(sf::st_union(m$m), crs)
    inter <- as.numeric(sf::st_area(sf::st_intersection(mm, truth)))
    uni <- as.numeric(sf::st_area(sf::st_union(mm, truth)))
    joined <- length(intersect(cA, cB)) > 0 &&
      length(unique(c(cA, cB))) == 1
    # joined in the M polygon: A and B in the same polygon part
    parts <- sf::st_cast(sf::st_transform(m$m, crs), "POLYGON")
    part_of <- function(poly) {
      unique(unlist(sf::st_intersects(sf::st_centroid(sf::st_sfc(poly,
                                                     crs = crs)), parts)))
    }
    joined_m <- length(intersect(part_of(A), part_of(B))) > 0
    data.frame(landscape = ln, design = dn, effort = en, rep = r,
               L = m$linking$L, C_separate = !any(cC %in% c(cA, cB)),
               AB_correct = joined == L0$joined,
               AB_correct_m = joined_m == L0$joined,
               jaccard = if (length(inter)) inter / uni else 0)
    }))
  }))
 }))
}))
summ <- do.call(rbind, lapply(split(res, paste(res$landscape, res$design,
                                              res$effort)),
                              function(d) {
  data.frame(landscape = d$landscape[1], design = d$design[1],
             effort = d$effort[1],
             runs = nrow(d), failed = sum(is.na(d$L)),
             median_L_km = stats::median(d$L, na.rm = TRUE),
             C_separate = mean(d$C_separate, na.rm = TRUE),
             AB_correct = mean(d$AB_correct, na.rm = TRUE),
             AB_correct_m = mean(d$AB_correct_m, na.rm = TRUE),
             median_jaccard = stats::median(d$jaccard, na.rm = TRUE))
}))
summ <- summ[order(match(summ$landscape, names(lands)),
                   match(summ$design, names(designs)),
                   match(summ$effort, c("none", "gap recorded",
                                        "gap recorded, min 80 km",
                                        "gap not recorded"))), ]
out <- c("# Validation: linking-distance M (R11)", "",
         paste0("Run ", format(Sys.time(), "%Y-%m-%d"), ", preENM ",
                utils::packageVersion("preENM"), ", ", n_rep,
                " replicates per design. Dispersal 30 km. Landscape near: ",
                "A and B 50 km apart (one accessible unit); far: 120 km ",
                "apart (two units). C is 400 km away in both (separate). ",
                "\"A/B correct\" = joined in near, separate in far, as ",
                "clusters linked at L and as parts of the M polygon. ",
                "Effort: none; gap recorded (whole landscape recorded ",
                "evenly); the same with effort_min_km = 80 (links shorter ",
                "than 80 km not tested: records across a gap the species ", "crosses lie farther apart than its edges); gap not ",
                "recorded (only the populations recorded)."),
         "", "| landscape | design | records A/B/C | effort | failed | median L (km) | C separated | A/B correct (clusters) | A/B correct (M polygon) | median Jaccard with true area |",
         "|---|---|---|---|---|---|---|---|---|---|",
         sprintf("| %s | %s | %s | %s | %d | %.0f | %.0f%% | %.0f%% | %.0f%% | %.2f |",
                 summ$landscape, summ$design,
                 vapply(designs[summ$design], paste, "", collapse = "/"),
                 summ$effort, summ$failed, summ$median_L_km,
                 100 * summ$C_separate, 100 * summ$AB_correct,
                 100 * summ$AB_correct_m, summ$median_jaccard),
         "", "Reading: L follows the spacing of the records, not dispersal; M",
         "separates populations when their gap is clearly longer than the",
         "links within them, whatever the true dispersal distance.")
writeLines(out, "validation/results/validate_m.md")
cat(out, sep = "\n")
