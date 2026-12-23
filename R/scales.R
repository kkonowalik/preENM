# The scale of predictions (0-1, 0-100, 0-1000), shared by every function
# with a `rescale` argument (internal; see the section "Prediction scales" of
# ?extract_predictions). Three rules hold everywhere:
# * different models may be on different scales, so each model is judged alone;
# * predictions of ONE model (its periods, scenarios, replicates, null sets,
#   new data) are on one scale, so they are judged together, from the largest
#   value of all of them. Judged apart, a 0-1000 map of a poor future with a
#   maximum of 90 would be taken for 0-100 and look ten times too good.

# * a threshold may be given on 0-1, as thresholds() writes it, or on the
#   model's own scale: it is judged from its size (scale_threshold()).

# Largest value still read as the 0-1 scale: regressions and interpolated maps
# can go somewhat above 1 (preENM default, not from the literature)
scale_tolerance <- 1.5

# Scale for a smallest and a largest value (internal): 1, 100 or 1000; NA
# when it cannot be told (negative values, or larger than 1000, e.g. raw
# Maxent output)
guess_scale <- function(lo, hi) {
  if (is.na(lo) || is.na(hi) || lo < 0) return(NA_real_)
  hi <- hi * (1 - 1e-6)                     # rounding of float rasters
  if (hi <= scale_tolerance) 1 else if (hi <= 100) 100 else
    if (hi <= 1000) 1000 else NA_real_
}

# Thresholds of one model on the scale of its rescaled predictions (internal).
# `divisor` is what the predictions were divided by. The thresholds of one
# model are judged together, from the largest: above the 0-1 scale they are on
# the scale of the model and are divided like its predictions, otherwise they
# are on 0-1 already, as thresholds() writes them.
scale_threshold <- function(t, divisor) {
  divisor <- unname(divisor)[1]
  if (is.null(t) || !is.numeric(t) || is.na(divisor) || divisor == 1) {
    return(t)
  }
  top <- finite_range(t)[2]
  if (is.na(top) || top <= scale_tolerance) t else t / divisor
}

# One map on the 0-1 scale (internal), for the functions that set it against a
# threshold: the raster and its divisor
one_scale <- function(r, rescale = TRUE) {
  h <- harmonise_scales(stats::setNames(list(numeric(0)), names(r)[1]),
                        rescale, "prediction raster", group = "all",
                        ranges = layer_ranges(r[[1]], compute = TRUE))
  div <- unname(h$divisor)[1]
  if (div != 1) r <- r[[1]] / div
  list(raster = r, divisor = div)
}

# Smallest and largest finite value (internal)
finite_range <- function(v) {
  v <- v[is.finite(v)]
  if (length(v)) range(v) else c(NA_real_, NA_real_)
}

# Smallest and largest value of every layer (internal): a matrix with the
# columns min and max, one row per layer. Values stored with the raster are
# used; with compute = TRUE unknown ones are computed by terra, block by
# block, otherwise they are NA.
layer_ranges <- function(r, compute = FALSE) {
  out <- matrix(NA_real_, terra::nlyr(r), 2,
                dimnames = list(names(r), c("min", "max")))
  known <- terra::hasMinMax(r)
  if (compute && !all(known)) {
    out[] <- as.matrix(terra::global(r, c("min", "max"), na.rm = TRUE))
  } else if (any(known)) {
    out[known, ] <- t(terra::minmax(r[[which(known)]]))
  }
  out[!is.finite(out)] <- NA_real_
  out
}

# Scale of each model's predictions (internal), judged from the largest value.
# `ranges` (from layer_ranges()) adds what is known beyond the values given,
# e.g. when these are a sample of the cells.
prediction_scales <- function(preds, ranges = NULL) {
  do.call(rbind, lapply(seq_along(preds), function(i) {
    r <- finite_range(preds[[i]])
    if (!is.null(ranges)) r <- finite_range(c(r, ranges[i, ]))
    data.frame(model = names(preds)[i], min = r[1], max = r[2],
               scale = guess_scale(r[1], r[2]), stringsAsFactors = FALSE)
  }))
}

# Check the `rescale` argument (internal): TRUE, FALSE, or the scale stated by
# the user as one number for all, one per model or layer in their order, or
# named by them. Returns a logical or a named vector of divisors.
check_rescale <- function(rescale, models) {
  if (is.logical(rescale) && length(rescale) == 1 && !is.na(rescale)) {
    return(rescale)
  }
  if (!is.numeric(rescale) || !length(rescale) || any(!is.finite(rescale)) ||
      any(rescale <= 0)) {
    stop("`rescale` must be TRUE, FALSE, or the scale of the predictions: ",
         "the value that means 1, e.g. 1, 100 or 1000.", call. = FALSE)
  }
  if (is.null(names(rescale))) {
    if (!length(rescale) %in% c(1, length(models))) {
      stop("`rescale` needs one number, or one for each of: ",
           some_names(models), ".", call. = FALSE)
    }
    return(stats::setNames(rep_len(as.numeric(rescale), length(models)),
                           models))
  }
  miss <- setdiff(models, names(rescale))
  if (length(miss)) {
    stop("`rescale` with names needs a value for each of: ",
         some_names(models), " (missing: ", some_names(miss), ").",
         call. = FALSE)
  }
  stats::setNames(as.numeric(rescale[models]), models)
}

# The first names of a list, for messages (internal)
some_names <- function(v, n = 8) {
  v <- as.character(v)
  if (length(v) > n) v <- c(v[seq_len(n)], paste(length(v) - n, "more"))
  paste(v, collapse = ", ")
}

# Check, and with rescale = TRUE harmonise, the scales of several predictions
# (internal). `preds` is a named list (or data.frame) of numeric vectors, or
# of values sampled from rasters. `group` says which of them come from one
# model and so share one scale (one value per element, or a single value for
# all; NULL = each is a model of its own). Returns the divisor of each element
# (1 = keep) and the scale table; messages and warnings explain what was
# found.
harmonise_scales <- function(preds, rescale = TRUE, what = "predictions",
                             group = NULL, ranges = NULL) {
  sc <- prediction_scales(preds, ranges)
  rescale <- check_rescale(rescale, sc$model)
  num <- function(v) signif(v, 3)
  if (is.numeric(rescale)) {
    over <- !is.na(sc$max) & sc$max > scale_tolerance * rescale
    if (any(over)) {
      warning("The ", what, " of ",
              some_names(paste0(sc$model, " (max ", num(sc$max), ")")[over]),
              " exceed the scale given in `rescale` (",
              paste(unique(rescale[over]), collapse = ", "), ").",
              call. = FALSE)
    }
    sc$scale <- unname(rescale)
    sc$divided_by <- unname(rescale)
    return(list(divisor = rescale, table = sc))
  }
  one_each <- is.null(group)
  group <- if (one_each) sc$model else rep_len(as.character(group), nrow(sc))
  own <- sc$scale
  top <- sc$max
  for (g in unique(group)) {
    i <- group == g
    r <- finite_range(c(sc$min[i], sc$max[i]))
    sc$scale[i] <- guess_scale(r[1], r[2])
    top[i] <- r[2]
  }
  div <- stats::setNames(rep(1, nrow(sc)), sc$model)
  first <- !duplicated(group)               # one label per model
  single <- !one_each && sum(first) == 1    # one model: no label needed
  of <- function(k) if (single) "" else paste0(" of ", some_names(group[k]))
  known <- !is.na(sc$scale)
  wide <- first & known & sc$scale > 1
  if (any(wide)) {
    lab <- paste0("0-", sc$scale, ", max ", num(top))
    lab <- if (single) paste0(" (", lab[wide], ")") else
      paste0(" of ", some_names(paste0(group, " (", lab, ")")[wide]))
    if (rescale) {
      div[known] <- sc$scale[known]
      message("The ", what, lab, " are not on the 0-1 scale; they were ",
              "divided by ", paste(unique(sc$scale[wide]), collapse = " or "),
              " to the 0-1 scale",
              if (!one_each) ", one scale for all layers of a model",
              ". Check that this is right: a number (1, 100 or 1000) for ",
              "`rescale` states the scale, rescale = FALSE keeps the ",
              "original values.")
    } else {
      warning("The ", what, lab, " are not on the 0-1 scale",
              if (one_each && any(sc$scale %in% 1))
                ", unlike those of the other models", ". Metrics such as ",
              "MAE, and ensembles, are then not comparable; use ",
              "rescale = TRUE or rescale them yourself.", call. = FALSE)
    }
  }
  if (rescale) {
    # doubtful guesses
    low <- known & sc$scale > 1 & own %in% 1
    if (any(low)) {
      warning("The largest value of ", some_names(sc$model[low]), " is ",
              some_names(num(sc$max[low])), ", while other ", what,
              " of the same model reach ",
              some_names(unique(num(top[low]))), ". All were taken for one ",
              "scale and divided by ", some_names(unique(sc$scale[low])),
              ". If the former are already on 0-1, bring all to one scale ",
              "first, or give the scale of each in `rescale`, e.g. c(1, 100).",
              call. = FALSE)
    }
    s100 <- first & sc$scale %in% 100
    s1000 <- first & sc$scale %in% 1000
    if (any(s100) && any(s1000)) {
      warning("The ", what, of(s100), " were taken for 0-100 and those",
              of(s1000), " for 0-1000. If all are on 0-1000 (as biomod2 ",
              "writes), the former are now ten times too high: use ",
              "rescale = 1000.", call. = FALSE)
    }
    above <- first & sc$scale %in% 1 & !is.na(top) & top > 1 + 1e-6
    if (any(above)) {
      message("The largest value", of(above), " is ",
              some_names(num(top[above])), ": above 1, but up to ",
              scale_tolerance, " is taken for the 0-1 scale (a preENM ",
              "default) and kept. Use rescale = 100 if it is on 0-100.")
    }
  }
  if (any(first & !known)) {
    warning("The scale of the ", what, of(first & !known),
            " cannot be recognised (negative values or larger than 1000, ",
            "e.g. raw Maxent output); they were left as they are. Use ",
            "probability-like output (e.g. Maxent cloglog) on the 0-1 scale.",
            call. = FALSE)
  }
  sc$divided_by <- unname(div)
  list(divisor = div, table = sc)
}

# Apply harmonise_scales() to the prediction columns of a table (internal).
# A table of extract_predictions() remembers which models it has already
# divided; these are not divided again.
rescale_table <- function(tab, rescale = TRUE, what = "predictions",
                          ranges = NULL) {
  mods <- setdiff(names(tab), "obs")
  rescale <- check_rescale(rescale, mods)
  done <- scaled_before(tab, mods)
  old <- attr(tab, "scales")
  todo <- which(!mods %in% names(done))
  new <- NULL
  if (length(todo)) {
    h <- harmonise_scales(as.list(tab[mods[todo]]),
                          if (is.numeric(rescale)) rescale[todo] else rescale,
                          what, ranges = if (!is.null(ranges))
                            ranges[todo, , drop = FALSE])
    for (m in mods[todo]) {
      if (h$divisor[[m]] != 1) tab[[m]] <- tab[[m]] / h$divisor[[m]]
    }
    new <- h$table
  }
  if (length(done)) new <- rbind(new, old[old$model %in% names(done), ])
  new <- new[match(mods, new$model), , drop = FALSE]
  rownames(new) <- NULL
  attr(tab, "scales") <- new
  tab
}

# Models of a table that extract_predictions() has already brought to 0-1, as
# named divisors (internal)
scaled_before <- function(tab, models) {
  s <- attr(tab, "scales")
  if (!is.data.frame(s)) return(stats::setNames(numeric(0), character(0)))
  s <- s[s$model %in% models & s$divided_by != 1, , drop = FALSE]
  ok <- vapply(s$model, function(m) {
    isTRUE(finite_range(tab[[m]])[2] <= scale_tolerance)
  }, logical(1))
  stats::setNames(s$divided_by, s$model)[ok]
}

# Divisors of two sets of predictions of one model (internal): `ref` (the
# evaluation points or fitting records) and `new` (the pool or the map), given
# as value ranges. Above 0-1 both are raw output and are judged together. A
# `ref` on 0-1 may have been rescaled before, so `new` may still be raw: it is
# then divided by the divisor remembered in `before` (NULL if unknown), or
# judged alone.
paired_divisors <- function(ref, new, rescale = TRUE, before = NULL,
                            what_ref = "predictions", what_new = "new data",
                            model = "model") {
  nm <- stats::setNames
  ref <- finite_range(ref)
  new <- finite_range(new)
  rescale <- check_rescale(rescale, model)
  if (isFALSE(rescale)) {
    harmonise_scales(nm(list(ref), model), FALSE, what_ref)
    return(c(ref = 1, new = 1))
  }
  raw <- is.null(before) && !is.na(ref[2]) && ref[2] > scale_tolerance
  new_raw <- !is.na(new[2]) && new[2] > scale_tolerance
  if (is.numeric(rescale)) {
    d <- harmonise_scales(nm(list(c(ref, new)), model), rescale,
                          what_ref)$divisor[[1]]
    # already brought to 0-1 when only the new values are above it
    return(c(ref = if (!is.null(before) || (!raw && new_raw)) 1 else d,
             new = d))
  }
  if (raw) {
    d <- harmonise_scales(nm(list(c(ref, new)), model), TRUE,
                          what_ref)$divisor[[1]]
    if (d > 1 && !is.na(new[2]) && !new_raw) {
      warning("The ", what_new, " (max ", signif(new[2], 3), ") have no ",
              "value above ", scale_tolerance, ", while the ", what_ref,
              " are on 0-", d, "; they were read on the same scale and ",
              "divided by ", d, ". If they are already on 0-1, bring both to ",
              "one scale first.", call. = FALSE)
    }
    return(c(ref = d, new = d))
  }
  if (!new_raw) {
    harmonise_scales(nm(list(ref), model), TRUE, what_ref)
    return(c(ref = 1, new = 1))
  }
  if (!is.null(before) && new[2] <= scale_tolerance * before) {
    return(c(ref = 1, new = before))
  }
  c(ref = 1, new = harmonise_scales(nm(list(new), model), TRUE,
                                    what_new)$divisor[[1]])
}
