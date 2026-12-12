#' Function to calculate the noise threshold for a given expression matrix and parameters
#' @description This function is used to calculate the noise threshold for a given expression matrix.
#' It uses as input an expression profile, or just an expression matrix for a simple calculation based on density.
#' All approaches return thresholds on the original raw expression scale (applying exact
#' inverse \eqn{2^x - 1} for \eqn{\log_2(c + 1)} curves, and inverting RPM / quantile
#' normalisation back to per-sample raw-count units). Samples whose similarity curves
#' cannot be estimated (all-NA / unusable libraries) return \code{NA_real_} rather than \code{0}.
#' @param expression either an expression summary (as calculated by
#' \code{\link{calculate_expression_similarity_counts}} or \code{\link{calculate_expression_similarity_transcript}}),
#' which should be a list with 3 slots: \code{expression.matrix}, \code{expression.levels},
#' \code{expression.levels.similarity}; alternatively, just an expression matrix (only density based
#' methods are available for the latter case)
#' @param similarity.threshold similarity (correlation or transformed distance) threshold to be used
#' to find corresponding noise threshold; the default, 0.25 is usually suitable for the
#' Pearson correlation (the default similarity measure)
#' @param method.chosen method to use to obtain a vector of noise thresholds,
#' must be one of \code{\link{get_methods_calculate_noise_threshold}}; defaults to Boxplot-IQR
#' @param binsize size of each bin in the boxplot methods; defaults to 0.1 (on a log-scale)
#' @param minimum.observations.per.bin minimum number of observations allowed in each bin of the boxplot;
#' if a bin has fewer observations, it is merged with the one to its left; default is calculated as:
#' \code{ceiling(number of observations / number of bins / 10)}
#' @param ... arguments passed on to other methods
#' @return The output is a numeric vector of raw-scale noise thresholds (one per sample, or
#' a single scalar for unnormalised density estimation), with \code{NA_real_} for failed/unusable samples.
#' @seealso \code{\link{calculate_noise_threshold_method_statistics}}
#' @export
#' @examples
#' expression.summary <- calculate_expression_similarity_counts(
#'     expression.matrix = matrix(1:100, ncol = 5),
#'     similarity.measure = "correlation_pearson",
#'     n.elements.per.window = 3)
#' calculate_noise_threshold(expression.summary)
calculate_noise_threshold <- function(
  expression,
  similarity.threshold = 0.25,
  method.chosen = "Boxplot-IQR",
  binsize = 0.1,
  minimum.observations.per.bin = NULL,
  ...
) {
  curves <- noisyr::calculate_noise_threshold_curves(
    expression = expression,
    method.chosen = method.chosen,
    binsize = binsize,
    minimum.observations.per.bin = minimum.observations.per.bin
  )
  base::message("Calculating noise thresholds for ", curves$n.samples, " samples...")
  base::message("    similarity.threshold = ", similarity.threshold)
  base::message("    method.chosen = ", method.chosen)
  return(noisyr::noise_thresholds_from_curves(curves, similarity.threshold))
}

#' Precompute the similarity-independent part of a noise threshold method
#' @description The noise threshold calculation has two parts: an expensive one that only
#' depends on the expression summary and the method (density estimation, loess fits,
#' binning for the boxplots), and a cheap one that reads off the threshold for a given
#' similarity threshold. Density-based methods are evaluated independently of sliding
#' correlation curves and map RPM/quantile-normalised thresholds back to per-sample
#' raw-count units.
#' @inheritParams calculate_noise_threshold
#' @return A list of class \code{noisyr_threshold_curves}, holding per-sample curves,
#' raw-scale normalisation inverses, and \code{sample.status}.
#' @seealso \code{\link{calculate_noise_threshold}}
#' @export
#' @examples
#' expression.summary <- calculate_expression_similarity_counts(
#'     expression.matrix = matrix(1:100, ncol = 5),
#'     similarity.measure = "correlation_pearson",
#'     n.elements.per.window = 3)
#' curves <- calculate_noise_threshold_curves(expression.summary)
#' noise_thresholds_from_curves(curves, 0.25)
calculate_noise_threshold_curves <- function(
  expression,
  method.chosen = "Boxplot-IQR",
  binsize = 0.1,
  minimum.observations.per.bin = NULL,
  ...
) {
  if (base::is.matrix(expression) || base::inherits(expression, "Matrix") || base::inherits(expression, "DelayedArray")) {
    expression.matrix <- if (base::is.matrix(expression)) expression else base::as.matrix(expression)
    expression.levels <- NULL
    expression.levels.similarity <- NULL
  } else if (base::is.list(expression) &&
             base::identical(base::names(expression),
                             base::c("expression.matrix",
                                     "expression.levels",
                                     "expression.levels.similarity"))) {
    expression.matrix <- expression$expression.matrix
    if (!base::is.matrix(expression.matrix)) {
      expression.matrix <- base::as.matrix(expression.matrix)
    }
    expression.levels <- expression$expression.levels
    expression.levels.similarity <- expression$expression.levels.similarity
  } else {
    base::stop("Please provide an expression.matrix or an expression.summary list")
  }

  if (!(method.chosen %in% noisyr::get_methods_calculate_noise_threshold())) {
    base::stop("Please provide a method from get_methods_calculate_noise_threshold()")
  }
  parts <- base::strsplit(method.chosen, "-")[[1L]]
  approach <- parts[1L]
  method <- parts[2L]
  if (approach != "Density_based" && base::is.null(expression.levels)) {
    base::stop("Only density based methods are available for a simple matrix input")
  }

  n.samples <- if (!base::is.null(expression.levels)) base::ncol(expression.levels) else base::ncol(expression.matrix)
  sample.names <- base::colnames(expression.matrix)
  curves <- base::list(
    method.chosen = method.chosen,
    approach = approach,
    method = method,
    n.samples = n.samples,
    sample.names = sample.names,
    sample.status = base::rep("ok", n.samples),
    all.na = FALSE
  )
  base::class(curves) <- "noisyr_threshold_curves"

  # E4: Dispatch density-based methods BEFORE checking sliding-correlation similarity NAs!
  if (approach == "Density_based") {
    raw.mat <- expression.matrix
    if (method == "RPM_normalisation") {
      cs <- base::colSums(raw.mat, na.rm = TRUE)
      non.const <- base::vapply(base::seq_len(n.samples), function(j) {
        v <- base::as.numeric(raw.mat[, j])
        v <- v[base::is.finite(v)]
        base::length(v) >= 2L && base::min(v) != base::max(v)
      }, base::logical(1))
      pos <- base::is.finite(cs) & (cs > 0) & non.const
      if (!base::any(pos)) {
        curves$all.na <- TRUE
        curves$sample.status <- base::rep("failed", n.samples)
        curves$fixed <- base::rep(NA_real_, n.samples)
        return(curves)
      }
      med.cs <- stats::median(cs[pos])
      norm.mat <- base::sweep(raw.mat[, pos, drop = FALSE], 2L, cs[pos], "/") * med.cs
      t.norm <- noisyr::calculate_first_minimum_density(norm.mat)
      # E2: Map normalised RPM threshold back to per-sample raw-count units T_j = T' * L_j / L_median!
      raw.thr <- base::rep(NA_real_, n.samples)
      raw.thr[pos] <- t.norm * (cs[pos] / med.cs)
      if (!base::is.null(sample.names)) base::names(raw.thr) <- sample.names
      curves$sample.status[!pos] <- "failed"
      curves$norm.threshold <- t.norm
      curves$library.sizes <- cs
      curves$median.library.size <- med.cs
      curves$fixed <- raw.thr
    } else if (method == "Quantile_normalisation") {
      qn.mat <- .quantile_normalise(raw.mat)
      t.norm <- noisyr::calculate_first_minimum_density(qn.mat)
      # E2: Exact raw-scale inverse of qn >= t.norm: if no feature reaches t.norm,
      # the raw threshold is Inf (unattainable -> 0 features pass, matching qn >= t.norm identically!).
      raw.thr <- base::rep(NA_real_, n.samples)
      for (j in base::seq_len(n.samples)) {
        rj <- base::as.numeric(raw.mat[, j])
        qj <- base::as.numeric(qn.mat[, j])
        ok <- base::is.finite(rj) & base::is.finite(qj)
        if (!base::any(ok) || base::min(rj[ok]) == base::max(rj[ok])) {
          curves$sample.status[j] <- "failed"
          next
        }
        if (t.norm <= 0) {
          raw.thr[j] <- 0
        } else {
          ge <- ok & (qj >= t.norm)
          raw.thr[j] <- if (base::any(ge)) base::min(rj[ge]) else Inf
        }
      }
      if (!base::is.null(sample.names)) base::names(raw.thr) <- sample.names
      curves$norm.threshold <- t.norm
      curves$fixed <- raw.thr
    } else {
      # Density_based-No_normalisation: per-sample vector isolating failed/constant columns as NA (fixes E3!)
      usable <- base::vapply(base::seq_len(n.samples), function(j) {
        v <- base::as.numeric(raw.mat[, j])
        v <- v[base::is.finite(v)]
        base::length(v) >= 2L && base::min(v) != base::max(v)
      }, base::logical(1))
      if (!base::any(usable)) {
        curves$all.na <- TRUE
        curves$sample.status <- base::rep("failed", n.samples)
        curves$fixed <- base::rep(NA_real_, n.samples)
        if (!base::is.null(sample.names)) base::names(curves$fixed) <- sample.names
        return(curves)
      }
      curves$sample.status[!usable] <- "failed"
      t.raw <- noisyr::calculate_first_minimum_density(raw.mat[, usable, drop = FALSE])
      raw.thr <- base::rep(NA_real_, n.samples)
      raw.thr[usable] <- t.raw
      if (!base::is.null(sample.names)) base::names(raw.thr) <- sample.names
      curves$fixed <- raw.thr
    }
    return(curves)
  }

  # Non-density approaches require non-NA similarity values (preserving +Inf from reciprocal distance!)
  if (!base::is.null(expression.levels.similarity) &&
      base::all(base::is.na(expression.levels.similarity) | base::is.nan(expression.levels.similarity))) {
    curves$all.na <- TRUE
    curves$sample.status <- base::rep("failed", n.samples)
    return(curves)
  }

  # Line_plot (optionally loess-smoothed on log2(x+1))
  if (approach == "Line_plot") {
    span <- base::switch(
      method,
      "No_smoothing" = NULL,
      "loess10_smoothing" = 0.10,
      "loess25_smoothing" = 0.25,
      "loess50_smoothing" = 0.50
    )
    curves$by.sample <- base::lapply(base::seq_len(curves$n.samples), function(j) {
      xj <- expression.levels[, j]
      yj <- expression.levels.similarity[, j]
      # Keep +Inf (exact-match reciprocal distance) as valid high similarity (fixes E6!)
      ok <- base::is.finite(xj) & !base::is.na(yj) & !base::is.nan(yj) & (yj != -Inf)
      if (!base::any(ok)) {
        curves$sample.status[j] <<- "failed"
        return(base::list(x = base::numeric(0), y = base::numeric(0), all.na = TRUE))
      }
      if (base::is.null(span)) {
        return(base::list(x = xj[ok], y = yj[ok], all.na = FALSE))
      }
      fin <- ok & base::is.finite(yj)
      if (base::sum(fin) < 4L || base::length(base::unique(xj[fin])) < 3L) {
        return(base::list(x = xj[ok], y = yj[ok], all.na = FALSE))
      }
      loessMod <- base::tryCatch(
        base::suppressWarnings(stats::loess(yj[fin] ~ base::log2(base::pmax(xj[fin], 0) + 1), span = span)),
        error = function(e) NULL
      )
      if (base::is.null(loessMod)) {
        return(base::list(x = xj[ok], y = yj[ok], all.na = FALSE))
      }
      base::list(
        x = base::pmax(0, 2^base::as.vector(loessMod$x) - 1),
        y = stats::predict(loessMod),
        all.na = FALSE
      )
    })
  }

  # Boxplot: median, 25% or 5% quantile in log2(x+1) bins
  if (approach == "Boxplot") {
    max.lvl <- base::suppressWarnings(base::max(expression.levels, na.rm = TRUE))
    if (base::is.null(minimum.observations.per.bin)) {
      if (!base::is.finite(max.lvl) || max.lvl <= 0) {
        minimum.observations.per.bin <- 1L
      } else {
        minimum.observations.per.bin <- base::max(1L, base::ceiling(
          base::nrow(expression.levels) /
            (base::log2(max.lvl + 1) / binsize) / 10
        ))
      }
    }
    prob <- base::switch(method, "Median" = 1 / 2, "IQR" = 1 / 4, "Quant5" = 1 / 20)
    curves$by.sample <- base::lapply(base::seq_len(curves$n.samples), function(j) {
      xj <- expression.levels[, j]
      yj <- expression.levels.similarity[, j]
      ok <- base::is.finite(xj) & !base::is.na(yj) & !base::is.nan(yj) & (yj != -Inf)
      if (!base::any(ok)) {
        curves$sample.status[j] <<- "failed"
        return(base::list(breaks = base::c(0, 1), y = NA_real_, all.na = TRUE))
      }
      x <- base::log2(base::pmax(xj[ok], 0) + 1)
      y <- yj[ok]
      max.x <- base::max(x)
      upper <- base::max(base::ceiling(max.x), 1)
      if (upper <= max.x) upper <- upper + binsize
      breaks <- base::seq(0, upper, binsize)
      if (breaks[base::length(breaks)] <= max.x) {
        breaks <- base::c(breaks, breaks[base::length(breaks)] + binsize)
      }
      brk <- 2L
      while (brk < base::length(breaks)) {
        if (base::sum(x >= breaks[brk] & x < breaks[brk + 1L]) < minimum.observations.per.bin) {
          breaks <- breaks[-brk]
        } else {
          brk <- brk + 1L
        }
      }
      x.binned <- base::cut(x, breaks, right = FALSE, include.lowest = TRUE)
      quants <- base::vapply(base::split(y, x.binned), function(v) {
        v <- v[!base::is.na(v) & !base::is.nan(v)]
        if (base::length(v) == 0L) return(NA_real_)
        # Handle +Inf cleanly (exact-match reciprocal distance exceeds every finite threshold)
        if (base::all(v == Inf)) return(Inf)
        if (base::any(v == Inf)) {
          # Quantile with +Inf sorted at the top
          vs <- base::sort(v)
          pos <- 1 + prob * (base::length(vs) - 1)
          lo <- base::floor(pos); hi <- base::ceiling(pos)
          if (vs[lo] == Inf || vs[hi] == Inf) return(Inf)
          return(vs[lo] + (pos - lo) * (vs[hi] - vs[lo]))
        }
        stats::quantile(v, prob, na.rm = TRUE, names = FALSE)
      }, base::numeric(1))
      base::list(breaks = breaks, y = base::unname(quants), all.na = FALSE)
    })
  }

  return(curves)
}

#' Read off noise thresholds from precomputed curves
#' @description Fast second part of the noise threshold calculation; returns
#' raw-scale thresholds (exact \eqn{2^x - 1} inverse for Boxplot methods) and
#' returns \code{NA_real_} for samples whose curves could not be estimated
#' (\code{all.na = TRUE}), rather than silently returning \code{0}.
#' @param curves the output of \code{\link{calculate_noise_threshold_curves}}
#' @param similarity.threshold similarity (correlation or transformed distance) threshold
#' @return A numeric vector of raw-scale noise thresholds (or scalar for unnormalised
#' density estimation), with \code{NA_real_} for failed/unusable samples.
#' @export
noise_thresholds_from_curves <- function(curves, similarity.threshold = 0.25) {
  if (base::isTRUE(curves$all.na)) {
    base::message("Similarity calculation produced too many NAs; returning NA thresholds (insufficient evidence).")
    out <- base::rep(NA_real_, curves$n.samples)
    if (!base::is.null(curves$sample.names)) base::names(out) <- curves$sample.names
    return(out)
  }
  if (curves$approach == "Density_based") {
    return(curves$fixed)
  }
  if (curves$approach == "Line_plot") {
    out <- base::vapply(curves$by.sample, function(curve) {
      if (base::isTRUE(curve$all.na) || base::length(curve$y) == 0L) return(NA_real_)
      valid <- base::is.finite(curve$x) & !base::is.na(curve$y) & !base::is.nan(curve$y)
      if (!base::any(valid)) return(NA_real_)
      xv <- curve$x[valid]
      yv <- curve$y[valid]
      if (!base::any(yv > similarity.threshold)) {
        # Curve never crosses above similarity.threshold (e.g. anticorrelated pair -> Inf / 0 passing)
        return(Inf)
      }
      not.above <- base::which(yv <= similarity.threshold)
      if (base::length(not.above) == 0L) {
        return(xv[1L])
      }
      xv[base::max(not.above)]
    }, base::numeric(1))
    if (!base::is.null(curves$sample.names) && base::length(out) == base::length(curves$sample.names)) {
      base::names(out) <- curves$sample.names
    }
    return(out)
  }
  # Boxplot: start of the bin after the last valid bin below the threshold,
  # mapped back via exact inverse 2^x - 1 of log2(c + 1) (fixes E1 & E3)
  out <- base::vapply(curves$by.sample, function(curve) {
    if (base::isTRUE(curve$all.na) || base::length(curve$y) == 0L) return(NA_real_)
    v <- curve$y
    valid <- !base::is.na(v) & !base::is.nan(v)
    if (!base::any(valid)) return(NA_real_)
    if (!base::any(valid & (v >= similarity.threshold))) {
      return(Inf)
    }
    below <- base::which(valid & (v < similarity.threshold))
    idx <- if (base::length(below) == 0L) 1L else base::max(below) + 1L
    base::max(0, 2^curve$breaks[idx] - 1)
  }, base::numeric(1))
  if (!base::is.null(curves$sample.names) && base::length(out) == base::length(curves$sample.names)) {
    base::names(out) <- curves$sample.names
  }
  out
}

# Bolstad (2003) quantile normalisation matching preprocessCore::normalize.quantiles()
.quantile_normalise <- function(x) {
  n <- base::nrow(x)
  p <- base::ncol(x)
  if (n == 0L || p == 0L) {
    return(x)
  }
  out <- base::matrix(NA_real_, nrow = n, ncol = p, dimnames = base::dimnames(x))
  if (!base::anyNA(x)) {
    sorted <- base::matrix(0, nrow = n, ncol = p)
    for (j in base::seq_len(p)) {
      sorted[, j] <- base::sort(x[, j])
    }
    row_mean <- base::rowMeans(sorted)
    for (j in base::seq_len(p)) {
      r <- base::rank(x[, j], ties.method = "average")
      lo <- base::as.integer(base::floor(r))
      hi <- base::as.integer(base::ceiling(r))
      out[, j] <- 0.5 * (row_mean[lo] + row_mean[hi])
    }
    return(out)
  }
  grid <- base::seq(0, 1, length.out = n)
  acc <- base::numeric(n)
  n_valid_cols <- 0L
  for (j in base::seq_len(p)) {
    v <- x[!base::is.na(x[, j]), j]
    m <- base::length(v)
    if (m == 0L) next
    n_valid_cols <- n_valid_cols + 1L
    if (m == 1L) {
      acc <- acc + base::rep(v, n)
    } else if (m == n) {
      acc <- acc + base::sort(v)
    } else {
      acc <- acc + stats::approx(base::seq(0, 1, length.out = m), base::sort(v), xout = grid)$y
    }
  }
  if (n_valid_cols == 0L) {
    return(out)
  }
  row_mean <- acc / n_valid_cols
  for (j in base::seq_len(p)) {
    ok <- !base::is.na(x[, j])
    m <- base::sum(ok)
    if (m == 0L) next
    if (m == 1L) {
      out[ok, j] <- row_mean[1L]
    } else {
      r <- base::rank(x[ok, j], ties.method = "average")
      pos <- (r - 1) / (m - 1) * (n - 1) + 1
      lo <- base::as.integer(base::floor(pos))
      hi <- base::as.integer(base::ceiling(pos))
      frac <- pos - lo
      out[ok, j] <- (1 - frac) * row_mean[lo] + frac * row_mean[hi]
    }
  }
  out
}
