#' Function to calculate the noise threshold for a given expression matrix and parameters
#' @description This function is used to calculate the noise threshold for a given expression matrix.
#' It uses as input an expression profile, or just an expression matrix for a simple calculation based on density.
#' A variety of methods are available to obtain a noise threshold using an input similarity threshold.
#' @param expression either an expression summary (as calculated by
#' \code{\link{calculate_expression_similarity_counts}} or \code{\link{calculate_expression_similarity_transcript}}),
#' which should be a list with 3 slots: \code{expression.matrix}, \code{expression.levels},
#' \code{expression.levels.similarity}; alternatively, just an expression matrix (only density based
#' methods are available for the latter case)
#' @param similarity.threshold similarity (correlation or inverse distance) threshold to be used
#' to find corresponding noise threshold; the default, 0.25 is usually suitable for the
#' Pearson correlation (the default similarity measure)
#' @param method.chosen method to use to obtain a vector of noise thresholds,
#' must be one of \code{\link{get_methods_calculate_noise_threshold}}; defaults to Boxplot-IQR
#' @param binsize size of each bin in the boxplot methods; defaults to 0.1 (on a log-scale)
#' @param minimum.observations.per.bin minimum number of observations allowed in each bin of the boxplot;
#' if a bin has fewer observations, it is merged with the one to its left; default is calculated as:
#' \code{ceiling(number of observations / number of bins / 10)}
#' @param ... arguments passed on to other methods
#' @return The output is a vector of noise thresholds, the same length as the number of columns in
#' the expression matrix, or a single value in the case of density based methods.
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
#' similarity threshold. This function performs the first part, so that many similarity
#' thresholds can be evaluated quickly with \code{\link{noise_thresholds_from_curves}}
#' (e.g. in \code{\link{calculate_noise_threshold_method_statistics}} or interactively).
#' @inheritParams calculate_noise_threshold
#' @return A list of class \code{noisyr_threshold_curves}, holding for each sample the
#' expression levels (x) and similarity summary (y) from which thresholds are read off.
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
  if (base::is.matrix(expression) || base::inherits(expression, "Matrix")) {
    expression.matrix <- if (base::inherits(expression, "Matrix")) base::as.matrix(expression) else expression
    expression.levels <- NULL
    expression.levels.similarity <- NULL
  } else if (base::is.list(expression) &&
             base::identical(base::names(expression),
                             base::c("expression.matrix",
                                     "expression.levels",
                                     "expression.levels.similarity"))) {
    expression.matrix <- expression$expression.matrix
    if (base::inherits(expression.matrix, "Matrix")) {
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
  curves <- base::list(
    method.chosen = method.chosen,
    approach = approach,
    n.samples = n.samples,
    all.na = FALSE
  )
  base::class(curves) <- "noisyr_threshold_curves"

  if (!base::is.null(expression.levels.similarity) &&
      base::all(base::is.na(expression.levels.similarity))) {
    curves$all.na <- TRUE
    return(curves)
  }

  # Using the density to obtain a fixed threshold
  if (approach == "Density_based") {
    if (method == "RPM_normalisation") {
      cs <- base::colSums(expression.matrix, na.rm = TRUE)
      pos <- base::is.finite(cs) & (cs > 0)
      if (base::any(pos)) {
        med.cs <- stats::median(cs[pos])
        expression.matrix[, pos] <- base::sweep(
          expression.matrix[, pos, drop = FALSE], 2L, cs[pos], "/"
        ) * med.cs
      }
    } else if (method == "Quantile_normalisation") {
      expression.matrix <- .quantile_normalise(expression.matrix)
    }
    curves$fixed <- noisyr::calculate_first_minimum_density(expression.matrix)
  }

  # Using the line plot, optionally loess-smoothed on a log-scale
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
      fin <- base::is.finite(xj) & base::is.finite(yj)
      if (!base::any(fin)) {
        return(base::list(x = base::numeric(0), y = base::numeric(0), all.na = TRUE))
      }
      if (base::is.null(span)) {
        return(base::list(x = xj, y = yj, all.na = FALSE))
      }
      if (base::sum(fin) < 4L || base::length(base::unique(xj[fin])) < 3L) {
        return(base::list(x = xj[fin], y = yj[fin], all.na = FALSE))
      }
      loessMod <- base::tryCatch(
        base::suppressWarnings(stats::loess(yj[fin] ~ base::log2(xj[fin] + 1), span = span)),
        error = function(e) NULL
      )
      if (base::is.null(loessMod)) {
        return(base::list(x = xj[fin], y = yj[fin], all.na = FALSE))
      }
      base::list(
        x = 2^base::as.vector(loessMod$x) - 1,
        y = stats::predict(loessMod),
        all.na = FALSE
      )
    })
  }

  # Using the boxplot; the summary statistic of each bin is the median, 25% or 5% quantile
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
      fin <- base::is.finite(xj) & base::is.finite(yj)
      if (!base::any(fin)) {
        return(base::list(breaks = base::c(0, 1), y = NA_real_, all.na = TRUE))
      }
      x <- base::log2(base::pmax(xj[fin], 0) + 1)
      y <- yj[fin]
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
        if (base::length(v) == 0L || base::all(base::is.na(v))) return(NA_real_)
        stats::quantile(v, prob, na.rm = TRUE, names = FALSE)
      }, base::numeric(1))
      base::list(breaks = breaks, y = base::unname(quants), all.na = FALSE)
    })
  }

  return(curves)
}

#' Read off noise thresholds from precomputed curves
#' @description Fast second part of the noise threshold calculation;
#' see \code{\link{calculate_noise_threshold_curves}}.
#' @param curves the output of \code{\link{calculate_noise_threshold_curves}}
#' @param similarity.threshold similarity (correlation or inverse distance) threshold
#' @return A vector of noise thresholds, one per sample, or a single value
#' for the density based methods, identical to \code{\link{calculate_noise_threshold}}.
#' @export
noise_thresholds_from_curves <- function(curves, similarity.threshold = 0.25) {
  if (base::isTRUE(curves$all.na)) {
    base::message("Similarity calculation produced too many NAs, returning zero...")
    return(base::rep(0, curves$n.samples))
  }
  if (curves$approach == "Density_based") {
    return(curves$fixed)
  }
  if (curves$approach == "Line_plot") {
    # last finite point whose similarity is not above the threshold
    return(base::vapply(curves$by.sample, function(curve) {
      if (base::isTRUE(curve$all.na) || base::length(curve$y) == 0L) return(0)
      valid <- base::is.finite(curve$x) & base::is.finite(curve$y)
      if (!base::any(valid)) return(0)
      xv <- curve$x[valid]
      yv <- curve$y[valid]
      not.above <- base::which(yv <= similarity.threshold)
      if (base::length(not.above) == 0L) {
        return(xv[1L])
      }
      xv[base::max(not.above)]
    }, base::numeric(1)))
  }
  # Boxplot: start of the bin after the last valid bin below the threshold
  return(base::vapply(curves$by.sample, function(curve) {
    if (base::isTRUE(curve$all.na) || base::length(curve$y) == 0L) return(0)
    v <- curve$y
    valid <- base::is.finite(v)
    if (!base::any(valid)) return(0)
    below <- base::which(valid & (v < similarity.threshold))
    idx <- if (base::length(below) == 0L) 1L else base::max(below) + 1L
    2^curve$breaks[idx]
  }, base::numeric(1)))
}

# Bolstad (2003) quantile normalisation matching preprocessCore::normalize.quantiles()
# (tie-aware midpoint interpolation on average ranks) without the fragile pthread
# dependency that fails with pthread_create() errno 22 on modern Linux/glibc stacks.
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
