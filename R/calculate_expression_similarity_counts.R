#' Calculate the expression levels and expression levels similarity matrices using the count matrix
#' @description Generates an average similarity (correlation or transformed distance)
#' coefficient for every sliding window, for each sample in the expression matrix.
#' Isolates completely unusable (all-zero, constant, or non-finite) libraries so one
#' failed sample cannot wipe out similarity estimates for valid samples, canonicalises
#' sparse inputs consistently with dense missingness policy, and offers bounded
#' distance-to-similarity conversion (\code{distance.transform = "bounded"},
#' \eqn{1/(1+d) \in (0, 1]}) alongside historical reciprocal conversion (\code{"reciprocal"}).
#' @param expression.matrix the expression matrix (dense numeric matrix or sparse \code{Matrix}),
#' can be normalised or raw
#' @param similarity.measure one of the correlation or distance metrics to be used,
#' defaults to Pearson correlation; list of all methods in
#' \code{\link{get_methods_correlation_distance}}
#' @param n.elements.per.window number of elements to have in a window,
#' default 10\% of the number of rows (clamped to at least 2)
#' @param n.step step size to slide across; if \code{NULL}, defaults to
#' \code{max(floor(n.elements.per.window * n.step.fraction), 1)}
#' @param n.step.fraction an alternative way to specify the step size, as a fraction of
#' the window length; default is 5\% (0.05)
#' @param n.cores number of cores used to process samples in parallel (forked
#' processes via \code{parallel::mclapply}, so only used on unix-alikes); default 1
#' @param distance.transform conversion applied to dissimilarity (\code{"d"}) metrics:
#' \code{"bounded"} (default, \eqn{1 / (1 + d) \in (0, 1]} with exact \code{1.0} for
#' identical profiles), \code{"reciprocal"} (historical \eqn{1 / d}), or
#' \code{"exp"} (\eqn{\exp(-d)})
#' @param na.policy how non-finite entries in sparse/dense inputs are handled:
#' \code{"preserve"} (default for direct calls, preserves \code{NA} windows matching
#' \code{stats::cor}), \code{"zero"} (replaces non-finite with \code{0}), or
#' \code{"error"}
#' @param ... arguments passed on to other methods
#' @return A list with slots \code{expression.matrix}, \code{expression.levels},
#' and \code{expression.levels.similarity} (plus attributes \code{"similarity.measure"},
#' \code{"distance.transform"}, and \code{"unusable.samples"}).
#' @seealso \code{\link{calculate_expression_similarity_transcript}}
#' @export
#' @examples
#' calculate_expression_similarity_counts(
#'     expression.matrix = matrix(1:100, ncol = 5),
#'     similarity.measure = "correlation_pearson",
#'     n.elements.per.window = 3)
calculate_expression_similarity_counts <- function(
  expression.matrix,
  similarity.measure = "correlation_pearson",
  n.elements.per.window = NULL,
  n.step = NULL,
  n.step.fraction = 0.05,
  n.cores = 1,
  distance.transform = c("bounded", "reciprocal", "exp"),
  na.policy = c("preserve", "zero", "error"),
  ...
) {
  distance.transform <- base::match.arg(distance.transform)
  na.policy <- base::match.arg(na.policy)

  if (base::inherits(expression.matrix, "sparseMatrix")) {
    if (na.policy %in% c("zero", "error")) {
      expression.matrix.dense <- base::as.matrix(.canonicalize_sparse_dgC(expression.matrix, na.policy = na.policy))
    } else {
      expression.matrix.dense <- base::as.matrix(methods::as(expression.matrix, "generalMatrix"))
    }
  } else if (base::inherits(expression.matrix, "Matrix") || base::inherits(expression.matrix, "DelayedArray")) {
    expression.matrix.dense <- base::as.matrix(expression.matrix)
  } else {
    expression.matrix.dense <- expression.matrix
  }
  if (na.policy == "zero") {
    bad <- !base::is.finite(expression.matrix.dense)
    if (base::any(bad)) expression.matrix.dense[bad] <- 0
  } else if (na.policy == "error") {
    if (base::any(!base::is.finite(expression.matrix.dense))) {
      base::stop("expression.matrix contains NA/non-finite entries (na.policy = 'error')")
    }
  }

  n.rows <- base::nrow(expression.matrix.dense)
  n.samples <- base::ncol(expression.matrix.dense)
  if (base::is.null(n.rows) || base::is.null(n.samples) || n.rows < 2L) {
    base::stop("expression.matrix must have at least 2 rows (features)")
  }
  if (n.samples < 2L) {
    base::stop("expression.matrix must have at least 2 samples (columns)")
  }

  base::message("The input matrix has ", n.rows, " rows and ", n.samples, " cols")
  base::message("    number of genes: ", n.rows)
  base::message("    number of samples: ", n.samples)

  if (base::is.null(n.elements.per.window)) {
    base::message("Calculating the number of elements per window")
    n.elements.per.window <- base::max(2L, base::min(n.rows, base::as.integer(base::round(n.rows / 10))))
  } else {
    n.elements.per.window <- base::as.integer(n.elements.per.window)
    if (base::is.na(n.elements.per.window) || n.elements.per.window < 2L || n.elements.per.window > n.rows) {
      base::stop("n.elements.per.window must be an integer between 2 and nrow(expression.matrix)")
    }
  }
  base::message("    the number of elements per window is ", n.elements.per.window)

  if (base::is.null(n.step)) {
    n.step <- base::max(base::as.integer(base::floor(n.elements.per.window * n.step.fraction)), 1L)
  } else {
    n.step <- base::max(1L, base::as.integer(n.step))
    n.step.fraction <- base::round(n.step / n.elements.per.window, 2)
  }
  base::message("    the step size is ", n.step)

  valid.measures <- noisyr::get_methods_correlation_distance()
  if (similarity.measure %in% valid.measures) {
    base::message("    the selected similarity metric is ", similarity.measure)
  } else {
    base::warning("Invalid similarity metric '", similarity.measure, "', reverting to correlation_pearson")
    similarity.measure <- "correlation_pearson"
  }
  use.corr.dist <- base::strsplit(similarity.measure, "_")[[1L]][1L]
  base.method <- base::sub(base::paste0(use.corr.dist, "_"), "", similarity.measure)

  nsequence <- base::as.integer(base::seq(1L, n.rows - n.elements.per.window + 1L, n.step))
  n.win <- base::length(nsequence)
  window.offsets <- base::seq_len(n.elements.per.window) - 1L
  expression.matrix.unnamed <- base::unname(expression.matrix.dense)
  if (!base::is.double(expression.matrix.unnamed)) {
    base::storage.mode(expression.matrix.unnamed) <- "double"
  }

  # E3: Detect completely unusable (constant, all-zero, or all-nonfinite) libraries
  # so one failed library does NOT corrupt all valid comparison pairs!
  is.unusable <- base::vapply(base::seq_len(n.samples), function(j) {
    v <- expression.matrix.unnamed[, j]
    fin <- v[base::is.finite(v)]
    if (base::length(fin) < 2L) return(TRUE)
    if (use.corr.dist == "correlation") {
      base::min(fin) == base::max(fin)
    } else {
      base::sum(base::abs(fin)) == 0
    }
  }, base::logical(1))
  usable.cols <- base::which(!is.unusable)

  if (base::any(is.unusable)) {
    base::warning(
      base::sum(is.unusable), " sample column(s) are constant, all-zero, or non-finite (",
      base::paste(base::which(is.unusable), collapse = ", "),
      ") and will be excluded from cross-sample similarity comparisons."
    )
  }

  # If fewer than 2 usable libraries exist, return all-NA similarity with exact levels
  if (base::length(usable.cols) < 2L) {
    expression.levels <- base::matrix(NA_real_, nrow = n.win, ncol = n.samples)
    expression.levels.similarity <- base::matrix(NA_real_, nrow = n.win, ncol = n.samples)
    for (j in base::seq_len(n.samples)) {
      sv <- base::sort(expression.matrix.unnamed[, j], na.last = TRUE)
      for (idx in base::seq_len(n.win)) {
        w.v <- sv[nsequence[idx] + window.offsets]
        expression.levels[idx, j] <- if (base::all(base::is.finite(w.v))) base::mean(w.v) else NA_real_
      }
    }
    res <- base::list(
      "expression.matrix" = expression.matrix,
      "expression.levels" = expression.levels,
      "expression.levels.similarity" = expression.levels.similarity
    )
    base::attr(res, "similarity.measure") <- similarity.measure
    base::attr(res, "distance.transform") <- distance.transform
    base::attr(res, "unusable.samples") <- base::which(is.unusable)
    return(res)
  }

  work.mat <- expression.matrix.unnamed[, usable.cols, drop = FALSE]
  n.usable <- base::length(usable.cols)

  if (use.corr.dist == "correlation") {
    fun_corr_dist <- function(x, Y) {
      if (base::any(!base::is.finite(x)) || base::min(x) == base::max(x)) {
        return(base::rep(NA_real_, base::ncol(Y)))
      }
      base::as.vector(stats::cor(x, Y, method = base.method))
    }
  } else if (use.corr.dist == "distance") {
    fun_corr_dist <- function(x, Y) {
      out <- base::rep(NA_real_, base::ncol(Y))
      if (base::any(!base::is.finite(x))) return(out)
      sum.x <- base::sum(x)
      if (!base::is.finite(sum.x) || sum.x == 0) return(out)
      sums.Y <- base::colSums(Y)
      fin.Y <- base::apply(Y, 2L, function(col) base::all(base::is.finite(col)))
      valid <- fin.Y & base::is.finite(sums.Y) & (sums.Y != 0)
      if (!base::any(valid)) return(out)
      out[valid] <- base::suppressMessages(philentropy::dist_one_many(
        x / sum.x, base::t(Y[, valid, drop = FALSE]) / sums.Y[valid],
        method = base.method, p = 3, testNA = FALSE
      ))
      out
    }
  }

  win.len.int <- base::as.integer(n.elements.per.window)
  c.dist.map <- base::c(
    "distance_euclidean" = 0L,
    "distance_manhattan" = 1L,
    "distance_chebyshev" = 2L,
    "distance_squared_euclidean" = 3L,
    "distance_cosine" = 4L,
    "distance_canberra" = 5L,
    "distance_sorensen" = 6L,
    "distance_jaccard" = 7L,
    "distance_hellinger" = 8L,
    "distance_jensen-shannon" = 9L
  )
  use.c.pearson <- (similarity.measure == "correlation_pearson") &&
    (win.len.int >= 2L) &&
    base::exists(".C_noisyr_sliding_pearson_c", inherits = TRUE)
  use.c.spearman <- (similarity.measure == "correlation_spearman") &&
    (win.len.int >= 2L) &&
    base::exists(".C_noisyr_sliding_spearman_c", inherits = TRUE)
  c.dist.id <- if (similarity.measure %in% base::names(c.dist.map)) c.dist.map[[similarity.measure]] else NA_integer_
  use.c.dist <- !base::is.na(c.dist.id) &&
    (win.len.int >= 1L) &&
    base::exists(".C_noisyr_sliding_dist_c", inherits = TRUE) &&
    (!(c.dist.id %in% c(8L, 9L)) || !base::any(work.mat < 0, na.rm = TRUE))

  process_usable <- function(jj) {
    orig.j <- usable.cols[jj]
    base::message("  Working with sample ", orig.j)
    sorted <- work.mat[base::order(work.mat[, jj]), , drop = FALSE]
    if (use.c.pearson) {
      return(.Call(.C_noisyr_sliding_pearson_c, sorted, base::as.integer(jj), nsequence, win.len.int))
    }
    if (use.c.spearman) {
      return(.Call(.C_noisyr_sliding_spearman_c, sorted, base::as.integer(jj), nsequence, win.len.int))
    }
    if (use.c.dist) {
      return(.Call(.C_noisyr_sliding_dist_c, sorted, base::as.integer(jj), nsequence, win.len.int, c.dist.id))
    }
    levels <- base::numeric(n.win)
    similarity <- base::numeric(n.win)
    for (idx in base::seq_len(n.win)) {
      window <- sorted[nsequence[idx] + window.offsets, , drop = FALSE]
      similarity.vector <- base::suppressWarnings(
        fun_corr_dist(window[, jj], window[, -jj, drop = FALSE])
      )
      fin.sv <- base::is.finite(similarity.vector)
      similarity[idx] <- if (base::any(fin.sv)) base::mean(similarity.vector[fin.sv]) else NA_real_
      levels[idx] <- base::mean(window[, jj])
    }
    base::list(levels = levels, similarity = similarity)
  }

  if (n.cores > 1 && .Platform$OS.type == "unix") {
    avail.cores <- parallel::detectCores()
    if (!base::is.na(avail.cores) && avail.cores >= 1) {
      n.cores <- base::min(base::as.integer(n.cores), avail.cores, n.usable)
    }
    by.sample <- parallel::mclapply(base::seq_len(n.usable), process_usable, mc.cores = n.cores)
    failed <- base::vapply(by.sample, function(el) base::is.null(el) || base::inherits(el, "try-error"), base::logical(1))
    if (base::any(failed)) {
      bad <- by.sample[[base::which(failed)[1L]]]
      msg <- if (base::is.null(bad)) "parallel worker terminated unexpectedly (returned NULL)" else base::as.character(bad)
      base::stop("Similarity calculation failed: ", msg)
    }
  } else {
    by.sample <- base::lapply(base::seq_len(n.usable), process_usable)
  }

  expression.levels <- base::matrix(NA_real_, nrow = n.win, ncol = n.samples)
  expression.levels.similarity <- base::matrix(NA_real_, nrow = n.win, ncol = n.samples)
  for (jj in base::seq_len(n.usable)) {
    orig.j <- usable.cols[jj]
    expression.levels[, orig.j] <- by.sample[[jj]]$levels
    expression.levels.similarity[, orig.j] <- by.sample[[jj]]$similarity
  }
  for (uj in base::which(is.unusable)) {
    sv <- base::sort(expression.matrix.unnamed[, uj], na.last = TRUE)
    for (idx in base::seq_len(n.win)) {
      w.v <- sv[nsequence[idx] + window.offsets]
      expression.levels[idx, uj] <- if (base::all(base::is.finite(w.v))) base::mean(w.v) else NA_real_
    }
  }

  if (noisyr::get_methods_correlation_distance(names = FALSE)[
    base::match(similarity.measure, valid.measures)
  ] == "d") {
    if (distance.transform == "bounded") {
      base::message("Chosen metric ", similarity.measure, " is a dissimilarity, converting via bounded 1 / (1 + d)...")
      expression.levels.similarity <- 1 / (1 + base::pmax(expression.levels.similarity, 0))
    } else if (distance.transform == "exp") {
      base::message("Chosen metric ", similarity.measure, " is a dissimilarity, converting via exp(-d)...")
      expression.levels.similarity <- base::exp(-base::pmax(expression.levels.similarity, 0))
    } else {
      base::message("Chosen metric ", similarity.measure, " is a dissimilarity, outputting reciprocal 1 / d...")
      expression.levels.similarity <- 1 / expression.levels.similarity
    }
  }

  res <- base::list(
    "expression.matrix" = expression.matrix,
    "expression.levels" = expression.levels,
    "expression.levels.similarity" = expression.levels.similarity
  )
  base::attr(res, "similarity.measure") <- similarity.measure
  base::attr(res, "distance.transform") <- distance.transform
  base::attr(res, "unusable.samples") <- base::which(is.unusable)
  res
}
