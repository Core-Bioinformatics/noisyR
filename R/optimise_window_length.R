#' Optimise the elements per window for the count matrix approach
#' @description This function optimises the number of elements per window
#' that is used in \code{\link{calculate_expression_similarity_counts}}, by requiring
#' the distribution of correlations/distances to stabilise to a
#' uniform distribution. The Jensen-Shannon divergence is used to assess
#' the stability.
#' @param expression.matrix expression matrix, can be normalized or not
#' @param similarity.measure one of the correlation or distance metrics to be used,
#' defaults to Pearson correlation; list of all methods in
#' \code{\link{get_methods_correlation_distance}}
#' @param window.length.min,window.length.max,window.length.by definition of the parameter search space;
#' default is between 1\% and 33\% of the number of rows in the expression matrix,
#' incremented by 1\%
#' @param n.step.fraction step size to slide across, as a fraction of
#' the window length; default is 5\%
#' @param iteration.number number of iterations for the subsampling and calculation of JSE;
#' subsampling is needed because shorter windows have fewer points; default is 50
#' @param minimum.similar.windows number of windows that a window needs to be similar to (including itself)
#' in order to be accepted as optimal; default is 3, but can be reduced to 2 if no optimum is found
#' @param save.plot name of the pdf in which to print the output plot
#' showing the distribution of JSE by window; if \code{NULL}, no file is written
#' @param n.cores number of cores passed to \code{\link{calculate_expression_similarity_counts}}
#' @param seed optional integer seed for reproducible subsampling (restores caller RNG state)
#' @param make.plot logical; whether to print the JSE boxplot to the active graphics device
#' when \code{save.plot = NULL}; defaults to \code{interactive()}
#' @return A single value of the optimal number of elements per window.
#' If no optimal value was found, this function returns \code{NULL}.
#' @export
#' @examples
#' optimise_window_length(
#'   matrix(1:100 + stats::runif(100), ncol = 5, byrow = TRUE),
#'   window.length.min = 3, window.length.max = 5, iteration.number = 5, seed = 1
#' )
optimise_window_length <- function(
  expression.matrix,
  similarity.measure = "correlation_pearson",
  window.length.min = NULL,
  window.length.max = NULL,
  window.length.by = NULL,
  n.step.fraction = 0.05,
  iteration.number = 50,
  minimum.similar.windows = 3,
  save.plot = NULL,
  n.cores = 1,
  seed = NULL,
  make.plot = base::interactive()
) {
  if (!base::is.null(seed)) {
    has.seed <- base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (has.seed) old.seed <- base::get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    base::on.exit({
      if (has.seed) base::assign(".Random.seed", old.seed, envir = .GlobalEnv)
      else if (base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        base::rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    base::set.seed(seed)
  }

  nrows <- base::nrow(expression.matrix)
  if (base::is.null(window.length.min)) window.length.min <- base::max(base::floor(nrows * 0.01), 2L)
  if (base::is.null(window.length.max)) window.length.max <- base::max(base::floor(nrows * 0.33), window.length.min)
  if (base::is.null(window.length.by)) window.length.by <- base::max(base::floor(nrows * 0.01), 1L)

  window.lengths <- base::seq(from = window.length.min, to = window.length.max, by = window.length.by)
  if (base::length(window.lengths) < 2L) {
    base::message("Search grid contains fewer than 2 window lengths; returning NULL.")
    return(NULL)
  }

  base::message("Window length optimisation")
  base::message("    number of windows: ", base::length(window.lengths))
  base::message("    minimum window: ", window.length.min)
  base::message("    maximum window: ", window.length.max)
  base::message("    window step: ", window.length.by)
  base::message("    # of iterations: ", iteration.number)
  base::message("    minimum similar windows: ", minimum.similar.windows)
  base::message("Calculating expression summary and JSE for each window...")

  tbl.jse.list <- base::vector("list", base::length(window.lengths))
  subsize <- 0L
  for (cnt in base::rev(base::seq_along(window.lengths))) {
    window.length <- window.lengths[cnt]
    jse.vals <- base::rep(NA_real_, iteration.number)
    base::suppressMessages(
      expression.summary <- noisyr::calculate_expression_similarity_counts(
        expression.matrix = expression.matrix,
        n.elements.per.window = window.length,
        n.step.fraction = n.step.fraction,
        similarity.measure = similarity.measure,
        n.cores = n.cores
      )
    )
    row.means <- base::rowMeans(expression.summary$expression.levels.similarity, na.rm = TRUE)
    x <- base::abs(row.means[base::is.finite(row.means)])
    x.length <- base::length(x)
    if (cnt == base::length(window.lengths)) subsize <- x.length
    if (x.length >= subsize && subsize > 1L) {
      yy <- base::seq(from = base::min(x), to = base::max(x), length.out = subsize)
      sum.yy <- base::sum(yy)
      if (base::is.finite(sum.yy) && sum.yy > 0) {
        yy.prob <- yy / sum.yy
        for (iter in base::seq_len(iteration.number)) {
          xx <- x[base::sort.int(base::sample.int(x.length, subsize))]
          sum.xx <- base::sum(xx)
          if (base::is.finite(sum.xx) && sum.xx > 0) {
            jse.vals[iter] <- base::suppressMessages(
              philentropy::jensen_shannon(xx / sum.xx, yy.prob, testNA = FALSE, unit = "log")
            )
          }
        }
      }
    }
    tbl.jse.list[[cnt]] <- tibble::tibble(
      window.length = base::rep(window.length, iteration.number),
      iteration = base::seq_len(iteration.number),
      JSE = jse.vals
    )
  }
  tbl.jse.all <- dplyr::bind_rows(tbl.jse.list)

  JSE <- NULL
  p <- ggplot2::ggplot(tbl.jse.all) +
    ggplot2::theme_minimal() +
    ggplot2::geom_boxplot(ggplot2::aes(x = base::as.factor(window.length), y = JSE)) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90)) +
    ggplot2::xlab("Window length")
  if (!base::is.null(save.plot)) {
    grDevices::pdf(save.plot)
    base::on.exit(grDevices::dev.off(), add = TRUE)
    if (base::any(base::is.finite(tbl.jse.all$JSE))) {
      base::print(p)
    }
  } else if (base::isTRUE(make.plot)) {
    if (base::any(base::is.finite(tbl.jse.all$JSE))) {
      base::print(p)
    }
  }

  jse.by.window.list <- base::lapply(tbl.jse.list, function(tb) {
    v <- tb$JSE
    v[base::is.finite(v)]
  })

  base::message("Performing t-tests...")
  n.win <- base::length(window.lengths)
  ttests.matrix <- base::diag(1, nrow = n.win)
  for (i in base::seq_len(n.win - 1L)) {
    vi <- jse.by.window.list[[i]]
    for (j in (i + 1L):n.win) {
      vj <- jse.by.window.list[[j]]
      if (base::length(vi) < 2L || base::length(vj) < 2L) {
        ttests.matrix[i, j] <- ttests.matrix[j, i] <- 0
      } else if (base::min(vi) == base::max(vi) && base::min(vj) == base::max(vj)) {
        same <- base::isTRUE(base::all.equal(vi[1L], vj[1L]))
        ttests.matrix[i, j] <- ttests.matrix[j, i] <- base::as.numeric(same)
      } else {
        ttest <- base::tryCatch(stats::t.test(vi, vj), error = function(e) NULL)
        ttests.matrix[i, j] <- ttests.matrix[j, i] <-
          if (!base::is.null(ttest) && base::is.finite(ttest$p.value)) base::as.numeric(ttest$p.value >= 0.05) else 0
      }
    }
  }

  base::message("The number of similar windows found for each window (including itself) were:")
  base::message("    ", base::paste(base::rowSums(ttests.matrix), collapse = " "))
  enough.similar.windows <- base::rowSums(ttests.matrix) >= minimum.similar.windows
  optimal.window.length.id <- base::match(TRUE, enough.similar.windows)

  if (!base::is.na(optimal.window.length.id)) {
    optimal.window.length <- window.lengths[optimal.window.length.id]
    base::message("Optimal window found!")
  } else {
    optimal.window.length <- NULL
    base::message("Optimal window not found, consider less stringent parameters, e.g.")
    base::message("    > reducing minimum.similar.windows")
    base::message("    > reducing iteration.number")
    base::message("    > reducing window.length.by")
  }
  return(optimal.window.length)
}
