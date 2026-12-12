#' Function to tabulate statistics for different methods of calculating the noise threshold
#' @description This function is used to tabulate and compare different combinations of similarity
#' threshold and method to calculate the noise threshold for a given expression matrix.
#' @param expression either an expression summary (as calculated by
#' \code{\link{calculate_expression_similarity_counts}} or \code{\link{calculate_expression_similarity_transcript}}),
#' which should be a list with 3 slots: expression.matrix, expression.levels, expression.levels.similarity;
#' alternatively, just an expression matrix; only density based methods are available for the latter case
#' @param similarity.threshold.sequence similarity (correlation or transformed distance) threshold(s) to be used
#' to find corresponding noise threshold; can be a single value or a numeric vector;
#'  the default, 0.25 is usually suitable for the Pearson correlation (the default similarity measure)
#' @param method.chosen.sequence methods to use to calculate the noise thresholds,
#' must be a subset of \code{\link{get_methods_calculate_noise_threshold}}; defaults to all
#' @param dump.stats name of csv to export different thresholds calculated (optional)
#' @param ... other arguments (for the boxplot methods) passed to \code{\link{calculate_noise_threshold_curves}}
#' @return A tibble containing information on noise thresholds calculated using the input
#' similarity thresholds and methods (optionally written in a csv file).
#' @seealso \code{\link{calculate_noise_threshold}}
#' @export
#' @examples
#' expression.summary <- calculate_expression_similarity_counts(
#'     expression.matrix = matrix(1:100, ncol=5),
#'     similarity.measure = "correlation_pearson",
#'     n.elements.per.window = 3)
#' calculate_noise_threshold_method_statistics(expression.summary)
calculate_noise_threshold_method_statistics <- function(
  expression,
  similarity.threshold.sequence = 0.25,
  method.chosen.sequence = noisyr::get_methods_calculate_noise_threshold(),
  dump.stats = NULL,
  ...
) {
  if (base::is.matrix(expression) || base::inherits(expression, "Matrix") || base::inherits(expression, "DelayedArray")) {
    expression.levels <- NULL
  } else if (base::is.list(expression) &&
             base::identical(base::names(expression),
                             base::c("expression.matrix",
                                     "expression.levels",
                                     "expression.levels.similarity"))) {
    expression.levels <- expression$expression.levels
  } else {
    base::stop("Please provide an expression.matrix or an expression.summary list")
  }

  all.methods <- noisyr::get_methods_calculate_noise_threshold()
  if (!base::any(method.chosen.sequence %in% all.methods)) {
    base::stop("Please provide a valid method from get_methods_calculate_noise_threshold()")
  } else if (!base::all(method.chosen.sequence %in% all.methods)) {
    method.chosen.sequence <- method.chosen.sequence[method.chosen.sequence %in% all.methods]
    base::warning("Dropped invalid method(s)")
  }

  if (base::is.null(expression.levels)) {
    if (!base::any(method.chosen.sequence %in% all.methods[1:3])) {
      base::stop("Only density based methods are available for a simple matrix input")
    } else if (!base::all(method.chosen.sequence %in% all.methods[1:3])) {
      method.chosen.sequence <- method.chosen.sequence[method.chosen.sequence %in% all.methods[1:3]]
      base::warning("Only density based methods are available for a simple matrix input - dropped invalid method(s)")
    }
  }

  dots <- base::list(...)
  stats.rows <- base::list()
  for (method.chosen in method.chosen.sequence) {
    curves <- base::suppressMessages(.call_with_matched_args(
      noisyr::calculate_noise_threshold_curves,
      base::list(expression = expression, method.chosen = method.chosen),
      dots
    ))
    parts <- base::strsplit(method.chosen, "-")[[1L]]
    for (similarity.threshold in similarity.threshold.sequence) {
      noise.thresholds <- base::suppressMessages(
        noisyr::noise_thresholds_from_curves(curves, similarity.threshold)
      )
      fin <- noise.thresholds[base::is.finite(noise.thresholds)]
      t.min <- if (base::length(fin) > 0L) base::min(fin) else NA_real_
      t.mean <- if (base::length(fin) > 0L) base::mean(fin) else NA_real_
      t.max <- if (base::length(fin) > 0L) base::max(fin) else NA_real_
      t.cv <- if (base::length(fin) >= 2L && base::is.finite(t.mean) && t.mean != 0) {
        stats::sd(fin) / t.mean
      } else {
        NA_real_
      }
      stats.rows[[base::length(stats.rows) + 1L]] <- tibble::tibble(
        approach = parts[1L],
        method = parts[2L],
        similarity.threshold = similarity.threshold,
        noise.threshold.min = t.min,
        noise.threshold.mean = t.mean,
        noise.threshold.coefficient.of.variation = t.cv,
        noise.threshold.max = t.max,
        noise.thresholds.all = base::paste(noise.thresholds, collapse = ",")
      )
    }
  }
  row.order <- base::order(base::rep(base::seq_along(similarity.threshold.sequence),
                                     base::length(method.chosen.sequence)))
  stats.table <- dplyr::bind_rows(stats.rows[row.order])

  if (!base::is.null(dump.stats)) {
    utils::write.table(stats.table, file = dump.stats, sep = ",", append = FALSE,
                       row.names = FALSE, col.names = TRUE)
  }

  return(stats.table)
}
