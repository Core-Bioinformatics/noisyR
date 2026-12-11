#' S3 print, summary, and plot methods for noisyR v2 result objects
#' @description Concise console printing, diagnostic summaries, and \pkg{ggplot2}
#' visualisations for \code{noisyr_adjacency_result}, \code{noisyr_counts_result},
#' and \code{noisyr_grn_replicates} objects.
#' @param x,object a noisyR result object
#' @param ... additional arguments (currently unused)
#' @return Invisibly returns \code{x} (for \code{print}), a diagnostic summary
#' list (for \code{summary}), or a \code{ggplot} object (for \code{plot}).
#' @name noisyr_s3_methods
NULL

#' @rdname noisyr_s3_methods
#' @export
print.noisyr_adjacency_result <- function(x, ...) {
  base::cat("<noisyr_adjacency_result>\n")
  base::cat(base::sprintf("  Status:          %s\n", if (!base::is.null(x$status)) x$status else "ok"))
  base::cat(base::sprintf("  Selected edges:  %s (per-rep: %s)\n",
                          base::format(x$n.edges, big.mark = ","),
                          base::paste(base::as.integer(x$n.ge), collapse = ", ")))
  if (!base::is.null(x$edges)) {
    base::cat(base::sprintf("  Universe (n):    %s | Replicates: %d | Mode: %s (%s)\n",
                            base::format(x$edges$n, big.mark = ","),
                            x$edges$n.rep,
                            if (!base::is.null(x$edges$weight.mode)) x$edges$weight.mode else "magnitude",
                            if (base::isTRUE(x$edges$symmetric)) "undirected" else "directed"))
    base::cat(base::sprintf("  Max top Jaccard: %.3f\n", x$edges$max.top.jaccard))
  }
  if (!base::is.null(x$peak.reproducibility)) {
    pk <- base::suppressWarnings(base::max(x$peak.reproducibility, na.rm = TRUE))
    if (base::is.finite(pk)) {
      base::cat(base::sprintf("  Peak excess rep: %.3f\n", pk))
    }
  }
  base::invisible(x)
}

#' @rdname noisyr_s3_methods
#' @export
summary.noisyr_adjacency_result <- function(object, ...) {
  out <- base::list(
    status = object$status,
    n.edges = object$n.edges,
    n.ge = object$n.ge,
    weight.threshold = object$weight.threshold,
    peak.reproducibility = object$peak.reproducibility,
    tau.used = object$tau.used,
    max.top.jaccard = if (!base::is.null(object$edges)) object$edges$max.top.jaccard else NA_real_,
    universe.n = if (!base::is.null(object$edges)) object$edges$n else NA_real_,
    n.rep = if (!base::is.null(object$edges)) object$edges$n.rep else NA_integer_,
    weight.mode = if (!base::is.null(object$edges)) object$edges$weight.mode else NA_character_,
    symmetric = if (!base::is.null(object$edges)) object$edges$symmetric else NA
  )
  base::print(object)
  base::invisible(out)
}

#' @rdname noisyr_s3_methods
#' @export
plot.noisyr_adjacency_result <- function(x, ...) {
  curves <- x$curves
  if (base::inherits(curves, "noisyr_topset_curves") && !base::isTRUE(curves$all.empty) &&
      base::length(curves$grid.k) > 0L) {
    G <- base::length(curves$grid.k)
    R <- curves$n.rep
    df <- tibble::tibble(
      K = base::rep(curves$grid.k, times = R * 2L),
      excess = base::c(base::as.vector(curves$shell_excess), base::as.vector(curves$cum_excess)),
      replicate = base::rep(base::rep(base::paste0("rep_", base::seq_len(R)), each = G), times = 2L),
      curve = base::rep(base::c("Local shell", "Cumulative"), each = G * R)
    )
    df <- df[base::is.finite(df$excess), , drop = FALSE]
    K <- NULL; excess <- NULL; replicate <- NULL; curve <- NULL
    p <- ggplot2::ggplot(df, ggplot2::aes(x = K, y = excess, colour = replicate, linetype = curve)) +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey50", linetype = "dotted") +
      ggplot2::scale_x_log10() +
      ggplot2::theme_minimal() +
      ggplot2::labs(
        title = base::sprintf("GRN top-set reproducibility (%s, K = %s)",
                              if (!base::is.null(x$status)) x$status else "ok",
                              base::format(x$n.edges, big.mark = ",")),
        x = "Top-K edges (log10 scale)",
        y = if (base::isTRUE(curves$null.adjust)) "Excess overlap above null" else "Top-set overlap"
      )
    if (!base::is.null(x$tau.used) && base::any(base::is.finite(x$tau.used))) {
      p <- p + ggplot2::geom_hline(
        yintercept = stats::median(x$tau.used, na.rm = TRUE),
        colour = "black", linetype = "dashed"
      )
    }
    if (x$n.edges > 0L) {
      p <- p + ggplot2::geom_vline(xintercept = x$n.edges, colour = "#c0392b", linetype = "dashed")
    }
    return(p)
  }
  if (!base::is.null(x$summary) && base::nrow(x$summary$expression.levels) > 0L) {
    return(noisyr::plot_expression_similarity(x$summary, similarity.name = "Concordance", only.boxplot = TRUE)[[1L]])
  }
  base::stop("No non-empty reproducibility curves available to plot")
}

#' @rdname noisyr_s3_methods
#' @export
print.noisyr_counts_result <- function(x, ...) {
  base::cat("<noisyr_counts_result>\n")
  base::cat(base::sprintf("  Mode:     %s\n", if (!base::is.null(x$mode)) x$mode else "matrix"))
  base::cat(base::sprintf("  Features: %s kept / %s input (%s removed)\n",
                          base::format(x$n_features_kept, big.mark = ","),
                          base::format(x$n_features_in, big.mark = ","),
                          base::format(x$n_features_removed, big.mark = ",")))
  if (!base::is.null(x$method.chosen)) {
    base::cat(base::sprintf("  Method:   %s (similarity.threshold = %s)\n",
                            x$method.chosen, base::as.character(x$similarity.threshold)))
  }
  if (base::is.numeric(x$thresholds)) {
    base::cat(base::sprintf("  Thresholds: median = %.2f, range = [%.2f, %.2f]\n",
                            stats::median(x$thresholds), base::min(x$thresholds), base::max(x$thresholds)))
  }
  base::invisible(x)
}

#' @rdname noisyr_s3_methods
#' @export
summary.noisyr_counts_result <- function(object, ...) {
  base::print(object)
  base::invisible(object[base::intersect(
    base::c("mode", "n_features_in", "n_features_kept", "n_features_removed",
            "method.chosen", "similarity.threshold", "thresholds"),
    base::names(object)
  )])
}

#' @rdname noisyr_s3_methods
#' @export
plot.noisyr_counts_result <- function(x, ...) {
  if (!base::is.null(x$summary)) {
    return(noisyr::plot_expression_similarity(x$summary, only.boxplot = TRUE)[[1L]])
  }
  if (!base::is.null(x$by.group) && base::length(x$by.group) > 0L) {
    return(plot.noisyr_counts_result(x$by.group[[1L]], ...))
  }
  base::stop("No expression summary available to plot")
}

#' @rdname noisyr_s3_methods
#' @export
print.noisyr_grn_replicates <- function(x, ...) {
  base::cat("<noisyr_grn_replicates>\n")
  base::cat(base::sprintf("  Replicates: %d (split by %s; fold sizes: %s)\n",
                          x$n.rep, x$by, base::paste(base::lengths(x$folds), collapse = ", ")))
  base::cat(base::sprintf("  Full-data network included: %s\n", if (!base::is.null(x$full.adj)) "yes" else "no"))
  base::cat(base::sprintf("  Grouped: %s | Stratified: %s\n",
                          if (base::isTRUE(x$has.groups)) "yes" else "no",
                          if (base::isTRUE(x$has.strata)) "yes" else "no"))
  base::invisible(x)
}
