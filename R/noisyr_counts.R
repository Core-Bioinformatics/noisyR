#' Run the noisyR pipeline for the count matrix approach
#' @description Runs the count-matrix denoising pipeline (similarity calculation,
#' noise threshold estimation, and feature/matrix denoising). Accepts plain
#' numeric matrices, \code{data.frame}s, sparse \code{Matrix} (\code{dgCMatrix}),
#' \code{SummarizedExperiment}, \code{SingleCellExperiment} (including
#' \code{SpatialExperiment}), and \code{Seurat} objects.
#'
#' For single-cell or spatial datasets, supply \code{sample.id} (and optionally
#' \code{group.by}) to evaluate noise thresholds on donor/sample pseudobulks via
#' \code{\link{pseudobulk_aggregate}} while returning raw-count feature masks
#' and preserving the original container untouched.
#' @param expression.matrix numeric matrix, \code{data.frame}, sparse
#' \code{Matrix}, \code{SummarizedExperiment}, \code{SingleCellExperiment}, or
#' \code{Seurat} object
#' @param n.elements.per.window number of elements per sliding window passed to
#' \code{\link{calculate_expression_similarity_counts}}; default 10\% of rows
#' @param optimise.window.length.logical whether to call
#' \code{\link{optimise_window_length}}
#' @param similarity.threshold,method.chosen parameters passed to
#' \code{\link{calculate_noise_threshold}}; if vectors, selects the combination
#' minimising threshold coefficient of variation across samples
#' @param assay assay/layer name to extract when \code{expression.matrix} is a
#' \code{SummarizedExperiment}/\code{SingleCellExperiment}/\code{Seurat} object;
#' default \code{"counts"}
#' @param sample.id optional biological sample/donor vector (or metadata column
#' name) for pseudobulk single-cell/spatial denoising via
#' \code{\link{pseudobulk_aggregate}}
#' @param group.by optional cell-type or spatial-niche vector (or metadata column
#' name) for per-group pseudobulk threshold estimation (requires \code{sample.id})
#' @param min.cells minimum cells per pseudobulk sample when \code{sample.id} is
#' provided; default \code{10L}
#' @param return.details logical; if \code{FALSE} (default), returns the denoised
#' matrix (or annotated container for Bioconductor inputs); if \code{TRUE},
#' returns a structured \code{noisyr_counts_result} object containing
#' \code{denoised}, \code{feature_mask}, \code{thresholds}, \code{summary}, and
#' \code{curves}
#' @param ... additional arguments passed to individual pipeline steps
#' @return For plain matrices with \code{return.details = FALSE}, the denoised
#' expression matrix. For \code{return.details = TRUE}, a
#' \code{noisyr_counts_result} object. For \code{SummarizedExperiment} /
#' \code{SingleCellExperiment} with \code{return.details = FALSE}, the input
#' container annotated with \code{rowData(x)$noisyr_pass} and
#' \code{metadata(x)$noisyr}.
#' @seealso \code{\link{noisyr}}, \code{\link{noisyr_transcript}},
#' \code{\link{pseudobulk_aggregate}}, \code{\link{remove_noise_from_matrix}}
#' @export
#' @examples
#' noisyr_counts(
#'     expression.matrix = matrix(1:100, ncol = 5),
#'     similarity.measure = "correlation_pearson",
#'     n.elements.per.window = 3)
noisyr_counts <- function(
  expression.matrix,
  n.elements.per.window = NULL,
  optimise.window.length.logical = FALSE,
  similarity.threshold = 0.25,
  method.chosen = "Boxplot-IQR",
  assay = "counts",
  sample.id = NULL,
  group.by = NULL,
  min.cells = 10L,
  return.details = FALSE,
  ...
) {
  base::message(">>> noisyR counts approach pipeline <<<")
  is.se <- base::inherits(expression.matrix, "SummarizedExperiment")
  is.seurat <- base::inherits(expression.matrix, "Seurat")
  orig.obj <- expression.matrix

  # Single-cell / spatial pseudobulk mode when sample.id is supplied
  if (!base::is.null(sample.id)) {
    pb <- pseudobulk_aggregate(
      orig.obj, sample.id = sample.id, group.by = group.by,
      assay = assay, min.cells = min.cells
    )
    if (base::is.list(pb) && !base::is.matrix(pb)) {
      if (base::length(pb) == 0L) {
        base::stop("No cell groups retained >= 2 pseudobulk samples with min.cells = ", min.cells)
      }
      group.results <- base::lapply(pb, function(pb.mat) {
        noisyr_counts(
          expression.matrix = pb.mat,
          n.elements.per.window = n.elements.per.window,
          optimise.window.length.logical = optimise.window.length.logical,
          similarity.threshold = similarity.threshold,
          method.chosen = method.chosen,
          return.details = TRUE,
          ...
        )
      })
      # Union mask across groups: a feature passes if expressed above noise in >= 1 cell type/niche
      raw.mat <- .extract_counts_matrix(orig.obj, assay = assay)
      feat.names <- base::rownames(raw.mat)
      union.mask <- base::Reduce(`|`, base::lapply(group.results, `[[`, "feature_mask"))
      if (!base::is.null(feat.names)) base::names(union.mask) <- feat.names
      out <- base::list(
        denoised = raw.mat[union.mask, , drop = FALSE],
        feature_mask = union.mask,
        thresholds = base::lapply(group.results, `[[`, "thresholds"),
        by.group = group.results,
        n_features_in = base::nrow(raw.mat),
        n_features_kept = base::sum(union.mask),
        n_features_removed = base::sum(!union.mask),
        mode = "pseudobulk_grouped"
      )
      base::class(out) <- "noisyr_counts_result"
      if (is.se && !base::isTRUE(return.details)) {
        SummarizedExperiment::rowData(orig.obj)$noisyr_pass <- union.mask
        S4Vectors::metadata(orig.obj)$noisyr <- out[c("thresholds", "n_features_in", "n_features_kept", "n_features_removed", "mode")]
        return(orig.obj)
      }
      return(out)
    }
    # Ungrouped pseudobulk: evaluate thresholds on pseudobulk, return mask on original features
    pb.res <- noisyr_counts(
      expression.matrix = pb,
      n.elements.per.window = n.elements.per.window,
      optimise.window.length.logical = optimise.window.length.logical,
      similarity.threshold = similarity.threshold,
      method.chosen = method.chosen,
      return.details = TRUE,
      ...
    )
    if (is.se && !base::isTRUE(return.details)) {
      SummarizedExperiment::rowData(orig.obj)$noisyr_pass <- pb.res$feature_mask
      S4Vectors::metadata(orig.obj)$noisyr <- pb.res[c("thresholds", "method.chosen", "similarity.threshold",
                                                       "n_features_in", "n_features_kept", "n_features_removed")]
      return(orig.obj)
    }
    return(if (base::isTRUE(return.details)) pb.res else pb.res$denoised)
  }

  raw.mat <- .extract_counts_matrix(orig.obj, assay = assay)
  is.sparse <- base::inherits(raw.mat, "sparseMatrix")
  work.mat <- if (is.sparse) raw.mat else noisyr::cast_matrix_to_numeric(raw.mat)

  if (optimise.window.length.logical) {
    n.elements.per.window <- noisyr::optimise_window_length(
      expression.matrix = if (is.sparse) base::as.matrix(work.mat) else work.mat,
      ...
    )
  }

  expression.summary <- noisyr::calculate_expression_similarity_counts(
    expression.matrix = work.mat,
    n.elements.per.window = n.elements.per.window,
    ...
  )

  if (base::length(similarity.threshold) > 1L || base::length(method.chosen) > 1L) {
    base::message("Selecting parameters that minimise the coefficient of variation...")
    stats.table <- noisyr::calculate_noise_threshold_method_statistics(
      expression = expression.summary,
      similarity.threshold.sequence = similarity.threshold,
      method.chosen.sequence = method.chosen,
      ...
    )
    cv <- stats.table$noise.threshold.coefficient.of.variation
    valid.cv <- base::is.finite(cv) & (stats.table$noise.threshold.mean > 0)
    if (base::any(valid.cv)) {
      cand <- base::which(valid.cv)
      row.min.coef.var <- cand[base::which.min(cv[cand])]
    } else {
      row.min.coef.var <- base::which.min(cv)
      if (base::length(row.min.coef.var) == 0L) {
        base::message("All threshold coefficient-of-variation values are NA; selecting the first method/threshold.")
        row.min.coef.var <- 1L
      }
    }
    similarity.threshold <- stats.table$similarity.threshold[row.min.coef.var]
    method.chosen <- base::paste(
      stats.table$approach[row.min.coef.var],
      stats.table$method[row.min.coef.var],
      sep = "-"
    )
  }

  curves <- base::suppressMessages(noisyr::calculate_noise_threshold_curves(
    expression = expression.summary,
    method.chosen = method.chosen,
    ...
  ))
  noise.thresholds <- noisyr::noise_thresholds_from_curves(curves, similarity.threshold)

  # Compute exact feature pass mask before any optional shift/flooring
  thr.vec <- base::rep_len(base::as.numeric(noise.thresholds), base::ncol(work.mat))
  feature.mask <- base::logical(base::nrow(work.mat))
  if (is.sparse && base::requireNamespace("Matrix", quietly = TRUE)) {
    if (base::any(thr.vec <= 0)) {
      feature.mask[] <- TRUE
    } else {
      sm <- Matrix::summary(work.mat)
      pass.nz <- !base::is.na(sm$x) & (sm$x >= thr.vec[sm$j])
      if (base::any(pass.nz)) feature.mask[base::unique(sm$i[pass.nz])] <- TRUE
    }
  } else {
    for (j in base::seq_len(base::ncol(work.mat))) {
      cj <- work.mat[, j]
      feature.mask <- feature.mask | (!base::is.na(cj) & (cj >= thr.vec[j]))
    }
  }
  if (!base::is.null(base::rownames(work.mat))) {
    base::names(feature.mask) <- base::rownames(work.mat)
  }

  expression.matrix.denoised <- noisyr::remove_noise_from_matrix(
    expression.matrix = work.mat,
    noise.thresholds = noise.thresholds,
    ...
  )
  base::message(">>> Done! <<<")

  if (base::isTRUE(return.details)) {
    res <- base::list(
      denoised = expression.matrix.denoised,
      feature_mask = feature.mask,
      thresholds = noise.thresholds,
      method.chosen = method.chosen,
      similarity.threshold = similarity.threshold,
      summary = expression.summary,
      curves = curves,
      n_features_in = base::nrow(work.mat),
      n_features_kept = base::sum(feature.mask),
      n_features_removed = base::sum(!feature.mask),
      mode = "matrix"
    )
    base::class(res) <- "noisyr_counts_result"
    return(res)
  }

  if (is.se) {
    SummarizedExperiment::rowData(orig.obj)$noisyr_pass <- feature.mask
    S4Vectors::metadata(orig.obj)$noisyr <- base::list(
      thresholds = noise.thresholds,
      method.chosen = method.chosen,
      similarity.threshold = similarity.threshold,
      n_features_in = base::nrow(work.mat),
      n_features_kept = base::sum(feature.mask),
      n_features_removed = base::sum(!feature.mask)
    )
    return(orig.obj)
  }

  return(expression.matrix.denoised)
}
