#' Run the noisyR pipeline for the count matrix approach
#' @description Runs the count-matrix denoising pipeline (similarity calculation,
#' noise threshold estimation, and feature/matrix denoising). Accepts plain
#' numeric matrices, \code{data.frame}s, sparse \code{Matrix} (\code{dgCMatrix},
#' \code{dsCMatrix}, etc.), \code{DelayedMatrix}, \code{SummarizedExperiment},
#' \code{SingleCellExperiment} (including \code{SpatialExperiment}), and
#' \code{Seurat} v4/v5 objects.
#'
#' Supports three explicit output modes via \code{output}: \code{"adjust"}
#' (default historical behaviour, or raw-count filtering when \code{filter.only = TRUE}),
#' \code{"filter"} (raw-count filtering recommended before edgeR/DESeq2/pseudobulk DE),
#' and \code{"diagnostic"} (returns full \code{noisyr_counts_result} with masks,
#' thresholds, sample statuses, and curves). Supports condition-aware filtering
#' (\code{condition}, \code{threshold.scope = "within_condition"}, \code{min.replicates})
#' so genuine condition-exclusive genes are retained without pooled-sample penalisation.
#' @param expression.matrix numeric matrix, \code{data.frame}, sparse
#' \code{Matrix}, \code{DelayedMatrix}, \code{SummarizedExperiment},
#' \code{SingleCellExperiment}, or \code{Seurat} object
#' @param n.elements.per.window number of elements per sliding window passed to
#' \code{\link{calculate_expression_similarity_counts}}; default 10\% of rows
#' @param optimise.window.length.logical whether to call
#' \code{\link{optimise_window_length}}
#' @param similarity.threshold,method.chosen parameters passed to
#' \code{\link{calculate_noise_threshold}}; if vectors, selects the combination
#' minimising threshold coefficient of variation across valid samples
#' @param assay assay name to extract from Bioconductor/Seurat containers;
#' default \code{"counts"}
#' @param sample.id optional biological sample/donor vector (or metadata column
#' name) for pseudobulk single-cell/spatial denoising via
#' \code{\link{pseudobulk_aggregate}}
#' @param group.by optional cell-type or spatial-niche vector (or metadata column
#' name) for per-group pseudobulk threshold estimation (requires \code{sample.id})
#' @param min.cells minimum cells per pseudobulk sample when \code{sample.id} is
#' provided; default \code{10L}
#' @param return.details logical; if \code{TRUE}, returns a structured
#' \code{noisyr_counts_result} object (automatically \code{TRUE} when
#' \code{output = "diagnostic"})
#' @param ... additional named arguments routed cleanly to individual pipeline steps
#' @param filter.only logical; shortcut equivalent to \code{output = "filter"}
#' (preserves raw counts untouched); default \code{FALSE}
#' @param output explicit output contract: \code{"adjust"} (default), \code{"filter"}
#' (unmodified retained raw counts), or \code{"diagnostic"} (structured
#' \code{noisyr_counts_result})
#' @param condition optional sample condition vector (or \code{colData}/\code{meta.data}
#' column name) for \code{threshold.scope = "within_condition"}
#' @param threshold.scope \code{"pooled"} (default, all samples together) or
#' \code{"within_condition"} (estimates thresholds separately inside each biological
#' condition and retains features eligible in \code{>= 1} condition)
#' @param min.replicates minimum valid samples (within pooled or within a condition)
#' required to retain a feature; default \code{1L}
#' @param layer optional explicit \code{Seurat} v5 layer name
#' @param layer.policy split-layer handling for \code{Seurat} v5: \code{"error"}
#' (default) or \code{"join"}
#' @param na.policy missing/non-finite handling across dense, sparse, and delayed
#' inputs: \code{"zero"} (default) or \code{"error"}
#' @param metadata.key metadata slot name when annotating \code{SummarizedExperiment};
#' default \code{"noisyr"}
#' @param rowdata.col \code{rowData} column name when annotating
#' \code{SummarizedExperiment}; default \code{"noisyr_pass"}
#' @return For plain matrices with \code{return.details = FALSE}, the denoised/filtered
#' expression matrix. For \code{return.details = TRUE} or \code{output = "diagnostic"},
#' a \code{noisyr_counts_result} object. For \code{SummarizedExperiment} /
#' \code{SingleCellExperiment} with \code{return.details = FALSE}, the input container
#' annotated in \code{rowData} and \code{metadata} with previous history preserved.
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
  ...,
  filter.only = FALSE,
  output = c("adjust", "filter", "diagnostic"),
  condition = NULL,
  threshold.scope = c("pooled", "within_condition"),
  min.replicates = 1L,
  layer = NULL,
  layer.policy = c("error", "join"),
  na.policy = c("zero", "error"),
  metadata.key = "noisyr",
  rowdata.col = "noisyr_pass"
) {
  base::message(">>> noisyR counts approach pipeline <<<")
  output <- base::match.arg(output)
  threshold.scope <- base::match.arg(threshold.scope)
  layer.policy <- base::match.arg(layer.policy)
  na.policy <- base::match.arg(na.policy)
  dots <- base::list(...)

  if (output == "filter") filter.only <- TRUE
  if (output == "diagnostic") {
    filter.only <- TRUE
    return.details <- TRUE
  }
  is.se <- base::inherits(expression.matrix, "SummarizedExperiment")
  orig.obj <- expression.matrix

  if (!base::is.null(group.by) && base::is.null(sample.id)) {
    base::stop("group.by requires sample.id to be supplied for grouped pseudobulk denoising")
  }

  annotate_se <- function(se.obj, mask, meta.payload) {
    if (rowdata.col %in% base::colnames(SummarizedExperiment::rowData(se.obj))) {
      base::warning("Overwriting existing rowData column '", rowdata.col, "'")
    }
    SummarizedExperiment::rowData(se.obj)[[rowdata.col]] <- mask
    prev <- S4Vectors::metadata(se.obj)[[metadata.key]]
    if (!base::is.null(prev)) {
      if (base::is.list(prev)) {
        hist.list <- if (!base::is.null(prev$history)) prev$history else base::list()
        prev.entry <- prev[base::setdiff(base::names(prev), "history")]
        meta.payload$history <- base::c(hist.list, base::list(prev.entry))
      } else {
        meta.payload$history <- base::list(base::list(previous_value = prev))
      }
    }
    S4Vectors::metadata(se.obj)[[metadata.key]] <- meta.payload
    se.obj
  }

  # Helper: map cell-level condition to pseudobulk sample-level condition with strict consistency check
  map_pb_condition <- function(pb.mat, s.vec.cells, cond.cells) {
    if (base::is.null(cond.cells)) return(NULL)
    pb.s <- base::colnames(pb.mat)
    s.chr <- base::as.character(s.vec.cells)
    c.chr <- base::as.character(cond.cells)
    out.c <- base::character(base::length(pb.s))
    for (k in base::seq_along(pb.s)) {
      u <- base::unique(c.chr[!base::is.na(s.chr) & (s.chr == pb.s[k])])
      if (base::length(u) != 1L || base::anyNA(u)) {
        base::stop("Pseudobulk sample '", pb.s[k], "' maps to ", base::length(u),
                   " distinct condition values; each sample.id must belong to a single condition")
      }
      out.c[k] <- u[1L]
    }
    base::names(out.c) <- pb.s
    out.c
  }

  # Single-cell / spatial pseudobulk mode when sample.id is supplied
  if (!base::is.null(sample.id)) {
    raw.for.id <- .extract_counts_matrix(orig.obj, assay = assay, layer = layer, layer.policy = layer.policy)
    cell.names <- base::colnames(raw.for.id)
    s.vec.cells <- .resolve_cell_vector(orig.obj, sample.id, "sample.id", cell.names = cell.names)
    cond.cells <- if (!base::is.null(condition)) {
      .resolve_cell_vector(orig.obj, condition, "condition", cell.names = cell.names)
    } else NULL

    pb <- pseudobulk_aggregate(
      orig.obj, sample.id = sample.id, group.by = group.by,
      assay = assay, min.cells = min.cells, layer = layer,
      layer.policy = layer.policy, na.policy = na.policy
    )
    if (base::is.list(pb) && !base::is.matrix(pb)) {
      if (base::length(pb) == 0L) {
        base::stop("No cell groups retained >= 2 pseudobulk samples with min.cells = ", min.cells)
      }
      group.results <- base::lapply(pb, function(pb.mat) {
        pb.cond <- map_pb_condition(pb.mat, s.vec.cells, cond.cells)
        base::do.call(noisyr_counts, base::c(base::list(
          expression.matrix = pb.mat,
          n.elements.per.window = n.elements.per.window,
          optimise.window.length.logical = optimise.window.length.logical,
          similarity.threshold = similarity.threshold,
          method.chosen = method.chosen,
          return.details = TRUE,
          filter.only = TRUE,
          min.replicates = min.replicates,
          condition = pb.cond,
          threshold.scope = threshold.scope,
          na.policy = na.policy
        ), dots))
      })
      raw.mat <- raw.for.id
      feat.names <- base::rownames(raw.mat)
      union.mask <- base::Reduce(`|`, base::lapply(group.results, `[[`, "feature_mask"))
      if (!base::is.null(feat.names)) base::names(union.mask) <- feat.names
      denoised.raw <- raw.mat[union.mask, , drop = FALSE]
      out <- base::list(
        denoised = denoised.raw,
        raw_counts = raw.mat,
        feature_mask = union.mask,
        thresholds = base::lapply(group.results, `[[`, "thresholds"),
        by.group = group.results,
        n_features_in = base::nrow(raw.mat),
        n_features_eligible = base::sum(union.mask),
        n_features_kept = base::sum(union.mask),
        n_features_returned = base::nrow(denoised.raw),
        n_features_removed = base::sum(!union.mask),
        adjusted = FALSE,
        status = if (base::any(base::vapply(group.results, function(g) identical(g$status, "ok"), base::logical(1)))) "ok" else "insufficient_evidence",
        mode = "pseudobulk_grouped"
      )
      base::class(out) <- "noisyr_counts_result"
      if (is.se && !base::isTRUE(return.details)) {
        return(annotate_se(orig.obj, union.mask, out[c("thresholds", "n_features_in", "n_features_eligible",
                                                       "n_features_kept", "n_features_removed", "mode", "status")]))
      }
      return(if (base::isTRUE(return.details)) out else out$denoised)
    }
    pb.cond <- map_pb_condition(pb, s.vec.cells, cond.cells)
    pb.res <- base::do.call(noisyr_counts, base::c(base::list(
      expression.matrix = pb,
      n.elements.per.window = n.elements.per.window,
      optimise.window.length.logical = optimise.window.length.logical,
      similarity.threshold = similarity.threshold,
      method.chosen = method.chosen,
      return.details = TRUE,
      filter.only = filter.only,
      output = output,
      min.replicates = min.replicates,
      condition = pb.cond,
      threshold.scope = threshold.scope,
      na.policy = na.policy
    ), dots))
    if (is.se && !base::isTRUE(return.details)) {
      return(annotate_se(orig.obj, pb.res$feature_mask,
                         pb.res[c("thresholds", "method.chosen", "similarity.threshold",
                                  "n_features_in", "n_features_eligible", "n_features_kept",
                                  "n_features_removed", "status")]))
    }
    return(if (base::isTRUE(return.details)) pb.res else pb.res$denoised)
  }

  raw.mat <- .extract_counts_matrix(orig.obj, assay = assay, layer = layer, layer.policy = layer.policy)
  is.sparse <- base::inherits(raw.mat, "sparseMatrix")
  if (is.sparse) {
    work.mat <- .canonicalize_sparse_dgC(raw.mat, na.policy = na.policy)
  } else if (base::inherits(raw.mat, "DelayedArray") || base::inherits(raw.mat, "Matrix")) {
    work.mat <- base::as.matrix(raw.mat)
    if (na.policy == "error" && base::any(!base::is.finite(work.mat))) {
      base::stop("Expression matrix contains NA/non-finite entries (na.policy = 'error')")
    }
    work.mat <- noisyr::cast_matrix_to_numeric(work.mat)
  } else {
    if (na.policy == "error" && base::any(!base::is.finite(base::as.matrix(raw.mat)))) {
      base::stop("Expression matrix contains NA/non-finite entries (na.policy = 'error')")
    }
    work.mat <- noisyr::cast_matrix_to_numeric(raw.mat)
  }

  # Wave 4.2 (Section 16.3): Condition-aware within-condition filtering protects condition-exclusive genes
  if (threshold.scope == "within_condition") {
    if (base::is.null(condition)) {
      base::stop("threshold.scope = 'within_condition' requires condition vector or metadata column name")
    }
    cond.vec <- .resolve_cell_vector(orig.obj, condition, "condition", cell.names = base::colnames(work.mat))
    if (base::length(cond.vec) != base::ncol(work.mat)) {
      base::stop("condition length (", base::length(cond.vec), ") must match ncol(expression.matrix) (", base::ncol(work.mat), ")")
    }
    if (base::anyNA(cond.vec)) {
      base::stop("condition cannot contain NA values")
    }
    cond.lvls <- base::unique(base::as.character(cond.vec))
    cond.results <- base::list()
    for (cl in cond.lvls) {
      cols.c <- base::which(base::as.character(cond.vec) == cl)
      if (base::length(cols.c) < 2L) {
        base::stop("Condition '", cl, "' has fewer than 2 replicate samples; cannot estimate within-condition reproducibility")
      }
      cond.results[[cl]] <- base::do.call(noisyr_counts, base::c(base::list(
        expression.matrix = work.mat[, cols.c, drop = FALSE],
        n.elements.per.window = n.elements.per.window,
        optimise.window.length.logical = optimise.window.length.logical,
        similarity.threshold = similarity.threshold,
        method.chosen = method.chosen,
        return.details = TRUE,
        filter.only = TRUE,
        min.replicates = min.replicates,
        na.policy = na.policy
      ), dots))
    }
    union.mask <- base::Reduce(`|`, base::lapply(cond.results, `[[`, "feature_mask"))
    if (!base::is.null(base::rownames(work.mat))) base::names(union.mask) <- base::rownames(work.mat)
    # Build per-sample threshold vector aligned to original columns
    thr.all <- base::rep(NA_real_, base::ncol(work.mat))
    if (!base::is.null(base::colnames(work.mat))) base::names(thr.all) <- base::colnames(work.mat)
    for (cl in cond.lvls) {
      cols.c <- base::which(base::as.character(cond.vec) == cl)
      thr.all[cols.c] <- base::rep_len(base::as.numeric(cond.results[[cl]]$thresholds), base::length(cols.c))
    }
    rm.flag <- if ("remove.noisy.features" %in% base::names(dots)) base::isTRUE(dots$remove.noisy.features) else TRUE
    denoised.mat <- if (rm.flag) work.mat[union.mask, , drop = FALSE] else work.mat
    if (!base::isTRUE(filter.only)) {
      denoised.mat <- .call_with_matched_args(
        noisyr::remove_noise_from_matrix,
        base::list(
          expression.matrix = denoised.mat,
          noise.thresholds = thr.all,
          remove.noisy.features = FALSE,
          filter.only = FALSE
        ),
        dots
      )
    }
    res <- base::list(
      denoised = denoised.mat,
      raw_counts = work.mat,
      feature_mask = union.mask,
      thresholds = thr.all,
      by.group = cond.results,
      method.chosen = method.chosen,
      similarity.threshold = similarity.threshold,
      n_features_in = base::nrow(work.mat),
      n_features_eligible = base::sum(union.mask),
      n_features_kept = base::sum(union.mask),
      n_features_returned = base::nrow(denoised.mat),
      n_features_removed = base::nrow(work.mat) - base::nrow(denoised.mat),
      adjusted = !base::isTRUE(filter.only),
      status = if (base::any(base::is.finite(thr.all))) "ok" else "insufficient_evidence",
      mode = "within_condition"
    )
    base::class(res) <- "noisyr_counts_result"
    if (is.se && !base::isTRUE(return.details)) {
      return(annotate_se(orig.obj, union.mask, res[c("thresholds", "n_features_in", "n_features_eligible",
                                                     "n_features_kept", "n_features_removed", "mode", "status")]))
    }
    return(if (base::isTRUE(return.details)) res else res$denoised)
  }

  # E4: If exclusively Density_based method(s) requested and no window optimisation, skip similarity completely!
  all.density <- base::all(base::grepl("^Density_based-", method.chosen)) && !base::isTRUE(optimise.window.length.logical)

  if (base::isTRUE(optimise.window.length.logical)) {
    n.elements.per.window <- .call_with_matched_args(
      noisyr::optimise_window_length,
      base::list(expression.matrix = if (is.sparse) base::as.matrix(work.mat) else work.mat),
      dots
    )
  }

  if (all.density) {
    expression.summary <- NULL
    curve.input <- work.mat
  } else {
    expression.summary <- .call_with_matched_args(
      noisyr::calculate_expression_similarity_counts,
      base::list(
        expression.matrix = work.mat,
        n.elements.per.window = n.elements.per.window,
        na.policy = na.policy
      ),
      dots
    )
    curve.input <- expression.summary
  }

  if (base::length(similarity.threshold) > 1L || base::length(method.chosen) > 1L) {
    base::message("Selecting parameters that minimise the coefficient of variation...")
    stats.table <- .call_with_matched_args(
      noisyr::calculate_noise_threshold_method_statistics,
      base::list(
        expression = curve.input,
        similarity.threshold.sequence = similarity.threshold,
        method.chosen.sequence = method.chosen
      ),
      dots
    )
    cv <- stats.table$noise.threshold.coefficient.of.variation
    valid.cv <- base::is.finite(cv) & base::is.finite(stats.table$noise.threshold.mean) &
      (stats.table$noise.threshold.mean > 0)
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

  curves <- base::suppressMessages(.call_with_matched_args(
    noisyr::calculate_noise_threshold_curves,
    base::list(expression = curve.input, method.chosen = method.chosen),
    dots
  ))
  noise.thresholds <- noisyr::noise_thresholds_from_curves(curves, similarity.threshold)
  thr.vec <- .align_sample_thresholds(noise.thresholds, base::ncol(work.mat), base::colnames(work.mat))
  feature.mask <- .compute_feature_pass_mask(work.mat, thr.vec, min.replicates = min.replicates, na.policy = na.policy)

  expression.matrix.denoised <- .call_with_matched_args(
    noisyr::remove_noise_from_matrix,
    base::list(
      expression.matrix = work.mat,
      noise.thresholds = noise.thresholds,
      filter.only = filter.only,
      min.replicates = min.replicates
    ),
    dots
  )
  base::message(">>> Done! <<<")

  status <- if (base::any(base::is.finite(thr.vec))) {
    "ok"
  } else if (base::any(base::is.infinite(thr.vec))) {
    "no_crossing"
  } else {
    "insufficient_evidence"
  }
  n.elig <- base::sum(feature.mask)
  n.ret <- base::nrow(expression.matrix.denoised)

  if (base::isTRUE(return.details)) {
    res <- base::list(
      denoised = expression.matrix.denoised,
      raw_counts = work.mat,
      feature_mask = feature.mask,
      thresholds = noise.thresholds,
      sample_status = curves$sample.status,
      method.chosen = method.chosen,
      similarity.threshold = similarity.threshold,
      similarity.measure = if (!base::is.null(expression.summary)) base::attr(expression.summary, "similarity.measure") else NA_character_,
      summary = expression.summary,
      curves = curves,
      n_features_in = base::nrow(work.mat),
      n_features_eligible = n.elig,
      n_features_kept = n.elig,
      n_features_returned = n.ret,
      n_features_removed = base::nrow(work.mat) - n.ret,
      adjusted = !base::isTRUE(filter.only),
      status = status,
      mode = "matrix"
    )
    base::class(res) <- "noisyr_counts_result"
    return(res)
  }

  if (is.se) {
    return(annotate_se(orig.obj, feature.mask, base::list(
      thresholds = noise.thresholds,
      sample_status = curves$sample.status,
      method.chosen = method.chosen,
      similarity.threshold = similarity.threshold,
      n_features_in = base::nrow(work.mat),
      n_features_eligible = n.elig,
      n_features_kept = n.elig,
      n_features_returned = n.ret,
      n_features_removed = base::nrow(work.mat) - n.ret,
      status = status
    )))
  }

  return(expression.matrix.denoised)
}
