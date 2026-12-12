# Internal helper: compute exact raw-scale feature eligibility mask consistently across
# dense, sparse (general or symmetric), and DelayedArray matrices (fixes E3 & B3).
.compute_feature_pass_mask <- function(expression.matrix, thr.vec, min.replicates = 1L, na.policy = "zero") {
  n.rows <- base::nrow(expression.matrix)
  n.cols <- base::ncol(expression.matrix)
  min.replicates <- base::max(1L, base::as.integer(min.replicates))
  valid.thr <- base::is.finite(thr.vec)
  pass.counts <- base::integer(n.rows)

  if (!base::any(valid.thr)) {
    mask <- base::rep(FALSE, n.rows)
    if (!base::is.null(base::rownames(expression.matrix))) base::names(mask) <- base::rownames(expression.matrix)
    return(mask)
  }

  if (base::inherits(expression.matrix, "sparseMatrix") && base::requireNamespace("Matrix", quietly = TRUE)) {
    sm.mat <- base::suppressWarnings(.canonicalize_sparse_dgC(expression.matrix, na.policy = na.policy))
    sm <- Matrix::summary(sm.mat)
    # Only samples with finite thresholds vote; thr <= 0 requires strictly positive (> 0) count
    in.valid <- valid.thr[sm$j]
    if (base::any(in.valid)) {
      si <- sm$i[in.valid]
      sj <- sm$j[in.valid]
      sx <- sm$x[in.valid]
      tj <- thr.vec[sj]
      hit <- !base::is.na(sx) & base::ifelse(tj <= 0, sx > 0, sx >= tj)
      if (base::any(hit)) {
        pass.counts <- base::tabulate(si[hit], nbins = n.rows)
      }
    }
  } else {
    dm <- if (base::is.matrix(expression.matrix)) expression.matrix else base::as.matrix(expression.matrix)
    for (j in base::which(valid.thr)) {
      col.j <- dm[, j]
      tj <- thr.vec[j]
      hit.j <- if (tj <= 0) {
        base::is.finite(col.j) & (col.j > 0)
      } else {
        base::is.finite(col.j) & (col.j >= tj)
      }
      pass.counts <- pass.counts + base::as.integer(hit.j)
    }
  }

  mask <- pass.counts >= min.replicates
  if (!base::is.null(base::rownames(expression.matrix))) {
    base::names(mask) <- base::rownames(expression.matrix)
  }
  mask
}

#' Function to remove the noisy reads from the expression matrix
#' @description Filters and optionally adjusts an expression matrix using per-sample
#' (or scalar) abundance thresholds. Supports dense numeric matrices and sparse
#' \code{Matrix} objects (canonicalising symmetric/triangular sparse classes before
#' eligibility evaluation), aligns named \code{noise.thresholds} by sample name,
#' excludes failed (\code{NA}) sample thresholds from voting, and requires strictly
#' positive counts (\code{> 0}) when a threshold equals \code{0}.
#' @param expression.matrix the expression matrix (dense numeric matrix or sparse \code{Matrix})
#' @param noise.thresholds a vector of expression thresholds by sample (aligned by name
#' when named), or a singular value to be used as a fixed noise threshold
#' @param add.threshold whether to add the noise threshold to all values in the expression matrix
#' (default \code{TRUE}), or set entries below the threshold to the threshold; ignored when
#' \code{filter.only = TRUE}
#' @param average.threshold if \code{TRUE} (default), uses the average of the finite thresholds
#' across samples when adjusting entries; if \code{FALSE}, uses per-sample thresholds
#' @param remove.noisy.features logical, whether rows of the expression matrix that fail
#' the noise threshold should be removed (default \code{TRUE})
#' @param export.csv option to write the matrix into a csv after the noise removal;
#' should be \code{NULL} or the name of the output file
#' @param ... arguments passed on to other methods
#' @param filter.only logical; if \code{TRUE}, only drops noisy rows (when
#' \code{remove.noisy.features = TRUE}) and preserves original raw counts untouched
#' (recommended before count-based differential expression tools such as edgeR or DESeq2,
#' and preserves sparse \code{Matrix} storage); default \code{FALSE}
#' @param round.threshold logical; whether to round thresholds before shifting/flooring
#' counts (default \code{TRUE}; set \code{FALSE} for fractional normalised expression)
#' @param min.replicates minimum number of valid samples in which a feature must exceed
#' its threshold to be retained; default \code{1L}
#' @return Returns the expression matrix with the noise removed. When \code{filter.only = TRUE}
#' on a sparse \code{Matrix}, sparsity is preserved.
#' @seealso \code{\link{remove_noise_from_bams}}
#' @export
#' @examples
#' expression.matrix <- matrix(1:100, ncol = 5)
#' noise.thresholds <- c(5, 30, 45, 62, 83)
#' remove_noise_from_matrix(
#'     expression.matrix = expression.matrix,
#'     noise.thresholds = noise.thresholds
#' )
remove_noise_from_matrix <- function(
  expression.matrix,
  noise.thresholds,
  add.threshold = TRUE,
  average.threshold = TRUE,
  remove.noisy.features = TRUE,
  export.csv = NULL,
  ...,
  filter.only = FALSE,
  round.threshold = TRUE,
  min.replicates = 1L
) {
  n.cols <- base::ncol(expression.matrix)
  if (base::length(noise.thresholds) == 1L) {
    base::message("noise.thresholds only has 1 value, using a fixed threshold...")
  }
  thr.vec <- .align_sample_thresholds(noise.thresholds, n.cols, base::colnames(expression.matrix))
  valid.thr <- base::is.finite(thr.vec)
  if (!base::any(valid.thr)) {
    base::warning("All noise.thresholds are NA/non-finite (insufficient evidence); no features pass threshold.")
  }

  base::message("Denoising expression matrix...")
  is.sparse <- base::inherits(expression.matrix, "sparseMatrix")
  expression.matrix.denoised <- expression.matrix

  if (remove.noisy.features) {
    base::message("    removing noisy genes")
    above.noise.threshold <- .compute_feature_pass_mask(
      expression.matrix, thr.vec, min.replicates = min.replicates, na.policy = "zero"
    )
    expression.matrix.denoised <- expression.matrix.denoised[above.noise.threshold, , drop = FALSE]
  }

  if (!base::isTRUE(filter.only) && base::any(valid.thr)) {
    mean.valid <- base::mean(thr.vec[valid.thr])
    adj.thr <- base::numeric(n.cols)
    adj.thr[valid.thr] <- if (average.threshold) mean.valid else thr.vec[valid.thr]
    if (base::isTRUE(round.threshold)) {
      adj.thr[valid.thr] <- base::round(adj.thr[valid.thr])
    }
    base::message("    adjusting matrix")
    if (is.sparse && base::all(adj.thr == 0)) {
      if (!add.threshold) {
        sm.c <- base::suppressWarnings(.canonicalize_sparse_dgC(expression.matrix.denoised, na.policy = "zero"))
        if (base::any(sm.c@x < 0)) {
          expression.matrix.denoised <- base::as.matrix(sm.c)
          for (j in base::which(valid.thr)) {
            expression.matrix.denoised[, j] <- base::pmax(expression.matrix.denoised[, j], 0)
          }
        }
      }
    } else {
      if (is.sparse) {
        expression.matrix.denoised <- base::as.matrix(expression.matrix.denoised)
      }
      if (base::nrow(expression.matrix.denoised) > 0L) {
        # Never mutate failed/unattainable (!valid.thr) sample columns with synthetic values (fixes E3!)
        if (!add.threshold) {
          for (j in base::which(valid.thr)) {
            expression.matrix.denoised[, j] <- base::pmax(expression.matrix.denoised[, j], adj.thr[j])
          }
        } else {
          for (j in base::which(valid.thr)) {
            expression.matrix.denoised[, j] <- expression.matrix.denoised[, j] + adj.thr[j]
          }
        }
      }
    }
  }

  if (!base::is.null(export.csv)) {
    out.mat <- if (base::inherits(expression.matrix.denoised, "Matrix")) {
      base::as.matrix(expression.matrix.denoised)
    } else {
      expression.matrix.denoised
    }
    utils::write.csv(out.mat, file = export.csv)
  }
  return(expression.matrix.denoised)
}
