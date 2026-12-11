#' Function to remove the noisy reads from the expression matrix
#' @description This function is used to remove the noisy reads from the expression matrix.
#' It uses as input a vector of abundance thresholds; supports both dense numeric matrices
#' and sparse \code{Matrix} objects without allocating an \code{nrow x ncol} threshold matrix.
#' @param expression.matrix the expression matrix (dense numeric matrix or sparse \code{Matrix})
#' @param noise.thresholds a vector of expression thresholds by sample;
#' must be the same length as the number of columns of the expression matrix,
#' or a singular value to be used as a fixed noise threshold
#' @param add.threshold whether to add the noise threshold to all values in the expression matrix
#' (default \code{TRUE}), or set entries below the threshold to the threshold; ignored when
#' \code{filter.only = TRUE}
#' @param average.threshold if \code{TRUE} (default), uses the average of the vector of thresholds
#' across all samples when adjusting entries; if \code{FALSE}, uses per-sample thresholds
#' @param remove.noisy.features logical, whether rows of the expression matrix that are
#' fully under the noise threshold should be removed (default \code{TRUE})
#' @param filter.only logical; if \code{TRUE}, only drops noisy rows (when
#' \code{remove.noisy.features = TRUE}) and preserves original raw counts untouched
#' (recommended before count-based differential expression tools such as edgeR or DESeq2,
#' and preserves sparse \code{Matrix} storage); default \code{FALSE}
#' @param round.threshold logical; whether to round thresholds before shifting/flooring
#' counts (default \code{TRUE}; set \code{FALSE} for fractional normalised expression)
#' @param export.csv option to write the matrix into a csv after the noise removal;
#' should be \code{NULL} or the name of the output file
#' @param ... arguments passed on to other methods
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
#'
remove_noise_from_matrix <- function(
  expression.matrix,
  noise.thresholds,
  add.threshold = TRUE,
  average.threshold = TRUE,
  remove.noisy.features = TRUE,
  filter.only = FALSE,
  round.threshold = TRUE,
  export.csv = NULL,
  ...
) {
  n.cols <- base::ncol(expression.matrix)
  n.rows <- base::nrow(expression.matrix)
  if (base::length(noise.thresholds) == 1L) {
    base::message("noise.thresholds only has 1 value, using a fixed threshold...")
    noise.thresholds <- base::rep(base::as.numeric(noise.thresholds), n.cols)
  } else if (base::length(noise.thresholds) != n.cols) {
    base::stop("noise.thresholds needs to be length 1 or ncol(expression.matrix)")
  } else {
    noise.thresholds <- base::as.numeric(noise.thresholds)
  }

  base::message("Denoising expression matrix...")
  is.sparse <- base::inherits(expression.matrix, "sparseMatrix")
  expression.matrix.denoised <- expression.matrix

  if (remove.noisy.features) {
    base::message("    removing noisy genes")
    above.noise.threshold <- base::logical(n.rows)
    if (is.sparse && base::requireNamespace("Matrix", quietly = TRUE)) {
      # Column-wise check avoids densifying sparse matrices
      if (base::any(noise.thresholds <= 0)) {
        # Columns with threshold <= 0 pass every non-NA row (all implicit zeros >= threshold)
        above.noise.threshold[] <- TRUE
      } else {
        sm <- Matrix::summary(expression.matrix)
        pass.nz <- !base::is.na(sm$x) & (sm$x >= noise.thresholds[sm$j])
        if (base::any(pass.nz)) {
          above.noise.threshold[base::unique(sm$i[pass.nz])] <- TRUE
        }
      }
    } else {
      for (j in base::seq_len(n.cols)) {
        col.j <- expression.matrix[, j]
        pass.j <- !base::is.na(col.j) & (col.j >= noise.thresholds[j])
        above.noise.threshold <- above.noise.threshold | pass.j
      }
    }
    expression.matrix.denoised <- expression.matrix.denoised[above.noise.threshold, , drop = FALSE]
  }

  if (!base::isTRUE(filter.only)) {
    adj.thr <- if (average.threshold) base::rep(base::mean(noise.thresholds), n.cols) else noise.thresholds
    if (base::isTRUE(round.threshold)) {
      adj.thr <- base::round(adj.thr)
    }
    base::message("    adjusting matrix")
    if (is.sparse && base::all(adj.thr == 0)) {
      # Zero shift/floor leaves a non-negative sparse matrix unchanged without densifying
      if (!add.threshold) {
        sm <- Matrix::summary(expression.matrix.denoised)
        if (base::any(sm$x < 0, na.rm = TRUE)) {
          expression.matrix.denoised <- base::as.matrix(expression.matrix.denoised)
          expression.matrix.denoised <- base::pmax(expression.matrix.denoised, 0)
        }
      }
    } else {
      if (is.sparse) {
        expression.matrix.denoised <- base::as.matrix(expression.matrix.denoised)
      }
      if (base::nrow(expression.matrix.denoised) > 0L) {
        if (!add.threshold) {
          for (j in base::seq_len(n.cols)) {
            expression.matrix.denoised[, j] <- base::pmax(expression.matrix.denoised[, j], adj.thr[j])
          }
        } else {
          for (j in base::seq_len(n.cols)) {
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
