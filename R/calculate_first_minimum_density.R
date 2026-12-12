#' Function to find the first local minimum of the density of a vector
#' @description This function is used to estimate the first local minimum of the
#' density of a vector.
#' It is meant to be used on the distribution of expression of genes in a sample;
#' since the distribution tails off, finding the global minimum is not appropriate.
#' When \code{log.transform = TRUE}, applies the exact inverse \eqn{2^x - 1} of
#' \eqn{\log_2(c + 1)} (clamped at 0).
#' @param mat matrix whose columns will be used; usually an expression matrix; it
#' can also be a vector
#' @param log.transform whether to log-transform the data before the density estimation;
#' default is TRUE
#' @param adjust adjust factor for the smoothing, passed to \code{stats::density()}; default is 2
#' @param makeplots a logical value of whether a plot with a vertical line on the minimum found
#' should be printed for each column of the matrix
#' @return The function outputs a single value corresponding to the median of the minima calculated
#' for each column of the matrix. \code{floor()} is taken as a conservative estimate.
#' @export
#' @examples
#' calculate_first_minimum_density(
#'   matrix(c(rep(0,100),rep(3,30),rep(10,50),12,13,15,20),ncol=1),
#'   log.transform=FALSE, makeplots=TRUE
#' )
#'
calculate_first_minimum_density <- function(mat, log.transform = TRUE, adjust = 2, makeplots = FALSE) {
  if (base::is.vector(mat)) {
    mat <- base::matrix(mat, ncol = 1L)
  } else if (base::inherits(mat, "Matrix") || base::inherits(mat, "DelayedArray")) {
    mat <- base::as.matrix(mat)
  }
  n.cols <- base::ncol(mat)
  firstmin.vector <- base::rep(NA_real_, n.cols)
  for (j in base::seq_len(n.cols)) {
    something.is.wrong <- FALSE
    vec <- base::as.numeric(mat[, j])
    vec <- vec[base::is.finite(vec)]
    if (log.transform) {
      vec <- base::log2(base::pmax(vec, 0) + 1)
    }
    if (base::length(vec) < 2L || base::min(vec) == base::max(vec)) {
      next
    }
    dens <- stats::density(vec, adjust = adjust, na.rm = TRUE)
    i <- 2L
    while (dens$y[i] == base::max(dens$y[1L:i])) {
      i <- i + 1L
      if (i > base::length(dens$y)) {
        something.is.wrong <- TRUE
        break
      }
    }
    i <- i - 1L
    firstmax <- dens$x[i]
    idmax <- base::match(firstmax, dens$x)
    i <- idmax
    while (dens$y[i] == base::min(dens$y[idmax:i])) {
      i <- i + 1L
      if (i > base::length(dens$y)) {
        something.is.wrong <- TRUE
        break
      }
    }
    i <- i - 1L
    if (!something.is.wrong) {
      xmain <- dens$x[i:base::length(dens$x)]
      ymain <- dens$y[i:base::length(dens$x)]
      secondmax <- xmain[base::which.max(ymain)]
      below.secondmax <- xmain < secondmax
      if (!base::any(below.secondmax)) {
        something.is.wrong <- TRUE
      } else {
        firstmin <- xmain[below.secondmax][base::which.min(ymain[below.secondmax])]
      }
      if (!something.is.wrong) {
        if (makeplots) {
          x <- NULL; y <- NULL
          base::print(ggplot2::ggplot(data = base::data.frame("x" = dens$x, "y" = dens$y)) +
                        ggplot2::theme_minimal() +
                        ggplot2::geom_line(mapping = ggplot2::aes(x = x, y = y)) +
                        ggplot2::geom_vline(xintercept = firstmin, color = "blue"))
        }
        # Exact mathematical inverse of log2(c + 1) is 2^x - 1 (fixes E1)
        if (log.transform) {
          firstmin <- base::max(0, 2^firstmin - 1)
        }
        firstmin.vector[j] <- firstmin
      }
    }
  }
  valid.min <- firstmin.vector[base::is.finite(firstmin.vector) & (firstmin.vector > 0)]
  if (base::length(valid.min) < (n.cols / 2)) {
    base::message("Distribution does not appear to have two peaks, returning zero")
    firstmin.vector.median <- 0
  } else {
    firstmin.vector.median <- base::floor(stats::median(valid.min))
  }
  return(firstmin.vector.median)
}
