#' Run the noisyR pipeline
#' @description Calls one of \code{\link{noisyr_counts}},
#' \code{\link{noisyr_transcript}}, or \code{\link{noisyr_adjacency}}.
#' See the individual function documentation for more details and required arguments.
#' @param approach.for.similarity.calculation which approach to use:
#' \code{"counts"} (default), \code{"transcript"}, or \code{"adjacency"}
#' @param ... arguments passed on to \code{noisyr_counts},
#' \code{noisyr_transcript}, or \code{noisyr_adjacency}
#' @return For \code{"counts"}, the denoised expression matrix (or structured
#' \code{noisyr_counts_result} / annotated container); for \code{"transcript"},
#' invisible \code{NULL} (or filtered feature list when \code{write.bams = FALSE});
#' for \code{"adjacency"}, a \code{noisyr_adjacency_result} object.
#' @useDynLib noisyr, .registration = TRUE, .fixes = ".C_"
#' @importFrom magrittr %>%
#' @export
#' @examples
#' noisyr(approach.for.similarity.calculation = "counts",
#'        expression.matrix = matrix(1:100, ncol = 5))
noisyr <- function(approach.for.similarity.calculation = c("counts", "transcript", "adjacency"), ...) {
  approach <- base::match.arg(approach.for.similarity.calculation)
  if (approach == "counts") {
    noisyr::noisyr_counts(...)
  } else if (approach == "transcript") {
    noisyr::noisyr_transcript(...)
  } else if (approach == "adjacency") {
    noisyr::noisyr_adjacency(...)
  }
}
