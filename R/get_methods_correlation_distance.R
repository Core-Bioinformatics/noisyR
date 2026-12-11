#' Show the methods for calculating correlation or distance
#' @description This function outputs the methods available for the calculation of
#' the correlation or distance. The standard correlation methods use \code{stats::cor} and
#' a wide variety of distance methods are available using the \code{philentropy} package.
#' To be used as input in \code{\link{calculate_expression_similarity_counts}} or
#' \code{\link{calculate_expression_similarity_transcript}}.
#' @param names whether to output names (default) or characterisation
#' as similarity (\code{"s"}) or dissimilarity (\code{"d"}) (used internally to invert
#' dissimilarity measures)
#' @return A character vector of options for the \code{similarity.measure} argument;
#' if \code{names = FALSE}, a vector of types (\code{"s"} / \code{"d"}) of the same length.
#' @export
#' @examples get_methods_correlation_distance()
get_methods_correlation_distance <- function(names = TRUE) {
  methods.correlation <- base::c("pearson", "kendall", "spearman")
  methods.distance <- philentropy::getDistMethods()
  methods.all <- base::c(
    base::paste0("correlation_", methods.correlation),
    base::paste0("distance_", methods.distance)
  )
  if (base::isTRUE(names)) {
    return(methods.all)
  }
  # Classify explicitly by metric name rather than fragile positional indexing
  sim.distance.names <- base::c(
    "intersection", "tanimoto", "inner_product", "harmonic_mean",
    "cosine", "hassebrook", "fidelity"
  )
  is.sim <- (methods.all %in% base::paste0("correlation_", methods.correlation)) |
    (methods.all %in% base::paste0("distance_", sim.distance.names))
  base::ifelse(is.sim, "s", "d")
}
