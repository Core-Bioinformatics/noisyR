#' Run the noisyR pipeline for the transcript approach
#' @description Calls the functions to run each of the three steps of the pipeline
#' (similarity calculation, noise quantification, noise removal), with the specified parameters.
#' See the individual function documentation for more details and required arguments.
#' Required steps: \code{\link{calculate_expression_similarity_transcript}},
#' \code{\link{calculate_noise_threshold}}, \code{\link{remove_noise_from_bams}}.
#' Optional steps: \code{\link{calculate_noise_threshold_method_statistics}}.
#' @param bams,path.bams either a path to the directory where the BAM files are
#' or a vector of paths to each individual file; if a path is specified,
#' it extracts all files that end in \code{.bam}; looks in the working directory by default
#' @param genes a tibble of the exons extracted from the GTF/GFF file
#' @param path.gtf path to the GTF/GFF annotation file (only used if \code{genes} is \code{NULL})
#' @param ncores number of cores for parallel computation (forwarded to both similarity
#' calculation and BAM filtering); defaults to 1
#' @param similarity.threshold,method.chosen parameters passed on to
#' \code{\link{calculate_noise_threshold}}; only Boxplot-based methods are accepted
#' for the transcript approach
#' @param write.bams logical; if \code{TRUE} (default), write filtered BAM files via
#' \code{\link{remove_noise_from_bams}}; if \code{FALSE}, skip BAM rewriting and return
#' the filtered feature table and thresholds cleanly
#' @param ... arguments passed on to individual pipeline steps
#' @return Invisible \code{NULL} when \code{write.bams = TRUE} (filtered BAMs are written),
#' or a list containing \code{genes.filtered}, \code{noise.thresholds}, and
#' \code{expression.summary} when \code{write.bams = FALSE}.
#' @seealso \code{\link{noisyr}}, \code{\link{noisyr_counts}}
#' @export
#' @examples
#' bams <- rep(system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE), 2)
#' genes <- data.frame("id" = 1:2,
#'                     "gene_id" = c("gene1", "gene2"),
#'                     "seqid" = c("seq1", "seq2"),
#'                     "start" = 1,
#'                     "end" = 1600)
#' out.bams <- file.path(tempdir(), paste0(seq_along(bams), "_", basename(bams), ".noisefiltered.bam"))
#' noisyr_transcript(
#'   bams = bams,
#'   genes = genes,
#'   destination.files = out.bams
#' )
noisyr_transcript <- function(
  bams = NULL,
  path.bams = ".",
  genes = NULL,
  path.gtf = list.files(".", pattern = "\\.g[tf]f$"),
  ncores = 1,
  similarity.threshold = 0.25,
  method.chosen = "Boxplot-IQR",
  write.bams = TRUE,
  ...
) {
  base::message(">>> noisyR transcript approach pipeline <<<")

  if (base::is.null(bams)) {
    bams <- base::list.files(path.bams, pattern = "\\.bam$", full.names = TRUE)
  }
  if (base::length(bams) < 2L) base::stop("Please provide at least 2 BAM files")

  if (base::is.null(genes)) {
    base::message("Creating gene table from gtf file...")
    genes <- noisyr::cast_gtf_to_genes(path.gtf, ...)
  }
  if (base::nrow(genes) < 2L) base::stop("Please provide at least 2 genes")

  expression.summary <- noisyr::calculate_expression_similarity_transcript(
    bams = bams,
    genes = genes,
    ncores = ncores,
    ...
  )

  accepted.methods <- noisyr::get_methods_calculate_noise_threshold()[8:10]
  if (!base::any(method.chosen %in% accepted.methods)) {
    base::message("Method(s) chosen not suitable for the transcript approach, defaulting to Boxplot-IQR...")
    method.chosen <- "Boxplot-IQR"
  } else if (!base::all(method.chosen %in% accepted.methods)) {
    base::message("Ignoring non-Boxplot methods for the transcript approach...")
    method.chosen <- method.chosen[method.chosen %in% accepted.methods]
  }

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

  noise.thresholds <- noisyr::calculate_noise_threshold(
    expression = expression.summary,
    similarity.threshold = similarity.threshold,
    method.chosen = method.chosen,
    ...
  )

  if (!base::isTRUE(write.bams)) {
    genes.filtered <- noisyr::filter_genes_transcript(
      genes = genes,
      expression.matrix = expression.summary$expression.matrix,
      noise.thresholds = noise.thresholds,
      ...
    )
    base::message(">>> Done! <<<")
    return(base::list(
      genes.filtered = genes.filtered,
      noise.thresholds = noise.thresholds,
      expression.summary = expression.summary
    ))
  }

  noisyr::remove_noise_from_bams(
    bams = bams,
    genes = genes,
    noise.thresholds = noise.thresholds,
    expression = expression.summary,
    ncores = ncores,
    ...
  )

  base::message(">>> Done! <<<")
  return(base::invisible(NULL))
}
