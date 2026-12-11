#' Function to filter the gene table for the transcript approach
#' @description This function is used to filter the gene table (usually created with
#' \code{\link{cast_gtf_to_genes}}), only keeping genes or exons above the noise thresholds.
#' Supports both exon-level expression matrices (1-to-1 with \code{genes} rows) and
#' gene-level expression matrices (matched explicitly by \code{rownames(expression.matrix)}
#' against \code{genes$gene_id}).
#' @param genes a tibble/data.frame of exons extracted from the GTF/GFF file
#' (usually the output of \code{\link{cast_gtf_to_genes}})
#' @param expression.matrix the expression matrix (exon-level or gene-level with gene IDs in rownames)
#' @param noise.thresholds a vector of expression thresholds by sample (or scalar fixed threshold)
#' @param filter.by Either \code{"gene"} (default) or \code{"exon"}; if \code{filter.by = "gene"},
#' a gene is retained if at least one of its exons (or its gene-level count) is above the noise
#' threshold in at least one sample; if \code{filter.by = "exon"}, each exon is filtered individually
#' (requires an exon-level expression matrix aligned 1-to-1 with \code{genes})
#' @param ... arguments passed on to other methods
#' @return Returns a filtered tibble/data.frame of exons above the noise thresholds.
#' @export
#' @examples
#' bams <- rep(system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE), 2)
#' genes <- data.frame("id" = 1:2,
#'                     "gene_id" = c("gene1", "gene2"),
#'                     "seqid" = c("seq1", "seq2"),
#'                     "start" = 1,
#'                     "end" = 1600)
#' noise.thresholds <- c(0, 1)
#' expression.summary <- calculate_expression_similarity_transcript(
#'   bams = bams,
#'   genes = genes,
#'   mapq.unique = 99
#' )
#' filter_genes_transcript(
#'     genes = genes,
#'     expression.matrix = expression.summary$expression.matrix,
#'     noise.thresholds = noise.thresholds
#' )
filter_genes_transcript <- function(
  genes,
  expression.matrix,
  noise.thresholds,
  filter.by = c("gene", "exon"),
  ...
) {
  filter.by <- base::match.arg(filter.by)
  base::message("  filtering genes using the noise thresholds")
  ngenes <- base::nrow(genes)
  n.cols <- base::ncol(expression.matrix)
  if (base::length(noise.thresholds) == 1L) {
    noise.thresholds <- base::rep(base::as.numeric(noise.thresholds), n.cols)
  } else if (base::length(noise.thresholds) != n.cols) {
    base::stop("noise.thresholds needs to be length 1 or ncol(expression.matrix)")
  }

  # Vectorised column-wise check (no nrow x ncol threshold matrix allocation)
  n.expr <- base::nrow(expression.matrix)
  above.noise.threshold <- base::logical(n.expr)
  for (j in base::seq_len(n.cols)) {
    col.j <- expression.matrix[, j]
    above.noise.threshold <- above.noise.threshold | (!base::is.na(col.j) & (col.j >= noise.thresholds[j]))
  }

  rn <- base::rownames(expression.matrix)
  gene.ids <- base::as.character(genes$gene_id)
  is.exon.aligned <- (n.expr == ngenes) &&
    (base::is.null(rn) || base::identical(base::as.character(rn), gene.ids))

  if (is.exon.aligned) {
    if (filter.by == "gene") {
      base::message("    doing filtering by gene")
      kept.ids <- base::unique(gene.ids[above.noise.threshold])
      genes <- genes[gene.ids %in% kept.ids, , drop = FALSE]
    } else {
      base::message("    doing filtering by exon")
      genes <- genes[above.noise.threshold, , drop = FALSE]
    }
  } else if (!base::is.null(rn) && base::any(gene.ids %in% rn)) {
    if (filter.by == "exon") {
      base::stop(
        "filter.by = 'exon' requires an exon-level expression matrix aligned 1-to-1 with genes; ",
        "received a gene-level matrix (", n.expr, " rows vs ", ngenes, " exon rows)."
      )
    }
    base::message("    doing filtering by gene (matched by rownames)")
    kept.ids <- rn[above.noise.threshold]
    genes <- genes[gene.ids %in% kept.ids, , drop = FALSE]
  } else {
    base::stop(
      "Cannot align expression.matrix (", n.expr, " rows) with genes (", ngenes,
      " rows): row count differs and rownames do not match genes$gene_id."
    )
  }

  base::message("  kept ", base::nrow(genes), " entries out of ", ngenes)
  return(genes)
}
