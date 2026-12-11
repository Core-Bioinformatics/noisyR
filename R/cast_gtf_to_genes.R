#' Function to extract exon names and positions from a GTF or GFF3 file
#' @description This function is used to extract all exons (or another specified feature)
#' and their genomic positions from an input GTF or GFF3 file. Handles gzipped files,
#' comment headers, apostrophes in gene attributes, and GFF3 \code{##FASTA} trailers.
#' @param filename path to the GTF/GFF3 file (plain or \code{.gz})
#' @param feature the feature type name to filter the feature (3rd) column of the GTF/GFF3 file;
#' default is \code{"exon"}
#' @param att_of_interest the attribute key to extract from the 9th column of the GTF/GFF3 file;
#' default is \code{"gene_id"}
#' @param ... arguments passed on to other methods
#' @return A tibble with columns \code{gene_id}, \code{seqid}, \code{start}, and \code{end}.
#' @export
#' @examples
#' fl <- system.file("extdata", "example.gtf.gz", package = "Rsamtools", mustWork = TRUE)
#' cast_gtf_to_genes(fl)
cast_gtf_to_genes <- function(
  filename,
  feature = "exon",
  att_of_interest = "gene_id",
  ...
) {
  if (!base::is.character(filename) || base::length(filename) != 1L || !base::file.exists(filename)) {
    base::stop("GTF/GFF file does not exist: ", base::paste(filename, collapse = ", "))
  }
  con <- base::gzfile(filename, open = "rt")
  base::on.exit(base::close(con), add = TRUE)
  lines <- base::readLines(con, warn = FALSE)
  if (base::length(lines) == 0L) {
    return(tibble::tibble(gene_id = base::character(0), seqid = base::character(0),
                          start = base::integer(0), end = base::integer(0)))
  }
  # Stop before any embedded GFF3 ##FASTA section
  fasta.idx <- base::which(base::grepl("^##FASTA\\b", lines))
  if (base::length(fasta.idx) > 0L) {
    lines <- lines[base::seq_len(fasta.idx[1L] - 1L)]
  }
  # Drop comments and blank lines
  lines <- lines[!base::grepl("^#", lines) & base::nzchar(base::trimws(lines))]
  if (base::length(lines) == 0L) {
    return(tibble::tibble(gene_id = base::character(0), seqid = base::character(0),
                          start = base::integer(0), end = base::integer(0)))
  }

  gtf <- utils::read.table(
    text = lines,
    sep = "\t",
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    colClasses = c("character", "character", "character", "integer",
                   "integer", "character", "character", "character",
                   "character")
  )
  base::colnames(gtf) <- base::c("seqid", "source", "feature", "start",
                                 "end", "score", "strand", "frame", "attributes")
  gtf <- gtf[gtf$feature == feature, , drop = FALSE]
  if (base::nrow(gtf) == 0L) {
    return(tibble::tibble(gene_id = base::character(0), seqid = base::character(0),
                          start = base::integer(0), end = base::integer(0)))
  }

  # Extract exact attribute key `att_of_interest` supporting GTF (`key "val";`) and GFF3 (`key=val;`)
  att <- base::strsplit(gtf$attributes, ";[[:space:]]*", perl = TRUE)
  att.row <- base::rep(base::seq_along(att), base::lengths(att))
  att.flat <- base::trimws(base::unlist(att))
  key.escaped <- base::gsub("([][{}()+*^$.|\\\\?])", "\\\\\\1", att_of_interest)
  pattern <- base::paste0("^", key.escaped, "([[:space:]]+|=)")
  matches <- base::grep(pattern, att.flat, perl = TRUE)
  first.match <- matches[base::match(base::seq_len(base::nrow(gtf)), att.row[matches])]
  raw.vals <- base::sub(pattern, "", att.flat[first.match], perl = TRUE)
  gene_id <- base::gsub('^"|"$|;$', "", base::trimws(raw.vals))
  gene_id[base::is.na(first.match)] <- NA_character_
  if (base::anyNA(gene_id)) {
    base::warning(
      base::sum(base::is.na(gene_id)), " feature(s) lacked attribute '", att_of_interest,
      "' and were dropped."
    )
    ok <- !base::is.na(gene_id)
    gene_id <- gene_id[ok]
    gtf <- gtf[ok, , drop = FALSE]
  }

  genes <- tibble::tibble(
    gene_id = gene_id, seqid = gtf$seqid,
    start = gtf$start, end = gtf$end
  )
  genes <- genes[!base::duplicated(genes), ]
  return(genes)
}
