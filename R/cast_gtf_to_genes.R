#' Function to extract exon names and positions from a GTF or GFF3 file
#' @description This function is used to extract all exons (or another specified feature)
#' and their genomic positions from an input GTF or GFF3 file. Reads in bounded chunks
#' and stops immediately upon encountering a GFF3 \code{##FASTA} section (avoiding
#' loading embedded sequences into RAM), handles gzipped files, apostrophes in gene
#' attributes, GFF3 percent-encoding, and validates genomic coordinates.
#' @param filename path to the GTF/GFF3 file (plain or \code{.gz})
#' @param feature the feature type name to filter the feature (3rd) column of the GTF/GFF3 file;
#' default is \code{"exon"}
#' @param att_of_interest the attribute key to extract from the 9th column of the GTF/GFF3 file;
#' default is \code{"gene_id"}
#' @param chunk.lines number of lines parsed per chunk; default \code{50000L}
#' @param keep.strand logical; if \code{TRUE}, also return \code{strand} column;
#' default \code{FALSE} (returns canonical 4-column table \code{gene_id, seqid, start, end})
#' @param ... arguments passed on to other methods
#' @return A tibble with columns \code{gene_id}, \code{seqid}, \code{start}, and \code{end}
#' (plus \code{strand} when \code{keep.strand = TRUE}).
#' @export
#' @examples
#' fl <- system.file("extdata", "example.gtf.gz", package = "Rsamtools", mustWork = TRUE)
#' cast_gtf_to_genes(fl)
cast_gtf_to_genes <- function(
  filename,
  feature = "exon",
  att_of_interest = "gene_id",
  chunk.lines = 50000L,
  keep.strand = FALSE,
  ...
) {
  if (!base::is.character(filename) || base::length(filename) != 1L || !base::file.exists(filename)) {
    base::stop("GTF/GFF file does not exist: ", base::paste(filename, collapse = ", "))
  }
  chunk.lines <- base::max(1000L, base::as.integer(chunk.lines))
  con <- base::gzfile(filename, open = "rt")
  base::on.exit(base::close(con), add = TRUE)

  empty_out <- function() {
    if (base::isTRUE(keep.strand)) {
      tibble::tibble(gene_id = base::character(0), seqid = base::character(0),
                     start = base::integer(0), end = base::integer(0),
                     strand = base::character(0))
    } else {
      tibble::tibble(gene_id = base::character(0), seqid = base::character(0),
                     start = base::integer(0), end = base::integer(0))
    }
  }

  key.escaped <- base::gsub("([][{}()+*^$.|\\\\?])", "\\\\\\1", att_of_interest)
  pattern <- base::paste0("^", key.escaped, "([[:space:]]+|=)")
  chunks <- base::list()
  n.missing.att <- 0L
  n.bad.coord <- 0L

  repeat {
    lines <- base::readLines(con, n = chunk.lines, warn = FALSE)
    if (base::length(lines) == 0L) break
    fasta.idx <- base::which(base::grepl("^##FASTA\\b", lines))
    hit.fasta <- base::length(fasta.idx) > 0L
    if (hit.fasta) {
      lines <- if (fasta.idx[1L] > 1L) lines[base::seq_len(fasta.idx[1L] - 1L)] else base::character(0)
    }
    if (base::length(lines) > 0L) {
      lines <- lines[!base::grepl("^#", lines) & base::nzchar(base::trimws(lines))]
    }
    if (base::length(lines) > 0L) {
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
      if (base::nrow(gtf) > 0L) {
        valid.c <- !base::is.na(gtf$start) & !base::is.na(gtf$end) &
          (gtf$start >= 1L) & (gtf$end >= gtf$start)
        if (!base::all(valid.c)) {
          n.bad.coord <- n.bad.coord + base::sum(!valid.c)
          gtf <- gtf[valid.c, , drop = FALSE]
        }
      }
      if (base::nrow(gtf) > 0L) {
        att <- base::strsplit(gtf$attributes, ";[[:space:]]*", perl = TRUE)
        att.row <- base::rep(base::seq_along(att), base::lengths(att))
        att.flat <- base::trimws(base::unlist(att))
        matches <- base::grep(pattern, att.flat, perl = TRUE)
        first.match <- matches[base::match(base::seq_len(base::nrow(gtf)), att.row[matches])]
        strip_ws <- function(v) base::gsub("^[\\p{Z}\\p{C}\\s]+|[\\p{Z}\\p{C}\\s]+$", "", v, perl = TRUE)
        raw.vals <- base::sub(pattern, "", att.flat[first.match], perl = TRUE)
        gene_id <- strip_ws(base::gsub('^"|"$|;$', "", strip_ws(raw.vals)))
        gene_id[base::is.na(first.match) | !base::nzchar(gene_id)] <- NA_character_
        # Decode GFF3 percent-encoding if present, mark UTF-8, and strip all Unicode whitespace/control IDs (incl. NBSP, VT)
        pct <- !base::is.na(gene_id) & base::grepl("%[0-9A-Fa-f]{2}", gene_id)
        if (base::any(pct)) {
          dec.v <- base::vapply(gene_id[pct], utils::URLdecode, base::character(1))
          base::Encoding(dec.v) <- "UTF-8"
          gene_id[pct] <- strip_ws(dec.v)
          gene_id[!base::is.na(gene_id) & !base::nzchar(gene_id)] <- NA_character_
        }
        if (base::anyNA(gene_id)) {
          n.missing.att <- n.missing.att + base::sum(base::is.na(gene_id))
          ok <- !base::is.na(gene_id)
          gene_id <- gene_id[ok]
          gtf <- gtf[ok, , drop = FALSE]
        }
        if (base::length(gene_id) > 0L) {
          tb <- if (base::isTRUE(keep.strand)) {
            tibble::tibble(gene_id = gene_id, seqid = gtf$seqid,
                           start = gtf$start, end = gtf$end, strand = gtf$strand)
          } else {
            tibble::tibble(gene_id = gene_id, seqid = gtf$seqid,
                           start = gtf$start, end = gtf$end)
          }
          chunks[[base::length(chunks) + 1L]] <- tb
        }
      }
    }
    if (hit.fasta) break
  }

  if (n.bad.coord > 0L) {
    base::warning(n.bad.coord, " feature(s) had invalid coordinates (NA, < 1, or start > end) and were dropped.")
  }
  if (n.missing.att > 0L) {
    base::warning(n.missing.att, " feature(s) lacked attribute '", att_of_interest, "' and were dropped.")
  }
  if (base::length(chunks) == 0L) return(empty_out())
  genes <- dplyr::bind_rows(chunks)
  genes <- genes[!base::duplicated(genes), ]
  return(genes)
}
