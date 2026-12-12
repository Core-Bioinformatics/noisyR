# Helper: safely sort & index a BAM without clobbering existing .sorted.bam files
.ensure_bam_index <- function(bam.path, make.index = FALSE) {
  bam.index <- base::paste0(bam.path, ".bai")
  if (base::file.exists(bam.index)) return(bam.path)
  if (!base::isTRUE(make.index)) {
    base::stop("BAM index not found for '", bam.path, "'. Set make.index = TRUE to generate one.")
  }
  base::message("Creating BAM index for ", bam.path)
  # First try indexing directly if already coordinate-sorted; fall back to a unique sorted path
  idx.ok <- base::tryCatch({
    Rsamtools::indexBam(bam.path)
    TRUE
  }, error = function(e) FALSE)
  if (idx.ok && base::file.exists(bam.index)) return(bam.path)
  sorted.prefix <- base::paste0(bam.path, ".sorted")
  sorted.bam <- base::paste0(sorted.prefix, ".bam")
  if (base::file.exists(sorted.bam)) {
    sorted.prefix <- base::tempfile(pattern = base::paste0(base::basename(bam.path), ".sorted_"),
                                    tmpdir = base::dirname(bam.path))
  }
  sorted.out <- Rsamtools::sortBam(bam.path, destination = sorted.prefix)
  Rsamtools::indexBam(sorted.out)
  sorted.out
}

#' Function to remove the noisy reads from the BAM files
#' @description Filters BAM files in a single duplicate-free pass, retaining only
#' alignments whose SAMv1 CIGAR-aligned blocks (\code{M/=/X} by default, matching
#' \code{samtools depth}; \code{D} included only when \code{include.deletions = TRUE})
#' overlap at least one retained exon/gene above the noise threshold (and match
#' \code{mapq.unique} when \code{unique.only = TRUE}). Validates that destination
#' paths are unique and disjoint from all input BAMs, protects existing destination
#' files unless \code{overwrite = TRUE}, and writes via unique temporary staging
#' files followed by atomic rename. When no features survive filtering, a valid
#' header-only BAM containing zero records is written.
#' @param bams a character vector of the BAM file names
#' @param genes a tibble of the exons extracted from the GTF/GFF file
#' (usually the output of \code{\link{cast_gtf_to_genes}})
#' @param expression the expression matrix or expression summary list,
#' as calculated by \code{\link{calculate_expression_similarity_transcript}}
#' @param noise.thresholds a vector of expression thresholds by sample;
#' must be the same length as the number of BAM files,
#' or a singular value to be used as a fixed noise threshold
#' @param destination.files names for the output denoised BAM files; by default
#' \code{paste0(basename(bams), ".noisefiltered.bam")} in the working directory
#' @param filter.by Either \code{"gene"} (default) or \code{"exon"}
#' @param make.index whether a BAM index should be generated if missing and for output BAMs
#' @param unique.only whether only uniquely mapped reads should be retained; default \code{TRUE}
#' @param mapq.unique mapping quality values corresponding to uniquely mapped reads;
#' default 255 (255 for STAR, 60 for HISAT2, 42 for Bowtie2, 50 for TopHat)
#' @param ncores number of cores for filtering BAM files in parallel on unix-alikes; default 1
#' @param use.cigar logical; if \code{TRUE} (default), test exon overlap using SAMv1 CIGAR blocks
#' @param include.deletions logical; if \code{FALSE} (default), \code{D} deletions do not count
#' as aligned exon overlap
#' @param overwrite logical; if \code{FALSE} (default), refuse to overwrite existing files in
#' \code{destination.files}
#' @param ... arguments passed on to other methods
#' @return Invisible \code{NULL} (filtered BAM files are written to \code{destination.files}).
#' @seealso \code{\link{remove_noise_from_matrix}}, \code{\link{filter_genes_transcript}}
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
#' out.bams <- file.path(tempdir(), paste0(seq_along(bams), "_", basename(bams), ".noisefiltered.bam"))
#' remove_noise_from_bams(
#'     bams = bams,
#'     genes = genes,
#'     expression = expression.summary,
#'     noise.thresholds = noise.thresholds,
#'     destination.files = out.bams,
#'     mapq.unique = 99,
#'     overwrite = TRUE
#' )
remove_noise_from_bams <- function(
  bams,
  genes,
  expression,
  noise.thresholds,
  destination.files = base::paste0(base::basename(bams), ".noisefiltered.bam"),
  filter.by = c("gene", "exon"),
  make.index = FALSE,
  unique.only = TRUE,
  mapq.unique = 255,
  ncores = 1,
  use.cigar = TRUE,
  include.deletions = FALSE,
  overwrite = FALSE,
  ...
) {
  if (base::is.matrix(expression)) {
    expression.matrix <- expression
  } else if (base::is.list(expression) &&
             base::identical(base::names(expression)[1L], "expression.matrix")) {
    expression.matrix <- expression$expression.matrix
  } else {
    base::stop("Please provide an expression.matrix or an expression.summary list")
  }

  if (base::length(destination.files) != base::length(bams)) {
    base::stop("destination.files must have the same length as bams")
  }
  if (base::ncol(expression.matrix) != base::length(bams)) {
    base::stop(
      "Number of BAM files (", base::length(bams), ") must match ncol(expression.matrix) (",
      base::ncol(expression.matrix), ")"
    )
  }
  if (base::any(!base::file.exists(bams))) {
    missing.b <- bams[!base::file.exists(bams)]
    base::stop("Input BAM file(s) not found: ", base::paste(missing.b, collapse = ", "))
  }

  # Resolve canonical paths and prevent ANY input/output or duplicate-output collision (T1)
  norm_path <- function(p) {
    d <- base::dirname(p)
    d.norm <- base::vapply(d, function(x) {
      if (base::dir.exists(x)) base::normalizePath(x, winslash = "/", mustWork = TRUE)
      else base::normalizePath(x, winslash = "/", mustWork = FALSE)
    }, base::character(1))
    base::file.path(d.norm, base::basename(p))
  }
  in.canon <- base::normalizePath(bams, winslash = "/", mustWork = TRUE)
  out.canon <- norm_path(destination.files)
  if (base::anyDuplicated(out.canon)) {
    base::stop("destination.files contains duplicate paths; supply unique output filenames for each BAM")
  }
  colliding <- base::intersect(out.canon, in.canon)
  if (base::length(colliding) > 0L) {
    base::stop(
      "destination.files collides with input BAM path(s) (refusing to overwrite input data): ",
      base::paste(colliding, collapse = ", ")
    )
  }
  if (!base::isTRUE(overwrite)) {
    existing <- destination.files[base::file.exists(destination.files)]
    if (base::length(existing) > 0L) {
      base::stop(
        "destination.files already exist (set overwrite = TRUE to replace): ",
        base::paste(existing, collapse = ", ")
      )
    }
  }

  # Validate BAM vs expression sample names when both are identifiable
  expr.cn <- base::colnames(expression.matrix)
  if (!base::is.null(expr.cn) && base::all(expr.cn %in% bams) && !base::identical(expr.cn, bams)) {
    base::stop("Order of bams does not match colnames(expression.matrix); align inputs before BAM filtering")
  }

  thr.vec <- .align_sample_thresholds(noise.thresholds, base::ncol(expression.matrix), expr.cn)
  base::message("Denoising ", base::length(bams), " BAM files...")

  genes.sub <- filter_genes_transcript(
    genes = genes,
    expression.matrix = expression.matrix,
    noise.thresholds = thr.vec,
    filter.by = filter.by
  )

  for (j in base::seq_len(base::length(bams))) {
    bams[j] <- .ensure_bam_index(bams[j], make.index = make.index)
  }

  # Re-check against any newly generated sorted BAMs
  in.canon.post <- base::normalizePath(bams, winslash = "/", mustWork = TRUE)
  colliding.post <- base::intersect(out.canon, in.canon.post)
  if (base::length(colliding.post) > 0L) {
    base::stop("destination.files collides with sorted input BAM path(s): ", base::paste(colliding.post, collapse = ", "))
  }

  # Reduce retained exons into sorted disjoint intervals per chromosome.
  reg.by.seq <- base::list()
  if (base::nrow(genes.sub) > 0L) {
    gr <- GenomicRanges::reduce(GenomicRanges::GRanges(
      seqnames = genes.sub$seqid,
      ranges = IRanges::IRanges(start = base::as.integer(genes.sub$start),
                                end = base::as.integer(genes.sub$end))
    ))
    gr.seqs <- base::as.character(GenomicRanges::seqnames(gr))
    gr.st <- IRanges::start(gr)
    gr.en <- IRanges::end(gr)
    for (sq in base::unique(gr.seqs)) {
      m <- gr.seqs == sq
      o <- base::order(gr.st[m])
      reg.by.seq[[sq]] <- base::list(
        starts = base::as.integer(gr.st[m][o]),
        ends = base::as.integer(gr.en[m][o])
      )
    }
  }
  reg.seq.names <- base::names(reg.by.seq)

  mapq.vals <- base::as.integer(mapq.unique)
  min.mapq <- if (unique.only) base::min(mapq.vals) else 0L
  what.fields <- base::c("rname", "pos", "qwidth",
                         if (base::isTRUE(use.cigar)) "cigar",
                         if (unique.only) "mapq")
  params <- Rsamtools::ScanBamParam(
    what = what.fields,
    mapqFilter = min.mapq
  )
  inc.del <- base::isTRUE(include.deletions)

  bam.filter <- S4Vectors::FilterRules(base::list(
    noisyr_keep = function(x) {
      n.rec <- base::nrow(x)
      if (n.rec == 0L || base::length(reg.by.seq) == 0L) {
        return(base::rep(FALSE, n.rec))
      }
      ok <- if (unique.only) !base::is.na(x$mapq) & (x$mapq %in% mapq.vals) else base::rep(TRUE, n.rec)
      if (!base::any(ok)) return(base::rep(FALSE, n.rec))
      keep <- base::logical(n.rec)
      rnames <- base::as.character(x$rname)
      # Only iterate over sequence IDs actually present in this batch
      present.seqs <- base::intersect(base::unique(rnames[ok & !base::is.na(rnames)]), reg.seq.names)
      if (base::length(present.seqs) == 0L) return(keep)
      cig.all <- if (base::isTRUE(use.cigar) && "cigar" %in% base::names(x)) base::as.character(x$cigar) else NULL
      for (sq in present.seqs) {
        idx <- base::which(ok & !base::is.na(rnames) & (rnames == sq))
        if (base::length(idx) == 0L) next
        reg <- reg.by.seq[[sq]]
        cig.sub <- if (!base::is.null(cig.all)) cig.all[idx] else NULL
        ov <- .cigar_overlaps_sorted(x$pos[idx], cig.sub, x$qwidth[idx],
                                     reg$starts, reg$ends, include.deletions = inc.del)
        keep[idx[ov]] <- TRUE
      }
      keep
    }
  ))

  # Atomic staging per BAM: write to unique temp file in destination dir, verify, then rename
  filter_one <- function(j) {
    base::message("  denoising BAM file ", j, " of ", base::length(bams))
    dest <- destination.files[j]
    dest.dir <- base::dirname(dest)
    if (!base::dir.exists(dest.dir)) base::dir.create(dest.dir, recursive = TRUE, showWarnings = FALSE)
    stage <- base::tempfile(pattern = ".noisyr_stage_", tmpdir = dest.dir, fileext = ".bam")
    stage.bai <- base::paste0(stage, ".bai")
    base::on.exit({
      if (base::file.exists(stage)) base::unlink(stage)
      if (base::file.exists(stage.bai)) base::unlink(stage.bai)
    }, add = TRUE)

    Rsamtools::filterBam(
      file = bams[j],
      destination = stage,
      indexDestination = make.index,
      param = params,
      filter = bam.filter
    )
    if (!base::file.exists(stage)) {
      base::stop("Staged BAM output was not created: ", stage)
    }
    if (base::file.exists(dest) && base::isTRUE(overwrite)) {
      base::unlink(dest)
      if (base::file.exists(base::paste0(dest, ".bai"))) base::unlink(base::paste0(dest, ".bai"))
    }
    ok.mv <- base::file.rename(stage, dest)
    if (!base::isTRUE(ok.mv)) {
      ok.cp <- base::file.copy(stage, dest, overwrite = TRUE)
      if (!base::isTRUE(ok.cp)) base::stop("Failed to move staged BAM to destination: ", dest)
      base::unlink(stage)
    }
    if (base::isTRUE(make.index) && base::file.exists(stage.bai)) {
      dest.bai <- base::paste0(dest, ".bai")
      ok.mv.i <- base::file.rename(stage.bai, dest.bai)
      if (!base::isTRUE(ok.mv.i)) {
        base::file.copy(stage.bai, dest.bai, overwrite = TRUE)
        base::unlink(stage.bai)
      }
    }
    dest
  }

  if (ncores > 1L && .Platform$OS.type == "unix" && base::length(bams) > 1L) {
    avail.cores <- parallel::detectCores()
    if (!base::is.na(avail.cores) && avail.cores >= 1L) {
      ncores <- base::min(base::as.integer(ncores), avail.cores, base::length(bams))
    }
    res <- parallel::mclapply(base::seq_len(base::length(bams)), filter_one, mc.cores = ncores)
    failed <- base::vapply(res, function(el) base::is.null(el) || base::inherits(el, "try-error"), base::logical(1))
    if (base::any(failed)) {
      bad <- res[[base::which(failed)[1L]]]
      msg <- if (base::is.null(bad)) "parallel worker terminated unexpectedly (returned NULL)" else base::as.character(bad)
      base::stop("BAM denoising failed: ", msg)
    }
  } else {
    for (j in base::seq_len(base::length(bams))) {
      filter_one(j)
    }
  }
  return(base::invisible(NULL))
}
