#' Calculate the expression similarity matrices using BAM alignment files
#' @description Generates an average correlation coefficient for every exon across BAM files
#' by comparing SAMv1 CIGAR-aware base coverage profiles across samples. Overlapping exons
#' are merged via \code{GenomicRanges::reduce()} so each locus is scanned once per BAM.
#' Emits a diagnostic warning with observed MAPQ values when \code{unique.only = TRUE}
#' retains zero reads across all queried exons.
#' @param bams,path.bams either a path to the directory where the BAM files are
#' or a vector of paths to each individual file; if a path is specified,
#' it extracts all files that end in \code{.bam}; looks in the working directory by default
#' @param genes a tibble of the exons extracted from the GTF/GFF file
#' (output of \code{\link{cast_gtf_to_genes}})
#' @param path.gtf path to the GTF/GFF annotation file (only used if \code{genes} is \code{NULL})
#' @param expression.matrix optional expression matrix used to filter \code{genes} and
#' for subsampling when \code{subsample.genes = TRUE}; if \code{NULL}, raw read counts per exon
#' are extracted from the BAM files
#' @param subsample.genes logical, whether to subsample low abundance genes to decrease
#' computational time (requires \code{expression.matrix})
#' @param make.index whether a BAM index should be generated if missing
#' @param unique.only whether only uniquely mapped reads should contribute; default \code{TRUE}
#' @param mapq.unique mapping quality values corresponding to uniquely mapped reads;
#' default 255 (255 for STAR, 60 for HISAT2, 42 for Bowtie2, 50 for TopHat)
#' @param slack upstream query slack in bp; default 200
#' @param similarity.measure correlation metric to use; default \code{"correlation_pearson"}
#' @param save.image.every.1000 logical; whether to save a workspace image upon completion; default \code{FALSE}
#' @param ncores number of cores for parallel computation; default 1
#' @param genes.per.batch number of exons processed per BAM batch query; default 500
#' @param use.cigar logical; if \code{TRUE} (default), use SAMv1 CIGAR strings for exact
#' spliced coverage and exon-overlap read counts
#' @param seed optional integer seed when \code{subsample.genes = TRUE}
#' @param include.deletions logical; if \code{FALSE} (default, matching \code{samtools depth}),
#' \code{D} deletions advance reference coordinates without contributing sequenced-base coverage
#' @param ... arguments passed on to other methods
#' @return A list with \code{expression.matrix}, \code{expression.levels}, and
#' \code{expression.levels.similarity}.
#' @seealso \code{\link{calculate_expression_similarity_counts}}
#' @export
#' @examples
#' bams <- rep(system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE), 2)
#' genes <- data.frame("id" = 1:2,
#'                     "gene_id" = c("gene1", "gene2"),
#'                     "seqid" = c("seq1", "seq2"),
#'                     "start" = 1,
#'                     "end" = 1600)
#' expression.summary <- calculate_expression_similarity_transcript(
#'   bams = bams,
#'   genes = genes,
#'   mapq.unique = 99
#' )
calculate_expression_similarity_transcript <- function(
  bams = NULL,
  path.bams = ".",
  genes = NULL,
  path.gtf = list.files(".", pattern = "\\.g[tf]f$"),
  expression.matrix = NULL,
  subsample.genes = FALSE,
  make.index = FALSE,
  unique.only = TRUE,
  mapq.unique = 255,
  slack = 200,
  similarity.measure = "correlation_pearson",
  save.image.every.1000 = FALSE,
  ncores = 1,
  genes.per.batch = 500,
  use.cigar = TRUE,
  seed = NULL,
  include.deletions = FALSE,
  ...
) {
  if (base::is.null(bams)) {
    bams <- base::list.files(path.bams, pattern = "\\.bam$", full.names = TRUE)
  }
  if (base::length(bams) < 2L) base::stop("Please provide at least 2 BAM files")
  for (j in base::seq_len(base::length(bams))) {
    bams[j] <- .ensure_bam_index(bams[j], make.index = make.index)
  }
  if (base::is.null(genes)) {
    base::message("Creating gene table from gtf file...")
    genes <- noisyr::cast_gtf_to_genes(path.gtf, ...)
  }
  if (base::nrow(genes) < 2L) base::stop("Please provide at least 2 genes")
  if (!base::is.null(expression.matrix)) {
    if (base::ncol(expression.matrix) != base::length(bams)) {
      base::stop(
        "ncol(expression.matrix) (", base::ncol(expression.matrix),
        ") must match length(bams) (", base::length(bams), ")"
      )
    }
    genes.subset <- genes[genes$gene_id %in% base::rownames(expression.matrix), , drop = FALSE]
    if (subsample.genes) {
      if (!base::is.null(seed)) {
        has.seed <- base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (has.seed) old.seed <- base::get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        base::on.exit({
          if (has.seed) base::assign(".Random.seed", old.seed, envir = .GlobalEnv)
          else if (base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
            base::rm(".Random.seed", envir = .GlobalEnv)
          }
        }, add = TRUE)
        base::set.seed(seed)
      }
      rSum <- base::rowSums(expression.matrix, na.rm = TRUE)
      densSumMin <- noisyr::calculate_first_minimum_density(rSum)
      high.ids <- base::names(rSum)[rSum >= densSumMin]
      low.ids <- base::names(rSum)[rSum < densSumMin]
      n.take <- base::min(base::length(low.ids), base::length(high.ids))
      sampled.low <- if (n.take > 0L) base::sample(low.ids, size = n.take) else base::character(0)
      subsampled.gene.ids <- base::c(high.ids, sampled.low)
      genes.subset <- genes.subset[genes.subset$gene_id %in% subsampled.gene.ids, , drop = FALSE]
    }
  } else {
    genes.subset <- genes
  }

  ngenes <- base::nrow(genes.subset)
  if (ngenes == 0L) base::stop("No exons remain after filtering genes against expression.matrix")

  use.corr.dist <- base::strsplit(similarity.measure, "_")[[1L]][1L]
  if (use.corr.dist != "correlation") {
    base::stop(base::paste(
      "Distance measures are currently not supported for transcript approach.",
      "Please use a correlation measure instead."
    ))
  }
  base.method <- base::sub(base::paste0(use.corr.dist, "_"), "", similarity.measure)

  batches <- base::split(base::seq_len(ngenes), base::ceiling(base::seq_len(ngenes) / genes.per.batch))
  process_batch <- function(rows) {
    .expression_similarity_batch(
      genes.subset[rows, , drop = FALSE],
      bams = bams, unique.only = unique.only,
      mapq.unique = mapq.unique, slack = slack,
      base.method = base.method, use.cigar = use.cigar,
      include.deletions = include.deletions
    )
  }

  base::message("Calculating expression similarity for ", ngenes, " genes...")
  start_time <- base::Sys.time()
  if (ncores > 1L) {
    avail <- parallel::detectCores()
    if (!base::is.na(avail) && avail >= 1L) ncores <- base::min(base::as.integer(ncores), avail)
    base::message("    ncores=", ncores)
    if (.Platform$OS.type == "unix") {
      by.batch <- parallel::mclapply(batches, process_batch, mc.cores = ncores)
    } else {
      cl <- parallel::makePSOCKcluster(ncores)
      base::on.exit(parallel::stopCluster(cl), add = TRUE)
      by.batch <- parallel::parLapply(cl, batches, process_batch)
    }
  } else {
    base::message("    ncores=1, running sequentially...")
    if (ngenes > 5000L) {
      base::message("    consider increasing ncores for more than a few thousand exons")
    }
    by.batch <- base::vector("list", base::length(batches))
    for (b in base::seq_along(batches)) {
      by.batch[[b]] <- process_batch(batches[[b]])
      n <- base::max(batches[[b]])
      time_elapsed <- base::Sys.time() - start_time
      base::message("Done ", n, " genes out of ", ngenes, "; time elapsed: ",
                    base::round(time_elapsed, 2), " ", base::units(time_elapsed))
    }
  }
  failed <- base::vapply(by.batch, function(el) base::is.null(el) || base::inherits(el, "try-error"), base::logical(1))
  if (base::any(failed)) {
    bad <- by.batch[[base::which(failed)[1L]]]
    msg <- if (base::is.null(bad)) "parallel worker terminated unexpectedly (returned NULL)" else base::as.character(bad)
    base::stop("Similarity calculation failed: ", msg)
  }

  expression.levels <- base::do.call(base::rbind, base::lapply(by.batch, `[[`, "expression"))
  base::rownames(expression.levels) <- genes.subset$gene_id
  expression.levels.similarity <- base::do.call(base::rbind, base::lapply(by.batch, `[[`, "similarity"))

  # T2: Diagnose zero-read MAPQ mismatch cleanly via bounded chunk scan (never loads whole BAM)
  if (base::all(expression.levels == 0, na.rm = TRUE) && base::isTRUE(unique.only)) {
    obs.mq <- base::tryCatch({
      bf <- Rsamtools::BamFile(bams[1L], base::paste0(bams[1L], ".bai"), yieldSize = 50000L)
      base::open(bf)
      base::on.exit(base::close(bf), add = TRUE)
      mq <- Rsamtools::scanBam(bf, param = Rsamtools::ScanBamParam(what = "mapq"))[[1L]]$mapq
      mq <- mq[!base::is.na(mq)]
      if (base::length(mq) > 0L) utils::head(base::sort(base::unique(mq), decreasing = TRUE), 8L) else base::integer(0)
    }, error = function(e) base::integer(0))
    mq.msg <- if (base::length(obs.mq) > 0L) {
      base::paste0(" Observed MAPQ values in BAM 1 include: ", base::paste(obs.mq, collapse = ", "), ".")
    } else ""
    base::warning(
      "Zero reads passed MAPQ filter mapq.unique = c(", base::paste(mapq.unique, collapse = ", "),
      ") across all queried exons.", mq.msg,
      " Verify aligner MAPQ coding or set unique.only = FALSE."
    )
  }

  if (save.image.every.1000) {
    base::save.image()
  }
  time_elapsed <- base::Sys.time() - start_time
  base::message("Finished! Time elapsed: ", base::round(time_elapsed, 2),
                " ", base::units(time_elapsed))

  if (base::is.null(expression.matrix)) {
    expression.matrix <- expression.levels
  }

  expression.levels <- base::unname(expression.levels)
  expression.levels.sorted <- expression.levels
  expression.levels.similarity.sorted <- expression.levels.similarity
  for (j in base::seq_len(base::ncol(expression.levels))) {
    ordering <- base::order(expression.levels[, j])
    expression.levels.sorted[, j] <- expression.levels[ordering, j]
    expression.levels.similarity.sorted[, j] <- expression.levels.similarity[ordering, j]
  }

  base::list(
    "expression.matrix" = expression.matrix,
    "expression.levels" = expression.levels.sorted,
    "expression.levels.similarity" = expression.levels.similarity.sorted
  )
}

.expression_similarity_batch <- function(genes, bams, unique.only, mapq.unique, slack, base.method,
                                         use.cigar = TRUE, include.deletions = FALSE) {
  profiles <- .expression_profiles_batch(
    genes, bams, unique.only = unique.only,
    mapq.unique = mapq.unique, slack = slack, use.cigar = use.cigar,
    include.deletions = include.deletions
  )
  similarity <- base::t(base::vapply(profiles$profiles, function(profile) {
    cors <- base::suppressWarnings(stats::cor(profile, method = base.method))
    base::diag(cors) <- NA
    avCors <- base::colMeans(cors, na.rm = TRUE)
    avCors[base::is.nan(avCors)] <- NA
    avCors
  }, base::numeric(base::length(bams))))
  base::list(expression = profiles$expression, similarity = similarity)
}

.expression_profiles_batch <- function(genes, bams, unique.only = TRUE, mapq.unique = c(50, 255),
                                       slack = 200, use.cigar = TRUE, include.deletions = FALSE) {
  n.exons <- base::nrow(genes)
  n.bams <- base::length(bams)
  ex.starts <- base::as.integer(genes$start)
  ex.ends <- base::as.integer(genes$end)
  lengths <- base::as.integer(ex.ends - ex.starts + 1L)
  q.starts <- base::pmax(1L, base::as.integer(ex.starts - base::as.integer(slack)))
  q.ends <- ex.ends

  gr.exons <- GenomicRanges::GRanges(
    seqnames = genes$seqid,
    ranges = IRanges::IRanges(start = q.starts, end = q.ends)
  )
  gr.red <- GenomicRanges::reduce(gr.exons)
  n.red <- base::length(gr.red)
  exon.to.red <- GenomicRanges::findOverlaps(gr.exons, gr.red, type = "within", select = "first")
  red.groups <- base::split(base::seq_len(n.exons), base::factor(exon.to.red, levels = base::seq_len(n.red)))

  red.order <- base::order(base::as.integer(GenomicRanges::seqnames(gr.red)), base::seq_len(n.red))
  coord <- function(x) base::format(x, scientific = FALSE, trim = TRUE)
  red.seq <- base::as.character(GenomicRanges::seqnames(gr.red))
  red.st <- IRanges::start(gr.red)
  red.en <- IRanges::end(gr.red)
  expected.names <- base::paste0(red.seq, ":", coord(red.st), "-", coord(red.en))[red.order]

  what.fields <- if (base::isTRUE(use.cigar)) c("pos", "cigar", "qwidth", "mapq") else c("pos", "qwidth", "mapq")
  params <- Rsamtools::ScanBamParam(which = gr.red, what = what.fields)
  profiles <- base::lapply(lengths, function(len) base::matrix(0, nrow = len, ncol = n.bams))
  expression <- base::matrix(0, nrow = n.exons, ncol = n.bams)

  for (j in base::seq_len(n.bams)) {
    bamFile <- Rsamtools::BamFile(bams[j], base::paste0(bams[j], ".bai"))
    aln <- Rsamtools::scanBam(bamFile, param = params)
    if (!base::identical(base::names(aln), expected.names)) {
      base::stop("Unexpected order of the reads returned by Rsamtools::scanBam")
    }
    for (k in base::seq_along(aln)) {
      r <- red.order[k]
      reads <- aln[[k]]
      pos <- reads$pos
      qw <- reads$qwidth
      cig <- if (base::isTRUE(use.cigar)) base::as.character(reads$cigar) else NULL
      if (unique.only) {
        keep <- !base::is.na(reads$mapq) & (reads$mapq %in% mapq.unique)
        pos <- pos[keep]
        qw <- qw[keep]
        if (!base::is.null(cig)) cig <- cig[keep]
      }
      exons.in.r <- red.groups[[r]]
      if (base::length(exons.in.r) == 1L) {
        n <- exons.in.r[1L]
        rc <- .coverage_from_cigar(pos, cig, qw, ex.starts[n], lengths[n],
                                   include.deletions = include.deletions)
        expression[n, j] <- base::as.numeric(rc$n_overlapping)
        profiles[[n]][, j] <- rc$coverage
      } else {
        r.ex.start <- base::min(ex.starts[exons.in.r])
        r.ex.end <- base::max(ex.ends[exons.in.r])
        r.ex.len <- base::as.integer(r.ex.end - r.ex.start + 1L)
        if (r.ex.len <= 10000000L) {
          reg.cov <- .coverage_from_cigar(pos, cig, qw, r.ex.start, r.ex.len,
                                          include.deletions = include.deletions)$coverage
          ex.cnts <- .cigar_exon_counts(pos, cig, qw, ex.starts[exons.in.r], ex.ends[exons.in.r],
                                        include.deletions = include.deletions)
          for (idx.e in base::seq_along(exons.in.r)) {
            n <- exons.in.r[idx.e]
            expression[n, j] <- base::as.numeric(ex.cnts[idx.e])
            off <- base::as.integer(ex.starts[n] - r.ex.start)
            profiles[[n]][, j] <- reg.cov[(off + 1L):(off + lengths[n])]
          }
        } else {
          for (n in exons.in.r) {
            rc <- .coverage_from_cigar(pos, cig, qw, ex.starts[n], lengths[n],
                                       include.deletions = include.deletions)
            expression[n, j] <- base::as.numeric(rc$n_overlapping)
            profiles[[n]][, j] <- rc$coverage
          }
        }
      }
    }
  }
  base::list(profiles = profiles, expression = expression)
}
