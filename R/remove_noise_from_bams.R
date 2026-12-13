# Strict canonical path resolver that eliminates lexical `.` and `..` segments
# EVEN when intermediate parent directories do not yet exist (fixes T1 alias bypass:
# e.g., `missing/../a.bam` resolves to `<cwd>/a.bam` BEFORE `dir.create("missing")`).
.resolve_canonical_path <- function(paths) {
  cwd <- base::normalizePath(base::getwd(), winslash = "/", mustWork = TRUE)
  resolve_one <- function(p) {
    p <- base::path.expand(p)
    p <- base::gsub("\\\\", "/", p)
    is.abs <- base::grepl("^(/|[A-Za-z]:/)", p)
    full <- if (is.abs) p else base::paste0(cwd, "/", p)
    # Walk segment-by-segment: resolve every existing prefix with normalizePath (honouring
    # real POSIX symlinks!), and lexically collapse `.` and `..` across non-existent tails.
    prefix <- if (base::grepl("^[A-Za-z]:/", full)) base::substr(full, 1L, 2L) else ""
    rest <- if (base::nzchar(prefix)) base::substr(full, 4L, base::nchar(full)) else full
    segs <- base::strsplit(rest, "/", fixed = TRUE)[[1L]]
    cur <- if (base::nzchar(prefix)) base::paste0(prefix, "/") else "/"
    pending <- base::character(0)
    for (sg in segs) {
      if (!base::nzchar(sg) || sg == ".") next
      if (sg == "..") {
        if (base::length(pending) > 0L) {
          pending <- pending[-base::length(pending)]
        } else {
          cur <- base::dirname(cur)
          if (base::dir.exists(cur)) cur <- base::normalizePath(cur, winslash = "/", mustWork = TRUE)
        }
      } else if (base::length(pending) == 0L) {
        cand <- if (cur == "/" || base::grepl("^[A-Za-z]:/$", cur)) base::paste0(cur, sg) else base::file.path(cur, sg)
        if (base::dir.exists(cand) || base::file.exists(cand)) {
          cur <- base::normalizePath(cand, winslash = "/", mustWork = TRUE)
        } else {
          pending <- sg
        }
      } else {
        pending <- base::c(pending, sg)
      }
    }
    if (base::length(pending) == 0L) return(cur)
    if (cur == "/" || base::grepl("^[A-Za-z]:/$", cur)) {
      return(base::paste0(cur, base::paste(pending, collapse = "/")))
    }
    base::do.call(base::file.path, base::c(base::list(cur), base::as.list(pending)))
  }
  base::vapply(paths, resolve_one, base::character(1), USE.NAMES = FALSE)
}

# Return all canonical BAM + sidecar index paths (.bam.bai and .bai) for a vector of BAM paths,
# resolving BOTH lexical paths and any existing symlink targets independently (fixes T1!).
.bam_and_sidecar_paths <- function(paths) {
  c.paths <- .resolve_canonical_path(paths)
  all.bams <- base::unique(base::c(paths, c.paths))
  bai1 <- base::paste0(all.bams, ".bai")
  bai2 <- base::sub("\\.bam$", ".bai", all.bams, ignore.case = TRUE)
  cands <- base::unique(base::c(all.bams, bai1, bai2))
  resolved <- .resolve_canonical_path(cands)
  base::unique(base::c(cands, resolved))
}

# Validate BAM vs expression.matrix colnames strictly: accepts exact path, basename, or stem alignment
# (including mixed bare + directory-qualified paths), rejects reordered/partial/unrelated BAM names (fixes T4)
.validate_bam_expr_names <- function(bams, expr.cn, context = "BAM filtering") {
  if (base::is.null(expr.cn)) return(base::invisible(TRUE))
  bam.base <- base::basename(bams)
  bam.stem <- base::sub("\\.bam$", "", bam.base, ignore.case = TRUE)
  if (base::length(expr.cn) == base::length(bams) &&
      base::all((expr.cn == bams) | (expr.cn == bam.base) | (expr.cn == bam.stem))) {
    return(base::invisible(TRUE))
  }
  has.bam.ext <- base::any(base::grepl("\\.bam$", expr.cn, ignore.case = TRUE))
  if (has.bam.ext ||
      base::any(expr.cn %in% bams) ||
      base::any(expr.cn %in% bam.base) ||
      base::any(expr.cn %in% bam.stem)) {
    base::stop(
      "Order or identity of bams does not match colnames(expression.matrix); align inputs before ",
      context
    )
  }
  base::invisible(TRUE)
}

# Helper: safely sort & index a BAM without clobbering existing .sorted.bam files
.ensure_bam_index <- function(bam.path, make.index = FALSE) {
  bam.index <- base::paste0(bam.path, ".bai")
  alt.index <- base::sub("\\.bam$", ".bai", bam.path, ignore.case = TRUE)
  if (base::file.exists(bam.index) ||
      (!base::identical(alt.index, bam.path) && base::file.exists(alt.index))) {
    return(bam.path)
  }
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
  if (base::file.exists(sorted.bam) || base::file.exists(base::paste0(sorted.bam, ".bai"))) {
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

  # Strict canonical path resolution & complete conflict-graph validation BEFORE touching disk (fixes T1!)
  in.protected <- .bam_and_sidecar_paths(bams)
  out.canon <- .resolve_canonical_path(destination.files)
  out.bai.raw <- base::paste0(destination.files, ".bai")
  out.bai.canon <- base::paste0(out.canon, ".bai")
  out.alt.bai.raw <- base::sub("\\.bam$", ".bai", destination.files, ignore.case = TRUE)
  out.alt.bai.raw <- out.alt.bai.raw[out.alt.bai.raw != destination.files]
  out.alt.bai.canon <- base::sub("\\.bam$", ".bai", out.canon, ignore.case = TRUE)
  out.alt.bai.canon <- out.alt.bai.canon[out.alt.bai.canon != out.canon]
  out.bai.resolved <- .resolve_canonical_path(base::unique(base::c(out.bai.raw, out.bai.canon, out.alt.bai.raw, out.alt.bai.canon)))
  if (base::any(base::dir.exists(destination.files)) || base::any(base::dir.exists(out.canon))) {
    bad.d <- destination.files[base::dir.exists(destination.files) | base::dir.exists(out.canon)]
    base::stop("destination.files cannot be existing directories: ", base::paste(bad.d, collapse = ", "))
  }
  out.all.bai.check <- base::unique(base::c(out.bai.canon, out.alt.bai.canon))
  if (base::any(base::dir.exists(out.all.bai.check)) || base::any(base::dir.exists(out.bai.resolved))) {
    bad.bd <- base::unique(base::c(
      out.all.bai.check[base::dir.exists(out.all.bai.check)],
      out.bai.resolved[base::dir.exists(out.bai.resolved)]
    ))
    base::stop("destination BAM index sidecar path(s) are existing directories: ", base::paste(bad.bd, collapse = ", "))
  }
  if (base::anyDuplicated(out.canon)) {
    base::stop("destination.files contains duplicate paths; supply unique output filenames for each BAM")
  }
  if (base::anyDuplicated(out.bai.canon)) {
    base::stop("destination.files produce duplicate BAM index sidecar paths")
  }
  if (base::anyDuplicated(base::c(out.bai.canon, out.alt.bai.canon))) {
    base::stop("destination.files produce colliding primary and alternative BAM index sidecar paths")
  }
  self.overlap <- base::intersect(out.canon, base::unique(base::c(out.bai.canon, out.bai.resolved)))
  if (base::length(self.overlap) > 0L) {
    base::stop(
      "destination.files collide with another output's BAM index sidecar path(s): ",
      base::paste(self.overlap, collapse = ", ")
    )
  }
  out.all <- base::unique(base::c(out.canon, out.bai.canon, out.alt.bai.canon, out.bai.resolved))
  # Reject ancestor-descendant path nesting across all output BAMs and index sidecars (e.g. out.bam/child.bam vs out.bam)
  if (base::length(out.all) >= 2L) {
    for (p.a in out.all) {
      pref <- base::paste0(base::sub("/+$", "", p.a), "/")
      nested <- out.all[base::startsWith(out.all, pref)]
      if (base::length(nested) > 0L) {
        base::stop(
          "destination.files contain nested ancestor/descendant output or sidecar paths ('",
          p.a, "' vs '", nested[1L], "'); supply disjoint non-nested paths"
        )
      }
    }
  }
  colliding <- base::intersect(out.all, in.protected)
  if (base::length(colliding) > 0L) {
    base::stop(
      "destination.files (or index sidecar) collides with input BAM/index path(s) (refusing to overwrite input data): ",
      base::paste(colliding, collapse = ", ")
    )
  }
  path_occupied <- function(paths) {
    rl <- base::Sys.readlink(paths)
    is.lnk <- !base::is.na(rl) & base::nzchar(rl)
    base::file.exists(paths) | base::dir.exists(paths) | is.lnk
  }
  if (!base::isTRUE(overwrite)) {
    existing <- out.canon[path_occupied(out.canon) | path_occupied(destination.files)]
    if (base::length(existing) > 0L) {
      base::stop(
        "destination.files already exist (set overwrite = TRUE to replace): ",
        base::paste(base::unique(existing), collapse = ", ")
      )
    }
    existing.bai <- out.all.bai.check[path_occupied(out.all.bai.check)]
    if (base::length(existing.bai) > 0L) {
      base::stop(
        "destination BAM index sidecar(s) already exist (set overwrite = TRUE to replace): ",
        base::paste(existing.bai, collapse = ", ")
      )
    }
  }

  # Validate BAM vs expression sample names strictly (fixes mixed bare/qualified paths & unrelated .bam names; T4)
  expr.cn <- base::colnames(expression.matrix)
  .validate_bam_expr_names(bams, expr.cn, context = "BAM filtering")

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

  # Re-check against any newly generated sorted BAMs + sidecars
  in.protected <- base::unique(base::c(in.protected, .bam_and_sidecar_paths(bams)))
  colliding.post <- base::intersect(out.all, in.protected)
  if (base::length(colliding.post) > 0L) {
    base::stop("destination.files collides with sorted input BAM/index path(s): ", base::paste(colliding.post, collapse = ", "))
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

  # Two-phase atomic transaction across ALL BAMs (fixes P0.1 / T1 completely!):
  #   Phase 1: Stage every filtered BAM (+ index) into unique temp files without touching ANY existing output.
  #   Phase 2: Back up and publish all staged BAMs under explicit per-path ownership tracking; any error
  #            unlinks ONLY files published by this transaction and verifies restoration of every backup.
  publish_file <- function(src, dst) {
    if (base::isTRUE(base::file.rename(src, dst))) return(TRUE)
    sib <- base::tempfile(pattern = ".noisyr_pub_", tmpdir = base::dirname(dst))
    on.exit(if (base::file.exists(sib)) base::unlink(sib), add = TRUE)
    if (!base::isTRUE(base::file.copy(src, sib, overwrite = TRUE))) return(FALSE)
    if (!base::isTRUE(base::file.rename(sib, dst))) return(FALSE)
    base::unlink(src)
    TRUE
  }

  n.bams <- base::length(bams)
  # Pre-create staging directories & deterministic temp paths BEFORE parallel dispatch
  # so on.exit() always cleans every worker's staged BAM/index even if a sibling worker fails.
  stage.dirs <- base::character(n.bams)
  stage.paths <- base::character(n.bams)
  for (j in base::seq_len(n.bams)) {
    d.raw <- base::dirname(out.canon[j])
    if (!base::dir.exists(d.raw)) base::dir.create(d.raw, recursive = TRUE, showWarnings = FALSE)
    stage.dirs[j] <- base::normalizePath(d.raw, winslash = "/", mustWork = TRUE)
    stage.paths[j] <- base::tempfile(pattern = ".noisyr_stage_", tmpdir = stage.dirs[j], fileext = ".bam")
  }
  stage.records <- base::vector("list", n.bams)
  stage.cleanup <- function() {
    for (sp in stage.paths) {
      if (base::nzchar(sp)) {
        if (base::file.exists(sp)) base::unlink(sp)
        sb <- base::paste0(sp, ".bai")
        if (base::file.exists(sb)) base::unlink(sb)
      }
    }
    for (rec in stage.records) {
      if (base::is.list(rec)) {
        if (!base::is.null(rec$stage) && base::file.exists(rec$stage)) base::unlink(rec$stage)
        if (!base::is.null(rec$stage.bai) && base::file.exists(rec$stage.bai)) base::unlink(rec$stage.bai)
      }
    }
  }
  base::on.exit(stage.cleanup(), add = TRUE)

  stage_one <- function(j) {
    base::message("  denoising BAM file ", j, " of ", n.bams)
    dest.raw <- out.canon[j]
    real.dir <- stage.dirs[j]
    dest <- base::file.path(real.dir, base::basename(dest.raw))
    dest.bai <- base::paste0(dest, ".bai")
    dest.alt.bai <- base::sub("\\.bam$", ".bai", dest, ignore.case = TRUE)
    has.alt.bai.path <- !base::identical(dest.alt.bai, dest) && !base::identical(dest.alt.bai, dest.bai)
    if (base::dir.exists(dest) || base::dir.exists(dest.bai) || (has.alt.bai.path && base::dir.exists(dest.alt.bai))) {
      base::stop("Resolved destination BAM or index sidecar path is an existing directory: ", dest)
    }
    if (dest %in% in.protected || dest.bai %in% in.protected || (has.alt.bai.path && dest.alt.bai %in% in.protected)) {
      base::stop("Resolved destination path collides with protected input BAM/index: ", dest)
    }
    if (!base::isTRUE(overwrite)) {
      if (path_occupied(dest)) {
        base::stop("Destination BAM already exists (overwrite = FALSE): ", dest)
      }
      if (path_occupied(dest.bai)) {
        base::stop("Destination BAM index already exists (overwrite = FALSE): ", dest.bai)
      }
      if (has.alt.bai.path && path_occupied(dest.alt.bai)) {
        base::stop("Destination alternative BAM index already exists (overwrite = FALSE): ", dest.alt.bai)
      }
    }

    stage <- stage.paths[j]
    stage.bai <- base::paste0(stage, ".bai")
    stage.ok <- FALSE
    base::on.exit({
      if (!base::isTRUE(stage.ok)) {
        if (base::file.exists(stage)) base::unlink(stage)
        if (base::file.exists(stage.bai)) base::unlink(stage.bai)
      }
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
    if (base::isTRUE(make.index) && !base::file.exists(stage.bai)) {
      base::stop("Staged BAM index was not created: ", stage.bai)
    }
    stage.ok <- TRUE
    base::list(
      real.dir = real.dir,
      dest = dest,
      dest.bai = dest.bai,
      dest.alt.bai = dest.alt.bai,
      has.alt.bai.path = has.alt.bai.path,
      stage = stage,
      stage.bai = stage.bai
    )
  }

  if (ncores > 1L && .Platform$OS.type == "unix" && n.bams > 1L) {
    avail.cores <- parallel::detectCores()
    if (!base::is.na(avail.cores) && avail.cores >= 1L) {
      ncores <- base::min(base::as.integer(ncores), avail.cores, n.bams)
    }
    res <- parallel::mclapply(base::seq_len(n.bams), stage_one, mc.cores = ncores)
    failed <- base::vapply(res, function(el) base::is.null(el) || base::inherits(el, "try-error"), base::logical(1))
    for (j in base::seq_len(n.bams)) {
      if (!failed[j] && base::is.list(res[[j]])) stage.records[[j]] <- res[[j]]
    }
    if (base::any(failed)) {
      bad <- res[[base::which(failed)[1L]]]
      msg <- if (base::is.null(bad)) "parallel worker terminated unexpectedly (returned NULL)" else base::as.character(bad)
      base::stop("BAM denoising failed during staging: ", msg)
    }
  } else {
    for (j in base::seq_len(n.bams)) {
      stage.records[[j]] <- stage_one(j)
    }
  }

  # Phase 2: All-or-nothing publication across all staged BAMs with strict per-path ownership
  bak.bam <- base::rep(NA_character_, n.bams)
  bak.bai <- base::rep(NA_character_, n.bams)
  bak.alt <- base::rep(NA_character_, n.bams)
  pub.bam <- base::rep(FALSE, n.bams)
  pub.bai <- base::rep(FALSE, n.bams)
  committed <- FALSE

  restore_one <- function(bak.path, dst.path, was.published) {
    base::tryCatch({
      if (base::isTRUE(was.published) && path_occupied(dst.path) && !base::dir.exists(dst.path)) {
        base::unlink(dst.path)
      }
      if (!base::is.na(bak.path) && path_occupied(bak.path)) {
        ok.r <- base::isTRUE(base::file.rename(bak.path, dst.path))
        if (!ok.r) {
          base::warning("Rollback failed to restore prior file '", dst.path, "' from backup '", bak.path, "'")
        }
      }
    }, error = function(e) {
      base::warning("Rollback exception restoring '", dst.path, "': ", base::conditionMessage(e))
    })
  }

  rollback_all <- function() {
    for (j in base::rev(base::seq_len(n.bams))) {
      rec <- stage.records[[j]]
      if (!base::is.list(rec)) next
      restore_one(bak.bai[j], rec$dest.bai, pub.bai[j])
      restore_one(bak.bam[j], rec$dest, pub.bam[j])
      if (base::isTRUE(rec$has.alt.bai.path)) {
        restore_one(bak.alt[j], rec$dest.alt.bai, FALSE)
      }
    }
  }

  base::on.exit({
    if (!base::isTRUE(committed)) {
      base::try(rollback_all(), silent = TRUE)
    }
    stage.cleanup()
  }, add = TRUE)

  # Pre-publication gate across ALL resolved destinations before first backup rename
  for (j in base::seq_len(n.bams)) {
    rec <- stage.records[[j]]
    dest.final <- .resolve_canonical_path(rec$dest)
    dest.final.bai <- base::paste0(dest.final, ".bai")
    dest.final.alt <- base::sub("\\.bam$", ".bai", dest.final, ignore.case = TRUE)
    if (base::dir.exists(rec$dest) || base::dir.exists(rec$dest.bai) ||
        (rec$has.alt.bai.path && base::dir.exists(rec$dest.alt.bai))) {
      base::stop("Pre-publication check blocked existing directory at destination/sidecar: ", rec$dest)
    }
    if (dest.final %in% in.protected || dest.final.bai %in% in.protected ||
        (!base::identical(dest.final.alt, dest.final) && dest.final.alt %in% in.protected)) {
      base::stop("Pre-publication check blocked collision with input BAM/index: ", dest.final)
    }
    if (!base::isTRUE(overwrite)) {
      if (path_occupied(rec$dest) || path_occupied(rec$dest.bai) ||
          (rec$has.alt.bai.path && path_occupied(rec$dest.alt.bai))) {
        base::stop("Pre-publication check refused to overwrite existing output: ", rec$dest)
      }
    }
  }

  for (j in base::seq_len(n.bams)) {
    rec <- stage.records[[j]]
    if (base::isTRUE(overwrite)) {
      if (path_occupied(rec$dest)) {
        bk <- base::tempfile(pattern = ".noisyr_bak_", tmpdir = rec$real.dir, fileext = ".bam")
        if (!base::isTRUE(base::file.rename(rec$dest, bk))) {
          base::stop("Failed to back up existing destination BAM before replacement: ", rec$dest)
        }
        bak.bam[j] <- bk
      }
      if (path_occupied(rec$dest.bai)) {
        bk <- base::tempfile(pattern = ".noisyr_bak_", tmpdir = rec$real.dir, fileext = ".bai")
        if (!base::isTRUE(base::file.rename(rec$dest.bai, bk))) {
          base::stop("Failed to back up existing destination BAM index before replacement: ", rec$dest.bai)
        }
        bak.bai[j] <- bk
      }
      if (rec$has.alt.bai.path && path_occupied(rec$dest.alt.bai) &&
          !(rec$dest.alt.bai %in% in.protected)) {
        bk <- base::tempfile(pattern = ".noisyr_bak_", tmpdir = rec$real.dir, fileext = ".alt.bai")
        if (!base::isTRUE(base::file.rename(rec$dest.alt.bai, bk))) {
          base::stop("Failed to back up existing alternative BAM index before replacement: ", rec$dest.alt.bai)
        }
        bak.alt[j] <- bk
      }
    }

    if (!publish_file(rec$stage, rec$dest)) {
      base::stop("Failed to publish staged BAM to destination: ", rec$dest)
    }
    pub.bam[j] <- TRUE
    if (base::isTRUE(make.index)) {
      if (!publish_file(rec$stage.bai, rec$dest.bai)) {
        base::stop("Failed to publish staged BAM index to destination: ", rec$dest.bai)
      }
      pub.bai[j] <- TRUE
    }
  }

  committed <- TRUE
  for (j in base::seq_len(n.bams)) {
    if (!base::is.na(bak.bam[j]) && path_occupied(bak.bam[j])) base::unlink(bak.bam[j])
    if (!base::is.na(bak.bai[j]) && path_occupied(bak.bai[j])) base::unlink(bak.bai[j])
    if (!base::is.na(bak.alt[j]) && path_occupied(bak.alt[j])) base::unlink(bak.alt[j])
  }
  return(base::invisible(NULL))
}
