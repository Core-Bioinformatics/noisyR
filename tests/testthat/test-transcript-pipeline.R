test_that("batched profiles match calculate_expression_profile for each exon", {
  skip_if_not_installed("Rsamtools")
  bams <- rep(system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE), 2)
  genes <- data.frame(id = 1:4, gene_id = paste0("g", 1:4), seqid = c("seq1", "seq2", "seq1", "seq1"),
                      start = c(1, 100, 700, 700), end = c(300, 900, 1500, 1500))
  for(mapq in list(99, c(0, 99))){
    batch <- noisyr:::.expression_profiles_batch(genes, bams, mapq.unique = mapq)
    for(n in seq_len(nrow(genes))){
      single <- calculate_expression_profile(genes[n, ], bams, mapq.unique = mapq)
      expect_equal(batch$profiles[[n]], unname(single$profile))
      expect_equal(batch$expression[n, ], single$expression)
    }
  }
})

test_that("batch size and cores do not change the transcript similarity", {
  skip_if_not_installed("Rsamtools")
  bams <- rep(system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE), 3)
  genes <- data.frame(id = 1:6, gene_id = paste0("g", 1:6), seqid = rep(c("seq1", "seq2"), 3),
                      start = c(1, 1, 400, 400, 900, 900), end = c(350, 350, 800, 800, 1500, 1500))
  run <- function(...) suppressMessages(calculate_expression_similarity_transcript(
    bams, genes = genes, mapq.unique = 99, ...))
  reference <- run(genes.per.batch = 1)
  expect_identical(run(genes.per.batch = 4), reference)
  # Identical BAMs must retain off-diagonal correlation == 1 (diag-only NA, T7)
  expect_true(all(reference$expression.levels.similarity == 1))
  skip_on_os("windows")
  expect_identical(run(genes.per.batch = 2, ncores = 2), reference)
})

test_that("gene filtering matches gene-level matrices by name and never recycles positionally", {
  # Exon-level 1-to-1 matrix
  genes <- data.frame(gene_id = c("a", "a", "b", "c", "c"), seqid = "chr1", start = 1:5, end = 11:15)
  expression <- matrix(c(1, 50, 1, 1, 1,
                         1,  1, 2, 1, 60), ncol = 2)
  kept <- suppressMessages(filter_genes_transcript(genes, expression, c(10, 10), "gene"))
  expect_equal(kept$gene_id, c("a", "a", "c", "c"))
  kept <- suppressMessages(filter_genes_transcript(genes, expression, c(10, 10), "exon"))
  expect_equal(kept$start, c(2, 5))

  # Gene-level matrix (2 rows: A below threshold, B above) applied to 3-row exon table (A, A, B):
  # must keep ONLY B (old positional recycling kept A, A and dropped B!)
  genes3 <- data.frame(gene_id = c("A", "A", "B"), seqid = "chr1", start = c(1, 50, 200), end = c(30, 80, 250))
  gene_expr <- matrix(c(1, 100, 1, 100), nrow = 2, ncol = 2, dimnames = list(c("A", "B"), c("S1", "S2")))
  kept_g <- suppressMessages(filter_genes_transcript(genes3, gene_expr, c(50, 50), "gene"))
  expect_equal(kept_g$gene_id, "B")
  expect_error(suppressMessages(filter_genes_transcript(genes3, gene_expr, c(50, 50), "exon")),
               "exon-level expression matrix")
})

test_that("gtf parser handles exact keys, apostrophes, GFF3, missing attributes, and ##FASTA", {
  gtf <- tempfile(fileext = ".gff3")
  on.exit(unlink(gtf), add = TRUE)
  writeLines(c(
    "##gff-version 3",
    'chr1\tsrc\texon\t1\t100\t.\t+\t.\thavana_gene_id "WRONG"; gene_id "A"; desc "5\'-nucleotidase";',
    'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "A"; transcript_id "A.2";',
    'chr1\tsrc\tgene\t1\t500\t.\t+\t.\tgene_id "A";',
    'chr2\tsrc\texon\t50\t80\t.\t-\t.\ttranscript_id "B.1"; gene_id "B";',
    'chr2\tsrc\texon\t90\t95\t.\t-\t.\ttranscript_id "X.1";',
    'chr3\tsrc\texon\t10\t40\t.\t+\t.\tID=e1;gene_id=C_GFF3;Name=foo',
    "##FASTA",
    ">chr1",
    "ACGTACGTACGT"
  ), gtf)
  expect_warning(genes <- cast_gtf_to_genes(gtf), "lacked attribute")
  expect_equal(genes$gene_id, c("A", "B", "C_GFF3"))
  expect_equal(genes$start, c(1L, 50L, 10L))
  expect_equal(names(genes), c("gene_id", "seqid", "start", "end"))

  empty <- cast_gtf_to_genes(gtf, feature = "nonexistent_feature")
  expect_equal(nrow(empty), 0L)
  expect_equal(names(empty), c("gene_id", "seqid", "start", "end"))
})

test_that("CIGAR-aware coverage skips N introns and excludes upstream-only reads", {
  # Spliced read 50M100N50M starting at pos 1 covers [1..50] and [151..200], NOT [51..150]
  rc <- noisyr:::.coverage_from_cigar(
    pos = c(1L, 10L),
    cigar = c("50M100N50M", "10S20M"),
    qwidth = c(100L, 30L),
    region.start = 1L,
    len = 220L
  )
  expect_equal(rc$n_overlapping, 2L)
  expect_equal(rc$coverage[1:9], rep(1, 9))
  expect_equal(rc$coverage[10:29], rep(2, 20))   # 10S20M covers [10..29], NOT [10..39]
  expect_equal(rc$coverage[30:50], rep(1, 21))
  expect_equal(rc$coverage[51:150], rep(0, 100)) # 100N intron strictly 0
  expect_equal(rc$coverage[151:200], rep(1, 50))
  expect_equal(rc$coverage[201:220], rep(0, 20))

  # Exon inside intron [70..120] has 0 overlapping reads and 0 coverage
  rc_intron <- noisyr:::.coverage_from_cigar(
    pos = c(1L), cigar = c("50M100N50M"), qwidth = c(100L),
    region.start = 70L, len = 51L
  )
  expect_equal(rc_intron$n_overlapping, 0L)
  expect_true(all(rc_intron$coverage == 0))

  # Exact per-exon counts match across multiple exons in a reduced region
  cnts <- noisyr:::.cigar_exon_counts(
    pos = c(1L, 500L), cigar = c("50M100N50M", "40M"), qwidth = c(100L, 40L),
    ex.starts = c(10L, 70L, 160L), ex.ends = c(40L, 120L, 200L)
  )
  expect_identical(cnts, c(1L, 0L, 1L))
})

test_that("remove_noise_from_bams writes zero records on empty retention and never duplicates multi-exon reads", {
  skip_if_not_installed("Rsamtools")
  src_bam <- system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE)
  tmp_dir <- tempfile("noisyr_bam_test_")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  b1 <- file.path(tmp_dir, "s1.bam")
  b2 <- file.path(tmp_dir, "s2.bam")
  file.copy(src_bam, b1); file.copy(paste0(src_bam, ".bai"), paste0(b1, ".bai"))
  file.copy(src_bam, b2); file.copy(paste0(src_bam, ".bai"), paste0(b2, ".bai"))

  # 1. Exact MAPQ membership + parallel filtering
  genes <- data.frame(gene_id = c("g1", "g2"), seqid = c("seq1", "seq2"),
                      start = c(1L, 100L), end = c(500L, 900L))
  expr <- matrix(100, nrow = 2, ncol = 2)
  suppressMessages(remove_noise_from_bams(
    bams = c(b1, b2), genes = genes, expression = expr, noise.thresholds = c(10, 10),
    mapq.unique = c(0, 99),
    destination.files = file.path(tmp_dir, c("out1.bam", "out2.bam")),
    ncores = if (.Platform$OS.type == "unix") 2L else 1L
  ))
  mq1 <- Rsamtools::scanBam(file.path(tmp_dir, "out1.bam"), param = Rsamtools::ScanBamParam(what = "mapq"))[[1]]$mapq
  mq2 <- Rsamtools::scanBam(file.path(tmp_dir, "out2.bam"), param = Rsamtools::ScanBamParam(what = "mapq"))[[1]]$mapq
  expect_true(length(mq1) > 0L)
  expect_true(all(mq1 %in% c(0L, 99L)))
  expect_identical(mq1, mq2)

  # 2. CRITICAL: Empty retention (all features below threshold) must write 0 records (valid header-only BAM)
  out_empty <- file.path(tmp_dir, c("empty1.bam", "empty2.bam"))
  suppressMessages(remove_noise_from_bams(
    bams = c(b1, b2), genes = genes, expression = expr, noise.thresholds = c(1e9, 1e9),
    mapq.unique = c(0, 99), destination.files = out_empty
  ))
  expect_true(file.exists(out_empty[1]))
  expect_equal(Rsamtools::countBam(out_empty[1])$records, 0L)

  # 3. CRITICAL: Adjacent exons [100, 150] and [160, 200] must NEVER emit duplicate reads
  genes_adj <- data.frame(gene_id = c("e1", "e2"), seqid = c("seq1", "seq1"),
                          start = c(100L, 160L), end = c(150L, 200L))
  out_adj <- file.path(tmp_dir, c("adj1.bam", "adj2.bam"))
  suppressMessages(remove_noise_from_bams(
    bams = c(b1, b2), genes = genes_adj, expression = matrix(100, 2, 2),
    noise.thresholds = c(10, 10), unique.only = FALSE, destination.files = out_adj
  ))
  rec <- Rsamtools::scanBam(out_adj[1], param = Rsamtools::ScanBamParam(what = c("qname", "flag", "pos", "cigar")))[[1]]
  keys <- paste(rec$qname, rec$flag, rec$pos, rec$cigar, sep = "|")
  expect_equal(length(keys), length(unique(keys)))
  expect_gt(length(keys), 0L)

  # 4. Duplicate destination paths, input/output collisions, and overwrite protection (T1)
  expect_error(suppressMessages(remove_noise_from_bams(
    bams = c(b1, b2), genes = genes, expression = expr, noise.thresholds = c(10, 10),
    destination.files = c(out_adj[1], out_adj[1])
  )), "duplicate paths")
  expect_error(suppressMessages(remove_noise_from_bams(
    bams = c(b1, b2), genes = genes, expression = expr, noise.thresholds = c(10, 10),
    destination.files = c(b2, file.path(tmp_dir, "safe_out.bam"))
  )), "collides with input BAM")
  expect_error(suppressMessages(remove_noise_from_bams(
    bams = c(b1, b2), genes = genes, expression = expr, noise.thresholds = c(10, 10),
    destination.files = out_adj, overwrite = FALSE
  )), "already exist")
  expect_no_error(suppressMessages(remove_noise_from_bams(
    bams = c(b1, b2), genes = genes, expression = expr, noise.thresholds = c(10, 10),
    unique.only = FALSE, destination.files = out_adj, overwrite = TRUE
  )))
})

test_that("T16 reduced-region scanning matches calculate_expression_profile on overlapping and nested exons", {
  skip_if_not_installed("Rsamtools")
  bams <- rep(system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE), 2)
  genes <- data.frame(
    id = 1:7,
    gene_id = paste0("g", 1:7),
    seqid = c("seq1", "seq1", "seq1", "seq1", "seq1", "seq1", "seq2"),
    start = c(1L, 150L, 200L, 700L, 700L, 850L, 100L),
    end   = c(300L, 450L, 350L, 1500L, 1500L, 1200L, 600L)
  )
  batch <- noisyr:::.expression_profiles_batch(genes, bams, mapq.unique = c(0, 99), slack = 200)
  for (n in seq_len(nrow(genes))) {
    single <- calculate_expression_profile(genes[n, ], bams, mapq.unique = c(0, 99), slack = 200)
    expect_equal(batch$profiles[[n]], unname(single$profile), info = paste("exon", n))
    expect_equal(batch$expression[n, ], single$expression, info = paste("exon expr", n))
  }

  # noisyr_transcript(..., write.bams = FALSE) returns filtered features cleanly
  nt_res <- suppressMessages(noisyr_transcript(
    bams = bams, genes = genes, mapq.unique = c(0, 99), write.bams = FALSE
  ))
  expect_true(is.list(nt_res) && all(c("genes.filtered", "noise.thresholds", "expression.summary") %in% names(nt_res)))
})

test_that("Wave 4 transcript/CIGAR hardening: deletions policy, malformed CIGARs, MAPQ zero-read guard, T3 & T4", {
  # C3: D deletions excluded from sequenced-base coverage by default, included when include.deletions = TRUE
  rc_def <- noisyr:::.coverage_from_cigar(1L, "2M3D2M", 4L, 1L, 7L, include.deletions = FALSE)
  expect_equal(rc_def$coverage, c(1, 1, 0, 0, 0, 1, 1))
  rc_del <- noisyr:::.coverage_from_cigar(1L, "2M3D2M", 4L, 1L, 7L, include.deletions = TRUE)
  expect_equal(rc_del$coverage, c(1, 1, 1, 1, 1, 1, 1))
  expect_false(noisyr:::.cigar_overlaps_sorted(1L, "2M3D2M", 4L, 3L, 5L, include.deletions = FALSE))
  expect_true(noisyr:::.cigar_overlaps_sorted(1L, "2M3D2M", 4L, 3L, 5L, include.deletions = TRUE))

  # C2/C3: Malformed and overflowing CIGAR strings raise clean errors (no silent acceptance or UB)
  expect_error(noisyr:::.coverage_from_cigar(1L, "2M3Z2M", 4L, 1L, 7L), "Malformed CIGAR")
  expect_error(noisyr:::.coverage_from_cigar(1L, "2M3", 4L, 1L, 7L), "Malformed CIGAR")
  expect_error(noisyr:::.coverage_from_cigar(1L, "99999999999999999999M", 4L, 1L, 7L), "overflows")

  # T4: Named noise.thresholds align by sample name, NOT column position
  genes2 <- data.frame(gene_id = c("g1", "g2"), seqid = "chr1", start = c(1L, 50L), end = c(30L, 80L))
  expr_ba <- matrix(c(3, 0, 0, 0), nrow = 2, ncol = 2, dimnames = list(c("g1", "g2"), c("B", "A")))
  kept_ba <- suppressMessages(filter_genes_transcript(genes2, expr_ba, c(A = 10, B = 2), "gene"))
  expect_equal(kept_ba$gene_id, "g1")

  skip_if_not_installed("Rsamtools")
  bams <- rep(system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE), 2)
  genes_ex <- data.frame(id = 1:2, gene_id = c("gene1", "gene2"),
                         seqid = c("seq1", "seq2"), start = c(1L, 1L), end = c(1600L, 1600L))

  # T2: All-zero BAM under wrong MAPQ warns with observed MAPQ, returns NA thresholds, retains 0 features
  expect_warning(
    nt_zero <- suppressMessages(noisyr_transcript(
      bams = bams, genes = genes_ex, mapq.unique = 255, write.bams = FALSE
    )),
    "Zero reads passed MAPQ"
  )
  expect_true(all(is.na(nt_zero$noise.thresholds)))
  expect_equal(nrow(nt_zero$genes.filtered), 0L)
  expect_equal(nt_zero$status, "insufficient_evidence")

  # T3: Passing explicit expression.matrix with write.bams = FALSE works without duplicate-argument crash
  e_ext <- matrix(c(100, 200, 120, 220), nrow = 2, ncol = 2, dimnames = list(c("gene1", "gene2"), c("S1", "S2")))
  nt_ext <- suppressMessages(noisyr_transcript(
    bams = bams, genes = genes_ex, expression.matrix = e_ext, mapq.unique = 99, write.bams = FALSE
  ))
  expect_true(is.list(nt_ext) && nrow(nt_ext$genes.filtered) >= 1L)
})

test_that("Wave 5 BAM safety, transcript identity, GTF empty IDs, and strict CIGAR validation", {
  # C3: Early overlap hit must NOT bypass malformed trailing CIGAR; SAMv1 end-only clipping enforced
  expect_error(
    .Call(noisyr:::.C_noisyr_cigar_overlaps_sorted_c, 1L, "1M2Q", 1L, 1L, 10L, FALSE),
    "unsupported|malformed"
  )
  expect_error(
    .Call(noisyr:::.C_noisyr_cigar_overlaps_sorted_c, 1L, "1M2", 1L, 1L, 10L, FALSE),
    "malformed|trailing"
  )
  expect_error(
    .Call(noisyr:::.C_noisyr_cigar_overlaps_sorted_c, 1L, "1M0M", 1L, 1L, 10L, FALSE),
    "zero|positive|malformed"
  )
  expect_error(
    .Call(noisyr:::.C_noisyr_cigar_overlaps_sorted_c, 1L, "1M2H1M", 1L, 1L, 10L, FALSE),
    "Malformed|clip|SAMv1"
  )
  expect_error(
    .Call(noisyr:::.C_noisyr_cigar_overlaps_sorted_c, 1L, "5S10H20M", 1L, 1L, 50L, FALSE),
    "Malformed|clip|SAMv1"
  )
  # Valid SAMv1 end clipping 5H3S10M4S2H passes cleanly
  ov_ok <- .Call(noisyr:::.C_noisyr_cigar_overlaps_sorted_c, 1L, "5H3S10M4S2H", 10L, 5L, 15L, FALSE)
  expect_identical(ov_ok, TRUE)

  # T5: Empty gene_id attribute is cleanly dropped (never produces blank gene_id row)
  tf_gtf <- tempfile(fileext = ".gtf")
  on.exit(unlink(tf_gtf), add = TRUE)
  writeLines(c(
    'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "";',
    'chr1\tsrc\texon\t200\t300\t.\t+\t.\tgene_id "G1";'
  ), tf_gtf)
  expect_warning(
    gt <- suppressMessages(cast_gtf_to_genes(tf_gtf)),
    "lacked attribute"
  )
  expect_identical(gt$gene_id, "G1")

  skip_if_not_installed("Rsamtools")
  ex <- system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE)
  td <- tempfile("noisyr_bam_w5_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  a_bam <- file.path(td, "a.bam")
  b_bam <- file.path(td, "b.bam")
  file.copy(ex, a_bam); file.copy(paste0(ex, ".bai"), paste0(a_bam, ".bai"))
  file.copy(ex, b_bam); file.copy(paste0(ex, ".bai"), paste0(b_bam, ".bai"))
  md5_before <- unname(tools::md5sum(c(a_bam, b_bam)))

  genes_t <- data.frame(gene_id = c("g1", "g2"), seqid = c("seq1", "seq2"),
                        start = c(1L, 100L), end = c(500L, 900L))
  expr_t <- matrix(c(127, 223, 127, 223), 2, dimnames = list(genes_t$gene_id, c(a_bam, b_bam)))

  # T1 CRITICAL: Unresolved non-existent parent alias `missing/../a.bam` MUST NOT overwrite input a.bam!
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(a_bam, b_bam), genes_t, expr_t, 1,
      destination.files = c(file.path(td, "missing", "..", "a.bam"), file.path(td, "d.bam")),
      mapq.unique = 99
    )),
    "collide|overwrite|input"
  )
  expect_identical(unname(tools::md5sum(c(a_bam, b_bam))), md5_before)
  expect_false(dir.exists(file.path(td, "missing")))

  # T1: Existing orphan .bai protected when overwrite = FALSE
  c_bam <- file.path(td, "c.bam")
  c_bai <- paste0(c_bam, ".bai")
  writeLines("sentinel_bai", c_bai)
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(a_bam, b_bam), genes_t, expr_t, 1,
      destination.files = c(c_bam, file.path(td, "d2.bam")),
      mapq.unique = 99, overwrite = FALSE
    )),
    "already exist|overwrite"
  )
  expect_identical(readLines(c_bai), "sentinel_bai")

  # T4: Misordered colnames(expression.matrix) vs bams rejected BEFORE write.bams = FALSE
  expr_swapped <- expr_t[, c(2, 1)]
  colnames(expr_swapped) <- c("b.bam", "a.bam")
  expect_error(
    suppressMessages(noisyr_transcript(
      bams = c(a_bam, b_bam), genes = genes_t, expression.matrix = expr_swapped,
      mapq.unique = 99, write.bams = FALSE
    )),
    "Order or identity of|Order of"
  )
})

test_that("Wave 6 BAM symlink sidecars, overlapping outputs, directory destinations, partial names, and whitespace GTF IDs", {
  # T5: Whitespace-only gene_id (including URL-encoded %20) dropped cleanly
  tf_ws <- tempfile(fileext = ".gff3")
  on.exit(unlink(tf_ws), add = TRUE)
  writeLines(c(
    'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "   ";',
    'chr1\tsrc\texon\t101\t150\t.\t+\t.\tgene_id=%20%20;',
    'chr1\tsrc\texon\t200\t300\t.\t+\t.\tgene_id "G_VALID";'
  ), tf_ws)
  expect_warning(gt_ws <- suppressMessages(cast_gtf_to_genes(tf_ws)), "lacked attribute")
  expect_identical(gt_ws$gene_id, "G_VALID")

  skip_if_not_installed("Rsamtools")
  ex <- system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE)
  td <- tempfile("noisyr_bam_w6_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  a_bam <- file.path(td, "a.bam")
  b_bam <- file.path(td, "b.bam")
  file.copy(ex, a_bam)
  file.copy(ex, b_bam)
  file.copy(paste0(ex, ".bai"), paste0(b_bam, ".bai"))

  genes_t <- data.frame(gene_id = c("g1", "g2"), seqid = c("seq1", "seq2"),
                        start = c(1L, 100L), end = c(500L, 900L))
  expr_t <- matrix(c(127, 223, 127, 223), 2, dimnames = list(genes_t$gene_id, c(a_bam, b_bam)))

  # T1 CRITICAL: Symlinked input sidecar a.bam.bai -> out1.bam.bai must survive overwrite = TRUE!
  if (.Platform$OS.type == "unix") {
    out1 <- file.path(td, "out1.bam")
    out2 <- file.path(td, "out2.bam")
    out1_bai <- paste0(out1, ".bai")
    file.copy(paste0(ex, ".bai"), out1_bai)
    md5_bai <- unname(tools::md5sum(out1_bai))
    file.symlink(out1_bai, paste0(a_bam, ".bai"))
    expect_error(
      suppressMessages(remove_noise_from_bams(
        c(a_bam, b_bam), genes_t, expr_t, 1,
        destination.files = c(out1, out2), mapq.unique = 99, overwrite = TRUE
      )),
      "collide|input BAM"
    )
    expect_identical(unname(tools::md5sum(out1_bai)), md5_bai)
    unlink(paste0(a_bam, ".bai"))
    file.copy(paste0(ex, ".bai"), paste0(a_bam, ".bai"))
  } else {
    file.copy(paste0(ex, ".bai"), paste0(a_bam, ".bai"))
  }

  # T1 CRITICAL: Overlapping output BAM & sidecar c("u.bam", "u.bam.bai") rejected
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(a_bam, b_bam), genes_t, expr_t, 1,
      destination.files = file.path(td, c("u.bam", "u.bam.bai")),
      mapq.unique = 99, overwrite = TRUE
    )),
    "overlap|sidecar"
  )

  # T1: Existing directory as destination rejected cleanly
  dir_dest <- file.path(td, "dest_dir.bam")
  dir.create(dir_dest)
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(a_bam, b_bam), genes_t, expr_t, 1,
      destination.files = c(dir_dest, file.path(td, "ok2.bam")),
      mapq.unique = 99, overwrite = TRUE
    )),
    "director"
  )

  # T4: Partial sample-name mismatch (c("b.bam", "typo.bam")) rejected in both functions
  expr_partial <- expr_t
  colnames(expr_partial) <- c("b.bam", "typo.bam")
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(a_bam, b_bam), genes_t, expr_partial, 1,
      destination.files = file.path(td, c("p1.bam", "p2.bam")),
      mapq.unique = 99
    )),
    "match|Order of"
  )
  expect_error(
    suppressMessages(noisyr_transcript(
      bams = c(a_bam, b_bam), genes = genes_t, expression.matrix = expr_partial,
      mapq.unique = 99, write.bams = FALSE
    )),
    "match|Order of"
  )
})

test_that("Wave 7A BAM nested paths, stale alternate .bai cleanup, mixed BAM colnames, and GTF Unicode whitespace", {
  skip_if_not_installed("Rsamtools")
  ex <- system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE)
  td <- tempfile("noisyr_w7_bam_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE, force = TRUE), add = TRUE)

  bam_a <- file.path(td, "sub_a", "a.bam")
  bam_b <- file.path(td, "sub_b", "b.bam")
  dir.create(dirname(bam_a), recursive = TRUE)
  dir.create(dirname(bam_b), recursive = TRUE)
  file.copy(ex, bam_a); file.copy(paste0(ex, ".bai"), paste0(bam_a, ".bai"))
  file.copy(ex, bam_b); file.copy(paste0(ex, ".bai"), paste0(bam_b, ".bai"))

  genes_t <- data.frame(gene_id = c("g1", "g2"), seqid = c("seq1", "seq2"),
                        start = c(1L, 100L), end = c(500L, 900L))
  expr_m <- matrix(c(127, 223, 127, 223), 2, dimnames = list(genes_t$gene_id, c(bam_a, basename(bam_b))))

  # T1: Nested ancestor/descendant output BAM & sidecar paths rejected cleanly
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(bam_a, bam_b), genes_t, expr_m, noise.thresholds = c(0, 0),
      destination.files = c(file.path(td, "out.bam", "child.bam"), file.path(td, "out.bam")),
      mapq.unique = 99, overwrite = TRUE
    )),
    "nested"
  )
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(bam_a, bam_b), genes_t, expr_m, noise.thresholds = c(0, 0),
      destination.files = c(file.path(td, "out2.bam.bai", "child.bam"), file.path(td, "out2.bam")),
      mapq.unique = 99, overwrite = TRUE
    )),
    "nested"
  )

  # T4: Mixed bare/qualified BAM colnames accepted; stale alternate .bai cleaned up under overwrite = TRUE
  out_mix1 <- file.path(td, "mix1.bam")
  out_mix2 <- file.path(td, "mix2.bam")
  writeLines("stale", sub("\\.bam$", ".bai", out_mix1))
  res_mix <- suppressMessages(remove_noise_from_bams(
    c(bam_a, bam_b), genes_t, expr_m, noise.thresholds = c(0, 0),
    destination.files = c(out_mix1, out_mix2), mapq.unique = 99,
    make.index = TRUE, overwrite = TRUE
  ))
  expect_true(all(file.exists(c(out_mix1, paste0(out_mix1, ".bai")))))
  expect_false(file.exists(sub("\\.bam$", ".bai", out_mix1)))

  expr_unrel <- expr_m
  colnames(expr_unrel) <- c("other1.bam", "other2.bam")
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(bam_a, bam_b), genes_t, expr_unrel, noise.thresholds = c(0, 0),
      destination.files = c(file.path(td, "u1.bam"), file.path(td, "u2.bam")),
      mapq.unique = 99, overwrite = TRUE
    )),
    "match|Order of"
  )

  # T5: Unicode whitespace (%C2%A0 NBSP, %0B VT) stripped cleanly in cast_gtf_to_genes
  gff_path <- file.path(td, "u_ws.gff3")
  writeLines(c(
    "##gff-version 3",
    "chr1\tsrc\tgene\t1\t500\t.\t+\t.\tID=%C2%A0%0Bgood%C2%A0;Name=G1",
    "chr1\tsrc\tgene\t600\t900\t.\t+\t.\tID=%C2%A0%0B;Name=G2"
  ), gff_path)
  gtbl <- suppressMessages(suppressWarnings(cast_gtf_to_genes(gff_path, feature = "gene", att_of_interest = "ID")))
  expect_identical(gtbl$gene_id, "good")

  # Wave 8 T1: Alternate <dst_stem>.bai directory and !overwrite protection + on.exit rollback
  alt_dir_bam1 <- file.path(td, "altdir1.bam")
  alt_dir_bam2 <- file.path(td, "altdir2.bam")
  alt_bai_dir <- sub("\\.bam$", ".bai", alt_dir_bam1)
  dir.create(alt_bai_dir)
  writeLines("keep_me", file.path(alt_bai_dir, "keep.txt"))
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(bam_a, bam_b), genes_t, expr_m, noise.thresholds = c(0, 0),
      destination.files = c(alt_dir_bam1, alt_dir_bam2),
      mapq.unique = 99, make.index = TRUE, overwrite = TRUE
    )),
    "director"
  )
  expect_true(dir.exists(alt_bai_dir))
  expect_true(file.exists(file.path(alt_bai_dir, "keep.txt")))
  expect_false(file.exists(alt_dir_bam1))

  alt_file_bam1 <- file.path(td, "altfile1.bam")
  alt_file_bam2 <- file.path(td, "altfile2.bam")
  alt_bai_file <- sub("\\.bam$", ".bai", alt_file_bam1)
  writeLines("sentinel_alt_bai", alt_bai_file)
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(bam_a, bam_b), genes_t, expr_m, noise.thresholds = c(0, 0),
      destination.files = c(alt_file_bam1, alt_file_bam2),
      mapq.unique = 99, make.index = TRUE, overwrite = FALSE
    )),
    "already exist|overwrite"
  )
  expect_identical(readLines(alt_bai_file), "sentinel_alt_bai")
  expect_false(file.exists(alt_file_bam1))
})

test_that("Wave 9 BAM two-phase atomic transaction preserves existing outputs on staging failure and dangling symlinks", {
  skip_if_not_installed("Rsamtools")
  ex <- system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE)
  td <- tempfile("noisyr_bam_w9_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  bam_ok <- file.path(td, "ok.bam")
  bam_bad <- file.path(td, "bad.bam")
  file.copy(ex, bam_ok)
  file.copy(paste0(ex, ".bai"), paste0(bam_ok, ".bai"))
  writeLines("NOT_A_VALID_BAM", bam_bad)

  genes_t <- data.frame(gene_id = c("g1", "g2"), seqid = c("seq1", "seq2"),
                        start = c(1L, 100L), end = c(500L, 900L))
  expr_m <- matrix(c(127, 223, 127, 223), 2, dimnames = list(genes_t$gene_id, c(bam_ok, bam_bad)))

  # 1. Existing destination BAM + .bam.bai + alt .bai MUST survive staging failure under overwrite = TRUE
  out1 <- file.path(td, "keep1.bam")
  out2 <- file.path(td, "keep2.bam")
  writeLines("SENTINEL_OUT1_BAM", out1)
  writeLines("SENTINEL_OUT1_BAI", paste0(out1, ".bai"))
  writeLines("SENTINEL_OUT1_ALT", sub("\\.bam$", ".bai", out1))
  writeLines("SENTINEL_OUT2_BAM", out2)
  writeLines("SENTINEL_OUT2_BAI", paste0(out2, ".bai"))
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(bam_ok, bam_bad), genes_t, expr_m, noise.thresholds = c(0, 0),
      destination.files = c(out1, out2), mapq.unique = 99,
      make.index = TRUE, overwrite = TRUE
    ))
  )
  expect_identical(readLines(out1), "SENTINEL_OUT1_BAM")
  expect_identical(readLines(paste0(out1, ".bai")), "SENTINEL_OUT1_BAI")
  expect_identical(readLines(sub("\\.bam$", ".bai", out1)), "SENTINEL_OUT1_ALT")
  expect_identical(readLines(out2), "SENTINEL_OUT2_BAM")
  expect_identical(readLines(paste0(out2, ".bai")), "SENTINEL_OUT2_BAI")

  # 2. Dangling destination symlink blocked under overwrite = FALSE
  bam_ok2 <- file.path(td, "ok2.bam")
  file.copy(ex, bam_ok2)
  file.copy(paste0(ex, ".bai"), paste0(bam_ok2, ".bai"))
  expr_ok <- matrix(c(127, 223, 127, 223), 2, dimnames = list(genes_t$gene_id, c(bam_ok, bam_ok2)))
  dl_bam <- file.path(td, "dangling.bam")
  ok_sym <- tryCatch(file.symlink(file.path(td, "nonexistent_target.bam"), dl_bam), error = function(e) FALSE)
  if (isTRUE(ok_sym)) {
    expect_error(
      suppressMessages(remove_noise_from_bams(
        c(bam_ok, bam_ok2), genes_t, expr_ok, noise.thresholds = c(0, 0),
        destination.files = c(dl_bam, file.path(td, "dl2.bam")),
        mapq.unique = 99, overwrite = FALSE
      )),
      "already exist|overwrite"
    )
    expect_true(nzchar(Sys.readlink(dl_bam)))
  }

  # 3. Input BAM with <stem>.bai (instead of .bam.bai) works with make.index = FALSE
  stem_bam <- file.path(td, "stem_in.bam")
  file.copy(ex, stem_bam)
  file.copy(paste0(ex, ".bai"), sub("\\.bam$", ".bai", stem_bam))
  expr_st <- matrix(c(127, 223, 127, 223), 2, dimnames = list(genes_t$gene_id, c(bam_ok, stem_bam)))
  out_st1 <- file.path(td, "st_out1.bam")
  out_st2 <- file.path(td, "st_out2.bam")
  res_st <- suppressMessages(remove_noise_from_bams(
    c(bam_ok, stem_bam), genes_t, expr_st, noise.thresholds = c(0, 0),
    destination.files = c(out_st1, out_st2), mapq.unique = 99,
    make.index = FALSE, overwrite = TRUE
  ))
  expect_true(all(file.exists(c(out_st1, out_st2))))

  # 4. Cross-slot primary/alternative index collision (test.bam + test.bam.bam) rejected before touching disk
  expect_error(
    suppressMessages(remove_noise_from_bams(
      c(bam_ok, bam_ok2), genes_t, expr_ok, noise.thresholds = c(0, 0),
      destination.files = c(file.path(td, "col.bam"), file.path(td, "col.bam.bam")),
      mapq.unique = 99, make.index = TRUE, overwrite = TRUE
    )),
    "colliding"
  )
})
