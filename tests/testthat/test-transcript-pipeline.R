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

test_that("gene filtering keeps genes with any exon above the threshold", {
  genes <- data.frame(gene_id = c("a", "a", "b", "c", "c"), seqid = "chr1", start = 1:5, end = 11:15)
  expression <- matrix(c(1, 50, 1, 1, 1,
                         1,  1, 2, 1, 60), ncol = 2)
  kept <- suppressMessages(filter_genes_transcript(genes, expression, c(10, 10), "gene"))
  expect_equal(kept$gene_id, c("a", "a", "c", "c"))
  kept <- suppressMessages(filter_genes_transcript(genes, expression, c(10, 10), "exon"))
  expect_equal(kept$start, c(2, 5))
})

test_that("gtf attributes handle exact keys, trailing semicolons, GFF3, and empty features", {
  gtf <- tempfile(fileext = ".gtf")
  on.exit(unlink(gtf), add = TRUE)
  writeLines(c("#!header",
               'chr1\tsrc\texon\t1\t100\t.\t+\t.\thavana_gene_id "WRONG"; gene_id "A"; transcript_id "A.1";',
               'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "A"; transcript_id "A.2";',
               'chr1\tsrc\tgene\t1\t500\t.\t+\t.\tgene_id "A";',
               'chr2\tsrc\texon\t50\t80\t.\t-\t.\ttranscript_id "B.1"; gene_id "B";',
               'chr2\tsrc\texon\t90\t95\t.\t-\t.\ttranscript_id "X.1";',
               'chr3\tsrc\texon\t10\t40\t.\t+\t.\tID=e1;gene_id=C_GFF3;Name=foo'), gtf)
  genes <- cast_gtf_to_genes(gtf)
  expect_equal(genes$gene_id, c("A", "B", NA, "C_GFF3"))
  expect_equal(genes$start, c(1L, 50L, 90L, 10L))
  expect_equal(names(genes), c("gene_id", "seqid", "start", "end"))

  empty <- cast_gtf_to_genes(gtf, feature = "nonexistent_feature")
  expect_equal(nrow(empty), 0L)
  expect_equal(names(empty), c("gene_id", "seqid", "start", "end"))
})

test_that("remove_noise_from_bams enforces exact mapq membership and supports parallel filtering", {
  skip_if_not_installed("Rsamtools")
  src_bam <- system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE)
  tmp_dir <- tempfile("noisyr_bam_test_")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  b1 <- file.path(tmp_dir, "s1.bam")
  b2 <- file.path(tmp_dir, "s2.bam")
  file.copy(src_bam, b1)
  file.copy(paste0(src_bam, ".bai"), paste0(b1, ".bai"))
  file.copy(src_bam, b2)
  file.copy(paste0(src_bam, ".bai"), paste0(b2, ".bai"))

  genes <- data.frame(gene_id = c("g1", "g2"), seqid = c("seq1", "seq2"),
                      start = c(1L, 100L), end = c(500L, 900L))
  expr <- matrix(100, nrow = 2, ncol = 2)
  # ex1.bam has reads with MAPQ 0, intermediate values, and 99; exact %in% c(0, 99)
  # must exclude intermediate MAPQs that legacy mapqFilter = 0 would have kept.
  suppressMessages(remove_noise_from_bams(
    bams = c(b1, b2), genes = genes, expression = expr, noise.thresholds = c(10, 10),
    mapq.unique = c(0, 99),
    destination.files = file.path(tmp_dir, c("out1.bam", "out2.bam")),
    ncores = if (.Platform$OS.type == "unix") 2L else 1L
  ))
  out1 <- file.path(tmp_dir, "out1.bam")
  out2 <- file.path(tmp_dir, "out2.bam")
  expect_true(file.exists(out1) && file.exists(out2))
  mq1 <- Rsamtools::scanBam(out1, param = Rsamtools::ScanBamParam(what = "mapq"))[[1]]$mapq
  mq2 <- Rsamtools::scanBam(out2, param = Rsamtools::ScanBamParam(what = "mapq"))[[1]]$mapq
  expect_true(length(mq1) > 0L)
  expect_true(all(mq1 %in% c(0L, 99L)))
  expect_identical(mq1, mq2)
})

test_that("T16 reduced-region scanning matches calculate_expression_profile on overlapping and nested exons", {
  skip_if_not_installed("Rsamtools")
  bams <- rep(system.file("extdata", "ex1.bam", package = "Rsamtools", mustWork = TRUE), 2)
  # Heavily overlapping, nested, and duplicate exons on seq1 plus isolated exon on seq2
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
})
