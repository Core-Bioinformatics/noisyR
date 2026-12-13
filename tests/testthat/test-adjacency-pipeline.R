simulate_grn_replicates <- function(g = 60L, n.true = 80L, n.rep = 4L,
                                    symmetric = FALSE, seed = 42L) {
  set.seed(seed)
  genes <- sprintf("G%03d", seq_len(g))
  cand <- if (symmetric) which(upper.tri(matrix(0, g, g))) else which(row(matrix(0, g, g)) != col(matrix(0, g, g)))
  true.idx <- sample(cand, n.true)
  base.sig <- stats::rlnorm(n.true, meanlog = 2.4, sdlog = 0.25)

  make_one <- function(scale_noise = 1) {
    m <- matrix(stats::rlnorm(g * g, meanlog = 0, sdlog = 0.5) * scale_noise,
                g, g, dimnames = list(genes, genes))
    if (symmetric) {
      m <- (m + t(m)) / 2
      m[true.idx] <- m[true.idx] + base.sig * stats::rlnorm(n.true, 0, 0.25)
      m[lower.tri(m)] <- t(m)[lower.tri(m)]
    } else {
      m[true.idx] <- m[true.idx] + base.sig * stats::rlnorm(n.true, 0, 0.25)
    }
    diag(m) <- 0
    m
  }

  list(
    reps = lapply(seq_len(n.rep), function(i) make_one()),
    full = make_one(scale_noise = 0.5),
    true.idx = true.idx,
    genes = genes
  )
}

test_that("split_cells_for_grn creates disjoint, balanced, reproducible folds", {
  folds <- split_cells_for_grn(103, n.rep = 5, seed = 7)
  expect_length(folds, 5L)
  expect_identical(sort(unlist(folds)), seq_len(103))
  expect_true(max(lengths(folds)) - min(lengths(folds)) <= 1L)
  expect_identical(folds, split_cells_for_grn(103, n.rep = 5, seed = 7))

  # Stratified splitting balances every stratum across folds
  strata <- rep(c("A", "B", "C"), times = c(30, 20, 15))
  sfolds <- split_cells_for_grn(length(strata), n.rep = 5, strata = strata, seed = 9)
  expect_identical(sort(unlist(sfolds)), seq_along(strata))
  for (lbl in c("A", "B", "C")) {
    counts <- vapply(sfolds, function(idx) sum(strata[idx] == lbl), integer(1))
    expect_true(max(counts) - min(counts) <= 1L)
  }

  # Matrix input supports rows and cols
  mat <- matrix(0, nrow = 25, ncol = 12)
  expect_identical(sort(unlist(split_cells_for_grn(mat, n.rep = 5, by = "rows", seed = 1))), 1:25)
  expect_identical(sort(unlist(split_cells_for_grn(mat, n.rep = 4, by = "cols", seed = 1))), 1:12)
})

test_that("calculate_edge_concordance C kernel matches pure-R reference (raw and null-adjusted) and parallel run", {
  set.seed(12)
  X <- matrix(stats::rexp(400 * 4, rate = 0.2), nrow = 400, ncol = 4)
  w <- 25L
  step <- 2L
  delta <- 1.0
  L <- log2(X + 1)
  starts <- seq(1L, nrow(L) - w + 1L, step)

  for (adj_flag in c(FALSE, TRUE)) {
    summ <- calculate_edge_concordance(X, n.elements.per.window = w,
                                       n.step.fraction = step / w, delta = delta,
                                       null.adjust = adj_flag)
    ref_lvl <- matrix(0, length(starts), ncol(L))
    ref_sim <- matrix(0, length(starts), ncol(L))
    for (j in seq_len(ncol(L))) {
      o <- order(L[, j])
      thr <- L[o, j] - delta
      hit <- rowMeans(L[o, -j, drop = FALSE] >= thr)
      if (adj_flag) {
        p0 <- ifelse(thr <= 0, 1, pmin(1, 2^(-thr)))
        hit <- hit - p0
      }
      cs <- c(0, cumsum(hit))
      cx <- c(0, cumsum(X[o, j]))
      ref_lvl[, j] <- (cx[starts + w] - cx[starts]) / w
      ref_sim[, j] <- (cs[starts + w] - cs[starts]) / w
    }
    expect_equal(summ$expression.levels, ref_lvl, tolerance = 1e-13)
    expect_equal(summ$expression.levels.similarity, ref_sim, tolerance = 1e-13)
  }

  # On pure independent tail-score noise, null.adjust = TRUE eliminates the weak-tail blow-up
  set.seed(21)
  n_noise <- 2000L
  X_noise <- replicate(4L, {
    r <- sample.int(n_noise)
    n_noise / r - 1
  })
  s_raw <- calculate_edge_concordance(X_noise, n.elements.per.window = 100L, delta = 1, null.adjust = FALSE)
  s_adj <- calculate_edge_concordance(X_noise, n.elements.per.window = 100L, delta = 1, null.adjust = TRUE)
  expect_gt(max(s_raw$expression.levels.similarity[1:5, ]), 0.90)
  expect_lt(max(abs(s_adj$expression.levels.similarity)), 0.12)

  skip_on_os("windows")
  summ_par <- calculate_edge_concordance(X, n.elements.per.window = w,
                                         n.step.fraction = step / w, delta = delta,
                                         null.adjust = TRUE, n.cores = 2L)
  summ_ser <- calculate_edge_concordance(X, n.elements.per.window = w,
                                         n.step.fraction = step / w, delta = delta,
                                         null.adjust = TRUE, n.cores = 1L)
  expect_identical(summ_ser, summ_par)
})

test_that("noisyr_adjacency recovers planted directed edges and supports full.adj", {
  sim <- simulate_grn_replicates(g = 60L, n.true = 80L, n.rep = 4L, symmetric = FALSE, seed = 42L)
  res <- suppressMessages(noisyr_adjacency(sim$reps, symmetric = FALSE, full.adj = sim$full))
  expect_s3_class(res, "noisyr_adjacency_result")
  expect_true(res$n.edges > 0L)
  tp <- length(intersect(res$selected, sim$true.idx))
  prec <- tp / length(res$selected)
  rec <- tp / length(sim$true.idx)
  f1 <- 2 * prec * rec / (prec + rec)
  expect_gt(f1, 0.80)

  # Unified noisyr() entrypoint routes cleanly to noisyr_adjacency()
  res_via_wrapper <- suppressMessages(noisyr(
    approach.for.similarity.calculation = "adjacency",
    adj.list = sim$reps, symmetric = FALSE, full.adj = sim$full
  ))
  expect_equal(res_via_wrapper$n.edges, res$n.edges)
  expect_identical(res_via_wrapper$selected, res$selected)
})

test_that("dense, sparse Matrix, and edge-list inputs yield identical results", {
  skip_if_not_installed("Matrix")
  sim <- simulate_grn_replicates(g = 35L, n.true = 40L, n.rep = 3L, symmetric = FALSE, seed = 101L)
  # Zero out bottom 60% of each replicate to create realistic sparsity
  reps_dense <- lapply(sim$reps, function(m) {
    q <- stats::quantile(m[m > 0], 0.6)
    m[m < q] <- 0
    m
  })
  reps_sparse <- lapply(reps_dense, function(m) Matrix::Matrix(m, sparse = TRUE))
  reps_el <- lapply(reps_dense, function(m) {
    nz <- which(m > 0, arr.ind = TRUE)
    data.frame(
      from = rownames(m)[nz[, 1]],
      to = colnames(m)[nz[, 2]],
      weight = m[nz],
      stringsAsFactors = FALSE
    )
  })

  r_dense <- suppressMessages(noisyr_adjacency(reps_dense, symmetric = FALSE, top.m = 200L))
  r_sparse <- suppressMessages(noisyr_adjacency(reps_sparse, symmetric = FALSE, top.m = 200L))
  r_el <- suppressMessages(noisyr_adjacency(reps_el, symmetric = FALSE, top.m = 200L,
                                            n.total = 35L * 34L))

  expect_equal(r_sparse$n.ge, r_dense$n.ge)
  expect_equal(r_el$n.ge, r_dense$n.ge)
  expect_equal(r_sparse$n.edges, r_dense$n.edges)
  expect_equal(r_el$n.edges, r_dense$n.edges)
  expect_setequal(
    paste(r_sparse$selected.edges$from, r_sparse$selected.edges$to),
    paste(r_dense$selected.edges$from, r_dense$selected.edges$to)
  )
  expect_setequal(
    paste(r_el$selected.edges$from, r_el$selected.edges$to),
    paste(r_dense$selected.edges$from, r_dense$selected.edges$to)
  )

  # Undirected symmetricMatrix (lower-triangle dsCMatrix) must also match dense symmetric
  sim_u <- simulate_grn_replicates(g = 30L, n.true = 35L, n.rep = 3L, symmetric = TRUE, seed = 202L)
  reps_sym_dense <- lapply(sim_u$reps, function(m) {
    q <- stats::quantile(m[upper.tri(m)], 0.5)
    m[m < q] <- 0
    m
  })
  reps_sym_dsC <- lapply(reps_sym_dense, function(m) Matrix::forceSymmetric(Matrix::Matrix(m, sparse = TRUE), uplo = "L"))
  ru_dense <- suppressMessages(noisyr_adjacency(reps_sym_dense, symmetric = TRUE, top.m = 120L))
  ru_dsC <- suppressMessages(noisyr_adjacency(reps_sym_dsC, symmetric = TRUE, top.m = 120L))
  expect_equal(ru_dsC$n.ge, ru_dense$n.ge)
  expect_equal(ru_dsC$n.edges, ru_dense$n.edges)
})

test_that("noisyr_adjacency warns on suspiciously high replicate overlap only when warranted", {
  sim <- simulate_grn_replicates(g = 35L, n.true = 30L, n.rep = 3L, symmetric = FALSE, seed = 77L)
  # Identical replicates (simulating accidental seed/bootstrap leak) trigger warning
  dup_reps <- rep(list(sim$reps[[1]]), 3L)
  expect_warning(
    suppressMessages(noisyr_adjacency(dup_reps, symmetric = FALSE)),
    "overlap is very high"
  )
  # Independent replicates passed as full edge lists (top.m = NULL) must NOT false-alarm
  el_reps <- lapply(sim$reps, function(m) {
    nz <- which(m > 0, arr.ind = TRUE)
    data.frame(from = rownames(m)[nz[, 1]], to = colnames(m)[nz[, 2]], weight = m[nz])
  })
  expect_no_warning(
    suppressMessages(noisyr_adjacency(el_reps, symmetric = FALSE, top.m = NULL, n.total = 35L * 34L))
  )
})

test_that("infer_grn_replicates splits cells, runs inference + full.adj, and feeds noisyr_adjacency", {
  set.seed(15)
  n.cells <- 150L
  g <- 25L
  expr <- matrix(stats::rnorm(n.cells * g), nrow = n.cells, ncol = g,
                 dimnames = list(paste0("c", seq_len(n.cells)), paste0("G", seq_len(g))))
  # Plant strong regulatory signal G1 -> G2..G6
  for (j in 2:6) expr[, j] <- 1.5 * expr[, 1] + 0.5 * stats::rnorm(n.cells)
  infer_cor <- function(x) { m <- abs(stats::cor(x)); diag(m) <- 0; m }

  reps <- infer_grn_replicates(expr, infer_cor, n.rep = 3L, by = "rows", seed = 7L,
                               include.full = TRUE,
                               n.cores = if (.Platform$OS.type == "unix") 2L else 1L)
  expect_s3_class(reps, "noisyr_grn_replicates")
  expect_length(reps$adj.list, 3L)
  expect_true(is.matrix(reps$full.adj))
  expect_identical(sort(unlist(reps$folds)), seq_len(n.cells))

  res <- suppressMessages(noisyr_adjacency(reps, symmetric = TRUE))
  expect_s3_class(res, "noisyr_adjacency_result")
  expect_true(res$n.edges > 0L)
})

test_that("streaming quantile-sketch ingestion matches dense noisyr_adjacency on block streams and CSV files", {
  sim <- simulate_grn_replicates(g = 50L, n.true = 70L, n.rep = 4L, symmetric = FALSE, seed = 55L)
  r_dense <- suppressMessages(noisyr_adjacency(sim$reps, symmetric = FALSE, top.m = 500L, full.adj = sim$full))

  # Block streams over dense matrices
  streams <- lapply(sim$reps, stream_dense_blocks, symmetric = FALSE, block.cols = 15L)
  r_stream2 <- suppressMessages(noisyr_adjacency_streaming(
    streams, top.m = 500L, symmetric = FALSE, full.adj = sim$full,
    two.pass = TRUE, sketch.size = 5000L, seed = 1L
  ))
  expect_s3_class(r_stream2, "noisyr_adjacency_result")
  expect_equal(r_stream2$edges$input.type, "streaming")
  # Concordance threshold and selected edge count must closely match dense
  expect_true(abs(r_stream2$n.edges - r_dense$n.edges) / max(1, r_dense$n.edges) < 0.15)
  # High overlap of selected edges on full.adj
  overlap <- length(intersect(
    paste(r_stream2$selected.edges$from, r_stream2$selected.edges$to),
    paste(r_dense$selected.edges$from, r_dense$selected.edges$to)
  ))
  expect_gt(overlap / min(r_stream2$n.edges, r_dense$n.edges), 0.90)

  # Single-pass mode on CSV edge-list files written to disk
  tmp_dir <- tempfile("noisyr_stream_csv_")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  paths <- vapply(seq_along(sim$reps), function(r) {
    m <- sim$reps[[r]]
    nz <- which(m > 0, arr.ind = TRUE)
    df <- data.frame(from = rownames(m)[nz[, 1]], to = colnames(m)[nz[, 2]], weight = m[nz])
    p <- file.path(tmp_dir, sprintf("rep%d.csv", r))
    utils::write.csv(df, p, row.names = FALSE)
    p
  }, character(1))
  r_csv <- suppressMessages(noisyr_adjacency_streaming(
    as.list(paths), top.m = 500L, symmetric = FALSE, two.pass = FALSE, seed = 1L
  ))
  expect_s3_class(r_csv, "noisyr_adjacency_result")
  expect_true(r_csv$n.edges > 0L)
})

test_that("calculate_regulator_reproducibility distinguishes true regulators from noise on dense and sparse inputs", {
  skip_if_not_installed("Matrix")
  set.seed(33)
  n.tf <- 12L; g <- 50L
  # TFs 1..4 have reproducible target profiles; TFs 5..11 are pure noise; TF 12 is all-zero
  sig <- matrix(0, n.tf, g)
  sig[1:4, 1:10] <- matrix(stats::runif(40, 5, 10), 4, 10)
  reps <- lapply(1:4, function(r) {
    m <- matrix(stats::rexp(n.tf * g, 2), n.tf, g,
                dimnames = list(paste0("TF", seq_len(n.tf)), paste0("G", seq_len(g))))
    m <- m + sig * stats::runif(length(sig), 0.85, 1.15)
    m[12, ] <- 0
    m
  })
  for (meth in c("pearson", "spearman", "cosine")) {
    qc <- calculate_regulator_reproducibility(reps, method = meth, similarity.threshold = 0.30)
    expect_equal(nrow(qc), n.tf)
    expect_true(all(qc$reproducible[1:4]), info = paste("signal", meth))
    expect_false(any(qc$reproducible[5:11]), info = paste("noise", meth))
    expect_gt(min(qc$mean_similarity[1:4]), max(qc$mean_similarity[5:11]) + 0.25)
    expect_true(is.na(qc$mean_similarity[12]))
    expect_false(qc$reproducible[12])
  }
  reps_sp <- lapply(reps, function(m) Matrix::Matrix(m, sparse = TRUE))
  qc_sp <- calculate_regulator_reproducibility(reps_sp, method = "pearson", similarity.threshold = 0.5)
  qc_de <- calculate_regulator_reproducibility(reps, method = "pearson", similarity.threshold = 0.5)
  expect_equal(qc_sp$mean_similarity, qc_de$mean_similarity, tolerance = 1e-13)
})

test_that("Shiny app GRN Adjacency tab runs demo and updates threshold reactively", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("plotly")
  app_file <- system.file("shiny", "noisyR_app", "app.R", package = "noisyr")
  if (!nzchar(app_file)) app_file <- file.path("..", "..", "inst", "shiny", "noisyR_app", "app.R")
  skip_if_not(file.exists(app_file))
  env <- new.env(parent = globalenv())
  old_opt <- shiny::getShinyOption("noisyr_functions")
  shiny::shinyOptions(noisyr_functions = asNamespace("noisyr"))
  on.exit(shiny::shinyOptions(noisyr_functions = old_opt), add = TRUE)
  app_obj <- source(app_file, local = env)$value
  shiny::testServer(app_obj, {
    session$setInputs(
      n_cores = 1L, grn_symmetric = FALSE, grn_top_m = NA, grn_n_total = NA,
      grn_measure = "topset", grn_weight_mode = "signed",
      grn_null_adjust = TRUE, grn_auto_thr = FALSE,
      grn_method = "Boxplot-IQR", grn_delta = 1, grn_sim_thr = 0.30
    )
    session$setInputs(grn_use_demo = 1L)
    expect_false(is.null(grn_data()))
    expect_true(is.null(grn_fit()))
    session$setInputs(grn_run = 1L)
    expect_false(is.null(grn_fit()))
    k1 <- grn_selected()$n.edges
    expect_true(is.numeric(k1) && k1 > 0L)
    # Moving the instant slider higher should reduce or keep selected edge count K
    session$setInputs(grn_sim_thr = 0.70)
    k2 <- grn_selected()$n.edges
    expect_true(is.numeric(k2) && k2 <= k1)
  })
})


test_that("Wave 3 release gates: K tracks truth density (C1), tolerates independent fold strengths (C2), and abstains cleanly on zero/white-noise networks", {
  # C1: K tracks planted edge counts (40 vs 200 vs 600 on G=100 dense top.m=NULL)
  k_est <- numeric(3)
  k_true_vec <- c(40L, 200L, 600L)
  for (ii in seq_along(k_true_vec)) {
    sim <- simulate_grn_replicates(g = 100L, n.true = k_true_vec[ii], n.rep = 4L, symmetric = FALSE, seed = 400L + ii)
    res <- suppressMessages(noisyr_adjacency(sim$reps, symmetric = FALSE, similarity.threshold = 0.30))
    expect_equal(res$status, "ok")
    k_est[ii] <- res$n.edges
  }
  expect_true(k_est[1] < k_est[2] && k_est[2] < k_est[3])
  expect_true(all(abs(k_est - k_true_vec) / k_true_vec < 0.35))

  # C2: Independent per-fold strengths inside true set (shuffled rank order within truth) do NOT collapse K
  set.seed(501L)
  g2 <- 100L
  cand2 <- which(row(matrix(0, g2, g2)) != col(matrix(0, g2, g2)))
  true2 <- sample(cand2, 300L)
  reps_indep <- lapply(1:4, function(r) {
    m <- matrix(stats::rlnorm(g2 * g2, 0, 0.5), g2, g2)
    m[true2] <- m[true2] + stats::rlnorm(300L, meanlog = 3.0, sdlog = 0.4)
    diag(m) <- 0
    m
  })
  res_c2 <- suppressMessages(noisyr_adjacency(reps_indep, symmetric = FALSE, similarity.threshold = 0.30))
  expect_equal(res_c2$status, "ok")
  expect_gt(res_c2$n.edges, 200L)
  expect_lt(res_c2$n.edges, 450L)

  # All-zero matrices -> K = 0, status = insufficient_evidence (topset AND legacy concordance)
  z_reps <- lapply(1:3, function(r) matrix(0, 20L, 20L))
  res_z1 <- suppressMessages(noisyr_adjacency(z_reps, symmetric = FALSE, similarity.measure = "topset"))
  res_z2 <- suppressMessages(noisyr_adjacency(z_reps, symmetric = FALSE, similarity.measure = "concordance"))
  expect_equal(res_z1$n.edges, 0L)
  expect_equal(res_z1$status, "insufficient_evidence")
  expect_equal(nrow(res_z1$selected.edges), 0L)
  expect_equal(res_z2$n.edges, 0L)

  # Pure white noise -> K = 0, status = no_crossing
  set.seed(601L)
  wn_reps <- lapply(1:4, function(r) { m <- matrix(stats::rnorm(50 * 50), 50, 50); diag(m) <- 0; m })
  res_wn <- suppressMessages(noisyr_adjacency(wn_reps, symmetric = FALSE, similarity.threshold = 0.30))
  expect_equal(res_wn$n.edges, 0L)
  expect_equal(res_wn$status, "no_crossing")

  # Auto-calibration also abstains on pure noise and succeeds on signal
  res_wn_auto <- suppressMessages(noisyr_adjacency(wn_reps, symmetric = FALSE, similarity.threshold = "auto"))
  expect_equal(res_wn_auto$n.edges, 0L)
  sim_a <- simulate_grn_replicates(g = 60L, n.true = 80L, n.rep = 4L, symmetric = FALSE, seed = 602L)
  res_sig_auto <- suppressMessages(noisyr_adjacency(sim_a$reps, symmetric = FALSE, similarity.threshold = "auto"))
  expect_equal(res_sig_auto$status, "ok")
  expect_gt(res_sig_auto$n.edges, 40L)
})

test_that("Wave 3: signed GRNs recover repressive edges and reject sign-flipping spurious edges", {
  set.seed(701L)
  g <- 50L
  genes <- sprintf("G%02d", seq_len(g))
  cand <- which(row(matrix(0, g, g)) != col(matrix(0, g, g)))
  true_idx <- sample(cand, 60L)
  true_sgn <- rep(c(-1, 1), length.out = 60L)
  reps_s <- lapply(1:4, function(r) {
    m <- matrix(stats::rnorm(g * g, 0, 0.4), g, g, dimnames = list(genes, genes))
    m[true_idx] <- m[true_idx] + true_sgn * stats::rlnorm(60L, 2.2, 0.25)
    diag(m) <- 0
    m
  })
  res_s <- suppressMessages(noisyr_adjacency(reps_s, symmetric = FALSE, weight.mode = "signed",
                                             full.adj = reps_s[[1]]))
  expect_equal(res_s$status, "ok")
  expect_true("sign" %in% names(res_s$selected.edges))
  expect_true("sign_agreement" %in% names(res_s$selected.edges))
  expect_true(any(res_s$selected.edges$sign == -1L))
  expect_true(any(res_s$selected.edges$sign == 1L))
  expect_gt(mean(res_s$selected.edges$sign_agreement, na.rm = TRUE), 0.90)

  # Opposite-sign replicates must be rejected under weight.mode = "signed"
  opp_reps <- list(reps_s[[1]], -reps_s[[1]])
  res_opp <- suppressMessages(suppressWarnings(
    noisyr_adjacency(opp_reps, symmetric = FALSE, weight.mode = "signed")
  ))
  expect_equal(res_opp$n.edges, 0L)
})

test_that("Wave 3: permuted replicate dimnames are aligned automatically and streaming prevents tie promotion", {
  sim <- simulate_grn_replicates(g = 30L, n.true = 40L, n.rep = 3L, symmetric = FALSE, seed = 801L)
  perm <- sample(30L)
  reps_perm <- list(sim$reps[[1]], sim$reps[[2]][perm, perm], sim$reps[[3]][rev(perm), perm])
  r_orig <- suppressMessages(noisyr_adjacency(sim$reps, symmetric = FALSE, full.adj = sim$full))
  r_perm <- suppressMessages(noisyr_adjacency(reps_perm, symmetric = FALSE, full.adj = sim$full[perm, rev(perm)]))
  expect_equal(r_perm$n.edges, r_orig$n.edges)
  expect_equal(r_perm$edges$max.top.jaccard, r_orig$edges$max.top.jaccard, tolerance = 1e-12)

  # Streaming boundary-tie multiplicity: 100 distinct edges all tied at weight 1.0 with top.m = 2
  # must get exact upper-tail rank 100 (X == 0), NEVER promoted to X == 49
  make_tied_stream <- function(callback) {
    callback(rep("A", 100), paste0("G", 1:100), rep(1.0, 100))
  }
  e_tied <- prepare_adjacency_edges_streaming(list(make_tied_stream, make_tied_stream),
                                              top.m = 2L, symmetric = FALSE, n.total = 100)
  expect_true(all(e_tied$ranks == 100))
  expect_true(all(e_tied$X == 0))

  # Streaming gzipped file + literal gene symbols "NA", "T", "F" + CellOracle schema
  tmp_dir <- tempfile("noisyr_gz_test_")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  gz1 <- file.path(tmp_dir, "co1.tsv.gz")
  con1 <- gzfile(gz1, "wt")
  writeLines(c("source\ttarget\tcoef_mean", "NA\tT\t2.5", "F\tNA\t-3.1", "G1\tG2\t1.2"), con1)
  close(con1)
  tbl <- read_grn_edges(gz1, tool = "celloracle")
  expect_equal(nrow(tbl), 3L)
  expect_true("NA" %in% tbl$from && "T" %in% tbl$to && "F" %in% tbl$from)
  expect_equal(tbl$weight[2], -3.1)
})

test_that("Wave 3: donor-grouped GroupKFold, NA strata preservation, in-fold preprocessing, and calibrated regulator QC", {
  # Whole donors stay intact across folds
  donors <- rep(paste0("D", 1:6), times = c(10, 15, 20, 12, 18, 25))
  gfolds <- split_cells_for_grn(length(donors), n.rep = 3L, groups = donors, seed = 11L)
  expect_identical(sort(unlist(gfolds)), seq_along(donors))
  for (d in unique(donors)) {
    f_hit <- which(vapply(gfolds, function(idx) any(donors[idx] == d), logical(1)))
    expect_length(f_hit, 1L)
  }

  # NA strata are NOT dropped
  strata_na <- c("A", NA, "A", "B", NA, "B", "A", "B", NA, "A")
  sfolds_na <- split_cells_for_grn(length(strata_na), n.rep = 2L, strata = strata_na, seed = 12L)
  expect_identical(sort(unlist(sfolds_na)), seq_along(strata_na))

  # Deterministic parallel vs serial fold inference + in-fold preprocessing
  set.seed(13L)
  expr <- matrix(stats::rnorm(120 * 15), 120, 15, dimnames = list(paste0("c", 1:120), paste0("G", 1:15)))
  stoch_infer <- function(x) { m <- stats::cor(x) + matrix(stats::rnorm(ncol(x)^2, 0, 0.01), ncol(x), ncol(x)); diag(m) <- 0; m }
  r1 <- infer_grn_replicates(expr, stoch_infer, n.rep = 3L, groups = rep(1:6, each = 20),
                             preprocess.fn = scale, seed = 99L, n.cores = 1L)
  if (.Platform$OS.type == "unix") {
    r2 <- infer_grn_replicates(expr, stoch_infer, n.rep = 3L, groups = rep(1:6, each = 20),
                               preprocess.fn = scale, seed = 99L, n.cores = 2L)
    expect_equal(r1$adj.list, r2$adj.list)
  }

  # Calibrated regulator QC rejects 50/50 target-variance decoys (Opus H5)
  set.seed(901L)
  n_tf <- 50L; n_t <- 80L
  target_scale <- stats::rlnorm(n_t, 0, 1.0)
  decoy_reps <- lapply(1:4, function(r) {
    m <- matrix(stats::rexp(n_tf * n_t), n_tf, n_t, dimnames = list(paste0("TF", 1:n_tf), paste0("G", 1:n_t)))
    sweep(m, 2L, target_scale, "*")
  })
  qc_dec <- calculate_regulator_reproducibility(decoy_reps)
  expect_true(sum(qc_dec$reproducible) <= 2L) # double-centered + empirical null kills spurious 50/50 flags

  # Regulator active in only 2 of 5 replicates is NOT inflated to 1.0 reproducible
  sparse_active <- lapply(1:5, function(r) {
    m <- matrix(stats::rnorm(10 * 30), 10, 30, dimnames = list(paste0("TF", 1:10), paste0("G", 1:30)))
    if (r <= 2L) m[1, ] <- seq_len(30) else m[1, ] <- 0
    m
  })
  qc_abs <- calculate_regulator_reproducibility(sparse_active, similarity.threshold = 0.5)
  expect_false(qc_abs$reproducible[1])
  expect_equal(qc_abs$n_active_replicates[1], 2L)
})

test_that("Wave 3: Shiny app invalidates stale counts fits when data is replaced and S3 methods run cleanly", {
  # S3 print/summary/plot on noisyr_adjacency_result
  sim <- simulate_grn_replicates(g = 35L, n.true = 40L, n.rep = 3L, symmetric = FALSE, seed = 950L)
  res <- suppressMessages(noisyr_adjacency(sim$reps, symmetric = FALSE))
  expect_output(print(res), "noisyr_adjacency_result")
  expect_output(summary(res), "noisyr_adjacency_result")
  p <- plot(res)
  expect_s3_class(p, "ggplot")

  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("plotly")
  app_file <- system.file("shiny", "noisyR_app", "app.R", package = "noisyr")
  if (!nzchar(app_file)) app_file <- file.path("..", "..", "inst", "shiny", "noisyR_app", "app.R")
  skip_if_not(file.exists(app_file))
  env <- new.env(parent = globalenv())
  old_opt <- shiny::getShinyOption("noisyr_functions")
  shiny::shinyOptions(noisyr_functions = asNamespace("noisyr"))
  on.exit(shiny::shinyOptions(noisyr_functions = old_opt), add = TRUE)
  app_obj <- source(app_file, local = env)$value

  shiny::testServer(app_obj, {
    session$setInputs(
      similarity_measure = "correlation_pearson", window_length = 200,
      step_fraction = 0.05, n_cores = 1L, method_chosen = "Boxplot-IQR",
      similarity_threshold = 0.25, binsize = 0.1,
      add_threshold = TRUE, average_threshold = TRUE, remove_noisy = TRUE,
      filter_only = FALSE
    )
    session$setInputs(use_demo = 1L)
    session$setInputs(run_similarity = 1L)
    expect_false(is.null(counts_fit()))
    # Replacing data MUST immediately clear counts_fit() so old thresholds cannot leak onto new data
    session$setInputs(use_demo = 2L)
    expect_true(is.null(counts_fit()))
  })
})


test_that("Wave 3: read_grn_edges and noisyr_adjacency_streaming round-trip Apache Arrow Parquet edge lists", {
  skip_if_not_installed("arrow")
  sim <- simulate_grn_replicates(g = 40L, n.true = 50L, n.rep = 3L, symmetric = FALSE, seed = 980L)
  tmp_dir <- tempfile("noisyr_parquet_")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  pq_paths <- vapply(seq_along(sim$reps), function(r) {
    m <- sim$reps[[r]]
    nz <- which(m > 0, arr.ind = TRUE)
    df <- data.frame(TF = rownames(m)[nz[, 1]], target = colnames(m)[nz[, 2]],
                     importance = m[nz], stringsAsFactors = FALSE)
    p <- file.path(tmp_dir, sprintf("grnboost2_rep%d.parquet", r))
    arrow::write_parquet(df, p)
    p
  }, character(1))

  tbl1 <- read_grn_edges(pq_paths[1], tool = "grnboost2")
  expect_equal(names(tbl1), c("from", "to", "weight"))
  expect_gt(nrow(tbl1), 100L)

  res_pq <- suppressMessages(noisyr_adjacency_streaming(
    as.list(pq_paths), top.m = 300L, symmetric = FALSE,
    two.pass = FALSE, tool = "grnboost2"
  ))
  expect_s3_class(res_pq, "noisyr_adjacency_result")
  expect_equal(res_pq$status, "ok")
  expect_gt(res_pq$n.edges, 25L)
})


test_that("Wave 4 GRN calibration & mathematical core: G1 null FWER, G2 degree nulls, G3 exact signed variance/p, G4 reader guards", {
  # G3: Exact signed multivariate-hypergeometric variance = 1/12 & exact upper-tail p = 1/6 on N=4 balanced full set
  ranks_4 <- cbind(c(1, 2, 3, 4), c(1, 2, 3, 4))
  signs_4 <- cbind(c(1L, 1L, -1L, -1L), c(1L, 1L, -1L, -1L))
  ts_4 <- .Call(noisyr:::.C_noisyr_topset_overlap_c, ranks_4, signs_4, 4.0, 1.0, 4.0, TRUE, TRUE)
  expect_equal(ts_4$cum_overlap[1, 1], 1)
  expect_equal(ts_4$cum_p0[1, 1], 0.5)
  expect_equal(ts_4$cum_z[1, 1], (1 - 0.5) / sqrt(1 / 12), tolerance = 1e-12)
  expect_equal(ts_4$cum_p[1, 1], 1 / 6, tolerance = 1e-12)

  # G1: Exact discrete upper-tail p for m=5, M=50, N=1000, 2 hits is phyper(1, 50, 950, 5, lower.tail = FALSE)
  r1 <- rep(Inf, 1000); r1[1:5] <- 1:5
  r2 <- rep(Inf, 1000); r2[c(1, 2, 101:148)] <- 1:50
  s1 <- ifelse(is.finite(r1), 1L, 0L); s2 <- ifelse(is.finite(r2), 1L, 0L)
  ts_sm <- .Call(noisyr:::.C_noisyr_topset_overlap_c, cbind(r1, r2), cbind(s1, s2), 5.0, 10.0, 1000.0, FALSE, TRUE)
  expect_equal(ts_sm$shell_p[1, 1], stats::phyper(1, 50, 950, 5, lower.tail = FALSE), tolerance = 1e-12)

  # G1: 120-trial independent uniform null sweep (N=1000, R=2) controls FWER <= 5% for BOTH fixed 0.30 and auto!
  set.seed(404)
  dn <- list(paste0("TF", 1:40), paste0("g", 1:25))
  null_disc <- replicate(120, {
    x <- replicate(2, matrix(1001L - sample.int(1000), 40, dimnames = dn), simplify = FALSE)
    f <- suppressMessages(noisyr_adjacency(x))
    a <- suppressMessages(adjacency_edges_from_curves(f$curves, f$edges, "auto"))
    c(fixed = f$n.edges > 0L, auto = a$n.edges > 0L)
  })
  expect_lte(mean(null_disc["fixed", ]), 0.06)
  expect_lte(mean(null_disc["auto", ]), 0.06)

  # G2: Target-variance heterogeneity null (5 hot targets at 20x scale, zero planted edges) -> within_target & degree_preserving abstain!
  set.seed(405)
  hot_reps <- lapply(1:3, function(r) {
    m <- matrix(abs(stats::rnorm(60 * 60)), 60, 60,
                dimnames = list(paste0("TF", 1:60), paste0("G", 1:60)))
    m[, 1:5] <- m[, 1:5] * 20
    m
  })
  res_wt <- suppressMessages(noisyr_adjacency(hot_reps, symmetric = FALSE, null.model = "within_target"))
  res_dp <- suppressMessages(noisyr_adjacency(hot_reps, symmetric = FALSE, null.model = "degree_preserving"))
  expect_equal(res_wt$n.edges, 0L)
  expect_equal(res_dp$n.edges, 0L)

  # Undirected networks reject directed strata nulls and use symmetric degree_preserving
  set.seed(1105L)
  sym_hub <- lapply(1:3, function(r) {
    m <- matrix(stats::rexp(30 * 30, 1), 30, 30, dimnames = list(paste0("G", 1:30), paste0("G", 1:30)))
    m <- (m + t(m)) / 2
    m[1:4, ] <- m[1:4, ] * 15; m[, 1:4] <- m[, 1:4] * 15
    diag(m) <- 0; m
  })
  expect_error(noisyr_adjacency(sym_hub, symmetric = TRUE, null.model = "within_target"), "directed")
  res_sym_ex <- suppressMessages(noisyr_adjacency(sym_hub, symmetric = TRUE, null.model = "exchangeable", warn.overlap = FALSE))
  res_sym_dp <- suppressMessages(noisyr_adjacency(sym_hub, symmetric = TRUE, null.model = "degree_preserving", warn.overlap = FALSE))
  expect_gt(res_sym_ex$n.edges, 40L)
  expect_lte(res_sym_dp$n.edges, 5L)

  # G4: Reader stops at two consecutive failing shells, never interpolates into insignificant shell, caps at active.counts
  fake_c <- list(
    grid.k = c(5, 10, 20, 40, 80), n.rep = 2L, all.empty = FALSE, null.adjust = TRUE, c.factor = 2,
    shell_excess = cbind(c(0.4, 0.1, 0.1, 0.4, 0.1), c(0.4, 0.1, 0.1, 0.4, 0.1)),
    shell_z = cbind(c(6, 1, 1, 6, 1), c(6, 1, 1, 6, 1)),
    shell_p = cbind(c(1e-8, 0.2, 0.2, 1e-8, 0.2), c(1e-8, 0.2, 0.2, 1e-8, 0.2)),
    cum_excess = cbind(c(0.4, 0.25, 0.2, 0.5, 0.2), c(0.4, 0.25, 0.2, 0.5, 0.2)),
    cum_z = cbind(c(6, 2, 1, 8, 1), c(6, 2, 1, 8, 1)),
    cum_p = cbind(c(1e-8, 0.05, 0.2, 1e-12, 0.2), c(1e-8, 0.05, 0.2, 1e-12, 0.2)),
    global_p_value = 1e-10, n_tests = 20L
  )
  class(fake_c) <- "noisyr_topset_curves"
  rd4 <- noisyr:::.read_topset_k(fake_c, similarity.threshold = 0.30, active.counts = c(100, 100))
  expect_equal(rd4$n.ge, c(5, 5))

  # Active-edge cap: 12 active edges in rep 1 never gives n.ge > 12 or weight.threshold == 0
  rd_cap <- noisyr:::.read_topset_k(fake_c, similarity.threshold = 0.30, active.counts = c(3, 100))
  expect_equal(rd_cap$n.ge[1], 3)
})

test_that("Wave 4 GRN parity, canonical IDs, streaming, signed strictness, regulator QC, Arrow & Shiny (G6-G15, R1-R7, A1-A2, S1-S3, P1)", {
  skip_if_not_installed("Matrix")
  # G6: Dense vs sparse default parity (20 descending nonzeros AND 10 identical tied nonzeros)
  A20 <- matrix(0, 100, 100, dimnames = list(paste0("TF", 1:100), paste0("g", 1:100)))
  A20[1:20] <- 20:1
  S20 <- Matrix::Matrix(A20, sparse = TRUE)
  expect_equal(
    suppressMessages(noisyr_adjacency(list(A20, A20), warn.overlap = FALSE)$n.edges),
    suppressMessages(noisyr_adjacency(list(S20, S20), warn.overlap = FALSE)$n.edges)
  )
  A10 <- matrix(0, 100, 100, dimnames = list(paste0("TF", 1:100), paste0("g", 1:100)))
  A10[1:10] <- 5
  S10 <- Matrix::Matrix(A10, sparse = TRUE)
  expect_equal(
    suppressMessages(noisyr_adjacency(list(A10, A10), warn.overlap = FALSE)$n.edges),
    suppressMessages(noisyr_adjacency(list(S10, S10), warn.overlap = FALSE)$n.edges)
  )
  expect_equal(suppressMessages(noisyr_adjacency(list(S10, S10), warn.overlap = FALSE)$n.edges), 10L)

  # G7 & G8 & G9: Identical in-memory vs streaming K, canonical undirected edge support, AND consensus edge IDs!
  m <- matrix(1000:1, 40, 25, dimnames = list(paste0("TF", 1:40), paste0("g", 1:25)))
  b <- m; b[13:1000] <- m[1000:13]; b[c(14, 952)] <- b[c(952, 14)]
  a9 <- suppressMessages(noisyr_adjacency(list(m, b), top.m = 60L, warn.overlap = FALSE))
  s9 <- suppressMessages(noisyr_adjacency_streaming(
    lapply(list(m, b), stream_dense_blocks, symmetric = FALSE),
    top.m = 60L, n.total = 1000, warn.overlap = FALSE
  ))
  expect_identical(a9$curves$shell_excess, s9$curves$shell_excess)
  expect_identical(a9$n.edges, s9$n.edges)
  expect_identical(a9$selected.edges$from, s9$selected.edges$from)
  expect_identical(a9$selected.edges$to, s9$selected.edges$to)
  expect_true(all(c("support_n", "eligible_n", "replicate_support", "rank_median", "rank_iqr", "rank_shell_excess") %in% names(a9$selected.edges)))
  expect_false("local_reproducibility" %in% names(a9$selected.edges))

  # G8: Undirected G3-G10 canonicalised identically so replicate_support == 1 on streaming
  set.seed(42)
  gnames <- paste0("G", 1:25)
  expr_u <- matrix(stats::rnorm(180 * 25), 180, 25, dimnames = list(paste0("C", 1:180), gnames))
  for (tf in 1:4) {
    tg <- (5 + (tf - 1) * 2):(6 + (tf - 1) * 2)
    expr_u[, tg] <- expr_u[, tg] + (if (tf %% 2 == 1) 1 else -1) * 1.4 * expr_u[, tf]
  }
  reps_u <- infer_grn_replicates(expr_u, function(x) { m0 <- stats::cor(x); diag(m0) <- 0; m0 },
                                 n.rep = 3L, seed = 101L)
  r_mem <- suppressMessages(noisyr_adjacency(reps_u, symmetric = TRUE, weight.mode = "signed", similarity.threshold = 0.30))
  r_str <- suppressMessages(noisyr_adjacency_streaming(
    lapply(reps_u$adj.list, stream_dense_blocks, symmetric = TRUE, block.cols = 10L),
    top.m = 100L, symmetric = TRUE, weight.mode = "signed", full.adj = reps_u$full.adj, similarity.threshold = 0.30
  ))
  expect_identical(r_mem$n.edges, r_str$n.edges)
  expect_identical(r_mem$selected.edges$replicate_support, r_str$selected.edges$replicate_support)

  # G10: Cross-chunk duplicate at floor.w does NOT inflate active_counts or boundary tie rank
  dup_src <- function(cb) { cb(rep("A", 5), letters[1:5], 5:1); cb("A", "b", 4) }
  p10 <- prepare_adjacency_edges_streaming(list(dup_src, dup_src), top.m = 2L, n.total = 20)
  expect_equal(p10$active.counts, c(5, 5))
  idx_ab <- which(p10$edge.table$from == "A" & p10$edge.table$to == "b")
  expect_equal(p10$ranks[idx_ab, 1], 2)

  # G11: In-memory & streaming edge lists share Cartesian TF x target universe (400), reject invalid n.total, handle empty
  el20 <- data.frame(from = paste0("TF", 1:20), to = paste0("G", 1:20), weight = 20:1, stringsAsFactors = FALSE)
  e_mem20 <- prepare_adjacency_edges(list(el20, el20), symmetric = FALSE)
  s_el20 <- function(cb) cb(el20$from, el20$to, el20$weight)
  e_str20 <- prepare_adjacency_edges_streaming(list(s_el20, s_el20), top.m = 50L, symmetric = FALSE)
  expect_equal(e_mem20$n, 400)
  expect_equal(e_str20$n, 400)
  expect_error(prepare_adjacency_edges(list(el20, el20), n.total = 5), "smaller than observed")
  empty_el <- data.frame(from = character(0), to = character(0), weight = numeric(0))
  res_emp <- suppressMessages(noisyr_adjacency(list(empty_el, empty_el)))
  expect_equal(res_emp$n.edges, 0L)
  expect_equal(res_emp$status, "insufficient_evidence")

  # G12: All-replicate symmetry inference (order invariant), duplicate dimnames rejected, unnamed rectangular keeps all nr*nc
  sig_d <- matrix(0, 10, 10); sig_d[lower.tri(sig_d)] <- seq_len(45)
  emp_d <- matrix(0, 10, 10)
  expect_identical(
    suppressMessages(noisyr_adjacency(list(emp_d, sig_d, sig_d), warn.overlap = FALSE)$edges$symmetric),
    suppressMessages(noisyr_adjacency(list(sig_d, sig_d, emp_d), warn.overlap = FALSE)$edges$symmetric)
  )
  dup_rn <- matrix(1, 4, 4, dimnames = list(c("A", "A", "B", "C"), paste0("G", 1:4)))
  expect_error(prepare_adjacency_edges(list(dup_rn, dup_rn)), "unique")
  rect_un <- matrix(1:20, 4, 5)
  expect_equal(prepare_adjacency_edges(list(rect_un, rect_un), symmetric = FALSE)$n, 20)

  # G13: Strict signed mode never selects sign == 0 or sign_agreement == 0; rejects legacy concordance
  A_sig <- matrix(0, 40, 40, dimnames = list(paste0("G", 1:40), paste0("G", 1:40)))
  A_sig[1, 2:31] <- seq(30, 1)
  B_sig <- A_sig; B_sig[1, 2] <- -B_sig[1, 2] # invert strongest edge in rep 2
  r_sgn <- suppressMessages(noisyr_adjacency(list(A_sig, B_sig), symmetric = FALSE, weight.mode = "signed", warn.overlap = FALSE))
  expect_true(all(r_sgn$selected.edges$sign != 0L))
  expect_true(all(r_sgn$selected.edges$sign_agreement >= 0.6))
  expect_error(noisyr_adjacency(list(A_sig, -A_sig), similarity.measure = "concordance", weight.mode = "signed"), "only with similarity.measure = 'topset'")

  # R1, R2, R3: Sparse binary regulator null has <= 5% FDR & zero p == 0; matrix(1,2,2) excluded; dsCMatrix == dense
  set.seed(100)
  r1_cases <- replicate(50, {
    mm <- replicate(2, { x <- matrix(0, 20, 100); x[cbind(1:20, sample(1:100, 20, TRUE))] <- 1; x }, simplify = FALSE)
    q <- calculate_regulator_reproducibility(mm)
    c(any_fp = any(q$reproducible), any_p0 = any(q$p_value == 0, na.rm = TRUE))
  })
  expect_equal(sum(r1_cases["any_p0", ]), 0L)
  expect_lte(mean(r1_cases["any_fp", ]), 0.06)

  qc_22 <- calculate_regulator_reproducibility(list(matrix(1, 2, 2), matrix(1, 2, 2)))
  expect_true(all(is.na(qc_22$mean_similarity)))
  expect_false(any(qc_22$reproducible))

  set.seed(77)
  sym_m <- lapply(1:2, function(i) { z <- matrix(stats::rnorm(25), 5, 5); z <- (z + t(z)) / 2; z })
  sym_s <- lapply(sym_m, function(z) Matrix::forceSymmetric(Matrix::Matrix(z, sparse = TRUE), uplo = "U"))
  expect_equal(
    calculate_regulator_reproducibility(sym_s)$mean_similarity,
    calculate_regulator_reproducibility(sym_m)$mean_similarity,
    tolerance = 1e-12
  )
  # Sparse C99 permutation null matches dense permutation null closely on identical input
  qc_sp_cr <- calculate_regulator_reproducibility(sym_s, null.method = "cross_regulator")
  expect_true("calibration_status" %in% names(qc_sp_cr))

  # R6 & R7: Unseeded parallel L'Ecuyer streams are distinct; Stratified GroupKFold validates & balances strata
  if (.Platform$OS.type == "unix") {
    set.seed(234)
    u_par <- unlist(infer_grn_replicates(matrix(1, 10, 2), function(z) stats::runif(1),
                                         n.rep = 4L, n.cores = 2L, include.full = FALSE)$adj.list)
    expect_equal(length(unique(u_par)), 4L)
  }
  expect_error(split_cells_for_grn(6, 3, groups = rep(letters[1:3], 2), strata = 1, seed = 1), "strata length")
  grps <- rep(paste0("D", 1:6), each = 10)
  strs <- rep(c("T", "B"), times = 30)
  sgf <- split_cells_for_grn(60, 3, strata = strs, seed = 1, groups = grps)
  for (d in unique(grps)) expect_length(which(vapply(sgf, function(idx) any(grps[idx] == d), logical(1))), 1L)

  # A1 & A2: Arrow Parquet bounded batch streaming + priority-ordered signed column precedence
  if (requireNamespace("arrow", quietly = TRUE)) {
    tf_pq <- tempfile(fileext = ".parquet")
    on.exit(unlink(tf_pq), add = TRUE)
    df_pq <- data.frame(
      TF = paste0("TF", 1:100), Gene = paste0("G", 1:100),
      importance = abs(stats::rnorm(100)), importance_x_rho = -seq_len(100) / 10,
      stringsAsFactors = FALSE
    )
    arrow::write_parquet(df_pq, tf_pq)
    tbl_sp <- read_grn_edges(tf_pq, tool = "scenicplus")
    expect_true(all(tbl_sp$weight < 0)) # picked importance_x_rho, NOT importance!
    st_pq <- read_grn_edges(tf_pq, tool = "scenicplus", stream = TRUE, chunk.rows = 30L)
    n_batches <- 0L
    st_pq(function(f, t, w) n_batches <<- n_batches + 1L)
    expect_gte(n_batches, 4L)
  }

  # Wave 4.4 & 4.5: fit/select/apply, grn_universe, multiomic, spatial blocks
  fit1 <- fit_noisyr_adjacency(reps_u, symmetric = TRUE, weight.mode = "signed")
  expect_s3_class(fit1, "noisyr_adjacency_fit")
  sel1 <- select_edges(fit1, similarity.threshold = 0.30)
  sel2 <- apply_edge_selection(sel1, reps_u$full.adj)
  expect_equal(sel2$n.edges, r_mem$n.edges)

  set.seed(88)
  mo_tbls <- lapply(1:3, function(r) {
    bg_f <- sample(paste0("TF", 1:12), 40, replace = TRUE)
    bg_e <- sample(paste0("ENH", 1:30), 40, replace = TRUE)
    bg_g <- sample(paste0("G", 1:30), 40, replace = TRUE)
    data.frame(
      from = c(paste0("TF", 1:10), bg_f),
      region_id = c(paste0("ENH", 1:10), bg_e),
      to = c(paste0("G", 1:10), bg_g),
      weight = c(stats::runif(10, 8, 12), stats::runif(40, 0.1, 1)),
      stringsAsFactors = FALSE
    )
  })
  mo_res <- suppressMessages(noisyr_adjacency_multiomic(mo_tbls, similarity.threshold = 0.30))
  expect_s3_class(mo_res, "noisyr_multiomic_result")
  expect_equal(nrow(mo_res$summary), 4L)

  coords_sp <- cbind(x = stats::runif(80, 0, 100), y = stats::runif(80, 0, 100))
  sp_folds <- split_spatial_blocks(coords_sp, n.rep = 4L, buffer = 2, seed = 1L)
  expect_length(sp_folds, 4L)

  # S1: Shiny sanitize_csv_strings handles ordinary IDs and dangerous prefixes cleanly
  if (requireNamespace("shiny", quietly = TRUE) && requireNamespace("bslib", quietly = TRUE) &&
      requireNamespace("plotly", quietly = TRUE)) {
    app_file <- system.file("shiny", "noisyR_app", "app.R", package = "noisyr")
    if (!nzchar(app_file)) app_file <- file.path("..", "..", "inst", "shiny", "noisyR_app", "app.R")
    if (file.exists(app_file)) {
      env <- new.env(parent = globalenv())
      old_opt <- shiny::getShinyOption("noisyr_functions")
      shiny::shinyOptions(noisyr_functions = asNamespace("noisyr"))
      on.exit(shiny::shinyOptions(noisyr_functions = old_opt), add = TRUE)
      source(app_file, local = env)
      df_csv <- data.frame(from = c("TF1", "=CMD()", "+1", "-2", "@sum", "\n=EVIL"),
                           to = c("G1", "G2", "G3", "G4", "G5", "G6"),
                           score = 1:6, stringsAsFactors = FALSE)
      san <- env$sanitize_csv_strings(df_csv)
      expect_equal(san$from[1], "TF1")
      expect_true(all(startsWith(san$from[2:6], "'")))
    }
  }
})

test_that("Wave 5 GRN statistical, structural, replay, Arrow, and regulator QC regressions", {
  skip_if_not_installed("Matrix")

  # G1/G3: Log-space exact signed tail recovers 1.304816e-83 (never underflows to 0!)
  xs <- matrix(0, 1000, 1, dimnames = list(paste0("TF", 1:1000), "G"))
  xs[1:40] <- rep(c(-1, 1), 20)
  es_s <- prepare_adjacency_edges(list(xs, xs), weight.mode = "signed")
  ts_s <- calculate_edge_topset(es_s, grid.k = 40)
  exact_p <- 1 / choose(1000, 40) / choose(40, 20)
  expect_equal(ts_s$cum_p[1, 1], exact_p, tolerance = 1e-10)
  expect_equal(ts_s$log_cum_p[1, 1], log(exact_p), tolerance = 1e-10)

  # G2 CRITICAL: Stratified deterministic-plus-Bernoulli(0.01) returns EXACT 0.01 (not 4.2e-7!)
  x_det <- matrix(0, 100, 2, dimnames = list(paste0("TF", 1:100), c("G1", "G2")))
  x_det[, 1] <- 1; x_det[1, 2] <- 1
  z_det <- suppressMessages(noisyr_adjacency(
    list(x_det, x_det), null.model = "within_target", similarity.threshold = 0, warn.overlap = FALSE
  ))
  expect_equal(z_det$curves$cum_p[nrow(z_det$curves$cum_p), 1], 0.01, tolerance = 1e-12)

  # G2 CRITICAL: Threshold graphs (undirected i+j<=20 & directed i+j<=50) have p == 1.0, K == 0 under Curveball
  xt_u <- 1 * (outer(1:20, 1:20, "+") <= 20)
  diag(xt_u) <- 0
  dimnames(xt_u) <- list(paste0("g", 1:20), paste0("g", 1:20))
  zt_u <- suppressMessages(noisyr_adjacency(
    rep(list(xt_u), 3), null.model = "degree_preserving", similarity.threshold = "auto",
    n.perm = 199L, seed = 1L, warn.overlap = FALSE
  ))
  expect_equal(zt_u$n.edges, 0L)
  expect_equal(zt_u$global.p.value, 1, tolerance = 1e-12)
  expect_equal(zt_u$curves$n_accepted_swaps, 0)

  xt_d <- 1 * (outer(1:30, 1:30, "+") <= 30)
  dimnames(xt_d) <- list(paste0("TF", 1:30), paste0("G", 1:30))
  zt_d <- suppressMessages(noisyr_adjacency(
    rep(list(xt_d), 2), symmetric = FALSE, null.model = "degree_preserving",
    similarity.threshold = 0.05, n.perm = 199L, seed = 1L, warn.overlap = FALSE
  ))
  expect_equal(zt_d$n.edges, 0L)
  expect_equal(zt_d$global.p.value, 1, tolerance = 1e-12)
  expect_equal(zt_d$curves$n_accepted_swaps, 0)

  # Exploratory expected_degree exposes Sinkhorn-Knopp max_marginal_residual cleanly
  zt_exp <- suppressMessages(noisyr_adjacency(
    rep(list(xt_u), 3), null.model = "expected_degree", warn.overlap = FALSE
  ))
  expect_true(is.finite(zt_exp$curves$max_marginal_residual))

  # G4 HIGH: Shell-CUSUM competes against J(0) = 0 -> isolated late band (ranks 90..107) returns K = 0
  a_b <- matrix(1000:1, 20, 50, dimnames = list(paste0("TF", 1:20), paste0("G", 1:50)))
  b_b <- a_b; b_b[-(90:107)] <- rev(a_b[-(90:107)])
  z_band <- suppressMessages(noisyr_adjacency(list(a_b, b_b), warn.overlap = FALSE))
  expect_equal(z_band$n.edges, 0L)

  # G1/G15 HIGH: Truncated and full permutation & joint calibration sample over full universe n (not M!)
  a10 <- matrix(1:100, 10, 10, dimnames = list(paste0("TF", 1:10), paste0("G", 1:10)))
  p_full <- suppressMessages(noisyr_adjacency(list(a10, a10), calibration = "permutation", n.perm = 99L, seed = 30L, warn.overlap = FALSE))
  expect_lte(p_full$global.p.value, 0.05)
  expect_gt(p_full$n.edges, 0L)
  f_trunc_p <- fit_noisyr_adjacency(list(a10, a10), top.m = 10L, calibration = "permutation", n.perm = 99L, seed = 30L)
  expect_true(f_trunc_p$valid_domain$is_truncated)
  expect_lte(f_trunc_p$curves$global_p_value, 0.05)
  p_trunc <- suppressMessages(noisyr_adjacency(list(a10, a10), top.m = 10L, calibration = "permutation", n.perm = 99L, seed = 30L, warn.overlap = FALSE))
  expect_lte(p_trunc$global.p.value, 0.05)
  expect_gt(p_trunc$n.edges, 0L)
  j_trunc <- suppressMessages(noisyr_adjacency(list(a10, a10), top.m = 10L, calibration = "joint", n.perm = 99L, seed = 30L, warn.overlap = FALSE))
  expect_lte(j_trunc$global.p.value, 0.05)
  expect_gt(j_trunc$n.edges, 0L)
  # Truncated fit with top.m = 2 strictly respects valid_domain$k_max == 1
  f_tm2 <- fit_noisyr_adjacency(list(a10, a10), top.m = 2L)
  expect_equal(f_tm2$valid_domain$k_max, 1)
  expect_true(all(f_tm2$curves$grid.k <= f_tm2$valid_domain$k_max))
  # Fractional top.m rejected in streaming wrapper
  expect_error(
    noisyr_adjacency_streaming(lapply(list(a10, a10), stream_dense_blocks, symmetric = FALSE), top.m = 10.5),
    "integer >= 2"
  )

  # G6-G9 HIGH: Heavy ties (a[1:7] <- 2, rest 1) -> exact 7 supported edges across dense, reversed EL, streaming
  a_tie <- matrix(1, 20, 50, dimnames = list(paste0("TF", 1:20), paste0("G", 1:50)))
  a_tie[1:7] <- 2
  z_td <- suppressMessages(noisyr_adjacency(list(a_tie, a_tie), warn.overlap = FALSE))
  el_t <- expand.grid(from = rownames(a_tie), to = colnames(a_tie), stringsAsFactors = FALSE)
  el_t$weight <- as.numeric(a_tie)
  el_rev <- el_t[rev(seq_len(nrow(el_t))), ]
  z_te <- suppressMessages(noisyr_adjacency(list(el_rev, el_rev), symmetric = FALSE, warn.overlap = FALSE))
  z_ts <- suppressMessages(noisyr_adjacency_streaming(
    lapply(list(a_tie, a_tie), stream_dense_blocks, symmetric = FALSE),
    top.m = 60L, symmetric = FALSE, deduplicate = "exact", warn.overlap = FALSE
  ))
  expect_equal(z_td$n.edges, 7L)
  expect_true(all(z_td$selected.edges$support_n == 2L))
  expect_identical(z_td$selected.edges$from, z_te$selected.edges$from)
  expect_identical(z_td$selected.edges$to, z_te$selected.edges$to)
  expect_identical(z_td$selected.edges$from, z_ts$selected.edges$from)
  expect_identical(z_td$selected.edges$to, z_ts$selected.edges$to)

  # G10-G12 HIGH: Scalar n.total rejected under within_target; exclude.self=FALSE honored; out-of-universe rejected;
  # unnamed rectangular 3x4 == 12 edges; lower-tri forced symmetric dense == sparse (45); ntCMatrix works;
  # reordered symmetric star == 14 canonical edges; equal-mag +3/-3 duplicates order-invariant
  m_1t <- matrix(0, 10, 20, dimnames = list(paste0("TF", 1:10), paste0("G", 1:20)))
  m_1t[, 1] <- 1
  st_1t <- lapply(list(m_1t, m_1t), stream_dense_blocks, symmetric = FALSE)
  expect_error(
    noisyr_adjacency_streaming(st_1t, top.m = 50L, n.total = 200, null.model = "within_target", warn.overlap = FALSE),
    "grn_universe"
  )
  u2 <- grn_universe(c("A", "B"), c("A", "B"), symmetric = FALSE, exclude.self = FALSE)
  m2 <- matrix(1, 2, 2, dimnames = list(c("A", "B"), c("A", "B")))
  expect_equal(prepare_adjacency_edges(list(m2, m2), n.total = u2)$active.counts, c(4, 4))
  u_small <- grn_universe(c("A"), c("B"), symmetric = FALSE, n.total = 2)
  expect_error(prepare_adjacency_edges(list(m2, m2), n.total = u_small), "outside")
  m34 <- matrix(1:12, 3, 4)
  e34_d <- prepare_adjacency_edges(list(m34, m34), symmetric = FALSE)
  e34_s <- prepare_adjacency_edges_streaming(lapply(list(m34, m34), stream_dense_blocks, symmetric = FALSE), top.m = 20L, symmetric = FALSE)
  expect_equal(e34_d$active.counts, c(12, 12))
  expect_equal(e34_s$active.counts, c(12, 12))
  lt10 <- matrix(0, 10, 10); lt10[lower.tri(lt10)] <- seq_len(45)
  expect_equal(
    prepare_adjacency_edges(list(lt10, lt10), symmetric = TRUE)$active.counts,
    prepare_adjacency_edges(list(Matrix::Matrix(lt10, sparse = TRUE), Matrix::Matrix(lt10, sparse = TRUE)), symmetric = TRUE)$active.counts
  )
  ntm <- methods::as(Matrix::Matrix(lt10 > 0, sparse = TRUE), "nsparseMatrix")
  expect_equal(prepare_adjacency_edges(list(ntm, ntm), symmetric = TRUE)$active.counts, c(45, 45))
  star <- matrix(0, 15, 15, dimnames = list(paste0("G", 1:15), paste0("G", 1:15)))
  star[1, 2:15] <- 1; star[2:15, 1] <- 1
  star_perm <- star[, rev(colnames(star))]
  expect_equal(nrow(prepare_adjacency_edges(list(star_perm, star_perm), symmetric = TRUE)$edge.table), 14L)
  el_opp1 <- data.frame(from = c("A", "A", "B"), to = c("X", "X", "Y"), weight = c(3, -3, 1), stringsAsFactors = FALSE)
  el_opp2 <- data.frame(from = c("A", "A", "B"), to = c("X", "X", "Y"), weight = c(-3, 3, 1), stringsAsFactors = FALSE)
  expect_identical(
    prepare_adjacency_edges(list(el_opp1, el_opp1), weight.mode = "signed")$signs,
    prepare_adjacency_edges(list(el_opp2, el_opp2), weight.mode = "signed")$signs
  )

  # G13 HIGH: apply_edge_selection() preserves min.sign.agreement & rejects NA / unsupported full-only edges
  a_rp <- matrix(1:100, 10, 10, dimnames = list(paste0("TF", 1:10), paste0("G", 1:10)))
  a_rp[1, ] <- 1000
  b_rp <- a_rp; b_rp[1, 1] <- -1000
  f_rp <- fit_noisyr_adjacency(list(a_rp, a_rp, b_rp), weight.mode = "signed")
  s_rp <- select_edges(f_rp, full.adj = a_rp, min.sign.agreement = 1)
  s_rp2 <- apply_edge_selection(s_rp, a_rp)
  expect_identical(s_rp$n.edges, s_rp2$n.edges)
  expect_identical(s_rp$selected.edges, s_rp2$selected.edges)
  expect_error(select_edges(f_rp, min.sign.agreement = NA_real_), "min.sign.agreement")

  # A2 HIGH: keep.extra = TRUE preserves selected weight & namespaces colliding raw_weight; celloracle rejects pvalue-only
  tf_a2 <- tempfile(fileext = ".csv")
  on.exit(unlink(tf_a2), add = TRUE)
  utils::write.csv(data.frame(
    TF = "TF1", Gene = "G1", importance = 1, importance_x_rho = -2,
    coef_mean = -3, coef_abs = 4, score = -5, weight = 6, stringsAsFactors = FALSE
  ), tf_a2, row.names = FALSE)
  r_sc <- read_grn_edges(tf_a2, tool = "scenicplus", keep.extra = TRUE)
  r_co <- read_grn_edges(tf_a2, tool = "celloracle", keep.extra = TRUE)
  expect_equal(r_sc$weight, -2)
  expect_equal(r_sc$raw_weight, 6)
  expect_equal(r_co$weight, -3)
  tf_pv <- tempfile(fileext = ".csv")
  on.exit(unlink(tf_pv), add = TRUE)
  utils::write.csv(data.frame(source = "TF1", target = "G1", pvalue = 0.01), tf_pv, row.names = FALSE)
  expect_error(read_grn_edges(tf_pv, tool = "celloracle"), "missing a supported")

  # Multi-omic preserves direct TF-gene rows losslessly while dropping NA region_id from enhancer layers;
  # spatial blocks shared_coordinates vs independent_slides
  mo_na <- replicate(2, data.frame(from = c("TF1", "TF2"), to = c("G1", "G2"),
                                   region_id = c(NA_character_, "E1"), weight = c(5, 5), stringsAsFactors = FALSE),
                     simplify = FALSE)
  mo_out <- suppressMessages(noisyr_adjacency_multiomic(mo_na, warn.overlap = FALSE))
  expect_equal(mo_out$n_dropped_invalid, c(0L, 0L))
  expect_equal(mo_out$n_missing_region, c(1L, 1L))
  expect_equal(nrow(mo_out$tf_gene$edges$edge.table), 2L)
  expect_equal(nrow(mo_out$tf_region_gene$edges$edge.table), 1L)
  expect_false(any(grepl("::NA", mo_out$tf_region_gene$edges$edge.table$from, fixed = TRUE)))
  expect_error(
    split_spatial_blocks(cbind(1:4, 1:4), n.rep = 2L, groups = c(1, 2, 1, 2), buffer = 100,
                         group.scope = "shared_coordinates"),
    "emptied"
  )
  sp_ind <- split_spatial_blocks(cbind(1:4, 1:4), n.rep = 2L, groups = c(1, 2, 1, 2), buffer = 100,
                                 group.scope = "independent_slides", seed = 1L)
  expect_length(sp_ind, 2L)

  # R1 CRITICAL: Target-propensity-stratified regulator QC collapses sparse target-hub false positives!
  set.seed(612)
  hub_fp <- replicate(8, {
    nets <- replicate(3, {
      x <- matrix(0, 100, 1000)
      for (j in 1:20) x[sample.int(100, 40), j] <- 1
      Matrix::Matrix(x, sparse = TRUE)
    }, simplify = FALSE)
    sum(calculate_regulator_reproducibility(nets, n.perm = 199L, seed = 1L)$reproducible)
  })
  expect_lte(mean(hub_fp), 1.0)

  # R3 HIGH: Stored explicit sparse zeros == dense NA; 1e-14 scale & 1e12 offset sparse == dense 1.0
  s_z0 <- Matrix::sparseMatrix(i = 1:20, j = rep(1L, 20), x = c(0, rep(1, 19)), dims = c(20L, 1000L))
  qc_z0 <- calculate_regulator_reproducibility(rep(list(s_z0), 3), n.perm = 50L)
  expect_true(is.na(qc_z0$mean_similarity[1]))
  expect_false(qc_z0$reproducible[1])
  set.seed(11)
  base_m <- matrix(stats::rnorm(10 * 50), 10, 50)
  for (sc_m in list(base_m * 1e-14, base_m + 1e12)) {
    sp_m <- Matrix::Matrix(sc_m, sparse = TRUE)
    q_d <- calculate_regulator_reproducibility(list(sc_m, sc_m), center.targets = FALSE, calibrate.null = FALSE)
    q_s <- calculate_regulator_reproducibility(list(sp_m, sp_m), center.targets = FALSE, calibrate.null = FALSE)
    expect_equal(q_s$mean_similarity, q_d$mean_similarity, tolerance = 1e-9)
  }

  # R5 MEDIUM: Symmetrized cross-regulator null is replicate-order invariant; mc_min_p <= p_value
  set.seed(9)
  reps_r5 <- replicate(3, matrix(stats::rnorm(30 * 8), 30, 8), simplify = FALSE)
  q5_a <- calculate_regulator_reproducibility(reps_r5, null.method = "cross_regulator")
  q5_b <- calculate_regulator_reproducibility(reps_r5[c(2, 1, 3)], null.method = "cross_regulator")
  expect_equal(q5_a$p_value, q5_b$p_value, tolerance = 1e-12)
  q5_p <- calculate_regulator_reproducibility(reps_r5, n.perm = 30L)
  ok_p <- is.finite(q5_p$p_value)
  expect_true(all(q5_p$p_value[ok_p] >= q5_p$mc_min_p[ok_p] - 1e-12))

  # R6 & R7 HIGH: Unseeded infer_grn_replicates preserves RNGkind; named groups vector aligns by rownames!
  old_kind <- RNGkind()
  infer_grn_replicates(matrix(stats::rnorm(40), 20, 2), function(x) stats::cor(x),
                       n.rep = 2L, seed = NULL, include.full = TRUE)
  expect_identical(RNGkind(), old_kind)

  x_nm <- matrix(1:24, 12, 2, dimnames = list(paste0("c", 1:12), c("g1", "g2")))
  g_orig <- stats::setNames(rep(1:4, each = 3), rownames(x_nm))
  g_perm <- g_orig[c(1, 4, 7, 10, 2, 5, 8, 11, 3, 6, 9, 12)]
  f_nm <- split_cells_for_grn(x_nm, n.rep = 2L, groups = g_perm, seed = 5L)
  for (d in 1:4) {
    don_cells <- which(g_orig == d)
    in_folds <- which(vapply(f_nm, function(idx) any(don_cells %in% idx), logical(1)))
    expect_length(in_folds, 1L)
  }

  # P1: Positional seed argument order restored in streaming functions
  expect_identical(names(formals(prepare_adjacency_edges_streaming))[8L], "seed")
  expect_identical(names(formals(noisyr_adjacency_streaming))[19L], "seed")
})

test_that("Wave 6 release-gate: regulator R1/R3/adaptive, exact complement & saddlepoint, Curveball ergodicity & coherence, universe & streaming", {
  # 1. R3 HIGH: Sparse centered regulator QC with 1e8 / 1e12 offset agrees with dense!
  set.seed(111)
  base_m <- matrix(stats::rnorm(20 * 100), 20, 100,
                   dimnames = list(paste0("TF", 1:20), paste0("G", 1:100)))
  for (off in c(1e8, 1e12)) {
    m_off <- base_m + off
    s_off <- Matrix::Matrix(m_off, sparse = TRUE)
    qd <- calculate_regulator_reproducibility(list(m_off, m_off), center.targets = TRUE, calibrate.null = FALSE)
    qs <- calculate_regulator_reproducibility(list(s_off, s_off), center.targets = TRUE, calibrate.null = FALSE)
    expect_equal(qs$mean_similarity, qd$mean_similarity, tolerance = 1e-6)
    expect_true(all(qs$mean_similarity > 0.999))
  }

  # 2. R1 CRITICAL: Weighted target hubs (amp = 100), small nr = 9, and center.targets = FALSE all controlled!
  set.seed(202)
  # (a) Weighted target hubs: amplitude 100 on 20 targets at 40% occupancy, 1 elsewhere
  reps_wh <- replicate(3, {
    x <- matrix(0, 30, 1000, dimnames = list(paste0("TF", 1:30), paste0("G", 1:1000)))
    for (j in 1:20) x[sample.int(30, 12), j] <- 100
    for (j in 21:1000) x[sample.int(30, 12), j] <- 1
    Matrix::Matrix(x, sparse = TRUE)
  }, simplify = FALSE)
  qc_wh <- calculate_regulator_reproducibility(reps_wh, n.perm = 199L, seed = 1L)
  expect_lte(sum(qc_wh$reproducible), 2L)
  qc_wh_nc <- calculate_regulator_reproducibility(reps_wh, center.targets = FALSE, n.perm = 199L, seed = 1L)
  expect_lte(sum(qc_wh_nc$reproducible), 2L)

  # (b) Small regulator set nr = 9 with sparse target hubs
  reps_nr9 <- replicate(3, {
    x <- matrix(0, 9, 500, dimnames = list(paste0("TF", 1:9), paste0("G", 1:500)))
    for (j in 1:20) x[sample.int(9, 4), j] <- 10
    Matrix::Matrix(x, sparse = TRUE)
  }, simplify = FALSE)
  qc_nr9 <- calculate_regulator_reproducibility(reps_nr9, n.perm = 199L, seed = 1L)
  expect_lte(sum(qc_nr9$reproducible), 1L)

  # (c) Adaptive Besag-Clifford sequential permutation discovers planted TFs even when n.perm < nr / alpha
  set.seed(303)
  nr_a <- 200L; nc_a <- 400L
  reps_ad <- replicate(3, {
    i_idx <- sample.int(nr_a, 2000, replace = TRUE)
    j_idx <- sample.int(nc_a, 2000, replace = TRUE)
    Matrix::sparseMatrix(i = i_idx, j = j_idx, x = stats::rexp(2000), dims = c(nr_a, nc_a),
                         dimnames = list(paste0("TF", seq_len(nr_a)), paste0("G", seq_len(nc_a))))
  }, simplify = FALSE)
  # Plant 3 identical sparse TF profiles
  for (r in 2:3) reps_ad[[r]][1:3, ] <- reps_ad[[1]][1:3, ]
  qc_ad <- calculate_regulator_reproducibility(reps_ad, n.perm = 99L, adaptive.perm = TRUE,
                                               max.perm = 10000L, seed = 7L)
  expect_true(all(qc_ad$reproducible[1:3]))
  expect_lte(sum(qc_ad$reproducible[4:nr_a]), 1L)
  expect_true(all(c("min_bh_rank_attainable", "bh_resolution_adequate") %in% names(qc_ad)))

  # 3. Exact complementary DP & Lugannani-Rice saddlepoint continuity + method disclosure (k=1025 & signed k=257)
  k_u <- 1025L
  ranks_u <- matrix(as.double(seq_len(k_u)), nrow = k_u, ncol = 3L)
  signs_u <- matrix(1L, nrow = k_u, ncol = 3L)
  res_u <- .Call(noisyr:::.C_noisyr_topset_overlap_c, ranks_u, signs_u, as.double(k_u), 1.0, 2000.0, FALSE, TRUE)
  exact_lp_u <- 2 * stats::dhyper(k_u, k_u, 2000 - k_u, k_u, log = TRUE)
  expect_equal(res_u$log_cum_p[1, 1], exact_lp_u, tolerance = 1e-10)
  expect_identical(res_u$cum_p_method[1, 1], 2L) # exact_complement

  # Signed k = 257 identical replicates (a=128, b=129, N=2000): S_miss = 0 -> exact_complement!
  k_s <- 257L
  ranks_s <- matrix(as.double(seq_len(k_s)), nrow = k_s, ncol = 3L)
  signs_s <- matrix(rep(c(rep(1L, 128L), rep(-1L, 129L)), 3L), nrow = k_s, ncol = 3L)
  res_s <- .Call(noisyr:::.C_noisyr_topset_overlap_c, ranks_s, signs_s, as.double(k_s), 1.0, 2000.0, TRUE, TRUE)
  expect_identical(res_s$cum_p_method[1, 1], 2L)
  # Exact probability of matching all 128+ and 129- in 2 independent replicates = (lfactorial(128)+lfactorial(129)+lfactorial(2000-257)-lfactorial(2000)) * 2
  exact_lp_s <- 2 * (lfactorial(128) + lfactorial(129) + lfactorial(2000 - 257) - lfactorial(2000))
  expect_equal(res_s$log_cum_p[1, 1], exact_lp_s, tolerance = 1e-8)

  # True interior large sum (S_need = 2200 > 1024 && S_miss = 2800 > 1024): saddlepoint disclosed & accurate!
  n_rows_i <- 5300L
  ranks_int <- matrix(Inf, n_rows_i, 3L)
  ranks_int[1:2500, 1] <- as.double(1:2500)
  ranks_int[c(1:1100, 2501:3900), 2] <- as.double(1:2500)
  ranks_int[c(1:1100, 3901:5300), 3] <- as.double(1:2500)
  signs_int <- matrix(1L, n_rows_i, 3L)
  res_int <- .Call(noisyr:::.C_noisyr_topset_overlap_c, ranks_int, signs_int, c(1024.0, 2500.0), 1.0, 20000.0, FALSE, TRUE)
  expect_identical(res_int$cum_p_method[2, 1], 3L) # saddlepoint
  expect_true(is.finite(res_int$log_cum_p[2, 1]) && res_int$log_cum_p[2, 1] < -500)

  # 4. Fixed-degree Curveball ergodicity & coherent coupled replicate draws!
  # (a) Loopless directed 3-cycle: expected overlap = 1.5 (50/50 split between 0 and 3)
  cyc <- matrix(0, 3, 3, dimnames = list(paste0("G", 1:3), paste0("G", 1:3)))
  cyc[1, 2] <- cyc[2, 3] <- cyc[3, 1] <- 1
  e_cyc <- prepare_adjacency_edges(list(cyc, cyc), symmetric = FALSE)
  u_cyc <- calculate_edge_topset(e_cyc, grid.k = 3, delta = 0, null.model = "degree_preserving", n.perm = 400L, seed = 1L)
  expect_gt(u_cyc$n_accepted_swaps, 0)
  expect_false(u_cyc$chain_frozen)
  expect_equal(mean(u_cyc$null_cum_hits[, 1]), 1.5, tolerance = 0.25)
  expect_identical(u_cyc$null_cum_hits[, 1], u_cyc$null_cum_hits[, 2])

  # (b) Fully occupied 2x2 signed checkerboard: mixes between 0 and 4 (mean = 2.0)
  chk <- matrix(c(1, -1, -1, 1), 2, 2, dimnames = list(c("TF1", "TF2"), c("G1", "G2")))
  e_chk <- prepare_adjacency_edges(list(chk, chk), symmetric = FALSE, weight.mode = "signed")
  u_chk <- calculate_edge_topset(e_chk, grid.k = 4, delta = 0, null.model = "degree_preserving", n.perm = 400L, seed = 2L)
  expect_gt(u_chk$n_accepted_swaps, 0)
  expect_equal(mean(u_chk$null_cum_hits[, 1]), 2.0, tolerance = 0.35)
  expect_identical(u_chk$null_cum_hits[, 1], u_chk$null_cum_hits[, 2])

  # (c) Undirected signed K4 with positive perfect matching: mixes across 3 matchings (mean = 10/3 = 3.333)
  k4 <- matrix(-1, 4, 4, dimnames = list(paste0("V", 1:4), paste0("V", 1:4)))
  diag(k4) <- 0; k4[1, 2] <- k4[2, 1] <- k4[3, 4] <- k4[4, 3] <- 1
  e_k4 <- prepare_adjacency_edges(list(k4, k4), symmetric = TRUE, weight.mode = "signed")
  u_k4 <- calculate_edge_topset(e_k4, grid.k = 6, delta = 0, null.model = "degree_preserving", n.perm = 400L, seed = 3L)
  expect_gt(u_k4$n_accepted_swaps, 0)
  expect_equal(mean(u_k4$null_cum_hits[, 1]), 10 / 3, tolerance = 0.35)
  expect_identical(u_k4$null_cum_hits[, 1], u_k4$null_cum_hits[, 2])

  # (d) Undirected 3-vertex graph with 1 loop + 1 edge (exclude.self = FALSE): exact MH mixes 50/50 (mean = 1.0)
  lp3 <- matrix(0, 3, 3, dimnames = list(paste0("V", 1:3), paste0("V", 1:3)))
  lp3[1, 1] <- 1; lp3[2, 3] <- lp3[3, 2] <- 1
  u_lp3_univ <- grn_universe(paste0("V", 1:3), symmetric = TRUE, exclude.self = FALSE)
  e_lp3 <- prepare_adjacency_edges(list(lp3, lp3), symmetric = TRUE, n.total = u_lp3_univ)
  u_lp3 <- calculate_edge_topset(e_lp3, grid.k = 2, delta = 0, null.model = "degree_preserving", n.perm = 400L, seed = 4L)
  expect_gt(u_lp3$n_accepted_swaps, 0)
  expect_equal(mean(u_lp3$null_cum_hits[, 1]), 1.0, tolerance = 0.25)
  expect_identical(u_lp3$null_cum_hits[, 1], u_lp3$null_cum_hits[, 2])

  # (e) diag(4) coherent coupled reciprocal identity: 0% incompatible, cor == 1.0, mc_n_perm matches actual B!
  d4 <- diag(4); dimnames(d4) <- list(paste0("TF", 1:4), paste0("G", 1:4))
  e_d4 <- prepare_adjacency_edges(list(d4, d4), symmetric = FALSE)
  u_d4 <- calculate_edge_topset(e_d4, grid.k = 4, delta = 0, null.model = "degree_preserving", n.perm = 10L, seed = 1L)
  expect_identical(u_d4$mc_n_perm, 20L)
  expect_equal(u_d4$mc_min_p, 1 / 21)
  expect_identical(u_d4$null_cum_hits[, 1], u_d4$null_cum_hits[, 2])
  expect_true(all(u_d4$cum_p_method == "mcmc"))

  # 5. expected_degree + joint/permutation cleanly rejected; degree_preserving records calibration_method = "curveball_maxz"
  expect_error(
    fit_noisyr_adjacency(list(d4, d4), null.model = "expected_degree", calibration = "joint"),
    "expected_degree"
  )
  expect_error(
    fit_noisyr_adjacency(list(d4, d4), null.model = "expected_degree", calibration = "permutation"),
    "expected_degree"
  )
  fit_cb <- fit_noisyr_adjacency(list(d4, d4), null.model = "degree_preserving", calibration = "exact", n.perm = 50L, seed = 1L)
  expect_identical(fit_cb$calibration$method, "curveball_maxz")
  expect_identical(fit_cb$curves$calibration_method, "curveball_maxz")

  # 6. Exact 53-bit .sample_distinct_ids uniformity at 2^40 (all 256 residue classes populated!)
  set.seed(5)
  ids_40 <- noisyr:::.sample_distinct_ids(2^40, 10000L)
  expect_equal(length(unique(ids_40)), 10000L)
  expect_gt(length(unique(ids_40 %% 256)), 240L)

  # 7. Adaptive empty-prefix widening recovers delayed signal K = 39 from top.m = 2 and top.m = 10!
  a_del <- matrix(0, 20, 50, dimnames = list(paste0("TF", 1:20), paste0("G", 1:50)))
  a_del[1:40] <- 400:361
  b_del <- a_del
  b_del[1:5] <- 0
  b_del[41:45] <- 400:396
  res_full <- suppressMessages(noisyr_adjacency(list(a_del, b_del), top.m = NULL, warn.overlap = FALSE))
  res_m2   <- suppressMessages(noisyr_adjacency(list(a_del, b_del), top.m = 2L, warn.overlap = FALSE))
  res_m10  <- suppressMessages(noisyr_adjacency(list(a_del, b_del), top.m = 10L, warn.overlap = FALSE))
  expect_equal(res_m2$n.edges, res_full$n.edges)
  expect_equal(res_m10$n.edges, res_full$n.edges)
  expect_identical(res_m2$truncation_status, "complete")
  # Explicit tight budget reports budget_truncated_unresolved honestly
  res_cap <- suppressMessages(noisyr_adjacency(list(a_del, b_del), top.m = 10L, max.top.m = 10L, warn.overlap = FALSE))
  expect_identical(res_cap$truncation_status, "budget_truncated_unresolved")
  expect_identical(res_cap$status, "budget_truncated_unresolved")

  # 8. Representation-invariant universe validation & collision-free keys (embedded \r)
  m10 <- matrix(0, 10, 10, dimnames = list(paste0("TF", 1:10), paste0("G", 1:10)))
  m10[1:10, 1:4] <- seq_len(40)
  s10 <- Matrix::Matrix(m10, sparse = TRUE)
  expect_error(prepare_adjacency_edges(list(m10, m10), n.total = 60), "smaller")
  expect_error(prepare_adjacency_edges(list(s10, s10), n.total = 60), "smaller")
  expect_error(prepare_adjacency_edges(list(m10, m10), n.total = 100.5), "integer")
  expect_error(grn_universe(paste0("TF", 1:5), paste0("G", 1:5), n.total = 25.5), "integer")

  # Out-of-universe edge below top.m rejected consistently on BOTH dense and sparse!
  u_sub <- grn_universe(paste0("TF", 1:10), c(paste0("G", 1:3), paste0("Z", 1:10)), symmetric = FALSE)
  expect_error(prepare_adjacency_edges(list(m10, m10), top.m = 5L, n.total = u_sub), "outside")
  expect_error(prepare_adjacency_edges(list(s10, s10), top.m = 5L, n.total = u_sub), "outside")

  # full.adj with unrelated endpoints rejected in magnitude AND signed modes!
  repl_bad <- data.frame(from = paste0("other", 1:20), to = "Q", weight = 20:1, stringsAsFactors = FALSE)
  expect_error(
    suppressMessages(noisyr_adjacency(list(a_del, b_del), full.adj = repl_bad, warn.overlap = FALSE)),
    "outside"
  )

  # Embedded carriage-return endpoints never collide or fabricate endpoints
  df_cr <- data.frame(from = c("a\rb", "a"), to = c("c", "b\rc"), weight = c(10, 5), stringsAsFactors = FALSE)
  e_cr <- prepare_adjacency_edges(list(df_cr, df_cr), symmetric = FALSE)
  expect_equal(nrow(e_cr$edge.table), 2L)
  expect_identical(sort(e_cr$edge.table$from), sort(c("a\rb", "a")))
  expect_identical(sort(e_cr$edge.table$to), sort(c("c", "b\rc")))

  # Streaming buffer_approximate label & exact LSM deduplication over 70 small chunks
  src_lsm <- function(cb) {
    for (ci in 1:70) cb(paste0("TF", ci), paste0("G", 1:5), c(5, 4, 3, 2, 1))
    cb("TF1", "G1", -5)
  }
  e_buf <- prepare_adjacency_edges_streaming(list(src_lsm, src_lsm), top.m = 20L, weight.mode = "signed", deduplicate = "buffer")
  e_ex  <- prepare_adjacency_edges_streaming(list(src_lsm, src_lsm), top.m = 20L, weight.mode = "signed", deduplicate = "exact")
  expect_identical(e_buf$deduplication_mode, "buffer_approximate")
  expect_identical(e_ex$deduplication_mode, "exact")
  idx_tf1 <- which(e_ex$edge.table$from == "TF1" & e_ex$edge.table$to == "G1")
  expect_identical(e_ex$signs[idx_tf1, 1], 0L)
})

test_that("Wave 7 release-gate: regulator permutation R1/R3, nested Curveball G2, exact tails, streaming G10/G15, and Wave 7B features", {
  # 1. R1: Degree-matched distinct-R-tuple regulator-identity permutation
  # 1a. Counterexample A (signed target hubs, 0% and 50% negative): zero false positives
  set.seed(701)
  for (neg_p in c(0, 0.5)) {
    reps_pol <- replicate(3, {
      x <- matrix(0, 40, 200)
      for (j in 1:20) {
        idx <- sample.int(40, 16)
        sgn <- if (j <= round(20 * neg_p)) -1 else 1
        x[idx, j] <- sgn * (1 + runif(16, 0, 0.1))
      }
      Matrix::Matrix(x, sparse = TRUE)
    }, simplify = FALSE)
    qc_pol <- calculate_regulator_reproducibility(reps_pol, n.perm = 500L, seed = 1L)
    expect_equal(sum(qc_pol$reproducible), 0L)
  }

  # 1b. Counterexample B (tiny panel nr = 3, R = 3 -> M_exact = 6 < 20): insufficient_null_support
  set.seed(702)
  reps_3 <- replicate(3, {
    x <- matrix(0, 3, 200)
    for (j in 1:20) x[sample.int(3, 1), j] <- 1
    Matrix::Matrix(x, sparse = TRUE)
  }, simplify = FALSE)
  qc_3 <- calculate_regulator_reproducibility(reps_3, n.perm = 500L, seed = 1L)
  expect_true(all(qc_3$calibration_status == "insufficient_null_support"))
  expect_equal(sum(qc_3$reproducible), 0L)

  # 1c. Counterexample C (correlated 5-target blocks, centered & uncentered): calibrated null
  set.seed(703)
  reps_blk <- replicate(3, {
    x <- matrix(0, 50, 200)
    for (b in 0:5) {
      i_sel <- sample.int(50, 20)
      for (j in (b * 5 + 1):(b * 5 + 5)) x[i_sel, j] <- runif(20, 0.9, 1.1)
    }
    Matrix::Matrix(x, sparse = TRUE)
  }, simplify = FALSE)
  expect_equal(sum(calculate_regulator_reproducibility(reps_blk, center.targets = TRUE, n.perm = 500L, seed = 1L)$reproducible), 0L)
  expect_equal(sum(calculate_regulator_reproducibility(reps_blk, center.targets = FALSE, n.perm = 500L, seed = 1L)$reproducible), 0L)

  # 1d. Co-regulated 10-TF module power (exact degree-matched background with heavy decoys) + adaptive_perm + order invariance
  set.seed(704)
  reps_mod <- replicate(3, {
    x <- matrix(0, 100, 300)
    # Give every regulator exactly 8 random hits in the 20 shared decoy columns (heavy 100 in 1:5, 1 in 6:20)
    for (i in 1:100) {
      dj <- sample.int(20L, 8L)
      x[i, dj] <- ifelse(dj <= 5L, 100, 1)
    }
    x[1:10, 21:50] <- matrix(runif(300, 0.9, 1.1), 10, 30)
    # Give null background TFs (11..100) exact matching degree (30 + 8 = 38) so module is tested in exact degree group
    for (i in 11:100) x[i, sample(51:300, 30L)] <- runif(30, 0.9, 1.1)
    Matrix::Matrix(x, sparse = TRUE)
  }, simplify = FALSE)
  qc_mod <- calculate_regulator_reproducibility(reps_mod, n.perm = 199L, adaptive.perm = TRUE, max.perm = 3000L, seed = 7L)
  expect_gte(sum(qc_mod$reproducible[1:10]), 9L)
  expect_equal(sum(qc_mod$reproducible[11:100]), 0L)
  expect_true(isTRUE(attr(qc_mod, "adaptive_perm_applied")))
  expect_identical(attr(qc_mod, "adaptive_perm_reason"), "applied")
  expect_equal(qc_mod$min_attainable_p, pmax(qc_mod$mc_min_p, qc_mod$exact_min_p))
  qc_mod_rev <- calculate_regulator_reproducibility(rev(reps_mod), n.perm = 199L, adaptive.perm = TRUE, max.perm = 3000L, seed = 7L)
  expect_identical(qc_mod$mean_similarity, qc_mod_rev$mean_similarity)
  expect_identical(qc_mod$p_value, qc_mod_rev$p_value)

  # 2. R3: Sparse cancellation fix at 1 + 1e-10 * rnorm() with 1 zero row & 1e12 offset
  set.seed(705)
  m_tiny <- matrix(1 + 1e-10 * rnorm(600), 20, 30)
  m_tiny[20, ] <- 0
  qc_d10 <- calculate_regulator_reproducibility(rep(list(m_tiny), 3), n.perm = 500L, seed = 1L)
  qc_s10 <- calculate_regulator_reproducibility(rep(list(Matrix::Matrix(m_tiny, sparse = TRUE)), 3), n.perm = 500L, seed = 1L)
  expect_equal(sum(qc_d10$reproducible), 19L)
  expect_equal(sum(qc_s10$reproducible), 19L)
  expect_lt(max(abs(qc_d10$mean_similarity - qc_s10$mean_similarity), na.rm = TRUE), 1e-12)
  m_big <- matrix(rnorm(600), 20, 30) + 1e12
  qc_d12 <- calculate_regulator_reproducibility(rep(list(m_big), 3), n.perm = 500L, seed = 1L)
  qc_s12 <- calculate_regulator_reproducibility(rep(list(Matrix::Matrix(m_big, sparse = TRUE)), 3), n.perm = 500L, seed = 1L)
  expect_lt(max(abs(qc_d12$mean_similarity - qc_s12$mean_similarity), na.rm = TRUE), 1e-12)

  # 3. G2: Nested Multi-Shell Curveball — exact 12-state signed 3x3 stationary distribution ({0, 2, 3, 6})
  m_s3 <- diag(3) - matrix(c(0, 1, 0, 0, 0, 1, 1, 0, 0), 3, 3, byrow = TRUE)
  dimnames(m_s3) <- list(paste0("R", 1:3), paste0("T", 1:3))
  e_s3 <- prepare_adjacency_edges(list(m_s3, m_s3), symmetric = FALSE, weight.mode = "signed",
                                  n.total = grn_universe(paste0("R", 1:3), paste0("T", 1:3), exclude.self = FALSE))
  cb_s3 <- calculate_edge_topset(e_s3, delta = 0, grid.k = 6, null.model = "degree_preserving", n.perm = 1999L, seed = 1L)
  expect_false(isTRUE(cb_s3$chain_frozen))
  expect_gt(cb_s3$post_burnin_swaps, 0)
  h_s3 <- as.numeric(cb_s3$null_cum_hits[, 1])
  expect_equal(sort(unique(h_s3)), c(0, 2, 3, 6))
  prop_s3 <- as.numeric(table(factor(h_s3, levels = c(0, 2, 3, 6)))) / length(h_s3)
  expect_lt(max(abs(prop_s3 - c(3, 6, 2, 1) / 12)), 0.04)
  expect_identical(cb_s3$joint_coherence, "exact_across_replicates_and_grid")

  m_l3 <- diag(3)
  dimnames(m_l3) <- list(paste0("G", 1:3), paste0("G", 1:3))
  e_l3 <- prepare_adjacency_edges(list(m_l3, m_l3, m_l3), symmetric = TRUE,
                                  n.total = grn_universe(paste0("G", 1:3), symmetric = TRUE, exclude.self = FALSE))
  cb_l3 <- calculate_edge_topset(e_l3, delta = 0, grid.k = 3, null.model = "degree_preserving", n.perm = 399L, seed = 1L)
  expect_false(isTRUE(cb_l3$chain_frozen))
  expect_equal(sort(unique(as.numeric(cb_l3$null_cum_hits[, 1]))), c(0, 3, 6))

  # Zero cross-grid monotonicity inversions on nested tiers
  m_d5 <- diag(5:1)
  dimnames(m_d5) <- list(paste0("R", 1:5), paste0("T", 1:5))
  e_d5 <- prepare_adjacency_edges(list(m_d5, m_d5), symmetric = FALSE,
                                  n.total = grn_universe(paste0("R", 1:5), paste0("T", 1:5), exclude.self = FALSE))
  cb_d5 <- calculate_edge_topset(e_d5, delta = 0, grid.k = 2:5, null.model = "degree_preserving", n.perm = 200L, seed = 1L)
  cu_j1 <- cb_d5$null_cum_hits[, 1:4, drop = FALSE]
  expect_equal(sum(apply(cu_j1, 1L, function(v) any(diff(v) < 0))), 0L)

  # 4. Exact tails: signed spacing-2 lattice CC1 (1,202 strata -> p = 0.05006, never crosses 0.05!) & N = 5e15
  n_st <- 1202L
  # Each stratum has N=2 items: 1 '+' and 1 '-' in both replicates (H = 2*X - n_st, exact spacing h = 2)
  # 630 matching strata -> H_obs = 2 * 630 = 1260 out of 2 * 1202 = 2404
  sid_st <- rep(seq_len(n_st), each = 2L)
  rk_st <- matrix(1.0, nrow = 2L * n_st, ncol = 2L)
  sg_r1 <- rep(c(1L, -1L), times = n_st)
  sg_r2 <- sg_r1
  flip_idx <- (2L * 630L + 1L):(2L * n_st)
  sg_r2[flip_idx] <- -sg_r2[flip_idx]
  sg_st <- cbind(sg_r1, sg_r2)
  out_st <- .Call(noisyr:::.C_noisyr_topset_stratified_c, rk_st, sg_st, as.double(2L * n_st), 1.0,
                  sid_st, rep(2.0, n_st), TRUE, TRUE)
  p_exact_1202 <- stats::pbinom(629L, n_st, 0.5, lower.tail = FALSE)
  expect_gt(out_st$cum_p[1, 1], 0.05)
  expect_lt(abs(out_st$cum_p[1, 1] - p_exact_1202), 1e-4)

  # N = 5e15 signed exact (25 edges in rep 1 & rep 2: 12+, 13- with 24 hits -> exact falling-factorial log P)
  rk_big <- cbind(c(seq_len(25), Inf), c(seq_len(24), Inf, 25))
  sg_big <- cbind(c(rep(1L, 12L), rep(-1L, 13L), 0L), c(rep(1L, 12L), rep(-1L, 12L), 0L, -1L))
  out_big <- .Call(noisyr:::.C_noisyr_topset_overlap_c, rk_big, sg_big, 25.0, 1.0, 5e15, TRUE, TRUE)
  # Exact multivariate hypergeometric P(H >= 24 | N = 5e15, Mp = 12, Mn = 13, a = 12, b = 13):
  # H=25: 1 way; H=24: (12*1*(N-25) + 13*1*(N-25)) + 12*13 (sign swap) ways; total denominator = C(N,12)*C(N-12,13)
  N_big <- 5e15
  log_den <- sum(log(N_big - 0:24)) - lfactorial(12) - lfactorial(13)
  lp_ref_5e15 <- log(25 * (N_big - 25) + 12 * 13 + 1) - log_den
  expect_true(is.finite(out_big$log_cum_p[1, 1]))
  expect_lt(abs(out_big$log_cum_p[1, 1] - lp_ref_5e15), 1e-10)

  # 5. G10 floor-tie sign preservation & G15 3-state truncation_status + max.top.m validation + edge-list union check
  src_g10 <- function(cb) {
    cb(c("a", "b", "c"), c("x", "x", "x"), c(5, 1, 0.5))
    cb("a", "x", -1)
  }
  e_g10 <- prepare_adjacency_edges_streaming(list(src_g10, src_g10), top.m = 2L, weight.mode = "signed", deduplicate = "buffer")
  expect_identical(e_g10$signs[e_g10$edge.table$from == "a", 1], 1L)

  expect_error(noisyr_adjacency(list(m_d5, m_d5), top.m = 10L, max.top.m = 5L), "max.top.m")
  expect_error(noisyr_adjacency_streaming(list(src_g10, src_g10), top.m = 10L, max.top.m = 5L), "max.top.m")

  # Disjoint 5-edge lists with n.total = 5 rejected BEFORE top.m = 2 truncation!
  df_u1 <- data.frame(from = paste0("A", 1:5), to = "G1", weight = 5:1, stringsAsFactors = FALSE)
  df_u2 <- data.frame(from = paste0("B", 1:5), to = "G1", weight = 5:1, stringsAsFactors = FALSE)
  expect_error(prepare_adjacency_edges(list(df_u1, df_u2), top.m = 2L, n.total = 5), "smaller")

  # heuristic_early_stop vs complete (strong top-5 prefix + independent noise tail beyond top.m = 20)
  set.seed(708)
  a_es1 <- matrix(runif(400, 0.01, 1.0), 20, 20, dimnames = list(paste0("TF", 1:20), paste0("G", 1:20)))
  a_es2 <- matrix(runif(400, 0.01, 1.0), 20, 20, dimnames = list(paste0("TF", 1:20), paste0("G", 1:20)))
  diag(a_es1) <- 0; diag(a_es2) <- 0
  a_es1[1:5, 19] <- 100:96; a_es2[1:5, 19] <- 100:96
  res_es <- suppressMessages(noisyr_adjacency(list(a_es1, a_es2), top.m = 20L, max.top.m = 20L, delta = 0, warn.overlap = FALSE))
  expect_identical(res_es$truncation_status, "heuristic_early_stop")

  # 6. Wave 7B: split_hierarchical_folds, split_spatial_blocks leave.one.slide.out + diagnostics, lossless multiomic
  meta_h <- data.frame(
    donor = rep(paste0("D", 1:6), each = 10),
    cell_type = rep(rep(c("T", "B"), each = 5), 6),
    stringsAsFactors = FALSE
  )
  hf_d <- split_hierarchical_folds(meta_h, donor.col = "donor", strata.col = "cell_type", n.rep = 3L, split.level = "donor", seed = 1L)
  expect_identical(attr(hf_d, "split_level"), "donor")
  expect_equal(length(unique(unlist(attr(hf_d, "donors_per_fold")))), 6L)
  expect_equal(sum(lengths(attr(hf_d, "donors_per_fold"))), 6L)
  expect_error(split_hierarchical_folds(meta_h, donor.col = "donor", n.rep = 8L, split.level = "donor"), "unique donors")
  hf_t <- split_hierarchical_folds(meta_h, donor.col = "donor", strata.col = "cell_type", n.rep = 4L, split.level = "technical", seed = 1L)
  expect_identical(attr(hf_t, "split_level"), "technical")
  expect_true(nzchar(attr(hf_t, "provenance_note")))

  set.seed(706)
  coords_7b <- cbind(x = runif(120, 0, 100), y = runif(120, 0, 100))
  sp_buf <- split_spatial_blocks(coords_7b, n.rep = 3L, buffer = 5, seed = 1L)
  expect_gt(attr(sp_buf, "min_cross_fold_dist"), 5)
  expect_equal(attr(sp_buf, "n_excluded"), length(attr(sp_buf, "excluded")))
  slides_7b <- rep(c("SlideA", "SlideB", "SlideC"), each = 40)
  sp_loso <- split_spatial_blocks(coords_7b, groups = slides_7b, leave.one.slide.out = TRUE)
  expect_length(sp_loso, 3L)
  expect_identical(attr(sp_loso, "slide_names"), c("SlideA", "SlideB", "SlideC"))
  expect_true(is.infinite(attr(sp_loso, "min_cross_fold_dist")))

  # Multiomic mixed provenance + collision-free \x1f keys
  mo_mix <- list(
    data.frame(from = c("TF\x1f1", "TF1", "TF2"), to = c("G1", "G2", "G3"),
               region_id = c("R1", "\x1fR1", NA_character_), weight = c(10, 9, 8),
               regulator_region_score = c(5, 4, NA_real_), stringsAsFactors = FALSE),
    data.frame(from = c("TF\x1f1", "TF1", "TF2"), to = c("G1", "G2", "G3"),
               region_id = c("R1", "\x1fR1", NA_character_), weight = c(10, 9, 8),
               stringsAsFactors = FALSE)
  )
  mo_mres <- suppressMessages(noisyr_adjacency_multiomic(mo_mix, warn.overlap = FALSE))
  expect_identical(mo_mres$weight_provenance$tf_region, "mixed")
  expect_identical(mo_mres$weight_provenance$region_gene, "inherited_from_weight")
  expect_equal(nrow(mo_mres$tf_gene$edges$edge.table), 3L)
  expect_equal(nrow(mo_mres$tf_region_gene$edges$edge.table), 2L)
  expect_true(is.data.frame(mo_mres$modality_availability))
})

test_that("Wave 8 release-gate hardening: S_P^R regulator null, complete Curveball, mixed-lattice exactness, large-N unsigned, typed multiomic, spatial offset", {
  # 1. Regulator QC: common-support self-exclusion (1 - diag(30) cosine -> p = 1.0, 0/30 discoveries!)
  m_self <- 1 - diag(30)
  dimnames(m_self) <- list(paste0("G", 1:30), paste0("G", 1:30))
  qc_self <- calculate_regulator_reproducibility(
    rep(list(m_self), 3), method = "cosine", center.targets = FALSE, exclude.self = TRUE, seed = 1L
  )
  expect_equal(sum(qc_self$reproducible), 0L)
  expect_true(all(abs(qc_self$mean_similarity - 1) < 1e-12))
  expect_true(all(qc_self$p_value == 1))

  # 2. Regulator QC: name-reversal invariance (R001..R500 vs R500..R001)
  set.seed(417)
  mu_m <- stats::rnorm(40)
  ad_nm <- replicate(3, rbind(matrix(stats::rnorm(300 * 40), 300), matrix(mu_m, 200, 40, byrow = TRUE)), simplify = FALSE)
  ids_fwd <- sprintf("R%03d", 1:500)
  ad_fwd <- lapply(ad_nm, function(x) { rownames(x) <- ids_fwd; colnames(x) <- paste0("T", 1:40); x })
  ad_rev <- lapply(ad_nm, function(x) { rownames(x) <- rev(ids_fwd); colnames(x) <- paste0("T", 1:40); x })
  qc_fwd <- calculate_regulator_reproducibility(ad_fwd, n.perm = 199L, seed = 1L)
  qc_rev <- calculate_regulator_reproducibility(ad_rev, n.perm = 199L, seed = 1L)
  expect_equal(qc_fwd$mean_similarity, qc_rev$mean_similarity, tolerance = 1e-12)
  expect_identical(qc_fwd$p_value, qc_rev$p_value)
  expect_identical(qc_fwd$q_value, qc_rev$q_value)
  expect_identical(qc_fwd$reproducible, qc_rev$reproducible)

  # 3. Regulator QC: diag(10) replicate-order & dense==sparse invariance + exact S_P^R enumeration
  d10 <- diag(10)
  reps_d10 <- list(d10, d10[c(2:10, 1), ], d10[c(3:10, 1, 2), ])
  reps_s10 <- lapply(reps_d10, Matrix::Matrix, sparse = TRUE)
  q_d10 <- calculate_regulator_reproducibility(reps_d10, n.perm = 1000L, seed = 1L)
  q_d10_rev <- calculate_regulator_reproducibility(rev(reps_d10), n.perm = 1000L, seed = 1L)
  q_s10 <- calculate_regulator_reproducibility(reps_s10, n.perm = 1000L, seed = 1L)
  expect_equal(q_d10$mean_similarity, q_d10_rev$mean_similarity, tolerance = 1e-12)
  expect_identical(q_d10$p_value, q_d10_rev$p_value)
  expect_equal(q_d10$mean_similarity, q_s10$mean_similarity, tolerance = 1e-12)
  expect_identical(q_d10$p_value, q_s10$p_value)
  expect_identical(q_d10$perm_method, rep("exact_enumeration", 10L))
  # Also verify fixed_mc (n.perm = 500 < 10^3) is strictly replicate-order & dense==sparse invariant!
  q_d10_mc <- calculate_regulator_reproducibility(reps_d10, n.perm = 500L, seed = 1L)
  q_d10_mc_rev <- calculate_regulator_reproducibility(rev(reps_d10), n.perm = 500L, seed = 1L)
  q_s10_mc <- calculate_regulator_reproducibility(reps_s10, n.perm = 500L, seed = 1L)
  expect_identical(q_d10_mc$p_value, q_d10_mc_rev$p_value)
  expect_identical(q_d10_mc$p_value, q_s10_mc$p_value)

  # Exact S_P^R group enumeration on nr = 6, R = 3 (6^3 = 216 ordered triples with replacement)
  set.seed(801)
  r6 <- replicate(3, matrix(stats::rnorm(6 * 30), 6, 30,
                            dimnames = list(paste0("R", 1:6), paste0("T", 1:30))), simplify = FALSE)
  q6 <- calculate_regulator_reproducibility(r6, center.targets = FALSE, adaptive.perm = TRUE, max.perm = 5000L, seed = 1L)
  expect_true(all(q6$perm_method == "exact_enumeration"))
  expect_true(all(q6$n_null_pairs == 216L))
  expect_equal(q6$exact_min_p, rep(1 / 216, 6), tolerance = 1e-12)
  expect_false(isTRUE(attr(q6, "adaptive_perm_applied")))
  expect_identical(attr(q6, "adaptive_perm_reason"), "exact_enumeration_used")
  # Verify exact p-values match brute-force 216-triple enumeration in R
  U6 <- lapply(r6, function(m) {
    mc <- sweep(m, 1L, rowMeans(m), "-")
    sweep(mc, 1L, sqrt(rowSums(mc^2)), "/")
  })
  C12 <- tcrossprod(U6[[1]], U6[[2]])
  C13 <- tcrossprod(U6[[1]], U6[[3]])
  C23 <- tcrossprod(U6[[2]], U6[[3]])
  grid3 <- expand.grid(i = 1:6, j = 1:6, k = 1:6)
  null_s <- (C12[cbind(grid3$i, grid3$j)] + C13[cbind(grid3$i, grid3$k)] + C23[cbind(grid3$j, grid3$k)]) / 3
  obs_s <- (diag(C12) + diag(C13) + diag(C23)) / 3
  p_ref6 <- vapply(obs_s, function(o) mean(null_s >= o - 1e-12), numeric(1))
  expect_equal(q6$p_value, unname(p_ref6), tolerance = 1e-12)

  # Gap-aware disjoint degree strata: 5 high-degree (25/30 hot targets in 1000) + 95 low-degree (2/30) -> 0 hub FPs
  set.seed(802)
  reps_het <- replicate(3, {
    x <- matrix(0, 100, 1000, dimnames = list(paste0("TF", 1:100), paste0("G", 1:1000)))
    for (i in 1:5) x[i, sample.int(30, 25)] <- 1
    for (i in 6:100) x[i, sample.int(30, 2)] <- 1
    Matrix::Matrix(x, sparse = TRUE)
  }, simplify = FALSE)
  q_het <- calculate_regulator_reproducibility(reps_het, n.perm = 500L, seed = 1L)
  expect_gte(attr(q_het, "n_degree_strata"), 2L)
  expect_equal(sum(q_het$reproducible[1:5]), 0L)

  # 4. Complete Curveball moves: A (col-pair H_core), U (loopy signed), F (5-vertex simple signed),
  #    25-cycle (> 24 ceiling removed), and > 250 classes (uint16_t ceiling raised to 4096)
  run_cb <- function(x, k = sum(x != 0), sy = FALSE, ex = TRUE, B = 599L) {
    dimnames(x) <- list(
      paste0("r", seq_len(nrow(x))),
      if (sy) paste0("r", seq_len(ncol(x))) else paste0("c", seq_len(ncol(x)))
    )
    u <- grn_universe(rownames(x), colnames(x), symmetric = sy, exclude.self = ex)
    e <- prepare_adjacency_edges(list(x, x), symmetric = sy, n.total = u,
                                 weight.mode = if (any(x < 0)) "signed" else "magnitude")
    calculate_edge_topset(e, grid.k = k, delta = 0, sign.aware = any(x < 0),
                          null.model = "degree_preserving", n.perm = B, seed = 1L)
  }
  A_m <- matrix(c(0, 0, -1, 0, -1, 1, 0, 1, 0), 3, byrow = TRUE)
  cb_A <- run_cb(A_m, B = 799L)
  expect_false(isTRUE(cb_A$chain_frozen))
  expect_equal(sort(unique(as.numeric(cb_A$null_cum_hits[, 1]))), c(0, 4))
  expect_true(all(c("col_hcore", "dir_3rot") %in% names(cb_A$n_accepted_by_move)))

  U_m <- matrix(c(0, 1, -1, 1, 0, -1, -1, -1, 1), 3)
  cb_U <- run_cb(U_m, k = 4, sy = TRUE, ex = FALSE, B = 799L)
  expect_false(isTRUE(cb_U$chain_frozen))
  expect_gt(length(unique(as.numeric(cb_U$null_cum_hits[, 1]))), 1L)

  F_m <- matrix(0, 5, 5)
  F_m[lower.tri(F_m)] <- c(0, 0, -1, 0, 0, 1, -1, 0, 1, -1)
  cb_F <- run_cb(F_m + t(F_m), k = 5, sy = TRUE, ex = TRUE, B = 799L)
  expect_false(isTRUE(cb_F$chain_frozen))
  expect_gt(length(unique(as.numeric(cb_F$null_cum_hits[, 1]))), 1L)

  # 25-cycle (> 24 fixed buffer limit eliminated!)
  n25 <- 25L
  C25 <- diag(n25) - diag(n25)[c(2:n25, 1L), ]
  cb_25 <- run_cb(C25, k = 50, sy = FALSE, ex = FALSE, B = 199L)
  expect_false(isTRUE(cb_25$chain_frozen))
  expect_gt(cb_25$post_burnin_swaps, 0)

  # > 250 tier classes (uint16_t up to 4096 classes!): both singleton-tier matrix (1:200) and multi-edge non-frozen grid
  M252 <- matrix(1:200, 10, 20, dimnames = list(letters[1:10], LETTERS[1:20]))
  e252 <- prepare_adjacency_edges(list(M252, M252), weight.mode = "signed", symmetric = FALSE)
  cb_252 <- calculate_edge_topset(e252, grid.k = 1:126, delta = 0, null.model = "degree_preserving", n.perm = 20L, seed = 1L)
  expect_gt(cb_252$n_tier_classes, 250L)

  set.seed(804)
  M260 <- matrix(sample(c(-400:-1, 1:400)), 20, 40, dimnames = list(paste0("R", 1:20), paste0("C", 1:40)))
  e260 <- prepare_adjacency_edges(list(M260, M260), weight.mode = "signed", symmetric = FALSE)
  cb_260 <- calculate_edge_topset(e260, grid.k = seq(4L, 520L, by = 4L), delta = 0,
                                  null.model = "degree_preserving", n.perm = 20L, seed = 1L)
  expect_gt(cb_260$n_tier_classes, 250L)
  expect_false(isTRUE(cb_260$chain_frozen))

  # 5. Mixed-lattice signed stratified saddlepoint (1,470 even + 2 odd strata -> exact ~0.0504 > 0.05!)
  n_even <- 1470L; n_odd <- 2L
  sid_ml <- c(rep(seq_len(n_even), each = 2L), rep(n_even + seq_len(n_odd), each = 3L))
  rk_ml <- matrix(1.0, nrow = length(sid_ml), ncol = 2L)
  # Even strata: N=2, (1+, 1-) each -> H in {0, 2}; match 766 of 1470
  ev_s1 <- rep(c(1L, -1L), times = n_even)
  ev_s2 <- ev_s1
  ev_s2[(2L * 766L + 1L):(2L * n_even)] <- -ev_s2[(2L * 766L + 1L):(2L * n_even)]
  # Odd strata: N=3, (1+, 1-, 1 empty) -> 6 perms: H=0 (3), H=1 (2), H=2 (1)
  rk_ml[(2L * n_even + 1L):length(sid_ml), 1] <- rep(c(1.0, 1.0, Inf), times = n_odd)
  rk_ml[(2L * n_even + 1L):length(sid_ml), 2] <- rep(c(1.0, Inf, 1.0), times = n_odd)
  od_s1 <- rep(c(1L, -1L, 0L), times = n_odd)
  od_s2 <- rep(c(1L, 0L, -1L), times = n_odd) # H_odd_obs = 1 per odd stratum -> 2 total -> H_obs = 2*766 + 2 = 1534
  sg_ml <- cbind(c(ev_s1, od_s1), c(ev_s2, od_s2))
  out_ml <- .Call(noisyr:::.C_noisyr_topset_stratified_c, rk_ml, sg_ml, as.double(length(sid_ml)), 1.0,
                  sid_ml, c(rep(2.0, n_even), rep(3.0, n_odd)), TRUE, TRUE)
  p_one <- c(3, 2, 1) / 6
  p_odd2 <- as.numeric(stats::convolve(p_one, rev(p_one), type = "open"))
  h_obs_ml <- 2L * 766L + 2L
  p_ex_ml <- sum(vapply(0:4, function(ho) {
    need_ev <- ceiling((h_obs_ml - ho) / 2)
    p_odd2[ho + 1L] * stats::pbinom(need_ev - 1L, n_even, 0.5, lower.tail = FALSE)
  }, numeric(1)))
  expect_gt(p_ex_ml, 0.05)
  expect_gt(out_ml$cum_p[1, 1], 0.05)
  expect_lt(abs(out_ml$cum_p[1, 1] - p_ex_ml), 1e-4)

  # 6. Large-universe unsigned exact tail beyond 4,096 draws (k = 4,097, M = 1, N = 5e15)
  k4097 <- 4097L
  N5e15 <- 5e15
  df_4097 <- data.frame(from = "a", to = paste0("b", seq_len(k4097)), weight = rev(seq_len(k4097)), stringsAsFactors = FALSE)
  e_4097 <- prepare_adjacency_edges(list(df_4097, df_4097[1L, , drop = FALSE]), n.total = N5e15)
  z_4097 <- calculate_edge_topset(e_4097, grid.k = k4097, delta = 0)
  expect_lt(max(abs(z_4097$log_cum_p[1, ] - log(k4097 / N5e15))), 1e-11)

  # 7. Multiomic typed identity, per-edge mixed provenance & factor sign preservation
  mo_t <- data.frame(
    from = paste0("TF", 1:10), to = paste0("G", 1:10),
    region_id = c(paste0("TF", 1:5), paste0("G", 6:10)),
    weight = factor(-10:-1),
    regulator_region_score = c(100, rep(NA_real_, 9)),
    region_target_score = c(NA_real_, 2:10),
    stringsAsFactors = FALSE
  )
  mo_r <- suppressMessages(noisyr_adjacency_multiomic(list(mo_t, mo_t), weight.mode = "signed", warn.overlap = FALSE))
  expect_equal(mo_r$tf_region$edges$active.counts[1], 10L)
  expect_equal(mo_r$region_gene$edges$active.counts[1], 10L)
  expect_identical(mo_r$weight_provenance$tf_region, "mixed")
  expect_identical(mo_r$weight_provenance$region_gene, "mixed")
  expect_equal(mo_r$score_provenance_counts$n_explicit, c(2L, 18L))
  expect_true(all(mo_r$tf_gene$edges$signs[, 1] == -1L))
  mo_bad <- mo_t; mo_bad$weight <- factor(paste0("bad", 1:10))
  expect_error(noisyr_adjacency_multiomic(list(mo_bad, mo_bad)), "non-numeric")

  # 8. Hierarchical & spatial fold validation + 1e9 translated-coordinate stability
  expect_error(split_hierarchical_folds(data.frame(d = letters[1:6]), "d", n.rep = 2.9, split.level = "technical"), "integer")
  hf_1 <- split_hierarchical_folds(data.frame(d = letters[1:6]), "d", n.rep = 2L, split.level = "technical", seed = 4L)
  expect_equal(attr(hf_1, "n_donors_shared_across_folds"), 0L)
  expect_true(grepl("0/6 donors observed", attr(hf_1, "provenance_note"), fixed = TRUE))

  coords_1e9 <- cbind(1e9 + 0:3, rep(1e9, 4))
  sp_1e9 <- split_spatial_blocks(coords_1e9, n.rep = 2L, groups = c("a", "a", "b", "b"), buffer = 0.5, seed = 5L)
  expect_equal(attr(sp_1e9, "min_cross_fold_dist"), 1, tolerance = 1e-10)
  expect_error(split_spatial_blocks(cbind(1:4, 0), groups = c("", "a", "a", "b"), leave.one.slide.out = TRUE), "empty or whitespace")
  expect_error(split_spatial_blocks(cbind(1:6, 0), n.rep = 2.5), "integer")
})

test_that("Wave 9: exact degree-group regulator QC, watched Curveball, parity-split saddlepoint, universe/provenance/log-p", {
  skip_if_not_installed("Matrix")

  # 1. Exact per-replicate degree-conditioned null eliminates 25-vs-15 and 1-vs-19 hot-target-pool FDR inflation
  set.seed(901)
  make_deg_pool <- function(degs, n_t = 200L, pool = 40L, R = 3L) {
    nr <- length(degs)
    lapply(seq_len(R), function(r) {
      m <- matrix(0, nr, n_t, dimnames = list(paste0("R", seq_len(nr)), paste0("G", seq_len(n_t))))
      for (i in seq_len(nr)) {
        idx <- sample(seq_len(pool), degs[i])
        m[i, idx] <- stats::runif(degs[i], 0.5, 1.5)
      }
      Matrix::Matrix(m, sparse = TRUE)
    })
  }
  reps_25_15 <- make_deg_pool(c(rep(25L, 12L), rep(15L, 12L)), n_t = 200L, pool = 40L, R = 3L)
  qc_25_15 <- calculate_regulator_reproducibility(reps_25_15, method = "cosine", center.targets = FALSE,
                                                  similarity.threshold = 0.2, n.perm = 300L, seed = 1L)
  expect_equal(sum(qc_25_15$reproducible), 0L)

  # 1 vs 19 (saturated vs sparse): exact degree classes keep 0 false discoveries
  set.seed(902)
  reps_1_19 <- lapply(1:3, function(r) {
    m <- matrix(0, 20, 20, dimnames = list(paste0("G", 1:20), paste0("G", 1:20)))
    for (i in 1:10) {
      elig <- setdiff(1:20, i)
      m[i, elig] <- stats::runif(length(elig), 1, 2)
    }
    for (i in 11:20) {
      elig <- setdiff(1:20, i)
      m[i, sample(elig, 1L)] <- stats::runif(1L, 1, 2)
    }
    Matrix::Matrix(m, sparse = TRUE)
  })
  qc_1_19 <- calculate_regulator_reproducibility(reps_1_19, method = "cosine", center.targets = FALSE,
                                                 similarity.threshold = 0.2, n.perm = 300L, seed = 2L)
  expect_equal(sum(qc_1_19$reproducible), 0L)

  # 2. Sparse 1-coordinate cosine parity (1 - diag(3)) == dense (0/3 discoveries, p = 1)
  m3 <- 1 - diag(3)
  dimnames(m3) <- list(paste0("G", 1:3), paste0("G", 1:3))
  qc_c_d <- calculate_regulator_reproducibility(list(m3, m3), method = "cosine", center.targets = FALSE,
                                                exclude.self = TRUE, similarity.threshold = 0.1, n.perm = 100L, seed = 1L)
  qc_c_s <- calculate_regulator_reproducibility(list(Matrix::Matrix(m3, sparse = TRUE), Matrix::Matrix(m3, sparse = TRUE)),
                                                method = "cosine", center.targets = FALSE,
                                                exclude.self = TRUE, similarity.threshold = 0.1, n.perm = 100L, seed = 1L)
  expect_equal(qc_c_s$p_value, qc_c_d$p_value, tolerance = 1e-12)
  expect_equal(sum(qc_c_s$reproducible), 0L)

  # 3. Exact common-support Spearman removes 20/20 self-excluded rank-shift phantom discoveries
  m_sp20 <- matrix(1:20, 20, 20, byrow = TRUE, dimnames = list(paste0("G", 1:20), paste0("G", 1:20)))
  qc_sp20 <- calculate_regulator_reproducibility(list(m_sp20, m_sp20), method = "spearman",
                                                 center.targets = FALSE, exclude.self = TRUE,
                                                 similarity.threshold = 0.1, n.perm = 200L, seed = 1L)
  expect_equal(sum(qc_sp20$reproducible), 0L)
  expect_true(all(qc_sp20$p_value == 1))

  # 4. Exact IEEE-754 replicate-reversal invariance under 1e-13 perturbations (dense & sparse)
  set.seed(904)
  m_p1 <- matrix(1 + sample(1:20, 400, replace = TRUE) * 1e-13, 20, 20,
                 dimnames = list(paste0("G", 1:20), paste0("G", 1:20)))
  m_p2 <- matrix(1 + sample(1:20, 400, replace = TRUE) * 1e-13, 20, 20,
                 dimnames = list(paste0("G", 1:20), paste0("G", 1:20)))
  qc_rev_a <- calculate_regulator_reproducibility(list(m_p1, m_p2), method = "pearson", n.perm = 200L, seed = 7L)
  qc_rev_b <- calculate_regulator_reproducibility(list(m_p2, m_p1), method = "pearson", n.perm = 200L, seed = 7L)
  expect_identical(qc_rev_a$p_value, qc_rev_b$p_value)
  expect_identical(qc_rev_a$q_value, qc_rev_b$q_value)

  # Continuous-degree hot-target-pool null: 0 false discoveries & honest restriction where exact support < 20
  set.seed(903)
  reps_cont <- make_deg_pool(sample(15:35, 100L, replace = TRUE), n_t = 300L, pool = 40L, R = 3L)
  qc_cont <- calculate_regulator_reproducibility(reps_cont, method = "cosine", center.targets = FALSE,
                                                 similarity.threshold = 0.2, n.perm = 300L, seed = 3L)
  expect_equal(sum(qc_cont$reproducible), 0L)

  # 5. Watched Auxiliary-State Curveball: Astra's exact 4x4 exclude.self = TRUE & 4-vertex undirected loopy
  M4_ex <- rbind(
    c( 0,  1, 0, 1),
    c( 0,  0, 1, 0),
    c(-1,  0, 0, 0),
    c( 1, -1, 1, 0)
  )
  dimnames(M4_ex) <- list(LETTERS[1:4], LETTERS[1:4])
  u4_ex <- grn_universe(LETTERS[1:4], LETTERS[1:4], symmetric = FALSE, exclude.self = TRUE)
  e4_ex <- prepare_adjacency_edges(list(M4_ex, M4_ex), weight.mode = "signed", n.total = u4_ex)
  cb4_ex <- calculate_edge_topset(e4_ex, grid.k = 7, delta = 0, sign.aware = TRUE,
                                  null.model = "degree_preserving", n.perm = 1000L, seed = 9L)
  expect_false(isTRUE(cb4_ex$chain_frozen))
  expect_gt(cb4_ex$n_aux_excursions, 0)
  h4 <- as.numeric(cb4_ex$null_cum_hits[, 1])
  expect_equal(sort(unique(h4)), c(2, 5, 7))
  expect_equal(mean(h4 == 2), 4 / 9, tolerance = 0.06)
  expect_equal(mean(h4 == 5), 2 / 9, tolerance = 0.06)
  expect_equal(mean(h4 == 7), 3 / 9, tolerance = 0.06)

  # 4-vertex undirected loopy signed counterexample
  M4_lp <- matrix(c(
    1,  1, -1,  0,
    1,  0,  0, -1,
   -1,  0,  1,  0,
    0, -1,  0, -1
  ), 4, 4, byrow = TRUE, dimnames = list(paste0("V", 1:4), paste0("V", 1:4)))
  u4_lp <- grn_universe(paste0("V", 1:4), symmetric = TRUE, exclude.self = FALSE)
  e4_lp <- prepare_adjacency_edges(list(M4_lp, M4_lp), weight.mode = "signed", n.total = u4_lp)
  cb4_lp <- calculate_edge_topset(e4_lp, grid.k = 6, delta = 0, sign.aware = TRUE,
                                  null.model = "degree_preserving", n.perm = 500L, seed = 11L)
  expect_false(isTRUE(cb4_lp$chain_frozen))
  expect_gt(length(unique(as.numeric(cb4_lp$null_cum_hits[, 1]))), 1L)

  # 6. Universal Parity-Split h = 2 Butler CC1 saddlepoint at q = 129 (beyond old S_cap_odd = 128 cliff!)
  n_ev9 <- 8L; N_ev9 <- 310L; q_od9 <- 129L; N_od9 <- 310L
  # 8 balanced spacing-2 strata (155+, 155-) matching 160 each -> 1280 hits + 129 Bernoulli(1/310) matching 0
  sid9 <- c(rep(seq_len(n_ev9), each = N_ev9), rep(n_ev9 + seq_len(q_od9), each = 2L))
  rk9 <- matrix(Inf, nrow = length(sid9), ncol = 2L)
  sg9 <- matrix(0L, nrow = length(sid9), ncol = 2L)
  # Fill 8 even strata (each has 155+ and 155- in both reps, 80+80=160 sign matches)
  for (s in seq_len(n_ev9)) {
    idx <- ((s - 1L) * N_ev9 + 1L):(s * N_ev9)
    rk9[idx, ] <- 1.0
    sg9[idx, 1] <- c(rep(1L, 155L), rep(-1L, 155L))
    sg9[idx, 2] <- c(rep(1L, 80L), rep(-1L, 75L), rep(1L, 75L), rep(-1L, 80L))
  }
  # Fill 129 Bernoulli(1/310) odd strata (1 active + edge in rep 1 and 1 in rep 2 at distinct indices)
  base_o <- n_ev9 * N_ev9
  for (q in seq_len(q_od9)) {
    i1 <- base_o + 2L * (q - 1L) + 1L
    rk9[i1, 1] <- 1.0; sg9[i1, 1] <- 1L
    rk9[i1 + 1L, 2] <- 1.0; sg9[i1 + 1L, 2] <- 1L
  }
  sn9 <- c(rep(as.double(N_ev9), n_ev9), rep(as.double(N_od9), q_od9))
  out9 <- .Call(noisyr:::.C_noisyr_topset_stratified_c, rk9, sg9, as.double(length(sid9)), 1.0,
                sid9, sn9, TRUE, TRUE)
  # Exact truth via FFT/convolve of 8 exact hypergeometric U ~ HG(155, 155, 155) + Binom(129, 1/310)
  pu <- stats::dhyper(0:155, 155, 155, 155)
  p_u8 <- pu
  for (k in 2:8) p_u8 <- stats::convolve(p_u8, rev(pu), type = "open")
  # H_even = 8 * 310 - 2 * U8 = 2480 - 2 * U8; U8 = 0..1240
  h_ev_vals <- 2480L - 2L * (0:1240)
  p_od_all <- stats::dbinom(0:q_od9, q_od9, 1 / N_od9)
  p_ex9 <- sum(vapply(0:q_od9, function(ho) {
    if (p_od_all[ho + 1L] < 1e-18) return(0)
    p_od_all[ho + 1L] * sum(p_u8[h_ev_vals + ho >= 1280L])
  }, numeric(1)))
  expect_gt(p_ex9, 0.05)
  expect_gt(out9$cum_p[1, 1], 0.05)
  expect_lt(abs(out9$cum_p[1, 1] - p_ex9), 1e-5)

  # 7. Universe exclude.self & symmetric conflict errors
  u_t <- grn_universe(paste0("G", 1:5), paste0("G", 1:5), symmetric = FALSE, exclude.self = TRUE)
  m5 <- matrix(1:25, 5, 5, dimnames = list(paste0("G", 1:5), paste0("G", 1:5)))
  expect_error(prepare_adjacency_edges(list(m5, m5), n.total = u_t, exclude.self = FALSE), "Conflicting exclude.self")
  expect_error(prepare_adjacency_edges(list(m5, m5), n.total = u_t, symmetric = TRUE), "Conflicting symmetric")

  # 8. True per-edge multi-omic score provenance on edge.table and selected.edges
  mk_mo <- function(rr_vec) {
    data.frame(
      from = paste0("TF", 1:10), to = paste0("G", 1:10),
      region_id = paste0("REG", 1:10),
      weight = seq(10, 1),
      regulator_region_score = rr_vec,
      stringsAsFactors = FALSE
    )
  }
  mo_a <- suppressMessages(noisyr_adjacency_multiomic(
    list(mk_mo(c(10, rep(NA_real_, 9))), mk_mo(c(10, rep(NA_real_, 9)))), warn.overlap = FALSE
  ))
  mo_b <- suppressMessages(noisyr_adjacency_multiomic(
    list(mk_mo(c(NA_real_, 9, rep(NA_real_, 8))), mk_mo(c(NA_real_, 9, rep(NA_real_, 8)))), warn.overlap = FALSE
  ))
  expect_true(all(c("n_explicit_reps", "n_inherited_reps", "score_provenance") %in% names(mo_a$tf_region$edges$edge.table)))
  expect_true(all(c("n_explicit_reps", "n_inherited_reps", "score_provenance") %in% names(mo_a$tf_region$selected.edges)))
  expect_false(identical(mo_a$tf_region$edges$edge.table, mo_b$tf_region$edges$edge.table))
  expect_identical(
    mo_a$tf_region$edges$edge.table$score_provenance[mo_a$tf_region$edges$edge.table$from == "TF1"],
    "explicit"
  )
  expect_identical(
    mo_a$tf_region$edges$edge.table$score_provenance[mo_a$tf_region$edges$edge.table$from == "TF2"],
    "inherited_from_weight"
  )

  # 9. Centralized log.global.p.value across ALL finite shell + cum tests
  set.seed(909)
  reps_lp <- lapply(1:3, function(r) {
    m <- matrix(stats::rexp(400), 20, 20, dimnames = list(paste0("G", 1:20), paste0("G", 1:20)))
    m[1:4, 1:4] <- m[1:4, 1:4] + 25
    diag(m) <- 0
    m
  })
  res_lp <- suppressMessages(noisyr_adjacency(reps_lp, symmetric = FALSE, warn.overlap = FALSE))
  all_lp <- c(res_lp$curves$log_shell_p[!is.na(res_lp$curves$log_shell_p)],
              res_lp$curves$log_cum_p[!is.na(res_lp$curves$log_cum_p)])
  expect_equal(res_lp$log.global.p.value, min(0, min(all_lp) + log(length(all_lp))), tolerance = 1e-12)
  if (res_lp$global.p.value > 0) {
    expect_equal(res_lp$log.global.p.value, log(res_lp$global.p.value), tolerance = 1e-12)
  }

  # 10. split_spatial_blocks mixed-scale (0 vs 1e9) cancellation-free distance
  coords_mix <- cbind(c(0, 1e9, 1e9 + 1, 1e9 + 2), 0)
  sp_mix <- split_spatial_blocks(coords_mix, n.rep = 2L, groups = c("a", "a", "b", "b"), seed = 1L)
  expect_equal(attr(sp_mix, "min_cross_fold_dist"), 1, tolerance = 1e-12)

  # 11. Wave 9.1: literal integer-degree group (no saturated-degree pooling), 3-target cor abstention,
  #     marginal 1-coord cosine dense==sparse parity, frozen Curveball abstention, and exact DP <= 2048
  set.seed(23)
  x_sat <- matrix(stats::rnorm(40), 5, 8, dimnames = list(c("g1", "g2", "r3", "r4", "r5"), paste0("g", 1:8)))
  qc_sat <- calculate_regulator_reproducibility(rep(list(x_sat), 3), center.targets = FALSE)
  expect_identical(qc_sat$perm_method[1:2], c("insufficient_null_support", "insufficient_null_support"))
  expect_equal(sum(qc_sat$reproducible), 0L)

  x33 <- matrix(1:3, 3, 3, byrow = TRUE)
  for (meth in c("pearson", "spearman")) {
    qc33 <- calculate_regulator_reproducibility(rep(list(x33), 4), method = meth, center.targets = FALSE)
    expect_equal(sum(qc33$reproducible), 0L)
    expect_true(all(qc33$perm_method == "insufficient_null_support"))
  }

  x_c1 <- matrix(c(1e4, 1, 1), 3, 3, byrow = TRUE)
  qc_cd <- calculate_regulator_reproducibility(rep(list(x_c1), 8), method = "cosine", center.targets = FALSE, n.perm = 6561L)
  qc_cs <- calculate_regulator_reproducibility(rep(list(Matrix::Matrix(x_c1, sparse = TRUE)), 8), method = "cosine", center.targets = FALSE, n.perm = 6561L)
  expect_equal(qc_cd$p_value, qc_cs$p_value, tolerance = 1e-12)
  expect_equal(sum(qc_cd$reproducible), 0L)

  # Frozen Curveball chain MUST abstain rather than emit a false significant selection
  m_frz <- rbind(M4_ex, matrix(1, 2, 4))
  dimnames(m_frz) <- list(paste0("r", 1:6), paste0("r", 1:4))
  e_frz <- prepare_adjacency_edges(list(m_frz, m_frz), symmetric = FALSE, exclude.self = TRUE, weight.mode = "signed")
  z_frz <- calculate_edge_topset(e_frz, grid.k = 15, delta = 0, null.model = "degree_preserving", n.perm = 199L, seed = 366L)
  expect_warning(
    sel_frz <- adjacency_edges_from_curves(z_frz, e_frz, similarity.threshold = 0.3),
    "did not mix reliably"
  )
  expect_identical(sel_frz$n.edges, 0L)
  expect_identical(sel_frz$status, "unreliable_null_mixing")

  # Exact stratified DP covers low-variance mixed lattice S_need = 1048 <= 2048 without reversal
  h_m <- 520L; q_m <- 1075L; n_m <- 250L
  xm <- ym <- matrix(0, n_m, h_m + q_m)
  xm[, 1:h_m] <- -1; xm[1, 1:h_m] <- 1
  ym[, 1:h_m] <- 1; ym[2, 1:h_m] <- -1
  xm[1, h_m + 1:q_m] <- 1; ym[2, h_m + 1:q_m] <- 1
  ym[2, h_m + 1:8] <- 0; ym[1, h_m + 1:8] <- 1
  em <- prepare_adjacency_edges(list(xm, ym), symmetric = FALSE, exclude.self = FALSE, weight.mode = "signed")
  zm <- calculate_edge_topset(em, grid.k = h_m * n_m + q_m, delta = 0, null.model = "within_target")
  expect_gt(zm$global_p_value, 0.05)
  expect_identical(adjacency_edges_from_curves(zm, em, similarity.threshold = 1e-5)$n.edges, 0L)
})
