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
    thr_m <- if (meth == "cosine") 0.75 else 0.30
    qc <- calculate_regulator_reproducibility(reps, method = meth, similarity.threshold = thr_m)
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
      grn_method = "Boxplot-IQR", grn_delta = 1, grn_sim_thr = 0.30
    )
    session$setInputs(grn_use_demo = 1L)
    expect_false(is.null(grn_data()))
    session$setInputs(grn_run = 1L)
    k1 <- grn_selected()$n.edges
    expect_true(is.numeric(k1) && k1 > 0L)
    # Moving the instant slider higher should reduce or keep selected edge count K
    session$setInputs(grn_sim_thr = 0.70)
    k2 <- grn_selected()$n.edges
    expect_true(is.numeric(k2) && k2 <= k1)
  })
})
