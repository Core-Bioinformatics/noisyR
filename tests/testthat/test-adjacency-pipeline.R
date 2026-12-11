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

test_that("calculate_edge_concordance C kernel matches pure-R reference and parallel run", {
  set.seed(12)
  X <- matrix(stats::rexp(400 * 4, rate = 0.2), nrow = 400, ncol = 4)
  w <- 25L
  step <- 2L
  delta <- 1.0
  summ <- calculate_edge_concordance(X, n.elements.per.window = w,
                                     n.step.fraction = step / w, delta = delta)

  # Pure-R reference
  L <- log2(X + 1)
  starts <- seq(1L, nrow(L) - w + 1L, step)
  ref_lvl <- matrix(0, length(starts), ncol(L))
  ref_sim <- matrix(0, length(starts), ncol(L))
  for (j in seq_len(ncol(L))) {
    o <- order(L[, j])
    hit <- rowMeans(L[o, -j, drop = FALSE] >= L[o, j] - delta)
    cs <- c(0, cumsum(hit))
    cx <- c(0, cumsum(X[o, j]))
    ref_lvl[, j] <- (cx[starts + w] - cx[starts]) / w
    ref_sim[, j] <- (cs[starts + w] - cs[starts]) / w
  }
  expect_equal(summ$expression.levels, ref_lvl, tolerance = 1e-13)
  expect_equal(summ$expression.levels.similarity, ref_sim, tolerance = 1e-13)

  skip_on_os("windows")
  summ_par <- calculate_edge_concordance(X, n.elements.per.window = w,
                                         n.step.fraction = step / w, delta = delta, n.cores = 2L)
  expect_identical(summ, summ_par)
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
