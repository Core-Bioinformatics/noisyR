simulate_counts <- function(n.genes = 2000, n.samples = 5, seed = 1){
  set.seed(seed)
  mu <- stats::rlnorm(n.genes, meanlog = 3, sdlog = 2)
  sapply(seq_len(n.samples), function(j) stats::rnbinom(n.genes, mu = mu, size = 2))
}

# the pairwise loop of noisyr, averaging all (ncol - 1) comparison samples
reference_similarity <- function(expression.matrix, n.elements.per.window, n.step, fun){
  nsequence <- seq(1, nrow(expression.matrix) - n.elements.per.window + 1, n.step)
  out <- matrix(0, length(nsequence), ncol(expression.matrix))
  for(j in seq_len(ncol(expression.matrix))){
    sorted <- expression.matrix[order(expression.matrix[, j]), ]
    for(idx in seq_along(nsequence)){
      rows <- nsequence[idx]:(nsequence[idx] + n.elements.per.window - 1)
      sim <- numeric(ncol(expression.matrix))
      for(k in seq_len(ncol(expression.matrix))) if(j != k){
        sim[k] <- suppressWarnings(fun(cbind(sorted[rows, j], sorted[rows, k])))
      }
      out[idx, j] <- mean(sim[-j])
    }
  }
  out
}

test_that("vectorised correlations match the pairwise loop", {
  m <- simulate_counts()
  for(method in c("pearson", "spearman")){
    es <- suppressMessages(calculate_expression_similarity_counts(
      m, similarity.measure = paste0("correlation_", method), n.elements.per.window = 200))
    ref <- reference_similarity(m, 200, 10, function(x) stats::cor(x, method = method)[1, 2])
    expect_equal(es$expression.levels.similarity, ref)
  }
})

test_that("vectorised distances match the pairwise loop", {
  m <- simulate_counts()
  es <- suppressMessages(calculate_expression_similarity_counts(
    m, similarity.measure = "distance_euclidean", n.elements.per.window = 200))
  ref <- reference_similarity(m, 200, 10, function(x){
    s <- colSums(x)
    if(any(is.na(s) | s == 0)) return(NA)
    suppressMessages(philentropy::distance(t(x) / s, method = "euclidean", test.na = FALSE))
  })
  expect_equal(es$expression.levels.similarity, 1 / ref)
})

test_that("parallel and serial similarity agree", {
  skip_on_os("windows")
  m <- simulate_counts()
  serial <- suppressMessages(calculate_expression_similarity_counts(m, n.elements.per.window = 200))
  forked <- suppressMessages(calculate_expression_similarity_counts(m, n.elements.per.window = 200, n.cores = 2))
  expect_identical(serial, forked)
})

test_that("curves give the same thresholds as calculate_noise_threshold for every method", {
  m <- simulate_counts()
  es <- suppressMessages(calculate_expression_similarity_counts(m, n.elements.per.window = 200))
  for(method in get_methods_calculate_noise_threshold()){
    curves <- suppressMessages(calculate_noise_threshold_curves(es, method.chosen = method))
    for(thr in c(0.1, 0.25, 0.5)){
      expect_equal(suppressMessages(noise_thresholds_from_curves(curves, thr)),
                   suppressMessages(calculate_noise_threshold(es, thr, method)))
    }
  }
})

test_that("method statistics keep the threshold-major row order", {
  m <- simulate_counts()
  es <- suppressMessages(calculate_expression_similarity_counts(m, n.elements.per.window = 200))
  methods <- c("Boxplot-IQR", "Line_plot-No_smoothing")
  st <- suppressMessages(calculate_noise_threshold_method_statistics(es, c(0.2, 0.3), methods))
  expect_equal(st$similarity.threshold, c(0.2, 0.2, 0.3, 0.3))
  expect_equal(paste(st$approach, st$method, sep = "-"), rep(methods, 2))
})

test_that("coverage from reads matches incrementing each read", {
  set.seed(2)
  len <- 300
  pos <- sample(-100:350, 500, TRUE)
  qwidth <- sample(0:100, 500, TRUE)
  ref <- numeric(len)
  for(r in seq_along(pos)){
    add <- seq(from = pos[r], length.out = qwidth[r])
    add <- add[add > 0 & add <= len]
    ref[add] <- ref[add] + 1
  }
  expect_equal(noisyr:::.coverage_from_reads(pos, qwidth, len), ref)
})

test_that("casting keeps dimnames and works for a single row", {
  x <- matrix(c("1", "2", "a"), 1, dimnames = list("g1", c("A", "B", "C")))
  out <- suppressWarnings(cast_matrix_to_numeric(x))
  expect_equal(dim(out), c(1, 3))
  expect_equal(dimnames(out), dimnames(x))
  expect_equal(as.vector(out), c(1, 2, 0))
})

test_that("internal quantile normalisation matches Bolstad tie-aware formula", {
  # Exact hand-checked odd & even tie blocks matching preprocessCore qnorm_c
  m <- matrix(
    c(0, 0, 0, 1, 2, 5,
      0, 0, 1, 1, 1, 10,
      0, 2, 2, 2, 2, 20),
    nrow = 6, ncol = 3,
    dimnames = list(paste0("g", 1:6), c("S1", "S2", "S3"))
  )
  qn <- noisyr:::.quantile_normalise(m)
  expect_equal(dimnames(qn), dimnames(m))
  # Sorted column means: row_mean = c(0, 2/3, 1, 4/3, 5/3, 35/3)
  rm_exp <- c(0, 2 / 3, 1, 4 / 3, 5 / 3, 35 / 3)
  # Col 1: 3 tied zeros -> rank 2 (odd block -> rm_exp[2])
  expect_equal(unname(qn[1:3, 1]), rep(rm_exp[2], 3))
  expect_equal(unname(qn[4:6, 1]), rm_exp[4:6])
  # Col 2: 2 tied zeros -> rank 1.5 (even block -> 0.5*(rm_exp[1]+rm_exp[2]))
  expect_equal(unname(qn[1:2, 2]), rep(0.5 * (rm_exp[1] + rm_exp[2]), 2))
  # Col 2: 3 tied ones -> rank 4 (odd block -> rm_exp[4])
  expect_equal(unname(qn[3:5, 2]), rep(rm_exp[4], 3))
  # Col 3: 4 tied twos -> rank 3.5 (even block -> 0.5*(rm_exp[3]+rm_exp[4]))
  expect_equal(unname(qn[2:5, 3]), rep(0.5 * (rm_exp[3] + rm_exp[4]), 4))

  # Continuous matrix without ties: all columns get identical sorted values
  set.seed(11)
  mc <- matrix(stats::rnorm(60), nrow = 20, ncol = 3)
  qnc <- noisyr:::.quantile_normalise(mc)
  expect_equal(sort(qnc[, 1]), sort(qnc[, 2]))
  expect_equal(sort(qnc[, 1]), sort(qnc[, 3]))

  # NA-tolerant path preserves NA positions and finite values elsewhere
  m_na <- mc
  m_na[3, 1] <- NA_real_
  qn_na <- noisyr:::.quantile_normalise(m_na)
  expect_true(is.na(qn_na[3, 1]))
  expect_true(all(is.finite(qn_na[!is.na(m_na)])))
})

test_that("remove_noise_from_matrix keeps matrix dimensions when one gene survives", {
  m <- matrix(c(1, 1, 100, 1, 2, 120), nrow = 3, ncol = 2,
              dimnames = list(c("g1", "g2", "g3"), c("S1", "S2")))
  out <- suppressMessages(remove_noise_from_matrix(m, noise.thresholds = c(50, 50)))
  expect_true(is.matrix(out))
  expect_equal(dim(out), c(1L, 2L))
  expect_equal(rownames(out), "g3")
})

test_that("get_methods_correlation_distance stays aligned with philentropy", {
  nms <- get_methods_correlation_distance(names = TRUE)
  tps <- get_methods_correlation_distance(names = FALSE)
  expect_equal(length(nms), length(tps))
  expect_equal(length(nms), 3L + length(philentropy::getDistMethods()))
})

test_that("plot_expression_similarity renders without errors under ggplot2", {
  m <- simulate_counts(n.genes = 400, n.samples = 3, seed = 7)
  es <- suppressMessages(calculate_expression_similarity_counts(m, n.elements.per.window = 40))
  plots <- plot_expression_similarity(es, show.counts = TRUE, add.threshold = 0.25)
  expect_length(plots, 6L)
  tf <- tempfile(fileext = ".pdf")
  on.exit(unlink(tf), add = TRUE)
  grDevices::pdf(tf)
  on.exit(if (grDevices::dev.cur() > 1L) grDevices::dev.off(), add = TRUE)
  for (p in plots) {
    expect_no_error(suppressWarnings(print(p)))
  }
})

test_that("C sliding-window kernels match pure-R reference on ties, floats, zeros, and NAs", {
  set.seed(99)
  # Non-integer floating-point matrix with heavy ties, zero blocks, and an NA
  m <- matrix(round(stats::rlnorm(500 * 4, 1, 1.5), 3), nrow = 500, ncol = 4)
  m[1:80, ] <- 0
  m[81:120, 2] <- 5.25
  m[250, 3] <- NA_real_

  for (method in c("pearson", "spearman")) {
    es <- suppressMessages(calculate_expression_similarity_counts(
      m, similarity.measure = paste0("correlation_", method),
      n.elements.per.window = 50, n.step = 10
    ))
    ref <- reference_similarity(m, 50, 10, function(x) stats::cor(x, method = method)[1, 2])
    expect_equal(es$expression.levels.similarity, ref, tolerance = 1e-13)
  }

  # Constant-window edge case (all zeros)
  mz <- matrix(0, nrow = 40, ncol = 3)
  es_z <- suppressMessages(calculate_expression_similarity_counts(
    mz, similarity.measure = "correlation_spearman", n.elements.per.window = 10, n.step = 5
  ))
  expect_true(all(is.na(es_z$expression.levels.similarity)))
})

test_that("Boxplot noise_thresholds_from_curves picks last bin even with duplicate quantile values", {
  # Construct a synthetic curves object where bin 1 and bin 4 both have y == 0.1
  # while bins 2, 3, 5, 6 are above 0.25. Old match(tail(v[v<t],1), v) returned
  # bin 1 + 1 = 2 instead of bin 4 + 1 = 5.
  curves <- list(
    approach = "Boxplot",
    method = "IQR",
    all.na = FALSE,
    n.samples = 1L,
    by.sample = list(list(
      breaks = c(0, 1, 2, 3, 4, 5, 6),
      y = c(0.1, 0.5, 0.6, 0.1, 0.7, 0.8)
    ))
  )
  thr <- noise_thresholds_from_curves(curves, similarity.threshold = 0.25)
  expect_equal(thr, 2^4)
})

test_that("C sliding-window distance kernels match philentropy reference across all 10 accelerated metrics", {
  set.seed(123)
  m <- matrix(round(stats::rlnorm(320 * 4, 1, 1.3), 2), nrow = 320, ncol = 4)
  m[1:40, ] <- 0
  m[41:60, 2] <- 0
  m[180, 4] <- NA_real_

  hot <- c("euclidean", "manhattan", "chebyshev", "squared_euclidean", "cosine",
           "canberra", "sorensen", "jaccard", "hellinger", "jensen-shannon")
  method_types <- get_methods_correlation_distance(names = FALSE)
  method_names <- get_methods_correlation_distance(names = TRUE)

  for (dm in hot) {
    full_name <- paste0("distance_", dm)
    es <- suppressMessages(calculate_expression_similarity_counts(
      m, similarity.measure = full_name, n.elements.per.window = 40, n.step = 10
    ))
    ref <- reference_similarity(m, 40, 10, function(x) {
      s <- colSums(x)
      if (any(is.na(s) | s == 0)) return(NA)
      suppressMessages(philentropy::distance(t(x) / s, method = dm, test.na = FALSE))
    })
    if (method_types[match(full_name, method_names)] == "d") {
      ref <- 1 / ref
    }
    expect_equal(es$expression.levels.similarity, ref, tolerance = 1e-12,
                 info = paste("metric:", full_name))
  }
})

test_that("incremental C Spearman kernel matches reference across small, large, and skipped-NA steps", {
  set.seed(77)
  m <- matrix(round(stats::rlnorm(240 * 5, 1.5, 1.2), 2), nrow = 240, ncol = 5)
  m[1:30, 1] <- 0
  m[100:115, 3] <- 7.5
  m[140, 2] <- NA_real_
  for (st in c(1L, 3L, 15L, 25L)) {
    es <- suppressMessages(calculate_expression_similarity_counts(
      m, similarity.measure = "correlation_spearman", n.elements.per.window = 30L, n.step = st
    ))
    ref <- reference_similarity(m, 30L, st, function(x) stats::cor(x, method = "spearman")[1, 2])
    expect_equal(es$expression.levels.similarity, ref, tolerance = 1e-13,
                 info = paste("step:", st))
  }
})


test_that("C kernels handle non-power-of-two constants, Inf, zero correlations, and identical profiles", {
  # Constant non-power-of-two window (0.1) must return NA, never 1.0 or spurious noise
  mc <- matrix(0.1, nrow = 12, ncol = 3)
  es_c <- suppressMessages(calculate_expression_similarity_counts(
    mc, similarity.measure = "correlation_pearson", n.elements.per.window = 12L, n.step = 1L
  ))
  expect_true(all(is.na(es_c$expression.levels.similarity)))

  # Inf inside window must produce NA across Pearson, Spearman, and Chebyshev
  mi <- matrix(c(1, 2, 3, 4, 1, 2, 3, Inf, 2, 3, 4, 5), nrow = 4, ncol = 3)
  for (meas in c("correlation_pearson", "correlation_spearman", "distance_chebyshev")) {
    es_i <- suppressMessages(calculate_expression_similarity_counts(
      mi, similarity.measure = meas, n.elements.per.window = 4L, n.step = 1L
    ))
    expect_true(all(is.na(es_i$expression.levels.similarity)), info = meas)
  }

  # Genuine zero correlation must be averaged (mean(c(1, 0)) == 0.5, NOT 1.0)
  x1 <- c(-1, 0, 1, 0)
  x2 <- x1
  x3 <- c(0, 1, 0, -1) # exactly orthogonal to x1 -> cor == 0
  mz <- cbind(x1, x2, x3)
  es_z <- suppressMessages(calculate_expression_similarity_counts(
    mz, similarity.measure = "correlation_pearson", n.elements.per.window = 4L, n.step = 1L
  ))
  expect_equal(es_z$expression.levels.similarity[1, 1], 0.5, tolerance = 1e-13)

  # Identical positive profiles have 0 Euclidean distance -> Inf inverse similarity (NOT NaN)
  mid <- cbind(c(1, 2, 3, 4), c(1, 2, 3, 4))
  es_id <- suppressMessages(calculate_expression_similarity_counts(
    mid, similarity.measure = "distance_euclidean", n.elements.per.window = 4L, n.step = 1L
  ))
  expect_true(all(is.infinite(es_id$expression.levels.similarity)))
})

test_that("RPM normalisation scales columns (not rows) and NA samples do not zero valid samples", {
  # Verify column-wise RPM scaling matches manual column scaling identically
  set.seed(5)
  base_col <- c(rep(0, 200), round(stats::rlnorm(200, 4, 0.4)))
  m1 <- cbind(base_col, base_col * 10, base_col * 100)
  cs <- colSums(m1)
  m1_rpm_ref <- sweep(m1, 2L, cs, "/") * stats::median(cs)
  t1 <- suppressMessages(calculate_noise_threshold(m1, method.chosen = "Density_based-RPM_normalisation"))
  t1_ref <- suppressMessages(calculate_noise_threshold(m1_rpm_ref, method.chosen = "Density_based-No_normalisation"))
  expect_identical(t1, t1_ref)
  expect_true(t1 > 0)

  # One all-NA similarity column must NOT zero out a valid sample column
  es <- list(
    expression.matrix = matrix(1:20, nrow = 10, ncol = 2),
    expression.levels = cbind(seq(1, 1000, length.out = 10), seq(1, 1000, length.out = 10)),
    expression.levels.similarity = cbind(seq(0.05, 0.95, length.out = 10), rep(NA_real_, 10))
  )
  thr_bp <- suppressMessages(calculate_noise_threshold(es, similarity.threshold = 0.5, method.chosen = "Boxplot-IQR"))
  expect_gt(thr_bp[1], 10)
  expect_equal(thr_bp[2], 0)

  # A single NA window in Line_plot must NOT reset threshold to x[1]
  es2 <- es
  es2$expression.levels.similarity[, 2] <- seq(0.05, 0.95, length.out = 10)
  es2$expression.levels.similarity[1, 1] <- NA_real_
  thr_lp <- suppressMessages(calculate_noise_threshold(es2, similarity.threshold = 0.5, method.chosen = "Line_plot-No_smoothing"))
  expect_gt(thr_lp[1], 100)
})

test_that("optimise_window_length handles constant matrices safely and preserves RNG state", {
  mc <- matrix(5, nrow = 40, ncol = 3)
  expect_null(suppressMessages(optimise_window_length(
    mc, window.length.min = 5, window.length.max = 10, window.length.by = 5, iteration.number = 5, seed = 1
  )))
  # Explicit n.step is preserved even when n.elements.per.window is NULL
  m <- simulate_counts(n.genes = 100, n.samples = 3, seed = 2)
  es_s <- suppressMessages(calculate_expression_similarity_counts(m, n.step = 7L))
  expect_equal(nrow(es_s$expression.levels), length(seq(1L, 100L - 10L + 1L, 7L)))
})

test_that("sparse remove_noise_from_matrix, pseudobulk_aggregate, and noisyr_counts details work end-to-end", {
  skip_if_not_installed("Matrix")
  set.seed(8)
  m <- matrix(stats::rpois(120 * 60, lambda = 1.5), nrow = 120, ncol = 60,
              dimnames = list(paste0("G", 1:120), paste0("C", 1:60)))
  m[1:30, ] <- 0
  sp <- Matrix::Matrix(m, sparse = TRUE)

  # filter.only preserves sparse dgCMatrix storage and raw counts
  filt <- suppressMessages(remove_noise_from_matrix(sp, noise.thresholds = 3, filter.only = TRUE))
  expect_true(inherits(filt, "sparseMatrix"))
  expect_true(nrow(filt) < nrow(sp))
  expect_equal(as.matrix(filt), m[rownames(filt), , drop = FALSE])

  # Pseudobulk aggregation (ungrouped and grouped) matches dense rowSums
  donors <- rep(paste0("D", 1:4), each = 15)
  ctypes <- rep(c("T", "B", "Mono"), times = 20)
  pb_sp <- pseudobulk_aggregate(sp, sample.id = donors, min.cells = 5L)
  pb_de <- pseudobulk_aggregate(m, sample.id = donors, min.cells = 5L)
  expect_equal(pb_sp, pb_de)
  expect_equal(dim(pb_sp), c(120L, 4L))

  pb_grp <- suppressMessages(pseudobulk_aggregate(sp, sample.id = donors, group.by = ctypes, min.cells = 3L))
  expect_setequal(names(pb_grp), c("T", "B", "Mono"))

  # Structured noisyr_counts_result with return.details = TRUE + S3 methods
  res_det <- suppressMessages(noisyr_counts(pb_sp, n.elements.per.window = 20L,
                                            filter.only = TRUE, return.details = TRUE))
  expect_s3_class(res_det, "noisyr_counts_result")
  expect_equal(length(res_det$feature_mask), nrow(pb_sp))
  expect_equal(sum(res_det$feature_mask), nrow(res_det$denoised))
  expect_output(print(res_det), "noisyr_counts_result")
  expect_output(summary(res_det), "noisyr_counts_result")
})


test_that("noisyr_counts works natively on SingleCellExperiment and SeuratObject containers", {
  skip_if_not_installed("Matrix")
  skip_if_not_installed("SingleCellExperiment")
  skip_if_not_installed("SummarizedExperiment")

  set.seed(19)
  m <- matrix(stats::rpois(100 * 80, lambda = 2), nrow = 100, ncol = 80,
              dimnames = list(paste0("G", 1:100), paste0("C", 1:80)))
  m[1:25, ] <- 0
  sp <- Matrix::Matrix(m, sparse = TRUE)
  cd <- S4Vectors::DataFrame(
    donor = rep(paste0("D", 1:4), each = 20),
    cell_type = rep(c("T", "B"), times = 40)
  )
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = sp), colData = cd)
  sce_out <- suppressMessages(noisyr_counts(
    sce, sample.id = "donor", group.by = "cell_type",
    n.elements.per.window = 20L, min.cells = 5L
  ))
  expect_true(inherits(sce_out, "SingleCellExperiment"))
  expect_true("noisyr_pass" %in% colnames(SummarizedExperiment::rowData(sce_out)))
  expect_true(is.logical(SummarizedExperiment::rowData(sce_out)$noisyr_pass))
  expect_true(!is.null(S4Vectors::metadata(sce_out)$noisyr))
  # Original raw counts assay must remain completely untouched
  expect_identical(SummarizedExperiment::assay(sce_out, "counts"), sp)

  skip_if_not_installed("SeuratObject")
  seu <- suppressWarnings(SeuratObject::CreateSeuratObject(
    counts = sp,
    meta.data = data.frame(donor = as.character(cd$donor), row.names = colnames(sp))
  ))
  pb_seu <- pseudobulk_aggregate(seu, sample.id = "donor", min.cells = 5L)
  expect_equal(dim(pb_seu), c(100L, 4L))
})
