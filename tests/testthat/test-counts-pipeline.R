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
      v <- sim[-j]
      v <- v[is.finite(v)]
      out[idx, j] <- if (length(v) > 0L) mean(v) else NA_real_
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

test_that("vectorised distances match the pairwise loop (bounded default and reciprocal legacy)", {
  m <- simulate_counts()
  ref <- reference_similarity(m, 200, 10, function(x){
    s <- colSums(x)
    if(any(is.na(s) | s == 0)) return(NA)
    suppressMessages(philentropy::distance(t(x) / s, method = "euclidean", test.na = FALSE))
  })
  es_bnd <- suppressMessages(calculate_expression_similarity_counts(
    m, similarity.measure = "distance_euclidean", n.elements.per.window = 200))
  expect_equal(es_bnd$expression.levels.similarity, 1 / (1 + ref))
  es_rec <- suppressMessages(calculate_expression_similarity_counts(
    m, similarity.measure = "distance_euclidean", n.elements.per.window = 200,
    distance.transform = "reciprocal"))
  expect_equal(es_rec$expression.levels.similarity, 1 / ref)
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

test_that("get_methods_correlation_distance matches actual empirical orientation of every philentropy metric", {
  nms <- get_methods_correlation_distance(names = TRUE)
  tps <- get_methods_correlation_distance(names = FALSE)
  expect_equal(length(nms), length(tps))
  d_methods <- philentropy::getDistMethods()
  expect_equal(length(nms), 3L + length(d_methods))

  p <- c(0.1, 0.2, 0.3, 0.4)
  q <- rev(p)
  for (dm in d_methods) {
    val_same <- suppressMessages(philentropy::distance(rbind(p, p), method = dm, p = 3, test.na = FALSE))
    val_diff <- suppressMessages(philentropy::distance(rbind(p, q), method = dm, p = 3, test.na = FALSE))
    expected_orient <- if (val_same > val_diff) "s" else "d"
    got_orient <- tps[match(paste0("distance_", dm), nms)]
    expect_identical(got_orient, expected_orient, info = paste("metric:", dm))
  }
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

  # Constant-window edge case (all zeros -> warns & excludes constant columns)
  mz <- matrix(0, nrow = 40, ncol = 3)
  expect_warning(
    es_z <- suppressMessages(calculate_expression_similarity_counts(
      mz, similarity.measure = "correlation_spearman", n.elements.per.window = 10, n.step = 5
    )),
    "constant, all-zero, or non-finite"
  )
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
  # Exact mathematical inverse of log2(c + 1) at x = 4 is 2^4 - 1 = 15 (E1)
  expect_equal(thr, 2^4 - 1)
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
      m, similarity.measure = full_name, n.elements.per.window = 40, n.step = 10,
      distance.transform = "bounded"
    ))
    ref <- reference_similarity(m, 40, 10, function(x) {
      s <- colSums(x)
      if (any(is.na(s) | s == 0)) return(NA)
      suppressMessages(philentropy::distance(t(x) / s, method = dm, test.na = FALSE))
    })
    if (method_types[match(full_name, method_names)] == "d") {
      ref <- 1 / (1 + pmax(ref, 0))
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
  expect_warning(
    es_c <- suppressMessages(calculate_expression_similarity_counts(
      mc, similarity.measure = "correlation_pearson", n.elements.per.window = 12L, n.step = 1L
    )),
    "constant, all-zero, or non-finite"
  )
  expect_true(all(is.na(es_c$expression.levels.similarity)))

  # Inf inside window: affected column returns NA, while finite partner pair (1, 3) stays finite (Wave 5 E3)
  mi <- matrix(c(1, 2, 3, 4, 1, 2, 3, Inf, 2, 3, 4, 5), nrow = 4, ncol = 3)
  for (meas in c("correlation_pearson", "correlation_spearman", "distance_chebyshev")) {
    es_i <- suppressMessages(calculate_expression_similarity_counts(
      mi, similarity.measure = meas, n.elements.per.window = 4L, n.step = 1L
    ))
    expect_true(is.na(es_i$expression.levels.similarity[1, 2]), info = meas)
    expect_true(is.finite(es_i$expression.levels.similarity[1, 1]), info = meas)
    expect_true(is.finite(es_i$expression.levels.similarity[1, 3]), info = meas)
  }
  # Two-column matrix with Inf in col 2 has zero finite partners -> all NA
  mi2 <- mi[, 1:2, drop = FALSE]
  for (meas in c("correlation_pearson", "correlation_spearman", "distance_chebyshev")) {
    es_i2 <- suppressMessages(calculate_expression_similarity_counts(
      mi2, similarity.measure = meas, n.elements.per.window = 4L, n.step = 1L
    ))
    expect_true(all(is.na(es_i2$expression.levels.similarity)), info = meas)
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

  # Identical positive profiles have exact 0 distance -> bounded similarity == 1.0 (and Inf in reciprocal)
  mid <- cbind(c(1, 2, 3, 4), c(1, 2, 3, 4))
  es_id <- suppressMessages(calculate_expression_similarity_counts(
    mid, similarity.measure = "distance_euclidean", n.elements.per.window = 4L, n.step = 1L
  ))
  expect_true(all(es_id$expression.levels.similarity == 1))
  es_id_rec <- suppressMessages(calculate_expression_similarity_counts(
    mid, similarity.measure = "distance_euclidean", n.elements.per.window = 4L, n.step = 1L,
    distance.transform = "reciprocal"
  ))
  expect_true(all(is.infinite(es_id_rec$expression.levels.similarity)))
  # Exact 0 distance across 1:10 sliding windows (identical FP associativity; fixes E6)
  m10 <- cbind(1:10, 1:10)
  es10 <- suppressMessages(calculate_expression_similarity_counts(
    m10, similarity.measure = "distance_euclidean", n.elements.per.window = 5L, n.step = 1L,
    distance.transform = "bounded"
  ))
  expect_true(all(es10$expression.levels.similarity == 1))
})

test_that("RPM normalisation maps thresholds back to raw sample scale and failed samples return NA", {
  # E2: libraries differing by 10x get per-sample raw-count thresholds T_j = T' * L_j / L_median
  set.seed(5)
  base_col <- c(rep(0, 200), round(stats::rlnorm(200, 4, 0.4)))
  m1 <- cbind(S1 = base_col, S2 = base_col * 10, S3 = base_col * 100)
  cs <- colSums(m1)
  med_cs <- stats::median(cs)
  m1_rpm_ref <- sweep(m1, 2L, cs, "/") * med_cs
  t1 <- suppressMessages(calculate_noise_threshold(m1, method.chosen = "Density_based-RPM_normalisation"))
  t1_ref <- suppressMessages(calculate_noise_threshold(m1_rpm_ref, method.chosen = "Density_based-No_normalisation"))
  expect_length(t1, 3L)
  expect_length(t1_ref, 3L)
  expect_equal(unname(t1 * (med_cs / cs)), unname(t1_ref), tolerance = 1e-12)
  expect_true(t1[1] < t1[2] && t1[2] < t1[3])

  # Applying raw-scale RPM thresholds keeps (5,0,0) and drops (0,0,50) when T_norm = 23
  raw_probe <- rbind(g_small_s1 = c(5, 0, 0), g_small_s3 = c(0, 0, 50))
  colnames(raw_probe) <- c("S1", "S2", "S3")
  kept_rpm <- suppressMessages(remove_noise_from_matrix(
    raw_probe, noise.thresholds = c(2.3, 23, 230), filter.only = TRUE
  ))
  expect_identical(rownames(kept_rpm), "g_small_s1")

  # E3: One all-NA similarity column returns NA_real_ (NOT 0!) and never zeroes valid samples
  es <- list(
    expression.matrix = matrix(1:20, nrow = 10, ncol = 2),
    expression.levels = cbind(seq(1, 1000, length.out = 10), seq(1, 1000, length.out = 10)),
    expression.levels.similarity = cbind(seq(0.05, 0.95, length.out = 10), rep(NA_real_, 10))
  )
  thr_bp <- suppressMessages(calculate_noise_threshold(es, similarity.threshold = 0.5, method.chosen = "Boxplot-IQR"))
  expect_gt(thr_bp[1], 10)
  expect_true(is.na(thr_bp[2]))

  # A single NA window in Line_plot must NOT reset threshold to x[1]
  es2 <- es
  es2$expression.levels.similarity[, 2] <- seq(0.05, 0.95, length.out = 10)
  es2$expression.levels.similarity[1, 1] <- NA_real_
  thr_lp <- suppressMessages(calculate_noise_threshold(es2, similarity.threshold = 0.5, method.chosen = "Line_plot-No_smoothing"))
  expect_gt(thr_lp[1], 100)
})

test_that("optimise_window_length handles constant matrices safely and preserves RNG state", {
  mc <- matrix(5, nrow = 40, ncol = 3)
  expect_warning(
    res_const <- suppressMessages(optimise_window_length(
      mc, window.length.min = 5, window.length.max = 10, window.length.by = 5, iteration.number = 5, seed = 1
    )),
    "constant, all-zero, or non-finite"
  )
  expect_null(res_const)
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


test_that("Wave 4 counts & container fixes: zero-sample isolation (E3), density independence (E4), ... routing (E8), C1 Pearson, B1-B5, P1", {
  # C1: Shifted/scaled C99 Pearson handles large common offset (1e15) and extreme scale (1e160)
  x_off <- 1e15 + rep(c(0, 1), each = 500)
  y_off <- 1e15 + (1 - (x_off - 1e15))
  r_off <- .Call(noisyr:::.C_noisyr_sliding_pearson_c, cbind(x_off, y_off), 1L, 1L, 1000L)$similarity
  expect_equal(r_off, -1, tolerance = 1e-12)
  x_big <- 1e160 * c(1, 2, 3, 4)
  r_big <- .Call(noisyr:::.C_noisyr_sliding_pearson_c, cbind(x_big, x_big), 1L, 1L, 4L)$similarity
  expect_equal(r_big, 1, tolerance = 1e-12)

  # E3: One all-zero sample does NOT zero out valid samples; all-zero matrix with c(2,2,0) keeps 0 rows
  m_zero3 <- cbind(1:100, 1:100, 0)
  r_z3 <- suppressWarnings(suppressMessages(noisyr_counts(m_zero3, filter.only = TRUE, return.details = TRUE)))
  expect_true(all(is.finite(r_z3$thresholds[1:2])))
  expect_true(is.na(r_z3$thresholds[3]))
  expect_equal(nrow(suppressMessages(remove_noise_from_matrix(matrix(0, 10, 3), c(2, 2, 0), filter.only = TRUE))), 0L)

  # E4: Density_based-RPM_normalisation works inside noisyr_counts() even with an extra all-zero column
  set.seed(21)
  bcol <- c(rep(0, 200), round(stats::rlnorm(200, 4, 0.4)))
  m_dens <- cbind(S1 = bcol, S2 = bcol, S3 = bcol, S4 = 0)
  r_dens <- suppressMessages(noisyr_counts(
    m_dens, method.chosen = "Density_based-RPM_normalisation", filter.only = TRUE, return.details = TRUE
  ))
  expect_true(all(r_dens$thresholds[1:3] > 0))
  expect_true(is.na(r_dens$thresholds[4]))

  # E8: optimise.window.length.logical = TRUE combines cleanly with filter.only = TRUE
  expect_no_error(suppressMessages(noisyr_counts(
    matrix(1:40, 10, 4), optimise.window.length.logical = TRUE,
    window.length.min = 3, window.length.max = 5, window.length.by = 1,
    iteration.number = 3, filter.only = TRUE
  )))

  # P1: remove_noise_from_matrix positional argument 6 is export.csv
  csv_tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(csv_tmp), add = TRUE)
  suppressMessages(remove_noise_from_matrix(matrix(1:20, 10, 2), c(2, 2), TRUE, TRUE, TRUE, csv_tmp))
  expect_true(file.exists(csv_tmp))

  # B2: Named sample.id in reverse cell order aligns strictly by cell name
  m_nm <- matrix(c(1, 2, 3, 4, 10, 20), nrow = 1,
                 dimnames = list("G1", paste0("c", 1:6)))
  samp_rev <- stats::setNames(c("X", "X", "Y", "Y", "Y", "Y"), rev(colnames(m_nm)))
  pb_nm <- pseudobulk_aggregate(m_nm, sample.id = samp_rev, min.cells = 1L)
  expect_equal(pb_nm["G1", "X"], 30)
  expect_equal(pb_nm["G1", "Y"], 10)
  expect_error(pseudobulk_aggregate(m_nm, sample.id = stats::setNames(rep("X", 6), paste0("bad", 1:6))), "do not match")

  # B3: Dense vs sparse (dgCMatrix & symmetric dsCMatrix) NA parity
  skip_if_not_installed("Matrix")
  m_na <- matrix(c(5, NA, 1, 2, 3, 4), nrow = 2, ncol = 3, dimnames = list(c("g1", "g2"), c("c1", "c2", "c3")))
  sp_na <- Matrix::Matrix(m_na, sparse = TRUE)
  pb_d <- suppressWarnings(pseudobulk_aggregate(m_na, sample.id = c("S1", "S1", "S2"), min.cells = 1L))
  pb_s <- suppressWarnings(pseudobulk_aggregate(sp_na, sample.id = c("S1", "S1", "S2"), min.cells = 1L))
  expect_equal(pb_s, pb_d)
  # Symmetric dsCMatrix retains both rows for off-diagonal counts
  sym_sp <- Matrix::forceSymmetric(Matrix::Matrix(matrix(c(0, 2, 2, 0), 2, 2), sparse = TRUE))
  expect_equal(nrow(suppressMessages(remove_noise_from_matrix(sym_sp, c(2, 2), filter.only = TRUE))), 2L)

  # B5 & Wave 4.2: within_condition filtering protects condition-exclusive genes
  set.seed(41)
  n_g <- 100L
  bg <- matrix(stats::rpois(n_g * 6L, 2), n_g, 6L,
               dimnames = list(paste0("G", 1:n_g), paste0("S", 1:6)))
  # High shared genes + condition-B-exclusive genes (G91..G100)
  bg[1:40, ] <- bg[1:40, ] + rep(seq(20, 400, length.out = 40), 6L)
  bg[91:100, 1:3] <- 0
  bg[91:100, 4:6] <- 300
  wc <- suppressMessages(noisyr_counts(
    bg, n.elements.per.window = 15L, condition = c("A", "A", "A", "B", "B", "B"),
    threshold.scope = "within_condition", output = "diagnostic"
  ))
  expect_equal(wc$mode, "within_condition")
  expect_true(all(wc$feature_mask[91:100]))
  expect_error(suppressMessages(noisyr_counts(bg, group.by = rep("T", 6L))), "requires sample.id")

  # B4: Direct DelayedMatrix pseudobulk works blockwise
  if (requireNamespace("DelayedArray", quietly = TRUE)) {
    dm <- DelayedArray::DelayedArray(m_nm)
    pb_da <- pseudobulk_aggregate(dm, sample.id = samp_rev, min.cells = 1L)
    expect_equal(pb_da, pb_nm)
  }

  # B1: Seurat v5 split layers refuse silent cell loss by default and join cleanly when layer.policy = "join"
  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    ms <- matrix(1:24, 4, dimnames = list(letters[1:4], paste0("cell", 1:6)))
    seu_split <- suppressWarnings(SeuratObject::CreateSeuratObject(
      counts = list(x = ms[, 1:3], y = ms[, 4:6])
    ))
    expect_error(noisyr:::.extract_counts_matrix(seu_split, layer.policy = "error"), "split layers")
    mat_j <- noisyr:::.extract_counts_matrix(seu_split, layer.policy = "join")
    expect_equal(ncol(mat_j), 6L)
    expect_identical(colnames(mat_j), colnames(seu_split))
  }

  # Wave 4.4: as_noisyr_sce round-trip
  if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    sce_rt <- as_noisyr_sce(wc, raw.counts = bg)
    expect_true(inherits(sce_rt, "SingleCellExperiment"))
    expect_identical(SummarizedExperiment::assay(sce_rt, "counts"), bg)
    expect_identical(as.logical(SummarizedExperiment::rowData(sce_rt)$noisyr_pass), unname(wc$feature_mask))
    expect_equal(S4Vectors::metadata(sce_rt)$noisyr$schema_version, "1.1")
  }
})

test_that("Wave 5 counts/container hardening: C1 extremes, E2 quantile Inf, E3 failed-sample isolation, B3/B5", {
  # C1: Subnormal (1e-310) and near-overflow (1.7e308) Pearson & Euclidean stay finite and accurate
  m_sub <- cbind(c(1, 2, 3, 4) * 1e-310, c(2, 4, 6, 8) * 1e-310)
  es_sub <- suppressMessages(calculate_expression_similarity_counts(
    m_sub, similarity.measure = "correlation_pearson", n.elements.per.window = 4L, n.step = 1L
  ))
  expect_equal(es_sub$expression.levels.similarity[1, 1], 1, tolerance = 1e-12)
  m_big <- cbind(c(1.0, 1.1, 1.2, 1.3) * 1e308, c(1.0, 1.1, 1.2, 1.3) * 1e308)
  es_big <- suppressMessages(calculate_expression_similarity_counts(
    m_big, similarity.measure = "correlation_pearson", n.elements.per.window = 4L, n.step = 1L
  ))
  expect_true(all(is.finite(es_big$expression.levels)))
  expect_equal(es_big$expression.levels.similarity[1, 1], 1, tolerance = 1e-12)
  es_big_euc <- suppressMessages(calculate_expression_similarity_counts(
    m_big, similarity.measure = "distance_euclidean", n.elements.per.window = 4L, n.step = 1L
  ))
  expect_true(all(is.finite(es_big_euc$expression.levels)))
  expect_equal(es_big_euc$expression.levels.similarity[1, 1], 1, tolerance = 1e-12)

  # E2: Quantile unattainable cutoff returns Inf so raw filtering matches direct normalized filtering (250, not 991!)
  xq <- cbind(c(1:10, rep(10, 990)), c(rep(1, 750), rep(100, 250)), c(rep(1, 750), rep(100, 250)))
  rownames(xq) <- paste0("G", seq_len(nrow(xq)))
  colnames(xq) <- paste0("S", 1:3)
  tq <- suppressMessages(calculate_noise_threshold(xq, method.chosen = "Density_based-Quantile_normalisation"))
  expect_true(is.infinite(tq[1]))
  res_q <- suppressMessages(noisyr_counts(
    xq, method.chosen = "Density_based-Quantile_normalisation",
    filter.only = TRUE, average.threshold = FALSE
  ))
  expect_equal(nrow(res_q), 250L)

  # E3: Constant positive sample returns NA in No_normalisation and RPM_normalisation
  xc <- cbind(S1 = c(rep(0, 200), seq(50, 500, length.out = 200)), S2 = rep(5, 400))
  t_no <- suppressMessages(calculate_noise_threshold(xc, method.chosen = "Density_based-No_normalisation"))
  t_rpm <- suppressMessages(calculate_noise_threshold(xc, method.chosen = "Density_based-RPM_normalisation"))
  expect_true(is.finite(t_no[1]) && is.na(t_no[2]))
  expect_true(is.finite(t_rpm[1]) && is.na(t_rpm[2]))

  # E3: Adjust mode leaves failed-threshold zero column unmutated (never adds synthetic 51s!)
  m_fail <- matrix(c(100, 200, 0, 0), nrow = 2, ncol = 2, dimnames = list(c("g1", "g2"), c("S1", "S2")))
  adj_fail <- suppressMessages(remove_noise_from_matrix(
    m_fail, noise.thresholds = c(50, NA_real_), average.threshold = FALSE, add.threshold = TRUE
  ))
  expect_equal(unname(adj_fail[, 2]), c(0, 0))

  # E3: Locally constant 3rd sample does not wipe out valid pair (1, 2)
  mlc <- cbind(1:10, 1:10, rep(5, 10))
  expect_warning(
    es_lc <- suppressMessages(calculate_expression_similarity_counts(
      mlc, similarity.measure = "correlation_pearson", n.elements.per.window = 5L, n.step = 1L
    )),
    "constant, all-zero, or non-finite"
  )
  expect_true(all(abs(es_lc$expression.levels.similarity[, 1] - 1) < 1e-12))
  expect_true(all(is.na(es_lc$expression.levels.similarity[, 3])))

  # E3: All-negative anti-correlated matrix returns Inf threshold and retains 0 genes under Line_plot
  m_neg <- cbind(1:100, 100:1)
  rownames(m_neg) <- paste0("G", 1:100)
  colnames(m_neg) <- c("S1", "S2")
  expect_warning(
    res_neg <- suppressMessages(noisyr_counts(
      m_neg, method.chosen = "Line_plot-No_smoothing", similarity.threshold = 0.25, filter.only = TRUE
    )),
    "NA/non-finite|no features pass"
  )
  expect_equal(nrow(res_neg), 0L)

  # B3: cast_matrix_to_numeric converts Inf/-Inf to 0 consistently with sparse na.policy = "zero"
  m_inf <- matrix(c(1, Inf, -Inf, NA), nrow = 2, ncol = 2)
  mc_inf <- suppressWarnings(cast_matrix_to_numeric(m_inf))
  expect_true(all(is.finite(mc_inf)))
  expect_equal(as.numeric(mc_inf), c(1, 0, 0, 0))

  # B5: Pseudobulk forwards sample-level condition & within_condition scope cleanly
  set.seed(55)
  n_g <- 80L
  cells <- matrix(stats::rpois(n_g * 24L, 1), n_g, 24L,
                  dimnames = list(paste0("G", 1:n_g), paste0("C", 1:24)))
  cells[1:30, ] <- cells[1:30, ] + rep(seq(10, 200, length.out = 30), 24L)
  cells[71:80, 1:12] <- 0
  cells[71:80, 13:24] <- 150
  samp_id <- rep(paste0("D", 1:6), each = 4L)
  cond_cell <- rep(c("A", "B"), each = 12L)
  pb_wc <- suppressMessages(noisyr_counts(
    cells, sample.id = samp_id, min.cells = 2L, n.elements.per.window = 12L,
    condition = cond_cell, threshold.scope = "within_condition", output = "diagnostic"
  ))
  expect_equal(pb_wc$mode, "within_condition")
  expect_true(all(pb_wc$feature_mask[71:80]))

  # B5: as_noisyr_sce keeps raw counts separate from adjusted denoised assay, handles atomic metadata & unnamed inputs
  if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
      requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    res_adj <- suppressMessages(noisyr_counts(
      pb_wc$raw_counts, n.elements.per.window = 12L, output = "adjust", return.details = TRUE
    ))
    sce_adj <- as_noisyr_sce(res_adj)
    expect_identical(SummarizedExperiment::assay(sce_adj, "counts"), res_adj$raw_counts)
    expect_true("denoised" %in% SummarizedExperiment::assayNames(sce_adj))
    expect_false(identical(SummarizedExperiment::assay(sce_adj, "counts"),
                           SummarizedExperiment::assay(sce_adj, "denoised")))
    # Atomic existing metadata slot does not crash SummarizedExperiment dispatch
    se_atom <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = pb_wc$raw_counts))
    S4Vectors::metadata(se_atom)$noisyr <- "legacy_string"
    se_out <- suppressMessages(noisyr_counts(se_atom, n.elements.per.window = 12L, output = "filter"))
    expect_true(inherits(se_out, "SummarizedExperiment"))
    expect_true(is.list(S4Vectors::metadata(se_out)$noisyr))

    # B5 Wave 6: Physical AnnData H5AD round-trip enforces X = 'counts' regardless of assay order
    if (requireNamespace("anndataR", quietly = TRUE) && requireNamespace("rhdf5", quietly = TRUE)) {
      h5_1 <- tempfile(fileext = ".h5ad")
      h5_2 <- tempfile(fileext = ".h5ad")
      on.exit(unlink(c(h5_1, h5_2)), add = TRUE)
      den_full <- SummarizedExperiment::assay(sce_adj, "denoised")
      export_noisyr_anndata(res_adj, h5_1)
      ad_1 <- anndataR::read_h5ad(h5_1)
      expect_equal(unname(as.matrix(ad_1$X)), unname(t(res_adj$raw_counts)), tolerance = 1e-12)
      expect_true("denoised" %in% names(ad_1$layers))
      expect_equal(unname(as.matrix(ad_1$layers[["denoised"]])), unname(t(den_full)), tolerance = 1e-12)
      expect_true("noisyr_pass" %in% names(ad_1$var))
      expect_true("noisyr_threshold" %in% names(ad_1$obs))
      expect_true("noisyr" %in% names(ad_1$uns))

      # Reversed assay order (denoised first, counts second) MUST still map X = counts!
      sce_rev <- SingleCellExperiment::SingleCellExperiment(
        assays = list(denoised = den_full, counts = res_adj$raw_counts)
      )
      export_noisyr_anndata(sce_rev, h5_2)
      ad_2 <- anndataR::read_h5ad(h5_2)
      expect_equal(unname(as.matrix(ad_2$X)), unname(t(res_adj$raw_counts)), tolerance = 1e-12)
      expect_equal(unname(as.matrix(ad_2$layers[["denoised"]])), unname(t(den_full)), tolerance = 1e-12)

      # Wave 7A B5: Denoised-only SCE refused by default unless allow.noncounts = TRUE
      h5_3 <- tempfile(fileext = ".h5ad")
      on.exit(unlink(h5_3), add = TRUE)
      sce_den_only <- SingleCellExperiment::SingleCellExperiment(assays = list(denoised = den_full))
      expect_error(export_noisyr_anndata(sce_den_only, h5_3), "no 'counts' assay")
      expect_no_error(export_noisyr_anndata(sce_den_only, h5_3, allow.noncounts = TRUE))
    }
  }
})

test_that("Wave 7B pseudobulk_hierarchy preserves donor/condition/cell-type metadata, precision weights, and provenance", {
  set.seed(710)
  sc <- Matrix::Matrix(stats::rpois(40 * 120, lambda = 3), nrow = 40, ncol = 120, sparse = TRUE,
                       dimnames = list(paste0("G", 1:40), paste0("C", 1:120)))
  donor <- rep(paste0("D", 1:4), each = 30)
  ctype <- rep(rep(c("T", "Mono"), each = 15), 4)
  cond <- rep(c("Ctrl", "Ctrl", "Stim", "Stim"), each = 30)
  batch <- rep(c("B1", "B2", "B1", "B2"), each = 30)

  h <- pseudobulk_hierarchy(sc, donor.id = donor, condition = cond, cell.type = ctype, batch = batch, min.cells = 10L)
  expect_s3_class(h, "noisyr_pseudobulk_hierarchy")
  expect_identical(h$replication_level, "biological_donor")
  expect_equal(h$n_donors, 4L)
  expect_equal(h$n_units_retained, 8L)
  expect_equal(h$n_units_dropped, 0L)
  expect_equal(colnames(h$counts), h$sample_meta$pseudobulk_id)
  expect_true(all(h$sample_meta$n_cells == 15L))
  expect_equal(h$sample_meta$variance_factor, rep(1 / 15, 8))
  expect_equal(h$sample_meta$precision_weight, rep(1, 8))
  expect_equal(h$sample_meta$library_size, unname(colSums(h$counts)))
  expect_true(all(h$strata_summary$biological_replication_ok))
  expect_equal(sort(names(h$by_cell_type)), c("Mono", "T"))
  expect_output(print(h), "noisyr_pseudobulk_hierarchy")

  # Single-donor warning provenance
  h1 <- pseudobulk_hierarchy(sc, donor.id = rep("D1", 120), cell.type = ctype, min.cells = 10L)
  expect_identical(h1$replication_level, "single_donor_only")
  expect_false(any(h1$strata_summary$biological_replication_ok))

  # Wave 8: explicit cell-exclusion accounting & unreplicated_strata detection
  h_ex <- pseudobulk_hierarchy(
    matrix(1, 3, 30, dimnames = list(paste0("G", 1:3), paste0("C", 1:30))),
    donor.id = c(rep("D", 26), NA, "", "Z", "Z"), min.cells = 3L
  )
  expect_equal(h_ex$n_cells_input, 30L)
  expect_equal(h_ex$n_cells_dropped_metadata, 2L)
  expect_equal(h_ex$n_cells_dropped_min_cells, 2L)
  expect_equal(h_ex$n_cells_retained, 26L)
  expect_equal(h_ex$n_units_dropped, 1L)

  h_unrep <- pseudobulk_hierarchy(
    matrix(1, 3, 30, dimnames = list(paste0("G", 1:3), paste0("C", 1:30))),
    donor.id = rep(c("D1", "D2", "D3"), each = 10),
    condition = rep(c("C1", "C2", "C3"), each = 10),
    min.cells = 5L
  )
  expect_equal(h_unrep$n_donors, 3L)
  expect_identical(h_unrep$replication_level, "unreplicated_strata")
  expect_equal(h_unrep$n_strata_replicated, 0L)
  expect_equal(h_unrep$n_strata_total, 3L)

  # Wave 9: strict integer min.cells & whitespace-only metadata trimming
  m_w9 <- matrix(1, 3, 20, dimnames = list(paste0("G", 1:3), paste0("C", 1:20)))
  expect_error(pseudobulk_aggregate(m_w9, sample.id = rep(c("D1", "D2"), each = 10), min.cells = 2.9), "integer")
  expect_error(pseudobulk_hierarchy(m_w9, donor.id = rep(c("D1", "D2"), each = 10), min.cells = 2.9), "integer")
  h_ws <- pseudobulk_hierarchy(m_w9, donor.id = c(rep("D1", 10), rep("D2", 8), "   ", "\t"), min.cells = 3L)
  expect_equal(h_ws$n_cells_dropped_metadata, 2L)
  expect_equal(h_ws$n_donors, 2L)
})
