simulate_counts <- function(n.genes = 2000, n.samples = 5, seed = 1){
  set.seed(seed)
  mu <- stats::rlnorm(n.genes, meanlog = 3, sdlog = 2)
  sapply(seq_len(n.samples), function(j) stats::rnbinom(n.genes, mu = mu, size = 2))
}

# the pairwise loop of noisyr <= 1.1.0, kept as the reference implementation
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
      out[idx, j] <- mean(sim[sim != 0])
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
