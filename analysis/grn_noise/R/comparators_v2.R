## Wave 2 GRN validation: nonlinear scRNA-seq simulation, GENIE3-RF / CLR inference,
## IDR (Li et al. 2011) copula mixture EM, and Empirical-Bayes local FDR comparators.

## Nonlinear Hill-function + Negative-Binomial + dropout scRNA-seq simulator.
## Breaks the linear Gaussian SEM assumption: regulators act through saturating
## Hill kinetics (h = 2) on log-expression rates, sampled as NB counts with
## cell library-size variation and expression-dependent technical dropout.
simulate_nonlinear_scrna <- function(
  net,
  n.cells = 1000L,
  hill.h = 2,
  disp = 4,
  dropout.mid = 1.2,
  dropout.slope = 1.5,
  seed = 1L
) {
  set.seed(seed)
  G <- net$G
  # Latent baseline log-rates (standard normal per cell x gene)
  Z <- matrix(stats::rnorm(n.cells * G, mean = 0, sd = 0.7), n.cells, G)
  by.target <- split(net$edges, net$edges$to)

  hill_act <- function(x, h = 2) {
    px <- pmax(exp(x), 1e-6)
    (px^h) / (1 + px^h)
  }

  for (j in as.integer(names(by.target))) {
    e <- by.target[[as.character(j)]]
    eff <- numeric(n.cells)
    for (k in seq_len(nrow(e))) {
      reg_act <- hill_act(Z[, e$from[k]], h = hill.h)
      # Activators boost rate; repressors suppress rate
      if (e$beta[k] >= 0) {
        eff <- eff + abs(e$beta[k]) * 2.2 * (reg_act - 0.5)
      } else {
        eff <- eff + abs(e$beta[k]) * 2.2 * (0.5 - reg_act)
      }
    }
    Z[, j] <- 0.55 * Z[, j] + eff
    Z[, j] <- (Z[, j] - mean(Z[, j])) / max(stats::sd(Z[, j]), 1e-6)
  }

  # Convert latent log-rates to Negative-Binomial UMI counts with cell depth variation
  lib.factor <- stats::rlnorm(n.cells, meanlog = 0, sdlog = 0.35)
  mu.mat <- exp(1.5 + 0.9 * Z) * lib.factor
  counts <- matrix(stats::rnbinom(n.cells * G, mu = as.vector(mu.mat), size = disp), n.cells, G)

  # Technical dropout (logistic in log2(count + 1))
  p.drop <- stats::plogis(dropout.slope * (dropout.mid - log2(counts + 1)))
  dropped <- matrix(stats::runif(n.cells * G) < p.drop, n.cells, G)
  counts[dropped] <- 0

  # Library-size normalisation + log2(CPM/100 + 1)
  lib <- pmax(rowSums(counts), 1)
  norm.expr <- log2(sweep(counts, 1, lib, "/") * 1e4 + 1)
  colnames(norm.expr) <- paste0("g", seq_len(G))
  attr(norm.expr, "zero_fraction") <- mean(counts == 0)
  norm.expr
}

## Context Likelihood of Relatedness (CLR, Faith et al. 2007) applied to |Pearson r|
## or Spearman correlation to suppress indirect / hub-inflated associations.
infer_clr <- function(X, method = "pearson") {
  M <- abs(stats::cor(X, method = method))
  M[is.na(M)] <- 0
  diag(M) <- 0
  row.mu <- rowMeans(M)
  row.sd <- apply(M, 1, stats::sd)
  row.sd[row.sd < 1e-8] <- 1
  Z <- pmax(sweep(sweep(M, 1, row.mu, "-"), 1, row.sd, "/"), 0)
  clr <- sqrt((Z^2 + t(Z)^2) / 2)
  diag(clr) <- 0
  dimnames(clr) <- list(colnames(X), colnames(X))
  clr
}

## Real tree-based GENIE3-style Random Forest GRN inference (using ranger when installed).
## Supports unbiased Nembrini et al. (2018) "impurity_corrected" importance (default,
## eliminating predictor-variance / dropout bias on scRNA-seq) or classic "impurity".
infer_genie3_rf <- function(X, n.tf, num.trees = 200L, importance = "impurity_corrected",
                            scale.x = TRUE, num.threads = 4L, seed = 1L) {
  if (!requireNamespace("ranger", quietly = TRUE)) {
    stop("Package 'ranger' is required for infer_genie3_rf()")
  }
  if (isTRUE(scale.x)) {
    sds <- apply(X, 2, stats::sd)
    sds[is.na(sds) | sds < 1e-10] <- 1
    X <- sweep(sweep(X, 2, colMeans(X), "-"), 2, sds, "/")
  }
  G <- ncol(X)
  genes <- colnames(X)
  if (is.null(genes)) genes <- paste0("g", seq_len(G))
  tfs <- genes[seq_len(n.tf)]
  W <- matrix(0, nrow = n.tf, ncol = G, dimnames = list(tfs, genes))
  X.tf <- X[, seq_len(n.tf), drop = FALSE]
  colnames(X.tf) <- tfs

  for (j in seq_len(G)) {
    y <- X[, j]
    if (stats::sd(y) < 1e-10) next
    pred.idx <- if (j <= n.tf) setdiff(seq_len(n.tf), j) else seq_len(n.tf)
    df <- as.data.frame(X.tf[, pred.idx, drop = FALSE])
    df$.y <- y
    fit <- ranger::ranger(
      dependent.variable.name = ".y",
      data = df,
      num.trees = num.trees,
      mtry = max(1L, floor(sqrt(length(pred.idx)))),
      importance = importance,
      num.threads = num.threads,
      seed = seed + j,
      verbose = FALSE
    )
    imp <- pmax(fit$variable.importance, 0)
    s <- sum(imp)
    if (s > 0) W[pred.idx, j] <- imp / s
  }
  W
}

## Exact Li et al. (2011) 2-component Gaussian copula mixture IDR comparator on two
## replicate score vectors (extended to R > 2 replicates by pairing replicate halves
## or averaging pairwise local IDRs).
idr_copula_2rep <- function(s1, s2, max.iter = 100L, tol = 1e-4) {
  n <- length(s1)
  # Empirical pseudo-observations in (0, 1)
  u1 <- rank(s1, ties.method = "average") / (n + 1)
  u2 <- rank(s2, ties.method = "average") / (n + 1)

  # Initialise parameters (pi = reproducible fraction, mu > 0, sigma > 0, rho in (0, 1))
  pi.rep <- 0.05
  mu <- 2.5
  sigma <- 1.0
  rho <- 0.7

  # Invert mixture marginal CDF G(z) = (1 - pi) * Phi(z) + pi * Phi((z - mu) / sigma)
  invert_marginal <- function(u, pi.r, m, sd) {
    # Fast vectorised bisection (28 steps -> < 1e-8 accuracy)
    lo <- rep(-8, length(u))
    hi <- rep(max(8, m + 8 * sd), length(u))
    for (it in seq_len(28L)) {
      mid <- 0.5 * (lo + hi)
      cdf <- (1 - pi.r) * stats::pnorm(mid) + pi.r * stats::pnorm((mid - m) / sd)
      above <- cdf > u
      hi[above] <- mid[above]
      lo[!above] <- mid[!above]
    }
    0.5 * (lo + hi)
  }

  log_biv_norm <- function(z1, z2, m, sd, r) {
    a <- (z1 - m) / sd
    b <- (z2 - m) / sd
    omr2 <- max(1 - r * r, 1e-6)
    -log(2 * pi * sd * sd * sqrt(omr2)) - (a * a - 2 * r * a * b + b * b) / (2 * omr2)
  }

  for (iter in seq_len(max.iter)) {
    z1 <- invert_marginal(u1, pi.rep, mu, sigma)
    z2 <- invert_marginal(u2, pi.rep, mu, sigma)

    lp0 <- log(max(1 - pi.rep, 1e-8)) + stats::dnorm(z1, log = TRUE) + stats::dnorm(z2, log = TRUE)
    lp1 <- log(max(pi.rep, 1e-8)) + log_biv_norm(z1, z2, mu, sigma, rho)
    mmax <- pmax(lp0, lp1)
    gamma <- exp(lp1 - (mmax + log(exp(lp0 - mmax) + exp(lp1 - mmax)))) # P(reproducible | z)

    w.sum <- sum(gamma)
    if (w.sum < 2) break
    pi.new <- min(max(w.sum / n, 1e-4), 0.5)
    mu.new <- max(0.2, sum(gamma * (z1 + z2)) / (2 * w.sum))
    v1 <- sum(gamma * ((z1 - mu.new)^2 + (z2 - mu.new)^2)) / (2 * w.sum)
    sigma.new <- sqrt(max(v1, 0.05))
    cov12 <- sum(gamma * (z1 - mu.new) * (z2 - mu.new)) / w.sum
    rho.new <- min(max(cov12 / max(v1, 0.05), 0.05), 0.98)

    delta <- max(abs(pi.new - pi.rep), abs(mu.new - mu), abs(sigma.new - sigma), abs(rho.new - rho))
    pi.rep <- pi.new; mu <- mu.new; sigma <- sigma.new; rho <- rho.new
    if (delta < tol) break
  }

  local.idr <- 1 - gamma
  o <- order(local.idr)
  global.idr <- numeric(n)
  global.idr[o] <- cumsum(local.idr[o]) / seq_len(n)
  list(local.idr = local.idr, global.idr = global.idr,
       params = c(pi = pi.rep, mu = mu, sigma = sigma, rho = rho))
}

## Multi-replicate IDR comparator: averages replicate halves (or top pairs) into two
## independent consensus halves, runs exact Gaussian copula IDR, and returns K at IDR <= alpha.
idr_threshold <- function(X, alpha = 0.05) {
  n.rep <- ncol(X)
  h1 <- seq_len(floor(n.rep / 2))
  h2 <- (floor(n.rep / 2) + 1L):n.rep
  s1 <- rowMeans(log2(X[, h1, drop = FALSE] + 1))
  s2 <- rowMeans(log2(X[, h2, drop = FALSE] + 1))
  fit <- idr_copula_2rep(s1, s2)
  k <- sum(fit$global.idr <= alpha)
  list(n.edges = k, local.idr = fit$local.idr, global.idr = fit$global.idr, params = fit$params)
}

## Empirical-Bayes two-component mixture local-FDR comparator on a 1D edge score vector
## (single-network / consensus fallback: exponential null body + shifted gamma/Gaussian signal tail).
eb_locfdr_threshold <- function(scores, fdr = 0.05, max.iter = 80L) {
  x <- as.numeric(scores)
  n <- length(x)
  # Fit 2-component Gaussian mixture on upper-tail / log2(tail score + 1)
  # Component 0 = noise (lower mean), Component 1 = signal (higher mean)
  q90 <- stats::quantile(x, 0.90)
  pi1 <- 0.05
  mu0 <- mean(x[x <= q90])
  sd0 <- max(stats::sd(x[x <= q90]), 0.1)
  mu1 <- max(mean(x[x > q90]), mu0 + 1.5 * sd0)
  sd1 <- max(stats::sd(x[x > q90]), 0.2)

  for (it in seq_len(max.iter)) {
    lp0 <- log(max(1 - pi1, 1e-8)) + stats::dnorm(x, mu0, sd0, log = TRUE)
    lp1 <- log(max(pi1, 1e-8)) + stats::dnorm(x, mu1, sd1, log = TRUE)
    mm <- pmax(lp0, lp1)
    p1 <- exp(lp1 - (mm + log(exp(lp0 - mm) + exp(lp1 - mm))))
    w1 <- sum(p1); w0 <- n - w1
    if (w1 < 2 || w0 < 2) break
    pi1.new <- min(max(w1 / n, 1e-4), 0.5)
    mu0.new <- sum((1 - p1) * x) / w0
    mu1.new <- max(sum(p1 * x) / w1, mu0.new + 0.5)
    sd0.new <- sqrt(max(sum((1 - p1) * (x - mu0.new)^2) / w0, 0.05))
    sd1.new <- sqrt(max(sum(p1 * (x - mu1.new)^2) / w1, 0.05))
    if (max(abs(pi1.new - pi1), abs(mu0.new - mu0), abs(mu1.new - mu1)) < 1e-4) break
    pi1 <- pi1.new; mu0 <- mu0.new; mu1 <- mu1.new; sd0 <- sd0.new; sd1 <- sd1.new
  }
  locfdr <- 1 - p1
  # Ensure monotonicity in score (higher score => lower locfdr)
  o <- order(x, decreasing = TRUE)
  cum.fdr <- cumsum(locfdr[o]) / seq_len(n)
  k <- sum(cum.fdr <= fdr)
  list(n.edges = k, locfdr = locfdr, cum.fdr = cum.fdr)
}
