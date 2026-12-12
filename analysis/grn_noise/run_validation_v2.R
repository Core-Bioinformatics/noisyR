## Wave 5 GRN validation, calibration & stress-gate suite:
## Evaluates noisyr::noisyr_adjacency() (top-set overlap default, exact & joint FWER
## calibration, within_target / Curveball degree_preserving / expected_degree nulls,
## lcb rule, streaming) against IDR (Li et al. 2011), Empirical-Bayes locfdr,
## pooled Permutation FDR (5%), Stability Selection, and Oracle across:
##   0. Quantitative Stress & Calibration Gates: C1 density tracking (200..20,000),
##      C2 independent per-fold strengths, G1 multi-trial null FWER, G2 target-hub
##      degree-heterogeneity null (Curveball degree_preserving vs expected_degree).
##   1. Nonlinear Hill-kinetics + Negative-Binomial + scRNA-seq dropout (G=400 & G=1500)
##      with real GENIE3-RF (bounded thread budget), Ridge, and CLR — evaluating
##      streaming on actual selected edge identities and its own consensus ranking AUPR.
##   2. Simulated Intervention-Response Sensitivity (synthetic knock-down response
##      generated from the simulation's true weight matrix W_true with independent
##      observation noise — NOT real experimental Perturb-seq data).
##   3. Matched-distribution Regulator QC (cell-permuted decoy TFs passing through
##      the exact same preprocessing and inference pipeline).
##
## Usage: Rscript analysis/grn_noise/run_validation_v2.R [out_dir] [n_cores]

args <- commandArgs(trailingOnly = TRUE)
out.dir <- if (length(args) >= 1L) args[1L] else "analysis/grn_noise/results"
n.cores <- if (length(args) >= 2L) as.integer(args[2L]) else 4L
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(noisyr))
source("analysis/grn_noise/R/simulate.R")
source("analysis/grn_noise/R/adjacency_noise.R")
source("analysis/grn_noise/R/comparators_v2.R")

eval_full_cut <- function(full.adj, symmetric, k, truth.lin) {
  idx <- edge_index(full.adj, symmetric)
  w <- abs(as.numeric(full.adj[idx]))
  k.eff <- min(as.integer(k), length(w))
  if (k.eff <= 0L) {
    return(data.frame(n.edges = 0L, TP = 0L, precision = NA_real_, recall = 0, F1 = 0))
  }
  sel <- idx[order(w, decreasing = TRUE)[seq_len(k.eff)]]
  eval_selection(sel, truth.lin)
}

eval_edge_table <- function(sel.tbl, full.adj, symmetric, truth.lin) {
  if (is.null(sel.tbl) || nrow(sel.tbl) == 0L) {
    return(data.frame(n.edges = 0L, TP = 0L, precision = NA_real_, recall = 0, F1 = 0))
  }
  rn <- rownames(full.adj)
  cn <- colnames(full.adj)
  nr <- nrow(full.adj)
  ri <- match(sel.tbl$from, rn)
  cj <- match(sel.tbl$to, cn)
  ok <- !is.na(ri) & !is.na(cj)
  ri <- ri[ok]; cj <- cj[ok]
  if (symmetric) {
    lo <- pmin(ri, cj); hi <- pmax(ri, cj)
    lin <- lo + (hi - 1L) * nr
  } else {
    lin <- ri + (cj - 1L) * nr
  }
  eval_selection(unique(lin), truth.lin)
}

## 0. Quantitative Stress & Calibration Gates ----------------------------------
cat("=== Stress Gate 1: C1 density tracking (dense G=2000, top.m=NULL, 4 reps) ===\n")
set.seed(100L)
G_c1 <- 2000L
n_cand_c1 <- G_c1 * (G_c1 - 1L)
cand_c1 <- which(row(matrix(0, G_c1, G_c1)) != col(matrix(0, G_c1, G_c1)))
c1_rows <- list()
for (k_true in c(200L, 1000L, 4000L, 20000L)) {
  true_idx <- sample(cand_c1, k_true)
  base_sig <- stats::rlnorm(k_true, meanlog = 2.6, sdlog = 0.4)
  reps_c1 <- lapply(1:4, function(r) {
    m <- matrix(stats::rlnorm(G_c1 * G_c1, 0, 0.5), G_c1, G_c1)
    m[true_idx] <- m[true_idx] + base_sig * stats::rlnorm(k_true, 0, 0.25)
    diag(m) <- 0
    m
  })
  t_c1 <- system.time(
    res_c1 <- suppressMessages(noisyr::noisyr_adjacency(reps_c1, symmetric = FALSE, similarity.threshold = 0.30))
  )[3]
  ev <- eval_selection(res_c1$selected, true_idx)
  c1_rows[[length(c1_rows) + 1L]] <- cbind(data.frame(gate = "C1_density_tracking", k_true = k_true, time_s = round(t_c1, 2)), ev)
  cat(sprintf("  K_true=%5d -> K_est=%5d  prec=%.3f  rec=%.3f  F1=%.3f  (%.2fs)\n",
              k_true, ev$n.edges, ev$precision, ev$recall, ev$F1, t_c1))
}

cat("\n=== Stress Gate 2: C2 independent per-fold strengths (G=1000, top.m=50000, 4 reps) ===\n")
G_c2 <- 1000L
cand_c2 <- which(row(matrix(0, G_c2, G_c2)) != col(matrix(0, G_c2, G_c2)))
for (k_true in c(200L, 4000L, 20000L)) {
  set.seed(200L + k_true)
  true_idx <- sample(cand_c2, k_true)
  reps_c2 <- lapply(1:4, function(r) {
    m <- matrix(stats::rlnorm(G_c2 * G_c2, 0, 0.5), G_c2, G_c2)
    # Completely independent random strength per fold (shuffles internal order!)
    m[true_idx] <- m[true_idx] + stats::rlnorm(k_true, meanlog = 3.0, sdlog = 0.5)
    diag(m) <- 0
    m
  })
  res_c2 <- suppressMessages(noisyr::noisyr_adjacency(reps_c2, symmetric = FALSE, top.m = 50000L, similarity.threshold = 0.30))
  ev <- eval_selection(res_c2$selected, true_idx)
  c1_rows[[length(c1_rows) + 1L]] <- cbind(data.frame(gate = "C2_indep_strengths", k_true = k_true, time_s = NA_real_), ev)
  cat(sprintf("  K_true=%5d -> K_est=%5d  prec=%.3f  rec=%.3f  F1=%.3f\n",
              k_true, ev$n.edges, ev$precision, ev$recall, ev$F1))
}

cat("\n=== Stress Gate 3: Multi-trial Null FWER (G1) & Degree-Heterogeneity Null (G2) ===\n")
z_reps <- lapply(1:3, function(r) matrix(0, 50L, 50L))
res_zero <- suppressMessages(noisyr::noisyr_adjacency(z_reps, symmetric = FALSE))
stopifnot(res_zero$n.edges == 0L, identical(res_zero$status, "insufficient_evidence"))

# C1 quantitative acceptance assertions
c1_only <- do.call(rbind, c1_rows[vapply(c1_rows, function(x) x$gate == "C1_density_tracking", logical(1))])
stopifnot(all(diff(c1_only$n.edges) > 0), all(abs(c1_only$n.edges - c1_only$k_true) / c1_only$k_true < 0.35),
          all(c1_only$F1 > 0.70))

# G1: 200-trial fast independent uniform null check (full 2,000-trial sweep runs in separate calibration script)
set.seed(303L)
g1_fp <- mean(vapply(seq_len(200L), function(t) {
  rr <- lapply(1:2, function(r) { m <- matrix(stats::runif(35L * 35L), 35L, 35L); diag(m) <- 0; m })
  suppressMessages(noisyr::noisyr_adjacency(rr, symmetric = FALSE, similarity.threshold = 0.30, warn.overlap = FALSE)$n.edges > 0L)
}, logical(1)))
cat(sprintf("  All-zero: K=%d status=%s | G1 200-trial null FWER (N=1190, R=2, thr=0.30): %.3f\n",
            res_zero$n.edges, res_zero$status, g1_fp))
stopifnot(g1_fp <= 0.08)

# G2: 20-trial target-hub null gate (5 hot targets at 20x background)
set.seed(304L)
g2_res <- vapply(seq_len(20L), function(t) {
  rr <- lapply(1:3, function(r) {
    m <- matrix(stats::rexp(40L * 40L, 1), 40L, 40L, dimnames = list(paste0("TF", 1:40), paste0("G", 1:40)))
    m[, 1:5] <- m[, 1:5] * 20
    diag(m) <- 0; m
  })
  c(
    exch = suppressMessages(noisyr::noisyr_adjacency(rr, symmetric = FALSE, null.model = "exchangeable", warn.overlap = FALSE)$n.edges),
    wt   = suppressMessages(noisyr::noisyr_adjacency(rr, symmetric = FALSE, null.model = "within_target", warn.overlap = FALSE)$n.edges),
    deg  = suppressMessages(noisyr::noisyr_adjacency(rr, symmetric = FALSE, null.model = "degree_preserving", n.perm = 199L, seed = t, warn.overlap = FALSE)$n.edges),
    expd = suppressMessages(noisyr::noisyr_adjacency(rr, symmetric = FALSE, null.model = "expected_degree", warn.overlap = FALSE)$n.edges)
  )
}, numeric(4))
cat(sprintf("  G2 target-hub null (20 trials): mean K exchangeable=%.1f | within_target=%.1f | degree_preserving=%.1f | expected_degree=%.1f\n",
            mean(g2_res["exch", ]), mean(g2_res["wt", ]), mean(g2_res["deg", ]), mean(g2_res["expd", ])))
stopifnot(mean(g2_res["wt", ]) <= 5, mean(g2_res["deg", ]) <= 5)

stress_df <- do.call(rbind, c1_rows)
utils::write.csv(stress_df, file.path(out.dir, "stress_gates_v4.csv"), row.names = FALSE)

## 1. Nonlinear scRNA-seq Comparator Validation --------------------------------
run_scenario <- function(label, expr, net, infer.fn, symmetric, top.m, n.rep = 3L, n.cores = 4L) {
  t0 <- proc.time()[3]
  truth.lin <- truth_index(net, symmetric = symmetric)
  cat(sprintf("\n=== Scenario: %s (G=%d, TFs=%d, cells=%d, reps=%d, true=%d) ===\n",
              label, net$G, net$n.tf, nrow(expr), n.rep, length(truth.lin)))

  reps <- infer_grn_replicates(expr, infer.fn, n.rep = n.rep, by = "rows",
                               seed = 42L, include.full = TRUE, n.cores = n.cores)
  full.adj <- reps$full.adj
  idx <- edge_index(full.adj, symmetric)
  w.full <- abs(as.numeric(full.adj[idx]))

  # Ranking AUPR computed strictly for each method's own ranking
  pr.full <- pr_curve(w.full, idx %in% truth.lin)
  rows <- list()
  add_row <- function(method, ranking_type, rank_aupr, ev, extra = "") {
    rows[[length(rows) + 1L]] <<- cbind(
      data.frame(scenario = label, G = net$G, n_rep = n.rep, method = method,
                 ranking_source = ranking_type, ranking_aupr = round(rank_aupr, 4),
                 stringsAsFactors = FALSE),
      ev,
      data.frame(note = extra, stringsAsFactors = FALSE)
    )
    cat(sprintf("  %-32s [%-9s AUPR=%.3f]: K=%5d  prec=%.3f  rec=%.3f  F1=%.3f  %s\n",
                method, ranking_type, rank_aupr, ev$n.edges,
                ifelse(is.na(ev$precision), 0, ev$precision),
                ev$recall, ev$F1, extra))
  }
  add_row("oracle (full-rank)", "full", pr.full$aupr,
          eval_full_cut(full.adj, symmetric, pr.full$best.k, truth.lin))

  # 1. noisyR Wave 3 default top-set overlap (thr = 0.30) + full-rank K
  t_ts <- system.time(
    res_ts <- suppressMessages(suppressWarnings(
      noisyr::noisyr_adjacency(reps, symmetric = symmetric, top.m = top.m,
                               similarity.measure = "topset", similarity.threshold = 0.30,
                               n.cores = n.cores)
    ))
  )[3]
  add_row("noisyR-topset (0.30) + full", "full", pr.full$aupr,
          eval_selection(res_ts$selected, truth.lin),
          sprintf("status=%s t=%.2fs", res_ts$status, t_ts))

  # 2. noisyR Wave 3 auto-calibrated top-set overlap + full-rank K
  res_auto <- suppressMessages(suppressWarnings(
    noisyr::adjacency_edges_from_curves(res_ts$curves, res_ts$edges,
                                        similarity.threshold = "auto", full.adj = full.adj)
  ))
  add_row("noisyR-topset (auto) + full", "full", pr.full$aupr,
          eval_selection(res_auto$selected, truth.lin),
          sprintf("tau=%.2f", stats::median(res_auto$tau.used, na.rm = TRUE)))

  # 3. noisyR Wave 3 consensus ranking (evaluated on its OWN consensus ranking AUPR)
  res_cons <- suppressMessages(suppressWarnings(
    noisyr::adjacency_edges_from_curves(res_ts$curves, res_ts$edges,
                                        similarity.threshold = "auto", full.adj = NULL)
  ))
  cons.w <- numeric(length(idx))
  cons.w[res_ts$edges$kept] <- res_ts$edges$consensus.score
  pr.cons <- pr_curve(cons.w, idx %in% truth.lin)
  add_row("noisyR-topset (auto) consensus", "consensus", pr.cons$aupr,
          eval_selection(res_cons$selected, truth.lin))

  # 3b. noisyR structure-conditioned null (within_target for directed, degree_preserving for undirected)
  nm_cond <- if (symmetric) "degree_preserving" else "within_target"
  res_wt <- suppressMessages(suppressWarnings(
    noisyr::noisyr_adjacency(reps, symmetric = symmetric, top.m = top.m,
                             null.model = nm_cond, similarity.threshold = 0.30,
                             n.cores = n.cores)
  ))
  add_row(paste0("noisyR-topset ", nm_cond), "full", pr.full$aupr,
          eval_selection(res_wt$selected, truth.lin),
          sprintf("status=%s", res_wt$status))

  # 4. noisyR single-pass streaming evaluated on ACTUAL selected edge identities & OWN consensus ranking AUPR!
  streams <- lapply(reps$adj.list, noisyr::stream_dense_blocks, symmetric = symmetric, block.cols = 100L)
  t_st <- system.time(
    res_st <- suppressMessages(suppressWarnings(
      noisyr::noisyr_adjacency_streaming(streams, top.m = top.m, symmetric = symmetric,
                                         full.adj = NULL, two.pass = FALSE,
                                         similarity.measure = "topset", similarity.threshold = "auto",
                                         n.cores = n.cores, seed = 1L)
    ))
  )[3]
  st.et <- res_st$edges$edge.table
  st.ri <- match(st.et$from, rownames(full.adj))
  st.cj <- match(st.et$to, colnames(full.adj))
  st.lin <- if (symmetric) pmin(st.ri, st.cj) + (pmax(st.ri, st.cj) - 1L) * nrow(full.adj) else st.ri + (st.cj - 1L) * nrow(full.adj)
  st.w <- numeric(length(idx))
  st.pos <- match(st.lin, idx)
  st.ok <- !is.na(st.pos)
  st.w[st.pos[st.ok]] <- res_st$edges$consensus.score[st.ok]
  pr.st <- pr_curve(st.w, idx %in% truth.lin)
  add_row("noisyR-streaming (own ranking)", "stream_cons", pr.st$aupr,
          eval_edge_table(res_st$selected.edges, full.adj, symmetric, truth.lin),
          sprintf("t=%.2fs", t_st))

  # 5. IDR (Li et al. 2011) + full-rank K
  t_idr <- system.time(idr_fit <- idr_threshold(res_ts$edges$X, alpha = 0.05))[3]
  add_row("IDR (alpha=0.05) + full", "full", pr.full$aupr,
          eval_full_cut(full.adj, symmetric, idr_fit$n.edges, truth.lin),
          sprintf("t=%.2fs", t_idr))

  # 6. EB-locfdr + full-rank K
  t_eb <- system.time(eb_fit <- eb_locfdr_threshold(res_ts$edges$consensus.score, fdr = 0.05))[3]
  add_row("EB-locfdr (0.05) + full", "full", pr.full$aupr,
          eval_full_cut(full.adj, symmetric, eb_fit$n.edges, truth.lin),
          sprintf("t=%.2fs", t_eb))

  # 7. Pooled multi-permutation null (B = 5 permutations, FDR 5%)
  t_perm <- system.time({
    null_ws <- unlist(lapply(seq_len(5L), function(bp) {
      na <- infer.fn(permute_expression(expr, seed = 90L + bp))
      abs(as.numeric(na[idx]))
    }), use.names = FALSE)
    perm_res <- permutation_threshold(w.full, null_ws, fdr = 0.05)
  })[3]
  add_row("permutation (5x pooled FDR 5%)", "full", pr.full$aupr,
          eval_full_cut(full.adj, symmetric, perm_res$n.edges, truth.lin),
          sprintf("t=%.2fs", t_perm))

  # 8. Stability selection (evaluated on its OWN selection frequency ranking)
  st_edges <- list(X = res_ts$edges$X, kept = res_ts$edges$kept, idx = res_ts$edges$idx,
                   n = res_ts$edges$n, top.m = res_ts$edges$top.m)
  stab <- stability_selection(st_edges, ev = net$G / 20, pi.thr = 0.8)
  stab.w <- numeric(length(idx))
  stab.w[res_ts$edges$kept] <- rowMeans(res_ts$edges$X >= (res_ts$edges$n / max(1, stab$q) - 1))
  pr.stab <- pr_curve(stab.w, idx %in% truth.lin)
  add_row("stability selection", "stability", pr.stab$aupr,
          eval_selection(stab$selected, truth.lin),
          sprintf("q=%d", stab$q))

  cat(sprintf("  Scenario total time: %.2fs\n", proc.time()[3] - t0))
  do.call(rbind, rows)
}

all.res <- list()
net400 <- simulate_network(400L, frac.tf = 0.1, mean.indegree = 2, seed = 10L)
expr_nl <- simulate_nonlinear_scrna(net400, n.cells = 1200L, seed = 10L)
cat(sprintf("\nNonlinear scRNA-seq zero fraction: %.1f%%\n", 100 * attr(expr_nl, "zero_fraction")))

if (requireNamespace("ranger", quietly = TRUE)) {
  rf_rep_cores <- min(n.cores, 3L)
  rf_inner_threads <- max(1L, as.integer(floor(n.cores / rf_rep_cores)))
  all.res[[length(all.res) + 1L]] <- run_scenario(
    "nonlinear_scRNA_GENIE3_RF_G400", expr_nl, net400,
    infer.fn = function(x) infer_genie3_rf(x, n.tf = net400$n.tf, num.trees = 200L,
                                           importance = "impurity_corrected",
                                           scale.x = TRUE, num.threads = rf_inner_threads, seed = 1L),
    symmetric = FALSE, top.m = 10L * net400$G, n.rep = 3L, n.cores = rf_rep_cores
  )
}

all.res[[length(all.res) + 1L]] <- run_scenario(
  "nonlinear_scRNA_ridge_G400", expr_nl, net400,
  infer.fn = function(x) infer_ridge(x, n.tf = net400$n.tf),
  symmetric = FALSE, top.m = 10L * net400$G, n.rep = 3L, n.cores = n.cores
)

all.res[[length(all.res) + 1L]] <- run_scenario(
  "nonlinear_scRNA_CLR_G400", expr_nl, net400,
  infer.fn = function(x) infer_clr(x, method = "spearman"),
  symmetric = TRUE, top.m = 10L * net400$G, n.rep = 3L, n.cores = n.cores
)

net1500 <- simulate_network(1500L, frac.tf = 0.1, mean.indegree = 2, seed = 20L)
expr_nl1500 <- simulate_nonlinear_scrna(net1500, n.cells = 1500L, seed = 20L)
all.res[[length(all.res) + 1L]] <- run_scenario(
  "nonlinear_scRNA_ridge_G1500", expr_nl1500, net1500,
  infer.fn = function(x) infer_ridge(x, n.tf = net1500$n.tf),
  symmetric = FALSE, top.m = 10L * net1500$G, n.rep = 3L, n.cores = n.cores
)

## 2. Matched-Distribution Regulator QC (cell-permuted decoys, same pipeline) --
cat("\n=== Matched Regulator QC (40 active TFs + 25 cell-permuted decoy TFs, G=400) ===\n")
set.seed(77L)
n_decoy <- 25L
decoy_src <- sample(seq_len(net400$n.tf), n_decoy, replace = FALSE)
# Permute cells independently per decoy TF so marginals/dropouts match active TFs identically
decoy_mat <- vapply(decoy_src, function(j) sample(expr_nl[, j]), numeric(nrow(expr_nl)))
colnames(decoy_mat) <- paste0("decoy_tf", seq_len(n_decoy))
expr_qc <- cbind(expr_nl[, seq_len(net400$n.tf)], decoy_mat, expr_nl[, (net400$n.tf + 1L):ncol(expr_nl)])
n_tf_tot <- net400$n.tf + n_decoy
reps_qc <- infer_grn_replicates(
  expr_qc,
  function(x) infer_ridge(x, n.tf = n_tf_tot),
  n.rep = 3L, seed = 42L, include.full = FALSE, n.cores = n.cores
)
reg_qc <- noisyr::calculate_regulator_reproducibility(reps_qc, method = "pearson", similarity.threshold = 0.3)
active_tfs <- paste0("g", unique(net400$edges$from))
reg_qc$is_active <- reg_qc$regulator %in% active_tfs
pos_s <- reg_qc$mean_similarity[reg_qc$is_active]
neg_s <- reg_qc$mean_similarity[!reg_qc$is_active]
auroc <- mean(outer(pos_s, neg_s, ">") + 0.5 * outer(pos_s, neg_s, "=="))
cat(sprintf("  Active TFs (%d): median sim=%.3f | Matched Decoy TFs (%d): median sim=%.3f | AUROC=%.4f\n",
            length(pos_s), stats::median(pos_s), length(neg_s), stats::median(neg_s), auroc))
cat(sprintf("  Calibrated (thr=0.30 & q<=0.05): TPR=%.3f, FPR=%.3f\n",
            mean(reg_qc$reproducible[reg_qc$is_active]),
            mean(reg_qc$reproducible[!reg_qc$is_active])))

## 2b. Simulated Intervention-Response Sensitivity (synthetic W_true knock-down) --
cat("\n=== Simulated Intervention-Response Sensitivity (G=400, synthetic W_true knock-down) ===\n")
set.seed(808L)
# Note: synthetic intervention response derived from the simulation's true weight
# matrix W_true with independent Gaussian noise (tests sensitivity to simulated
# causal cascade under observational GRN noise; not real experimental Perturb-seq).
reps_p <- infer_grn_replicates(expr_nl, function(x) infer_ridge(x, n.tf = net400$n.tf),
                               n.rep = 3L, seed = 42L, include.full = TRUE, n.cores = n.cores)
res_p <- suppressMessages(suppressWarnings(
  noisyr::noisyr_adjacency(reps_p, symmetric = FALSE, top.m = 10L * net400$G, similarity.threshold = 0.30)
))
W_true <- matrix(0, net400$G, net400$G)
W_true[cbind(net400$edges$from, net400$edges$to)] <- net400$edges$beta
pert_hits <- matrix(FALSE, net400$n.tf, net400$G)
for (tf_i in seq_len(net400$n.tf)) {
  eff <- abs(W_true[tf_i, ]) * 0.8 + abs(as.numeric(W_true[tf_i, ] %*% W_true)) * 0.25
  z_obs <- eff * sqrt(200) / 1.5 + stats::rnorm(net400$G, 0, 1)
  p_pert <- 2 * stats::pnorm(-abs(z_obs))
  pert_hits[tf_i, ] <- stats::p.adjust(p_pert, method = "BH") <= 0.05
}
pert_hits[cbind(seq_len(net400$n.tf), seq_len(net400$n.tf))] <- FALSE
sel_tf <- match(res_p$selected.edges$from, paste0("g", seq_len(net400$G)))
sel_tg <- match(res_p$selected.edges$to, paste0("g", seq_len(net400$G)))
ok_p <- !is.na(sel_tf) & sel_tf <= net400$n.tf & !is.na(sel_tg)
sel_hit_rate <- mean(pert_hits[cbind(sel_tf[ok_p], sel_tg[ok_p])])
bg_hit_rate <- mean(pert_hits[row(pert_hits) != col(pert_hits)])
cat(sprintf("  noisyR selected K=%d -> simulated intervention-response rate=%.3f vs background=%.3f (enrichment=%.1fx)\n",
            res_p$n.edges, sel_hit_rate, bg_hit_rate, sel_hit_rate / max(bg_hit_rate, 1e-6)))

summary_df <- do.call(rbind, all.res)
utils::write.csv(summary_df, file.path(out.dir, "validation_v4_summary.csv"), row.names = FALSE)
utils::write.csv(reg_qc, file.path(out.dir, "regulator_qc_v4.csv"), row.names = FALSE)
cat("\nSaved results to:", file.path(out.dir, "validation_v4_summary.csv"), "\n")
