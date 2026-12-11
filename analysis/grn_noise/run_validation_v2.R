## Wave 2 GRN validation suite:
## Compares noisyr::noisyr_adjacency() and noisyr_adjacency_streaming() against
## IDR (Li et al. 2011), Empirical-Bayes locfdr, Permutation FDR (5%), Stability
## Selection, and Oracle across:
##   1. Linear Gaussian SEM + Ridge (baseline)
##   2. Nonlinear Hill-kinetics + Negative-Binomial + scRNA-seq dropout + GENIE3-RF
##   3. Nonlinear Hill-kinetics + Negative-Binomial + scRNA-seq dropout + Ridge
##   4. Nonlinear Hill-kinetics + Negative-Binomial + scRNA-seq dropout + CLR (undirected)
## Plus regulator-level reproducibility QC evaluation (active vs decoy TFs).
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
  w <- as.numeric(full.adj[idx])
  k.eff <- min(as.integer(k), length(w))
  if (k.eff <= 0L) {
    return(data.frame(n.edges = 0L, TP = 0L, precision = NA_real_, recall = 0, F1 = 0))
  }
  sel <- idx[order(w, decreasing = TRUE)[seq_len(k.eff)]]
  eval_selection(sel, truth.lin)
}

run_scenario <- function(label, expr, net, infer.fn, symmetric, top.m, n.rep = 5L, n.cores = 4L) {
  t0 <- proc.time()[3]
  truth.lin <- truth_index(net, symmetric = symmetric)
  cat(sprintf("\n=== Scenario: %s (G=%d, TFs=%d, cells=%d, true=%d) ===\n",
              label, net$G, net$n.tf, nrow(expr), length(truth.lin)))

  reps <- infer_grn_replicates(expr, infer.fn, n.rep = n.rep, by = "rows",
                               seed = 42L, include.full = TRUE, n.cores = n.cores)
  full.adj <- reps$full.adj
  idx <- edge_index(full.adj, symmetric)
  w.full <- as.numeric(full.adj[idx])

  # 1. Oracle (best possible F1 on full-data ranking)
  pr <- pr_curve(w.full, idx %in% truth.lin)
  rows <- list()
  add_row <- function(method, ev, extra = "") {
    rows[[length(rows) + 1L]] <<- cbind(
      data.frame(scenario = label, G = net$G, method = method, aupr = round(pr$aupr, 4),
                 stringsAsFactors = FALSE),
      ev,
      data.frame(note = extra, stringsAsFactors = FALSE)
    )
    cat(sprintf("  %-30s: K=%5d  prec=%.3f  rec=%.3f  F1=%.3f  %s\n",
                method, ev$n.edges, ifelse(is.na(ev$precision), 0, ev$precision),
                ev$recall, ev$F1, extra))
  }
  add_row("oracle (full-rank)", eval_full_cut(full.adj, symmetric, pr$best.k, truth.lin),
          sprintf("AUPR=%.3f", pr$aupr))

  # 2. noisyR chance-adjusted concordance (v2 default, null.adjust = TRUE) + full-rank K
  t_nr <- system.time(
    res_nr <- suppressMessages(suppressWarnings(
      noisyr::noisyr_adjacency(reps, symmetric = symmetric, top.m = top.m,
                               null.adjust = TRUE, n.cores = n.cores)
    ))
  )[3]
  add_row("noisyR-concordance (adj)+full", eval_selection(res_nr$selected, truth.lin),
          sprintf("t=%.2fs", t_nr))

  # 2b. noisyR raw concordance (null.adjust = FALSE) for direct ablation comparison
  res_raw <- suppressMessages(suppressWarnings(
    noisyr::noisyr_adjacency(reps, symmetric = symmetric, top.m = top.m,
                             null.adjust = FALSE, n.cores = n.cores)
  ))
  add_row("noisyR-concordance (raw)+full", eval_selection(res_raw$selected, truth.lin))

  # 3. noisyR streaming quantile-sketch + full-rank K
  streams <- lapply(reps$adj.list, noisyr::stream_dense_blocks, symmetric = symmetric, block.cols = 100L)
  t_st <- system.time(
    res_st <- suppressMessages(suppressWarnings(
      noisyr::noisyr_adjacency_streaming(streams, top.m = top.m, symmetric = symmetric,
                                         full.adj = full.adj, two.pass = TRUE,
                                         null.adjust = TRUE, sketch.size = 5000L,
                                         n.cores = n.cores, seed = 1L)
    ))
  )[3]
  add_row("noisyR-streaming + full", eval_selection(res_st$selected, truth.lin),
          sprintf("t=%.2fs", t_st))

  # 4. IDR (Li et al. 2011 Gaussian copula mixture on replicate halves) + full-rank K
  t_idr <- system.time(idr_fit <- idr_threshold(res_nr$edges$X, alpha = 0.05))[3]
  add_row("IDR (alpha=0.05) + full", eval_full_cut(full.adj, symmetric, idr_fit$n.edges, truth.lin),
          sprintf("t=%.2fs pi=%.3f rho=%.2f", t_idr, idr_fit$params["pi"], idr_fit$params["rho"]))

  # 5. Empirical-Bayes local FDR on consensus log2 tail scores + full-rank K
  t_eb <- system.time(eb_fit <- eb_locfdr_threshold(res_nr$edges$consensus.score, fdr = 0.05))[3]
  add_row("EB-locfdr (0.05) + full", eval_full_cut(full.adj, symmetric, eb_fit$n.edges, truth.lin),
          sprintf("t=%.2fs", t_eb))

  # 6. Permutation null (FDR 5%)
  t_perm <- system.time({
    null.adj <- infer.fn(permute_expression(expr, seed = 99L))
    perm_res <- permutation_threshold(w.full, as.numeric(null.adj[idx]), fdr = 0.05)
  })[3]
  add_row("permutation (FDR 5%)", eval_full_cut(full.adj, symmetric, perm_res$n.edges, truth.lin),
          sprintf("t=%.2fs", t_perm))

  # 7. Stability selection (E[V] <= G/20)
  st_edges <- list(X = res_nr$edges$X, kept = res_nr$edges$kept, idx = res_nr$edges$idx,
                   n = res_nr$edges$n, top.m = res_nr$edges$top.m)
  stab <- stability_selection(st_edges, ev = net$G / 20, pi.thr = 0.8)
  add_row("stability selection", eval_selection(stab$selected, truth.lin),
          sprintf("q=%d", stab$q))

  cat(sprintf("  Scenario total time: %.2fs\n", proc.time()[3] - t0))
  do.call(rbind, rows)
}

all.res <- list()

# Scenario 1: Nonlinear Hill + NB + scRNA-seq dropout (G = 400, 1200 cells)
net400 <- simulate_network(400L, frac.tf = 0.1, mean.indegree = 2, seed = 10L)
expr_nl <- simulate_nonlinear_scrna(net400, n.cells = 1200L, seed = 10L)
cat(sprintf("Nonlinear scRNA-seq zero fraction: %.1f%%\n", 100 * attr(expr_nl, "zero_fraction")))

# 1a. Real GENIE3-RF (tree-based, nonlinear, unbiased impurity_corrected importance)
if (requireNamespace("ranger", quietly = TRUE)) {
  all.res[[length(all.res) + 1L]] <- run_scenario(
    "nonlinear_scRNA_GENIE3_RF_G400", expr_nl, net400,
    infer.fn = function(x) infer_genie3_rf(x, n.tf = net400$n.tf, num.trees = 200L,
                                           importance = "impurity_corrected",
                                           scale.x = TRUE, num.threads = 8L, seed = 1L),
    symmetric = FALSE, top.m = 10L * net400$G, n.rep = 5L, n.cores = min(n.cores, 5L)
  )
}

# 1b. Ridge on nonlinear scRNA-seq
all.res[[length(all.res) + 1L]] <- run_scenario(
  "nonlinear_scRNA_ridge_G400", expr_nl, net400,
  infer.fn = function(x) infer_ridge(x, n.tf = net400$n.tf),
  symmetric = FALSE, top.m = 10L * net400$G, n.rep = 5L, n.cores = n.cores
)

# 1c. CLR (undirected indirect-edge-suppressed) on nonlinear scRNA-seq
all.res[[length(all.res) + 1L]] <- run_scenario(
  "nonlinear_scRNA_CLR_G400", expr_nl, net400,
  infer.fn = function(x) infer_clr(x, method = "spearman"),
  symmetric = TRUE, top.m = 10L * net400$G, n.rep = 5L, n.cores = n.cores
)

# Scenario 2: Larger scale nonlinear scRNA-seq + Ridge (G = 1500, 1500 cells)
net1500 <- simulate_network(1500L, frac.tf = 0.1, mean.indegree = 2, seed = 20L)
expr_nl1500 <- simulate_nonlinear_scrna(net1500, n.cells = 1500L, seed = 20L)
all.res[[length(all.res) + 1L]] <- run_scenario(
  "nonlinear_scRNA_ridge_G1500", expr_nl1500, net1500,
  infer.fn = function(x) infer_ridge(x, n.tf = net1500$n.tf),
  symmetric = FALSE, top.m = 10L * net1500$G, n.rep = 5L, n.cores = n.cores
)

# Scenario 3: Regulator-level QC benchmark (active TFs vs decoy TFs with zero true targets)
cat("\n=== Regulator-level QC diagnostic (25 active TFs + 25 decoy TFs, G=400) ===\n")
net_qc <- net400
# Append 25 decoy TF columns (independent NB/dropout noise with zero true outgoing edges)
set.seed(77L)
n_decoy <- 25L
decoy_mat <- matrix(log2(stats::rnbinom(nrow(expr_nl) * n_decoy, mu = 4, size = 4) + 1),
                    nrow(expr_nl), n_decoy,
                    dimnames = list(NULL, paste0("decoy_tf", seq_len(n_decoy))))
expr_qc <- cbind(expr_nl[, seq_len(net_qc$n.tf)], decoy_mat, expr_nl[, (net_qc$n.tf + 1L):ncol(expr_nl)])
n_tf_tot <- net_qc$n.tf + n_decoy
reps_qc <- infer_grn_replicates(
  expr_qc,
  function(x) infer_ridge(x, n.tf = n_tf_tot),
  n.rep = 5L, seed = 42L, include.full = FALSE, n.cores = n.cores
)
reg_qc <- noisyr::calculate_regulator_reproducibility(reps_qc, method = "pearson", similarity.threshold = 0.3)
active_tfs <- paste0("g", unique(net_qc$edges$from))
reg_qc$is_active <- reg_qc$regulator %in% active_tfs
# AUROC via Mann-Whitney U
pos_s <- reg_qc$mean_similarity[reg_qc$is_active]
neg_s <- reg_qc$mean_similarity[!reg_qc$is_active]
auroc <- mean(outer(pos_s, neg_s, ">") + 0.5 * outer(pos_s, neg_s, "=="))
cat(sprintf("  Active TFs (%d): median sim=%.3f | Decoy TFs (%d): median sim=%.3f | AUROC=%.4f\n",
            length(pos_s), stats::median(pos_s), length(neg_s), stats::median(neg_s), auroc))
cat(sprintf("  At thr=0.30: TPR=%.3f, FPR=%.3f\n",
            mean(reg_qc$reproducible[reg_qc$is_active]),
            mean(reg_qc$reproducible[!reg_qc$is_active])))

summary_df <- do.call(rbind, all.res)
utils::write.csv(summary_df, file.path(out.dir, "validation_v2_summary.csv"), row.names = FALSE)
utils::write.csv(reg_qc, file.path(out.dir, "regulator_qc_v2.csv"), row.names = FALSE)
cat("\nSaved results to:", file.path(out.dir, "validation_v2_summary.csv"), "\n")
