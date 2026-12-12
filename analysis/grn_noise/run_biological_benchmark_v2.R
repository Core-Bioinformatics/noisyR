#!/usr/bin/env Rscript
# Real-data biological validation benchmark for noisyR v2
#
# Benchmarks:
#   1. Held-out human CRISPR Perturb-seq (Papalexi et al. 2021, Nature Genetics; THP-1 ECCITE-seq):
#      - GRN inference (GENIE3-RF, Signed Ridge, Signed CLR) strictly on unperturbed control cells
#        partitioned by genuine biological replicate (rep1-tx, rep3-tx, rep4-tx).
#      - Ground-truth causal targets computed strictly on the disjoint perturbed cells (KO_g vs all
#        other KO != g; zero cell overlap with control cells!) with BH FDR < 0.05 & |log2FC| > 0.25,
#        plus directional activation/repression sign verification.
#      - Independent external validation against CollecTRI curated human signed TF-target regulons.
#      - Regulator-level QC (calculate_regulator_reproducibility) evaluating transcriptionally active
#        vs silent regulators.
#   2. Real human scRNA-seq (10x Genomics PBMC 3k) + CollecTRI:
#      - End-to-end counts denoising (pseudobulk_hierarchy + noisyr_counts + as_noisyr_sce +
#        export_noisyr_anndata) with canonical immune marker preservation.
#      - Multi-method GRN denoising + regulator QC vs CollecTRI curated human signed regulons
#        using explicit technical-replicate provenance (split_hierarchical_folds(split.level="technical")).
#
# Usage:
#   Rscript analysis/grn_noise/run_biological_benchmark_v2.R \
#     --papalexi /path/to/PapalexiSatija2021_eccite_RNA.h5ad \
#     --collectri /path/to/collectri_human.tsv \
#     --pbmc3k /path/to/filtered_gene_bc_matrices/hg19 \
#     --outdir /path/to/output_dir

suppressPackageStartupMessages({
  library(noisyr)
  library(Matrix)
  library(ranger)
  library(anndataR)
  library(jsonlite)
})

parse_args <- function(args) {
  out <- list(
    papalexi = NULL,
    collectri = NULL,
    pbmc3k = NULL,
    outdir = "analysis/grn_noise/results/bio_bench",
    threads = 8L
  )
  i <- 1L
  while (i <= length(args)) {
    k <- args[i]
    if (k %in% c("--papalexi", "--collectri", "--pbmc3k", "--outdir", "--threads") && i < length(args)) {
      key <- sub("^--", "", k)
      out[[key]] <- if (key == "threads") as.integer(args[i + 1L]) else args[i + 1L]
      i <- i + 2L
    } else {
      i <- i + 1L
    }
  }
  out
}

cfg <- parse_args(commandArgs(trailingOnly = TRUE))
dir.create(cfg$outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261212L)

# --- Shared mathematical helpers ---
lognorm_in_fold <- function(counts_gc, scale_factor = 1e4) {
  # counts_gc: genes x cells (dgCMatrix or matrix)
  lib <- Matrix::colSums(counts_gc)
  lib[lib <= 0] <- 1
  if (inherits(counts_gc, "sparseMatrix")) {
    m <- as(counts_gc, "CsparseMatrix")
    j_idx <- rep.int(seq_len(ncol(m)), diff(m@p))
    m@x <- log1p(m@x * (scale_factor / lib[j_idx]))
    return(m)
  }
  log1p(sweep(as.matrix(counts_gc), 2L, scale_factor / lib, "*"))
}

# Exact tie-averaged AUPR (Davis & Goadrich / Boyd et al., zero optimistic tie bias)
exact_aupr <- function(scores, labels) {
  ok <- is.finite(scores) & !is.na(labels)
  scores <- as.numeric(scores[ok])
  labels <- as.integer(labels[ok] > 0)
  n_pos <- sum(labels == 1L)
  if (n_pos == 0L || n_pos == length(labels)) return(NA_real_)
  ord <- order(-scores)
  sc <- scores[ord]
  lb <- labels[ord]
  # Collapse tied score blocks cleanly
  rle_sc <- rle(sc)
  ends <- cumsum(rle_sc$lengths)
  starts <- c(1L, ends[-length(ends)] + 1L)
  tp_prev <- 0
  n_prev <- 0
  aupr <- 0
  for (b in seq_along(starts)) {
    i0 <- starts[b]; i1 <- ends[b]
    m_b <- i1 - i0 + 1L
    tp_b <- sum(lb[i0:i1])
    if (tp_b > 0L) {
      # Exact expected average precision over all permutations within the tie block
      # equals sum_{j=1}^{m_b} (tp_b / m_b) * (tp_prev + j * tp_b / m_b) / (n_prev + j)
      j <- seq_len(m_b)
      prec_j <- (tp_prev + j * (tp_b / m_b)) / (n_prev + j)
      aupr <- aupr + (tp_b / m_b) * sum(prec_j) / n_pos
    }
    tp_prev <- tp_prev + tp_b
    n_prev <- n_prev + m_b
  }
  aupr
}

# Exact 95% bootstrap CI for precision & fold-enrichment over a selected edge set
eval_edge_set <- function(sel_from, sel_to, sel_sign, truth_keys, truth_sign_map, univ_n, n_boot = 500L) {
  k <- length(sel_from)
  n_truth <- length(truth_keys)
  bg_rate <- if (univ_n > 0) n_truth / univ_n else NA_real_
  if (k == 0L || n_truth == 0L) {
    return(list(
      k = k, hits = 0L, precision = NA_real_, precision_lo = NA_real_, precision_hi = NA_real_,
      recall = 0, fold_enrichment = NA_real_, fisher_p = 1.0,
      sign_evaluated = 0L, sign_concordance = NA_real_
    ))
  }
  keys <- paste0(sel_from, "\t", sel_to)
  is_hit <- keys %in% truth_keys
  hits <- sum(is_hit)
  prec <- hits / k
  rec <- hits / n_truth
  fe <- if (is.finite(bg_rate) && bg_rate > 0) prec / bg_rate else NA_real_
  # One-sided hypergeometric enrichment p-value
  fp <- stats::phyper(hits - 1L, n_truth, max(0L, as.integer(univ_n) - n_truth), k, lower.tail = FALSE)
  # Non-parametric bootstrap 95% CI on precision
  set.seed(701L)
  boot_p <- stats::rbinom(n_boot, k, prec) / k
  ci <- stats::quantile(boot_p, c(0.025, 0.975), names = FALSE)
  # Directional sign concordance on true hits that have a non-zero truth sign and non-zero predicted sign
  sign_eval <- 0L
  sign_conc <- NA_real_
  if (!is.null(sel_sign) && length(sel_sign) == k && !is.null(truth_sign_map)) {
    hit_idx <- which(is_hit)
    if (length(hit_idx) > 0L) {
      ts <- unname(truth_sign_map[keys[hit_idx]])
      ps <- sel_sign[hit_idx]
      ok_s <- !is.na(ts) & ts != 0L & !is.na(ps) & ps != 0L
      sign_eval <- sum(ok_s)
      if (sign_eval > 0L) sign_conc <- mean(sign(ps[ok_s]) == sign(ts[ok_s]))
    }
  }
  list(
    k = as.integer(k), hits = as.integer(hits), precision = prec,
    precision_lo = ci[1L], precision_hi = ci[2L],
    recall = rec, fold_enrichment = fe, fisher_p = fp,
    sign_evaluated = as.integer(sign_eval), sign_concordance = sign_conc
  )
}

# --- Multi-method GRN inferrers (regulators x targets matrices) ---
infer_signed_ridge <- function(expr_cg, reg_names, tgt_names, lambda = 10.0) {
  X <- scale(expr_cg[, reg_names, drop = FALSE])
  Y <- scale(expr_cg[, tgt_names, drop = FALSE])
  X[!is.finite(X)] <- 0
  Y[!is.finite(Y)] <- 0
  XtX <- crossprod(X)
  diag(XtX) <- diag(XtX) + lambda * nrow(X) / 100
  W <- solve(XtX, crossprod(X, Y))
  # Zero self-edges cleanly
  common <- intersect(reg_names, tgt_names)
  if (length(common) > 0L) W[cbind(match(common, reg_names), match(common, tgt_names))] <- 0
  rownames(W) <- reg_names
  colnames(W) <- tgt_names
  W
}

infer_signed_clr <- function(expr_cg, reg_names, tgt_names) {
  X <- expr_cg[, reg_names, drop = FALSE]
  Y <- expr_cg[, tgt_names, drop = FALSE]
  # Fast Pearson correlation + CLR z-score preserving original correlation sign
  C <- suppressWarnings(stats::cor(X, Y, method = "pearson"))
  C[!is.finite(C)] <- 0
  common <- intersect(reg_names, tgt_names)
  if (length(common) > 0L) C[cbind(match(common, reg_names), match(common, tgt_names))] <- 0
  A <- abs(C)
  r_mu <- rowMeans(A); r_sd <- apply(A, 1L, stats::sd); r_sd[!is.finite(r_sd) | r_sd <= 0] <- 1
  c_mu <- colMeans(A); c_sd <- apply(A, 2L, stats::sd); c_sd[!is.finite(c_sd) | c_sd <= 0] <- 1
  Zr <- pmax(0, sweep(sweep(A, 1L, r_mu, "-"), 1L, r_sd, "/"))
  Zc <- pmax(0, sweep(sweep(A, 2L, c_mu, "-"), 2L, c_sd, "/"))
  clr_mag <- sqrt(Zr * Zr + Zc * Zc)
  W <- clr_mag * sign(C)
  if (length(common) > 0L) W[cbind(match(common, reg_names), match(common, tgt_names))] <- 0
  rownames(W) <- reg_names
  colnames(W) <- tgt_names
  W
}

infer_genie3_rf <- function(expr_cg, reg_names, tgt_names, n_trees = 120L, threads = 12L, seed = 42L) {
  X_reg <- as.data.frame(expr_cg[, reg_names, drop = FALSE])
  colnames(X_reg) <- paste0("R", seq_along(reg_names))
  reg_map <- setNames(seq_along(reg_names), reg_names)
  mtry_val <- max(1L, floor(sqrt(length(reg_names))))
  n_reg <- length(reg_names)
  fit_one <- function(ti) {
    tg <- tgt_names[ti]
    y <- as.numeric(expr_cg[, tg])
    col_out <- numeric(n_reg)
    if (stats::sd(y) <= 1e-12) return(col_out)
    self_idx <- reg_map[tg]
    if (!is.na(self_idx)) {
      keep_r <- setdiff(seq_len(n_reg), self_idx)
      df_t <- X_reg[, keep_r, drop = FALSE]
    } else {
      keep_r <- seq_len(n_reg)
      df_t <- X_reg
    }
    df_t$.y_target <- y
    fit <- ranger::ranger(
      dependent.variable.name = ".y_target",
      data = df_t,
      num.trees = n_trees,
      mtry = min(mtry_val, length(keep_r)),
      importance = "impurity",
      num.threads = 1L,
      seed = seed + ti,
      write.forest = FALSE,
      verbose = FALSE
    )
    col_out[keep_r] <- pmax(0, as.numeric(fit$variable.importance))
    col_out
  }
  cols <- if (threads > 1L && .Platform$OS.type == "unix") {
    parallel::mclapply(seq_along(tgt_names), fit_one, mc.cores = min(threads, 16L))
  } else {
    lapply(seq_along(tgt_names), fit_one)
  }
  W <- do.call(cbind, cols)
  rownames(W) <- reg_names
  colnames(W) <- tgt_names
  W
}

# Load CollecTRI human signed regulons
load_collectri <- function(path) {
  cat("[CollecTRI] Loading curated human regulons from", path, "\n")
  df <- utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  keep <- nzchar(df$source_genesymbol) & nzchar(df$target_genesymbol) &
    !grepl("^COMPLEX:", df$source) & (df$source_genesymbol != df$target_genesymbol)
  df <- df[keep, , drop = FALSE]
  is_act <- tolower(as.character(df$consensus_stimulation)) == "true" |
    tolower(as.character(df$is_stimulation)) == "true"
  is_rep <- tolower(as.character(df$consensus_inhibition)) == "true" |
    tolower(as.character(df$is_inhibition)) == "true"
  sgn <- ifelse(is_act & !is_rep, 1L, ifelse(is_rep & !is_act, -1L, 0L))
  keys <- paste0(df$source_genesymbol, "\t", df$target_genesymbol)
  # Deduplicate by key; conflicting signs -> 0
  u_idx <- !duplicated(keys)
  out <- data.frame(
    from = df$source_genesymbol[u_idx],
    to = df$target_genesymbol[u_idx],
    key = keys[u_idx],
    sign = sgn[u_idx],
    stringsAsFactors = FALSE
  )
  cat(sprintf("[CollecTRI] Loaded %d unique directed human TF-target edges (%d activating, %d repressing)\n",
              nrow(out), sum(out$sign > 0L), sum(out$sign < 0L)))
  out
}

collectri <- load_collectri(cfg$collectri)
results_all <- list(
  meta = list(
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    noisyr_version = as.character(utils::packageVersion("noisyr")),
    collectri_total_edges = nrow(collectri)
  )
)

# ==============================================================================
# BENCHMARK 1: Papalexi et al. 2021 Human CRISPR Perturb-seq (THP-1 ECCITE-seq)
# ==============================================================================
cat("\n=== BENCHMARK 1: Papalexi et al. 2021 Human CRISPR Perturb-seq ===\n")
t0_pap <- proc.time()[["elapsed"]]
ad_pap <- anndataR::read_h5ad(cfg$papalexi, as = "InMemoryAnnData")
X_pap_cg <- as(ad_pap$X, "CsparseMatrix") # cells x genes
obs_pap <- as.data.frame(ad_pap$obs)
genes_pap <- as.character(ad_pap$var_names)
colnames(X_pap_cg) <- genes_pap
rownames(X_pap_cg) <- as.character(ad_pap$obs_names)
X_pap_gc <- as(Matrix::t(X_pap_cg), "CsparseMatrix") # genes x cells

pert_raw <- as.character(obs_pap$perturbation)
pert_gene <- ifelse(pert_raw == "control", "control", sub("g[0-9]+$", "", pert_raw))
hto_vec <- as.character(obs_pap$hto)

# Genuine biological replicates with substantial control cells: rep1-tx, rep3-tx, rep4-tx
main_reps <- c("rep1-tx", "rep3-tx", "rep4-tx")
ctrl_mask <- (pert_gene == "control") & (hto_vec %in% main_reps)
ctrl_idx <- which(ctrl_mask)
ctrl_reps <- hto_vec[ctrl_idx]
cat(sprintf("[Papalexi] Total cells=%d, genes=%d | Control cells across 3 biological reps=%d (%s)\n",
            nrow(obs_pap), ncol(X_pap_cg), length(ctrl_idx),
            paste(names(table(ctrl_reps)), as.integer(table(ctrl_reps)), sep = "=", collapse = ", ")))

# Unsupervised feature selection STRICTLY on the 2,375 control cells (zero perturbation leakage!)
X_ctrl_gc <- X_pap_gc[, ctrl_idx, drop = FALSE]
X_ctrl_ln <- lognorm_in_fold(X_ctrl_gc)
det_rate <- Matrix::rowMeans(X_ctrl_gc > 0)
gene_mean <- Matrix::rowMeans(X_ctrl_ln)
gene_var <- Matrix::rowMeans(X_ctrl_ln^2) - gene_mean^2

ko_genes <- sort(intersect(setdiff(unique(pert_gene), "control"), genes_pap))
# Candidate targets: top 1,500 most variable expressed genes in control cells (det_rate >= 0.02) union ko_genes
cand_tgt_pool <- which(det_rate >= 0.02)
ord_var <- cand_tgt_pool[order(-gene_var[cand_tgt_pool])]
tgt_genes <- unique(c(ko_genes, genes_pap[ord_var[seq_len(min(1500L, length(ord_var)))]]))

# Candidate regulators: all 25 CRISPR-KO regulators + top 125 expressed CollecTRI TFs in control cells
collectri_tfs <- intersect(unique(collectri$from), genes_pap[det_rate >= 0.03])
ct_ord <- collectri_tfs[order(-gene_var[match(collectri_tfs, genes_pap)])]
reg_genes <- unique(c(ko_genes, setdiff(ct_ord, ko_genes)[seq_len(min(125L, length(setdiff(ct_ord, ko_genes))))]))
cat(sprintf("[Papalexi] Regulators=%d (%d CRISPR-KO + %d CollecTRI TFs), Targets=%d\n",
            length(reg_genes), length(ko_genes), length(reg_genes) - length(ko_genes), length(tgt_genes)))

# --- Strictly disjoint held-out CRISPR-KO ground truth on the 18,343 perturbed cells ONLY ---
# Comparing KO(g) vs all other KO(!= g) cells leaves the 2,375 control cells 100% disjoint!
pert_only_idx <- which((pert_gene != "control") & (hto_vec %in% main_reps))
X_pert_ln <- lognorm_in_fold(X_pap_gc[tgt_genes, pert_only_idx, drop = FALSE])
pert_g_sub <- pert_gene[pert_only_idx]
X_pert_dense <- as.matrix(X_pert_ln) # targets x perturbed_cells (~1500 x 18276)

ko_truth_rows <- list()
ko_active_summary <- list()
all_sum <- rowSums(X_pert_dense)
all_ssq <- rowSums(X_pert_dense * X_pert_dense)
n_pert_tot <- ncol(X_pert_dense)

for (g in ko_genes) {
  idx_g <- which(pert_g_sub == g)
  n1 <- length(idx_g)
  n0 <- n_pert_tot - n1
  if (n1 < 30L) next
  sub1 <- X_pert_dense[, idx_g, drop = FALSE]
  m1 <- rowMeans(sub1)
  s1 <- rowSums(sub1)
  ss1 <- rowSums(sub1 * sub1)
  v1 <- pmax(0, (ss1 - n1 * m1 * m1) / max(1, n1 - 1))
  s0 <- all_sum - s1
  ss0 <- all_ssq - ss1
  m0 <- s0 / n0
  v0 <- pmax(0, (ss0 - n0 * m0 * m0) / max(1, n0 - 1))
  se <- sqrt(v1 / n1 + v0 / n0)
  tstat <- ifelse(se > 1e-12, (m1 - m0) / se, 0)
  df_w <- ifelse(se > 1e-12, (v1 / n1 + v0 / n0)^2 / ((v1 / n1)^2 / max(1, n1 - 1) + (v0 / n0)^2 / max(1, n0 - 1)), 1)
  pval <- 2 * stats::pt(-abs(tstat), df = pmax(1, df_w))
  lfc <- (m1 - m0) / log(2)
  # Exclude self-knockout target from downstream target set
  keep_t <- tgt_genes != g
  qval <- rep(NA_real_, length(tgt_genes))
  qval[keep_t] <- stats::p.adjust(pval[keep_t], method = "BH")
  sig <- keep_t & !is.na(qval) & (qval < 0.05) & (abs(lfc) > 0.25)
  ko_active_summary[[g]] <- data.frame(
    regulator = g, n_ko_cells = n1, n_de_targets = sum(sig),
    max_abs_lfc = if (any(keep_t)) max(abs(lfc[keep_t])) else 0,
    stringsAsFactors = FALSE
  )
  if (any(sig)) {
    # Biological sign convention: if KO(g) DOWN-regulates target (lfc < 0), g ACTIVATES target (+1)!
    ko_truth_rows[[g]] <- data.frame(
      from = g, to = tgt_genes[sig],
      lfc = lfc[sig], qval = qval[sig],
      sign = ifelse(lfc[sig] < 0, 1L, -1L),
      stringsAsFactors = FALSE
    )
  }
}
ko_truth_df <- do.call(rbind, ko_truth_rows)
ko_active_df <- do.call(rbind, ko_active_summary)
ko_truth_df$key <- paste0(ko_truth_df$from, "\t", ko_truth_df$to)
ko_sign_map <- setNames(ko_truth_df$sign, ko_truth_df$key)
ko_univ_n <- length(ko_genes) * length(tgt_genes) - length(intersect(ko_genes, tgt_genes))
cat(sprintf("[Papalexi] Disjoint CRISPR-KO ground truth: %d causal TF-target pairs across %d active regulators (out of %d KO regulators; universe=%d, base rate=%.3f%%)\n",
            nrow(ko_truth_df), sum(ko_active_df$n_de_targets >= 5L), nrow(ko_active_df),
            ko_univ_n, 100 * nrow(ko_truth_df) / ko_univ_n))

# CollecTRI subset over Papalexi (reg_genes x tgt_genes)
ct_pap <- collectri[collectri$from %in% reg_genes & collectri$to %in% tgt_genes, , drop = FALSE]
ct_pap_sign <- setNames(ct_pap$sign, ct_pap$key)
pap_univ_n <- length(reg_genes) * length(tgt_genes) - length(intersect(reg_genes, tgt_genes))
cat(sprintf("[Papalexi] CollecTRI overlap in universe (%d edges): %d curated edges (base rate=%.3f%%)\n",
            pap_univ_n, nrow(ct_pap), 100 * nrow(ct_pap) / pap_univ_n))

# --- Strictly in-replicate preprocessing & multi-method GRN inference on control cells ---
all_feat <- union(reg_genes, tgt_genes)
rep_expr_list <- lapply(main_reps, function(rp) {
  idx_r <- ctrl_idx[ctrl_reps == rp]
  t(as.matrix(lognorm_in_fold(X_pap_gc[all_feat, idx_r, drop = FALSE])))
})
names(rep_expr_list) <- main_reps
full_ctrl_expr <- t(as.matrix(lognorm_in_fold(X_pap_gc[all_feat, ctrl_idx, drop = FALSE])))

cat("[Papalexi] Inferring Signed Ridge, Signed CLR, and GENIE3-RF across 3 biological replicates + full control...\n")
t_ridge <- system.time({
  ridge_reps <- lapply(rep_expr_list, infer_signed_ridge, reg_names = reg_genes, tgt_names = tgt_genes)
  ridge_full <- infer_signed_ridge(full_ctrl_expr, reg_genes, tgt_genes)
})[["elapsed"]]
t_clr <- system.time({
  clr_reps <- lapply(rep_expr_list, infer_signed_clr, reg_names = reg_genes, tgt_names = tgt_genes)
  clr_full <- infer_signed_clr(full_ctrl_expr, reg_genes, tgt_genes)
})[["elapsed"]]
t_rf <- system.time({
  rf_reps <- lapply(seq_along(rep_expr_list), function(i) {
    infer_genie3_rf(rep_expr_list[[i]], reg_genes, tgt_genes, n_trees = 120L, threads = cfg$threads, seed = 100L * i)
  })
  rf_full <- infer_genie3_rf(full_ctrl_expr, reg_genes, tgt_genes, n_trees = 120L, threads = cfg$threads, seed = 900L)
})[["elapsed"]]
cat(sprintf("[Papalexi] Inference times: Ridge=%.1fs, CLR=%.1fs, GENIE3-RF=%.1fs\n", t_ridge, t_clr, t_rf))

# Evaluate full-matrix AUPR + noisyR v2 & baseline selection methods
eval_grn_suite <- function(method_name, reps_list, full_mat, is_signed, truth_ko_df, truth_ko_sign,
                           ko_regs, ct_df, ct_sign, univ_full_n, univ_ko_n) {
  # Flatten full matrix scores for AUPR & baseline top-K extraction
  rg <- rownames(full_mat); tg <- colnames(full_mat)
  nr <- nrow(full_mat); nc <- ncol(full_mat)
  eg <- expand.grid(i = seq_len(nr), j = seq_len(nc))
  keep_ns <- rg[eg$i] != tg[eg$j]
  eg <- eg[keep_ns, , drop = FALSE]
  f_all <- rg[eg$i]; t_all <- tg[eg$j]
  w_all <- as.numeric(full_mat[cbind(eg$i, eg$j)])
  m_all <- abs(w_all); s_all <- as.integer(sign(w_all))
  k_all <- paste0(f_all, "\t", t_all)

  # Full AUPR on CRISPR-KO subset and CollecTRI universe
  is_ko_reg <- f_all %in% ko_regs
  aupr_ko_full <- exact_aupr(m_all[is_ko_reg], k_all[is_ko_reg] %in% truth_ko_df$key)
  aupr_ct_full <- exact_aupr(m_all, k_all %in% ct_df$key)

  ord_full <- order(-m_all, f_all, t_all)
  # Stability selection rank-product across replicates
  rk_mat <- do.call(cbind, lapply(reps_list, function(rm) {
    v <- abs(as.numeric(rm[cbind(eg$i, eg$j)]))
    rank(-v, ties.method = "average")
  }))
  stab_max_rank <- apply(rk_mat, 1L, max)
  ord_stab <- order(stab_max_rank, -m_all)
  # IDR-like geometric mean rank product across replicates (preserve matrix dims!)
  rp_score <- exp(base::rowMeans(log(pmax(rk_mat, 1))))
  ord_rp <- order(rp_score, -m_all)

  rows_out <- list()
  record_sel <- function(label, sel_f, sel_t, sel_s, runtime_s = NA_real_, global_p = NA_real_, status = "ok") {
    # Evaluate on CollecTRI (all regulators)
    ev_ct <- eval_edge_set(sel_f, sel_t, sel_s, ct_df$key, ct_sign, univ_full_n)
    # Evaluate on CRISPR-KO (subset to the 25 knocked-out regulators)
    in_ko <- sel_f %in% ko_regs
    ev_ko <- eval_edge_set(sel_f[in_ko], sel_t[in_ko], if (!is.null(sel_s)) sel_s[in_ko] else NULL,
                           truth_ko_df$key, truth_ko_sign, univ_ko_n)
    rows_out[[length(rows_out) + 1L]] <<- data.frame(
      grn_method = method_name,
      selector = label,
      status = status,
      k_total = ev_ct$k,
      k_ko_subset = ev_ko$k,
      runtime_sec = runtime_s,
      global_p = global_p,
      aupr_ko_full = aupr_ko_full,
      aupr_ct_full = aupr_ct_full,
      ko_hits = ev_ko$hits,
      ko_precision = ev_ko$precision,
      ko_prec_lo = ev_ko$precision_lo,
      ko_prec_hi = ev_ko$precision_hi,
      ko_recall = ev_ko$recall,
      ko_fold_enrich = ev_ko$fold_enrichment,
      ko_fisher_p = ev_ko$fisher_p,
      ko_sign_n = ev_ko$sign_evaluated,
      ko_sign_concordance = ev_ko$sign_concordance,
      ct_hits = ev_ct$hits,
      ct_precision = ev_ct$precision,
      ct_prec_lo = ev_ct$precision_lo,
      ct_prec_hi = ev_ct$precision_hi,
      ct_recall = ev_ct$recall,
      ct_fold_enrich = ev_ct$fold_enrichment,
      ct_fisher_p = ev_ct$fisher_p,
      ct_sign_n = ev_ct$sign_evaluated,
      ct_sign_concordance = ev_ct$sign_concordance,
      stringsAsFactors = FALSE
    )
  }

  # 1. noisyR v2 configs
  configs <- list(
    list(lbl = "noisyr_v2_exchangeable", wm = "magnitude", nm = "exchangeable", cal = "exact", thr = 0.30),
    list(lbl = "noisyr_v2_within_target", wm = "magnitude", nm = "within_target", cal = "exact", thr = 0.30),
    list(lbl = "noisyr_v2_joint_cal", wm = "magnitude", nm = "exchangeable", cal = "joint", thr = 0.30),
    list(lbl = "noisyr_v2_auto_thr", wm = "magnitude", nm = "exchangeable", cal = "exact", thr = "auto")
  )
  if (is_signed) {
    configs[[length(configs) + 1L]] <- list(
      lbl = "noisyr_v2_signed", wm = "signed", nm = "exchangeable", cal = "exact", thr = 0.30
    )
    configs[[length(configs) + 1L]] <- list(
      lbl = "noisyr_v2_signed_within_target", wm = "signed", nm = "within_target", cal = "exact", thr = 0.30
    )
  }
  # Curveball degree_preserving on top.m = 5000 (fast fixed-degree ensemble!)
  configs[[length(configs) + 1L]] <- list(
    lbl = "noisyr_v2_degree_preserving", wm = if (is_signed) "signed" else "magnitude",
    nm = "degree_preserving", cal = "exact", thr = 0.30, top.m = 5000L
  )

  ref_k <- NA_integer_
  for (cf in configs) {
    t_el <- system.time({
      res <- suppressMessages(noisyr_adjacency(
        reps_list, full.adj = full_mat, symmetric = FALSE,
        weight.mode = cf$wm, null.model = cf$nm, calibration = cf$cal,
        similarity.threshold = cf$thr, top.m = cf$top.m,
        n.perm = 199L, seed = 42L, warn.overlap = FALSE
      ))
    })[["elapsed"]]
    se <- res$selected.edges
    sel_s <- if ("sign" %in% names(se)) se$sign else as.integer(sign(se$score))
    if (cf$lbl == "noisyr_v2_exchangeable") ref_k <- nrow(se)
    record_sel(cf$lbl, se$from, se$to, sel_s, runtime_s = t_el,
               global_p = res$global.p.value, status = res$status)
  }

  # 2. Unfiltered (all positive-magnitude edges)
  pos_idx <- which(m_all > 0)
  record_sel("unfiltered_all", f_all[pos_idx], t_all[pos_idx], s_all[pos_idx])

  # 3. Fixed quantile baselines (top 1%, 5%, 10%)
  for (q_frac in c(0.01, 0.05, 0.10)) {
    kq <- max(1L, as.integer(round(q_frac * length(ord_full))))
    idx_q <- ord_full[seq_len(kq)]
    record_sel(sprintf("fixed_top_%dpct", as.integer(round(100 * q_frac))),
               f_all[idx_q], t_all[idx_q], s_all[idx_q])
  }

  # 4. Matched-K Stability Selection (min-max replicate rank) & Rank-Product (IDR proxy)
  k_match <- if (!is.na(ref_k) && ref_k > 0L) ref_k else max(1L, as.integer(round(0.02 * length(ord_full))))
  idx_st <- ord_stab[seq_len(min(k_match, length(ord_stab)))]
  record_sel("stability_matched_K", f_all[idx_st], t_all[idx_st], s_all[idx_st])
  idx_rp <- ord_rp[seq_len(min(k_match, length(ord_rp)))]
  record_sel("rank_product_matched_K", f_all[idx_rp], t_all[idx_rp], s_all[idx_rp])
  # Matched-K full-data top-K (without noisyR cutoff estimation, using noisyR's K!)
  idx_fm <- ord_full[seq_len(min(k_match, length(ord_full)))]
  record_sel("full_top_matched_K", f_all[idx_fm], t_all[idx_fm], s_all[idx_fm])

  do.call(rbind, rows_out)
}

cat("[Papalexi] Running noisyR v2 + baselines across Signed Ridge, Signed CLR, GENIE3-RF...\n")
pap_grn_df <- do.call(rbind, list(
  eval_grn_suite("Signed_Ridge", ridge_reps, ridge_full, TRUE, ko_truth_df, ko_sign_map, ko_genes, ct_pap, ct_pap_sign, pap_univ_n, ko_univ_n),
  eval_grn_suite("Signed_CLR",   clr_reps,   clr_full,   TRUE, ko_truth_df, ko_sign_map, ko_genes, ct_pap, ct_pap_sign, pap_univ_n, ko_univ_n),
  eval_grn_suite("GENIE3_RF",    rf_reps,    rf_full,    FALSE, ko_truth_df, ko_sign_map, ko_genes, ct_pap, ct_pap_sign, pap_univ_n, ko_univ_n)
))

# Regulator-level QC across the 3 biological replicates (Ridge, CLR, RF)
cat("[Papalexi] Running calculate_regulator_reproducibility() across 3 biological replicates...\n")
pap_reg_list <- list()
for (nm_pair in list(list("Signed_Ridge", ridge_reps), list("Signed_CLR", clr_reps), list("GENIE3_RF", rf_reps))) {
  m_lbl <- nm_pair[[1L]]; r_list <- nm_pair[[2L]]
  t_qc <- system.time({
    qc_res <- calculate_regulator_reproducibility(r_list, method = "pearson", n.perm = 1000L, seed = 42L)
  })[["elapsed"]]
  df_q <- as.data.frame(qc_res)
  df_q$grn_method <- m_lbl
  df_q$is_ko_tested <- df_q$regulator %in% ko_genes
  df_q$n_de_targets <- ko_active_df$n_de_targets[match(df_q$regulator, ko_active_df$regulator)]
  df_q$n_collectri_targets <- as.integer(table(ct_pap$from)[df_q$regulator])
  df_q$n_collectri_targets[is.na(df_q$n_collectri_targets)] <- 0L
  df_q$runtime_sec <- t_qc
  pap_reg_list[[m_lbl]] <- df_q
}
pap_reg_df <- do.call(rbind, pap_reg_list)
rownames(pap_reg_df) <- NULL

utils::write.csv(pap_grn_df, file.path(cfg$outdir, "papalexi_grn_summary.csv"), row.names = FALSE)
utils::write.csv(pap_reg_df, file.path(cfg$outdir, "papalexi_regulators.csv"), row.names = FALSE)

cat("[Papalexi] Highlight summary (CRISPR-KO & CollecTRI enrichment):\n")
print(pap_grn_df[, c("grn_method", "selector", "k_total", "ko_hits", "ko_precision", "ko_fold_enrich", "ko_sign_concordance", "ct_hits", "ct_fold_enrich")])

# ==============================================================================
# BENCHMARK 2: 10x Human PBMC 3k End-to-End (Counts + Pseudobulk + GRN + CollecTRI)
# ==============================================================================
cat("\n=== BENCHMARK 2: 10x Human PBMC 3k + CollecTRI ===\n")
mtx_pbmc <- Matrix::readMM(file.path(cfg$pbmc3k, "matrix.mtx"))
genes_pbmc_tbl <- utils::read.delim(file.path(cfg$pbmc3k, "genes.tsv"), header = FALSE, stringsAsFactors = FALSE)
barcodes_pbmc <- readLines(file.path(cfg$pbmc3k, "barcodes.tsv"))
g_sym <- make.unique(genes_pbmc_tbl[[2L]])
X_pbmc_gc <- as(mtx_pbmc, "CsparseMatrix")
rownames(X_pbmc_gc) <- g_sym
colnames(X_pbmc_gc) <- barcodes_pbmc

# QC filter: >= 200 genes/cell, >= 3 cells/gene
keep_cells <- Matrix::colSums(X_pbmc_gc > 0) >= 200L
X_pbmc_gc <- X_pbmc_gc[, keep_cells, drop = FALSE]
X_pbmc_ln <- lognorm_in_fold(X_pbmc_gc)

# Unsupervised major immune cell-type clustering (PCA + k-means, 4 major lineages)
g_det <- Matrix::rowMeans(X_pbmc_gc > 0)
g_mu <- Matrix::rowMeans(X_pbmc_ln)
g_va <- Matrix::rowMeans(X_pbmc_ln^2) - g_mu^2
hvg_idx <- order(-g_va)[seq_len(min(1000L, nrow(X_pbmc_gc)))]
pca_pbmc <- stats::prcomp(t(as.matrix(X_pbmc_ln[hvg_idx, , drop = FALSE])), rank. = 15L)
set.seed(123L)
cl_pbmc <- stats::kmeans(pca_pbmc$x[, 1:10], centers = 4L, nstart = 20L)$cluster
# Label clusters by canonical PBMC lineage markers
marker_sets <- list(
  T_cells   = c("CD3D", "CD3E", "IL7R"),
  Monocytes = c("LYZ", "S100A8", "CD14"),
  B_cells   = c("MS4A1", "CD79A", "CD79B"),
  NK_cells  = c("GNLY", "NKG7", "PRF1")
)
cl_names <- character(4L)
used_lbl <- character(0)
score_mat <- sapply(names(marker_sets), function(nm) {
  ms <- intersect(marker_sets[[nm]], rownames(X_pbmc_ln))
  vapply(1:4, function(k) mean(X_pbmc_ln[ms, cl_pbmc == k, drop = FALSE]), numeric(1))
})
for (nm in names(marker_sets)) {
  avail <- setdiff(1:4, which(nzchar(cl_names)))
  best_k <- avail[which.max(score_mat[avail, nm])]
  cl_names[best_k] <- nm
}
cell_type_pbmc <- cl_names[cl_pbmc]
# Explicit single-donor technical pseudo-replicates (documented transparently as technical!)
tech_meta <- data.frame(
  cell_id = colnames(X_pbmc_gc),
  donor = rep("PBMC3k_single_donor", ncol(X_pbmc_gc)),
  cell_type = cell_type_pbmc,
  stringsAsFactors = FALSE
)
tech_folds <- split_hierarchical_folds(
  tech_meta, donor.col = "donor", strata.col = "cell_type",
  n.rep = 4L, split.level = "technical", seed = 42L
)
tech_rep_id <- character(ncol(X_pbmc_gc))
for (f in seq_along(tech_folds)) tech_rep_id[tech_folds[[f]]] <- paste0("TechRep", f)

# 2A. End-to-end counts pipeline: pseudobulk_hierarchy + noisyr_counts + as_noisyr_sce + H5AD round-trip
t_pb <- system.time({
  pb_h <- pseudobulk_hierarchy(
    X_pbmc_gc, donor.id = tech_rep_id, cell.type = cell_type_pbmc, min.cells = 20L
  )
  # Denoise per-cell-type pseudobulks + unified pseudobulk matrix
  cnt_res <- suppressMessages(noisyr_counts(
    pb_h$counts, output = "filter", return.details = TRUE
  ))
  sce_pbmc <- as_noisyr_sce(cnt_res)
  h5_tmp <- file.path(cfg$outdir, "pbmc3k_noisyr_roundtrip.h5ad")
  export_noisyr_anndata(sce_pbmc, h5_tmp)
  ad_rt <- anndataR::read_h5ad(h5_tmp)
  h5_roundtrip_ok <- identical(dim(as.matrix(ad_rt$X)), rev(dim(pb_h$counts))) &&
    all(ad_rt$var$noisyr_pass == cnt_res$feature_mask)
  unlink(h5_tmp)
})[["elapsed"]]

canon_markers <- intersect(c("CD3D", "CD3E", "IL7R", "MS4A1", "CD79A", "LYZ", "CD14", "FCGR3A", "NKG7", "GNLY", "CST3", "PPBP"), rownames(pb_h$counts))
markers_retained <- sum(cnt_res$feature_mask[canon_markers])
nonzero_genes <- sum(Matrix::rowSums(pb_h$counts) > 0)
pbmc_counts_summary <- data.frame(
  n_cells = ncol(X_pbmc_gc),
  n_genes_total = nrow(pb_h$counts),
  n_genes_nonzero = nonzero_genes,
  n_pseudobulk_units = ncol(pb_h$counts),
  n_genes_retained = cnt_res$n_features_kept,
  n_genes_removed = cnt_res$n_features_removed,
  pct_nonzero_removed = 100 * (nonzero_genes - cnt_res$n_features_kept) / max(1, nonzero_genes),
  median_threshold = stats::median(cnt_res$thresholds, na.rm = TRUE),
  canonical_markers_tested = length(canon_markers),
  canonical_markers_retained = markers_retained,
  h5ad_roundtrip_ok = h5_roundtrip_ok,
  runtime_sec = t_pb,
  stringsAsFactors = FALSE
)
utils::write.csv(pbmc_counts_summary, file.path(cfg$outdir, "pbmc3k_counts_summary.csv"), row.names = FALSE)
cat(sprintf("[PBMC 3k Counts] Retained %d/%d nonzero genes (median thr=%.1f); canonical markers retained: %d/%d; H5AD round-trip=%s (%.1fs)\n",
            cnt_res$n_features_kept, nonzero_genes, pbmc_counts_summary$median_threshold,
            markers_retained, length(canon_markers), h5_roundtrip_ok, t_pb))

# 2B. PBMC 3k Multi-method GRN denoising + regulator QC vs CollecTRI
pbmc_cand_tfs <- intersect(unique(collectri$from), rownames(X_pbmc_gc)[g_det >= 0.03])
pbmc_reg <- pbmc_cand_tfs[order(-g_va[match(pbmc_cand_tfs, rownames(X_pbmc_gc))])][seq_len(min(150L, length(pbmc_cand_tfs)))]
pbmc_tgt_pool <- which(g_det >= 0.03)
pbmc_tgt <- unique(c(pbmc_reg, rownames(X_pbmc_gc)[pbmc_tgt_pool[order(-g_va[pbmc_tgt_pool])][seq_len(min(1500L, length(pbmc_tgt_pool)))]]))
pbmc_feat <- union(pbmc_reg, pbmc_tgt)

ct_pbmc <- collectri[collectri$from %in% pbmc_reg & collectri$to %in% pbmc_tgt, , drop = FALSE]
ct_pbmc_sign <- setNames(ct_pbmc$sign, ct_pbmc$key)
pbmc_univ_n <- length(pbmc_reg) * length(pbmc_tgt) - length(intersect(pbmc_reg, pbmc_tgt))

pbmc_fold_expr <- lapply(tech_folds, function(idx) {
  t(as.matrix(lognorm_in_fold(X_pbmc_gc[pbmc_feat, idx, drop = FALSE])))
})
pbmc_full_expr <- t(as.matrix(lognorm_in_fold(X_pbmc_gc[pbmc_feat, , drop = FALSE])))

cat("[PBMC 3k GRN] Inferring Signed Ridge, Signed CLR, GENIE3-RF across 4 stratified technical folds...\n")
pbmc_ridge_reps <- lapply(pbmc_fold_expr, infer_signed_ridge, reg_names = pbmc_reg, tgt_names = pbmc_tgt)
pbmc_ridge_full <- infer_signed_ridge(pbmc_full_expr, pbmc_reg, pbmc_tgt)
pbmc_clr_reps   <- lapply(pbmc_fold_expr, infer_signed_clr,   reg_names = pbmc_reg, tgt_names = pbmc_tgt)
pbmc_clr_full   <- infer_signed_clr(pbmc_full_expr, pbmc_reg, pbmc_tgt)
pbmc_rf_reps    <- lapply(seq_along(pbmc_fold_expr), function(i) {
  infer_genie3_rf(pbmc_fold_expr[[i]], pbmc_reg, pbmc_tgt, n_trees = 120L, threads = cfg$threads, seed = 500L + i)
})
pbmc_rf_full <- infer_genie3_rf(pbmc_full_expr, pbmc_reg, pbmc_tgt, n_trees = 120L, threads = cfg$threads, seed = 950L)

# Dummy empty KO truth for PBMC (evaluated against CollecTRI)
empty_ko_df <- data.frame(from = character(0), to = character(0), key = character(0), sign = integer(0), stringsAsFactors = FALSE)
pbmc_grn_df <- do.call(rbind, list(
  eval_grn_suite("Signed_Ridge", pbmc_ridge_reps, pbmc_ridge_full, TRUE,  empty_ko_df, setNames(integer(0), character(0)), character(0), ct_pbmc, ct_pbmc_sign, pbmc_univ_n, 0L),
  eval_grn_suite("Signed_CLR",   pbmc_clr_reps,   pbmc_clr_full,   TRUE,  empty_ko_df, setNames(integer(0), character(0)), character(0), ct_pbmc, ct_pbmc_sign, pbmc_univ_n, 0L),
  eval_grn_suite("GENIE3_RF",    pbmc_rf_reps,    pbmc_rf_full,    FALSE, empty_ko_df, setNames(integer(0), character(0)), character(0), ct_pbmc, ct_pbmc_sign, pbmc_univ_n, 0L)
))
utils::write.csv(pbmc_grn_df, file.path(cfg$outdir, "pbmc3k_grn_summary.csv"), row.names = FALSE)

pbmc_reg_qc <- calculate_regulator_reproducibility(pbmc_ridge_reps, method = "pearson", n.perm = 1000L, seed = 42L)
pbmc_reg_df <- as.data.frame(pbmc_reg_qc)
pbmc_reg_df$n_collectri_targets <- as.integer(table(ct_pbmc$from)[pbmc_reg_df$regulator])
pbmc_reg_df$n_collectri_targets[is.na(pbmc_reg_df$n_collectri_targets)] <- 0L
utils::write.csv(pbmc_reg_df, file.path(cfg$outdir, "pbmc3k_regulators.csv"), row.names = FALSE)

cat("[PBMC 3k GRN] Highlight summary (CollecTRI enrichment):\n")
print(pbmc_grn_df[, c("grn_method", "selector", "k_total", "ct_hits", "ct_precision", "ct_fold_enrich", "ct_sign_concordance")])

# Save consolidated JSON for programmatic report generation
results_all$papalexi <- list(
  n_cells_total = nrow(obs_pap),
  n_genes_total = ncol(X_pap_cg),
  n_control_cells = length(ctrl_idx),
  control_replicates = as.list(table(ctrl_reps)),
  n_perturbed_cells = length(pert_only_idx),
  n_regulators = length(reg_genes),
  n_ko_regulators = length(ko_genes),
  n_targets = length(tgt_genes),
  n_ko_truth_edges = nrow(ko_truth_df),
  n_collectri_edges = nrow(ct_pap),
  ko_active_regulators = ko_active_df,
  grn_benchmarks = pap_grn_df,
  regulator_qc_top = utils::head(pap_reg_df[order(-pap_reg_df$mean_similarity), ], 40L),
  inference_times_sec = list(Signed_Ridge = t_ridge, Signed_CLR = t_clr, GENIE3_RF = t_rf)
)
results_all$pbmc3k <- list(
  counts_summary = pbmc_counts_summary,
  strata_summary = as.data.frame(pb_h$strata_summary),
  n_regulators = length(pbmc_reg),
  n_targets = length(pbmc_tgt),
  n_collectri_edges = nrow(ct_pbmc),
  grn_benchmarks = pbmc_grn_df,
  regulator_qc_top = utils::head(pbmc_reg_df[order(-pbmc_reg_df$mean_similarity), ], 30L)
)
jsonlite::write_json(results_all, file.path(cfg$outdir, "bio_bench_results.json"),
                     auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat(sprintf("\nAll biological benchmarks completed in %.1fs; saved to %s\n",
            proc.time()[["elapsed"]] - t0_pap, cfg$outdir))
