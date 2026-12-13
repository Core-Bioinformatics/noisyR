#!/usr/bin/env Rscript
# Real-data biological validation benchmark for noisyR v2
#
# Benchmarks:
#   1. Disjoint-cohort human CRISPR Perturb-seq (Papalexi et al. 2021, Nature Genetics; THP-1 ECCITE-seq):
#      - GRN inference (GENIE3-RF, Signed Ridge, Signed CLR) strictly on unperturbed control cells
#        partitioned across three independent lentiviral transduction replicates (rep1-tx, rep3-tx, rep4-tx).
#      - Held-out perturbation-associated expression responses computed strictly on the disjoint perturbed
#        cells (KO_g vs all other KO != g; zero cell overlap with control cells) using full-transcriptome
#        library-size log-normalization (plus subset-normalization sensitivity reporting), BH FDR < 0.05 &
#        |log2FC| > 0.25, and directional sign comparison for signed GRN methods only.
#      - Independent curated reference comparison against CollecTRI human signed TF-target regulons
#        (order-invariant conflict-aggregated signs).
#      - Matched-K comparisons for EVERY distinct noisyR selector budget K (separating sparsity-cutoff
#        selection from ranking gains).
#      - Regulator-level QC (calculate_regulator_reproducibility) with Wave 9 exact per-replicate degree-group null.
#   2. Real human scRNA-seq (10x Genomics PBMC 3k, single donor) + CollecTRI:
#      - End-to-end counts denoising (pseudobulk_hierarchy with true single-donor provenance + technical
#        split batches, noisyr_counts, as_noisyr_sce, export_noisyr_anndata) with canonical marker sanity check.
#      - Separate multi-method GRN denoising + regulator QC vs CollecTRI using explicit single-donor
#        technical-replicate provenance (split_hierarchical_folds(split.level = "technical")).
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
  # counts_gc: FULL transcriptome genes x cells (dgCMatrix or matrix)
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

# Exact conditional tie-averaged expected AP over all permutations within every tied block
# Matches analysis/grn_noise/R/adjacency_noise.R::pr_curve() to machine precision:
# For a tied block with m observations, b positives, and t true positives before the block,
# conditional expected numerator at position j (given pos j is positive) is:
#   t + 1 + (j - 1) * (b - 1) / (m - 1)  (for m > 1; t + 1 for m == 1).
exact_aupr <- function(scores, labels) {
  ok <- is.finite(scores) & !is.na(labels)
  scores <- as.numeric(scores[ok])
  labels <- as.integer(labels[ok] > 0)
  n_pos <- sum(labels == 1L)
  if (n_pos == 0L || n_pos == length(labels)) return(NA_real_)
  ord <- order(-scores)
  sc <- scores[ord]
  lb <- labels[ord]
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
      if (m_b == 1L) {
        aupr <- aupr + ((tp_prev + 1) / (n_prev + 1)) / n_pos
      } else {
        j <- seq_len(m_b)
        cond_num <- tp_prev + 1 + (j - 1) * ((tp_b - 1) / (m_b - 1))
        prec_j <- cond_num / (n_prev + j)
        aupr <- aupr + (tp_b / m_b) * sum(prec_j) / n_pos
      }
    }
    tp_prev <- tp_prev + tp_b
    n_prev <- n_prev + m_b
  }
  aupr
}

# Exact Clopper-Pearson binomial 95% CI on precision (conditional on fixed selected set;
# edge-level independence approximation documented explicitly) + hypergeometric enrichment
eval_edge_set <- function(sel_from, sel_to, sel_sign, truth_keys, truth_sign_map, univ_n) {
  k <- length(sel_from)
  n_truth <- length(truth_keys)
  bg_rate <- if (univ_n > 0) n_truth / univ_n else NA_real_
  if (k == 0L || n_truth == 0L) {
    return(list(
      k = as.integer(k), hits = 0L, precision = NA_real_,
      precision_lo = NA_real_, precision_hi = NA_real_,
      recall = 0, fold_enrichment = NA_real_, fisher_p = 1.0,
      sign_evaluated = 0L, sign_concordance = NA_real_, sign_correct = 0L
    ))
  }
  keys <- paste0(sel_from, "\t", sel_to)
  is_hit <- keys %in% truth_keys
  hits <- sum(is_hit)
  prec <- hits / k
  rec <- hits / n_truth
  fe <- if (is.finite(bg_rate) && bg_rate > 0) prec / bg_rate else NA_real_
  fp <- stats::phyper(hits - 1L, n_truth, max(0L, as.integer(univ_n) - n_truth), k, lower.tail = FALSE)
  # Exact Clopper-Pearson 95% binomial CI (never degenerates to [1, 1] at 2/2!)
  ci <- as.numeric(stats::binom.test(hits, k, conf.level = 0.95)$conf.int)
  sign_eval <- 0L
  sign_corr <- 0L
  sign_conc <- NA_real_
  if (!is.null(sel_sign) && length(sel_sign) == k && !is.null(truth_sign_map)) {
    hit_idx <- which(is_hit)
    if (length(hit_idx) > 0L) {
      ts <- unname(truth_sign_map[keys[hit_idx]])
      ps <- sel_sign[hit_idx]
      ok_s <- !is.na(ts) & ts != 0L & !is.na(ps) & ps != 0L
      sign_eval <- sum(ok_s)
      if (sign_eval > 0L) {
        sign_corr <- sum(sign(ps[ok_s]) == sign(ts[ok_s]))
        sign_conc <- sign_corr / sign_eval
      }
    }
  }
  list(
    k = as.integer(k), hits = as.integer(hits), precision = prec,
    precision_lo = ci[1L], precision_hi = ci[2L],
    recall = rec, fold_enrichment = fe, fisher_p = fp,
    sign_evaluated = as.integer(sign_eval),
    sign_correct = as.integer(sign_corr),
    sign_concordance = sign_conc
  )
}

# --- Multi-method GRN inferrers (regulators x targets matrices) ---
# Exact per-target self-predictor exclusion for overlapping regulator/target genes!
infer_signed_ridge <- function(expr_cg, reg_names, tgt_names, lambda = 10.0) {
  X <- scale(expr_cg[, reg_names, drop = FALSE])
  Y <- scale(expr_cg[, tgt_names, drop = FALSE])
  X[!is.finite(X)] <- 0
  Y[!is.finite(Y)] <- 0
  n_reg <- length(reg_names)
  n_tgt <- length(tgt_names)
  XtX <- crossprod(X)
  diag(XtX) <- diag(XtX) + lambda * nrow(X) / 100
  XtY <- crossprod(X, Y)

  self_match <- match(tgt_names, reg_names)
  non_self_tgt <- which(is.na(self_match))
  self_tgt <- which(!is.na(self_match))

  W <- matrix(0, nrow = n_reg, ncol = n_tgt)
  if (length(non_self_tgt) > 0L) {
    W[, non_self_tgt] <- solve(XtX, XtY[, non_self_tgt, drop = FALSE])
  }
  if (length(self_tgt) > 0L && n_reg > 1L) {
    for (ti in self_tgt) {
      si <- self_match[ti]
      keep_r <- seq_len(n_reg)[-si]
      W[keep_r, ti] <- as.numeric(solve(XtX[keep_r, keep_r, drop = FALSE], XtY[keep_r, ti]))
      W[si, ti] <- 0
    }
  }
  rownames(W) <- reg_names
  colnames(W) <- tgt_names
  W
}

infer_signed_clr <- function(expr_cg, reg_names, tgt_names) {
  X <- expr_cg[, reg_names, drop = FALSE]
  Y <- expr_cg[, tgt_names, drop = FALSE]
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

# Order-invariant CollecTRI loader aggregating duplicate keys cleanly (conflicts -> 0L)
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
  keys <- paste0(df$source_genesymbol, "\t", df$target_genesymbol)
  # Aggregate per key order-invariantly: any stimulation + any inhibition -> 0L (conflict)
  u_keys <- sort(unique(keys))
  kid <- match(keys, u_keys)
  n_uk <- length(u_keys)
  has_act <- logical(n_uk)
  has_rep <- logical(n_uk)
  if (any(is_act)) has_act[unique(kid[is_act])] <- TRUE
  if (any(is_rep)) has_rep[unique(kid[is_rep])] <- TRUE
  agg_sgn <- ifelse(has_act & !has_rep, 1L, ifelse(has_rep & !has_act, -1L, 0L))
  first_pos <- match(u_keys, keys)
  out <- data.frame(
    from = df$source_genesymbol[first_pos],
    to = df$target_genesymbol[first_pos],
    key = u_keys,
    sign = as.integer(agg_sgn),
    stringsAsFactors = FALSE
  )
  cat(sprintf("[CollecTRI] Loaded %d unique directed human TF-target edges (%d activating, %d repressing, %d conflicting/unsigned)\n",
              nrow(out), sum(out$sign > 0L), sum(out$sign < 0L), sum(out$sign == 0L)))
  out
}

# Extract exact centralized log global p-value preserving underflow below 2.2e-308
extract_log_global_p <- function(res) {
  if (!is.null(res$log.global.p.value) && !is.na(res$log.global.p.value)) {
    return(res$log.global.p.value)
  }
  gp <- res$global.p.value
  if (is.finite(gp) && gp > 0) return(log(gp))
  all_lp <- c(
    if (!is.null(res$curves$log_shell_p)) res$curves$log_shell_p[!is.na(res$curves$log_shell_p)] else numeric(0),
    if (!is.null(res$curves$log_cum_p)) res$curves$log_cum_p[!is.na(res$curves$log_cum_p)] else numeric(0)
  )
  if (length(all_lp) > 0L) {
    return(min(0, min(all_lp) + log(length(all_lp))))
  }
  NA_real_
}

collectri <- load_collectri(cfg$collectri)
results_all <- list(
  meta = list(
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    noisyr_version = as.character(utils::packageVersion("noisyr")),
    collectri_total_edges = nrow(collectri),
    precision_ci_method = "clopper_pearson_binomial_exact_conditional_on_selected_set",
    aupr_method = "exact_conditional_tie_averaged_ap",
    normalization_method = "full_transcriptome_library_log1p_1e4"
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

# Independent THP-1 transduction replicates with substantial control cells: rep1-tx, rep3-tx, rep4-tx
main_reps <- c("rep1-tx", "rep3-tx", "rep4-tx")
ctrl_mask <- (pert_gene == "control") & (hto_vec %in% main_reps)
ctrl_idx <- which(ctrl_mask)
ctrl_reps <- hto_vec[ctrl_idx]
cat(sprintf("[Papalexi] Total cells=%d, genes=%d | Control cells across 3 transduction reps=%d (%s)\n",
            nrow(obs_pap), ncol(X_pap_cg), length(ctrl_idx),
            paste(names(table(ctrl_reps)), as.integer(table(ctrl_reps)), sep = "=", collapse = ", ")))

# Control-only feature selection (pooled across control cells; zero perturbation expression leakage)
X_ctrl_gc <- X_pap_gc[, ctrl_idx, drop = FALSE]
X_ctrl_ln <- lognorm_in_fold(X_ctrl_gc)
det_rate <- Matrix::rowMeans(X_ctrl_gc > 0)
gene_mean <- Matrix::rowMeans(X_ctrl_ln)
gene_var <- Matrix::rowMeans(X_ctrl_ln^2) - gene_mean^2

ko_genes <- sort(intersect(setdiff(unique(pert_gene), "control"), genes_pap))
cand_tgt_pool <- which(det_rate >= 0.02)
ord_var <- cand_tgt_pool[order(-gene_var[cand_tgt_pool])]
tgt_genes <- unique(c(ko_genes, genes_pap[ord_var[seq_len(min(1500L, length(ord_var)))]]))

collectri_tfs <- intersect(unique(collectri$from), genes_pap[det_rate >= 0.03])
ct_ord <- collectri_tfs[order(-gene_var[match(collectri_tfs, genes_pap)])]
reg_genes <- unique(c(ko_genes, setdiff(ct_ord, ko_genes)[seq_len(min(125L, length(setdiff(ct_ord, ko_genes))))]))
cat(sprintf("[Papalexi] Regulators=%d (%d CRISPR-KO + %d CollecTRI TFs), Targets=%d\n",
            length(reg_genes), length(ko_genes), length(reg_genes) - length(ko_genes), length(tgt_genes)))

# --- Strictly disjoint held-out perturbation-associated expression responses ---
# Computed strictly on the 18,277 perturbed cells (KO(g) vs all other KO != g; 0% overlap with 2,375 controls!)
pert_only_idx <- which((pert_gene != "control") & (hto_vec %in% main_reps))
pert_g_sub <- pert_gene[pert_only_idx]

build_ko_response_ref <- function(X_dense_tg, label) {
  ko_rows <- list()
  ko_act <- list()
  all_sum <- rowSums(X_dense_tg)
  all_ssq <- rowSums(X_dense_tg * X_dense_tg)
  n_pert_tot <- ncol(X_dense_tg)
  for (g in ko_genes) {
    idx_g <- which(pert_g_sub == g)
    n1 <- length(idx_g)
    n0 <- n_pert_tot - n1
    if (n1 < 30L) next
    sub1 <- X_dense_tg[, idx_g, drop = FALSE]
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
    keep_t <- tgt_genes != g
    qval <- rep(NA_real_, length(tgt_genes))
    qval[keep_t] <- stats::p.adjust(pval[keep_t], method = "BH")
    sig <- keep_t & !is.na(qval) & (qval < 0.05) & (abs(lfc) > 0.25)
    ko_act[[g]] <- data.frame(
      regulator = g, n_ko_cells = n1, n_de_targets = sum(sig),
      max_abs_lfc = if (any(keep_t)) max(abs(lfc[keep_t])) else 0,
      stringsAsFactors = FALSE
    )
    if (any(sig)) {
      # If KO(g) lowers expression (lfc < 0), g is positively associated with target (+1)
      ko_rows[[g]] <- data.frame(
        from = g, to = tgt_genes[sig],
        lfc = lfc[sig], qval = qval[sig],
        sign = ifelse(lfc[sig] < 0, 1L, -1L),
        stringsAsFactors = FALSE
      )
    }
  }
  df_t <- do.call(rbind, ko_rows)
  df_a <- do.call(rbind, ko_act)
  df_t$key <- paste0(df_t$from, "\t", df_t$to)
  list(truth = df_t, active = df_a, sign_map = setNames(df_t$sign, df_t$key), label = label)
}

# Primary reference: FULL-TRANSCRIPTOME library normalization across all 18,649 genes before slicing targets!
X_pert_full_ln <- lognorm_in_fold(X_pap_gc[, pert_only_idx, drop = FALSE])
X_pert_dense <- as.matrix(X_pert_full_ln[tgt_genes, , drop = FALSE])
ko_ref <- build_ko_response_ref(X_pert_dense, "full_transcriptome_norm")
ko_truth_df <- ko_ref$truth
ko_active_df <- ko_ref$active
ko_sign_map <- ko_ref$sign_map

# Sensitivity reference: target-subset normalization (to document normalization sensitivity transparently)
X_pert_sub_dense <- as.matrix(lognorm_in_fold(X_pap_gc[tgt_genes, pert_only_idx, drop = FALSE]))
ko_ref_sub <- build_ko_response_ref(X_pert_sub_dense, "target_subset_norm")
ko_norm_sensitivity <- list(
  n_full_transcriptome_norm = nrow(ko_truth_df),
  n_target_subset_norm = nrow(ko_ref_sub$truth),
  n_shared = length(intersect(ko_truth_df$key, ko_ref_sub$truth$key)),
  jaccard = length(intersect(ko_truth_df$key, ko_ref_sub$truth$key)) /
    length(union(ko_truth_df$key, ko_ref_sub$truth$key))
)

ko_univ_n <- length(ko_genes) * length(tgt_genes) - length(intersect(ko_genes, tgt_genes))
cat(sprintf("[Papalexi] Disjoint perturbation-associated responses (%d perturbed cells, full-transcriptome norm): %d pairs across %d/%d KO regulators (universe=%d, base rate=%.3f%%; subset-norm sensitivity: %d pairs, %d shared)\n",
            length(pert_only_idx), nrow(ko_truth_df), sum(ko_active_df$n_de_targets > 0L), nrow(ko_active_df),
            ko_univ_n, 100 * nrow(ko_truth_df) / ko_univ_n,
            ko_norm_sensitivity$n_target_subset_norm, ko_norm_sensitivity$n_shared))

ct_pap <- collectri[collectri$from %in% reg_genes & collectri$to %in% tgt_genes, , drop = FALSE]
ct_pap_sign <- setNames(ct_pap$sign, ct_pap$key)
pap_univ_n <- length(reg_genes) * length(tgt_genes) - length(intersect(reg_genes, tgt_genes))
cat(sprintf("[Papalexi] CollecTRI overlap in universe (%d edges): %d curated edges (base rate=%.3f%%)\n",
            pap_univ_n, nrow(ct_pap), 100 * nrow(ct_pap) / pap_univ_n))

# --- Strictly in-replicate full-transcriptome normalization & multi-method GRN inference on controls ---
all_feat <- union(reg_genes, tgt_genes)
rep_expr_list <- lapply(main_reps, function(rp) {
  idx_r <- ctrl_idx[ctrl_reps == rp]
  ln_r <- lognorm_in_fold(X_pap_gc[, idx_r, drop = FALSE])
  t(as.matrix(ln_r[all_feat, , drop = FALSE]))
})
names(rep_expr_list) <- main_reps
full_ctrl_expr <- t(as.matrix(X_ctrl_ln[all_feat, , drop = FALSE]))

cat("[Papalexi] Inferring Signed Ridge (exact self-predictor exclusion), Signed CLR, and GENIE3-RF...\n")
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

# Evaluate full-matrix AUPR + noisyR v2 & matched-K baselines for EVERY selector K
eval_grn_suite <- function(method_name, reps_list, full_mat, is_signed, truth_ko_df, truth_ko_sign,
                           ko_regs, ct_df, ct_sign, univ_full_n, univ_ko_n) {
  rg <- rownames(full_mat); tg <- colnames(full_mat)
  nr <- nrow(full_mat); nc <- ncol(full_mat)
  eg <- expand.grid(i = seq_len(nr), j = seq_len(nc))
  keep_ns <- rg[eg$i] != tg[eg$j]
  eg <- eg[keep_ns, , drop = FALSE]
  f_all <- rg[eg$i]; t_all <- tg[eg$j]
  w_all <- as.numeric(full_mat[cbind(eg$i, eg$j)])
  m_all <- abs(w_all)
  # Unsigned methods NEVER receive directional sign vectors!
  s_all <- if (isTRUE(is_signed)) as.integer(sign(w_all)) else NULL
  k_all <- paste0(f_all, "\t", t_all)

  is_ko_reg <- f_all %in% ko_regs
  aupr_ko_full <- if (nrow(truth_ko_df) > 0L) exact_aupr(m_all[is_ko_reg], k_all[is_ko_reg] %in% truth_ko_df$key) else NA_real_
  aupr_ct_full <- exact_aupr(m_all, k_all %in% ct_df$key)

  ord_full <- order(-m_all, f_all, t_all)
  rk_mat <- do.call(cbind, lapply(reps_list, function(rm) {
    v <- abs(as.numeric(rm[cbind(eg$i, eg$j)]))
    rank(-v, ties.method = "average")
  }))
  stab_max_rank <- apply(rk_mat, 1L, max)
  ord_stab <- order(stab_max_rank, -m_all)
  rp_score <- exp(base::rowMeans(log(pmax(rk_mat, 1))))
  ord_rp <- order(rp_score, -m_all)

  rows_out <- list()
  record_sel <- function(label, sel_f, sel_t, sel_s, runtime_s = NA_real_,
                         global_p = NA_real_, log_global_p = NA_real_, status = "ok",
                         matched_to = NA_character_) {
    eff_s <- if (isTRUE(is_signed)) sel_s else NULL
    ev_ct <- eval_edge_set(sel_f, sel_t, eff_s, ct_df$key, ct_sign, univ_full_n)
    in_ko <- sel_f %in% ko_regs
    ev_ko <- eval_edge_set(sel_f[in_ko], sel_t[in_ko],
                           if (!is.null(eff_s)) eff_s[in_ko] else NULL,
                           truth_ko_df$key, truth_ko_sign, univ_ko_n)
    rows_out[[length(rows_out) + 1L]] <<- data.frame(
      grn_method = method_name,
      selector = label,
      matched_to = matched_to,
      status = status,
      k_total = ev_ct$k,
      k_ko_subset = ev_ko$k,
      runtime_sec = runtime_s,
      global_p = global_p,
      log_global_p = log_global_p,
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
      ko_sign_correct = ev_ko$sign_correct,
      ko_sign_concordance = ev_ko$sign_concordance,
      ct_hits = ev_ct$hits,
      ct_precision = ev_ct$precision,
      ct_prec_lo = ev_ct$precision_lo,
      ct_prec_hi = ev_ct$precision_hi,
      ct_recall = ev_ct$recall,
      ct_fold_enrich = ev_ct$fold_enrichment,
      ct_fisher_p = ev_ct$fisher_p,
      ct_sign_n = ev_ct$sign_evaluated,
      ct_sign_correct = ev_ct$sign_correct,
      ct_sign_concordance = ev_ct$sign_concordance,
      stringsAsFactors = FALSE
    )
  }

  configs <- list(
    list(lbl = "noisyr_v2_exchangeable", wm = "magnitude", nm = "exchangeable", cal = "exact", thr = 0.30),
    list(lbl = "noisyr_v2_within_target", wm = "magnitude", nm = "within_target", cal = "exact", thr = 0.30),
    list(lbl = "noisyr_v2_joint_cal", wm = "magnitude", nm = "exchangeable", cal = "joint", thr = 0.30),
    list(lbl = "noisyr_v2_auto_thr", wm = "magnitude", nm = "exchangeable", cal = "exact", thr = "auto")
  )
  if (isTRUE(is_signed)) {
    configs[[length(configs) + 1L]] <- list(
      lbl = "noisyr_v2_signed", wm = "signed", nm = "exchangeable", cal = "exact", thr = 0.30
    )
    configs[[length(configs) + 1L]] <- list(
      lbl = "noisyr_v2_signed_within_target", wm = "signed", nm = "within_target", cal = "exact", thr = 0.30
    )
  }
  configs[[length(configs) + 1L]] <- list(
    lbl = "noisyr_v2_degree_preserving", wm = if (isTRUE(is_signed)) "signed" else "magnitude",
    nm = "degree_preserving", cal = "exact", thr = 0.30, top.m = 5000L
  )

  sel_k_map <- list()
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
    sel_s <- if (!isTRUE(is_signed)) NULL else if ("sign" %in% names(se)) se$sign else as.integer(sign(se$score))
    if (nrow(se) > 0L) sel_k_map[[cf$lbl]] <- nrow(se)
    record_sel(cf$lbl, se$from, se$to, sel_s, runtime_s = t_el,
               global_p = res$global.p.value, log_global_p = extract_log_global_p(res),
               status = res$status)
  }

  # Unfiltered baseline
  pos_idx <- which(m_all > 0)
  record_sel("unfiltered_all", f_all[pos_idx], t_all[pos_idx], if (!is.null(s_all)) s_all[pos_idx] else NULL)

  # Fixed quantile baselines (top 1%, 5%, 10%)
  for (q_frac in c(0.01, 0.05, 0.10)) {
    kq <- max(1L, as.integer(round(q_frac * length(ord_full))))
    idx_q <- ord_full[seq_len(kq)]
    record_sel(sprintf("fixed_top_%dpct", as.integer(round(100 * q_frac))),
               f_all[idx_q], t_all[idx_q], if (!is.null(s_all)) s_all[idx_q] else NULL)
  }

  # Matched-K baselines for EVERY distinct K produced by noisyR selectors!
  # Separates sparsity-cutoff estimation from ranking gains transparently.
  seen_k <- integer(0)
  for (nm_cf in names(sel_k_map)) {
    k_val <- as.integer(sel_k_map[[nm_cf]])
    if (k_val <= 0L || k_val %in% seen_k) next
    seen_k <- c(seen_k, k_val)
    suf <- paste0("_K", k_val)
    idx_fm <- ord_full[seq_len(min(k_val, length(ord_full)))]
    record_sel(paste0("full_top_matched", suf), f_all[idx_fm], t_all[idx_fm],
               if (!is.null(s_all)) s_all[idx_fm] else NULL, matched_to = nm_cf)
    idx_st <- ord_stab[seq_len(min(k_val, length(ord_stab)))]
    record_sel(paste0("stability_matched", suf), f_all[idx_st], t_all[idx_st],
               if (!is.null(s_all)) s_all[idx_st] else NULL, matched_to = nm_cf)
    idx_rp <- ord_rp[seq_len(min(k_val, length(ord_rp)))]
    record_sel(paste0("rank_product_matched", suf), f_all[idx_rp], t_all[idx_rp],
               if (!is.null(s_all)) s_all[idx_rp] else NULL, matched_to = nm_cf)
  }

  do.call(rbind, rows_out)
}

cat("[Papalexi] Running noisyR v2 + matched-K baselines across Signed Ridge, Signed CLR, GENIE3-RF...\n")
pap_grn_df <- do.call(rbind, list(
  eval_grn_suite("Signed_Ridge", ridge_reps, ridge_full, TRUE,  ko_truth_df, ko_sign_map, ko_genes, ct_pap, ct_pap_sign, pap_univ_n, ko_univ_n),
  eval_grn_suite("Signed_CLR",   clr_reps,   clr_full,   TRUE,  ko_truth_df, ko_sign_map, ko_genes, ct_pap, ct_pap_sign, pap_univ_n, ko_univ_n),
  eval_grn_suite("GENIE3_RF",    rf_reps,    rf_full,    FALSE, ko_truth_df, ko_sign_map, ko_genes, ct_pap, ct_pap_sign, pap_univ_n, ko_univ_n)
))

# Regulator-level QC across the 3 transduction replicates (Wave 8 S_P^R group null!)
cat("[Papalexi] Running calculate_regulator_reproducibility() across 3 transduction replicates...\n")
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

cat("[Papalexi] Highlight summary (Perturbation-associated responses & CollecTRI):\n")
print(pap_grn_df[is.na(pap_grn_df$matched_to),
      c("grn_method", "selector", "k_total", "ko_hits", "ko_precision", "ko_fold_enrich",
        "ko_sign_correct", "ko_sign_n", "ct_hits", "ct_fold_enrich")])

# ==============================================================================
# BENCHMARK 2: 10x Human PBMC 3k (Single-Donor Counts + Technical GRN + CollecTRI)
# ==============================================================================
cat("\n=== BENCHMARK 2: 10x Human PBMC 3k + CollecTRI (Single-Donor Technical Replicates) ===\n")
mtx_pbmc <- Matrix::readMM(file.path(cfg$pbmc3k, "matrix.mtx"))
genes_pbmc_tbl <- utils::read.delim(file.path(cfg$pbmc3k, "genes.tsv"), header = FALSE, stringsAsFactors = FALSE)
barcodes_pbmc <- readLines(file.path(cfg$pbmc3k, "barcodes.tsv"))
g_sym <- make.unique(genes_pbmc_tbl[[2L]])
X_pbmc_gc <- as(mtx_pbmc, "CsparseMatrix")
rownames(X_pbmc_gc) <- g_sym
colnames(X_pbmc_gc) <- barcodes_pbmc

# Cell QC filter: >= 200 detected genes/cell; all 32,738 genes retained unfiltered so
# noisyr_counts() operates directly on the raw full-transcriptome gene set.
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
marker_sets <- list(
  T_cells   = c("CD3D", "CD3E", "IL7R"),
  Monocytes = c("LYZ", "S100A8", "CD14"),
  B_cells   = c("MS4A1", "CD79A", "CD79B"),
  NK_cells  = c("GNLY", "NKG7", "PRF1")
)
cl_names <- character(4L)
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

# Explicit single-donor technical pseudo-replicates (never mislabelled as biological donors!)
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

# 2A. End-to-end counts workflow: TRUE single-donor provenance (donor.id = tech_meta$donor, batch = tech_rep_id)
t_pb <- system.time({
  pb_h <- pseudobulk_hierarchy(
    X_pbmc_gc, donor.id = tech_meta$donor, cell.type = cell_type_pbmc,
    batch = tech_rep_id, min.cells = 20L
  )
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
  n_donors = pb_h$n_donors,
  replication_level = pb_h$replication_level,
  n_strata_replicated = pb_h$n_strata_replicated,
  n_strata_total = pb_h$n_strata_total,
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
cat(sprintf("[PBMC 3k Counts] n_donors=%d (%s); retained %d/%d nonzero genes (median thr=%.1f); markers=%d/%d; H5AD=%s (%.1fs)\n",
            pb_h$n_donors, pb_h$replication_level, cnt_res$n_features_kept, nonzero_genes,
            pbmc_counts_summary$median_threshold, markers_retained, length(canon_markers), h5_roundtrip_ok, t_pb))

# 2B. Separate cell-level GRN technical-stability workflow vs CollecTRI (full-transcriptome in-fold norm)
pbmc_cand_tfs <- intersect(unique(collectri$from), rownames(X_pbmc_gc)[g_det >= 0.03])
pbmc_reg <- pbmc_cand_tfs[order(-g_va[match(pbmc_cand_tfs, rownames(X_pbmc_gc))])][seq_len(min(150L, length(pbmc_cand_tfs)))]
pbmc_tgt_pool <- which(g_det >= 0.03)
pbmc_tgt <- unique(c(pbmc_reg, rownames(X_pbmc_gc)[pbmc_tgt_pool[order(-g_va[pbmc_tgt_pool])][seq_len(min(1500L, length(pbmc_tgt_pool)))]]))
pbmc_feat <- union(pbmc_reg, pbmc_tgt)

ct_pbmc <- collectri[collectri$from %in% pbmc_reg & collectri$to %in% pbmc_tgt, , drop = FALSE]
ct_pbmc_sign <- setNames(ct_pbmc$sign, ct_pbmc$key)
pbmc_univ_n <- length(pbmc_reg) * length(pbmc_tgt) - length(intersect(pbmc_reg, pbmc_tgt))

pbmc_fold_expr <- lapply(tech_folds, function(idx) {
  ln_f <- lognorm_in_fold(X_pbmc_gc[, idx, drop = FALSE])
  t(as.matrix(ln_f[pbmc_feat, , drop = FALSE]))
})
pbmc_full_expr <- t(as.matrix(X_pbmc_ln[pbmc_feat, , drop = FALSE]))

cat("[PBMC 3k GRN] Inferring Signed Ridge (self-excluded), Signed CLR, GENIE3-RF across 4 stratified technical folds...\n")
pbmc_ridge_reps <- lapply(pbmc_fold_expr, infer_signed_ridge, reg_names = pbmc_reg, tgt_names = pbmc_tgt)
pbmc_ridge_full <- infer_signed_ridge(pbmc_full_expr, pbmc_reg, pbmc_tgt)
pbmc_clr_reps   <- lapply(pbmc_fold_expr, infer_signed_clr,   reg_names = pbmc_reg, tgt_names = pbmc_tgt)
pbmc_clr_full   <- infer_signed_clr(pbmc_full_expr, pbmc_reg, pbmc_tgt)
pbmc_rf_reps    <- lapply(seq_along(pbmc_fold_expr), function(i) {
  infer_genie3_rf(pbmc_fold_expr[[i]], pbmc_reg, pbmc_tgt, n_trees = 120L, threads = cfg$threads, seed = 500L + i)
})
pbmc_rf_full <- infer_genie3_rf(pbmc_full_expr, pbmc_reg, pbmc_tgt, n_trees = 120L, threads = cfg$threads, seed = 950L)

empty_ko_df <- data.frame(from = character(0), to = character(0), key = character(0), sign = integer(0), stringsAsFactors = FALSE)
pbmc_grn_df <- do.call(rbind, list(
  eval_grn_suite("Signed_Ridge", pbmc_ridge_reps, pbmc_ridge_full, TRUE,  empty_ko_df, setNames(integer(0), character(0)), character(0), ct_pbmc, ct_pbmc_sign, pbmc_univ_n, 0L),
  eval_grn_suite("Signed_CLR",   pbmc_clr_reps,   pbmc_clr_full,   TRUE,  empty_ko_df, setNames(integer(0), character(0)), character(0), ct_pbmc, ct_pbmc_sign, pbmc_univ_n, 0L),
  eval_grn_suite("GENIE3_RF",    pbmc_rf_reps,    pbmc_rf_full,    FALSE, empty_ko_df, setNames(integer(0), character(0)), character(0), ct_pbmc, ct_pbmc_sign, pbmc_univ_n, 0L)
))
utils::write.csv(pbmc_grn_df, file.path(cfg$outdir, "pbmc3k_grn_summary.csv"), row.names = FALSE)

pbmc_reg_qc <- calculate_regulator_reproducibility(pbmc_ridge_reps, method = "pearson", n.perm = 1000L, seed = 42L)
pbmc_reg_df <- as.data.frame(pbmc_reg_qc)
pbmc_reg_df$grn_method <- "Signed_Ridge"
pbmc_reg_df$n_collectri_targets <- as.integer(table(ct_pbmc$from)[pbmc_reg_df$regulator])
pbmc_reg_df$n_collectri_targets[is.na(pbmc_reg_df$n_collectri_targets)] <- 0L
utils::write.csv(pbmc_reg_df, file.path(cfg$outdir, "pbmc3k_regulators.csv"), row.names = FALSE)

cat("[PBMC 3k GRN] Highlight summary (CollecTRI enrichment):\n")
print(pbmc_grn_df[is.na(pbmc_grn_df$matched_to),
      c("grn_method", "selector", "k_total", "ct_hits", "ct_precision", "ct_fold_enrich",
        "ct_sign_correct", "ct_sign_n")])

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
  ko_norm_sensitivity = ko_norm_sensitivity,
  n_collectri_edges = nrow(ct_pap),
  ko_active_regulators = ko_active_df,
  grn_benchmarks = pap_grn_df,
  regulator_qc_summary = list(
    n_reproducible_by_method = as.list(tapply(pap_reg_df$reproducible, pap_reg_df$grn_method, sum)),
    n_q_le_005_by_method = as.list(tapply(!is.na(pap_reg_df$q_value) & pap_reg_df$q_value <= 0.05, pap_reg_df$grn_method, sum))
  ),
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
  regulator_qc_summary = list(
    n_reproducible = sum(pbmc_reg_df$reproducible),
    n_q_le_005 = sum(!is.na(pbmc_reg_df$q_value) & pbmc_reg_df$q_value <= 0.05),
    reproducible_regulators = pbmc_reg_df$regulator[pbmc_reg_df$reproducible]
  ),
  regulator_qc_top = utils::head(pbmc_reg_df[order(-pbmc_reg_df$mean_similarity), ], 30L)
)
jsonlite::write_json(results_all, file.path(cfg$outdir, "bio_bench_results.json"),
                     auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat(sprintf("\nAll biological benchmarks completed in %.1fs; saved to %s\n",
            proc.time()[["elapsed"]] - t0_pap, cfg$outdir))
