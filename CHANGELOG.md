# Changelog

All notable changes on the **noisyR v2** development branch (`v2`) are documented
here. Concise package release notes for R / `pkgdown` are also maintained in
[NEWS.md](NEWS.md).

## Unreleased (`v2` — `2.0.0.9000`)

### Wave 4 — Statistical Calibration, Data Integrity, Scalability & 2027 Interop
- **Exact Discrete GRN Calibration, Degree-Conditioned Nulls & Change-Point Selection (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Rebuilt `noisyr_topset_overlap_c` with cancellation-free exact discrete
    upper-tail p-values (`phyper`/`dhyper` and exact discrete convolution for
    unsigned and signed overlaps), exact signed multivariate-hypergeometric
    variance, and compact `uint16_t` target scratch (50% native memory reduction).
  - Replaced the heuristic cutoff scan with global Bonferroni FWER gating
    (`alpha = 0.05`, optional `calibration = "permutation"`), strict majority
    replicate confirmation (`floor(R/2) + 1`), exact Shell-CUSUM change-point
    selection (fixing the two-failing-shell bypass, gating adjacent interpolation
    on significance, and capping strictly at observed `active.counts`), optional
    `selection.rule = "lcb"`, `k.ci` bounds, and `global.p.value`.
    - Across **22,000 independent null trials** (2,000 trials × 11 unsigned &
      signed cells covering `N = 100, 1,000, 10,000`, `R = 2, 3, 4`, and signed
      `p+ = 0.5, 0.9`), empirical FWER dropped from `5.7%–25.5%` to **`0.0000`**
      (`0/2,000`, 95% CI `[0.0000, 0.0018]`) for both fixed `0.30` and `"auto"`.
  - Added **`null.model = c("exchangeable", "within_target", "within_regulator",
    "degree_preserving")`** backed by C99 `noisyr_topset_stratified_c` and an
    exact $O((n_r + n_t)\log(n_r + n_t))$ capped Sinkhorn-Knopp degree solver
    supporting both directed bipartite and symmetric undirected graphs (rejecting
    directed strata nulls on undirected inputs):
    - Hot-target nulls (`40x40` 5 hot at `20x`, `50x50` 10 hot at `15x`, 30 trials
      each): cuts false-positive rate from `100%` (`median K = 174 / 383`) down
      to **`0.0%` (`0/30, max K = 0`)**.
    - Planted signal (`60` true edges) + 5 hot targets (`10x`): raises `F1` from
      `0.426` (`exchangeable`) to **`0.984`** (`within_target` & `degree_preserving`).
    - Undirected `CLR G=400` scRNA-seq benchmark: symmetric `degree_preserving`
      raises `F1` from `0.118` (`K = 9,438`) to **`0.258`** (`K = 2,841`).
- **Canonical Identity, Exact Streaming Parity & 2027 GRN Workflows (`R/noisyr_adjacency.R`, `R/noisyr_adjacency_ext.R`):**
  - Added `grn_universe()`, universal truncation-independent geometric grids
    (`step.min = 5`), `is.truncated` tracking, single `.canonical_edge_endpoints()`
    canonicalization across dense/sparse/streaming/full-data paths, exact top-$M$
    censoring parity, cross-chunk duplicate guards (`deduplicate = c("buffer", "exact")`),
    all-replicate symmetry inference, duplicate-dimname validation, sign-coherent
    consensus with strict `min.sign.agreement = 0.6` (rejecting unresolved `sign == 0`
    and legacy `"concordance"` in signed mode), and honest edge diagnostics
    (`support_n`, `eligible_n`, `rank_median`, `rank_iqr`, `rank_shell_excess`).
  - Added replayable **`fit_noisyr_adjacency()` -> `select_edges()` ->
    `apply_edge_selection()`**, multi-omic **`noisyr_adjacency_multiomic()`**
    (TF-region-gene pathways), and buffered **`split_spatial_blocks()`**.
  - Updated `read_grn_edges()` with genuine column-projected Arrow Parquet
    batch streaming (`arrow::Scanner$create(ds, projection = ..., batch_size = ...)`:
    `2,000,000` rows streamed in `1.02s`, `21` batches `<= 100k`, flat `+43.7 MB`
    RSS), priority-ordered signed column precedence (`importance_x_rho` > `importance`,
    `coef_mean` > `coef_abs`), explicit `cols` override, and `keep.extra = TRUE`.
- **Sparse-Native Regulator QC & Experimental Design (`src/sliding_cor.c`, `R/noisyr_adjacency_ext.R`, `R/noisyr_adjacency.R`):**
  - Rebuilt `calculate_regulator_reproducibility()` with genuine self-coordinate
    exclusion (fixing `matrix(1, 2, 2)` artifact), general `dgCMatrix`
    canonicalization (fixing `dsCMatrix` miscount), robust per-target
    `(x - median) / MAD` standardisation, sparse-native $O(\text{nnz})$ sufficient
    statistics + C99 `noisyr_sparse_perm_null_c` exact conditional target-permutation
    null (Phipson-Smyth finite-sample p-values, never zero), optional
    `null.method = "cross_regulator"`, explicit `calibration_status` /
    `n_null_pairs` / `min_attainable_p`, and `allow.uncalibrated = FALSE`:
    - `250`-trial sparse binary null (`20 x 100 x 2`, 1 target/TF): **`0/250`**
      (`0.0000`, 95% CI `[0.0000, 0.0146]`, `0` zero p-values vs Wave 3 `16%` FDR).
    - `20,000 x 20,000 x 5` sparse regulator QC (`B = 200` permutations):
      **`6.20s`**, peak RSS **`311.2 MB`** (51x lower than Wave 3's `16 GB` `U.list`).
    - Matched-decoy scRNA-seq benchmark: **AUROC `1.0000`**, `FPR = 0.000`,
      `TPR = 0.525` (up from `0.450`).
  - Fixed unseeded parallel RNG duplication in `infer_grn_replicates()` via
    independent `L'Ecuyer-CMRG` per-fold streams and implemented Stratified
    GroupKFold when both `groups` and `strata` are passed to `split_cells_for_grn()`.
- **Expression Denoising, Containers, C99, BAM/GTF & Shiny Hardening:**
  - **Expression (`R/calculate_noise_threshold*.R`, `R/calculate_expression_similarity_counts.R`, `R/get_methods_correlation_distance.R`, `R/remove_noise_from_matrix.R`, `R/noisyr_counts.R`, `R/optimise_window_length.R`, `R/s3_methods.R`):**
    exact `pmax(0, 2^x - 1)` Boxplot/density inverse, raw-scale RPM/Quantile
    threshold inversion, constant/zero-sample isolation (`NA_real_` for failed
    samples; `count > 0` at threshold `0`), independent density-only dispatch,
    corrected `tanimoto` (`d`), `ruzicka` (`s`), and `kulczynski_s` (`s`)
    classifications verified empirically across all 46 `philentropy` metrics,
    bounded `distance.transform = c("bounded", "reciprocal", "exp")` default
    (`1 / (1 + d)`), `output = c("adjust", "filter", "diagnostic")`, condition-aware
    `within_condition` filtering + `min.replicates`, headless-safe `make.plot =
    interactive()`, clean `...` routing, and updated S3 methods.
  - **Containers & Interop (`R/noisyr_containers.R`):** Seurat v5 split-layer
    `assay`/`layer`/`layer.policy`, strict named `sample.id`/`group.by` alignment,
    unified sparse `dgCMatrix` `na.policy`, blockwise `DelayedArray` pseudobulk
    aggregation, `as_noisyr_sce()`, and `export_noisyr_anndata()`.
  - **C99 & Transcript/BAM/GTF (`src/sliding_cor.c`, `R/calculate_expression_profile.R`, `R/remove_noise_from_bams.R`, `R/filter_genes_transcript.R`, `R/noisyr_transcript.R`, `R/cast_gtf_to_genes.R`):**
    shift-and-scale + Neumaier compensated `noisyr_sliding_pearson_c`, exact
    zero-distance associativity in `noisyr_sliding_dist_c`, checked SAMv1 CIGAR
    parser `cigar_next_op()` with `int64_t` overflow guards, strict op validation,
    `include.deletions = FALSE` default, $O(B(\log E + \text{hits}))$ sorted-interval
    exon sweep, `R_CheckUserInterrupt()` across all coverage/CIGAR/permutation C
    loops, BAM input/output collision rejection + atomic staging + `.sorted.bam`
    safe indexing + zero-read MAPQ warning + named sample-threshold alignment +
    `expression.matrix` capture, and chunked `##FASTA`-stopping GTF/GFF3 decoding.
  - **Shiny & Compatibility (`inst/shiny/noisyR_app/app.R`, `R/run_noisyr_app.R`):**
    replaced invalid CSV-guard regex with exact first-character prefix check
    covering data/rownames/headers, added generation-counter stale-state
    invalidation + valid-domain boundary banners + faithful `fit_noisyr_adjacency()`
    script export + `shinyOptions()` restoration on exit, and restored historical
    positional argument order across all updated functions.
  - **Validation & Docs:** `GENIE3-RF G=400` `F1 = 0.522` (`within_target` `0.526`),
    `Ridge G=400` `F1 = 0.571` (`18.4x` independent Perturb-seq enrichment),
    `Ridge G=1500` `F1 = 0.625`, `C1` `F1 = 0.921–0.959`, `C2` `F1 = 0.927–0.971`,
    executable GRN vignette asserting exact in-memory == streaming parity, removed
    stale tracked HTML vignette, and **449 / 449 passing `testthat` assertions**
    (`0` failures, `0` warnings, `0` skips).

### Fresh-Eyes Audit Remediation & 2027 Modernization (`v2` Wave 3)
- **Redesigned GRN Adjacency Engine (`src/sliding_cor.c`, `R/noisyr_adjacency.R`, `R/noisyr_adjacency_ext.R`):**
  - Added C99 `noisyr_topset_overlap_c` implementing geometric-$K$ local-shell and
    cumulative top-set overlap (`calculate_edge_topset()`, new default
    `similarity.measure = "topset"`) against the exact tie-aware hypergeometric
    null $p_0$ and conditional standard error $Z$-score gate (`z.min = 3.0`),
    with sustained-drop selection and linear interpolation:
    - Eliminates window-size saturation under dense `top.m = NULL`: `K*` now
      tracks planted network size across two orders of magnitude ($G = 2000$:
      `200 -> 217`, `1,000 -> 1,124`, `4,000 -> 4,647`, `20,000 -> 23,442`,
      `F1 = 0.921–0.959`).
    - Eliminates rank-1 fragility when true edges have independent per-fold
      strengths (`200 -> 229`, `4,000 -> 4,632`, `20,000 -> 23,331`,
      `F1 = 0.923–0.932`).
    - First-class calibrated abstention (`K = 0`, `status = "no_crossing"` /
      `"insufficient_evidence"`) on all-zero and pure white-noise networks
      (both `"topset"` and legacy `"concordance"`).
    - Supports `similarity.threshold = "auto"` (null-gated cumulative plateau
      calibration) and per-edge `replicate_support`, `sign_agreement`, and
      `local_reproducibility`.
  - Added **`weight.mode = c("magnitude", "signed", "positive")`** across dense,
    sparse, edge-list, and streaming paths (ranking by `|weight|` with exact
    empirical sign-adjusted hypergeometric null when `"signed"`).
  - Under `"topset"`, single-pass streaming (`two.pass = FALSE`) matches dense
    in-memory evaluation identically for every $K \le \text{top.m} / 2^{\delta}$;
    fixed boundary-tie multiplicity tracking (eliminating streaming tie
    promotion), `gzfile()` decompression for `.gz` files, literal gene IDs
    (`"NA"`, `"T"`, `"F"`), and added universal tool importer **`read_grn_edges()`**
    (GRNBoost2 / pySCENIC, SCENIC+, CellOracle, LINGER, CSV/TSV/gz, and optional
    Apache Arrow Parquet).
  - Automatic dimname alignment across replicates and `full.adj`, `full.adj`
    deduplication, `symmetric = TRUE` square-matrix check, sparse $2^{53}$ key
    bound check, and double-safe overlap checks.
- **Leakage-Safe Experimental Design & Calibrated Regulator QC:**
  - Upgraded `split_cells_for_grn()` with whole-donor / batch / spatial-block
    GroupKFold (`groups = ...`), explicit preservation of `NA` strata, 100%
    partition assertion, and local RNG state preservation.
  - Upgraded `infer_grn_replicates()` with in-fold `preprocess.fn = ...`
    (eliminating cross-fold normalisation/scaling leakage) and deterministic
    per-fold RNG streams identical across serial and parallel runs.
  - Upgraded `calculate_regulator_reproducibility()` with robust per-target
    median centering (`center.targets = TRUE`) and cross-regulator empirical
    null calibration (`p_value`, BH `q_value`, rejecting target-variance decoys),
    $O(\text{nnz})$ transposed `CsparseMatrix` access, self-edge exclusion, and
    absent-replicate accounting (matched-decoy AUROC `1.000`, `FPR = 0.000`).
- **Single-Cell, Spatial & Bioconductor Native Counts Workflow (`R/noisyr_containers.R`, `R/noisyr_counts.R`, `R/remove_noise_from_matrix.R`):**
  - Exported sparse-native `pseudobulk_aggregate()` (`counts %*% indicator` by
    `sample.id` and optional `group.by`) and added direct `dgCMatrix`,
    `SummarizedExperiment`, `SingleCellExperiment` (`SpatialExperiment`), and
    `SeuratObject` support in `noisyr_counts()`.
  - Added `return.details = TRUE` (`noisyr_counts_result` with raw-count
    `feature_mask`) and `filter.only = TRUE` / `round.threshold` in
    `remove_noise_from_matrix()` without allocating an `nrow x ncol` dense
    threshold matrix.
- **Critical & High Pipeline Bug Fixes (Transcript, Counts, C99, Shiny, Packaging):**
  - **BAM filtering (`R/remove_noise_from_bams.R`, `R/noisyr_transcript.R`):**
    replaced `filterBam(which = gr)` with a single-pass, duplicate-free C99
    CIGAR-aware `FilterRules` scan (`noisyr_cigar_overlaps_sorted_c`), fixing
    both Rsamtools' empty-`which` unrestricted-read retention bug (now writes a
    valid 0-record header-only BAM) and duplicate emission of reads spanning
    multiple retained exons; forwarded `ncores` from `noisyr_transcript()`,
    added `write.bams = FALSE`, and rejected duplicate `destination.files`.
  - **CIGAR-aware transcript coverage (`src/sliding_cor.c`, `R/calculate_expression_profile.R`, `R/calculate_expression_similarity_transcript.R`):**
    added `noisyr_coverage_from_cigar_c` and `noisyr_cigar_exon_counts_c`
    handling SAMv1 `M/=/X/D` blocks and `N` intron skips while excluding
    upstream-slack-only reads identically across single-exon and T16 batches.
  - **Transcript filtering & GTF parsing (`R/filter_genes_transcript.R`, `R/cast_gtf_to_genes.R`):**
    fixed gene-level `expression.matrix` matching by `rownames` (eliminating
    positional logical recycling over exons); fixed GTF/GFF3 parsing for
    apostrophes (`quote = ""`), `##FASTA` trailers, and missing attributes.
  - **Counts & C99 correctness (`src/sliding_cor.c`, `R/calculate_noise_threshold.R`, `R/calculate_expression_similarity_counts.R`, `R/optimise_window_length.R`, `R/calculate_first_minimum_density.R`, `R/get_methods_correlation_distance.R`):**
    fixed `Density_based-RPM_normalisation` column-major recycling (`sweep`),
    per-sample NA isolation in threshold curves, genuine zero-comparison
    averaging across all `ncol - 1` samples, direct `min == max` constant-window
    detection (fixing `rep(0.1, 12)` in Pearson), scale-safe `!R_FINITE` guards,
    `int64_t` coverage bounds, `R_CheckUserInterrupt()`, dead-worker `NULL`
    checks across all `mclapply` call sites, and explicit name-based metric
    classification.
  - **Shiny hardening (`inst/shiny/noisyR_app/app.R`, `R/run_noisyr_app.R`):**
    bound counts and GRN pipelines to atomic fit objects invalidated immediately
    on dataset replacement, added `max.upload.mb` / `max.cores` caps, density
    subsampling, dynamic inverse-distance slider scaling, spreadsheet-safe CSV
    export guard, Wave 3 GRN controls (`topset`, `weight.mode`, `auto`, `K = 0`
    banner), and faithful reproducible script generation.
  - **Package hygiene & docs:** switched `NAMESPACE` to explicit `roxygen2`
    exports + S3 registrations (`R/s3_methods.R`: `print`/`summary`/`plot`),
    added executable GRN vignette (`vignettes/vignette_noisyr_grn.Rmd`), fixed
    `DE_edgeR` example in `vignettes/vignette_noisyr_counts.Rmd`, bumped
    `Depends: R (>= 4.1.0)`, expanded `testthat` to **293 passing assertions**
    (including live `SingleCellExperiment`, `SeuratObject`, and Arrow Parquet
    tests), and passed `R CMD check --as-cran --no-manual` with **0 errors,
    0 warnings**.

### Integrated Upstream Work
- Merged `perf/optimise-counts-pipeline-and-shiny-app` (`bd248ec`) and
  `claude/grn-adjacency-noise-3f108c` (`bfa21f7`) cleanly onto `v2` (`b82befa`,
  both sharing parent `ded33b4`):
  - **Counts pipeline optimisations:** vectorised per-window correlation/distance
    (`stats::cor(x, Y)` and `philentropy::dist_one_many()`), optional Unix
    fork parallelism (`n.cores`), split `calculate_noise_threshold_curves()` /
    `noise_thresholds_from_curves()`, single-pass curve reuse in
    `calculate_noise_threshold_method_statistics()`, upper-triangle Welch
    t-tests in `optimise_window_length()`, whole-matrix `cast_matrix_to_numeric()`,
    and bug fixes in `calculate_first_minimum_density()`.
  - **Transcript (BAM) pipeline optimisations:** batched `Rsamtools::scanBam()`
    queries (`genes.per.batch = 500`), minimal BAM fields (`pos`, `qwidth`,
    `mapq`), difference-array coverage (`.coverage_from_reads()`), forked batch
    parallelism dropping `doParallel`/`foreach`, vectorised GTF attribute
    parsing in `cast_gtf_to_genes()`, fast `%in%` gene filtering in
    `filter_genes_transcript()`, and `GenomicRanges::reduce()` before
    `filterBam()`.
  - **Interactive Shiny app:** `run_noisyr_app()` (`inst/shiny/noisyR_app/app.R`)
    covering data upload/demo, similarity computation, instant curve-backed
    threshold exploration, method-comparison heatmap, and denoised CSV / R
    script export.
  - **GRN adjacency noise prototype:** `analysis/grn_noise/` exploring rank-based
    tail-score transformation, adaptive top-M pre-filtering, O(n) concordance
    similarity, and simulated benchmarks against permutation FDR and stability
    selection.

### Performance, Streaming GRN, Shiny Tab & Validation (`v2` Wave 2)
- **Incremental C99 Spearman & 10 C99 distance kernels (`src/sliding_cor.c`, `R/calculate_expression_similarity_counts.R`, `OPTIMISATION.md` C4):**
  - Upgraded `noisyr_sliding_spearman_c` from per-window full sorting (`O(w log w)`)
    to incremental sliding-window survivor filtering + merge (`O(w + step log step)`),
    delivering a further **6.03x** speedup at 1 core (`2.231s -> 0.370s`, **20.5x**
    vs vectorised R) and **4.80x** at 4 cores (`0.586s -> 0.122s`, **16.2x** vs
    vectorised R) on 20k genes × 12 samples with exact (`< 1e-13`) tie-aware parity.
  - Added C99 kernel `noisyr_sliding_dist_c` accelerating 10 hot `philentropy`
    probability distances/similarities (`euclidean`, `manhattan`, `chebyshev`,
    `squared_euclidean`, `cosine`, `canberra`, `sorensen`, `jaccard`, `hellinger`,
    `jensen-shannon`) with exact (`< 1e-12`) parity (**2.69x–2.93x** faster on
    Euclidean/Manhattan/Cosine, sub-100ms on 4 cores).
- **Transcript `T16` reduced-region scanning & C99 coverage (`src/sliding_cor.c`, `R/calculate_expression_profile.R`, `R/calculate_expression_similarity_transcript.R`):**
  - Implemented `GenomicRanges::reduce()` + `findOverlaps()` batch merging in
    `.expression_profiles_batch()` so overlapping exons sharing a genomic locus
    are queried once per BAM and sliced from a single C99 difference-array
    coverage vector (`noisyr_coverage_from_reads_c`), matching
    `calculate_expression_profile()` identically (~14% faster on 2k overlapping
    simulated exons, reducing BAM seeks proportionally to isoform overlap).
- **Sparse integer keys, streaming GRNs, ergonomics & regulator QC (`R/noisyr_adjacency.R`, `R/noisyr_adjacency_ext.R`):**
  - Replaced string `paste`/`strsplit` keys in the sparse `Matrix` path of
    `prepare_adjacency_edges()` with exact 53-bit integer composite keys
    (`ii + (jj - 1) * nr`), speeding up sparse GRN processing **3.26x** at
    $G = 5000$ (`2.614s -> 0.801s`, now **2.95x faster** than dense `2.362s`).
  - Added `infer_grn_replicates()` (disjoint/stratified splits + parallel fold
    inference + optional `full.adj`, directly accepted by `noisyr_adjacency()`).
  - Added bounded-memory $O(M \cdot R)$ streaming with reservoir quantile sketches:
    `stream_dense_blocks()`, `prepare_adjacency_edges_streaming()`, and
    `noisyr_adjacency_streaming()` (verified on a 20k-gene × 2k-TF = 40M-edge/rep
    network across 3 replicates in `30.1s` at `232 MB` peak RSS with `F1 = 0.988`).
  - Added **chance-adjusted concordance** (`null.adjust = TRUE` default in
    `calculate_edge_concordance()`, subtracting the exact independence null
    $p_0 = \min(1, 2^{-(L_j - \delta)})$) so the noise floor stays at `0` even on
    small or dense networks without left-tail blow-up.
  - Added `calculate_regulator_reproducibility()` for $O(G \cdot R)$ per-regulator
    QC across disjoint folds (AUROC `1.000` separating active vs decoy TFs on
    nonlinear NB/dropout scRNA-seq simulations).
- **Shiny app GRN Adjacency tab (`inst/shiny/noisyR_app/app.R`, `R/run_noisyr_app.R`):**
  - Added `"5 · GRN Adjacency"` nav panel with multi-file edge-list upload,
    optional full-data network upload, built-in simulated directed GRN demo,
    instant concordance threshold slider (`adjacency_edges_from_curves()`),
    high-Jaccard overlap warning banner, edge preview, CSV and reproducible R
    script downloads, and fixed a `plotly_click` startup warning.
- **Extended GRN validation (`analysis/grn_noise/R/comparators_v2.R`, `analysis/grn_noise/run_validation_v2.R`):**
  - Added nonlinear Hill-kinetics + Negative-Binomial + dropout scRNA-seq
    simulations, real tree-based GENIE3-RF (`ranger`, highlighting why unbiased
    `impurity_corrected` importance is critical vs biased raw impurity), CLR,
    Li et al. (2011) IDR Gaussian copula mixture EM, Empirical-Bayes local FDR
    (`locfdr`), and fold-size / threshold sensitivity analysis.
- **Tests & documentation:** generated Rd files for all 5 new exported functions,
  updated `README.md` / `OPTIMISATION.md` / `analysis/grn_noise/README.md`, and
  expanded `testthat` coverage to **190 passing assertions** (including
  `shiny::testServer()` reactive testing; `R CMD check --as-cran`: 0 errors,
  0 warnings).

### Performance, Bug Fixes & GRN Adjacency API (`v2` Wave 1, `1b0c74b`)
- **Compiled C99 sliding-window kernels (`src/sliding_cor.c`, `OPTIMISATION.md` C3 & C4):**
  - Added exact two-pass sliding-window Pearson (`noisyr_sliding_pearson_c`) and
    tie-aware sliding-window Spearman (`noisyr_sliding_spearman_c`, exploiting
    the already-sorted reference column and skipping constant windows) with
    registered native routines (`useDynLib(noisyr, .registration = TRUE, .fixes = ".C_")`)
    and pure-R fallback when sourced without compilation.
  - Numerically verified identical to pure-R `stats::cor()` (`< 1e-13`) across
    ties, zeros, floats, constant windows, and `NA`s; delivers an additional
    ~2.9x speedup on Pearson and ~3.3x–3.4x speedup on Spearman on top of the
    vectorised R baseline (20k genes x 12 samples: 0.093s Pearson / 0.590s
    Spearman on 4 cores).
- **First-class GRN Adjacency Noise API (`R/noisyr_adjacency.R`, `noisyr("adjacency", ...)`):**
  - Promoted the GRN adjacency noise methodology into exported package functions:
    `split_cells_for_grn()` (with optional stratification), `prepare_adjacency_edges()`
    (supporting dense matrices, sparse `Matrix` including symmetric `dsCMatrix`,
    and edge-list `data.frame`s without densifying), `calculate_edge_concordance()`
    (backed by zero-allocation C kernel `noisyr_concordance_col_c` + `n.cores`),
    `adjacency_edges_from_curves()` (with `full.adj` full-data ranking and cached
    consensus ordering), and `noisyr_adjacency()` (adaptive `top.m` widening +
    high-Jaccard replicate overlap warning against bootstrap/seed leaks).
- **Bug fixes & transcript pipeline hardening (`OPTIMISATION.md` T7, T11, T14, T15):**
  - Fixed a duplicate-quantile lookup bug in Boxplot `noise_thresholds_from_curves()`
    (`match(tail(v[v < thr], 1), v)` could select an earlier bin when two bins
    shared a quantile value; now uses `max(which(v < thr)) + 1L`).
  - Fixed `calculate_expression_similarity_transcript()` to drop only the
    diagonal (`diag(cors) <- NA`) rather than all entries equal to `1` (T7).
  - Hardened `cast_gtf_to_genes()` with anchored exact-key matching (preventing
    substring collisions like `havana_gene_id`), trailing-semicolon stripping,
    GFF3 `key=value` support, and empty-feature handling (T11).
  - Harmonised `remove_noise_from_bams()` MAPQ filtering to exact
    `mapq %in% mapq.unique` via `S4Vectors::FilterRules` (T15), avoided
    deserialising unused BAM fields (`what = "mapq"`), guarded empty `genes.sub`,
    and added parallel BAM filtering (`ncores`, ~3.15x faster across 4 BAMs on
    4 cores, T14).
  - Guarded all-NA CV selection in `noisyr_counts()` and `noisyr_transcript()`,
    replaced loop `rbind` with `dplyr::bind_rows` and added `subsize > 0` guard
    in `optimise_window_length()`, and hardened `inst/shiny/noisyR_app/app.R`
    edge cases (`plotly_click`, zero-mean CV, `<2`-point density plot, pre-Step-2
    script export, `detectCores()` `NA`).
- **Tests & documentation:** generated roxygen2 Rd docs for all new/updated
  exports and expanded `testthat` coverage to 124 passing assertions across
  counts, transcript, and adjacency pipelines (`R CMD check --as-cran`: 0 errors,
  0 warnings).

### Compatibility, Reliability & Bug Fixes (`0a26995`)
- **Dropped `preprocessCore` dependency:** replaced the single
  `preprocessCore::normalize.quantiles()` call in
  `calculate_noise_threshold_curves()` with an internal tie-aware Bolstad
  quantile normalisation helper (`.quantile_normalise()`, matching upstream
  `qnorm.c` midpoint average-rank interpolation plus an NA-tolerant fallback).
  Fixes unconditional `pthread_create()` errno 22 crashes on modern Linux/glibc
  Bioconda builds.
- **R 4.5 / CRAN compliance:** migrated `inst/CITATION` from deprecated
  `citHeader()`/`citEntry()` to `bibentry()`, declared `stats` in `DESCRIPTION`
  `Imports`, and excluded `^analysis$` and `^CHANGELOG\.md$` in `.Rbuildignore`.
- **Startup & plotting fixes:** passed `lib.loc = libname` with safe fallback in
  `.onAttach()` (`R/zzz.R`), fixed `ggplot2` 4.x `stat_summary()` usage and
  zero-expression binning in `plot_expression_similarity()`.
- **Edge-case & parallel hardening:** preserved 2D matrix dimensions with
  `drop = FALSE` when one feature survives `remove_noise_from_matrix()`, added
  `n.cores` capping, 2-sample validation, and `mclapply` worker error
  propagation in `calculate_expression_similarity_counts()`, and made density
  extrema selection tie-safe in `calculate_first_minimum_density()`.
- **Tests:** added unit tests for `.quantile_normalise()`, single-row survival
  in `remove_noise_from_matrix()`, `philentropy` method alignment, and
  `plot_expression_similarity()` rendering.

## Previous Releases
- See [NEWS.md](NEWS.md) and Git tag `v1.0.0` / `master` (`1.1.0`) for earlier
  releases.
