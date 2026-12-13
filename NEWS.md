# noisyr 2.0.0.9000

## Wave 9 — Exact Degree-Group Regulator Null, Provably Irreducible Watched Curveball, Universal Parity-Split Saddlepoint, Two-Phase BAM Transactions & Verified Benchmarks

* **Two-Phase Atomic BAM Transaction Safety (`R/remove_noise_from_bams.R`):**
  - Split `remove_noise_from_bams()` into a strict two-phase all-BAM transaction:
    Phase 1 validates inputs (accepting both `<input>.bam.bai` and
    `<input_stem>.bai` when `make.index = FALSE`), rejects cross-slot
    primary/alternative index collisions (e.g. `c("test.bam", "test.bam.bam")`),
    and stages every filtered BAM and index into deterministic temporary files
    (cleaned unconditionally on exit, including under parallel worker failure)
    without touching any existing output; Phase 2 backs up and publishes all
    slots with explicit per-slot ownership tracking (`pub.bam`, `pub.bai`,
    `bak.bam`, `bak.bai`, `bak.alt`) and per-file isolated restoration so one
    rollback error cannot abort restoration of the remaining files.
  - Added `path_occupied()` (`file.exists() || nzchar(Sys.readlink())`) so
    dangling destination symlinks are blocked under `overwrite = FALSE` and never
    silently overwritten (single-writer filesystem semantics).
* **Exact Per-Replicate Integer Degree-Conditioned Finite Group Regulator Null & Compact Peer Storage (`src/sliding_cor.c`, `R/noisyr_adjacency_ext.R`):**
  - Replaced coarse heuristic degree strata with the exact per-replicate
    integer degree-conditioned finite relabelling group
    $\mathcal{G}_{\mathrm{deg}} = \prod_{r=1}^R \prod_d S_{C_r(d)}$ where each
    regulator permutes strictly within its exact integer active-degree class
    `nz.r` in each replicate (with zero saturated-degree pooling), keeping exact
    enumeration (`m_exact <= min(b_lim, 10000)`), exact Besag-Clifford
    sequential stopping (`h_stop = 10`), and honest
    `perm_method = "insufficient_null_support"` abstention whenever conditional
    degree-class support is too small for formal testing.
  - Eliminated heterogeneous-degree and continuous-degree null inflation across
    all gap boundaries (`25 vs 15` on `40`-target pool: `322/500 -> 0/500`;
    `100 vs 62`: `100/100 -> 0/100`; `250 vs 155`: `100/100 -> 0/100`;
    continuous degrees `10..35`: `0/100`) while keeping nominal complete-null
    FWER (`6 x 10, seed 18`: `299/10,000 [2.99%]`; `6 x 30, seed 1`:
    `145/10,000 [1.45%]`) and full power on degree-matched and dense GRNs.
  - Replaced quadratic per-regulator peer-ID expansion with compact $O(R \cdot N)$
    per-replicate class tables (`cls_members`, `cls_start`, `cls_len`): largest
    allocation on `10,000` equal-degree sparse regulators drops from `~400 MB`
    to `8.39 MB` (linear scaling `2.10 -> 4.19 -> 8.39 MB`), and
    `20,000 x 20,000 x 5` sparse adaptive QC resolves `3/3` TP, `0/19,997` FP
    (`q = 0.01667`) in `~18-24s` (`~443 MiB` RSS).
* **Exact Common-Support Cosine/Spearman & IEEE-754 Replicate Canonicalization (`src/sliding_cor.c`, `R/noisyr_adjacency_ext.R`):**
  - Aligned sparse 1-coordinate nonzero cosine parity with the dense path
    (`1 - diag(3)`: `0/3`, `p = 1`) and added direct common-support
    recomputation for numerically marginal dense cells (`1 - Va^2 < 1e-4`),
    eliminating `1e4, 1, 1` cancellation divergence (`0/3`, `p = 1` across both
    dense and sparse storage).
  - Added exact C99 tie-aware common-support Spearman (`noisyr_spearman_common_c`)
    ranking strictly on the eligible common support (`matrix(1:20, 20, 20,
    byrow = TRUE)`: `0/20`, `p = 1`), and guarded degenerate `< 2`-coordinate
    common-support Pearson/Spearman nulls (`nc < 4` with overlapping self-targets)
    via honest `insufficient_null_support` abstention (`3 x 3` 4,000-trial
    Gaussian null: `694/4,000 -> 0/4,000`).
  - Added an exact unrounded IEEE-754 tie-breaking comparator behind the initial
    replicate fingerprint sort (`1 + sample(1:20)*1e-13` replicate reversal
    produces identical `p_value`s and discoveries).
* **Watched Auxiliary-State Curveball Chain & Explicit MCMC Mixing Gate (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Augmented `P_strict` with a watched auxiliary-state Markov chain on the
    product space $\tilde{\Omega} = \prod_c F_c$ targeting
    $\pi_\beta(G) \propto \exp(-\beta V(G))$ (dual `ht_ck` + `ht_occ` tables,
    $O(1)$ `ov_slots[]` / `ov_cls_cnt[]`, exact 50/50 single-overlap /
    double-overlap Hastings ratios, subcritical temperature scaling, precomputed
    class lists, rectangular `H_core` weighting, and `n_aux_excursions` /
    `n_aux_accepted` diagnostics), recording draws strictly at $V = 0$
    (asymptotic stationary distribution $\mathrm{Unif}(\Omega_0)$):
    - Previously disconnected `4 x 4 exclude.self = TRUE` signed counterexample
      (`B = 19,999`, `2.92s`) visits all 3 realizations `{2: 0.4453, 5: 0.2201,
      7: 0.3346}` matching exact `{4/9, 2/9, 3/9}` (`chi2_p = 0.7669`,
      `min_ess = 19,681.4`).
    - Previously disconnected 4-vertex undirected loopy signed counterexample
      (`M4_lp`, 5 realizations / 3 distinct overlap values) visits all 5
      realizations (`min_ess = 9,999/9,999`, `chain_frozen = FALSE`).
    - All 12 `(direction, sign, delta)` cross-grid coherence checks show `0`
      inversions, and `150 x 1,512` 100%-dense (`226,650`-edge) matrices run
      without hanging (`~40s` at `B = 20`).
  - Added an explicit finite-chain MCMC mixing gate in `.read_topset_k()`:
    whenever a significant `degree_preserving` call (`global.p <= alpha`) has
    `chain_frozen = TRUE` or `min_ess < min(10, 0.25 * n.perm)`, noisyR emits a
    warning and abstains cleanly (`status = "unreliable_null_mixing"`,
    `global.p.value = NA`, `n.edges = 0L`) rather than reporting unreliable
    finite-draw significance (e.g. frozen fixed-row chains or full-domain
    low-ESS chains).
* **Widened Exact Stratified DP (`<= 2048`), Universal Parity-Split $h = 2$ Butler CC1 Saddlepoint & Exact CGF Acceleration (`src/sliding_cor.c`):**
  - Widened the exact log-space DP convolution window (`S_need <= 2048` and
    complementary `S_miss <= 2048`), making low-variance interior sums such as
    `h = 520, q = 1075, n = 250` (`S_need = 1048`) machine-exact (`p_global =
    0.050259 > 0.05`, `0` false selections).
  - Replaced the fixed `S_cap_odd <= 128` mixed-lattice cutoff with a universal
    asymptotic Parity-Split $h = 2$ Butler CC1 saddlepoint (`cum_p_method =
    "saddlepoint"`) tracking division-free $(R, R', R'')$ and cancellation-free
    $(\mathrm{sgn}, q)$ parity moments (`q = 128, 129, 250, 500, 2000`
    mixed-lattice fixtures all within `4.21e-7 - 5.40e-7` absolute error).
  - Added an exact `N <= 4096` log-factorial table, closed-form quadratic tilted
    mode `h_star`, multiplicative zero-transcendental inner loops, $O(1)$ `lp_u`
    recurrences, closed-form `t = 0` moments, and exact parity-saturation
    short-circuiting (`150 x 1,512` full 55-point `signed within_target`:
    `34.7s - 37.1s`, ~6x faster).
* **Universe Consistency, Per-Edge Multi-Omic Provenance, Centralized `log.global.p.value` & P1 Hardening (`R/`, `inst/shiny/noisyR_app/app.R`):**
  - `prepare_adjacency_edges()` now errors explicitly when an explicit
    `exclude.self` or `symmetric` argument conflicts with a supplied
    `grn_universe` object.
  - `noisyr_adjacency_multiomic()` now preserves exact per-edge provenance
    (`n_explicit_reps`, `n_inherited_reps`, `score_provenance`) through edge
    deduplication and selection on `tf_region` and `region_gene` layers.
  - Added centralized exact `log.global.p.value` across all non-NA shell and
    cumulative tested cells in `calculate_edge_topset()` and propagated it
    through `adjacency_edges_from_curves()`, `fit_noisyr_adjacency()`,
    `select_edges()`, `noisyr_adjacency()`, `noisyr_adjacency_streaming()`, and
    `analysis/grn_noise/run_biological_benchmark_v2.R`.
  - Invalidated cached `grn_fit(NULL)` in `inst/shiny/noisyR_app/app.R` on
    failed adaptive refits; rejected fractional `min.cells` and trimmed
    whitespace-only donor/condition/cell-type/batch IDs in
    `pseudobulk_hierarchy()`; replaced global-mean coordinate shifting in
    `split_spatial_blocks()` with chunked direct coordinate differences
    (`c(0, 1e9, 1e9+1, 1e9+2) -> 1.0`).
* **Regenerated Real-Data Biological Benchmarks (`analysis/grn_noise/run_biological_benchmark_v2.R`, `1,074s` total — 2.1x faster than Wave 8):**
  - All 26 underflowing `log_global_p` selector rows match exact combined
    shell+cumulative log-probabilities to `0.00e+00`.
  - **Papalexi et al. (2021) THP-1 Perturb-seq** (`2,375` controls across 3
    transduction replicates vs `18,277` disjoint perturbed cells; `2,609`
    perturbation-associated responses [`6.91%`] + `1,833` CollecTRI edges
    [`0.81%`]): under the configured `top.m = 5,000` domain, `Signed_Ridge`
    `degree_preserving` (`K = 64`, `min_ess = 74.5`, `1.51s`, `17.39x`
    CollecTRI [`9/64`, `9/9` signs], `14.48x` KO [`1/1`]; note: full-domain
    mixing collapses to `min_ess = 1.33` and now abstains via the mixing gate)
    and `exchangeable` (`K = 124`, `1.15s`, `16.95x` CollecTRI [`17/124`,
    `14/15` signs]); `Signed_CLR` `within_target` (`K = 778`, `2.46s`, `6.18x`
    KO [`35/82 = 42.7%`]), `degree_preserving` (`K = 442`, `1.23s`, `8.67x`
    CollecTRI [`31/442`, `25/26` signs]); unsigned `GENIE3_RF` `within_target`
    (`K = 1,065`, `2.70s`, `5.87x` KO [`58/143 = 40.6%`], `9.41x` CollecTRI
    [`81/1,065`]) and `degree_preserving` (`K = 79`, `1.24s`, `11.26x` KO
    [`7/9 = 77.8%`], `20.35x` CollecTRI [`13/79`]) vs `fixed_top_1pct` (`4.77x`
    KO, `7.15x` CollecTRI). Across all 37 nonempty selector configs with
    matched-`K` baselines, full-score top-`K` achieves identical hit counts —
    confirming that noisyR v2 provides automatic cutoff calibration rather than
    equal-budget edge re-ranking.
  - **10x Human PBMC 3k** (`2,700` cells x `32,738` genes, `n_donors = 1`,
    `single_donor_only`, `0/4` biologically replicated strata): counts workflow
    (`6.8s`) retains `6,728/16,634` nonzero genes (`59.55%` removed, `12/12`
    canonical markers, H5AD round-trip `TRUE`); technical-replicate GRN
    stability reaches `18.39x` CollecTRI (`14/136`, `10/12` signs) on
    `Signed_Ridge`, `15.53x` (`24/276`, `19/21` signs) on `Signed_CLR`
    `within_target`, `13.61x` (`8/105`, `1.80s`) on `Signed_CLR`
    `degree_preserving`, and `11.80x` (`30/454`, `1.89s`) on unsigned `GENIE3_RF`
    `degree_preserving` (vs `1.76x` `exchangeable`, `7.62x` `fixed_top_1pct`).
  - **Regulator QC under exact integer $\mathcal{G}_{\mathrm{deg}}$:** retains
    full power on dense GRNs (Papalexi `GENIE3_RF`: `114/150` `q <= 0.05`,
    `49/150` `reproducible` led by `IRF1`, `NFKBIA`, `UBE2L6`, `SPI1`, `IFNGR2`;
    Papalexi `Signed_Ridge`: `121/150` `q <= 0.05`, `18/150` `reproducible`;
    PBMC 3k `Signed_Ridge` [now explicitly tagged with `grn_method`]: `42/150`
    `q <= 0.05`, `6/150` `reproducible`: `SPI1`, `CEBPD`, `NPM1`, `CEBPB`,
    `HOPX`, `IRF8`) while honestly abstaining on sparse continuous-degree
    `Signed_CLR` (`139/150` `insufficient_null_support`, `0/150` `reproducible`)
    where exact integer degree classes lack permutation support.
* **Quality Gates:** **`832/832`** `testthat` expectations passing under UBSan
  (`-O1 -g -Wall -Wextra -Wpedantic -fsanitize=undefined -fno-sanitize-recover=all`,
  `0` non-`DL_FUNC` compiler warnings, `0` fail, `0` warn, `0` skip, `0` UBSan
  aborts); full `R CMD check --as-cran --no-manual` with vignette rebuild:
  `0 ERRORs, 0 WARNINGs, 2 NOTEs` (`2.0.0.9000` dev version & `-march=nocona`).

## Wave 8 — Statistical Calibration Closure, Complete Curveball Ergodicity, Mixed-Lattice Exactness, Transaction Safety & Verified Biological Benchmarks
*(Errata corrected in Wave 9: the Wave 8 complete-null comparison `666/10,000 -> 145/10,000` mixed two different fixtures — exact same-fixture comparisons are `6 x 10, seed 18`: `666/10,000 -> 299/10,000 (2.99%)` and `6 x 30, seed 1`: `209/10,000 -> 145/10,000 (1.45%)`; Wave 8's coarse degree strata, `P_strict`-only Curveball moves, `S_cap_odd <= 128` mixed-lattice cutoff, BAM pre-staging rollback, and cumulative-only benchmark `log_global_p` reconstruction were superseded and resolved in Wave 9.)*

* **Group-Invariant Regulator-Identity Permutation Null & Exact Representation/Order/Name Parity (`src/sliding_cor.c`, `R/noisyr_adjacency_ext.R`):**
  - Replaced distinct-$R$-tuple sampling with the exact finite relabelling group
    $S_P^R$ (all $m^R$ ordered $R$-tuples with replacement; Hemerik & Goeman 2018),
    exact group enumeration (`p = exc / m^R`, identity included) when
    $m^R \le \min(B_{\max}, 10000)$, and exact Besag-Clifford (1991) sequential
    stopping (`h_stop = 10`) on i.i.d. group draws: reduces `nr = 6` complete
    Gaussian null 10,000-trial FWER from `666/10,000 (6.66%)` to **`299/10,000
    (2.99%)`** on `6 x 10 (seed 18)` and from `209/10,000 (2.09%)` to
    **`145/10,000 (1.45%)`** on `6 x 30 (seed 1)` (both `<= 5%`).
  - Replaced name-sorted sliding windows with name-invariant, gap-aware
    (`log1p` gap `> 0.5`), span-bounded (`log1p` span `> 0.7`), tie-preserving
    disjoint degree strata (`attr("n_degree_strata")`), testing regulator-specific
    target-profile reproducibility conditional on regulator degree: eliminates
    heterogeneous-degree null inflation from **`500/500 (100%)` to `0/500 (0.00%)`**
    and removes name-reversal divergence (`R001..R500` vs `R500..R001`: `0` vs `0`,
    bit-identical `p_value`s; previously `203` vs `0`).
  - Added exact $O(1)$ common-support self-coordinate exclusion in
    `sparse_pair_sim_uv()` and vectorized dense `adjust_common_support_C()`
    (`1 - diag(30)` cosine: **`0/30`** discoveries vs `30/30` previously), exact
    6-hash + zero-collision lexicographic replicate ordering (`diag(10)` and
    `3,000 x 15` dense == sparse exact `max|p diff| = 0.000e+00`), per-regulator
    `perm_method` provenance (`"exact_enumeration"`, `"fixed_mc"`,
    `"adaptive_stopped"`, `"adaptive_max_budget"`, `"insufficient_null_support"`),
    and honest `adaptive_perm_applied` / `adaptive_perm_reason` reporting;
    `20,000 x 20,000 x 5` sparse adaptive QC resolves `3/3` TP, `0/19,997` FP
    (`q = 0.01667`) in `22.0s`.
* **Complete Fixed-Degree Curveball Move Set & Widened Tier Capacity (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Widened internal tier-class storage from `uint8_t` (`250`) to `uint16_t`
    (`4096` classes) and replaced fixed `cyc_e[24]` with dynamic `n_cls + 2`
    scratch buffers (eliminating both the `250`-class ceiling and the `24`-cycle
    ceiling; `25`-cycle `ESS = 499/499` and `252+`-class grids succeed cleanly).
  - Added exact reversible directed column-pair `H_core` (`MH = 1`), directed
    single/dual-class 3-edge column rotation (`MH = 1`), undirected vertex-pair
    `H_core` (`MH = 1`), undirected cross-class loopy 2-edge swap & cross-class
    Nishimura 3-loop <-> triangle moves (exact MH), and undirected single/cross-class
    alternating 6-cycle flips (`MH = 1`), plus named `n_accepted_by_move`,
    `n_attempted_moves`, `n_populated_cells`, and `n_tier_classes` diagnostics.
  - Exhaustive small-state connectivity verified at **`0` disconnected groups**
    across all `3,874` directed 3x3 signed, `84` undirected 3-vertex loopy signed,
    and `12,573` undirected 5-vertex simple signed multi-state margin classes
    (down from `175`, `28`, and `1,035`); directed signed 3x3 `D` visits all 12
    realizations with exact `{0: 0.2585, 2: 0.4920, 3: 0.1667, 6: 0.0829}` vs
    exact `{0.2500, 0.5000, 0.1667, 0.0833}` (`B = 19,999`, `chi2_p = 0.0397`);
    directed `A` (`{0, 4}`), loopy `U` (`{0, 4}`), and simple 5-vertex `F`
    (`{1, 5}`) all mix cleanly at exact 50/50 (`ESS = 9,999/9,999`).
* **Mixed-Lattice Signed Stratified Saddlepoint & Large-Universe Unsigned Exact Tails (`src/sliding_cor.c`):**
  - Added exact odd-stratum DP convolution against parity-aligned pure `h = 2`
    Butler CC1 saddlepoint for mixed-lattice signed stratified sums
    (`S_cap_odd <= 128`): errors across `1,472`, `1,940`, and `2,420`-stratum
    mixed-lattice fixtures drop to **`2.5e-7 - 5.0e-7`** (eliminating false
    `0.05` crossings).
  - Extended cancellation-resistant `dhyper_log_safe()` / `phyper_upper_log_safe()`
    via exact `(M, n_draw)` symmetry up to `small_draw <= 65536`: `k = 4,096`
    and `k = 4,097` at `N = 5e15` both achieve **`0.00e+00`** log-p error.
* **BAM Transactions, Deterministic Shiny Domain Sync, Typed Multi-Omic & Ecosystem Polish (`R/`, `inst/shiny/noisyR_app/app.R`):**
  - Hardened `remove_noise_from_bams()` to validate `dir.exists()` and
    `!overwrite` across both `<dst>.bam.bai` and `<dst_stem>.bai` sidecar
    conventions before touching disk and installed unconditional `on.exit()`
    rollback BEFORE the first backup rename.
  - Synchronized Shiny visible `grn_top_m` control (`updateNumericInput`),
    `truncation_status` / `auto_widened` status banners, and refit error handling
    so visible settings, cached state, exported script, and fresh execution
    agree identically.
  - Added optional `exclude.self` override to `prepare_adjacency_edges()`,
    `fit_noisyr_adjacency()`, and `noisyr_adjacency()`; enforced `exclude.self = FALSE`
    and `entity_types` metadata on heterogeneous bipartite multi-omic layers
    (`tf_region`, `region_gene`, `tf_region_gene`) in `noisyr_adjacency_multiomic()`,
    strict numeric/factor label parsing, and edge-level `score_provenance_counts`.
  - Upgraded `pseudobulk_hierarchy()` with explicit cell-exclusion accounting
    (`n_cells_input`, `n_cells_dropped_metadata`, `n_cells_dropped_min_cells`,
    `n_cells_retained`, `n_strata_replicated`, `n_strata_total`) and 5-state
    `replication_level` (`"unreplicated_strata"` / `"partial_biological_replication"`),
    clarified cell-count heuristic weights and physical AnnData `X` mapping in docs,
    rejected fractional `n.rep` in `split_hierarchical_folds()` /
    `split_spatial_blocks()`, rejected blank slide IDs, and origin-shifted
    `split_spatial_blocks()` cross-fold distance calculation (`offset = 1e9 -> 1.0`).
* **Corrected Real-Data Biological Benchmarks (`analysis/grn_noise/run_biological_benchmark_v2.R`):**
  - Fixed PBMC 3k donor provenance (`donor.id = tech_meta$donor, batch = tech_rep_id`
    -> `n_donors = 1`, `replication_level = "single_donor_only"`, `0/4` biologically
    replicated strata), exact per-target self-predictor exclusion in Ridge, `NA`
    directional sign metrics for unsigned `GENIE3_RF`, exact conditional
    tie-averaged AP (`exact_aupr()`), order-invariant CollecTRI sign-conflict
    aggregation, full-transcriptome library normalization (with target-subset
    normalization sensitivity: `2,609` vs `3,638` pairs, `2,586` shared, Jaccard
    `0.706`), exact Clopper-Pearson binomial 95% CIs, `log_global_p`, and
    matched-`K` baselines for every distinct selector `K` (transparently
    separating calibrated cutoff estimation from ranking).
  - **Papalexi et al. (2021) THP-1 CRISPR Perturb-seq** (`2,375` control cells
    across 3 transduction replicates vs `18,277` disjoint perturbed cells;
    `2,609` perturbation-associated expression responses [`6.91%` base rate] +
    `1,833` CollecTRI edges [`0.81%` base rate]): `Signed_Ridge`
    `degree_preserving` (`K = 62`, `2.22s`) reaches **`17.95x` CollecTRI**
    (`9/62`, `9/9` signs) and `14.48x` KO (`1/1`); `Signed_Ridge` `exchangeable`
    (`K = 124`, `1.13s`) reaches **`16.95x` CollecTRI** (`17/124`, `14/15` signs);
    `Signed_CLR` `within_target` (`K = 778`) reaches `6.18x` KO (`35/82 = 42.7%`)
    and `degree_preserving` (`K = 443`, `1.94s`) reaches `8.65x` CollecTRI
    (`31/443`, `25/26` signs); unsigned `GENIE3_RF` moves from hub-inflated
    `exchangeable` (`K = 36,452`, `2.33x` KO / `2.34x` CollecTRI) to
    `within_target` (`K = 1,065`, **`5.87x` KO [`58/143 = 40.6%`], `9.41x`
    CollecTRI [`81` hits]**) and `degree_preserving` (`K = 97`, `1.64s`,
    **`11.38x` KO [`11/14 = 78.6%`], `17.85x` CollecTRI [`14/97`]**) vs
    `fixed_top_1pct` (`4.77x` KO, `7.15x` CollecTRI).
  - **10x Human PBMC 3k** (`2,700` cells x `32,738` genes, single-donor technical
    replicates): counts workflow (`6.8s`) retains `6,728/16,634` nonzero genes
    (`59.55%` removed, `12/12` canonical markers, H5AD round-trip `TRUE`);
    separate cell-level GRN technical-stability workflow reaches **`18.39x`
    CollecTRI** (`14/136`, `10/12` signs) on self-excluded `Signed_Ridge`,
    **`15.53x` CollecTRI** (`24/276`, `19/21` signs) on `Signed_CLR`
    `within_target`, and **`11.75x` CollecTRI** (`29/441`, `2.37s`) on unsigned
    `GENIE3_RF` `degree_preserving` (vs `1.76x` `exchangeable`, `7.62x`
    `fixed_top_1pct`); regulator QC flags `40/150` TFs at `q <= 0.05` (`q = 0.0065`)
    and `6/150` (`SPI1`, `CEBPD`, `NPM1`, `CEBPB`, `HOPX`, `IRF8`) also exceeding
    `mean_similarity >= 0.30` (`JUNB` `0.253` and `KLF4` `0.252` pass `q` but stay
    below the `0.30` similarity cutoff).
* **Quality Gates:** **`775/775`** `testthat` expectations passing under UBSan
  (`-O1 -g -Wall -Wextra -Wpedantic -fsanitize=undefined -fno-sanitize-recover=all`,
  `0` non-`DL_FUNC` compiler warnings, `0` fail, `0` warn, `0` skip, `0` UBSan
  aborts); full `R CMD check --as-cran --no-manual` with vignette rebuild:
  `0 ERRORs, 0 WARNINGs, 2 NOTEs` (`2.0.0.9000` dev version & `-march=nocona`).

## Wave 7 — Release Candidate Closure, Nested Multi-Shell Curveball, Regulator-Identity Null, 2027 Ecosystem & Real Biological Validation
*(Errata corrected in Wave 8: Wave 7 loopy `diag(3)` exact stationary split is `1/2 : 1/2` across its 2 realizations [not `2/3 : 1/3`]; signed `3x3` has 12 realizations `{0: 1/4, 2: 1/2, 3: 1/6, 6: 1/12}` rather than 6; and the included Papalexi perturbed cohort across `rep1-tx`/`rep3-tx`/`rep4-tx` is `18,277` cells [excluding 66 `rep2-tx` cells], not `18,343`.)*

* **Nested Multi-Shell Coupled Curveball MCMC (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Replaced independent per-cutoff Curveball runs with a single nested
    multi-shell coupled MCMC chain (`noisyr_curveball_null_c`) partitioning
    active edges over refined cutoffs `sort(unique(grid_k U T))` x sign classes
    and evolving all `R` replicates in lockstep: eliminates cross-grid
    monotonicity inversions (`0/9,999` vs `8,190/9,999` previously) while
    preserving exact reciprocal coherence (`0` incompatibilities, `cor = 1.0`).
  - Added Nishimura (2018) undirected 3-loop <-> triangle moves (loopy
    `diag(3)` visits exact `2/3 : 1/3` stationary frequencies, `ESS = 9,999`),
    unified auto-partner cross-class 4-cycle swaps, and an exact reversible
    directed 1-core (`H_core`) any-length (`L <= 24`) multi-color row-pair
    cycle trade (`MH = 1.0` identically; `signed 3x3` visits exact
    `1/3 : 1/2 : 1/6` with `ESS = 9,830/9,999`), paired with state-invariant
    density-aware move budgets (`density >= 0.25` packed multi-shell vs
    `density < 0.25` sparse GRNs, running real `150 x 1,500` networks in
    `1.56s-2.77s`). Across adversarial Rasch, hot-target, signed, and
    threshold networks: nominal `1.7%-8.3%` null global FWER (`0/180` false
    selections, `ESS = 40-72`), exact `p = 1.0 / frozen = TRUE` on threshold
    graphs, and `20/20` (`100%`) planted-signal detection & selection.
* **Exact Large-Universe Tails, `int64_t` Totals & Lattice-`h` Saddlepoint (`src/sliding_cor.c`):**
  - Rewrote `dhyper_log_safe()` / `phyper_upper_log_safe()` for cancellation-free
    exact evaluation at `N = 5e15` (`1.14e-13` error vs `0.588` previously),
    widened all aggregate hit/support counters across exact, stratified, and
    saddlepoint kernels to `int64_t` (zero 32-bit overflow at `N = 2.2e9`),
    and added exact spacing-2 signed lattice detection (`signed_is_even_lattice`)
    with Butler (2007) lattice-`h` Lugannani-Rice CC1 factor plus honest
    `normal_fallback` method provenance near `|t * h| < 1e-4` (`1,202`-stratum
    `k = 630`: `0.05006055` vs exact `0.05005992`, ratio `1.000013`).
* **Degree-Matched Regulator-Identity Permutation Null & Exact Sparse Centering (`src/sliding_cor.c`, `R/noisyr_adjacency_ext.R`):**
  - Replaced target-shuffling with degree-matched distinct-`R`-tuple
    regulator-identity permutation (`noisyr_sparse_regperm_c` and
    `noisyr_dense_regperm_c`) featuring exact lexicographic enumeration when
    `m_exact <= min(b_lim, 10000)` (eliminating small-panel replacement bias),
    exact two-stage Besag-Clifford (1991) sequential refinement (`adaptive.perm`),
    and wide degree-matched peer pools for centered Pearson/Spearman:
    eliminates `0/2,000` FP on signed-hub nulls (`nr = 100` & `nr = 3`),
    `0/30` FP across all 8 polarity & 17 hub/block/skew/jitter regimes,
    preserves `3/3` (`100%`) and `10/10` (`100%`) co-regulated module power,
    and resolves `20,000 x 20,000 x 5` sparse networks (`3/3` TP, `0/19,997` FP,
    `q = 0.0167`) in `20.3s` at `476 MB` RAM.
  - Direct-centers all nonzero-median sparse columns (`target.base == 0`),
    eliminating `1 + 1e-10 * rnorm()` and `1e12` offset cancellation
    (`19/19` dense == sparse parity, `max|dense - sparse| = 1.67e-16`), and
    canonically sorts replicates by permutation-invariant fingerprint
    (`max order diff = 0.000e+00`).
* **Boundary, BAM/GTF, AnnData, Shiny & Representation Integrity (`R/`, `inst/shiny/`):**
  - Fixed `G10` floor sign-conflict deduplication, `G15` `max.top.m >= top.m`
    with 3-state `truncation_status` (`"complete"`, `"heuristic_early_stop"`,
    `"budget_truncated_unresolved"`), `exclude.self` forwarding into
    `read_grn_edges()` / streaming, pre-truncation active-universe checks,
    elementwise BAM/expression sample-name alignment + ancestor-descendant
    path-nesting checks + stale `<stem>.bai` cleanup under `overwrite = TRUE`,
    UTF-8 Unicode whitespace/control stripping in `cast_gtf_to_genes()` (NBSP
    `%C2%A0` & VT `%0B`), `export_noisyr_anndata(..., allow.noncounts = FALSE)`
    default raw-count guard, and Shiny auto-refit when lowering threshold hits
    a truncated `top.m` domain boundary.
* **2027 Single-Cell, Spatial & Multi-Omic Ecosystem (`R/noisyr_containers.R`, `R/noisyr_adjacency.R`, `R/noisyr_adjacency_ext.R`, `R/s3_methods.R`):**
  - Exported `pseudobulk_hierarchy()` (with `print.noisyr_pseudobulk_hierarchy()`)
    preserving donor/condition/cell-type/batch hierarchy, `n_cells`,
    `library_size`, `precision_weight`, and `variance_factor = 1 / n_cells`.
  - Exported `split_hierarchical_folds()` (`split.level = "donor"` vs explicit
    `"technical"` provenance) and upgraded `split_spatial_blocks()` with
    `leave.one.slide.out = TRUE` and spatial boundary diagnostics
    (`min_cross_fold_dist`, `n_excluded`, `excluded_fraction`).
  - Upgraded `noisyr_adjacency_multiomic()` to preserve direct `tf_gene` rows
    losslessly alongside `tf_region_gene` rows using bijective
    `.encode_edge_keys()` with explicit modality provenance and
    `modality_availability` summary.
* **Real-Data Biological Validation (`analysis/grn_noise/run_biological_benchmark_v2.R`):**
  - Held-out human CRISPR Perturb-seq (Papalexi et al. 2021 THP-1 ECCITE-seq;
    3 genuine biological control replicates vs 18,343 strictly disjoint KO
    cells + CollecTRI human regulons): on `GENIE3-RF` (`9.6%` causal KO base
    rate), `exchangeable` (`K = 30,369`, `18.9%` KO) is hub-inflated while
    `within_target` (`K = 915`, `43.9%`, `4.56x` KO, `9.33x` CollecTRI) and
    `degree_preserving` (`K = 252`, `69.2%`, `7.19x` KO, `12.76x` CollecTRI in
    `1.56s`) strongly outperform fixed quantile baselines (`fixed_top_1pct`:
    `35.8%` KO, `6.87x` CollecTRI); `Signed_CLR` reaches `49.1%` KO (`5.10x`)
    and `8.09x` CollecTRI (`96.2%` sign concordance); `Signed_Ridge` reaches
    `14.34x` CollecTRI (`100%` sign concordance).
  - 10x Human PBMC 3k (`2,700` cells x `32,738` genes, explicit
    `split.level = "technical"`): `pseudobulk_hierarchy` -> `noisyr_counts` ->
    `as_noisyr_sce` -> `export_noisyr_anndata` removes `59.6%` of low-expression
    background while retaining `12/12` (`100%`) canonical immune markers with
    verified H5AD round-trip (`6.4s`); GRN denoising reaches `16.72x` CollecTRI
    enrichment (`90.0%` sign concordance) on `Signed_CLR` (`within_target`) and
    lifts `GENIE3-RF` from `1.75x` (`exchangeable`) / `2.02x` (`within_target`)
    to `11.88x` (`degree_preserving`, `K = 436`, `2.26s`); unsupervised
    regulator QC ranks master myeloid/immune TFs (`SPI1`, `CEBPD`, `CEBPB`,
    `IRF8`, `KLF4`) at `q = 0.0058`.
* **Quality Gates:** `707/707` `testthat` expectations passing under UBSan
  (`-O1 -g -Wall -Wextra -Wpedantic -fsanitize=undefined -fno-sanitize-recover=all`,
  zero non-`DL_FUNC` compiler warnings, `0` fail, `0` warn, `0` skip); full
  `R CMD check --as-cran --no-manual` with vignette rebuild: `0 ERRORs, 0 WARNINGs`.

## Wave 6 — Public Beta / RC Hardening (Ergodic Coupled Curveball, Saddlepoint Tails, Amplitude-Stratified Regulator QC & H5AD Round-Trip)

* **Ergodic, Coherent Coupled Fixed-Degree Curveball MCMC (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Added Berger & Müller-Hannemann (2010) directed 3-cycle reorientations
    (single- and cross-class, exact `MH = 1`), directed and undirected
    cross-class alternating 4-cycle flips (unlocking signed `2x2` checkerboards
    and signed undirected `K4`), exact Fosdick et al. (2018) loopy undirected
    2-edge-swaps, `int64_t` overflow-safe `burn_in`/`thin`, and lockstep
    coupled `R`-replicate draws (`0.0000` reciprocal incompatibilities,
    `cor = 1.0000`, `min_ess >= 3,916` across all five adversarial graph
    families; coupled Rasch null `0.05` global FWER, `0/40` false selections).
  - Exposed `min_ess`, `median_ess`, `max_lag1_acf`, `chain_frozen`,
    `calibration_method = "curveball_maxz"`, and accurate executed
    `mc_n_perm`/`mc_min_p`; explicitly rejected `null.model = "expected_degree"`
    with `calibration %in% c("joint", "permutation")`.
* **Exact Complementary DP, Saddlepoint Large-Deviation Tails & Method Provenance (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Added exact complementary DP (`S_miss = S_cap - S_need <= dp_lim`;
    `0.000e+00` error at unsigned `k = 1025`, `4.55e-13` at signed `k = 257`)
    and Lugannani-Rice CC1 CGF saddlepoint approximation (`4.80e-06` error
    across the `S = 1024 -> 1026` boundary, with conservative Chernoff
    fallback) plus per-cell `shell_p_method` / `cum_p_method` provenance
    matrices in `calculate_edge_topset()`.
* **Amplitude- & Occupancy-Stratified Regulator QC + Adaptive Besag-Clifford Refinement (`R/noisyr_adjacency_ext.R`, `src/sliding_cor.c`):**
  - Eliminated weighted target-hub (`4x-100x`), small-ensemble (`nr = 9`), and
    uncentered (`center.targets = FALSE`) null inflation via exact `O(nnz)`
    `MAD == 0 -> col_rms` target standardization + leave-one-regulator-out 1D
    occupancy (`nr >= 3`) and difference/background amplitude stratification:
    `0/30` false discoveries on every null while preserving `3.00/3` (`100%`)
    planted-TF power (`0.000/97` FP).
  - Fixed centered sparse `1e8`/`1e12` offset cancellation (`max|sparse - dense|
    = 2.22e-16`), and added exact C99 Besag-Clifford (1991) sequential
    permutation refinement (`adaptive.perm = TRUE`, `max.perm`,
    `noisyr_sparse_perm_adaptive_c`) plus `min_bh_rank_attainable`,
    `bh_resolution_adequate`, `attr("n_perm_for_single_discovery")`, and
    `attr("n_target_strata")` (`20,000 x 20,000 x 5` sparse resolves `3/3`
    planted TFs, `0/19,997` FP, `min_q = 0.0167` in `23.17s`, `VmHWM = 434.6 MB`).
* **Representation Invariance, Adaptive Widening, LSM Streaming & C99 Annotation:**
  - Replaced `"\r"` composite keys with bijective length-prefixed
    `.encode_edge_keys()`/`.decode_edge_keys()`, fixed exact 53-bit unbiased
    `.sample_distinct_ids()` (`256/256` mod-256 classes at `n = 2^40`,
    `chisq_p = 0.6308`), unified dense/sparse pre-truncation universe and
    `full.adj` endpoint validation, rejected fractional `n.total`, added
    adaptive empty-prefix widening (`max.top.m = NULL`, `truncation_status`),
    upgraded exact streaming deduplication to true power-of-two LSM levelled
    merging (`deduplication_mode`), and replaced the R row loop in
    `.annotate_selected_edges()` with C99 `noisyr_row_median_iqr_c`
    (`1.5M x 2` in `0.069s`).
* **BAM/GTF, AnnData H5AD Round-Trip, PR Curve, Docs & Shiny Hardening:**
  - Hardened `remove_noise_from_bams()` against symlinked `.bai` sidecar
    overwrites, overlapping output BAM/sidecar paths, directory destinations,
    and `Sys.readlink()` `NA` handling; enforced exact full-set sample-name
    alignment in `noisyr_transcript()` and `remove_noise_from_bams()`; dropped
    whitespace-only GTF `gene_id`s before and after `URLdecode()`.
  - Enforced `"counts"` assay priority and explicit `x_mapping = "counts"` /
    `X_name = "counts"` in `export_noisyr_anndata()` (verified via physical
    R `anndataR` <-> Python `anndata` H5AD round-trip on normal and reversed
    assay order; added `anndataR` and `rhdf5` to `DESCRIPTION` `Suggests`).
  - Fixed `pr_curve()` exact tie-averaged AP, Yang et al. (2019) DOI in
    `vignettes/vignette_noisyr_counts.Rmd`, and Shiny injective CSV escaping,
    fit-parameter/empty-upload state invalidation, and explicit seed `42L`.

## Wave 5 — Exact Fixed-Degree & Stratified Nulls, Joint Power, C99 & Integrity Hardening

* **Exact Stratified DP Convolution & Fixed-Degree Curveball MCMC (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Replaced normal/Poisson approximations in `noisyr_topset_stratified_c` with
    deterministic-stratum stripping (`S_det`) plus exact shifted log-space DP
    convolution over stochastic strata (`within_target` / `within_regulator`
    400-trial null global rejections dropped from `14.75%` to `1.50%` / `0.75%`,
    `0/400` false selections).
  - Backed `null.model = "degree_preserving"` with a C99 fixed-degree-sequence
    Curveball (directed bipartite) and Fosdick et al. (2018) 2-edge-swap MCMC
    (undirected simple graphs) kernel (`noisyr_curveball_null_c`) paired with
    pooled Westfall-Young `max-Z` FWER calibration: uniquely determined
    threshold graphs now return exact `p = 1.0, K = 0` (`0` swaps), Rasch and
    hub nulls stay `<= 3.3%` global rejection with `0` false selections, and
    planted signal under 10x hot targets achieves `F1 = 0.951`. Exposed the
    exploratory Sinkhorn-Knopp baseline transparently as
    `null.model = "expected_degree"` (reporting `max_marginal_residual`).
* **Joint Replicate-Confirmed Power & Exact Log-Space Signed Tails:**
  - Added `calibration = c("exact", "joint", "permutation")` with full-universe
    null sampling (exact even when `is.truncated = TRUE`) and default
    `z.min = 0`: `calibration = "joint"` preserves strict null FWER (`0.025` at
    `d = 0`) while lifting weak-signal global detection (`+17.0 pp` at
    `d = 1.5`), selection power (`+13.0 pp` at `d = 2.0`), and recall
    (`+17.0 pp` at `d = 2.5`).
  - Rewrote exact signed hypergeometric tails using exact `U`-conditioned
    factorization with O(1) log-ratio recurrences (at most 2 `phyper` calls per
    `u`, zero absolute pruning): recovers `1.304816e-83` at `N = 1000, k = 40`
    (`abs_err = 2.84e-14`), matches exhaustive small-network permutation
    enumeration to `<= 5.55e-17`, and runs `14.1x` faster on balanced signed
    `N = 10,000` (`1.02s` vs `14.4s`).
  - Enforced the `J(0) = 0` Shell-CUSUM baseline (eliminating isolated late
    rank-band false positives), explicit `tie.policy = c("exclude", "include",
    "break")` with canonical lexicographic ordering, strict `min.sign.agreement`
    and `eligible_n > 0` sign certification, and complete selection-contract
    replay in `select_edges()` / `apply_edge_selection()`.
* **Target-Propensity-Stratified Regulator QC & Canonical Edge Integrity (`src/sliding_cor.c`, `R/noisyr_adjacency_ext.R`):**
  - Added leave-one-regulator-out target-propensity stratification to
    `calculate_regulator_reproducibility()` (both C99 `noisyr_sparse_perm_null_c`
    and dense/Spearman fallback): collapsed sparse target-hub null false
    discoveries from `50/50` (`80.2/100`) and `24/30` down to `0/50` and `0/30`
    while keeping `100%` (`3.00/3`) planted-TF power; hardened explicit sparse
    zero stripping (`Matrix::drop0()`), `1e-14` / `1e12` scale/offset precision,
    symmetrized replicate-order-invariant cross-regulator null, and separate
    `mc_min_p` / `exact_min_p`.
  - Protected reserved canonical fields (`from`/`to`/`weight`) when
    `read_grn_edges(..., keep.extra = TRUE)`, disabled unsafe positional fallback
    for recognized tool schemas, added vectorized tie-checked exact streaming
    deduplication, restored positional `seed` order in streaming wrappers,
    aligned named `groups`/`strata` in `split_cells_for_grn()`, and added
    `group.scope = c("shared_coordinates", "independent_slides")` in
    `split_spatial_blocks()`.
* **BAM/GTF/CIGAR, Counts/Containers & Shiny Hardening:**
  - Hardened `remove_noise_from_bams()` with lexical + symlink canonical path
    resolution before directory creation (blocking `missing/../a.bam` alias
    overwrite), `.bai` sidecar protection when `overwrite = FALSE`, and
    transactional BAM+index backup/rollback; enforced full-record SAMv1 CIGAR
    end-only clipping validation without early-hit bypass; dropped blank GTF
    `gene_id` records cleanly.
  - Hardened C99 sliding Pearson/Euclidean for subnormals (`1e-310`) and
    near-overflow (`1.7e308`), isolated locally constant/non-finite partner
    samples via finite-partner averaging, fixed unattainable Quantile thresholds
    to `Inf` and `Density_based-No_normalisation` per-sample failure isolation,
    forwarded `condition`/`threshold.scope` through pseudobulk, kept raw counts
    distinct from `denoised` in `as_noisyr_sce()`, aligned `anndataR` calls to
    `as_AnnData()`/`write_h5ad()`, fixed canonical DOIs in counts vignette, and
    updated the Shiny app with `expected_degree` + `calibration` controls,
    raw TSV download, and newline CSV-formula sanitization.

## Wave 4 — Statistical Calibration, Data Integrity, Scalability & 2027 Interop

* **Exact GRN Calibration, Degree-Conditioned Nulls & Change-Point Selection:**
  Upgraded `noisyr_topset_overlap_c` with exact cancellation-free discrete
  upper-tail p-values (`phyper`/`dhyper` & exact discrete convolution), exact
  signed multivariate-hypergeometric variance, and compact `uint16_t` scratch
  (50% lower native RAM). Added global Bonferroni FWER control (`alpha = 0.05`),
  strict majority replicate confirmation (`floor(R/2) + 1`), exact Shell-CUSUM
  change-point cutoff estimation (replacing the two-failing-shell bypass),
  optional `selection.rule = "lcb"` and `calibration = "permutation"`,
  uncertainty bounds `k.ci`, and `global.p.value`. Across 22,000 independent
  unsigned and signed null trials (`N = 100..10,000`, `R = 2..4`), empirical
  FWER dropped from `5.7%–25.5%` to `0.0000` (`0/2,000` per cell) for both
  fixed and `"auto"` modes.
* Added **`null.model = c("exchangeable", "within_target", "within_regulator",
  "degree_preserving")`** with a C99 stratified hypergeometric kernel
  (`noisyr_topset_stratified_c`) and exact $O((n_r + n_t)\log(n_r + n_t))$
  capped Sinkhorn-Knopp degree solver (both directed bipartite and symmetric
  undirected): reduces target-hub null false discoveries from `100%` to `0/30`
  while raising planted-signal F1 under hot targets from `0.426` to `0.984` and
  lifting undirected CLR scRNA-seq F1 from `0.118` to `0.258`.
* **Canonical Edge Identity, Streaming Parity & Replayable API:**
  Introduced `grn_universe()`, universal truncation-independent geometric grids
  (`step.min = 5`), single canonical undirected endpoint ordering across dense,
  sparse, streaming, and full-data paths, exact top-$M$ censoring parity,
  cross-chunk duplicate guards, sign-coherent consensus with strict
  `min.sign.agreement = 0.6`, and edge-level diagnostics (`support_n`,
  `eligible_n`, `rank_median`, `rank_iqr`, `rank_shell_excess`). Added
  replayable **`fit_noisyr_adjacency()` -> `select_edges()` ->
  `apply_edge_selection()`**, multi-omic **`noisyr_adjacency_multiomic()`**,
  and buffered **`split_spatial_blocks()`**.
* **Sparse-Native Regulator QC & Experimental Design:**
  Rebuilt `calculate_regulator_reproducibility()` with genuine self-coordinate
  exclusion, `dgCMatrix` canonicalization, robust target `(x - median) / MAD`
  standardisation, sparse-native $O(\text{nnz})$ sufficient statistics + C99
  `noisyr_sparse_perm_null_c` exact conditional target-permutation null
  (Phipson-Smyth finite-sample p-values, never zero; `0/250` sparse binary null
  false discoveries; `20,000 x 20,000 x 5` sparse network in `6.2s` at `311 MB`
  peak RSS vs `16 GB` dense `U.list`), plus explicit `calibration_status` and
  `allow.uncalibrated = FALSE`. Fixed unseeded parallel RNG duplication in
  `infer_grn_replicates()` via independent `L'Ecuyer-CMRG` streams and added
  Stratified GroupKFold when both `groups` and `strata` are passed to
  `split_cells_for_grn()`.
* **True Arrow Parquet Streaming & Schema Precedence:**
  Upgraded `read_grn_edges(..., stream = TRUE)` to project only needed Parquet
  columns via `arrow::Scanner$create(..., projection = ..., batch_size = ...)`
  (`2M` rows streamed in `1.02s` across bounded `100k`-row batches with flat
  memory), prioritised signed columns (`importance_x_rho` > `importance`,
  `coef_mean` > `coef_abs`), and added explicit `cols` override + `keep.extra`.
* **Expression Denoising, Containers & Interop:**
  Fixed exact `pmax(0, 2^x - 1)` Boxplot/density back-transformation, raw-scale
  RPM/Quantile threshold inversion, constant/zero-sample isolation (`NA_real_`
  for failed samples, never `0` keeping all genes), independent density-only
  dispatch, 3 reversed `philentropy` distance classifications (`tanimoto`,
  `ruzicka`, `kulczynski_s`), bounded `distance.transform = "bounded"` default
  (`1 / (1 + d)`), headless-safe `make.plot = interactive()` in
  `optimise_window_length()`, and clean `...` routing in `noisyr_counts()` and
  `noisyr_transcript()`. Added `output = c("adjust", "filter", "diagnostic")`,
  condition-aware `within_condition` filtering + `min.replicates`, Seurat v5
  split-layer handling (`layer.policy`), named `sample.id` alignment, blockwise
  `DelayedArray` pseudobulk aggregation, `as_noisyr_sce()`, and
  `export_noisyr_anndata()`.
* **C99 Numerical & BAM/GTF/Shiny Hardening:**
  Upgraded `noisyr_sliding_pearson_c` with shift-and-scale + Neumaier
  compensated summation (immune to catastrophic cancellation and `1e160`
  overflow), matched exact zero-distance associativity in
  `noisyr_sliding_dist_c`, hardened SAMv1 CIGAR parsing (`cigar_next_op()` with
  checked `int64_t` overflow guards, strict op validation, `include.deletions =
  FALSE` default, and $O(B(\log E + \text{hits}))$ sorted-interval exon sweep),
  added BAM input/output collision guards + atomic staging + MAPQ zero-read
  warning + named sample-threshold alignment + chunked `##FASTA`-safe GTF/GFF3
  decoding, restored historical positional argument order, and fixed Shiny CSV
  sanitization regex, stale-state invalidation, and exported script parity.

## New features & bug fixes (Wave 3)

* Redesigned GRN adjacency denoising with C99 geometric-grid top-set overlap
  (`calculate_edge_topset()`, new default `similarity.measure = "topset"`) with
  exact tie-aware hypergeometric null and analytical Z-score gating: tracks
  true edge counts cleanly across orders of magnitude, handles independent
  per-fold strengths, supports `similarity.threshold = "auto"`, and cleanly
  abstains (`n.edges = 0L`, `status = "no_crossing"` / `"insufficient_evidence"`)
  on null/all-zero networks.
* Added `weight.mode = c("magnitude", "signed", "positive")` with exact
  empirical sign-adjusted null and per-edge `replicate_support`,
  `sign_agreement`, and `local_reproducibility`; added `read_grn_edges()`
  supporting GRNBoost2/pySCENIC, SCENIC+, CellOracle, LINGER, `.gz`, and
  optional Apache Arrow Parquet; single-pass streaming (`two.pass = FALSE`)
  matches full-matrix `"topset"` results identically.
* Added whole-donor / spatial-block `groups` (GroupKFold) to
  `split_cells_for_grn()`, in-fold `preprocess.fn` and deterministic per-fold
  RNG to `infer_grn_replicates()`, and target-median centering + cross-regulator
  empirical null calibration (`p_value`, `q_value`) to
  `calculate_regulator_reproducibility()`.
* Added sparse-native `pseudobulk_aggregate()` and direct `dgCMatrix`,
  `SummarizedExperiment`, `SingleCellExperiment` (`SpatialExperiment`), and
  `SeuratObject` support plus `return.details = TRUE` (`noisyr_counts_result`)
  and `filter.only = TRUE` in `noisyr_counts()` / `remove_noise_from_matrix()`.
* Added SAMv1 CIGAR-aware BAM coverage and overlap counting
  (`noisyr_coverage_from_cigar_c`, `noisyr_cigar_exon_counts_c`,
  `noisyr_cigar_overlaps_sorted_c`), fixed `remove_noise_from_bams()` to scan
  in a single duplicate-free pass writing a 0-record header-only BAM on empty
  retention, and fixed gene-level matching in `filter_genes_transcript()` and
  GFF3 `##FASTA`/apostrophe parsing in `cast_gtf_to_genes()`.
* Fixed `Density_based-RPM_normalisation` column-major recycling, per-sample NA
  isolation in `calculate_noise_threshold()`, genuine zero-comparison averaging,
  C99 constant-window (`min == max`) and `!R_FINITE` guards, dead-worker `NULL`
  checks across parallel calls, and atomic fit invalidation + resource caps +
  spreadsheet-safe CSV export in `run_noisyr_app()`.
* Replaced `exportPattern` in `NAMESPACE` with explicit `roxygen2` exports and
  S3 `print`/`summary`/`plot` methods, added `vignettes/vignette_noisyr_grn.Rmd`,
  and fixed the `DE_edgeR` example in `vignettes/vignette_noisyr_counts.Rmd`.

## New features & performance (Wave 2)

* Upgraded sliding-window Spearman in `src/sliding_cor.c` to an incremental
  `O(w + step log step)` survivor-filter + merge algorithm (~5–6x faster than
  Wave 1 C and ~16–20x faster than vectorised R, exact `< 1e-13` parity) and
  added C99 kernels for 10 hot `philentropy` distance/similarity metrics
  (`euclidean`, `manhattan`, `chebyshev`, `squared_euclidean`, `cosine`,
  `canberra`, `sorensen`, `jaccard`, `hellinger`, `jensen-shannon`).
* Implemented `T16` reduced-region BAM scanning (`GenomicRanges::reduce()` +
  C99 `noisyr_coverage_from_reads_c`) in `.expression_profiles_batch()` so
  overlapping exons are queried once per BAM and sliced from shared coverage.
* Accelerated sparse `Matrix` inputs in `prepare_adjacency_edges()` via exact
  53-bit integer composite keys (~3.3x faster at G = 5000, beating dense ~3x).
* Added `infer_grn_replicates()`, bounded-memory streaming GRN ingestion
  (`stream_dense_blocks()`, `prepare_adjacency_edges_streaming()`,
  `noisyr_adjacency_streaming()`), chance-adjusted concordance
  (`null.adjust = TRUE` default), and `calculate_regulator_reproducibility()`.
* Added the interactive `"5 · GRN Adjacency"` tab to `run_noisyr_app()` with
  instant curve-backed threshold slider, demo mode, overlap warnings, and CSV /
  reproducible R script export; fixed `plotly_click` startup warning.

## New features & performance (Wave 1)

* Added compiled C99 sliding-window similarity kernels (`src/sliding_cor.c`) for
  exact two-pass Pearson and tie-aware Spearman correlations in
  `calculate_expression_similarity_counts()`, delivering an additional ~2.9x–3.4x
  speedup over the vectorised R implementation with exact (`< 1e-13`) numerical parity.
* Promoted GRN adjacency network noise thresholding into the package API via
  `noisyr("adjacency", ...)`, `noisyr_adjacency()`, `split_cells_for_grn()`,
  `prepare_adjacency_edges()`, `calculate_edge_concordance()` (C-accelerated),
  and `adjacency_edges_from_curves()`, supporting dense matrices, sparse `Matrix`
  objects, and edge-list `data.frame`s without densifying, plus `full.adj`
  thresholding and high-overlap replicate warnings.
* Added parallel BAM filtering (`ncores`) and minimal BAM field deserialisation
  (`what = "mapq"`) in `remove_noise_from_bams()`, harmonising exact
  `mapq %in% mapq.unique` filtering via `S4Vectors::FilterRules`.

## Bug fixes

* Fixed Boxplot `noise_thresholds_from_curves()` selecting an earlier bin when
  multiple bins share the same quantile value below `similarity.threshold`.
* Fixed `calculate_expression_similarity_transcript()` dropping genuine
  off-diagonal correlations of `1` (`diag(cors) <- NA` instead of `cors[cors == 1] = NA`).
* Fixed `cast_gtf_to_genes()` attribute parsing to avoid substring key collisions,
  strip trailing semicolons, support GFF3 `key=value`, and handle empty features.
* Guarded all-NA CV selection in `noisyr_counts()` / `noisyr_transcript()`,
  fixed `optimise_window_length()` `rbind` growth and `subsize == 0`, and
  hardened Shiny app edge cases in `inst/shiny/noisyR_app/app.R`.

## Compatibility and bug fixes (R 4.5 / modern libraries)

* Replaced the `preprocessCore::normalize.quantiles()` call in
  `calculate_noise_threshold_curves()` with an internal tie-aware Bolstad
  quantile normalisation helper (`.quantile_normalise()`), dropping the
  `preprocessCore` dependency and avoiding the `pthread_create()` errno 22
  crash on modern Linux/glibc builds.
* Updated `inst/CITATION` from deprecated `citHeader()`/`citEntry()` to
  `bibentry()` for R 4.5 / CRAN compliance.
* Fixed `.onAttach()` warning when loading from source or non-default libraries
  by passing `lib.loc = libname` to `utils::citation()` with a safe fallback.
* Updated `plot_expression_similarity()` for `ggplot2` 4.x compatibility
  (removed duplicate `fun = median` in `stat_summary()`, returned a
  `data.frame` from `fun.data`, and guarded zero-expression binning).
* Added `drop = FALSE` in `remove_noise_from_matrix()` so matrices with a
  single surviving feature preserve matrix dimensions and dimnames.
* Propagated worker errors and capped `n.cores` in parallel
  `calculate_expression_similarity_counts()`, and made density extrema lookup
  tie-safe in `calculate_first_minimum_density()`.
* Excluded `analysis/` in `.Rbuildignore` and declared `stats` in `Imports`.

# noisyr 1.2.0

## Performance (same results as 1.1.0)

* `calculate_expression_similarity_counts()` compares each window with all other samples in one
  call (`stats::cor(x, Y)` / `philentropy::dist_one_many()`) instead of one call per pair of samples.
  The new `n.cores` argument processes samples in parallel (unix-alikes).
* `calculate_noise_threshold()` is split into `calculate_noise_threshold_curves()` (the costly part,
  independent of the similarity threshold) and `noise_thresholds_from_curves()` (cheap). The
  duplicated loess code is shared, and boxplot bin quantiles are computed with `split()`.
* `calculate_noise_threshold_method_statistics()` computes the curves once per method, not once
  per (method, threshold) pair.
* `optimise_window_length()` gains `n.cores` and runs only half of the symmetric t-tests.
* `calculate_expression_profile()` builds read coverage with a difference array instead of a loop over reads.
* `cast_matrix_to_numeric()` converts the whole matrix at once and now also works for single-row matrices.
* Transcript approach: `calculate_expression_similarity_transcript()` fetches the reads of a batch of
  exons (new `genes.per.batch`, default 500) from each BAM file in one query, reads only the
  position, width and mapping quality fields, and parallelises over batches (forked on unix)
  instead of combining per-exon results with `rbind`.
* `cast_gtf_to_genes()` parses the attributes of all rows at once; `filter_genes_transcript()` no
  longer compares every gene with every exon; `remove_noise_from_bams()` merges overlapping exons
  before filtering.

## Bug fixes

* `calculate_first_minimum_density()` ignored its `adjust` argument (always used 2), and once one
  column had no clear minimum, every later column was skipped as well.

* `library(noisyr)` failed when utils was not attached (`.onAttach` called `citation()` unqualified).
* doParallel and foreach are no longer needed; `slides/` is excluded from the built package (was 10 MB).
* `calculate_expression_similarity_transcript(ncores > 1)` failed with
  `could not find function "%dopar%"` unless foreach was attached.

## New features

* `run_noisyr_app()`: interactive Shiny app for the count matrix approach.
* testthat tests that check the optimised code against the original implementations (counts and transcript approaches).
* `OPTIMISATION.md` lists the optimisation opportunities found, implemented or still open.
