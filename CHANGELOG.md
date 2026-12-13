# Changelog

All notable changes on the **noisyR v2** development branch (`v2`) are documented
here. Concise package release notes for R / `pkgdown` are also maintained in
[NEWS.md](NEWS.md).

## Unreleased (`v2` — `2.0.0.9000`)

### Wave 9 — Exact Degree-Group Regulator Null, Provably Irreducible Watched Curveball, Universal Parity-Split Saddlepoint, Two-Phase BAM Transactions & Verified Benchmarks
- **Two-Phase Atomic BAM Transaction Safety (`R/remove_noise_from_bams.R`):**
  - Refactored `remove_noise_from_bams()` into a strict two-phase all-BAM
    transaction: Phase 1 validates inputs (accepting both `<input>.bam.bai` and
    `<input_stem>.bai` when `make.index = FALSE`), rejects cross-slot
    primary/alternative index collisions (`c("test.bam", "test.bam.bam")`), and
    stages all filtered BAMs and indexes into deterministic pre-allocated temp
    paths (cleaned unconditionally on exit even under parallel worker failure)
    before mutating any existing destination; Phase 2 tracks exact per-slot
    backup and publication ownership (`pub.bam`, `pub.bai`, `bak.bam`,
    `bak.bai`, `bak.alt`) with per-file isolated rollback restoration.
  - Added `path_occupied()` (`file.exists() || nzchar(Sys.readlink())`) so
    dangling destination symlinks are blocked under `overwrite = FALSE`
    (single-writer filesystem semantics).
- **Exact Per-Replicate Integer Degree-Conditioned Finite Group Regulator Null & Compact Peer Storage (`src/sliding_cor.c`, `R/noisyr_adjacency_ext.R`):**
  - Replaced coarse heuristic degree strata with the exact per-replicate
    integer degree-conditioned finite relabelling group
    $\mathcal{G}_{\mathrm{deg}} = \prod_{r=1}^R \prod_d S_{C_r(d)}$ (exact
    integer `nz.r`, zero saturated-degree pooling), keeping exact enumeration
    (`m_exact <= min(b_lim, 10000)`), exact Besag-Clifford sequential stopping
    (`h_stop = 10`), and honest `insufficient_null_support` abstention when
    exact per-replicate degree classes lack support: eliminates
    heterogeneous/continuous-degree null inflation (`25 vs 15`: `322/500 -> 0/500`;
    `100 vs 62`: `100/100 -> 0/100`; `250 vs 155`: `100/100 -> 0/100`;
    continuous `10..35`: `0/100`) while maintaining complete-null calibration
    (`6 x 10, seed 18`: `299/10,000 [2.99%]`; `6 x 30, seed 1`:
    `145/10,000 [1.45%]`).
  - Replaced quadratic peer-ID vectors with $O(R \cdot N)$ compact class tables
    (`cls_members`, `cls_start`, `cls_len`): largest allocation on `10,000`
    equal-degree sparse regulators drops from `~400 MB` to `8.39 MB` (linear
    scaling), and `20,000 x 20,000 x 5` sparse adaptive QC resolves `3/3` TP,
    `0/19,997` FP (`q = 0.01667`) in `~18-24s` (`~443 MiB` RSS).
- **Exact Common-Support Cosine/Spearman & IEEE-754 Replicate Canonicalization (`src/sliding_cor.c`, `R/noisyr_adjacency_ext.R`):**
  - Fixed 1-coordinate sparse cosine parity (`1 - diag(3)`: `0/3`, `p = 1`) and
    added direct common-support recomputation for numerically marginal dense
    cells (`1e4, 1, 1`: `0/3`, `p = 1` across both dense and sparse storage).
  - Implemented exact C99 tie-aware common-support Spearman
    (`noisyr_spearman_common_c`; `matrix(1:20, 20, 20, byrow = TRUE)`: `0/20`,
    `p = 1`), guarded degenerate `< 2`-coordinate common-support Pearson/Spearman
    nulls (`nc < 4` with overlapping self-targets -> `insufficient_null_support`,
    `3 x 3` 4,000-trial Gaussian null `694/4,000 -> 0/4,000`), and added an
    unrounded IEEE-754 tie-breaking comparator behind the initial replicate
    fingerprint sort (`1 + sample(1:20)*1e-13` reversal invariance).
- **Watched Auxiliary-State Curveball Chain & Explicit MCMC Mixing Gate (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Added a watched auxiliary-state chain on $\tilde{\Omega} = \prod_c F_c$
    targeting $\pi_\beta(G) \propto \exp(-\beta V(G))$ with dual `ht_ck` +
    `ht_occ` tables, $O(1)$ `ov_slots[]` / `ov_cls_cnt[]`, exact 50/50 Branch A
    + double-overlap Branch B Hastings ratios, subcritical Boltzmann temperature
    scaling, precomputed class lists, rectangular `H_core` weighting, and
    `n_aux_excursions` / `n_aux_accepted` diagnostics (recorded strictly at
    $V = 0$ -> asymptotic stationary distribution $\mathrm{Unif}(\Omega_0)$):
    - `4 x 4 exclude.self = TRUE` (`B = 19,999`, `2.92s`): visits all 3
      realizations `{2: 0.4453, 5: 0.2201, 7: 0.3346}` vs exact `{4/9, 2/9, 3/9}`
      (`chi2_p = 0.7669`, `min_ess = 19,681.4`).
    - 4-vertex undirected loopy signed counterexample (`M4_lp`, 5 realizations /
      3 distinct overlap values): visits all 5 realizations (`min_ess =
      9,999/9,999`, `chain_frozen = FALSE`).
    - All 12 `(direction, sign, delta)` cross-grid coherence checks show `0`
      inversions; `150 x 1,512` 100%-dense (`226,650`-edge) matrix completes in
      `~40s` at `B = 20`.
  - Added an explicit finite-chain MCMC mixing gate in `.read_topset_k()`:
    significant `degree_preserving` calls (`global.p <= alpha`) with
    `chain_frozen = TRUE` or `min_ess < min(10, 0.25 * n.perm)` warn and
    abstain cleanly (`status = "unreliable_null_mixing"`, `global.p.value = NA`,
    `n.edges = 0L`).
- **Widened Exact Stratified DP (`<= 2048`), Universal Parity-Split $h = 2$ Butler CC1 Saddlepoint & Exact CGF Acceleration (`src/sliding_cor.c`):**
  - Widened exact log-space DP convolution (`S_need <= 2048` and complementary
    `S_miss <= 2048`), resolving low-variance interior sums (`h = 520, q = 1075,
    n = 250`, `S_need = 1048`) machine-exactly (`p_global = 0.050259 > 0.05`,
    `0` false selections).
  - Replaced the fixed `S_cap_odd <= 128` DP boundary with universal asymptotic
    Parity-Split $h = 2$ Butler CC1 saddlepoint (`cum_p_method = "saddlepoint"`)
    tracking division-free $(R, R', R'')$ and cancellation-free $(\mathrm{sgn}, q)$
    parity moments (`q = 128, 129, 250, 500, 2000` mixed-lattice fixtures all
    within `4.21e-7 - 5.40e-7` absolute error).
  - Added exact `N <= 4096` `lfact` lookup, closed-form quadratic tilted mode
    `h_star`, multiplicative zero-transcendental inner loops, $O(1)$ `lp_u`
    recurrences, closed-form `t = 0` moments, and exact parity-saturation
    short-circuiting (`150 x 1,512` full 55-point `signed within_target` runs
    in `34.7s - 37.1s`, ~6x faster).
- **Universe Overrides, Per-Edge Multi-Omic Provenance, Centralized `log.global.p.value` & P1 Polish (`R/`, `inst/shiny/noisyR_app/app.R`):**
  - Rejected conflicting explicit `exclude.self` or `symmetric` vs
    `grn_universe` in `prepare_adjacency_edges()`.
  - Preserved per-edge `n_explicit_reps`, `n_inherited_reps`, and
    `score_provenance` through deduplication and selection on `tf_region` and
    `region_gene` layers in `noisyr_adjacency_multiomic()`.
  - Centralized exact `log.global.p.value` across all non-NA shell and
    cumulative tested cells in `calculate_edge_topset()` and propagated it
    through the full adjacency API and biological benchmark.
  - Invalidated `grn_fit(NULL)` on failed adaptive refits in Shiny; rejected
    fractional `min.cells` and trimmed whitespace-only IDs in
    `pseudobulk_hierarchy()`; used chunked direct coordinate differences in
    `split_spatial_blocks()` (`c(0, 1e9, 1e9+1, 1e9+2) == 1.0`).
- **Regenerated Real-Data Biological Benchmarks (`analysis/grn_noise/run_biological_benchmark_v2.R`, `1,074s` total — 2.1x faster than Wave 8):**
  - All 26 underflowing `log_global_p` benchmark rows agree with exact combined
    shell+cumulative log-probabilities to `0.00e+00`.
  - **Papalexi et al. (2021) THP-1 Perturb-seq** (`2,375` control cells across 3
    transduction replicates vs `18,277` disjoint perturbed cells; `2,609`
    perturbation-associated responses [`6.91%`] + `1,833` CollecTRI edges
    [`0.81%`]): at the configured `top.m = 5,000` domain, `Signed_Ridge`
    `degree_preserving` (`K = 64`, `min_ess = 74.5`, `1.51s`, `17.39x`
    CollecTRI [`9/64`, `9/9` signs], `14.48x` KO [`1/1`]; full-domain mixing
    collapses to `min_ess = 1.33` and now abstains cleanly) and `exchangeable`
    (`K = 124`, `1.15s`, `16.95x` CollecTRI [`17/124`, `14/15` signs]);
    `Signed_CLR` `within_target` (`K = 778`, `2.46s`, `6.18x` KO [`35/82 = 42.7%`]),
    `degree_preserving` (`K = 442`, `1.23s`, `8.67x` CollecTRI [`31/442`,
    `25/26` signs]); unsigned `GENIE3_RF` `within_target` (`K = 1,065`, `2.70s`,
    `5.87x` KO [`58/143 = 40.6%`], `9.41x` CollecTRI [`81/1,065`]) and
    `degree_preserving` (`K = 79`, `1.24s`, `11.26x` KO [`7/9 = 77.8%`],
    `20.35x` CollecTRI [`13/79`]) vs `fixed_top_1pct` (`4.77x` KO, `7.15x`
    CollecTRI). Matched-`K` baselines confirm automatic cutoff calibration rather
    than equal-budget edge re-ranking.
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
    `49/150` `reproducible`; Papalexi `Signed_Ridge`: `121/150` `q <= 0.05`,
    `18/150` `reproducible`; PBMC 3k `Signed_Ridge` [explicit `grn_method`
    column added]: `42/150` `q <= 0.05`, `6/150` `reproducible`: `SPI1`,
    `CEBPD`, `NPM1`, `CEBPB`, `HOPX`, `IRF8`) while honestly abstaining on
    sparse continuous-degree `Signed_CLR` (`139/150` `insufficient_null_support`,
    `0/150` `reproducible`).
- **Quality Gates:** **`832/832`** `testthat` expectations passing under UBSan
  (`-O1 -g -Wall -Wextra -Wpedantic -fsanitize=undefined -fno-sanitize-recover=all`,
  `0` non-`DL_FUNC` compiler warnings, `0` fail, `0` warn, `0` skip, `0` UBSan
  aborts); full `R CMD check --as-cran --no-manual` with vignette rebuild:
  `0 ERRORs, 0 WARNINGs, 2 NOTEs`.

### Wave 8 — Statistical Calibration Closure, Complete Curveball Ergodicity, Mixed-Lattice Exactness, Transaction Safety & Verified Biological Benchmarks
*(Errata corrected in Wave 9: the Wave 8 complete-null comparison `666/10,000 -> 145/10,000` mixed two different fixtures — exact same-fixture comparisons are `6 x 10, seed 18`: `666/10,000 -> 299/10,000 (2.99%)` and `6 x 30, seed 1`: `209/10,000 -> 145/10,000 (1.45%)`; Wave 8's coarse degree strata, `P_strict`-only Curveball moves, `S_cap_odd <= 128` mixed-lattice cutoff, BAM pre-staging rollback, and cumulative-only benchmark `log_global_p` reconstruction were superseded and resolved in Wave 9.)*
- **Group-Invariant Regulator-Identity Permutation Null & Exact Invariance (`src/sliding_cor.c`, `R/noisyr_adjacency_ext.R`):**
  - Replaced distinct-`R`-tuple sampling with the finite relabelling group $S_P^R$
    (all $m^R$ ordered $R$-tuples with replacement; Hemerik & Goeman 2018), exact
    group enumeration (`p = exc / m^R`, identity included) for
    $m^R \le \min(B_{\max}, 10000)$, and exact Besag-Clifford (1991) sequential
    stopping (`h_stop = 10`): `nr = 6` complete Gaussian null 10,000-trial FWER
    dropped from `666/10,000 (6.66%)` to **`299/10,000 (2.99%)`** on `6 x 10
    (seed 18)` and from `209/10,000 (2.09%)` to **`145/10,000 (1.45%)`** on
    `6 x 30 (seed 1)` (both `<= 5%`).
  - Replaced name-sorted sliding peer windows with name-invariant, gap-aware
    (`log1p` gap `> 0.5`), span-bounded (`log1p` span `> 0.7`), tie-preserving
    disjoint degree strata (`attr("n_degree_strata")`), explicitly testing
    regulator-specific target-profile reproducibility conditional on degree:
    heterogeneous-degree 500-trial null false discoveries dropped from
    **`500/500 (100%)` to `0/500 (0.00%)`**; `R001..R500` name reversal gives
    bit-identical `p_value`s (`0` vs `0`; previously `203` vs `0`).
  - Implemented exact $O(1)$ common-support self-coordinate exclusion in
    `sparse_pair_sim_uv()` and vectorized dense `adjust_common_support_C()`
    (`1 - diag(30)` cosine: **`0/30`** vs `30/30` previously), exact 6-hash +
    lexicographic replicate ordering (`diag(10)` & `3,000 x 15` dense == sparse
    `max|p diff| = 0.000e+00`), per-regulator `perm_method` provenance, and
    honest `adaptive_perm_applied`/`adaptive_perm_reason` (`20,000 x 20,000 x 5`
    sparse adaptive QC: `3/3` TP, `0/19,997` FP, `q = 0.01667` in `22.0s`).
- **Complete Fixed-Degree Curveball Move Set & Widened Tier Storage (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Widened class storage from `uint8_t` (`250`) to `uint16_t` (`4096` classes)
    and replaced fixed `cyc_e[24]` with dynamic `n_cls + 2` buffers (`25`-cycle
    `ESS = 499/499`, `252+`-class grids succeed cleanly).
  - Added exact reversible directed column-pair `H_core` (`MH = 1`), directed
    3-edge column rotation (`MH = 1`), undirected vertex-pair `H_core` (`MH = 1`),
    undirected cross-class loopy 2-edge swap & cross-class Nishimura 3-loop <->
    triangle moves (exact MH), and undirected alternating 6-cycle flips (`MH = 1`),
    plus named `n_accepted_by_move`, `n_attempted_moves`, `n_populated_cells`,
    and `n_tier_classes`.
  - Exhaustive Python connectivity verification achieved **`0` disconnected
    groups** across all `3,874` directed 3x3 signed, `84` undirected 3-vertex
    loopy signed, and `12,573` undirected 5-vertex simple signed multi-state
    margin groups (down from `175`, `28`, and `1,035`); signed 3x3 `D` visits all
    12 states `{0: 0.2585, 2: 0.4920, 3: 0.1667, 6: 0.0829}` (`B = 19,999`,
    `chi2_p = 0.0397`); directed `A` (`{0, 4}`), loopy `U` (`{0, 4}`), and simple
    5-vertex `F` (`{1, 5}`) all mix at exact 50/50 (`ESS = 9,999`).
- **Mixed-Lattice Signed Stratified Saddlepoint & Large-Universe Unsigned Exact Tails (`src/sliding_cor.c`):**
  - Added exact odd-stratum DP convolution against parity-aligned pure `h = 2`
    Butler CC1 saddlepoint for mixed-lattice signed stratified sums
    (`S_cap_odd <= 128`): errors across `1,472` (`4.96e-7`), `1,940` (`3.24e-7`),
    and `2,420` (`2.46e-7`) mixed-lattice fixtures stay `< 5e-7`.
  - Extended `dhyper_log_safe()` / `phyper_upper_log_safe()` via exact `(M, n_draw)`
    symmetry up to `small_draw <= 65536`: `k = 4,096` and `k = 4,097` at
    `N = 5e15` both achieve **`0.00e+00`** log-p error.
- **BAM Transactions, Deterministic Shiny Sync, Typed Multi-Omic & Container Hardening (`R/`, `inst/shiny/noisyR_app/app.R`):**
  - Validated `dir.exists()` and `!overwrite` across BOTH `<dst>.bam.bai` and
    `<dst_stem>.bai` before disk mutation and registered unconditional `on.exit()`
    rollback BEFORE the first backup rename in `remove_noise_from_bams()`.
  - Synced Shiny `grn_top_m` control (`updateNumericInput`), `truncation_status`
    / `auto_widened` banners, and refit error notifications so visible controls,
    cached fit, exported script, and fresh compute agree identically.
  - Added optional `exclude.self` override to `prepare_adjacency_edges()`,
    `fit_noisyr_adjacency()`, and `noisyr_adjacency()`; preserved cross-type name
    equality via `exclude.self = FALSE` + `entity_types` metadata on heterogeneous
    bipartite layers in `noisyr_adjacency_multiomic()`, enforced strict factor/numeric
    parsing, and added edge-level `score_provenance_counts`.
  - Added full cell-exclusion & stratum-replication accounting (`n_cells_input`,
    `n_cells_dropped_metadata`, `n_cells_dropped_min_cells`, `n_cells_retained`,
    `n_strata_replicated`, `n_strata_total`, 5-state `replication_level`) to
    `pseudobulk_hierarchy()`, clarified cell-count heuristic weights and physical
    AnnData `X` mapping in roxygen docs, rejected fractional `n.rep` & blank
    slide IDs, and origin-shifted `split_spatial_blocks()` cross-fold distances
    (`offset = 1e9 -> 1.0`).
- **Corrected Real-Data Biological Benchmarks (`analysis/grn_noise/run_biological_benchmark_v2.R`):**
  - Corrected PBMC 3k donor provenance (`donor.id = tech_meta$donor, batch = tech_rep_id`
    -> `n_donors = 1`, `replication_level = "single_donor_only"`, `0/4`
    biologically replicated strata), exact per-target self-predictor exclusion in
    Ridge, `NA` directional sign metrics for unsigned `GENIE3_RF`, exact
    conditional tie-averaged AP (`exact_aupr()`), order-invariant CollecTRI sign
    aggregation, full-transcriptome library normalization + subset-norm sensitivity
    (`2,609` vs `3,638` pairs, `2,586` shared, Jaccard `0.706`), exact
    Clopper-Pearson binomial 95% CIs, `log_global_p`, and matched-`K` baselines
    for every distinct selector `K`.
  - **Papalexi et al. (2021) THP-1 Perturb-seq** (`2,375` control cells across 3
    transduction replicates vs `18,277` disjoint perturbed cells; `2,609`
    perturbation-associated expression responses [`6.91%`] + `1,833` CollecTRI
    edges [`0.81%`]): `Signed_Ridge` `degree_preserving` (`K = 62`, `2.22s`,
    **`17.95x` CollecTRI [`9/9` signs], `14.48x` KO [`1/1`]**), `exchangeable`
    (`K = 124`, `16.95x` CollecTRI [`14/15` signs]); `Signed_CLR` `within_target`
    (`K = 778`, `6.18x` KO [`35/82 = 42.7%`]), `degree_preserving` (`K = 443`,
    `1.94s`, `8.65x` CollecTRI [`25/26` signs]); unsigned `GENIE3_RF`
    `within_target` (`K = 1,065`, **`5.87x` KO [`58/143 = 40.6%`], `9.41x`
    CollecTRI [`81` hits]**) and `degree_preserving` (`K = 97`, `1.64s`,
    **`11.38x` KO [`11/14 = 78.6%`], `17.85x` CollecTRI [`14/97`]**) vs
    `exchangeable` (`K = 36,452`, `2.33x` KO / `2.34x` CollecTRI) and
    `fixed_top_1pct` (`4.77x` KO, `7.15x` CollecTRI).
  - **10x Human PBMC 3k** (`2,700` cells x `32,738` genes, single-donor technical
    splits): counts pipeline (`6.8s`, `n_donors = 1`, `single_donor_only`) retains
    `6,728/16,634` nonzero genes (`59.55%` removed, `12/12` canonical markers,
    H5AD round-trip `TRUE`); separate cell-level GRN technical-stability workflow
    reaches **`18.39x` CollecTRI** (`14/136`, `10/12` signs) on self-excluded
    `Signed_Ridge`, **`15.53x` CollecTRI** (`24/276`, `19/21` signs) on
    `Signed_CLR` `within_target`, and **`11.75x` CollecTRI** (`29/441`, `2.37s`)
    on unsigned `GENIE3_RF` `degree_preserving` (vs `1.76x` `exchangeable`,
    `7.62x` `fixed_top_1pct`); regulator QC flags `40/150` TFs at `q <= 0.05`
    (`q = 0.0065`) and `6/150` (`SPI1`, `CEBPD`, `NPM1`, `CEBPB`, `HOPX`, `IRF8`)
    also exceeding `mean_similarity >= 0.30` (`JUNB` `0.253` and `KLF4` `0.252`
    pass `q` only).
- **Quality Gates:** **`775/775`** `testthat` expectations passing under UBSan
  (`-O1 -g -Wall -Wextra -Wpedantic -fsanitize=undefined -fno-sanitize-recover=all`,
  `0` non-`DL_FUNC` compiler warnings, `0` fail, `0` warn, `0` skip, `0` UBSan
  aborts); full `R CMD check --as-cran --no-manual` with vignette rebuild:
  `0 ERRORs, 0 WARNINGs, 2 NOTEs`.

### Wave 7 — Release Candidate Closure, Nested Multi-Shell Curveball, Regulator-Identity Null, 2027 Ecosystem & Real Biological Benchmarks
*(Errata corrected in Wave 8: Wave 7 loopy `diag(3)` exact stationary split is `1/2 : 1/2` [not `2/3 : 1/3`]; signed `3x3` has 12 realizations `{0: 1/4, 2: 1/2, 3: 1/6, 6: 1/12}` rather than 6; and the included Papalexi perturbed cohort across `rep1-tx`/`rep3-tx`/`rep4-tx` is `18,277` cells [excluding 66 `rep2-tx` cells], not `18,343`.)*
- **Nested Multi-Shell Coupled Curveball MCMC (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Rewrote `noisyr_curveball_null_c` to partition active edges over refined
    cutoffs `sort(unique(grid_k U T))` x sign classes and evolve one coupled
    multi-class chain across all `R` replicates in lockstep:
    - Cross-grid monotonicity inversions dropped from `8,190/9,999` to **`0/9,999`**
      with `0` reciprocal incompatibilities (`cor = 1.0`,
      `joint_coherence = "exact_across_replicates_and_grid"`).
    - Added Nishimura (2018) undirected 3-loop <-> triangle move (exact MH;
      loopy `diag(3)` visits `2/3 : 1/3`, `ESS = 9,999/9,999`), unified
      auto-partner cross-class 4-cycle swaps, and an exact reversible directed
      1-core (`H_core`) any-length (`L <= 24`) multi-color row-pair cycle trade
      (`MH = 1.000000` identically: reversing a directed cycle leaves every
      vertex's `(indeg, outdeg)` and `H_core` invariant; signed `3x3` visits
      exact `1/3 : 1/2 : 1/6` with `ESS = 9,829.7/9,999`, `acf = 0.0085`).
    - Added state-invariant density-aware move budgets (`density >= 0.25`
      packed multi-shell vs `density < 0.25` sparse GRNs), delivering nominal
      FWER on packed adversarial networks (`threshold` `0/1 [p = 1.0, frozen = TRUE]`,
      `rasch` `4/60 [6.7%, K = 0, ESS = 61.4]`, `hot` `1/60 [1.7%, K = 0, ESS = 72.1]`,
      `signed` `5/60 [8.3%, K = 0, ESS = 40.3]`, `signal` `20/20 [100%, mean K = 23.25, ESS = 94.6]`)
      while running real `150 x 1,500` biological GRNs (`top.m = 5,000`) in
      `1.56s-2.77s`.
- **Large-Universe Exact Hypergeometric Tails, `int64_t` Totals & Lattice-`h` Saddlepoint (`src/sliding_cor.c`):**
  - Replaced cancellation-prone `dhyper`/`phyper` calls with cancellation-free
    `dhyper_log_safe()` / `phyper_upper_log_safe()` (`N = 5e15` signed error
    **`1.14e-13`** vs `0.588` in Wave 6).
  - Widened all aggregate hit/support totals across exact, stratified, and
    saddlepoint kernels to `int64_t` with binary search for `u_hi` (`N = 2.2e9`
    exact `-3,049,847,573` and `-4,574,771,348`, zero 32-bit overflow).
  - Added `signed_is_even_lattice()` spacing-2 detection, Butler (2007)
    lattice-`h` CC1 Lugannani-Rice factor `(-expm1(-h * t)) / h * sqrt(K''(t))`,
    and explicit `normal_fallback` (`PVAL_METHOD_NORMAL_FALLBACK`) near
    `|t * h| < 1e-4` (`1,202`-stratum `k = 630`: **`0.05006055`** vs exact
    `0.05005992`, ratio `1.0000126`).
- **Degree-Matched Regulator-Identity Permutation Null & Exact Sparse Centering (`src/sliding_cor.c`, `R/noisyr_adjacency_ext.R`):**
  - Replaced target-shuffling with degree-matched distinct-`R`-tuple
    regulator-identity permutation (`noisyr_sparse_regperm_c` &
    `noisyr_dense_regperm_c`) using exact lexicographic enumeration when
    `m_exact <= min(b_lim, 10000)`, two-stage Besag-Clifford (1991) sequential
    refinement (`h_stop = 10`, `adaptive_perm_applied` / `adaptive_perm_reason`
    metadata), and wide peer pools for centered Pearson/Spearman:
    - `null2000` (`nr = 100` & `nr = 3` signed hubs): **`0/2,000` FP** (down
      from `1,997/2,000` and `1,297/2,000`).
    - All 8 polarity regimes & all 17 `nr = 100` hub/block/skew/jitter regimes
      (centered & uncentered): **`0/30` FP** in every regime.
    - Co-regulated module power: **`3/3` (`100%`)** and **`10/10` (`100%`) TP**.
    - `20,000 x 20,000 x 5` sparse (`adaptive.perm = TRUE`): **`3/3` TP,
      `0/19,997` FP, `q = 0.01667` in `20.31s`, `476 MB` RAM**.
  - Direct-centers all nonzero-median sparse columns (`target.base == 0`),
    eliminating `1 + 1e-10 * rnorm()` and `1e12` offset cancellation (`19/19`
    dense == sparse parity, `max|dense - sparse| = 1.665e-16`), tracks
    pre-centering `raw.nz.mat` so all-zero rows stay inactive, and canonically
    sorts replicates by permutation-invariant fingerprint (`max order diff = 0.000e+00`).
- **Edge/BAM/GTF/AnnData/Shiny Boundary Hardening (`R/`, `inst/shiny/noisyR_app/app.R`):**
  - Fixed `G10` floor sign-conflict deduplication, `G15` `max.top.m >= top.m`
    with 3-state `truncation_status` (`"complete"`, `"heuristic_early_stop"`,
    `"budget_truncated_unresolved"`), `exclude.self` forwarding into
    `read_grn_edges()` / streaming, active-only pre-truncation universe checks,
    and exact-mode union check vs `n.total`.
  - Upgraded `remove_noise_from_bams()` & `noisyr_transcript()` with
    elementwise `.validate_bam_expr_names()`, ancestor-descendant path-nesting
    checks across all outputs & sidecars, and transactional backup/cleanup/rollback
    of stale `<stem>.bai` under `overwrite = TRUE`.
  - Marked `URLdecode()` UTF-8 and stripped Unicode PCRE2 whitespace/control
    characters (`^[\\p{Z}\\p{C}\\s]+|[\\p{Z}\\p{C}\\s]+$`, including NBSP
    `%C2%A0` and VT `%0B`) in `cast_gtf_to_genes()`.
  - Guarded `export_noisyr_anndata(..., allow.noncounts = FALSE)` against
    exporting denoised-only SCE assays as raw counts by default; added Shiny
    auto-refit when lowering threshold crosses a truncated `top.m` domain
    boundary (`K = 200`, exact UI == script == fresh-fit parity).
- **2027 Single-Cell, Spatial & Multi-Omic Ecosystem (`R/noisyr_containers.R`, `R/noisyr_adjacency.R`, `R/noisyr_adjacency_ext.R`, `R/s3_methods.R`):**
  - Exported `pseudobulk_hierarchy()` + `print.noisyr_pseudobulk_hierarchy()`
    preserving donor/condition/cell-type/batch hierarchy, `n_cells`,
    `library_size`, `precision_weight`, `variance_factor = 1 / n_cells`,
    `by_cell_type`, `strata_summary`, and `replication_level`.
  - Exported `split_hierarchical_folds()` (`split.level = "donor"` vs explicit
    `"technical"` provenance) and upgraded `split_spatial_blocks()` with
    `leave.one.slide.out = TRUE` plus spatial boundary diagnostics
    (`min_cross_fold_dist`, `n_excluded`, `excluded_fraction`).
  - Upgraded `noisyr_adjacency_multiomic()` for lossless typed `tf_gene` +
    `tf_region_gene` support using bijective `.encode_edge_keys()`, explicit
    sign provenance (`"explicit"`, `"mixed"`, `"inherited_from_weight"`), and
    `modality_availability` summary.
- **Real-Data Biological Validation (`analysis/grn_noise/run_biological_benchmark_v2.R`):**
  - **Papalexi et al. (2021) Human CRISPR Perturb-seq** (`20,729` cells x
    `18,649` genes; `2,375` unperturbed control cells across 3 genuine
    biological replicates vs `18,343` strictly disjoint KO cells yielding
    `3,638` causal CRISPR-KO pairs across `25/25` regulators + `1,833` CollecTRI
    curated regulons in `150 x 1,512` universe):
    - `GENIE3-RF` (`9.63%` KO base rate, `0.81%` CollecTRI): `exchangeable`
      (`K = 30,369`, `18.9%` KO, `2.55x` CollecTRI) demonstrates target-hub
      inflation; `within_target` (`K = 915`, `5.96s`) lifts causal KO precision
      to **`43.9%` (`4.56x`)** and **`9.33x` CollecTRI**; fixed-degree Curveball
      `degree_preserving` (`K = 252`, `1.56s`) reaches **`69.2%` causal KO
      precision (`7.19x`)** and **`12.76x` CollecTRI** (`95.7%` sign concordance),
      outperforming `fixed_top_1pct` (`35.8%` KO, `6.87x` CollecTRI).
    - `Signed_CLR`: `exchangeable` (`K = 594`, `0.63s`: `44.9%` KO, `7.29x`
      CollecTRI) -> `within_target` (`K = 589`: `46.3%` KO) ->
      `degree_preserving` (`K = 474`, `1.93s`: **`49.1%` KO [`5.10x`], `8.09x`
      CollecTRI, `96.2%` sign concordance**).
    - `Signed_Ridge`: `exchangeable`/`within_target`/`signed` (`K = 69`,
      `1.14s`) reaches **`14.34x` CollecTRI** (`100%` sign concordance) and
      `2/2` (`100%`, `10.38x`) KO precision; `degree_preserving` cleanly
      abstains (`K = 0`, `2.16s`).
  - **10x Human PBMC 3k + CollecTRI** (`2,700` cells x `32,738` genes, explicit
    `split_hierarchical_folds(split.level = "technical")`, `1,325` CollecTRI
    regulons in `236,700`-edge universe = `0.560%` base rate):
    - Counts pipeline (`6.4s`): `pseudobulk_hierarchy()` (`16` lineage units)
      -> `noisyr_counts(output = "filter")` removes **`59.6%`** of nonzero
      background (`6,728/16,634` retained, median threshold `7.66`), preserves
      **`12/12` (`100%`)** canonical immune markers, and passes physical
      `as_noisyr_sce()` -> `export_noisyr_anndata()` H5AD round-trip.
    - GRN denoising: `Signed_CLR` reaches **`16.72x` CollecTRI enrichment**
      (`K = 235`, `90.0%` sign concordance) under `within_target` /
      `signed_within_target` and **`16.35x`** under `degree_preserving`
      (`K = 142`, `2.77s`); `GENIE3-RF` climbs from `1.75x` (`exchangeable`)
      and `2.02x` (`within_target`) to **`11.88x` (`degree_preserving`, `K = 436`,
      `2.26s`, `88.0%` sign concordance)** vs `7.62x` (`fixed_top_1pct`);
      unsupervised `calculate_regulator_reproducibility()` calls `46/150` TFs
      at `q < 0.05`, led by canonical myeloid/immune regulators `SPI1`
      (`r = 0.587`, `q = 0.0058`), `CEBPD`, `CEBPB`, `IRF8`, and `KLF4`.
- **Quality Gates:** **`707/707`** `testthat` expectations passing under UBSan
  (`-O1 -g -Wall -Wextra -Wpedantic -fsanitize=undefined -fno-sanitize-recover=all`,
  zero non-`DL_FUNC` compiler warnings, `0` fail, `0` warn, `0` skip); full
  `R CMD check --as-cran --no-manual` with vignette rebuild: `0 ERRORs, 0 WARNINGs`.

### Wave 6 — Public Beta / RC Hardening (Ergodic Coupled Curveball, Saddlepoint Tails, Amplitude-Stratified Regulator QC & H5AD Interop)
- **Ergodic, Coherent Coupled Fixed-Degree Curveball MCMC (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Rewrote `noisyr_curveball_null_c` with `int64_t` overflow-safe `burn_in`/`thin`,
    Berger & Müller-Hannemann (2010) directed 3-cycle reorientations (single-
    and cross-class, lazy 1/2, exact `MH = 1`), directed and undirected
    cross-class alternating 4-cycle flips (unlocking signed `2x2` checkerboards
    and signed undirected `K4`), exact Fosdick et al. (2018) loopy undirected
    2-edge-swaps (`MH = 1` creation / `1/2` destruction), fresh mutable R
    allocations (avoiding R 4.5 singleton `ScalarLogical` mutation), and
    **lockstep coupled `R`-replicate draws**:
    - Directed 3-cycle (`exp = 1.500`): `mean = 1.5232`, `incompat = 0.0000`, `cor = 1.0000`, `min_ess = 3,916.8`.
    - Signed `2x2` checkerboard (`exp = 2.000`): `mean = 1.9910`, `incompat = 0.0000`, `cor = 1.0000`, `min_ess = 4,000.0`.
    - Signed undirected `K4` (`exp = 3.333`): `mean = 3.3660`, `incompat = 0.0000`, `cor = 1.0000`, `min_ess = 4,000.0`.
    - Loopy undirected 3-vertex (`exp = 1.000`): `mean = 1.0045`, `incompat = 0.0000`, `cor = 1.0000`, `min_ess = 3,966.3`.
    - `diag(4)` (`B = 10,000`, `exp = 1.000`, `p4 = 0.0417`): `mean = 1.0105`, `p4 = 0.0439`, `incompat = 0.0000`, `cor = 1.0000`, `min_ess = 9,908.2`.
    - Coupled Rasch hub null (`40` trials): `0.00` global FWER, `0/40` false selections; coupled hot-target null (`40` trials): `0.10` global FWER, `0/40` false selections.
  - Exposed `min_ess`, `median_ess`, `max_lag1_acf`, `chain_frozen`,
    `calibration_method = "curveball_maxz"`, and accurate executed
    `mc_n_perm`/`mc_min_p`; rejected `null.model = "expected_degree"` with
    `calibration %in% c("joint", "permutation")`.
- **Exact Complementary DP, Saddlepoint Large-Deviation Tails & Per-Cell Method Provenance (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Added exact complementary DP (`S_miss = S_cap - S_need <= dp_lim`, including
    `signed_single_upper_lpmf_log`) and Lugannani-Rice CC1 CGF saddlepoint
    approximation (`hyper_cgf_t`, `signed_cgf_t`, `saddlepoint_cc1_tail_log`,
    conservative Chernoff fallback) with per-cell `shell_p_method` and
    `cum_p_method` provenance matrices in `calculate_edge_topset()`:
    - Unsigned `k = 1025` complement DP: `err = 0.000e+00` (`exact_complement`).
    - Signed `k = 257` complement DP: `err = 4.547e-13` (`exact_complement`).
    - Stratified boundary `S = 1024` (exact): `err = 2.842e-14`; `S = 1026`
      (saddlepoint): `-151.580079` vs exact `-151.580084` (`err = 4.798e-06`).
- **Amplitude- & Occupancy-Stratified Regulator QC + Exact Besag-Clifford Refinement (`R/noisyr_adjacency_ext.R`, `src/sliding_cor.c`):**
  - Upgraded `calculate_regulator_reproducibility()` with direct centering of
    100%-occupied/high-offset sparse columns (`1e8`/`1e12` offset parity
    `max|sparse - dense| = 2.220e-16`), exact `O(nnz)` `MAD == 0 -> col_rms`
    target standardization, leave-one-regulator-out 1D occupancy stratification
    for all `nr >= 3`, and difference/background amplitude stratification:
    - Weighted hub nulls (`amp = 4`, `amp = 100` centered & uncentered, small
      `nr = 9` `amp = 10`): `0/30` false discoveries in every regime.
    - Planted power (`20` trials, 3 true TFs + 97 null amid 20 `amp = 100`
      hubs): `TP = 3.00/3` (`100%`), `FP = 0.000/97` for both `n.perm = 999`
      and `adaptive.perm = TRUE` (`n.perm = 199`).
  - Added C99 `noisyr_sparse_perm_adaptive_c` (`adaptive.perm = TRUE`,
    `max.perm`) plus `min_bh_rank_attainable`, `bh_resolution_adequate`,
    `attr("n_perm_for_single_discovery")`, and `attr("n_target_strata")`:
    `20,000 x 20,000 x 5` sparse resolves `3/3` planted TFs (`0/19,997` FP,
    `min_q = 0.01667`) in `23.17s`, `VmHWM = 434.6 MB`.
- **Representation Invariance, Adaptive Empty-Prefix Widening, LSM Streaming & C99 Annotation:**
  - Replaced `"\r"` composite keys with bijective length-prefixed
    `.encode_edge_keys()`/`.decode_edge_keys()`; fixed exact 53-bit unbiased
    `.sample_distinct_ids()` (`256/256` mod-256 classes at `n = 2^40`,
    `chisq_p = 0.6308`).
  - Unified dense and sparse pre-truncation `grn_universe` validation,
    rejected fractional `n.total`, and enforced `full.adj` universe validation
    across all weight modes.
  - Added adaptive empty-prefix widening (`max.top.m = NULL`) with explicit
    `truncation_status = "complete" | "budget_truncated_unresolved"`, power-of-two
    LSM levelled exact streaming deduplication (`deduplication_mode = "exact" |
    "buffer_approximate"`), and C99 `noisyr_row_median_iqr_c` replacing the R
    row loop in `.annotate_selected_edges()` (`1.5M x 2` in `0.069s`).
- **BAM/GTF, AnnData H5AD Round-Trip, PR Curve, Vignette & Shiny Polish:**
  - Independently canonicalized `.bam.bai`/`.bai` sidecars (including symlinked
    sidecars) in `remove_noise_from_bams()`, rejected overlapping output
    BAM/sidecar paths and directory targets, guarded `Sys.readlink()` `NA`
    values, enforced full-set sample-name alignment in `noisyr_transcript()` and
    `remove_noise_from_bams()`, and stripped whitespace-only GTF `gene_id`s
    before and after `URLdecode()`.
  - Enforced `"counts"` assay ordering and explicit `x_mapping = "counts"` /
    `X_name = "counts"` in `export_noisyr_anndata()`, verified by physical R
    (`anndataR`) <-> Python (`anndata`) H5AD round-trip on both normal and
    reversed assay order; declared `anndataR` and `rhdf5` in `DESCRIPTION`
    `Suggests`.
  - Fixed `pr_curve()` exact tie-averaged AP, Yang et al. (2019) DOI
    (`10.1016/j.cels.2019.03.012`), and Shiny injective CSV escaping,
    fit-parameter/empty-upload state invalidation, and explicit seed `42L`.
- **Quality Gates:** `632/632` `testthat` expectations passing (`0` fail, `0`
  warn, `0` skip); `-Wall -Wextra -Wpedantic -fsanitize=undefined
  -fno-sanitize-recover=all` compile clean with zero warnings and `632/632`
  UBSan passing; full `R CMD check --as-cran --no-manual` with vignette
  rebuilding: `0 ERRORs, 0 WARNINGs`.

### Wave 5 — Exact Fixed-Degree & Stratified Nulls, Joint Power, C99 & Integrity Hardening
- **Exact Stratified Convolution, Fixed-Degree Curveball MCMC & Signed Exact Tails (`src/sliding_cor.c`, `R/noisyr_adjacency.R`):**
  - Upgraded `noisyr_topset_stratified_c` to strip deterministic strata (`S_det`)
    and run exact shifted log-space DP convolution over stochastic strata
    (with an in-place $O(S_{\text{need}})$ Bernoulli fast path):
    - `within_target` 400-trial stratified null: `6/400 (1.50%)` global `p <= 0.05`,
      `0/400 (0.00%)` selections (down from `59/400 = 14.75%`).
    - `within_regulator` 400-trial transposed null: `3/400 (0.75%)` global
      `p <= 0.05`, `0/400 (0.00%)` selections.
  - Implemented `noisyr_curveball_null_c` backing `null.model = "degree_preserving"`
    with directed bipartite Curveball (in-place CSR + stamped markers +
    `exclude.self` + disjoint `+`/`-`) and undirected Fosdick et al. (2018)
    2-edge-swap MCMC (open-addressed 64-bit hash table with backward-shift
    deletion) paired with pooled Westfall-Young `max-Z` FWER calibration:
    - Undirected (`i + j <= 20`) and directed (`i + j <= 50`) threshold graphs:
      exact `global_p = 1.0000`, `K = 0`, `0` accepted swaps.
    - Pure uniform (`60` trials), 5-hot-target (`40` trials), Rasch logistic
      simultaneous hub (`60` trials), and weighted simultaneous hub (`40` trials):
      `2.5%–6.7%` global `p <= 0.05`, `0` false selections (`K > 0`), lag-1 MCMC
      autocorrelation `|acf| <= 0.013`.
    - Planted 60 edges + 5 hot targets (`10x`): `global_p = 0.0050`, `K = 62`,
      `F1 = 0.951` (`prec = 0.935`, `rec = 0.967`).
    - Exposed the exploratory Sinkhorn-Knopp expected-degree model separately as
      `null.model = "expected_degree"` (50 iterations + `max_marginal_residual`).
  - Rewrote exact signed hypergeometric upper-tail evaluation using exact
    `U`-conditioned factorization with O(1) log-ratio recurrences (at most 2
    `phyper` calls per `u`, dynamic buffer fallback for large spans, and
    IEEE-754 relative `-45.0` cutoff with zero absolute pruning):
    - Signed `N = 1000, k = 40`: `log_p = -190.848500502262` (`abs_err = 2.84e-14`,
      `exp(log_p) = 1.304816e-83`).
    - Exhaustive permutation enumeration (`R = 3, N = 5` unsigned/signed; `R = 2,
      N = 5` signed): max error `<= 5.55e-17`.
    - `10x` balanced signed `N = 10,000`: `1.023s` vs `14.4s` (`14.1x` speedup).
  - Added `calibration = c("exact", "joint", "permutation")` with full-universe
    null sampling (exact under `is.truncated = TRUE`) and `z.min = 0` default:
    - Across `200` trials/level (`20 x 50`, `40` planted edges): null FWER
      `0.025` (`0.000` `K > 0`); weak-signal detection `0.590 -> 0.760` at
      `d = 1.5`, selection power `0.635 -> 0.765` at `d = 2.0`, recall
      `0.572 -> 0.742` at `d = 2.5` and `0.774 -> 0.869` at `d = 3.0`.
  - Enforced the `J(0) = 0` Shell-CUSUM baseline, explicit `tie.policy =
    c("exclude", "include", "break")` with deterministic lexicographic ordering,
    strict `min.sign.agreement` & `eligible_n > 0` sign certification,
    order-invariant `+w`/`-w` duplicate resolution, rectangular unnamed matrix
    axis IDs, forced-symmetric matrix alignment, explicit `grn_universe`
    enforcement for stratified nulls, and full replay parity in `select_edges()`
    / `apply_edge_selection()`.
- **Target-Propensity-Stratified Regulator QC, Streaming & Multi-Omic Hardening (`src/sliding_cor.c`, `R/noisyr_adjacency_ext.R`):**
  - Added leave-one-regulator-out target-propensity stratification
    (`asin(sqrt(p_bg))` bins) to `calculate_regulator_reproducibility()` and
    C99 `noisyr_sparse_perm_null_c`:
    - `50` trials (20 hot targets @ 40%): `0/50` (`0.000/100`, down from
      `50/50 [80.2/100]`).
    - `30` trials (20 hot + 1 random regulator on remaining 980): `0/30` (down
      from `24/30`).
    - Planted power (`20` trials, `n.perm = 999`, 3 true TFs + 97 null amid 20
      hubs): `3.00/3` (`100%` TP), `0.150/97` FP.
    - `20,000 x 20,000 x 5` sparse regulator QC (`n.perm = 199`): `4.97s`,
      `VmHWM = 333.3 MB`.
  - Stripped explicit stored sparse zeros (`Matrix::drop0()`), added
    offset-centering + per-column max-abs scaling + exact Chan-Golub-LeVeque SS
    for `1e-14`/`1e12` precision, symmetrized cross-regulator null for exact
    replicate-order invariance, and split `mc_min_p` / `exact_min_p`.
  - Protected reserved `from`/`to`/`weight` columns in `read_grn_edges(...,
    keep.extra = TRUE)` with CSV type parsing, disabled positional fallback for
    recognized tool schemas, dropped invalid/blank `region_id` rows in
    `noisyr_adjacency_multiomic()`, vectorized `.dedup_edges_by_magnitude` /
    `.merge_dedup_edges` with geometric compaction (`2M`-row × 2 Parquet
    streaming: `10.93s` in `buffer` mode, `69.70s` in `exact` mode, identical
    `K = 552`), restored positional `seed` order in streaming wrappers, aligned
    named `groups`/`strata` in `split_cells_for_grn()`, restored caller
    `RNGkind()` in unseeded `infer_grn_replicates()`, and added `group.scope` in
    `split_spatial_blocks()`.
- **BAM/CIGAR/GTF, Counts/Containers, Docs & Shiny Hardening:**
  - Hardened `remove_noise_from_bams()` with pre-mkdir lexical + symlink path
    canonicalization, `.bai` sidecar overwrite protection, and transactional
    BAM+index backup/rollback; enforced SAMv1 end-only CIGAR clipping and full
    CIGAR validation without early-hit bypass; dropped blank GTF `gene_id`s.
  - Fixed C99 sliding Pearson/Euclidean under subnormals (`1e-310`) and
    near-overflow (`1.7e308`), enabled finite-partner averaging for locally
    constant/non-finite samples, fixed unattainable Quantile thresholds to `Inf`
    and per-sample `Density_based-No_normalisation` failure isolation, unified
    `cast_matrix_to_numeric()` `Inf` handling, forwarded `condition`/
    `threshold.scope` through pseudobulk, separated `counts` and `denoised`
    assays in `as_noisyr_sce()`, aligned `anndataR` calls to
    `as_AnnData()`/`write_h5ad()`, updated counts vignette DOIs, and modernized
    `inst/shiny/noisyR_app/app.R` (`expected_degree`, `calibration`, raw TSV
    download, newline CSV formula sanitization, stale-state invalidation).
  - Fixed tie-averaged `pr_curve()` in `analysis/grn_noise/R/adjacency_noise.R`
    and honest intervention/streaming benchmark labels in `run_validation_v2.R`.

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
