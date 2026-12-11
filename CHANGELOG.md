# Changelog

All notable changes on the **noisyR v2** development branch (`v2`) are documented
here. Concise package release notes for R / `pkgdown` are also maintained in
[NEWS.md](NEWS.md).

## Unreleased (`v2` — `2.0.0.9000`)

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
