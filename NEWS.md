# noisyr 2.0.0.9000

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
