# *noisyR*: Enhancing biological signal in sequencing datasets by characterising random technical noise #

[![rstudio mirror downloads](http://cranlogs.r-pkg.org/badges/noisyr)](https://github.com/r-hub/cranlogs.app)
[![rstudio mirror downloads](http://cranlogs.r-pkg.org/badges/grand-total/noisyr)](https://github.com/r-hub/cranlogs.app)

<div style="text-align: justify"> 

High-throughput sequencing enables an unprecedented resolution in transcript quantification, at the cost of magnifying the impact of technical noise. The consistent reduction of random background noise to capture functionally meaningful biological signals is still challenging. Intrinsic sequencing variability introducing low-level expression variations can obscure patterns in downstream analyses.

The noisyR package comprises an end-to-end pipeline for quantifying and removing technical noise from HTS datasets. The three main pipeline steps are [i] similarity calculation across samples, [ii] noise quantification, and [iii] noise removal; each step can be finely tuned using hyperparameters; optimal, data-driven values for these parameters are also determined.

Publication (Nucleic Acids Research, June 2021): https://doi.org/10.1093/nar/gkab433

This project was presented at the UK Conference of Bioinformatics and Computational Biology on 29th September 2021. The slides can be found <a href="https://github.com/Core-Bioinformatics/noisyR/blob/master/slides/UKCBCB%20noisyR%20presentation%20Ilias%20Moutsopoulos.pdf" target="_blank">here</a>.

<img src="https://github.com/Core-Bioinformatics/noisyR/blob/master/docs/figures/workflow.png?raw=true" width="900">

*Workflow diagram of the **noisyr** pipeline*

## Similarity calculation across samples ##

Three approaches are available through `noisyr()`:

1. The **count matrix approach** (`noisyr_counts()`) uses dense count matrices, sparse `Matrix` (`dgCMatrix`), `DelayedMatrix`, `SummarizedExperiment` / `SingleCellExperiment` (`SpatialExperiment`), or `Seurat` v4/v5 objects (with sparse- and delayed-native `pseudobulk_aggregate()`, multi-donor/condition/cell-type `pseudobulk_hierarchy()` with precision weights and replication provenance, split-layer validation, `within_condition` filtering for condition-exclusive genes, and `as_noisyr_sce()` / `export_noisyr_anndata()` H5AD round-trip). Choosing from >45 similarity metrics (with compiled C99 acceleration for shift-scaled Pearson, incremental Spearman, and 10 probability distances/similarities with bounded `1 / (1 + d)` conversion), users obtain either adjusted matrices or raw-count feature masks (`output = "filter"` / `filter.only = TRUE`, `return.details = TRUE`).
2. The **transcript approach** (`noisyr_transcript()`) uses BAM alignment files with checked SAMv1 CIGAR-aware base coverage (`M/=/X` sequenced-base coverage by default, `N` intron skips, optional `include.deletions`), T16 reduced-region interval-sweep scanning, and single-pass duplicate-free atomic BAM filtering (or feature-list output via `write.bams = FALSE`).
3. The **GRN adjacency approach** (`noisyr_adjacency()`, `fit_noisyr_adjacency()` / `select_edges()`, `noisyr_adjacency_streaming()`, lossless `noisyr_adjacency_multiomic()`) extends reproducibility thresholding to weighted, signed (`weight.mode = "signed"`), and multi-omic TF-region-gene networks (dense matrices, sparse `Matrix`, edge lists, or column-projected Arrow Parquet / gzipped streams via `read_grn_edges()`) inferred across disjoint, stratified donor-grouped (`split_cells_for_grn()`, `split_hierarchical_folds()`), or buffered / leave-one-slide-out spatial-block (`split_spatial_blocks()`) folds (`infer_grn_replicates()`). By default, `calculate_edge_topset()` evaluates universal geometric-grid local-shell and cumulative top-set overlap with exact log-space discrete hypergeometric / signed multivariate-hypergeometric p-values (including exact complementary DP and lattice-aware Lugannani-Rice saddlepoint tails), FWER calibration (`calibration = "exact"`, `"joint"`, or `"permutation"`), and structure-conditioned nulls (`exchangeable`, `within_target`, `within_regulator`, nested multi-shell Curveball / 2-edge-swap `degree_preserving`, and exploratory `expected_degree`), complemented by sparse-native degree-matched regulator-identity permutation QC (`calculate_regulator_reproducibility()` with optional exact Besag-Clifford `adaptive.perm = TRUE`).

The output formats correspond to the inputs: a denoised count matrix / annotated container, denoised BAM files / filtered feature table, or a `noisyr_adjacency_result` with calibrated edge count `K`, edge-level replicate annotations (`support_n`, `eligible_n`, `replicate_support`, `rank_median`, `rank_iqr`), and rank-level shell context (`rank_shell_excess`).

Main functions: *calculate_expression_similarity_counts()*, *calculate_expression_similarity_transcript()*, *noisyr_adjacency()*, *noisyr_adjacency_streaming()*

Supporting functions: *get_methods_correlation_distance()*, *optimise_window_length()*, *calculate_expression_profile()*, *pseudobulk_aggregate()*, *pseudobulk_hierarchy()*, *as_noisyr_sce()*, *export_noisyr_anndata()*, *split_cells_for_grn()*, *split_hierarchical_folds()*, *split_spatial_blocks()*, *infer_grn_replicates()*, *read_grn_edges()*, *calculate_edge_topset()*, *calculate_edge_concordance()*, *calculate_regulator_reproducibility()*

Input preparation functions: *cast_matrix_to_numeric()*, *cast_gtf_to_genes()* 

## Noise quantification ##

The noise quantification step uses the expression-similarity relation calculated in step i to determine the noise threshold, representing the level below which the gene expression is considered noisy.

For example, if a similarity threshold is used as input then the corresponding expression from a (smoothed) expression-similarity line plot is selected as the noise threshold for each sample. The shape of the distribution can vary across experiments; we provide functionality for different thresholds and recommend the choice of the one that results in the lowest variance in the noise thresholds across samples. 

Options for smoothing, or summarising the observations in a box plot and selecting the minimum abundance for which the interquartile range (or median, or 5-95% range) is consistently above the similarity threshold are also available. As a general rule (due to the number of observations), we recommend using the smoothing with the count matrix approach, and the boxplot representation with the transcript option.

<img src="https://github.com/Core-Bioinformatics/noisyR/blob/master/docs/figures/PCC_abn.png?raw=true" width="900">

*Indicative plots of the Pearson correlation calculated on windows of increasing average abundance for the count matrix-based noise removal approach (left) and per exon for the transcript-based noise removal approach (right).*

Main function: *calculate_noise_threshold()* (precomputed curve split: *calculate_noise_threshold_curves()* and *noise_thresholds_from_curves()*) 

Supporting functions: *get_methods_calculate_noise_threshold()*, *calculate_first_minimum_density()*

Visualisation functions: *plot_expression_similarity()*, *calculate_noise_threshold_method_statistics()* 

## Noise removal ##

The third step uses the noise threshold calculated in step ii to remove noise from the count matrix or BAM files. 

* For the count matrix approach, genes whose expression is below the noise thresholds for every sample are removed and the average noise threshold is calculated and added to every entry. This ensures that the fold-changes observed by downstream analyses are not biased by low expression, while still preserving the structure and relative expression levels in the data. 
* For the transcript approach, genes are removed from the BAM files if the expression of all their exons is below the noise thresholds for every sample. The removal is done at gene level to avoid scenarios that are not biologically possible.

Main functions: *remove_noise_from_matrix()*, *remove_noise_from_bams()*

## Interactive app ##

`run_noisyr_app()` opens a Shiny app for the count matrix and GRN adjacency approaches (needs the *shiny*, *bslib* and *plotly* packages):

1. **Data**: upload a count matrix (CSV/TSV) or use simulated data; library sizes and expression distributions.
2. **Similarity**: choose the similarity measure, window length and step; plot the similarity of each sliding window against expression for every sample; optionally search for a stable window length.
3. **Threshold**: pick a method and move the similarity threshold slider. The thresholds update instantly, because the costly part (loess fits, boxplot bins, densities) is computed once per method with *calculate_noise_threshold_curves()* and read off with *noise_thresholds_from_curves()*. A heatmap compares the coefficient of variation of the thresholds across all methods and similarity thresholds; clicking a cell selects that method and threshold.
4. **Denoise**: choose the removal options, see how many genes are kept, and download the denoised matrix plus an R script that reproduces the analysis.
5. **GRN Adjacency**: upload 2+ replicate edge lists (CSV/TSV/gz, plus an optional full-data network) or run the built-in simulated signed directed GRN demo, explore geometric-grid top-set overlap or concordance curves with instant threshold / auto-calibration controls (`adjacency_edges_from_curves()`), check `K = 0` no-crossing and high-Jaccard overlap alerts, and download spreadsheet-safe denoised edges plus a self-contained reproducible R script.

## Performance ##

Version 1.2.0 gives the same results as 1.1.0 with less computation (20,000 genes x 12 samples, default parameters; `inst/benchmarks/benchmark_counts.R`):

| step | 1.1.0 | 1.2.0 | speed-up |
|---|---|---|---|
| similarity, Pearson | 2.07 s | 0.66 s | 3.1x |
| similarity, Pearson, `n.cores = 4` | 1.93 s | 0.26 s | 7.5x |
| similarity, Spearman | 12.8 s | 7.1 s | 1.8x |
| similarity, Euclidean distance | 4.19 s | 0.94 s | 4.5x |
| method statistics (9 thresholds x 10 methods) | 22.0 s | 0.39 s | 56x |
| *optimise_window_length()* (5,000 genes) | 8.8 s | 2.8 s | 3.1x |

Transcript approach, on simulated data (2,000 exons, 4 BAM files of 400,000 reads; `inst/benchmarks/benchmark_transcript.R`):

| step | 1.1.0 | 1.2.0 | speed-up |
|---|---|---|---|
| similarity, sequential | 128.3 s | 4.3 s | 30x |
| similarity, `ncores = 4` | 36.4 s | 3.0 s | 12x |
| *cast_gtf_to_genes()*, 200,000 lines | 5.7 s | 1.0 s | 5.5x |
| *filter_genes_transcript()*, 20,000 genes / 200,000 exons | 18.1 s | 0.03 s | 550x |

## Required packages ##

### CRAN (use *install.packages()*) ###
* utils
* stats
* grDevices
* parallel
* tibble
* dplyr
* magrittr
* ggplot2
* philentropy

### Bioconductor (use *BiocManager::install()*) ###
* S4Vectors
* IRanges
* GenomicRanges
* Rsamtools

</div>
