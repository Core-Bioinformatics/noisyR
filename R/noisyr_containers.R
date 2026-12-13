# Internal helper: canonicalise any Matrix::sparseMatrix (including symmetric dsCMatrix,
# triangular dtCMatrix, or triplet dgTMatrix) into a general dgCMatrix with explicit
# finite-value policy matching dense matrices (fixes B3 / R3).
.canonicalize_sparse_dgC <- function(x, na.policy = c("zero", "error")) {
  na.policy <- base::match.arg(na.policy)
  if (!base::requireNamespace("Matrix", quietly = TRUE)) {
    base::stop("Package 'Matrix' is required to process sparse matrices")
  }
  # Convert pattern (nsparseMatrix) and logical (lsparseMatrix) first so @x always exists
  m <- if (!base::inherits(x, "dMatrix")) methods::as(x, "dMatrix") else x
  m <- methods::as(methods::as(m, "generalMatrix"), "CsparseMatrix")
  bad <- !base::is.finite(m@x)
  if (base::any(bad)) {
    if (na.policy == "error") {
      base::stop("Sparse matrix contains ", base::sum(bad), " NA/non-finite entries (na.policy = 'error')")
    }
    base::warning("Count matrix contains non-finite values: converted to 0.")
    m@x[bad] <- 0
  }
  # Always drop explicitly stored zeros so diff(m@p) reflects mathematical nonzeros (fixes R3!)
  Matrix::drop0(m)
}

# Internal helper: extract a 2D counts matrix (genes x observations) from raw matrices,
# sparse Matrices, DelayedMatrix, Bioconductor containers, or Seurat v4/v5 objects
# without forcing densification and without silent split-layer cell loss (fixes B1 / B4).
.extract_counts_matrix <- function(
  x,
  assay = "counts",
  layer = NULL,
  layer.policy = c("error", "join")
) {
  layer.policy <- base::match.arg(layer.policy)
  if (base::is.matrix(x) || base::inherits(x, "Matrix") || base::inherits(x, "DelayedArray")) {
    return(x)
  }
  if (base::is.data.frame(x)) {
    return(noisyr::cast_matrix_to_numeric(x))
  }
  if (base::inherits(x, "SummarizedExperiment")) {
    if (!base::requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      base::stop("Package 'SummarizedExperiment' is required for SummarizedExperiment/SingleCellExperiment inputs")
    }
    anames <- SummarizedExperiment::assayNames(x)
    if (base::is.null(assay) || !(assay %in% anames)) {
      if (base::length(anames) == 0L) {
        return(SummarizedExperiment::assay(x, 1L))
      }
      if (!base::is.null(assay) && !(assay %in% anames)) {
        base::stop("Assay '", assay, "' not found; available assays: ", base::paste(anames, collapse = ", "))
      }
      assay <- anames[1L]
    }
    return(SummarizedExperiment::assay(x, assay))
  }
  if (base::inherits(x, "Seurat")) {
    if (!base::requireNamespace("SeuratObject", quietly = TRUE)) {
      base::stop("Package 'SeuratObject' is required for Seurat inputs")
    }
    avail.assays <- SeuratObject::Assays(x)
    def.assay <- SeuratObject::DefaultAssay(x)
    if (!base::is.null(layer)) {
      use.assay <- if (base::is.null(assay) || !(assay %in% avail.assays)) def.assay else assay
      use.layer <- layer
    } else if (!base::is.null(assay) && assay %in% avail.assays) {
      use.assay <- assay
      use.layer <- "counts"
    } else {
      use.assay <- def.assay
      use.layer <- if (!base::is.null(assay)) assay else "counts"
    }

    all.layers <- base::tryCatch(
      SeuratObject::Layers(x, assay = use.assay),
      error = function(e) base::character(0)
    )
    split.pattern <- base::paste0("^", base::gsub("([][{}()+*^$.|\\\\?])", "\\\\\\1", use.layer), "\\.")
    split.layers <- all.layers[base::grepl(split.pattern, all.layers)]
    has.exact <- use.layer %in% all.layers

    if (!has.exact && base::length(split.layers) > 0L) {
      if (layer.policy == "error") {
        base::stop(
          "Seurat assay '", use.assay, "' contains split layers matching '", use.layer,
          "' (", base::paste(split.layers, collapse = ", "), "). ",
          "Call SeuratObject::JoinLayers(x, assay = '", use.assay,
          "') first or set layer.policy = 'join' to avoid silent cell loss."
        )
      }
      x <- SeuratObject::JoinLayers(x, assay = use.assay)
    }

    mat <- base::tryCatch(
      SeuratObject::LayerData(x, assay = use.assay, layer = use.layer),
      error = function(e) SeuratObject::GetAssayData(x, assay = use.assay, slot = use.layer)
    )

    exp.cells <- base::colnames(x)
    if (base::ncol(mat) != base::ncol(x)) {
      if (layer.policy == "join" && base::length(split.layers) > 0L) {
        x <- SeuratObject::JoinLayers(x, assay = use.assay)
        mat <- SeuratObject::LayerData(x, assay = use.assay, layer = use.layer)
      }
      if (base::ncol(mat) != base::ncol(x)) {
        base::stop(
          "Extracted Seurat layer '", use.layer, "' from assay '", use.assay,
          "' has ", base::ncol(mat), " cells but Seurat object has ", base::ncol(x),
          " cells (refusing silent cell loss)."
        )
      }
    }
    if (!base::is.null(exp.cells) && !base::is.null(base::colnames(mat)) &&
        !base::identical(base::colnames(mat), exp.cells)) {
      if (!base::setequal(base::colnames(mat), exp.cells)) {
        base::stop("Extracted Seurat layer cell IDs do not match colnames(x)")
      }
      mat <- mat[, exp.cells, drop = FALSE]
    }
    return(mat)
  }
  base::stop("Unsupported input class for counts pipeline: ", base::paste(base::class(x), collapse = "/"))
}

# Internal helper: extract sample/group column from container colData/meta.data if given
# as column name, and strictly align named vectors against matrix cell names (fixes B2).
.resolve_cell_vector <- function(x, vec, arg.name, cell.names = NULL) {
  if (base::is.null(vec)) return(NULL)
  if (base::is.character(vec) && base::length(vec) == 1L) {
    if (base::inherits(x, "SummarizedExperiment")) {
      cd <- SummarizedExperiment::colData(x)
      if (!(vec %in% base::colnames(cd))) {
        base::stop("Column '", vec, "' not found in colData (", arg.name, ")")
      }
      return(base::as.vector(cd[[vec]]))
    }
    if (base::inherits(x, "Seurat")) {
      md <- x[[]]
      if (!(vec %in% base::colnames(md))) {
        base::stop("Column '", vec, "' not found in Seurat meta.data (", arg.name, ")")
      }
      out <- base::as.vector(md[[vec]])
      if (!base::is.null(base::rownames(md)) && !base::is.null(cell.names) &&
          !base::identical(base::rownames(md), cell.names)) {
        if (!base::setequal(base::rownames(md), cell.names)) {
          base::stop("Seurat meta.data rownames do not match cell IDs for ", arg.name)
        }
        out <- out[base::match(cell.names, base::rownames(md))]
      }
      return(out)
    }
  }
  vec.nms <- base::names(vec)
  if (!base::is.null(vec.nms)) {
    if (base::anyNA(vec.nms) || base::any(!base::nzchar(vec.nms)) || base::anyDuplicated(vec.nms)) {
      base::stop("Named ", arg.name, " vector must have unique non-empty cell names")
    }
    if (base::is.null(cell.names)) {
      base::stop("Named ", arg.name, " vector cannot be aligned because input has no colnames")
    }
    if (base::length(vec.nms) != base::length(cell.names) || !base::setequal(vec.nms, cell.names)) {
      base::stop("Names of ", arg.name, " do not match colnames(x) exactly (refusing positional fallback)")
    }
    vec <- base::unname(vec[cell.names])
  }
  vec
}

#' Aggregate single-cell or spatial counts into sparse- and delayed-native pseudobulk matrices
#' @description Sums feature counts across cells belonging to each biological
#' sample / donor / spatial niche using sparse matrix multiplication
#' (\code{counts \%*\% indicator}) or blockwise \code{DelayedArray} reads, avoiding
#' densification of large single-cell matrices. Supports dense matrices, sparse
#' \code{Matrix} (\code{dgCMatrix}, \code{dsCMatrix}, etc.), \code{DelayedMatrix},
#' \code{SummarizedExperiment}, \code{SingleCellExperiment} (including
#' \code{SpatialExperiment}), and \code{Seurat} v4/v5 objects.
#' Named \code{sample.id} and \code{group.by} vectors are strictly aligned by cell
#' name rather than consumed positionally.
#' @param x genes-by-cells count matrix, \code{DelayedMatrix}, or Bioconductor/Seurat container
#' @param sample.id vector of biological sample / donor / section IDs (length
#' \code{ncol(x)}, aligned by name if named), or a column name in \code{colData(x)} / \code{meta.data}
#' @param group.by optional vector (or metadata column name) of cell types,
#' clusters, or spatial niches; when supplied, returns a named list of
#' pseudobulk matrices (one per group)
#' @param assay assay name to extract from containers; default \code{"counts"}
#' (for \code{Seurat} v5 objects, selects either a named assay or, when \code{layer = NULL},
#' a layer on \code{DefaultAssay(x)})
#' @param min.cells minimum number of cells required for a pseudobulk column to
#' be retained; default \code{10L}
#' @param layer optional explicit \code{Seurat} v5 layer name (e.g. \code{"counts"});
#' keeps assay selection and layer selection cleanly separated
#' @param layer.policy how to handle split \code{Seurat} v5 layers matching \code{layer}:
#' \code{"error"} (default, refuses silent cell loss and prompts \code{JoinLayers()}) or
#' \code{"join"} (joins matching split layers and verifies all cells are preserved)
#' @param na.policy missing/non-finite entry handling across dense, sparse, and delayed
#' representations: \code{"zero"} (default, treats NA/non-finite as 0 identically across
#' all storage classes) or \code{"error"} (raises an error if any non-finite value is present)
#' @return If \code{group.by} is \code{NULL}, a numeric matrix (genes x samples)
#' with attribute \code{"n.cells"}. If \code{group.by} is supplied, a named list
#' of per-group pseudobulk matrices (groups with fewer than 2 retained samples
#' are omitted with a message).
#' @seealso \code{\link{noisyr_counts}}
#' @export
#' @examples
#' set.seed(1)
#' sc <- matrix(stats::rpois(50 * 60, lambda = 2), nrow = 50, ncol = 60,
#'              dimnames = list(paste0("G", 1:50), paste0("C", 1:60)))
#' samples <- rep(paste0("Donor", 1:4), each = 15)
#' pb <- pseudobulk_aggregate(sc, sample.id = samples, min.cells = 5)
#' dim(pb)
pseudobulk_aggregate <- function(
  x,
  sample.id,
  group.by = NULL,
  assay = "counts",
  min.cells = 10L,
  layer = NULL,
  layer.policy = c("error", "join"),
  na.policy = c("zero", "error")
) {
  layer.policy <- base::match.arg(layer.policy)
  na.policy <- base::match.arg(na.policy)
  mat <- .extract_counts_matrix(x, assay = assay, layer = layer, layer.policy = layer.policy)
  cell.names <- base::colnames(mat)
  s.vec <- .resolve_cell_vector(x, sample.id, "sample.id", cell.names = cell.names)
  g.vec <- .resolve_cell_vector(x, group.by, "group.by", cell.names = cell.names)
  n.cells <- base::ncol(mat)
  if (base::length(s.vec) != n.cells) {
    base::stop("sample.id length (", base::length(s.vec), ") must match ncol(x) (", n.cells, ")")
  }
  mc.num <- base::suppressWarnings(base::as.double(min.cells))
  if (base::length(mc.num) != 1L || !base::is.finite(mc.num) || mc.num < 1 ||
      base::abs(mc.num - base::round(mc.num)) > 1e-8) {
    base::stop("min.cells must be a single finite integer >= 1")
  }
  min.cells <- base::as.integer(base::round(mc.num))

  agg_one <- function(sub.mat, sub.s) {
    ok <- !base::is.na(sub.s)
    if (!base::all(ok)) {
      sub.mat <- sub.mat[, ok, drop = FALSE]
      sub.s <- sub.s[ok]
    }
    if (base::ncol(sub.mat) == 0L) {
      return(base::matrix(0, nrow = base::nrow(sub.mat), ncol = 0L,
                          dimnames = base::list(base::rownames(sub.mat), base::character(0))))
    }
    f <- base::factor(base::as.character(sub.s))
    counts.per <- base::tabulate(f, nbins = base::nlevels(f))
    keep.lvls <- base::which(counts.per >= min.cells)
    if (base::length(keep.lvls) == 0L) {
      return(base::matrix(0, nrow = base::nrow(sub.mat), ncol = 0L,
                          dimnames = base::list(base::rownames(sub.mat), base::character(0))))
    }
    keep.names <- base::levels(f)[keep.lvls]
    cell.keep <- base::as.integer(f) %in% keep.lvls
    sub.mat <- sub.mat[, cell.keep, drop = FALSE]
    f.sub <- base::factor(base::as.character(sub.s[cell.keep]), levels = keep.names)
    cell.counts <- base::tabulate(f.sub, nbins = base::length(keep.names))
    base::names(cell.counts) <- keep.names
    n.grp <- base::length(keep.names)
    n.feat <- base::nrow(sub.mat)

    if (base::inherits(sub.mat, "DelayedArray") && base::requireNamespace("DelayedArray", quietly = TRUE)) {
      # Genuine blockwise column sweep avoiding full DelayedArray materialisation (B4)
      pb <- base::matrix(0, nrow = n.feat, ncol = n.grp)
      grid <- DelayedArray::colAutoGrid(sub.mat)
      f.int <- base::as.integer(f.sub)
      for (b in base::seq_along(grid)) {
        vp <- grid[[b]]
        blk <- DelayedArray::read_block(sub.mat, vp)
        col.rng <- base::seq.int(DelayedArray::start(vp)[2L], DelayedArray::end(vp)[2L])
        blk.f <- f.int[col.rng]
        if (base::inherits(blk, "sparseMatrix")) {
          blk <- .canonicalize_sparse_dgC(blk, na.policy = na.policy)
          G.b <- Matrix::sparseMatrix(
            i = base::seq_along(blk.f), j = blk.f, x = 1,
            dims = base::c(base::length(blk.f), n.grp)
          )
          pb <- pb + base::as.matrix(blk %*% G.b)
        } else {
          blk.m <- base::as.matrix(blk)
          bad <- !base::is.finite(blk.m)
          if (base::any(bad)) {
            if (na.policy == "error") base::stop("DelayedArray block contains NA/non-finite entries")
            blk.m[bad] <- 0
          }
          for (k in base::unique(blk.f)) {
            pb[, k] <- pb[, k] + base::rowSums(blk.m[, blk.f == k, drop = FALSE])
          }
        }
      }
    } else if (base::inherits(sub.mat, "sparseMatrix") && base::requireNamespace("Matrix", quietly = TRUE)) {
      sm <- .canonicalize_sparse_dgC(sub.mat, na.policy = na.policy)
      G <- Matrix::sparseMatrix(
        i = base::seq_len(base::ncol(sm)),
        j = base::as.integer(f.sub),
        x = 1,
        dims = base::c(base::ncol(sm), n.grp)
      )
      pb <- base::as.matrix(sm %*% G)
    } else {
      dm <- base::as.matrix(sub.mat)
      bad <- !base::is.finite(dm)
      if (base::any(bad)) {
        if (na.policy == "error") {
          base::stop("Expression matrix contains ", base::sum(bad), " NA/non-finite entries (na.policy = 'error')")
        }
        dm[bad] <- 0
      }
      pb <- base::matrix(0, nrow = n.feat, ncol = n.grp)
      idx.by <- base::split(base::seq_len(base::ncol(dm)), f.sub)
      for (k in base::seq_along(keep.names)) {
        pb[, k] <- base::rowSums(dm[, idx.by[[k]], drop = FALSE])
      }
    }
    base::rownames(pb) <- base::rownames(sub.mat)
    base::colnames(pb) <- keep.names
    base::attr(pb, "n.cells") <- cell.counts
    pb
  }

  if (base::is.null(g.vec)) {
    return(agg_one(mat, s.vec))
  }
  if (base::length(g.vec) != n.cells) {
    base::stop("group.by length (", base::length(g.vec), ") must match ncol(x) (", n.cells, ")")
  }
  ok.g <- !base::is.na(g.vec)
  grp.chr <- base::as.character(g.vec[ok.g])
  grp.lvls <- base::unique(grp.chr)
  out <- base::list()
  for (gl in grp.lvls) {
    idx <- base::which(ok.g)[grp.chr == gl]
    pb.g <- agg_one(mat[, idx, drop = FALSE], s.vec[idx])
    if (base::ncol(pb.g) >= 2L) {
      out[[gl]] <- pb.g
    } else {
      base::message("Skipping group '", gl, "' (< 2 pseudobulk samples with >= ", min.cells, " cells)")
    }
  }
  out
}

#' Hierarchical multi-donor pseudobulk aggregation with precision & provenance metadata
#' @description Aggregates single-cell or spatial counts into donor-aware
#' pseudobulk units preserving \code{donor.id}, optional \code{condition},
#' \code{cell.type}, and \code{batch} metadata, per-unit cell counts
#' (\code{n_cells}), library sizes (\code{library_size}), cell-count-based
#' heuristic weights (\code{precision_weight = n_cells / mean(n_cells)},
#' \code{variance_factor = 1 / n_cells}; note these reflect relative cell counts
#' rather than empirically estimated gene-wise dispersion or donor variance),
#' explicit cell-exclusion accounting, and stratum-level biological replication
#' diagnostics distinguishing multi-donor biological replication from
#' partial-replication, unreplicated-strata, or single-donor technical profiling.
#' Supports dense matrices, sparse \code{Matrix}, \code{DelayedMatrix},
#' \code{SummarizedExperiment}, \code{SingleCellExperiment}, and \code{Seurat}
#' v4/v5 objects via \code{\link{pseudobulk_aggregate}}.
#' @param x genes-by-cells count matrix, \code{DelayedMatrix}, or Bioconductor/Seurat container
#' @param donor.id biological donor/sample ID vector (length \code{ncol(x)}, aligned
#' by name if named) or column name in \code{colData(x)} / \code{meta.data}
#' @param condition optional experimental condition vector or metadata column name
#' @param cell.type optional cell-type/cluster/niche vector or metadata column name
#' @param batch optional technical batch vector or metadata column name
#' @param assay assay name to extract from containers; default \code{"counts"}
#' @param min.cells minimum cells per pseudobulk unit; default \code{10L}
#' @param layer optional explicit \code{Seurat} v5 layer name
#' @param layer.policy split \code{Seurat} v5 layer policy: \code{"error"} (default) or \code{"join"}
#' @param na.policy missing/non-finite entry handling: \code{"zero"} (default) or \code{"error"}
#' @return An object of class \code{noisyr_pseudobulk_hierarchy} with slots
#' \code{counts}, \code{sample_meta}, \code{by_cell_type}, \code{strata_summary},
#' \code{replication_level} (\code{"biological_donor"},
#' \code{"partial_biological_replication"}, \code{"unreplicated_strata"},
#' \code{"single_donor_only"}, or \code{"empty"}), \code{n_donors},
#' \code{n_strata_total}, \code{n_strata_replicated}, \code{n_cells_input},
#' \code{n_cells_dropped_metadata}, \code{n_cells_dropped_min_cells},
#' \code{n_cells_retained}, \code{n_units_retained}, \code{n_units_dropped},
#' and \code{min_cells}.
#' @seealso \code{\link{pseudobulk_aggregate}}, \code{\link{noisyr_counts}},
#' \code{\link{split_hierarchical_folds}}
#' @export
#' @examples
#' set.seed(1)
#' sc <- matrix(stats::rpois(40 * 120, lambda = 3), nrow = 40, ncol = 120,
#'              dimnames = list(paste0("G", 1:40), paste0("C", 1:120)))
#' donor <- rep(paste0("D", 1:4), each = 30)
#' ctype <- rep(rep(c("T", "Mono"), each = 15), 4)
#' cond <- rep(c("Ctrl", "Ctrl", "Stim", "Stim"), each = 30)
#' h <- pseudobulk_hierarchy(sc, donor.id = donor, condition = cond, cell.type = ctype, min.cells = 5)
#' h$strata_summary
pseudobulk_hierarchy <- function(
  x,
  donor.id,
  condition = NULL,
  cell.type = NULL,
  batch = NULL,
  assay = "counts",
  min.cells = 10L,
  layer = NULL,
  layer.policy = c("error", "join"),
  na.policy = c("zero", "error")
) {
  layer.policy <- base::match.arg(layer.policy)
  na.policy <- base::match.arg(na.policy)
  mat <- .extract_counts_matrix(x, assay = assay, layer = layer, layer.policy = layer.policy)
  cell.names <- base::colnames(mat)
  n.cells <- base::ncol(mat)

  d.vec <- .resolve_cell_vector(x, donor.id, "donor.id", cell.names = cell.names)
  c.vec <- .resolve_cell_vector(x, condition, "condition", cell.names = cell.names)
  ct.vec <- .resolve_cell_vector(x, cell.type, "cell.type", cell.names = cell.names)
  b.vec <- .resolve_cell_vector(x, batch, "batch", cell.names = cell.names)

  if (base::is.null(d.vec) || base::length(d.vec) != n.cells) {
    base::stop("donor.id length (", base::length(d.vec), ") must match ncol(x) (", n.cells, ")")
  }
  if (!base::is.null(c.vec) && base::length(c.vec) != n.cells) {
    base::stop("condition length (", base::length(c.vec), ") must match ncol(x) (", n.cells, ")")
  }
  if (!base::is.null(ct.vec) && base::length(ct.vec) != n.cells) {
    base::stop("cell.type length (", base::length(ct.vec), ") must match ncol(x) (", n.cells, ")")
  }
  if (!base::is.null(b.vec) && base::length(b.vec) != n.cells) {
    base::stop("batch length (", base::length(b.vec), ") must match ncol(x) (", n.cells, ")")
  }
  mc.num <- base::suppressWarnings(base::as.double(min.cells))
  if (base::length(mc.num) != 1L || !base::is.finite(mc.num) || mc.num < 1 ||
      base::abs(mc.num - base::round(mc.num)) > 1e-8) {
    base::stop("min.cells must be a single finite integer >= 1")
  }
  min.cells <- base::as.integer(base::round(mc.num))

  ok <- !base::is.na(d.vec) & base::nzchar(base::trimws(base::as.character(d.vec)))
  if (!base::is.null(c.vec)) ok <- ok & !base::is.na(c.vec) & base::nzchar(base::trimws(base::as.character(c.vec)))
  if (!base::is.null(ct.vec)) ok <- ok & !base::is.na(ct.vec) & base::nzchar(base::trimws(base::as.character(ct.vec)))
  if (!base::is.null(b.vec)) ok <- ok & !base::is.na(b.vec) & base::nzchar(base::trimws(base::as.character(b.vec)))
  n.cells.drop.meta <- base::as.integer(base::sum(!ok))
  if (!base::any(ok)) {
    base::stop("No cells have complete non-NA donor/hierarchy metadata")
  }

  d.ok <- base::as.character(d.vec[ok])
  c.ok <- if (!base::is.null(c.vec)) base::as.character(c.vec[ok]) else base::rep(NA_character_, base::sum(ok))
  ct.ok <- if (!base::is.null(ct.vec)) base::as.character(ct.vec[ok]) else base::rep(NA_character_, base::sum(ok))
  b.ok <- if (!base::is.null(b.vec)) base::as.character(b.vec[ok]) else base::rep(NA_character_, base::sum(ok))

  # Build collision-free bijective unit keys preserving every hierarchy factor
  unit.key <- base::paste0(base::nchar(d.ok), "\x1f", d.ok)
  if (!base::is.null(c.vec)) unit.key <- base::paste0(unit.key, "\x1e", base::nchar(c.ok), "\x1f", c.ok)
  if (!base::is.null(ct.vec)) unit.key <- base::paste0(unit.key, "\x1e", base::nchar(ct.ok), "\x1f", ct.ok)
  if (!base::is.null(b.vec)) unit.key <- base::paste0(unit.key, "\x1e", base::nchar(b.ok), "\x1f", b.ok)

  u.keys <- base::unique(unit.key)
  first.pos <- base::match(u.keys, unit.key)
  u.donor <- d.ok[first.pos]
  u.cond  <- c.ok[first.pos]
  u.ct    <- ct.ok[first.pos]
  u.batch <- b.ok[first.pos]

  # Human-readable unique pseudobulk IDs mapped 1-to-1 with bijective keys
  lbl.parts <- base::list()
  if (!base::is.null(ct.vec)) lbl.parts[[base::length(lbl.parts) + 1L]] <- u.ct
  lbl.parts[[base::length(lbl.parts) + 1L]] <- u.donor
  if (!base::is.null(c.vec)) lbl.parts[[base::length(lbl.parts) + 1L]] <- u.cond
  if (!base::is.null(b.vec)) lbl.parts[[base::length(lbl.parts) + 1L]] <- u.batch
  u.labels <- base::make.unique(base::do.call(base::paste, base::c(lbl.parts, base::list(sep = "__"))), sep = "_")
  cell.unit.lbl <- u.labels[base::match(unit.key, u.keys)]

  pb.mat <- pseudobulk_aggregate(
    mat[, ok, drop = FALSE],
    sample.id = cell.unit.lbl,
    min.cells = min.cells,
    na.policy = na.policy
  )
  kept.ids <- base::colnames(pb.mat)
  n.dropped <- base::length(u.labels) - base::length(kept.ids)
  kept.idx <- base::match(kept.ids, u.labels)

  nc.vec <- if (base::length(kept.ids) > 0L) base::as.integer(base::attr(pb.mat, "n.cells")[kept.ids]) else base::integer(0)
  lib.vec <- if (base::length(kept.ids) > 0L) base::as.numeric(base::colSums(pb.mat)) else base::numeric(0)
  prec.w <- if (base::length(nc.vec) > 0L && base::mean(nc.vec) > 0) nc.vec / base::mean(nc.vec) else base::numeric(0)
  var.f <- if (base::length(nc.vec) > 0L) 1 / base::as.double(nc.vec) else base::numeric(0)

  meta.tbl <- tibble::tibble(
    pseudobulk_id = kept.ids,
    donor_id = u.donor[kept.idx],
    condition = u.cond[kept.idx],
    cell_type = u.ct[kept.idx],
    batch = u.batch[kept.idx],
    n_cells = nc.vec,
    library_size = lib.vec,
    precision_weight = prec.w,
    variance_factor = var.f
  )

  # Summarize biological replication across each (cell_type, condition) stratum
  if (base::nrow(meta.tbl) > 0L) {
    st.ct <- base::ifelse(base::is.na(meta.tbl$cell_type), "<all>", meta.tbl$cell_type)
    st.cd <- base::ifelse(base::is.na(meta.tbl$condition), "<all>", meta.tbl$condition)
    st.key <- base::paste0(base::nchar(st.ct), "\x1f", st.ct, "\x1e", st.cd)
    u.st <- base::unique(st.key)
    st.rows <- base::lapply(u.st, function(sk) {
      idx <- base::which(st.key == sk)
      nd <- base::length(base::unique(meta.tbl$donor_id[idx]))
      tibble::tibble(
        cell_type = st.ct[idx[1L]],
        condition = st.cd[idx[1L]],
        n_donors = nd,
        n_units = base::length(idx),
        min_cells = base::min(meta.tbl$n_cells[idx]),
        median_cells = stats::median(meta.tbl$n_cells[idx]),
        total_cells = base::sum(meta.tbl$n_cells[idx]),
        biological_replication_ok = nd >= 2L
      )
    })
    strata.tbl <- dplyr::bind_rows(st.rows)
  } else {
    strata.tbl <- tibble::tibble(
      cell_type = base::character(0), condition = base::character(0),
      n_donors = base::integer(0), n_units = base::integer(0),
      min_cells = base::integer(0), median_cells = base::numeric(0),
      total_cells = base::integer(0), biological_replication_ok = base::logical(0)
    )
  }

  by.ct <- NULL
  if (!base::is.null(ct.vec) && base::nrow(meta.tbl) > 0L) {
    by.ct <- base::list()
    for (ct.l in base::unique(meta.tbl$cell_type)) {
      cols.ct <- meta.tbl$pseudobulk_id[meta.tbl$cell_type == ct.l]
      sub.m <- pb.mat[, cols.ct, drop = FALSE]
      base::attr(sub.m, "n.cells") <- stats::setNames(
        meta.tbl$n_cells[meta.tbl$cell_type == ct.l], cols.ct
      )
      by.ct[[ct.l]] <- sub.m
    }
  }

  n.donors <- base::length(base::unique(meta.tbl$donor_id))
  n.strata.tot <- base::nrow(strata.tbl)
  n.strata.rep <- if (n.strata.tot > 0L) base::sum(base::isTRUE(strata.tbl$biological_replication_ok) | strata.tbl$biological_replication_ok) else 0L
  n.cells.ret <- base::as.integer(base::sum(meta.tbl$n_cells))
  n.cells.drop.min <- base::as.integer(base::sum(ok) - n.cells.ret)
  rep.lvl <- if (n.donors == 0L || n.strata.tot == 0L) {
    "empty"
  } else if (n.donors == 1L) {
    "single_donor_only"
  } else if (n.strata.rep == n.strata.tot) {
    "biological_donor"
  } else if (n.strata.rep > 0L) {
    "partial_biological_replication"
  } else {
    "unreplicated_strata"
  }

  res <- base::list(
    counts = pb.mat,
    sample_meta = meta.tbl,
    by_cell_type = by.ct,
    strata_summary = strata.tbl,
    replication_level = rep.lvl,
    n_donors = n.donors,
    n_strata_total = base::as.integer(n.strata.tot),
    n_strata_replicated = base::as.integer(n.strata.rep),
    n_cells_input = base::as.integer(n.cells),
    n_cells_dropped_metadata = n.cells.drop.meta,
    n_cells_dropped_min_cells = n.cells.drop.min,
    n_cells_retained = n.cells.ret,
    n_units_retained = base::nrow(meta.tbl),
    n_units_dropped = base::as.integer(n.dropped),
    min_cells = min.cells
  )
  base::class(res) <- "noisyr_pseudobulk_hierarchy"
  res
}

#' Convert a noisyR counts result into an annotated SingleCellExperiment
#' @description Maps a \code{noisyr_counts_result} (and original counts matrix) into
#' the standard Bioconductor \code{SingleCellExperiment} layout: raw counts in
#' \code{assays(sce)[["counts"]]}, feature eligibility mask in
#' \code{rowData(sce)$noisyr_pass}, per-sample thresholds and status in
#' \code{colData(sce)}, and fit parameters/provenance in \code{metadata(sce)$noisyr}.
#' @param counts.res a \code{noisyr_counts_result} object from
#' \code{\link{noisyr_counts}(..., return.details = TRUE)}
#' @param raw.counts optional original genes-by-samples count matrix (defaults to
#' \code{counts.res$summary$expression.matrix} or \code{counts.res$denoised})
#' @param col.data optional sample metadata \code{data.frame} aligned by rownames to
#' \code{colnames(raw.counts)}
#' @return A \code{SingleCellExperiment} object preserving raw counts and noisyR annotations.
#' @seealso \code{\link{noisyr_counts}}, \code{\link{export_noisyr_anndata}}
#' @export
as_noisyr_sce <- function(counts.res, raw.counts = NULL, col.data = NULL) {
  if (!base::inherits(counts.res, "noisyr_counts_result")) {
    base::stop("counts.res must be a noisyr_counts_result object")
  }
  if (!base::requireNamespace("SingleCellExperiment", quietly = TRUE) ||
      !base::requireNamespace("SummarizedExperiment", quietly = TRUE) ||
      !base::requireNamespace("S4Vectors", quietly = TRUE)) {
    base::stop("Packages 'SingleCellExperiment', 'SummarizedExperiment', and 'S4Vectors' are required")
  }
  mat <- raw.counts
  if (base::is.null(mat)) {
    if (!base::is.null(counts.res$raw_counts)) {
      mat <- counts.res$raw_counts
    } else if (!base::is.null(counts.res$summary$expression.matrix)) {
      mat <- counts.res$summary$expression.matrix
    } else if (!base::isTRUE(counts.res$adjusted) &&
               !base::is.null(counts.res$denoised) &&
               base::nrow(counts.res$denoised) == base::length(counts.res$feature_mask)) {
      mat <- counts.res$denoised
    } else {
      base::stop(
        "Unadjusted raw counts are not stored in counts.res; supply raw.counts explicitly ",
        "(adjusted counts are never placed into the SingleCellExperiment 'counts' assay)."
      )
    }
  }
  if (base::nrow(mat) != base::length(counts.res$feature_mask)) {
    base::stop("nrow(raw.counts) must match length(counts.res$feature_mask)")
  }
  # Ensure stable row/col names even for unnamed matrices
  if (base::is.null(base::rownames(mat))) {
    base::rownames(mat) <- if (!base::is.null(base::names(counts.res$feature_mask))) {
      base::names(counts.res$feature_mask)
    } else {
      base::paste0("feature_", base::seq_len(base::nrow(mat)))
    }
  }
  if (base::is.null(base::colnames(mat))) {
    thr.nms <- if (base::is.numeric(counts.res$thresholds)) base::names(counts.res$thresholds) else NULL
    base::colnames(mat) <- if (!base::is.null(thr.nms) && base::length(thr.nms) == base::ncol(mat)) {
      thr.nms
    } else {
      base::paste0("sample_", base::seq_len(base::ncol(mat)))
    }
  }
  # Strictly align feature_mask by feature identity when both are named (fixes B5!)
  fmask <- base::as.logical(counts.res$feature_mask)
  fmask.nms <- base::names(counts.res$feature_mask)
  if (!base::is.null(fmask.nms) && !base::is.null(base::rownames(mat))) {
    if (!base::setequal(fmask.nms, base::rownames(mat))) {
      base::stop("rownames(raw.counts) do not match names(counts.res$feature_mask)")
    }
    fmask <- fmask[base::match(base::rownames(mat), fmask.nms)]
  }
  rd <- S4Vectors::DataFrame(
    noisyr_pass = fmask,
    row.names = base::rownames(mat)
  )
  cd <- S4Vectors::DataFrame(row.names = base::colnames(mat))
  if (!base::is.null(col.data)) {
    col.data <- base::as.data.frame(col.data)
    if (!base::is.null(base::rownames(col.data)) && !base::is.null(base::colnames(mat))) {
      if (!base::setequal(base::rownames(col.data), base::colnames(mat))) {
        base::stop("col.data rownames do not match colnames(raw.counts)")
      }
      col.data <- col.data[base::colnames(mat), , drop = FALSE]
    } else if (base::nrow(col.data) != base::ncol(mat)) {
      base::stop("nrow(col.data) must match ncol(raw.counts)")
    }
    cd <- S4Vectors::DataFrame(col.data, row.names = base::colnames(mat))
  }
  if (base::is.numeric(counts.res$thresholds) && base::length(counts.res$thresholds) == base::ncol(mat)) {
    thr.aligned <- .align_sample_thresholds(counts.res$thresholds, base::ncol(mat), base::colnames(mat))
    cd$noisyr_threshold <- base::as.numeric(thr.aligned)
  }
  assay.list <- base::list(counts = mat)
  if (base::isTRUE(counts.res$adjusted) && !base::is.null(counts.res$denoised)) {
    den.m <- counts.res$denoised
    if (base::identical(base::dim(den.m), base::dim(mat))) {
      if (!base::is.null(base::rownames(den.m)) && base::setequal(base::rownames(den.m), base::rownames(mat))) {
        den.m <- den.m[base::rownames(mat), , drop = FALSE]
      }
      if (!base::is.null(base::colnames(den.m)) && base::setequal(base::colnames(den.m), base::colnames(mat))) {
        den.m <- den.m[, base::colnames(mat), drop = FALSE]
      }
      assay.list$denoised <- den.m
    } else if (base::ncol(den.m) == base::ncol(mat) && base::nrow(den.m) <= base::nrow(mat)) {
      if (!base::is.null(base::colnames(den.m)) && base::setequal(base::colnames(den.m), base::colnames(mat))) {
        den.m <- den.m[, base::colnames(mat), drop = FALSE]
      }
      den.full <- base::matrix(NA_real_, nrow = base::nrow(mat), ncol = base::ncol(mat),
                               dimnames = base::list(base::rownames(mat), base::colnames(mat)))
      if (base::nrow(den.m) > 0L) {
        if (!base::is.null(base::rownames(den.m)) && base::all(base::rownames(den.m) %in% base::rownames(mat))) {
          den.full[base::match(base::rownames(den.m), base::rownames(mat)), ] <- base::as.matrix(den.m)
        } else if (base::sum(fmask) == base::nrow(den.m)) {
          den.full[fmask, ] <- base::as.matrix(den.m)
        }
      }
      assay.list$denoised <- den.full
    }
  }
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = assay.list,
    rowData = rd,
    colData = cd
  )
  S4Vectors::metadata(sce)$noisyr <- base::list(
    schema_version = "1.1",
    mode = counts.res$mode,
    method.chosen = counts.res$method.chosen,
    similarity.threshold = counts.res$similarity.threshold,
    thresholds = counts.res$thresholds,
    n_features_in = counts.res$n_features_in,
    n_features_eligible = counts.res$n_features_kept,
    adjusted = base::isTRUE(counts.res$adjusted),
    status = counts.res$status
  )
  sce
}

#' Export a noisyR-annotated SingleCellExperiment to AnnData (.h5ad)
#' @description Writes a \code{SingleCellExperiment} (or \code{noisyr_counts_result}
#' converted via \code{\link{as_noisyr_sce}}) to an AnnData \code{.h5ad} file using
#' the installed \pkg{anndataR} or \pkg{zellkonverter} backend. Physically maps
#' raw \code{"counts"} into AnnData \code{X} (not duplicated as a separate
#' \code{layers["counts"]} dataset), optional adjusted \code{"denoised"} assay
#' into \code{layers["denoised"]}, feature masks into \code{var}, sample metadata
#' into \code{obs}, and noisyR provenance into \code{uns}. Refuses to silently
#' place non-count assays (such as a denoised-only matrix) into \code{X} unless
#' \code{allow.noncounts = TRUE}.
#' @param x a \code{SingleCellExperiment} or \code{noisyr_counts_result}
#' @param file output \code{.h5ad} file path
#' @param backend \code{"auto"} (prefer \pkg{anndataR}, fallback \pkg{zellkonverter}),
#' \code{"anndataR"}, or \code{"zellkonverter"}
#' @param raw.counts optional raw counts matrix when \code{x} is a \code{noisyr_counts_result}
#' @param allow.noncounts logical; if \code{FALSE} (default), error when a
#' \code{SingleCellExperiment} has no \code{"counts"} assay instead of silently
#' exporting another assay (such as \code{"denoised"}) into \code{X}
#' @return Invisibly returns \code{file}.
#' @seealso \code{\link{as_noisyr_sce}}
#' @export
export_noisyr_anndata <- function(
  x,
  file,
  backend = c("auto", "anndataR", "zellkonverter"),
  raw.counts = NULL,
  allow.noncounts = FALSE
) {
  backend <- base::match.arg(backend)
  sce <- if (base::inherits(x, "noisyr_counts_result")) {
    as_noisyr_sce(x, raw.counts = raw.counts)
  } else if (base::inherits(x, "SingleCellExperiment")) {
    x
  } else {
    base::stop("x must be a SingleCellExperiment or noisyr_counts_result")
  }
  # Enforce strict 'counts' contract so X is never silently populated with denoised values (fixes B5!)
  anms <- SummarizedExperiment::assayNames(sce)
  if (!("counts" %in% anms)) {
    if (!base::isTRUE(allow.noncounts)) {
      base::stop(
        "SingleCellExperiment has no 'counts' assay (available: ",
        if (base::length(anms) > 0L) base::paste(anms, collapse = ", ") else "<none>",
        "). Supply raw counts or set allow.noncounts = TRUE explicitly."
      )
    }
    x.assay <- if (base::length(anms) > 0L) anms[1L] else NULL
  } else {
    x.assay <- "counts"
  }
  if (!base::is.null(x.assay) && !base::identical(anms[1L], x.assay)) {
    ord.a <- base::c(x.assay, base::setdiff(anms, x.assay))
    SummarizedExperiment::assays(sce) <- SummarizedExperiment::assays(sce)[ord.a]
  }
  use.ar <- (backend == "anndataR") ||
    (backend == "auto" && base::requireNamespace("anndataR", quietly = TRUE))
  if (use.ar) {
    if (!base::requireNamespace("anndataR", quietly = TRUE)) {
      base::stop("Package 'anndataR' is not installed")
    }
    # Match upstream scverse/anndataR public API with explicit x_mapping (fixes B5!)
    as_ad <- base::getExportedValue("anndataR", "as_AnnData")
    write_h5 <- base::getExportedValue("anndataR", "write_h5ad")
    fmls <- base::names(base::formals(as_ad))
    ad <- if (!base::is.null(x.assay) && "x_mapping" %in% fmls) {
      as_ad(sce, x_mapping = x.assay)
    } else {
      as_ad(sce)
    }
    write_h5(ad, path = file)
    return(base::invisible(file))
  }
  if (!base::requireNamespace("zellkonverter", quietly = TRUE)) {
    base::stop("Install either 'anndataR' or 'zellkonverter' to export AnnData (.h5ad) files")
  }
  write_h5 <- base::getExportedValue("zellkonverter", "writeH5AD")
  fmls.zk <- base::names(base::formals(write_h5))
  if (!base::is.null(x.assay) && "X_name" %in% fmls.zk) {
    write_h5(sce, file = file, X_name = x.assay)
  } else {
    write_h5(sce, file = file)
  }
  base::invisible(file)
}
