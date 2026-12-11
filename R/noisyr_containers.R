# Internal helper: extract a 2D counts matrix (genes x observations) from raw matrices
# or Bioconductor/Seurat single-cell/spatial containers without forcing densification.
.extract_counts_matrix <- function(x, assay = "counts") {
  if (base::is.matrix(x) || base::inherits(x, "Matrix")) {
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
    def.assay <- SeuratObject::DefaultAssay(x)
    layer.name <- if (!base::is.null(assay)) assay else "counts"
    mat <- base::tryCatch(
      SeuratObject::LayerData(x, assay = def.assay, layer = layer.name),
      error = function(e) SeuratObject::GetAssayData(x, assay = def.assay, slot = layer.name)
    )
    return(mat)
  }
  base::stop("Unsupported input class for counts pipeline: ", base::paste(base::class(x), collapse = "/"))
}

# Internal helper: extract sample/group column from container colData/meta.data if given as column name
.resolve_cell_vector <- function(x, vec, arg.name) {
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
      return(base::as.vector(md[[vec]]))
    }
  }
  vec
}

#' Aggregate single-cell or spatial counts into sparse-native pseudobulk matrices
#' @description Sums feature counts across cells belonging to each biological
#' sample / donor / spatial niche using sparse matrix multiplication
#' (\code{counts \%*\% indicator}), avoiding densification of large single-cell
#' matrices. Supports dense matrices, sparse \code{Matrix} (\code{dgCMatrix}),
#' \code{SummarizedExperiment}, \code{SingleCellExperiment} (including
#' \code{SpatialExperiment}), and \code{Seurat} objects.
#' @param x genes-by-cells count matrix or Bioconductor/Seurat container
#' @param sample.id vector of biological sample / donor / section IDs (length
#' \code{ncol(x)}), or a column name in \code{colData(x)} / \code{meta.data}
#' @param group.by optional vector (or metadata column name) of cell types,
#' clusters, or spatial niches; when supplied, returns a named list of
#' pseudobulk matrices (one per group)
#' @param assay assay/layer name to extract from containers; default \code{"counts"}
#' @param min.cells minimum number of cells required for a pseudobulk column to
#' be retained; default \code{10L}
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
  min.cells = 10L
) {
  mat <- .extract_counts_matrix(x, assay = assay)
  s.vec <- .resolve_cell_vector(x, sample.id, "sample.id")
  g.vec <- .resolve_cell_vector(x, group.by, "group.by")
  n.cells <- base::ncol(mat)
  if (base::length(s.vec) != n.cells) {
    base::stop("sample.id length (", base::length(s.vec), ") must match ncol(x) (", n.cells, ")")
  }
  min.cells <- base::max(1L, base::as.integer(min.cells))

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

    if (base::inherits(sub.mat, "sparseMatrix") && base::requireNamespace("Matrix", quietly = TRUE)) {
      G <- Matrix::sparseMatrix(
        i = base::seq_len(base::ncol(sub.mat)),
        j = base::as.integer(f.sub),
        x = 1,
        dims = base::c(base::ncol(sub.mat), base::length(keep.names))
      )
      pb <- base::as.matrix(sub.mat %*% G)
    } else {
      dm <- base::as.matrix(sub.mat)
      pb <- base::matrix(0, nrow = base::nrow(dm), ncol = base::length(keep.names))
      idx.by <- base::split(base::seq_len(base::ncol(dm)), f.sub)
      for (k in base::seq_along(keep.names)) {
        pb[, k] <- base::rowSums(dm[, idx.by[[k]], drop = FALSE], na.rm = TRUE)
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
