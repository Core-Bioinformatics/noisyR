#' Partition cells into disjoint folds for GRN replicate inference
#' @description Splits observation indices (cells or samples) into \code{n.rep}
#' disjoint subsets for independent gene regulatory network (GRN) inference.
#' Disjoint splits ensure finite-sample technical noise is independent across
#' replicates; bootstrap resamples or repeated random seeds on the same cells
#' violate noisyR's independence assumption.
#' @param n total number of observations (or a matrix/data.frame whose rows or
#' columns are partitioned according to \code{by})
#' @param n.rep number of disjoint folds (must be >= 2); default 5
#' @param by when \code{n} is a matrix or data.frame, whether observations are
#' \code{"rows"} (cells x genes) or \code{"cols"} (genes x cells)
#' @param strata optional factor/vector of length equal to the number of
#' observations (e.g. cell types or batches) for stratified splitting
#' @param seed optional integer seed for reproducibility
#' @return A list of length \code{n.rep} containing disjoint integer index vectors.
#' @seealso \code{\link{noisyr_adjacency}}
#' @export
#' @examples
#' folds <- split_cells_for_grn(100, n.rep = 5, seed = 42)
#' lengths(folds)
split_cells_for_grn <- function(
  n,
  n.rep = 5L,
  by = c("rows", "cols"),
  strata = NULL,
  seed = NULL
) {
  by <- base::match.arg(by)
  if (base::is.matrix(n) || base::is.data.frame(n) || base::inherits(n, "Matrix")) {
    n.obs <- if (by == "rows") base::nrow(n) else base::ncol(n)
  } else if (base::is.numeric(n) && base::length(n) == 1L) {
    n.obs <- base::as.integer(n)
  } else {
    base::stop("n must be a positive integer or a 2D matrix/data.frame")
  }
  n.rep <- base::as.integer(n.rep)
  if (base::is.na(n.rep) || n.rep < 2L) {
    base::stop("n.rep must be an integer >= 2")
  }
  if (base::is.na(n.obs) || n.obs < n.rep) {
    base::stop("Number of observations (", n.obs, ") must be >= n.rep (", n.rep, ")")
  }
  if (!base::is.null(seed)) {
    base::set.seed(seed)
  }
  if (base::is.null(strata)) {
    perm <- base::sample.int(n.obs)
    fold.id <- base::rep_len(base::seq_len(n.rep), n.obs)
    folds <- base::split(perm, fold.id)
  } else {
    if (base::length(strata) != n.obs) {
      base::stop("strata length (", base::length(strata), ") must match number of observations (", n.obs, ")")
    }
    fold.id <- base::integer(n.obs)
    groups <- base::split(base::seq_len(n.obs), strata, drop = TRUE)
    offset <- 0L
    for (idx in groups) {
      perm <- if (base::length(idx) > 1L) base::sample(idx) else idx
      ids <- ((base::seq_along(perm) - 1L + offset) %% n.rep) + 1L
      fold.id[perm] <- ids
      offset <- (offset + base::length(perm)) %% n.rep
    }
    folds <- base::split(base::seq_len(n.obs), base::factor(fold.id, levels = base::seq_len(n.rep)))
  }
  base::unname(base::lapply(folds, base::sort.int))
}

# Detect symmetry for dense or sparse adjacency matrices without copying full matrices
.is_symmetric_adj <- function(adj) {
  if (base::nrow(adj) != base::ncol(adj)) return(FALSE)
  if (base::inherits(adj, "sparseMatrix")) {
    if (base::requireNamespace("Matrix", quietly = TRUE)) {
      return(base::isTRUE(Matrix::isSymmetric(adj)))
    }
    return(FALSE)
  }
  n <- base::nrow(adj)
  if (n == 0L) return(TRUE)
  # Check a small block first for fast rejection, then full equality
  k <- base::min(50L, n)
  if (!base::isTRUE(base::all.equal(adj[seq_len(k), seq_len(k), drop = FALSE],
                                    base::t(adj[seq_len(k), seq_len(k), drop = FALSE]),
                                    check.attributes = FALSE))) {
    return(FALSE)
  }
  base::isTRUE(base::all.equal(adj, base::t(adj), check.attributes = FALSE))
}

# Linear indices of candidate edges in a dense matrix:
# symmetric -> upper triangle; directed -> all off-diagonal / non-self entries
.dense_edge_index <- function(adj, symmetric) {
  if (symmetric) {
    return(base::which(base::upper.tri(adj)))
  }
  nr <- base::nrow(adj)
  nc <- base::ncol(adj)
  rn <- base::rownames(adj)
  cn <- base::colnames(adj)
  if (!base::is.null(rn) && !base::is.null(cn)) {
    common <- base::intersect(rn, cn)
    if (base::length(common) > 0L) {
      self.r <- base::match(common, rn)
      self.c <- base::match(common, cn)
      self.lin <- (self.c - 1L) * nr + self.r
      return(base::setdiff(base::seq_len(base::length(adj)), self.lin))
    }
    return(base::seq_len(base::length(adj)))
  }
  d <- base::seq_len(base::min(nr, nc))
  self.lin <- (d - 1L) * nr + d
  base::setdiff(base::seq_len(base::length(adj)), self.lin)
}

# Normalise an edge-list data.frame (from, to, weight) or sparseMatrix to canonical triplet columns
.extract_edge_triplets <- function(obj, symmetric) {
  if (base::inherits(obj, "sparseMatrix")) {
    if (!base::requireNamespace("Matrix", quietly = TRUE)) {
      base::stop("Package 'Matrix' is required to process sparse adjacency matrices")
    }
    sm <- Matrix::summary(obj)
    ii <- base::as.integer(sm$i)
    jj <- base::as.integer(sm$j)
    ww <- if ("x" %in% base::names(sm)) base::as.numeric(sm$x) else base::rep(1, base::length(ii))
    rn <- base::rownames(obj)
    cn <- base::colnames(obj)
    if (symmetric) {
      keep <- ii != jj
      ii <- ii[keep]; jj <- jj[keep]; ww <- ww[keep]
      swap <- ii > jj
      if (base::any(swap)) {
        tmp <- ii[swap]; ii[swap] <- jj[swap]; jj[swap] <- tmp
      }
    } else {
      if (base::inherits(obj, "symmetricMatrix")) {
        off <- ii != jj
        ii <- base::c(ii, jj[off])
        jj <- base::c(jj, ii[base::seq_along(off)][off])
        ww <- base::c(ww, ww[off])
      }
      if (!base::is.null(rn) && !base::is.null(cn)) {
        keep <- rn[ii] != cn[jj]
      } else {
        keep <- ii != jj
      }
      ii <- ii[keep]; jj <- jj[keep]; ww <- ww[keep]
    }
    return(base::list(
      i = ii, j = jj, weight = ww,
      dims = base::dim(obj),
      rownames = rn, colnames = cn
    ))
  }
  if (base::is.data.frame(obj)) {
    if (base::ncol(obj) < 3L) {
      base::stop("Edge-list data.frame must have at least 3 columns (from, to, weight)")
    }
    nms <- base::tolower(base::names(obj))
    i_from <- base::match(TRUE, nms %in% c("from", "source", "tf", "regulator", "gene1"), nomatch = 1L)
    i_to <- base::match(TRUE, nms %in% c("to", "target", "gene2"), nomatch = 2L)
    i_w <- base::match(TRUE, nms %in% c("weight", "importance", "score", "value", "w"), nomatch = 3L)
    from <- base::as.character(obj[[i_from]])
    to <- base::as.character(obj[[i_to]])
    ww <- base::as.numeric(obj[[i_w]])
    keep <- !base::is.na(ww) & (from != to)
    from <- from[keep]; to <- to[keep]; ww <- ww[keep]
    if (symmetric) {
      swap <- from > to
      if (base::any(swap)) {
        tmp <- from[swap]; from[swap] <- to[swap]; to[swap] <- tmp
      }
    }
    return(base::list(from = from, to = to, weight = ww, dims = NULL, rownames = NULL, colnames = NULL))
  }
  base::stop("Unsupported adjacency input class: ", base::paste(base::class(obj), collapse = "/"))
}

#' Prepare tail-score edge matrix from replicate GRN adjacency networks
#' @description Converts a list of replicate weighted adjacency networks into a
#' tool-agnostic edge-by-replicate tail-score matrix \eqn{x = n / n_{\ge} - 1},
#' where \eqn{n_{\ge}} is the number of edges in that replicate at least as
#' strong, so \eqn{\log_2(x + 1) = -\log_2(\text{tail fraction})}. Supports
#' dense numeric matrices, sparse \code{Matrix} objects, and edge-list
#' \code{data.frame}s (\code{from}, \code{to}, \code{weight}) without densifying
#' sparse or edge-list inputs.
#' @param adj.list list of \code{>= 2} replicate adjacency networks (all dense
#' matrices of matching dimensions, all sparse \code{Matrix} objects of matching
#' dimensions, or all edge-list \code{data.frame}s)
#' @param symmetric logical; \code{TRUE} for undirected networks (upper triangle
#' only), \code{FALSE} for directed networks (all non-self pairs). If
#' \code{NULL}, inferred from \code{adj.list[[1]]} (defaults to \code{FALSE} for
#' edge lists)
#' @param top.m optional positive integer pre-filter keeping the union of each
#' replicate's top \code{top.m} edges; \code{NULL} keeps all candidate edges
#' @param n.total optional total number of candidate edges in the full network
#' (used for sparse/edge-list inputs where zero-weight edges are omitted); if
#' \code{NULL}, inferred from matrix dimensions or unique node sets
#' @return A list of class \code{noisyr_adjacency_edges} holding the tail-score
#' matrix \code{X}, edge identifiers (\code{edge.table} and, for dense matrices,
#' \code{idx}/\code{kept}), top weights per replicate (\code{top.weights}),
#' cached \code{consensus.score}, and replicate overlap diagnostics.
#' @seealso \code{\link{calculate_edge_concordance}}, \code{\link{noisyr_adjacency}}
#' @export
#' @examples
#' set.seed(1)
#' reps <- lapply(1:3, function(i) {
#'   m <- matrix(stats::runif(400), 20, 20)
#'   m <- (m + t(m)) / 2
#'   diag(m) <- 0
#'   m
#' })
#' edges <- prepare_adjacency_edges(reps, symmetric = TRUE)
#' dim(edges$X)
prepare_adjacency_edges <- function(
  adj.list,
  symmetric = NULL,
  top.m = NULL,
  n.total = NULL
) {
  if (!base::is.list(adj.list) || base::length(adj.list) < 2L) {
    base::stop("adj.list must be a list of at least 2 replicate adjacency networks")
  }
  n.rep <- base::length(adj.list)
  first <- adj.list[[1L]]

  is_dense <- base::is.matrix(first)
  is_sparse <- base::inherits(first, "sparseMatrix")
  is_edgelist <- base::is.data.frame(first)

  if (!is_dense && !is_sparse && !is_edgelist) {
    base::stop("adj.list elements must be numeric matrices, sparse Matrix objects, or edge-list data.frames")
  }

  if (base::is.null(symmetric)) {
    symmetric <- if (is_dense || is_sparse) .is_symmetric_adj(first) else FALSE
  }

  if (is_dense) {
    dims <- base::dim(first)
    for (r in base::seq_len(n.rep)) {
      if (!base::is.matrix(adj.list[[r]]) || !base::identical(base::dim(adj.list[[r]]), dims)) {
        base::stop("All matrices in adj.list must have identical dimensions")
      }
    }
    idx <- .dense_edge_index(first, symmetric)
    n <- base::length(idx)
    if (n < 2L) base::stop("Adjacency matrix has fewer than 2 candidate edges")
    top.m <- if (base::is.null(top.m)) n else base::min(base::as.integer(top.m), n)
    if (top.m < 2L) base::stop("top.m must be >= 2")

    # Pass 1: union of each replicate's top.m edges via O(n) partial sort
    keep <- base::logical(n)
    top.masks <- base::vector("list", n.rep)
    for (r in base::seq_len(n.rep)) {
      w <- base::as.numeric(adj.list[[r]][idx])
      if (base::anyNA(w)) w[base::is.na(w)] <- -Inf
      cut <- base::sort.int(w, partial = n - top.m + 1L)[n - top.m + 1L]
      m.r <- w >= cut
      keep <- keep | m.r
      top.masks[[r]] <- m.r
    }
    kept <- base::which(keep)

    # Pass 2: exact tail scores of kept edges (one radix sort per replicate)
    X <- base::matrix(0, base::length(kept), n.rep)
    top.weights <- base::matrix(NA_real_, top.m, n.rep)
    for (r in base::seq_len(n.rep)) {
      w <- base::as.numeric(adj.list[[r]][idx])
      if (base::anyNA(w)) w[base::is.na(w)] <- -Inf
      s <- base::sort.int(w, method = "radix")
      n.ge <- n - base::findInterval(w[kept], s, left.open = TRUE)
      X[, r] <- n / n.ge - 1
      top.weights[, r] <- s[n:(n - top.m + 1L)]
    }

    # Check replicate overlap in top min(top.m, 20% of n) edges to warn against bootstrap/seed leaks
    max.jaccard <- 0
    k.chk <- base::max(2L, base::min(top.m, base::as.integer(base::floor(0.20 * n))))
    thr.chk <- n / k.chk - 1
    for (a in base::seq_len(n.rep - 1L)) {
      ma <- X[, a] >= thr.chk
      for (b in (a + 1L):n.rep) {
        mb <- X[, b] >= thr.chk
        uni <- base::sum(ma | mb)
        if (uni > 0L) max.jaccard <- base::max(max.jaccard, base::sum(ma & mb) / uni)
      }
    }

    rn <- base::rownames(first)
    cn <- base::colnames(first)
    nr <- dims[1L]
    lin.kept <- idx[kept]
    row.i <- ((lin.kept - 1L) %% nr) + 1L
    col.j <- ((lin.kept - 1L) %/% nr) + 1L
    edge.table <- tibble::tibble(
      from = if (!base::is.null(rn)) rn[row.i] else base::as.character(row.i),
      to = if (!base::is.null(cn)) cn[col.j] else base::as.character(col.j)
    )

    consensus.score <- base::rowMeans(base::log2(X + 1))
    res <- base::list(
      X = X, kept = kept, idx = idx, n = n, n.rep = n.rep, top.m = top.m,
      top.weights = top.weights, symmetric = symmetric, dims = dims,
      input.type = "dense", edge.table = edge.table,
      consensus.score = consensus.score,
      consensus.order = base::order(consensus.score, decreasing = TRUE),
      max.top.jaccard = max.jaccard
    )
    base::class(res) <- "noisyr_adjacency_edges"
    return(res)
  }

  # Sparse Matrix or edge-list data.frame path (zero densification)
  triplets <- base::lapply(adj.list, .extract_edge_triplets, symmetric = symmetric)
  dims <- triplets[[1L]]$dims
  if (is_sparse) {
    for (r in base::seq_len(n.rep)) {
      if (!base::identical(triplets[[r]]$dims, dims)) {
        base::stop("All sparse matrices in adj.list must have identical dimensions")
      }
    }
  }

  if (base::is.null(n.total)) {
    if (!base::is.null(dims)) {
      nr <- dims[1L]; nc <- dims[2L]
      if (symmetric) {
        n <- base::as.numeric(nr) * (nr - 1) / 2
      } else {
        rn <- triplets[[1L]]$rownames
        cn <- triplets[[1L]]$colnames
        n.self <- if (!base::is.null(rn) && !base::is.null(cn)) {
          base::length(base::intersect(rn, cn))
        } else {
          base::min(nr, nc)
        }
        n <- base::as.numeric(nr) * nc - n.self
      }
    } else {
      all.from <- base::unique(base::unlist(base::lapply(triplets, `[[`, "from"), use.names = FALSE))
      all.to <- base::unique(base::unlist(base::lapply(triplets, `[[`, "to"), use.names = FALSE))
      if (symmetric) {
        g <- base::length(base::union(all.from, all.to))
        n <- base::as.numeric(g) * (g - 1) / 2
      } else {
        n.self <- base::length(base::intersect(all.from, all.to))
        n <- base::as.numeric(base::length(all.from)) * base::length(all.to) - n.self
      }
    }
  } else {
    n <- base::as.numeric(n.total)
  }

  # Canonicalise per-replicate keys and deduplicate (taking max weight per edge).
  # For sparse matrices, use exact 53-bit integer composite keys ii + (jj - 1) * nr
  # (zero CHARSXP string allocations until decoding the final kept edge table).
  rep.keys <- base::vector("list", n.rep)
  rep.w <- base::vector("list", n.rep)
  max.nnz <- 0L
  nr.d <- if (is_sparse) base::as.double(dims[1L]) else 0
  for (r in base::seq_len(n.rep)) {
    tr <- triplets[[r]]
    kk <- if (is_sparse) {
      base::as.double(tr$i) + (base::as.double(tr$j) - 1) * nr.d
    } else {
      base::paste(tr$from, tr$to, sep = "\r")
    }
    ww <- tr$weight
    if (base::anyDuplicated(kk)) {
      o <- base::order(ww, decreasing = TRUE)
      kk <- kk[o]; ww <- ww[o]
      keep.u <- !base::duplicated(kk)
      kk <- kk[keep.u]; ww <- ww[keep.u]
    }
    rep.keys[[r]] <- kk
    rep.w[[r]] <- ww
    if (base::length(kk) > max.nnz) max.nnz <- base::length(kk)
  }
  n <- base::max(n, base::as.numeric(max.nnz))
  if (n < 2) base::stop("Network has fewer than 2 candidate edges")

  # Default top.m to all observed edges when omitted
  top.m.eff <- if (base::is.null(top.m)) max.nnz else base::min(base::as.integer(top.m), base::as.integer(base::min(n, .Machine$integer.max)))
  top.m.eff <- base::max(top.m.eff, 2L)

  # Select union of top.m.eff edges across replicates
  top.key.sets <- base::vector("list", n.rep)
  sorted.w <- base::vector("list", n.rep)
  empty.key <- if (is_sparse) base::numeric(0) else base::character(0)
  for (r in base::seq_len(n.rep)) {
    ww <- rep.w[[r]]
    m.r <- base::length(ww)
    s <- base::sort.int(ww, method = "radix")
    sorted.w[[r]] <- s
    if (m.r == 0L) {
      top.key.sets[[r]] <- empty.key
    } else if (m.r <= top.m.eff) {
      top.key.sets[[r]] <- rep.keys[[r]]
    } else {
      cut <- s[m.r - top.m.eff + 1L]
      top.key.sets[[r]] <- rep.keys[[r]][ww >= cut]
    }
  }
  union.keys <- base::unique(base::unlist(top.key.sets, use.names = FALSE))
  if (base::length(union.keys) < 2L) {
    base::stop("Fewer than 2 non-zero edges across replicates")
  }

  # Compute exact tail scores for union.keys; absent edges have weight 0 (tail rank n)
  n.kept <- base::length(union.keys)
  X <- base::matrix(0, n.kept, n.rep)
  top.weights <- base::matrix(0, top.m.eff, n.rep)
  for (r in base::seq_len(n.rep)) {
    s <- sorted.w[[r]]
    m.r <- base::length(s)
    if (m.r > 0L) {
      k.fill <- base::min(top.m.eff, m.r)
      top.weights[base::seq_len(k.fill), r] <- s[m.r:(m.r - k.fill + 1L)]
    }
    pos <- base::match(union.keys, rep.keys[[r]])
    present <- !base::is.na(pos)
    if (base::any(present)) {
      w.present <- rep.w[[r]][pos[present]]
      # Number of non-zero edges >= w.present (omitted edges have weight 0)
      n.ge.nz <- m.r - base::findInterval(w.present, s, left.open = TRUE)
      n.zero <- n - m.r
      n.ge <- base::ifelse(w.present > 0, n.ge.nz, n.ge.nz + n.zero)
      n.ge <- base::pmax(1, n.ge)
      X[present, r] <- n / n.ge - 1
    }
  }

  # Replicate overlap check (consistent with dense path: top min(top.m, 20% of n))
  max.jaccard <- 0
  k.chk <- base::max(2L, base::min(top.m.eff, base::as.integer(base::floor(0.20 * n))))
  thr.chk <- n / k.chk - 1
  for (a in base::seq_len(n.rep - 1L)) {
    ma <- X[, a] >= thr.chk
    for (b in (a + 1L):n.rep) {
      mb <- X[, b] >= thr.chk
      uni <- base::sum(ma | mb)
      if (uni > 0L) max.jaccard <- base::max(max.jaccard, base::sum(ma & mb) / uni)
    }
  }

  if (is_sparse) {
    k0 <- union.keys - 1
    row.i <- base::as.integer((k0 %% nr.d) + 1)
    col.j <- base::as.integer((k0 %/% nr.d) + 1)
    rn <- triplets[[1L]]$rownames
    cn <- triplets[[1L]]$colnames
    edge.table <- tibble::tibble(
      from = if (!base::is.null(rn)) rn[row.i] else base::as.character(row.i),
      to = if (!base::is.null(cn)) cn[col.j] else base::as.character(col.j)
    )
  } else {
    parts <- base::strsplit(union.keys, "\r", fixed = TRUE)
    edge.table <- tibble::tibble(
      from = base::vapply(parts, `[[`, base::character(1), 1L),
      to = base::vapply(parts, `[[`, base::character(1), 2L)
    )
  }
  consensus.score <- base::rowMeans(base::log2(X + 1))

  res <- base::list(
    X = X, kept = base::seq_len(n.kept), idx = NULL, n = n, n.rep = n.rep,
    top.m = top.m.eff, top.weights = top.weights, symmetric = symmetric, dims = dims,
    input.type = if (is_sparse) "sparse" else "edgelist",
    edge.table = edge.table, edge.keys = union.keys,
    consensus.score = consensus.score,
    consensus.order = base::order(consensus.score, decreasing = TRUE),
    max.top.jaccard = max.jaccard
  )
  base::class(res) <- "noisyr_adjacency_edges"
  res
}

#' Concordance similarity across replicate networks
#' @description Computes an \eqn{O(n \cdot R)} window-averaged reproducibility
#' (concordance) curve for a tail-score matrix \code{X} (edges x replicates).
#' For each sliding window in replicate \eqn{j}'s ascending tail-score ordering,
#' concordance is the fraction of \code{(edge, other replicate)} pairs whose
#' \eqn{\log_2(x + 1)} score is within \code{delta} of (or above) its score in
#' replicate \eqn{j}. The returned list has the exact structure of
#' \code{\link{calculate_expression_similarity_counts}} and plugs directly into
#' \code{\link{calculate_noise_threshold_curves}},
#' \code{\link{noise_thresholds_from_curves}}, and
#' \code{\link{plot_expression_similarity}}.
#' @param X numeric matrix of tail scores (edges x replicates), as produced by
#' \code{\link{prepare_adjacency_edges}}
#' @param n.elements.per.window integer window size (number of edges)
#' @param n.step.fraction step size as a fraction of the window size; default 0.05
#' @param delta allowed drop in \eqn{\log_2} tail score (one unit = one doubling
#' of tail rank); default 1
#' @param null.adjust logical; if \code{TRUE} (default), subtracts the exact
#' expected hit rate under independent rankings
#' \eqn{p_0 = \min(1, 2^{-(L_j - \delta)})} (excess concordance above chance),
#' preventing the noise tail from climbing back toward 1 on small or dense
#' networks while preserving the \eqn{[0, 1]} scale in the signal tail
#' @param n.cores number of cores for parallelising across replicates on unix-alikes
#' @return A list with slots \code{expression.matrix}, \code{expression.levels},
#' and \code{expression.levels.similarity}.
#' @seealso \code{\link{noisyr_adjacency}}, \code{\link{calculate_noise_threshold_curves}}
#' @export
#' @examples
#' set.seed(1)
#' X <- matrix(stats::rexp(600), ncol = 3)
#' summ <- calculate_edge_concordance(X, n.elements.per.window = 20)
#' dim(summ$expression.levels.similarity)
calculate_edge_concordance <- function(
  X,
  n.elements.per.window,
  n.step.fraction = 0.05,
  delta = 1,
  null.adjust = TRUE,
  n.cores = 1L
) {
  if (!base::is.matrix(X) || base::ncol(X) < 2L) {
    base::stop("X must be a numeric matrix with at least 2 replicate columns")
  }
  if (!base::is.double(X)) base::storage.mode(X) <- "double"
  L <- base::log2(X + 1)
  n <- base::nrow(L)
  w <- base::as.integer(n.elements.per.window)
  if (w < 1L || w > n) {
    base::stop("n.elements.per.window must be between 1 and nrow(X)")
  }
  step <- base::max(1L, base::as.integer(base::floor(w * n.step.fraction)))
  starts <- base::as.integer(base::seq(1L, n - w + 1L, step))
  n.rep <- base::ncol(L)
  use.c <- !base::anyNA(L) && base::exists(".C_noisyr_concordance_col_c", inherits = TRUE)
  delta.d <- base::as.double(delta)
  null.adj <- base::isTRUE(null.adjust)

  process_rep <- function(j) {
    o <- base::order(L[, j])
    if (use.c) {
      return(.Call(.C_noisyr_concordance_col_c, L, X, base::as.integer(j),
                   base::as.integer(o), starts, w, delta.d, null.adj))
    }
    lref <- L[o, j]
    thr <- lref - delta.d
    hit <- base::rowMeans(L[o, -j, drop = FALSE] >= thr)
    if (null.adj) {
      p0 <- base::ifelse(thr <= 0, 1, base::pmin(1, 2^(-thr)))
      hit <- hit - p0
    }
    cs <- base::c(0, base::cumsum(hit))
    cx <- base::c(0, base::cumsum(X[o, j]))
    base::list(
      levels = (cx[starts + w] - cx[starts]) / w,
      similarity = (cs[starts + w] - cs[starts]) / w
    )
  }

  if (n.cores > 1L && .Platform$OS.type == "unix") {
    avail.cores <- parallel::detectCores()
    if (!base::is.na(avail.cores) && avail.cores >= 1L) {
      n.cores <- base::min(base::as.integer(n.cores), avail.cores, n.rep)
    }
    by.rep <- parallel::mclapply(base::seq_len(n.rep), process_rep, mc.cores = n.cores)
    failed <- base::vapply(by.rep, base::inherits, base::logical(1), what = "try-error")
    if (base::any(failed)) {
      base::stop("Concordance calculation failed: ", by.rep[[base::which(failed)[1L]]])
    }
  } else {
    by.rep <- base::lapply(base::seq_len(n.rep), process_rep)
  }

  levels <- base::matrix(base::unlist(base::lapply(by.rep, `[[`, "levels")), ncol = n.rep)
  similarity <- base::matrix(base::unlist(base::lapply(by.rep, `[[`, "similarity")), ncol = n.rep)
  base::list(
    expression.matrix = X,
    expression.levels = levels,
    expression.levels.similarity = similarity
  )
}

#' Read thresholded GRN edges from precomputed curves
#' @description Fast second step of \code{\link{noisyr_adjacency}}: reads off
#' per-replicate edge counts, raw weight thresholds, and selected edges from
#' precomputed \code{curves} and \code{edges} at any \code{similarity.threshold}.
#' When \code{full.adj} is supplied, the replicate-derived edge count \eqn{K} is
#' applied to the full-data network ranking (higher AUPR than consensus ranking).
#' @param curves output of \code{\link{calculate_noise_threshold_curves}}
#' @param edges output of \code{\link{prepare_adjacency_edges}}
#' @param similarity.threshold similarity (concordance or correlation) threshold;
#' default 0.3 for concordance
#' @param full.adj optional full-data adjacency network (dense matrix, sparse
#' \code{Matrix}, or edge-list \code{data.frame}) to threshold at the derived
#' edge count \eqn{K}
#' @return A list with \code{n.edges}, \code{n.ge}, \code{tail.threshold},
#' \code{weight.threshold}, \code{selected.edges} (tibble with \code{from},
#' \code{to}, \code{score}), and \code{selected} (linear indices when dense).
#' @seealso \code{\link{noisyr_adjacency}}
#' @export
adjacency_edges_from_curves <- function(
  curves,
  edges,
  similarity.threshold = 0.3,
  full.adj = NULL
) {
  thr <- base::suppressMessages(noisyr::noise_thresholds_from_curves(curves, similarity.threshold))
  n.ge <- base::pmax(1, base::round(edges$n / (thr + 1)))
  if (edges$top.m < edges$n && base::any(n.ge > 0.9 * edges$top.m)) {
    base::warning("noise threshold close to the top.m pre-filter boundary; increase top.m")
  }
  weight.thr <- base::vapply(base::seq_len(edges$n.rep), function(r) {
    edges$top.weights[base::min(n.ge[r], edges$top.m), r]
  }, base::numeric(1))

  k <- base::as.integer(base::min(base::round(stats::median(n.ge)), base::nrow(edges$X)))

  if (!base::is.null(full.adj)) {
    if (base::is.matrix(full.adj)) {
      idx <- .dense_edge_index(full.adj, edges$symmetric)
      w <- base::as.numeric(full.adj[idx])
      w[base::is.na(w)] <- -Inf
      k.full <- base::min(k, base::length(w))
      top.i <- base::order(w, decreasing = TRUE)[base::seq_len(k.full)]
      lin.sel <- idx[top.i]
      nr <- base::nrow(full.adj)
      rn <- base::rownames(full.adj)
      cn <- base::colnames(full.adj)
      ri <- ((lin.sel - 1L) %% nr) + 1L
      cj <- ((lin.sel - 1L) %/% nr) + 1L
      sel.tbl <- tibble::tibble(
        from = if (!base::is.null(rn)) rn[ri] else base::as.character(ri),
        to = if (!base::is.null(cn)) cn[cj] else base::as.character(cj),
        score = w[top.i]
      )
      return(base::list(
        n.edges = k.full, n.ge = n.ge, tail.threshold = thr,
        weight.threshold = weight.thr,
        full.weight.threshold = if (k.full > 0L) w[top.i[k.full]] else Inf,
        selected.edges = sel.tbl, selected = lin.sel
      ))
    }
    tr <- .extract_edge_triplets(full.adj, edges$symmetric)
    k.full <- base::min(k, base::length(tr$weight))
    top.i <- base::order(tr$weight, decreasing = TRUE)[base::seq_len(k.full)]
    if (!base::is.null(tr$i)) {
      from.v <- if (!base::is.null(tr$rownames)) tr$rownames[tr$i[top.i]] else base::as.character(tr$i[top.i])
      to.v <- if (!base::is.null(tr$colnames)) tr$colnames[tr$j[top.i]] else base::as.character(tr$j[top.i])
    } else {
      from.v <- tr$from[top.i]
      to.v <- tr$to[top.i]
    }
    sel.tbl <- tibble::tibble(
      from = from.v, to = to.v, score = tr$weight[top.i]
    )
    return(base::list(
      n.edges = k.full, n.ge = n.ge, tail.threshold = thr,
      weight.threshold = weight.thr,
      full.weight.threshold = if (k.full > 0L) tr$weight[top.i[k.full]] else Inf,
      selected.edges = sel.tbl, selected = NULL
    ))
  }

  sel.rows <- edges$consensus.order[base::seq_len(k)]
  sel.tbl <- tibble::tibble(
    from = edges$edge.table$from[sel.rows],
    to = edges$edge.table$to[sel.rows],
    score = edges$consensus.score[sel.rows]
  )
  sel.lin <- if (!base::is.null(edges$idx)) edges$idx[edges$kept[sel.rows]] else NULL

  base::list(
    n.edges = k, n.ge = n.ge, tail.threshold = thr, weight.threshold = weight.thr,
    selected.edges = sel.tbl, selected = sel.lin
  )
}

#' Noise threshold estimation for weighted GRN adjacency networks
#' @description Extends noisyR to weighted gene regulatory network (GRN)
#' adjacency matrices or edge lists inferred across independent replicates
#' (typically disjoint cell folds from \code{\link{split_cells_for_grn}}).
#' Replicate weights are mapped onto a tool-agnostic tail-score scale and
#' thresholded where cross-replicate concordance (default) collapses.
#' @param adj.list list of \code{>= 2} replicate adjacency networks (dense
#' numeric matrices, sparse \code{Matrix} objects, or edge-list
#' \code{data.frame}s with \code{from}, \code{to}, \code{weight})
#' @param symmetric logical or \code{NULL} (auto-detected for matrices;
#' \code{FALSE} for edge lists)
#' @param top.m optional integer pre-filter keeping the union of each
#' replicate's top \code{top.m} edges; widened automatically (4x) if the
#' threshold approaches the boundary
#' @param n.total optional total candidate edge count for sparse/edge-list inputs
#' @param full.adj optional full-data adjacency network to threshold using the
#' replicate-derived edge count \eqn{K} (recommended for directed GRNs)
#' @param window.frac sliding-window length as a fraction of kept edges; default 0.02
#' @param n.step.fraction step size as a fraction of the window length; default 0.05
#' @param similarity.measure \code{"concordance"} (default, recommended for GRNs)
#' or any metric in \code{\link{get_methods_correlation_distance}}
#' @param method.chosen thresholding method in
#' \code{\link{get_methods_calculate_noise_threshold}}; default \code{"Boxplot-IQR"}
#' @param similarity.threshold minimum reproducibility threshold; default 0.3
#' @param binsize log2 bin width for boxplot methods; default 0.1
#' @param delta concordance log2 tail-score tolerance; default 1
#' @param null.adjust logical; chance-adjust concordance against the analytical
#' independent-ranking null rate (see \code{\link{calculate_edge_concordance}});
#' default \code{TRUE}
#' @param n.cores number of cores on unix-alikes; default 1
#' @param warn.overlap logical; warn when replicate top-edge Jaccard overlap
#' exceeds 0.98 (often caused by bootstrap or random-seed replicates sharing
#' cells rather than disjoint splits); default \code{TRUE}
#' @return A list of class \code{noisyr_adjacency_result} containing
#' \code{n.edges}, \code{n.ge}, \code{tail.threshold}, \code{weight.threshold},
#' \code{selected.edges}, \code{selected}, \code{summary}, \code{curves}, and
#' \code{edges}.
#' @seealso \code{\link{prepare_adjacency_edges}},
#' \code{\link{calculate_edge_concordance}},
#' \code{\link{adjacency_edges_from_curves}},
#' \code{\link{split_cells_for_grn}}
#' @export
#' @examples
#' set.seed(42)
#' true_idx <- sample(seq_len(20 * 20), 25)
#' reps <- lapply(1:3, function(r) {
#'   m <- matrix(stats::rlnorm(400, 0, 0.5), 20, 20)
#'   m[true_idx] <- m[true_idx] + 10 * stats::rlnorm(25, 0, 0.2)
#'   diag(m) <- 0
#'   m
#' })
#' res <- noisyr_adjacency(reps, symmetric = FALSE)
#' res$n.edges
noisyr_adjacency <- function(
  adj.list,
  symmetric = NULL,
  top.m = NULL,
  n.total = NULL,
  full.adj = NULL,
  window.frac = 0.02,
  n.step.fraction = 0.05,
  similarity.measure = "concordance",
  method.chosen = "Boxplot-IQR",
  similarity.threshold = 0.3,
  binsize = 0.1,
  delta = 1,
  null.adjust = TRUE,
  n.cores = 1L,
  warn.overlap = TRUE
) {
  if (base::inherits(adj.list, "noisyr_grn_replicates")) {
    if (base::is.null(full.adj) && !base::is.null(adj.list$full.adj)) {
      full.adj <- adj.list$full.adj
    }
    adj.list <- adj.list$adj.list
  }
  cur.top.m <- top.m
  repeat {
    edges <- prepare_adjacency_edges(adj.list, symmetric = symmetric,
                                     top.m = cur.top.m, n.total = n.total)
    X <- edges$X
    n.window <- base::min(base::nrow(X), base::max(20L, base::as.integer(base::round(window.frac * base::nrow(X)))))
    if (similarity.measure == "concordance") {
      summ <- calculate_edge_concordance(X, n.elements.per.window = n.window,
                                         n.step.fraction = n.step.fraction,
                                         delta = delta, null.adjust = null.adjust,
                                         n.cores = n.cores)
    } else {
      summ <- base::suppressMessages(noisyr::calculate_expression_similarity_counts(
        X, similarity.measure = similarity.measure,
        n.elements.per.window = n.window, n.step.fraction = n.step.fraction,
        n.cores = n.cores
      ))
    }
    curves <- base::suppressMessages(noisyr::calculate_noise_threshold_curves(
      summ, method.chosen = method.chosen, binsize = binsize
    ))
    out <- base::suppressWarnings(adjacency_edges_from_curves(
      curves, edges, similarity.threshold = similarity.threshold, full.adj = full.adj
    ))
    if (base::is.null(cur.top.m) || edges$top.m >= edges$n ||
        base::max(out$n.ge) <= edges$top.m / 2 ||
        (edges$input.type != "dense" && edges$top.m >= base::nrow(X))) {
      break
    }
    cur.top.m <- base::as.integer(base::min(4 * edges$top.m, edges$n))
    base::message("  threshold near top.m boundary, retrying with top.m = ", cur.top.m)
  }
  if (warn.overlap && edges$max.top.jaccard > 0.98) {
    base::warning(
      "Replicate top-edge overlap is very high (Jaccard = ",
      base::round(edges$max.top.jaccard, 3),
      "). Ensure replicates are inferred from disjoint cell subsets (see split_cells_for_grn()), ",
      "not bootstraps or repeated random seeds on the same cells."
    )
  }
  res <- base::c(out, base::list(summary = summ, curves = curves, edges = edges))
  base::class(res) <- "noisyr_adjacency_result"
  res
}
