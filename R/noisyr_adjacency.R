#' Partition observations into disjoint folds for GRN replicate inference
#' @description Splits observation indices (cells or samples) into \code{n.rep}
#' disjoint subsets for independent gene regulatory network (GRN) inference.
#' Disjoint splits ensure finite-sample technical noise is independent across
#' replicates; bootstrap resamples or repeated random seeds on the same cells
#' violate noisyR's independence assumption.
#'
#' For multi-donor, multi-batch, or spatial datasets, supply \code{groups}
#' (e.g. donor ID, sample ID, or tissue section) so whole biological units stay
#' intact within a single fold (GroupKFold) instead of leaking across folds.
#' Use \code{strata} only for biological subpopulations (e.g. cell types) that
#' should be balanced across folds within independent units.
#' @param n total number of observations (or a matrix/data.frame/\code{Matrix}
#' whose rows or columns are partitioned according to \code{by})
#' @param n.rep number of disjoint folds (must be >= 2); default 5
#' @param by when \code{n} is 2D, whether observations are \code{"rows"}
#' (cells x genes) or \code{"cols"} (genes x cells)
#' @param strata optional factor/vector of length equal to the number of
#' observations (e.g. cell types) for stratified splitting; \code{NA} values are
#' preserved in their own stratum rather than dropped
#' @param groups optional grouping vector (e.g. donor, biological replicate,
#' batch, or spatial tissue block) kept strictly intact within each fold
#' (GroupKFold); cannot contain \code{NA}
#' @param seed optional integer seed for reproducible splitting (caller RNG state
#' is restored on exit)
#' @return A list of length \code{n.rep} containing disjoint integer index vectors
#' covering \code{1:n} exactly once.
#' @seealso \code{\link{infer_grn_replicates}}, \code{\link{noisyr_adjacency}}
#' @export
#' @examples
#' folds <- split_cells_for_grn(100, n.rep = 5, seed = 42)
#' lengths(folds)
#' donors <- rep(paste0("D", 1:6), each = 20)
#' donor_folds <- split_cells_for_grn(length(donors), n.rep = 3, groups = donors, seed = 42)
#' lengths(donor_folds)
split_cells_for_grn <- function(
  n,
  n.rep = 5L,
  by = c("rows", "cols"),
  strata = NULL,
  groups = NULL,
  seed = NULL
) {
  by <- base::match.arg(by)
  if (base::is.matrix(n) || base::is.data.frame(n) || base::inherits(n, "Matrix")) {
    n.obs <- if (by == "rows") base::nrow(n) else base::ncol(n)
  } else if (base::is.numeric(n) && base::length(n) == 1L) {
    n.obs <- base::as.integer(n)
  } else {
    base::stop("n must be a positive integer or a 2D matrix/data.frame/Matrix")
  }
  n.rep <- base::as.integer(n.rep)
  if (base::is.na(n.rep) || n.rep < 2L) {
    base::stop("n.rep must be an integer >= 2")
  }
  if (base::is.na(n.obs) || n.obs < n.rep) {
    base::stop("Number of observations (", n.obs, ") must be >= n.rep (", n.rep, ")")
  }
  if (!base::is.null(seed)) {
    has.seed <- base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (has.seed) old.seed <- base::get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    base::on.exit({
      if (has.seed) base::assign(".Random.seed", old.seed, envir = .GlobalEnv)
      else if (base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        base::rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    base::set.seed(seed)
  }

  if (!base::is.null(groups)) {
    if (base::length(groups) != n.obs) {
      base::stop("groups length (", base::length(groups), ") must match number of observations (", n.obs, ")")
    }
    if (base::anyNA(groups)) {
      base::stop("groups cannot contain NA; assign every observation to a valid group")
    }
    grp.char <- base::as.character(groups)
    grp.idx <- base::split(base::seq_len(n.obs), grp.char)
    n.grp <- base::length(grp.idx)
    if (n.grp < n.rep) {
      base::stop("Number of unique groups (", n.grp, ") must be >= n.rep (", n.rep, ")")
    }
    # Greedy largest-first assignment with randomised tie-breaking keeps every group intact
    grp.sizes <- base::lengths(grp.idx)
    tie.jitter <- stats::runif(n.grp)
    ord.grp <- base::order(-grp.sizes, tie.jitter)
    fold.loads <- base::integer(n.rep)
    fold.id <- base::integer(n.obs)
    for (g.i in ord.grp) {
      best.fold <- base::which.min(fold.loads)
      idx <- grp.idx[[g.i]]
      fold.id[idx] <- best.fold
      fold.loads[best.fold] <- fold.loads[best.fold] + base::length(idx)
    }
    folds <- base::split(base::seq_len(n.obs), base::factor(fold.id, levels = base::seq_len(n.rep)))
  } else if (base::is.null(strata)) {
    perm <- base::sample.int(n.obs)
    fold.id <- base::rep_len(base::seq_len(n.rep), n.obs)
    folds <- base::split(perm, fold.id)
  } else {
    if (base::length(strata) != n.obs) {
      base::stop("strata length (", base::length(strata), ") must match number of observations (", n.obs, ")")
    }
    # Preserve NA strata explicitly so no observations are silently dropped
    st.chr <- base::as.character(strata)
    st.chr[base::is.na(st.chr)] <- ".__NOISYR_NA_STRATUM__"
    fold.id <- base::integer(n.obs)
    groups.s <- base::split(base::seq_len(n.obs), st.chr, drop = TRUE)
    offset <- 0L
    for (idx in groups.s) {
      perm <- if (base::length(idx) > 1L) base::sample(idx) else idx
      ids <- ((base::seq_along(perm) - 1L + offset) %% n.rep) + 1L
      fold.id[perm] <- ids
      offset <- (offset + base::length(perm)) %% n.rep
    }
    folds <- base::split(base::seq_len(n.obs), base::factor(fold.id, levels = base::seq_len(n.rep)))
  }

  folds <- base::unname(base::lapply(folds, base::sort.int))
  assigned <- base::sort.int(base::unlist(folds, use.names = FALSE))
  if (!base::identical(assigned, base::seq_len(n.obs))) {
    base::stop("Internal fold-partition invariant violated: not all observations assigned exactly once")
  }
  folds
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
  k <- base::min(50L, n)
  if (!base::isTRUE(base::all.equal(adj[base::seq_len(k), base::seq_len(k), drop = FALSE],
                                    base::t(adj[base::seq_len(k), base::seq_len(k), drop = FALSE]),
                                    check.attributes = FALSE))) {
    return(FALSE)
  }
  base::isTRUE(base::all.equal(adj, base::t(adj), check.attributes = FALSE))
}

# Align matrix replicate r (or full.adj) to reference row/col dimnames if permuted
.align_matrix_to_ref <- function(mat, ref.rn, ref.cn, label = "matrix") {
  rn <- base::rownames(mat)
  cn <- base::colnames(mat)
  if (!base::is.null(ref.rn)) {
    if (base::is.null(rn)) {
      base::stop(label, " is missing rownames while reference matrix has rownames")
    }
    if (!base::identical(rn, ref.rn)) {
      if (base::length(rn) != base::length(ref.rn) || !base::setequal(rn, ref.rn) || base::anyDuplicated(rn)) {
        base::stop(label, " rownames do not match reference matrix (must contain identical unique gene IDs)")
      }
      mat <- mat[base::match(ref.rn, rn), , drop = FALSE]
    }
  }
  if (!base::is.null(ref.cn)) {
    if (base::is.null(cn)) {
      base::stop(label, " is missing colnames while reference matrix has colnames")
    }
    if (!base::identical(cn, ref.cn)) {
      if (base::length(cn) != base::length(ref.cn) || !base::setequal(cn, ref.cn) || base::anyDuplicated(cn)) {
        base::stop(label, " colnames do not match reference matrix (must contain identical unique gene IDs)")
      }
      mat <- mat[, base::match(ref.cn, cn), drop = FALSE]
    }
  }
  mat
}

# Map raw weights to non-negative ranking magnitude and integer sign (+1, -1, 0)
.score_and_sign <- function(w, weight.mode = c("magnitude", "signed", "positive")) {
  weight.mode <- base::match.arg(weight.mode)
  w <- base::as.numeric(w)
  bad <- !base::is.finite(w)
  if (weight.mode == "positive") {
    mag <- base::ifelse(bad | (w <= 0), 0, w)
    sgn <- base::ifelse(mag > 0, 1L, 0L)
  } else {
    mag <- base::ifelse(bad, 0, base::abs(w))
    sgn <- base::ifelse(bad | (w == 0), 0L, base::ifelse(w > 0, 1L, -1L))
  }
  base::list(mag = mag, sign = sgn)
}

# Linear indices of candidate edges in a dense matrix (double-safe for self-loop calc)
.dense_edge_index <- function(adj, symmetric) {
  nr <- base::nrow(adj)
  nc <- base::ncol(adj)
  if (symmetric) {
    if (nr != nc) base::stop("symmetric = TRUE requires square adjacency matrices")
    return(base::which(base::upper.tri(adj)))
  }
  rn <- base::rownames(adj)
  cn <- base::colnames(adj)
  n.elem <- base::length(adj)
  if (!base::is.null(rn) && !base::is.null(cn)) {
    common <- base::intersect(rn, cn)
    if (base::length(common) > 0L) {
      self.r <- base::as.double(base::match(common, rn))
      self.c <- base::as.double(base::match(common, cn))
      self.lin <- (self.c - 1) * base::as.double(nr) + self.r
      keep <- base::rep(TRUE, n.elem)
      keep[self.lin] <- FALSE
      return(base::which(keep))
    }
    return(base::seq_len(n.elem))
  }
  d <- base::as.double(base::seq_len(base::min(nr, nc)))
  self.lin <- (d - 1) * base::as.double(nr) + d
  keep <- base::rep(TRUE, n.elem)
  keep[self.lin] <- FALSE
  base::which(keep)
}

# Normalise an edge-list data.frame (from, to, weight) or sparseMatrix to canonical triplet columns
.extract_edge_triplets <- function(obj, symmetric) {
  if (base::inherits(obj, "sparseMatrix")) {
    if (!base::requireNamespace("Matrix", quietly = TRUE)) {
      base::stop("Package 'Matrix' is required to process sparse adjacency matrices")
    }
    if (symmetric && base::nrow(obj) != base::ncol(obj)) {
      base::stop("symmetric = TRUE requires square sparse adjacency matrices")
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
        orig.ii <- ii
        ii <- base::c(orig.ii, jj[off])
        jj <- base::c(jj, orig.ii[off])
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
    i_w <- base::match(TRUE, nms %in% c("weight", "importance", "score", "value", "w", "coef_mean", "coef_abs"), nomatch = 3L)
    from <- base::as.character(obj[[i_from]])
    to <- base::as.character(obj[[i_to]])
    ww <- base::as.numeric(obj[[i_w]])
    keep <- !base::is.na(from) & !base::is.na(to) & base::nzchar(from) & base::nzchar(to) &
      base::is.finite(ww) & (from != to)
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

# Deduplicate key/weight vectors keeping the entry with largest ranking magnitude
.dedup_edges_by_magnitude <- function(keys, weights, weight.mode) {
  ss <- .score_and_sign(weights, weight.mode)
  if (!base::anyDuplicated(keys)) {
    return(base::list(keys = keys, weights = weights, mag = ss$mag, sign = ss$sign))
  }
  o <- base::order(ss$mag, decreasing = TRUE)
  keys <- keys[o]
  weights <- weights[o]
  mag <- ss$mag[o]
  sgn <- ss$sign[o]
  keep.u <- !base::duplicated(keys)
  base::list(keys = keys[keep.u], weights = weights[keep.u], mag = mag[keep.u], sign = sgn[keep.u])
}

#' Prepare tail-score and exact-rank edge matrix from replicate GRN adjacency networks
#' @description Converts a list of replicate weighted adjacency networks into a
#' tool-agnostic edge-by-replicate representation containing exact tie-aware
#' upper-tail ranks \eqn{n_{\ge}}, tail scores \eqn{x = n / n_{\ge} - 1}, and
#' edge signs. Supports dense numeric matrices, sparse \code{Matrix} objects
#' (via exact 53-bit integer composite keys), and edge-list \code{data.frame}s
#' without densifying sparse or edge-list inputs. Automatically validates and
#' aligns permuted row/column names across replicates.
#' @param adj.list list of \code{>= 2} replicate adjacency networks
#' @param symmetric logical; \code{TRUE} for undirected networks (square matrices),
#' \code{FALSE} for directed networks. If \code{NULL}, inferred from \code{adj.list[[1]]}
#' @param top.m optional positive integer pre-filter keeping the union of each
#' replicate's top \code{top.m} active edges; \code{NULL} keeps all candidate/observed edges
#' @param n.total optional total number of candidate edges in the full network
#' @param weight.mode how edge weights are ranked and signed:
#' \code{"magnitude"} (default, rank by \code{|weight|}, preserves signs),
#' \code{"signed"} (rank by \code{|weight|} and require sign agreement during
#' reproducibility assessment), or \code{"positive"} (positive weights only;
#' \code{<= 0} treated as inactive)
#' @return A list of class \code{noisyr_adjacency_edges} holding \code{X} (tail scores),
#' \code{ranks} (exact tie-aware upper-tail ranks, \code{Inf} for inactive/zero edges),
#' \code{signs} (\code{+1L/-1L/0L}), \code{active.counts}, \code{edge.table},
#' \code{top.weights}, \code{consensus.score}, \code{consensus.sign}, and diagnostics.
#' @seealso \code{\link{calculate_edge_topset}}, \code{\link{calculate_edge_concordance}},
#' \code{\link{noisyr_adjacency}}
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
  n.total = NULL,
  weight.mode = c("magnitude", "signed", "positive")
) {
  weight.mode <- base::match.arg(weight.mode)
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
    if (symmetric && dims[1L] != dims[2L]) {
      base::stop("symmetric = TRUE requires square adjacency matrices")
    }
    ref.rn <- base::rownames(first)
    ref.cn <- base::colnames(first)
    for (r in base::seq_len(n.rep)) {
      if (!base::is.matrix(adj.list[[r]]) || !base::identical(base::dim(adj.list[[r]]), dims)) {
        base::stop("All matrices in adj.list must have identical dimensions")
      }
      if (r > 1L && (!base::is.null(ref.rn) || !base::is.null(ref.cn))) {
        adj.list[[r]] <- .align_matrix_to_ref(adj.list[[r]], ref.rn, ref.cn, label = base::paste0("Replicate ", r))
      }
    }
    idx <- .dense_edge_index(first, symmetric)
    n <- base::as.double(base::length(idx))
    if (n < 2) base::stop("Adjacency matrix has fewer than 2 candidate edges")
    top.m <- if (base::is.null(top.m)) base::as.integer(base::min(n, .Machine$integer.max)) else base::min(base::as.integer(top.m), base::as.integer(base::min(n, .Machine$integer.max)))
    if (base::is.na(top.m) || top.m < 2L) base::stop("top.m must be >= 2")

    # Pass 1: union of each replicate's top.m active edges
    keep <- base::logical(base::length(idx))
    active.counts <- base::numeric(n.rep)
    for (r in base::seq_len(n.rep)) {
      ss <- .score_and_sign(adj.list[[r]][idx], weight.mode)
      mag <- ss$mag
      act <- mag > 0
      n.act <- base::sum(act)
      active.counts[r] <- n.act
      if (n.act == 0L) next
      if (n.act <= top.m) {
        keep <- keep | act
      } else {
        pos.w <- mag[act]
        cut <- base::sort.int(pos.w, partial = n.act - top.m + 1L)[n.act - top.m + 1L]
        keep <- keep | (mag >= cut)
      }
    }
    kept <- base::which(keep)
    # If all matrices are completely zero/inactive, preserve an empty active-edge structure cleanly
    n.kept <- base::length(kept)
    X <- base::matrix(0, n.kept, n.rep)
    ranks <- base::matrix(Inf, n.kept, n.rep)
    signs <- base::matrix(0L, n.kept, n.rep)
    top.weights <- base::matrix(0, top.m, n.rep)

    for (r in base::seq_len(n.rep)) {
      ss <- .score_and_sign(adj.list[[r]][idx], weight.mode)
      mag <- ss$mag
      act <- mag > 0
      n.act <- base::sum(act)
      if (n.act == 0L || n.kept == 0L) next
      s.act <- base::sort.int(mag[act], method = "radix")
      k.fill <- base::min(top.m, n.act)
      top.weights[base::seq_len(k.fill), r] <- s.act[n.act:(n.act - k.fill + 1L)]

      mag.k <- mag[kept]
      sgn.k <- ss$sign[kept]
      pos.k <- mag.k > 0
      if (base::any(pos.k)) {
        n.ge <- n.act - base::findInterval(mag.k[pos.k], s.act, left.open = TRUE)
        n.ge <- base::pmax(1, n.ge)
        ranks[pos.k, r] <- n.ge
        X[pos.k, r] <- n / n.ge - 1
        signs[pos.k, r] <- sgn.k[pos.k]
      }
    }

    max.jaccard <- .compute_top_jaccard(ranks, n, top.m, n.rep)

    nr <- dims[1L]
    lin.kept <- idx[kept]
    row.i <- ((lin.kept - 1L) %% nr) + 1L
    col.j <- ((lin.kept - 1L) %/% nr) + 1L
    edge.table <- tibble::tibble(
      from = if (!base::is.null(ref.rn)) ref.rn[row.i] else base::as.character(row.i),
      to = if (!base::is.null(ref.cn)) ref.cn[col.j] else base::as.character(col.j)
    )

    consensus.score <- if (n.kept > 0L) base::rowMeans(base::log2(X + 1)) else base::numeric(0)
    consensus.sign <- if (n.kept > 0L) base::as.integer(base::sign(base::rowSums(signs))) else base::integer(0)
    res <- base::list(
      X = X, ranks = ranks, signs = signs, active.counts = active.counts,
      kept = kept, idx = idx, n = n, n.rep = n.rep, top.m = top.m,
      top.weights = top.weights, symmetric = symmetric, weight.mode = weight.mode,
      dims = dims, rownames = ref.rn, colnames = ref.cn,
      input.type = "dense", edge.table = edge.table,
      consensus.score = consensus.score,
      consensus.sign = consensus.sign,
      consensus.order = if (n.kept > 0L) base::order(consensus.score, decreasing = TRUE) else base::integer(0),
      max.top.jaccard = max.jaccard
    )
    base::class(res) <- "noisyr_adjacency_edges"
    return(res)
  }

  # Sparse Matrix or edge-list data.frame path (zero densification)
  if (is_sparse) {
    dims <- base::dim(first)
    if (symmetric && dims[1L] != dims[2L]) {
      base::stop("symmetric = TRUE requires square sparse adjacency matrices")
    }
    if (base::as.double(dims[1L]) * base::as.double(dims[2L]) > 9007199254740992) {
      base::stop("Sparse matrix dimension product exceeds 2^53 exact composite-key bound")
    }
    ref.rn <- base::rownames(first)
    ref.cn <- base::colnames(first)
    for (r in base::seq_len(n.rep)) {
      if (!base::inherits(adj.list[[r]], "sparseMatrix") || !base::identical(base::dim(adj.list[[r]]), dims)) {
        base::stop("All sparse matrices in adj.list must have identical dimensions")
      }
      if (r > 1L && (!base::is.null(ref.rn) || !base::is.null(ref.cn))) {
        adj.list[[r]] <- .align_matrix_to_ref(adj.list[[r]], ref.rn, ref.cn, label = base::paste0("Replicate ", r))
      }
    }
  } else {
    dims <- NULL
    ref.rn <- NULL
    ref.cn <- NULL
  }

  triplets <- base::lapply(adj.list, .extract_edge_triplets, symmetric = symmetric)

  if (base::is.null(n.total)) {
    if (!base::is.null(dims)) {
      nr <- dims[1L]; nc <- dims[2L]
      if (symmetric) {
        n <- base::as.double(nr) * (nr - 1) / 2
      } else {
        n.self <- if (!base::is.null(ref.rn) && !base::is.null(ref.cn)) {
          base::length(base::intersect(ref.rn, ref.cn))
        } else {
          base::min(nr, nc)
        }
        n <- base::as.double(nr) * nc - n.self
      }
    } else {
      all.from <- base::unique(base::unlist(base::lapply(triplets, `[[`, "from"), use.names = FALSE))
      all.to <- base::unique(base::unlist(base::lapply(triplets, `[[`, "to"), use.names = FALSE))
      if (symmetric) {
        g <- base::length(base::union(all.from, all.to))
        n <- base::as.double(g) * (g - 1) / 2
      } else {
        n.self <- base::length(base::intersect(all.from, all.to))
        n <- base::as.double(base::length(all.from)) * base::length(all.to) - n.self
      }
    }
  } else {
    n <- base::as.double(n.total)
  }

  rep.keys <- base::vector("list", n.rep)
  rep.mag <- base::vector("list", n.rep)
  rep.sgn <- base::vector("list", n.rep)
  active.counts <- base::numeric(n.rep)
  max.nnz <- 0L
  nr.d <- if (is_sparse) base::as.double(dims[1L]) else 0

  for (r in base::seq_len(n.rep)) {
    tr <- triplets[[r]]
    kk <- if (is_sparse) {
      base::as.double(tr$i) + (base::as.double(tr$j) - 1) * nr.d
    } else {
      base::paste(tr$from, tr$to, sep = "\r")
    }
    dd <- .dedup_edges_by_magnitude(kk, tr$weight, weight.mode)
    # Keep only active (mag > 0) edges
    act <- dd$mag > 0
    rep.keys[[r]] <- dd$keys[act]
    rep.mag[[r]] <- dd$mag[act]
    rep.sgn[[r]] <- dd$sign[act]
    active.counts[r] <- base::length(rep.keys[[r]])
    if (active.counts[r] > max.nnz) max.nnz <- base::as.integer(active.counts[r])
  }
  n <- base::max(n, base::as.double(max.nnz))
  if (n < 2) base::stop("Network has fewer than 2 candidate edges")

  top.m.eff <- if (base::is.null(top.m)) base::max(2L, max.nnz) else base::min(base::as.integer(top.m), base::as.integer(base::min(n, .Machine$integer.max)))
  if (base::is.na(top.m.eff) || top.m.eff < 2L) base::stop("top.m must be >= 2")

  top.key.sets <- base::vector("list", n.rep)
  sorted.mag <- base::vector("list", n.rep)
  empty.key <- if (is_sparse) base::numeric(0) else base::character(0)
  for (r in base::seq_len(n.rep)) {
    mm <- rep.mag[[r]]
    m.r <- base::length(mm)
    s <- if (m.r > 0L) base::sort.int(mm, method = "radix") else base::numeric(0)
    sorted.mag[[r]] <- s
    if (m.r == 0L) {
      top.key.sets[[r]] <- empty.key
    } else if (m.r <= top.m.eff) {
      top.key.sets[[r]] <- rep.keys[[r]]
    } else {
      cut <- s[m.r - top.m.eff + 1L]
      top.key.sets[[r]] <- rep.keys[[r]][mm >= cut]
    }
  }
  union.keys <- base::unique(base::unlist(top.key.sets, use.names = FALSE))
  n.kept <- base::length(union.keys)

  X <- base::matrix(0, n.kept, n.rep)
  ranks <- base::matrix(Inf, n.kept, n.rep)
  signs <- base::matrix(0L, n.kept, n.rep)
  top.weights <- base::matrix(0, top.m.eff, n.rep)

  for (r in base::seq_len(n.rep)) {
    s <- sorted.mag[[r]]
    m.r <- base::length(s)
    if (m.r == 0L || n.kept == 0L) next
    k.fill <- base::min(top.m.eff, m.r)
    top.weights[base::seq_len(k.fill), r] <- s[m.r:(m.r - k.fill + 1L)]
    pos <- base::match(union.keys, rep.keys[[r]])
    present <- !base::is.na(pos)
    if (base::any(present)) {
      m.present <- rep.mag[[r]][pos[present]]
      n.ge <- m.r - base::findInterval(m.present, s, left.open = TRUE)
      n.ge <- base::pmax(1, n.ge)
      ranks[present, r] <- n.ge
      X[present, r] <- n / n.ge - 1
      signs[present, r] <- rep.sgn[[r]][pos[present]]
    }
  }

  max.jaccard <- .compute_top_jaccard(ranks, n, top.m.eff, n.rep)

  if (n.kept == 0L) {
    edge.table <- tibble::tibble(from = base::character(0), to = base::character(0))
  } else if (is_sparse) {
    k0 <- union.keys - 1
    row.i <- base::as.integer((k0 %% nr.d) + 1)
    col.j <- base::as.integer((k0 %/% nr.d) + 1)
    edge.table <- tibble::tibble(
      from = if (!base::is.null(ref.rn)) ref.rn[row.i] else base::as.character(row.i),
      to = if (!base::is.null(ref.cn)) ref.cn[col.j] else base::as.character(col.j)
    )
  } else {
    parts <- base::strsplit(union.keys, "\r", fixed = TRUE)
    edge.table <- tibble::tibble(
      from = base::vapply(parts, `[[`, base::character(1), 1L),
      to = base::vapply(parts, `[[`, base::character(1), 2L)
    )
  }
  consensus.score <- if (n.kept > 0L) base::rowMeans(base::log2(X + 1)) else base::numeric(0)
  consensus.sign <- if (n.kept > 0L) base::as.integer(base::sign(base::rowSums(signs))) else base::integer(0)

  res <- base::list(
    X = X, ranks = ranks, signs = signs, active.counts = active.counts,
    kept = base::seq_len(n.kept), idx = NULL, n = n, n.rep = n.rep,
    top.m = top.m.eff, top.weights = top.weights, symmetric = symmetric,
    weight.mode = weight.mode, dims = dims, rownames = ref.rn, colnames = ref.cn,
    input.type = if (is_sparse) "sparse" else "edgelist",
    edge.table = edge.table, edge.keys = union.keys,
    consensus.score = consensus.score,
    consensus.sign = consensus.sign,
    consensus.order = if (n.kept > 0L) base::order(consensus.score, decreasing = TRUE) else base::integer(0),
    max.top.jaccard = max.jaccard
  )
  base::class(res) <- "noisyr_adjacency_edges"
  res
}

# Double-safe top-edge overlap Jaccard diagnostic (no integer overflow on large n)
.compute_top_jaccard <- function(ranks, n, top.m, n.rep) {
  if (base::nrow(ranks) == 0L || n.rep < 2L) return(0)
  k.chk <- base::max(2, base::min(base::as.double(top.m), base::floor(0.20 * base::as.double(n))))
  max.jaccard <- 0
  for (a in base::seq_len(n.rep - 1L)) {
    ma <- base::is.finite(ranks[, a]) & (ranks[, a] <= k.chk)
    for (b in (a + 1L):n.rep) {
      mb <- base::is.finite(ranks[, b]) & (ranks[, b] <= k.chk)
      uni <- base::sum(ma | mb)
      if (uni > 0L) max.jaccard <- base::max(max.jaccard, base::sum(ma & mb) / uni)
    }
  }
  max.jaccard
}

# Build geometric K grid bounded cleanly within exact retained top.m / c_factor
.build_topset_grid <- function(n, max.active, top.m, c.factor, grid.ratio = 1.20) {
  if (max.active < 2) return(base::numeric(0))
  # Ensure T_g = floor(c.factor * K_g) stays within top.m when pre-filtered,
  # and stays strictly below n so null p0 < 1
  k.cap.topm <- if (top.m < n) base::floor(top.m / c.factor) else base::floor(n / (1.05 * c.factor))
  k.max <- base::min(base::as.double(max.active), base::as.double(k.cap.topm), base::floor(0.95 * n))
  if (k.max < 2) k.max <- base::min(base::as.double(max.active), base::floor(0.5 * n))
  if (k.max < 2) return(base::numeric(0))
  k.min <- base::min(k.max, base::max(5, base::min(15, base::floor(k.max / 4))))
  min.step <- if (k.max >= 200) 5 else 2
  ks <- k.min
  cur <- k.min
  while (cur < k.max) {
    nxt <- base::max(cur + min.step, base::round(cur * grid.ratio))
    if (nxt >= k.max) {
      if (k.max > cur) ks <- base::c(ks, k.max)
      break
    }
    ks <- base::c(ks, nxt)
    cur <- nxt
  }
  base::unique(base::as.double(ks))
}

#' Geometric-grid top-set overlap reproducibility across replicate GRNs
#' @description Evaluates both local-shell and cumulative top-set overlap across
#' independent replicate GRNs on a geometric cutoff grid \eqn{K_1 < \dots < K_G}:
#' \deqn{\text{shell\_overlap}_{j \to k}(K_g) = \frac{|(S_j(K_g) \setminus S_j(K_{g-1})) \cap S_k(\lfloor c K_g \rfloor)|}{|S_j(K_g) \setminus S_j(K_{g-1})|}}
#' with exact tie-aware hypergeometric null expectation \eqn{p_0} (unsigned or
#' empirical sign-adjusted when \code{sign.aware = TRUE}) and exact conditional
#' null standard error \eqn{\text{SE}_0}. Because evaluation operates directly
#' in set-cardinality \eqn{K} space rather than arithmetic-mean sliding windows,
#' \eqn{K^*} tracks the true network size across orders of magnitude, tolerates
#' intra-signal rank noise, and cleanly abstains (\eqn{K = 0}) when no signal
#' rises above the null.
#' @param edges a \code{noisyr_adjacency_edges} object from
#' \code{\link{prepare_adjacency_edges}} or
#' \code{\link{prepare_adjacency_edges_streaming}}
#' @param delta log2 tolerance factor (\eqn{c = 2^{\delta}}); default 1 (\eqn{c = 2})
#' @param null.adjust logical; subtract exact tie-aware hypergeometric null
#' expectation \eqn{p_0}; default \code{TRUE}
#' @param sign.aware logical or \code{NULL}; if \code{NULL}, defaults to
#' \code{identical(edges$weight.mode, "signed")}
#' @param grid.k optional numeric vector of strictly increasing positive cutoff
#' sizes \eqn{K}; auto-constructed geometrically if \code{NULL}
#' @param grid.ratio geometric spacing multiplier for automatic grid; default 1.20
#' @return An object of class \code{noisyr_topset_curves} containing \code{grid.k},
#' \code{shell_overlap}, \code{shell_excess}, \code{shell_p0}, \code{shell_z},
#' \code{shell_n}, \code{cum_overlap}, \code{cum_excess}, \code{cum_p0},
#' \code{cum_z}, \code{cum_n}, and summary matrices for plotting.
#' @seealso \code{\link{noisyr_adjacency}}, \code{\link{adjacency_edges_from_curves}}
#' @export
#' @examples
#' set.seed(1)
#' reps <- lapply(1:3, function(r) {
#'   m <- matrix(stats::rlnorm(400, 0, 0.4), 20, 20)
#'   m[1:25] <- m[1:25] + 10
#'   diag(m) <- 0
#'   m
#' })
#' edges <- prepare_adjacency_edges(reps, symmetric = FALSE)
#' ts <- calculate_edge_topset(edges)
#' dim(ts$shell_excess)
calculate_edge_topset <- function(
  edges,
  delta = 1,
  null.adjust = TRUE,
  sign.aware = NULL,
  grid.k = NULL,
  grid.ratio = 1.20
) {
  if (!base::inherits(edges, "noisyr_adjacency_edges")) {
    base::stop("edges must be a noisyr_adjacency_edges object")
  }
  c.factor <- 2^base::as.double(delta)
  if (!base::is.finite(c.factor) || c.factor < 1) {
    base::stop("delta must be finite and >= 0")
  }
  if (base::is.null(sign.aware)) {
    sign.aware <- base::identical(edges$weight.mode, "signed")
  }
  null.adj <- base::isTRUE(null.adjust)
  n.rep <- edges$n.rep
  n <- base::as.double(edges$n)
  max.active <- if (!base::is.null(edges$active.counts)) base::max(edges$active.counts) else base::nrow(edges$X)

  if (base::is.null(grid.k)) {
    grid.k <- .build_topset_grid(n, max.active, edges$top.m, c.factor, grid.ratio = grid.ratio)
  } else {
    grid.k <- base::sort(base::unique(base::as.double(grid.k[base::is.finite(grid.k) & grid.k >= 1 & grid.k <= n])))
  }

  if (base::length(grid.k) == 0L || base::nrow(edges$X) == 0L || max.active < 2) {
    empty.m <- base::matrix(NA_real_, 0L, n.rep)
    res <- base::list(
      grid.k = base::numeric(0), c.factor = c.factor, delta = delta,
      sign.aware = base::isTRUE(sign.aware), null.adjust = null.adj,
      n = n, n.rep = n.rep, all.empty = TRUE,
      shell_overlap = empty.m, shell_excess = empty.m, shell_p0 = empty.m,
      shell_z = empty.m, shell_n = empty.m,
      cum_overlap = empty.m, cum_excess = empty.m, cum_p0 = empty.m,
      cum_z = empty.m, cum_n = empty.m,
      expression.matrix = edges$X,
      expression.levels = empty.m,
      expression.levels.similarity = empty.m
    )
    base::class(res) <- "noisyr_topset_curves"
    return(res)
  }

  ranks <- edges$ranks
  if (base::is.null(ranks)) {
    ranks <- base::ifelse(edges$X > 0, n / (edges$X + 1), Inf)
  }
  if (!base::is.double(ranks)) base::storage.mode(ranks) <- "double"
  signs <- edges$signs
  if (base::is.null(signs)) {
    signs <- base::matrix(base::ifelse(base::is.finite(ranks), 1L, 0L), base::nrow(ranks), n.rep)
  }
  if (!base::is.integer(signs)) base::storage.mode(signs) <- "integer"

  out <- .Call(
    .C_noisyr_topset_overlap_c,
    ranks, signs, grid.k, base::as.double(c.factor), n,
    base::isTRUE(sign.aware), null.adj
  )

  # Populate compatible ascending tail-score matrices for plotting / Shiny
  rev.idx <- base::rev(base::seq_along(grid.k))
  tail.lvls <- base::matrix(base::rep(n / grid.k[rev.idx] - 1, n.rep), ncol = n.rep)
  res <- base::c(
    base::list(
      grid.k = grid.k, c.factor = c.factor, delta = delta,
      sign.aware = base::isTRUE(sign.aware), null.adjust = null.adj,
      n = n, n.rep = n.rep, all.empty = FALSE
    ),
    out,
    base::list(
      expression.matrix = edges$X,
      expression.levels = tail.lvls,
      expression.levels.similarity = out$shell_excess[rev.idx, , drop = FALSE]
    )
  )
  base::class(res) <- "noisyr_topset_curves"
  res
}

#' Concordance similarity across replicate networks (sliding-window method)
#' @description Computes an \eqn{O(n \cdot R)} window-averaged reproducibility
#' (concordance) curve for a tail-score matrix \code{X} (edges x replicates).
#' Retained alongside \code{\link{calculate_edge_topset}} for sliding-window
#' concordance exploration and compatibility.
#' @param X numeric matrix of tail scores (edges x replicates), as produced by
#' \code{\link{prepare_adjacency_edges}}
#' @param n.elements.per.window integer window size (number of edges)
#' @param n.step.fraction step size as a fraction of the window size; default 0.05
#' @param delta allowed drop in \eqn{\log_2} tail score; default 1
#' @param n.cores number of cores for parallelising across replicates on unix-alikes
#' @param null.adjust logical; subtract the independence baseline
#' \eqn{p_0 = \min(1, 2^{-(L_j - \delta)})}; default \code{TRUE}
#' @return A list with slots \code{expression.matrix}, \code{expression.levels},
#' and \code{expression.levels.similarity}.
#' @seealso \code{\link{calculate_edge_topset}}, \code{\link{noisyr_adjacency}}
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
  n.cores = 1L,
  null.adjust = TRUE
) {
  if (!base::is.matrix(X) || base::ncol(X) < 2L) {
    base::stop("X must be a numeric matrix with at least 2 replicate columns")
  }
  if (!base::is.double(X)) base::storage.mode(X) <- "double"
  n <- base::nrow(X)
  n.rep <- base::ncol(X)
  if (n == 0L) {
    return(base::list(
      expression.matrix = X,
      expression.levels = base::matrix(NA_real_, 0L, n.rep),
      expression.levels.similarity = base::matrix(NA_real_, 0L, n.rep)
    ))
  }
  L <- base::log2(base::pmax(X, 0) + 1)
  L[!base::is.finite(X)] <- NA_real_
  w <- base::as.integer(n.elements.per.window)
  if (base::is.na(w) || w < 1L || w > n) {
    base::stop("n.elements.per.window must be between 1 and nrow(X)")
  }
  step <- base::max(1L, base::as.integer(base::floor(w * n.step.fraction)))
  starts <- base::as.integer(base::seq(1L, n - w + 1L, step))
  use.c <- base::exists(".C_noisyr_concordance_col_c", inherits = TRUE)
  delta.d <- base::as.double(delta)
  null.adj <- base::isTRUE(null.adjust)

  process_rep <- function(j) {
    o <- base::order(L[, j], na.last = TRUE)
    if (use.c) {
      return(.Call(.C_noisyr_concordance_col_c, L, X, base::as.integer(j),
                   base::as.integer(o), starts, w, delta.d, null.adj))
    }
    lref <- L[o, j]
    xref <- X[o, j]
    thr <- lref - delta.d
    other <- L[o, -j, drop = FALSE]
    hit <- base::rowMeans(other >= thr, na.rm = TRUE)
    hit[base::is.nan(hit) | !base::is.finite(lref) | !base::is.finite(xref)] <- NA_real_
    if (null.adj) {
      p0 <- base::ifelse(thr <= 0, 1, base::pmin(1, 2^(-thr)))
      hit <- hit - p0
    }
    valid <- base::is.finite(hit)
    hit.z <- base::ifelse(valid, hit, 0)
    x.z <- base::ifelse(valid, xref, 0)
    cs <- base::c(0, base::cumsum(hit.z))
    cx <- base::c(0, base::cumsum(x.z))
    cn <- base::c(0L, base::cumsum(base::as.integer(valid)))
    cnt <- cn[starts + w] - cn[starts]
    base::list(
      levels = base::ifelse(cnt > 0L, (cx[starts + w] - cx[starts]) / cnt, NA_real_),
      similarity = base::ifelse(cnt > 0L, (cs[starts + w] - cs[starts]) / cnt, NA_real_)
    )
  }

  if (n.cores > 1L && .Platform$OS.type == "unix") {
    avail.cores <- parallel::detectCores()
    if (!base::is.na(avail.cores) && avail.cores >= 1L) {
      n.cores <- base::min(base::as.integer(n.cores), avail.cores, n.rep)
    }
    by.rep <- parallel::mclapply(base::seq_len(n.rep), process_rep, mc.cores = n.cores)
    failed <- base::vapply(by.rep, function(el) base::is.null(el) || base::inherits(el, "try-error"), base::logical(1))
    if (base::any(failed)) {
      bad <- by.rep[[base::which(failed)[1L]]]
      msg <- if (base::is.null(bad)) "parallel worker terminated unexpectedly (returned NULL)" else base::as.character(bad)
      base::stop("Concordance calculation failed: ", msg)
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

# Read per-replicate K* from a noisyr_topset_curves object with calibrated abstention
.read_topset_k <- function(curves, similarity.threshold = 0.3, z.min = 3.0) {
  n.rep <- curves$n.rep
  G <- base::length(curves$grid.k)
  if (base::isTRUE(curves$all.empty) || G == 0L) {
    return(base::list(
      n.ge = base::rep(0, n.rep),
      tau.used = base::rep(NA_real_, n.rep),
      peak.excess = base::rep(0, n.rep),
      status = "insufficient_evidence"
    ))
  }
  grid.k <- curves$grid.k
  use.z <- base::isTRUE(curves$null.adjust) && base::is.finite(z.min) && z.min > 0
  auto.mode <- base::is.character(similarity.threshold) && base::identical(similarity.threshold[1L], "auto")

  n.ge <- base::numeric(n.rep)
  tau.used <- base::numeric(n.rep)
  peak.excess <- base::numeric(n.rep)

  for (j in base::seq_len(n.rep)) {
    sh <- curves$shell_excess[, j]
    sh.z <- curves$shell_z[, j]
    cu <- curves$cum_excess[, j]
    cu.z <- curves$cum_z[, j]

    sh.fin <- base::is.finite(sh)
    cu.fin <- base::is.finite(cu)
    sh.sig <- sh.fin & (!use.z | (base::is.finite(sh.z) & sh.z >= z.min))
    cu.sig <- cu.fin & (!use.z | (base::is.finite(cu.z) & cu.z >= z.min))

    all.fin <- base::c(sh[sh.fin], cu[cu.fin])
    peak.excess[j] <- if (base::length(all.fin) > 0L) base::max(all.fin) else 0

    if (auto.mode) {
      # Anchor auto threshold to smooth cumulative plateau peak (clamped to [0.15, 0.30])
      sig.cu <- cu[cu.sig]
      sig.all <- base::c(sig.cu, sh[sh.sig])
      if (base::length(sig.all) == 0L || base::max(sig.all) < 0.08) {
        tau.j <- 0.15
        tau.used[j] <- tau.j
        n.ge[j] <- 0
        next
      }
      ref.peak <- if (base::length(sig.cu) > 0L) base::max(sig.cu) else base::max(sig.all)
      tau.j <- base::max(0.15, base::min(0.30, 0.40 * ref.peak))
    } else {
      tau.j <- base::as.numeric(similarity.threshold[1L])
    }
    tau.used[j] <- tau.j

    cu.pass <- cu.sig & (cu >= tau.j)
    sh.pass <- sh.sig & (sh >= tau.j)
    if (!base::any(cu.pass) && !base::any(sh.pass)) {
      n.ge[j] <- 0
      next
    }

    # Anchor at the strongest statistically significant plateau (handles shuffled equal-strength blocks)
    if (base::any(cu.pass)) {
      cand.cu <- base::which(cu.pass)
      g.peak <- cand.cu[base::which.max(cu[cand.cu])]
    } else {
      cand.sh <- base::which(sh.pass)
      g.peak <- cand.sh[base::which.max(sh[cand.sh])]
    }

    # Scan outward from g.peak along shell reproducibility; stop only upon a sustained
    # drop (two consecutive populated shells failing tau.j) so single-shell finite-sample
    # dips at small K cannot prematurely truncate a long reproducible plateau.
    g.last <- g.peak
    if (g.peak < G) {
      g <- g.peak + 1L
      consec.fail <- 0L
      while (g <= G) {
        if (!sh.fin[g]) {
          g <- g + 1L
          next
        }
        if (sh.pass[g]) {
          g.last <- g
          consec.fail <- 0L
        } else {
          consec.fail <- consec.fail + 1L
          if (consec.fail >= 2L) break
        }
        g <- g + 1L
      }
    }

    # Smooth linear interpolation between last passing shell and first failing populated shell
    k.star <- grid.k[g.last]
    if (g.last < G) {
      rem <- (g.last + 1L):G
      next.fin <- rem[sh.fin[rem]]
      if (base::length(next.fin) > 0L) {
        g.next <- next.fin[1L]
        y1 <- if (sh.fin[g.last]) sh[g.last] else cu[g.last]
        y2 <- sh[g.next]
        if (base::is.finite(y1) && base::is.finite(y2) && y1 > tau.j && y2 < tau.j && y1 > y2) {
          frac <- (y1 - tau.j) / (y1 - y2)
          k.star <- grid.k[g.last] + frac * (grid.k[g.next] - grid.k[g.last])
        }
      }
    }
    n.ge[j] <- base::max(1, base::round(k.star))
  }

  status <- if (base::all(n.ge == 0)) "no_crossing" else "ok"
  base::list(n.ge = n.ge, tau.used = tau.used, peak.excess = peak.excess, status = status)
}

# Compute per-edge reproducibility metadata (support, sign agreement, local reproducibility)
.annotate_selected_edges <- function(sel.tbl, edges, curves, k, sel.rows = NULL) {
  n.sel <- base::nrow(sel.tbl)
  if (n.sel == 0L) {
    sel.tbl$replicate_support <- base::numeric(0)
    if (base::identical(edges$weight.mode, "signed")) {
      sel.tbl$sign <- base::integer(0)
      sel.tbl$sign_agreement <- base::numeric(0)
    }
    sel.tbl$local_reproducibility <- base::numeric(0)
    return(sel.tbl)
  }

  # Match selected edges into edges$edge.table if sel.rows not already provided
  if (base::is.null(sel.rows)) {
    if (base::nrow(edges$edge.table) > 0L) {
      k.sel <- base::paste(sel.tbl$from, sel.tbl$to, sep = "\r")
      k.ref <- base::paste(edges$edge.table$from, edges$edge.table$to, sep = "\r")
      sel.rows <- base::match(k.sel, k.ref)
    } else {
      sel.rows <- base::rep(NA_integer_, n.sel)
    }
  }

  c.fac <- if (base::inherits(curves, "noisyr_topset_curves")) curves$c.factor else 2
  rank.cut <- base::floor(c.fac * base::max(1, k))
  ranks <- edges$ranks
  signs <- edges$signs
  n.rep <- edges$n.rep

  support <- base::rep(0, n.sel)
  sign.col <- base::integer(n.sel)
  sign.agr <- base::rep(NA_real_, n.sel)
  matched <- !base::is.na(sel.rows)

  if (base::any(matched) && !base::is.null(ranks) && base::nrow(ranks) > 0L) {
    rm <- ranks[sel.rows[matched], , drop = FALSE]
    in.set <- base::is.finite(rm) & (rm <= rank.cut)
    support[matched] <- base::rowMeans(in.set)
    if (!base::is.null(signs)) {
      sm <- signs[sel.rows[matched], , drop = FALSE]
      if ("sign" %in% base::names(sel.tbl)) {
        ref.s <- sel.tbl$sign[matched]
      } else {
        ref.s <- base::as.integer(base::sign(base::rowSums(sm * in.set)))
        sign.col[matched] <- ref.s
      }
      n.supp <- base::rowSums(in.set)
      same.s <- base::rowSums(in.set & (sm == ref.s) & (ref.s != 0L))
      sign.agr[matched] <- base::ifelse(n.supp > 0L, same.s / n.supp, NA_real_)
    }
  }

  # Interpolate local excess reproducibility along the curve at each edge's rank 1..n.sel
  local.rep <- base::rep(NA_real_, n.sel)
  if (base::inherits(curves, "noisyr_topset_curves") && base::length(curves$grid.k) > 0L) {
    mean.sh <- base::rowMeans(curves$shell_excess, na.rm = TRUE)
    ok.g <- base::is.finite(mean.sh)
    if (base::sum(ok.g) >= 2L) {
      local.rep <- stats::approx(curves$grid.k[ok.g], mean.sh[ok.g],
                                 xout = base::seq_len(n.sel), rule = 2)$y
    } else if (base::sum(ok.g) == 1L) {
      local.rep <- base::rep(mean.sh[ok.g], n.sel)
    }
  }

  if (base::identical(edges$weight.mode, "signed") && !("sign" %in% base::names(sel.tbl))) {
    sel.tbl$sign <- sign.col
  }
  sel.tbl$replicate_support <- support
  if (base::identical(edges$weight.mode, "signed")) {
    sel.tbl$sign_agreement <- sign.agr
  }
  sel.tbl$local_reproducibility <- local.rep
  sel.tbl
}

#' Read thresholded GRN edges from precomputed curves
#' @description Fast second step of \code{\link{noisyr_adjacency}}: reads off
#' per-replicate edge counts, raw weight thresholds, status (\code{"ok"},
#' \code{"no_crossing"}, or \code{"insufficient_evidence"}), and selected edges
#' at any \code{similarity.threshold} (or \code{"auto"} for top-set curves).
#' Cleanly abstains (\code{n.edges = 0L}) when no reproducible signal crosses
#' the threshold. When \code{full.adj} is supplied, applies the derived edge
#' count \eqn{K} to the deduplicated, name-aligned full-data network ranking.
#' @param curves output of \code{\link{calculate_edge_topset}} or
#' \code{\link{calculate_noise_threshold_curves}}
#' @param edges output of \code{\link{prepare_adjacency_edges}} or
#' \code{\link{prepare_adjacency_edges_streaming}}
#' @param similarity.threshold reproducibility threshold (numeric, or
#' \code{"auto"} for \code{noisyr_topset_curves}); default 0.3
#' @param full.adj optional full-data adjacency network (dense matrix, sparse
#' \code{Matrix}, or edge-list \code{data.frame}) to threshold at \eqn{K}
#' @param z.min minimum analytical hypergeometric Z-score required when
#' \code{curves} is a null-adjusted \code{noisyr_topset_curves} object; default 3.0
#' @return A list containing \code{status}, \code{n.edges}, \code{n.ge},
#' \code{tail.threshold}, \code{weight.threshold}, \code{tau.used},
#' \code{peak.reproducibility}, \code{selected.edges}, and \code{selected}.
#' @seealso \code{\link{noisyr_adjacency}}, \code{\link{calculate_edge_topset}}
#' @export
adjacency_edges_from_curves <- function(
  curves,
  edges,
  similarity.threshold = 0.3,
  full.adj = NULL,
  z.min = 3.0
) {
  n.rep <- edges$n.rep
  n <- base::as.double(edges$n)
  active.counts <- if (!base::is.null(edges$active.counts)) edges$active.counts else base::rep(base::nrow(edges$X), n.rep)

  if (base::inherits(curves, "noisyr_topset_curves")) {
    rd <- .read_topset_k(curves, similarity.threshold = similarity.threshold, z.min = z.min)
    n.ge <- rd$n.ge
    tau.used <- rd$tau.used
    peak.rep <- rd$peak.excess
    status <- rd$status
    thr <- base::ifelse(n.ge > 0, n / n.ge - 1, Inf)
  } else {
    # Legacy noisyr_threshold_curves (concordance / correlation / distance)
    tau.val <- if (base::is.character(similarity.threshold)) 0.3 else base::as.numeric(similarity.threshold[1L])
    tau.used <- base::rep(tau.val, n.rep)
    if (base::isTRUE(curves$all.na) || base::nrow(edges$X) == 0L || base::all(active.counts == 0)) {
      n.ge <- base::rep(0, n.rep)
      thr <- base::rep(Inf, n.rep)
      peak.rep <- base::rep(0, n.rep)
      status <- "insufficient_evidence"
    } else {
      thr.raw <- base::suppressMessages(noisyr::noise_thresholds_from_curves(curves, tau.val))
      thr <- base::rep_len(base::as.numeric(thr.raw), n.rep)
      peak.rep <- base::rep(NA_real_, n.rep)
      n.ge <- base::numeric(n.rep)
      if (curves$approach %in% c("Boxplot", "Line_plot") && !base::is.null(curves$by.sample)) {
        for (r in base::seq_len(n.rep)) {
          yv <- curves$by.sample[[r]]$y
          fin <- base::is.finite(yv)
          peak.rep[r] <- if (base::any(fin)) base::max(yv[fin]) else 0
          crossed <- if (curves$approach == "Boxplot") base::any(fin & (yv >= tau.val)) else base::any(fin & (yv > tau.val))
          if (!crossed || active.counts[r] == 0 || !base::is.finite(thr[r])) {
            n.ge[r] <- 0
            thr[r] <- Inf
          } else {
            # Account for log2(x+1) Boxplot scale cleanly
            denom <- if (curves$approach == "Boxplot") thr[r] else (thr[r] + 1)
            n.ge[r] <- base::min(active.counts[r], base::max(1, base::round(n / base::max(1, denom))))
          }
        }
      } else {
        for (r in base::seq_len(n.rep)) {
          if (active.counts[r] == 0 || !base::is.finite(thr[r])) {
            n.ge[r] <- 0
            thr[r] <- Inf
          } else {
            n.ge[r] <- base::min(active.counts[r], base::max(1, base::round(n / (thr[r] + 1))))
          }
        }
      }
      status <- if (base::all(n.ge == 0)) "no_crossing" else "ok"
    }
  }

  # Boundary check when pre-filtered
  if (edges$top.m < n && base::any(n.ge > 0)) {
    lim <- if (base::inherits(curves, "noisyr_topset_curves")) {
      0.9 * (edges$top.m / curves$c.factor)
    } else {
      0.9 * edges$top.m
    }
    if (base::any(n.ge > lim)) {
      base::warning("noise threshold close to the top.m pre-filter boundary; increase top.m")
    }
  }

  weight.thr <- base::vapply(base::seq_len(n.rep), function(r) {
    if (n.ge[r] <= 0 || base::nrow(edges$top.weights) == 0L) return(Inf)
    edges$top.weights[base::min(base::as.integer(n.ge[r]), base::nrow(edges$top.weights)), r]
  }, base::numeric(1))

  k <- base::as.integer(base::min(base::round(stats::median(n.ge)), base::nrow(edges$X)))
  if (base::is.na(k) || k < 0L) k <- 0L
  if (k == 0L && status == "ok") status <- "no_crossing"

  if (k == 0L) {
    if (status == "no_crossing") {
      pk <- base::suppressWarnings(base::max(peak.rep, na.rm = TRUE))
      if (base::is.finite(pk)) {
        base::message(
          "No reproducible GRN edges crossed similarity.threshold = ", similarity.threshold,
          " (peak excess reproducibility = ", base::round(pk, 3), "); returning K = 0. ",
          "Consider similarity.threshold = 'auto', a lower threshold, or fewer/larger cell folds."
        )
      }
    }
    empty.tbl <- tibble::tibble(from = base::character(0), to = base::character(0), score = base::numeric(0))
    empty.tbl <- .annotate_selected_edges(empty.tbl, edges, curves, 0L)
    out.zero <- base::list(
      status = status, n.edges = 0L, n.ge = n.ge, tail.threshold = thr,
      weight.threshold = weight.thr, tau.used = tau.used, peak.reproducibility = peak.rep,
      selected.edges = empty.tbl, selected = if (!base::is.null(edges$idx)) base::integer(0) else NULL
    )
    if (!base::is.null(full.adj)) out.zero$full.weight.threshold <- Inf
    return(out.zero)
  }

  weight.mode <- if (!base::is.null(edges$weight.mode)) edges$weight.mode else "magnitude"

  if (!base::is.null(full.adj)) {
    if (base::is.matrix(full.adj)) {
      if (!base::is.null(edges$dims) && !base::identical(base::dim(full.adj), edges$dims)) {
        base::stop("full.adj dimensions must match replicate adjacency matrices")
      }
      if (!base::is.null(edges$rownames) || !base::is.null(edges$colnames)) {
        full.adj <- .align_matrix_to_ref(full.adj, edges$rownames, edges$colnames, label = "full.adj")
      }
      idx <- .dense_edge_index(full.adj, edges$symmetric)
      raw.w <- base::as.numeric(full.adj[idx])
      ss <- .score_and_sign(raw.w, weight.mode)
      act <- base::which(ss$mag > 0)
      k.full <- base::min(k, base::length(act))
      if (k.full == 0L) {
        empty.tbl <- tibble::tibble(from = base::character(0), to = base::character(0), score = base::numeric(0))
        empty.tbl <- .annotate_selected_edges(empty.tbl, edges, curves, 0L)
        return(base::list(
          status = "insufficient_evidence", n.edges = 0L, n.ge = n.ge, tail.threshold = thr,
          weight.threshold = weight.thr, full.weight.threshold = Inf,
          tau.used = tau.used, peak.reproducibility = peak.rep,
          selected.edges = empty.tbl, selected = base::integer(0)
        ))
      }
      top.i <- act[base::order(ss$mag[act], decreasing = TRUE)[base::seq_len(k.full)]]
      lin.sel <- idx[top.i]
      nr <- base::nrow(full.adj)
      rn <- base::rownames(full.adj)
      cn <- base::colnames(full.adj)
      ri <- ((lin.sel - 1L) %% nr) + 1L
      cj <- ((lin.sel - 1L) %/% nr) + 1L
      sel.tbl <- tibble::tibble(
        from = if (!base::is.null(rn)) rn[ri] else base::as.character(ri),
        to = if (!base::is.null(cn)) cn[cj] else base::as.character(cj),
        score = raw.w[top.i]
      )
      if (weight.mode == "signed") sel.tbl$sign <- ss$sign[top.i]
      sel.tbl <- .annotate_selected_edges(sel.tbl, edges, curves, k.full)
      return(base::list(
        status = status, n.edges = k.full, n.ge = n.ge, tail.threshold = thr,
        weight.threshold = weight.thr,
        full.weight.threshold = ss$mag[top.i[k.full]],
        tau.used = tau.used, peak.reproducibility = peak.rep,
        selected.edges = sel.tbl, selected = lin.sel
      ))
    }

    # Sparse Matrix or edge-list full.adj: align dimnames & deduplicate cleanly
    if (base::inherits(full.adj, "sparseMatrix")) {
      if (!base::is.null(edges$dims) && !base::identical(base::dim(full.adj), edges$dims)) {
        base::stop("full.adj dimensions must match replicate adjacency matrices")
      }
      if (!base::is.null(edges$rownames) || !base::is.null(edges$colnames)) {
        full.adj <- .align_matrix_to_ref(full.adj, edges$rownames, edges$colnames, label = "full.adj")
      }
    }
    tr <- .extract_edge_triplets(full.adj, edges$symmetric)
    if (!base::is.null(tr$i)) {
      from.all <- if (!base::is.null(tr$rownames)) tr$rownames[tr$i] else base::as.character(tr$i)
      to.all <- if (!base::is.null(tr$colnames)) tr$colnames[tr$j] else base::as.character(tr$j)
    } else {
      from.all <- tr$from
      to.all <- tr$to
    }
    kk <- base::paste(from.all, to.all, sep = "\r")
    dd <- .dedup_edges_by_magnitude(kk, tr$weight, weight.mode)
    act <- base::which(dd$mag > 0)
    k.full <- base::min(k, base::length(act))
    if (k.full == 0L) {
      empty.tbl <- tibble::tibble(from = base::character(0), to = base::character(0), score = base::numeric(0))
      empty.tbl <- .annotate_selected_edges(empty.tbl, edges, curves, 0L)
      return(base::list(
        status = "insufficient_evidence", n.edges = 0L, n.ge = n.ge, tail.threshold = thr,
        weight.threshold = weight.thr, full.weight.threshold = Inf,
        tau.used = tau.used, peak.reproducibility = peak.rep,
        selected.edges = empty.tbl, selected = NULL
      ))
    }
    top.i <- act[base::order(dd$mag[act], decreasing = TRUE)[base::seq_len(k.full)]]
    parts <- base::strsplit(dd$keys[top.i], "\r", fixed = TRUE)
    sel.tbl <- tibble::tibble(
      from = base::vapply(parts, `[[`, base::character(1), 1L),
      to = base::vapply(parts, `[[`, base::character(1), 2L),
      score = dd$weights[top.i]
    )
    if (weight.mode == "signed") sel.tbl$sign <- dd$sign[top.i]
    sel.tbl <- .annotate_selected_edges(sel.tbl, edges, curves, k.full)
    return(base::list(
      status = status, n.edges = k.full, n.ge = n.ge, tail.threshold = thr,
      weight.threshold = weight.thr,
      full.weight.threshold = dd$mag[top.i[k.full]],
      tau.used = tau.used, peak.reproducibility = peak.rep,
      selected.edges = sel.tbl, selected = NULL
    ))
  }

  sel.rows <- edges$consensus.order[base::seq_len(k)]
  sel.tbl <- tibble::tibble(
    from = edges$edge.table$from[sel.rows],
    to = edges$edge.table$to[sel.rows],
    score = edges$consensus.score[sel.rows]
  )
  if (weight.mode == "signed" && !base::is.null(edges$consensus.sign)) {
    sel.tbl$sign <- edges$consensus.sign[sel.rows]
  }
  sel.tbl <- .annotate_selected_edges(sel.tbl, edges, curves, k, sel.rows = sel.rows)
  sel.lin <- if (!base::is.null(edges$idx)) edges$idx[edges$kept[sel.rows]] else NULL

  base::list(
    status = status, n.edges = k, n.ge = n.ge, tail.threshold = thr,
    weight.threshold = weight.thr, tau.used = tau.used,
    peak.reproducibility = peak.rep,
    selected.edges = sel.tbl, selected = sel.lin
  )
}

#' Noise threshold estimation for weighted GRN adjacency networks
#' @description Extends noisyR to weighted gene regulatory network (GRN)
#' adjacency matrices or edge lists inferred across independent replicates
#' (disjoint cell folds or donor/block groups from \code{\link{split_cells_for_grn}}).
#' By default (\code{similarity.measure = "topset"}), evaluates exact tie-aware
#' geometric-grid local-shell and cumulative top-set overlap against the
#' analytical hypergeometric null (unsigned or sign-aware), returning calibrated
#' edge counts (including \code{K = 0} abstention when no signal crosses the
#' null) and per-edge reproducibility scores.
#' @param adj.list list of \code{>= 2} replicate adjacency networks (dense
#' matrices, sparse \code{Matrix} objects, or edge-list \code{data.frame}s),
#' or a \code{noisyr_grn_replicates} object from \code{\link{infer_grn_replicates}}
#' @param symmetric logical or \code{NULL} (auto-detected for matrices;
#' \code{FALSE} for edge lists)
#' @param top.m optional integer pre-filter keeping the union of each
#' replicate's top \code{top.m} active edges; widened automatically (4x) if the
#' threshold approaches the boundary
#' @param n.total optional total candidate edge count for sparse/edge-list inputs
#' @param full.adj optional full-data adjacency network to threshold at \eqn{K}
#' @param window.frac sliding-window fraction (used only for legacy
#' \code{"concordance"} or correlation/distance measures); default 0.02
#' @param n.step.fraction step size fraction (legacy sliding-window methods); default 0.05
#' @param similarity.measure \code{"topset"} (default, recommended — exact
#' geometric-grid top-set overlap with hypergeometric null), \code{"concordance"}
#' (sliding-window tail-score concordance), or any metric in
#' \code{\link{get_methods_correlation_distance}}
#' @param method.chosen thresholding method for sliding-window measures;
#' default \code{"Boxplot-IQR"}
#' @param similarity.threshold minimum excess reproducibility threshold (numeric,
#' default 0.3; or \code{"auto"} for data-driven null-gated calibration under
#' \code{"topset"})
#' @param binsize log2 bin width for sliding-window Boxplot methods; default 0.1
#' @param delta log2 rank-tolerance (\eqn{c = 2^{\delta}}); default 1
#' @param n.cores number of cores on unix-alikes; default 1
#' @param warn.overlap logical; warn when replicate top-edge Jaccard overlap
#' exceeds 0.98; default \code{TRUE}
#' @param null.adjust logical; subtract exact analytical independence null
#' expectation; default \code{TRUE}
#' @param weight.mode how edge weights are ranked: \code{"magnitude"} (default),
#' \code{"signed"} (rank by \code{|weight|} and require matching sign across
#' replicates), or \code{"positive"}
#' @param z.min minimum analytical hypergeometric Z-score under
#' \code{similarity.measure = "topset"} with \code{null.adjust = TRUE}; default 3.0
#' @return A list of class \code{noisyr_adjacency_result}.
#' @seealso \code{\link{prepare_adjacency_edges}},
#' \code{\link{calculate_edge_topset}}, \code{\link{adjacency_edges_from_curves}},
#' \code{\link{split_cells_for_grn}}, \code{\link{infer_grn_replicates}}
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
  similarity.measure = "topset",
  method.chosen = "Boxplot-IQR",
  similarity.threshold = 0.3,
  binsize = 0.1,
  delta = 1,
  n.cores = 1L,
  warn.overlap = TRUE,
  null.adjust = TRUE,
  weight.mode = c("magnitude", "signed", "positive"),
  z.min = 3.0
) {
  weight.mode <- base::match.arg(weight.mode)
  if (base::inherits(adj.list, "noisyr_grn_replicates")) {
    if (base::is.null(full.adj) && !base::is.null(adj.list$full.adj)) {
      full.adj <- adj.list$full.adj
    }
    adj.list <- adj.list$adj.list
  }
  cur.top.m <- top.m
  c.factor <- 2^base::as.double(delta)
  repeat {
    edges <- prepare_adjacency_edges(
      adj.list, symmetric = symmetric, top.m = cur.top.m,
      n.total = n.total, weight.mode = weight.mode
    )
    X <- edges$X
    if (similarity.measure == "topset") {
      curves <- calculate_edge_topset(
        edges, delta = delta, null.adjust = null.adjust,
        sign.aware = (weight.mode == "signed")
      )
      summ <- base::list(
        expression.matrix = curves$expression.matrix,
        expression.levels = curves$expression.levels,
        expression.levels.similarity = curves$expression.levels.similarity
      )
    } else if (base::nrow(X) == 0L) {
      summ <- base::list(
        expression.matrix = X,
        expression.levels = base::matrix(NA_real_, 0L, edges$n.rep),
        expression.levels.similarity = base::matrix(NA_real_, 0L, edges$n.rep)
      )
      curves <- base::list(method.chosen = method.chosen, approach = "Boxplot",
                           n.samples = edges$n.rep, all.na = TRUE)
      base::class(curves) <- "noisyr_threshold_curves"
    } else {
      n.window <- base::min(base::nrow(X), base::max(20L, base::as.integer(base::round(window.frac * base::nrow(X)))))
      if (similarity.measure == "concordance") {
        summ <- calculate_edge_concordance(
          X, n.elements.per.window = n.window, n.step.fraction = n.step.fraction,
          delta = delta, n.cores = n.cores, null.adjust = null.adjust
        )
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
    }

    out <- base::suppressWarnings(adjacency_edges_from_curves(
      curves, edges, similarity.threshold = similarity.threshold,
      full.adj = full.adj, z.min = z.min
    ))

    max.active <- if (!base::is.null(edges$active.counts)) base::max(edges$active.counts) else base::nrow(X)
    safe.bound <- if (similarity.measure == "topset") {
      edges$top.m / (1.5 * c.factor)
    } else {
      edges$top.m / 2
    }
    if (base::is.null(cur.top.m) || edges$top.m >= edges$n ||
        edges$top.m >= max.active ||
        base::max(out$n.ge) == 0 ||
        base::max(out$n.ge) <= safe.bound) {
      break
    }
    cur.top.m <- base::as.integer(base::min(4 * base::as.double(edges$top.m), edges$n, .Machine$integer.max))
    base::message("  threshold near top.m boundary, retrying with top.m = ", cur.top.m)
  }

  if (warn.overlap && edges$max.top.jaccard > 0.98) {
    base::warning(
      "Replicate top-edge overlap is very high (Jaccard = ",
      base::round(edges$max.top.jaccard, 3),
      "). Ensure replicates are inferred from disjoint cell subsets or whole donors ",
      "(see split_cells_for_grn()), not bootstraps or repeated random seeds on the same cells."
    )
  }

  res <- base::c(
    out,
    base::list(
      summary = summ, curves = curves, edges = edges,
      call.params = base::list(
        similarity.measure = similarity.measure,
        similarity.threshold = similarity.threshold,
        weight.mode = weight.mode,
        delta = delta,
        null.adjust = null.adjust,
        z.min = z.min,
        symmetric = edges$symmetric
      )
    )
  )
  base::class(res) <- "noisyr_adjacency_result"
  res
}
