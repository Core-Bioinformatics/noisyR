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
#' When both \code{groups} and \code{strata} are supplied, performs Stratified
#' GroupKFold: keeps every group strictly intact within one fold while balancing
#' stratum composition across folds.
#' @param n total number of observations (or a matrix/data.frame/\code{Matrix}
#' whose rows or columns are partitioned according to \code{by})
#' @param n.rep number of disjoint folds (must be >= 2); default 5
#' @param by when \code{n} is 2D, whether observations are \code{"rows"}
#' (cells x genes) or \code{"cols"} (genes x cells)
#' @param strata optional factor/vector of length equal to the number of
#' observations (e.g. cell types) for stratified splitting; \code{NA} values are
#' preserved in their own stratum rather than dropped
#' @param seed optional integer seed for reproducible splitting (caller RNG state
#' is restored on exit)
#' @param groups optional grouping vector (e.g. donor, biological replicate,
#' batch, or spatial tissue block) kept strictly intact within each fold
#' (GroupKFold); cannot contain \code{NA}
#' @return A list of length \code{n.rep} containing disjoint integer index vectors
#' covering \code{1:n} exactly once.
#' @seealso \code{\link{infer_grn_replicates}}, \code{\link{split_spatial_blocks}},
#' \code{\link{noisyr_adjacency}}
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
  seed = NULL,
  groups = NULL
) {
  by <- base::match.arg(by)
  if (base::is.matrix(n) || base::is.data.frame(n) || base::inherits(n, "Matrix") || base::inherits(n, "DelayedArray")) {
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
  if (!base::is.null(strata) && base::length(strata) != n.obs) {
    base::stop("strata length (", base::length(strata), ") must match number of observations (", n.obs, ")")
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
    grp.sizes <- base::lengths(grp.idx)
    tie.jitter <- stats::runif(n.grp)
    ord.grp <- base::order(-grp.sizes, tie.jitter)
    fold.loads <- base::integer(n.rep)
    fold.id <- base::integer(n.obs)

    if (base::is.null(strata)) {
      for (g.i in ord.grp) {
        best.fold <- base::which.min(fold.loads)
        idx <- grp.idx[[g.i]]
        fold.id[idx] <- best.fold
        fold.loads[best.fold] <- fold.loads[best.fold] + base::length(idx)
      }
    } else {
      # Stratified GroupKFold: keep groups strictly intact while minimising chi-square
      # stratum composition imbalance across folds (fixes R7)
      st.chr <- base::as.character(strata)
      st.chr[base::is.na(st.chr)] <- ".__NOISYR_NA_STRATUM__"
      st.lvls <- base::sort(base::unique(st.chr))
      n.st <- base::length(st.lvls)
      st.int <- base::match(st.chr, st.lvls)
      target.per.fold <- base::tabulate(st.int, nbins = n.st) / n.rep
      denom <- base::pmax(1, target.per.fold)
      fold.st <- base::matrix(0, nrow = n.rep, ncol = n.st)

      for (g.i in ord.grp) {
        idx <- grp.idx[[g.i]]
        gc <- base::tabulate(st.int[idx], nbins = n.st)
        # Ensure every fold gets at least one group before balancing compositions
        empty.f <- base::which(fold.loads == 0L)
        cand.f <- if (base::length(empty.f) > 0L) empty.f else base::seq_len(n.rep)
        scores <- base::vapply(cand.f, function(f) {
          delta.f <- (fold.st[f, ] + gc - target.per.fold)^2 / denom
          base::sum(delta.f) - base::sum((fold.st[f, ] - target.per.fold)^2 / denom)
        }, base::numeric(1))
        min.sc <- base::min(scores)
        tied <- cand.f[base::abs(scores - min.sc) <= 1e-12]
        best.fold <- tied[base::which.min(fold.loads[tied])]
        fold.id[idx] <- best.fold
        fold.loads[best.fold] <- fold.loads[best.fold] + base::length(idx)
        fold.st[best.fold, ] <- fold.st[best.fold, ] + gc
      }
    }
    folds <- base::split(base::seq_len(n.obs), base::factor(fold.id, levels = base::seq_len(n.rep)))
  } else if (base::is.null(strata)) {
    perm <- base::sample.int(n.obs)
    fold.id <- base::rep_len(base::seq_len(n.rep), n.obs)
    folds <- base::split(perm, fold.id)
  } else {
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

#' Partition spatial transcriptomics spots into buffered spatial folds
#' @description Partitions spots/cells with 2D or 3D spatial coordinates into
#' \code{n.rep} spatially separated folds (optionally respecting donor/section
#' \code{groups}) with an optional spatial exclusion \code{buffer} around fold
#' boundaries to prevent spatial autocorrelation leakage across GRN replicates.
#' @param coords numeric matrix or data.frame of spatial coordinates (spots x 2 or 3)
#' @param n.rep number of folds (>= 2); default 4
#' @param groups optional donor/section vector kept strictly intact within folds
#' @param buffer non-negative spatial distance threshold; observations within
#' \code{buffer} of another fold are excluded from both folds (default \code{0},
#' no exclusions)
#' @param seed optional integer seed for reproducible partitioning
#' @return A list of length \code{n.rep} containing disjoint integer index vectors,
#' with attribute \code{"excluded"} recording buffered boundary indices.
#' @seealso \code{\link{split_cells_for_grn}}, \code{\link{infer_grn_replicates}}
#' @export
#' @examples
#' set.seed(1)
#' coords <- cbind(x = stats::runif(200, 0, 100), y = stats::runif(200, 0, 100))
#' sfolds <- split_spatial_blocks(coords, n.rep = 4, buffer = 5, seed = 1)
#' lengths(sfolds)
split_spatial_blocks <- function(
  coords,
  n.rep = 4L,
  groups = NULL,
  buffer = 0,
  seed = NULL
) {
  coords <- base::as.matrix(coords)
  if (!base::is.numeric(coords) || base::ncol(coords) < 2L || base::nrow(coords) < 2L) {
    base::stop("coords must be a numeric matrix with at least 2 rows and 2 columns")
  }
  if (base::any(!base::is.finite(coords))) {
    base::stop("coords cannot contain NA or non-finite coordinates")
  }
  n.obs <- base::nrow(coords)
  n.rep <- base::as.integer(n.rep)
  if (base::is.na(n.rep) || n.rep < 2L || n.obs < n.rep) {
    base::stop("n.rep must be an integer between 2 and nrow(coords)")
  }
  buffer <- base::as.numeric(buffer)
  if (!base::is.finite(buffer) || buffer < 0) {
    base::stop("buffer must be finite and >= 0")
  }

  if (!base::is.null(groups)) {
    folds <- split_cells_for_grn(n.obs, n.rep = n.rep, groups = groups, seed = seed)
  } else {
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
    # Recursive median-bisection / spatial k-means contiguous partitioning
    km <- stats::kmeans(coords, centers = n.rep, nstart = 10L)
    folds <- base::unname(base::lapply(base::seq_len(n.rep), function(f) base::which(km$cluster == f)))
  }

  excluded <- base::integer(0)
  if (buffer > 0) {
    fold.of <- base::integer(n.obs)
    for (f in base::seq_len(n.rep)) fold.of[folds[[f]]] <- f
    buf2 <- buffer * buffer
    drop.mask <- base::logical(n.obs)
    # Only enforce spatial buffer within same group (if groups provided) or globally
    grp.chr <- if (!base::is.null(groups)) base::as.character(groups) else base::rep("ALL", n.obs)
    for (g.lbl in base::unique(grp.chr)) {
      g.idx <- base::which(grp.chr == g.lbl)
      if (base::length(base::unique(fold.of[g.idx])) < 2L) next
      sub.c <- coords[g.idx, , drop = FALSE]
      sub.f <- fold.of[g.idx]
      for (ii in base::seq_along(g.idx)) {
        other <- base::which(sub.f != sub.f[ii])
        if (base::length(other) == 0L) next
        diffs <- base::sweep(sub.c[other, , drop = FALSE], 2L, sub.c[ii, ], "-")
        d2 <- base::rowSums(diffs * diffs)
        if (base::any(d2 <= buf2)) drop.mask[g.idx[ii]] <- TRUE
      }
    }
    excluded <- base::which(drop.mask)
    folds <- base::lapply(folds, function(idx) idx[!drop.mask[idx]])
    if (base::any(base::lengths(folds) == 0L)) {
      base::stop("Spatial buffer = ", buffer, " emptied one or more folds; reduce buffer")
    }
  }
  base::attr(folds, "excluded") <- excluded
  folds
}

#' Define an explicit candidate edge universe for GRN reproducibility analysis
#' @description Constructs a reusable \code{noisyr_grn_universe} object specifying
#' candidate regulator IDs, target IDs, directedness, self-loop exclusion, and exact
#' per-target / per-regulator candidate degrees for calibrated global and
#' structure-conditioned null models.
#' @param regulators character vector of unique candidate regulator IDs
#' @param targets character vector of unique candidate target IDs (defaults to \code{regulators})
#' @param symmetric logical; \code{TRUE} for undirected networks (requires identical
#' regulator and target sets); default \code{FALSE}
#' @param exclude.self logical; exclude self-loops \code{regulator == target}; default \code{TRUE}
#' @param n.total optional explicit override for total candidate edge count
#' @return An object of class \code{noisyr_grn_universe}.
#' @seealso \code{\link{prepare_adjacency_edges}}, \code{\link{noisyr_adjacency}}
#' @export
#' @examples
#' u <- grn_universe(paste0("TF", 1:20), paste0("G", 1:100), symmetric = FALSE)
#' u$n.total
grn_universe <- function(
  regulators,
  targets = regulators,
  symmetric = FALSE,
  exclude.self = TRUE,
  n.total = NULL
) {
  regulators <- base::as.character(regulators)
  targets <- base::as.character(targets)
  if (base::anyNA(regulators) || base::any(!base::nzchar(regulators)) || base::anyDuplicated(regulators)) {
    base::stop("regulators must be unique non-empty character IDs")
  }
  if (base::anyNA(targets) || base::any(!base::nzchar(targets)) || base::anyDuplicated(targets)) {
    base::stop("targets must be unique non-empty character IDs")
  }
  if (base::isTRUE(symmetric)) {
    nodes <- base::union(regulators, targets)
    g <- base::length(nodes)
    n.calc <- if (base::isTRUE(exclude.self)) base::as.double(g) * (g - 1) / 2 else base::as.double(g) * (g + 1) / 2
    n.per.reg <- stats::setNames(base::rep(base::as.double(g - base::as.integer(base::isTRUE(exclude.self))), g), nodes)
    n.per.tgt <- n.per.reg
  } else {
    nr <- base::length(regulators)
    nc <- base::length(targets)
    n.self <- if (base::isTRUE(exclude.self)) base::length(base::intersect(regulators, targets)) else 0L
    n.calc <- base::as.double(nr) * base::as.double(nc) - base::as.double(n.self)
    n.per.tgt <- stats::setNames(
      base::as.double(nr) - base::as.double(base::isTRUE(exclude.self) & (targets %in% regulators)),
      targets
    )
    n.per.reg <- stats::setNames(
      base::as.double(nc) - base::as.double(base::isTRUE(exclude.self) & (regulators %in% targets)),
      regulators
    )
  }
  n.use <- if (!base::is.null(n.total)) base::as.double(n.total) else n.calc
  if (!base::is.finite(n.use) || n.use < 2) {
    base::stop("Candidate universe must contain at least 2 edges")
  }
  res <- base::list(
    regulators = regulators,
    targets = targets,
    symmetric = base::isTRUE(symmetric),
    exclude.self = base::isTRUE(exclude.self),
    n.total = n.use,
    n.per.target = n.per.tgt,
    n.per.regulator = n.per.reg
  )
  base::class(res) <- "noisyr_grn_universe"
  res
}

# Single canonical edge endpoint orientation used across ALL dense, sparse, edge-list,
# streaming, full.adj, and annotation paths (fixes G8).
.canonical_edge_endpoints <- function(from, to, symmetric) {
  from <- base::as.character(from)
  to <- base::as.character(to)
  if (base::isTRUE(symmetric) && base::length(from) > 0L) {
    sw <- from > to
    if (base::any(sw)) {
      tmp <- from[sw]
      from[sw] <- to[sw]
      to[sw] <- tmp
    }
  }
  base::list(from = from, to = to)
}

# Detect symmetry for dense or sparse adjacency matrices including dimname compatibility
.is_symmetric_adj <- function(adj) {
  if (base::nrow(adj) != base::ncol(adj)) return(FALSE)
  rn <- base::rownames(adj)
  cn <- base::colnames(adj)
  if ((!base::is.null(rn) || !base::is.null(cn)) && !base::identical(rn, cn)) {
    return(FALSE)
  }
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

# Validate unique non-empty dimnames and align replicate matrices safely (fixes G12)
.validate_dimnames_unique <- function(mat, label = "matrix") {
  rn <- base::rownames(mat)
  cn <- base::colnames(mat)
  if (!base::is.null(rn)) {
    if (base::anyNA(rn) || base::any(!base::nzchar(rn)) || base::anyDuplicated(rn)) {
      base::stop(label, " rownames must be unique, non-NA, non-empty identifiers")
    }
  }
  if (!base::is.null(cn)) {
    if (base::anyNA(cn) || base::any(!base::nzchar(cn)) || base::anyDuplicated(cn)) {
      base::stop(label, " colnames must be unique, non-NA, non-empty identifiers")
    }
  }
  base::invisible(TRUE)
}

.align_matrix_to_ref <- function(mat, ref.rn, ref.cn, label = "matrix") {
  .validate_dimnames_unique(mat, label = label)
  rn <- base::rownames(mat)
  cn <- base::colnames(mat)
  if (base::is.null(ref.rn) && !base::is.null(rn)) {
    base::stop(label, " has rownames while reference matrix is unnamed (refusing positional alignment)")
  }
  if (base::is.null(ref.cn) && !base::is.null(cn)) {
    base::stop(label, " has colnames while reference matrix is unnamed (refusing positional alignment)")
  }
  if (!base::is.null(ref.rn)) {
    if (base::is.null(rn)) {
      base::stop(label, " is missing rownames while reference matrix has rownames")
    }
    if (!base::identical(rn, ref.rn)) {
      if (base::length(rn) != base::length(ref.rn) || !base::setequal(rn, ref.rn)) {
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
      if (base::length(cn) != base::length(ref.cn) || !base::setequal(cn, ref.cn)) {
        base::stop(label, " colnames do not match reference matrix (must contain identical unique gene IDs)")
      }
      mat <- mat[, base::match(ref.cn, cn), drop = FALSE]
    }
  }
  mat
}

# Infer symmetry across ALL aligned replicates consistently regardless of ordering (fixes G12)
.infer_list_symmetry <- function(adj.list) {
  dims <- base::dim(adj.list[[1L]])
  if (dims[1L] != dims[2L]) return(FALSE)
  is.nonempty <- base::vapply(adj.list, function(m) {
    if (base::inherits(m, "sparseMatrix")) base::length(m@x) > 0L && base::any(m@x != 0, na.rm = TRUE)
    else base::any(m != 0, na.rm = TRUE)
  }, base::logical(1))
  check.idx <- if (base::any(is.nonempty)) base::which(is.nonempty) else base::seq_along(adj.list)
  syms <- base::vapply(adj.list[check.idx], .is_symmetric_adj, base::logical(1))
  if (base::all(syms)) return(TRUE)
  if (!base::any(syms)) return(FALSE)
  # Mixed symmetric and asymmetric non-empty replicates -> directed unless caller specifies
  FALSE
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

# Linear indices of candidate edges in a dense matrix (fixes G12 unnamed rectangular bug)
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
  # Only exclude positional diagonal when matrix is square unnamed (same gene population)
  if (nr == nc) {
    d <- base::as.double(base::seq_len(nr))
    self.lin <- (d - 1) * base::as.double(nr) + d
    keep <- base::rep(TRUE, n.elem)
    keep[self.lin] <- FALSE
    return(base::which(keep))
  }
  base::seq_len(n.elem)
}

# Normalise an edge-list data.frame or sparseMatrix to canonical triplet columns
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
      } else if (base::nrow(obj) == base::ncol(obj)) {
        keep <- ii != jj
      } else {
        keep <- base::rep(TRUE, base::length(ii))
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
    cols <- .resolve_grn_columns(base::tolower(base::names(obj)), tool = "auto")
    from <- base::as.character(obj[[cols$from]])
    to <- base::as.character(obj[[cols$to]])
    ww <- base::as.numeric(obj[[cols$weight]])
    keep <- !base::is.na(from) & !base::is.na(to) & base::nzchar(from) & base::nzchar(to) &
      base::is.finite(ww) & (from != to)
    from <- from[keep]; to <- to[keep]; ww <- ww[keep]
    ep <- .canonical_edge_endpoints(from, to, symmetric)
    return(base::list(from = ep$from, to = ep$to, weight = ww, dims = NULL, rownames = NULL, colnames = NULL))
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

# Compute consensus score & sign consistently (sign-coherent under weight.mode = "signed", fixes G13)
.compute_consensus <- function(X, signs, weight.mode) {
  n.kept <- base::nrow(X)
  if (n.kept == 0L) {
    return(base::list(score = base::numeric(0), sign = base::integer(0), order = base::integer(0)))
  }
  lx <- base::log2(base::pmax(X, 0) + 1)
  if (base::identical(weight.mode, "signed")) {
    signed.mean <- base::rowMeans(signs * lx)
    score <- base::abs(signed.mean)
    csign <- base::as.integer(base::sign(signed.mean))
  } else {
    score <- base::rowMeans(lx)
    csign <- base::as.integer(base::sign(base::rowSums(signs)))
  }
  base::list(
    score = score,
    sign = csign,
    order = base::order(score, decreasing = TRUE)
  )
}

#' Prepare tail-score and exact-rank edge matrix from replicate GRN adjacency networks
#' @description Converts a list of replicate weighted adjacency networks into a
#' tool-agnostic edge-by-replicate representation containing exact tie-aware
#' upper-tail ranks \eqn{n_{\ge}}, tail scores \eqn{x = n / n_{\ge} - 1}, and
#' edge signs. Supports dense numeric matrices, sparse \code{Matrix} objects
#' (via exact 53-bit integer composite keys), and edge-list \code{data.frame}s
#' without densifying sparse or edge-list inputs. Validates unique row/column
#' identities across all replicates, canonicalises undirected edge endpoints
#' identically across representations, and distinguishes untruncated sparse
#' networks from explicitly truncated top-\code{top.m} selections.
#' @param adj.list list of \code{>= 2} replicate adjacency networks
#' @param symmetric logical; \code{TRUE} for undirected networks (square matrices),
#' \code{FALSE} for directed networks. If \code{NULL}, inferred consistently across
#' all non-empty matrix replicates
#' @param top.m optional positive integer pre-filter keeping the union of each
#' replicate's top \code{top.m} active edges (censoring ranks > \code{top.m}
#' identically to single-pass streaming); \code{NULL} keeps all active edges
#' @param n.total optional total number of candidate edges in the full network,
#' or a \code{\link{grn_universe}} object
#' @param weight.mode how edge weights are ranked and signed:
#' \code{"magnitude"} (default, rank by \code{|weight|}, preserves signs),
#' \code{"signed"} (rank by \code{|weight|} and require sign agreement during
#' reproducibility assessment), or \code{"positive"} (positive weights only;
#' \code{<= 0} treated as inactive)
#' @return A list of class \code{noisyr_adjacency_edges}.
#' @seealso \code{\link{calculate_edge_topset}}, \code{\link{calculate_edge_concordance}},
#' \code{\link{noisyr_adjacency}}, \code{\link{grn_universe}}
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
  universe.obj <- NULL
  if (base::inherits(n.total, "noisyr_grn_universe")) {
    universe.obj <- n.total
    n.total <- universe.obj$n.total
    if (base::is.null(symmetric)) symmetric <- universe.obj$symmetric
  }
  if (!base::is.null(n.total)) {
    n.total <- base::as.double(n.total)
    if (!base::is.finite(n.total) || n.total < 2) {
      base::stop("n.total must be finite and >= 2")
    }
  }
  top.m.req <- NULL
  if (!base::is.null(top.m)) {
    top.m.req <- base::as.double(top.m)
    if (!base::is.finite(top.m.req) || top.m.req < 2 || base::abs(top.m.req - base::round(top.m.req)) > 1e-8) {
      base::stop("top.m must be an integer >= 2")
    }
    top.m.req <- base::as.integer(base::min(base::round(top.m.req), .Machine$integer.max))
  }

  n.rep <- base::length(adj.list)
  first <- adj.list[[1L]]
  is_dense <- base::is.matrix(first)
  is_sparse <- base::inherits(first, "sparseMatrix")
  is_edgelist <- base::is.data.frame(first)

  if (!is_dense && !is_sparse && !is_edgelist) {
    base::stop("adj.list elements must be numeric matrices, sparse Matrix objects, or edge-list data.frames")
  }

  # Validate and align ALL replicates BEFORE symmetry inference (fixes G12)
  if (is_dense || is_sparse) {
    dims <- base::dim(first)
    .validate_dimnames_unique(first, label = "Replicate 1")
    ref.rn <- base::rownames(first)
    ref.cn <- base::colnames(first)
    for (r in base::seq_len(n.rep)) {
      if (is_dense && !base::is.matrix(adj.list[[r]])) {
        base::stop("All elements in adj.list must be dense matrices when replicate 1 is dense")
      }
      if (is_sparse && !base::inherits(adj.list[[r]], "sparseMatrix")) {
        base::stop("All elements in adj.list must be sparseMatrix objects when replicate 1 is sparse")
      }
      if (!base::identical(base::dim(adj.list[[r]]), dims)) {
        base::stop("All matrices in adj.list must have identical dimensions")
      }
      if (r > 1L) {
        adj.list[[r]] <- .align_matrix_to_ref(adj.list[[r]], ref.rn, ref.cn, label = base::paste0("Replicate ", r))
      }
    }
    if (base::is.null(symmetric)) {
      symmetric <- .infer_list_symmetry(adj.list)
    }
    if (base::isTRUE(symmetric) && dims[1L] != dims[2L]) {
      base::stop("symmetric = TRUE requires square adjacency matrices")
    }
  } else {
    dims <- NULL
    ref.rn <- NULL
    ref.cn <- NULL
    if (base::is.null(symmetric)) symmetric <- FALSE
  }
  symmetric <- base::isTRUE(symmetric)

  # Build universe metadata for degree-conditioned null models
  make_matrix_universe <- function(nr, nc, rn, cn, sym, n.val) {
    r.ids <- if (!base::is.null(rn)) rn else base::as.character(base::seq_len(nr))
    c.ids <- if (!base::is.null(cn)) cn else base::as.character(base::seq_len(nc))
    if (sym) {
      n.pt <- stats::setNames(base::rep(base::as.double(nr - 1L), nr), r.ids)
      base::list(n.per.target = n.pt, n.per.regulator = n.pt, n.total = n.val)
    } else {
      has.self <- (!base::is.null(rn) && !base::is.null(cn))
      if (has.self) {
        n.pt <- stats::setNames(base::as.double(nr) - base::as.double(c.ids %in% r.ids), c.ids)
        n.pr <- stats::setNames(base::as.double(nc) - base::as.double(r.ids %in% c.ids), r.ids)
      } else if (nr == nc) {
        n.pt <- stats::setNames(base::rep(base::as.double(nr - 1L), nc), c.ids)
        n.pr <- stats::setNames(base::rep(base::as.double(nc - 1L), nr), r.ids)
      } else {
        n.pt <- stats::setNames(base::rep(base::as.double(nr), nc), c.ids)
        n.pr <- stats::setNames(base::rep(base::as.double(nc), nr), r.ids)
      }
      base::list(n.per.target = n.pt, n.per.regulator = n.pr, n.total = n.val)
    }
  }

  if (is_dense) {
    idx <- .dense_edge_index(first, symmetric)
    n.nat <- base::as.double(base::length(idx))
    n <- if (!base::is.null(n.total)) n.total else n.nat
    if (n < 2) base::stop("Adjacency matrix has fewer than 2 candidate edges")
    if (!base::is.null(n.total) && n.total < n.nat) {
      base::stop("Supplied n.total (", n.total, ") is smaller than dense candidate edge count (", n.nat, ")")
    }

    # First compute active counts across all replicates
    active.counts <- base::numeric(n.rep)
    ss.list <- base::vector("list", n.rep)
    for (r in base::seq_len(n.rep)) {
      ss <- .score_and_sign(adj.list[[r]][idx], weight.mode)
      ss.list[[r]] <- ss
      active.counts[r] <- base::sum(ss$mag > 0)
    }
    max.active <- base::max(active.counts)
    is.truncated <- !base::is.null(top.m.req) && (top.m.req < max.active) && (top.m.req < n)
    top.m.eff <- if (!base::is.null(top.m.req)) {
      base::min(top.m.req, base::as.integer(base::min(n, .Machine$integer.max)))
    } else {
      base::as.integer(base::min(n, .Machine$integer.max))
    }

    keep <- base::logical(base::length(idx))
    for (r in base::seq_len(n.rep)) {
      mag <- ss.list[[r]]$mag
      n.act <- active.counts[r]
      if (n.act == 0) next
      if (n.act <= top.m.eff) {
        keep <- keep | (mag > 0)
      } else {
        pos.w <- mag[mag > 0]
        cut <- base::sort.int(pos.w, partial = n.act - top.m.eff + 1L)[n.act - top.m.eff + 1L]
        keep <- keep | (mag >= cut)
      }
    }
    kept <- base::which(keep)
    n.kept <- base::length(kept)
    X <- base::matrix(0, n.kept, n.rep)
    ranks <- base::matrix(Inf, n.kept, n.rep)
    signs <- base::matrix(0L, n.kept, n.rep)
    tw.rows <- base::as.integer(base::min(base::as.double(top.m.eff), base::max(0, max.active)))
    top.weights <- base::matrix(0, tw.rows, n.rep)

    for (r in base::seq_len(n.rep)) {
      ss <- ss.list[[r]]
      mag <- ss$mag
      act <- mag > 0
      n.act <- base::sum(act)
      if (n.act == 0L || n.kept == 0L) next
      s.act <- base::sort.int(mag[act], method = "radix")
      k.fill <- base::min(tw.rows, n.act)
      if (k.fill > 0L) {
        top.weights[base::seq_len(k.fill), r] <- s.act[n.act:(n.act - k.fill + 1L)]
      }

      mag.k <- mag[kept]
      sgn.k <- ss$sign[kept]
      pos.k <- mag.k > 0
      if (base::any(pos.k)) {
        n.ge <- n.act - base::findInterval(mag.k[pos.k], s.act, left.open = TRUE)
        n.ge <- base::pmax(1, n.ge)
        # Match censored top-M semantics consistently when explicitly truncated (fixes G9)
        if (!base::is.null(top.m.req)) {
          cut.r <- if (n.act > top.m.eff) s.act[n.act - top.m.eff + 1L] else 0
          in.c <- mag.k[pos.k] >= cut.r
          idx.p <- base::which(pos.k)[in.c]
          if (base::length(idx.p) > 0L) {
            ranks[idx.p, r] <- n.ge[in.c]
            X[idx.p, r] <- n / n.ge[in.c] - 1
            signs[idx.p, r] <- sgn.k[idx.p]
          }
        } else {
          ranks[pos.k, r] <- n.ge
          X[pos.k, r] <- n / n.ge - 1
          signs[pos.k, r] <- sgn.k[pos.k]
        }
      }
    }

    max.jaccard <- .compute_top_jaccard(ranks, n, top.m.eff, n.rep)
    nr <- dims[1L]
    lin.kept <- idx[kept]
    row.i <- ((lin.kept - 1L) %% nr) + 1L
    col.j <- ((lin.kept - 1L) %/% nr) + 1L
    raw.from <- if (!base::is.null(ref.rn)) ref.rn[row.i] else base::as.character(row.i)
    raw.to <- if (!base::is.null(ref.cn)) ref.cn[col.j] else base::as.character(col.j)
    ep <- .canonical_edge_endpoints(raw.from, raw.to, symmetric)
    edge.table <- tibble::tibble(from = ep$from, to = ep$to)

    cons <- .compute_consensus(X, signs, weight.mode)
    univ <- if (!base::is.null(universe.obj)) universe.obj else make_matrix_universe(dims[1L], dims[2L], ref.rn, ref.cn, symmetric, n)

    res <- base::list(
      X = X, ranks = ranks, signs = signs, active.counts = active.counts,
      kept = kept, idx = idx, n = n, n.rep = n.rep,
      top.m = top.m.eff, is.truncated = is.truncated,
      top.weights = top.weights, symmetric = symmetric, weight.mode = weight.mode,
      dims = dims, rownames = ref.rn, colnames = ref.cn,
      input.type = "dense", edge.table = edge.table,
      universe = univ,
      consensus.score = cons$score,
      consensus.sign = cons$sign,
      consensus.order = cons$order,
      max.top.jaccard = max.jaccard
    )
    base::class(res) <- "noisyr_adjacency_edges"
    return(res)
  }

  # Sparse Matrix or edge-list data.frame path (zero densification)
  if (is_sparse) {
    if (base::as.double(dims[1L]) * base::as.double(dims[2L]) > 9007199254740992) {
      base::stop("Sparse matrix dimension product exceeds 2^53 exact composite-key bound")
    }
  }

  triplets <- base::lapply(adj.list, .extract_edge_triplets, symmetric = symmetric)

  univ <- universe.obj
  if (base::is.null(n.total)) {
    if (!base::is.null(dims)) {
      nr <- dims[1L]; nc <- dims[2L]
      if (symmetric) {
        n <- base::as.double(nr) * (nr - 1) / 2
      } else {
        n.self <- if (!base::is.null(ref.rn) && !base::is.null(ref.cn)) {
          base::length(base::intersect(ref.rn, ref.cn))
        } else if (nr == nc) {
          nr
        } else {
          0L
        }
        n <- base::as.double(nr) * nc - n.self
      }
      if (base::is.null(univ)) univ <- make_matrix_universe(nr, nc, ref.rn, ref.cn, symmetric, n)
    } else {
      all.from <- base::unique(base::unlist(base::lapply(triplets, `[[`, "from"), use.names = FALSE))
      all.to <- base::unique(base::unlist(base::lapply(triplets, `[[`, "to"), use.names = FALSE))
      if (base::length(all.from) == 0L || base::length(all.to) == 0L) {
        n <- 2
      } else if (symmetric) {
        g <- base::length(base::union(all.from, all.to))
        n <- base::max(2, base::as.double(g) * (g - 1) / 2)
        if (base::is.null(univ)) univ <- grn_universe(base::union(all.from, all.to), symmetric = TRUE, n.total = n)
      } else {
        n.self <- base::length(base::intersect(all.from, all.to))
        n <- base::max(2, base::as.double(base::length(all.from)) * base::length(all.to) - n.self)
        if (base::is.null(univ)) univ <- grn_universe(all.from, all.to, symmetric = FALSE, n.total = n)
      }
    }
  } else {
    n <- n.total
    if (base::is.null(univ) && !base::is.null(dims)) {
      univ <- make_matrix_universe(dims[1L], dims[2L], ref.rn, ref.cn, symmetric, n)
    }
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
    act <- dd$mag > 0
    rep.keys[[r]] <- dd$keys[act]
    rep.mag[[r]] <- dd$mag[act]
    rep.sgn[[r]] <- dd$sign[act]
    active.counts[r] <- base::length(rep.keys[[r]])
    if (active.counts[r] > max.nnz) max.nnz <- base::as.integer(active.counts[r])
  }

  if (!base::is.null(n.total) && n.total < max.nnz) {
    base::stop("Supplied n.total (", n.total, ") is smaller than observed active edge count (", max.nnz, ")")
  }
  n <- base::max(n, base::as.double(max.nnz), 2)

  # Distinguish untruncated sparse networks from explicitly truncated top.m (fixes G6!)
  is.truncated <- !base::is.null(top.m.req) && (top.m.req < max.nnz) && (top.m.req < n)
  top.m.eff <- if (!base::is.null(top.m.req)) {
    base::min(top.m.req, base::as.integer(base::min(n, .Machine$integer.max)))
  } else {
    base::as.integer(base::min(n, .Machine$integer.max))
  }

  top.key.sets <- base::vector("list", n.rep)
  sorted.mag <- base::vector("list", n.rep)
  cut.vec <- base::numeric(n.rep)
  empty.key <- if (is_sparse) base::numeric(0) else base::character(0)
  for (r in base::seq_len(n.rep)) {
    mm <- rep.mag[[r]]
    m.r <- base::length(mm)
    s <- if (m.r > 0L) base::sort.int(mm, method = "radix") else base::numeric(0)
    sorted.mag[[r]] <- s
    if (m.r == 0L) {
      top.key.sets[[r]] <- empty.key
      cut.vec[r] <- Inf
    } else if (m.r <= top.m.eff) {
      top.key.sets[[r]] <- rep.keys[[r]]
      cut.vec[r] <- 0
    } else {
      cut <- s[m.r - top.m.eff + 1L]
      cut.vec[r] <- cut
      top.key.sets[[r]] <- rep.keys[[r]][mm >= cut]
    }
  }
  union.keys <- base::unique(base::unlist(top.key.sets, use.names = FALSE))
  n.kept <- base::length(union.keys)
  if (!base::is.null(n.total) && n.total < n.kept) {
    base::stop("Supplied n.total (", n.total, ") is smaller than union of observed active edges (", n.kept, ")")
  }
  n <- base::max(n, base::as.double(n.kept))

  X <- base::matrix(0, n.kept, n.rep)
  ranks <- base::matrix(Inf, n.kept, n.rep)
  signs <- base::matrix(0L, n.kept, n.rep)
  tw.rows <- base::as.integer(base::min(base::as.double(top.m.eff), base::max(0, max.nnz)))
  top.weights <- base::matrix(0, tw.rows, n.rep)

  for (r in base::seq_len(n.rep)) {
    s <- sorted.mag[[r]]
    m.r <- base::length(s)
    if (m.r == 0L || n.kept == 0L) next
    k.fill <- base::min(tw.rows, m.r)
    if (k.fill > 0L) {
      top.weights[base::seq_len(k.fill), r] <- s[m.r:(m.r - k.fill + 1L)]
    }
    pos <- base::match(union.keys, rep.keys[[r]])
    present <- !base::is.na(pos)
    if (base::any(present)) {
      m.present <- rep.mag[[r]][pos[present]]
      n.ge <- m.r - base::findInterval(m.present, s, left.open = TRUE)
      n.ge <- base::pmax(1, n.ge)
      if (!base::is.null(top.m.req)) {
        in.c <- m.present >= cut.vec[r]
        idx.p <- base::which(present)[in.c]
        if (base::length(idx.p) > 0L) {
          ranks[idx.p, r] <- n.ge[in.c]
          X[idx.p, r] <- n / n.ge[in.c] - 1
          signs[idx.p, r] <- rep.sgn[[r]][pos[idx.p]]
        }
      } else {
        ranks[present, r] <- n.ge
        X[present, r] <- n / n.ge - 1
        signs[present, r] <- rep.sgn[[r]][pos[present]]
      }
    }
  }

  max.jaccard <- .compute_top_jaccard(ranks, n, top.m.eff, n.rep)

  if (n.kept == 0L) {
    edge.table <- tibble::tibble(from = base::character(0), to = base::character(0))
  } else if (is_sparse) {
    k0 <- union.keys - 1
    row.i <- base::as.integer((k0 %% nr.d) + 1)
    col.j <- base::as.integer((k0 %/% nr.d) + 1)
    raw.from <- if (!base::is.null(ref.rn)) ref.rn[row.i] else base::as.character(row.i)
    raw.to <- if (!base::is.null(ref.cn)) ref.cn[col.j] else base::as.character(col.j)
    ep <- .canonical_edge_endpoints(raw.from, raw.to, symmetric)
    edge.table <- tibble::tibble(from = ep$from, to = ep$to)
  } else {
    parts <- base::strsplit(union.keys, "\r", fixed = TRUE)
    ep <- .canonical_edge_endpoints(
      base::vapply(parts, `[[`, base::character(1), 1L),
      base::vapply(parts, `[[`, base::character(1), 2L),
      symmetric
    )
    edge.table <- tibble::tibble(from = ep$from, to = ep$to)
  }
  cons <- .compute_consensus(X, signs, weight.mode)

  res <- base::list(
    X = X, ranks = ranks, signs = signs, active.counts = active.counts,
    kept = base::seq_len(n.kept), idx = NULL, n = n, n.rep = n.rep,
    top.m = top.m.eff, is.truncated = is.truncated,
    top.weights = top.weights, symmetric = symmetric,
    weight.mode = weight.mode, dims = dims, rownames = ref.rn, colnames = ref.cn,
    input.type = if (is_sparse) "sparse" else "edgelist",
    edge.table = edge.table, edge.keys = union.keys,
    universe = univ,
    consensus.score = cons$score,
    consensus.sign = cons$sign,
    consensus.order = cons$order,
    max.top.jaccard = max.jaccard
  )
  base::class(res) <- "noisyr_adjacency_edges"
  res
}

# Double-safe top-edge overlap Jaccard diagnostic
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

# Universal truncation-independent geometric K grid (fixes G6, G7, G15).
# Truncated streaming grids are an exact prefix of untruncated in-memory grids!
.build_topset_grid <- function(n, max.active, top.m, c.factor, is.truncated = FALSE, grid.ratio = 1.20) {
  if (!base::is.finite(grid.ratio) || grid.ratio <= 1.0) {
    base::stop("grid.ratio must be finite and > 1")
  }
  if (max.active < 2) return(base::numeric(0))
  n.d <- base::as.double(n)
  ma.d <- base::as.double(max.active)
  tm.d <- base::as.double(top.m)

  if (base::isTRUE(is.truncated)) {
    k.max <- base::min(ma.d, base::floor(tm.d / c.factor), base::floor(0.95 * n.d))
  } else {
    # Untruncated network (dense or full sparse): all active edges are observed
    k.max <- base::min(ma.d, base::floor(0.95 * n.d))
  }
  if (k.max < 2) {
    k.max <- base::min(ma.d, tm.d, base::floor(0.5 * n.d))
  }
  if (k.max < 2) return(base::numeric(0))

  # Universal canonical geometric ladder anchored at 5 with >= 5-edge shells
  # (independent of top.m & max.active; avoids high-variance 2-edge micro-shells)
  if (k.max < 5) {
    return(base::unique(base::as.double(base::seq.int(2L, base::as.integer(base::floor(k.max))))))
  }
  ks <- 5
  cur <- 5
  while (cur < k.max) {
    step.min <- 5
    nxt <- base::max(cur + step.min, base::round(cur * grid.ratio))
    if (nxt > k.max) {
      if (!base::isTRUE(is.truncated) && k.max > cur) {
        ks <- base::c(ks, base::floor(k.max))
      }
      break
    }
    ks <- base::c(ks, nxt)
    cur <- nxt
  }
  base::unique(base::as.double(ks))
}

# Build stratum IDs and per-stratum universe sizes for within_target / within_regulator nulls
.build_edge_strata <- function(edges, by = c("target", "regulator")) {
  by <- base::match.arg(by)
  et <- edges$edge.table
  ids <- if (by == "target") et$to else et$from
  u.ids <- base::unique(ids)
  sid <- base::match(ids, u.ids)
  univ <- edges$universe
  n.per <- if (!base::is.null(univ)) {
    if (by == "target") univ$n.per.target else univ$n.per.regulator
  } else NULL
  if (!base::is.null(n.per) && base::all(u.ids %in% base::names(n.per))) {
    sn <- base::as.double(n.per[u.ids])
  } else {
    # Fallback: equal partition of n across observed strata, floored at observed stratum count
    obs.cnt <- base::tabulate(sid, nbins = base::length(u.ids))
    avg.n <- base::max(2, edges$n / base::max(1L, base::length(u.ids)))
    sn <- base::pmax(base::as.double(obs.cnt), avg.n)
  }
  sn <- base::pmax(1, sn)
  base::list(stratum_id = base::as.integer(sid), stratum_n = base::as.double(sn), labels = u.ids)
}

# Sinkhorn-calibrated bipartite degree-preserving null expectation/variance per (g, j) (fixes G2)
.compute_degree_preserving_topset <- function(edges, base.out, grid.k, c.factor, sign.aware, null.adjust) {
  ranks <- edges$ranks
  signs <- edges$signs
  et <- edges$edge.table
  M <- base::nrow(ranks)
  R <- base::ncol(ranks)
  G <- base::length(grid.k)
  T.vec <- base::pmax(1, base::pmin(edges$n, base::floor(c.factor * grid.k)))

  is.sym <- base::isTRUE(edges$symmetric)
  if (is.sym) {
    nodes <- base::union(et$from, et$to)
    u.id <- base::match(et$from, nodes)
    v.id <- base::match(et$to, nodes)
    n.v <- base::length(nodes)
  } else {
    regs <- base::unique(et$from)
    tgts <- base::unique(et$to)
    r.id <- base::match(et$from, regs)
    t.id <- base::match(et$to, tgts)
    n.r <- base::length(regs)
    n.t <- base::length(tgts)
  }

  shell_p0 <- base::matrix(NA_real_, G, R)
  shell_ex <- base::matrix(NA_real_, G, R)
  shell_z  <- base::matrix(NA_real_, G, R)
  shell_p  <- base::matrix(NA_real_, G, R)
  cum_p0   <- base::matrix(NA_real_, G, R)
  cum_ex   <- base::matrix(NA_real_, G, R)
  cum_z    <- base::matrix(NA_real_, G, R)
  cum_p    <- base::matrix(NA_real_, G, R)

  # Precompute per-replicate degree-calibrated propensities at each T_g via exact Sinkhorn-Knopp
  for (g in base::seq_len(G)) {
    Tg <- T.vec[g]
    Kg <- grid.k[g]
    Kprev <- if (g > 1L) grid.k[g - 1L] else 0

    pi.tot.list <- base::vector("list", R)
    pi.pos.list <- base::vector("list", R)
    pi.neg.list <- base::vector("list", R)

    fit_sinkhorn_edge <- function(in.mask) {
      m.tot <- base::sum(in.mask)
      if (m.tot <= 0L) return(base::rep(0, M))
      if (is.sym) {
        # Exact O(n_v log n_v) symmetric undirected capped Sinkhorn-Knopp (no self-loops):
        # solves sum_{v != u} min(1, a_u * a_v) = deg_u using damped sqrt contraction
        deg <- base::as.double(base::tabulate(u.id[in.mask], nbins = n.v) +
                               base::tabulate(v.id[in.mask], nbins = n.v))
        act.v <- base::which(deg > 0)
        n.va <- base::length(act.v)
        if (n.va < 2L) return(base::rep(0, M))
        deg.a <- base::pmin(deg[act.v], base::as.double(n.va - 1L))
        a.act <- deg.a / base::sqrt(base::max(1, 2 * base::as.double(m.tot)))
        for (it in 1:16) {
          as <- base::sort.int(a.act, method = "radix")
          cs.a <- base::c(0, base::cumsum(as))
          pos <- base::findInterval(1 / base::pmax(a.act, 1e-300), as)
          rs.exact <- a.act * cs.a[pos + 1L] + (n.va - pos) - base::pmin(1, a.act * a.act)
          ok <- rs.exact > 0
          if (base::any(ok)) a.act[ok] <- a.act[ok] * base::sqrt(deg.a[ok] / rs.exact[ok])
        }
        a <- base::numeric(n.v); a[act.v] <- a.act
        return(base::pmin(1, base::pmax(0, a[u.id] * a[v.id])))
      }
      dr <- base::as.double(base::tabulate(r.id[in.mask], nbins = n.r))
      dt <- base::as.double(base::tabulate(t.id[in.mask], nbins = n.t))
      act.r <- base::which(dr > 0)
      act.t <- base::which(dt > 0)
      if (base::length(act.r) == 0L || base::length(act.t) == 0L) return(base::rep(0, M))
      dr.a <- dr[act.r]
      dt.a <- dt[act.t]
      n.ra <- base::length(act.r)
      n.ta <- base::length(act.t)
      # Exact O((n_r + n_t) log(n_r + n_t)) full-bipartite capped Sinkhorn-Knopp:
      # solves sum_t min(1, a_i * b_t) = dr_i AND sum_i min(1, a_i * b_t) = dt_t
      a.act <- dr.a / base::sqrt(base::max(1, base::as.double(m.tot)))
      b.act <- dt.a / base::sqrt(base::max(1, base::as.double(m.tot)))
      for (it in 1:8) {
        bs <- base::sort.int(b.act, method = "radix")
        cs.b <- base::c(0, base::cumsum(bs))
        pos.r <- base::findInterval(1 / base::pmax(a.act, 1e-300), bs)
        rs.exact <- a.act * cs.b[pos.r + 1L] + (n.ta - pos.r)
        ok.r <- rs.exact > 0
        if (base::any(ok.r)) a.act[ok.r] <- a.act[ok.r] * (dr.a[ok.r] / rs.exact[ok.r])

        as <- base::sort.int(a.act, method = "radix")
        cs.a <- base::c(0, base::cumsum(as))
        pos.t <- base::findInterval(1 / base::pmax(b.act, 1e-300), as)
        ts.exact <- b.act * cs.a[pos.t + 1L] + (n.ra - pos.t)
        ok.t <- ts.exact > 0
        if (base::any(ok.t)) b.act[ok.t] <- b.act[ok.t] * (dt.a[ok.t] / ts.exact[ok.t])
      }
      a <- base::numeric(n.r); a[act.r] <- a.act
      b <- base::numeric(n.t); b[act.t] <- b.act
      base::pmin(1, base::pmax(0, a[r.id] * b[t.id]))
    }

    for (k in base::seq_len(R)) {
      in.k <- base::is.finite(ranks[, k]) & (ranks[, k] <= Tg)
      if (sign.aware) {
        pi.pos.list[[k]] <- fit_sinkhorn_edge(in.k & (signs[, k] > 0L))
        pi.neg.list[[k]] <- fit_sinkhorn_edge(in.k & (signs[, k] < 0L))
      } else {
        pi.tot.list[[k]] <- fit_sinkhorn_edge(in.k)
      }
    }

    for (j in base::seq_len(R)) {
      rj <- ranks[, j]
      sj <- signs[, j]
      in.cu <- base::is.finite(rj) & (rj <= Kg)
      in.sh <- in.cu & (rj > Kprev)

      eval_set <- function(mask, obs.ov) {
        m.cnt <- base::sum(mask)
        if (m.cnt <= 0L || !base::is.finite(obs.ov)) {
          return(base::c(NA_real_, NA_real_, NA_real_, NA_real_))
        }
        sum.mu <- 0
        sum.var <- 0
        idx.m <- base::which(mask)
        for (k in base::seq_len(R)) {
          if (k == j) next
          if (sign.aware) {
            pp <- pi.pos.list[[k]][idx.m]
            pm <- pi.neg.list[[k]][idx.m]
            p.e <- base::ifelse(sj[idx.m] > 0L, pp, base::ifelse(sj[idx.m] < 0L, pm, 0))
          } else {
            p.e <- pi.tot.list[[k]][idx.m]
          }
          sum.mu <- sum.mu + base::sum(p.e)
          sum.var <- sum.var + base::sum(p.e * (1 - p.e))
        }
        denom <- base::as.double(R - 1L) * base::as.double(m.cnt)
        mean.p0 <- sum.mu / denom
        ex <- if (null.adjust) (obs.ov - mean.p0) else obs.ov
        sd.s <- base::sqrt(base::max(0, sum.var))
        se <- sd.s / denom
        z.val <- if (se > 0) (obs.ov - mean.p0) / se else if (obs.ov > mean.p0 + 1e-12) Inf else 0
        s.obs <- obs.ov * denom
        if (sd.s <= 0) {
          p.val <- if (s.obs > sum.mu + 1e-12) 0 else 1
        } else {
          p.val <- stats::pnorm((s.obs - 0.5 - sum.mu) / sd.s, lower.tail = FALSE)
          if (s.obs <= 30 && sum.mu > 0 && sum.mu < 10) {
            p.pois <- stats::ppois(s.obs - 1, sum.mu, lower.tail = FALSE)
            if (base::is.finite(p.pois) && p.pois > p.val) p.val <- p.pois
          }
        }
        base::c(mean.p0, ex, z.val, base::min(1, base::max(0, p.val)))
      }

      sh.r <- eval_set(in.sh, base.out$shell_overlap[g, j])
      shell_p0[g, j] <- sh.r[1L]; shell_ex[g, j] <- sh.r[2L]
      shell_z[g, j]  <- sh.r[3L]; shell_p[g, j]  <- sh.r[4L]

      cu.r <- eval_set(in.cu, base.out$cum_overlap[g, j])
      cum_p0[g, j] <- cu.r[1L]; cum_ex[g, j] <- cu.r[2L]
      cum_z[g, j]  <- cu.r[3L]; cum_p[g, j]  <- cu.r[4L]
    }
  }

  base::list(
    shell_overlap = base.out$shell_overlap,
    shell_excess = shell_ex, shell_p0 = shell_p0, shell_z = shell_z, shell_p = shell_p,
    shell_n = base.out$shell_n,
    cum_overlap = base.out$cum_overlap,
    cum_excess = cum_ex, cum_p0 = cum_p0, cum_z = cum_z, cum_p = cum_p,
    cum_n = base.out$cum_n
  )
}

#' Geometric-grid top-set overlap reproducibility across replicate GRNs
#' @description Evaluates local-shell and cumulative top-set overlap across
#' independent replicate GRNs on a universal geometric cutoff grid \eqn{K_1 < \dots < K_G}
#' with exact tie-aware hypergeometric null expectations, exact signed
#' multivariate-hypergeometric variance, and exact discrete upper-tail p-values
#' (\code{shell_p}, \code{cum_p}). Supports a hierarchy of null models via
#' \code{null.model}: global \code{"exchangeable"}, target-stratified
#' \code{"within_target"}, regulator-stratified \code{"within_regulator"}, and
#' joint bipartite \code{"degree_preserving"}.
#' @param edges a \code{noisyr_adjacency_edges} object from
#' \code{\link{prepare_adjacency_edges}} or
#' \code{\link{prepare_adjacency_edges_streaming}}
#' @param delta log2 tolerance factor (\eqn{c = 2^{\delta}}); default 1 (\eqn{c = 2})
#' @param null.adjust logical; subtract exact null expectation \eqn{p_0}; default \code{TRUE}
#' @param sign.aware logical or \code{NULL}; if \code{NULL}, defaults to
#' \code{identical(edges$weight.mode, "signed")}
#' @param grid.k optional integer vector of strictly increasing positive cutoff
#' sizes \eqn{K}; auto-constructed universally if \code{NULL}
#' @param grid.ratio geometric spacing multiplier for automatic grid; default 1.20
#' @param null.model statistical null hypothesis: \code{"exchangeable"} (default),
#' \code{"within_target"}, \code{"within_regulator"}, or \code{"degree_preserving"}
#' @return An object of class \code{noisyr_topset_curves} containing \code{grid.k},
#' \code{shell_overlap}, \code{shell_excess}, \code{shell_p0}, \code{shell_z},
#' \code{shell_p}, \code{shell_n}, \code{cum_overlap}, \code{cum_excess},
#' \code{cum_p0}, \code{cum_z}, \code{cum_p}, \code{cum_n}, \code{global_p_value},
#' and when a conditioned null is used, \code{exchangeable_shell_excess} for
#' distinguishing total vs structure-conditioned reproducibility.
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
  grid.ratio = 1.20,
  null.model = c("exchangeable", "within_target", "within_regulator", "degree_preserving")
) {
  null.model <- base::match.arg(null.model)
  if (!base::inherits(edges, "noisyr_adjacency_edges")) {
    base::stop("edges must be a noisyr_adjacency_edges object")
  }
  if (base::isTRUE(edges$symmetric) && null.model %in% c("within_target", "within_regulator")) {
    base::stop(
      "null.model = '", null.model, "' requires a directed (symmetric = FALSE) network; ",
      "for undirected networks use null.model = 'degree_preserving' or 'exchangeable'"
    )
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
  is.trunc <- base::isTRUE(edges$is.truncated)

  if (base::is.null(grid.k)) {
    grid.k <- .build_topset_grid(n, max.active, edges$top.m, c.factor,
                                 is.truncated = is.trunc, grid.ratio = grid.ratio)
  } else {
    if (!base::is.numeric(grid.k) || base::any(!base::is.finite(grid.k)) ||
        base::any(grid.k < 1) || base::any(grid.k > n) ||
        base::any(base::abs(grid.k - base::round(grid.k)) > 1e-8)) {
      base::stop("grid.k must contain finite positive integers in [1, n]")
    }
    grid.k <- base::sort(base::unique(base::as.double(base::round(grid.k))))
  }

  if (base::length(grid.k) == 0L || base::nrow(edges$X) == 0L || max.active < 2) {
    empty.m <- base::matrix(NA_real_, 0L, n.rep)
    res <- base::list(
      grid.k = base::numeric(0), c.factor = c.factor, delta = delta,
      sign.aware = base::isTRUE(sign.aware), null.adjust = null.adj,
      null.model = null.model, n = n, n.rep = n.rep, all.empty = TRUE,
      global_p_value = 1, n_tests = 0L,
      shell_overlap = empty.m, shell_excess = empty.m, shell_p0 = empty.m,
      shell_z = empty.m, shell_p = empty.m, shell_n = empty.m,
      cum_overlap = empty.m, cum_excess = empty.m, cum_p0 = empty.m,
      cum_z = empty.m, cum_p = empty.m, cum_n = empty.m,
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

  exch.out <- .Call(
    .C_noisyr_topset_overlap_c,
    ranks, signs, grid.k, base::as.double(c.factor), n,
    base::isTRUE(sign.aware), null.adj
  )

  if (null.model == "exchangeable") {
    out <- exch.out
  } else if (null.model %in% c("within_target", "within_regulator")) {
    st <- .build_edge_strata(edges, by = if (null.model == "within_target") "target" else "regulator")
    out <- .Call(
      .C_noisyr_topset_stratified_c,
      ranks, signs, grid.k, base::as.double(c.factor),
      st$stratum_id, st$stratum_n,
      base::isTRUE(sign.aware), null.adj
    )
  } else {
    out <- .compute_degree_preserving_topset(
      edges, exch.out, grid.k, c.factor, base::isTRUE(sign.aware), null.adj
    )
  }

  all.p <- base::c(out$shell_p[base::is.finite(out$shell_p)], out$cum_p[base::is.finite(out$cum_p)])
  n.tests <- base::length(all.p)
  global.p <- if (n.tests > 0L) base::min(1, base::as.double(n.tests) * base::min(all.p)) else 1

  rev.idx <- base::rev(base::seq_along(grid.k))
  tail.lvls <- base::matrix(base::rep(n / grid.k[rev.idx] - 1, n.rep), ncol = n.rep)
  res <- base::c(
    base::list(
      grid.k = grid.k, c.factor = c.factor, delta = delta,
      sign.aware = base::isTRUE(sign.aware), null.adjust = null.adj,
      null.model = null.model, n = n, n.rep = n.rep, all.empty = FALSE,
      global_p_value = global.p, n_tests = n.tests
    ),
    out,
    base::list(
      exchangeable_shell_excess = exch.out$shell_excess,
      exchangeable_cum_excess = exch.out$cum_excess,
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
#' @param null.adjust logical; subtract the independence baseline
#' \eqn{p_0 = \min(1, 2^{-(L_j - \delta)})}; default \code{TRUE}
#' @param n.cores number of cores for parallelising across replicates on unix-alikes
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
  null.adjust = TRUE,
  n.cores = 1L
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

# Validate similarity.threshold scalar/auto argument strictly (fixes G15)
.parse_sim_threshold <- function(similarity.threshold) {
  if (base::is.character(similarity.threshold)) {
    if (base::length(similarity.threshold) == 1L && base::identical(similarity.threshold, "auto")) {
      return(base::list(auto = TRUE, value = NA_real_))
    }
    base::stop("similarity.threshold must be a finite numeric value in [0, 1] or 'auto'")
  }
  if (!base::is.numeric(similarity.threshold) || base::length(similarity.threshold) != 1L ||
      !base::is.finite(similarity.threshold) || similarity.threshold < 0 || similarity.threshold > 1) {
    base::stop("similarity.threshold must be a single finite number in [0, 1] or 'auto'")
  }
  base::list(auto = FALSE, value = base::as.numeric(similarity.threshold))
}

# Read per-replicate K* from a noisyr_topset_curves object with exact discrete
# FWER calibration (fixes G1, G4, G5).
.read_topset_k <- function(
  curves,
  similarity.threshold = 0.3,
  z.min = 3.0,
  alpha = 0.05,
  selection.rule = c("shell", "lcb"),
  active.counts = NULL
) {
  selection.rule <- base::match.arg(selection.rule)
  thr.spec <- .parse_sim_threshold(similarity.threshold)
  n.rep <- curves$n.rep
  G <- base::length(curves$grid.k)
  if (base::isTRUE(curves$all.empty) || G == 0L) {
    return(base::list(
      n.ge = base::rep(0, n.rep),
      tau.used = base::rep(NA_real_, n.rep),
      peak.excess = base::rep(0, n.rep),
      global_p_value = 1,
      status = "insufficient_evidence"
    ))
  }
  if (!base::is.numeric(alpha) || base::length(alpha) != 1L || !base::is.finite(alpha) || alpha <= 0 || alpha > 1) {
    base::stop("alpha must be a finite number in (0, 1]")
  }
  grid.k <- curves$grid.k
  use.null.gate <- base::isTRUE(curves$null.adjust)
  has.exact.p <- !base::is.null(curves$shell_p) && !base::is.null(curves$cum_p)

  # Global Bonferroni FWER calibration across all populated (g, j) shell + cumulative tests (G1)
  n.tests <- if (!base::is.null(curves$n_tests) && curves$n_tests > 0L) {
    base::as.double(curves$n_tests)
  } else {
    base::max(1, base::as.double(base::sum(base::is.finite(curves$shell_excess)) +
                                   base::sum(base::is.finite(curves$cum_excess))))
  }
  p.bonf <- alpha / n.tests
  p.z <- if (base::is.finite(z.min) && z.min > 0) stats::pnorm(z.min, lower.tail = FALSE) else 1
  p.crit <- base::min(p.bonf, p.z)
  z.eff <- stats::qnorm(p.crit, lower.tail = FALSE)

  global.p <- if (!base::is.null(curves$global_p_value)) curves$global_p_value else NA_real_

  n.ge <- base::numeric(n.rep)
  tau.used <- base::numeric(n.rep)
  peak.excess <- base::numeric(n.rep)

  # Network-level exact FWER gate: if no test anywhere passes alpha/n_tests, abstain globally
  if (use.null.gate && has.exact.p && base::is.finite(global.p) && global.p > alpha) {
    for (j in base::seq_len(n.rep)) {
      all.fin <- base::c(curves$shell_excess[, j], curves$cum_excess[, j])
      all.fin <- all.fin[base::is.finite(all.fin)]
      peak.excess[j] <- if (base::length(all.fin) > 0L) base::max(all.fin) else 0
      tau.used[j] <- if (thr.spec$auto) NA_real_ else thr.spec$value
    }
    return(base::list(
      n.ge = n.ge, tau.used = tau.used, peak.excess = peak.excess,
      global_p_value = global.p, status = "no_crossing"
    ))
  }

  for (j in base::seq_len(n.rep)) {
    sh <- curves$shell_excess[, j]
    sh.z <- curves$shell_z[, j]
    sh.p <- if (has.exact.p) curves$shell_p[, j] else stats::pnorm(sh.z, lower.tail = FALSE)
    cu <- curves$cum_excess[, j]
    cu.z <- curves$cum_z[, j]
    cu.p <- if (has.exact.p) curves$cum_p[, j] else stats::pnorm(cu.z, lower.tail = FALSE)

    sh.fin <- base::is.finite(sh)
    cu.fin <- base::is.finite(cu)
    sh.sig <- sh.fin & (!use.null.gate | (base::is.finite(sh.p) & sh.p <= p.crit))
    cu.sig <- cu.fin & (!use.null.gate | (base::is.finite(cu.p) & cu.p <= p.crit))

    all.fin <- base::c(sh[sh.fin], cu[cu.fin])
    peak.excess[j] <- if (base::length(all.fin) > 0L) base::max(all.fin) else 0

    if (thr.spec$auto) {
      # Auto mode only activates after exact FWER-calibrated significance gate passes
      sig.cu <- cu[cu.sig]
      sig.all <- base::c(sig.cu, sh[sh.sig])
      if (base::length(sig.all) == 0L || base::max(sig.all) < 0.08) {
        tau.used[j] <- 0.15
        n.ge[j] <- 0
        next
      }
      ref.peak <- if (base::length(sig.cu) > 0L) base::max(sig.cu) else base::max(sig.all)
      tau.j <- base::max(0.15, base::min(0.30, 0.40 * ref.peak))
    } else {
      tau.j <- thr.spec$value
    }
    tau.used[j] <- tau.j

    if (selection.rule == "lcb" && use.null.gate) {
      sh.se <- base::ifelse(base::is.finite(sh.z) & base::abs(sh.z) > 1e-12 & sh > 0,
                            sh / sh.z, NA_real_)
      cu.se <- base::ifelse(base::is.finite(cu.z) & base::abs(cu.z) > 1e-12 & cu > 0,
                            cu / cu.z, NA_real_)
      sh.lcb <- base::ifelse(base::is.finite(sh.se), sh - z.eff * sh.se, sh)
      cu.lcb <- base::ifelse(base::is.finite(cu.se), cu - z.eff * cu.se, cu)
      cu.pass <- cu.sig & (cu.lcb >= tau.j)
      sh.pass <- sh.sig & (sh.lcb >= tau.j)
    } else {
      cu.pass <- cu.sig & (cu >= tau.j)
      sh.pass <- sh.sig & (sh >= tau.j)
    }

    if (!base::any(cu.pass) && !base::any(sh.pass)) {
      n.ge[j] <- 0
      next
    }

    # Shell-CUSUM optimal change-point estimator:
    # Maximise net above-threshold shell signal J(g) = sum_{m <= g} n_m * (s_m - tau_j)
    # over passing candidates (breaks ties to earliest index so empty tie-block shells
    # never advance the cutoff; tracks left-ramp plateaus without jumping over unsupported
    # voids whose deficit outweighs any later bump; fixes G4).
    sh.score <- if (selection.rule == "lcb" && use.null.gate) sh.lcb else sh
    n.shell <- if (!base::is.null(curves$shell_n) && base::nrow(curves$shell_n) == G && base::ncol(curves$shell_n) >= j) {
      base::as.double(curves$shell_n[, j])
    } else {
      base::diff(base::c(0, grid.k))
    }
    n.shell[!base::is.finite(n.shell) | !sh.fin] <- 0
    delta.sh <- base::ifelse(sh.fin & n.shell > 0, n.shell * (sh.score - tau.j), 0)
    cusum.sh <- base::cumsum(delta.sh)

    cand.g <- if (base::any(sh.pass)) base::which(sh.pass) else base::which(cu.pass)
    g.last <- cand.g[base::which.max(cusum.sh[cand.g])]

    # Interpolate ONLY into an immediately adjacent, statistically significant failing shell (fixes G4)
    k.star <- grid.k[g.last]
    if (selection.rule == "shell" && g.last < G) {
      g.next <- g.last + 1L
      if (sh.fin[g.next] && sh.sig[g.next]) {
        y1 <- if (sh.fin[g.last]) sh[g.last] else cu[g.last]
        y2 <- sh[g.next]
        if (base::is.finite(y1) && base::is.finite(y2) && y1 > tau.j && y2 < tau.j && y1 > y2) {
          frac <- (y1 - tau.j) / (y1 - y2)
          k.star <- grid.k[g.last] + frac * (grid.k[g.next] - grid.k[g.last])
        }
      }
    }
    k.rep <- base::max(1, base::round(k.star))
    # Cap strictly by replicate's observed active edge count so weight.threshold is never 0 (fixes G4)
    if (!base::is.null(active.counts) && base::length(active.counts) >= j) {
      k.rep <- base::min(k.rep, base::as.double(active.counts[j]))
    }
    n.ge[j] <- k.rep
  }

  # Strict majority confirmation across replicates (R=2 requires both replicates; fixes G1/G4)
  min.confirm <- base::as.integer(base::floor(n.rep / 2) + 1L)
  n.pos <- base::sum(n.ge > 0)
  status <- if (n.pos < min.confirm) "no_crossing" else "ok"
  base::list(
    n.ge = n.ge, tau.used = tau.used, peak.excess = peak.excess,
    global_p_value = global.p, min_confirm = min.confirm, n_confirmed = n.pos,
    status = status
  )
}

# Compute genuine per-edge reproducibility diagnostics using canonical edge keys (fixes G8 & G14)
.annotate_selected_edges <- function(sel.tbl, edges, curves, k, sel.rows = NULL) {
  n.sel <- base::nrow(sel.tbl)
  if (n.sel == 0L) {
    if (base::identical(edges$weight.mode, "signed")) {
      sel.tbl$sign <- base::integer(0)
      sel.tbl$sign_agreement <- base::numeric(0)
    }
    sel.tbl$support_n <- base::integer(0)
    sel.tbl$eligible_n <- base::integer(0)
    sel.tbl$replicate_support <- base::numeric(0)
    sel.tbl$rank_median <- base::numeric(0)
    sel.tbl$rank_iqr <- base::numeric(0)
    sel.tbl$rank_shell_excess <- base::numeric(0)
    return(sel.tbl)
  }

  # Always canonicalise undirected endpoints before key matching (fixes G8)
  ep.sel <- .canonical_edge_endpoints(sel.tbl$from, sel.tbl$to, edges$symmetric)
  sel.tbl$from <- ep.sel$from
  sel.tbl$to <- ep.sel$to

  if (base::is.null(sel.rows)) {
    if (base::nrow(edges$edge.table) > 0L) {
      ep.ref <- .canonical_edge_endpoints(edges$edge.table$from, edges$edge.table$to, edges$symmetric)
      k.sel <- base::paste(ep.sel$from, ep.sel$to, sep = "\r")
      k.ref <- base::paste(ep.ref$from, ep.ref$to, sep = "\r")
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

  support.n <- base::integer(n.sel)
  eligible.n <- base::integer(n.sel)
  support <- base::rep(0, n.sel)
  rank.med <- base::rep(Inf, n.sel)
  rank.iqr <- base::rep(NA_real_, n.sel)
  sign.col <- base::integer(n.sel)
  sign.agr <- base::rep(NA_real_, n.sel)
  matched <- !base::is.na(sel.rows)

  if (base::any(matched) && !base::is.null(ranks) && base::nrow(ranks) > 0L) {
    rm <- ranks[sel.rows[matched], , drop = FALSE]
    fin.m <- base::is.finite(rm)
    in.set <- fin.m & (rm <= rank.cut)
    s.n <- base::as.integer(base::rowSums(in.set))
    e.n <- base::as.integer(base::rowSums(fin.m))
    support.n[matched] <- s.n
    eligible.n[matched] <- e.n
    support[matched] <- s.n / n.rep

    m.idx <- base::which(matched)
    for (ii in base::seq_along(m.idx)) {
      rv <- rm[ii, fin.m[ii, ]]
      if (base::length(rv) > 0L) {
        rank.med[m.idx[ii]] <- stats::median(rv)
        rank.iqr[m.idx[ii]] <- if (base::length(rv) >= 2L) stats::IQR(rv) else 0
      }
    }

    if (!base::is.null(signs)) {
      sm <- signs[sel.rows[matched], , drop = FALSE]
      if ("sign" %in% base::names(sel.tbl)) {
        ref.s <- sel.tbl$sign[matched]
      } else {
        ref.s <- base::as.integer(base::sign(base::rowSums(sm * fin.m)))
        sign.col[matched] <- ref.s
      }
      n.obs.s <- base::rowSums(fin.m & (sm != 0L))
      same.s <- base::rowSums(fin.m & (sm == ref.s) & (ref.s != 0L))
      sign.agr[matched] <- base::ifelse(n.obs.s > 0L, same.s / n.obs.s, NA_real_)
    }
  }

  # Clearly named rank-level shell excess (NOT misrepresented as edge-specific; fixes G14)
  rank.sh <- base::rep(NA_real_, n.sel)
  if (base::inherits(curves, "noisyr_topset_curves") && base::length(curves$grid.k) > 0L) {
    mean.sh <- base::rowMeans(curves$shell_excess, na.rm = TRUE)
    ok.g <- base::is.finite(mean.sh)
    if (base::sum(ok.g) >= 2L) {
      rank.sh <- stats::approx(curves$grid.k[ok.g], mean.sh[ok.g],
                               xout = base::seq_len(n.sel), rule = 2)$y
    } else if (base::sum(ok.g) == 1L) {
      rank.sh <- base::rep(mean.sh[ok.g], n.sel)
    }
  }

  if (base::identical(edges$weight.mode, "signed") && !("sign" %in% base::names(sel.tbl))) {
    sel.tbl$sign <- sign.col
  }
  if (base::identical(edges$weight.mode, "signed")) {
    sel.tbl$sign_agreement <- sign.agr
  }
  sel.tbl$support_n <- support.n
  sel.tbl$eligible_n <- eligible.n
  sel.tbl$replicate_support <- support
  sel.tbl$rank_median <- rank.med
  sel.tbl$rank_iqr <- rank.iqr
  sel.tbl$rank_shell_excess <- rank.sh
  sel.tbl
}

#' Read thresholded GRN edges from precomputed curves
#' @description Fast second step of \code{\link{noisyr_adjacency}}: reads off
#' calibrated per-replicate edge counts, raw weight thresholds, status (\code{"ok"},
#' \code{"no_crossing"}, or \code{"insufficient_evidence"}), global p-value,
#' uncertainty bounds \code{k.ci}, and selected edges with genuine edge-level
#' reproducibility annotations (\code{support_n}, \code{eligible_n},
#' \code{replicate_support}, \code{rank_median}, \code{rank_iqr},
#' \code{rank_shell_excess}, plus strict \code{sign} and \code{sign_agreement}
#' in signed mode).
#' @param curves output of \code{\link{calculate_edge_topset}} or
#' \code{\link{calculate_noise_threshold_curves}}
#' @param edges output of \code{\link{prepare_adjacency_edges}} or
#' \code{\link{prepare_adjacency_edges_streaming}}
#' @param similarity.threshold reproducibility threshold (numeric in \code{[0, 1]},
#' or \code{"auto"} for \code{noisyr_topset_curves}); default 0.3
#' @param full.adj optional full-data adjacency network (dense matrix, sparse
#' \code{Matrix}, or edge-list \code{data.frame}) to threshold at \eqn{K}
#' @param z.min minimum analytical Z-score gate combined with exact discrete FWER
#' calibration; default 3.0
#' @param alpha global family-wise error rate control level across all grid/replicate
#' tests under \code{noisyr_topset_curves} with \code{null.adjust = TRUE}; default 0.05
#' @param selection.rule cutoff estimator under \code{noisyr_topset_curves}:
#' \code{"shell"} (default) or \code{"lcb"} (lower-confidence-bound crossing)
#' @param min.sign.agreement minimum fraction of eligible replicates agreeing on
#' edge sign under \code{weight.mode = "signed"}; default 0.6 (for 2 replicates,
#' requires 2/2 agreement; rejects unresolved \code{sign == 0} edges)
#' @param allow.unresolved.sign logical; if \code{FALSE} (default), signed mode
#' never selects edges with unresolved sign (\code{sign == 0}) or sign agreement
#' below \code{min.sign.agreement}
#' @return A list containing \code{status}, \code{n.edges}, \code{n.ge}, \code{k.ci},
#' \code{global.p.value}, \code{tail.threshold}, \code{weight.threshold},
#' \code{tau.used}, \code{peak.reproducibility}, \code{selected.edges}, and \code{selected}.
#' @seealso \code{\link{noisyr_adjacency}}, \code{\link{calculate_edge_topset}}
#' @export
adjacency_edges_from_curves <- function(
  curves,
  edges,
  similarity.threshold = 0.3,
  full.adj = NULL,
  z.min = 3.0,
  alpha = 0.05,
  selection.rule = c("shell", "lcb"),
  min.sign.agreement = 0.6,
  allow.unresolved.sign = FALSE
) {
  selection.rule <- base::match.arg(selection.rule)
  n.rep <- edges$n.rep
  n <- base::as.double(edges$n)
  active.counts <- if (!base::is.null(edges$active.counts)) edges$active.counts else base::rep(base::nrow(edges$X), n.rep)
  weight.mode <- if (!base::is.null(edges$weight.mode)) edges$weight.mode else "magnitude"
  global.p <- NA_real_

  if (base::inherits(curves, "noisyr_topset_curves")) {
    rd <- .read_topset_k(
      curves, similarity.threshold = similarity.threshold,
      z.min = z.min, alpha = alpha, selection.rule = selection.rule,
      active.counts = active.counts
    )
    n.ge <- rd$n.ge
    tau.used <- rd$tau.used
    peak.rep <- rd$peak.excess
    status <- rd$status
    global.p <- rd$global_p_value
    thr <- base::ifelse(n.ge > 0, n / n.ge - 1, Inf)
  } else {
    if (base::identical(weight.mode, "signed")) {
      base::stop("weight.mode = 'signed' is supported only with similarity.measure = 'topset'")
    }
    thr.spec <- .parse_sim_threshold(similarity.threshold)
    tau.val <- if (thr.spec$auto) 0.3 else thr.spec$value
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
            n.ge[r] <- base::min(active.counts[r], base::max(1, base::round(n / base::max(1, thr[r] + 1))))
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
      min.confirm <- base::as.integer(base::floor(n.rep / 2) + 1L)
      status <- if (base::sum(n.ge > 0) < min.confirm) "no_crossing" else "ok"
    }
  }

  # Boundary check ONLY when network was explicitly truncated (fixes G6/S3)
  if (base::isTRUE(edges$is.truncated) && base::any(n.ge > 0)) {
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
    if (n.ge[r] <= 0 || base::nrow(edges$top.weights) == 0L || active.counts[r] <= 0) return(Inf)
    idx.w <- base::min(base::as.integer(n.ge[r]), base::as.integer(active.counts[r]), base::nrow(edges$top.weights))
    if (idx.w < 1L) return(Inf)
    edges$top.weights[idx.w, r]
  }, base::numeric(1))

  # Majority confirmation guard (fixes G1 single-replicate median(c(0, 26)) = 13)
  min.confirm <- base::as.integer(base::floor(n.rep / 2) + 1L)
  pos.ge <- n.ge[n.ge > 0]
  if (status != "ok" || base::length(pos.ge) < min.confirm) {
    k <- 0L
    k.ci <- base::c(lower = 0, upper = 0)
    if (status == "ok") status <- "no_crossing"
  } else {
    k <- base::as.integer(base::min(base::round(stats::median(n.ge)), base::nrow(edges$X)))
    if (base::is.na(k) || k < 0L) k <- 0L
    k.ci <- base::c(lower = base::min(pos.ge), upper = base::max(pos.ge))
    if (k == 0L) status <- "no_crossing"
  }

  make_zero_result <- function(st, has.full) {
    empty.tbl <- tibble::tibble(from = base::character(0), to = base::character(0), score = base::numeric(0))
    empty.tbl <- .annotate_selected_edges(empty.tbl, edges, curves, 0L)
    out.z <- base::list(
      status = st, n.edges = 0L, n.ge = n.ge, k.ci = base::c(lower = 0, upper = 0),
      global.p.value = global.p,
      tail.threshold = thr, weight.threshold = weight.thr,
      tau.used = tau.used, peak.reproducibility = peak.rep,
      selected.edges = empty.tbl, selected = if (!base::is.null(edges$idx)) base::integer(0) else NULL
    )
    if (has.full) out.z$full.weight.threshold <- Inf
    out.z
  }

  if (k == 0L) {
    if (status == "no_crossing") {
      pk <- base::suppressWarnings(base::max(peak.rep, na.rm = TRUE))
      if (base::is.finite(pk)) {
        base::message(
          "No reproducible GRN edges crossed calibrated threshold = ", similarity.threshold,
          " (peak excess reproducibility = ", base::round(pk, 3), "); returning K = 0."
        )
      }
    }
    return(make_zero_result(status, !base::is.null(full.adj)))
  }

  # Strict signed filtering helper (fixes G13)
  filter_signed_tbl <- function(tbl, lin.idx = NULL) {
    if (!base::identical(weight.mode, "signed") || base::isTRUE(allow.unresolved.sign)) {
      return(base::list(tbl = tbl, lin = lin.idx))
    }
    has.rep <- tbl$eligible_n > 0L
    ok <- (tbl$sign != 0L) & (!has.rep | (!base::is.na(tbl$sign_agreement) & tbl$sign_agreement >= min.sign.agreement))
    tbl <- tbl[ok, , drop = FALSE]
    if (!base::is.null(lin.idx)) lin.idx <- lin.idx[ok]
    base::list(tbl = tbl, lin = lin.idx)
  }

  if (!base::is.null(full.adj)) {
    if (base::is.matrix(full.adj)) {
      .validate_dimnames_unique(full.adj, label = "full.adj")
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
      if (k.full == 0L) return(make_zero_result("insufficient_evidence", TRUE))
      top.i <- act[base::order(ss$mag[act], decreasing = TRUE)[base::seq_len(k.full)]]
      lin.sel <- idx[top.i]
      nr <- base::nrow(full.adj)
      rn <- base::rownames(full.adj)
      cn <- base::colnames(full.adj)
      ri <- ((lin.sel - 1L) %% nr) + 1L
      cj <- ((lin.sel - 1L) %/% nr) + 1L
      raw.from <- if (!base::is.null(rn)) rn[ri] else base::as.character(ri)
      raw.to <- if (!base::is.null(cn)) cn[cj] else base::as.character(cj)
      ep <- .canonical_edge_endpoints(raw.from, raw.to, edges$symmetric)
      sel.tbl <- tibble::tibble(from = ep$from, to = ep$to, score = raw.w[top.i])
      if (weight.mode == "signed") sel.tbl$sign <- ss$sign[top.i]
      sel.tbl <- .annotate_selected_edges(sel.tbl, edges, curves, k.full)
      flt <- filter_signed_tbl(sel.tbl, lin.sel)
      sel.tbl <- flt$tbl; lin.sel <- flt$lin
      k.final <- base::nrow(sel.tbl)
      if (k.final == 0L) return(make_zero_result("no_crossing", TRUE))
      return(base::list(
        status = status, n.edges = k.final, n.ge = n.ge, k.ci = k.ci,
        global.p.value = global.p, tail.threshold = thr,
        weight.threshold = weight.thr,
        full.weight.threshold = base::min(base::abs(sel.tbl$score)),
        tau.used = tau.used, peak.reproducibility = peak.rep,
        selected.edges = sel.tbl, selected = lin.sel
      ))
    }

    if (base::inherits(full.adj, "sparseMatrix")) {
      .validate_dimnames_unique(full.adj, label = "full.adj")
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
    ep.all <- .canonical_edge_endpoints(from.all, to.all, edges$symmetric)
    kk <- base::paste(ep.all$from, ep.all$to, sep = "\r")
    dd <- .dedup_edges_by_magnitude(kk, tr$weight, weight.mode)
    act <- base::which(dd$mag > 0)
    k.full <- base::min(k, base::length(act))
    if (k.full == 0L) return(make_zero_result("insufficient_evidence", TRUE))
    top.i <- act[base::order(dd$mag[act], decreasing = TRUE)[base::seq_len(k.full)]]
    parts <- base::strsplit(dd$keys[top.i], "\r", fixed = TRUE)
    sel.tbl <- tibble::tibble(
      from = base::vapply(parts, `[[`, base::character(1), 1L),
      to = base::vapply(parts, `[[`, base::character(1), 2L),
      score = dd$weights[top.i]
    )
    if (weight.mode == "signed") sel.tbl$sign <- dd$sign[top.i]
    sel.tbl <- .annotate_selected_edges(sel.tbl, edges, curves, k.full)
    flt <- filter_signed_tbl(sel.tbl, NULL)
    sel.tbl <- flt$tbl
    k.final <- base::nrow(sel.tbl)
    if (k.final == 0L) return(make_zero_result("no_crossing", TRUE))
    return(base::list(
      status = status, n.edges = k.final, n.ge = n.ge, k.ci = k.ci,
      global.p.value = global.p, tail.threshold = thr,
      weight.threshold = weight.thr,
      full.weight.threshold = base::min(base::abs(sel.tbl$score)),
      tau.used = tau.used, peak.reproducibility = peak.rep,
      selected.edges = sel.tbl, selected = NULL
    ))
  }

  # Consensus ranking path (respecting strict signed coherence when weight.mode == "signed")
  cand.ord <- edges$consensus.order
  if (base::identical(weight.mode, "signed") && !base::isTRUE(allow.unresolved.sign)) {
    # Pre-filter to sign-consistent candidate rows so K edges are drawn from coherent signs
    fin.m <- base::is.finite(edges$ranks)
    sm <- edges$signs
    cs <- edges$consensus.sign
    n.obs.s <- base::rowSums(fin.m & (sm != 0L))
    same.s <- base::rowSums(fin.m & (sm == cs) & (cs != 0L))
    agr <- base::ifelse(n.obs.s > 0L, same.s / n.obs.s, 0)
    valid.sgn <- (cs != 0L) & (agr >= min.sign.agreement) & (edges$consensus.score > 0)
    cand.ord <- cand.ord[valid.sgn[cand.ord]]
  }
  k.eff <- base::min(k, base::length(cand.ord))
  if (k.eff == 0L) return(make_zero_result("no_crossing", FALSE))

  sel.rows <- cand.ord[base::seq_len(k.eff)]
  sel.tbl <- tibble::tibble(
    from = edges$edge.table$from[sel.rows],
    to = edges$edge.table$to[sel.rows],
    score = edges$consensus.score[sel.rows]
  )
  if (weight.mode == "signed" && !base::is.null(edges$consensus.sign)) {
    sel.tbl$sign <- edges$consensus.sign[sel.rows]
  }
  sel.tbl <- .annotate_selected_edges(sel.tbl, edges, curves, k.eff, sel.rows = sel.rows)
  sel.lin <- if (!base::is.null(edges$idx)) edges$idx[edges$kept[sel.rows]] else NULL

  base::list(
    status = status, n.edges = k.eff, n.ge = n.ge, k.ci = k.ci,
    global.p.value = global.p, tail.threshold = thr,
    weight.threshold = weight.thr, tau.used = tau.used,
    peak.reproducibility = peak.rep,
    selected.edges = sel.tbl, selected = sel.lin
  )
}

# Max-statistic permutation calibration over the complete selection pipeline (Section 14.1)
.permutation_calibrate_topset <- function(edges, curves, delta, sign.aware, null.adjust,
                                          null.model, n.perm = 200L, seed = NULL) {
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
  obs.stat <- base::suppressWarnings(base::max(
    base::c(curves$cum_z[base::is.finite(curves$cum_z)],
            curves$shell_z[base::is.finite(curves$shell_z)]),
    na.rm = TRUE
  ))
  if (!base::is.finite(obs.stat)) {
    return(base::list(perm_p_value = 1, n_perm = 0L, obs_stat = NA_real_))
  }
  M <- base::nrow(edges$ranks)
  R <- edges$n.rep
  n.perm <- base::max(20L, base::as.integer(n.perm))
  st <- if (null.model %in% c("within_target", "within_regulator")) {
    .build_edge_strata(edges, by = if (null.model == "within_target") "target" else "regulator")
  } else NULL
  st.groups <- if (!base::is.null(st)) base::split(base::seq_len(M), st$stratum_id) else NULL

  ge.cnt <- 0L
  for (b in base::seq_len(n.perm)) {
    perm.ranks <- edges$ranks
    perm.signs <- edges$signs
    for (r in 2L:R) {
      if (base::is.null(st.groups)) {
        p <- base::sample.int(M)
        perm.ranks[, r] <- perm.ranks[p, r]
        perm.signs[, r] <- perm.signs[p, r]
      } else {
        for (idx.g in st.groups) {
          if (base::length(idx.g) > 1L) {
            p <- base::sample(idx.g)
            perm.ranks[idx.g, r] <- perm.ranks[p, r]
            perm.signs[idx.g, r] <- perm.signs[p, r]
          }
        }
      }
    }
    e.b <- edges
    e.b$ranks <- perm.ranks
    e.b$signs <- perm.signs
    c.b <- calculate_edge_topset(
      e.b, delta = delta, null.adjust = null.adjust,
      sign.aware = sign.aware, grid.k = curves$grid.k, null.model = null.model
    )
    stat.b <- base::suppressWarnings(base::max(
      base::c(c.b$cum_z[base::is.finite(c.b$cum_z)],
              c.b$shell_z[base::is.finite(c.b$shell_z)]),
      na.rm = TRUE
    ))
    if (base::is.finite(stat.b) && stat.b >= obs.stat) ge.cnt <- ge.cnt + 1L
  }
  # Phipson & Smyth (2010) finite-sample permutation p-value (never 0)
  perm.p <- (1 + ge.cnt) / (n.perm + 1)
  base::list(perm_p_value = perm.p, n_perm = n.perm, obs_stat = obs.stat)
}

#' Fit an immutable, versioned GRN reproducibility model
#' @description Separates model fitting from edge selection and application
#' (\code{fit_noisyr_adjacency()} -> \code{\link{select_edges}()} ->
#' \code{\link{apply_edge_selection}()}). Produces a self-describing
#' \code{noisyr_adjacency_fit} object recording schema version, universe,
#' valid rank domain, calibration diagnostics, and provenance.
#' @inheritParams noisyr_adjacency
#' @return An object of class \code{noisyr_adjacency_fit}.
#' @seealso \code{\link{select_edges}}, \code{\link{apply_edge_selection}},
#' \code{\link{noisyr_adjacency}}
#' @export
fit_noisyr_adjacency <- function(
  adj.list,
  symmetric = NULL,
  top.m = NULL,
  n.total = NULL,
  window.frac = 0.02,
  n.step.fraction = 0.05,
  similarity.measure = "topset",
  method.chosen = "Boxplot-IQR",
  binsize = 0.1,
  delta = 1,
  null.adjust = TRUE,
  n.cores = 1L,
  weight.mode = c("magnitude", "signed", "positive"),
  null.model = c("exchangeable", "within_target", "within_regulator", "degree_preserving"),
  calibration = c("exact", "permutation"),
  n.perm = 200L,
  seed = NULL
) {
  weight.mode <- base::match.arg(weight.mode)
  null.model <- base::match.arg(null.model)
  calibration <- base::match.arg(calibration)
  if (base::identical(weight.mode, "signed") && similarity.measure != "topset") {
    base::stop("weight.mode = 'signed' is supported only with similarity.measure = 'topset'")
  }
  if (base::inherits(adj.list, "noisyr_grn_replicates")) {
    adj.list <- adj.list$adj.list
  }

  edges <- prepare_adjacency_edges(
    adj.list, symmetric = symmetric, top.m = top.m,
    n.total = n.total, weight.mode = weight.mode
  )
  X <- edges$X
  if (similarity.measure == "topset") {
    curves <- calculate_edge_topset(
      edges, delta = delta, null.adjust = null.adjust,
      sign.aware = (weight.mode == "signed"), null.model = null.model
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
        delta = delta, null.adjust = null.adjust, n.cores = n.cores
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

  perm.cal <- NULL
  if (calibration == "permutation" && similarity.measure == "topset" && !base::isTRUE(curves$all.empty)) {
    perm.cal <- .permutation_calibrate_topset(
      edges, curves, delta = delta, sign.aware = (weight.mode == "signed"),
      null.adjust = null.adjust, null.model = null.model, n.perm = n.perm, seed = seed
    )
    curves$global_p_value <- base::max(curves$global_p_value, perm.cal$perm_p_value)
  }

  c.fac <- 2^base::as.double(delta)
  valid.k.max <- if (base::isTRUE(edges$is.truncated)) {
    base::floor(base::as.double(edges$top.m) / c.fac)
  } else {
    base::as.double(edges$n)
  }

  fit <- base::list(
    schema_version = "1.0",
    edges = edges,
    curves = curves,
    summary = summ,
    universe = edges$universe,
    valid_domain = base::list(
      is_truncated = base::isTRUE(edges$is.truncated),
      top_m = edges$top.m,
      k_max = valid.k.max
    ),
    calibration = base::list(
      method = calibration,
      null_model = null.model,
      global_p_value = if (!base::is.null(curves$global_p_value)) curves$global_p_value else NA_real_,
      permutation = perm.cal
    ),
    parameters = base::list(
      symmetric = edges$symmetric,
      top.m = top.m,
      effective.top.m = if (base::isTRUE(edges$is.truncated)) edges$top.m else NULL,
      n.total = edges$n,
      similarity.measure = similarity.measure,
      method.chosen = method.chosen,
      binsize = binsize,
      delta = delta,
      null.adjust = null.adjust,
      weight.mode = weight.mode,
      null.model = null.model
    ),
    provenance = base::list(
      package_version = base::as.character(utils::packageVersion("noisyr")),
      timestamp = base::format(base::Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    )
  )
  base::class(fit) <- "noisyr_adjacency_fit"
  fit
}

#' Select reproducible GRN edges from a fitted noisyr_adjacency_fit object
#' @description Reads calibrated edge counts and selected interactions from an
#' immutable \code{\link{fit_noisyr_adjacency}} object, validating that the
#' selected cutoff stays inside the fitted rank domain.
#' @param fit a \code{noisyr_adjacency_fit} object
#' @param similarity.threshold excess reproducibility threshold (numeric in \code{[0, 1]} or \code{"auto"})
#' @param full.adj optional full-data adjacency network
#' @param z.min minimum analytical Z-score gate; default 3.0
#' @param alpha global FWER control level; default 0.05
#' @param selection.rule \code{"shell"} (default) or \code{"lcb"}
#' @param min.sign.agreement minimum sign agreement in signed mode; default 0.6
#' @param strict.domain logical; if \code{TRUE}, error if the selected \eqn{K}
#' approaches a truncated \code{top.m} boundary instead of warning
#' @return An object of class \code{noisyr_adjacency_result}.
#' @seealso \code{\link{fit_noisyr_adjacency}}, \code{\link{apply_edge_selection}}
#' @export
select_edges <- function(
  fit,
  similarity.threshold = 0.3,
  full.adj = NULL,
  z.min = 3.0,
  alpha = 0.05,
  selection.rule = c("shell", "lcb"),
  min.sign.agreement = 0.6,
  strict.domain = FALSE
) {
  if (!base::inherits(fit, "noisyr_adjacency_fit")) {
    base::stop("fit must be a noisyr_adjacency_fit object from fit_noisyr_adjacency()")
  }
  out <- adjacency_edges_from_curves(
    fit$curves, fit$edges,
    similarity.threshold = similarity.threshold,
    full.adj = full.adj,
    z.min = z.min, alpha = alpha,
    selection.rule = selection.rule,
    min.sign.agreement = min.sign.agreement
  )
  if (base::isTRUE(strict.domain) && base::isTRUE(fit$valid_domain$is_truncated) &&
      base::any(out$n.ge >= 0.9 * fit$valid_domain$k_max)) {
    base::stop(
      "Selected cutoff approaches truncated fit domain (k_max = ", fit$valid_domain$k_max,
      "); refit with a larger top.m or top.m = NULL."
    )
  }
  res <- base::c(
    out,
    base::list(
      summary = fit$summary,
      curves = fit$curves,
      edges = fit$edges,
      fit = fit,
      call.params = base::c(fit$parameters, base::list(
        similarity.threshold = similarity.threshold,
        z.min = z.min, alpha = alpha, selection.rule = base::match.arg(selection.rule)
      ))
    )
  )
  base::class(res) <- "noisyr_adjacency_result"
  res
}

#' Apply a calibrated GRN selection to a full-data adjacency network
#' @description Re-applies the calibrated edge count \eqn{K} and reproducibility
#' diagnostics from a \code{noisyr_adjacency_result} or \code{noisyr_adjacency_fit}
#' to a full-data adjacency matrix, sparse matrix, or edge list.
#' @param selection a \code{noisyr_adjacency_result} (from \code{\link{select_edges}}
#' or \code{\link{noisyr_adjacency}})
#' @param full.adj full-data adjacency network (dense matrix, sparse \code{Matrix},
#' or edge-list \code{data.frame})
#' @return A \code{noisyr_adjacency_result} with \code{selected.edges} drawn from \code{full.adj}.
#' @seealso \code{\link{fit_noisyr_adjacency}}, \code{\link{select_edges}}
#' @export
apply_edge_selection <- function(selection, full.adj) {
  if (!base::inherits(selection, "noisyr_adjacency_result")) {
    base::stop("selection must be a noisyr_adjacency_result object")
  }
  cp <- selection$call.params
  out <- adjacency_edges_from_curves(
    selection$curves, selection$edges,
    similarity.threshold = if (!base::is.null(cp$similarity.threshold)) cp$similarity.threshold else 0.3,
    full.adj = full.adj,
    z.min = if (!base::is.null(cp$z.min)) cp$z.min else 3.0,
    alpha = if (!base::is.null(cp$alpha)) cp$alpha else 0.05,
    selection.rule = if (!base::is.null(cp$selection.rule)) cp$selection.rule else "shell"
  )
  res <- base::c(
    out,
    base::list(summary = selection$summary, curves = selection$curves,
               edges = selection$edges, call.params = cp)
  )
  base::class(res) <- "noisyr_adjacency_result"
  res
}

#' Noise threshold estimation for weighted GRN adjacency networks
#' @description Extends noisyR to weighted and signed gene regulatory network (GRN)
#' adjacency matrices or edge lists inferred across independent replicates
#' (disjoint cell folds or donor/spatial-block groups from \code{\link{split_cells_for_grn}}).
#' By default (\code{similarity.measure = "topset"}), evaluates exact tie-aware
#' geometric-grid local-shell and cumulative top-set overlap with exact discrete
#' upper-tail hypergeometric p-values (and exact signed multivariate-hypergeometric
#' variance), family-wise error rate control at level \code{alpha}, majority
#' replicate confirmation, and selectable structure-conditioned null models
#' (\code{"exchangeable"}, \code{"within_target"}, \code{"within_regulator"},
#' \code{"degree_preserving"}).
#' @param adj.list list of \code{>= 2} replicate adjacency networks (dense
#' matrices, sparse \code{Matrix} objects, or edge-list \code{data.frame}s),
#' or a \code{noisyr_grn_replicates} object from \code{\link{infer_grn_replicates}}
#' @param symmetric logical or \code{NULL} (auto-detected across all non-empty matrices;
#' \code{FALSE} for edge lists)
#' @param top.m optional integer pre-filter keeping the union of each
#' replicate's top \code{top.m} active edges; widened automatically (4x) if the
#' threshold approaches the boundary
#' @param n.total optional total candidate edge count or \code{\link{grn_universe}} object
#' @param full.adj optional full-data adjacency network to threshold at \eqn{K}
#' @param window.frac sliding-window fraction (legacy methods only); default 0.02
#' @param n.step.fraction step size fraction (legacy methods only); default 0.05
#' @param similarity.measure \code{"topset"} (default), \code{"concordance"}, or any
#' metric in \code{\link{get_methods_correlation_distance}}
#' @param method.chosen thresholding method for legacy sliding-window measures;
#' default \code{"Boxplot-IQR"}
#' @param similarity.threshold minimum excess reproducibility threshold (numeric in
#' \code{[0, 1]}, default 0.3; or \code{"auto"} under \code{"topset"})
#' @param binsize log2 bin width for legacy Boxplot methods; default 0.1
#' @param delta log2 rank-tolerance (\eqn{c = 2^{\delta}}); default 1
#' @param null.adjust logical; subtract exact null expectation; default \code{TRUE}
#' @param n.cores number of cores on unix-alikes; default 1
#' @param warn.overlap logical; warn when replicate top-edge Jaccard overlap
#' exceeds 0.98; default \code{TRUE}
#' @param weight.mode how edge weights are ranked: \code{"magnitude"} (default),
#' \code{"signed"} (rank by \code{|weight|} and require consistent sign agreement),
#' or \code{"positive"}
#' @param z.min minimum analytical Z-score gate alongside exact FWER calibration; default 3.0
#' @param alpha global family-wise error rate level under \code{null.adjust = TRUE}; default 0.05
#' @param null.model statistical null model: \code{"exchangeable"} (default),
#' \code{"within_target"}, \code{"within_regulator"}, or \code{"degree_preserving"}
#' @param calibration global calibration method: \code{"exact"} (default, exact discrete
#' hypergeometric FWER) or \code{"permutation"} (max-statistic permutation p-value)
#' @param n.perm number of permutations when \code{calibration = "permutation"}; default 200
#' @param selection.rule cutoff estimator: \code{"shell"} (default) or \code{"lcb"}
#' @param min.sign.agreement minimum sign agreement fraction in signed mode; default 0.6
#' @param seed optional integer seed for permutation calibration
#' @return A list of class \code{noisyr_adjacency_result}.
#' @seealso \code{\link{fit_noisyr_adjacency}}, \code{\link{select_edges}},
#' \code{\link{prepare_adjacency_edges}}, \code{\link{calculate_edge_topset}},
#' \code{\link{adjacency_edges_from_curves}}, \code{\link{split_cells_for_grn}},
#' \code{\link{infer_grn_replicates}}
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
  null.adjust = TRUE,
  n.cores = 1L,
  warn.overlap = TRUE,
  weight.mode = c("magnitude", "signed", "positive"),
  z.min = 3.0,
  alpha = 0.05,
  null.model = c("exchangeable", "within_target", "within_regulator", "degree_preserving"),
  calibration = c("exact", "permutation"),
  n.perm = 200L,
  selection.rule = c("shell", "lcb"),
  min.sign.agreement = 0.6,
  seed = NULL
) {
  weight.mode <- base::match.arg(weight.mode)
  null.model <- base::match.arg(null.model)
  calibration <- base::match.arg(calibration)
  selection.rule <- base::match.arg(selection.rule)
  if (base::identical(weight.mode, "signed") && similarity.measure != "topset") {
    base::stop("weight.mode = 'signed' is supported only with similarity.measure = 'topset'")
  }
  if (base::inherits(adj.list, "noisyr_grn_replicates")) {
    if (base::is.null(full.adj) && !base::is.null(adj.list$full.adj)) {
      full.adj <- adj.list$full.adj
    }
    adj.list <- adj.list$adj.list
  }

  cur.top.m <- top.m
  c.factor <- 2^base::as.double(delta)
  repeat {
    fit <- fit_noisyr_adjacency(
      adj.list, symmetric = symmetric, top.m = cur.top.m, n.total = n.total,
      window.frac = window.frac, n.step.fraction = n.step.fraction,
      similarity.measure = similarity.measure, method.chosen = method.chosen,
      binsize = binsize, delta = delta, null.adjust = null.adjust,
      n.cores = n.cores, weight.mode = weight.mode, null.model = null.model,
      calibration = calibration, n.perm = n.perm, seed = seed
    )
    out <- base::suppressWarnings(adjacency_edges_from_curves(
      fit$curves, fit$edges,
      similarity.threshold = similarity.threshold,
      full.adj = full.adj, z.min = z.min, alpha = alpha,
      selection.rule = selection.rule, min.sign.agreement = min.sign.agreement
    ))

    edges <- fit$edges
    max.active <- if (!base::is.null(edges$active.counts)) base::max(edges$active.counts) else base::nrow(edges$X)
    safe.bound <- if (similarity.measure == "topset") {
      edges$top.m / (1.5 * c.factor)
    } else {
      edges$top.m / 2
    }
    if (base::is.null(cur.top.m) || !base::isTRUE(edges$is.truncated) ||
        edges$top.m >= edges$n || edges$top.m >= max.active ||
        base::max(out$n.ge) == 0 || base::max(out$n.ge) <= safe.bound) {
      break
    }
    cur.top.m <- base::as.integer(base::min(4 * base::as.double(edges$top.m), edges$n, .Machine$integer.max))
    base::message("  threshold near top.m boundary, retrying with top.m = ", cur.top.m)
  }

  if (warn.overlap && fit$edges$max.top.jaccard > 0.98) {
    base::warning(
      "Replicate top-edge overlap is very high (Jaccard = ",
      base::round(fit$edges$max.top.jaccard, 3),
      "). Ensure replicates are inferred from disjoint cell subsets or whole donors ",
      "(see split_cells_for_grn()), not bootstraps or repeated random seeds on the same cells."
    )
  }

  res <- base::c(
    out,
    base::list(
      summary = fit$summary,
      curves = fit$curves,
      edges = fit$edges,
      fit = fit,
      call.params = base::c(fit$parameters, base::list(
        similarity.threshold = similarity.threshold,
        z.min = z.min, alpha = alpha, selection.rule = selection.rule
      ))
    )
  )
  base::class(res) <- "noisyr_adjacency_result"
  res
}
