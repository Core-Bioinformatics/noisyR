# Align an optional named vector (groups/strata) to matrix/data.frame observation names
.align_named_obs_vector <- function(vec, obs.names, label) {
  if (base::is.null(vec) || base::is.null(obs.names)) return(vec)
  vn <- base::names(vec)
  if (base::is.null(vn)) return(vec)
  if (base::anyNA(vn) || base::any(!base::nzchar(vn)) || base::anyDuplicated(vn)) {
    base::stop("Named ", label, " vector must have unique, non-NA, non-empty names")
  }
  if (!base::all(obs.names %in% vn)) {
    miss <- base::setdiff(obs.names, vn)
    base::stop(
      "Named ", label, " vector is missing ", base::length(miss),
      " observation ID(s), e.g. '", miss[1L], "'"
    )
  }
  base::unname(vec[obs.names])
}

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
  obs.names <- NULL
  if (base::is.matrix(n) || base::is.data.frame(n) || base::inherits(n, "Matrix") || base::inherits(n, "DelayedArray")) {
    n.obs <- if (by == "rows") base::nrow(n) else base::ncol(n)
    obs.names <- if (by == "rows") base::rownames(n) else base::colnames(n)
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
  if (!base::is.null(strata)) {
    strata <- .align_named_obs_vector(strata, obs.names, "strata")
    if (base::length(strata) != n.obs) {
      base::stop("strata length (", base::length(strata), ") must match number of observations (", n.obs, ")")
    }
  }
  if (!base::is.null(groups)) {
    groups <- .align_named_obs_vector(groups, obs.names, "groups")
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

#' Hierarchical donor- and strata-aware fold partitioning for GRN replicates
#' @description Constructs disjoint observation folds from cell-level metadata
#' (a \code{data.frame}, \code{SingleCellExperiment}/\code{SummarizedExperiment},
#' or \code{Seurat} object) while explicitly distinguishing genuine biological
#' cross-donor replication (\code{split.level = "donor"}, default: keeps whole
#' donors strictly intact via Stratified GroupKFold) from explicit technical
#' cell subsampling (\code{split.level = "technical"}: stratifies across
#' donor x strata when fewer donors than folds are available, tagging provenance
#' transparently so technical stability is never mistaken for donor-level
#' generalization).
#' @param meta cell-level metadata \code{data.frame}/\code{DataFrame},
#' \code{SummarizedExperiment}/\code{SingleCellExperiment}, or \code{Seurat} object
#' @param donor.col column name in \code{meta} identifying biological donors/samples
#' @param strata.col optional column name(s) in \code{meta} (e.g. \code{"cell_type"}
#' or \code{c("cell_type", "condition")}) balanced across folds
#' @param n.rep number of disjoint folds (>= 2); default \code{5L}
#' @param split.level replication level: \code{"donor"} (default; requires at least
#' \code{n.rep} unique donors and keeps every donor intact inside one fold) or
#' \code{"technical"} (explicit opt-in cell-level stratified split across shared donors)
#' @param seed optional integer seed for reproducible splitting
#' @return A list of length \code{n.rep} of disjoint integer index vectors with
#' attributes \code{split_level}, \code{donor_col}, \code{strata_col},
#' \code{n_donors}, \code{donors_per_fold}, and \code{fold_summary}.
#' @seealso \code{\link{split_cells_for_grn}}, \code{\link{split_spatial_blocks}},
#' \code{\link{pseudobulk_hierarchy}}
#' @export
#' @examples
#' meta <- data.frame(
#'   donor = rep(paste0("D", 1:6), each = 20),
#'   cell_type = rep(rep(c("T", "Mono"), each = 10), 6)
#' )
#' folds <- split_hierarchical_folds(meta, donor.col = "donor", strata.col = "cell_type",
#'                                   n.rep = 3, seed = 1)
#' attr(folds, "fold_summary")
split_hierarchical_folds <- function(
  meta,
  donor.col,
  strata.col = NULL,
  n.rep = 5L,
  split.level = c("donor", "technical"),
  seed = NULL
) {
  split.level <- base::match.arg(split.level)
  if (base::inherits(meta, "SummarizedExperiment")) {
    meta <- base::as.data.frame(SummarizedExperiment::colData(meta))
  } else if (base::inherits(meta, "Seurat")) {
    meta <- base::as.data.frame(meta[[]])
  } else {
    meta <- base::as.data.frame(meta)
  }
  if (!base::is.character(donor.col) || base::length(donor.col) != 1L || !(donor.col %in% base::colnames(meta))) {
    base::stop("donor.col ('", base::paste(donor.col, collapse = ","), "') not found in meta")
  }
  n.obs <- base::nrow(meta)
  donors <- base::as.character(meta[[donor.col]])
  if (base::anyNA(donors) || base::any(!base::nzchar(donors))) {
    base::stop("Column '", donor.col, "' cannot contain NA or empty donor IDs")
  }
  strata.vec <- NULL
  if (!base::is.null(strata.col)) {
    strata.col <- base::as.character(strata.col)
    missing.c <- base::setdiff(strata.col, base::colnames(meta))
    if (base::length(missing.c) > 0L) {
      base::stop("strata.col column(s) not found in meta: ", base::paste(missing.c, collapse = ", "))
    }
    if (base::length(strata.col) == 1L) {
      strata.vec <- base::as.character(meta[[strata.col]])
    } else {
      parts <- base::lapply(strata.col, function(cn) {
        v <- base::as.character(meta[[cn]])
        v[base::is.na(v)] <- ".__NA__"
        base::paste0(base::nchar(v), "\x1f", v)
      })
      strata.vec <- base::do.call(base::paste, base::c(parts, base::list(sep = "\x1e")))
    }
  }
  n.donors <- base::length(base::unique(donors))
  if (!base::is.numeric(n.rep) || base::length(n.rep) != 1L || !base::is.finite(n.rep) ||
      n.rep < 2 || n.rep != base::floor(n.rep)) {
    base::stop("n.rep must be a strict integer >= 2 (got ", base::paste(n.rep, collapse = ","), ")")
  }
  n.rep <- base::as.integer(n.rep)

  if (split.level == "donor") {
    if (n.donors < n.rep) {
      base::stop(
        "split.level = 'donor' requires at least n.rep (", n.rep, ") unique donors, ",
        "but found ", n.donors, ". Reduce n.rep to <= ", n.donors,
        " or explicitly opt into split.level = 'technical' for within-donor cell subsampling."
      )
    }
    folds <- split_cells_for_grn(n.obs, n.rep = n.rep, groups = donors, strata = strata.vec, seed = seed)
  } else {
    tech.strata <- if (!base::is.null(strata.vec)) {
      s.safe <- base::ifelse(base::is.na(strata.vec), ".__NA__", strata.vec)
      base::paste0(base::nchar(donors), "\x1f", donors, "\x1e", s.safe)
    } else {
      donors
    }
    folds <- split_cells_for_grn(n.obs, n.rep = n.rep, strata = tech.strata, seed = seed)
  }

  donors.per.fold <- base::lapply(folds, function(idx) base::sort(base::unique(donors[idx])))
  donor.fold.counts <- base::table(base::unlist(donors.per.fold, use.names = FALSE))
  n.donors.shared <- base::as.integer(base::sum(donor.fold.counts >= 2L))
  fold.summ <- tibble::tibble(
    fold = base::seq_len(n.rep),
    n_cells = base::lengths(folds),
    n_donors = base::lengths(donors.per.fold),
    donors = base::vapply(donors.per.fold, base::paste, base::character(1), collapse = ",")
  )
  base::attr(folds, "split_level") <- split.level
  base::attr(folds, "donor_col") <- donor.col
  base::attr(folds, "strata_col") <- strata.col
  base::attr(folds, "n_donors") <- n.donors
  base::attr(folds, "n_donors_shared_across_folds") <- n.donors.shared
  base::attr(folds, "donors_per_fold") <- donors.per.fold
  base::attr(folds, "fold_summary") <- fold.summ
  if (split.level == "technical") {
    base::attr(folds, "provenance_note") <- if (n.donors.shared > 0L) {
      base::sprintf(
        "Technical cell-level folds (%d/%d donors observed across >=2 folds); reproducibility reflects technical stability rather than cross-donor biological generalization.",
        n.donors.shared, n.donors
      )
    } else {
      base::sprintf(
        "Technical cell-level split requested (0/%d donors observed in >=2 folds, e.g. single observation per donor); treat as technical subsampling design rather than validated cross-donor biological replication.",
        n.donors
      )
    }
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
#' @param group.scope coordinate-system relationship across \code{groups} when
#' \code{groups} is supplied and \code{buffer > 0}: \code{"shared_coordinates"}
#' (default; groups share one physical coordinate frame such as spatial tiles on
#' a tissue slide, so buffer distances are enforced across folds) or
#' \code{"independent_slides"} (each group has its own local coordinate origin
#' and no cross-slide spatial distance is computed)
#' @param leave.one.slide.out logical; when \code{TRUE}, places each unique
#' tissue slide/section in \code{groups} into its own intact fold (setting
#' \code{n.rep = length(unique(groups))} and \code{group.scope = "independent_slides"}
#' automatically for zero cross-slide spatial leakage); default \code{FALSE}
#' @return A list of length \code{n.rep} containing disjoint integer index vectors,
#' with attributes \code{"excluded"}, \code{"n_excluded"},
#' \code{"excluded_fraction"}, \code{"min_cross_fold_dist"},
#' \code{"group_scope"}, and (when \code{leave.one.slide.out = TRUE})
#' \code{"slide_names"}.
#' @seealso \code{\link{split_cells_for_grn}}, \code{\link{split_hierarchical_folds}},
#' \code{\link{infer_grn_replicates}}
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
  seed = NULL,
  group.scope = c("shared_coordinates", "independent_slides"),
  leave.one.slide.out = FALSE
) {
  group.scope <- base::match.arg(group.scope)
  coords <- base::as.matrix(coords)
  if (!base::is.numeric(coords) || base::ncol(coords) < 2L || base::nrow(coords) < 2L) {
    base::stop("coords must be a numeric matrix with at least 2 rows and 2 columns")
  }
  if (base::any(!base::is.finite(coords))) {
    base::stop("coords cannot contain NA or non-finite coordinates")
  }
  n.obs <- base::nrow(coords)
  buffer <- base::as.numeric(buffer)
  if (!base::is.finite(buffer) || buffer < 0) {
    base::stop("buffer must be finite and >= 0")
  }
  slide.names <- NULL
  if (base::isTRUE(leave.one.slide.out)) {
    if (base::is.null(groups)) {
      base::stop("leave.one.slide.out = TRUE requires a non-NULL groups (slide/section ID) vector")
    }
    groups <- .align_named_obs_vector(groups, base::rownames(coords), "groups")
    if (base::length(groups) != n.obs || base::anyNA(groups)) {
      base::stop("groups must have length nrow(coords) with no NA values")
    }
    grp.chr.s <- base::as.character(groups)
    if (base::any(!base::nzchar(base::trimws(grp.chr.s)))) {
      base::stop("groups cannot contain empty or whitespace-only slide/section IDs")
    }
    slide.names <- base::sort(base::unique(grp.chr.s))
    if (base::length(slide.names) < 2L) {
      base::stop("leave.one.slide.out = TRUE requires at least 2 distinct slides/sections in groups")
    }
    n.rep <- base::length(slide.names)
    folds <- base::unname(base::lapply(slide.names, function(sl) base::which(grp.chr.s == sl)))
    group.scope <- "independent_slides"
  } else {
    if (!base::is.numeric(n.rep) || base::length(n.rep) != 1L || !base::is.finite(n.rep) ||
        n.rep < 2 || n.rep > n.obs || n.rep != base::floor(n.rep)) {
      base::stop("n.rep must be a strict integer between 2 and nrow(coords)")
    }
    n.rep <- base::as.integer(n.rep)
    if (!base::is.null(groups)) {
      groups <- .align_named_obs_vector(groups, base::rownames(coords), "groups")
      if (base::anyNA(groups) || base::any(!base::nzchar(base::trimws(base::as.character(groups))))) {
        base::stop("groups cannot contain NA or blank identifiers")
      }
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
  }

  excluded <- base::integer(0)
  grp.chr <- if (!base::is.null(groups) && group.scope == "independent_slides") {
    base::as.character(groups)
  } else {
    base::rep("ALL", n.obs)
  }
  if (buffer > 0) {
    fold.of <- base::integer(n.obs)
    for (f in base::seq_len(n.rep)) fold.of[folds[[f]]] <- f
    buf2 <- buffer * buffer
    drop.mask <- base::logical(n.obs)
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

  # Spatial boundary separation diagnostic: exact translation-invariant minimum cross-fold Euclidean distance
  min.cross.dist <- Inf
  any.spatial.cmp <- FALSE
  ret.idx <- base::unlist(folds, use.names = FALSE)
  if (base::length(ret.idx) >= 2L) {
    fold.ret <- base::integer(n.obs)
    for (f in base::seq_len(n.rep)) fold.ret[folds[[f]]] <- f
    for (g.lbl in base::unique(grp.chr[ret.idx])) {
      g.idx <- ret.idx[grp.chr[ret.idx] == g.lbl]
      u.f <- base::unique(fold.ret[g.idx])
      if (base::length(u.f) < 2L) next
      any.spatial.cmp <- TRUE
      # Chunked direct coordinate differences avoid catastrophic cancellation at large coordinate offsets (e.g. 1e9)
      sub.c <- coords[g.idx, , drop = FALSE]
      sub.f <- fold.ret[g.idx]
      nd <- base::ncol(sub.c)
      for (fi in base::seq_len(base::length(u.f) - 1L)) {
        A <- sub.c[sub.f == u.f[fi], , drop = FALSE]
        for (fj in (fi + 1L):base::length(u.f)) {
          B <- sub.c[sub.f == u.f[fj], , drop = FALSE]
          blk <- 256L
          for (s in base::seq.int(1L, base::nrow(A), by = blk)) {
            e <- base::min(base::nrow(A), s + blk - 1L)
            As <- A[s:e, , drop = FALSE]
            d2m <- base::matrix(0, base::nrow(As), base::nrow(B))
            for (d in base::seq_len(nd)) {
              diff.d <- base::outer(As[, d], B[, d], "-")
              d2m <- d2m + diff.d * diff.d
            }
            m.d2 <- base::min(d2m)
            if (base::sqrt(m.d2) < min.cross.dist) min.cross.dist <- base::sqrt(m.d2)
          }
        }
      }
    }
  }

  base::attr(folds, "excluded") <- excluded
  base::attr(folds, "n_excluded") <- base::length(excluded)
  base::attr(folds, "excluded_fraction") <- base::length(excluded) / n.obs
  base::attr(folds, "min_cross_fold_dist") <- min.cross.dist
  base::attr(folds, "min_cross_fold_dist_note") <- if (any.spatial.cmp) "computed_shared_frame" else "undefined_disjoint_coordinate_frames"
  base::attr(folds, "group_scope") <- group.scope
  base::attr(folds, "leave_one_slide_out") <- base::isTRUE(leave.one.slide.out)
  if (!base::is.null(slide.names)) base::attr(folds, "slide_names") <- slide.names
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
  if (!base::is.finite(n.use) || n.use < 2 || base::abs(n.use - base::round(n.use)) > 1e-8) {
    base::stop("Candidate universe size n.total must be a finite integer >= 2")
  }
  n.use <- base::round(n.use)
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

# Bijective, collision-free composite edge keys supporting arbitrary endpoint characters (incl. \r, \n, \x1f)
.encode_edge_keys <- function(from, to) {
  if (base::length(from) == 0L) return(base::character(0))
  base::paste0(base::nchar(from, type = "chars"), "\x1f", from, to)
}

.decode_edge_keys <- function(keys) {
  if (base::length(keys) == 0L) {
    return(base::list(from = base::character(0), to = base::character(0)))
  }
  pos <- base::regexpr("\x1f", keys, fixed = TRUE)
  len.f <- base::as.integer(base::substr(keys, 1L, pos - 1L))
  from <- base::substr(keys, pos + 1L, pos + len.f)
  to <- base::substr(keys, pos + len.f + 1L, base::nchar(keys, type = "chars"))
  base::list(from = from, to = to)
}

# Map integer C tail-probability method codes to human-readable character labels
.decode_pval_method_matrix <- function(code.mat) {
  if (base::is.null(code.mat)) return(NULL)
  lbl <- base::c("exact", "exact_complement", "saddlepoint", "chernoff_bound", "mcmc", "normal_fallback")
  out <- base::matrix(NA_character_, base::nrow(code.mat), base::ncol(code.mat))
  ok <- !base::is.na(code.mat) & (code.mat >= 1L) & (code.mat <= base::length(lbl))
  if (base::any(ok)) out[ok] <- lbl[code.mat[ok]]
  out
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

# Canonical matrix axis IDs: distinct R/C prefixes for unnamed rectangular matrices (fixes G12)
.matrix_axis_ids <- function(nr, nc, rn, cn) {
  if (!base::is.null(rn)) {
    r.ids <- rn
  } else if (nr != nc) {
    r.ids <- base::paste0("R", base::seq_len(nr))
  } else {
    r.ids <- base::as.character(base::seq_len(nr))
  }
  if (!base::is.null(cn)) {
    c.ids <- cn
  } else if (nr != nc) {
    c.ids <- base::paste0("C", base::seq_len(nc))
  } else {
    c.ids <- base::as.character(base::seq_len(nc))
  }
  base::list(from = r.ids, to = c.ids)
}

# Align columns to rows when symmetric = TRUE on a named matrix whose columns are permuted
.align_symmetric_matrix_axes <- function(mat, label = "matrix") {
  rn <- base::rownames(mat)
  cn <- base::colnames(mat)
  if (!base::is.null(rn) && !base::is.null(cn)) {
    if (!base::identical(rn, cn)) {
      if (base::length(rn) != base::length(cn) || !base::setequal(rn, cn)) {
        base::stop(label, " symmetric = TRUE requires rownames and colnames to contain identical node IDs")
      }
      mat <- mat[, base::match(rn, cn), drop = FALSE]
    }
  } else if (!base::is.null(rn) || !base::is.null(cn)) {
    base::stop(label, " symmetric = TRUE requires either both rownames and colnames or neither")
  }
  mat
}

# Validate observed edge endpoints against an explicitly supplied grn_universe (fixes G11/G12)
.validate_endpoints_in_universe <- function(from, to, universe.obj) {
  if (base::is.null(universe.obj) || base::length(from) == 0L) return(base::invisible(TRUE))
  if (base::isTRUE(universe.obj$symmetric)) {
    allowed <- base::union(universe.obj$regulators, universe.obj$targets)
    bad.f <- !(from %in% allowed)
    bad.t <- !(to %in% allowed)
    if (base::any(bad.f) || base::any(bad.t)) {
      ex <- if (base::any(bad.f)) from[base::which(bad.f)[1L]] else to[base::which(bad.t)[1L]]
      base::stop("Observed edge endpoint '", ex, "' is outside the supplied grn_universe")
    }
  } else {
    bad.f <- !(from %in% universe.obj$regulators)
    bad.t <- !(to %in% universe.obj$targets)
    if (base::any(bad.f)) {
      base::stop("Observed regulator endpoint '", from[base::which(bad.f)[1L]], "' is outside supplied grn_universe$regulators")
    }
    if (base::any(bad.t)) {
      base::stop("Observed target endpoint '", to[base::which(bad.t)[1L]], "' is outside supplied grn_universe$targets")
    }
  }
  base::invisible(TRUE)
}

# Linear indices of candidate edges in a dense matrix (respects exclude.self; fixes G12)
.dense_edge_index <- function(adj, symmetric, exclude.self = TRUE) {
  nr <- base::nrow(adj)
  nc <- base::ncol(adj)
  if (symmetric) {
    if (nr != nc) base::stop("symmetric = TRUE requires square adjacency matrices")
    return(base::which(base::upper.tri(adj, diag = !base::isTRUE(exclude.self))))
  }
  n.elem <- base::length(adj)
  if (!base::isTRUE(exclude.self)) {
    return(base::seq_len(n.elem))
  }
  rn <- base::rownames(adj)
  cn <- base::colnames(adj)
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
  if (nr == nc) {
    d <- base::as.double(base::seq_len(nr))
    self.lin <- (d - 1) * base::as.double(nr) + d
    keep <- base::rep(TRUE, n.elem)
    keep[self.lin] <- FALSE
    return(base::which(keep))
  }
  base::seq_len(n.elem)
}

# Extract dense weights & signs consistently when symmetric = TRUE is forced on asymmetric/lower-tri matrices
.dense_score_and_sign <- function(adj, idx, symmetric, weight.mode) {
  w.u <- base::as.numeric(adj[idx])
  ss.u <- .score_and_sign(w.u, weight.mode)
  if (!base::isTRUE(symmetric) || base::length(idx) == 0L || .is_symmetric_adj(adj)) {
    return(base::list(raw = w.u, mag = ss.u$mag, sign = ss.u$sign))
  }
  nr <- base::nrow(adj)
  ri <- ((idx - 1L) %% nr) + 1L
  cj <- ((idx - 1L) %/% nr) + 1L
  off <- ri != cj
  if (!base::any(off)) return(base::list(raw = w.u, mag = ss.u$mag, sign = ss.u$sign))
  idx.t <- (ri - 1L) * nr + cj
  w.l <- base::as.numeric(adj[idx.t])
  ss.l <- .score_and_sign(w.l, weight.mode)
  take.l <- off & (ss.l$mag > ss.u$mag)
  raw.out <- w.u
  mag.out <- ss.u$mag
  sgn.out <- ss.u$sign
  if (base::any(take.l)) {
    raw.out[take.l] <- w.l[take.l]
    mag.out[take.l] <- ss.l$mag[take.l]
    sgn.out[take.l] <- ss.l$sign[take.l]
  }
  # Order-invariant equal-magnitude opposite-sign resolution -> unresolved sign 0L
  conflict <- off & (ss.l$mag == ss.u$mag) & (ss.u$mag > 0) &
    (ss.u$sign != 0L) & (ss.l$sign != 0L) & (ss.u$sign != ss.l$sign)
  if (base::any(conflict)) {
    sgn.out[conflict] <- 0L
  }
  base::list(raw = raw.out, mag = mag.out, sign = sgn.out)
}

# Normalise an edge-list data.frame or sparseMatrix to canonical triplet columns
.extract_edge_triplets <- function(obj, symmetric, exclude.self = TRUE) {
  if (base::inherits(obj, "sparseMatrix")) {
    if (!base::requireNamespace("Matrix", quietly = TRUE)) {
      base::stop("Package 'Matrix' is required to process sparse adjacency matrices")
    }
    if (symmetric && base::nrow(obj) != base::ncol(obj)) {
      base::stop("symmetric = TRUE requires square sparse adjacency matrices")
    }
    if (symmetric) obj <- .align_symmetric_matrix_axes(obj, label = "Sparse adjacency matrix")
    obj <- base::suppressWarnings(.canonicalize_sparse_dgC(obj, na.policy = "zero"))
    sm <- Matrix::summary(obj)
    ii <- base::as.integer(sm$i)
    jj <- base::as.integer(sm$j)
    ww <- if ("x" %in% base::names(sm)) base::as.numeric(sm$x) else base::rep(1, base::length(ii))
    rn <- base::rownames(obj)
    cn <- base::colnames(obj)
    if (symmetric) {
      if (base::isTRUE(exclude.self)) {
        keep <- ii != jj
        ii <- ii[keep]; jj <- jj[keep]; ww <- ww[keep]
      }
      swap <- ii > jj
      if (base::any(swap)) {
        tmp <- ii[swap]; ii[swap] <- jj[swap]; jj[swap] <- tmp
      }
    } else if (base::isTRUE(exclude.self)) {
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
      base::is.finite(ww)
    if (base::isTRUE(exclude.self)) keep <- keep & (from != to)
    from <- from[keep]; to <- to[keep]; ww <- ww[keep]
    ep <- .canonical_edge_endpoints(from, to, symmetric)
    return(base::list(from = ep$from, to = ep$to, weight = ww, dims = NULL, rownames = NULL, colnames = NULL))
  }
  base::stop("Unsupported adjacency input class: ", base::paste(base::class(obj), collapse = "/"))
}

# Deduplicate key/weight vectors keeping max ranking magnitude, with order-invariant
# sign conflict resolution when equal-magnitude +w and -w duplicates coexist (fixes G10/G12)
.dedup_edges_by_magnitude <- function(keys, weights, weight.mode) {
  ss <- .score_and_sign(weights, weight.mode)
  if (!base::anyDuplicated(keys)) {
    return(base::list(keys = keys, weights = weights, mag = ss$mag, sign = ss$sign))
  }
  o <- base::order(keys, -ss$mag, method = "radix")
  k.s <- keys[o]
  w.s <- weights[o]
  m.s <- ss$mag[o]
  g.s <- ss$sign[o]
  n.all <- base::length(k.s)
  is.first <- base::c(TRUE, k.s[-1L] != k.s[-n.all])
  first.idx <- base::which(is.first)
  out.k <- k.s[first.idx]
  out.w <- w.s[first.idx]
  out.m <- m.s[first.idx]
  out.g <- g.s[first.idx]

  # Check only groups with an actual tie at max magnitude (> 0) for opposite-sign conflict
  next.start <- base::c(first.idx[-1L] - 1L, n.all)
  multi <- base::which(next.start > first.idx)
  if (base::length(multi) > 0L) {
    i0.v <- first.idx[multi]
    multi <- multi[(m.s[i0.v] > 0) & (m.s[i0.v + 1L] == m.s[i0.v])]
  }
  if (base::length(multi) > 0L) {
    for (gi in multi) {
      i0 <- first.idx[gi]
      i1 <- next.start[gi]
      top.m <- m.s[i0]
      if (top.m <= 0) next
      at.max <- (m.s[i0:i1] == top.m)
      if (base::sum(at.max) >= 2L) {
        sg.max <- g.s[(i0:i1)[at.max]]
        if (base::any(sg.max > 0L) && base::any(sg.max < 0L)) {
          out.g[gi] <- 0L
          out.w[gi] <- if (base::identical(weight.mode, "signed")) 0 else top.m
        }
      }
    }
  }
  base::list(keys = out.k, weights = out.w, mag = out.m, sign = out.g)
}

# Compute deterministic consensus score, sign, and canonical tie-broken order (fixes G8/G9/G13)
.compute_consensus <- function(X, signs, weight.mode, edge.table = NULL) {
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
  ord <- if (!base::is.null(edge.table) && base::nrow(edge.table) == n.kept) {
    base::order(-score, edge.table$from, edge.table$to)
  } else {
    base::order(score, decreasing = TRUE)
  }
  base::list(
    score = score,
    sign = csign,
    order = ord
  )
}

# Apply explicit tie-boundary policy on a deterministically ordered candidate index vector
.apply_tie_policy <- function(ord, score_mag, k, tie.policy = c("exclude", "include", "break")) {
  tie.policy <- base::match.arg(tie.policy)
  n.cand <- base::length(ord)
  if (k <= 0L || n.cand == 0L) {
    return(base::list(idx = base::integer(0), boundary.tied = FALSE))
  }
  k.eff <- base::min(base::as.integer(k), n.cand)
  if (k.eff >= n.cand) {
    return(base::list(idx = ord, boundary.tied = FALSE))
  }
  s.k <- score_mag[ord[k.eff]]
  s.nxt <- score_mag[ord[k.eff + 1L]]
  tol <- 1e-12 * base::max(1, base::abs(s.k))
  is.tied <- base::is.finite(s.k) && base::is.finite(s.nxt) && (base::abs(s.k - s.nxt) <= tol)
  if (!is.tied || tie.policy == "break") {
    return(base::list(idx = ord[base::seq_len(k.eff)], boundary.tied = is.tied))
  }
  s.ord <- score_mag[ord]
  if (tie.policy == "include") {
    keep <- s.ord >= (s.k - tol)
    return(base::list(idx = ord[keep], boundary.tied = TRUE))
  }
  # tie.policy == "exclude": snap cleanly above the split tie block
  keep <- s.ord > (s.k + tol)
  base::list(idx = ord[keep], boundary.tied = TRUE)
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
#' @param exclude.self optional logical override controlling whether \code{from == to}
#' self-edges are excluded; \code{NULL} (default) honours \code{n.total$exclude.self}
#' when a \code{\link{grn_universe}} is supplied (and errors if an explicit override
#' conflicts with \code{n.total$exclude.self}), otherwise defaults to \code{TRUE}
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
  weight.mode = c("magnitude", "signed", "positive"),
  exclude.self = NULL
) {
  weight.mode <- base::match.arg(weight.mode)
  if (!base::is.list(adj.list) || base::length(adj.list) < 2L) {
    base::stop("adj.list must be a list of at least 2 replicate adjacency networks")
  }
  universe.obj <- NULL
  scalar.n.supplied <- FALSE
  if (base::inherits(n.total, "noisyr_grn_universe")) {
    universe.obj <- n.total
    n.total <- universe.obj$n.total
    if (base::is.null(symmetric)) {
      symmetric <- universe.obj$symmetric
    } else if (base::isTRUE(symmetric) != base::isTRUE(universe.obj$symmetric)) {
      base::stop(
        "Conflicting symmetric (", base::isTRUE(symmetric), ") vs grn_universe$symmetric (",
        base::isTRUE(universe.obj$symmetric), "); update grn_universe() so candidate universe matches."
      )
    }
    if (!base::is.null(exclude.self)) {
      if (!base::is.logical(exclude.self) || base::length(exclude.self) != 1L || base::is.na(exclude.self)) {
        base::stop("exclude.self must be a single logical value (TRUE or FALSE)")
      }
      if (base::isTRUE(exclude.self) != base::isTRUE(universe.obj$exclude.self)) {
        base::stop(
          "Conflicting exclude.self (", base::isTRUE(exclude.self), ") vs grn_universe$exclude.self (",
          base::isTRUE(universe.obj$exclude.self), "); update grn_universe() so candidate universe size matches."
        )
      }
    }
  } else if (!base::is.null(n.total)) {
    scalar.n.supplied <- TRUE
  }
  if (!base::is.null(exclude.self) &&
      (!base::is.logical(exclude.self) || base::length(exclude.self) != 1L || base::is.na(exclude.self))) {
    base::stop("exclude.self must be a single logical value (TRUE or FALSE)")
  }
  exclude.self <- if (!base::is.null(exclude.self)) {
    base::isTRUE(exclude.self)
  } else if (!base::is.null(universe.obj)) {
    base::isTRUE(universe.obj$exclude.self)
  } else {
    TRUE
  }
  if (!base::is.null(n.total)) {
    n.total <- base::as.double(n.total)
    if (!base::is.finite(n.total) || n.total < 2 || base::abs(n.total - base::round(n.total)) > 1e-8) {
      base::stop("n.total must be a finite integer >= 2")
    }
    n.total <- base::round(n.total)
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
    if (base::isTRUE(symmetric)) {
      if (dims[1L] != dims[2L]) {
        base::stop("symmetric = TRUE requires square adjacency matrices")
      }
      first <- .align_symmetric_matrix_axes(first, label = "Replicate 1")
      adj.list[[1L]] <- first
    }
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
    if (base::isTRUE(symmetric)) {
      if (dims[1L] != dims[2L]) {
        base::stop("symmetric = TRUE requires square adjacency matrices")
      }
      if (!base::identical(ref.rn, ref.cn)) {
        adj.list <- base::lapply(base::seq_len(n.rep), function(r) {
          .align_symmetric_matrix_axes(adj.list[[r]], label = base::paste0("Replicate ", r))
        })
        first <- adj.list[[1L]]
        ref.rn <- base::rownames(first)
        ref.cn <- base::colnames(first)
      }
    }
  } else {
    dims <- NULL
    ref.rn <- NULL
    ref.cn <- NULL
    if (base::is.null(symmetric)) symmetric <- FALSE
  }
  symmetric <- base::isTRUE(symmetric)

  # Build universe metadata for degree-conditioned null models
  make_matrix_universe <- function(nr, nc, rn, cn, sym, excl.self, n.val) {
    ax <- .matrix_axis_ids(nr, nc, rn, cn)
    r.ids <- ax$from
    c.ids <- ax$to
    if (sym) {
      n.pt <- stats::setNames(base::rep(base::as.double(nr - base::as.integer(excl.self)), nr), r.ids)
      base::list(
        regulators = r.ids, targets = r.ids, symmetric = TRUE, exclude.self = excl.self,
        n.per.target = n.pt, n.per.regulator = n.pt, n.total = n.val
      )
    } else {
      has.self <- excl.self && (!base::is.null(rn) && !base::is.null(cn))
      if (has.self) {
        n.pt <- stats::setNames(base::as.double(nr) - base::as.double(c.ids %in% r.ids), c.ids)
        n.pr <- stats::setNames(base::as.double(nc) - base::as.double(r.ids %in% c.ids), r.ids)
      } else if (excl.self && nr == nc && base::is.null(rn) && base::is.null(cn)) {
        n.pt <- stats::setNames(base::rep(base::as.double(nr - 1L), nc), c.ids)
        n.pr <- stats::setNames(base::rep(base::as.double(nc - 1L), nr), r.ids)
      } else {
        n.pt <- stats::setNames(base::rep(base::as.double(nr), nc), c.ids)
        n.pr <- stats::setNames(base::rep(base::as.double(nc), nr), r.ids)
      }
      base::list(
        regulators = r.ids, targets = c.ids, symmetric = FALSE, exclude.self = excl.self,
        n.per.target = n.pt, n.per.regulator = n.pr, n.total = n.val
      )
    }
  }

  if (is_dense) {
    idx <- .dense_edge_index(first, symmetric, exclude.self = exclude.self)
    n.nat <- base::as.double(base::length(idx))
    n <- if (!base::is.null(n.total)) n.total else n.nat
    if (n < 2) base::stop("Adjacency matrix has fewer than 2 candidate edges")
    if (!base::is.null(n.total) && n.total < n.nat) {
      base::stop("Supplied n.total (", n.total, ") is smaller than dense candidate edge count (", n.nat, ")")
    }

    # First compute active counts across all replicates (consistent forced-symmetric extraction)
    active.counts <- base::numeric(n.rep)
    ss.list <- base::vector("list", n.rep)
    any.act.all <- base::logical(base::length(idx))
    for (r in base::seq_len(n.rep)) {
      ss <- .dense_score_and_sign(adj.list[[r]], idx, symmetric, weight.mode)
      ss.list[[r]] <- ss
      act.r <- ss$mag > 0
      active.counts[r] <- base::sum(act.r)
      if (!base::is.null(universe.obj)) any.act.all <- any.act.all | act.r
    }
    # Validate ALL active endpoints against explicit grn_universe BEFORE top.m truncation (matches sparse!)
    if (!base::is.null(universe.obj) && base::any(any.act.all)) {
      lin.act.all <- idx[any.act.all]
      nr.v <- dims[1L]
      ax.v <- .matrix_axis_ids(dims[1L], dims[2L], ref.rn, ref.cn)
      ep.v <- .canonical_edge_endpoints(
        ax.v$from[((lin.act.all - 1L) %% nr.v) + 1L],
        ax.v$to[((lin.act.all - 1L) %/% nr.v) + 1L],
        symmetric
      )
      .validate_endpoints_in_universe(ep.v$from, ep.v$to, universe.obj)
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
    ax <- .matrix_axis_ids(dims[1L], dims[2L], ref.rn, ref.cn)
    ep <- .canonical_edge_endpoints(ax$from[row.i], ax$to[col.j], symmetric)
    .validate_endpoints_in_universe(ep$from, ep$to, universe.obj)
    edge.table <- tibble::tibble(from = ep$from, to = ep$to)

    cons <- .compute_consensus(X, signs, weight.mode, edge.table)
    univ <- if (!base::is.null(universe.obj)) {
      universe.obj
    } else if (!scalar.n.supplied || base::abs(n - n.nat) < 1e-6) {
      make_matrix_universe(dims[1L], dims[2L], ref.rn, ref.cn, symmetric, exclude.self, n)
    } else {
      NULL
    }

    res <- base::list(
      X = X, ranks = ranks, signs = signs, active.counts = active.counts,
      kept = kept, idx = idx, n = n, n.rep = n.rep,
      top.m = top.m.eff, is.truncated = is.truncated,
      censoring.mode = if (is.truncated) "top_m" else "none",
      top.weights = top.weights, symmetric = symmetric, exclude.self = exclude.self,
      weight.mode = weight.mode,
      dims = dims, rownames = ref.rn, colnames = ref.cn,
      input.type = "dense", edge.table = edge.table,
      universe = univ,
      universe.explicit = !base::is.null(universe.obj) || !base::is.null(univ),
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

  triplets <- base::lapply(adj.list, .extract_edge_triplets, symmetric = symmetric, exclude.self = exclude.self)

  univ <- universe.obj
  n.nat.sparse <- NULL
  if (!base::is.null(dims)) {
    nr <- dims[1L]; nc <- dims[2L]
    if (symmetric) {
      n.nat.sparse <- if (exclude.self) base::as.double(nr) * (nr - 1) / 2 else base::as.double(nr) * (nr + 1) / 2
    } else {
      n.self <- if (!exclude.self) {
        0L
      } else if (!base::is.null(ref.rn) && !base::is.null(ref.cn)) {
        base::length(base::intersect(ref.rn, ref.cn))
      } else if (nr == nc) {
        nr
      } else {
        0L
      }
      n.nat.sparse <- base::as.double(nr) * nc - n.self
    }
  }

  if (base::is.null(n.total)) {
    if (!base::is.null(dims)) {
      n <- n.nat.sparse
      if (base::is.null(univ)) univ <- make_matrix_universe(dims[1L], dims[2L], ref.rn, ref.cn, symmetric, exclude.self, n)
    } else {
      all.from <- base::unique(base::unlist(base::lapply(triplets, `[[`, "from"), use.names = FALSE))
      all.to <- base::unique(base::unlist(base::lapply(triplets, `[[`, "to"), use.names = FALSE))
      if (base::length(all.from) == 0L || base::length(all.to) == 0L) {
        n <- 2
      } else if (symmetric) {
        g <- base::length(base::union(all.from, all.to))
        n <- base::max(2, if (exclude.self) base::as.double(g) * (g - 1) / 2 else base::as.double(g) * (g + 1) / 2)
        if (base::is.null(univ)) univ <- grn_universe(base::union(all.from, all.to), symmetric = TRUE, exclude.self = exclude.self, n.total = n)
      } else {
        n.self <- if (exclude.self) base::length(base::intersect(all.from, all.to)) else 0L
        n <- base::max(2, base::as.double(base::length(all.from)) * base::length(all.to) - n.self)
        if (base::is.null(univ)) univ <- grn_universe(all.from, all.to, symmetric = FALSE, exclude.self = exclude.self, n.total = n)
      }
    }
  } else {
    if (!base::is.null(n.nat.sparse) && n.total < n.nat.sparse) {
      base::stop("Supplied n.total (", n.total, ") is smaller than matrix candidate edge count (", n.nat.sparse, ")")
    }
    n <- n.total
    if (base::is.null(univ) && !base::is.null(dims) && base::abs(n - n.nat.sparse) < 1e-6) {
      univ <- make_matrix_universe(dims[1L], dims[2L], ref.rn, ref.cn, symmetric, exclude.self, n)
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
      .encode_edge_keys(tr$from, tr$to)
    }
    dd <- .dedup_edges_by_magnitude(kk, tr$weight, weight.mode)
    act <- dd$mag > 0
    act.keys <- dd$keys[act]
    # Validate ALL active endpoints against explicit grn_universe BEFORE top.m truncation (matches dense!)
    if (!base::is.null(universe.obj) && base::length(act.keys) > 0L) {
      if (is_sparse) {
        k0.v <- act.keys - 1
        ax.r <- .matrix_axis_ids(dims[1L], dims[2L], ref.rn, ref.cn)
        ep.v <- .canonical_edge_endpoints(
          ax.r$from[base::as.integer((k0.v %% nr.d) + 1)],
          ax.r$to[base::as.integer((k0.v %/% nr.d) + 1)],
          symmetric
        )
        .validate_endpoints_in_universe(ep.v$from, ep.v$to, universe.obj)
      } else {
        dec.v <- .decode_edge_keys(act.keys)
        .validate_endpoints_in_universe(dec.v$from, dec.v$to, universe.obj)
      }
    }
    rep.keys[[r]] <- act.keys
    rep.mag[[r]] <- dd$mag[act]
    rep.sgn[[r]] <- dd$sign[act]
    active.counts[r] <- base::length(act.keys)
    if (active.counts[r] > max.nnz) max.nnz <- base::as.integer(active.counts[r])
  }

  if (!base::is.null(n.total) && n.total < max.nnz) {
    base::stop("Supplied n.total (", n.total, ") is smaller than observed active edge count (", max.nnz, ")")
  }
  if (!base::is.null(n.total) && !is_sparse) {
    n.union.all <- base::length(base::unique(base::unlist(rep.keys, use.names = FALSE)))
    if (n.total < n.union.all) {
      base::stop("Supplied n.total (", n.total, ") is smaller than union of observed active edges (", n.union.all, ")")
    }
  }
  n <- base::max(n, base::as.double(max.nnz), 2)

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
    ax <- .matrix_axis_ids(dims[1L], dims[2L], ref.rn, ref.cn)
    ep <- .canonical_edge_endpoints(ax$from[row.i], ax$to[col.j], symmetric)
    edge.table <- tibble::tibble(from = ep$from, to = ep$to)
  } else {
    dec <- .decode_edge_keys(union.keys)
    ep <- .canonical_edge_endpoints(dec$from, dec$to, symmetric)
    edge.table <- tibble::tibble(from = ep$from, to = ep$to)
  }
  cons <- .compute_consensus(X, signs, weight.mode, edge.table)

  res <- base::list(
    X = X, ranks = ranks, signs = signs, active.counts = active.counts,
    kept = base::seq_len(n.kept), idx = NULL, n = n, n.rep = n.rep,
    top.m = top.m.eff, is.truncated = is.truncated,
    censoring.mode = if (is.truncated) "top_m" else "none",
    top.weights = top.weights, symmetric = symmetric, exclude.self = exclude.self,
    weight.mode = weight.mode, dims = dims, rownames = ref.rn, colnames = ref.cn,
    input.type = if (is_sparse) "sparse" else "edgelist",
    edge.table = edge.table, edge.keys = union.keys,
    universe = univ,
    universe.explicit = !base::is.null(universe.obj) || is_sparse,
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

# Universal truncation-independent geometric K grid strictly respecting truncated domain (fixes G6, G7, G15).
.build_topset_grid <- function(n, max.active, top.m, c.factor, is.truncated = FALSE, grid.ratio = 1.20) {
  if (!base::is.finite(grid.ratio) || grid.ratio <= 1.0) {
    base::stop("grid.ratio must be finite and > 1")
  }
  if (max.active < 2) return(base::numeric(0))
  n.d <- base::as.double(n)
  ma.d <- base::as.double(max.active)
  tm.d <- base::as.double(top.m)

  if (base::isTRUE(is.truncated)) {
    valid.k.max <- base::floor(tm.d / c.factor)
    k.max <- base::min(ma.d, valid.k.max, base::floor(0.95 * n.d))
    if (k.max < 1) return(base::numeric(0))
    if (k.max < 5) {
      return(base::unique(base::as.double(base::seq.int(base::min(2L, base::as.integer(base::floor(k.max))),
                                                        base::as.integer(base::floor(k.max))))))
    }
  } else {
    k.max <- base::min(ma.d, base::floor(0.95 * n.d))
    if (k.max < 2) {
      k.max <- base::min(ma.d, base::floor(0.5 * n.d))
    }
    if (k.max < 2) return(base::numeric(0))
    if (k.max < 5) {
      return(base::unique(base::as.double(base::seq.int(2L, base::as.integer(base::floor(k.max))))))
    }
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

# Build stratum IDs and exact per-stratum universe sizes for within_target / within_regulator nulls.
# Refuses to fabricate per-stratum sizes from a bare scalar n.total (fixes G11).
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
  if (base::is.null(n.per) || !base::all(u.ids %in% base::names(n.per))) {
    base::stop(
      "null.model = 'within_", by, "' requires explicit per-", by, " candidate universe sizes ",
      "(a scalar n.total cannot identify missing ", by, " strata). Supply a grn_universe() object ",
      "to n.total or pass full matrix inputs."
    )
  }
  sn <- base::as.double(n.per[u.ids])
  if (base::any(!base::is.finite(sn)) || base::any(sn < 1)) {
    base::stop("Invalid per-", by, " candidate universe sizes in grn_universe")
  }
  base::list(stratum_id = base::as.integer(sid), stratum_n = sn, labels = u.ids)
}

# Exact fixed-degree-sequence Curveball / 2-edge-swap MCMC top-set null (fixes G2 threshold graphs!)
.compute_curveball_topset <- function(edges, grid.k, c.factor, sign.aware, null.adjust,
                                      n.perm = 399L, seed = 1L) {
  et <- edges$edge.table
  is.sym <- base::isTRUE(edges$symmetric)
  excl.self <- if (!base::is.null(edges$exclude.self)) base::isTRUE(edges$exclude.self) else TRUE
  univ <- edges$universe

  if (is.sym) {
    nodes <- if (!base::is.null(univ) && !base::is.null(univ$regulators)) {
      base::union(univ$regulators, univ$targets)
    } else {
      base::union(et$from, et$to)
    }
    from.id <- base::match(et$from, nodes)
    to.id <- base::match(et$to, nodes)
    n.row <- base::length(nodes)
    n.col <- n.row
    self.col <- if (excl.self) base::seq_len(n.row) else base::rep(NA_integer_, n.row)
  } else {
    regs <- if (!base::is.null(univ) && !base::is.null(univ$regulators)) univ$regulators else base::unique(et$from)
    tgts <- if (!base::is.null(univ) && !base::is.null(univ$targets)) univ$targets else base::unique(et$to)
    from.id <- base::match(et$from, regs)
    to.id <- base::match(et$to, tgts)
    n.row <- base::length(regs)
    n.col <- base::length(tgts)
    self.col <- if (excl.self) base::match(regs, tgts) else base::rep(NA_integer_, n.row)
  }

  ranks <- edges$ranks
  if (!base::is.double(ranks)) base::storage.mode(ranks) <- "double"
  signs <- edges$signs
  if (!base::is.integer(signs)) base::storage.mode(signs) <- "integer"
  B <- base::max(20L, base::as.integer(n.perm))
  seed.use <- if (!base::is.null(seed)) base::as.integer(seed)[1L] else {
    base::sample.int(.Machine$integer.max, 1L)
  }

  .Call(
    .C_noisyr_curveball_null_c,
    ranks, signs,
    base::as.integer(from.id), base::as.integer(to.id),
    base::as.integer(n.row), base::as.integer(n.col),
    is.sym, excl.self, base::as.integer(self.col),
    base::as.double(grid.k), base::as.double(c.factor),
    base::isTRUE(sign.aware), base::isTRUE(null.adjust),
    B, seed.use
  )
}

# Approximate independent-Bernoulli expected-degree background via Sinkhorn-Knopp scaling
# (exploratory expected-degree baseline; reports max_marginal_residual).
.compute_expected_degree_topset <- function(edges, base.out, grid.k, c.factor, sign.aware, null.adjust) {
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
  log_shp  <- base::matrix(NA_real_, G, R)
  cum_p0   <- base::matrix(NA_real_, G, R)
  cum_ex   <- base::matrix(NA_real_, G, R)
  cum_z    <- base::matrix(NA_real_, G, R)
  cum_p    <- base::matrix(NA_real_, G, R)
  log_cup  <- base::matrix(NA_real_, G, R)
  max.marg.resid <- 0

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
        deg <- base::as.double(base::tabulate(u.id[in.mask], nbins = n.v) +
                               base::tabulate(v.id[in.mask], nbins = n.v))
        act.v <- base::which(deg > 0)
        n.va <- base::length(act.v)
        if (n.va < 2L) return(base::rep(0, M))
        deg.a <- base::pmin(deg[act.v], base::as.double(n.va - 1L))
        a.act <- deg.a / base::sqrt(base::max(1, 2 * base::as.double(m.tot)))
        resid <- Inf
        for (it in 1:50) {
          as <- base::sort.int(a.act, method = "radix")
          cs.a <- base::c(0, base::cumsum(as))
          pos <- base::findInterval(1 / base::pmax(a.act, 1e-300), as)
          rs.exact <- a.act * cs.a[pos + 1L] + (n.va - pos) - base::pmin(1, a.act * a.act)
          resid <- base::max(base::abs(rs.exact - deg.a))
          if (resid < 1e-6) break
          ok <- rs.exact > 0
          if (base::any(ok)) a.act[ok] <- a.act[ok] * base::sqrt(deg.a[ok] / rs.exact[ok])
        }
        if (base::is.finite(resid) && resid > max.marg.resid) max.marg.resid <<- resid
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
      a.act <- dr.a / base::sqrt(base::max(1, base::as.double(m.tot)))
      b.act <- dt.a / base::sqrt(base::max(1, base::as.double(m.tot)))
      resid <- Inf
      for (it in 1:50) {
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
        resid <- base::max(base::abs(rs.exact - dr.a), base::abs(ts.exact - dt.a))
        if (resid < 1e-6) break
        ok.t <- ts.exact > 0
        if (base::any(ok.t)) b.act[ok.t] <- b.act[ok.t] * (dt.a[ok.t] / ts.exact[ok.t])
      }
      if (base::is.finite(resid) && resid > max.marg.resid) max.marg.resid <<- resid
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
          return(base::c(NA_real_, NA_real_, NA_real_, NA_real_, NA_real_))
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
          lp.val <- if (s.obs > sum.mu + 1e-12) -Inf else 0
        } else {
          lp.val <- stats::pnorm((s.obs - 0.5 - sum.mu) / sd.s, lower.tail = FALSE, log.p = TRUE)
          if (s.obs <= 30 && sum.mu > 0 && sum.mu < 10) {
            lp.pois <- stats::ppois(s.obs - 1, sum.mu, lower.tail = FALSE, log.p = TRUE)
            if (base::is.finite(lp.pois) && lp.pois > lp.val) lp.val <- lp.pois
          }
        }
        if (base::is.nan(lp.val) || lp.val > 0) lp.val <- 0
        p.val <- base::min(1, base::max(0, base::exp(lp.val)))
        base::c(mean.p0, ex, z.val, p.val, lp.val)
      }

      sh.r <- eval_set(in.sh, base.out$shell_overlap[g, j])
      shell_p0[g, j] <- sh.r[1L]; shell_ex[g, j] <- sh.r[2L]
      shell_z[g, j]  <- sh.r[3L]; shell_p[g, j]  <- sh.r[4L]; log_shp[g, j] <- sh.r[5L]

      cu.r <- eval_set(in.cu, base.out$cum_overlap[g, j])
      cum_p0[g, j] <- cu.r[1L]; cum_ex[g, j] <- cu.r[2L]
      cum_z[g, j]  <- cu.r[3L]; cum_p[g, j]  <- cu.r[4L]; log_cup[g, j] <- cu.r[5L]
    }
  }

  base::list(
    shell_overlap = base.out$shell_overlap,
    shell_excess = shell_ex, shell_p0 = shell_p0, shell_z = shell_z, shell_p = shell_p,
    shell_n = base.out$shell_n,
    cum_overlap = base.out$cum_overlap,
    cum_excess = cum_ex, cum_p0 = cum_p0, cum_z = cum_z, cum_p = cum_p,
    cum_n = base.out$cum_n,
    log_shell_p = log_shp, log_cum_p = log_cup,
    shell_p_method = base::ifelse(base::is.finite(shell_p), "normal_poisson_approx", NA_character_),
    cum_p_method = base::ifelse(base::is.finite(cum_p), "normal_poisson_approx", NA_character_),
    max_marginal_residual = max.marg.resid
  )
}

#' Geometric-grid top-set overlap reproducibility across replicate GRNs
#' @description Evaluates local-shell and cumulative top-set overlap across
#' independent replicate GRNs on a universal geometric cutoff grid \eqn{K_1 < \dots < K_G}
#' with exact tie-aware hypergeometric null expectations, exact signed
#' multivariate-hypergeometric variance, and exact log-space discrete upper-tail
#' p-values (\code{shell_p}, \code{cum_p}, \code{log_shell_p}, \code{log_cum_p}).
#' Supports a hierarchy of null models via \code{null.model}:
#' \itemize{
#'   \item \code{"exchangeable"}: exact global uniform hypergeometric / signed multivariate hypergeometric null;
#'   \item \code{"within_target"} / \code{"within_regulator"}: exact shifted discrete convolution over per-stratum hypergeometric distributions (deterministic strata stripped);
#'   \item \code{"degree_preserving"}: exact fixed-degree-sequence ensemble via native C99 Curveball (directed) or Fosdick et al. 2-edge-swap MCMC (undirected) with Phipson-Smyth empirical p-values;
#'   \item \code{"expected_degree"}: fast approximate independent-Bernoulli Sinkhorn-Knopp expected-degree background (exploratory; reports \code{max_marginal_residual}).
#' }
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
#' \code{"within_target"}, \code{"within_regulator"}, \code{"degree_preserving"},
#' or \code{"expected_degree"}
#' @param n.perm number of fixed-degree Monte Carlo draws when
#' \code{null.model = "degree_preserving"}; default \code{399L}
#' @param seed optional integer seed for deterministic Curveball / 2-edge-swap
#' draws under \code{null.model = "degree_preserving"}; default \code{1L}
#' @return An object of class \code{noisyr_topset_curves}.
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
  null.model = c("exchangeable", "within_target", "within_regulator", "degree_preserving", "expected_degree"),
  n.perm = 399L,
  seed = 1L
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
    if (is.trunc) {
      valid.k.max <- base::floor(base::as.double(edges$top.m) / c.factor)
      if (base::any(grid.k > valid.k.max)) {
        base::warning(
          "User-supplied grid.k exceeds truncated valid rank domain (k_max = ", valid.k.max,
          "); capping grid.k to valid domain"
        )
        grid.k <- grid.k[grid.k <= valid.k.max]
      }
    }
  }

  if (base::length(grid.k) == 0L || base::nrow(edges$X) == 0L || max.active < 2) {
    empty.m <- base::matrix(NA_real_, 0L, n.rep)
    res <- base::list(
      grid.k = base::numeric(0), c.factor = c.factor, delta = delta,
      sign.aware = base::isTRUE(sign.aware), null.adjust = null.adj,
      null.model = null.model, n = n, n.rep = n.rep, all.empty = TRUE,
      global_p_value = 1, log_global_p_value = 0, n_tests = 0L,
      shell_overlap = empty.m, shell_excess = empty.m, shell_p0 = empty.m,
      shell_z = empty.m, shell_p = empty.m, shell_n = empty.m,
      cum_overlap = empty.m, cum_excess = empty.m, cum_p0 = empty.m,
      cum_z = empty.m, cum_p = empty.m, cum_n = empty.m,
      log_shell_p = empty.m, log_cum_p = empty.m,
      shell_p_method = base::matrix(NA_character_, 0L, n.rep),
      cum_p_method = base::matrix(NA_character_, 0L, n.rep),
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
  } else if (null.model == "degree_preserving") {
    out <- .compute_curveball_topset(
      edges, grid.k, c.factor, base::isTRUE(sign.aware), null.adj,
      n.perm = n.perm, seed = seed
    )
  } else {
    out <- .compute_expected_degree_topset(
      edges, exch.out, grid.k, c.factor, base::isTRUE(sign.aware), null.adj
    )
  }

  if (base::is.integer(out$shell_p_method)) {
    out$shell_p_method <- .decode_pval_method_matrix(out$shell_p_method)
  }
  if (base::is.integer(out$cum_p_method)) {
    out$cum_p_method <- .decode_pval_method_matrix(out$cum_p_method)
  }
  if (!base::is.null(out$n_accepted_by_move) && base::length(out$n_accepted_by_move) == 6L) {
    base::names(out$n_accepted_by_move) <- if (base::isTRUE(edges$symmetric)) {
      c("fosdick_2swap", "xclass_2swap", "nishimura_3loop", "vert_hcore", "alt_6cycle", "reserved")
    } else {
      c("curveball", "dir_3cycle", "xclass_4cycle", "row_hcore", "col_hcore", "dir_3rot")
    }
  }

  all.p <- base::c(out$shell_p[base::is.finite(out$shell_p)], out$cum_p[base::is.finite(out$cum_p)])
  n.tests <- base::length(all.p)
  global.p <- if (n.tests > 0L) base::min(1, base::as.double(n.tests) * base::min(all.p)) else 1
  all.lp <- base::c(
    if (!base::is.null(out$log_shell_p)) out$log_shell_p[!base::is.na(out$log_shell_p)] else base::numeric(0),
    if (!base::is.null(out$log_cum_p)) out$log_cum_p[!base::is.na(out$log_cum_p)] else base::numeric(0)
  )
  log.global.p <- if (base::length(all.lp) > 0L) {
    base::min(0, base::min(all.lp) + base::log(base::as.double(base::length(all.lp))))
  } else if (n.tests > 0L) {
    base::log(global.p)
  } else {
    0
  }
  mc.n.perm.eff <- if (null.model == "degree_preserving") {
    if (!base::is.null(out$null_cum_hits)) base::as.integer(base::nrow(out$null_cum_hits)) else base::max(20L, base::as.integer(n.perm))
  } else {
    NA_integer_
  }

  rev.idx <- base::rev(base::seq_along(grid.k))
  tail.lvls <- base::matrix(base::rep(n / grid.k[rev.idx] - 1, n.rep), ncol = n.rep)
  res <- base::c(
    base::list(
      grid.k = grid.k, c.factor = c.factor, delta = delta,
      sign.aware = base::isTRUE(sign.aware), null.adjust = null.adj,
      null.model = null.model, n = n, n.rep = n.rep, all.empty = FALSE,
      global_p_value = global.p, log_global_p_value = log.global.p, n_tests = n.tests,
      mc_n_perm = mc.n.perm.eff,
      mc_min_p = if (!base::is.na(mc.n.perm.eff)) 1 / (base::as.double(mc.n.perm.eff) + 1) else NA_real_,
      joint_coherence = if (null.model == "degree_preserving") "exact_across_replicates_and_grid" else NA_character_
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

# Sample k distinct IDs uniformly without replacement from {1..n_univ} in O(k) RAM/time
# Uses exact 53-bit integer composition + rejection sampling above 2e7 (zero 32-bit runif quantization!)
.sample_distinct_ids <- function(n.univ, k.draw) {
  k.draw <- base::as.integer(k.draw)
  if (base::is.na(k.draw) || k.draw <= 0L) return(base::numeric(0))
  n.u <- base::as.double(n.univ)
  if (!base::is.finite(n.u) || n.u < 1 || n.u > 9007199254740992) {
    base::stop("n.univ must be a finite integer in [1, 2^53]")
  }
  n.u <- base::round(n.u)
  if (k.draw > n.u) k.draw <- base::as.integer(n.u)
  if (n.u <= 2e7) {
    return(base::as.double(base::sample.int(base::as.integer(n.u), k.draw, replace = FALSE)))
  }
  TWO26 <- 67108864
  TWO27 <- 134217728
  TWO53 <- 9007199254740992
  limit <- base::floor(TWO53 / n.u) * n.u
  out <- base::numeric(0)
  while (base::length(out) < k.draw) {
    need <- k.draw - base::length(out)
    batch <- base::as.integer(base::min(2000000L, base::ceiling(need * 1.25) + 32L))
    hi <- base::floor(stats::runif(batch) * TWO27)
    lo <- base::floor(stats::runif(batch) * TWO26)
    u53 <- hi * TWO26 + lo
    u53 <- u53[u53 < limit]
    if (base::length(u53) > 0L) {
      draw <- (u53 %% n.u) + 1
      out <- base::unique(base::c(out, draw))
    }
  }
  out[base::seq_len(k.draw)]
}

# Compute joint replicate-confirmed min-logP statistic T = min_{g, s} order_stat_m(log_p_{g, s, 1..R})
# and global min-logP statistic across all populated (g, s, j) cells.
.topset_minp_stats <- function(log.sh, log.cu, min.confirm) {
  row_order_m <- function(mat) {
    if (base::is.null(mat) || base::nrow(mat) == 0L) return(base::numeric(0))
    G <- base::nrow(mat)
    out <- base::rep(Inf, G)
    for (g in base::seq_len(G)) {
      v <- mat[g, ]
      v <- v[!base::is.na(v)]
      if (base::length(v) >= min.confirm) {
        out[g] <- base::sort(v, partial = min.confirm)[min.confirm]
      }
    }
    out
  }
  q.sh <- row_order_m(log.sh)
  q.cu <- row_order_m(log.cu)
  q.all <- base::c(q.sh, q.cu)
  q.all <- q.all[!base::is.na(q.all) & q.all < Inf]
  t.joint <- if (base::length(q.all) > 0L) base::min(q.all) else 0
  all.v <- base::c(log.sh[!base::is.na(log.sh)], log.cu[!base::is.na(log.cu)])
  t.min <- if (base::length(all.v) > 0L) base::min(all.v) else 0
  base::list(t_joint = t.joint, t_min = t.min)
}

# Exact pooled Westfall-Young max-Z FWER calibration for Curveball fixed-degree draws:
# Avoids both Bonferroni 1/(B+1) saturation and uncoupled cross-replicate order-stat inflation,
# while guaranteeing exact p = 1.0 (Z == 0) on uniquely determined threshold graphs (fixes G2!).
.curveball_joint_calibrate <- function(curves) {
  n.rep <- curves$n.rep
  G <- base::length(curves$grid.k)
  B <- base::nrow(curves$null_shell_hits)
  if (base::is.null(B) || B < 1L || G < 1L) return(NULL)
  R.other <- base::as.double(n.rep - 1L)

  obs.sh <- curves$shell_overlap * curves$shell_n * R.other
  obs.cu <- curves$cum_overlap * curves$cum_n * R.other

  # Symmetrically studentize pooled [obs, draw_1..draw_B] per (g, j)
  pool_z <- function(obs.mat, null.mat) {
    z.arr <- base::array(-Inf, dim = base::c(B + 1L, G, n.rep))
    for (j in base::seq_len(n.rep)) {
      for (g in base::seq_len(G)) {
        o.gj <- obs.mat[g, j]
        if (!base::is.finite(o.gj)) next
        col.idx <- (j - 1L) * G + g
        v <- base::c(o.gj, null.mat[, col.idx])
        mu <- base::mean(v)
        sdv <- stats::sd(v)
        z.arr[, g, j] <- if (base::is.finite(sdv) && sdv > 1e-12) (v - mu) / sdv else 0
      }
    }
    z.arr
  }

  z.sh <- pool_z(obs.sh, curves$null_shell_hits)
  z.cu <- pool_z(obs.cu, curves$null_cum_hits)

  max.z.all <- base::numeric(B + 1L)
  for (b in base::seq_len(B + 1L)) {
    v.b <- base::c(z.sh[b, , ], z.cu[b, , ])
    v.b <- v.b[base::is.finite(v.b)]
    max.z.all[b] <- if (base::length(v.b) > 0L) base::max(v.b) else 0
  }
  max.z.obs <- max.z.all[1L]
  max.z.null <- max.z.all[-1L]

  maxz.p <- (1 + base::sum(max.z.null >= max.z.obs - 1e-12)) / (B + 1)
  base::list(
    calibration_type = "curveball_maxz",
    joint_p_value = maxz.p,
    perm_p_value = maxz.p,
    max_z_obs = max.z.obs,
    max_z_null = max.z.null,
    obs_sh_z = base::matrix(z.sh[1L, , ], nrow = G, ncol = n.rep),
    obs_cu_z = base::matrix(z.cu[1L, , ], nrow = G, ncol = n.rep),
    n_perm = B
  )
}

# Full-universe null calibration for calibration = "joint" or "permutation".
# Samples from the FULL universe edges$n (or per-stratum N_s) even when is.truncated == TRUE
# (fixes G1/G15 truncation-universe bug and delivers Wave 5C joint power boost at exact FWER!).
.calibrate_topset_null <- function(edges, curves, delta, sign.aware, null.adjust,
                                   null.model, n.perm = 199L, seed = NULL) {
  if (null.model == "expected_degree") {
    base::stop(
      "null.model = 'expected_degree' is an approximate independent-Bernoulli exploratory baseline ",
      "and does not support joint/permutation calibration; use calibration = 'exact' or switch to ",
      "null.model = 'degree_preserving' for calibrated fixed-degree inference."
    )
  }
  if (null.model == "degree_preserving") {
    return(.curveball_joint_calibrate(curves))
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

  R <- edges$n.rep
  G <- base::length(curves$grid.k)
  min.confirm <- base::as.integer(base::floor(R / 2) + 1L)
  c.fac <- 2^base::as.double(delta)
  n.univ <- base::as.double(edges$n)
  t.max <- base::min(n.univ, base::floor(c.fac * curves$grid.k[G]))

  obs.lsh <- if (!base::is.null(curves$log_shell_p)) curves$log_shell_p else base::log(base::pmax(curves$shell_p, 0))
  obs.lcu <- if (!base::is.null(curves$log_cum_p)) curves$log_cum_p else base::log(base::pmax(curves$cum_p, 0))
  obs.st <- .topset_minp_stats(obs.lsh, obs.lcu, min.confirm)

  B <- base::max(20L, base::as.integer(n.perm))
  t.joint.null <- base::numeric(B)
  t.min.null <- base::numeric(B)

  is.strat <- null.model %in% c("within_target", "within_regulator")
  if (is.strat) {
    st <- .build_edge_strata(edges, by = if (null.model == "within_target") "target" else "regulator")
    S.num <- base::length(st$stratum_n)
    sn <- st$stratum_n
    # Extract active edges up to t.max grouped by replicate and stratum
    rep.data <- base::vector("list", R)
    for (r in base::seq_len(R)) {
      keep.r <- base::is.finite(edges$ranks[, r]) & (edges$ranks[, r] <= t.max)
      idx.r <- base::which(keep.r)
      rep.data[[r]] <- base::list(
        sid = st$stratum_id[idx.r],
        rk = edges$ranks[idx.r, r],
        sg = edges$signs[idx.r, r]
      )
    }
    # Assign replicate 1 deterministic local slots 1..count_s within each stratum
    r1 <- rep.data[[1L]]
    r1.keys <- base::numeric(base::length(r1$sid))
    if (base::length(r1$sid) > 0L) {
      ord1 <- base::order(r1$sid)
      s1.ord <- r1$sid[ord1]
      rl <- base::rle(s1.ord)
      slot1 <- base::unlist(base::lapply(rl$lengths, base::seq_len), use.names = FALSE)
      r1.keys[ord1] <- base::as.double(s1.ord) + base::as.double(slot1) * base::as.double(S.num + 1L)
    }
    # Pre-split replicates 2..R by stratum for fast O(active) drawing
    rep.by.s <- base::vector("list", R)
    for (r in 2L:R) {
      rr <- rep.data[[r]]
      if (base::length(rr$sid) > 0L) {
        rep.by.s[[r]] <- base::split(base::seq_along(rr$sid), rr$sid)
      } else {
        rep.by.s[[r]] <- base::list()
      }
    }

    for (b in base::seq_len(B)) {
      keys.list <- base::vector("list", R)
      keys.list[[1L]] <- r1.keys
      for (r in 2L:R) {
        rr <- rep.data[[r]]
        kr <- base::numeric(base::length(rr$sid))
        by.s <- rep.by.s[[r]]
        if (base::length(by.s) > 0L) {
          s.names <- base::as.integer(base::names(by.s))
          for (ii in base::seq_along(by.s)) {
            s.val <- s.names[ii]
            pos.s <- by.s[[ii]]
            slots <- .sample_distinct_ids(sn[s.val], base::length(pos.s))
            kr[pos.s] <- base::as.double(s.val) + slots * base::as.double(S.num + 1L)
          }
        }
        keys.list[[r]] <- kr
      }
      u.keys <- base::unique(base::unlist(keys.list, use.names = FALSE))
      Mb <- base::length(u.keys)
      if (Mb == 0L) {
        t.joint.null[b] <- 0; t.min.null[b] <- 0; next
      }
      rk.b <- base::matrix(Inf, Mb, R)
      sg.b <- base::matrix(0L, Mb, R)
      sid.b <- base::as.integer(((u.keys - 1) %% base::as.double(S.num + 1L)) + 1)
      for (r in base::seq_len(R)) {
        kr <- keys.list[[r]]
        if (base::length(kr) > 0L) {
          m.r <- base::match(kr, u.keys)
          rk.b[m.r, r] <- rep.data[[r]]$rk
          sg.b[m.r, r] <- rep.data[[r]]$sg
        }
      }
      out.b <- .Call(
        .C_noisyr_topset_stratified_c,
        rk.b, sg.b, curves$grid.k, base::as.double(c.fac),
        sid.b, sn, base::isTRUE(sign.aware), base::isTRUE(null.adjust)
      )
      st.b <- .topset_minp_stats(out.b$log_shell_p, out.b$log_cum_p, min.confirm)
      t.joint.null[b] <- st.b$t_joint
      t.min.null[b] <- st.b$t_min
    }
  } else {
    # Exchangeable full-universe O(R * a_r) sampling (exact even when is.truncated == TRUE!)
    rep.rk <- base::vector("list", R)
    rep.sg <- base::vector("list", R)
    a.cnt <- base::integer(R)
    for (r in base::seq_len(R)) {
      keep.r <- base::is.finite(edges$ranks[, r]) & (edges$ranks[, r] <= t.max)
      rep.rk[[r]] <- edges$ranks[keep.r, r]
      rep.sg[[r]] <- edges$signs[keep.r, r]
      a.cnt[r] <- base::length(rep.rk[[r]])
    }
    r1.ids <- base::as.double(base::seq_len(a.cnt[1L]))

    for (b in base::seq_len(B)) {
      ids.list <- base::vector("list", R)
      ids.list[[1L]] <- r1.ids
      for (r in 2L:R) {
        ids.list[[r]] <- .sample_distinct_ids(n.univ, a.cnt[r])
      }
      u.ids <- base::unique(base::unlist(ids.list, use.names = FALSE))
      Mb <- base::length(u.ids)
      if (Mb == 0L) {
        t.joint.null[b] <- 0; t.min.null[b] <- 0; next
      }
      rk.b <- base::matrix(Inf, Mb, R)
      sg.b <- base::matrix(0L, Mb, R)
      for (r in base::seq_len(R)) {
        if (a.cnt[r] > 0L) {
          m.r <- base::match(ids.list[[r]], u.ids)
          rk.b[m.r, r] <- rep.rk[[r]]
          sg.b[m.r, r] <- rep.sg[[r]]
        }
      }
      out.b <- .Call(
        .C_noisyr_topset_overlap_c,
        rk.b, sg.b, curves$grid.k, base::as.double(c.fac), n.univ,
        base::isTRUE(sign.aware), base::isTRUE(null.adjust)
      )
      st.b <- .topset_minp_stats(out.b$log_shell_p, out.b$log_cum_p, min.confirm)
      t.joint.null[b] <- st.b$t_joint
      t.min.null[b] <- st.b$t_min
    }
  }

  joint.p <- (1 + base::sum(t.joint.null <= obs.st$t_joint + 1e-12)) / (B + 1)
  perm.p <- (1 + base::sum(t.min.null <= obs.st$t_min + 1e-12)) / (B + 1)
  base::list(
    joint_p_value = joint.p,
    perm_p_value = perm.p,
    t_joint_obs = obs.st$t_joint,
    t_joint_null = t.joint.null,
    t_min_obs = obs.st$t_min,
    t_min_null = t.min.null,
    n_perm = B,
    min_confirm = min.confirm
  )
}

# Read per-replicate K* from a noisyr_topset_curves object with exact discrete FWER /
# joint minP calibration, J(0) = 0 Shell-CUSUM baseline, and attainable cum_n cutoffs
# (fixes G1, G4, G5, G6-G9).
.read_topset_k <- function(
  curves,
  similarity.threshold = 0.3,
  z.min = 0,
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
      log_global_p_value = 0,
      status = "insufficient_evidence"
    ))
  }
  if (!base::is.numeric(alpha) || base::length(alpha) != 1L || !base::is.finite(alpha) || alpha <= 0 || alpha > 1) {
    base::stop("alpha must be a finite number in (0, 1]")
  }
  if (!base::is.numeric(z.min) || base::length(z.min) != 1L || !base::is.finite(z.min) || z.min < 0) {
    base::stop("z.min must be a single finite number >= 0")
  }
  grid.k <- curves$grid.k
  use.null.gate <- base::isTRUE(curves$null.adjust)
  has.exact.p <- !base::is.null(curves$shell_p) && !base::is.null(curves$cum_p)
  has.log.p <- !base::is.null(curves$log_shell_p) && !base::is.null(curves$log_cum_p)

  n.tests <- if (!base::is.null(curves$n_tests) && curves$n_tests > 0L) {
    base::as.double(curves$n_tests)
  } else {
    base::max(1, base::as.double(base::sum(base::is.finite(curves$shell_excess)) +
                                   base::sum(base::is.finite(curves$cum_excess))))
  }
  log.p.bonf <- base::log(alpha / n.tests)
  log.p.z <- if (z.min > 0) stats::pnorm(z.min, lower.tail = FALSE, log.p = TRUE) else 0

  # Determine calibrated global p-value and per-cell threshold
  cal.mode <- if (!base::is.null(curves$calibration_method)) curves$calibration_method else "exact"
  cal.obj <- curves$calibration_null
  use.cb.maxz <- !base::is.null(cal.obj) && base::identical(cal.obj$calibration_type, "curveball_maxz")
  cb.z.crit <- Inf
  if (use.cb.maxz) {
    # Pooled Westfall-Young max-Z FWER gate for Curveball fixed-degree draws
    B.cal <- cal.obj$n_perm
    k.a <- base::as.integer(base::floor(alpha * (B.cal + 1)))
    global.p <- cal.obj$joint_p_value
    log.global.p <- if (base::is.finite(global.p)) base::log(global.p) else NA_real_
    z.cal <- if (k.a >= 1L) base::sort(cal.obj$max_z_null, decreasing = TRUE)[k.a] else Inf
    cb.z.crit <- base::max(z.cal, z.min)
    log.p.crit <- stats::pnorm(cb.z.crit, lower.tail = FALSE, log.p = TRUE)
    z.eff <- if (base::is.finite(cb.z.crit) && cb.z.crit > 0) cb.z.crit else 0
  } else if (!base::is.null(cal.obj) && cal.mode %in% c("joint", "permutation")) {
    B.cal <- cal.obj$n_perm
    k.a <- base::as.integer(base::floor(alpha * (B.cal + 1)))
    if (cal.mode == "joint") {
      global.p <- cal.obj$joint_p_value
      log.p.cal <- if (k.a >= 1L) base::sort(cal.obj$t_joint_null)[k.a] else -Inf
    } else {
      global.p <- cal.obj$perm_p_value
      log.p.cal <- if (k.a >= 1L) base::sort(cal.obj$t_min_null)[k.a] else -Inf
    }
    log.global.p <- if (base::is.finite(global.p)) base::log(global.p) else NA_real_
    log.p.crit <- base::min(log.p.cal, log.p.z)
    z.eff <- stats::qnorm(log.p.crit, lower.tail = FALSE, log.p = TRUE)
    if (!base::is.finite(z.eff) || z.eff < 0) z.eff <- 0
  } else {
    global.p <- if (!base::is.null(curves$global_p_value)) curves$global_p_value else NA_real_
    log.global.p <- if (!base::is.null(curves$log_global_p_value)) {
      curves$log_global_p_value
    } else if (base::is.finite(global.p)) {
      base::log(global.p)
    } else {
      NA_real_
    }
    log.p.crit <- base::min(log.p.bonf, log.p.z)
    z.eff <- stats::qnorm(log.p.crit, lower.tail = FALSE, log.p = TRUE)
    if (!base::is.finite(z.eff) || z.eff < 0) z.eff <- 0
  }

  n.ge <- base::numeric(n.rep)
  tau.used <- base::numeric(n.rep)
  peak.excess <- base::numeric(n.rep)

  # Global FWER gate: abstain cleanly when network-level null is not rejected,
  # OR when a fixed-degree Curveball MCMC chain failed to mix reliably (fixes P0.4 safety).
  is.cb.null <- base::identical(curves$null.model, "degree_preserving") || use.cb.maxz
  if (use.null.gate && is.cb.null && base::is.finite(global.p) && global.p <= alpha) {
    cb.frozen <- base::isTRUE(curves$chain_frozen)
    cb.ess <- if (!base::is.null(curves$min_ess)) curves$min_ess else NA_real_
    cb.nperm <- if (!base::is.null(cal.obj) && !base::is.null(cal.obj$n_perm)) {
      cal.obj$n_perm
    } else if (!base::is.null(curves$mc_n_perm) && base::is.finite(curves$mc_n_perm)) {
      curves$mc_n_perm
    } else {
      20L
    }
    cb.ess.min <- base::min(10, 0.25 * cb.nperm)
    if (cb.frozen || (!base::is.na(cb.ess) && cb.ess < cb.ess.min)) {
      base::warning(
        "Fixed-degree Curveball null chain did not mix reliably (chain_frozen = ", cb.frozen,
        ", min_ess = ", if (base::is.na(cb.ess)) "NA" else base::round(cb.ess, 2),
        " < ", cb.ess.min, "); abstaining from edge selection. ",
        "Consider larger n.perm, a focused top.m domain, or null.model = 'within_target'."
      )
      for (j in base::seq_len(n.rep)) {
        all.fin <- base::c(curves$shell_excess[, j], curves$cum_excess[, j])
        all.fin <- all.fin[base::is.finite(all.fin)]
        peak.excess[j] <- if (base::length(all.fin) > 0L) base::max(all.fin) else 0
        tau.used[j] <- if (thr.spec$auto) NA_real_ else thr.spec$value
      }
      return(base::list(
        n.ge = n.ge, tau.used = tau.used, peak.excess = peak.excess,
        global_p_value = NA_real_, log_global_p_value = NA_real_, status = "unreliable_null_mixing"
      ))
    }
  }
  if (use.null.gate && has.exact.p && base::is.finite(global.p) && global.p > alpha) {
    for (j in base::seq_len(n.rep)) {
      all.fin <- base::c(curves$shell_excess[, j], curves$cum_excess[, j])
      all.fin <- all.fin[base::is.finite(all.fin)]
      peak.excess[j] <- if (base::length(all.fin) > 0L) base::max(all.fin) else 0
      tau.used[j] <- if (thr.spec$auto) NA_real_ else thr.spec$value
    }
    return(base::list(
      n.ge = n.ge, tau.used = tau.used, peak.excess = peak.excess,
      global_p_value = global.p, log_global_p_value = log.global.p, status = "no_crossing"
    ))
  }

  for (j in base::seq_len(n.rep)) {
    sh <- curves$shell_excess[, j]
    sh.z <- curves$shell_z[, j]
    sh.lp <- if (has.log.p) curves$log_shell_p[, j] else if (has.exact.p) base::log(base::pmax(curves$shell_p[, j], 0)) else stats::pnorm(sh.z, lower.tail = FALSE, log.p = TRUE)
    cu <- curves$cum_excess[, j]
    cu.z <- curves$cum_z[, j]
    cu.lp <- if (has.log.p) curves$log_cum_p[, j] else if (has.exact.p) base::log(base::pmax(curves$cum_p[, j], 0)) else stats::pnorm(cu.z, lower.tail = FALSE, log.p = TRUE)

    sh.fin <- base::is.finite(sh)
    cu.fin <- base::is.finite(cu)
    if (use.cb.maxz) {
      sh.cz <- cal.obj$obs_sh_z[, j]
      cu.cz <- cal.obj$obs_cu_z[, j]
      sh.sig <- sh.fin & (!use.null.gate | (base::is.finite(sh.cz) & sh.cz > 0 & sh.cz >= cb.z.crit - 1e-12))
      cu.sig <- cu.fin & (!use.null.gate | (base::is.finite(cu.cz) & cu.cz > 0 & cu.cz >= cb.z.crit - 1e-12))
    } else {
      sh.sig <- sh.fin & (!use.null.gate | (!base::is.na(sh.lp) & sh.lp <= log.p.crit + 1e-12))
      cu.sig <- cu.fin & (!use.null.gate | (!base::is.na(cu.lp) & cu.lp <= log.p.crit + 1e-12))
    }

    all.fin <- base::c(sh[sh.fin], cu[cu.fin])
    peak.excess[j] <- if (base::length(all.fin) > 0L) base::max(all.fin) else 0

    if (thr.spec$auto) {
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
      # Descriptive null-SE lower bound (conservative heuristic under null variance)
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

    # Shell-CUSUM optimal prefix change-point estimator competing against J(0) = 0:
    # Requires cumulative prefix support (cu.pass) AND non-negative net cumulative
    # above-threshold score J(g) >= 0 so an isolated late band never drags in an
    # unsupported negative-evidence prefix (fixes G4!).
    sh.score <- if (selection.rule == "lcb" && use.null.gate) sh.lcb else sh
    n.shell <- if (!base::is.null(curves$shell_n) && base::nrow(curves$shell_n) == G && base::ncol(curves$shell_n) >= j) {
      base::as.double(curves$shell_n[, j])
    } else {
      base::diff(base::c(0, grid.k))
    }
    n.shell[!base::is.finite(n.shell) | !sh.fin] <- 0
    delta.sh <- base::ifelse(sh.fin & n.shell > 0, n.shell * (sh.score - tau.j), 0)
    cusum.sh <- base::cumsum(delta.sh)

    cand.sh <- base::which(sh.pass & cu.pass & (cusum.sh >= -1e-12))
    cand.cu <- base::which(cu.pass & (cusum.sh >= -1e-12))
    cand.g <- if (base::length(cand.sh) > 0L) cand.sh else cand.cu
    if (base::length(cand.g) == 0L) {
      # Prefix fails J(0) = 0 baseline (e.g. non-monotone late rank band)
      n.ge[j] <- 0
      next
    }
    g.last <- cand.g[base::which.max(cusum.sh[cand.g])]

    # Use actual attainable cumulative edge count cum_n[g.last, j] (never empty gap beyond tie block; fixes G6-G9!)
    c.vec <- if (!base::is.null(curves$cum_n) && base::nrow(curves$cum_n) == G && base::ncol(curves$cum_n) >= j) {
      base::as.double(curves$cum_n[, j])
    } else {
      grid.k
    }
    k.star <- if (base::is.finite(c.vec[g.last]) && c.vec[g.last] > 0) c.vec[g.last] else grid.k[g.last]
    if (selection.rule == "shell" && g.last < G) {
      g.next <- g.last + 1L
      if (sh.fin[g.next] && sh.sig[g.next] && base::is.finite(c.vec[g.next]) && c.vec[g.next] > k.star) {
        y1 <- if (sh.fin[g.last]) sh[g.last] else cu[g.last]
        y2 <- sh[g.next]
        if (base::is.finite(y1) && base::is.finite(y2) && y1 > tau.j && y2 < tau.j && y1 > y2) {
          frac <- (y1 - tau.j) / (y1 - y2)
          k.star <- k.star + frac * (c.vec[g.next] - k.star)
        }
      }
    }
    k.rep <- base::max(1, base::round(k.star))
    if (!base::is.null(active.counts) && base::length(active.counts) >= j) {
      k.rep <- base::min(k.rep, base::as.double(active.counts[j]))
    }
    n.ge[j] <- k.rep
  }

  min.confirm <- base::as.integer(base::floor(n.rep / 2) + 1L)
  n.pos <- base::sum(n.ge > 0)
  status <- if (n.pos < min.confirm) "no_crossing" else "ok"
  base::list(
    n.ge = n.ge, tau.used = tau.used, peak.excess = peak.excess,
    global_p_value = global.p, log_global_p_value = log.global.p,
    min_confirm = min.confirm, n_confirmed = n.pos,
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

  ep.sel <- .canonical_edge_endpoints(sel.tbl$from, sel.tbl$to, edges$symmetric)
  sel.tbl$from <- ep.sel$from
  sel.tbl$to <- ep.sel$to

  if (base::is.null(sel.rows)) {
    if (base::nrow(edges$edge.table) > 0L) {
      ep.ref <- .canonical_edge_endpoints(edges$edge.table$from, edges$edge.table$to, edges$symmetric)
      k.sel <- .encode_edge_keys(ep.sel$from, ep.sel$to)
      k.ref <- .encode_edge_keys(ep.ref$from, ep.ref$to)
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
    if (!base::is.double(rm)) base::storage.mode(rm) <- "double"
    mi <- .Call(.C_noisyr_row_median_iqr_c, rm)
    rank.med[m.idx] <- mi$median
    rank.iqr[m.idx] <- mi$iqr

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
#' descriptive inter-replicate cutoff range \code{k.ci}, and selected edges with
#' edge-level replicate annotations (\code{support_n}, \code{eligible_n},
#' \code{replicate_support}, \code{rank_median}, \code{rank_iqr}) and rank-level
#' context (\code{rank_shell_excess}), plus strict \code{sign} and
#' \code{sign_agreement} certification in signed mode.
#' @param curves output of \code{\link{calculate_edge_topset}} or
#' \code{\link{calculate_noise_threshold_curves}}
#' @param edges output of \code{\link{prepare_adjacency_edges}} or
#' \code{\link{prepare_adjacency_edges_streaming}}
#' @param similarity.threshold reproducibility threshold (numeric in \code{[0, 1]},
#' or \code{"auto"} for \code{noisyr_topset_curves}); default 0.3
#' @param full.adj optional full-data adjacency network (dense matrix, sparse
#' \code{Matrix}, or edge-list \code{data.frame}) to threshold at \eqn{K}
#' @param z.min optional minimum analytical Z-score gate added on top of exact
#' discrete FWER calibration; default \code{0} (disabled so exact discrete FWER
#' controls error rates without double-penalizing small networks)
#' @param alpha global family-wise error rate control level across all grid/replicate
#' tests under \code{noisyr_topset_curves} with \code{null.adjust = TRUE}; default 0.05
#' @param selection.rule cutoff estimator under \code{noisyr_topset_curves}:
#' \code{"shell"} (default; Shell-CUSUM prefix change-point competing against
#' \eqn{J(0) = 0}) or \code{"lcb"} (conservative descriptive null-SE lower bound)
#' @param min.sign.agreement minimum fraction of eligible replicates agreeing on
#' edge sign under \code{weight.mode = "signed"} (single finite number in \code{(0, 1]});
#' default 0.6
#' @param allow.unresolved.sign logical; if \code{FALSE} (default), signed mode
#' requires replicate sign evidence (\code{eligible_n > 0}, \code{sign != 0},
#' \code{sign_agreement >= min.sign.agreement})
#' @param tie.policy how to handle ties at the selected rank boundary \eqn{K}:
#' \code{"exclude"} (default; snap cleanly above any split tie block so identical
#' edges are never arbitrarily split across representations), \code{"include"}
#' (include the entire tied boundary block), or \code{"break"} (deterministic
#' lexicographic \code{(from, to)} tie-breaking to exact cardinality \eqn{K})
#' @return A list containing \code{status}, \code{n.edges}, \code{n.ge}, \code{k.ci}
#' (descriptive min-max range of positive replicate cutoffs), \code{global.p.value},
#' \code{tail.threshold}, \code{weight.threshold}, \code{tau.used},
#' \code{peak.reproducibility}, \code{tie.policy}, \code{boundary.tied},
#' \code{selected.edges}, and \code{selected}.
#' @seealso \code{\link{noisyr_adjacency}}, \code{\link{calculate_edge_topset}}
#' @export
adjacency_edges_from_curves <- function(
  curves,
  edges,
  similarity.threshold = 0.3,
  full.adj = NULL,
  z.min = 0,
  alpha = 0.05,
  selection.rule = c("shell", "lcb"),
  min.sign.agreement = 0.6,
  allow.unresolved.sign = FALSE,
  tie.policy = c("exclude", "include", "break")
) {
  selection.rule <- base::match.arg(selection.rule)
  tie.policy <- base::match.arg(tie.policy)
  if (!base::is.numeric(min.sign.agreement) || base::length(min.sign.agreement) != 1L ||
      !base::is.finite(min.sign.agreement) || min.sign.agreement <= 0 || min.sign.agreement > 1) {
    base::stop("min.sign.agreement must be a single finite number in (0, 1]")
  }
  n.rep <- edges$n.rep
  n <- base::as.double(edges$n)
  active.counts <- if (!base::is.null(edges$active.counts)) edges$active.counts else base::rep(base::nrow(edges$X), n.rep)
  weight.mode <- if (!base::is.null(edges$weight.mode)) edges$weight.mode else "magnitude"
  excl.self <- if (!base::is.null(edges$exclude.self)) base::isTRUE(edges$exclude.self) else TRUE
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
    log.global.p <- rd$log_global_p_value
    thr <- base::ifelse(n.ge > 0, n / n.ge - 1, Inf)
  } else {
    log.global.p <- NA_real_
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

  make_zero_result <- function(st, has.full, b.tied = FALSE) {
    empty.tbl <- tibble::tibble(from = base::character(0), to = base::character(0), score = base::numeric(0))
    empty.tbl <- .annotate_selected_edges(empty.tbl, edges, curves, 0L)
    out.z <- base::list(
      status = st, n.edges = 0L, n.ge = n.ge, k.ci = base::c(lower = 0, upper = 0),
      global.p.value = global.p, log.global.p.value = log.global.p,
      tail.threshold = thr, weight.threshold = weight.thr,
      tau.used = tau.used, peak.reproducibility = peak.rep,
      tie.policy = tie.policy, boundary.tied = b.tied,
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

  # Strict signed certification helper: requires replicate sign evidence (eligible_n > 0) unless opt-in (fixes G13)
  filter_signed_tbl <- function(tbl, lin.idx = NULL) {
    if (!base::identical(weight.mode, "signed") || base::isTRUE(allow.unresolved.sign)) {
      return(base::list(tbl = tbl, lin = lin.idx))
    }
    ok <- (tbl$eligible_n > 0L) & (tbl$sign != 0L) &
      !base::is.na(tbl$sign_agreement) & (tbl$sign_agreement >= min.sign.agreement)
    tbl <- tbl[ok, , drop = FALSE]
    if (!base::is.null(lin.idx)) lin.idx <- lin.idx[ok]
    base::list(tbl = tbl, lin = lin.idx)
  }

  if (!base::is.null(full.adj)) {
    if (base::is.matrix(full.adj)) {
      .validate_dimnames_unique(full.adj, label = "full.adj")
      if (base::isTRUE(edges$symmetric)) {
        if (base::nrow(full.adj) != base::ncol(full.adj)) base::stop("symmetric = TRUE requires square full.adj")
        full.adj <- .align_symmetric_matrix_axes(full.adj, label = "full.adj")
      }
      if (!base::is.null(edges$dims) && !base::identical(base::dim(full.adj), edges$dims)) {
        base::stop("full.adj dimensions must match replicate adjacency matrices")
      }
      if (!base::is.null(edges$rownames) || !base::is.null(edges$colnames)) {
        full.adj <- .align_matrix_to_ref(full.adj, edges$rownames, edges$colnames, label = "full.adj")
      }
      idx <- .dense_edge_index(full.adj, edges$symmetric, exclude.self = excl.self)
      ss <- .dense_score_and_sign(full.adj, idx, edges$symmetric, weight.mode)
      act <- base::which(ss$mag > 0)
      if (base::length(act) == 0L) return(make_zero_result("insufficient_evidence", TRUE))
      nr <- base::nrow(full.adj)
      nc <- base::ncol(full.adj)
      lin.act <- idx[act]
      ri <- ((lin.act - 1L) %% nr) + 1L
      cj <- ((lin.act - 1L) %/% nr) + 1L
      ax <- .matrix_axis_ids(nr, nc, base::rownames(full.adj), base::colnames(full.adj))
      ep.act <- .canonical_edge_endpoints(ax$from[ri], ax$to[cj], edges$symmetric)
      if (!base::is.null(edges$universe)) {
        .validate_endpoints_in_universe(ep.act$from, ep.act$to, edges$universe)
      }
      ord.act <- base::order(-ss$mag[act], ep.act$from, ep.act$to)
      tp <- .apply_tie_policy(ord.act, ss$mag[act], k, tie.policy)
      if (base::length(tp$idx) == 0L) return(make_zero_result("no_crossing", TRUE, b.tied = tp$boundary.tied))
      top.i <- act[tp$idx]
      lin.sel <- idx[top.i]
      k.full <- base::length(top.i)
      sel.tbl <- tibble::tibble(
        from = ep.act$from[tp$idx],
        to = ep.act$to[tp$idx],
        score = ss$raw[top.i]
      )
      if (weight.mode == "signed") sel.tbl$sign <- ss$sign[top.i]
      sel.tbl <- .annotate_selected_edges(sel.tbl, edges, curves, k.full)
      flt <- filter_signed_tbl(sel.tbl, lin.sel)
      sel.tbl <- flt$tbl; lin.sel <- flt$lin
      k.final <- base::nrow(sel.tbl)
      if (k.final == 0L) return(make_zero_result("no_crossing", TRUE, b.tied = tp$boundary.tied))
      return(base::list(
        status = status, n.edges = k.final, n.ge = n.ge, k.ci = k.ci,
        global.p.value = global.p, log.global.p.value = log.global.p, tail.threshold = thr,
        weight.threshold = weight.thr,
        full.weight.threshold = base::min(base::abs(sel.tbl$score)),
        tau.used = tau.used, peak.reproducibility = peak.rep,
        tie.policy = tie.policy, boundary.tied = tp$boundary.tied,
        selected.edges = sel.tbl, selected = lin.sel
      ))
    }

    if (base::inherits(full.adj, "sparseMatrix")) {
      .validate_dimnames_unique(full.adj, label = "full.adj")
      if (base::isTRUE(edges$symmetric)) {
        if (base::nrow(full.adj) != base::ncol(full.adj)) base::stop("symmetric = TRUE requires square full.adj")
        full.adj <- .align_symmetric_matrix_axes(full.adj, label = "full.adj")
      }
      if (!base::is.null(edges$dims) && !base::identical(base::dim(full.adj), edges$dims)) {
        base::stop("full.adj dimensions must match replicate adjacency matrices")
      }
      if (!base::is.null(edges$rownames) || !base::is.null(edges$colnames)) {
        full.adj <- .align_matrix_to_ref(full.adj, edges$rownames, edges$colnames, label = "full.adj")
      }
    }
    tr <- .extract_edge_triplets(full.adj, edges$symmetric, exclude.self = excl.self)
    if (!base::is.null(tr$i)) {
      ax <- .matrix_axis_ids(tr$dims[1L], tr$dims[2L], tr$rownames, tr$colnames)
      from.all <- ax$from[tr$i]
      to.all <- ax$to[tr$j]
    } else {
      from.all <- tr$from
      to.all <- tr$to
    }
    ep.all <- .canonical_edge_endpoints(from.all, to.all, edges$symmetric)
    kk <- .encode_edge_keys(ep.all$from, ep.all$to)
    dd <- .dedup_edges_by_magnitude(kk, tr$weight, weight.mode)
    act <- base::which(dd$mag > 0)
    if (base::length(act) == 0L) return(make_zero_result("insufficient_evidence", TRUE))
    dec.act <- .decode_edge_keys(dd$keys[act])
    f.act <- dec.act$from
    t.act <- dec.act$to
    if (!base::is.null(edges$universe)) {
      .validate_endpoints_in_universe(f.act, t.act, edges$universe)
    }
    ord.act <- base::order(-dd$mag[act], f.act, t.act)
    tp <- .apply_tie_policy(ord.act, dd$mag[act], k, tie.policy)
    if (base::length(tp$idx) == 0L) return(make_zero_result("no_crossing", TRUE, b.tied = tp$boundary.tied))
    top.i <- act[tp$idx]
    k.full <- base::length(top.i)
    sel.tbl <- tibble::tibble(
      from = f.act[tp$idx],
      to = t.act[tp$idx],
      score = dd$weights[top.i]
    )
    if (weight.mode == "signed") sel.tbl$sign <- dd$sign[top.i]
    sel.tbl <- .annotate_selected_edges(sel.tbl, edges, curves, k.full)
    flt <- filter_signed_tbl(sel.tbl, NULL)
    sel.tbl <- flt$tbl
    k.final <- base::nrow(sel.tbl)
    if (k.final == 0L) return(make_zero_result("no_crossing", TRUE, b.tied = tp$boundary.tied))
    return(base::list(
      status = status, n.edges = k.final, n.ge = n.ge, k.ci = k.ci,
      global.p.value = global.p, log.global.p.value = log.global.p, tail.threshold = thr,
      weight.threshold = weight.thr,
      full.weight.threshold = base::min(base::abs(sel.tbl$score)),
      tau.used = tau.used, peak.reproducibility = peak.rep,
      tie.policy = tie.policy, boundary.tied = tp$boundary.tied,
      selected.edges = sel.tbl, selected = NULL
    ))
  }

  # Consensus ranking path with deterministic tie-broken order and attainable tie policy
  cand.ord <- edges$consensus.order
  if (base::identical(weight.mode, "signed") && !base::isTRUE(allow.unresolved.sign)) {
    fin.m <- base::is.finite(edges$ranks)
    sm <- edges$signs
    cs <- edges$consensus.sign
    n.obs.s <- base::rowSums(fin.m & (sm != 0L))
    same.s <- base::rowSums(fin.m & (sm == cs) & (cs != 0L))
    agr <- base::ifelse(n.obs.s > 0L, same.s / n.obs.s, 0)
    valid.sgn <- (n.obs.s > 0L) & (cs != 0L) & (agr >= min.sign.agreement) & (edges$consensus.score > 0)
    cand.ord <- cand.ord[valid.sgn[cand.ord]]
  }
  if (base::length(cand.ord) == 0L) return(make_zero_result("no_crossing", FALSE))

  tp <- .apply_tie_policy(cand.ord, edges$consensus.score, k, tie.policy)
  sel.rows <- tp$idx
  k.eff <- base::length(sel.rows)
  if (k.eff == 0L) return(make_zero_result("no_crossing", FALSE, b.tied = tp$boundary.tied))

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
    global.p.value = global.p, log.global.p.value = log.global.p, tail.threshold = thr,
    weight.threshold = weight.thr, tau.used = tau.used,
    peak.reproducibility = peak.rep,
    tie.policy = tie.policy, boundary.tied = tp$boundary.tied,
    selected.edges = sel.tbl, selected = sel.lin
  )
}

#' Fit an immutable, versioned GRN reproducibility model
#' @description Separates model fitting from edge selection and application
#' (\code{fit_noisyr_adjacency()} -> \code{\link{select_edges}()} ->
#' \code{\link{apply_edge_selection}()}). Produces a self-describing
#' \code{noisyr_adjacency_fit} object recording schema version, universe,
#' valid rank domain, censoring mode, calibration diagnostics, and provenance.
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
  null.model = c("exchangeable", "within_target", "within_regulator", "degree_preserving", "expected_degree"),
  calibration = c("exact", "joint", "permutation"),
  n.perm = 199L,
  seed = NULL,
  exclude.self = NULL
) {
  weight.mode <- base::match.arg(weight.mode)
  null.model <- base::match.arg(null.model)
  calibration <- base::match.arg(calibration)
  if (base::identical(weight.mode, "signed") && similarity.measure != "topset") {
    base::stop("weight.mode = 'signed' is supported only with similarity.measure = 'topset'")
  }
  if (null.model == "expected_degree" && calibration %in% c("joint", "permutation")) {
    base::stop(
      "null.model = 'expected_degree' is an approximate independent-Bernoulli exploratory baseline ",
      "and does not support calibration = '", calibration, "'; use calibration = 'exact' or switch to ",
      "null.model = 'degree_preserving' for calibrated fixed-degree inference."
    )
  }
  if (base::inherits(adj.list, "noisyr_grn_replicates")) {
    adj.list <- adj.list$adj.list
  }

  edges <- prepare_adjacency_edges(
    adj.list, symmetric = symmetric, top.m = top.m,
    n.total = n.total, weight.mode = weight.mode,
    exclude.self = exclude.self
  )
  X <- edges$X
  if (similarity.measure == "topset") {
    cb.perm <- if (null.model == "degree_preserving") base::max(199L, base::as.integer(n.perm)) else base::as.integer(n.perm)
    cb.seed <- if (!base::is.null(seed)) seed else 1L
    curves <- calculate_edge_topset(
      edges, delta = delta, null.adjust = null.adjust,
      sign.aware = (weight.mode == "signed"), null.model = null.model,
      n.perm = cb.perm, seed = cb.seed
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

  cal.null <- NULL
  cal.method.eff <- calibration
  cal.n.perm.eff <- NA_integer_
  if (similarity.measure == "topset" && !base::isTRUE(curves$all.empty)) {
    if (null.model == "degree_preserving") {
      cal.null <- .calibrate_topset_null(
        edges, curves, delta = delta, sign.aware = (weight.mode == "signed"),
        null.adjust = null.adjust, null.model = null.model, n.perm = cb.perm, seed = cb.seed
      )
      cal.method.eff <- "curveball_maxz"
      curves$calibration_method <- "curveball_maxz"
      curves$calibration_null <- cal.null
      if (!base::is.null(cal.null)) {
        curves$global_p_value <- cal.null$joint_p_value
        curves$log_global_p_value <- base::log(cal.null$joint_p_value)
        cal.n.perm.eff <- base::as.integer(cal.null$n_perm)
      }
    } else if (calibration %in% c("joint", "permutation")) {
      cal.null <- .calibrate_topset_null(
        edges, curves, delta = delta, sign.aware = (weight.mode == "signed"),
        null.adjust = null.adjust, null.model = null.model, n.perm = n.perm, seed = seed
      )
      cal.method.eff <- calibration
      curves$calibration_method <- calibration
      curves$calibration_null <- cal.null
      if (!base::is.null(cal.null)) {
        curves$global_p_value <- if (calibration == "permutation") {
          cal.null$perm_p_value
        } else {
          cal.null$joint_p_value
        }
        curves$log_global_p_value <- base::log(curves$global_p_value)
        cal.n.perm.eff <- base::as.integer(cal.null$n_perm)
      }
    } else {
      cal.method.eff <- "exact"
      curves$calibration_method <- "exact"
    }
  }

  c.fac <- 2^base::as.double(delta)
  valid.k.max <- if (base::isTRUE(edges$is.truncated)) {
    base::floor(base::as.double(edges$top.m) / c.fac)
  } else {
    base::as.double(edges$n)
  }

  fit <- base::list(
    schema_version = "2.0",
    edges = edges,
    curves = curves,
    summary = summ,
    universe = edges$universe,
    valid_domain = base::list(
      is_truncated = base::isTRUE(edges$is.truncated),
      censoring_mode = edges$censoring.mode,
      top_m = edges$top.m,
      k_max = valid.k.max
    ),
    calibration = base::list(
      method = cal.method.eff,
      requested_method = calibration,
      null_model = null.model,
      n_perm = cal.n.perm.eff,
      global_p_value = if (!base::is.null(curves$global_p_value)) curves$global_p_value else NA_real_,
      log_global_p_value = if (!base::is.null(curves$log_global_p_value)) curves$log_global_p_value else NA_real_,
      null_draws = cal.null
    ),
    parameters = base::list(
      symmetric = edges$symmetric,
      exclude.self = edges$exclude.self,
      top.m = top.m,
      effective.top.m = if (base::isTRUE(edges$is.truncated)) edges$top.m else NULL,
      n.total = edges$n,
      similarity.measure = similarity.measure,
      method.chosen = method.chosen,
      binsize = binsize,
      delta = delta,
      null.adjust = null.adjust,
      weight.mode = weight.mode,
      null.model = null.model,
      calibration = calibration,
      n.perm = n.perm,
      seed = seed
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
#' selected cutoff stays inside the fitted rank domain and recording the complete
#' selection contract for exact replay via \code{\link{apply_edge_selection}}.
#' @param fit a \code{noisyr_adjacency_fit} object
#' @param similarity.threshold excess reproducibility threshold (numeric in \code{[0, 1]} or \code{"auto"})
#' @param full.adj optional full-data adjacency network
#' @param z.min optional minimum analytical Z-score gate; default \code{0}
#' @param alpha global FWER control level; default 0.05
#' @param selection.rule \code{"shell"} (default) or \code{"lcb"}
#' @param min.sign.agreement minimum sign agreement in signed mode (in \code{(0, 1]}); default 0.6
#' @param strict.domain logical; if \code{TRUE}, error if the selected \eqn{K}
#' approaches a truncated \code{top.m} boundary instead of warning
#' @param allow.unresolved.sign logical; allow unresolved/unobserved replicate signs in signed mode; default \code{FALSE}
#' @param tie.policy tie handling at cutoff \eqn{K}: \code{"exclude"} (default), \code{"include"}, or \code{"break"}
#' @return An object of class \code{noisyr_adjacency_result}.
#' @seealso \code{\link{fit_noisyr_adjacency}}, \code{\link{apply_edge_selection}}
#' @export
select_edges <- function(
  fit,
  similarity.threshold = 0.3,
  full.adj = NULL,
  z.min = 0,
  alpha = 0.05,
  selection.rule = c("shell", "lcb"),
  min.sign.agreement = 0.6,
  strict.domain = FALSE,
  allow.unresolved.sign = FALSE,
  tie.policy = c("exclude", "include", "break")
) {
  if (!base::inherits(fit, "noisyr_adjacency_fit")) {
    base::stop("fit must be a noisyr_adjacency_fit object from fit_noisyr_adjacency()")
  }
  selection.rule <- base::match.arg(selection.rule)
  tie.policy <- base::match.arg(tie.policy)
  out <- adjacency_edges_from_curves(
    fit$curves, fit$edges,
    similarity.threshold = similarity.threshold,
    full.adj = full.adj,
    z.min = z.min, alpha = alpha,
    selection.rule = selection.rule,
    min.sign.agreement = min.sign.agreement,
    allow.unresolved.sign = allow.unresolved.sign,
    tie.policy = tie.policy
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
        z.min = z.min, alpha = alpha, selection.rule = selection.rule,
        min.sign.agreement = min.sign.agreement,
        allow.unresolved.sign = base::isTRUE(allow.unresolved.sign),
        tie.policy = tie.policy,
        strict.domain = base::isTRUE(strict.domain)
      ))
    )
  )
  base::class(res) <- "noisyr_adjacency_result"
  res
}

#' Apply a calibrated GRN selection to a full-data adjacency network
#' @description Re-applies the exact stored selection contract (including cutoff,
#' FWER, sign agreement, unresolved-sign policy, and tie policy) from a
#' \code{noisyr_adjacency_result} to a full-data adjacency matrix, sparse matrix,
#' or edge list.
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
    z.min = if (!base::is.null(cp$z.min)) cp$z.min else 0,
    alpha = if (!base::is.null(cp$alpha)) cp$alpha else 0.05,
    selection.rule = if (!base::is.null(cp$selection.rule)) cp$selection.rule else "shell",
    min.sign.agreement = if (!base::is.null(cp$min.sign.agreement)) cp$min.sign.agreement else 0.6,
    allow.unresolved.sign = if (!base::is.null(cp$allow.unresolved.sign)) base::isTRUE(cp$allow.unresolved.sign) else FALSE,
    tie.policy = if (!base::is.null(cp$tie.policy)) cp$tie.policy else "exclude"
  )
  res <- base::c(
    out,
    base::list(
      summary = selection$summary,
      curves = selection$curves,
      edges = selection$edges,
      fit = selection$fit,
      call.params = cp
    )
  )
  base::class(res) <- "noisyr_adjacency_result"
  res
}

#' Noise threshold estimation for weighted GRN adjacency networks
#' @description Extends noisyR to weighted and signed gene regulatory network (GRN)
#' adjacency matrices or edge lists inferred across independent replicates
#' (disjoint cell folds or donor/spatial-block groups from \code{\link{split_cells_for_grn}}).
#' By default (\code{similarity.measure = "topset"}), evaluates exact tie-aware
#' geometric-grid local-shell and cumulative top-set overlap with exact log-space
#' discrete upper-tail hypergeometric p-values (and exact signed multivariate
#' hypergeometric variance), family-wise error rate control at level \code{alpha},
#' majority replicate confirmation, \eqn{J(0) = 0} Shell-CUSUM prefix selection,
#' attainable tie-boundary selection (\code{tie.policy}), and selectable
#' structure-conditioned null models (\code{"exchangeable"}, \code{"within_target"},
#' \code{"within_regulator"}, \code{"degree_preserving"} via Curveball / 2-edge-swap
#' MCMC, and exploratory \code{"expected_degree"}).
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
#' @param z.min optional minimum analytical Z-score gate alongside exact FWER
#' calibration; default \code{0}
#' @param alpha global family-wise error rate level under \code{null.adjust = TRUE}; default 0.05
#' @param null.model statistical null model: \code{"exchangeable"} (default),
#' \code{"within_target"}, \code{"within_regulator"}, \code{"degree_preserving"},
#' or \code{"expected_degree"}
#' @param calibration global calibration method: \code{"exact"} (default; exact
#' discrete Bonferroni FWER, or exact Curveball joint FWER for
#' \code{"degree_preserving"}), \code{"joint"} (replicate-confirmed minP joint
#' FWER calibration across the full universe for higher weak-signal power), or
#' \code{"permutation"} (full-universe max-statistic permutation calibration)
#' @param n.perm number of Monte Carlo / permutation draws for \code{"joint"},
#' \code{"permutation"}, or \code{null.model = "degree_preserving"}; default 199
#' @param selection.rule cutoff estimator: \code{"shell"} (default) or \code{"lcb"}
#' @param min.sign.agreement minimum sign agreement fraction in signed mode; default 0.6
#' @param seed optional integer seed for stochastic calibration / Curveball nulls
#' @param allow.unresolved.sign logical; allow unresolved/unobserved replicate signs
#' in signed mode; default \code{FALSE}
#' @param tie.policy tie handling at cutoff \eqn{K}: \code{"exclude"} (default),
#' \code{"include"}, or \code{"break"}
#' @param max.top.m optional upper bound on adaptive \code{top.m} expansion
#' (must be \code{>= top.m} when both are supplied); \code{NULL} (default)
#' allows expansion up to the full active edge domain so delayed signals beyond
#' an empty prefix are never missed. \code{truncation_status} is reported as
#' \code{"complete"} when the full active domain is covered,
#' \code{"heuristic_early_stop"} when adaptive expansion stops early at a
#' truncated \code{top.m} after finding an interior positive selection, and
#' \code{"budget_truncated_unresolved"} when expansion stops truncated with
#' \eqn{K = 0} or near the truncation boundary.
#' @param exclude.self optional logical override controlling whether \code{from == to}
#' self-edges are excluded (\code{NULL} honours \code{n.total$exclude.self} or
#' defaults to \code{TRUE}; set \code{FALSE} for heterogeneous bipartite networks
#' where distinct entity types may share identifiers)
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
  z.min = 0,
  alpha = 0.05,
  null.model = c("exchangeable", "within_target", "within_regulator", "degree_preserving", "expected_degree"),
  calibration = c("exact", "joint", "permutation"),
  n.perm = 199L,
  selection.rule = c("shell", "lcb"),
  min.sign.agreement = 0.6,
  seed = NULL,
  allow.unresolved.sign = FALSE,
  tie.policy = c("exclude", "include", "break"),
  max.top.m = NULL,
  exclude.self = NULL
) {
  weight.mode <- base::match.arg(weight.mode)
  null.model <- base::match.arg(null.model)
  calibration <- base::match.arg(calibration)
  selection.rule <- base::match.arg(selection.rule)
  tie.policy <- base::match.arg(tie.policy)
  if (base::identical(weight.mode, "signed") && similarity.measure != "topset") {
    base::stop("weight.mode = 'signed' is supported only with similarity.measure = 'topset'")
  }
  if (null.model == "expected_degree" && calibration %in% c("joint", "permutation")) {
    base::stop(
      "null.model = 'expected_degree' is an approximate independent-Bernoulli exploratory baseline ",
      "and does not support calibration = '", calibration, "'; use calibration = 'exact' or switch to ",
      "null.model = 'degree_preserving' for calibrated fixed-degree inference."
    )
  }
  max.top.m.val <- NULL
  if (!base::is.null(max.top.m)) {
    max.top.m.val <- base::as.double(max.top.m)
    if (!base::is.finite(max.top.m.val) || max.top.m.val < 2 ||
        base::abs(max.top.m.val - base::round(max.top.m.val)) > 1e-8) {
      base::stop("max.top.m must be a finite integer >= 2")
    }
    max.top.m.val <- base::round(max.top.m.val)
  }
  if (!base::is.null(top.m)) {
    top.m.chk <- base::as.double(top.m)
    if (!base::is.finite(top.m.chk) || top.m.chk < 2 ||
        base::abs(top.m.chk - base::round(top.m.chk)) > 1e-8) {
      base::stop("top.m must be a finite integer >= 2")
    }
    if (!base::is.null(max.top.m.val) && max.top.m.val < base::round(top.m.chk)) {
      base::stop("max.top.m (", max.top.m.val, ") must be >= top.m (", base::round(top.m.chk), ")")
    }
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
      calibration = calibration, n.perm = n.perm, seed = seed,
      exclude.self = exclude.self
    )
    out <- base::suppressWarnings(adjacency_edges_from_curves(
      fit$curves, fit$edges,
      similarity.threshold = similarity.threshold,
      full.adj = full.adj, z.min = z.min, alpha = alpha,
      selection.rule = selection.rule, min.sign.agreement = min.sign.agreement,
      allow.unresolved.sign = allow.unresolved.sign, tie.policy = tie.policy
    ))

    edges <- fit$edges
    max.active <- if (!base::is.null(edges$active.counts)) base::max(edges$active.counts) else base::nrow(edges$X)
    safe.bound <- if (similarity.measure == "topset") {
      edges$top.m / (1.5 * c.factor)
    } else {
      edges$top.m / 2
    }
    empty.trunc <- (similarity.measure == "topset") && base::isTRUE(fit$curves$all.empty) && (max.active >= 2)
    cap.m <- if (!base::is.null(max.top.m.val)) base::min(max.top.m.val, edges$n) else edges$n
    need.widen <- !base::is.null(cur.top.m) && base::isTRUE(edges$is.truncated) &&
      (edges$top.m < cap.m) && (edges$top.m < max.active) &&
      (empty.trunc || base::max(out$n.ge) == 0 || base::max(out$n.ge) > safe.bound)
    if (!need.widen) break
    next.top.m <- base::min(4 * base::as.double(edges$top.m), base::as.double(max.active), cap.m, .Machine$integer.max)
    if (next.top.m <= base::as.double(edges$top.m)) break
    cur.top.m <- base::as.integer(next.top.m)
    base::message("  threshold near or unresolved at top.m boundary, retrying with top.m = ", cur.top.m)
  }

  trunc.unresolved <- base::isTRUE(fit$edges$is.truncated) &&
    (base::max(out$n.ge) == 0 || base::max(out$n.ge) > safe.bound)
  trunc.status <- if (!base::isTRUE(fit$edges$is.truncated)) {
    "complete"
  } else if (trunc.unresolved) {
    "budget_truncated_unresolved"
  } else {
    "heuristic_early_stop"
  }
  if (trunc.unresolved && out$status %in% c("no_crossing", "insufficient_evidence")) {
    out$status <- "budget_truncated_unresolved"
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
      truncation_status = trunc.status,
      summary = fit$summary,
      curves = fit$curves,
      edges = fit$edges,
      fit = fit,
      call.params = base::c(fit$parameters, base::list(
        similarity.threshold = similarity.threshold,
        z.min = z.min, alpha = alpha, selection.rule = selection.rule,
        min.sign.agreement = min.sign.agreement,
        allow.unresolved.sign = base::isTRUE(allow.unresolved.sign),
        tie.policy = tie.policy,
        max.top.m = max.top.m.val
      ))
    )
  )
  base::class(res) <- "noisyr_adjacency_result"
  res
}
