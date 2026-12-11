#' Infer replicate GRNs on disjoint cell folds
#' @description Partitions an expression matrix into \code{n.rep} disjoint
#' observation folds via \code{\link{split_cells_for_grn}}, runs a user-supplied
#' GRN inference function \code{infer.fn} on each fold (optionally in parallel on
#' unix-alikes), and optionally infers the full-data network for final ranking.
#' The returned \code{noisyr_grn_replicates} object can be passed directly to
#' \code{\link{noisyr_adjacency}} and
#' \code{\link{calculate_regulator_reproducibility}}.
#' @param expr 2D numeric expression matrix, \code{data.frame}, or sparse
#' \code{Matrix} (cells x genes when \code{by = "rows"}, or genes x cells when
#' \code{by = "cols"})
#' @param infer.fn function accepting a subset of \code{expr} as its first
#' argument and returning a weighted adjacency network (dense matrix, sparse
#' \code{Matrix}, or edge-list \code{data.frame})
#' @param n.rep number of disjoint folds (>= 2); default 5
#' @param by whether observations to split are \code{"rows"} or \code{"cols"}
#' @param strata optional stratification vector passed to
#' \code{\link{split_cells_for_grn}}
#' @param seed optional integer seed for reproducible cell splitting
#' @param include.full logical; if \code{TRUE} (default), also runs
#' \code{infer.fn(expr, ...)} on the full dataset and stores it in
#' \code{full.adj}
#' @param n.cores number of cores for running fold inference in parallel on
#' unix-alikes; default 1
#' @param ... additional arguments forwarded to \code{infer.fn}
#' @return A list of class \code{noisyr_grn_replicates} with elements
#' \code{adj.list}, \code{full.adj}, \code{folds}, \code{n.rep}, and \code{by}.
#' @seealso \code{\link{split_cells_for_grn}}, \code{\link{noisyr_adjacency}},
#' \code{\link{calculate_regulator_reproducibility}}
#' @export
#' @examples
#' set.seed(1)
#' expr <- matrix(stats::rnorm(100 * 15), nrow = 100, ncol = 15,
#'                dimnames = list(paste0("c", 1:100), paste0("G", 1:15)))
#' infer_cor <- function(x) { m <- abs(stats::cor(x)); diag(m) <- 0; m }
#' reps <- infer_grn_replicates(expr, infer_cor, n.rep = 3, seed = 42)
#' length(reps$adj.list)
infer_grn_replicates <- function(
  expr,
  infer.fn,
  n.rep = 5L,
  by = c("rows", "cols"),
  strata = NULL,
  seed = NULL,
  include.full = TRUE,
  n.cores = 1L,
  ...
) {
  by <- base::match.arg(by)
  if (!base::is.function(infer.fn)) {
    base::stop("infer.fn must be a function")
  }
  folds <- split_cells_for_grn(expr, n.rep = n.rep, by = by, strata = strata, seed = seed)
  run_fold <- function(idx) {
    sub.expr <- if (by == "rows") expr[idx, , drop = FALSE] else expr[, idx, drop = FALSE]
    infer.fn(sub.expr, ...)
  }
  if (n.cores > 1L && .Platform$OS.type == "unix") {
    avail <- parallel::detectCores()
    nc <- if (!base::is.na(avail) && avail >= 1L) base::min(base::as.integer(n.cores), avail, base::length(folds)) else base::as.integer(n.cores)
    adj.list <- parallel::mclapply(folds, run_fold, mc.cores = nc)
    failed <- base::vapply(adj.list, base::inherits, base::logical(1), what = "try-error")
    if (base::any(failed)) {
      base::stop("Replicate GRN inference failed: ", adj.list[[base::which(failed)[1L]]])
    }
  } else {
    adj.list <- base::lapply(folds, run_fold)
  }
  full.adj <- if (base::isTRUE(include.full)) infer.fn(expr, ...) else NULL
  res <- base::list(
    adj.list = adj.list,
    full.adj = full.adj,
    folds = folds,
    n.rep = base::length(folds),
    by = by
  )
  base::class(res) <- "noisyr_grn_replicates"
  res
}

#' Create a column-block edge stream over a dense adjacency matrix
#' @description Wraps a numeric adjacency matrix into a zero-copy chunk iterator
#' compatible with \code{\link{prepare_adjacency_edges_streaming}} and
#' \code{\link{noisyr_adjacency_streaming}}. Useful for testing streaming
#' parity or bounding peak memory when iterating over large matrices block by
#' block.
#' @param mat numeric adjacency matrix (square or rectangular)
#' @param symmetric logical; if \code{TRUE}, emit upper-triangle entries only
#' (if \code{NULL}, inferred via symmetry check)
#' @param block.cols number of target columns emitted per chunk; default 250
#' @return A function \code{function(callback)} that invokes
#' \code{callback(from, to, weight)} for each column block.
#' @seealso \code{\link{prepare_adjacency_edges_streaming}},
#' \code{\link{noisyr_adjacency_streaming}}
#' @export
#' @examples
#' set.seed(1)
#' m <- matrix(stats::runif(100), 10, 10)
#' diag(m) <- 0
#' st <- stream_dense_blocks(m, symmetric = FALSE, block.cols = 5)
#' n_edges <- 0L
#' st(function(from, to, weight) n_edges <<- n_edges + length(weight))
#' n_edges
stream_dense_blocks <- function(mat, symmetric = NULL, block.cols = 250L) {
  if (!base::is.matrix(mat)) {
    base::stop("mat must be a numeric matrix")
  }
  if (base::is.null(symmetric)) {
    symmetric <- .is_symmetric_adj(mat)
  }
  block.cols <- base::max(1L, base::as.integer(block.cols))
  nr <- base::nrow(mat)
  nc <- base::ncol(mat)
  rn <- if (!base::is.null(base::rownames(mat))) base::rownames(mat) else base::as.character(base::seq_len(nr))
  cn <- if (!base::is.null(base::colnames(mat))) base::colnames(mat) else base::as.character(base::seq_len(nc))
  force(symmetric)

  function(callback) {
    col.starts <- base::seq(1L, nc, by = block.cols)
    for (c1 in col.starts) {
      c2 <- base::min(nc, c1 + block.cols - 1L)
      cols <- c1:c2
      sub <- mat[, cols, drop = FALSE]
      k.cols <- base::length(cols)
      ri <- base::rep.int(base::seq_len(nr), k.cols)
      cj <- base::rep(cols, each = nr)
      ww <- base::as.numeric(sub)
      if (symmetric) {
        keep <- ri < cj
      } else {
        keep <- rn[ri] != cn[cj]
      }
      if (base::any(keep)) {
        callback(rn[ri[keep]], cn[cj[keep]], ww[keep])
      }
    }
    base::invisible(NULL)
  }
}

# Internal helper: stream an edge-list CSV/TSV file in bounded row chunks
.stream_edgelist_file <- function(path, symmetric = FALSE, chunk.rows = 200000L, sep = NULL) {
  if (!base::file.exists(path)) {
    base::stop("Edge-list file does not exist: ", path)
  }
  if (base::is.null(sep)) {
    sep <- if (base::grepl("\\.(tsv|txt)(\\.gz)?$", path, ignore.case = TRUE)) "\t" else ","
  }
  chunk.rows <- base::max(1000L, base::as.integer(chunk.rows))
  function(callback) {
    con <- base::file(path, open = "r")
    base::on.exit(base::close(con), add = TRUE)
    hdr <- base::readLines(con, n = 1L, warn = FALSE)
    if (base::length(hdr) == 0L) return(base::invisible(NULL))
    hdr.cols <- base::tolower(base::trimws(base::gsub('^"|"$', "", base::strsplit(hdr, sep, fixed = TRUE)[[1L]])))
    has.header <- base::any(hdr.cols %in% c("from", "source", "tf", "regulator", "gene1", "to", "target", "gene2", "weight", "importance", "score", "value", "w"))
    if (has.header) {
      i_from <- base::match(TRUE, hdr.cols %in% c("from", "source", "tf", "regulator", "gene1"), nomatch = 1L)
      i_to <- base::match(TRUE, hdr.cols %in% c("to", "target", "gene2"), nomatch = 2L)
      i_w <- base::match(TRUE, hdr.cols %in% c("weight", "importance", "score", "value", "w"), nomatch = 3L)
      pending <- base::character(0)
    } else {
      i_from <- 1L; i_to <- 2L; i_w <- 3L
      pending <- hdr
    }
    repeat {
      lines <- base::readLines(con, n = chunk.rows, warn = FALSE)
      if (base::length(pending) > 0L) {
        lines <- base::c(pending, lines)
        pending <- base::character(0)
      }
      if (base::length(lines) == 0L) break
      df <- utils::read.table(text = lines, sep = sep, header = FALSE,
                              stringsAsFactors = FALSE, comment.char = "", quote = "\"")
      if (base::ncol(df) < 3L) {
        base::stop("Edge-list file must have at least 3 columns: ", path)
      }
      from <- base::as.character(df[[i_from]])
      to <- base::as.character(df[[i_to]])
      ww <- base::as.numeric(df[[i_w]])
      keep <- !base::is.na(ww) & (from != to)
      if (base::any(keep)) {
        from <- from[keep]; to <- to[keep]; ww <- ww[keep]
        if (symmetric) {
          swap <- from > to
          if (base::any(swap)) {
            tmp <- from[swap]; from[swap] <- to[swap]; to[swap] <- tmp
          }
        }
        callback(from, to, ww)
      }
    }
    base::invisible(NULL)
  }
}

#' Streaming quantile-sketch preparation of replicate GRN edge scores
#' @description Bounded-memory (\eqn{O(M \cdot R)}) alternative to
#' \code{\link{prepare_adjacency_edges}} designed for very large networks
#' (e.g. 20k x 20k genes, 200M+ candidate edges). Each replicate is streamed in
#' chunks (from a block-iterator function such as
#' \code{\link{stream_dense_blocks}} or from an edge-list CSV/TSV file path).
#' For each replicate, an exact running top-\code{top.m} set and a
#' \code{sketch.size}-point uniform reservoir quantile sketch of the background
#' tail are maintained.
#' @param sources list of \code{>= 2} replicate sources, where each element is
#' either a chunk-iterator function \code{function(callback)} calling
#' \code{callback(from, to, weight)} or a character file path to an edge-list
#' CSV/TSV file
#' @param top.m positive integer number of top edges retained exactly per
#' replicate; default \code{50000L}
#' @param symmetric logical; \code{TRUE} for undirected edges, \code{FALSE} for
#' directed edges; default \code{FALSE}
#' @param n.total optional total candidate edge universe size \eqn{n}; if
#' \code{NULL}, defaults to the maximum number of streamed edges observed in any
#' replicate
#' @param sketch.size number of background quantile-sketch samples retained per
#' replicate; default \code{10000L}
#' @param two.pass logical; if \code{TRUE} (default), performs a second bounded
#' pass over each stream to score edges that appeared only in another
#' replicate's top-\code{top.m} using the replicate's quantile sketch. Set
#' \code{FALSE} for single-pass streams (exact for concordance at ranks
#' \eqn{\le \text{top.m} / 2} with \eqn{\delta = 1})
#' @param chunk.rows chunk size (lines) when reading edge-list file paths;
#' default \code{200000L}
#' @param seed optional integer seed for reproducible reservoir sketch sampling
#' @return A \code{noisyr_adjacency_edges} object compatible with
#' \code{\link{calculate_edge_concordance}},
#' \code{\link{adjacency_edges_from_curves}}, and
#' \code{\link{noisyr_adjacency_streaming}}.
#' @seealso \code{\link{stream_dense_blocks}},
#' \code{\link{noisyr_adjacency_streaming}},
#' \code{\link{prepare_adjacency_edges}}
#' @export
#' @examples
#' set.seed(1)
#' reps <- lapply(1:3, function(r) {
#'   m <- matrix(stats::rlnorm(400, 0, 0.4), 20, 20,
#'               dimnames = list(paste0("G", 1:20), paste0("G", 1:20)))
#'   diag(m) <- 0
#'   m
#' })
#' streams <- lapply(reps, stream_dense_blocks, symmetric = FALSE, block.cols = 10)
#' edges <- prepare_adjacency_edges_streaming(streams, top.m = 80, symmetric = FALSE, seed = 1)
#' dim(edges$X)
prepare_adjacency_edges_streaming <- function(
  sources,
  top.m = 50000L,
  symmetric = FALSE,
  n.total = NULL,
  sketch.size = 10000L,
  two.pass = TRUE,
  chunk.rows = 200000L,
  seed = NULL
) {
  if (!base::is.list(sources) || base::length(sources) < 2L) {
    base::stop("sources must be a list of at least 2 stream functions or file paths")
  }
  top.m <- base::as.integer(top.m)
  if (base::is.na(top.m) || top.m < 2L) base::stop("top.m must be an integer >= 2")
  sketch.size <- base::max(100L, base::as.integer(sketch.size))
  if (!base::is.null(seed)) base::set.seed(seed)

  n.rep <- base::length(sources)
  stream.fns <- base::lapply(sources, function(src) {
    if (base::is.function(src)) return(src)
    if (base::is.character(src) && base::length(src) == 1L) {
      return(.stream_edgelist_file(src, symmetric = symmetric, chunk.rows = chunk.rows))
    }
    base::stop("Each element of sources must be a stream function or a single file path")
  })

  # Pass 1: exact running top.m buffer + uniform reservoir sketch of background weights
  rep.top.keys <- base::vector("list", n.rep)
  rep.top.w <- base::vector("list", n.rep)
  rep.sketch <- base::vector("list", n.rep)
  rep.n.seen <- base::numeric(n.rep)
  rep.n.below <- base::numeric(n.rep)

  for (r in base::seq_len(n.rep)) {
    buf.k <- base::character(0)
    buf.w <- base::numeric(0)
    floor.w <- -Inf
    n.seen <- 0
    n.below <- 0
    res.w <- base::numeric(sketch.size)
    res.fill <- 0L

    add_to_reservoir <- function(vals) {
      m <- base::length(vals)
      if (m == 0L) return(base::invisible(NULL))
      if (res.fill < sketch.size) {
        take <- base::min(m, sketch.size - res.fill)
        res.w[(res.fill + 1L):(res.fill + take)] <<- vals[base::seq_len(take)]
        res.fill <<- res.fill + take
        n.below <<- n.below + take
        if (take == m) return(base::invisible(NULL))
        vals <- vals[(take + 1L):m]
        m <- base::length(vals)
      }
      # Vectorised Algorithm R for remaining elements
      idx.seq <- n.below + base::seq_len(m)
      probs <- sketch.size / idx.seq
      sel <- base::which(stats::runif(m) < probs)
      if (base::length(sel) > 0L) {
        slots <- base::sample.int(sketch.size, base::length(sel), replace = TRUE)
        res.w[slots] <<- vals[sel]
      }
      n.below <<- n.below + m
    }

    prune_buffer <- function(force = FALSE) {
      nb <- base::length(buf.w)
      if (nb == 0L) return(base::invisible(NULL))
      if (base::anyDuplicated(buf.k)) {
        o <- base::order(buf.w, decreasing = TRUE)
        buf.k <<- buf.k[o]; buf.w <<- buf.w[o]
        u <- !base::duplicated(buf.k)
        buf.k <<- buf.k[u]; buf.w <<- buf.w[u]
        nb <- base::length(buf.w)
      }
      if (nb > top.m && (force || nb > 2L * top.m)) {
        cut <- base::sort.int(buf.w, partial = nb - top.m + 1L)[nb - top.m + 1L]
        # Keep strict > cut plus enough == cut to reach exact top.m (preserve all ties at final prune)
        if (force) {
          keep <- buf.w >= cut
        } else {
          keep <- buf.w >= cut
          if (base::sum(keep) > 2L * top.m) {
            o <- base::order(buf.w, decreasing = TRUE)[base::seq_len(top.m)]
            keep <- base::logical(nb)
            keep[o] <- TRUE
          }
        }
        evicted <- buf.w[!keep]
        add_to_reservoir(evicted)
        buf.k <<- buf.k[keep]
        buf.w <<- buf.w[keep]
        floor.w <<- base::min(buf.w)
      }
    }

    stream.fns[[r]](function(from, to, weight) {
      ww <- base::as.numeric(weight)
      valid <- !base::is.na(ww)
      if (!base::any(valid)) return(base::invisible(NULL))
      from <- base::as.character(from)[valid]
      to <- base::as.character(to)[valid]
      ww <- ww[valid]
      if (symmetric) {
        sw <- from > to
        if (base::any(sw)) { tmp <- from[sw]; from[sw] <- to[sw]; to[sw] <- tmp }
      }
      n.seen <<- n.seen + base::length(ww)
      if (base::length(buf.w) >= top.m) {
        cand <- ww >= floor.w
        if (base::any(!cand)) add_to_reservoir(ww[!cand])
        if (!base::any(cand)) return(base::invisible(NULL))
        from <- from[cand]; to <- to[cand]; ww <- ww[cand]
      }
      kk <- base::paste(from, to, sep = "\r")
      buf.k <<- base::c(buf.k, kk)
      buf.w <<- base::c(buf.w, ww)
      if (base::length(buf.w) > 2L * top.m) prune_buffer(force = FALSE)
    })

    prune_buffer(force = TRUE)
    o <- base::order(buf.w, decreasing = TRUE)
    rep.top.keys[[r]] <- buf.k[o]
    rep.top.w[[r]] <- buf.w[o]
    rep.sketch[[r]] <- if (res.fill > 0L) base::sort.int(res.w[base::seq_len(res.fill)], method = "radix") else base::numeric(0)
    rep.n.seen[r] <- n.seen
    rep.n.below[r] <- n.below
  }

  n <- if (!base::is.null(n.total)) base::as.numeric(n.total) else base::max(rep.n.seen)
  n <- base::max(n, base::max(rep.n.seen))
  if (n < 2) base::stop("Streamed network has fewer than 2 candidate edges")

  union.keys <- base::unique(base::unlist(rep.top.keys, use.names = FALSE))
  if (base::length(union.keys) < 2L) {
    base::stop("Fewer than 2 edges retained across streamed replicates")
  }

  n.kept <- base::length(union.keys)
  top.m.eff <- base::min(top.m, base::as.integer(base::min(n, .Machine$integer.max)))
  X <- base::matrix(0, n.kept, n.rep)
  top.weights <- base::matrix(0, top.m.eff, n.rep)

  for (r in base::seq_len(n.rep)) {
    tw <- rep.top.w[[r]]
    m.top <- base::length(tw)
    if (m.top > 0L) {
      k.fill <- base::min(top.m.eff, m.top)
      top.weights[base::seq_len(k.fill), r] <- tw[base::seq_len(k.fill)]
      s.top <- base::rev(tw) # ascending
    } else {
      s.top <- base::numeric(0)
    }

    pos <- base::match(union.keys, rep.top.keys[[r]])
    in.top <- !base::is.na(pos)
    if (base::any(in.top)) {
      w.in <- tw[pos[in.top]]
      n.ge <- m.top - base::findInterval(w.in, s.top, left.open = TRUE)
      n.ge <- base::pmax(1, n.ge)
      X[in.top, r] <- n / n.ge - 1
    }

    # Optional Pass 2: fetch exact weights for edges in other replicates' top-M
    # and estimate tail rank from replicate r's empirical quantile sketch
    missing.idx <- base::which(!in.top)
    if (base::isTRUE(two.pass) && base::length(missing.idx) > 0L) {
      miss.keys <- union.keys[missing.idx]
      miss.w <- base::rep(NA_real_, base::length(miss.keys))
      stream.fns[[r]](function(from, to, weight) {
        f.v <- base::as.character(from)
        t.v <- base::as.character(to)
        if (symmetric) {
          sw <- f.v > t.v
          if (base::any(sw)) { tmp <- f.v[sw]; f.v[sw] <- t.v[sw]; t.v[sw] <- tmp }
        }
        kk <- base::paste(f.v, t.v, sep = "\r")
        p <- base::match(kk, miss.keys)
        hit <- !base::is.na(p)
        if (base::any(hit)) {
          ww <- base::as.numeric(weight)[hit]
          idx.m <- p[hit]
          old <- miss.w[idx.m]
          upd <- base::is.na(old) | (!base::is.na(ww) & ww > old)
          if (base::any(upd)) miss.w[idx.m[upd]] <<- ww[upd]
        }
      })
      found <- !base::is.na(miss.w)
      if (base::any(found)) {
        wf <- miss.w[found]
        sk <- rep.sketch[[r]]
        n.zero.implicit <- base::max(0, n - rep.n.seen[r])
        n.below.eff <- rep.n.below[r]
        if (base::length(sk) > 0L && n.below.eff > 0) {
          frac.ge <- 1 - base::findInterval(wf, sk, left.open = TRUE) / base::length(sk)
          n.ge.below <- n.below.eff * frac.ge
          n.ge <- m.top + base::ifelse(wf > 0, n.ge.below, n.ge.below + n.zero.implicit)
        } else {
          n.ge <- base::rep(n, base::length(wf))
        }
        n.ge <- base::pmin(n, base::pmax(m.top + 1, n.ge))
        X[missing.idx[found], r] <- n / n.ge - 1
      }
    }
  }

  # Replicate overlap check (top min(top.m, 20% of n))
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

  parts <- base::strsplit(union.keys, "\r", fixed = TRUE)
  edge.table <- tibble::tibble(
    from = base::vapply(parts, `[[`, base::character(1), 1L),
    to = base::vapply(parts, `[[`, base::character(1), 2L)
  )
  consensus.score <- base::rowMeans(base::log2(X + 1))

  res <- base::list(
    X = X, kept = base::seq_len(n.kept), idx = NULL, n = n, n.rep = n.rep,
    top.m = top.m.eff, top.weights = top.weights, symmetric = symmetric, dims = NULL,
    input.type = "streaming", edge.table = edge.table, edge.keys = union.keys,
    consensus.score = consensus.score,
    consensus.order = base::order(consensus.score, decreasing = TRUE),
    max.top.jaccard = max.jaccard
  )
  base::class(res) <- "noisyr_adjacency_edges"
  res
}

#' Streaming GRN adjacency noise thresholding for very large networks
#' @description Runs the full \code{\link{noisyr_adjacency}} concordance and
#' thresholding pipeline on streamed replicate sources via
#' \code{\link{prepare_adjacency_edges_streaming}}, keeping peak memory at
#' \eqn{O(\text{top.m} \cdot R)} instead of \eqn{O(G^2 \cdot R)}.
#' @param sources list of \code{>= 2} stream functions or edge-list file paths
#' @param top.m positive integer number of top edges retained per replicate;
#' automatically widened (4x) if the threshold approaches the boundary and
#' \code{adaptive = TRUE}
#' @param symmetric logical; undirected (\code{TRUE}) or directed (\code{FALSE})
#' @param n.total optional total candidate edge universe size \eqn{n}
#' @param full.adj optional full-data adjacency network to threshold at the
#' derived edge count \eqn{K}
#' @param sketch.size background reservoir quantile-sketch size; default 10000
#' @param two.pass logical; pass through to
#' \code{\link{prepare_adjacency_edges_streaming}}; default \code{TRUE}
#' @param adaptive logical; automatically widen \code{top.m} if the threshold
#' approaches the pre-filter boundary; default \code{TRUE}
#' @param window.frac sliding-window fraction of kept edges; default 0.02
#' @param n.step.fraction step size as fraction of window; default 0.05
#' @param similarity.measure \code{"concordance"} (default) or any metric in
#' \code{\link{get_methods_correlation_distance}}
#' @param method.chosen thresholding method; default \code{"Boxplot-IQR"}
#' @param similarity.threshold minimum reproducibility threshold; default 0.3
#' @param binsize log2 bin width; default 0.1
#' @param delta concordance tolerance in log2 tail score; default 1
#' @param null.adjust logical; chance-adjust concordance against the analytical
#' independent-ranking null rate; default \code{TRUE}
#' @param n.cores number of cores on unix-alikes; default 1
#' @param warn.overlap logical; warn when top-edge Jaccard > 0.98; default \code{TRUE}
#' @param seed optional integer seed for reservoir sketch sampling
#' @return A \code{noisyr_adjacency_result} list identical in structure to
#' \code{\link{noisyr_adjacency}}.
#' @seealso \code{\link{prepare_adjacency_edges_streaming}},
#' \code{\link{noisyr_adjacency}}, \code{\link{stream_dense_blocks}}
#' @export
#' @examples
#' set.seed(42)
#' true_idx <- sample(seq_len(25 * 25), 35)
#' reps <- lapply(1:3, function(r) {
#'   m <- matrix(stats::rlnorm(625, 0, 0.5), 25, 25,
#'               dimnames = list(paste0("G", 1:25), paste0("G", 1:25)))
#'   m[true_idx] <- m[true_idx] + 10 * stats::rlnorm(35, 0, 0.2)
#'   diag(m) <- 0
#'   m
#' })
#' streams <- lapply(reps, stream_dense_blocks, symmetric = FALSE, block.cols = 10)
#' res <- noisyr_adjacency_streaming(streams, top.m = 150, symmetric = FALSE, seed = 1)
#' res$n.edges
noisyr_adjacency_streaming <- function(
  sources,
  top.m = 50000L,
  symmetric = FALSE,
  n.total = NULL,
  full.adj = NULL,
  sketch.size = 10000L,
  two.pass = TRUE,
  adaptive = TRUE,
  window.frac = 0.02,
  n.step.fraction = 0.05,
  similarity.measure = "concordance",
  method.chosen = "Boxplot-IQR",
  similarity.threshold = 0.3,
  binsize = 0.1,
  delta = 1,
  null.adjust = TRUE,
  n.cores = 1L,
  warn.overlap = TRUE,
  seed = NULL
) {
  cur.top.m <- base::as.integer(top.m)
  repeat {
    edges <- prepare_adjacency_edges_streaming(
      sources, top.m = cur.top.m, symmetric = symmetric, n.total = n.total,
      sketch.size = sketch.size, two.pass = two.pass, seed = seed
    )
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
    if (!base::isTRUE(adaptive) || edges$top.m >= edges$n ||
        base::max(out$n.ge) <= edges$top.m / 2 ||
        edges$top.m >= base::nrow(X)) {
      break
    }
    cur.top.m <- base::as.integer(base::min(4 * edges$top.m, edges$n))
    base::message("  streaming threshold near top.m boundary, retrying with top.m = ", cur.top.m)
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

#' Regulator-level reproducibility diagnostic across replicate GRNs
#' @description Evaluates per-regulator reproducibility in \eqn{O(G \cdot R)} by
#' comparing each regulator's target-weight vector (row) across replicate
#' adjacency matrices. Complements edge-level thresholding
#' (\code{\link{noisyr_adjacency}}) by identifying regulators whose inferred
#' regulons are consistent versus noisy across disjoint cell folds.
#' @param adj.list list of \code{>= 2} dense or sparse replicate adjacency
#' matrices (regulators x targets, identical dimensions) or a
#' \code{noisyr_grn_replicates} object from \code{\link{infer_grn_replicates}}
#' @param method pairwise vector similarity metric: \code{"pearson"} (default),
#' \code{"spearman"}, or \code{"cosine"}
#' @param similarity.threshold threshold used to flag \code{reproducible = TRUE};
#' default 0.3
#' @return A \code{\link[tibble]{tibble}} with one row per regulator containing
#' \code{regulator}, \code{mean_similarity}, \code{min_similarity},
#' \code{max_similarity}, \code{mean_nonzero_targets}, \code{mean_weight_sum},
#' and \code{reproducible}.
#' @seealso \code{\link{noisyr_adjacency}}, \code{\link{infer_grn_replicates}}
#' @export
#' @examples
#' set.seed(1)
#' reps <- lapply(1:3, function(r) {
#'   m <- matrix(stats::rexp(10 * 30), 10, 30,
#'               dimnames = list(paste0("TF", 1:10), paste0("G", 1:30)))
#'   m[1:3, 1:5] <- m[1:3, 1:5] + 15
#'   m
#' })
#' calculate_regulator_reproducibility(reps)
calculate_regulator_reproducibility <- function(
  adj.list,
  method = c("pearson", "spearman", "cosine"),
  similarity.threshold = 0.3
) {
  method <- base::match.arg(method)
  if (base::inherits(adj.list, "noisyr_grn_replicates")) {
    adj.list <- adj.list$adj.list
  }
  if (!base::is.list(adj.list) || base::length(adj.list) < 2L) {
    base::stop("adj.list must be a list of at least 2 replicate adjacency matrices")
  }
  n.rep <- base::length(adj.list)
  first <- adj.list[[1L]]
  dims <- base::dim(first)
  if (base::is.null(dims) || base::length(dims) != 2L) {
    base::stop("adj.list elements must be 2D dense or sparse adjacency matrices")
  }
  nr <- dims[1L]
  nc <- dims[2L]
  for (r in base::seq_len(n.rep)) {
    if (!base::identical(base::dim(adj.list[[r]]), dims)) {
      base::stop("All adjacency matrices must have identical dimensions")
    }
  }
  reg.names <- if (!base::is.null(base::rownames(first))) base::rownames(first) else base::as.character(base::seq_len(nr))

  mean.sim <- base::rep(NA_real_, nr)
  min.sim <- base::rep(NA_real_, nr)
  max.sim <- base::rep(NA_real_, nr)
  mean.nz <- base::numeric(nr)
  mean.wsum <- base::numeric(nr)

  # Pre-extract row vectors cleanly (supports both base matrix and sparseMatrix)
  for (i in base::seq_len(nr)) {
    mat.i <- base::matrix(0, nrow = nc, ncol = n.rep)
    nz.acc <- 0
    ws.acc <- 0
    for (r in base::seq_len(n.rep)) {
      v <- base::as.numeric(adj.list[[r]][i, ])
      v[base::is.na(v)] <- 0
      mat.i[, r] <- v
      nz.acc <- nz.acc + base::sum(v > 0)
      ws.acc <- ws.acc + base::sum(v)
    }
    mean.nz[i] <- nz.acc / n.rep
    mean.wsum[i] <- ws.acc / n.rep

    if (method == "cosine") {
      norms <- base::sqrt(base::colSums(mat.i * mat.i))
      valid <- norms > 0
      if (base::sum(valid) >= 2L) {
        unit <- base::sweep(mat.i[, valid, drop = FALSE], 2L, norms[valid], "/")
        cmat <- base::crossprod(unit)
        vals <- cmat[base::upper.tri(cmat)]
        mean.sim[i] <- base::mean(vals)
        min.sim[i] <- base::min(vals)
        max.sim[i] <- base::max(vals)
      }
    } else {
      cmat <- base::suppressWarnings(stats::cor(mat.i, method = method))
      vals <- cmat[base::upper.tri(cmat)]
      vals <- vals[!base::is.na(vals)]
      if (base::length(vals) > 0L) {
        mean.sim[i] <- base::mean(vals)
        min.sim[i] <- base::min(vals)
        max.sim[i] <- base::max(vals)
      }
    }
  }

  tibble::tibble(
    regulator = reg.names,
    mean_similarity = mean.sim,
    min_similarity = min.sim,
    max_similarity = max.sim,
    mean_nonzero_targets = mean.nz,
    mean_weight_sum = mean.wsum,
    reproducible = !base::is.na(mean.sim) & (mean.sim >= similarity.threshold)
  )
}
