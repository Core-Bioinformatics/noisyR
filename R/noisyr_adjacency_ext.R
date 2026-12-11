#' Infer replicate GRNs on disjoint or donor-grouped observation folds
#' @description Partitions an expression matrix into \code{n.rep} disjoint
#' observation folds via \code{\link{split_cells_for_grn}} (supporting whole-donor
#' or spatial-block \code{groups} as well as cell-type \code{strata}), optionally
#' runs a leak-free \code{preprocess.fn} strictly inside each fold, executes
#' \code{infer.fn} with deterministic per-fold RNG streams (identical across serial
#' and parallel execution), and optionally infers the full-data network.
#' @param expr 2D numeric expression matrix, \code{data.frame}, or sparse
#' \code{Matrix} (cells x genes when \code{by = "rows"}, or genes x cells when
#' \code{by = "cols"})
#' @param infer.fn function accepting a subset of \code{expr} (after optional
#' \code{preprocess.fn}) as its first argument and returning a weighted adjacency
#' network (dense matrix, sparse \code{Matrix}, or edge-list \code{data.frame})
#' @param n.rep number of disjoint folds (>= 2); default 5
#' @param by whether observations to split are \code{"rows"} or \code{"cols"}
#' @param strata optional stratification vector (e.g. cell types) passed to
#' \code{\link{split_cells_for_grn}}
#' @param groups optional grouping vector (e.g. donor, sample, or spatial tissue
#' block) kept strictly intact inside folds via \code{\link{split_cells_for_grn}}
#' @param preprocess.fn optional function \code{function(sub.expr)} applied
#' independently inside each fold (and on full data when \code{include.full = TRUE})
#' to prevent cross-fold preprocessing leakage (e.g. normalisation, scaling, HVG selection)
#' @param seed optional integer seed controlling both fold splitting and deterministic
#' per-fold RNG streams (restores caller RNG state on exit)
#' @param include.full logical; if \code{TRUE} (default), also runs \code{infer.fn}
#' on the full dataset and stores it in \code{full.adj}
#' @param n.cores number of cores for running fold inference in parallel on
#' unix-alikes; default 1
#' @param ... additional arguments forwarded to \code{infer.fn}
#' @return A list of class \code{noisyr_grn_replicates} with \code{adj.list},
#' \code{full.adj}, \code{folds}, \code{n.rep}, \code{by}, \code{groups},
#' \code{strata}, and \code{seed}.
#' @seealso \code{\link{split_cells_for_grn}}, \code{\link{noisyr_adjacency}},
#' \code{\link{calculate_regulator_reproducibility}}
#' @export
#' @examples
#' set.seed(1)
#' expr <- matrix(stats::rnorm(100 * 15), nrow = 100, ncol = 15,
#'                dimnames = list(paste0("c", 1:100), paste0("G", 1:15)))
#' infer_cor <- function(x) { m <- stats::cor(x); diag(m) <- 0; m }
#' reps <- infer_grn_replicates(expr, infer_cor, n.rep = 3, seed = 42)
#' length(reps$adj.list)
infer_grn_replicates <- function(
  expr,
  infer.fn,
  n.rep = 5L,
  by = c("rows", "cols"),
  strata = NULL,
  groups = NULL,
  preprocess.fn = NULL,
  seed = NULL,
  include.full = TRUE,
  n.cores = 1L,
  ...
) {
  by <- base::match.arg(by)
  if (!base::is.function(infer.fn)) {
    base::stop("infer.fn must be a function")
  }
  if (!base::is.null(preprocess.fn) && !base::is.function(preprocess.fn)) {
    base::stop("preprocess.fn must be NULL or a function")
  }

  has.seed <- base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has.seed) old.seed <- base::get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (!base::is.null(seed)) {
    base::on.exit({
      if (has.seed) base::assign(".Random.seed", old.seed, envir = .GlobalEnv)
      else if (base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        base::rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
  }

  folds <- split_cells_for_grn(
    expr, n.rep = n.rep, by = by, strata = strata, groups = groups, seed = seed
  )
  n.folds <- base::length(folds)
  fold.seeds <- if (!base::is.null(seed)) base::as.integer(seed) + base::seq_len(n.folds) * 10007L else base::rep(NA_integer_, n.folds)

  run_fold <- function(f.idx) {
    if (!base::is.na(fold.seeds[f.idx])) {
      base::set.seed(fold.seeds[f.idx])
    }
    idx <- folds[[f.idx]]
    sub.expr <- if (by == "rows") expr[idx, , drop = FALSE] else expr[, idx, drop = FALSE]
    if (!base::is.null(preprocess.fn)) {
      sub.expr <- preprocess.fn(sub.expr)
    }
    infer.fn(sub.expr, ...)
  }

  if (n.cores > 1L && .Platform$OS.type == "unix") {
    avail <- parallel::detectCores()
    nc <- if (!base::is.na(avail) && avail >= 1L) base::min(base::as.integer(n.cores), avail, n.folds) else base::as.integer(n.cores)
    adj.list <- parallel::mclapply(base::seq_len(n.folds), run_fold, mc.cores = nc, mc.set.seed = FALSE)
    failed <- base::vapply(adj.list, function(el) base::is.null(el) || base::inherits(el, "try-error"), base::logical(1))
    if (base::any(failed)) {
      bad <- adj.list[[base::which(failed)[1L]]]
      msg <- if (base::is.null(bad)) "parallel worker terminated unexpectedly (returned NULL)" else base::as.character(bad)
      base::stop("Replicate GRN inference failed: ", msg)
    }
  } else {
    adj.list <- base::lapply(base::seq_len(n.folds), run_fold)
  }

  full.adj <- NULL
  if (base::isTRUE(include.full)) {
    if (!base::is.null(seed)) base::set.seed(base::as.integer(seed))
    full.in <- if (!base::is.null(preprocess.fn)) preprocess.fn(expr) else expr
    full.adj <- infer.fn(full.in, ...)
  }

  res <- base::list(
    adj.list = adj.list,
    full.adj = full.adj,
    folds = folds,
    n.rep = n.folds,
    by = by,
    has.groups = !base::is.null(groups),
    has.strata = !base::is.null(strata),
    seed = seed
  )
  base::class(res) <- "noisyr_grn_replicates"
  res
}

# Resolve column indices for external GRN edge-list schemas
.resolve_grn_columns <- function(hdr.cols, tool = "auto") {
  tool <- base::tolower(tool)
  if (tool %in% c("grnboost2", "pyscenic")) {
    i_from <- base::match(TRUE, hdr.cols %in% c("tf", "regulator", "from", "source"), nomatch = 1L)
    i_to <- base::match(TRUE, hdr.cols %in% c("target", "to", "gene"), nomatch = 2L)
    i_w <- base::match(TRUE, hdr.cols %in% c("importance", "weight", "score"), nomatch = 3L)
  } else if (tool == "celloracle") {
    i_from <- base::match(TRUE, hdr.cols %in% c("source", "tf", "from"), nomatch = 1L)
    i_to <- base::match(TRUE, hdr.cols %in% c("target", "to"), nomatch = 2L)
    i_w <- base::match(TRUE, hdr.cols %in% c("coef_mean", "coef_abs", "weight", "score"), nomatch = 3L)
  } else if (tool == "scenicplus") {
    i_from <- base::match(TRUE, hdr.cols %in% c("tf", "regulator", "source", "from"), nomatch = 1L)
    i_to <- base::match(TRUE, hdr.cols %in% c("gene", "target", "to"), nomatch = 2L)
    i_w <- base::match(TRUE, hdr.cols %in% c("importance_x_rho", "tf2g_importance", "rho", "importance", "weight", "score"), nomatch = 3L)
  } else if (tool == "linger") {
    i_from <- base::match(TRUE, hdr.cols %in% c("tf", "regulator", "source", "from"), nomatch = 1L)
    i_to <- base::match(TRUE, hdr.cols %in% c("target", "gene", "to"), nomatch = 2L)
    i_w <- base::match(TRUE, hdr.cols %in% c("score", "weight", "importance", "value"), nomatch = 3L)
  } else {
    i_from <- base::match(TRUE, hdr.cols %in% c("from", "source", "tf", "regulator", "gene1"), nomatch = 1L)
    i_to <- base::match(TRUE, hdr.cols %in% c("to", "target", "gene", "gene2"), nomatch = 2L)
    i_w <- base::match(TRUE, hdr.cols %in% c("weight", "importance", "coef_mean", "importance_x_rho", "tf2g_importance", "score", "value", "w"), nomatch = 3L)
  }
  base::list(from = i_from, to = i_to, weight = i_w)
}

#' Read GRN edge lists from standard 2026-2027 inference tools
#' @description Imports edge lists from GRNBoost2 / pySCENIC, SCENIC+, CellOracle,
#' LINGER, or generic delimited / gzipped / Parquet files into a canonical
#' \code{tibble(from, to, weight)} (or returns a bounded-memory chunk-stream
#' function when \code{stream = TRUE}). Preserves literal gene names such as
#' \code{"NA"}, \code{"T"}, and \code{"F"} and preserves signed weights.
#' @param path path to a \code{.csv}, \code{.tsv}, \code{.txt}, \code{.gz}, or
#' \code{.parquet} file (Parquet requires the optional \pkg{arrow} package)
#' @param tool source schema hint: \code{"auto"} (default), \code{"grnboost2"},
#' \code{"pyscenic"}, \code{"scenicplus"}, \code{"celloracle"}, \code{"linger"},
#' or \code{"generic"}
#' @param sep optional delimiter override; auto-detected from extension if \code{NULL}
#' @param stream logical; if \code{TRUE}, return a chunk-iterator function compatible
#' with \code{\link{noisyr_adjacency_streaming}} instead of reading the full file into RAM
#' @param symmetric logical; canonicalise undirected endpoints when \code{stream = TRUE}
#' @param chunk.rows lines per chunk when \code{stream = TRUE}; default \code{200000L}
#' @return A \code{tibble} with columns \code{from}, \code{to}, \code{weight}, or a
#' stream function \code{function(callback)} when \code{stream = TRUE}.
#' @seealso \code{\link{noisyr_adjacency}}, \code{\link{noisyr_adjacency_streaming}}
#' @export
read_grn_edges <- function(
  path,
  tool = c("auto", "grnboost2", "pyscenic", "scenicplus", "celloracle", "linger", "generic"),
  sep = NULL,
  stream = FALSE,
  symmetric = FALSE,
  chunk.rows = 200000L
) {
  tool <- base::match.arg(tool)
  if (!base::is.character(path) || base::length(path) != 1L || !base::file.exists(path)) {
    base::stop("GRN edge-list file does not exist: ", base::paste(path, collapse = ", "))
  }
  is.parquet <- base::grepl("\\.parquet$", path, ignore.case = TRUE)
  if (is.parquet) {
    if (!base::requireNamespace("arrow", quietly = TRUE)) {
      base::stop("Package 'arrow' is required to read Parquet GRN edge lists")
    }
    if (base::isTRUE(stream)) {
      return(function(callback) {
        df <- base::as.data.frame(arrow::read_parquet(path))
        cols <- .resolve_grn_columns(base::tolower(base::names(df)), tool = tool)
        from <- base::as.character(df[[cols$from]])
        to <- base::as.character(df[[cols$to]])
        ww <- base::as.numeric(df[[cols$weight]])
        keep <- !base::is.na(from) & !base::is.na(to) & base::nzchar(from) & base::nzchar(to) &
          base::is.finite(ww) & (from != to)
        if (base::any(keep)) {
          from <- from[keep]; to <- to[keep]; ww <- ww[keep]
          if (symmetric) {
            sw <- from > to
            if (base::any(sw)) { tmp <- from[sw]; from[sw] <- to[sw]; to[sw] <- tmp }
          }
          callback(from, to, ww)
        }
        base::invisible(NULL)
      })
    }
    df <- base::as.data.frame(arrow::read_parquet(path))
    cols <- .resolve_grn_columns(base::tolower(base::names(df)), tool = tool)
    from <- base::as.character(df[[cols$from]])
    to <- base::as.character(df[[cols$to]])
    ww <- base::as.numeric(df[[cols$weight]])
    keep <- !base::is.na(from) & !base::is.na(to) & base::nzchar(from) & base::nzchar(to) &
      base::is.finite(ww) & (from != to)
    return(tibble::tibble(from = from[keep], to = to[keep], weight = ww[keep]))
  }

  st <- .stream_edgelist_file(path, symmetric = symmetric, chunk.rows = chunk.rows, sep = sep, tool = tool)
  if (base::isTRUE(stream)) {
    return(st)
  }
  chunks <- base::list()
  st(function(from, to, weight) {
    chunks[[base::length(chunks) + 1L]] <<- tibble::tibble(from = from, to = to, weight = weight)
  })
  if (base::length(chunks) == 0L) {
    return(tibble::tibble(from = base::character(0), to = base::character(0), weight = base::numeric(0)))
  }
  dplyr::bind_rows(chunks)
}

#' Create a column-block edge stream over a dense adjacency matrix
#' @description Wraps a numeric adjacency matrix into a zero-copy chunk iterator
#' compatible with \code{\link{prepare_adjacency_edges_streaming}} and
#' \code{\link{noisyr_adjacency_streaming}}.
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
  if (symmetric && base::nrow(mat) != base::ncol(mat)) {
    base::stop("symmetric = TRUE requires a square matrix")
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

# Internal helper: stream a plain or gzipped CSV/TSV edge-list file in bounded chunks
# without type-guessing corruption (preserves literal gene IDs "NA", "T", "F")
.stream_edgelist_file <- function(path, symmetric = FALSE, chunk.rows = 200000L, sep = NULL, tool = "auto") {
  if (!base::file.exists(path)) {
    base::stop("Edge-list file does not exist: ", path)
  }
  if (base::is.null(sep)) {
    sep <- if (base::grepl("\\.(tsv|txt)(\\.gz)?$", path, ignore.case = TRUE)) "\t" else ","
  }
  chunk.rows <- base::max(1000L, base::as.integer(chunk.rows))
  function(callback) {
    con <- base::gzfile(path, open = "rt")
    base::on.exit(base::close(con), add = TRUE)
    hdr <- base::readLines(con, n = 1L, warn = FALSE)
    if (base::length(hdr) == 0L) return(base::invisible(NULL))
    hdr.cols <- base::tolower(base::trimws(base::gsub('^"|"$', "", base::strsplit(hdr, sep, fixed = TRUE)[[1L]])))
    known.hdr <- c("from", "source", "tf", "regulator", "gene1", "to", "target", "gene",
                   "gene2", "weight", "importance", "score", "value", "w",
                   "coef_mean", "coef_abs", "importance_x_rho", "tf2g_importance", "rho")
    has.header <- base::any(hdr.cols %in% known.hdr)
    if (has.header) {
      cols <- .resolve_grn_columns(hdr.cols, tool = tool)
      i_from <- cols$from; i_to <- cols$to; i_w <- cols$weight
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
      lines <- lines[base::nzchar(lines)]
      if (base::length(lines) == 0L) next
      df <- utils::read.table(
        text = lines, sep = sep, header = FALSE,
        colClasses = "character", na.strings = base::character(0),
        stringsAsFactors = FALSE, comment.char = "", quote = "\""
      )
      if (base::ncol(df) < 3L) {
        base::stop("Edge-list file must have at least 3 columns: ", path)
      }
      from <- df[[i_from]]
      to <- df[[i_to]]
      ww <- base::suppressWarnings(base::as.numeric(df[[i_w]]))
      keep <- base::nzchar(from) & base::nzchar(to) & base::is.finite(ww) & (from != to)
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

#' Streaming tie-aware preparation of replicate GRN edge scores
#' @description Bounded-memory alternative to \code{\link{prepare_adjacency_edges}}
#' designed for very large networks (e.g. 20k x 20k genes, 40M–400M edges).
#' Tracks exact boundary-tie multiplicity across the entire stream so tied
#' background weights are never artificially promoted to strong ranks, filters
#' inactive/zero weights and self-loops consistently, supports gzipped CSV/TSV
#' and Parquet edge-list paths, and preserves exact single-pass parity under
#' \code{similarity.measure = "topset"}.
#' @param sources list of \code{>= 2} replicate sources (chunk-iterator functions
#' or CSV/TSV/gz/Parquet file paths)
#' @param top.m positive integer number of top active edges retained per
#' replicate; default \code{50000L}
#' @param symmetric logical; \code{TRUE} for undirected, \code{FALSE} for directed
#' @param n.total optional total candidate edge universe size \eqn{n}
#' @param sketch.size background reservoir quantile-sketch size; default \code{10000L}
#' @param two.pass logical; if \code{TRUE}, performs a second bounded pass to
#' score edges present only in another replicate's top-\code{top.m} (unnecessary
#' for \code{similarity.measure = "topset"}, where single-pass \code{FALSE} is
#' mathematically exact for all \eqn{K \le \text{top.m} / 2^{\delta}}); default \code{FALSE}
#' @param chunk.rows lines per chunk for file sources; default \code{200000L}
#' @param weight.mode weight ranking and sign handling: \code{"magnitude"}
#' (default), \code{"signed"}, or \code{"positive"}
#' @param tool optional external tool schema passed to \code{\link{read_grn_edges}}
#' for file paths; default \code{"auto"}
#' @param seed optional integer seed for reservoir sampling (restores RNG state)
#' @return A \code{noisyr_adjacency_edges} object compatible with
#' \code{\link{calculate_edge_topset}}, \code{\link{calculate_edge_concordance}},
#' \code{\link{adjacency_edges_from_curves}}, and
#' \code{\link{noisyr_adjacency_streaming}}.
#' @seealso \code{\link{stream_dense_blocks}}, \code{\link{read_grn_edges}},
#' \code{\link{noisyr_adjacency_streaming}}
#' @export
prepare_adjacency_edges_streaming <- function(
  sources,
  top.m = 50000L,
  symmetric = FALSE,
  n.total = NULL,
  sketch.size = 10000L,
  two.pass = FALSE,
  chunk.rows = 200000L,
  weight.mode = c("magnitude", "signed", "positive"),
  tool = "auto",
  seed = NULL
) {
  weight.mode <- base::match.arg(weight.mode)
  if (!base::is.list(sources) || base::length(sources) < 2L) {
    base::stop("sources must be a list of at least 2 stream functions or file paths")
  }
  top.m <- base::as.integer(top.m)
  if (base::is.na(top.m) || top.m < 2L) base::stop("top.m must be an integer >= 2")
  sketch.size <- base::max(100L, base::as.integer(sketch.size))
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

  n.rep <- base::length(sources)
  stream.fns <- base::lapply(sources, function(src) {
    if (base::is.function(src)) return(src)
    if (base::is.character(src) && base::length(src) == 1L) {
      return(read_grn_edges(src, tool = tool, stream = TRUE, symmetric = symmetric, chunk.rows = chunk.rows))
    }
    base::stop("Each element of sources must be a stream function or a single file path")
  })

  rep.top.keys <- base::vector("list", n.rep)
  rep.top.mag <- base::vector("list", n.rep)
  rep.top.sgn <- base::vector("list", n.rep)
  rep.floor <- base::numeric(n.rep)
  rep.evicted.at.floor <- base::numeric(n.rep)
  rep.sketch <- base::vector("list", n.rep)
  rep.n.seen <- base::numeric(n.rep)
  rep.n.active <- base::numeric(n.rep)
  rep.n.below <- base::numeric(n.rep)

  for (r in base::seq_len(n.rep)) {
    buf.k <- base::character(0)
    buf.m <- base::numeric(0)
    buf.s <- base::integer(0)
    floor.w <- 0
    has.floor <- FALSE
    evicted.at.floor <- 0
    n.seen <- 0
    n.active <- 0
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
      nb <- base::length(buf.m)
      if (nb == 0L) return(base::invisible(NULL))
      if (base::anyDuplicated(buf.k)) {
        o <- base::order(buf.m, decreasing = TRUE)
        buf.k <<- buf.k[o]; buf.m <<- buf.m[o]; buf.s <<- buf.s[o]
        u <- !base::duplicated(buf.k)
        n.dup <- nb - base::sum(u)
        n.seen <<- base::max(0, n.seen - n.dup)
        n.active <<- base::max(0, n.active - n.dup)
        buf.k <<- buf.k[u]; buf.m <<- buf.m[u]; buf.s <<- buf.s[u]
        nb <- base::length(buf.m)
      }
      if (nb > top.m && (force || nb > 2L * top.m)) {
        cut <- base::sort.int(buf.m, partial = nb - top.m + 1L)[nb - top.m + 1L]
        # Reset evicted.at.floor if floor strictly increases
        if (!has.floor || cut > floor.w) {
          evicted.at.floor <<- 0
        }
        gt <- buf.m > cut
        eq <- buf.m == cut
        n.gt <- base::sum(gt)
        n.eq <- base::sum(eq)
        if (n.gt + n.eq <= 2L * top.m && force) {
          # Keep all ties at boundary when size is manageable
          keep <- gt | eq
        } else if (n.gt >= top.m) {
          keep <- gt
        } else {
          # Keep all strictly > cut, plus deterministic lexicographic first (top.m - n.gt) of ties
          need <- top.m - n.gt
          eq.idx <- base::which(eq)
          eq.ord <- eq.idx[base::order(buf.k[eq.idx])]
          keep <- gt
          keep[eq.ord[base::seq_len(base::min(need, n.eq))]] <- TRUE
        }
        evicted <- buf.m[!keep]
        evicted.at.floor <<- evicted.at.floor + base::sum(evicted == cut)
        add_to_reservoir(evicted)
        buf.k <<- buf.k[keep]
        buf.m <<- buf.m[keep]
        buf.s <<- buf.s[keep]
        floor.w <<- cut
        has.floor <<- TRUE
      }
    }

    stream.fns[[r]](function(from, to, weight) {
      f.v <- base::as.character(from)
      t.v <- base::as.character(to)
      w.raw <- base::as.numeric(weight)
      valid <- !base::is.na(f.v) & !base::is.na(t.v) & base::nzchar(f.v) & base::nzchar(t.v) &
        base::is.finite(w.raw) & (f.v != t.v)
      if (!base::any(valid)) return(base::invisible(NULL))
      f.v <- f.v[valid]; t.v <- t.v[valid]; w.raw <- w.raw[valid]
      if (symmetric) {
        sw <- f.v > t.v
        if (base::any(sw)) { tmp <- f.v[sw]; f.v[sw] <- t.v[sw]; t.v[sw] <- tmp }
      }
      n.seen <<- n.seen + base::length(w.raw)
      ss <- .score_and_sign(w.raw, weight.mode)
      act <- ss$mag > 0
      if (!base::any(act)) return(base::invisible(NULL))
      f.v <- f.v[act]; t.v <- t.v[act]; mm <- ss$mag[act]; sg <- ss$sign[act]
      n.active <<- n.active + base::length(mm)

      if (has.floor) {
        below <- mm < floor.w
        if (base::any(below)) add_to_reservoir(mm[below])
        at.fl <- mm == floor.w
        if (base::any(at.fl)) {
          # Already full at floor.w: count boundary ties accurately without bloating buffer
          evicted.at.floor <<- evicted.at.floor + base::sum(at.fl)
          add_to_reservoir(mm[at.fl])
        }
        cand <- mm > floor.w
        if (!base::any(cand)) return(base::invisible(NULL))
        f.v <- f.v[cand]; t.v <- t.v[cand]; mm <- mm[cand]; sg <- sg[cand]
      }
      kk <- base::paste(f.v, t.v, sep = "\r")
      buf.k <<- base::c(buf.k, kk)
      buf.m <<- base::c(buf.m, mm)
      buf.s <<- base::c(buf.s, sg)
      if (base::length(buf.m) > 2L * top.m) prune_buffer(force = FALSE)
    })

    prune_buffer(force = TRUE)
    o <- base::order(buf.m, decreasing = TRUE)
    rep.top.keys[[r]] <- buf.k[o]
    rep.top.mag[[r]] <- buf.m[o]
    rep.top.sgn[[r]] <- buf.s[o]
    rep.floor[r] <- if (has.floor) floor.w else NA_real_
    rep.evicted.at.floor[r] <- evicted.at.floor
    rep.sketch[[r]] <- if (res.fill > 0L) base::sort.int(res.w[base::seq_len(res.fill)], method = "radix") else base::numeric(0)
    rep.n.seen[r] <- n.seen
    rep.n.active[r] <- n.active
    rep.n.below[r] <- n.below
  }

  n <- if (!base::is.null(n.total)) base::as.double(n.total) else base::max(rep.n.seen)
  n <- base::max(n, base::max(rep.n.active))
  if (n < 2) base::stop("Streamed network has fewer than 2 candidate edges")

  union.keys <- base::unique(base::unlist(rep.top.keys, use.names = FALSE))
  n.kept <- base::length(union.keys)
  top.m.eff <- base::min(top.m, base::as.integer(base::min(n, .Machine$integer.max)))

  X <- base::matrix(0, n.kept, n.rep)
  ranks <- base::matrix(Inf, n.kept, n.rep)
  signs <- base::matrix(0L, n.kept, n.rep)
  top.weights <- base::matrix(0, top.m.eff, n.rep)

  for (r in base::seq_len(n.rep)) {
    tm <- rep.top.mag[[r]]
    m.top <- base::length(tm)
    if (m.top > 0L && n.kept > 0L) {
      k.fill <- base::min(top.m.eff, m.top)
      top.weights[base::seq_len(k.fill), r] <- tm[base::seq_len(k.fill)]
      s.top <- base::rev(tm)
      pos <- base::match(union.keys, rep.top.keys[[r]])
      in.top <- !base::is.na(pos)
      if (base::any(in.top)) {
        m.in <- tm[pos[in.top]]
        n.ge <- m.top - base::findInterval(m.in, s.top, left.open = TRUE)
        # Add exact evicted tie multiplicity for edges tied at floor.w (prevents tie promotion!)
        if (base::is.finite(rep.floor[r]) && rep.evicted.at.floor[r] > 0) {
          at.fl <- m.in == rep.floor[r]
          if (base::any(at.fl)) n.ge[at.fl] <- n.ge[at.fl] + rep.evicted.at.floor[r]
        }
        n.ge <- base::pmin(n, base::pmax(1, n.ge))
        ranks[in.top, r] <- n.ge
        X[in.top, r] <- n / n.ge - 1
        signs[in.top, r] <- rep.top.sgn[[r]][pos[in.top]]
      }
    } else {
      in.top <- base::rep(FALSE, n.kept)
    }

    missing.idx <- base::which(!in.top)
    if (base::isTRUE(two.pass) && base::length(missing.idx) > 0L && rep.n.active[r] > 0) {
      miss.keys <- union.keys[missing.idx]
      miss.m <- base::rep(NA_real_, base::length(miss.keys))
      miss.s <- base::integer(base::length(miss.keys))
      stream.fns[[r]](function(from, to, weight) {
        f.v <- base::as.character(from)
        t.v <- base::as.character(to)
        w.raw <- base::as.numeric(weight)
        valid <- !base::is.na(f.v) & !base::is.na(t.v) & base::nzchar(f.v) & base::nzchar(t.v) &
          base::is.finite(w.raw) & (f.v != t.v)
        if (!base::any(valid)) return(base::invisible(NULL))
        f.v <- f.v[valid]; t.v <- t.v[valid]; w.raw <- w.raw[valid]
        if (symmetric) {
          sw <- f.v > t.v
          if (base::any(sw)) { tmp <- f.v[sw]; f.v[sw] <- t.v[sw]; t.v[sw] <- tmp }
        }
        kk <- base::paste(f.v, t.v, sep = "\r")
        p <- base::match(kk, miss.keys)
        hit <- !base::is.na(p)
        if (base::any(hit)) {
          dd <- .dedup_edges_by_magnitude(p[hit], w.raw[hit], weight.mode)
          idx.m <- dd$keys
          act <- dd$mag > 0
          if (base::any(act)) {
            idx.m <- idx.m[act]; mm <- dd$mag[act]; sg <- dd$sign[act]
            old <- miss.m[idx.m]
            upd <- base::is.na(old) | (mm > old)
            if (base::any(upd)) {
              miss.m[idx.m[upd]] <<- mm[upd]
              miss.s[idx.m[upd]] <<- sg[upd]
            }
          }
        }
      })
      found <- !base::is.na(miss.m) & (miss.m > 0)
      if (base::any(found)) {
        wf <- miss.m[found]
        sk <- rep.sketch[[r]]
        n.below.eff <- rep.n.below[r]
        if (base::length(sk) > 0L && n.below.eff > 0) {
          frac.ge <- 1 - base::findInterval(wf, sk, left.open = TRUE) / base::length(sk)
          n.ge <- m.top + n.below.eff * frac.ge
        } else {
          n.ge <- base::rep(n, base::length(wf))
        }
        n.ge <- base::pmin(n, base::pmax(m.top + 1, n.ge))
        ranks[missing.idx[found], r] <- n.ge
        X[missing.idx[found], r] <- n / n.ge - 1
        signs[missing.idx[found], r] <- miss.s[found]
      }
    }
  }

  max.jaccard <- .compute_top_jaccard(ranks, n, top.m.eff, n.rep)

  if (n.kept == 0L) {
    edge.table <- tibble::tibble(from = base::character(0), to = base::character(0))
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
    X = X, ranks = ranks, signs = signs, active.counts = rep.n.active,
    kept = base::seq_len(n.kept), idx = NULL, n = n, n.rep = n.rep,
    top.m = top.m.eff, top.weights = top.weights, symmetric = symmetric,
    weight.mode = weight.mode, dims = NULL, rownames = NULL, colnames = NULL,
    input.type = "streaming", edge.table = edge.table, edge.keys = union.keys,
    consensus.score = consensus.score,
    consensus.sign = consensus.sign,
    consensus.order = if (n.kept > 0L) base::order(consensus.score, decreasing = TRUE) else base::integer(0),
    max.top.jaccard = max.jaccard
  )
  base::class(res) <- "noisyr_adjacency_edges"
  res
}

#' Streaming GRN adjacency noise thresholding for very large networks
#' @description Runs the full \code{\link{noisyr_adjacency}} pipeline on streamed
#' replicate sources via \code{\link{prepare_adjacency_edges_streaming}}. Under the
#' default \code{similarity.measure = "topset"} with \code{two.pass = FALSE},
#' single-pass streaming is mathematically identical to full-matrix computation
#' for every \eqn{K \le \text{top.m} / 2^{\delta}} while bounding peak memory to
#' the union of per-replicate top-\code{top.m} sets.
#' @param sources list of \code{>= 2} stream functions or edge-list file paths
#' @param top.m positive integer number of top active edges retained per replicate;
#' automatically widened (4x) when \code{adaptive = TRUE}
#' @param symmetric logical; undirected (\code{TRUE}) or directed (\code{FALSE})
#' @param n.total optional total candidate edge universe size \eqn{n}
#' @param full.adj optional full-data adjacency network to threshold at \eqn{K}
#' @param sketch.size background reservoir quantile-sketch size; default 10000
#' @param two.pass logical; default \code{FALSE} (exact for \code{"topset"}; set
#' \code{TRUE} if using legacy sliding-window \code{"concordance"})
#' @param adaptive logical; automatically widen \code{top.m} if the threshold
#' approaches the boundary; default \code{TRUE}
#' @param window.frac sliding-window fraction (legacy methods only); default 0.02
#' @param n.step.fraction step size fraction (legacy methods only); default 0.05
#' @param similarity.measure \code{"topset"} (default), \code{"concordance"}, or
#' any metric in \code{\link{get_methods_correlation_distance}}
#' @param method.chosen thresholding method (legacy methods only); default \code{"Boxplot-IQR"}
#' @param similarity.threshold minimum excess reproducibility threshold (numeric or
#' \code{"auto"}); default 0.3
#' @param binsize log2 bin width (legacy Boxplot methods); default 0.1
#' @param delta log2 rank tolerance (\eqn{c = 2^{\delta}}); default 1
#' @param n.cores number of cores on unix-alikes; default 1
#' @param warn.overlap logical; warn when top-edge Jaccard > 0.98; default \code{TRUE}
#' @param null.adjust logical; subtract exact analytical independence null; default \code{TRUE}
#' @param weight.mode \code{"magnitude"} (default), \code{"signed"}, or \code{"positive"}
#' @param z.min minimum analytical Z-score under \code{"topset"}; default 3.0
#' @param tool optional external tool schema for file paths; default \code{"auto"}
#' @param seed optional integer seed for reservoir sketch sampling
#' @return A \code{noisyr_adjacency_result} list.
#' @seealso \code{\link{prepare_adjacency_edges_streaming}},
#' \code{\link{noisyr_adjacency}}, \code{\link{stream_dense_blocks}},
#' \code{\link{read_grn_edges}}
#' @export
noisyr_adjacency_streaming <- function(
  sources,
  top.m = 50000L,
  symmetric = FALSE,
  n.total = NULL,
  full.adj = NULL,
  sketch.size = 10000L,
  two.pass = FALSE,
  adaptive = TRUE,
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
  z.min = 3.0,
  tool = "auto",
  seed = NULL
) {
  weight.mode <- base::match.arg(weight.mode)
  cur.top.m <- base::as.integer(top.m)
  c.factor <- 2^base::as.double(delta)
  repeat {
    edges <- prepare_adjacency_edges_streaming(
      sources, top.m = cur.top.m, symmetric = symmetric, n.total = n.total,
      sketch.size = sketch.size, two.pass = two.pass,
      weight.mode = weight.mode, tool = tool, seed = seed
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
    if (!base::isTRUE(adaptive) || edges$top.m >= edges$n ||
        edges$top.m >= max.active ||
        base::max(out$n.ge) == 0 ||
        base::max(out$n.ge) <= safe.bound) {
      break
    }
    cur.top.m <- base::as.integer(base::min(4 * base::as.double(edges$top.m), edges$n, .Machine$integer.max))
    base::message("  streaming threshold near top.m boundary, retrying with top.m = ", cur.top.m)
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
        symmetric = edges$symmetric,
        streaming = TRUE
      )
    )
  )
  base::class(res) <- "noisyr_adjacency_result"
  res
}

#' Calibrated regulator-level reproducibility diagnostic across replicate GRNs
#' @description Evaluates per-regulator (TF) reproducibility across replicate
#' adjacency matrices (regulators x targets). By default, removes shared
#' target-level baseline scaling (\code{center.targets = TRUE}) and calibrates
#' each regulator against an empirical cross-regulator null distribution
#' (\code{calibrate.null = TRUE}, Benjamini-Hochberg \code{q_value}), preventing
#' decoy regulators driven solely by shared target variance from being flagged.
#' Sparse \code{dgCMatrix} inputs are transposed once for \eqn{O(\text{nnz})}
#' access rather than \eqn{O(G \cdot \text{nnz})} row slicing.
#' @param adj.list list of \code{>= 2} dense or sparse replicate adjacency
#' matrices (regulators x targets) or a \code{noisyr_grn_replicates} object
#' @param method pairwise vector similarity metric: \code{"pearson"} (default),
#' \code{"spearman"}, or \code{"cosine"}
#' @param similarity.threshold minimum mean pairwise similarity required for
#' \code{reproducible = TRUE}; default 0.3
#' @param center.targets logical; subtract each replicate's per-target mean
#' across regulators before measuring similarity so shared target-level scaling
#' (e.g. target variance / per-target normalised GENIE3 importances) does not
#' create spurious correlation between decoy regulators; default \code{TRUE}
#' @param calibrate.null logical; compare each regulator's self-reproducibility
#' against cross-regulator pairs \eqn{(i \ne i')} across replicates to compute
#' empirical \code{p_value} and BH \code{q_value}; default \code{TRUE}
#' @param fdr.threshold maximum BH \code{q_value} required alongside
#' \code{similarity.threshold} when \code{calibrate.null = TRUE}; default 0.05
#' @param exclude.self logical; mask regulator self-edges (matching row and
#' column names, or diagonal when unnamed square) before computing similarity;
#' default \code{TRUE}
#' @param min.active.replicates minimum number of replicates in which a
#' regulator must have non-constant non-zero targets to be evaluated; default
#' \code{ceiling(n.rep / 2)} (at least 2)
#' @return A \code{\link[tibble]{tibble}} with one row per regulator containing
#' \code{regulator}, \code{mean_similarity}, \code{min_similarity},
#' \code{max_similarity}, \code{n_active_replicates}, \code{n_valid_pairs},
#' \code{mean_nonzero_targets}, \code{mean_abs_weight_sum}, \code{p_value},
#' \code{q_value}, and \code{reproducible}.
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
  similarity.threshold = 0.3,
  center.targets = TRUE,
  calibrate.null = TRUE,
  fdr.threshold = 0.05,
  exclude.self = TRUE,
  min.active.replicates = NULL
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
  ref.rn <- base::rownames(first)
  ref.cn <- base::colnames(first)

  for (r in base::seq_len(n.rep)) {
    if (!base::identical(base::dim(adj.list[[r]]), dims)) {
      base::stop("All adjacency matrices must have identical dimensions")
    }
    if (r > 1L && (!base::is.null(ref.rn) || !base::is.null(ref.cn))) {
      adj.list[[r]] <- .align_matrix_to_ref(adj.list[[r]], ref.rn, ref.cn, label = base::paste0("Replicate ", r))
    }
  }
  reg.names <- if (!base::is.null(ref.rn)) ref.rn else base::as.character(base::seq_len(nr))

  if (base::is.null(min.active.replicates)) {
    min.active.replicates <- base::max(2L, base::as.integer(base::ceiling(n.rep / 2)))
  } else {
    min.active.replicates <- base::max(2L, base::min(n.rep, base::as.integer(min.active.replicates)))
  }

  # Identify self-edge target column per regulator
  self.col <- base::rep(NA_integer_, nr)
  if (base::isTRUE(exclude.self)) {
    if (!base::is.null(ref.rn) && !base::is.null(ref.cn)) {
      self.col <- base::match(ref.rn, ref.cn)
    } else if (nr == nc) {
      self.col <- base::seq_len(nr)
    }
  }

  # Transpose sparse dgCMatrix once so extracting regulator i is O(nnz_i) column access.
  # Use robust per-target MEDIAN baseline (immune to hub-TF mean-subtraction ghosts while
  # removing shared target-level scaling that creates decoy correlations).
  is.sparse <- base::inherits(first, "sparseMatrix")
  t.mats <- base::vector("list", n.rep)
  target.base <- base::vector("list", n.rep)
  for (r in base::seq_len(n.rep)) {
    mr <- adj.list[[r]]
    if (is.sparse && base::requireNamespace("Matrix", quietly = TRUE)) {
      mr.c <- methods::as(mr, "CsparseMatrix")
      tm <- methods::as(Matrix::t(mr.c), "CsparseMatrix")
      t.mats[[r]] <- tm
      if (base::isTRUE(center.targets) && nr > 2L) {
        # For CsparseMatrix, non-zero counts per target column are exact via diff(@p)
        nnz.per.t <- base::diff(mr.c@p)
        tb <- base::numeric(nc)
        dense.t <- base::which(nnz.per.t * 2L >= nr)
        if (base::length(dense.t) > 0L) {
          sub.m <- base::as.matrix(mr.c[, dense.t, drop = FALSE])
          tb[dense.t] <- base::apply(sub.m, 2L, stats::median, na.rm = TRUE)
        }
        target.base[[r]] <- tb
      } else {
        target.base[[r]] <- base::numeric(nc)
      }
    } else {
      dm <- base::as.matrix(mr)
      dm[!base::is.finite(dm)] <- 0
      t.mats[[r]] <- base::t(dm)
      if (base::isTRUE(center.targets) && nr > 2L) {
        target.base[[r]] <- base::apply(dm, 2L, stats::median)
      } else {
        target.base[[r]] <- base::numeric(nc)
      }
    }
  }

  # Build normalised profile matrices U[[r]] (nc x nr) for fast exact self AND cross-regulator similarity
  # While tracking raw nonzero targets, abs weight sums, and active replicate flags
  mean.nz <- base::numeric(nr)
  mean.wsum <- base::numeric(nr)
  active.mat <- base::matrix(FALSE, nr, n.rep)
  U.list <- base::lapply(base::seq_len(n.rep), function(r) base::matrix(0, nc, nr))

  for (r in base::seq_len(n.rep)) {
    tm <- t.mats[[r]]
    mu.t <- target.base[[r]]
    Ur <- U.list[[r]]
    for (i in base::seq_len(nr)) {
      v <- base::as.numeric(tm[, i])
      v[!base::is.finite(v)] <- 0
      sc <- self.col[i]
      if (!base::is.na(sc)) v[sc] <- 0
      nz.i <- base::sum(v != 0)
      mean.nz[i] <- mean.nz[i] + nz.i
      mean.wsum[i] <- mean.wsum[i] + base::sum(base::abs(v))
      if (nz.i == 0L) next

      u <- v - mu.t
      if (!base::is.na(sc)) u[sc] <- 0
      if (method == "spearman") {
        u <- base::rank(u, ties.method = "average")
      }
      if (method != "cosine") {
        u <- u - base::mean(u)
      }
      nrm <- base::sqrt(base::sum(u * u))
      if (base::is.finite(nrm) && nrm > 0) {
        Ur[, i] <- u / nrm
        active.mat[i, r] <- TRUE
      }
    }
    U.list[[r]] <- Ur
  }
  mean.nz <- mean.nz / n.rep
  mean.wsum <- mean.wsum / n.rep

  n.pairs.total <- base::as.integer(n.rep * (n.rep - 1L) / 2L)
  n.active <- base::as.integer(base::rowSums(active.mat))
  pair.sims <- base::matrix(NA_real_, nr, n.pairs.total)
  null.samples <- base::numeric(0)

  # Subsample cross-regulator pairs for null calibration when nr is large (bounded O(nr) work)
  max.null.regs <- base::min(nr, 250L)
  null.idx <- if (nr > max.null.regs) base::as.integer(base::round(base::seq(1, nr, length.out = max.null.regs))) else base::seq_len(nr)
  n.null.regs <- base::length(null.idx)
  C.null.sum <- if (base::isTRUE(calibrate.null) && n.null.regs >= 3L) base::matrix(0, n.null.regs, n.null.regs) else NULL

  p.idx <- 0L
  for (a in base::seq_len(n.rep - 1L)) {
    Ua <- U.list[[a]]
    for (b in (a + 1L):n.rep) {
      p.idx <- p.idx + 1L
      Ub <- U.list[[b]]
      both <- active.mat[, a] & active.mat[, b]
      if (base::any(both)) {
        pair.sims[both, p.idx] <- base::colSums(Ua[, both, drop = FALSE] * Ub[, both, drop = FALSE])
      }
      if (!base::is.null(C.null.sum)) {
        C.ab <- base::crossprod(Ua[, null.idx, drop = FALSE], Ub[, null.idx, drop = FALSE])
        C.null.sum <- C.null.sum + C.ab
      }
    }
  }
  if (!base::is.null(C.null.sum)) {
    C.null.mean <- C.null.sum / n.pairs.total
    act.null <- n.active[null.idx] >= min.active.replicates
    if (base::sum(act.null) >= 3L) {
      sub.c <- C.null.mean[act.null, act.null, drop = FALSE]
      null.samples <- sub.c[base::row(sub.c) != base::col(sub.c)]
      null.samples <- null.samples[base::is.finite(null.samples)]
    }
  }

  # Penalise absent replicates conservatively: missing pairs count as 0 when evaluating
  # mean_similarity across all choose(R, 2) pairs if regulator meets min.active.replicates
  n.valid.pairs <- base::as.integer(base::rowSums(base::is.finite(pair.sims)))
  mean.sim <- base::rep(NA_real_, nr)
  min.sim <- base::rep(NA_real_, nr)
  max.sim <- base::rep(NA_real_, nr)

  for (i in base::seq_len(nr)) {
    if (n.active[i] < min.active.replicates || n.valid.pairs[i] == 0L) next
    vals <- pair.sims[i, ]
    fin <- vals[base::is.finite(vals)]
    vals.filled <- base::ifelse(base::is.finite(vals), vals, 0)
    mean.sim[i] <- base::mean(vals.filled)
    min.sim[i] <- base::min(fin)
    max.sim[i] <- base::max(fin)
  }

  p.val <- base::rep(NA_real_, nr)
  q.val <- base::rep(NA_real_, nr)
  if (base::isTRUE(calibrate.null) && base::length(null.samples) >= 6L) {
    # Robust location/scale (median + MAD) resists inflation from co-regulating TF modules
    # while staying exact on decoy-only target-variance null matrices
    null.med <- stats::median(null.samples)
    null.mad <- stats::mad(null.samples)
    null.sd <- if (base::is.finite(null.mad) && null.mad > 0) null.mad else stats::sd(null.samples)
    eval.ok <- base::is.finite(mean.sim)
    if (base::any(eval.ok)) {
      if (base::is.finite(null.sd) && null.sd > 0) {
        p.val[eval.ok] <- stats::pnorm(mean.sim[eval.ok], mean = null.med, sd = null.sd, lower.tail = FALSE)
      } else {
        p.val[eval.ok] <- base::ifelse(mean.sim[eval.ok] > null.med, 0, 1)
      }
      q.val[eval.ok] <- stats::p.adjust(p.val[eval.ok], method = "BH")
    }
    reprod <- !base::is.na(mean.sim) & (mean.sim >= similarity.threshold) &
      !base::is.na(q.val) & (q.val <= fdr.threshold)
  } else {
    reprod <- !base::is.na(mean.sim) & (mean.sim >= similarity.threshold)
  }

  tibble::tibble(
    regulator = reg.names,
    mean_similarity = mean.sim,
    min_similarity = min.sim,
    max_similarity = max.sim,
    n_active_replicates = n.active,
    n_valid_pairs = n.valid.pairs,
    mean_nonzero_targets = mean.nz,
    mean_abs_weight_sum = mean.wsum,
    p_value = p.val,
    q_value = q.val,
    reproducible = reprod
  )
}
