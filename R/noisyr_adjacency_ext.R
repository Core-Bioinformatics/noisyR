# Generate independent L'Ecuyer-CMRG RNG streams for every fold (and optional full fit)
# Works identically when seed is explicit AND when seed is NULL (never duplicates worker RNG; fixes R6).
.make_fold_rng_streams <- function(n.streams, seed = NULL) {
  old.kind <- base::RNGkind()
  has.seed <- base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has.seed) old.seed <- base::get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  base::on.exit({
    base::suppressWarnings(base::RNGkind(old.kind[1L], old.kind[2L], old.kind[3L]))
    if (has.seed) {
      base::assign(".Random.seed", old.seed, envir = .GlobalEnv)
    } else if (!base::is.null(seed) && base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      base::rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  master.seed <- if (!base::is.null(seed)) {
    base::as.integer(seed)[1L]
  } else {
    # Draw one fresh seed from caller's current RNG state so unseeded parallel runs stay stochastic & independent
    base::sample.int(.Machine$integer.max, 1L)
  }
  base::RNGkind("L'Ecuyer-CMRG")
  base::set.seed(master.seed)
  streams <- base::vector("list", n.streams)
  cur <- base::get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  for (i in base::seq_len(n.streams)) {
    cur <- parallel::nextRNGStream(cur)
    streams[[i]] <- cur
  }
  streams
}

#' Infer replicate GRNs on disjoint or donor-grouped observation folds
#' @description Partitions an expression matrix into \code{n.rep} disjoint
#' observation folds via \code{\link{split_cells_for_grn}} (supporting whole-donor
#' or spatial-block \code{groups} and stratified GroupKFold via \code{strata}),
#' optionally runs a leak-free \code{preprocess.fn} strictly inside each fold,
#' executes \code{infer.fn} with independent L'Ecuyer-CMRG per-fold RNG
#' streams (both seeded and unseeded, guaranteeing identical serial/parallel
#' results when seeded and distinct streams when unseeded), and optionally infers
#' the full-data network.
#' @param expr 2D numeric expression matrix, \code{data.frame}, sparse
#' \code{Matrix}, or \code{DelayedMatrix} (cells x genes when \code{by = "rows"},
#' or genes x cells when \code{by = "cols"})
#' @param infer.fn function accepting a subset of \code{expr} (after optional
#' \code{preprocess.fn}) as its first argument and returning a weighted adjacency
#' network (dense matrix, sparse \code{Matrix}, or edge-list \code{data.frame})
#' @param n.rep number of disjoint folds (>= 2); default 5
#' @param by whether observations to split are \code{"rows"} or \code{"cols"}
#' @param strata optional stratification vector (e.g. cell types) passed to
#' \code{\link{split_cells_for_grn}}
#' @param seed optional integer seed controlling both fold splitting and deterministic
#' L'Ecuyer-CMRG per-fold RNG streams (restores caller RNG state on exit)
#' @param include.full logical; if \code{TRUE} (default), also runs \code{infer.fn}
#' on the full dataset and stores it in \code{full.adj}
#' @param n.cores number of cores for running fold inference in parallel on
#' unix-alikes; default 1
#' @param ... additional arguments forwarded to \code{infer.fn}
#' @param groups optional grouping vector (e.g. donor, sample, or spatial tissue
#' block) kept strictly intact inside folds via \code{\link{split_cells_for_grn}}
#' @param preprocess.fn optional function \code{function(sub.expr)} applied
#' independently inside each fold (and on full data when \code{include.full = TRUE})
#' to prevent cross-fold preprocessing leakage
#' @return A list of class \code{noisyr_grn_replicates} with \code{adj.list},
#' \code{full.adj}, \code{folds}, \code{n.rep}, \code{by}, \code{has.groups},
#' \code{has.strata}, and \code{seed}.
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
  seed = NULL,
  include.full = TRUE,
  n.cores = 1L,
  ...,
  groups = NULL,
  preprocess.fn = NULL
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
  old.kind <- base::RNGkind()
  if (!base::is.null(seed)) {
    base::on.exit({
      base::suppressWarnings(base::RNGkind(old.kind[1L], old.kind[2L], old.kind[3L]))
      if (has.seed) base::assign(".Random.seed", old.seed, envir = .GlobalEnv)
      else if (base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        base::rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
  }

  folds <- split_cells_for_grn(
    expr, n.rep = n.rep, by = by, strata = strata, seed = seed, groups = groups
  )
  n.folds <- base::length(folds)
  streams <- .make_fold_rng_streams(n.folds + 1L, seed = seed)

  run_fold <- function(f.idx) {
    base::RNGkind("L'Ecuyer-CMRG")
    base::assign(".Random.seed", streams[[f.idx]], envir = .GlobalEnv)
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
    base::RNGkind("L'Ecuyer-CMRG")
    base::assign(".Random.seed", streams[[n.folds + 1L]], envir = .GlobalEnv)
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

# Match first column in candidate PRIORITY order (not physical file order; fixes A2!)
.match_priority_col <- function(hdr.cols, candidates, fallback) {
  hits <- base::match(candidates, hdr.cols, nomatch = 0L)
  nz <- hits[hits > 0L]
  if (base::length(nz) > 0L) nz[1L] else fallback
}

# Resolve column indices for external GRN edge-list schemas with explicit priority
# so signed coefficients (importance_x_rho, coef_mean) ALWAYS beat unsigned ones (fixes A2).
.resolve_grn_columns <- function(hdr.cols, tool = "auto", cols = NULL) {
  hdr.low <- base::tolower(hdr.cols)
  if (!base::is.null(cols)) {
    resolve_one <- function(spec, nm) {
      if (base::is.numeric(spec)) return(base::as.integer(spec))
      idx <- base::match(base::tolower(base::as.character(spec)), hdr.low)
      if (base::is.na(idx)) base::stop("Requested column '", spec, "' (", nm, ") not found in header: ", base::paste(hdr.cols, collapse = ", "))
      idx
    }
    return(base::list(
      from = resolve_one(cols[["from"]], "from"),
      to = resolve_one(cols[["to"]], "to"),
      weight = resolve_one(cols[["weight"]], "weight")
    ))
  }
  tool <- base::tolower(tool)
  if (tool %in% c("grnboost2", "pyscenic")) {
    i_from <- .match_priority_col(hdr.low, c("tf", "regulator", "from", "source"), 1L)
    i_to   <- .match_priority_col(hdr.low, c("target", "to", "gene"), 2L)
    i_w    <- .match_priority_col(hdr.low, c("importance_x_rho", "importance", "weight", "score"), 3L)
  } else if (tool == "celloracle") {
    i_from <- .match_priority_col(hdr.low, c("source", "tf", "regulator", "from"), 1L)
    i_to   <- .match_priority_col(hdr.low, c("target", "gene", "to"), 2L)
    i_w    <- .match_priority_col(hdr.low, c("coef_mean", "weight", "score", "coef_abs"), 3L)
  } else if (tool == "scenicplus") {
    i_from <- .match_priority_col(hdr.low, c("tf", "regulator", "source", "from"), 1L)
    i_to   <- .match_priority_col(hdr.low, c("gene", "target", "to"), 2L)
    i_w    <- .match_priority_col(hdr.low, c("importance_x_rho", "rho", "tf2g_importance", "importance", "weight", "score"), 3L)
  } else if (tool == "linger") {
    i_from <- .match_priority_col(hdr.low, c("tf", "regulator", "source", "from"), 1L)
    i_to   <- .match_priority_col(hdr.low, c("target", "gene", "to"), 2L)
    i_w    <- .match_priority_col(hdr.low, c("score", "weight", "importance", "value"), 3L)
  } else {
    i_from <- .match_priority_col(hdr.low, c("from", "source", "tf", "regulator", "gene1"), 1L)
    i_to   <- .match_priority_col(hdr.low, c("to", "target", "gene", "gene2"), 2L)
    # Signed coefficients take precedence over magnitude-only columns when both coexist
    i_w    <- .match_priority_col(
      hdr.low,
      c("importance_x_rho", "coef_mean", "weight", "rho", "tf2g_importance", "importance", "score", "value", "w", "coef_abs"),
      3L
    )
  }
  base::list(from = i_from, to = i_to, weight = i_w)
}

#' Read GRN edge lists from standard 2026-2027 inference tools
#' @description Imports edge lists from GRNBoost2 / pySCENIC, SCENIC+, CellOracle,
#' LINGER, or generic delimited / gzipped / Parquet files into a canonical
#' \code{tibble(from, to, weight)} (optionally preserving extended multi-omic
#' columns such as \code{region_id}, \code{motif_support}, \code{cell_type} when
#' \code{keep.extra = TRUE}), or returns a genuinely bounded-memory chunk-stream
#' function when \code{stream = TRUE}. For Parquet files with \code{stream = TRUE},
#' uses Apache Arrow column projection and \code{RecordBatchReader} batching so
#' peak memory stays bounded by \code{chunk.rows}. Signed coefficients
#' (\code{importance_x_rho}, \code{coef_mean}) take strict priority over unsigned
#' columns (\code{importance}, \code{coef_abs}).
#' @param path path to a \code{.csv}, \code{.tsv}, \code{.txt}, \code{.gz}, or
#' \code{.parquet} file (Parquet requires the optional \pkg{arrow} package)
#' @param tool source schema hint: \code{"auto"} (default), \code{"grnboost2"},
#' \code{"pyscenic"}, \code{"scenicplus"}, \code{"celloracle"}, \code{"linger"},
#' or \code{"generic"}
#' @param sep optional delimiter override; auto-detected from extension if \code{NULL}
#' @param stream logical; if \code{TRUE}, return a bounded-memory chunk-iterator
#' function compatible with \code{\link{noisyr_adjacency_streaming}}
#' @param symmetric logical; canonicalise undirected endpoints consistently
#' @param chunk.rows rows/lines per batch when \code{stream = TRUE}; default \code{200000L}
#' @param cols optional named character/integer mapping \code{c(from = ..., to = ..., weight = ...)}
#' overriding automatic schema column selection
#' @param keep.extra logical; when \code{TRUE} and \code{stream = FALSE}, preserve
#' extended multi-omic / provenance columns (e.g. \code{region_id}, \code{motif_support},
#' \code{regulator_region_score}, \code{region_target_score}, \code{cell_type},
#' \code{condition}, \code{donor}) alongside \code{from}, \code{to}, \code{weight}
#' @return A \code{tibble} with columns \code{from}, \code{to}, \code{weight} (plus
#' extra columns when \code{keep.extra = TRUE}, and attribute \code{"n_dropped_invalid"}),
#' or a stream function \code{function(callback)} when \code{stream = TRUE}.
#' @seealso \code{\link{noisyr_adjacency}}, \code{\link{noisyr_adjacency_streaming}},
#' \code{\link{noisyr_adjacency_multiomic}}
#' @export
read_grn_edges <- function(
  path,
  tool = c("auto", "grnboost2", "pyscenic", "scenicplus", "celloracle", "linger", "generic"),
  sep = NULL,
  stream = FALSE,
  symmetric = FALSE,
  chunk.rows = 200000L,
  cols = NULL,
  keep.extra = FALSE
) {
  tool <- base::match.arg(tool)
  if (!base::is.character(path) || base::length(path) != 1L || !base::file.exists(path)) {
    base::stop("GRN edge-list file does not exist: ", base::paste(path, collapse = ", "))
  }
  chunk.rows <- base::max(1L, base::as.integer(chunk.rows))
  is.parquet <- base::grepl("\\.parquet$", path, ignore.case = TRUE)

  if (is.parquet) {
    if (!base::requireNamespace("arrow", quietly = TRUE)) {
      base::stop("Package 'arrow' is required to read Parquet GRN edge lists")
    }
    ds <- arrow::open_dataset(path, format = "parquet")
    schema.names <- base::names(ds)
    if (base::length(schema.names) < 3L) {
      base::stop("Parquet GRN file must have at least 3 columns: ", path)
    }
    col.idx <- .resolve_grn_columns(schema.names, tool = tool, cols = cols)
    proj.cols <- base::unique(schema.names[base::c(col.idx$from, col.idx$to, col.idx$weight)])
    f.name <- schema.names[col.idx$from]
    t.name <- schema.names[col.idx$to]
    w.name <- schema.names[col.idx$weight]

    if (base::isTRUE(stream)) {
      # Genuine column-projected Arrow RecordBatchReader streaming (fixes A1!)
      force(path); force(proj.cols); force(f.name); force(t.name); force(w.name)
      force(symmetric); force(chunk.rows)
      return(function(callback) {
        ds.loc <- arrow::open_dataset(path, format = "parquet")
        sc <- arrow::Scanner$create(ds.loc, projection = proj.cols, batch_size = chunk.rows)
        rdr <- sc$ToRecordBatchReader()
        repeat {
          batch <- rdr$read_next_batch()
          if (base::is.null(batch)) break
          if (base::nrow(batch) == 0L) next
          bdf <- base::as.data.frame(batch)
          from <- base::as.character(bdf[[f.name]])
          to <- base::as.character(bdf[[t.name]])
          ww <- base::suppressWarnings(base::as.numeric(bdf[[w.name]]))
          keep <- !base::is.na(from) & !base::is.na(to) & base::nzchar(from) & base::nzchar(to) &
            base::is.finite(ww) & (from != to)
          if (base::any(keep)) {
            ep <- .canonical_edge_endpoints(from[keep], to[keep], symmetric)
            callback(ep$from, ep$to, ww[keep])
          }
        }
        base::invisible(NULL)
      })
    }

    read.cols <- if (base::isTRUE(keep.extra)) schema.names else proj.cols
    df <- base::as.data.frame(arrow::read_parquet(path, col_select = dplyr::all_of(read.cols)))
    from <- base::as.character(df[[f.name]])
    to <- base::as.character(df[[t.name]])
    ww <- base::suppressWarnings(base::as.numeric(df[[w.name]]))
    keep <- !base::is.na(from) & !base::is.na(to) & base::nzchar(from) & base::nzchar(to) &
      base::is.finite(ww) & (from != to)
    n.dropped <- base::sum(!keep)
    ep <- .canonical_edge_endpoints(from[keep], to[keep], symmetric)
    out <- tibble::tibble(from = ep$from, to = ep$to, weight = ww[keep])
    if (base::isTRUE(keep.extra)) {
      extra.cols <- base::setdiff(base::names(df), base::c(f.name, t.name, w.name))
      for (ec in extra.cols) out[[ec]] <- df[[ec]][keep]
    }
    base::attr(out, "n_dropped_invalid") <- n.dropped
    base::attr(out, "weight_column") <- w.name
    return(out)
  }

  if (base::isTRUE(stream)) {
    return(.stream_edgelist_file(path, symmetric = symmetric, chunk.rows = chunk.rows,
                                 sep = sep, tool = tool, cols = cols))
  }
  if (base::isTRUE(keep.extra)) {
    sep.use <- if (base::is.null(sep)) {
      if (base::grepl("\\.(tsv|txt)(\\.gz)?$", path, ignore.case = TRUE)) "\t" else ","
    } else sep
    con <- base::gzfile(path, open = "rt")
    base::on.exit(base::close(con), add = TRUE)
    df <- utils::read.table(
      con, sep = sep.use, header = TRUE, colClasses = "character",
      na.strings = base::character(0), stringsAsFactors = FALSE,
      comment.char = "", quote = "\"", check.names = FALSE
    )
    if (base::ncol(df) < 3L) base::stop("Edge-list file must have at least 3 columns: ", path)
    ci <- .resolve_grn_columns(base::names(df), tool = tool, cols = cols)
    from <- df[[ci$from]]; to <- df[[ci$to]]
    ww <- base::suppressWarnings(base::as.numeric(df[[ci$weight]]))
    keep <- base::nzchar(from) & base::nzchar(to) & base::is.finite(ww) & (from != to)
    ep <- .canonical_edge_endpoints(from[keep], to[keep], symmetric)
    out <- tibble::tibble(from = ep$from, to = ep$to, weight = ww[keep])
    extra.idx <- base::setdiff(base::seq_len(base::ncol(df)), base::c(ci$from, ci$to, ci$weight))
    for (ei in extra.idx) out[[base::names(df)[ei]]] <- df[[ei]][keep]
    base::attr(out, "n_dropped_invalid") <- base::sum(!keep)
    base::attr(out, "weight_column") <- base::names(df)[ci$weight]
    return(out)
  }

  st <- .stream_edgelist_file(path, symmetric = symmetric, chunk.rows = chunk.rows,
                              sep = sep, tool = tool, cols = cols)
  chunks <- base::list()
  st(function(from, to, weight) {
    chunks[[base::length(chunks) + 1L]] <<- tibble::tibble(from = from, to = to, weight = weight)
  })
  if (base::length(chunks) == 0L) {
    return(tibble::tibble(from = base::character(0), to = base::character(0), weight = base::numeric(0)))
  }
  dplyr::bind_rows(chunks)
}

#' Multi-omic TF-region-gene GRN reproducibility analysis (SCENIC+ / BEAR-GRN schema)
#' @description Evaluates reproducibility across replicate multi-omic GRN tables
#' containing \code{from} (TF), \code{region_id} (regulatory element/enhancer),
#' \code{to} (target gene), and \code{weight} (plus optional
#' \code{regulator_region_score} and \code{region_target_score}). Separately
#' quantifies TF-to-gene, TF-to-region, region-to-gene, and joint TF-region-gene
#' path reproducibility using \code{\link{noisyr_adjacency}}.
#' @param tables list of \code{>= 2} replicate data.frames (e.g. from
#' \code{\link{read_grn_edges}(..., keep.extra = TRUE)}) containing \code{from},
#' \code{to}, \code{region_id}, and \code{weight}
#' @param ... arguments forwarded to \code{\link{noisyr_adjacency}} (such as
#' \code{weight.mode}, \code{similarity.threshold}, \code{null.model}, \code{alpha})
#' @return A list of class \code{noisyr_multiomic_result} containing
#' \code{tf_gene}, \code{tf_region}, \code{region_gene}, \code{tf_region_gene},
#' and a summary \code{tibble}.
#' @seealso \code{\link{read_grn_edges}}, \code{\link{noisyr_adjacency}}
#' @export
noisyr_adjacency_multiomic <- function(tables, ...) {
  if (!base::is.list(tables) || base::length(tables) < 2L) {
    base::stop("tables must be a list of at least 2 multi-omic GRN data.frames")
  }
  for (i in base::seq_along(tables)) {
    tb <- tables[[i]]
    if (!base::is.data.frame(tb) || !base::all(c("from", "to", "region_id", "weight") %in% base::names(tb))) {
      base::stop("Each multi-omic table must contain columns 'from', 'to', 'region_id', and 'weight'")
    }
  }
  run_layer <- function(el.list) {
    noisyr_adjacency(el.list, symmetric = FALSE, ...)
  }
  # 1. TF -> gene
  tf.gene.el <- base::lapply(tables, function(tb) tibble::tibble(from = tb$from, to = tb$to, weight = tb$weight))
  res.tf.gene <- run_layer(tf.gene.el)

  # 2. TF -> region
  tf.reg.el <- base::lapply(tables, function(tb) {
    w <- if ("regulator_region_score" %in% base::names(tb)) base::as.numeric(tb$regulator_region_score) else base::as.numeric(tb$weight)
    tibble::tibble(from = tb$from, to = base::as.character(tb$region_id), weight = w)
  })
  res.tf.reg <- run_layer(tf.reg.el)

  # 3. Region -> gene
  reg.gene.el <- base::lapply(tables, function(tb) {
    w <- if ("region_target_score" %in% base::names(tb)) base::as.numeric(tb$region_target_score) else base::as.numeric(tb$weight)
    tibble::tibble(from = base::as.character(tb$region_id), to = tb$to, weight = w)
  })
  res.reg.gene <- run_layer(reg.gene.el)

  # 4. Complete TF -> region -> gene triplet path
  path.el <- base::lapply(tables, function(tb) {
    tibble::tibble(
      from = base::paste(tb$from, tb$region_id, sep = "::"),
      to = tb$to,
      weight = base::as.numeric(tb$weight)
    )
  })
  res.path <- run_layer(path.el)

  summary.tbl <- tibble::tibble(
    layer = c("tf_gene", "tf_region", "region_gene", "tf_region_gene"),
    status = c(res.tf.gene$status, res.tf.reg$status, res.reg.gene$status, res.path$status),
    n_edges = c(res.tf.gene$n.edges, res.tf.reg$n.edges, res.reg.gene$n.edges, res.path$n.edges),
    global_p_value = c(res.tf.gene$global.p.value, res.tf.reg$global.p.value,
                       res.reg.gene$global.p.value, res.path$global.p.value)
  )
  out <- base::list(
    tf_gene = res.tf.gene,
    tf_region = res.tf.reg,
    region_gene = res.reg.gene,
    tf_region_gene = res.path,
    summary = summary.tbl
  )
  base::class(out) <- "noisyr_multiomic_result"
  out
}

#' Create a column-block edge stream over a dense adjacency matrix
#' @description Wraps a numeric adjacency matrix into a zero-copy chunk iterator
#' compatible with \code{\link{prepare_adjacency_edges_streaming}} and
#' \code{\link{noisyr_adjacency_streaming}}.
#' @param mat numeric adjacency matrix (square or rectangular)
#' @param symmetric logical; if \code{TRUE}, emit canonical undirected upper-triangle
#' entries only (if \code{NULL}, inferred via symmetry check)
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
  .validate_dimnames_unique(mat, label = "mat")
  if (base::is.null(symmetric)) {
    symmetric <- .is_symmetric_adj(mat)
  }
  if (base::isTRUE(symmetric) && base::nrow(mat) != base::ncol(mat)) {
    base::stop("symmetric = TRUE requires a square matrix")
  }
  block.cols <- base::max(1L, base::as.integer(block.cols))
  nr <- base::nrow(mat)
  nc <- base::ncol(mat)
  has.names <- !base::is.null(base::rownames(mat)) && !base::is.null(base::colnames(mat))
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
      } else if (has.names) {
        keep <- rn[ri] != cn[cj]
      } else if (nr == nc) {
        keep <- ri != cj
      } else {
        keep <- base::rep(TRUE, base::length(ww))
      }
      if (base::any(keep)) {
        ep <- .canonical_edge_endpoints(rn[ri[keep]], cn[cj[keep]], symmetric)
        callback(ep$from, ep$to, ww[keep])
      }
    }
    base::invisible(NULL)
  }
}

# Internal helper: stream a plain or gzipped CSV/TSV edge-list file in bounded chunks
# with strict header validation (fixes A2 headerless literal bug) and literal ID safety
.stream_edgelist_file <- function(path, symmetric = FALSE, chunk.rows = 200000L, sep = NULL,
                                  tool = "auto", cols = NULL) {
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
    hdr.raw <- base::trimws(base::gsub('^"|"$', "", base::strsplit(hdr, sep, fixed = TRUE)[[1L]]))
    hdr.cols <- base::tolower(hdr.raw)
    known.hdr <- c("from", "source", "tf", "regulator", "gene1", "to", "target", "gene",
                   "gene2", "weight", "importance", "score", "value", "w",
                   "coef_mean", "coef_abs", "importance_x_rho", "tf2g_importance", "rho")
    # Strict header detection: if column 3 parses as a finite number, row 1 is data, NOT a header (fixes A2!)
    col3.num <- if (base::length(hdr.raw) >= 3L) base::suppressWarnings(base::as.numeric(hdr.raw[3L])) else NA_real_
    has.header <- base::is.na(col3.num) && (base::any(hdr.cols %in% known.hdr) || !base::is.null(cols))
    if (has.header) {
      ci <- .resolve_grn_columns(hdr.raw, tool = tool, cols = cols)
      i_from <- ci$from; i_to <- ci$to; i_w <- ci$weight
      pending <- base::character(0)
    } else {
      i_from <- if (!base::is.null(cols) && base::is.numeric(cols[["from"]])) base::as.integer(cols[["from"]]) else 1L
      i_to   <- if (!base::is.null(cols) && base::is.numeric(cols[["to"]]))   base::as.integer(cols[["to"]])   else 2L
      i_w    <- if (!base::is.null(cols) && base::is.numeric(cols[["weight"]])) base::as.integer(cols[["weight"]]) else 3L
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
        ep <- .canonical_edge_endpoints(from[keep], to[keep], symmetric)
        callback(ep$from, ep$to, ww[keep])
      }
    }
    base::invisible(NULL)
  }
}

#' Streaming tie-aware preparation of replicate GRN edge scores
#' @description Bounded-memory alternative to \code{\link{prepare_adjacency_edges}}
#' for very large networks (e.g. 20k x 20k genes, 40M-400M edges). Uses canonical
#' undirected edge endpoints, tracks exact boundary-tie multiplicity without
#' cross-chunk duplicate inflation for buffered edges, estimates the candidate
#' TF-by-target universe consistently with in-memory edge lists (or validates
#' an explicit \code{n.total} / \code{\link{grn_universe}}), skips reservoir
#' sketching when \code{two.pass = FALSE}, and matches in-memory top-set overlap
#' curves, \eqn{K}, consensus rankings, and annotations when both paths share the
#' same universe and \code{top.m}.
#' @param sources list of \code{>= 2} replicate sources (chunk-iterator functions
#' or CSV/TSV/gz/Parquet file paths)
#' @param top.m positive integer number of top active edges retained per
#' replicate; default \code{50000L}
#' @param symmetric logical; \code{TRUE} for undirected, \code{FALSE} for directed
#' @param n.total optional total candidate edge universe size \eqn{n} or
#' \code{\link{grn_universe}} object
#' @param sketch.size background reservoir quantile-sketch size (used only when
#' \code{two.pass = TRUE}); default \code{10000L}
#' @param two.pass logical; if \code{TRUE}, performs a second pass to score tail
#' edges below a replicate's \code{top.m}; default \code{FALSE}
#' @param chunk.rows lines/rows per chunk for file/Parquet sources; default \code{200000L}
#' @param weight.mode weight ranking and sign handling: \code{"magnitude"}
#' (default), \code{"signed"}, or \code{"positive"}
#' @param tool optional external tool schema passed to \code{\link{read_grn_edges}}
#' for file paths; default \code{"auto"}
#' @param seed optional integer seed for reservoir sampling when \code{two.pass = TRUE}
#' @param deduplicate duplicate-handling mode across stream chunks: \code{"buffer"}
#' (default bounded-memory contract assuming unique edges per stream while still
#' deduplicating edges inside or at the top-\code{top.m} buffer) or \code{"exact"}
#' (maintains exact per-replicate cross-chunk deduplication for moderate streams)
#' @return A \code{noisyr_adjacency_edges} object.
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
  seed = NULL,
  deduplicate = c("buffer", "exact")
) {
  weight.mode <- base::match.arg(weight.mode)
  deduplicate <- base::match.arg(deduplicate)
  if (!base::is.list(sources) || base::length(sources) < 2L) {
    base::stop("sources must be a list of at least 2 stream functions or file paths")
  }
  universe.obj <- NULL
  if (base::inherits(n.total, "noisyr_grn_universe")) {
    universe.obj <- n.total
    n.total <- universe.obj$n.total
    symmetric <- universe.obj$symmetric
  }
  if (!base::is.null(n.total)) {
    n.total <- base::as.double(n.total)
    if (!base::is.finite(n.total) || n.total < 2) {
      base::stop("n.total must be finite and >= 2")
    }
  }
  top.m.d <- base::as.double(top.m)
  if (!base::is.finite(top.m.d) || top.m.d < 2 || base::abs(top.m.d - base::round(top.m.d)) > 1e-8) {
    base::stop("top.m must be an integer >= 2")
  }
  top.m <- base::as.integer(base::min(base::round(top.m.d), .Machine$integer.max))
  buf.limit <- 2 * base::as.double(top.m) # double arithmetic prevents 2L * 2^30 overflow (fixes G15)
  sketch.size <- base::max(100L, base::as.integer(sketch.size))
  use.reservoir <- base::isTRUE(two.pass)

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

  # Track observed unique regulator/target vertex sets in O(|V|) RAM for consistent Cartesian universe (fixes G11)
  seen.from.env <- base::new.env(hash = TRUE, parent = base::emptyenv())
  seen.to.env <- base::new.env(hash = TRUE, parent = base::emptyenv())
  n.passes <- base::integer(n.rep)

  for (r in base::seq_len(n.rep)) {
    buf.k <- base::character(0)
    buf.m <- base::numeric(0)
    buf.s <- base::integer(0)
    floor.w <- 0
    has.floor <- FALSE
    evicted.at.floor <- 0
    evicted.floor.keys <- base::character(0)
    n.seen <- 0
    n.active <- 0
    n.below <- 0
    res.w <- if (use.reservoir) base::numeric(sketch.size) else base::numeric(0)
    res.fill <- 0L
    exact.map <- if (deduplicate == "exact") base::new.env(hash = TRUE, parent = base::emptyenv()) else NULL

    add_to_reservoir <- function(vals) {
      if (!use.reservoir) {
        n.below <<- n.below + base::length(vals)
        return(base::invisible(NULL))
      }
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
      if (nb > top.m && (force || base::as.double(nb) > buf.limit)) {
        cut <- base::sort.int(buf.m, partial = nb - top.m + 1L)[nb - top.m + 1L]
        if (!has.floor || cut > floor.w) {
          evicted.at.floor <<- 0
          evicted.floor.keys <<- base::character(0)
        }
        gt <- buf.m > cut
        eq <- buf.m == cut
        n.gt <- base::sum(gt)
        n.eq <- base::sum(eq)
        if (base::as.double(n.gt + n.eq) <= buf.limit && force) {
          keep <- gt | eq
        } else if (n.gt >= top.m) {
          keep <- gt
        } else {
          need <- top.m - n.gt
          eq.idx <- base::which(eq)
          eq.ord <- eq.idx[base::order(buf.k[eq.idx])]
          keep <- gt
          keep[eq.ord[base::seq_len(base::min(need, n.eq))]] <- TRUE
        }
        ev.m <- buf.m[!keep]
        ev.k <- buf.k[!keep]
        ev.at <- ev.m == cut
        if (base::any(ev.at)) {
          evicted.at.floor <<- evicted.at.floor + base::sum(ev.at)
          if (base::length(evicted.floor.keys) < 100000L) {
            evicted.floor.keys <<- base::unique(base::c(evicted.floor.keys, ev.k[ev.at]))
          }
        }
        add_to_reservoir(ev.m)
        buf.k <<- buf.k[keep]
        buf.m <<- buf.m[keep]
        buf.s <<- buf.s[keep]
        floor.w <<- cut
        has.floor <<- TRUE
      }
    }

    n.passes[r] <- n.passes[r] + 1L
    stream.fns[[r]](function(from, to, weight) {
      f.v <- base::as.character(from)
      t.v <- base::as.character(to)
      w.raw <- base::as.numeric(weight)
      valid <- !base::is.na(f.v) & !base::is.na(t.v) & base::nzchar(f.v) & base::nzchar(t.v) &
        base::is.finite(w.raw) & (f.v != t.v)
      if (!base::any(valid)) return(base::invisible(NULL))
      ep <- .canonical_edge_endpoints(f.v[valid], t.v[valid], symmetric)
      f.v <- ep$from; t.v <- ep$to; w.raw <- w.raw[valid]

      # Record distinct endpoint vertices (O(|V|) RAM)
      for (u in base::unique(f.v)) seen.from.env[[u]] <- TRUE
      for (u in base::unique(t.v)) seen.to.env[[u]] <- TRUE

      if (deduplicate == "exact") {
        # Exact cross-chunk deduplication keeping max ranking magnitude per unique key
        kk <- base::paste(f.v, t.v, sep = "\r")
        dd <- .dedup_edges_by_magnitude(kk, w.raw, weight.mode)
        for (ii in base::seq_along(dd$keys)) {
          k.i <- dd$keys[ii]
          m.i <- dd$mag[ii]
          prev <- exact.map[[k.i]]
          if (base::is.null(prev)) {
            exact.map[[k.i]] <- base::c(m.i, dd$sign[ii])
          } else if (m.i > prev[1L]) {
            exact.map[[k.i]] <- base::c(m.i, dd$sign[ii])
          }
        }
        return(base::invisible(NULL))
      }

      n.seen <<- n.seen + base::length(w.raw)
      ss <- .score_and_sign(w.raw, weight.mode)
      act <- ss$mag > 0
      if (!base::any(act)) return(base::invisible(NULL))
      f.v <- f.v[act]; t.v <- t.v[act]; mm <- ss$mag[act]; sg <- ss$sign[act]
      kk <- base::paste(f.v, t.v, sep = "\r")

      if (has.floor) {
        # Check whether incoming edges at/above floor duplicate existing buffer or floor keys (fixes G10!)
        at.fl <- mm == floor.w
        if (base::any(at.fl)) {
          dup.fl <- (kk[at.fl] %in% buf.k) | (kk[at.fl] %in% evicted.floor.keys)
          if (base::any(dup.fl)) {
            n.seen <<- base::max(0, n.seen - base::sum(dup.fl))
          }
          new.fl <- !dup.fl
          if (base::any(new.fl)) {
            fl.idx <- base::which(at.fl)[new.fl]
            n.active <<- n.active + base::length(fl.idx)
            evicted.at.floor <<- evicted.at.floor + base::length(fl.idx)
            if (base::length(evicted.floor.keys) < 100000L) {
              evicted.floor.keys <<- base::c(evicted.floor.keys, kk[fl.idx])
            }
            add_to_reservoir(mm[fl.idx])
          }
        }
        below <- mm < floor.w
        if (base::any(below)) {
          n.active <<- n.active + base::sum(below)
          add_to_reservoir(mm[below])
        }
        cand <- mm > floor.w
        if (!base::any(cand)) return(base::invisible(NULL))
        kk <- kk[cand]; mm <- mm[cand]; sg <- sg[cand]
        n.active <<- n.active + base::length(mm)
      } else {
        n.active <<- n.active + base::length(mm)
      }
      buf.k <<- base::c(buf.k, kk)
      buf.m <<- base::c(buf.m, mm)
      buf.s <<- base::c(buf.s, sg)
      if (base::as.double(base::length(buf.m)) > buf.limit) prune_buffer(force = FALSE)
    })

    if (deduplicate == "exact") {
      all.k <- base::ls(exact.map, all.names = TRUE)
      n.seen <- base::length(all.k)
      if (n.seen > 0L) {
        vals <- base::unlist(base::mget(all.k, envir = exact.map), use.names = FALSE)
        all.m <- vals[base::seq.int(1L, base::length(vals), by = 2L)]
        all.s <- base::as.integer(vals[base::seq.int(2L, base::length(vals), by = 2L)])
        act <- all.m > 0
        buf.k <- all.k[act]; buf.m <- all.m[act]; buf.s <- all.s[act]
        n.active <- base::length(buf.m)
        prune_buffer(force = TRUE)
      }
    } else {
      prune_buffer(force = TRUE)
    }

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

  # Consistent Cartesian universe estimation matching in-memory edge lists (fixes G11!)
  all.from <- base::ls(seen.from.env, all.names = TRUE)
  all.to <- base::ls(seen.to.env, all.names = TRUE)
  univ <- universe.obj
  if (base::is.null(n.total)) {
    if (base::length(all.from) == 0L || base::length(all.to) == 0L) {
      n <- 2
    } else if (symmetric) {
      g <- base::length(base::union(all.from, all.to))
      n <- base::max(2, base::as.double(g) * (g - 1) / 2, base::max(rep.n.seen))
      if (base::is.null(univ)) univ <- grn_universe(base::union(all.from, all.to), symmetric = TRUE, n.total = n)
    } else {
      n.self <- base::length(base::intersect(all.from, all.to))
      n.cart <- base::as.double(base::length(all.from)) * base::length(all.to) - n.self
      n <- base::max(2, n.cart, base::max(rep.n.seen))
      if (base::is.null(univ)) univ <- grn_universe(all.from, all.to, symmetric = FALSE, n.total = n)
    }
  } else {
    if (n.total < base::max(rep.n.active)) {
      base::stop("Supplied n.total (", n.total, ") is smaller than maximum observed active edge count (", base::max(rep.n.active), ")")
    }
    n <- n.total
  }

  union.keys <- base::unique(base::unlist(rep.top.keys, use.names = FALSE))
  n.kept <- base::length(union.keys)
  if (!base::is.null(n.total) && n.total < n.kept) {
    base::stop("Supplied n.total (", n.total, ") is smaller than union of observed active edges (", n.kept, ")")
  }
  n <- base::max(n, base::as.double(n.kept))
  max.active <- base::max(rep.n.active)
  is.truncated <- (top.m < max.active) && (top.m < n)
  top.m.eff <- base::min(top.m, base::as.integer(base::min(n, .Machine$integer.max)))

  X <- base::matrix(0, n.kept, n.rep)
  ranks <- base::matrix(Inf, n.kept, n.rep)
  signs <- base::matrix(0L, n.kept, n.rep)
  tw.rows <- base::as.integer(base::min(base::as.double(top.m.eff), base::max(0, max.active)))
  top.weights <- base::matrix(0, tw.rows, n.rep)

  for (r in base::seq_len(n.rep)) {
    tm <- rep.top.mag[[r]]
    m.top <- base::length(tm)
    if (m.top > 0L && n.kept > 0L) {
      k.fill <- base::min(tw.rows, m.top)
      if (k.fill > 0L) {
        top.weights[base::seq_len(k.fill), r] <- tm[base::seq_len(k.fill)]
      }
      s.top <- base::rev(tm)
      pos <- base::match(union.keys, rep.top.keys[[r]])
      in.top <- !base::is.na(pos)
      if (base::any(in.top)) {
        m.in <- tm[pos[in.top]]
        n.ge <- m.top - base::findInterval(m.in, s.top, left.open = TRUE)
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
      n.passes[r] <- n.passes[r] + 1L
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
        ep <- .canonical_edge_endpoints(f.v[valid], t.v[valid], symmetric)
        kk <- base::paste(ep$from, ep$to, sep = "\r")
        p <- base::match(kk, miss.keys)
        hit <- !base::is.na(p)
        if (base::any(hit)) {
          dd <- .dedup_edges_by_magnitude(p[hit], w.raw[valid][hit], weight.mode)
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
    ep <- .canonical_edge_endpoints(
      base::vapply(parts, `[[`, base::character(1), 1L),
      base::vapply(parts, `[[`, base::character(1), 2L),
      symmetric
    )
    edge.table <- tibble::tibble(from = ep$from, to = ep$to)
  }
  cons <- .compute_consensus(X, signs, weight.mode)

  res <- base::list(
    X = X, ranks = ranks, signs = signs, active.counts = rep.n.active,
    kept = base::seq_len(n.kept), idx = NULL, n = n, n.rep = n.rep,
    top.m = top.m.eff, is.truncated = is.truncated,
    top.weights = top.weights, symmetric = symmetric,
    weight.mode = weight.mode, dims = NULL, rownames = NULL, colnames = NULL,
    input.type = "streaming", edge.table = edge.table, edge.keys = union.keys,
    universe = univ, n.passes = n.passes, deduplicate = deduplicate,
    consensus.score = cons$score,
    consensus.sign = cons$sign,
    consensus.order = cons$order,
    max.top.jaccard = max.jaccard
  )
  base::class(res) <- "noisyr_adjacency_edges"
  res
}

#' Streaming GRN adjacency noise thresholding for very large networks
#' @description Runs the full \code{\link{noisyr_adjacency}} pipeline on streamed
#' replicate sources via \code{\link{prepare_adjacency_edges_streaming}}. Under
#' \code{similarity.measure = "topset"} with a shared candidate universe and
#' unique-edge stream contract, single-pass streaming evaluates the exact same
#' universal geometric \eqn{K} prefix as in-memory evaluation up to
#' \eqn{\lfloor \text{top.m} / 2^{\delta} \rfloor}. Set \code{adaptive = FALSE}
#' for single-use non-replayable iterators.
#' @inheritParams prepare_adjacency_edges_streaming
#' @inheritParams noisyr_adjacency
#' @param adaptive logical; automatically widen \code{top.m} (requires replayable
#' sources) if the threshold approaches the truncation boundary; default \code{TRUE}
#' @return A \code{noisyr_adjacency_result} list (with \code{n.passes} diagnostic).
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
  null.adjust = TRUE,
  n.cores = 1L,
  warn.overlap = TRUE,
  weight.mode = c("magnitude", "signed", "positive"),
  z.min = 3.0,
  alpha = 0.05,
  null.model = c("exchangeable", "within_target", "within_regulator", "degree_preserving"),
  selection.rule = c("shell", "lcb"),
  min.sign.agreement = 0.6,
  tool = "auto",
  seed = NULL,
  deduplicate = c("buffer", "exact")
) {
  weight.mode <- base::match.arg(weight.mode)
  null.model <- base::match.arg(null.model)
  selection.rule <- base::match.arg(selection.rule)
  deduplicate <- base::match.arg(deduplicate)
  if (base::identical(weight.mode, "signed") && similarity.measure != "topset") {
    base::stop("weight.mode = 'signed' is supported only with similarity.measure = 'topset'")
  }
  cur.top.m <- base::as.integer(top.m)
  c.factor <- 2^base::as.double(delta)
  total.passes <- base::integer(base::length(sources))

  repeat {
    edges <- prepare_adjacency_edges_streaming(
      sources, top.m = cur.top.m, symmetric = symmetric, n.total = n.total,
      sketch.size = sketch.size, two.pass = two.pass,
      weight.mode = weight.mode, tool = tool, seed = seed,
      deduplicate = deduplicate
    )
    total.passes <- total.passes + edges$n.passes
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

    out <- base::suppressWarnings(adjacency_edges_from_curves(
      curves, edges, similarity.threshold = similarity.threshold,
      full.adj = full.adj, z.min = z.min, alpha = alpha,
      selection.rule = selection.rule, min.sign.agreement = min.sign.agreement
    ))

    max.active <- if (!base::is.null(edges$active.counts)) base::max(edges$active.counts) else base::nrow(X)
    safe.bound <- if (similarity.measure == "topset") {
      edges$top.m / (1.5 * c.factor)
    } else {
      edges$top.m / 2
    }
    if (!base::isTRUE(adaptive) || !base::isTRUE(edges$is.truncated) ||
        edges$top.m >= edges$n || edges$top.m >= max.active ||
        base::max(out$n.ge) == 0 || base::max(out$n.ge) <= safe.bound) {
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
      n.passes = total.passes,
      call.params = base::list(
        similarity.measure = similarity.measure,
        similarity.threshold = similarity.threshold,
        weight.mode = weight.mode,
        delta = delta,
        null.adjust = null.adjust,
        z.min = z.min, alpha = alpha,
        null.model = null.model,
        selection.rule = selection.rule,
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
#' adjacency matrices (regulators x targets). Removes shared target-level median
#' baselines (\code{center.targets = TRUE}), genuinely drops self-interaction
#' coordinates when \code{exclude.self = TRUE} (never zero-filling them into the
#' correlation), canonicalises all sparse classes (\code{dsCMatrix}, \code{dgTMatrix},
#' etc.) to general \code{dgCMatrix} with sparse-native \eqn{O(\text{nnz})}
#' sufficient statistics (avoiding dense \eqn{R \times nc \times nr} memory blow-up),
#' and computes finite-sample empirical tail p-values
#' \eqn{p_i = (1 + \#\{S^{\text{null}}_{i,b} \ge S^{\text{obs}}_i\}) / (B_i + 1)}
#' (Phipson & Smyth 2010; never zero) with BH \code{q_value} and explicit
#' \code{calibration_status}. By default (\code{null.method = "permutation"}),
#' uses exact conditional target-coordinate permutations preserving each
#' regulator's exact degree, sparsity, weight distribution, and self-exclusion
#' (immune to co-regulated TF module contamination and small regulator panels);
#' \code{null.method = "cross_regulator"} compares against degree-matched
#' cross-regulator pairs.
#' @param adj.list list of \code{>= 2} dense or sparse replicate adjacency
#' matrices (regulators x targets) or a \code{noisyr_grn_replicates} object
#' @param method pairwise vector similarity metric: \code{"pearson"} (default),
#' \code{"spearman"}, or \code{"cosine"}
#' @param similarity.threshold minimum mean pairwise similarity required for
#' \code{reproducible = TRUE}; default 0.3
#' @param center.targets logical; robustly standardise each replicate's target
#' columns across non-self regulators via \code{(x - median) / MAD} (falling
#' back to unit scale when \code{MAD == 0} on sparse columns) before measuring
#' similarity so shared target-level location and variance scaling do not create
#' spurious correlation between decoy regulators; default \code{TRUE}
#' @param calibrate.null logical; compute empirical \code{p_value} and BH
#' \code{q_value} using \code{null.method}; default \code{TRUE}
#' @param fdr.threshold maximum BH \code{q_value} required alongside
#' \code{similarity.threshold} when \code{calibrate.null = TRUE}; default 0.05
#' @param exclude.self logical; genuinely remove regulator self-edge coordinates
#' before target centering, ranking, and similarity computation; default \code{TRUE}
#' @param min.active.replicates minimum number of replicates in which a
#' regulator must have non-constant eligible targets to be evaluated; default
#' \code{ceiling(n.rep / 2)} (at least 2)
#' @param allow.uncalibrated logical; if \code{FALSE} (default), regulators whose
#' empirical null has insufficient support (\code{calibration_status ==
#' "insufficient_null_support"}) are NOT marked \code{reproducible = TRUE}
#' @param block.size regulator block size for bounded-memory computation; default \code{256L}
#' @param max.null.regs maximum degree-stratified regulators sampled when
#' \code{null.method = "cross_regulator"}; default \code{250L}
#' @param null.method empirical null family: \code{"permutation"} (default;
#' exact conditional target-coordinate permutations per regulator) or
#' \code{"cross_regulator"} (degree-matched cross-regulator pairs)
#' @param n.perm number of conditional target permutations when
#' \code{null.method = "permutation"}; default \code{500L}
#' @param seed optional integer seed for deterministic target-permutation nulls
#' (caller RNG state is always preserved); default \code{1L}
#' @return A \code{\link[tibble]{tibble}} with one row per regulator containing
#' \code{regulator}, \code{mean_similarity}, \code{min_similarity},
#' \code{max_similarity}, \code{n_active_replicates}, \code{n_valid_pairs},
#' \code{mean_nonzero_targets}, \code{mean_abs_weight_sum}, \code{p_value},
#' \code{q_value}, \code{n_null_pairs}, \code{min_attainable_p},
#' \code{calibration_status}, and \code{reproducible}.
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
  min.active.replicates = NULL,
  allow.uncalibrated = FALSE,
  block.size = 256L,
  max.null.regs = 250L,
  null.method = c("permutation", "cross_regulator"),
  n.perm = 500L,
  seed = 1L
) {
  method <- base::match.arg(method)
  null.method <- base::match.arg(null.method)
  n.perm <- base::as.integer(n.perm)
  if (base::is.na(n.perm) || n.perm < 1L) base::stop("n.perm must be a positive integer")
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
  .validate_dimnames_unique(first, label = "Replicate 1")
  ref.rn <- base::rownames(first)
  ref.cn <- base::colnames(first)

  for (r in base::seq_len(n.rep)) {
    if (!base::identical(base::dim(adj.list[[r]]), dims)) {
      base::stop("All adjacency matrices must have identical dimensions")
    }
    if (r > 1L) {
      adj.list[[r]] <- .align_matrix_to_ref(adj.list[[r]], ref.rn, ref.cn, label = base::paste0("Replicate ", r))
    }
  }
  reg.names <- if (!base::is.null(ref.rn)) ref.rn else base::as.character(base::seq_len(nr))

  if (base::is.null(min.active.replicates)) {
    min.active.replicates <- base::max(2L, base::as.integer(base::ceiling(n.rep / 2)))
  } else {
    min.active.replicates <- base::max(2L, base::min(n.rep, base::as.integer(min.active.replicates)))
  }
  block.size <- base::max(16L, base::as.integer(block.size))
  max.null.regs <- base::max(10L, base::as.integer(max.null.regs))

  # Identify self-edge target column per regulator (dropped, NEVER zero-filled; fixes R2)
  self.col <- base::rep(NA_integer_, nr)
  if (base::isTRUE(exclude.self)) {
    if (!base::is.null(ref.rn) && !base::is.null(ref.cn)) {
      self.col <- base::match(ref.rn, ref.cn)
    } else if (nr == nc) {
      self.col <- base::seq_len(nr)
    }
  }
  n.elig.vec <- base::as.integer(nc - base::as.integer(!base::is.na(self.col)))

  # Canonicalise all sparse classes (dsCMatrix, dgTMatrix, etc.) to general dgCMatrix (fixes R3)
  # and store transposed matrices (nc x nr) with identical non-finite -> 0 policy.
  is.sparse <- base::all(base::vapply(adj.list, base::inherits, base::logical(1), "sparseMatrix")) &&
    base::requireNamespace("Matrix", quietly = TRUE)
  t.mats <- base::vector("list", n.rep)
  target.base <- base::vector("list", n.rep)
  mean.nz <- base::numeric(nr)
  mean.wsum <- base::numeric(nr)

  for (r in base::seq_len(n.rep)) {
    mr <- adj.list[[r]]
    if (is.sparse) {
      mr.c <- base::suppressWarnings(.canonicalize_sparse_dgC(mr, na.policy = "zero"))
      # Zero out self coordinates directly on sparse copy so sparse sufficient stats exclude self
      if (base::isTRUE(exclude.self) && base::any(!base::is.na(self.col))) {
        si <- base::which(!base::is.na(self.col))
        sj <- self.col[si]
        sm.t <- Matrix::summary(mr.c)
        self.key <- base::as.double(si) + (base::as.double(sj) - 1) * base::as.double(nr)
        t.key <- base::as.double(sm.t$i) + (base::as.double(sm.t$j) - 1) * base::as.double(nr)
        keep.t <- !(t.key %in% self.key)
        if (!base::all(keep.t)) {
          mr.c <- Matrix::sparseMatrix(
            i = sm.t$i[keep.t], j = sm.t$j[keep.t], x = sm.t$x[keep.t],
            dims = base::c(nr, nc)
          )
        }
      }
      tm.r <- methods::as(Matrix::t(mr.c), "CsparseMatrix")
      mean.nz <- mean.nz + base::diff(tm.r@p)
      mean.wsum <- mean.wsum + base::as.numeric(Matrix::colSums(base::abs(tm.r)))
      if (base::isTRUE(center.targets) && nr > 2L) {
        nnz.per.t <- base::diff(mr.c@p)
        tb <- base::numeric(nc)
        inv.s <- base::rep(1, nc)
        # For a general dgCMatrix with > half entries zero, both median and MAD are exactly 0
        n.non.self <- base::rep(nr, nc)
        if (base::isTRUE(exclude.self) && base::any(!base::is.na(self.col))) {
          sc.valid <- self.col[!base::is.na(self.col)]
          n.non.self[sc.valid] <- n.non.self[sc.valid] - 1L
        }
        dense.t <- base::which(nnz.per.t * 2L >= n.non.self & n.non.self > 0L)
        if (base::length(dense.t) > 0L) {
          for (tc in dense.t) {
            col.v <- base::as.numeric(mr.c[, tc])
            self.r <- base::which(self.col == tc)
            if (base::length(self.r) > 0L) col.v <- col.v[-self.r]
            if (base::length(col.v) > 0L) {
              med.v <- stats::median(col.v)
              tb[tc] <- med.v
              mad.v <- stats::mad(col.v, center = med.v)
              if (base::is.finite(mad.v) && mad.v > 1e-12) inv.s[tc] <- 1 / mad.v
            }
          }
          if (base::any(inv.s != 1)) {
            if (base::length(tm.r@x) > 0L) tm.r@x <- tm.r@x * inv.s[tm.r@i + 1L]
            tb <- tb * inv.s
          }
        }
        target.base[[r]] <- tb
      } else {
        target.base[[r]] <- base::numeric(nc)
      }
      t.mats[[r]] <- tm.r
    } else {
      dm <- base::as.matrix(mr)
      dm[!base::is.finite(dm)] <- 0
      # Record original unscaled per-regulator nonzero counts and weight sums (excluding self)
      for (i in base::seq_len(nr)) {
        sc <- self.col[i]
        vv <- if (!base::is.na(sc)) dm[i, -sc] else dm[i, ]
        mean.nz[i] <- mean.nz[i] + base::sum(vv != 0)
        mean.wsum[i] <- mean.wsum[i] + base::sum(base::abs(vv))
      }
      tm.r <- base::t(dm)
      if (base::isTRUE(center.targets) && nr > 2L) {
        tb <- base::numeric(nc)
        inv.s <- base::rep(1, nc)
        has.self.t <- base::isTRUE(exclude.self) && base::any(!base::is.na(self.col))
        if (!has.self.t) {
          tb <- base::apply(dm, 2L, stats::median)
          mads <- base::vapply(base::seq_len(nc), function(tc) stats::mad(dm[, tc], center = tb[tc]), base::numeric(1))
          ok.m <- base::is.finite(mads) & (mads > 1e-12)
          inv.s[ok.m] <- 1 / mads[ok.m]
        } else {
          for (tc in base::seq_len(nc)) {
            col.v <- dm[, tc]
            self.r <- base::which(self.col == tc)
            if (base::length(self.r) > 0L) col.v <- col.v[-self.r]
            if (base::length(col.v) > 0L) {
              med.v <- stats::median(col.v)
              tb[tc] <- med.v
              mad.v <- stats::mad(col.v, center = med.v)
              if (base::is.finite(mad.v) && mad.v > 1e-12) inv.s[tc] <- 1 / mad.v
            }
          }
        }
        if (base::any(inv.s != 1)) {
          tm.r <- tm.r * inv.s
          tb <- tb * inv.s
        }
        target.base[[r]] <- tb
      } else {
        target.base[[r]] <- base::numeric(nc)
      }
      t.mats[[r]] <- tm.r
    }
  }

  # Helper: construct normalised unit vector u_i (length nc, with u_i[sc] == 0 AFTER
  # genuinely dropping sc from rank/mean/norm) for a bounded block of regulator indices.
  build_norm_block <- function(r, idx.regs) {
    tm <- t.mats[[r]]
    mu.t <- target.base[[r]]
    nb <- base::length(idx.regs)
    U <- base::matrix(0, nc, nb)
    act <- base::logical(nb)
    nz.b <- base::numeric(nb)
    ws.b <- base::numeric(nb)
    for (k in base::seq_len(nb)) {
      i <- idx.regs[k]
      if (n.elig.vec[i] < 2L) next
      v <- base::as.numeric(tm[, i])
      v[!base::is.finite(v)] <- 0
      sc <- self.col[i]
      if (!base::is.na(sc)) {
        v.sub <- v[-sc]
        mu.sub <- mu.t[-sc]
      } else {
        v.sub <- v
        mu.sub <- mu.t
      }
      nz.i <- base::sum(v.sub != 0)
      nz.b[k] <- nz.i
      ws.b[k] <- base::sum(base::abs(v.sub))
      if (nz.i == 0L) next
      u.sub <- v.sub - mu.sub
      if (method == "spearman") {
        u.sub <- base::rank(u.sub, ties.method = "average")
      }
      if (method != "cosine") {
        if (base::min(u.sub) == base::max(u.sub)) next
        u.sub <- u.sub - base::mean(u.sub)
      }
      nrm <- base::sqrt(base::sum(u.sub * u.sub))
      if (base::is.finite(nrm) && nrm > 0) {
        if (!base::is.na(sc)) {
          U[-sc, k] <- u.sub / nrm
        } else {
          U[, k] <- u.sub / nrm
        }
        act[k] <- TRUE
      }
    }
    base::list(U = U, act = act, nz = nz.b, ws = ws.b)
  }

  n.pairs.total <- base::as.integer(n.rep * (n.rep - 1L) / 2L)
  active.mat <- base::matrix(FALSE, nr, n.rep)
  pair.sims <- base::matrix(NA_real_, nr, n.pairs.total)

  # Fast sparse-native O(nnz) path for Pearson / Cosine (zero nc x nr dense allocation; fixes R4!)
  if (is.sparse && method %in% c("pearson", "cosine")) {
    # Precompute per-replicate sparse sufficient statistics in O(nnz)
    sum.u <- base::matrix(0, nr, n.rep)
    ss.u  <- base::matrix(0, nr, n.rep)
    mu.self.vec <- base::matrix(0, nr, n.rep)

    for (r in base::seq_len(n.rep)) {
      tm <- t.mats[[r]] # nc x nr dgCMatrix with self entries already removed
      mu <- target.base[[r]]
      nz.r <- base::diff(tm@p)

      sum.v <- base::as.numeric(Matrix::colSums(tm))
      sum.v2 <- base::as.numeric(Matrix::colSums(tm * tm))
      sum.vmu <- base::as.numeric(Matrix::crossprod(tm, mu))
      sum.mu.all <- base::sum(mu)
      sum.mu2.all <- base::sum(mu * mu)

      mu.s <- base::ifelse(!base::is.na(self.col), mu[base::ifelse(base::is.na(self.col), 1L, self.col)], 0)
      mu.self.vec[, r] <- mu.s
      su <- sum.v - (sum.mu.all - mu.s)
      su2 <- sum.v2 - 2 * sum.vmu + (sum.mu2.all - mu.s * mu.s)
      if (method == "pearson") {
        # Centered sum of squares = sum(u^2) - (sum u)^2 / n_elig
        var.num <- su2 - (su * su) / base::pmax(1, n.elig.vec)
        var.num[var.num < 0 & var.num > -1e-10 * base::pmax(1, su2)] <- 0
        ss.u[, r] <- var.num
      } else {
        ss.u[, r] <- base::pmax(0, su2)
      }
      sum.u[, r] <- su
      active.mat[, r] <- (n.elig.vec >= 2L) & (nz.r > 0L) & base::is.finite(ss.u[, r]) & (ss.u[, r] > 1e-24)
    }

    p.idx <- 0L
    for (a in base::seq_len(n.rep - 1L)) {
      tma <- t.mats[[a]]; mua <- target.base[[a]]
      for (b in (a + 1L):n.rep) {
        p.idx <- p.idx + 1L
        tmb <- t.mats[[b]]; mub <- target.base[[b]]
        both <- active.mat[, a] & active.mat[, b]
        if (!base::any(both)) next
        dot.vv <- base::as.numeric(Matrix::colSums(tma * tmb))
        dot.vamb <- base::as.numeric(Matrix::crossprod(tma, mub))
        dot.vbma <- base::as.numeric(Matrix::crossprod(tmb, mua))
        dot.mm <- base::sum(mua * mub) - mu.self.vec[, a] * mu.self.vec[, b]
        dot.uu <- dot.vv - dot.vamb - dot.vbma + dot.mm
        if (method == "pearson") {
          cov.num <- dot.uu - (sum.u[, a] * sum.u[, b]) / base::pmax(1, n.elig.vec)
          sim.ab <- cov.num / base::sqrt(ss.u[, a] * ss.u[, b])
        } else {
          sim.ab <- dot.uu / base::sqrt(ss.u[, a] * ss.u[, b])
        }
        sim.ab <- base::pmax(-1, base::pmin(1, sim.ab))
        pair.sims[both, p.idx] <- sim.ab[both]
      }
    }
  } else {
    # Bounded-block path for dense inputs or Spearman (peak RAM <= R * nc * block.size * 8 bytes)
    starts <- base::seq.int(1L, nr, by = block.size)
    for (b.s in starts) {
      b.e <- base::min(nr, b.s + block.size - 1L)
      idx.b <- b.s:b.e
      blk.U <- base::vector("list", n.rep)
      for (r in base::seq_len(n.rep)) {
        res.b <- build_norm_block(r, idx.b)
        blk.U[[r]] <- res.b$U
        active.mat[idx.b, r] <- res.b$act
      }
      p.idx <- 0L
      for (a in base::seq_len(n.rep - 1L)) {
        Ua <- blk.U[[a]]
        for (b in (a + 1L):n.rep) {
          p.idx <- p.idx + 1L
          both <- active.mat[idx.b, a] & active.mat[idx.b, b]
          if (base::any(both)) {
            vals <- base::colSums(Ua[, both, drop = FALSE] * blk.U[[b]][, both, drop = FALSE])
            pair.sims[idx.b[both], p.idx] <- base::pmax(-1, base::pmin(1, vals))
          }
        }
      }
    }
  }
  mean.nz <- mean.nz / n.rep
  mean.wsum <- mean.wsum / n.rep

  n.active <- base::as.integer(base::rowSums(active.mat))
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

  # Empirical null calibration (fixes R1 & R5: ZERO 0-p-values, exact finite-sample
  # Phipson-Smyth tails, bounded memory, explicit calibration_status!)
  p.val <- base::rep(NA_real_, nr)
  q.val <- base::rep(NA_real_, nr)
  n.null.pairs <- base::integer(nr)
  min.att.p <- base::rep(NA_real_, nr)
  cal.status <- base::rep("uncalibrated", nr)
  eval.ok <- base::is.finite(mean.sim)

  if (base::isTRUE(calibrate.null)) {
    act.idx <- base::which(eval.ok)
    if (null.method == "permutation") {
      if (base::length(act.idx) > 0L) {
        B <- n.perm
        seed.use <- if (!base::is.null(seed)) base::as.integer(seed)[1L] else {
          base::sample.int(.Machine$integer.max, 1L)
        }
        exceed <- base::integer(nr)

        if (is.sparse && method %in% c("pearson", "cosine") &&
            base::exists(".C_noisyr_sparse_perm_null_c", inherits = TRUE)) {
          # Fast O(B * (R*nc + R^2*nr + R*nnz)) C99 sparse conditional permutation null
          p.list <- base::lapply(t.mats, function(m) m@p)
          i.list <- base::lapply(t.mats, function(m) m@i)
          x.list <- base::lapply(t.mats, function(m) m@x)
          mu.mat <- base::do.call(base::cbind, target.base)
          base::storage.mode(mu.mat) <- "double"
          exceed <- .Call(
            .C_noisyr_sparse_perm_null_c,
            p.list, i.list, x.list, mu.mat,
            sum.u, ss.u, active.mat, base::as.integer(self.col),
            base::as.integer(n.elig.vec), base::as.double(mean.sim),
            base::identical(method, "pearson"), B, base::as.integer(seed.use)
          )
        } else {
          # Exact bounded-block conditional target-permutation null using O(R) sum-of-squares
          if (!base::is.null(seed)) {
            has.seed <- base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
            if (has.seed) old.seed <- base::get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
            base::on.exit({
              if (has.seed) {
                base::assign(".Random.seed", old.seed, envir = .GlobalEnv)
              } else if (base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
                base::rm(".Random.seed", envir = .GlobalEnv)
              }
            }, add = TRUE)
            base::set.seed(seed.use)
          }

          perm.list <- base::vector("list", B)
          inv.list <- base::vector("list", B)
          for (b in base::seq_len(B)) {
            pr.b <- base::vector("list", n.rep - 1L)
            ir.b <- base::vector("list", n.rep - 1L)
            for (r in 2L:n.rep) {
              pr <- base::sample.int(nc)
              pr.b[[r - 1L]] <- pr
              ir <- base::integer(nc)
              ir[pr] <- base::seq_len(nc)
              ir.b[[r - 1L]] <- ir
            }
            perm.list[[b]] <- pr.b
            inv.list[[b]] <- ir.b
          }

          denom.pair <- base::as.double(n.rep) * (n.rep - 1)
          starts <- base::seq.int(1L, base::length(act.idx), by = block.size)
          for (b.s in starts) {
            b.e <- base::min(base::length(act.idx), b.s + block.size - 1L)
            idx.b <- act.idx[b.s:b.e]
            blk.U <- base::lapply(base::seq_len(n.rep), function(r) build_norm_block(r, idx.b)$U)
            sc.b <- self.col[idx.b]
            has.sc <- !base::is.na(sc.b)
            kk.sc <- if (base::any(has.sc)) base::which(has.sc) else base::integer(0)
            sc.k <- sc.b[kk.sc]
            na.b <- base::as.double(n.active[idx.b])
            obs.b <- mean.sim[idx.b]
            exc.b <- base::integer(base::length(idx.b))

            for (b in base::seq_len(B)) {
              S.mat <- blk.U[[1L]]
              pr.b <- perm.list[[b]]
              ir.b <- inv.list[[b]]
              for (r in 2L:n.rep) {
                Ur.p <- blk.U[[r]][pr.b[[r - 1L]], , drop = FALSE]
                if (base::length(kk.sc) > 0L) {
                  qs.k <- ir.b[[r - 1L]][sc.k]
                  Ur.p[base::cbind(qs.k, kk.sc)] <- Ur.p[base::cbind(sc.k, kk.sc)]
                  Ur.p[base::cbind(sc.k, kk.sc)] <- 0
                }
                S.mat <- S.mat + Ur.p
              }
              sim.b <- (base::colSums(S.mat * S.mat) - na.b) / denom.pair
              exc.b <- exc.b + base::as.integer(sim.b >= obs.b - 1e-12)
            }
            exceed[idx.b] <- exc.b
          }
        }

        for (i in act.idx) {
          n.null.pairs[i] <- B
          ne <- n.elig.vec[i]
          # Finite permutation-space lower bound when target count is tiny
          max.perm.space <- if (ne <= 10L) base::factorial(ne)^(n.rep - 1L) else Inf
          min.p.i <- base::max(1 / (B + 1), 1 / max.perm.space)
          min.att.p[i] <- min.p.i
          if (B >= 20L && ne >= 3L) {
            p.val[i] <- (1 + exceed[i]) / (B + 1)
            cal.status[i] <- "calibrated"
          } else {
            cal.status[i] <- "insufficient_null_support"
          }
        }
        cal.ok <- cal.status == "calibrated"
        if (base::any(cal.ok)) {
          q.val[cal.ok] <- stats::p.adjust(p.val[cal.ok], method = "BH")
        }
        if (base::isTRUE(allow.uncalibrated)) {
          reprod <- eval.ok & (mean.sim >= similarity.threshold) &
            ((cal.status != "calibrated") | (!base::is.na(q.val) & (q.val <= fdr.threshold)))
        } else {
          reprod <- eval.ok & (cal.status == "calibrated") &
            (mean.sim >= similarity.threshold) & !base::is.na(q.val) & (q.val <= fdr.threshold)
        }
      } else {
        reprod <- base::rep(FALSE, nr)
      }
    } else {
      # Degree-matched cross-regulator empirical null
      n.act.regs <- base::length(act.idx)
      if (n.act.regs >= 3L) {
        deg.ord <- act.idx[base::order(mean.nz[act.idx], reg.names[act.idx])]
        if (n.act.regs > max.null.regs) {
          pick <- base::unique(base::as.integer(base::round(base::seq(1, n.act.regs, length.out = max.null.regs))))
          null.idx <- deg.ord[pick]
        } else {
          null.idx <- deg.ord
        }
        n.null.r <- base::length(null.idx)
        null.deg <- mean.nz[null.idx]

        U.null <- base::lapply(base::seq_len(n.rep), function(r) build_norm_block(r, null.idx)$U)
        C.null.sum <- base::matrix(0, n.null.r, n.null.r)
        for (a in base::seq_len(n.rep - 1L)) {
          for (b in (a + 1L):n.rep) {
            C.null.sum <- C.null.sum + base::crossprod(U.null[[a]], U.null[[b]])
          }
        }
        C.null.mean <- C.null.sum / n.pairs.total
        base::diag(C.null.mean) <- NA_real_

        stratum.w <- base::min(n.null.r, base::max(25L, base::as.integer(base::ceiling(n.null.r / 4L))))
        for (i in act.idx) {
          d.dist <- base::abs(null.deg - mean.nz[i])
          nbr <- base::order(d.dist)[base::seq_len(stratum.w)]
          sub.c <- C.null.mean[nbr, nbr, drop = FALSE]
          ns <- sub.c[base::is.finite(sub.c)]
          B <- base::length(ns)
          n.null.pairs[i] <- B
          if (B >= 20L) {
            min.att.p[i] <- 1 / (B + 1)
            p.val[i] <- (1 + base::sum(ns >= mean.sim[i] - 1e-12)) / (B + 1)
            cal.status[i] <- "calibrated"
          } else {
            min.att.p[i] <- if (B > 0L) 1 / (B + 1) else NA_real_
            cal.status[i] <- "insufficient_null_support"
          }
        }
        cal.ok <- cal.status == "calibrated"
        if (base::any(cal.ok)) {
          q.val[cal.ok] <- stats::p.adjust(p.val[cal.ok], method = "BH")
        }
        if (base::isTRUE(allow.uncalibrated)) {
          reprod <- eval.ok & (mean.sim >= similarity.threshold) &
            ((cal.status != "calibrated") | (!base::is.na(q.val) & (q.val <= fdr.threshold)))
        } else {
          reprod <- eval.ok & (cal.status == "calibrated") &
            (mean.sim >= similarity.threshold) & !base::is.na(q.val) & (q.val <= fdr.threshold)
        }
      } else {
        cal.status[eval.ok] <- "insufficient_null_support"
        reprod <- if (base::isTRUE(allow.uncalibrated)) {
          eval.ok & (mean.sim >= similarity.threshold)
        } else {
          base::rep(FALSE, nr)
        }
      }
    }
  } else {
    reprod <- eval.ok & (mean.sim >= similarity.threshold)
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
    n_null_pairs = n.null.pairs,
    min_attainable_p = min.att.p,
    calibration_status = cal.status,
    reproducible = reprod
  )
}
