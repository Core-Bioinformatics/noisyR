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
  if (base::is.null(seed)) {
    # Advance caller RNG cleanly under caller's own RNGkind before switching to L'Ecuyer-CMRG
    base::invisible(base::sample.int(.Machine$integer.max, 1L))
    post.seed <- base::get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    post.seed <- NULL
  }
  base::on.exit({
    base::suppressWarnings(base::RNGkind(old.kind[1L], old.kind[2L], old.kind[3L]))
    if (!base::is.null(seed)) {
      if (has.seed) base::assign(".Random.seed", old.seed, envir = .GlobalEnv)
      else if (base::exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        base::rm(".Random.seed", envir = .GlobalEnv)
      }
    } else if (!base::is.null(post.seed)) {
      base::assign(".Random.seed", post.seed, envir = .GlobalEnv)
    }
  }, add = TRUE)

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
# so signed coefficients (importance_x_rho, coef_mean) ALWAYS beat unsigned ones,
# and recognized tool schemas never fall back silently to positional non-weight columns (fixes A2).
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
  require_schema_col <- function(cands, nm, schema.lbl) {
    idx <- .match_priority_col(hdr.low, cands, NA_integer_)
    if (base::is.na(idx)) {
      base::stop(
        "Recognized GRN schema '", schema.lbl, "' is missing a supported '", nm,
        "' column (expected one of: ", base::paste(cands, collapse = ", "),
        "; found header: ", base::paste(hdr.cols, collapse = ", "),
        "). Supply cols = c(from=..., to=..., weight=...) explicitly for custom columns."
      )
    }
    idx
  }
  tool <- base::tolower(tool)
  if (tool %in% c("grnboost2", "pyscenic")) {
    i_from <- require_schema_col(c("tf", "regulator", "from", "source"), "from", tool)
    i_to   <- require_schema_col(c("target", "to", "gene"), "to", tool)
    i_w    <- require_schema_col(c("importance_x_rho", "importance", "weight", "score"), "weight", tool)
  } else if (tool == "celloracle") {
    i_from <- require_schema_col(c("source", "tf", "regulator", "from"), "from", tool)
    i_to   <- require_schema_col(c("target", "gene", "to"), "to", tool)
    i_w    <- require_schema_col(c("coef_mean", "weight", "score", "coef_abs"), "weight", tool)
  } else if (tool == "scenicplus") {
    i_from <- require_schema_col(c("tf", "regulator", "source", "from"), "from", tool)
    i_to   <- require_schema_col(c("gene", "target", "to"), "to", tool)
    i_w    <- require_schema_col(c("importance_x_rho", "rho", "tf2g_importance", "importance", "weight", "score"), "weight", tool)
  } else if (tool == "linger") {
    i_from <- require_schema_col(c("tf", "regulator", "source", "from"), "from", tool)
    i_to   <- require_schema_col(c("target", "gene", "to"), "to", tool)
    i_w    <- require_schema_col(c("score", "weight", "importance", "value"), "weight", tool)
  } else {
    i_from <- .match_priority_col(hdr.low, c("from", "source", "tf", "regulator", "gene1"), 1L)
    i_to   <- .match_priority_col(hdr.low, c("to", "target", "gene", "gene2"), 2L)
    i_w    <- .match_priority_col(
      hdr.low,
      c("importance_x_rho", "coef_mean", "weight", "rho", "tf2g_importance", "importance", "score", "value", "w", "coef_abs"),
      3L
    )
  }
  base::list(from = i_from, to = i_to, weight = i_w)
}

# Attach extra columns safely without overwriting reserved canonical fields from/to/weight (fixes A2)
.attach_extra_grn_cols <- function(out, df, keep.mask, skip.names, parse.types = FALSE) {
  reserved <- base::c("from", "to", "weight")
  id.cols <- base::c(
    "region_id", "peak", "enhancer", "cell_type", "condition", "donor",
    "sample", "batch", "tf", "gene", "target", "source", "regulator", "from", "to"
  )
  extra.cols <- base::setdiff(base::names(df), skip.names)
  for (ec in extra.cols) {
    tgt <- if (ec %in% reserved || ec %in% base::names(out)) base::paste0("raw_", ec) else ec
    while (tgt %in% base::names(out)) tgt <- base::paste0(tgt, "_")
    vals <- df[[ec]][keep.mask]
    if (base::isTRUE(parse.types) && base::is.character(vals)) {
      if (base::tolower(ec) %in% id.cols) {
        vals[vals %in% c("", "NA", "NaN")] <- NA_character_
      } else {
        vals <- utils::type.convert(vals, as.is = TRUE, na.strings = base::c("", "NA", "NaN"))
      }
    }
    out[[tgt]] <- vals
  }
  out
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
#' @param exclude.self logical; exclude self-loop edges (\code{from == to}); default \code{TRUE}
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
  keep.extra = FALSE,
  exclude.self = TRUE
) {
  tool <- base::match.arg(tool)
  excl.self <- base::isTRUE(exclude.self)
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
      force(symmetric); force(chunk.rows); force(excl.self)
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
            base::is.finite(ww)
          if (excl.self) keep <- keep & (from != to)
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
      base::is.finite(ww)
    if (excl.self) keep <- keep & (from != to)
    n.dropped <- base::sum(!keep)
    ep <- .canonical_edge_endpoints(from[keep], to[keep], symmetric)
    out <- tibble::tibble(from = ep$from, to = ep$to, weight = ww[keep])
    if (base::isTRUE(keep.extra)) {
      out <- .attach_extra_grn_cols(out, df, keep, base::c(f.name, t.name, w.name))
    }
    base::attr(out, "n_dropped_invalid") <- n.dropped
    base::attr(out, "weight_column") <- w.name
    return(out)
  }

  if (base::isTRUE(stream)) {
    return(.stream_edgelist_file(path, symmetric = symmetric, chunk.rows = chunk.rows,
                                 sep = sep, tool = tool, cols = cols, exclude.self = excl.self))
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
    keep <- base::nzchar(from) & base::nzchar(to) & base::is.finite(ww)
    if (excl.self) keep <- keep & (from != to)
    ep <- .canonical_edge_endpoints(from[keep], to[keep], symmetric)
    out <- tibble::tibble(from = ep$from, to = ep$to, weight = ww[keep])
    skip.nms <- base::names(df)[base::unique(base::c(ci$from, ci$to, ci$weight))]
    out <- .attach_extra_grn_cols(out, df, keep, skip.nms, parse.types = TRUE)
    base::attr(out, "n_dropped_invalid") <- base::sum(!keep)
    base::attr(out, "weight_column") <- base::names(df)[ci$weight]
    return(out)
  }

  st <- .stream_edgelist_file(path, symmetric = symmetric, chunk.rows = chunk.rows,
                              sep = sep, tool = tool, cols = cols, exclude.self = excl.self)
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
#' @description Evaluates marginal layer-wise reproducibility across replicate
#' multi-omic GRN tables containing \code{from} (TF), \code{region_id}
#' (regulatory element/enhancer; may be \code{NA} for direct TF-gene rows),
#' \code{to} (target gene), and \code{weight} (plus optional
#' \code{regulator_region_score} and \code{region_target_score}). Direct
#' \code{tf_gene} rows with missing \code{region_id} are preserved losslessly in
#' the \code{tf_gene} layer while enhancer-mediated heterogeneous bipartite
#' layers (\code{tf_region}, \code{region_gene}, \code{tf_region_gene}) operate
#' strictly on rows with valid non-blank \code{region_id}, enforce
#' \code{exclude.self = FALSE} so cross-type name equality (e.g. a region named
#' after a TF or target gene) is never silently dropped, attach
#' \code{entity_types} metadata, and use bijective length-prefixed keys
#' (\code{.encode_edge_keys()}) for the triplet path layer. Strictly validates
#' numeric/factor score columns (parsing factor labels rather than integer level
#' codes) and reports exact layer-level and per-edge weight provenance
#' (\code{"explicit"}, \code{"mixed"}, \code{"inherited_from_weight"}, or
#' \code{"absent"}) in \code{weight_provenance}, \code{score_provenance_counts},
#' and per-edge \code{n_explicit_reps}, \code{n_inherited_reps}, and
#' \code{score_provenance} columns attached to \code{tf_region} and
#' \code{region_gene} \code{edges$edge.table} and \code{selected.edges} alongside
#' per-replicate \code{modality_availability}.
#' @param tables list of \code{>= 2} replicate data.frames (e.g. from
#' \code{\link{read_grn_edges}(..., keep.extra = TRUE)}) containing \code{from},
#' \code{to}, \code{region_id}, and \code{weight}
#' @param ... arguments forwarded to \code{\link{noisyr_adjacency}} (such as
#' \code{weight.mode}, \code{similarity.threshold}, \code{null.model}, \code{alpha})
#' @return A list of class \code{noisyr_multiomic_result} containing
#' \code{tf_gene}, \code{tf_region}, \code{region_gene}, \code{tf_region_gene},
#' \code{n_dropped_invalid}, \code{n_missing_region}, \code{weight_provenance},
#' \code{score_provenance_counts}, \code{modality_availability}, and a summary
#' \code{tibble}.
#' @seealso \code{\link{read_grn_edges}}, \code{\link{noisyr_adjacency}}
#' @export
noisyr_adjacency_multiomic <- function(tables, ...) {
  if (!base::is.list(tables) || base::length(tables) < 2L) {
    base::stop("tables must be a list of at least 2 multi-omic GRN data.frames")
  }
  coerce_score <- function(v, col.nm) {
    if (base::is.numeric(v) || base::is.integer(v)) return(base::as.double(v))
    if (base::is.factor(v)) {
      ch <- base::as.character(v)
      out <- base::suppressWarnings(base::as.double(ch))
      bad <- !base::is.na(ch) & base::nzchar(base::trimws(ch)) & base::is.na(out)
      if (base::any(bad)) {
        base::stop("Multi-omic factor column '", col.nm, "' contains non-numeric labels (e.g. '", ch[base::which(bad)[1L]], "')")
      }
      return(out)
    }
    if (base::is.character(v)) {
      out <- base::suppressWarnings(base::as.double(v))
      bad <- !base::is.na(v) & base::nzchar(base::trimws(v)) & base::is.na(out)
      if (base::any(bad)) {
        base::stop("Multi-omic character column '", col.nm, "' contains non-numeric entries (e.g. '", v[base::which(bad)[1L]], "')")
      }
      return(out)
    }
    if (base::all(base::is.na(v))) return(base::rep(NA_real_, base::length(v)))
    base::stop("Multi-omic score column '", col.nm, "' must be numeric (got ", base::paste(base::class(v), collapse = "/"), ")")
  }

  n.rep <- base::length(tables)
  n.dropped <- base::integer(n.rep)
  n.miss.reg <- base::integer(n.rep)
  base.tables <- base::vector("list", n.rep)
  enh.tables <- base::vector("list", n.rep)
  rr.explicit.cnt <- base::integer(n.rep)
  rr.inherited.cnt <- base::integer(n.rep)
  rt.explicit.cnt <- base::integer(n.rep)
  rt.inherited.cnt <- base::integer(n.rep)
  n.in.vec <- base::integer(n.rep)

  for (i in base::seq_len(n.rep)) {
    tb <- tables[[i]]
    if (!base::is.data.frame(tb) || !base::all(c("from", "to", "region_id", "weight") %in% base::names(tb))) {
      base::stop("Each multi-omic table must contain columns 'from', 'to', 'region_id', and 'weight'")
    }
    n.in.vec[i] <- base::nrow(tb)
    f.v <- base::as.character(tb$from)
    t.v <- base::as.character(tb$to)
    r.v <- base::as.character(tb$region_id)
    w.v <- coerce_score(tb$weight, "weight")
    tb$weight <- w.v
    if ("regulator_region_score" %in% base::names(tb)) {
      tb$regulator_region_score <- coerce_score(tb$regulator_region_score, "regulator_region_score")
    }
    if ("region_target_score" %in% base::names(tb)) {
      tb$region_target_score <- coerce_score(tb$region_target_score, "region_target_score")
    }
    ok.base <- !base::is.na(f.v) & !base::is.na(t.v) &
      base::nzchar(base::trimws(f.v)) & base::nzchar(base::trimws(t.v)) &
      base::is.finite(w.v)
    ok.reg <- ok.base & !base::is.na(r.v) & base::nzchar(base::trimws(r.v))
    n.dropped[i] <- base::sum(!ok.base)
    n.miss.reg[i] <- base::sum(ok.base & !ok.reg)
    base.tables[[i]] <- tb[ok.base, , drop = FALSE]
    enh.tables[[i]] <- tb[ok.reg, , drop = FALSE]
    n.enh.i <- base::sum(ok.reg)
    if ("regulator_region_score" %in% base::names(tb) && n.enh.i > 0L) {
      ex.rr <- base::is.finite(tb$regulator_region_score[ok.reg])
      rr.explicit.cnt[i] <- base::sum(ex.rr)
      rr.inherited.cnt[i] <- base::sum(!ex.rr)
    } else {
      rr.explicit.cnt[i] <- 0L
      rr.inherited.cnt[i] <- n.enh.i
    }
    if ("region_target_score" %in% base::names(tb) && n.enh.i > 0L) {
      ex.rt <- base::is.finite(tb$region_target_score[ok.reg])
      rt.explicit.cnt[i] <- base::sum(ex.rt)
      rt.inherited.cnt[i] <- base::sum(!ex.rt)
    } else {
      rt.explicit.cnt[i] <- 0L
      rt.inherited.cnt[i] <- n.enh.i
    }
  }
  prov_state_counts <- function(n.ex, n.inh) {
    tot.ex <- base::sum(n.ex); tot.inh <- base::sum(n.inh)
    if (tot.ex == 0L && tot.inh == 0L) "absent"
    else if (tot.ex > 0L && tot.inh == 0L) "explicit"
    else if (tot.ex == 0L && tot.inh > 0L) "inherited_from_weight"
    else "mixed"
  }
  rr.prov <- prov_state_counts(rr.explicit.cnt, rr.inherited.cnt)
  rt.prov <- prov_state_counts(rt.explicit.cnt, rt.inherited.cnt)

  dots <- base::list(...)
  wmode.eff <- if (!base::is.null(dots$weight.mode)) {
    base::match.arg(dots$weight.mode, c("magnitude", "signed", "positive"))
  } else {
    "magnitude"
  }
  run_layer <- function(el.list, force.bipartite = FALSE) {
    call.args <- dots
    call.args$adj.list <- el.list
    call.args$symmetric <- FALSE
    if (base::isTRUE(force.bipartite)) {
      # Heterogeneous entity layers (TF -> region, region -> gene) cannot have biological self-edges
      # even when a genomic region shares a gene/TF name; never drop cross-type name collisions!
      call.args$exclude.self <- FALSE
    }
    base::do.call(noisyr_adjacency, call.args)
  }

  # Track exact per-edge replicate provenance (matching .dedup_edges_by_magnitude winning row per replicate)
  build_layer_provenance <- function(from.list, to.list, w.list, ex.list) {
    ex.counts <- base::new.env(hash = TRUE, parent = base::emptyenv())
    inh.counts <- base::new.env(hash = TRUE, parent = base::emptyenv())
    for (i in base::seq_len(n.rep)) {
      fi <- from.list[[i]]
      ti <- to.list[[i]]
      wi <- w.list[[i]]
      ei <- ex.list[[i]]
      if (base::length(fi) == 0L) next
      ki <- .encode_edge_keys(fi, ti)
      ss <- .score_and_sign(wi, wmode.eff)
      if (base::anyDuplicated(ki)) {
        o <- base::order(ki, -ss$mag, method = "radix")
        ks <- ki[o]
        ms <- ss$mag[o]
        es <- ei[o]
        is.first <- base::c(TRUE, ks[-1L] != ks[-base::length(ks)])
        fidx <- base::which(is.first)
        ki <- ks[fidx]
        ms <- ms[fidx]
        ei <- es[fidx]
      } else {
        ms <- ss$mag
      }
      act <- base::which(ms > 0)
      if (base::length(act) == 0L) next
      for (j in act) {
        kj <- ki[j]
        if (base::isTRUE(ei[j])) {
          prev <- if (base::exists(kj, envir = ex.counts, inherits = FALSE)) base::get(kj, envir = ex.counts, inherits = FALSE) else 0L
          base::assign(kj, prev + 1L, envir = ex.counts)
        } else {
          prev <- if (base::exists(kj, envir = inh.counts, inherits = FALSE)) base::get(kj, envir = inh.counts, inherits = FALSE) else 0L
          base::assign(kj, prev + 1L, envir = inh.counts)
        }
      }
    }
    base::list(ex = ex.counts, inh = inh.counts)
  }

  attach_edge_provenance <- function(tbl, prov.map) {
    if (base::is.null(tbl) || !base::is.data.frame(tbl)) return(tbl)
    nr.t <- base::nrow(tbl)
    if (nr.t == 0L) {
      tbl$n_explicit_reps <- base::integer(0)
      tbl$n_inherited_reps <- base::integer(0)
      tbl$score_provenance <- base::character(0)
      return(tbl)
    }
    ks <- .encode_edge_keys(base::as.character(tbl$from), base::as.character(tbl$to))
    nex <- base::vapply(ks, function(k) {
      if (base::exists(k, envir = prov.map$ex, inherits = FALSE)) base::get(k, envir = prov.map$ex, inherits = FALSE) else 0L
    }, base::integer(1), USE.NAMES = FALSE)
    ninh <- base::vapply(ks, function(k) {
      if (base::exists(k, envir = prov.map$inh, inherits = FALSE)) base::get(k, envir = prov.map$inh, inherits = FALSE) else 0L
    }, base::integer(1), USE.NAMES = FALSE)
    lbl <- base::ifelse(
      nex > 0L & ninh == 0L, "explicit",
      base::ifelse(
        nex == 0L & ninh > 0L, "inherited_from_weight",
        base::ifelse(nex > 0L & ninh > 0L, "mixed", "absent")
      )
    )
    tbl$n_explicit_reps <- nex
    tbl$n_inherited_reps <- ninh
    tbl$score_provenance <- lbl
    tbl
  }

  # 1. Lossless TF -> gene (preserves direct TF-gene rows even when region_id is NA)
  tf.gene.el <- base::lapply(base.tables, function(tb) {
    tibble::tibble(from = base::as.character(tb$from), to = base::as.character(tb$to), weight = base::as.double(tb$weight))
  })
  res.tf.gene <- run_layer(tf.gene.el, force.bipartite = FALSE)
  res.tf.gene$entity_types <- c(from = "regulator", to = "gene")

  # 2. TF -> region (heterogeneous bipartite; preserves TF/region name equality + exact per-edge provenance)
  tf.reg.from <- base::vector("list", n.rep)
  tf.reg.to <- base::vector("list", n.rep)
  tf.reg.w <- base::vector("list", n.rep)
  tf.reg.ex <- base::vector("list", n.rep)
  tf.reg.el <- base::lapply(base::seq_len(n.rep), function(i) {
    tb <- enh.tables[[i]]
    if ("regulator_region_score" %in% base::names(tb)) {
      w.ex <- tb$regulator_region_score
      is.ex <- base::is.finite(w.ex)
      w <- base::ifelse(is.ex, w.ex, tb$weight)
    } else {
      is.ex <- base::rep(FALSE, base::nrow(tb))
      w <- tb$weight
    }
    tf.reg.from[[i]] <<- base::as.character(tb$from)
    tf.reg.to[[i]] <<- base::as.character(tb$region_id)
    tf.reg.w[[i]] <<- base::as.double(w)
    tf.reg.ex[[i]] <<- is.ex
    tibble::tibble(from = tf.reg.from[[i]], to = tf.reg.to[[i]], weight = tf.reg.w[[i]])
  })
  res.tf.reg <- run_layer(tf.reg.el, force.bipartite = TRUE)
  res.tf.reg$entity_types <- c(from = "regulator", to = "region")
  tf.reg.prov.map <- build_layer_provenance(tf.reg.from, tf.reg.to, tf.reg.w, tf.reg.ex)
  res.tf.reg$edges$edge.table <- attach_edge_provenance(res.tf.reg$edges$edge.table, tf.reg.prov.map)
  res.tf.reg$selected.edges <- attach_edge_provenance(res.tf.reg$selected.edges, tf.reg.prov.map)
  if (!base::is.null(res.tf.reg$fit$edges$edge.table)) {
    res.tf.reg$fit$edges$edge.table <- res.tf.reg$edges$edge.table
  }

  # 3. Region -> gene (heterogeneous bipartite; preserves region/gene name equality + exact per-edge provenance)
  reg.gene.from <- base::vector("list", n.rep)
  reg.gene.to <- base::vector("list", n.rep)
  reg.gene.w <- base::vector("list", n.rep)
  reg.gene.ex <- base::vector("list", n.rep)
  reg.gene.el <- base::lapply(base::seq_len(n.rep), function(i) {
    tb <- enh.tables[[i]]
    if ("region_target_score" %in% base::names(tb)) {
      w.ex <- tb$region_target_score
      is.ex <- base::is.finite(w.ex)
      w <- base::ifelse(is.ex, w.ex, tb$weight)
    } else {
      is.ex <- base::rep(FALSE, base::nrow(tb))
      w <- tb$weight
    }
    reg.gene.from[[i]] <<- base::as.character(tb$region_id)
    reg.gene.to[[i]] <<- base::as.character(tb$to)
    reg.gene.w[[i]] <<- base::as.double(w)
    reg.gene.ex[[i]] <<- is.ex
    tibble::tibble(from = reg.gene.from[[i]], to = reg.gene.to[[i]], weight = reg.gene.w[[i]])
  })
  res.reg.gene <- run_layer(reg.gene.el, force.bipartite = TRUE)
  res.reg.gene$entity_types <- c(from = "region", to = "gene")
  reg.gene.prov.map <- build_layer_provenance(reg.gene.from, reg.gene.to, reg.gene.w, reg.gene.ex)
  res.reg.gene$edges$edge.table <- attach_edge_provenance(res.reg.gene$edges$edge.table, reg.gene.prov.map)
  res.reg.gene$selected.edges <- attach_edge_provenance(res.reg.gene$selected.edges, reg.gene.prov.map)
  if (!base::is.null(res.reg.gene$fit$edges$edge.table)) {
    res.reg.gene$fit$edges$edge.table <- res.reg.gene$edges$edge.table
  }

  # 4. Complete TF -> region -> gene triplet path using bijective length-prefixed keys
  path.el <- base::lapply(enh.tables, function(tb) {
    tibble::tibble(
      from = .encode_edge_keys(base::as.character(tb$from), base::as.character(tb$region_id)),
      to = base::as.character(tb$to),
      weight = base::as.double(tb$weight)
    )
  })
  res.path <- run_layer(path.el, force.bipartite = TRUE)
  res.path$entity_types <- c(from = "regulator_region", to = "gene")

  score.prov.tbl <- tibble::tibble(
    layer = c("tf_region", "region_gene"),
    provenance = c(rr.prov, rt.prov),
    n_explicit = c(base::sum(rr.explicit.cnt), base::sum(rt.explicit.cnt)),
    n_inherited = c(base::sum(rr.inherited.cnt), base::sum(rt.inherited.cnt)),
    n_missing_region = c(base::sum(n.miss.reg), base::sum(n.miss.reg))
  )

  mod.avail <- tibble::tibble(
    replicate = base::seq_len(n.rep),
    n_rows_in = n.in.vec,
    n_valid_tf_gene = base::vapply(base.tables, base::nrow, base::integer(1)),
    n_valid_enhancer_rows = base::vapply(enh.tables, base::nrow, base::integer(1)),
    n_direct_only_rows = n.miss.reg,
    n_dropped_invalid = n.dropped,
    n_explicit_regulator_region = rr.explicit.cnt,
    n_inherited_regulator_region = rr.inherited.cnt,
    n_explicit_region_target = rt.explicit.cnt,
    n_inherited_region_target = rt.inherited.cnt,
    has_regulator_region_score = rr.explicit.cnt > 0L,
    has_region_target_score = rt.explicit.cnt > 0L
  )

  summary.tbl <- tibble::tibble(
    layer = c("tf_gene", "tf_region", "region_gene", "tf_region_gene"),
    status = c(res.tf.gene$status, res.tf.reg$status, res.reg.gene$status, res.path$status),
    n_edges = c(res.tf.gene$n.edges, res.tf.reg$n.edges, res.reg.gene$n.edges, res.path$n.edges),
    global_p_value = c(res.tf.gene$global.p.value, res.tf.reg$global.p.value,
                       res.reg.gene$global.p.value, res.path$global.p.value),
    weight_source = c(
      "weight",
      if (rr.prov == "explicit") "regulator_region_score" else if (rr.prov == "mixed") "mixed_regulator_region_score" else if (rr.prov == "absent") "absent" else "inherited_weight",
      if (rt.prov == "explicit") "region_target_score" else if (rt.prov == "mixed") "mixed_region_target_score" else if (rt.prov == "absent") "absent" else "inherited_weight",
      "weight"
    )
  )
  out <- base::list(
    tf_gene = res.tf.gene,
    tf_region = res.tf.reg,
    region_gene = res.reg.gene,
    tf_region_gene = res.path,
    n_dropped_invalid = n.dropped,
    n_missing_region = n.miss.reg,
    weight_provenance = base::list(
      tf_region = rr.prov,
      region_gene = rt.prov
    ),
    score_provenance_counts = score.prov.tbl,
    modality_availability = mod.avail,
    summary = summary.tbl
  )
  base::class(out) <- "noisyr_multiomic_result"
  out
}

#' Create a column-block edge stream over a dense adjacency matrix
#' @description Wraps a numeric adjacency matrix into a zero-copy chunk iterator
#' compatible with \code{\link{prepare_adjacency_edges_streaming}} and
#' \code{\link{noisyr_adjacency_streaming}}. Uses distinct \code{R}/\code{C}
#' axis IDs for unnamed rectangular matrices and handles forced
#' \code{symmetric = TRUE} consistently with \code{\link{prepare_adjacency_edges}}.
#' @param mat numeric adjacency matrix (square or rectangular)
#' @param symmetric logical; if \code{TRUE}, emit canonical undirected upper-triangle
#' entries only (if \code{NULL}, inferred via symmetry check)
#' @param block.cols number of target columns emitted per chunk; default 250
#' @param exclude.self logical; exclude self-loop entries; default \code{TRUE}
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
stream_dense_blocks <- function(mat, symmetric = NULL, block.cols = 250L, exclude.self = TRUE) {
  if (!base::is.matrix(mat)) {
    base::stop("mat must be a numeric matrix")
  }
  .validate_dimnames_unique(mat, label = "mat")
  if (base::is.null(symmetric)) {
    symmetric <- .is_symmetric_adj(mat)
  }
  if (base::isTRUE(symmetric)) {
    if (base::nrow(mat) != base::ncol(mat)) {
      base::stop("symmetric = TRUE requires a square matrix")
    }
    mat <- .align_symmetric_matrix_axes(mat, label = "mat")
  }
  block.cols <- base::max(1L, base::as.integer(block.cols))
  nr <- base::nrow(mat)
  nc <- base::ncol(mat)
  has.names <- !base::is.null(base::rownames(mat)) && !base::is.null(base::colnames(mat))
  ax <- .matrix_axis_ids(nr, nc, base::rownames(mat), base::colnames(mat))
  rn <- ax$from
  cn <- ax$to
  is.nat.sym <- base::isTRUE(symmetric) && .is_symmetric_adj(mat)
  excl.self <- base::isTRUE(exclude.self)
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
        if (is.nat.sym) {
          keep <- if (excl.self) (ri < cj) else (ri <= cj)
        } else {
          # Emit both triangles so forced symmetric deduplication matches prepare_adjacency_edges
          keep <- if (excl.self) (ri != cj) else base::rep(TRUE, base::length(ww))
        }
      } else if (!excl.self) {
        keep <- base::rep(TRUE, base::length(ww))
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
                                  tool = "auto", cols = NULL, exclude.self = TRUE) {
  if (!base::file.exists(path)) {
    base::stop("Edge-list file does not exist: ", path)
  }
  if (base::is.null(sep)) {
    sep <- if (base::grepl("\\.(tsv|txt)(\\.gz)?$", path, ignore.case = TRUE)) "\t" else ","
  }
  chunk.rows <- base::max(1000L, base::as.integer(chunk.rows))
  excl.self <- base::isTRUE(exclude.self)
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
      keep <- base::nzchar(from) & base::nzchar(to) & base::is.finite(ww)
      if (excl.self) keep <- keep & (from != to)
      if (base::any(keep)) {
        ep <- .canonical_edge_endpoints(from[keep], to[keep], symmetric)
        callback(ep$from, ep$to, ww[keep])
      }
    }
    base::invisible(NULL)
  }
}

# Merge pre-deduplicated (keys, mag, sign, weights) chunks associatively with
# order-invariant equal-magnitude opposite-sign conflict resolution (fixes G10)
.merge_dedup_edges <- function(keys, mag, sign, weights, weight.mode) {
  if (base::length(keys) == 0L || !base::anyDuplicated(keys)) {
    return(base::list(keys = keys, mag = mag, sign = sign, weights = weights))
  }
  o <- base::order(keys, -mag, method = "radix")
  k.s <- keys[o]; m.s <- mag[o]; g.s <- sign[o]; w.s <- weights[o]
  n.all <- base::length(k.s)
  is.first <- base::c(TRUE, k.s[-1L] != k.s[-n.all])
  first.idx <- base::which(is.first)
  out.k <- k.s[first.idx]; out.m <- m.s[first.idx]
  out.g <- g.s[first.idx]; out.w <- w.s[first.idx]
  next.end <- base::c(first.idx[-1L] - 1L, n.all)
  multi <- base::which(next.end > first.idx)
  if (base::length(multi) > 0L) {
    i0.v <- first.idx[multi]
    multi <- multi[(m.s[i0.v] > 0) & (m.s[i0.v + 1L] == m.s[i0.v])]
  }
  if (base::length(multi) > 0L) {
    for (gi in multi) {
      i0 <- first.idx[gi]; i1 <- next.end[gi]
      top.m <- m.s[i0]
      if (top.m <= 0) next
      at.max <- (m.s[i0:i1] == top.m)
      if (base::sum(at.max) >= 2L) {
        sg.max <- g.s[(i0:i1)[at.max]]
        if (base::any(sg.max == 0L) || (base::any(sg.max > 0L) && base::any(sg.max < 0L))) {
          out.g[gi] <- 0L
          out.w[gi] <- if (base::identical(weight.mode, "signed")) 0 else top.m
        }
      }
    }
  }
  base::list(keys = out.k, mag = out.m, sign = out.g, weights = out.w)
}

#' Streaming tie-aware preparation of replicate GRN edge scores
#' @description Bounded-memory alternative to \code{\link{prepare_adjacency_edges}}
#' for very large networks (e.g. 20k x 20k genes, 40M-400M edges). Uses canonical
#' undirected edge endpoints, tracks exact boundary-tie multiplicity without
#' cross-chunk duplicate inflation for buffered edges, validates endpoints against
#' an explicit \code{\link{grn_universe}}, skips reservoir sketching when
#' \code{two.pass = FALSE}, and records explicit censoring provenance
#' (\code{censoring.mode}: \code{"none"}, \code{"top_m"}, or
#' \code{"two_pass_recovered"}). Note that \code{two.pass = TRUE} recovers
#' tail weights and signs below \code{top.m} for union edges, whereas
#' \code{two.pass = FALSE} treats ranks beyond \code{top.m} as censored.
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
#' @param seed optional integer seed for reservoir sampling when \code{two.pass = TRUE}
#' @param weight.mode weight ranking and sign handling: \code{"magnitude"}
#' (default), \code{"signed"}, or \code{"positive"}
#' @param tool optional external tool schema passed to \code{\link{read_grn_edges}}
#' for file paths; default \code{"auto"}
#' @param deduplicate duplicate-handling mode across stream chunks: \code{"buffer"}
#' (default bounded-memory contract assuming unique edges per stream while still
#' deduplicating edges inside or at the top-\code{top.m} buffer) or \code{"exact"}
#' (fast vectorized per-replicate cross-chunk deduplication for moderate streams)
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
  seed = NULL,
  weight.mode = c("magnitude", "signed", "positive"),
  tool = "auto",
  deduplicate = c("buffer", "exact")
) {
  weight.mode <- base::match.arg(weight.mode)
  deduplicate <- base::match.arg(deduplicate)
  if (!base::is.list(sources) || base::length(sources) < 2L) {
    base::stop("sources must be a list of at least 2 stream functions or file paths")
  }
  universe.obj <- NULL
  scalar.n.supplied <- FALSE
  if (base::inherits(n.total, "noisyr_grn_universe")) {
    universe.obj <- n.total
    n.total <- universe.obj$n.total
    symmetric <- universe.obj$symmetric
  } else if (!base::is.null(n.total)) {
    scalar.n.supplied <- TRUE
  }
  exclude.self <- if (!base::is.null(universe.obj)) base::isTRUE(universe.obj$exclude.self) else TRUE
  if (!base::is.null(n.total)) {
    n.total <- base::as.double(n.total)
    if (!base::is.finite(n.total) || n.total < 2 || base::abs(n.total - base::round(n.total)) > 1e-8) {
      base::stop("n.total must be a finite integer >= 2")
    }
    n.total <- base::round(n.total)
  }
  top.m.d <- base::as.double(top.m)
  if (!base::is.finite(top.m.d) || top.m.d < 2 || base::abs(top.m.d - base::round(top.m.d)) > 1e-8) {
    base::stop("top.m must be an integer >= 2")
  }
  top.m <- base::as.integer(base::min(base::round(top.m.d), .Machine$integer.max))
  buf.limit <- 2 * base::as.double(top.m)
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
      return(read_grn_edges(src, tool = tool, stream = TRUE, symmetric = symmetric,
                            chunk.rows = chunk.rows, exclude.self = exclude.self))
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
  rep.exact.act.keys <- if (!base::is.null(n.total) && deduplicate == "exact") base::vector("list", n.rep) else NULL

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
    # True power-of-two LSM levelled runs for O(N log N) exact streaming deduplication
    ex.stg.k <- base::list(); ex.stg.m <- base::list(); ex.stg.s <- base::list(); ex.stg.w <- base::list()
    ex.stg.n <- 0L
    ex.lvl.k <- base::list(); ex.lvl.m <- base::list(); ex.lvl.s <- base::list(); ex.lvl.w <- base::list()
    lsm_flush_staging <- function() {
      if (base::length(ex.stg.k) == 0L) return(base::invisible(NULL))
      cur <- .merge_dedup_edges(
        base::unlist(ex.stg.k, use.names = FALSE),
        base::unlist(ex.stg.m, use.names = FALSE),
        base::unlist(ex.stg.s, use.names = FALSE),
        base::unlist(ex.stg.w, use.names = FALSE),
        weight.mode
      )
      ex.stg.k <<- base::list(); ex.stg.m <<- base::list(); ex.stg.s <<- base::list(); ex.stg.w <<- base::list()
      ex.stg.n <<- 0L
      lvl <- 1L
      repeat {
        if (lvl > base::length(ex.lvl.k) || base::is.null(ex.lvl.k[[lvl]])) {
          ex.lvl.k[[lvl]] <<- cur$keys
          ex.lvl.m[[lvl]] <<- cur$mag
          ex.lvl.s[[lvl]] <<- cur$sign
          ex.lvl.w[[lvl]] <<- cur$weights
          break
        }
        cur <- .merge_dedup_edges(
          base::c(ex.lvl.k[[lvl]], cur$keys),
          base::c(ex.lvl.m[[lvl]], cur$mag),
          base::c(ex.lvl.s[[lvl]], cur$sign),
          base::c(ex.lvl.w[[lvl]], cur$weights),
          weight.mode
        )
        ex.lvl.k[lvl] <<- base::list(NULL)
        ex.lvl.m[lvl] <<- base::list(NULL)
        ex.lvl.s[lvl] <<- base::list(NULL)
        ex.lvl.w[lvl] <<- base::list(NULL)
        lvl <- lvl + 1L
      }
      base::invisible(NULL)
    }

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
        md <- .merge_dedup_edges(buf.k, buf.m, buf.s, buf.m, weight.mode)
        n.dup <- nb - base::length(md$keys)
        n.seen <<- base::max(0, n.seen - n.dup)
        n.active <<- base::max(0, n.active - n.dup)
        buf.k <<- md$keys; buf.m <<- md$mag; buf.s <<- md$sign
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
          eq.ord <- eq.idx[base::order(buf.k[eq.idx], method = "radix")]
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
        base::is.finite(w.raw)
      if (exclude.self) valid <- valid & (f.v != t.v)
      if (!base::any(valid)) return(base::invisible(NULL))
      ep <- .canonical_edge_endpoints(f.v[valid], t.v[valid], symmetric)
      f.v <- ep$from; t.v <- ep$to; w.raw <- w.raw[valid]

      for (u in base::unique(f.v)) seen.from.env[[u]] <- TRUE
      for (u in base::unique(t.v)) seen.to.env[[u]] <- TRUE

      ss <- .score_and_sign(w.raw, weight.mode)
      act <- ss$mag > 0
      # Validate ONLY active endpoints against explicit grn_universe BEFORE top.m truncation (matches dense/sparse/edge-list!)
      if (!base::is.null(universe.obj) && base::any(act)) {
        .validate_endpoints_in_universe(f.v[act], t.v[act], universe.obj)
      }

      if (deduplicate == "exact") {
        kk <- .encode_edge_keys(f.v, t.v)
        dd <- .dedup_edges_by_magnitude(kk, w.raw, weight.mode)
        idx.c <- base::length(ex.stg.k) + 1L
        ex.stg.k[[idx.c]] <<- dd$keys
        ex.stg.m[[idx.c]] <<- dd$mag
        ex.stg.s[[idx.c]] <<- dd$sign
        ex.stg.w[[idx.c]] <<- dd$weights
        ex.stg.n <<- ex.stg.n + base::length(dd$keys)
        if (ex.stg.n >= 524288L || idx.c >= 64L) {
          lsm_flush_staging()
        }
        return(base::invisible(NULL))
      }

      n.seen <<- n.seen + base::length(w.raw)
      if (!base::any(act)) return(base::invisible(NULL))
      f.v <- f.v[act]; t.v <- t.v[act]; mm <- ss$mag[act]; sg <- ss$sign[act]
      kk <- .encode_edge_keys(f.v, t.v)

      if (has.floor) {
        at.fl <- mm == floor.w
        if (base::any(at.fl)) {
          fl.pos <- base::which(at.fl)
          m.buf <- base::match(kk[fl.pos], buf.k)
          in.buf <- !base::is.na(m.buf)
          if (base::any(in.buf)) {
            # Resolve equal-magnitude opposite-sign conflict directly in buffer (only when buffered mag == incoming mag; fixes G10!)
            ib.idx <- fl.pos[in.buf]
            bp <- m.buf[in.buf]
            opp <- (buf.m[bp] == mm[ib.idx]) & (buf.s[bp] != 0L) & (sg[ib.idx] != 0L) & (buf.s[bp] != sg[ib.idx])
            if (base::any(opp)) buf.s[bp[opp]] <<- 0L
          }
          dup.fl <- in.buf | (kk[fl.pos] %in% evicted.floor.keys)
          if (base::any(dup.fl)) {
            n.seen <<- base::max(0, n.seen - base::sum(dup.fl))
          }
          new.fl <- !dup.fl
          if (base::any(new.fl)) {
            fl.idx <- fl.pos[new.fl]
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
      lsm_flush_staging()
      non.null <- base::which(!base::vapply(ex.lvl.k, base::is.null, base::logical(1)))
      if (base::length(non.null) > 0L) {
        if (base::length(non.null) == 1L) {
          li <- non.null[1L]
          mg <- base::list(keys = ex.lvl.k[[li]], mag = ex.lvl.m[[li]], sign = ex.lvl.s[[li]], weights = ex.lvl.w[[li]])
        } else {
          mg <- .merge_dedup_edges(
            base::unlist(ex.lvl.k[non.null], use.names = FALSE),
            base::unlist(ex.lvl.m[non.null], use.names = FALSE),
            base::unlist(ex.lvl.s[non.null], use.names = FALSE),
            base::unlist(ex.lvl.w[non.null], use.names = FALSE),
            weight.mode
          )
        }
        n.seen <- base::length(mg$keys)
        act <- mg$mag > 0
        buf.k <- mg$keys[act]; buf.m <- mg$mag[act]; buf.s <- mg$sign[act]
        n.active <- base::length(buf.m)
        if (!base::is.null(rep.exact.act.keys)) rep.exact.act.keys[[r]] <- buf.k
        prune_buffer(force = TRUE)
      }
    } else {
      prune_buffer(force = TRUE)
    }

    o <- base::order(-buf.m, buf.k, method = "radix")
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

  all.from <- base::ls(seen.from.env, all.names = TRUE)
  all.to <- base::ls(seen.to.env, all.names = TRUE)
  univ <- universe.obj
  if (base::is.null(n.total)) {
    if (base::length(all.from) == 0L || base::length(all.to) == 0L) {
      n <- 2
    } else if (symmetric) {
      g <- base::length(base::union(all.from, all.to))
      n <- base::max(2, if (exclude.self) base::as.double(g) * (g - 1) / 2 else base::as.double(g) * (g + 1) / 2, base::max(rep.n.seen))
      if (base::is.null(univ)) univ <- grn_universe(base::union(all.from, all.to), symmetric = TRUE, exclude.self = exclude.self, n.total = n)
    } else {
      n.self <- if (exclude.self) base::length(base::intersect(all.from, all.to)) else 0L
      n.cart <- base::as.double(base::length(all.from)) * base::length(all.to) - n.self
      n <- base::max(2, n.cart, base::max(rep.n.seen))
      if (base::is.null(univ)) univ <- grn_universe(all.from, all.to, symmetric = FALSE, exclude.self = exclude.self, n.total = n)
    }
  } else {
    if (n.total < base::max(rep.n.active)) {
      base::stop("Supplied n.total (", n.total, ") is smaller than maximum observed active edge count (", base::max(rep.n.active), ")")
    }
    if (!base::is.null(rep.exact.act.keys)) {
      n.union.all <- base::length(base::unique(base::unlist(rep.exact.act.keys, use.names = FALSE)))
      if (n.total < n.union.all) {
        base::stop("Supplied n.total (", n.total, ") is smaller than union of observed active edges (", n.union.all, ")")
      }
    }
    n <- n.total
    if (scalar.n.supplied) univ <- NULL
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
          base::is.finite(w.raw)
        if (exclude.self) valid <- valid & (f.v != t.v)
        if (!base::any(valid)) return(base::invisible(NULL))
        ep <- .canonical_edge_endpoints(f.v[valid], t.v[valid], symmetric)
        kk <- .encode_edge_keys(ep$from, ep$to)
        p <- base::match(kk, miss.keys)
        hit <- !base::is.na(p)
        if (base::any(hit)) {
          dd <- .dedup_edges_by_magnitude(p[hit], w.raw[valid][hit], weight.mode)
          idx.m <- dd$keys
          act <- dd$mag > 0
          if (base::any(act)) {
            idx.m <- idx.m[act]; mm <- dd$mag[act]; sg <- dd$sign[act]
            old <- miss.m[idx.m]
            old.s <- miss.s[idx.m]
            upd <- base::is.na(old) | (mm > old)
            if (base::any(upd)) {
              miss.m[idx.m[upd]] <<- mm[upd]
              miss.s[idx.m[upd]] <<- sg[upd]
            }
            tie.opp <- !base::is.na(old) & (mm == old) & (old.s != sg)
            if (base::any(tie.opp)) {
              miss.s[idx.m[tie.opp]] <<- 0L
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
    dec <- .decode_edge_keys(union.keys)
    ep <- .canonical_edge_endpoints(dec$from, dec$to, symmetric)
    edge.table <- tibble::tibble(from = ep$from, to = ep$to)
  }
  cons <- .compute_consensus(X, signs, weight.mode, edge.table)
  cens.mode <- if (base::isTRUE(two.pass)) "two_pass_recovered" else if (is.truncated) "top_m" else "none"
  dedup.mode <- if (deduplicate == "exact") "exact" else "buffer_approximate"

  res <- base::list(
    X = X, ranks = ranks, signs = signs, active.counts = rep.n.active,
    kept = base::seq_len(n.kept), idx = NULL, n = n, n.rep = n.rep,
    top.m = top.m.eff, is.truncated = is.truncated,
    censoring.mode = cens.mode,
    top.weights = top.weights, symmetric = symmetric, exclude.self = exclude.self,
    weight.mode = weight.mode, dims = NULL, rownames = NULL, colnames = NULL,
    input.type = "streaming", edge.table = edge.table, edge.keys = union.keys,
    universe = univ, universe.explicit = !base::is.null(universe.obj),
    n.passes = n.passes, deduplicate = deduplicate,
    deduplication_mode = dedup.mode,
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
  seed = NULL,
  weight.mode = c("magnitude", "signed", "positive"),
  z.min = 0,
  alpha = 0.05,
  null.model = c("exchangeable", "within_target", "within_regulator", "degree_preserving", "expected_degree"),
  calibration = c("exact", "joint", "permutation"),
  n.perm = 199L,
  selection.rule = c("shell", "lcb"),
  min.sign.agreement = 0.6,
  tool = "auto",
  deduplicate = c("buffer", "exact"),
  allow.unresolved.sign = FALSE,
  tie.policy = c("exclude", "include", "break"),
  max.top.m = NULL
) {
  weight.mode <- base::match.arg(weight.mode)
  null.model <- base::match.arg(null.model)
  calibration <- base::match.arg(calibration)
  selection.rule <- base::match.arg(selection.rule)
  deduplicate <- base::match.arg(deduplicate)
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
  top.m.d <- base::as.double(top.m)
  if (!base::is.finite(top.m.d) || top.m.d < 2 || base::abs(top.m.d - base::round(top.m.d)) > 1e-8) {
    base::stop("top.m must be an integer >= 2")
  }
  init.top.m <- base::round(top.m.d)
  max.top.m.val <- NULL
  if (!base::is.null(max.top.m)) {
    max.top.m.val <- base::as.double(max.top.m)
    if (!base::is.finite(max.top.m.val) || max.top.m.val < 2 ||
        base::abs(max.top.m.val - base::round(max.top.m.val)) > 1e-8) {
      base::stop("max.top.m must be a finite integer >= 2")
    }
    max.top.m.val <- base::round(max.top.m.val)
    if (max.top.m.val < init.top.m) {
      base::stop("max.top.m (", max.top.m.val, ") must be >= top.m (", init.top.m, ")")
    }
  }
  cur.top.m <- base::as.integer(base::min(init.top.m, .Machine$integer.max))
  c.factor <- 2^base::as.double(delta)
  total.passes <- base::integer(base::length(sources))

  repeat {
    edges <- prepare_adjacency_edges_streaming(
      sources, top.m = cur.top.m, symmetric = symmetric, n.total = n.total,
      sketch.size = sketch.size, two.pass = two.pass, seed = seed,
      weight.mode = weight.mode, tool = tool, deduplicate = deduplicate
    )
    total.passes <- total.passes + edges$n.passes
    X <- edges$X
    if (similarity.measure == "topset") {
      cb.perm <- if (null.model == "degree_preserving") base::max(199L, base::as.integer(n.perm)) else base::as.integer(n.perm)
      cb.seed <- if (!base::is.null(seed)) seed else 1L
      curves <- calculate_edge_topset(
        edges, delta = delta, null.adjust = null.adjust,
        sign.aware = (weight.mode == "signed"), null.model = null.model,
        n.perm = cb.perm, seed = cb.seed
      )
      if (!base::isTRUE(curves$all.empty) && null.model == "degree_preserving") {
        cal.null <- .calibrate_topset_null(
          edges, curves, delta = delta, sign.aware = (weight.mode == "signed"),
          null.adjust = null.adjust, null.model = null.model, n.perm = cb.perm, seed = cb.seed
        )
        curves$calibration_method <- "curveball_maxz"
        curves$calibration_null <- cal.null
        if (!base::is.null(cal.null)) {
          curves$global_p_value <- cal.null$joint_p_value
          curves$log_global_p_value <- base::log(cal.null$joint_p_value)
        }
      } else if (!base::isTRUE(curves$all.empty) && calibration %in% c("joint", "permutation")) {
        cal.null <- .calibrate_topset_null(
          edges, curves, delta = delta, sign.aware = (weight.mode == "signed"),
          null.adjust = null.adjust, null.model = null.model, n.perm = n.perm, seed = seed
        )
        curves$calibration_method <- calibration
        curves$calibration_null <- cal.null
        if (!base::is.null(cal.null)) {
          curves$global_p_value <- if (calibration == "permutation") cal.null$perm_p_value else cal.null$joint_p_value
          curves$log_global_p_value <- base::log(curves$global_p_value)
        }
      } else {
        curves$calibration_method <- "exact"
      }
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
      selection.rule = selection.rule, min.sign.agreement = min.sign.agreement,
      allow.unresolved.sign = allow.unresolved.sign, tie.policy = tie.policy
    ))

    max.active <- if (!base::is.null(edges$active.counts)) base::max(edges$active.counts) else base::nrow(X)
    safe.bound <- if (similarity.measure == "topset") {
      edges$top.m / (1.5 * c.factor)
    } else {
      edges$top.m / 2
    }
    empty.trunc <- (similarity.measure == "topset") && base::isTRUE(curves$all.empty) && (max.active >= 2)
    cap.m <- if (!base::is.null(max.top.m.val)) {
      base::min(max.top.m.val, edges$n)
    } else {
      base::min(base::max(10 * init.top.m, 500000), edges$n)
    }
    need.widen <- base::isTRUE(adaptive) && base::isTRUE(edges$is.truncated) &&
      (edges$top.m < cap.m) && (edges$top.m < max.active) &&
      (empty.trunc || base::max(out$n.ge) == 0 || base::max(out$n.ge) > safe.bound)
    if (!need.widen) break
    next.top.m <- base::min(4 * base::as.double(edges$top.m), base::as.double(max.active), cap.m, .Machine$integer.max)
    if (next.top.m <= base::as.double(edges$top.m)) break
    cur.top.m <- base::as.integer(next.top.m)
    base::message("  streaming threshold near or unresolved at top.m boundary, retrying with top.m = ", cur.top.m)
  }

  trunc.unresolved <- base::isTRUE(edges$is.truncated) &&
    (base::max(out$n.ge) == 0 || base::max(out$n.ge) > safe.bound)
  trunc.status <- if (!base::isTRUE(edges$is.truncated)) {
    "complete"
  } else if (trunc.unresolved) {
    "budget_truncated_unresolved"
  } else {
    "heuristic_early_stop"
  }
  if (trunc.unresolved && out$status %in% c("no_crossing", "insufficient_evidence")) {
    out$status <- "budget_truncated_unresolved"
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
      truncation_status = trunc.status,
      deduplication_mode = edges$deduplication_mode,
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
        calibration = calibration,
        n.perm = n.perm,
        selection.rule = selection.rule,
        min.sign.agreement = min.sign.agreement,
        allow.unresolved.sign = base::isTRUE(allow.unresolved.sign),
        tie.policy = tie.policy,
        max.top.m = max.top.m.val,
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
#' coordinates on the common eligible support of every compared regulator pair
#' when \code{exclude.self = TRUE}, canonicalises all sparse classes
#' (\code{dsCMatrix}, \code{dgTMatrix}, etc.) to general \code{dgCMatrix} with
#' sparse-native \eqn{O(\text{nnz})} sufficient statistics and cancellation-free
#' direct centering of occupied target columns, and computes
#' representation-, name-, and replicate-order-invariant finite-sample empirical
#' tail p-values with BH \code{q_value} and explicit \code{calibration_status}.
#' By default (\code{null.method = "permutation"}), tests regulator-specific
#' target-profile reproducibility conditional on exact per-replicate active
#' degree under the finite relabelling group
#' \eqn{\mathcal{G}_{\mathrm{deg}} = \prod_{r=1}^R \prod_d S_{C_r(d)}} (all
#' \eqn{\prod_{r=1}^R |C_r(d_{i,r})|} ordered \eqn{R}-tuples permuting
#' regulators strictly within their exact replicate-\eqn{r} degree class
#' \eqn{C_r(d)} across intact replicate matrices; Hemerik & Goeman 2018), using
#' exact mixed-radix enumeration when \eqn{\prod_r |C_r(d_{i,r})| \le
#' \min(B_{\max}, 10000)} and uniform Monte Carlo (or exact Besag-Clifford 1991
#' sequential stopping when \code{adaptive.perm = TRUE}) otherwise. Regulators
#' whose exact degree-conditioned orbit has fewer than 20 elements report
#' \code{calibration_status = "insufficient_null_support"} and abstain unless
#' \code{allow.uncalibrated = TRUE}. Because inference conditions on exact
#' replicate-level degree, persistent degree heterogeneity alone does not
#' generate false discoveries, and a degree class composed solely of identical
#' co-regulated regulators conservatively abstains; \code{null.method =
#' "cross_regulator"} compares against symmetrised exact-degree-matched
#' cross-regulator pairs.
#' @param adj.list list of \code{>= 2} dense or sparse replicate adjacency
#' matrices (regulators x targets) or a \code{noisyr_grn_replicates} object
#' @param method pairwise vector similarity metric: \code{"pearson"} (default),
#' \code{"spearman"}, or \code{"cosine"}
#' @param similarity.threshold minimum mean pairwise similarity required for
#' \code{reproducible = TRUE}; default 0.3
#' @param center.targets logical; robustly standardise each replicate's target
#' columns across non-self regulators via \code{(x - median) / MAD} (falling
#' back to RMS scaling when \code{MAD == 0} on sparse columns) before measuring
#' similarity so shared target-level location and variance scaling do not create
#' spurious correlation between decoy regulators; default \code{TRUE}
#' @param calibrate.null logical; compute empirical \code{p_value} and BH
#' \code{q_value} using \code{null.method}; default \code{TRUE}
#' @param fdr.threshold maximum BH \code{q_value} required alongside
#' \code{similarity.threshold} when \code{calibrate.null = TRUE}; default 0.05
#' @param exclude.self logical; genuinely remove regulator self-edge coordinates
#' on the common eligible support of every compared regulator pair before target
#' centering, ranking, and similarity computation; default \code{TRUE}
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
#' degree-matched group-invariant \eqn{S_P^R} regulator-identity permutations
#' across intact replicate matrices) or \code{"cross_regulator"} (symmetrised
#' degree-matched cross-regulator pairs)
#' @param n.perm number of baseline null draws when
#' \code{null.method = "permutation"}; default \code{500L}
#' @param seed optional integer seed for deterministic permutation nulls
#' (caller RNG state is untouched when \code{seed} is non-\code{NULL}; when
#' \code{NULL}, draws a fresh seed from R's RNG stream); default \code{1L}
#' @param adaptive.perm logical; when \code{TRUE} and \code{null.method = "permutation"},
#' applies exact two-stage Besag-Clifford (1991) sequential permutation
#' refinement up to \code{max.perm} for top candidate regulators so large
#' regulator ensembles (e.g. 20,000 regulators) can reach BH significance
#' without increasing runtime on null regulators; default \code{FALSE}
#' @param max.perm optional maximum sequential permutations per candidate regulator
#' when \code{adaptive.perm = TRUE}; defaults to
#' \code{min(500000L, max(n.perm, ceiling(n_active / fdr.threshold)))}
#' @return A \code{\link[tibble]{tibble}} with one row per regulator containing
#' \code{regulator}, \code{mean_similarity}, \code{min_similarity},
#' \code{max_similarity}, \code{n_active_replicates}, \code{n_valid_pairs},
#' \code{mean_nonzero_targets}, \code{mean_abs_weight_sum}, \code{p_value},
#' \code{q_value}, \code{n_null_pairs}, \code{mc_min_p}, \code{exact_min_p},
#' \code{min_attainable_p}, \code{min_bh_rank_attainable},
#' \code{bh_resolution_adequate}, \code{perm_method}, \code{calibration_status},
#' and \code{reproducible}, with attributes \code{n_perm_for_single_discovery},
#' \code{adaptive_perm_applied}, \code{adaptive_perm_reason},
#' \code{n_degree_strata}, and \code{null_method}.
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
  seed = 1L,
  adaptive.perm = FALSE,
  max.perm = NULL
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

  self.col <- base::rep(NA_integer_, nr)
  if (base::isTRUE(exclude.self)) {
    if (!base::is.null(ref.rn) && !base::is.null(ref.cn)) {
      self.col <- base::match(ref.rn, ref.cn)
    } else if (nr == nc) {
      self.col <- base::seq_len(nr)
    }
  }
  n.elig.vec <- base::as.integer(nc - base::as.integer(!base::is.na(self.col)))
  n.non.self <- base::rep(nr, nc)
  self.row.of.t <- base::rep(NA_integer_, nc)
  if (base::isTRUE(exclude.self) && base::any(!base::is.na(self.col))) {
    si.self <- base::which(!base::is.na(self.col))
    sc.valid <- self.col[si.self]
    n.non.self[sc.valid] <- n.non.self[sc.valid] - 1L
    self.row.of.t[sc.valid] <- si.self
  }

  is.sparse <- base::all(base::vapply(adj.list, base::inherits, base::logical(1), "sparseMatrix")) &&
    base::requireNamespace("Matrix", quietly = TRUE)
  t.mats <- base::vector("list", n.rep)
  raw.t.mats <- base::vector("list", n.rep)
  target.base <- base::vector("list", n.rep)
  raw.nz.mat <- base::matrix(0L, nr, n.rep)
  mean.nz <- base::numeric(nr)
  mean.wsum <- base::numeric(nr)
  has.neg <- FALSE

  for (r in base::seq_len(n.rep)) {
    mr <- adj.list[[r]]
    if (is.sparse) {
      mr.c <- base::suppressWarnings(.canonicalize_sparse_dgC(mr, na.policy = "zero"))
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
      mr.c <- Matrix::drop0(mr.c)
      nnz.per.t <- base::diff(mr.c@p)
      tm.raw <- Matrix::drop0(methods::as(Matrix::t(mr.c), "CsparseMatrix"))
      raw.t.mats[[r]] <- tm.raw
      if (base::length(tm.raw@x) > 0L && base::any(tm.raw@x < 0)) has.neg <- TRUE
      raw.nz.r <- base::diff(tm.raw@p)
      raw.nz.mat[, r] <- raw.nz.r
      mean.nz <- mean.nz + raw.nz.r
      mean.wsum <- mean.wsum + base::as.numeric(Matrix::colSums(base::abs(tm.raw)))
      inv.s <- base::rep(1, nc)
      if (base::isTRUE(center.targets) && nr > 2L) {
        # For sparse columns with nnz * 2 < n.non.self, median == 0 and MAD == 0 strictly;
        # standardise by exact O(nnz) column RMS while preserving 100% sparsity (0 -> 0).
        if (base::length(mr.c@x) > 0L) {
          mr.sq0 <- mr.c
          mr.sq0@x <- mr.c@x * mr.c@x
          ss.raw0 <- base::as.numeric(Matrix::colSums(mr.sq0))
          sparse.nz <- (nnz.per.t > 0L) & (nnz.per.t * 2L < n.non.self) & (n.non.self > 0L)
          if (base::any(sparse.nz)) {
            rms.sp <- base::sqrt(ss.raw0[sparse.nz] / base::as.double(n.non.self[sparse.nz]))
            ok.r <- base::is.finite(rms.sp) & (rms.sp > 0)
            if (base::any(ok.r)) inv.s[base::which(sparse.nz)[ok.r]] <- 1 / rms.sp[ok.r]
          }
        }
        # Any column with median != 0 MUST have >= 50% occupancy (nnz * 2 >= n.non.self).
        # Directly center EVERY med != 0 column so target.base is identically 0 and
        # sparse/dense agree to machine epsilon even at 1 + 1e-10 * rnorm() (fixes R3!).
        dense.t <- base::which(nnz.per.t * 2L >= n.non.self & n.non.self > 0L)
        if (base::length(dense.t) > 0L) {
          direct.center <- base::logical(base::length(dense.t))
          med.d <- base::numeric(base::length(dense.t))
          scale.d <- base::rep(1, base::length(dense.t))
          mr.p <- mr.c@p
          mr.i <- mr.c@i
          mr.x <- mr.c@x
          for (di in base::seq_along(dense.t)) {
            tc <- dense.t[di]
            col.v <- base::numeric(nr)
            p0 <- mr.p[tc] + 1L
            p1 <- mr.p[tc + 1L]
            if (p1 >= p0) col.v[mr.i[p0:p1] + 1L] <- mr.x[p0:p1]
            self.r <- self.row.of.t[tc]
            v.ns <- if (!base::is.na(self.r)) col.v[-self.r] else col.v
            if (base::length(v.ns) > 0L) {
              med.v <- stats::median(v.ns)
              mad.v <- stats::mad(v.ns, center = med.v)
              if (base::is.finite(mad.v) && mad.v > 0) {
                sc.v <- mad.v
              } else {
                rms.v <- base::sqrt(base::mean((v.ns - med.v)^2))
                sc.v <- if (base::is.finite(rms.v) && rms.v > 0) rms.v else 1
              }
              med.d[di] <- med.v
              scale.d[di] <- sc.v
              if (med.v != 0) {
                direct.center[di] <- TRUE
              } else if (sc.v > 0) {
                inv.s[tc] <- 1 / sc.v
              }
            }
          }
          if (base::any(direct.center)) {
            dc.cols <- dense.t[direct.center]
            dc.med <- med.d[direct.center]
            dc.sc <- scale.d[direct.center]
            keep.orig <- !(base::rep.int(base::seq_len(nc), nnz.per.t) %in% dc.cols)
            sm.o <- Matrix::summary(mr.c)
            ii.list <- base::list(if (base::any(keep.orig)) sm.o$i[keep.orig] else base::integer(0))
            jj.list <- base::list(if (base::any(keep.orig)) sm.o$j[keep.orig] else base::integer(0))
            xx.list <- base::list(if (base::any(keep.orig)) sm.o$x[keep.orig] else base::numeric(0))
            for (ki in base::seq_along(dc.cols)) {
              tc <- dc.cols[ki]
              col.v <- base::numeric(nr)
              p0 <- mr.p[tc] + 1L
              p1 <- mr.p[tc + 1L]
              if (p1 >= p0) col.v[mr.i[p0:p1] + 1L] <- mr.x[p0:p1]
              cv <- (col.v - dc.med[ki]) / dc.sc[ki]
              self.r <- self.row.of.t[tc]
              if (!base::is.na(self.r)) cv[self.r] <- 0
              nz.k <- base::which(cv != 0)
              if (base::length(nz.k) > 0L) {
                ii.list[[base::length(ii.list) + 1L]] <- nz.k
                jj.list[[base::length(jj.list) + 1L]] <- base::rep.int(tc, base::length(nz.k))
                xx.list[[base::length(xx.list) + 1L]] <- cv[nz.k]
              }
            }
            mr.c <- Matrix::drop0(Matrix::sparseMatrix(
              i = base::unlist(ii.list, use.names = FALSE),
              j = base::unlist(jj.list, use.names = FALSE),
              x = base::unlist(xx.list, use.names = FALSE),
              dims = base::c(nr, nc)
            ))
          }
          tm.r <- Matrix::drop0(methods::as(Matrix::t(mr.c), "CsparseMatrix"))
        } else {
          tm.r <- tm.raw
        }
        if (base::any(inv.s != 1)) {
          if (base::length(tm.r@x) > 0L) tm.r@x <- tm.r@x * inv.s[tm.r@i + 1L]
        }
        target.base[[r]] <- base::numeric(nc)
      } else {
        tm.r <- tm.raw
        target.base[[r]] <- base::numeric(nc)
      }
      t.mats[[r]] <- tm.r
    } else {
      dm <- base::as.matrix(mr)
      dm[!base::is.finite(dm)] <- 0
      if (base::isTRUE(exclude.self) && base::any(!base::is.na(self.col))) {
        si.s <- base::which(!base::is.na(self.col))
        dm[base::cbind(si.s, self.col[si.s])] <- 0
      }
      if (base::any(dm < 0)) has.neg <- TRUE
      raw.t.mats[[r]] <- base::t(dm)
      for (i in base::seq_len(nr)) {
        sc <- self.col[i]
        vv <- if (!base::is.na(sc)) dm[i, -sc] else dm[i, ]
        nz.i <- base::sum(vv != 0)
        raw.nz.mat[i, r] <- nz.i
        mean.nz[i] <- mean.nz[i] + nz.i
        mean.wsum[i] <- mean.wsum[i] + base::sum(base::abs(vv))
      }
      if (base::isTRUE(center.targets) && nr > 2L) {
        has.self.t <- base::isTRUE(exclude.self) && base::any(!base::is.na(self.col))
        if (!has.self.t) {
          tb <- base::apply(dm, 2L, stats::median)
          mads <- base::vapply(base::seq_len(nc), function(tc) stats::mad(dm[, tc], center = tb[tc]), base::numeric(1))
          sc.v <- base::rep(1, nc)
          ok.m <- base::is.finite(mads) & (mads > 0)
          sc.v[ok.m] <- mads[ok.m]
          zero.m <- !ok.m
          if (base::any(zero.m)) {
            zm.idx <- base::which(zero.m)
            rmss <- base::vapply(zm.idx, function(tc) base::sqrt(base::mean((dm[, tc] - tb[tc])^2)), base::numeric(1))
            ok.r <- base::is.finite(rmss) & (rmss > 0)
            if (base::any(ok.r)) sc.v[zm.idx[ok.r]] <- rmss[ok.r]
          }
          # Direct column subtraction BEFORE scaling matches sparse path to 1e-16 even at 1e12 offset
          dm <- base::sweep(dm, 2L, tb, "-")
          dm <- base::sweep(dm, 2L, sc.v, "/")
        } else {
          for (tc in base::seq_len(nc)) {
            col.v <- dm[, tc]
            self.r <- self.row.of.t[tc]
            v.ns <- if (!base::is.na(self.r)) col.v[-self.r] else col.v
            if (base::length(v.ns) > 0L) {
              med.v <- stats::median(v.ns)
              mad.v <- stats::mad(v.ns, center = med.v)
              if (base::is.finite(mad.v) && mad.v > 0) {
                sc.v <- mad.v
              } else {
                rms.v <- base::sqrt(base::mean((v.ns - med.v)^2))
                sc.v <- if (base::is.finite(rms.v) && rms.v > 0) rms.v else 1
              }
              cv <- (col.v - med.v) / sc.v
              if (!base::is.na(self.r)) cv[self.r] <- 0
              dm[, tc] <- cv
            }
          }
        }
        tm.r <- base::t(dm)
        target.base[[r]] <- base::numeric(nc)
      } else {
        tm.r <- base::t(dm)
        target.base[[r]] <- base::numeric(nc)
      }
      t.mats[[r]] <- tm.r
    }
  }

  # Canonical representation- and permutation-invariant replicate ordering using
  # exact unrounded IEEE-754 entries of raw self-zeroed matrices (zero ULP loss,
  # identical across dense and sparse storage and across all R! replicate orders).
  extract_rep_nz <- function(r) {
    tm <- raw.t.mats[[r]]
    if (is.sparse) {
      xv <- tm@x
      if (base::length(xv) == 0L) return(base::list(lin = base::numeric(0), val = base::numeric(0)))
      ii <- base::as.double(tm@i + 1L)
      jj <- base::as.double(base::rep.int(base::seq_len(nr), base::diff(tm@p)))
      keep <- xv != 0
      if (!base::all(keep)) {
        ii <- ii[keep]; jj <- jj[keep]; xv <- xv[keep]
      }
      base::list(lin = (jj - 1) * base::as.double(nc) + ii, val = xv)
    } else {
      vv <- base::as.numeric(tm)
      nz <- base::which(vv != 0)
      base::list(lin = base::as.double(nz), val = vv[nz])
    }
  }
  fp.mat <- base::matrix(0, n.rep, 6L)
  for (r in base::seq_len(n.rep)) {
    ez <- extract_rep_nz(r)
    xv <- ez$val
    ln <- ez$lin
    fp.mat[r, 6L] <- base::length(xv)
    if (base::length(xv) > 0L) {
      fp.mat[r, 1L] <- base::signif(base::sum(base::abs(xv)), 11L)
      fp.mat[r, 2L] <- base::signif(base::sum(xv), 11L)
      fp.mat[r, 3L] <- base::signif(base::sum(xv * xv), 11L)
      fp.mat[r, 4L] <- base::signif(base::sum(xv * ((ln %% 1000003) * 1e-6)), 11L)
      fp.mat[r, 5L] <- base::signif(base::sum(xv * ((ln %% 999983) * 1e-6)), 11L)
    }
  }
  rep.ord <- base::order(fp.mat[, 1L], fp.mat[, 2L], fp.mat[, 3L], fp.mat[, 4L], fp.mat[, 5L], fp.mat[, 6L])
  if (n.rep >= 2L) {
    cmp_rep_exact <- function(r1, r2) {
      e1 <- extract_rep_nz(r1); e2 <- extract_rep_nz(r2)
      n1 <- base::length(e1$lin); n2 <- base::length(e2$lin)
      if (n1 != n2) return(if (n1 < n2) -1L else 1L)
      if (n1 == 0L) return(0L)
      dl <- base::which(e1$lin != e2$lin)
      if (base::length(dl) > 0L) {
        k <- dl[1L]
        return(if (e1$lin[k] < e2$lin[k]) -1L else 1L)
      }
      dv <- base::which(e1$val != e2$val)
      if (base::length(dv) > 0L) {
        k <- dv[1L]
        return(if (e1$val[k] < e2$val[k]) -1L else 1L)
      }
      0L
    }
    i0 <- 1L
    while (i0 < n.rep) {
      i1 <- i0
      while (i1 < n.rep && base::all(fp.mat[rep.ord[i1 + 1L], ] == fp.mat[rep.ord[i0], ])) i1 <- i1 + 1L
      if (i1 > i0) {
        sub <- rep.ord[i0:i1]
        for (a in 2:base::length(sub)) {
          key <- sub[a]
          b <- a - 1L
          while (b >= 1L && cmp_rep_exact(sub[b], key) > 0L) {
            sub[b + 1L] <- sub[b]
            b <- b - 1L
          }
          sub[b + 1L] <- key
        }
        rep.ord[i0:i1] <- sub
      }
      i0 <- i1 + 1L
    }
  }
  t.mats <- t.mats[rep.ord]
  raw.t.mats <- raw.t.mats[rep.ord]
  target.base <- target.base[rep.ord]
  raw.nz.mat <- raw.nz.mat[, rep.ord, drop = FALSE]

  # Precompute representation- & name-invariant per-regulator content hashes on raw
  # canonically-ordered matrices (bit-identical dense == sparse; full precision).
  reg.content.hash <- base::numeric(nr)
  reg.content.hash2 <- base::numeric(nr)
  row.w.hash <- (base::seq_len(nc) %% 1000003) * 1e-6
  row.w.hash2 <- ((base::seq_len(nc) * 7L + 13L) %% 999983) * 1e-6
  for (r in base::seq_len(n.rep)) {
    tm <- raw.t.mats[[r]]
    if (is.sparse) {
      if (base::length(tm@x) > 0L) {
        tm.w <- tm
        tm.w@x <- tm@x * row.w.hash[tm@i + 1L]
        reg.content.hash <- reg.content.hash + base::as.double(r) * base::as.numeric(Matrix::colSums(tm.w))
        tm.w@x <- tm@x * row.w.hash2[tm@i + 1L]
        reg.content.hash2 <- reg.content.hash2 + base::as.double(r * r) * base::as.numeric(Matrix::colSums(tm.w))
      }
    } else {
      reg.content.hash <- reg.content.hash + base::as.double(r) * base::as.numeric(base::crossprod(row.w.hash, tm))
      reg.content.hash2 <- reg.content.hash2 + base::as.double(r * r) * base::as.numeric(base::crossprod(row.w.hash2, tm))
    }
  }
  base::rm(raw.t.mats)

  # Scale-safe unit vector builder for dense / Spearman path (handles 1e-200 .. 1e200 & 1e12 offsets)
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
      if (raw.nz.mat[i, r] == 0L) next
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
      nz.b[k] <- raw.nz.mat[i, r]
      ws.b[k] <- base::sum(base::abs(v.sub))
      u.sub <- v.sub - mu.sub
      if (method == "spearman") {
        u.sub <- base::rank(u.sub, ties.method = "average")
      }
      if (method != "cosine") {
        if (base::min(u.sub) == base::max(u.sub)) next
        u.sub <- u.sub - base::mean(u.sub)
      }
      max.a <- base::max(base::abs(u.sub))
      if (!base::is.finite(max.a) || max.a <= 0) next
      u.sc <- u.sub / max.a
      nrm <- base::sqrt(base::sum(u.sc * u.sc))
      if (base::is.finite(nrm) && nrm > 0) {
        if (!base::is.na(sc)) {
          U[-sc, k] <- u.sc / nrm
        } else {
          U[, k] <- u.sc / nrm
        }
        act[k] <- TRUE
      }
    }
    base::list(U = U, act = act, nz = nz.b, ws = ws.b)
  }

  n.pairs.total <- base::as.double(n.rep) * (n.rep - 1) / 2
  active.mat <- base::matrix(FALSE, nr, n.rep)
  pair.sims <- base::matrix(NA_real_, nr, base::as.integer(n.pairs.total))

  # Fast scale- & offset-stable sparse-native O(nnz) path for Pearson / Cosine (fixes R3 & R4!)
  if (is.sparse && method %in% c("pearson", "cosine")) {
    sum.u <- base::matrix(0, nr, n.rep)
    ss.u  <- base::matrix(0, nr, n.rep)

    for (r in base::seq_len(n.rep)) {
      tm <- t.mats[[r]]
      nz.r <- base::diff(tm@p)

      # 1. Eliminate large constant offsets on fully-populated sparse columns for Pearson
      if (method == "pearson" && base::length(tm@x) > 0L) {
        full.cols <- base::which(nz.r == n.elig.vec & n.elig.vec >= 2L & raw.nz.mat[, r] > 0L)
        if (base::length(full.cols) > 0L) {
          xv <- tm@x
          pp <- tm@p
          for (fc in full.cols) {
            i0 <- pp[fc] + 1L; i1 <- pp[fc + 1L]
            if (i1 >= i0) {
              seg <- xv[i0:i1]
              xv[i0:i1] <- seg - base::mean(seg)
            }
          }
          tm@x <- xv
        }
      }

      # 2. Scale-normalize sparse columns to O(1) to prevent 1e-14 underflow and 1e12+ overflow
      if (base::length(tm@x) > 0L) {
        col.id <- base::rep.int(base::seq_len(nr), nz.r)
        max.abs <- base::numeric(nr)
        ax <- base::abs(tm@x)
        o.c <- base::order(col.id, -ax)
        first.c <- !base::duplicated(col.id[o.c])
        max.abs[col.id[o.c][first.c]] <- ax[o.c][first.c]
        pos.s <- max.abs > 0
        if (base::any(pos.s)) {
          inv.c <- base::ifelse(pos.s, 1 / max.abs, 1)
          tm@x <- tm@x * inv.c[col.id]
        }
      }
      t.mats[[r]] <- tm
      sum.v <- base::as.numeric(Matrix::colSums(tm))
      if (method == "pearson") {
        # Exact non-negative Chan-Golub-LeVeque two-group SS (zero catastrophic cancellation!)
        mean.nz.r <- base::ifelse(nz.r > 0L, sum.v / nz.r, 0)
        if (base::length(tm@x) > 0L) {
          col.id <- base::rep.int(base::seq_len(nr), nz.r)
          diff.x <- tm@x - mean.nz.r[col.id]
          tm.d <- tm
          tm.d@x <- diff.x * diff.x
          ss.within <- base::as.numeric(Matrix::colSums(tm.d))
        } else {
          ss.within <- base::numeric(nr)
        }
        n0 <- base::pmax(0, base::as.double(n.elig.vec) - base::as.double(nz.r))
        ss.between <- (base::as.double(nz.r) * n0 / base::pmax(1, base::as.double(n.elig.vec))) * mean.nz.r * mean.nz.r
        ss.u[, r] <- ss.within + ss.between
      } else {
        ss.u[, r] <- base::as.numeric(Matrix::colSums(tm * tm))
      }
      sum.u[, r] <- sum.v
      active.mat[, r] <- (n.elig.vec >= 2L) & (raw.nz.mat[, r] > 0L) &
        (nz.r > 0L) & base::is.finite(ss.u[, r]) & (ss.u[, r] > 1e-24)
    }

    p.idx <- 0L
    for (a in base::seq_len(n.rep - 1L)) {
      tma <- t.mats[[a]]
      for (b in (a + 1L):n.rep) {
        p.idx <- p.idx + 1L
        tmb <- t.mats[[b]]
        both <- active.mat[, a] & active.mat[, b]
        if (!base::any(both)) next
        dot.uu <- base::as.numeric(Matrix::colSums(tma * tmb))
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

  p.val <- base::rep(NA_real_, nr)
  q.val <- base::rep(NA_real_, nr)
  n.null.pairs <- base::integer(nr)
  mc.min.p <- base::rep(NA_real_, nr)
  exact.min.p <- base::rep(NA_real_, nr)
  min.att.p <- base::rep(NA_real_, nr)
  perm.method <- base::rep("uncalibrated", nr)
  cal.status <- base::rep("uncalibrated", nr)
  eval.ok <- base::is.finite(mean.sim)
  n.deg.strata <- 0L
  adapt.applied <- FALSE
  adapt.reason <- if (!base::isTRUE(adaptive.perm)) {
    "disabled_by_user"
  } else if (!base::isTRUE(calibrate.null)) {
    "calibrate_null_false"
  } else if (null.method != "permutation") {
    "null_method_not_permutation"
  } else if (n.perm < 20L) {
    "n_perm_below_20"
  } else {
    "no_active_regulators"
  }

  # Exact vectorized common-support self-coordinate adjustment for dense C_ac = crossprod(Ua, Ub)
  adjust_common_support_C <- function(C.ac, Ua, Ub, idx.regs) {
    if (!base::isTRUE(exclude.self)) return(C.ac)
    sc.sub <- self.col[idx.regs]
    if (!base::any(!base::is.na(sc.sub))) return(C.ac)
    ns <- base::length(idx.regs)
    ne.sub <- base::as.double(n.elig.vec[idx.regs])
    has.sc <- !base::is.na(sc.sub)
    # Va[a, b] = Ua[sc_b, a] (0 when sc_b is NA or sc_b == sc_a); Vb[a, b] = Ub[sc_a, b]
    Va <- base::matrix(0, ns, ns)
    Vb <- base::matrix(0, ns, ns)
    if (base::any(has.sc)) {
      j.sc <- base::which(has.sc)
      Va[, j.sc] <- base::t(Ua[sc.sub[j.sc], , drop = FALSE])
      Vb[j.sc, ] <- Ub[sc.sub[j.sc], , drop = FALSE]
      base::diag(Va) <- 0
      base::diag(Vb) <- 0
    }
    same.sc <- base::outer(sc.sub, sc.sub, function(x, y) !base::is.na(x) & !base::is.na(y) & x == y)
    if (base::any(same.sc)) {
      Va[same.sc] <- 0
      Vb[same.sc] <- 0
    }
    drop.a <- base::matrix(base::rep(has.sc, each = ns), ns, ns) & !same.sc
    drop.b <- base::matrix(base::rep(has.sc, times = ns), ns, ns) & !same.sc
    if (method == "cosine") {
      sa <- base::pmax(0, 1 - Va * Va)
      sb <- base::pmax(0, 1 - Vb * Vb)
      ok <- (sa > 1e-12) & (sb > 1e-12)
      out <- base::matrix(0, ns, ns)
      out[ok] <- C.ac[ok] / base::sqrt(sa[ok] * sb[ok])
      # Recompute numerically marginal cells directly on common support (avoids 1 - Va^2 cancellation)
      marg <- base::which((drop.a | drop.b) & (sa < 1e-4 | sb < 1e-4), arr.ind = TRUE)
      if (base::nrow(marg) > 0L) {
        for (mi in base::seq_len(base::nrow(marg))) {
          ii <- marg[mi, 1L]; jj <- marg[mi, 2L]
          ex <- base::unique(stats::na.omit(base::c(sc.sub[ii], sc.sub[jj])))
          va <- Ua[-ex, ii]; vb <- Ub[-ex, jj]
          na2 <- base::sum(va * va); nb2 <- base::sum(vb * vb)
          out[ii, jj] <- if (na2 > 0 && nb2 > 0) base::sum(va * vb) / base::sqrt(na2 * nb2) else 0
        }
      }
      return(base::pmin(base::pmax(out, -1), 1))
    }
    ne.a.m <- base::matrix(base::rep(ne.sub, times = ns), ns, ns)
    ne.b.m <- base::matrix(base::rep(ne.sub, each = ns), ns, ns)
    n.com <- base::as.double(nc) - base::as.double(base::matrix(base::rep(has.sc, times = ns), ns, ns)) -
      base::as.double(base::matrix(base::rep(has.sc, each = ns), ns, ns)) + base::as.double(same.sc)
    fac.a <- base::ifelse(drop.a & ne.a.m > 1, ne.a.m / base::pmax(1, ne.a.m - 1), 0)
    fac.b <- base::ifelse(drop.b & ne.b.m > 1, ne.b.m / base::pmax(1, ne.b.m - 1), 0)
    sa <- base::pmax(0, 1 - (Va * Va) * fac.a)
    sb <- base::pmax(0, 1 - (Vb * Vb) * fac.b)
    ok <- (n.com >= 2) & (sa > 1e-12) & (sb > 1e-12)
    out <- base::matrix(0, ns, ns)
    out[ok] <- (C.ac[ok] - (Va[ok] * Vb[ok]) / n.com[ok]) / base::sqrt(sa[ok] * sb[ok])
    marg <- base::which((drop.a | drop.b) & (n.com >= 2) & (sa < 1e-4 | sb < 1e-4), arr.ind = TRUE)
    if (base::nrow(marg) > 0L) {
      for (mi in base::seq_len(base::nrow(marg))) {
        ii <- marg[mi, 1L]; jj <- marg[mi, 2L]
        ex <- base::unique(stats::na.omit(base::c(sc.sub[ii], sc.sub[jj])))
        va <- Ua[-ex, ii]; vb <- Ub[-ex, jj]
        va <- va - base::mean(va); vb <- vb - base::mean(vb)
        na2 <- base::sum(va * va); nb2 <- base::sum(vb * vb)
        out[ii, jj] <- if (na2 > 1e-24 && nb2 > 1e-24) base::sum(va * vb) / base::sqrt(na2 * nb2) else 0
      }
    }
    base::pmin(base::pmax(out, -1), 1)
  }

  # Exact per-replicate degree-conditioned finite group G_deg = prod_r prod_d S_{C_r(d)}
  # with O(R * n_act) compact storage (zero quadratic peer expansion; exact Hemerik-Goeman validity).
  canonical_reg_order <- function(idx.vec) {
    if (base::length(idx.vec) <= 1L) return(idx.vec)
    ord.v <- base::order(
      mean.nz[idx.vec],
      base::signif(mean.sim[idx.vec], 11L),
      base::signif(min.sim[idx.vec], 11L),
      base::signif(max.sim[idx.vec], 11L),
      reg.content.hash[idx.vec],
      reg.content.hash2[idx.vec]
    )
    idx.vec[ord.v]
  }

  build_exact_deg_group <- function(deg.ord, global.ids = TRUE) {
    n.v <- base::length(deg.ord)
    cls.mem   <- base::matrix(0L, n.v, n.rep)
    cls.start <- base::matrix(0L, n.v, n.rep)
    cls.len   <- base::matrix(0L, n.v, n.rep)
    deg.keys  <- base::matrix(0L, n.v, n.rep)
    for (r in base::seq_len(n.rep)) {
      nz.r <- raw.nz.mat[deg.ord, r]
      act.r <- active.mat[deg.ord, r]
      ne.r <- n.elig.vec[deg.ord]
      # Exact per-replicate integer active-degree key (-2L for inactive regulators in rep r;
      # exact integer nz.r for every active regulator, without pooling distinct saturated degrees).
      dk <- base::ifelse(!act.r, -2L, nz.r)
      deg.keys[, r] <- dk
      ord.r <- base::order(dk, base::seq_len(n.v))
      dk.s <- dk[ord.r]
      cls.mem[, r] <- if (base::isTRUE(global.ids)) (deg.ord[ord.r] - 1L) else (ord.r - 1L)
      b.st <- base::c(1L, base::which(dk.s[-1L] != dk.s[-n.v]) + 1L)
      b.en <- base::c(b.st[-1L] - 1L, n.v)
      b.ln <- b.en - b.st + 1L
      pos.start <- base::rep.int(b.st - 1L, b.ln)
      pos.len   <- base::rep.int(b.ln, b.ln)
      cls.start[ord.r, r] <- pos.start
      cls.len[ord.r, r]   <- pos.len
    }
    prof.keys <- base::apply(deg.keys, 1L, base::paste, collapse = ":")
    base::list(
      cls_members = cls.mem,
      cls_start = cls.start,
      cls_len = cls.len,
      n_strata = base::as.integer(base::length(base::unique(prof.keys))),
      prof_keys = prof.keys
    )
  }

  compute_pair_C_matrix <- function(a, b, idx.regs, U.a, U.b) {
    if (method == "spearman" && base::isTRUE(exclude.self) && base::any(!base::is.na(self.col[idx.regs]))) {
      # Exact tie-aware common-support Spearman ranking in C99 (fixes P0.3B!)
      Xa <- if (is.sparse) base::as.matrix(t.mats[[a]][, idx.regs, drop = FALSE]) else t.mats[[a]][, idx.regs, drop = FALSE]
      Xb <- if (is.sparse) base::as.matrix(t.mats[[b]][, idx.regs, drop = FALSE]) else t.mats[[b]][, idx.regs, drop = FALSE]
      base::storage.mode(Xa) <- "double"
      base::storage.mode(Xb) <- "double"
      sc.s <- base::as.integer(self.col[idx.regs])
      C.ab <- .Call(.C_noisyr_spearman_common_c, Xa, Xb, sc.s, sc.s)
      act.a <- active.mat[idx.regs, a]
      act.b <- active.mat[idx.regs, b]
      if (!base::all(act.a)) C.ab[!act.a, ] <- 0
      if (!base::all(act.b)) C.ab[, !act.b] <- 0
      base::storage.mode(C.ab) <- "double"
      return(C.ab)
    }
    C.ab <- base::crossprod(U.a, U.b)
    C.ab <- base::pmin(base::pmax(C.ab, -1), 1)
    C.ab <- adjust_common_support_C(C.ab, U.a, U.b, idx.regs)
    base::storage.mode(C.ab) <- "double"
    C.ab
  }

  if (base::isTRUE(calibrate.null)) {
    act.idx <- base::which(eval.ok)
    if (null.method == "permutation") {
      n.act <- base::length(act.idx)
      if (n.act > 0L) {
        B <- n.perm
        h.stop.bc <- 10L
        do.adapt <- base::isTRUE(adaptive.perm) && B >= 20L
        b.max.use <- if (do.adapt) {
          if (!base::is.null(max.perm)) {
            base::max(B, base::as.integer(max.perm))
          } else {
            base::as.integer(base::min(500000, base::max(base::as.double(B),
              base::ceiling(base::as.double(n.act) / base::max(1e-6, fdr.threshold)))))
          }
        } else {
          B
        }
        seed.use <- if (!base::is.null(seed)) base::as.integer(seed)[1L] else {
          base::sample.int(.Machine$integer.max, 1L)
        }

        deg.ord <- canonical_reg_order(act.idx)
        use.sparse.c <- is.sparse && method %in% c("pearson", "cosine") &&
          base::exists(".C_noisyr_sparse_regperm_c", inherits = TRUE)

        if (use.sparse.c) {
          grp <- build_exact_deg_group(deg.ord, global.ids = TRUE)
          n.deg.strata <- grp$n_strata
          p.list <- base::lapply(t.mats, function(m) m@p)
          i.list <- base::lapply(t.mats, function(m) m@i)
          x.list <- base::lapply(t.mats, function(m) m@x)
          iprm <- base::as.integer(base::c(B, base::as.integer(do.adapt), b.max.use, h.stop.bc,
                                           seed.use, base::as.integer(method == "pearson"), nc))
          reg.res <- .Call(
            .C_noisyr_sparse_regperm_c,
            p.list, i.list, x.list,
            base::as.integer(deg.ord),
            grp$cls_members, grp$cls_start, grp$cls_len,
            sum.u, ss.u, active.mat, base::as.integer(self.col),
            base::as.integer(n.elig.vec), base::as.double(mean.sim[deg.ord]), iprm
          )
        } else {
          grp <- build_exact_deg_group(deg.ord, global.ids = FALSE)
          n.deg.strata <- grp$n_strata
          U.all <- base::lapply(base::seq_len(n.rep), function(r) build_norm_block(r, deg.ord)$U)
          C.list <- base::vector("list", base::as.integer(n.pairs.total))
          pidx <- 0L
          for (a in base::seq_len(n.rep - 1L)) {
            Ua <- U.all[[a]]
            for (c.rep in (a + 1L):n.rep) {
              pidx <- pidx + 1L
              C.list[[pidx]] <- compute_pair_C_matrix(a, c.rep, deg.ord, Ua, U.all[[c.rep]])
            }
          }
          iprm <- base::as.integer(base::c(B, base::as.integer(do.adapt), b.max.use, h.stop.bc,
                                           seed.use, n.rep, n.act, 0L))
          reg.res <- .Call(
            .C_noisyr_dense_regperm_c,
            C.list, base::as.integer(deg.ord),
            grp$cls_members, grp$cls_start, grp$cls_len,
            base::as.double(mean.sim[deg.ord]), iprm
          )
        }

        mode.labels <- c("insufficient_null_support", "exact_enumeration", "fixed_mc",
                         "adaptive_stopped", "adaptive_max_budget")
        n.adapt.refined <- 0L
        n.exact.used <- 0L
        any.cal <- FALSE
        # Guard degenerate <2-coordinate common support for Pearson/Spearman under exclude.self
        # (e.g. nc <= 3 with overlapping self-targets: off-diagonal cor is undefined while diagonal has 2 coords).
        degen.cor.support <- method %in% c("pearson", "spearman") && base::isTRUE(exclude.self) && nc < 4L
        for (ei in base::seq_len(n.act)) {
          i <- deg.ord[ei]
          if (degen.cor.support && !base::is.na(self.col[i]) &&
              base::any(!base::is.na(self.col[deg.ord]) & self.col[deg.ord] != self.col[i])) {
            n.null.pairs[i] <- 0L
            perm.method[i] <- "insufficient_null_support"
            exact.min.p[i] <- NA_real_
            mc.min.p[i] <- NA_real_
            min.att.p[i] <- NA_real_
            cal.status[i] <- "insufficient_null_support"
            next
          }
          m.ex <- reg.res$m_exact[ei]
          drw <- reg.res$n_draws[ei]
          exc <- reg.res$exceed[ei]
          md <- reg.res$perm_mode[ei]
          n.null.pairs[i] <- drw
          perm.method[i] <- mode.labels[md + 1L]
          exact.min.p[i] <- if (base::is.finite(m.ex) && m.ex > 0) 1 / m.ex else NA_real_
          if (md > 0L && !base::is.na(exc) && drw >= 20L && base::is.finite(m.ex) && m.ex >= 20) {
            if (md == 1L) {
              # Exact group enumeration over ALL m^R elements (identity included: exc >= 1)
              mc.min.p[i] <- 1 / base::as.double(drw)
              min.att.p[i] <- exact.min.p[i]
              p.val[i] <- base::max(exact.min.p[i], base::as.double(exc) / base::as.double(drw))
              n.exact.used <- n.exact.used + 1L
            } else if (md == 3L) {
              # Exact Besag-Clifford sequential stopping: p = h_stop / drw
              mc.min.p[i] <- 1 / (base::as.double(b.max.use) + 1)
              min.att.p[i] <- base::max(mc.min.p[i], exact.min.p[i])
              p.val[i] <- base::as.double(exc) / base::as.double(drw)
              n.adapt.refined <- n.adapt.refined + 1L
            } else {
              # Fixed MC (md == 2) or adaptive max-budget reached (md == 4): Phipson-Smyth (1+exc)/(drw+1)
              b.cap <- base::as.double(if (do.adapt) b.max.use else B)
              mc.min.p[i] <- 1 / (b.cap + 1)
              min.att.p[i] <- base::max(mc.min.p[i], exact.min.p[i])
              p.val[i] <- (1 + base::as.double(exc)) / (base::as.double(drw) + 1)
              if (md == 4L && drw > B) n.adapt.refined <- n.adapt.refined + 1L
            }
            cal.status[i] <- "calibrated"
            any.cal <- TRUE
          } else {
            mc.min.p[i] <- if (drw > 0L) 1 / (base::as.double(drw) + 1) else NA_real_
            min.att.p[i] <- if (base::is.finite(mc.min.p[i]) && base::is.finite(exact.min.p[i])) {
              base::max(mc.min.p[i], exact.min.p[i])
            } else {
              exact.min.p[i]
            }
            cal.status[i] <- "insufficient_null_support"
          }
        }
        if (do.adapt) {
          if (!any.cal) {
            adapt.applied <- FALSE
            adapt.reason <- "insufficient_null_support"
          } else if (n.adapt.refined > 0L) {
            adapt.applied <- TRUE
            adapt.reason <- "applied"
          } else if (n.exact.used == base::sum(cal.status == "calibrated")) {
            adapt.applied <- FALSE
            adapt.reason <- "exact_enumeration_used"
          } else {
            adapt.applied <- FALSE
            adapt.reason <- "no_regulator_required_refinement"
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
      # Symmetrised, replicate-order- and name-invariant exact-degree-matched cross-regulator empirical null
      n.act.regs <- base::length(act.idx)
      if (n.act.regs >= 3L) {
        deg.ord.cr <- canonical_reg_order(act.idx)
        grp.cr <- build_exact_deg_group(deg.ord.cr, global.ids = FALSE)
        strata.list <- base::unname(base::split(deg.ord.cr, grp.cr$prof_keys))
        n.deg.strata <- base::length(strata.list)
        for (s.idx in strata.list) {
          ms <- base::length(s.idx)
          if (ms > max.null.regs) {
            pick <- base::unique(base::as.integer(base::round(base::seq(1, ms, length.out = max.null.regs))))
            null.idx <- s.idx[pick]
          } else {
            null.idx <- s.idx
          }
          n.null.r <- base::length(null.idx)
          if (n.null.r < 3L) {
            cal.status[s.idx] <- "insufficient_null_support"
            perm.method[s.idx] <- "insufficient_null_support"
            next
          }
          U.null <- base::lapply(base::seq_len(n.rep), function(r) build_norm_block(r, null.idx)$U)
          C.null.sum <- base::matrix(0, n.null.r, n.null.r)
          for (a in base::seq_len(n.rep - 1L)) {
            for (b in (a + 1L):n.rep) {
              cab <- compute_pair_C_matrix(a, b, null.idx, U.null[[a]], U.null[[b]])
              C.null.sum <- C.null.sum + 0.5 * (cab + base::t(cab))
            }
          }
          C.null.mean <- C.null.sum / n.pairs.total
          base::diag(C.null.mean) <- NA_real_
          ns <- C.null.mean[base::upper.tri(C.null.mean)]
          ns <- ns[base::is.finite(ns)]
          B.s <- base::length(ns)
          for (i in s.idx) {
            n.null.pairs[i] <- B.s
            if (B.s >= 20L) {
              mc.min.p[i] <- 1 / (base::as.double(B.s) + 1)
              exact.min.p[i] <- mc.min.p[i]
              min.att.p[i] <- mc.min.p[i]
              p.val[i] <- (1 + base::sum(ns >= mean.sim[i] - 1e-12)) / (base::as.double(B.s) + 1)
              cal.status[i] <- "calibrated"
              perm.method[i] <- "cross_regulator"
            } else {
              mc.min.p[i] <- if (B.s > 0L) 1 / (base::as.double(B.s) + 1) else NA_real_
              exact.min.p[i] <- mc.min.p[i]
              min.att.p[i] <- mc.min.p[i]
              cal.status[i] <- "insufficient_null_support"
              perm.method[i] <- "insufficient_null_support"
            }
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
        perm.method[eval.ok] <- "insufficient_null_support"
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

  n.cal.tot <- base::sum(cal.status == "calibrated")
  min.bh.rank <- base::ifelse(
    (cal.status == "calibrated") & base::is.finite(min.att.p) & n.cal.tot > 0L,
    base::as.integer(base::ceiling(base::as.double(n.cal.tot) * min.att.p / base::max(1e-12, fdr.threshold))),
    NA_integer_
  )
  bh.res.ok <- (cal.status == "calibrated") & base::is.finite(min.att.p) &
    (n.cal.tot > 0L) & !base::is.na(min.bh.rank) & (min.bh.rank <= 1L)
  n.perm.single <- if (n.cal.tot > 0L) base::as.integer(base::ceiling(base::as.double(n.cal.tot) / base::max(1e-12, fdr.threshold)) - 1) else NA_integer_

  out.tbl <- tibble::tibble(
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
    mc_min_p = mc.min.p,
    exact_min_p = exact.min.p,
    min_attainable_p = min.att.p,
    min_bh_rank_attainable = min.bh.rank,
    bh_resolution_adequate = bh.res.ok,
    perm_method = perm.method,
    calibration_status = cal.status,
    reproducible = base::as.logical(reprod)
  )
  base::attr(out.tbl, "n_perm_for_single_discovery") <- n.perm.single
  base::attr(out.tbl, "adaptive_perm_applied") <- adapt.applied
  base::attr(out.tbl, "adaptive_perm_reason") <- adapt.reason
  base::attr(out.tbl, "n_degree_strata") <- n.deg.strata
  base::attr(out.tbl, "null_method") <- null.method
  out.tbl
}
