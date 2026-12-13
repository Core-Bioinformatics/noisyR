# noisyR interactive app: count matrix and GRN adjacency approaches
# Launch with noisyr::run_noisyr_app()
library(shiny)
library(bslib)
library(plotly)

# Functions come from the installed package, or from an environment supplied
# through shinyOptions(noisyr_functions = ...) when developing from source
nr <- getShinyOption("noisyr_functions", asNamespace("noisyr"))
max_cores_cap <- getShinyOption(
  "noisyr_max_cores",
  min(4L, max(1L, parallel::detectCores(), na.rm = TRUE))
)
max_matrix_entries <- getShinyOption("noisyr_max_matrix_entries", 2e7)
max_grn_edges_ui <- getShinyOption("noisyr_max_grn_edges", 2e6)
quiet <- function(expr) suppressMessages(suppressWarnings(expr))

# Spreadsheet formula-injection guard (OWASP) with injective prefix escaping:
# Every string starting with a dangerous character OR "'" receives a leading "'"
# so distinct identifiers (e.g. "=id" -> "'=id" vs "'=id" -> "''=id") never collide (fixes S1!).
sanitize_csv_strings <- function(df) {
  dangerous <- c("=", "+", "-", "@", "\t", "\r", "\n", "'")
  guard <- function(v) {
    if (!is.character(v)) return(v)
    first <- substr(v, 1L, 1L)
    bad <- !is.na(v) & nzchar(v) & (first %in% dangerous)
    if (any(bad)) v[bad] <- paste0("'", v[bad])
    v
  }
  if (is.matrix(df)) {
    if (!is.null(rownames(df))) rownames(df) <- guard(rownames(df))
    if (!is.null(colnames(df))) colnames(df) <- guard(colnames(df))
    return(df)
  }
  out <- as.data.frame(df, stringsAsFactors = FALSE)
  if (!is.null(rownames(out))) rownames(out) <- guard(rownames(out))
  names(out) <- guard(names(out))
  for (i in seq_along(out)) {
    if (is.factor(out[[i]])) out[[i]] <- as.character(out[[i]])
    out[[i]] <- guard(out[[i]])
  }
  out
}

subsample_vec <- function(x, max_n = 20000L) {
  if (length(x) <= max_n) return(x)
  x[seq.int(1L, length(x), length.out = max_n)]
}

simulate_counts <- function(n.genes = 8000L, n.samples = 6L, seed = 42L) {
  has.seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has.seed) old.seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (has.seed) assign(".Random.seed", old.seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  mu <- stats::rlnorm(n.genes, meanlog = 3, sdlog = 2)
  m <- vapply(seq_len(n.samples), function(j) {
    stats::rnbinom(n.genes, mu = mu * stats::runif(1, 0.7, 1.3), size = 2)
  }, numeric(n.genes))
  dimnames(m) <- list(paste0("gene", seq_len(n.genes)), paste0("sample", seq_len(n.samples)))
  m
}

read_counts <- function(path, name, first_col_ids = TRUE) {
  sep <- if (grepl("\\.(tsv|txt)(\\.gz)?$", name, ignore.case = TRUE)) "\t" else ","
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  df <- utils::read.delim(con, sep = sep, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(df) < 2L) stop("Count file must contain at least 2 sample columns.")
  used_ids <- isTRUE(first_col_ids) || !is.numeric(df[[1L]])
  if (used_ids) {
    if (ncol(df) < 3L) stop("Count file with gene ID column must contain at least 2 sample columns.")
    rownames(df) <- make.unique(as.character(df[[1L]]))
    df <- df[, -1L, drop = FALSE]
  }
  if (as.double(nrow(df)) * as.double(ncol(df)) > max_matrix_entries) {
    stop("Count matrix exceeds UI entry budget (", format(max_matrix_entries, scientific = FALSE),
         " entries); run noisyr_counts() directly in R for very large matrices.")
  }
  mat <- nr$cast_matrix_to_numeric(as.matrix(df))
  list(matrix = mat, used_first_col_ids = used_ids)
}

read_edgelist <- function(path, name) {
  sep <- if (grepl("\\.(tsv|txt)(\\.gz)?$", name, ignore.case = TRUE)) "\t" else ","
  tbl <- nr$read_grn_edges(path, sep = sep, stream = FALSE)
  if (nrow(tbl) > max_grn_edges_ui) {
    stop("Edge list exceeds UI row budget (", format(max_grn_edges_ui, scientific = FALSE),
         " edges); use noisyr_adjacency_streaming() directly in R for larger networks.")
  }
  tbl
}

simulate_grn_demo <- function(g = 60L, n.true = 80L, n.rep = 4L, seed = 42L) {
  has.seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has.seed) old.seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (has.seed) assign(".Random.seed", old.seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  genes <- sprintf("G%03d", seq_len(g))
  cand <- which(row(matrix(0, g, g)) != col(matrix(0, g, g)))
  true.idx <- sample(cand, n.true)
  base.sig <- stats::rlnorm(n.true, meanlog = 2.4, sdlog = 0.25)
  true.sgn <- sample(c(-1, 1), n.true, replace = TRUE)
  make_one <- function(scale_noise = 1) {
    m <- matrix(stats::rnorm(g * g, mean = 0, sd = 0.5 * scale_noise),
                g, g, dimnames = list(genes, genes))
    m[true.idx] <- m[true.idx] + true.sgn * base.sig * stats::rlnorm(n.true, 0, 0.2)
    diag(m) <- 0
    m
  }
  list(
    adj.list = lapply(seq_len(n.rep), function(i) make_one()),
    full.adj = make_one(scale_noise = 0.5),
    rep.names = paste0("fold_", seq_len(n.rep)),
    label = sprintf("Simulated signed directed GRN (%d genes, %d replicates, %d true edges)", g, n.rep, n.true),
    is.demo = TRUE,
    file.sep = ",",
    has.full = TRUE
  )
}

methods.threshold <- nr$get_methods_calculate_noise_threshold()
methods.threshold.grn <- methods.threshold[!grepl("^Density", methods.threshold)]
methods.similarity <- nr$get_methods_correlation_distance()

step_card <- function(title, ...) card(card_header(title), ...)

ui <- page_navbar(
  title = "noisyR v2",
  theme = bs_theme(version = 5, bootswatch = "flatly"),
  nav_panel(
    "1 · Data",
    layout_sidebar(
      sidebar = sidebar(
        fileInput("counts_file", "Count matrix (CSV/TSV/gz, genes x samples)",
                  accept = c(".csv", ".tsv", ".txt", ".gz")),
        checkboxInput("first_col_ids", "First column contains gene IDs", TRUE),
        helpText("Replacing or failing to upload data clears cached similarity/threshold fits."),
        actionButton("use_demo", "Use simulated demo data", class = "btn-outline-primary")
      ),
      layout_columns(
        value_box("Genes", textOutput("n_genes")),
        value_box("Samples", textOutput("n_samples")),
        value_box("Zero entries", textOutput("pct_zero"))
      ),
      layout_columns(
        step_card("Library sizes", plotlyOutput("libsize_plot", height = 300)),
        step_card("Expression distribution (log2 counts + 1)", plotlyOutput("density_plot", height = 300))
      )
    )
  ),
  nav_panel(
    "2 · Similarity",
    layout_sidebar(
      sidebar = sidebar(
        selectInput("similarity_measure", "Similarity measure", methods.similarity,
                    selected = "correlation_pearson"),
        numericInput("window_length", "Genes per window", value = NA, min = 2),
        helpText("Leave empty for the default (10% of genes)."),
        sliderInput("step_fraction", "Step (fraction of window)", 0.01, 0.5, 0.05, 0.01),
        numericInput("n_cores", "Cores", value = 1L, min = 1L, max = max_cores_cap),
        actionButton("run_similarity", "Compute similarity", class = "btn-primary"),
        hr(),
        actionButton("run_optimise", "Suggest window length (slower)", class = "btn-outline-secondary")
      ),
      step_card("Similarity of each sliding window to the other samples",
                plotlyOutput("similarity_plot", height = 420)),
      step_card("Window length optimisation (Jensen-Shannon divergence)",
                textOutput("optimise_result"))
    )
  ),
  nav_panel(
    "3 · Threshold",
    layout_sidebar(
      sidebar = sidebar(
        selectInput("method_chosen", "Threshold method", methods.threshold, selected = "Boxplot-IQR"),
        sliderInput("similarity_threshold", "Similarity threshold", 0, 1, 0.25, 0.01),
        numericInput("binsize", "Boxplot bin size (log2)", 0.1, min = 0.01, step = 0.05),
        helpText("The slider updates instantly: curves are computed once per method."),
        hr(),
        actionButton("run_stats", "Compare all methods", class = "btn-outline-primary"),
        helpText("Click a heatmap cell to select that method and threshold.")
      ),
      layout_columns(
        col_widths = c(8, 4),
        step_card("Threshold read-off per sample", plotlyOutput("threshold_plot", height = 420)),
        step_card("Noise thresholds", tableOutput("threshold_table"),
                  textOutput("threshold_cv"))
      ),
      step_card("Coefficient of variation of thresholds across samples (lower = more consistent)",
                plotlyOutput("stats_heatmap", height = 360))
    )
  ),
  nav_panel(
    "4 · Denoise",
    layout_sidebar(
      sidebar = sidebar(
        checkboxInput("filter_only", "Filter noisy genes only (keep raw counts for DE)", FALSE),
        checkboxInput("add_threshold", "Add threshold to all entries (else floor at threshold)", TRUE),
        checkboxInput("average_threshold", "Use the average threshold across samples", TRUE),
        checkboxInput("remove_noisy", "Remove genes below the threshold in all samples", TRUE),
        checkboxInput("csv_safe", "Spreadsheet-safe CSV export (escape leading =/+/-/@)", TRUE),
        downloadButton("download_matrix", "Denoised matrix (CSV)"),
        downloadButton("download_script", "Reproducible R script")
      ),
      layout_columns(
        value_box("Genes kept", textOutput("genes_kept")),
        value_box("Genes removed", textOutput("genes_removed")),
        value_box("Threshold used", textOutput("threshold_used"))
      ),
      step_card("Expression before and after denoising (log2 counts + 1)",
                plotlyOutput("denoise_plot", height = 380))
    )
  ),
  nav_panel(
    "5 · GRN Adjacency",
    layout_sidebar(
      sidebar = sidebar(
        fileInput("grn_files", "Replicate edge lists (2+ CSV/TSV/gz/Parquet)",
                  multiple = TRUE, accept = c(".csv", ".tsv", ".txt", ".gz", ".parquet")),
        fileInput("grn_full_file", "Optional full-data edge list (CSV/TSV/gz/Parquet)",
                  accept = c(".csv", ".tsv", ".txt", ".gz", ".parquet")),
        actionButton("grn_clear_full", "Clear full-data network", class = "btn-outline-secondary btn-sm"),
        actionButton("grn_use_demo", "Use simulated signed GRN demo", class = "btn-outline-primary"),
        hr(),
        selectInput("grn_measure", "Reproducibility statistic",
                    choices = c("Top-set overlap (recommended)" = "topset",
                                "Sliding-window concordance" = "concordance"),
                    selected = "topset"),
        selectInput("grn_weight_mode", "Weight mode",
                    choices = c("Magnitude (|weight|)" = "magnitude",
                                "Signed (require matching sign)" = "signed",
                                "Positive weights only" = "positive"),
                    selected = "magnitude"),
        selectInput("grn_null_model", "Null model (top-set mode)",
                    choices = c("Exchangeable (global)" = "exchangeable",
                                "Within target" = "within_target",
                                "Within regulator" = "within_regulator",
                                "Degree preserving (Curveball MCMC)" = "degree_preserving",
                                "Expected degree (Sinkhorn exploratory)" = "expected_degree"),
                    selected = "exchangeable"),
        selectInput("grn_calibration", "Calibration (top-set mode)",
                    choices = c("Exact FWER (default)" = "exact",
                                "Joint replicate-confirmed minP" = "joint",
                                "Full-universe permutation" = "permutation"),
                    selected = "exact"),
        checkboxInput("grn_symmetric", "Undirected / symmetric network", FALSE),
        checkboxInput("grn_null_adjust", "Subtract analytical independence null", TRUE),
        numericInput("grn_top_m", "Top-M pre-filter (empty = all)", value = NA, min = 20),
        numericInput("grn_n_total", "Total candidate edges n (optional)", value = NA, min = 10),
        selectInput("grn_method", "Threshold method (concordance mode)", methods.threshold.grn, selected = "Boxplot-IQR"),
        sliderInput("grn_delta", "Rank tolerance delta (c = 2^delta)", 0, 3, 1, 0.25),
        actionButton("grn_run", "Compute reproducibility curves", class = "btn-primary"),
        hr(),
        checkboxInput("grn_auto_thr", "Auto-calibrate threshold (top-set mode)", FALSE),
        sliderInput("grn_sim_thr", "Excess reproducibility threshold (instant)", 0.05, 0.95, 0.30, 0.02),
        helpText("Slider updates K and selected edges within the valid fitted rank domain."),
        checkboxInput("grn_csv_safe", "Spreadsheet-safe CSV export", TRUE),
        downloadButton("grn_download_edges", "Denoised edges (CSV)"),
        downloadButton("grn_download_tsv", "Raw machine-readable TSV"),
        downloadButton("grn_download_script", "Reproducible GRN script")
      ),
      uiOutput("grn_status_banner"),
      uiOutput("grn_overlap_warn"),
      layout_columns(
        value_box("Selected edges (K)", textOutput("grn_k_edges")),
        value_box("Candidate edges evaluated", textOutput("grn_n_kept")),
        value_box("Max replicate overlap (Jaccard)", textOutput("grn_jaccard"))
      ),
      layout_columns(
        col_widths = c(8, 4),
        step_card("Cross-replicate GRN reproducibility curves", plotlyOutput("grn_concordance_plot", height = 400)),
        step_card("Per-replicate summary", tableOutput("grn_rep_table"),
                  textOutput("grn_source_label"))
      ),
      step_card("Top denoised edges (first 100 rows)", tableOutput("grn_edges_preview"))
    )
  )
)

server <- function(input, output, session) {
  # Atomic count-data state + generation counter (invalidated on ANY upload attempt/replacement)
  counts_gen <- reactiveVal(0L)
  counts_state <- reactiveVal(NULL)
  counts_fit <- reactiveVal(NULL)
  stats_fit <- reactiveVal(NULL)
  optim_fit <- reactiveVal(NULL)

  counts <- reactive({
    st <- counts_state()
    if (is.null(st)) NULL else st$matrix
  })

  observeEvent(input$counts_file, {
    counts_gen(counts_gen() + 1L)
    # Invalidate previous fits immediately even if the replacement upload fails (fixes S2)
    counts_fit(NULL)
    stats_fit(NULL)
    optim_fit(NULL)
    parsed <- tryCatch(
      read_counts(input$counts_file$datapath, input$counts_file$name,
                  first_col_ids = isTRUE(input$first_col_ids)),
      error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL }
    )
    if (!is.null(parsed)) {
      sep <- if (grepl("\\.(tsv|txt)(\\.gz)?$", input$counts_file$name, ignore.case = TRUE)) "\t" else ","
      counts_state(list(
        gen = counts_gen(),
        matrix = parsed$matrix, name = input$counts_file$name, sep = sep,
        first_col_ids = parsed$used_first_col_ids, is.demo = FALSE
      ))
    } else {
      counts_state(NULL)
    }
  })

  observeEvent(input$use_demo, {
    counts_gen(counts_gen() + 1L)
    counts_state(list(
      gen = counts_gen(),
      matrix = simulate_counts(), name = "demo", sep = ",",
      first_col_ids = TRUE, is.demo = TRUE
    ))
    counts_fit(NULL)
    stats_fit(NULL)
    optim_fit(NULL)
  })

  # Clear cached comparison heatmap whenever binsize changes (fixes S2)
  observeEvent(input$binsize, {
    stats_fit(NULL)
  }, ignoreInit = TRUE)

  output$n_genes <- renderText(if (is.null(counts())) "-" else format(nrow(counts()), big.mark = ","))
  output$n_samples <- renderText(if (is.null(counts())) "-" else ncol(counts()))
  output$pct_zero <- renderText(if (is.null(counts())) "-" else sprintf("%.1f%%", 100 * mean(counts() == 0)))

  output$libsize_plot <- renderPlotly({
    req(counts())
    plot_ly(x = colnames(counts()), y = colSums(counts()), type = "bar") |>
      layout(xaxis = list(title = ""), yaxis = list(title = "total counts"))
  })
  output$density_plot <- renderPlotly({
    req(counts())
    m <- counts()
    p <- plot_ly()
    for (j in seq_len(ncol(m))) {
      v <- subsample_vec(log2(pmax(m[, j], 0) + 1))
      d <- stats::density(v, na.rm = TRUE)
      p <- add_lines(p, x = d$x, y = d$y, name = colnames(m)[j])
    }
    layout(p, xaxis = list(title = "log2(count + 1)"), yaxis = list(title = "density"))
  })

  # Step 2: similarity
  observeEvent(input$run_similarity, {
    req(counts_state())
    st <- counts_state()
    m <- st$matrix
    window <- if (is.na(input$window_length)) NULL else input$window_length
    nc <- min(max_cores_cap, max(1L, as.integer(input$n_cores)))
    snames <- if (is.null(colnames(m))) paste0("sample", seq_len(ncol(m))) else colnames(m)
    es <- withProgress(message = "Computing window similarities...", {
      quiet(nr$calculate_expression_similarity_counts(
        m, similarity.measure = input$similarity_measure,
        n.elements.per.window = window, n.step.fraction = input$step_fraction,
        n.cores = nc
      ))
    })
    fin.y <- es$expression.levels.similarity[is.finite(es$expression.levels.similarity)]
    if (length(fin.y) > 0L) {
      hi <- max(1, ceiling(stats::quantile(fin.y, 0.95, names = FALSE) * 10) / 10)
      step.s <- if (hi > 2) round(hi / 100, 2) else 0.01
      val.s <- if (hi > 1 && input$similarity_threshold <= 1) min(hi, round(stats::median(fin.y), 2)) else min(hi, input$similarity_threshold)
      updateSliderInput(session, "similarity_threshold", min = 0, max = hi, value = val.s, step = max(0.01, step.s))
    }
    counts_fit(list(
      gen = st$gen,
      matrix = m,
      source = st,
      sample_names = snames,
      summary = es,
      params = list(
        similarity.measure = input$similarity_measure,
        n.elements.per.window = window,
        n.step.fraction = input$step_fraction
      )
    ))
    stats_fit(NULL)
  })

  output$similarity_plot <- renderPlotly({
    req(counts_fit())
    fit <- counts_fit()
    es <- fit$summary
    p <- plot_ly()
    for (j in seq_len(ncol(es$expression.levels))) {
      p <- add_lines(p, x = log2(pmax(es$expression.levels[, j], 0) + 1),
                     y = es$expression.levels.similarity[, j],
                     name = fit$sample_names[j])
    }
    layout(p, xaxis = list(title = "window mean expression, log2(count + 1)"),
           yaxis = list(title = fit$params$similarity.measure))
  })

  observeEvent(input$run_optimise, {
    req(counts())
    nc <- min(max_cores_cap, max(1L, as.integer(input$n_cores)))
    w <- withProgress(message = "Optimising window length...", {
      grDevices::pdf(NULL)
      on.exit(grDevices::dev.off(), add = TRUE)
      quiet(nr$optimise_window_length(
        counts(), similarity.measure = input$similarity_measure,
        iteration.number = 20L, n.cores = nc, seed = 42L
      ))
    })
    optim_fit(w)
    if (!is.null(w)) updateNumericInput(session, "window_length", value = w)
  })
  output$optimise_result <- renderText({
    req(input$run_optimise > 0)
    w <- optim_fit()
    if (is.null(w)) "No stable window length found; try fewer iterations or a finer search."
    else paste("Suggested window length:", w, "genes (filled in on the left, recompute to use it).")
  })

  # Step 3: thresholds
  curves <- reactive({
    req(counts_fit())
    quiet(nr$calculate_noise_threshold_curves(
      counts_fit()$summary, method.chosen = input$method_chosen,
      binsize = input$binsize
    ))
  })
  noise_thresholds <- reactive({
    req(curves())
    quiet(nr$noise_thresholds_from_curves(curves(), input$similarity_threshold))
  })

  output$threshold_plot <- renderPlotly({
    req(counts_fit())
    fit <- counts_fit()
    es <- fit$summary
    thr <- rep_len(noise_thresholds(), ncol(es$expression.levels))
    p <- plot_ly()
    for (j in seq_len(ncol(es$expression.levels))) {
      p <- add_lines(p, x = log2(pmax(es$expression.levels[, j], 0) + 1),
                     y = es$expression.levels.similarity[, j],
                     name = fit$sample_names[j], legendgroup = j, line = list(width = 1))
    }
    xs <- log2(pmax(thr[is.finite(thr)], 0) + 1)
    shapes <- c(
      list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                y0 = input$similarity_threshold, y1 = input$similarity_threshold,
                line = list(dash = "dash", color = "black"))),
      lapply(xs, function(x) list(type = "line", yref = "paper", y0 = 0, y1 = 1,
                                  x0 = x, x1 = x, line = list(color = "grey", width = 1)))
    )
    layout(p, shapes = shapes, xaxis = list(title = "log2(count + 1)"),
           yaxis = list(title = "similarity"))
  })
  output$threshold_table <- renderTable({
    req(counts_fit())
    thr <- noise_thresholds()
    data.frame(
      sample = if (length(thr) == 1L) "all (fixed)" else counts_fit()$sample_names,
      threshold = thr
    )
  }, digits = 1)
  output$threshold_cv <- renderText({
    req(counts_fit())
    thr <- noise_thresholds()
    fin <- thr[is.finite(thr)]
    if (length(fin) > 1L && mean(fin) > 0) sprintf("CV across samples: %.3f", stats::sd(fin) / mean(fin)) else ""
  })

  observeEvent(input$run_stats, {
    req(counts_fit())
    st <- withProgress(message = "Evaluating all methods...", {
      quiet(nr$calculate_noise_threshold_method_statistics(
        counts_fit()$summary, similarity.threshold.sequence = seq(0.05, 0.6, 0.05),
        method.chosen.sequence = methods.threshold[!grepl("^Density", methods.threshold)],
        binsize = input$binsize
      ))
    })
    stats_fit(st)
  })
  output$stats_heatmap <- renderPlotly({
    req(stats_fit())
    st <- stats_fit()
    st$method.full <- paste(st$approach, st$method, sep = "-")
    plot_ly(st, x = ~similarity.threshold, y = ~method.full, z = ~noise.threshold.coefficient.of.variation,
            type = "heatmap", colorscale = "Viridis", source = "stats",
            text = ~sprintf("mean threshold %.1f", noise.threshold.mean), hoverinfo = "x+y+z+text") |>
      layout(xaxis = list(title = "similarity threshold"), yaxis = list(title = "")) |>
      event_register("plotly_click")
  })
  observe({
    req(stats_fit())
    click <- suppressWarnings(event_data("plotly_click", source = "stats"))
    req(!is.null(click), !is.null(click$x), !is.null(click$y))
    updateSelectInput(session, "method_chosen", selected = click$y)
    updateSliderInput(session, "similarity_threshold", value = click$x)
  })

  # Step 4: denoising
  denoised <- reactive({
    req(counts_fit())
    quiet(nr$remove_noise_from_matrix(
      counts_fit()$matrix, noise_thresholds(),
      add.threshold = input$add_threshold,
      average.threshold = input$average_threshold,
      remove.noisy.features = input$remove_noisy,
      filter.only = isTRUE(input$filter_only)
    ))
  })
  output$genes_kept <- renderText({ req(counts_fit()); format(nrow(denoised()), big.mark = ",") })
  output$genes_removed <- renderText({ req(counts_fit()); format(nrow(counts_fit()$matrix) - nrow(denoised()), big.mark = ",") })
  output$threshold_used <- renderText({
    req(counts_fit())
    thr <- noise_thresholds()
    fin <- thr[is.finite(thr)]
    if (length(fin) == 0L) "NA (insufficient evidence)"
    else if (input$average_threshold || length(fin) == 1L) round(mean(fin))
    else paste(round(range(fin)), collapse = "-")
  })
  output$denoise_plot <- renderPlotly({
    req(counts_fit(), denoised(), length(denoised()) >= 2L)
    before <- stats::density(subsample_vec(log2(pmax(as.vector(counts_fit()$matrix), 0) + 1)), na.rm = TRUE)
    after <- stats::density(subsample_vec(log2(pmax(as.vector(denoised()), 0) + 1)), na.rm = TRUE)
    plot_ly() |>
      add_lines(x = before$x, y = before$y, name = "before") |>
      add_lines(x = after$x, y = after$y, name = "after") |>
      layout(xaxis = list(title = "log2(count + 1)"), yaxis = list(title = "density"))
  })
  output$download_matrix <- downloadHandler(
    filename = function() "noisyR_denoised_counts.csv",
    content = function(file) {
      req(counts_fit(), denoised())
      out <- if (isTRUE(input$csv_safe)) sanitize_csv_strings(denoised()) else denoised()
      utils::write.csv(out, file)
    }
  )
  output$download_script <- downloadHandler(
    filename = function() "noisyR_analysis.R",
    content = function(file) {
      req(counts_fit())
      fit <- counts_fit()
      p <- fit$params
      src <- fit$source
      load.lines <- if (isTRUE(src$is.demo)) {
        c(
          "set.seed(42)",
          "mu <- stats::rlnorm(8000, meanlog = 3, sdlog = 2)",
          "expression.matrix <- vapply(1:6, function(j) stats::rnbinom(8000, mu = mu * stats::runif(1, 0.7, 1.3), size = 2), numeric(8000))",
          "dimnames(expression.matrix) <- list(paste0('gene', 1:8000), paste0('sample', 1:6))"
        )
      } else {
        c(
          sprintf("df <- utils::read.delim(%s, sep = %s, check.names = FALSE, stringsAsFactors = FALSE)",
                  deparse(src$name), deparse(src$sep)),
          if (isTRUE(src$first_col_ids)) "rownames(df) <- make.unique(as.character(df[[1]])); df <- df[, -1, drop = FALSE]" else "# All columns treated as numeric counts",
          "expression.matrix <- cast_matrix_to_numeric(as.matrix(df))"
        )
      }
      writeLines(c(
        "library(noisyr)",
        load.lines,
        sprintf("expression.summary <- calculate_expression_similarity_counts(expression.matrix, similarity.measure = %s, n.elements.per.window = %s, n.step.fraction = %s)",
                deparse(p$similarity.measure), deparse(p$n.elements.per.window), deparse(p$n.step.fraction)),
        sprintf("noise.thresholds <- calculate_noise_threshold(expression.summary, similarity.threshold = %s, method.chosen = %s, binsize = %s)",
                deparse(input$similarity_threshold), deparse(input$method_chosen), deparse(input$binsize)),
        sprintf("expression.matrix.denoised <- remove_noise_from_matrix(expression.matrix, noise.thresholds, add.threshold = %s, average.threshold = %s, remove.noisy.features = %s, filter.only = %s)",
                deparse(isTRUE(input$add_threshold)), deparse(isTRUE(input$average_threshold)),
                deparse(isTRUE(input$remove_noisy)), deparse(isTRUE(input$filter_only)))
      ), file)
    }
  )

  # Step 5: GRN Adjacency (strictly atomic generation-tracked state; fixes S2 & S3)
  grn_gen <- reactiveVal(0L)
  grn_data <- reactiveVal(NULL)
  grn_fit <- reactiveVal(NULL)
  grn_full_cleared <- reactiveVal(FALSE)

  observeEvent(input$grn_files, {
    grn_gen(grn_gen() + 1L)
    grn_fit(NULL)
    if (is.null(input$grn_files) || nrow(input$grn_files) == 0L) {
      cur <- grn_data()
      if (!is.null(cur) && !isTRUE(cur$is.demo) && !isTRUE(cur$is.demo.replicates)) {
        grn_data(NULL)
      }
      return()
    }
    if (nrow(input$grn_files) < 2L) {
      showNotification("Please upload at least 2 replicate edge-list files.", type = "warning")
      grn_data(NULL)
      return()
    }
    parsed <- tryCatch({
      adj.list <- lapply(seq_len(nrow(input$grn_files)), function(i) {
        read_edgelist(input$grn_files$datapath[i], input$grn_files$name[i])
      })
      use.full <- !is.null(input$grn_full_file) && !isTRUE(grn_full_cleared())
      full.adj <- if (use.full) {
        read_edgelist(input$grn_full_file$datapath, input$grn_full_file$name)
      } else {
        NULL
      }
      list(
        gen = grn_gen(),
        adj.list = adj.list,
        full.adj = full.adj,
        rep.names = tools::file_path_sans_ext(input$grn_files$name),
        file.names = input$grn_files$name,
        full.name = if (use.full) input$grn_full_file$name else NULL,
        label = sprintf("Uploaded %d replicate edge lists%s",
                        length(adj.list),
                        if (!is.null(full.adj)) " + full-data network" else ""),
        is.demo = FALSE
      )
    }, error = function(e) {
      showNotification(conditionMessage(e), type = "error")
      NULL
    })
    grn_data(parsed)
  }, ignoreNULL = FALSE, ignoreInit = TRUE)

  observeEvent(input$grn_full_file, {
    cur <- grn_data()
    if (is.null(cur)) return()
    grn_gen(grn_gen() + 1L)
    grn_fit(NULL)
    if (is.null(input$grn_full_file)) {
      grn_full_cleared(TRUE)
      cur$gen <- grn_gen()
      cur$full.adj <- NULL
      cur$full.name <- NULL
      cur$label <- sprintf("%s (no full-data network)",
                           if (isTRUE(cur$is.demo) || isTRUE(cur$is.demo.replicates)) "Demo replicates"
                           else paste("Uploaded", length(cur$adj.list), "replicates"))
      grn_data(cur)
      return()
    }
    grn_full_cleared(FALSE)
    full.adj <- tryCatch(
      read_edgelist(input$grn_full_file$datapath, input$grn_full_file$name),
      error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL }
    )
    if (!is.null(full.adj)) {
      cur$gen <- grn_gen()
      cur$full.adj <- full.adj
      cur$full.name <- input$grn_full_file$name
      cur$is.demo.replicates <- isTRUE(cur$is.demo) || isTRUE(cur$is.demo.replicates)
      cur$is.demo <- FALSE
      cur$label <- sprintf("%s + uploaded full network (%s)",
                           if (isTRUE(cur$is.demo.replicates)) "Demo replicates" else paste("Uploaded", length(cur$adj.list), "replicates"),
                           input$grn_full_file$name)
      grn_data(cur)
    } else {
      # Invalid replacement MUST clear any previous full network (fixes S2!)
      cur$gen <- grn_gen()
      cur$full.adj <- NULL
      cur$full.name <- NULL
      cur$label <- sprintf("%s (full network upload failed; cleared)",
                           if (isTRUE(cur$is.demo) || isTRUE(cur$is.demo.replicates)) "Demo replicates"
                           else paste("Uploaded", length(cur$adj.list), "replicates"))
      grn_data(cur)
    }
  }, ignoreNULL = FALSE)

  observeEvent(input$grn_clear_full, {
    cur <- grn_data()
    if (is.null(cur)) return()
    grn_full_cleared(TRUE)
    grn_gen(grn_gen() + 1L)
    cur$gen <- grn_gen()
    cur$full.adj <- NULL
    cur$full.name <- NULL
    cur$label <- if (isTRUE(cur$is.demo) || isTRUE(cur$is.demo.replicates)) {
      "Simulated signed directed GRN replicates (no full-data network)"
    } else {
      sprintf("Uploaded %d replicate edge lists", length(cur$adj.list))
    }
    grn_data(cur)
    grn_fit(NULL)
  })

  observeEvent(input$grn_use_demo, {
    grn_full_cleared(FALSE)
    grn_gen(grn_gen() + 1L)
    demo <- simulate_grn_demo()
    demo$gen <- grn_gen()
    grn_data(demo)
    grn_fit(NULL)
  })

  # Invalidate cached GRN fit whenever any fit-defining parameter changes (fixes S2!)
  observeEvent(list(
    input$grn_symmetric, input$grn_top_m, input$grn_n_total,
    input$grn_measure, input$grn_method, input$grn_delta,
    input$grn_null_adjust, input$grn_weight_mode,
    input$grn_null_model, input$grn_calibration
  ), {
    gf <- grn_fit()
    if (is.null(gf)) return()
    p <- gf$params
    top.m <- if (is.na(input$grn_top_m)) NULL else as.integer(input$grn_top_m)
    n.tot <- if (is.na(input$grn_n_total)) NULL else as.numeric(input$grn_n_total)
    null.mod <- if (!is.null(input$grn_null_model)) input$grn_null_model else "exchangeable"
    cal.mod <- if (!is.null(input$grn_calibration)) input$grn_calibration else "exact"
    changed <- !identical(isTRUE(input$grn_symmetric), p$symmetric) ||
      !identical(top.m, p$top.m) ||
      !identical(n.tot, p$n.total) ||
      !identical(input$grn_measure, p$similarity.measure) ||
      !identical(input$grn_method, p$method.chosen) ||
      !identical(input$grn_delta, p$delta) ||
      !identical(isTRUE(input$grn_null_adjust), p$null.adjust) ||
      !identical(input$grn_weight_mode, p$weight.mode) ||
      !identical(null.mod, p$null.model) ||
      !identical(cal.mod, p$calibration)
    if (isTRUE(changed)) grn_fit(NULL)
  }, ignoreInit = TRUE)

  observeEvent(input$grn_run, {
    req(grn_data())
    # Invalidate prior fit BEFORE attempting refit so failed refits NEVER leave stale state (fixes S2!)
    grn_fit(NULL)
    gd <- grn_data()
    top.m <- if (is.na(input$grn_top_m)) NULL else as.integer(input$grn_top_m)
    n.tot <- if (is.na(input$grn_n_total)) NULL else as.numeric(input$grn_n_total)
    nc <- min(max_cores_cap, max(1L, as.integer(input$n_cores)))
    sim.thr <- if (isTRUE(input$grn_auto_thr) && input$grn_measure == "topset") "auto" else input$grn_sim_thr
    null.mod <- if (!is.null(input$grn_null_model)) input$grn_null_model else "exchangeable"
    cal.mod <- if (!is.null(input$grn_calibration)) input$grn_calibration else "exact"
    fit.seed <- 42L

    res <- tryCatch(
      withProgress(message = "Computing GRN reproducibility curves...", {
        quiet(nr$noisyr_adjacency(
          adj.list = gd$adj.list,
          symmetric = isTRUE(input$grn_symmetric),
          top.m = top.m,
          n.total = n.tot,
          full.adj = gd$full.adj,
          similarity.measure = input$grn_measure,
          method.chosen = input$grn_method,
          similarity.threshold = sim.thr,
          delta = input$grn_delta,
          null.adjust = isTRUE(input$grn_null_adjust),
          n.cores = nc,
          warn.overlap = FALSE,
          weight.mode = input$grn_weight_mode,
          null.model = null.mod,
          calibration = cal.mod,
          seed = fit.seed
        ))
      }),
      error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL }
    )
    if (is.null(res)) return()
    c.fac <- 2^as.double(input$grn_delta)
    eff.top.m <- if (isTRUE(res$edges$is.truncated)) res$edges$top.m else NULL
    valid.k.max <- if (isTRUE(res$edges$is.truncated)) {
      floor(as.double(res$edges$top.m) / c.fac)
    } else {
      as.double(res$edges$n)
    }
    auto.widened <- !is.null(top.m) && !identical(eff.top.m, top.m)
    if (auto.widened) {
      updateNumericInput(session, "grn_top_m", value = if (is.null(eff.top.m)) NA else eff.top.m)
    }
    grn_fit(list(
      gen = gd$gen,
      edges = res$edges,
      summary = res$summary,
      curves = res$curves,
      full.adj = gd$full.adj,
      rep.names = gd$rep.names,
      label = gd$label,
      source = gd,
      valid_k_max = valid.k.max,
      effective_top_m = eff.top.m,
      requested_top_m = top.m,
      auto_widened = auto.widened,
      truncation_status = res$truncation_status,
      params = list(
        symmetric = isTRUE(input$grn_symmetric),
        top.m = eff.top.m,
        n.total = n.tot,
        similarity.measure = input$grn_measure,
        method.chosen = input$grn_method,
        delta = input$grn_delta,
        null.adjust = isTRUE(input$grn_null_adjust),
        weight.mode = input$grn_weight_mode,
        null.model = null.mod,
        calibration = cal.mod,
        seed = fit.seed
      )
    ))
  })

  # Automatic adaptive refit when threshold change reaches a cached truncated top.m domain (fixes S3!)
  observeEvent(list(input$grn_sim_thr, input$grn_auto_thr), {
    gf <- grn_fit()
    if (is.null(gf) || !isTRUE(gf$edges$is.truncated)) return()
    p <- gf$params
    sim.thr <- if (isTRUE(input$grn_auto_thr) && p$similarity.measure == "topset") "auto" else input$grn_sim_thr
    sel.cur <- tryCatch(
      quiet(nr$adjacency_edges_from_curves(
        gf$curves, gf$edges, similarity.threshold = sim.thr, full.adj = gf$full.adj
      )),
      error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL }
    )
    if (is.null(sel.cur)) return()
    c.fac <- 2^as.double(p$delta)
    safe.b <- if (identical(p$similarity.measure, "topset")) gf$edges$top.m / (1.5 * c.fac) else gf$edges$top.m / 2
    last.grid.k <- if (!is.null(gf$curves$grid.k) && length(gf$curves$grid.k) > 0L) max(gf$curves$grid.k) else Inf
    needs.widen <- any(sel.cur$n.ge > safe.b) || any(sel.cur$n.ge >= 0.9 * gf$valid_k_max) ||
      any(sel.cur$n.ge >= last.grid.k) || (max(sel.cur$n.ge) == 0)
    if (!isTRUE(needs.widen)) return()
    gd <- gf$source
    nc <- min(max_cores_cap, max(1L, as.integer(input$n_cores)))
    res <- tryCatch(
      quiet(nr$noisyr_adjacency(
        adj.list = gd$adj.list,
        symmetric = p$symmetric,
        top.m = p$top.m,
        n.total = p$n.total,
        full.adj = gd$full.adj,
        similarity.measure = p$similarity.measure,
        method.chosen = p$method.chosen,
        similarity.threshold = sim.thr,
        delta = p$delta,
        null.adjust = p$null.adjust,
        n.cores = nc,
        warn.overlap = FALSE,
        weight.mode = p$weight.mode,
        null.model = p$null.model,
        calibration = p$calibration,
        seed = p$seed
      )),
      error = function(e) {
        showNotification(paste("Adaptive refit failed; invalidated stale truncated fit:", conditionMessage(e)), type = "error")
        NULL
      }
    )
    if (is.null(res)) {
      grn_fit(NULL)
      return()
    }
    eff.top.m <- if (isTRUE(res$edges$is.truncated)) res$edges$top.m else NULL
    valid.k.max <- if (isTRUE(res$edges$is.truncated)) {
      floor(as.double(res$edges$top.m) / c.fac)
    } else {
      as.double(res$edges$n)
    }
    auto.widened <- !identical(eff.top.m, gf$requested_top_m)
    if (auto.widened) {
      updateNumericInput(session, "grn_top_m", value = if (is.null(eff.top.m)) NA else eff.top.m)
    }
    p$top.m <- eff.top.m
    grn_fit(list(
      gen = gd$gen,
      edges = res$edges,
      summary = res$summary,
      curves = res$curves,
      full.adj = gd$full.adj,
      rep.names = gd$rep.names,
      label = gd$label,
      source = gd,
      valid_k_max = valid.k.max,
      effective_top_m = eff.top.m,
      requested_top_m = gf$requested_top_m,
      auto_widened = auto.widened,
      truncation_status = res$truncation_status,
      params = p
    ))
  }, ignoreInit = TRUE)

  # Instant threshold read-off with domain-boundary awareness (fixes S3)
  grn_selected <- reactive({
    req(grn_fit())
    gf <- grn_fit()
    sim.thr <- if (isTRUE(input$grn_auto_thr) && gf$params$similarity.measure == "topset") "auto" else input$grn_sim_thr
    sel <- quiet(nr$adjacency_edges_from_curves(
      gf$curves, gf$edges,
      similarity.threshold = sim.thr,
      full.adj = gf$full.adj
    ))
    last.grid.k <- if (!is.null(gf$curves$grid.k) && length(gf$curves$grid.k) > 0L) max(gf$curves$grid.k) else Inf
    sel$near_domain_boundary <- isTRUE(gf$edges$is.truncated) &&
      any(sel$n.ge > 0) &&
      (any(sel$n.ge >= 0.9 * gf$valid_k_max) || any(sel$n.ge >= last.grid.k))
    sel
  })

  output$grn_status_banner <- renderUI({
    req(grn_fit(), grn_selected())
    sel <- grn_selected()
    gf <- grn_fit()
    banners <- list()
    if (isTRUE(gf$auto_widened)) {
      eff.lbl <- if (is.null(gf$effective_top_m)) "full domain (top.m = NULL)" else paste0("top.m = ", format(gf$effective_top_m, big.mark = ","))
      banners[[length(banners) + 1L]] <- div(
        class = "alert alert-info",
        sprintf("Adaptive domain widening expanded top.m from %s to %s (truncation_status: %s). Visible top.m and exported script match this effective domain.",
                format(gf$requested_top_m, big.mark = ","), eff.lbl,
                if (!is.null(gf$truncation_status)) gf$truncation_status else "complete")
      )
    } else if (identical(gf$truncation_status, "heuristic_early_stop")) {
      banners[[length(banners) + 1L]] <- div(
        class = "alert alert-warning",
        sprintf("Truncation status: heuristic_early_stop at top.m = %s (max valid K = %s). Deeper edges beyond top.m were not evaluated; clear top.m and recompute for a complete-domain fit.",
                format(gf$effective_top_m, big.mark = ","), format(gf$valid_k_max, big.mark = ","))
      )
    } else if (identical(gf$truncation_status, "budget_truncated_unresolved")) {
      banners[[length(banners) + 1L]] <- div(
        class = "alert alert-warning",
        sprintf("Truncation status: budget_truncated_unresolved at top.m = %s. No crossing occurred inside the capped domain; clear top.m for a complete-domain fit.",
                format(gf$effective_top_m, big.mark = ","))
      )
    }
    if (isTRUE(sel$near_domain_boundary)) {
      banners[[length(banners) + 1L]] <- div(
        class = "alert alert-warning",
        sprintf("Requested threshold approaches the fitted top.m domain limit (max valid K = %s at top.m = %s). Increase top.m or clear top.m and click 'Compute reproducibility curves' for an uncensored refit.",
                format(gf$valid_k_max, big.mark = ","), format(gf$effective_top_m, big.mark = ","))
      )
    }
    if (!identical(sel$status, "ok")) {
      pk <- suppressWarnings(max(sel$peak.reproducibility, na.rm = TRUE))
      pk.txt <- if (is.finite(pk)) sprintf(" (peak excess reproducibility = %.3f)", pk) else ""
      banners[[length(banners) + 1L]] <- div(
        class = "alert alert-info",
        sprintf("Status: %s%s. No edges crossed the calibrated reproducibility threshold (K = 0).",
                sel$status, pk.txt)
      )
    }
    if (length(banners) > 0L) do.call(tagList, banners) else NULL
  })

  output$grn_overlap_warn <- renderUI({
    req(grn_fit())
    jac <- grn_fit()$edges$max.top.jaccard
    if (!is.null(jac) && jac > 0.98) {
      div(
        class = "alert alert-warning",
        sprintf("High replicate overlap detected (max top-edge Jaccard = %.3f). Ensure replicates were inferred from disjoint cell folds or whole donors (split_cells_for_grn()), not bootstraps or repeated random seeds.", jac)
      )
    }
  })

  output$grn_k_edges <- renderText({
    if (is.null(grn_fit())) return("-")
    format(grn_selected()$n.edges, big.mark = ",")
  })
  output$grn_n_kept <- renderText({
    if (is.null(grn_fit())) return("-")
    format(nrow(grn_fit()$edges$X), big.mark = ",")
  })
  output$grn_jaccard <- renderText({
    if (is.null(grn_fit())) return("-")
    sprintf("%.3f", grn_fit()$edges$max.top.jaccard)
  })
  output$grn_source_label <- renderText({
    if (!is.null(grn_fit())) return(grn_fit()$label)
    if (!is.null(grn_data())) return(paste0(grn_data()$label, " (click 'Compute reproducibility curves')"))
    "Upload 2+ replicate edge lists or click 'Use simulated signed GRN demo'."
  })

  output$grn_concordance_plot <- renderPlotly({
    req(grn_fit(), grn_selected())
    gf <- grn_fit()
    sel <- grn_selected()
    rnames <- if (length(gf$rep.names) == gf$edges$n.rep) gf$rep.names else paste0("rep_", seq_len(gf$edges$n.rep))
    tau.line <- if (!is.null(sel$tau.used) && any(is.finite(sel$tau.used))) stats::median(sel$tau.used, na.rm = TRUE) else input$grn_sim_thr

    if (inherits(gf$curves, "noisyr_topset_curves") && !isTRUE(gf$curves$all.empty) && length(gf$curves$grid.k) > 0L) {
      p <- plot_ly()
      for (j in seq_len(gf$curves$n.rep)) {
        p <- add_lines(p, x = gf$curves$grid.k, y = gf$curves$shell_excess[, j],
                       name = paste0(rnames[j], " (shell)"), line = list(width = 1.5))
      }
      shapes <- list(
        list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = 0, y1 = 0,
             line = list(dash = "dot", color = "grey")),
        list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = tau.line, y1 = tau.line,
             line = list(dash = "dash", color = "black"))
      )
      if (sel$n.edges > 0L) {
        shapes <- c(shapes, list(list(
          type = "line", yref = "paper", y0 = 0, y1 = 1,
          x0 = sel$n.edges, x1 = sel$n.edges, line = list(color = "#c0392b", width = 1.5)
        )))
      }
      return(layout(
        p, shapes = shapes,
        xaxis = list(title = "Top-K edges (log scale)", type = "log"),
        yaxis = list(title = if (isTRUE(gf$curves$null.adjust)) "Excess local top-set overlap" else "Local top-set overlap")
      ))
    }

    es <- gf$summary
    p <- plot_ly()
    for (j in seq_len(ncol(es$expression.levels))) {
      p <- add_lines(p, x = log2(pmax(es$expression.levels[, j], 0) + 1),
                     y = es$expression.levels.similarity[, j],
                     name = rnames[j], line = list(width = 1.5))
    }
    xs <- log2(pmax(sel$tail.threshold, 0) + 1)
    xs <- xs[is.finite(xs)]
    shapes <- c(
      list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                y0 = tau.line, y1 = tau.line, line = list(dash = "dash", color = "black"))),
      lapply(xs, function(x) list(type = "line", yref = "paper", y0 = 0, y1 = 1,
                                  x0 = x, x1 = x, line = list(color = "grey", width = 1)))
    )
    layout(p, shapes = shapes,
           xaxis = list(title = "log2(tail score + 1) = -log2(tail fraction)"),
           yaxis = list(title = "cross-replicate concordance"))
  })

  output$grn_rep_table <- renderTable({
    req(grn_fit(), grn_selected())
    gf <- grn_fit()
    sel <- grn_selected()
    rnames <- if (length(gf$rep.names) == length(sel$n.ge)) gf$rep.names else paste0("rep_", seq_along(sel$n.ge))
    data.frame(
      replicate = rnames,
      n_edges = as.integer(sel$n.ge),
      weight_thr = ifelse(is.finite(sel$weight.threshold), signif(sel$weight.threshold, 4), Inf)
    )
  })

  output$grn_edges_preview <- renderTable({
    req(grn_fit(), grn_selected())
    utils::head(as.data.frame(grn_selected()$selected.edges), 100L)
  }, digits = 4)

  output$grn_download_edges <- downloadHandler(
    filename = function() "noisyR_denoised_grn_edges.csv",
    content = function(file) {
      req(grn_fit(), grn_selected())
      df <- grn_selected()$selected.edges
      out <- if (isTRUE(input$grn_csv_safe)) sanitize_csv_strings(df) else df
      utils::write.csv(out, file, row.names = FALSE)
    }
  )

  output$grn_download_tsv <- downloadHandler(
    filename = function() "noisyR_denoised_grn_edges.tsv",
    content = function(file) {
      req(grn_fit(), grn_selected())
      utils::write.table(
        as.data.frame(grn_selected()$selected.edges, stringsAsFactors = FALSE),
        file, sep = "\t", row.names = FALSE, quote = FALSE
      )
    }
  )

  output$grn_download_script <- downloadHandler(
    filename = function() "noisyR_grn_analysis.R",
    content = function(file) {
      req(grn_fit())
      gf <- grn_fit()
      p <- gf$params
      src <- gf$source
      sim.thr <- if (isTRUE(input$grn_auto_thr) && p$similarity.measure == "topset") "auto" else input$grn_sim_thr
      load.lines <- if (isTRUE(src$is.demo)) {
        c(
          "set.seed(42)",
          "g <- 60L; genes <- sprintf('G%03d', seq_len(g))",
          "cand <- which(row(matrix(0, g, g)) != col(matrix(0, g, g)))",
          "true_idx <- sample(cand, 80L); base_sig <- stats::rlnorm(80L, 2.4, 0.25); sgn <- sample(c(-1, 1), 80L, TRUE)",
          "make_one <- function(s = 1) { m <- matrix(stats::rnorm(g * g, 0, 0.5 * s), g, g, dimnames = list(genes, genes)); m[true_idx] <- m[true_idx] + sgn * base_sig * stats::rlnorm(80L, 0, 0.2); diag(m) <- 0; m }",
          "adj_list <- lapply(1:4, function(i) make_one())",
          if (!is.null(src$full.adj)) "full_adj <- make_one(0.5)" else "full_adj <- NULL"
        )
      } else if (isTRUE(src$is.demo.replicates)) {
        c(
          "set.seed(42)",
          "g <- 60L; genes <- sprintf('G%03d', seq_len(g))",
          "cand <- which(row(matrix(0, g, g)) != col(matrix(0, g, g)))",
          "true_idx <- sample(cand, 80L); base_sig <- stats::rlnorm(80L, 2.4, 0.25); sgn <- sample(c(-1, 1), 80L, TRUE)",
          "make_one <- function(s = 1) { m <- matrix(stats::rnorm(g * g, 0, 0.5 * s), g, g, dimnames = list(genes, genes)); m[true_idx] <- m[true_idx] + sgn * base_sig * stats::rlnorm(80L, 0, 0.2); diag(m) <- 0; m }",
          "adj_list <- lapply(1:4, function(i) make_one())",
          if (!is.null(src$full.name)) sprintf("full_adj <- read_grn_edges(%s)", deparse(src$full.name)) else "full_adj <- NULL"
        )
      } else {
        c(
          sprintf("rep_files <- %s", paste(deparse(src$file.names), collapse = "")),
          "adj_list <- lapply(rep_files, read_grn_edges)",
          if (!is.null(src$full.name)) sprintf("full_adj <- read_grn_edges(%s)", deparse(src$full.name)) else "full_adj <- NULL"
        )
      }
      # Export the exact fitted configuration (effective top.m, no hidden widening mismatch; fixes S3)
      export.lines <- if (isTRUE(input$grn_csv_safe)) {
        c(
          "out_df <- as.data.frame(sel$selected.edges, stringsAsFactors = FALSE)",
          "guard <- function(v) { if (!is.character(v)) return(v); bad <- !is.na(v) & nzchar(v) & substr(v, 1L, 1L) %in% c('=', '+', '-', '@', '\\t', '\\r', '\\n', \"'\"); v[bad] <- paste0(\"'\", v[bad]); v }",
          "for (nm in names(out_df)) out_df[[nm]] <- guard(out_df[[nm]])",
          "utils::write.csv(out_df, 'noisyR_denoised_grn_edges.csv', row.names = FALSE)"
        )
      } else {
        "utils::write.csv(sel$selected.edges, 'noisyR_denoised_grn_edges.csv', row.names = FALSE)"
      }
      writeLines(c(
        "library(noisyr)",
        load.lines,
        sprintf(
          "fit <- fit_noisyr_adjacency(adj_list, symmetric = %s, top.m = %s, n.total = %s, similarity.measure = %s, method.chosen = %s, delta = %s, null.adjust = %s, weight.mode = %s, null.model = %s, calibration = %s, seed = %s)",
          deparse(p$symmetric), deparse(gf$effective_top_m), deparse(p$n.total),
          deparse(p$similarity.measure), deparse(p$method.chosen),
          deparse(p$delta), deparse(p$null.adjust), deparse(p$weight.mode), deparse(p$null.model),
          deparse(if (!is.null(p$calibration)) p$calibration else "exact"),
          deparse(if (!is.null(p$seed)) p$seed else 42L)
        ),
        sprintf(
          "sel <- select_edges(fit, similarity.threshold = %s, full.adj = full_adj)",
          deparse(sim.thr)
        ),
        "print(sel$n.edges)",
        export.lines
      ), file)
    }
  )
}

shinyApp(ui, server)
