#' Launch the interactive noisyR Shiny app
#' @description Opens an interactive dashboard for both the count-matrix
#' denoising workflow (similarity curves, instant threshold selection, method
#' comparison heatmap, raw-count or adjusted export) and the GRN adjacency
#' denoising workflow (multi-replicate upload or demo, top-set overlap /
#' concordance curves, signed weight modes, calibrated \code{K = 0} abstention,
#' overlap warnings, and reproducible R script export).
#' Restores both \code{options("shiny.maxRequestSize")} and noisyR
#' \code{shinyOptions()} cleanly on exit.
#' Requires the optional packages \pkg{shiny}, \pkg{bslib}, and \pkg{plotly}.
#' @param max.upload.mb maximum upload size in megabytes for \code{fileInput};
#' default 100
#' @param max.cores server-side cap on the worker cores exposed in the UI;
#' defaults to \code{min(4L, parallel::detectCores())}
#' @param ... arguments passed on to \code{\link[shiny]{runApp}} (such as
#' \code{port}, \code{host}, or \code{launch.browser})
#' @return The return value of \code{\link[shiny]{runApp}}.
#' @export
#' @examples
#' if (interactive()) {
#'   run_noisyr_app()
#' }
run_noisyr_app <- function(max.upload.mb = 100, max.cores = NULL, ...) {
  needed <- base::c("shiny", "bslib", "plotly")
  missing <- needed[!base::vapply(needed, base::requireNamespace, base::logical(1), quietly = TRUE)]
  if (base::length(missing) > 0L) {
    base::stop("Install ", base::paste(missing, collapse = ", "), " to run the noisyR app")
  }
  app.dir <- base::system.file("shiny", "noisyR_app", package = "noisyr")
  if (app.dir == "") base::stop("Could not find the Shiny app directory in the noisyr installation")

  if (base::is.null(max.cores)) {
    avail <- parallel::detectCores()
    max.cores <- if (!base::is.na(avail) && avail >= 1L) base::min(4L, base::as.integer(avail)) else 1L
  } else {
    max.cores <- base::max(1L, base::as.integer(max.cores))
  }
  max.upload.mb <- base::max(5, base::as.numeric(max.upload.mb))

  old.opt <- base::getOption("shiny.maxRequestSize")
  old.cores <- shiny::getShinyOption("noisyr_max_cores")
  old.mb <- shiny::getShinyOption("noisyr_max_upload_mb")
  base::options(shiny.maxRequestSize = max.upload.mb * 1024^2)
  base::on.exit({
    base::options(shiny.maxRequestSize = old.opt)
    shiny::shinyOptions(noisyr_max_cores = old.cores, noisyr_max_upload_mb = old.mb)
  }, add = TRUE)

  shiny::shinyOptions(noisyr_max_cores = max.cores, noisyr_max_upload_mb = max.upload.mb)
  shiny::runApp(app.dir, ...)
}
