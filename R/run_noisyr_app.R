#' Launch the interactive noisyR app
#' @description Opens a Shiny app covering both the count matrix approach
#' (loading counts, computing window similarities, interactively comparing
#' noise threshold methods/sliders, and exporting denoised matrices) and the
#' GRN adjacency network approach (uploading replicate edge lists or running
#' the built-in directed GRN demo, exploring concordance curves with an instant
#' threshold slider, checking replicate overlap, and downloading denoised edge
#' lists and reproducible R scripts).
#' @param ... arguments passed on to \code{shiny::runApp}, e.g. \code{port} or \code{launch.browser}
#' @return Called for its side effect of running the app.
#' @export
#' @examples
#' if(interactive()) run_noisyr_app()
run_noisyr_app <- function(...){
  needed <- c("shiny", "bslib", "plotly")
  missing <- needed[!base::vapply(needed, base::requireNamespace, base::logical(1), quietly=TRUE)]
  if(base::length(missing) > 0){
    base::stop("The app needs the following packages: ", base::paste(missing, collapse=", "),
               "; install them with install.packages()")
  }
  shiny::runApp(base::system.file("shiny", "noisyR_app", package="noisyr", mustWork=TRUE), ...)
}
