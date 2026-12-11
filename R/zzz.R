.onAttach <- function(libname, pkgname) {
  paper_url <- tryCatch(
    suppressWarnings(utils::citation(pkgname, lib.loc = libname)[[1]]$url),
    error = function(e) NULL
  )
  if (is.null(paper_url) || !nzchar(paper_url)) {
    paper_url <- "https://doi.org/10.1093/nar/gkab433"
  }
  packageStartupMessage("Welcome to noisyr!")
  packageStartupMessage("Have a look at our website to get started:")
  packageStartupMessage("  https://core-bioinformatics.github.io/noisyR/")
  packageStartupMessage("To cite noisyr in publications please use this paper:")
  packageStartupMessage(paste0("  ", paper_url))
}
