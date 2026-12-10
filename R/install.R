#' Install atMPRA
#'
#' atMPRA, used by the guide for barcode-level data with fewer than 20 barcodes per allele, is distributed only as a
#' source tarball on GitHub (redaq/atMPRA), so it cannot be installed together with mpraBench. Its dependencies
#' (mpra, edgeR, DESeq2, coin, MatchIt and QuASAR) are installed with mpraBench. The atMPRA wrappers call this function
#' when atMPRA is missing, so it rarely needs to be called by hand.
#' @param lib library to install into.
#' @return `TRUE` (invisibly) when atMPRA can be loaded.
#' @export
mb_install_atmpra <- function(lib = .libPaths()[1]) {
  if (requireNamespace("atMPRA", quietly = TRUE)) return(invisible(TRUE))
  message("Installing atMPRA 1.7 from GitHub (redaq/atMPRA); needed for barcode-level data with < 20 barcodes per allele")
  url <- "https://raw.githubusercontent.com/redaq/atMPRA/master/atMPRA_1.7.tar.gz"
  tf <- file.path(tempdir(), "atMPRA_1.7.tar.gz")
  utils::download.file(url, tf, mode = "wb", quiet = TRUE)
  utils::install.packages(tf, repos = NULL, type = "source", lib = lib)
  if (!requireNamespace("atMPRA", quietly = TRUE)) stop("atMPRA could not be installed; install it by hand from ", url)
  invisible(TRUE)
}
