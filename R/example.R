#' Example datasets shipped with the package
#'
#' Two small public MPRA datasets in the package data format, for trying the guide and for testing an installation.
#' `"barcode"`: 2,000 variants of the red blood cell trait MPRA in K562 cells (Ulirsch et al. 2016, GEO GSE87711),
#' with counts for individual barcodes. `"oligo"`: 2,000 variants of the MPRA of Tewhey et al. 2016 in HepG2 cells
#' (GEO GSE75661), with counts summed per oligo. The variants are the 2,000 sampled in the benchmark (same seed)
#' (`inst/scripts/make_example_data.R`); all barcodes and replicates of the sampled variants are kept.
#' @param which `"barcode"` or `"oligo"`.
#' @return list with `d` (data.table: `cid`, `allele`, `bc`, `dna_1..K`, `rna_1..K`) and `meta` (`nrep`, `level`, `source`).
#' @examples
#' S <- mb_example_data("oligo")
#' mb_recommend(S)
#' @export
mb_example_data <- function(which = c("barcode", "oligo")) {
  which <- match.arg(which)
  f <- system.file("extdata", sprintf("example_%s.rds", which), package = "mpraBench")
  if (!nzchar(f)) stop("example data not found in the installed package")
  S <- readRDS(f)
  data.table::setDT(S$d)
  S
}
