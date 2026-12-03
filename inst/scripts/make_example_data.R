# Builds the two example datasets in inst/extdata from the standardized benchmark datasets.
# Usage: Rscript make_example_data.R <ulirsch_k562.rds> <tewhey_hepg2.rds> <output dir (inst/extdata)>
# Each input is list(d = data.table(cid, allele, bc, dna_1..K, rna_1..K), meta = list(nrep, level)).
# 2,000 variants are sampled with the seed of the benchmark; all barcodes and replicates of the sampled variants are kept.
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
N <- 2000L; SEED <- 20261024L   # same size and seed as the benchmark, so the examples reproduce its numbers for these two datasets
src <- list(barcode = list(f = a[1], source = "Ulirsch et al. 2016, red blood cell trait MPRA in K562 cells, GEO GSE87711"),
            oligo   = list(f = a[2], source = "Tewhey et al. 2016, MPRA in HepG2 cells, GEO GSE75661"))
for (k in names(src)) {
  S <- readRDS(src[[k]]$f); d <- as.data.table(S$d)
  stopifnot(S$meta$level == k)
  set.seed(SEED); keep <- sort(sample(unique(d$cid), min(N, uniqueN(d$cid))))   # as in mb_prepare()
  d <- d[cid %in% keep]
  out <- list(d = d, meta = list(nrep = S$meta$nrep, level = S$meta$level, source = src[[k]]$source, n_variants = length(keep), seed = SEED))
  f <- file.path(a[3], sprintf("example_%s.rds", k))
  saveRDS(out, f, compress = "xz")
  bc <- d[, .N, by = .(cid, allele)]
  cat(sprintf("%-8s variants %d | rows %d | replicates %d | median barcodes per allele %g | %d KB -> %s\n",
              k, uniqueN(d$cid), nrow(d), S$meta$nrep, median(bc$N), round(file.size(f) / 1024), f))
}
