# 数据准备与运行上下文（照 bench_run.R 第 18–42 行，逐行同序，随机数调用顺序不变）
.datatable.aware <- TRUE

#' Prepare one dataset for benchmarking
#'
#' @param S list with `d` (data.table: cid, allele = "ref"/"alt", bc, dna_1..K, rna_1..K) and `meta` (nrep, level = "barcode"/"oligo").
#' @param nsub number of variants to sample (default 2000).
#' @param seed base seed; every random step uses seed + a fixed offset.
#' @param cids optional character vector of variant ids to use instead of sampling.
#' @param grad_elig,grad_reps,grad_depth data-condition gradients (0 / 0 / 1 = off): sample only variants with
#'   at least `grad_elig` ref barcodes; keep `grad_reps` random replicates; thin all counts binomially to `grad_depth`.
#' @param out_dir where truth tables and MPRAnalyze chunks are written.
#' @param ncore cores for MPRAnalyze; `chunks` > 1 fits MPRAnalyze in chunks that are saved and resumed.
#' @param cal_lfc absolute log2 effects to draw spike-ins from (see [mb_spike_calibration()]).
#' @return an environment used by every other function.
mb_prepare <- function(S, nsub = 2000, seed = 20261024, cids = NULL, grad_elig = 0, grad_reps = 0, grad_depth = 1,
                       out_dir = tempdir(), ncore = 4, chunks = 1, cal_lfc = NULL, verbose = TRUE) {
  ctx <- new.env()
  meta <- S$meta; K <- meta$nrep
  DN <- paste0("dna_", 1:K); RN <- paste0("rna_", 1:K)
  set.seed(seed); keep <- sort(sample(unique(S$d$cid), min(nsub, uniqueN(S$d$cid))))
  if (!is.null(cids)) keep <- sort(intersect(cids, unique(S$d$cid)))
  if (grad_elig > 0) { el <- S$d[allele == "ref", .N, by = cid][N >= grad_elig, cid]; set.seed(seed); keep <- sort(sample(el, min(nsub, length(el)))) }
  d <- S$d[cid %in% keep]
  if (grad_reps > 0 && grad_reps < K) {
    set.seed(seed + 22); ks <- sort(sample.int(K, grad_reps))
    d <- d[, c(setdiff(names(d), c(DN, RN)), paste0("dna_", ks), paste0("rna_", ks)), with = FALSE]
    setnames(d, c(paste0("dna_", ks), paste0("rna_", ks)), c(paste0("dna_", 1:grad_reps), paste0("rna_", 1:grad_reps)))
    K <- grad_reps; DN <- paste0("dna_", 1:K); RN <- paste0("rna_", 1:K); if (verbose) cat("GRAD_REPS keep reps", ks, "\n")
  }
  if (grad_depth < 1) {
    set.seed(seed + 21); same <- K > 1 && all(sapply(DN[-1], function(cn) all(d[[cn]] == d[["dna_1"]])))
    for (cn in c(DN, RN)) set(d, j = cn, value = rbinom(nrow(d), d[[cn]], grad_depth))
    if (same) for (cn in DN[-1]) set(d, j = cn, value = d[["dna_1"]])   # DNA 只测一次的数据稀释后仍各列相同
    if (verbose) cat("GRAD_DEPTH thinned to", grad_depth, "\n")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ctx$d <- d; ctx$meta <- meta; ctx$K <- K; ctx$DN <- DN; ctx$RN <- RN; ctx$keep <- keep
  ctx$dna_identical <- K > 1 && all(sapply(DN[-1], function(cn) all(d[[cn]] == d[["dna_1"]])))
  ctx$SEED <- seed; ctx$NSUB <- nsub; ctx$out_dir <- out_dir; ctx$ncore <- ncore; ctx$CHUNKS <- chunks
  ctx$cal_lfc <- cal_lfc; ctx$cur_test <- NA_character_
  ctx
}

#' Spike-in effect distribution from published variant-effect tables
#'
#' Reads IGVF variant-effect tables (columns log2FoldChange, minusLog10QValue, refAllele) and returns
#' |log2FoldChange| of variants with q <= 0.05. In the benchmark these are the four Mohlke datasets.
#' @param files paths to gzipped TSV tables.
mb_spike_calibration <- function(files) {
  cal <- rbindlist(lapply(files, function(f) {
    h <- names(fread(cmd = paste("zcat", f), nrows = 0)); if (!all(c("log2FoldChange", "minusLog10QValue", "refAllele") %in% h)) return(NULL)
    fread(cmd = paste("zcat", f), select = c("log2FoldChange", "minusLog10QValue")) }))
  abs(cal[minusLog10QValue >= -log10(0.05) & is.finite(log2FoldChange), log2FoldChange])
}

#' Small simulated barcode-level dataset for examples and tests
#' @param n_var variants; @param n_bc barcodes per allele; @param K replicates.
mb_toy_data <- function(n_var = 60, n_bc = 8, K = 3, seed = 1) {
  set.seed(seed)
  g <- CJ(cid = sprintf("v%03d", seq_len(n_var)), allele = c("ref", "alt"), bc = seq_len(n_bc))
  mu_d <- exp(rnorm(nrow(g), log(50), 0.5)); act <- rep(rnorm(n_var, 0, 0.5), each = 2 * n_bc)
  for (k in 1:K) {
    set(g, j = paste0("dna_", k), value = rpois(nrow(g), mu_d))
    set(g, j = paste0("rna_", k), value = rpois(nrow(g), mu_d * exp(act + rnorm(nrow(g), 0, 0.3))))
  }
  list(d = g, meta = list(nrep = K, level = "barcode"))
}
