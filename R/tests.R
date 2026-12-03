# 检验数据（照 bench_run.R 第 45–137 行；全局变量换成 ctx，算法与随机数顺序不变）

#' Fake alleles 1: split the ref barcodes of each variant at random into two halves
split_bc <- function(x0, seed) {
  set.seed(seed); x <- copy(x0[allele == "ref"])
  x <- x[cid %in% x[, .N, by = cid][N >= 2, cid]]
  x[, allele := { a <- rep(c("ref", "alt"), length.out = .N); sample(a) }, by = cid][, bc := seq_len(.N), by = .(cid, allele)]
  x
}

#' Fake alleles 2: split every ref count binomially (p = 1/2) into two copies with the same barcodes
split_binom <- function(x0, seed, ctx) {
  DN <- ctx$DN; RN <- ctx$RN
  set.seed(seed); a <- copy(x0[allele == "ref"]); b <- copy(a)
  for (cn in c(DN, RN)) { h <- rbinom(nrow(a), a[[cn]], 0.5); set(b, j = cn, value = a[[cn]] - h); set(a, j = cn, value = h) }
  if (ctx$dna_identical) for (cn in DN[-1]) { set(a, j = cn, value = a[["dna_1"]]); set(b, j = cn, value = b[["dna_1"]]) }   # DNA 只测一次的数据，拆完仍各列相同
  a[, allele := "ref"]; b[, allele := "alt"]; rbind(a, b)
}

mk_half <- function(h, ctx) {   # 两半一致：真实数据每个等位的 barcode 随机分两半，halfA / halfB 同一种子、互补
  d <- ctx$d
  ok <- d[, .N, by = .(cid, allele)][N >= 2][, .N, by = cid][N == 2, cid]
  set.seed(ctx$SEED + 31); x <- copy(d[cid %in% ok])
  x[, hh := { a <- rep(1:2, length.out = .N); sample(a) }, by = .(cid, allele)]
  x <- x[hh == h][, hh := NULL][, bc := seq_len(.N), by = .(cid, allele)]
  cat("half", h, "variants", uniqueN(x$cid), "rows", nrow(x), "\n"); x
}

mk_spike <- function(ctx, base = c("null2", "null1"), tname = NULL, fixed = NULL, half = FALSE, d0 = ctx$d) {
  # spike：null2 作底；spike1：null1 作底。fixed = |lfc| 定值（spike0、spikeL1–L4）；half = 效应只加在被稀释等位的一半 barcode（spikeP）
  base <- match.arg(base); if (is.null(tname)) tname <- if (base == "null2") "spike" else "spike1"
  SEED <- ctx$SEED; RN <- ctx$RN
  x <- if (base == "null2") split_binom(ctx$d, SEED + 5, ctx) else split_bc(d0, SEED + 9)
  cal_lfc <- ctx$cal_lfc
  if (is.null(cal_lfc)) stop("ctx$cal_lfc is not set: pass cal_lfc = mb_spike_calibration(files) to mb_prepare()")
  cat("  spike calibration: n significant =", length(cal_lfc), "median |log2FC| =", round(median(cal_lfc), 3), "\n")
  stopifnot(length(cal_lfc) >= 100)
  set.seed(SEED + 6); cids <- unique(x$cid); pos <- sample(cids, round(0.2 * length(cids)))
  truth <- data.table(cid = cids, truth = cids %in% pos, lfc = 0)
  np <- sum(truth$truth); mag <- sample(cal_lfc, np, replace = TRUE); dir <- sample(c(-1, 1), np, replace = TRUE)
  truth[truth == TRUE, lfc := (if (is.null(fixed)) mag else fixed) * dir]
  stopifnot(sum(truth$lfc != 0) == if (identical(fixed, 0)) 0 else length(pos))
  # lfc < 0：alt 的 RNA 稀释；lfc > 0：ref 的 RNA 稀释
  x <- merge(x, truth[, .(cid, lfc)], by = "cid")
  hit <- (x$lfc < 0 & x$allele == "alt") | (x$lfc > 0 & x$allele == "ref")
  if (half) {
    set.seed(SEED + 11); x[, h := hit][h == TRUE, h := sample(.N) <= ceiling(.N / 2), by = cid]
    cat(" ", tname, "barcodes hit", sum(x$h), "of", sum(hit), "on the diluted allele\n"); hit <- x$h; x[, h := NULL]
  }
  for (cn in RN) {
    i <- which(hit)
    set(x, i, cn, rbinom(length(i), x[[cn]][i], 2^(-abs(x$lfc[i]))))
  }
  x[, lfc := NULL]
  chk <- merge(x[, .(R = sum(unlist(.SD))), by = .(cid, allele), .SDcols = RN][, .(lr = log2((R[allele == "alt"] + 1) / (R[allele == "ref"] + 1))), by = cid], truth, by = "cid")
  cat(" ", tname, "check: cor(observed alt/ref RNA log2 ratio, planted lfc) among positives =", if (any(truth$lfc != 0)) round(chk[truth == TRUE, cor(lr, lfc)], 3) else NA,
      "; median |ratio| neg =", round(chk[truth == FALSE, median(abs(lr))], 3), "pos =", round(chk[truth == TRUE, median(abs(lr))], 3), "\n")
  fwrite(truth, file.path(ctx$out_dir, sprintf("%s_truth.csv", tname)))
  x
}

mk_dnaimb <- function(ctx) {   # 文库失衡：null1 式拆分，20% 变异的 alt 去掉一半 barcode、剩下的 DNA / RNA 各按 1/2 二项稀释
  SEED <- ctx$SEED; DN <- ctx$DN; RN <- ctx$RN; dna_identical <- ctx$dna_identical
  x <- split_bc(ctx$d, SEED + 13); set.seed(SEED + 14); cids <- unique(x$cid); aff <- sample(cids, round(0.2 * length(cids)))
  ia <- which(x$allele == "alt" & x$cid %in% aff)
  keep <- x[ia, .I[sample(.N) <= ceiling(.N / 2)], by = cid]$V1
  x <- x[-setdiff(ia, keep)]
  j <- which(x$allele == "alt" & x$cid %in% aff)
  for (cn in c(if (dna_identical) "dna_1" else DN, RN)) set(x, j, cn, rbinom(length(j), x[[cn]][j], 0.5))
  if (dna_identical) for (cn in DN[-1]) set(x, j, cn, x[["dna_1"]][j])
  x[, bc := seq_len(.N), by = .(cid, allele)]
  tr <- data.table(cid = cids, affected = cids %in% aff); fwrite(tr, file.path(ctx$out_dir, "dnaimb_truth.csv"))
  s <- x[, .(D = sum(unlist(.SD[, DN, with = FALSE])), R = sum(unlist(.SD[, RN, with = FALSE]))), by = .(cid, allele)]
  s <- dcast(s, cid ~ allele, value.var = c("D", "R"))[tr, on = "cid"]
  s[, `:=`(ld = log2((D_alt + 1) / (D_ref + 1)), la = log2((R_alt + 1) / (D_alt + 1)) - log2((R_ref + 1) / (D_ref + 1)))]
  cat("  dnaimb check: affected", sum(tr$affected), "; median log2 alt/ref DNA affected =", round(s[affected == TRUE, median(ld)], 2), "other =", round(s[affected == FALSE, median(ld)], 2),
      "; median activity diff affected =", round(s[affected == TRUE, median(la)], 3), "other =", round(s[affected == FALSE, median(la)], 3), "\n")
  x
}

pre_bcf <- function(x0, ctx) {   # 低覆盖过滤：barcode 的 DNA（全部重复之和）低于本套第 10 百分位的去掉
  D <- rowSums(as.matrix(x0[, ctx$DN, with = FALSE])); x <- x0[D >= quantile(D, 0.1)]
  cat("  bcf: barcodes", nrow(x0), "->", nrow(x), "; DNA cutoff", quantile(D, 0.1), "\n"); x
}
pre_orm <- function(x0, ctx) {   # 去异常 barcode：每个变异 × 等位内活性偏离中位数超过 3 × MAD 的去掉；MAD = 0 的组不动
  R <- rowSums(as.matrix(x0[, ctx$RN, with = FALSE])); D <- rowSums(as.matrix(x0[, ctx$DN, with = FALSE]))
  x <- copy(x0)[, a := log2((R + 1) / (D + 1))]
  x[, o := { s <- mad(a); s > 0 & abs(a - median(a)) > 3 * s }, by = .(cid, allele)]
  cat("  orm: barcodes", nrow(x), "->", sum(!x$o), "\n"); x[o == FALSE][, c("a", "o") := NULL][]
}

#' Build the data for one benchmark test
#'
#' Tests: real, null1, null2, spike, spike1, spike0, spikeL1–L4, spikeP, dnaimb, halfA, halfB,
#' null1_bcf, spike1_bcf, null1_orm, spike1_orm. Spike-in tests write `<test>_truth.csv` to `ctx$out_dir`.
mb_make_test <- function(test, ctx) {
  d <- ctx$d; SEED <- ctx$SEED
  switch(test,
    real = d, null1 = split_bc(d, SEED + 1), null2 = split_binom(d, SEED + 2, ctx), spike = mk_spike(ctx, "null2"), spike1 = mk_spike(ctx, "null1"),
    spike0 = mk_spike(ctx, "null1", "spike0", fixed = 0), spikeL1 = mk_spike(ctx, "null1", "spikeL1", fixed = 0.25), spikeL2 = mk_spike(ctx, "null1", "spikeL2", fixed = 0.5),
    spikeL3 = mk_spike(ctx, "null1", "spikeL3", fixed = 1), spikeL4 = mk_spike(ctx, "null1", "spikeL4", fixed = 2), spikeP = mk_spike(ctx, "null1", "spikeP", half = TRUE),
    dnaimb = mk_dnaimb(ctx), halfA = mk_half(1, ctx), halfB = mk_half(2, ctx),
    null1_bcf = split_bc(pre_bcf(d, ctx), SEED + 1), spike1_bcf = mk_spike(ctx, "null1", "spike1_bcf", d0 = pre_bcf(d, ctx)),
    null1_orm = split_bc(pre_orm(d, ctx), SEED + 1), spike1_orm = mk_spike(ctx, "null1", "spike1_orm", d0 = pre_orm(d, ctx)),
    stop("unknown test ", test))
}
