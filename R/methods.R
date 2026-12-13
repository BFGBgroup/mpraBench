# 方法包装（照 bench_run.R 第 140–356 行；每个包都按它自己的使用手册接，算法与随机数顺序不变，全局变量换成 ctx）
.attach <- function(...) {
  p <- c(...); a <- intersect(p, .mb_guide_pkgs); if (length(a)) .mb_need(a)   # 缺的包自动装
  no <- p[!vapply(p, requireNamespace, NA, quietly = TRUE)]
  if (length(no)) stop(paste(no, collapse = ", "), " is not installed. It is not used by the guide; to rerun the benchmark with it, install it from its own GitHub page")
  for (q in p) suppressPackageStartupMessages(library(q, character.only = TRUE))
}

agg_mats <- function(x, ctx, pool = FALSE) {
  K <- ctx$K; DN <- ctx$DN; RN <- ctx$RN
  agg <- x[, lapply(.SD, sum), by = .(cid, allele), .SDcols = c(DN, RN)]
  cids <- sort(unique(agg$cid))
  mk <- function(al, cols) { m <- agg[allele == al][match(cids, cid)]; as.matrix(m[, cols, with = FALSE]) }
  dna <- cbind(mk("ref", DN), mk("alt", DN)); rna <- cbind(mk("ref", RN), mk("alt", RN))
  if (pool) { dna[, 1:K] <- rowSums(dna[, 1:K, drop = FALSE]); dna[, K + 1:K] <- rowSums(dna[, K + 1:K, drop = FALSE]) }
  cn <- c(paste0("ref_r", 1:K), paste0("alt_r", 1:K)); colnames(dna) <- colnames(rna) <- cn; rownames(dna) <- rownames(rna) <- cids
  list(dna = dna, rna = rna, cn = cn, cids = cids)
}
run_mpralm <- function(x, ctx, pool = FALSE) {
  .attach("mpra"); K <- ctx$K
  m <- agg_mats(x, ctx, pool)
  obj <- MPRASet(DNA = m$dna, RNA = m$rna, eid = m$cids, eseq = NULL, barcode = NULL)
  fit <- mpralm(object = obj, design = data.frame(intcpt = 1, alt = grepl("alt", m$cn)), aggregate = "none", normalize = TRUE,
                model_type = "corr_groups", block = rep(1:K, 2), plot = FALSE)
  tt <- topTable(fit, coef = 2, number = Inf)
  data.table(cid = rownames(tt), logFC = tt$logFC, P = tt$P.Value, FDR = tt$adj.P.Val)
}
run_bcalm <- function(x, ctx) {
  .attach("BCalm"); K <- ctx$K; DN <- ctx$DN; RN <- ctx$RN
  df <- data.frame(name = paste(x$cid, x$allele, sep = "__"), Barcode = paste(x$cid, x$allele, x$bc, sep = "__"))
  for (i in 1:K) { df[[paste0("dna_count_", i)]] <- x[[DN[i]]]; df[[paste0("rna_count_", i)]] <- x[[RN[i]]] }
  cids <- sort(unique(x$cid))
  map <- data.frame(ID = cids, REF = paste(cids, "ref", sep = "__"), ALT = paste(cids, "alt", sep = "__"))
  var_df <- create_var_df(df, map)
  set.seed(ctx$SEED + 3); var_df <- downsample_barcodes(var_df, id_column_name = "variant_id")
  dna_var <- create_dna_df(var_df); rna_var <- create_rna_df(var_df)
  obj <- mpra::MPRASet(DNA = dna_var, RNA = rna_var, eid = row.names(dna_var), barcode = NULL)
  bcs <- ncol(dna_var) / K
  fit <- BCalm::mpralm(object = obj, design = data.frame(intcpt = 1, alt = grepl("alt", colnames(obj))), aggregate = "none",
                       normalize = TRUE, model_type = "corr_groups", block = rep(1:K, each = bcs))
  tt <- topTable(fit, coef = 2, number = Inf)
  data.table(cid = rownames(tt), logFC = tt$logFC, P = tt$P.Value, FDR = tt$adj.P.Val)
}
run_mpranalyze <- function(x, ctx, mode = c("full", "scale"), dna_batch = FALSE) {   # dna_batch：完整模式 DNA 设计加重复号（手册配对实验写法 → MPRAnalyze_fullb）
  mode <- match.arg(mode); lab <- paste0("MPRAnalyze_", mode, if (dna_batch) "b" else "")
  .attach("MPRAnalyze", "BiocParallel")
  K <- ctx$K; DN <- ctx$DN; RN <- ctx$RN; dna_identical <- ctx$dna_identical; ncore <- ctx$ncore; CHUNKS <- ctx$CHUNKS
  bp <- if (.Platform$OS.type == "windows") SerialParam() else MulticoreParam(max(1, ncore - 1))   # Windows 没有 fork
  x <- copy(x); x[, ba := paste(allele, bc, sep = "_")]
  cids <- sort(unique(x$cid)); bas <- unique(x[, .(ba, allele, bc)])[order(allele, bc), ba]
  wide <- function(col) { w <- dcast(x, cid ~ ba, value.var = col, fill = 0); m <- as.matrix(w[, -1]); rownames(m) <- w$cid
    miss <- setdiff(bas, colnames(m)); if (length(miss)) m <- cbind(m, matrix(0, nrow(m), length(miss), dimnames = list(NULL, miss))); m[cids, bas, drop = FALSE] }
  dcols <- if (dna_identical && mode == "full") "dna_1" else DN
  dna <- do.call(cbind, lapply(dcols, wide)); rna <- do.call(cbind, lapply(RN, wide))
  colnames(dna) <- as.vector(outer(bas, seq_along(dcols), function(a, b) paste0(a, ":d", b)))
  colnames(rna) <- as.vector(outer(bas, 1:K, function(a, b) paste0(a, ":r", b)))
  ann <- function(cn) { p <- do.call(rbind, strsplit(cn, ":"))
    data.frame(barcode_allelic = factor(p[, 1]), allele = factor(sub("_.*", "", p[, 1]), levels = c("ref", "alt")), batch = factor(p[, 2]),
               rep = factor(sub("^[dr]", "", p[, 2]), levels = as.character(1:K)), row.names = cn) }
  obj <- MpraObject(dnaCounts = dna, rnaCounts = rna, dnaAnnot = ann(colnames(dna)), rnaAnnot = ann(colnames(rna)), BPPARAM = bp)
  if (length(dcols) > 1) obj <- estimateDepthFactors(obj, lib.factor = "batch", which.lib = "dna")
  obj <- estimateDepthFactors(obj, lib.factor = "batch", which.lib = "rna")
  fit1 <- function(o) {
    o <- if (mode == "full") analyzeComparative(o, dnaDesign = if (dna_batch && length(dcols) > 1) ~ barcode_allelic + rep else ~ barcode_allelic, rnaDesign = ~ allele, reducedDesign = ~ 1)
         else analyzeComparative(o, rnaDesign = ~ allele, reducedDesign = ~ 1, mode = "scale")
    r <- testLrt(o)
    data.table(cid = rownames(r), logFC = if ("logFC" %in% names(r)) r$logFC else NA_real_, P = r$pval, FDR = r$fdr)
  }
  if (CHUNKS <= 1) return(fit1(obj))
  # 分块：深度因子在全部变异上估好再固定给每块，FDR 合并后统一重算；已存的块直接读回（断点续跑）
  dd <- if (length(obj@dnaDepth)) obj@dnaDepth else rep(1, ncol(dna)); rd <- obj@rnaDepth
  cdir <- file.path(ctx$out_dir, sprintf("chunks_n%d", ctx$NSUB)); dir.create(cdir, showWarnings = FALSE)
  ch <- split(cids, cut(seq_along(cids), CHUNKS, labels = FALSE))
  fs <- file.path(cdir, sprintf("%s__%s__%02dof%02d.csv", lab, ctx$cur_test, seq_along(ch), CHUNKS))
  for (i in seq_along(ch)) {
    if (file.exists(fs[i])) next
    t1 <- Sys.time()
    o <- MpraObject(dnaCounts = dna[ch[[i]], , drop = FALSE], rnaCounts = rna[ch[[i]], , drop = FALSE], dnaAnnot = ann(colnames(dna)), rnaAnnot = ann(colnames(rna)),
                    BPPARAM = bp)
    o <- setDepthFactors(o, dnaDepth = dd, rnaDepth = rd)
    r1 <- fit1(o); fwrite(r1[, .(cid, logFC, P)], paste0(fs[i], ".tmp")); file.rename(paste0(fs[i], ".tmp"), fs[i])
    s1 <- round(as.numeric(difftime(Sys.time(), t1, units = "secs")))
    fwrite(data.table(tool = lab, test = ctx$cur_test, chunk = i, chunks = CHUNKS, variants = length(ch[[i]]), sec = s1, job = Sys.getenv("SLURM_JOB_ID")),
           file.path(cdir, "chunk_times.csv"), append = file.exists(file.path(cdir, "chunk_times.csv")))
    cat("  chunk", i, "/", CHUNKS, ctx$cur_test, "variants", length(ch[[i]]), "sec", s1, format(Sys.time(), "%H:%M"), "\n")
  }
  r <- rbindlist(lapply(fs, fread, colClasses = list(character = "cid")))
  r[, FDR := p.adjust(P, "BH")]; r
}
run_atmpra <- function(x, ctx, all_bc = FALSE) {
  .attach("atMPRA"); K <- ctx$K; DN <- ctx$DN; RN <- ctx$RN
  x <- copy(x)
  # all_bc：不降采样；atMPRA 各检验不按 ntag 算，barcode 数不等也能跑
  k <- min(x[, .N, by = .(cid, allele)]$N); set.seed(ctx$SEED + 4)
  if (!all_bc) x <- x[x[, .I[sample.int(.N, k)], by = .(cid, allele)]$V1]
  x <- x[order(cid, allele)]
  x <- x[cid %in% x[, uniqueN(allele), by = cid][V1 == 2, cid]]
  if (all_bc) { k <- round(median(x[, .N, by = .(cid, allele)]$N)); cat("  atMPRA keeps all barcodes, median", k, "per allele\n") } else cat("  atMPRA keeps", k, "barcodes per allele\n")
  datt <- data.frame(allele = ifelse(x$allele == "ref", "Ref", "Mut"), simN = x$cid, as.data.frame(x[, DN, with = FALSE]), as.data.frame(x[, RN, with = FALSE]))
  r <- analyzeMPRA(datt, nrepIn = K, rnaCol = 3 + K, nrepOut = K, nsim = uniqueN(x$cid), ntag = k, matched = TRUE,
                   method = c("MW", "Adaptive", "QuASAR", "T-test", "edgeR", "DESeq2"))$resultAll
  keepc <- intersect(c("resMW", "resAdaptive", "QuASAR", "ttest", "edgeR", "DESeq2"), names(r))
  setNames(lapply(keepc, function(kk) { p <- as.numeric(r[[kk]]); p[p < 0] <- NA
    data.table(cid = as.character(r$simN), logFC = NA_real_, P = p, FDR = p.adjust(p, "BH")) }), paste0(if (all_bc) "atMPRAall_" else "atMPRA_", sub("^res", "", keepc)))
}
run_mpramodel <- function(x, ctx) {   # 照 tewhey-lab/MPRAmodel（49ea47b）的 tagNorm + tagSig + DESkew（paired = F）+ cellSpecificTtest
  .attach("DESeq2"); K <- ctx$K
  A <- agg_mats(x, ctx); cids <- A$cids
  kd <- if (ctx$dna_identical) 1 else K
  oc <- rbind(cbind(A$dna[, paste0("ref_r", 1:kd), drop = FALSE], A$rna[, paste0("ref_r", 1:K), drop = FALSE]),
              cbind(A$dna[, paste0("alt_r", 1:kd), drop = FALSE], A$rna[, paste0("alt_r", 1:K), drop = FALSE]))
  rownames(oc) <- c(paste0(cids, "|ref"), paste0(cids, "|alt")); colnames(oc) <- c(paste0("DNA", 1:kd), paste0("RNA", 1:K))
  cd <- data.frame(condition = factor(rep(c("DNA", "RNA"), c(kd, K)), levels = c("DNA", "RNA")), row.names = colnames(oc))
  isr <- cd$condition == "RNA"
  dds <- DESeq(DESeqDataSetFromMatrix(round(oc), cd, ~condition), fitType = "local", minReplicatesForReplace = Inf, quiet = TRUE)
  r0 <- results(dds, contrast = c("condition", "RNA", "DNA"), cooksCutoff = FALSE, independentFiltering = FALSE)
  dd <- density(r0$log2FoldChange, na.rm = TRUE); sizeFactors(dds)[isr] <- sizeFactors(dds)[isr] * 2^dd$x[which.max(dd$y)]
  dr <- DESeqDataSetFromMatrix(round(oc[, isr, drop = FALSE]), cd[isr, , drop = FALSE], ~1)
  sizeFactors(dr) <- sizeFactors(dds)[isr]; dr <- estimateDispersions(dr, fitType = "local", quiet = TRUE)
  dsp <- dispersions(dr); dsp[is.na(dsp)] <- 10; mcols(dds)$dispersion <- dsp
  dds <- nbinomWaldTest(dds, betaPrior = FALSE, quiet = TRUE)
  ra <- results(dds, contrast = c("condition", "RNA", "DNA"), cooksCutoff = FALSE, independentFiltering = FALSE)
  act <- setNames(ra$padj, rownames(oc)); alfc <- setNames(ra$log2FoldChange, rownames(oc))
  iR <- paste0(cids, "|ref"); iA <- paste0(cids, "|alt")
  isact <- pmin(act[iR], act[iA], na.rm = TRUE) < 0.01
  cn <- counts(dds, normalized = TRUE); dcl <- paste0("DNA", 1:kd); rcl <- paste0("RNA", 1:K)
  mD <- function(i) rowMeans(cn[i, dcl, drop = FALSE]); mR <- function(i) rowMeans(cn[i, rcl, drop = FALSE])
  ign <- mD(iR) < 10 | mR(iR) < 10 | mD(iA) < 10 | mR(iA) < 10
  c1 <- cn[, rcl, drop = FALSE]; c1[c1 == 0] <- 1
  rA <- log2(c1[iR, , drop = FALSE] / mD(iR)); rB <- log2(c1[iA, , drop = FALSE] / mD(iA))
  tp <- vapply(seq_along(cids), function(i) if (is.na(ign[i]) || ign[i]) NA_real_ else
    tryCatch(t.test(rA[i, ], rB[i, ], var.equal = FALSE, paired = TRUE)$p.value, error = function(e) NA_real_), 0)
  ot <- data.table(cid = cids, logFC = unname(alfc[iA] - alfc[iR]), P = tp)[, FDR := p.adjust(P, "BH")]
  ota <- copy(ot)[, P := fifelse(isact %in% TRUE, P, NA_real_)][, FDR := p.adjust(P, "BH")]
  cat("  MPRAmodel t-test: tested", sum(!is.na(tp)), "of", length(cids), "\n")
  smp <- c(paste0("DNA", 1:kd), paste0("RNA", 1:K))
  m <- do.call(cbind, lapply(seq_along(smp), function(i) { src <- if (i <= kd) A$dna else A$rna; j <- if (i <= kd) i else i - kd
    cbind(src[, paste0("ref_r", j)], src[, paste0("alt_r", j)]) }))
  colnames(m) <- paste0(rep(smp, each = 2), "_", c("ref", "alt")); rownames(m) <- cids
  sp <- data.frame(material = factor(rep(c("DNA", "RNA"), c(2 * kd, 2 * K))), allele = factor(rep(c("ref", "alt"), length(smp)), levels = c("ref", "alt")),
                   sample = factor(rep(smp, each = 2)), row.names = colnames(m))
  d2 <- DESeq(DESeqDataSetFromMatrix(round(m), sp, ~material + allele + material:allele), fitType = "local", minReplicatesForReplace = Inf, quiet = TRUE)
  rs <- results(d2, name = "materialRNA.allelealt", cooksCutoff = FALSE, independentFiltering = FALSE)
  out <- data.table(cid = cids, logFC = rs$log2FoldChange, P = rs$pvalue, FDR = rs$padj)
  cat("  MPRAmodel: active (either allele padj < 0.01)", sum(isact %in% TRUE), "of", length(cids), "\n")
  oa <- copy(out)[, P := fifelse(isact %in% TRUE, P, NA_real_)][, FDR := p.adjust(P, "BH")]
  list(MPRAmodel = out, MPRAmodel_act = oa, MPRAmodel_tt = ot, MPRAmodel_ttact = ota)
}
run_keju <- function(x, ctx, conda = Sys.getenv("MB_KEJU_CONDA"), cmdstan = Sys.getenv("MB_CMDSTAN")) {   # pimentellab/keju（2206e58）no_motif
  if (ctx$meta$level == "oligo") stop("NOT_APPLICABLE keju on oligo-level data")
  .attach("cmdstanr", "reticulate", "keju"); K <- ctx$K; DN <- ctx$DN; RN <- ctx$RN; dna_identical <- ctx$dna_identical
  if (nzchar(conda)) Sys.setenv(BASILISK_EXTERNAL_CONDA = conda)   # 计算节点没外网时用预建的 basilisk 环境
  if (nzchar(cmdstan)) set_cmdstan_path(cmdstan)
  cids <- sort(unique(x$cid)); key <- setNames(paste0("v", seq_along(cids)), cids)   # keju 按方括号拆效应名，编号换安全名
  L <- rbindlist(lapply(1:K, function(k) data.table(barcode = paste(key[x$cid], x$allele, x$bc, sep = "_"), R = x[[RN[k]]],
         D = x[[if (dna_identical) "dna_1" else DN[k]]], batch = k, dna_batch = if (dna_identical) 1L else k,
         architecture = unname(key[x$cid]), treatment = x$allele)))
  n0 <- nrow(L); L <- L[D > 0]
  cat("  keju: obs", n0, "-> D>0", nrow(L), "variants", uniqueN(L$architecture), "\n")
  kj <- keju_from_counts(barcode = L$barcode, R = L$R, D = L$D, batch = L$batch, dna_batch = L$dna_batch, architecture = L$architecture,
                         treatment = L$treatment, is_control_treatment = L$treatment == "ref", is_control_architecture = FALSE)
  kj <- use_no_motif(kj, infer_differential_activity = TRUE)
  kj <- keju_fit(kj, output_dir = file.path(tempdir(), paste0("keju_", ctx$cur_test)), model = "no_motif", infer_differential_activity = TRUE)
  b <- as.data.table(kj$betas_estimate); inv <- setNames(names(key), key)
  cat("  keju: own calls (90% CrI excludes 0)", sum(b$is_significant), "of", nrow(b), "; rhat > 1.01:", sum(b$rhat > 1.01, na.rm = TRUE),
      "; divergent:", paste(kj$diagnostics$num_divergent, collapse = ","), "\n")
  data.table(cid = unname(inv[b$architecture]), logFC = b$mean / log(2), P = 2 * stats::pnorm(-abs(b$mean / b$sd)))[, FDR := p.adjust(P, "BH")][]
}
# ---------- 通用写法 5 种 ----------
act_long <- function(x, ctx) {   # 每个（barcode × 重复）的活性值，文库 CPM 因子按本批数据算
  K <- ctx$K; RN <- ctx$RN
  dcols <- if (ctx$dna_identical) rep("dna_1", K) else ctx$DN
  szR <- sapply(RN, function(cn) sum(x[[cn]]) / 1e6); szD <- sapply(dcols, function(cn) sum(x[[cn]]) / 1e6)
  rbindlist(lapply(1:K, function(k) data.table(cid = x$cid, allele = factor(x$allele, levels = c("ref", "alt")), bcid = paste(x$allele, x$bc), rep = k,
    lr = log2((x[[RN[k]]] + 0.5) / szR[k]) - log2((x[[dcols[k]]] + 0.5) / szD[k]))))
}
run_fisher <- function(x, ctx) {
  RN <- ctx$RN; dc <- if (ctx$dna_identical) "dna_1" else ctx$DN
  a <- copy(x)[, `:=`(R = rowSums(.SD[, RN, with = FALSE]), D = rowSums(.SD[, dc, with = FALSE]))][, .(R = sum(R), D = sum(D)), by = .(cid, allele)]
  w <- dcast(a, cid ~ allele, value.var = c("R", "D"))
  w[, P := mapply(function(r1, r2, d1, d2) fisher.test(matrix(c(r1, r2, d1, d2), 2))$p.value, R_ref, R_alt, D_ref, D_alt)]
  w[, logFC := log2(((R_alt + 0.5) / (D_alt + 0.5)) / ((R_ref + 0.5) / (D_ref + 0.5)))]
  w[, .(cid, logFC, P, FDR = p.adjust(P, "BH"))]
}
lm_stats <- function(x, ctx) {
  L <- act_long(x, ctx); L[, rep := factor(rep)]
  L[, { f <- tryCatch(summary(if (uniqueN(rep) > 1) lm(lr ~ allele + rep, data = .SD) else lm(lr ~ allele, data = .SD))$coefficients, error = function(e) NULL)
        if (is.null(f) || !"allelealt" %in% rownames(f)) list(logFC = NA_real_, tstat = NA_real_, P = NA_real_)
        else list(logFC = f["allelealt", 1], tstat = f["allelealt", 3], P = f["allelealt", 4]) }, by = cid]
}
run_lm <- function(x, ctx) { r <- lm_stats(x, ctx); r[, .(cid, logFC, P, FDR = p.adjust(P, "BH"))] }
run_lmm <- function(x, ctx) {
  if (ctx$meta$level == "oligo") stop("NOT_APPLICABLE lmm on oligo-level data")
  .attach("lmerTest")
  L <- act_long(x, ctx); L[, rep := factor(rep)]
  r <- L[, { f <- tryCatch(suppressMessages(suppressWarnings(summary(lmer(if (uniqueN(rep) > 1) lr ~ allele + rep + (1 | bcid) else lr ~ allele + (1 | bcid), data = .SD))$coefficients)),
                           error = function(e) NULL)
             if (is.null(f) || !"allelealt" %in% rownames(f)) list(logFC = NA_real_, P = NA_real_) else list(logFC = f["allelealt", 1], P = f["allelealt", 5]) }, by = cid]
  r[, FDR := p.adjust(P, "BH")]; r
}
run_limma_unw <- function(x, ctx) {
  .attach("limma", "statmod"); K <- ctx$K
  m <- agg_mats(x, ctx)
  dc <- if (ctx$dna_identical) matrix(rep(m$dna[, 1], 2 * K), ncol = 2 * K) else m$dna
  E <- log2((m$rna + 0.5) / rep(colSums(m$rna) / 1e6, each = nrow(m$rna))) - log2((dc + 0.5) / rep(colSums(dc) / 1e6, each = nrow(dc)))
  design <- cbind(intcpt = 1, alt = as.numeric(grepl("alt", m$cn))); blk <- rep(1:K, 2)
  cor <- duplicateCorrelation(E, design, block = blk)$consensus
  fit <- eBayes(lmFit(E, design, block = blk, correlation = cor))
  tt <- topTable(fit, coef = 2, number = Inf)
  data.table(cid = rownames(tt), logFC = tt$logFC, P = tt$P.Value, FDR = tt$adj.P.Val)
}
run_lm_empirical <- function(x, ctx) {
  r <- lm_stats(x, ctx)
  x0 <- if (ctx$meta$level == "barcode") split_bc(x, ctx$SEED + 7) else split_binom(x, ctx$SEED + 8, ctx)   # 零分布换种子
  t0 <- abs(lm_stats(x0, ctx)$tstat); t0 <- t0[is.finite(t0)]
  cat("  lm_empirical null t:", length(t0), "\n")
  r[, P := vapply(abs(tstat), function(t) if (is.finite(t)) (1 + sum(t0 >= t)) / (1 + length(t0)) else NA_real_, 0)]
  r[, .(cid, logFC, P, FDR = p.adjust(P, "BH"))]
}

#' Method registry
#'
#' Names: mpralm, mpralm_dnapool, BCalm, MPRAnalyze_full, MPRAnalyze_fullb, MPRAnalyze_scale, atMPRA (6 tests, downsampled),
#' atMPRAall (6 tests, all barcodes), MPRAmodel (4 variants), keju, fisher, lm_logratio, lmm, limma_unw, lm_empirical.
#' Each function takes (x, ctx) and returns a data.table (cid, logFC, P, FDR) or a named list of them.
mb_methods <- function() list(
  mpralm = function(x, ctx) run_mpralm(x, ctx), mpralm_dnapool = function(x, ctx) run_mpralm(x, ctx, pool = TRUE), BCalm = run_bcalm,
  MPRAnalyze_full = function(x, ctx) run_mpranalyze(x, ctx, "full"), MPRAnalyze_fullb = function(x, ctx) run_mpranalyze(x, ctx, "full", dna_batch = TRUE),
  MPRAnalyze_scale = function(x, ctx) run_mpranalyze(x, ctx, "scale"), atMPRA = run_atmpra, atMPRAall = function(x, ctx) run_atmpra(x, ctx, all_bc = TRUE),
  MPRAmodel = run_mpramodel, keju = run_keju, fisher = run_fisher, lm_logratio = run_lm, lmm = run_lmm, limma_unw = run_limma_unw, lm_empirical = run_lm_empirical)
