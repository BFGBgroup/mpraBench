# 不依赖外部 MPRA 包的核心测试：假等位拆分、植入、指标、主循环（fisher / 线性模型 / 经验零分布）
library(data.table)

toy_ctx <- function(...) {
  S <- mb_toy_data(n_var = 60, n_bc = 8, K = 3, seed = 1)
  mb_prepare(S, nsub = 40, seed = 7, out_dir = file.path(tempdir(), paste0("mb", sample.int(1e6, 1))),
             cal_lfc = abs(stats::rnorm(500, 0.6, 0.3)) + 0.05, verbose = FALSE, ...)
}

test_that("mb_prepare samples nsub variants reproducibly", {
  a <- toy_ctx(); b <- toy_ctx()
  expect_equal(length(a$keep), 40)
  expect_identical(a$keep, b$keep)
  expect_false(a$dna_identical)
})

test_that("split_bc turns ref barcodes into two fake alleles without losing rows", {
  ctx <- toy_ctx()
  x <- split_bc(ctx$d, 11)
  expect_equal(nrow(x), nrow(ctx$d[allele == "ref"]))
  expect_true(all(x[, uniqueN(allele), by = cid]$V1 == 2))
  expect_identical(x, split_bc(ctx$d, 11))
})

test_that("split_binom keeps the barcode set and splits counts exactly", {
  ctx <- toy_ctx()
  x <- split_binom(ctx$d, 12, ctx)
  ref <- ctx$d[allele == "ref"]
  s <- x[, lapply(.SD, sum), by = .(cid, bc), .SDcols = c(ctx$DN, ctx$RN)][order(cid, bc)]
  r <- ref[order(cid, bc), c("cid", "bc", ctx$DN, ctx$RN), with = FALSE]
  expect_equal(as.matrix(s[, -(1:2)]), as.matrix(r[, -(1:2)]), ignore_attr = TRUE)
})

test_that("spike1 plants effects in 20% of variants and only thins RNA of the diluted allele", {
  ctx <- toy_ctx()
  x <- mb_make_test("spike1", ctx)
  tr <- fread(file.path(ctx$out_dir, "spike1_truth.csv"))
  expect_equal(mean(tr$truth), round(0.2 * nrow(tr)) / nrow(tr))
  expect_true(all(tr[truth == FALSE, lfc] == 0))
  base <- split_bc(ctx$d, ctx$SEED + 9)
  m <- merge(base, x, by = c("cid", "allele", "bc"), suffixes = c("", ".s"))
  expect_true(all(m$dna_1 == m$dna_1.s))
  neg <- tr[truth == FALSE, cid]
  expect_true(all(m[cid %in% neg, rna_1 == rna_1.s]))
})

test_that("AUROC and AUPRC treat ties as one threshold", {
  s <- c(3, 2, 2, 1); y <- c(TRUE, FALSE, TRUE, FALSE)
  expect_equal(mb_auroc(s, y), 0.875)
  expect_equal(mb_auprc(s, y), 0.5 + 0.5 * 2 / 3)
  expect_equal(mb_auprc(s[c(1, 3, 2, 4)], y[c(1, 3, 2, 4)]), mb_auprc(s, y))
})

test_that("mb_run writes one result file per method and test", {
  ctx <- toy_ctx()
  sm <- mb_run(ctx, c("fisher", "lm_logratio", "lm_empirical"), tests = c("real", "null1", "spike1"), dsn = "toy")
  expect_equal(nrow(sm), 9)
  expect_true(all(sm$ok))
  for (f in c("fisher__null1.csv", "lm_logratio__spike1.csv", "lm_empirical__real.csv")) {
    r <- fread(file.path(ctx$out_dir, f))
    expect_named(r, c("cid", "logFC", "P", "FDR"))
    expect_true(all(r$P >= 0 & r$P <= 1, na.rm = TRUE))
  }
  expect_true(all(c("tpr_fdr10", "obs_fdr") %in% names(sm)))
})
