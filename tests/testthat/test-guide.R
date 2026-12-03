# 选方法与对半拆校准（Fig. 6f / 5g）：不依赖外部 MPRA 包
library(data.table)

test_that("mb_recommend follows the Fig. 6f branches", {
  expect_equal(mb_recommend(mb_toy_data(n_var = 10, n_bc = 8))$branch, "barcode_lt20")
  expect_equal(mb_recommend(mb_toy_data(n_var = 10, n_bc = 8))$methods$method, c("atMPRAall_MW", "atMPRAall_Adaptive"))
  r <- mb_recommend(mb_toy_data(n_var = 10, n_bc = 25))
  expect_equal(r$branch, "barcode_ge20")
  expect_equal(r$methods$method, c("lmm", "lm_empirical"))
  ol <- list(level = "oligo", nrep = 5, n_variants = 100, median_bc = 1)
  r <- mb_recommend(ol)
  expect_equal(r$methods$method, c("mpralm", "limma_unw"))
  expect_setequal(r$avoid$method, c("MPRAmodel", "atMPRA_MW"))
  expect_equal(mb_recommend(modifyList(ol, list(nrep = 2)))$methods$method, "MPRAnalyze_full")
  expect_equal(r$methods[method == "mpralm", c(null_p05, tpr, obs_fdr)], c(0.052, 0.921, 0.074))
})

test_that("mb_recommend takes mb_features() output as well as the data (no $ partial match on dna_identical)", {
  S <- mb_toy_data(n_var = 10, n_bc = 8, K = 2)
  f <- mb_features(S)
  expect_identical(mb_recommend(f)$features, f)
  expect_identical(mb_recommend(f)$branch, mb_recommend(S)$branch)
})

test_that("mb_features counts barcodes per variant and allele", {
  f <- mb_features(mb_toy_data(n_var = 12, n_bc = 9, K = 2))
  expect_equal(f$median_bc, 9); expect_equal(f$n_variants, 12); expect_equal(f$level, "barcode"); expect_false(f$dna_identical)
})

test_that("empirical recalibration matches (#{p0 <= p} + 1) / (n0 + 1)", {
  set.seed(3); p0 <- runif(200); p <- c(0, 0.001, 0.05, 0.5, 1)
  pe <- mb_recalibrate(p, p0, "empirical")
  expect_equal(pe, (vapply(p, function(v) sum(p0 <= v), numeric(1)) + 1) / 201)
  expect_true(all(pe >= 1 / 201 & pe <= 1))
})

test_that("gc recalibration shrinks inflated nulls and never inflates calibrated ones", {
  set.seed(4); p <- runif(100)
  inflated <- runif(1000)^2                        # null P piled near 0
  pg <- mb_recalibrate(p, inflated, "gc")
  expect_gt(attr(pg, "lambda"), 1); expect_true(all(pg >= p - 1e-12))
  cons <- sqrt(runif(1000))                        # conservative null: lambda < 1 -> 1, P unchanged
  expect_equal(as.numeric(mb_recalibrate(p, cons, "gc")), p)
  expect_error(mb_recalibrate(p, runif(10)), "at least 50")
})

test_that("mb_calibrate builds the null from the same data and recalibrates above the threshold", {
  S <- mb_toy_data(n_var = 80, n_bc = 8, K = 3, seed = 2)
  ctx <- mb_prepare(S, nsub = 80, seed = 5, out_dir = file.path(tempdir(), paste0("mbg", sample.int(1e6, 1))),
                    cal_lfc = abs(stats::rnorm(500, 0.6, 0.3)) + 0.05, verbose = FALSE)
  r <- mb_calibrate(ctx, "fisher", threshold = 0.06)
  expect_s3_class(r, "mb_calibration")
  expect_equal(r$check$null_test, "null1")
  expect_named(r$results, c("cid", "logFC", "P", "FDR", "P_cal", "FDR_cal", "call"))
  expect_true(all(r$results$P_cal >= 0 & r$results$P_cal <= 1))
  expect_identical(r$check$recalibrated, r$check$null_p05 > 0.06)
  if (r$check$recalibrated) expect_true(all(r$results$P_cal >= 1 / (r$check$n_null + 1)))
  expect_false(is.null(r$spike_eval))
  r2 <- mb_calibrate(ctx, "fisher", threshold = 1)  # 阈值 1：不校准，P 原样
  expect_false(r2$check$recalibrated); expect_equal(r2$results$P_cal, r2$results$P)
  r3 <- mb_calibrate(ctx, "fisher", threshold = 0, recalibrate = FALSE)  # 开关关掉、零检查不过：只给原始结果
  expect_false(r3$check$fdr_controlled); expect_false(r3$check$recalibrated)
  expect_true(all(is.na(r3$results$P_cal))); expect_equal(r3$results$call, r3$results$FDR < 0.1)
  expect_output(print(r3), "FDR not controlled")
})

test_that("mb_guide runs end to end with a user-chosen method", {
  S <- mb_toy_data(n_var = 60, n_bc = 8, K = 3, seed = 6)
  g <- mb_guide(S, method = c("fisher", "lm_logratio"), out_dir = file.path(tempdir(), paste0("mbg", sample.int(1e6, 1))),
                cal_lfc = abs(stats::rnorm(500, 0.6, 0.3)) + 0.05, seed = 9, verbose = FALSE)
  expect_s3_class(g, "mb_guide")
  expect_true(g$chosen %in% c("fisher", "lm_logratio"))
  expect_equal(nrow(g$results), 60)
  expect_output(print(g), "Using")
})

test_that("mb_guide with recalibrate = FALSE keeps raw P and says the FDR is not controlled", {
  S <- mb_toy_data(n_var = 60, n_bc = 8, K = 3, seed = 6)
  g <- mb_guide(S, method = c("fisher", "lm_logratio"), out_dir = file.path(tempdir(), paste0("mbg", sample.int(1e6, 1))),
                cal_lfc = NULL, threshold = 0, recalibrate = FALSE, seed = 9, verbose = FALSE)
  expect_equal(g$chosen, "fisher")
  expect_false(any(g$checks$fdr_controlled))
  expect_true(all(is.na(g$results$P_cal)))
  expect_output(print(g), "FDR not controlled")
})
