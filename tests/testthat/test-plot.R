# mb_plot：每次调用出一张图（不依赖外部 MPRA 包）；mb_plot_all：一次写出全部适用的图
library(data.table)

test_that("mb_guide keeps the null P values and mb_plot writes one PDF or PNG per call", {
  S <- mb_toy_data(n_var = 60, n_bc = 8, K = 3, seed = 6)
  g <- mb_guide(S, method = c("fisher", "lm_logratio"), out_dir = file.path(tempdir(), paste0("mbp", sample.int(1e6, 1))),
                cal_lfc = abs(stats::rnorm(500, 0.6, 0.3)) + 0.05, seed = 9, verbose = FALSE)
  expect_true(all(names(g$null_p) %in% g$checks$method))
  expect_true(all(vapply(g$null_p, function(p) length(p) > 0 && all(p >= 0 & p <= 1, na.rm = TRUE), logical(1))))
  expect_true(all(c("cid", "allele", "n_bc", "dna") %in% names(g$coverage)))
  expect_equal(sum(g$coverage$n_bc), nrow(S$d))
  nd <- length(grDevices::dev.list())
  for (w in c("null", "spike", "qq", "effect", "pvalue", "map", "coverage")) for (ext in c("pdf", "png")) {
    f <- tempfile(fileext = paste0(".", ext))
    expect_invisible(mb_plot(g, w, f))
    expect_gt(file.size(f), 1000)
  }
  expect_equal(length(grDevices::dev.list()), nd)
  expect_error(mb_plot(g, "panels"), "should be one of")
  od <- file.path(tempdir(), paste0("mbpa", sample.int(1e6, 1)))
  fs <- mb_plot_all(g, od, "toy")
  expect_equal(names(fs), c("null", "spike", "qq", "effect", "pvalue", "map", "coverage"))
  expect_true(all(file.size(fs) > 1000))
  expect_equal(length(grDevices::dev.list()), nd)
  g$null_p <- NULL
  expect_error(mb_plot(g, "null", tempfile(fileext = ".pdf")), "no null P values")
  g$coverage <- NULL
  expect_error(mb_plot(g, "coverage", tempfile(fileext = ".pdf")), "no coverage table")
})

test_that("mb_plot handles a guide without spike-in and a method without effect sizes", {
  S <- mb_toy_data(n_var = 60, n_bc = 8, K = 3, seed = 6)
  g <- mb_guide(S, method = "fisher", out_dir = file.path(tempdir(), paste0("mbp", sample.int(1e6, 1))),
                cal_lfc = NULL, seed = 9, verbose = FALSE)
  expect_error(mb_plot(g, "spike"), "no spike-in check")
  g$results[, logFC := NA_real_]
  f <- tempfile(fileext = ".pdf")
  expect_invisible(mb_plot(g, "effect", f))
  expect_gt(file.size(f), 1000)
  f <- tempfile(fileext = ".pdf")
  expect_invisible(mb_plot(g, "map", f))       # map without spike-in: no "your data" points
  expect_gt(file.size(f), 1000)
  fs <- suppressMessages(mb_plot_all(g, file.path(tempdir(), paste0("mbpb", sample.int(1e6, 1))), "nospike", "pdf"))
  expect_false("spike" %in% names(fs))
  expect_equal(length(fs), 6)
})
