# mb_plot：每次调用出一张图（不依赖外部 MPRA 包）
library(data.table)

test_that("mb_guide keeps the null P values and mb_plot writes one PDF or PNG per call", {
  S <- mb_toy_data(n_var = 60, n_bc = 8, K = 3, seed = 6)
  g <- mb_guide(S, method = c("fisher", "lm_logratio"), out_dir = file.path(tempdir(), paste0("mbp", sample.int(1e6, 1))),
                cal_lfc = abs(stats::rnorm(500, 0.6, 0.3)) + 0.05, seed = 9, verbose = FALSE)
  expect_true(all(names(g$null_p) %in% g$checks$method))
  expect_true(all(vapply(g$null_p, function(p) length(p) > 0 && all(p >= 0 & p <= 1, na.rm = TRUE), logical(1))))
  nd <- length(grDevices::dev.list())
  for (w in c("null", "spike", "qq", "effect")) for (ext in c("pdf", "png")) {
    f <- tempfile(fileext = paste0(".", ext))
    expect_invisible(mb_plot(g, w, f))
    expect_gt(file.size(f), 1000)
  }
  expect_equal(length(grDevices::dev.list()), nd)
  expect_error(mb_plot(g, "panels"), "should be one of")
  g$null_p <- NULL
  expect_error(mb_plot(g, "null", tempfile(fileext = ".pdf")), "no null P values")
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
})
