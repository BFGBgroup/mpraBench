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

# 带文件名时既存文件、又画在当前设备（show = TRUE；默认交互时画、Rscript 时不画）
pdf_pages <- function(f) {                                  # counted on the raw bytes: the PDF streams are binary
  x <- readBin(f, "raw", file.size(f)); x[x == as.raw(0)] <- as.raw(32)
  m <- gregexpr("/Type /Page[^s]", rawToChar(x), useBytes = TRUE)[[1]]
  sum(m > 0)
}
toy_guide <- function() mb_guide(mb_toy_data(n_var = 60, n_bc = 8, K = 3, seed = 6), method = "fisher",
  out_dir = file.path(tempdir(), paste0("mbs", sample.int(1e6, 1))), cal_lfc = abs(stats::rnorm(500, 0.6, 0.3)) + 0.05,
  seed = 9, verbose = FALSE)

test_that("show = TRUE writes the file and also draws on the current device, which stays current", {
  g <- toy_guide()
  scr <- tempfile(fileext = ".pdf"); other <- tempfile(fileext = ".pdf")
  grDevices::pdf(other); do <- grDevices::dev.cur()
  grDevices::pdf(scr); ds <- grDevices::dev.cur()
  f <- tempfile(fileext = ".png")
  expect_message(mb_plot(g, "null", f, show = TRUE), basename(f), fixed = TRUE)
  expect_equal(grDevices::dev.cur(), ds)                   # not moved to another open device
  expect_gt(file.size(f), 1000)
  od <- file.path(tempdir(), paste0("mbsa", sample.int(1e6, 1)))
  expect_message(fs <- mb_plot_all(g, od, "toy", show = TRUE), basename(od), fixed = TRUE)
  expect_equal(length(fs), 7)
  expect_true(all(file.size(fs) > 1000))
  expect_equal(grDevices::dev.cur(), ds)
  grDevices::dev.off(ds); grDevices::dev.off(do)
  expect_equal(pdf_pages(scr), 8)                          # 1 from mb_plot() + 7 from mb_plot_all()
})

test_that("mb_plot_all only writes files by default, so plots are not stacked on screen; mb_plot shows one at a time", {
  expect_identical(formals(mb_plot_all)$show, FALSE)       # a constant, not interactive(): FALSE in RStudio too
  g <- toy_guide()
  scr <- tempfile(fileext = ".pdf"); grDevices::pdf(scr); ds <- grDevices::dev.cur()
  od <- file.path(tempdir(), paste0("mbso", sample.int(1e6, 1)))
  msg <- testthat::capture_messages(fs <- mb_plot_all(g, od, "toy"))
  expect_equal(length(fs), 7)
  expect_true(any(grepl("mb_plot(g, \"spike\")", msg, fixed = TRUE)))   # tells how to see one plot
  expect_true(any(grepl("toy_map.png", msg, fixed = TRUE)))             # lists the files
  expect_message(mb_plot(g, "spike", tempfile(fileext = ".png"), show = TRUE), "Plot saved")
  grDevices::dev.off(ds)
  expect_equal(pdf_pages(scr), 1)                          # only the one mb_plot() call reached the screen
})

test_that("without show nothing is drawn on screen, no Rplots.pdf appears and the full path is reported", {
  g <- toy_guide()
  wd <- file.path(tempdir(), paste0("mbsw", sample.int(1e6, 1))); dir.create(wd)
  old <- setwd(wd); on.exit(setwd(old))
  nd <- length(grDevices::dev.list())
  full <- file.path(normalizePath(wd, "/"), "null.png")
  expect_message(mb_plot(g, "null", "null.png", show = FALSE), full, fixed = TRUE)
  expect_message(mb_plot_all(g, "plots", "toy", show = FALSE), file.path(normalizePath(wd, "/"), "plots"), fixed = TRUE)
  if (!interactive()) suppressMessages({ mb_plot(g, "qq", "qq.png"); mb_plot_all(g, "plots2", "toy") })   # default in Rscript
  expect_equal(length(grDevices::dev.list()), nd)
  expect_false(file.exists("Rplots.pdf"))
  expect_equal(length(list.files("plots", "png$")), 7)
})

test_that("a screen that is too small does not lose the file or stop the run", {
  g <- toy_guide()
  grDevices::pdf(tempfile(fileext = ".pdf"), width = 0.5, height = 0.5); ds <- grDevices::dev.cur()
  f <- tempfile(fileext = ".png")
  expect_message(mb_plot(g, "null", f, show = TRUE), "could not be drawn on screen")
  expect_gt(file.size(f), 1000)
  fs <- suppressMessages(mb_plot_all(g, file.path(tempdir(), paste0("mbst", sample.int(1e6, 1))), "toy", show = TRUE))
  expect_equal(length(fs), 7)
  grDevices::dev.off(ds)
})
