# 跑 testthat（包已安装后）：Rscript run_tests.R <tests/testthat 目录>；有失败则非零退出
suppressPackageStartupMessages({ library(testthat); library(mpraBench) })
r <- as.data.frame(test_dir(commandArgs(TRUE)[1], reporter = "summary", stop_on_failure = FALSE))
cat("tests", nrow(r), "failed", sum(r$failed), "errors", sum(r$error), "\n")
quit(status = as.integer(sum(r$failed) + sum(r$error) > 0))
