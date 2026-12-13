# 主循环（照 bench_run.R 第 357–391 行）：每种检验造一次数据，逐个方法跑，结果存 <方法>__<检验>.csv，返回每格汇总

#' Run methods × tests on one prepared dataset
#'
#' @param ctx from [mb_prepare()].
#' @param tools method names from [mb_methods()].
#' @param tests test names (see [mb_make_test()]); null1-type tests and batch-2 tests run on barcode-level data only.
#' @param resume reuse existing `<tool>__<test>.csv` (single-output methods only).
#' @param grad_bc > 0: down-sample each (fake) allele to this many barcodes after the test data are built (gradient).
#' @return data.table with one row per method output × test (n, frac_p05, n_fdr10, sec, and TPR / observed FDR for spike-ins).
mb_run <- function(ctx, tools, tests = c("real", "null1", "null2", "spike", "spike1"), resume = FALSE, grad_bc = 0, dsn = "data") {
  fns <- mb_methods(); out_dir <- ctx$out_dir; SEED <- ctx$SEED
  stopifnot(all(tools %in% names(fns)))
  if (ctx$meta$level == "oligo") { na <- intersect(tools, c("BCalm", "lmm", "keju")); if (length(na)) cat("NOT_APPLICABLE on oligo-level:", na, "\n"); tools <- setdiff(tools, c("BCalm", "lmm", "keju")) }
  if (length(pk <- unique(unlist(.mb_tool_pkgs[tools])))) .mb_need(pk)   # 缺的包先装好；装不上就在这里停，不留到循环里
  summ <- list()
  for (test in tests) {
    if (!test %in% c("real", "null2", "spike") && ctx$meta$level == "oligo") { cat("skip", test, "(oligo-level)\n"); next }
    ctx$cur_test <- test
    done_f <- file.path(out_dir, sprintf("%s__%s.csv", tools, test)); todo <- if (resume) tools[!file.exists(done_f)] else tools
    x <- if (length(todo)) mb_make_test(test, ctx) else NULL
    if (!is.null(x) && grad_bc > 0) { set.seed(SEED + 23); x <- x[x[, .I[sample.int(.N, min(.N, grad_bc))], by = .(cid, allele)]$V1]; cat("GRAD_BC", grad_bc, "rows", nrow(x), "\n") }
    for (tool in tools) {
      t0 <- Sys.time()
      res <- if (!tool %in% todo) { cat("resume: reuse", tool, test, "\n"); fread(file.path(out_dir, sprintf("%s__%s.csv", tool, test)), colClasses = list(character = "cid")) }
             else tryCatch(fns[[tool]](x, ctx), error = function(e) { if (inherits(e, "mb_install_error")) stop(e); cat("FAIL", tool, test, conditionMessage(e), "\n"); NULL })
      sec <- if (tool %in% todo) round(as.numeric(difftime(Sys.time(), t0, units = "secs"))) else NA_real_
      if (is.null(res)) { summ[[length(summ) + 1]] <- data.table(data = dsn, tool = tool, test = test, ok = FALSE, sec = sec); next }
      if (is.data.table(res)) res <- setNames(list(res), tool)
      for (nm in names(res)) {
        # 续跑读回的不重写：fread 不还原编号里双写的引号，读回再写出会把带方括号引号的编号写坏
        r1 <- res[[nm]]; if (tool %in% todo) fwrite(r1, file.path(out_dir, sprintf("%s__%s.csv", nm, test)))
        s <- data.table(data = dsn, tool = nm, test = test, ok = TRUE, n = sum(!is.na(r1$P)), frac_p05 = round(mean(r1$P < 0.05, na.rm = TRUE), 4),
                        n_fdr10 = sum(r1$FDR < 0.1, na.rm = TRUE), sec = sec)
        if (grepl("^spike", test)) {
          tr <- fread(file.path(out_dir, sprintf("%s_truth.csv", test)), colClasses = list(character = "cid")); m <- merge(r1, tr, by = "cid")
          sig <- m$FDR < 0.1 & !is.na(m$FDR)
          s[, `:=`(tpr_fdr10 = round(sum(sig & m$truth) / sum(m$truth), 4), obs_fdr = round(sum(sig & !m$truth) / max(1, sum(sig)), 4))]
        }
        print(s); summ[[length(summ) + 1]] <- s
      }
    }
  }
  rbindlist(summ, fill = TRUE)
}
