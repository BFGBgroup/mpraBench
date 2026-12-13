# 选方法（Fig. 6f 流程）与对半拆校准（Fig. 5g 经验零校准）
# 推荐表 inst/extdata/guide_table.tsv 由 inst/scripts/make_guide_table.py 从 bench_summary_v11.tsv（和补充图 S9 重复梯度）生成
# 校准公式与 pilot/v2/recal_v1.R 相同：经验 p = (#{p0 <= p} + 1) / (n0 + 1)；膨胀系数 λ = median(χ²(p0)) / 0.4549，λ < 1 不放大

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Data features the method guide branches on
#'
#' @param S list with `d` and `meta`, as for [mb_prepare()].
#' @return list: `level`, `nrep`, `n_variants`, `median_bc` (median barcodes per variant and allele; 1 for oligo-level data),
#'   `dna_identical` (all DNA columns equal).
mb_features <- function(S) {
  d <- S[["d"]]; lv <- S$meta$level; K <- S$meta$nrep; DN <- paste0("dna_", seq_len(K))
  nb <- d[, .N, by = .(cid, allele)]
  list(level = lv, nrep = K, n_variants = uniqueN(d$cid),
       median_bc = if (lv == "barcode") as.numeric(stats::median(nb$N)) else 1,
       dna_identical = K > 1 && all(vapply(DN[-1], function(cn) all(d[[cn]] == d[["dna_1"]]), logical(1))))
}

.mb_guide_table <- function() {
  f <- system.file("extdata", "guide_table.tsv", package = "mpraBench")
  if (!nzchar(f)) stop("guide_table.tsv not found in the installed package")
  fread(f, colClasses = list(character = c("branch", "method", "role", "datasets")))
}

.mb_branch_note <- c(
  oligo        = "Oligo-level counts: mpralm, or limma without weights. MPRAmodel and atMPRA are too conservative here (null P < 0.05 near 0).",
  oligo_2rep   = "Oligo-level counts with 2 replicates: mpralm and limma do not run; MPRAnalyze (full model) stays calibrated but detects about half of the effects (Fig. S9).",
  barcode_ge20 = "Barcode-level counts, >= 20 barcodes per allele: linear mixed model, or linear model with an empirical null. Leave-one-dataset-out rank 2 / 3.",
  barcode_lt20 = "Barcode-level counts, < 20 barcodes per allele: atMPRA Mann-Whitney, or atMPRA adaptive test, on all barcodes. Both are rank tests and cannot reach P < 0.05 at 3 barcodes; adding barcodes raises detection most.")

#' Recommend a method from the data features (Fig. 6f)
#'
#' Branches on the count level, the number of replicates (oligo level) and the median number of barcodes per allele
#' (barcode level), and returns the methods recommended for that branch with the benchmark medians over the datasets
#' in it: fraction of null P < 0.05, TPR and observed FDR at BH 0.1 on spike-ins.
#' @param S data list (as for [mb_prepare()]) or the output of [mb_features()].
#' @param bc_cut barcodes-per-allele cut between the two barcode-level branches (20 in the benchmark).
#' @return object of class `mb_recommendation`: `features`, `branch`, `methods` (recommended, in order), `avoid`, `note`.
mb_recommend <- function(S, bc_cut = 20) {
  f <- if (!is.null(S[["d"]])) mb_features(S) else S   # [[ ]]：$d 会部分匹配到 mb_features() 结果里的 dna_identical
  br <- if (f$level == "oligo") { if (f$nrep < 3) "oligo_2rep" else "oligo" } else if (f$median_bc >= bc_cut) "barcode_ge20" else "barcode_lt20"
  tab <- .mb_guide_table()[branch == br]
  structure(list(features = f, branch = br, methods = tab[role != "avoid"], avoid = tab[role == "avoid"], note = unname(.mb_branch_note[br])),
            class = "mb_recommendation")
}

#' @export
print.mb_recommendation <- function(x, ...) {
  f <- x$features
  cat(sprintf("Data: %s level, %d replicates, %d variants, median %g barcodes per allele\n", f$level, f$nrep, f$n_variants, f$median_bc))
  cat("Branch:", x$branch, "\n", x$note, "\n\nRecommended (benchmark medians; null = fraction of null P < 0.05, TPR and observed FDR at BH 0.1):\n")
  print(x$methods[, .(method, role, null_p05, tpr, obs_fdr, n_sets)], row.names = FALSE)
  if (nrow(x$avoid)) { cat("\nAvoid on these data:\n"); print(x$avoid[, .(method, null_p05, tpr, obs_fdr)], row.names = FALSE) }
  cat("\nThen: build a null from your own data, check it, recalibrate or switch if null P < 0.05 is above 6% (mb_calibrate / mb_guide).\n")
  invisible(x)
}

#' Recalibrate P values on a null built from the same data
#'
#' `"empirical"`: p_emp = (number of null P <= p + 1) / (n0 + 1), as in Fig. 5g.
#' `"gc"`: genomic-control style; lambda = median chi-square of the null P / 0.4549, chi-square of p divided by lambda;
#' lambda below 1 is set to 1 so P is never made smaller.
#' @param p P values to recalibrate.
#' @param p0 P values of the same method on the null data.
#' @param method `"empirical"` or `"gc"`.
#' @return numeric vector of recalibrated P (attribute `lambda` for `"gc"`).
mb_recalibrate <- function(p, p0, method = c("empirical", "gc")) {
  method <- match.arg(method); p0 <- p0[is.finite(p0)]
  if (length(p0) < 50) stop("need at least 50 finite null P values, got ", length(p0))
  if (method == "empirical") { p0 <- sort(p0); return((findInterval(p, p0) + 1) / (length(p0) + 1)) }
  lam <- max(1, stats::median(stats::qchisq(p0, 1, lower.tail = FALSE)) / stats::qchisq(0.5, 1))
  structure(stats::pchisq(stats::qchisq(p, 1, lower.tail = FALSE) / lam, 1, lower.tail = FALSE), lambda = lam)
}

# 输出名 → 包装函数（atMPRA / atMPRAall / MPRAmodel 一个包装出多列结果）
.mb_wrapper <- function(m) {
  if (m %in% names(mb_methods())) return(m)
  w <- sub("_[^_]+$", "", m)
  if (w %in% names(mb_methods())) return(w)
  stop("unknown method ", m)
}

.mb_ev <- function(p, truth, q = 0.1) {   # 同 recal_v1.R：BH < q 的 TPR、实测 FDR、判出数
  call <- stats::p.adjust(p, "BH") < q; ntp <- sum(call & truth); nc <- sum(call)
  c(obs_fdr = if (nc > 0) (nc - ntp) / nc else NA_real_, tpr = ntp / sum(truth), n_called = nc)
}

#' Check one method on a null built from the user's own data, and recalibrate if needed
#'
#' Runs the method on the real data and on a null made from the same variants: ref barcodes split into two fake
#' alleles (`null1`, barcode level) or ref counts split binomially (`null2`, oligo level). If the fraction of null
#' P < 0.05 is above `threshold`, real-data P values are recalibrated on that null. With `spike = TRUE` (needs
#' `ctx$cal_lfc`) it also runs the matching spike-in test and reports the observed FDR and TPR before and after
#' recalibration.
#' @param ctx from [mb_prepare()].
#' @param method a method output name (e.g. `"lmm"`, `"mpralm"`, `"atMPRAall_MW"`).
#' @param threshold null fraction above which P is recalibrated (0.06 in Fig. 6f).
#' @param recal `"empirical"` (default, Fig. 5g) or `"gc"`.
#' @param spike also run the spike-in test (observed FDR).
#' @param fdr BH level for calls.
#' @param recalibrate if `FALSE`, a method that fails the null check keeps its raw P only (`P_cal`, `FDR_cal` are `NA`,
#'   `call` uses the raw FDR) and is flagged `fdr_controlled = FALSE`.
#' @return list of class `mb_calibration`: `check` (one-row data.table), `spike_eval` (or NULL), `results` (per variant:
#'   cid, logFC, P, FDR, P_cal, FDR_cal, call), `null_p` (P values on the null data).
mb_calibrate <- function(ctx, method, threshold = 0.06, recal = c("empirical", "gc"), spike = !is.null(ctx$cal_lfc), fdr = 0.1,
                         recalibrate = TRUE) {
  recal <- match.arg(recal)
  lv <- ctx$meta$level; t0 <- if (lv == "barcode") "null1" else "null2"; t1 <- if (lv == "barcode") "spike1" else "spike"
  tests <- c("real", t0, if (spike) t1)
  rf <- function(test) { f <- file.path(ctx$out_dir, sprintf("%s__%s.csv", method, test)); if (!file.exists(f)) return(NULL)
                         x <- fread(f, colClasses = list(character = "cid")); x[is.finite(P)] }
  if (any(vapply(tests, function(t) is.null(rf(t)), logical(1)))) mb_run(ctx, .mb_wrapper(method), tests = tests, resume = TRUE, dsn = "guide")
  re <- rf("real"); n0 <- rf(t0)
  if (is.null(re) || is.null(n0)) stop(method, " produced no result on the real or null data (see the log above)")
  np05 <- mean(n0$P < 0.05); lam <- stats::median(stats::qchisq(n0$P, 1, lower.tail = FALSE)) / stats::qchisq(0.5, 1)
  ks <- unname(suppressWarnings(stats::ks.test(n0$P, "punif"))$statistic)
  passed <- np05 <= threshold; need <- !passed && recalibrate
  if (passed || need) {
    re[, P_cal := if (need) mb_recalibrate(P, n0$P, recal) else P][, FDR_cal := stats::p.adjust(P_cal, "BH")][, call := FDR_cal < fdr]
  } else re[, `:=`(P_cal = NA_real_, FDR_cal = NA_real_, call = FDR < fdr)]
  chk <- data.table(method = method, level = lv, null_test = t0, n_null = nrow(n0), null_p05 = round(np05, 4), lambda = round(lam, 3), ks = round(ks, 4),
                    passed = passed, recalibrated = need, recal = if (need) recal else "none", fdr_controlled = passed || need, n_real = nrow(re),
                    calls_raw = sum(re$FDR < fdr, na.rm = TRUE), calls_cal = sum(re$call, na.rm = TRUE))
  se <- NULL
  if (spike) {
    s1 <- rf(t1); tr <- fread(file.path(ctx$out_dir, sprintf("%s_truth.csv", t1)), colClasses = list(character = "cid"))
    if (!is.null(s1)) {
      s1 <- merge(s1, tr[, .(cid, truth)], by = "cid")
      a <- .mb_ev(s1$P, s1$truth, fdr)
      b <- if (need) .mb_ev(mb_recalibrate(s1$P, n0$P, recal), s1$truth, fdr) else if (passed) a else c(obs_fdr = NA_real_, tpr = NA_real_)
      se <- data.table(method = method, spike_test = t1, n_pos = sum(s1$truth), obs_fdr_raw = a[["obs_fdr"]], tpr_raw = a[["tpr"]],
                       obs_fdr_cal = b[["obs_fdr"]], tpr_cal = b[["tpr"]])
    }
  }
  structure(list(check = chk, spike_eval = se, results = re[, .(cid, logFC, P, FDR, P_cal, FDR_cal, call)], null_p = n0$P), class = "mb_calibration")
}

#' @export
print.mb_calibration <- function(x, ...) {
  k <- x$check
  cat(sprintf("%s on %s: null P < 0.05 = %.3f (lambda %.2f, K-S %.3f, %d null variants)\n", k$method, k$null_test, k$null_p05, k$lambda, k$ks, k$n_null))
  cat(if (k$recalibrated) sprintf("Above 6%%: P recalibrated (%s). Calls at BH 0.1: %d raw -> %d recalibrated.\n", k$recal, k$calls_raw, k$calls_cal)
      else if (!k$fdr_controlled) sprintf("Above 6%% and recalibrate = FALSE: raw P only, FDR not controlled. Calls at BH 0.1: %d.\n", k$calls_raw)
      else sprintf("Calibrated: P kept. Calls at BH 0.1: %d.\n", k$calls_cal))
  if (!is.null(x$spike_eval)) { s <- x$spike_eval
    cat(sprintf("Spike-in (%s, %d planted): observed FDR %.3f, TPR %.3f%s\n", s$spike_test, s$n_pos, s$obs_fdr_raw, s$tpr_raw,
                if (k$recalibrated) sprintf("; after recalibration observed FDR %.3f, TPR %.3f", s$obs_fdr_cal, s$tpr_cal) else "")) }
  invisible(x)
}

#' Spike-in effect sizes shipped with the package
#'
#' |log2 fold change| of the 4,669 variants with q <= 0.05 in the four published Mohlke HepG2 variant-effect tables
#' (IGVF), the set the benchmark draws spike-in effects from (see [mb_spike_calibration()]).
mb_default_cal_lfc <- function() {
  f <- system.file("extdata", "mohlke_cal_lfc.txt.gz", package = "mpraBench")
  if (!nzchar(f)) return(NULL)
  scan(f, quiet = TRUE)
}

#' Choose, check and, if needed, recalibrate a method on one dataset (Fig. 6f end to end)
#'
#' 1. [mb_recommend()] picks the method from the data features (or use `method`).
#' 2. [mb_calibrate()] runs it on the real data and on a null built from the same data.
#' 3. If the null fraction is above `threshold`, the recommended alternative is checked too (`try_alternative = TRUE`); the first
#'    calibrated method is kept, otherwise the first method with recalibrated P (default `recalibrate = TRUE`). With
#'    `recalibrate = FALSE` the first method keeps its raw P and the output says that the FDR is not controlled.
#'    Raw (`P`, `FDR`) and recalibrated (`P_cal`, `FDR_cal`) values are both returned in `results`.
#' 4. With spike-in effects available, the observed FDR is reported.
#' @param S data list (as for [mb_prepare()]).
#' @param method optional method to use instead of the recommendation.
#' @param out_dir directory for intermediate result files.
#' @param nsub number of variants to analyse (all by default).
#' @param cal_lfc spike-in effect sizes; default [mb_default_cal_lfc()]; `NULL` skips the spike-in step.
#' @param threshold,recal,fdr,recalibrate as in [mb_calibrate()].
#' @param try_alternative if the first method fails the null check, also check the branch's alternative.
#' @param ... passed to [mb_prepare()] (e.g. `seed`, `ncore`).
#' @return object of class `mb_guide`: `recommendation`, `checks` (one row per method tried), `spike_eval`, `chosen`, `results`,
#'   `null_p` (null P values of each method tried), `coverage` (barcodes and DNA counts per variant and allele). Plot it with [mb_plot()] or [mb_plot_all()].
mb_guide <- function(S, method = NULL, out_dir = file.path(tempdir(), "mb_guide"), nsub = Inf, cal_lfc = mb_default_cal_lfc(),
                     threshold = 0.06, recal = c("empirical", "gc"), try_alternative = TRUE, fdr = 0.1, recalibrate = TRUE, ...) {
  recal <- match.arg(recal)
  rec <- mb_recommend(S)
  cand <- if (!is.null(method)) method else rec$methods$method
  if (!try_alternative) cand <- cand[1]
  ctx <- mb_prepare(S, nsub = nsub, out_dir = out_dir, cal_lfc = cal_lfc, ...)
  runs <- list()
  for (m in cand) {
    r <- tryCatch(mb_calibrate(ctx, m, threshold = threshold, recal = recal, spike = !is.null(cal_lfc), fdr = fdr, recalibrate = recalibrate),
                  error = function(e) { if (inherits(e, "mb_install_error")) stop(e); cat("FAIL", m, conditionMessage(e), "\n"); NULL })
    if (is.null(r)) next
    runs[[m]] <- r
    if (r$check$passed) break
  }
  if (!length(runs)) stop("no method ran on these data")
  ok <- names(runs)[vapply(runs, function(r) r$check$passed, logical(1))]
  chosen <- if (length(ok)) ok[1] else names(runs)[1]
  DN <- grep("^dna_[0-9]+$", names(S[["d"]]), value = TRUE)   # 覆盖表（mb_plot "coverage"）：每个变异 × 等位的 barcode 数和 DNA 总计数
  cov <- S[["d"]][, .(n_bc = .N, dna = sum(rowSums(as.matrix(.SD)))), by = .(cid, allele), .SDcols = DN]
  structure(list(recommendation = rec, checks = rbindlist(lapply(runs, `[[`, "check")),
                 spike_eval = rbindlist(lapply(runs, `[[`, "spike_eval")), chosen = chosen, results = runs[[chosen]]$results,
                 null_p = lapply(runs, `[[`, "null_p"), coverage = cov),
            class = "mb_guide")
}

#' @export
print.mb_guide <- function(x, ...) {
  print(x$recommendation)
  cat("\nChecked on your data:\n"); print(x$checks[, .(method, null_test, null_p05, lambda, recalibrated, fdr_controlled, calls_raw, calls_cal)], row.names = FALSE)
  if (nrow(x$spike_eval)) { cat("\nSpike-in check:\n"); print(x$spike_eval, row.names = FALSE) }
  k <- x$checks[method == x$chosen]
  if (!k$fdr_controlled) cat(sprintf("\nUsing %s with raw P (recalibrate = FALSE): %d variants called at BH 0.1; FDR not controlled (null P < 0.05 = %.3f).\n",
                                    x$chosen, k$calls_raw, k$null_p05))
  else cat(sprintf("\nUsing %s%s: %d variants called at BH 0.1 (column `call` in $results).\n", x$chosen,
                   if (k$recalibrated) " with recalibrated P" else "", k$calls_cal))
  invisible(x)
}
