# 出图：每次调用出一张图（韩 12-03「加上出图的功能」；曾 12-08「只是单纯地出图片 不要排版」）。
# 0.3.2（韩 12-12「图太少」）：加 "map"（方法地图）、"coverage"（每等位 barcode 数 / DNA 覆盖）、"pvalue"（真实与零数据 P 直方图），
# 和 mb_plot_all() 一次写出全部图。
# 0.3.4：给了文件名时，存文件之外再画到当前图形设备（RStudio 的 Plots 面板），并打印存到哪；
# show 默认 interactive()，Rscript / 集群上不开屏幕设备，不会多出 Rplots.pdf。
# 只用基础图形（graphics / grDevices），不加依赖；不拼多格、不加格号和总标题。

.mb_col <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")   # Okabe-Ito：蓝、朱、绿、紫，红绿色弱可分
.mb_plot_types <- c("null", "spike", "qq", "effect", "pvalue", "map", "coverage")

.mb_qq_xy <- function(p) {
  p <- sort(p[is.finite(p) & p > 0])
  list(x = -log10(stats::ppoints(length(p))), y = -log10(p))
}

.mb_method_map <- function() {
  f <- system.file("extdata", "method_map.tsv", package = "mpraBench")
  if (!nzchar(f)) return(NULL)
  fread(f, colClasses = list(character = c("branch", "method")))
}

#' Plot one diagnostic from the method guide
#'
#' Each call draws one plot:
#' * `"null"`: QQ plot of the null P values of every method tried, with each method's fraction of null P < 0.05
#'   (the null check passes at 6% or less).
#' * `"spike"`: observed FDR and TPR at BH 0.1 on the spike-in data, before and after recalibration.
#' * `"qq"`: QQ plot of the real-data P values of the chosen method, raw and, if recalibrated, recalibrated.
#' * `"effect"`: allelic effect against significance on the real data, with the called variants marked
#'   (a P value histogram when the method gives no effect size).
#' * `"pvalue"`: P value histogram of the chosen method on the real data, with the same method on the null data overlaid.
#' * `"map"`: benchmark medians of every method in the data's branch (fraction of null P < 0.05 against TPR), with the
#'   recommended methods and the methods checked on these data marked.
#' * `"coverage"`: barcodes per variant and allele (barcode-level data, with the cut that picks the branch) or DNA counts
#'   per variant and allele (oligo-level data).
#' @param g output of [mb_guide()].
#' @param which one of `"null"`, `"spike"`, `"qq"`, `"effect"`, `"pvalue"`, `"map"`, `"coverage"`.
#' @param file optional output file (`.png` or `.pdf`). The plot is saved there, its full path is printed, and the plot is
#'   also drawn on screen if `show` is `TRUE`. If `NULL` the plot is only drawn on the current device.
#' @param width,height size of the saved file in inches.
#' @param show also draw on the current device (the Plots pane in RStudio) when `file` is given. The default is `TRUE` in an
#'   interactive session and `FALSE` under `Rscript`.
#' @return `g`, invisibly.
mb_plot <- function(g, which = c("null", "spike", "qq", "effect", "pvalue", "map", "coverage"), file = NULL, width = 5, height = 4.5,
                    show = interactive()) {
  stopifnot(inherits(g, "mb_guide"))
  which <- match.arg(which)
  if (which %in% c("null", "pvalue") && is.null(g$null_p)) stop("this mb_guide object has no null P values; rerun mb_guide() with mpraBench >= 0.3.0")
  if (which == "spike" && (is.null(g$spike_eval) || nrow(g$spike_eval) == 0)) stop("this mb_guide object has no spike-in check (cal_lfc = NULL)")
  if (which == "coverage" && is.null(g$coverage)) stop("this mb_guide object has no coverage table; rerun mb_guide() with mpraBench >= 0.3.2")
  if (which == "map") {
    mm <- .mb_method_map()
    if (is.null(mm) || !nrow(mm[branch == g$recommendation$branch]))
      stop("no benchmark method map for branch ", g$recommendation$branch)
  }
  if (is.null(file)) {
    .mb_draw(g, which)
  } else {
    .mb_save(g, which, file, width, height)
    message("Plot saved to ", normalizePath(file, "/"))
    if (isTRUE(show)) .mb_show(g, which)
  }
  invisible(g)
}

# 存成文件；存完回到原来的图形设备（dev.off() 会跳到下一个开着的设备，不一定是原来那个）
.mb_save <- function(g, which, file, width, height) {
  cur <- grDevices::dev.cur()
  if (grepl("\\.png$", file, ignore.case = TRUE)) grDevices::png(file, width = width, height = height, units = "in", res = 200)
  else grDevices::pdf(file, width = width, height = height)
  own <- grDevices::dev.cur()
  on.exit({ grDevices::dev.off(own); if (cur > 1) grDevices::dev.set(cur) }, add = TRUE)
  .mb_draw(g, which)
}

# 画到屏幕：面板太小等画不出来时只提示，文件已经存好，不中断
.mb_show <- function(g, which) {
  tryCatch(.mb_draw(g, which), error = function(e)
    message("\"", which, "\" could not be drawn on screen (", conditionMessage(e),
            "). Enlarge the plot window, then run mb_plot(g, \"", which, "\")."))
  invisible(NULL)
}

# 在当前设备上画一张
.mb_draw <- function(g, which) {
  op <- graphics::par(mar = c(4.3, 4.5, if (which %in% c("map", "coverage")) 3.4 else 2.4, 1), las = 1, mgp = c(2.6, 0.7, 0))
  on.exit(graphics::par(op), add = TRUE)
  switch(which, null = .mb_plot_null(g), spike = .mb_plot_spike(g), qq = .mb_plot_qq(g), effect = .mb_plot_effect(g),
         pvalue = .mb_plot_pvalue(g), map = .mb_plot_map(g), coverage = .mb_plot_coverage(g))
  invisible(NULL)
}

#' Write every plot that applies to one guide result
#'
#' Calls [mb_plot()] once for each plot type the result supports (the spike-in plot needs a spike-in check, the map
#' needs a benchmark branch with a method map), writes `<prefix>_<type>.<format>` into `dir` and prints the full path of
#' `dir`, the files and how to see one plot. It only writes files: nothing is drawn on screen, so the plots do not pile up
#' in one plot window. To save and see one plot, call [mb_plot()] with that plot's name, one call per plot.
#' @param g output of [mb_guide()].
#' @param dir output directory (created if needed).
#' @param prefix file name prefix.
#' @param format `"png"` or `"pdf"`.
#' @param show `TRUE` also draws every plot on the current device, one after another. The default is `FALSE`.
#' @param ... passed to [mb_plot()] (`width`, `height`).
#' @return named character vector of the files written, invisibly.
mb_plot_all <- function(g, dir = ".", prefix = "mb", format = c("png", "pdf"), show = FALSE, ...) {
  stopifnot(inherits(g, "mb_guide"))
  format <- match.arg(format)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  out <- character()
  for (w in .mb_plot_types) {
    f <- file.path(dir, sprintf("%s_%s.%s", prefix, w, format))
    ok <- tryCatch({ suppressMessages(mb_plot(g, w, f, show = FALSE, ...)); TRUE },
                   error = function(e) { message("skipped ", w, ": ", conditionMessage(e)); FALSE })
    if (ok) out[w] <- f
    if (ok && isTRUE(show)) .mb_show(g, w)
  }
  message(length(out), " plots saved in ", normalizePath(dir, "/"), ": ", paste(basename(out), collapse = ", "))
  if (length(out) && !isTRUE(show))
    message("Nothing is drawn on screen. To see one plot, run for example mb_plot(g, \"", names(out)[min(2, length(out))],
            "\"); the names are ", paste0("\"", names(out), "\"", collapse = ", "), ".")
  invisible(out)
}

#' @export
plot.mb_guide <- function(x, y = "null", ...) mb_plot(x, y, ...)

# 零检查：同一份数据造的零（没有真效应），各方法的 QQ 图
.mb_plot_null <- function(g) {
  k <- g$checks; ms <- names(g$null_p); xy <- lapply(g$null_p, .mb_qq_xy); cl <- rep_len(.mb_col, length(ms))
  xm <- max(vapply(xy, function(z) max(z$x), 1)); ym <- max(xm, vapply(xy, function(z) max(z$y), 1))
  graphics::plot(NA, xlim = c(0, xm), ylim = c(0, ym * 1.15), xlab = "Expected -log10(P)", ylab = "Observed -log10(P)",
                 main = "Null check (no true effects)", cex.main = 1, font.main = 1)
  graphics::abline(0, 1, col = "grey50", lty = 2)
  for (i in seq_along(ms)) graphics::points(xy[[i]]$x, xy[[i]]$y, pch = 16, cex = 0.45, col = cl[i])
  np <- k$null_p05[match(ms, k$method)]
  graphics::legend("topleft", bty = "n", pch = 16, col = cl, cex = 0.8,
                   legend = sprintf("%s: %.1f%% of null P < 0.05, %s", ms, 100 * np, ifelse(np <= 0.06, "passed", "failed")))
}

# 植入检查：BH 0.1 下的实测 FDR 与 TPR，校准前后
.mb_plot_spike <- function(g) {
  k <- g$checks; se <- g$spike_eval
  lab <- character(); M <- NULL
  for (i in seq_len(nrow(se))) {
    s <- se[i]; rc <- isTRUE(k[method == s$method]$recalibrated)
    lab <- c(lab, if (rc) c(paste(s$method, "raw", sep = "\n"), paste(s$method, "recalibrated", sep = "\n")) else s$method)
    M <- cbind(M, c(s$obs_fdr_raw, s$tpr_raw), if (rc) c(s$obs_fdr_cal, s$tpr_cal))
  }
  M[is.na(M)] <- 0
  pad <- max(0, (7 - 3 * ncol(M)) / 2)        # 一两组时柱子不撑满整张图
  bp <- graphics::barplot(M, beside = TRUE, names.arg = lab, ylim = c(0, 1.4), xlim = c(-pad, 3 * ncol(M) + pad), col = .mb_col[2:1],
                          border = NA, ylab = "Fraction", cex.names = 0.8, axes = FALSE,
                          main = sprintf("Spike-in check (%d planted effects, BH 0.1)", se$n_pos[1]), cex.main = 1, font.main = 1)
  graphics::axis(2, at = seq(0, 1, 0.2))
  graphics::text(bp, M + 0.06, sprintf("%.2f", M), cex = 0.75)
  graphics::abline(h = 0.1, lty = 2, col = "grey40")
  graphics::legend("top", bty = "n", fill = .mb_col[2:1], border = NA, cex = 0.8,
                   legend = c("Observed FDR (target 0.1, dashed line)", "TPR (fraction of planted effects found)"))
}

# 真实数据 QQ：原始 P 与校准后 P
.mb_plot_qq <- function(g) {
  ch <- g$checks[method == g$chosen]; res <- g$results
  rc <- isTRUE(ch$recalibrated) && any(is.finite(res$P_cal))
  qa <- .mb_qq_xy(res$P); qb <- if (rc) .mb_qq_xy(res$P_cal)
  ym <- max(qa$y, if (rc) qb$y, max(qa$x))
  graphics::plot(qa$x, qa$y, pch = 16, cex = 0.45, col = .mb_col[2], xlim = c(0, max(qa$x)), ylim = c(0, ym * 1.15),
                 xlab = "Expected -log10(P)", ylab = "Observed -log10(P)",
                 main = sprintf("Real data, %s", g$chosen), cex.main = 1, font.main = 1)
  if (rc) graphics::points(qb$x, qb$y, pch = 16, cex = 0.45, col = .mb_col[1])
  graphics::abline(0, 1, col = "grey50", lty = 2)
  graphics::legend("topleft", bty = "n", pch = 16, cex = 0.8, col = if (rc) .mb_col[2:1] else .mb_col[2],
                   legend = if (rc) c(sprintf("Raw P (%d called)", ch$calls_raw), sprintf("Recalibrated P (%d called)", ch$calls_cal))
                            else sprintf("P (%d called)", ch$calls_cal))
}

# 效应量对显著性（没有效应量的方法画 P 直方图）
.mb_plot_effect <- function(g) {
  ch <- g$checks[method == g$chosen]; res <- g$results
  rc <- isTRUE(ch$recalibrated) && any(is.finite(res$P_cal))
  pu <- if (rc) res$P_cal else res$P; cl <- res$call %in% TRUE
  if (any(is.finite(res$logFC))) {
    ok <- is.finite(res$logFC) & is.finite(pu)
    graphics::plot(res$logFC[ok & !cl], -log10(pu[ok & !cl]), pch = 16, cex = 0.45, col = "grey70",
                   xlim = range(res$logFC[ok]), ylim = c(0, max(-log10(pu[ok])) * 1.2),
                   xlab = "Allelic effect, log2(alt / ref)", ylab = sprintf("-log10(%s)", if (rc) "recalibrated P" else "P"),
                   main = sprintf("Real data, %s", g$chosen), cex.main = 1, font.main = 1)
    graphics::points(res$logFC[ok & cl], -log10(pu[ok & cl]), pch = 16, cex = 0.6, col = .mb_col[1])
    graphics::abline(v = 0, col = "grey50", lty = 3)
    graphics::legend("topleft", bty = "n", pch = 16, col = c(.mb_col[1], "grey70"), cex = 0.8,
                     legend = c(sprintf("Called at BH 0.1 (%d)", sum(cl & ok)), "Not called"))
  } else {
    graphics::hist(pu, breaks = seq(0, 1, 0.05), col = .mb_col[1], border = "white",
                   main = sprintf("Real data, %s (%d called)", g$chosen, sum(cl)), cex.main = 1, font.main = 1,
                   xlab = if (rc) "Recalibrated P" else "P", ylab = "Variants")
    graphics::abline(h = sum(is.finite(pu)) / 20, lty = 2, col = "grey40")
  }
}

# P 值直方图：真实数据（实心）对同一方法在零数据上（折线），按密度画；虚线 = 均匀分布
.mb_plot_pvalue <- function(g) {
  m <- g$chosen; pr <- g$results$P; p0 <- g$null_p[[m]]
  pr <- pr[is.finite(pr)]; p0 <- p0[is.finite(p0)]
  br <- seq(0, 1, 0.05)
  hr <- graphics::hist(pr, breaks = br, plot = FALSE); h0 <- graphics::hist(p0, breaks = br, plot = FALSE)
  ym <- max(hr$density, h0$density, 1) * 1.3
  graphics::plot(NA, xlim = c(0, 1), ylim = c(0, ym), xlab = "P", ylab = "Density",
                 main = sprintf("P value distribution, %s", m), cex.main = 1, font.main = 1)
  graphics::rect(br[-length(br)], 0, br[-1], hr$density, col = .mb_col[1], border = "white")
  graphics::lines(br, c(h0$density, utils::tail(h0$density, 1)), type = "s", col = .mb_col[2], lwd = 2)
  graphics::abline(h = 1, lty = 2, col = "grey40")
  graphics::legend("topright", bty = "n", cex = 0.8, pch = c(15, NA), pt.cex = c(1.8, NA), lty = c(NA, 1), lwd = c(NA, 2),
                   col = c(.mb_col[1], .mb_col[2]), legend =c(sprintf("Real data (%d variants; %.1f%% P < 0.05)", length(pr), 100 * mean(pr < 0.05)),
                                              sprintf("Null data (%d; %.1f%% P < 0.05)", length(p0), 100 * mean(p0 < 0.05))))
}

# 方法地图：本分支 benchmark 里每个方法的零 P<0.05 比例（横，平方根刻度）对植入 TPR（纵）
.mb_plot_map <- function(g) {
  br <- g$recommendation$branch; mm <- .mb_method_map()[branch == br]
  rec <- g$recommendation$methods$method; avd <- g$recommendation$avoid$method
  tx <- function(x) sqrt(pmax(x, 0))
  xt <- c(0, 0.01, 0.05, 0.1, 0.25, 0.5, 1); xm <- tx(max(c(mm$null_p05, g$checks$null_p05, 0.1), na.rm = TRUE) * 1.05)
  graphics::plot(NA, xlim = c(0, xm), ylim = c(0, 1.12), xaxt = "n", xlab = "Null P < 0.05 (fraction, square-root scale)",
                 ylab = "TPR on spike-ins (BH 0.1)",
                 main = sprintf("Method map, branch %s\nbenchmark medians over %d datasets", br, max(mm$n_sets)), cex.main = 0.9, font.main = 1)
  graphics::axis(1, at = tx(xt[tx(xt) <= xm]), labels = xt[tx(xt) <= xm])
  graphics::rect(0, -1, tx(0.06), 2, col = "#EAF2EA", border = NA)
  graphics::abline(v = tx(0.06), lty = 2, col = "grey40")
  graphics::text(tx(0.06), 1.1, "6% (null check)", pos = 4, cex = 0.7, col = "grey30")
  oth <- mm[!method %in% c(rec, avd)]
  graphics::points(tx(oth$null_p05), oth$tpr, pch = 16, cex = 0.7, col = "grey65")
  a <- mm[method %in% avd]; r <- mm[method %in% rec]
  if (nrow(a)) { graphics::points(tx(a$null_p05), a$tpr, pch = 16, cex = 0.9, col = .mb_col[2])
                 graphics::text(tx(a$null_p05), a$tpr, a$method, pos = 4, cex = 0.65, col = .mb_col[2]) }
  if (nrow(r)) { r <- r[order(-tpr)]          # 推荐的两种常挤在一起：第一个标在点右上，其余依次往下错开
                 graphics::points(tx(r$null_p05), r$tpr, pch = 16, cex = 1, col = .mb_col[1])
                 graphics::text(tx(r$null_p05) + 0.012, r$tpr + 0.06 - 0.07 * (seq_len(nrow(r)) - 1) * 1.4, r$method, adj = 0, cex = 0.7, col = .mb_col[1]) }
  k <- g$checks; se <- g$spike_eval
  ty <- if (!is.null(se) && nrow(se)) se$tpr_raw[match(k$method, se$method)] else rep(NA_real_, nrow(k))
  ok <- is.finite(ty)
  if (any(ok)) { graphics::points(tx(k$null_p05[ok]), ty[ok], pch = 23, cex = 1.2, bg = "black", col = "black")
                 graphics::text(tx(k$null_p05[ok]), ty[ok], paste(k$method[ok], "(your data)"), pos = ifelse(ty[ok] < 0.25, 3, 4), offset = 0.6, cex = 0.65) }
  graphics::legend("bottomright", bty = "n", cex = 0.75, pch = c(16, 16, 16, 23), pt.bg = c(NA, NA, NA, "black"),
                   col = c(.mb_col[1], .mb_col[2], "grey65", "black"),
                   legend = c("Recommended for this branch", "Avoid on this branch", "Other methods", "Checked on your data"))
}

# 覆盖：barcode 级 = 每个变异 × 等位的 barcode 数（标出分支分界和中位数）；oligo 级 = 每个变异 × 等位的 DNA 计数
.mb_plot_coverage <- function(g) {
  cv <- g$coverage; f <- g$recommendation$features
  if (f$level == "barcode") {
    x <- cv$n_bc; cut <- g$bc_cut %||% 20
    ttl <- sprintf("Coverage: median %g barcodes per allele\nbranch %s (cut at %d)", f$median_bc, g$recommendation$branch, cut)
    if (max(x) <= 60) {                        # 每个 barcode 数一根柱，横轴是数值轴
      xs <- seq_len(max(x, cut) + 1); cnt <- tabulate(x, nbins = length(xs))
      graphics::plot(NA, xlim = c(0.5, max(xs) + 0.5), ylim = c(0, max(cnt) * 1.25), xlab = "Barcodes per variant and allele",
                     ylab = "Variant alleles", main = ttl, cex.main = 0.9, font.main = 1)
      graphics::rect(xs - 0.42, 0, xs + 0.42, cnt, col = ifelse(xs < cut, .mb_col[2], .mb_col[1]), border = NA)
      graphics::abline(v = cut - 0.5, lty = 2, col = "grey40")
    } else {                                   # barcode 多时按 2 的幂分组，分界 cut 单独成一格边
      br <- sort(unique(c(0, 2^seq(0, ceiling(log2(max(x, cut)))), cut - 1)))
      cnt <- graphics::hist(pmax(x, 1), breaks = br, plot = FALSE)$counts
      lo <- br[-length(br)] + 1; hi <- br[-1]
      lab <- ifelse(lo == hi, as.character(hi), paste0(lo, "-", hi))
      graphics::barplot(cnt, names.arg = lab, col = ifelse(hi < cut, .mb_col[2], .mb_col[1]), border = NA, space = 0.15,
                        ylim = c(0, max(cnt) * 1.25), xlab = "Barcodes per variant and allele", ylab = "Variant alleles",
                        cex.names = 0.75, main = ttl, cex.main = 0.9, font.main = 1)
    }
    graphics::legend("topright", bty = "n", fill = .mb_col[2:1], border = NA, cex = 0.8,
                     legend = c(sprintf("< %d barcodes", cut), sprintf(">= %d barcodes", cut)))
  } else {
    x <- log10(pmax(cv$dna, 0) + 1)
    graphics::hist(x, breaks = 30, col = .mb_col[1], border = "white", xlab = "DNA count per variant and allele, log10(sum over replicates + 1)",
                   ylab = "Variant alleles", main = sprintf("Coverage: oligo level, %d replicates, branch %s", f$nrep, g$recommendation$branch),
                   cex.main = 0.95, font.main = 1, cex.lab = 0.9)
    graphics::abline(v = stats::median(x), col = .mb_col[2], lwd = 2)
    graphics::legend("topleft", bty = "n", lwd = 2, col = .mb_col[2], cex = 0.8,
                     legend = sprintf("Median %s", format(round(10^stats::median(x) - 1), big.mark = ",")))
  }
}
