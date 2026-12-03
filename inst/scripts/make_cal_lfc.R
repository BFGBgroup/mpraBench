# 生成 inst/extdata/mohlke_cal_lfc.txt.gz：Mohlke 4 套已发表效应表里 q <= 0.05 的 |log2FC|（同 bench_run.R 第 70–74 行，同文件顺序）
# 用法（项目根目录）：Rscript make_cal_lfc.R <输出 .txt.gz>
suppressPackageStartupMessages(library(data.table))
mo <- c("IGVFDS3985EGIA", "IGVFDS0160VPYP", "IGVFDS2968FYRR", "IGVFDS9052WIZU")
files <- unlist(lapply(mo, function(m) Sys.glob(sprintf("data/igvf2/%s/IGVFFI*.tsv.gz", m))))
cal <- rbindlist(lapply(files, function(f) {
  h <- names(fread(cmd = paste("zcat", f), nrows = 0)); if (!all(c("log2FoldChange", "minusLog10QValue", "refAllele") %in% h)) return(NULL)
  fread(cmd = paste("zcat", f), select = c("log2FoldChange", "minusLog10QValue")) }))
cal_lfc <- abs(cal[minusLog10QValue >= -log10(0.05) & is.finite(log2FoldChange), log2FoldChange])
out <- commandArgs(TRUE)[1]; con <- gzfile(out, "w"); writeLines(format(cal_lfc, digits = 17, scientific = FALSE, trim = TRUE), con); close(con)
back <- scan(out, quiet = TRUE)
cat("CAL_LFC n =", length(cal_lfc), "median =", round(median(cal_lfc), 3), "identical after read-back:", identical(back, cal_lfc), "\n")
