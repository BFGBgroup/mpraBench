# 环境锁：记下跑 benchmark 用到的 R、各包版本和来源，以及 sessionInfo（在超算计算节点上跑，输出进 inst/env/）
# 用法：Rscript env_lock.R <输出目录>
od <- commandArgs(TRUE)[1]; dir.create(od, showWarnings = FALSE, recursive = TRUE)
pk <- c("data.table", "mpra", "BCalm", "MPRAnalyze", "BiocParallel", "atMPRA", "DESeq2", "limma", "lme4", "lmerTest", "keju",
        "cmdstanr", "reticulate", "edgeR", "S4Vectors", "SummarizedExperiment", "testthat", "ggplot2")
ip <- installed.packages(fields = c("RemoteType", "RemoteSha", "RemoteUrl", "Repository", "biocViews"))
rows <- lapply(pk, function(p) {
  if (!p %in% rownames(ip)) return(data.frame(package = p, version = NA, source = "not installed", sha = NA, libpath = NA))
  r <- ip[p, ]
  src <- if (!is.na(r["RemoteType"])) paste0(r["RemoteType"], ":", r["RemoteUrl"]) else if (!is.na(r["biocViews"])) "Bioconductor" else if (!is.na(r["Repository"])) r["Repository"] else "other"
  data.frame(package = p, version = r["Version"], source = src, sha = r["RemoteSha"], libpath = r["LibPath"])
})
v <- do.call(rbind, rows); rownames(v) <- NULL
write.table(v, file.path(od, "packages.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
suppressPackageStartupMessages(for (p in intersect(pk, rownames(ip))) try(library(p, character.only = TRUE), silent = TRUE))
writeLines(c(capture.output(sessionInfo()), "", paste("BiocManager::version():", tryCatch(as.character(BiocManager::version()), error = function(e) NA))),
           file.path(od, "sessionInfo.txt"))
print(v)
