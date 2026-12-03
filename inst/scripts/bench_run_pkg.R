# 命令行入口，参数和环境变量同 pilot/bench_run.R：Rscript bench_run_pkg.R <数据名> <方法[,方法…]>
# 环境变量：TESTS（默认 real,null1,null2,spike,spike1）、NSUB（2000）、OUTROOT（out/bench）、CHUNKS、RESUME、REP、CIDS_FILE、
#           GRAD_ELIG / GRAD_REPS / GRAD_DEPTH / GRAD_BC（梯度）、MB_ROOT（项目根目录，默认超算上的 benchmark_mpra）、SLURM_NTASKS
suppressPackageStartupMessages({ library(data.table); library(mpraBench) })
setwd(Sys.getenv("MB_ROOT", "/public/home/yucong/benchmark_mpra"))
args <- commandArgs(trailingOnly = TRUE)
dsn <- args[1]; tools <- strsplit(args[2], ",")[[1]]; tlabel <- paste(tools, collapse = "+")
tests <- strsplit(Sys.getenv("TESTS", "real,null1,null2,spike,spike1"), ",")[[1]]
SEED <- 20261024 + 1000 * as.integer(Sys.getenv("REP", "0"))
out_dir <- file.path(Sys.getenv("OUTROOT", "out/bench"), dsn)
S <- readRDS(sprintf("data/std/%s.rds", dsn))
cf <- Sys.getenv("CIDS_FILE")
mo <- c("IGVFDS3985EGIA", "IGVFDS0160VPYP", "IGVFDS2968FYRR", "IGVFDS9052WIZU")   # 植入效应只从 Mohlke 4 套已发表效应表抽
cal <- if (any(grepl("^spike", tests))) mb_spike_calibration(unlist(lapply(mo, function(m) Sys.glob(sprintf("data/igvf2/%s/IGVFFI*.tsv.gz", m))))) else NULL
ctx <- mb_prepare(S, nsub = as.integer(Sys.getenv("NSUB", "2000")), seed = SEED, cids = if (nzchar(cf)) readLines(cf) else NULL,
                  grad_elig = as.integer(Sys.getenv("GRAD_ELIG", "0")), grad_reps = as.integer(Sys.getenv("GRAD_REPS", "0")),
                  grad_depth = as.numeric(Sys.getenv("GRAD_DEPTH", "1")), out_dir = out_dir, ncore = as.integer(Sys.getenv("SLURM_NTASKS", "4")),
                  chunks = as.integer(Sys.getenv("CHUNKS", "1")), cal_lfc = cal)
rm(S)
cat(dsn, "level", ctx$meta$level, "K", ctx$K, "variants", length(ctx$keep), "rows", nrow(ctx$d), "tools", tlabel, "\n")
RESUME <- Sys.getenv("RESUME", "0") == "1"
summ <- mb_run(ctx, tools, tests, resume = RESUME, grad_bc = as.integer(Sys.getenv("GRAD_BC", "0")), dsn = dsn)
if (nrow(summ)) fwrite(summ, file.path(out_dir, sprintf("summary__%s%s.csv", tlabel,
                       if (RESUME || nzchar(Sys.getenv("TESTS"))) paste0("__job", Sys.getenv("SLURM_JOB_ID", "na")) else "")))
cat("DONE\n")
