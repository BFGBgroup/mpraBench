# Runs the guide end to end on the two example datasets and checks the outcome.
# Usage: Rscript run_example.R <output dir> [cores]
# 1. oligo-level example: recommended method, null check, spike-in check
# 2. barcode-level example: recommended method, null check, spike-in check
# 3. barcode-level example with mpralm forced: the null check fails and P values are recalibrated
# Writes example_checks.tsv, example_spike.tsv, <run>_results.tsv and seven plots per run with mb_plot_all()
# (<run>_null, _spike, _qq, _effect, _pvalue, _map, _coverage .png; saved only, not drawn on screen, under Rscript),
# and stops with an error if a check fails.
suppressPackageStartupMessages({ library(data.table); library(mpraBench) })
a <- commandArgs(TRUE); od <- a[1]; nc <- if (length(a) > 1) as.integer(a[2]) else 1L
dir.create(od, showWarnings = FALSE, recursive = TRUE)
cat("mpraBench", as.character(packageVersion("mpraBench")), "\n")
runs <- list(
  list(id = "oligo_recommended",   S = mb_example_data("oligo"),   method = NULL),
  list(id = "barcode_recommended", S = mb_example_data("barcode"), method = NULL),
  list(id = "barcode_mpralm",      S = mb_example_data("barcode"), method = "mpralm"))
chk <- list(); spk <- list(); res <- list()
for (r in runs) {
  cat("\n==========", r$id, "==========\n")
  print(mb_features(r$S)[c("level", "nrep", "n_variants", "median_bc")])
  if (is.null(r$method)) print(mb_recommend(r$S))
  g <- mb_guide(r$S, method = r$method, out_dir = file.path(od, r$id), seed = 20261024, ncore = nc)
  print(g)
  chk[[r$id]] <- cbind(example = r$id, chosen = g$chosen, g$checks)
  spk[[r$id]] <- cbind(example = r$id, g$spike_eval)
  res[[r$id]] <- g
  fwrite(g$results, file.path(od, paste0(r$id, "_results.tsv")), sep = "\t")
  mb_plot_all(g, od, r$id)
}
C <- rbindlist(chk, fill = TRUE); K <- rbindlist(spk, fill = TRUE)
fwrite(C, file.path(od, "example_checks.tsv"), sep = "\t"); fwrite(K, file.path(od, "example_spike.tsv"), sep = "\t")
cat("\n== checks\n"); print(C); cat("\n== spike-in\n"); print(K)

# ---- outcome checks
fail <- character()
ok <- function(cond, msg) if (!isTRUE(cond)) fail <<- c(fail, msg)
for (id in c("oligo_recommended", "barcode_recommended")) {
  g <- res[[id]]; c1 <- g$checks[method == g$chosen]
  ok(c1$passed, paste(id, ": the chosen method did not pass the null check"))
  ok(c1$null_p05 <= 0.075, paste(id, ": null fraction of the chosen method above 0.075"))
  ok(all(c("cid", "logFC", "P", "FDR", "call") %in% names(g$results)), paste(id, ": result columns missing"))
  s1 <- g$spike_eval[method == g$chosen]
  ok(nrow(s1) == 1 && s1$obs_fdr_raw <= 0.2, paste(id, ": observed FDR of the chosen method above 0.2"))
}
g3 <- res[["barcode_mpralm"]]; c3 <- g3$checks[method == "mpralm"]; s3 <- g3$spike_eval[method == "mpralm"]
ok(!c3$passed && c3$null_p05 > 0.06, "barcode_mpralm: mpralm was expected to fail the null check on barcode-level data")
ok(isTRUE(c3$recalibrated), "barcode_mpralm: P values were not recalibrated")
ok(s3$obs_fdr_cal <= s3$obs_fdr_raw, "barcode_mpralm: recalibration did not lower the observed FDR")
ok(all(c("P_cal", "FDR_cal") %in% names(g3$results)), "barcode_mpralm: recalibrated columns missing")
pt <- c("null", "spike", "qq", "effect", "pvalue", "map", "coverage")
ok(all(file.exists(file.path(od, sprintf("%s_%s.png", rep(names(res), each = length(pt)), pt)))), "plot files missing")
if (length(fail)) { cat("\nEXAMPLE_FAIL\n", paste(" -", fail, collapse = "\n"), "\n"); quit(status = 1) }
cat("\nEXAMPLE_OK: 3 runs, all outcome checks passed\n")
