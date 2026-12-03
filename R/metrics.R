# 指标（照 pilot/metric_fns.R：bench_summary.R、siraj_eval.R、siraj_boot.R 共用的同一份）

#' AUROC from scores (larger = more likely positive) and logical labels; ties get average ranks
mb_auroc <- function(s, y) { r <- rank(s); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }

#' Average precision with tied scores treated as one threshold (as sklearn average_precision_score); independent of row order
mb_auprc <- function(s, y) {
  o <- order(-s); s <- s[o]; y <- y[o]
  last <- c(s[-1] != s[-length(s)], TRUE)
  tp <- cumsum(y)[last]; n <- seq_along(y)[last]
  sum(diff(c(0, tp / sum(y))) * tp / n)
}

#' Indices for a 1:1 balanced subsample: the larger class is sampled without replacement down to the smaller one
mb_bal_idx <- function(y) {
  ip <- which(y); ineg <- which(!y)
  if (length(ineg) > length(ip)) return(c(ip, ineg[sample.int(length(ineg), length(ip))]))
  if (length(ip) > length(ineg)) return(c(ip[sample.int(length(ip), length(ineg))], ineg))
  c(ip, ineg)
}
