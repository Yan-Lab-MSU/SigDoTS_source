#!/usr/bin/env Rscript
# 20261118_v0.2.5.2_OVSemiSyn_Summary.R
# Summary tables of the ovarian semisynthetic study (main nulls, power runs and the null diagnostics).
# Reads results/20261118_v0.2.5.2_OVSemiSyn/runs/<set>/rep_NNN.csv; writes summary/20261118_OVSemiSyn_{all_rows,null,power}.csv
# Null: false-split rate (K > 1) per method with a 95% Clopper-Pearson interval, judged against the pre-specified rules
#   (main nulls: >= 10/100 anti-conservative; diagnostics: <= 4/50 calibrated, >= 8/50 anti-conservative, 5-7 extend).
# Power: mean / median ARI to the truth and the share of datasets with K = 3, per gamma and method.
# Usage: Rscript scripts/20261118_v0.2.5.2_OVSemiSyn_Summary.R [ROOT] [runs subfolder, e.g. runs_prep/PRsp]  (plain R)
ROOT <- "/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261118_v0.2.5.2_OVSemiSyn"
args <- commandArgs(trailingOnly = TRUE); if (length(args)) ROOT <- args[1]
RUNS <- if (length(args) >= 2) args[2] else "runs"                 # e.g. runs_prep/PRsp for a preprocessing run (19 Nov)
TAG <- if (RUNS == "runs") "" else paste0("_", gsub("/", "_", RUNS))
sets <- c("g000", "g025", "g050", "g100", "d1_bridge", "d2_deep", "d3_fixeddepth", "L1_g025", "L1_g050", "L1_g100",
          "L1b_g000", "L1b_g025", "L1b_g050", "L1b_g100",  # L1_* = layer-1 power, L1b_* = layer 1b (19 Nov)
          "g125", "L1_g125", "L1b_g125")                     # 125% of the real contrast (20 Nov)
rd <- function(s) {
  f <- list.files(file.path(ROOT, RUNS, s), "^rep_\\d+\\.csv$", full.names = TRUE)
  if (!length(f)) return(NULL)
  x <- do.call(rbind, lapply(f, function(ff) { r <- read.csv(ff, stringsAsFactors = FALSE); r[intersect(names(r), c("diag", "preprocess", "set", "n_pc", "pcs_kept", "pc_noise", "pc_last_snr", "pc_var_share", "pc_depth_maxcor", "preprocess_s"))] <- NULL; r }))
  cbind(set = s, x, stringsAsFactors = FALSE)
}
x <- do.call(rbind, lapply(sets, rd))
cp <- function(k, n) if (n == 0) c(NA, NA) else binom.test(k, n)$conf.int
null_rule <- function(s, k, n) {
  if (s %in% c("g000", "L1b_g000") || n >= 100) return(if (k >= 10) "anti-conservative (>= 10/100)" else "calibrated (< 10/100)")  # extended diagnostics read with the main rule (set 19 Nov before the extension)
  if (n < 50) return(sprintf("incomplete (%d/50)", n))
  if (k <= 4) "calibrated (<= 4/50)" else if (k >= 8) "anti-conservative (>= 8/50)" else "inconclusive (5-7/50): extend to 100"
}
nul <- do.call(rbind, lapply(intersect(c("g000", "d1_bridge", "d2_deep", "d3_fixeddepth", "L1b_g000"), unique(x$set)), function(s) {
  a <- x[x$set == s, ]
  do.call(rbind, lapply(c("sigdots", "scshc", "wald"), function(m) {
    K <- a[[paste0("K_", m)]]; ok <- !is.na(K); k <- sum(K[ok] > 1); n <- sum(ok); ci <- cp(k, n)
    data.frame(set = s, method = m, n_datasets = nrow(a), n_ok = n, false_splits = k, rate = round(k / n, 3),
               ci_low = round(ci[1], 3), ci_high = round(ci[2], 3),
               reading = if (m == "sigdots") null_rule(s, k, n) else "",
               median_K = median(K[ok]), max_K = max(K[ok]),
               median_minutes = round(median(a[[paste0(m, "_s")]], na.rm = TRUE) / 60, 1))
  }))
}))
pw <- do.call(rbind, lapply(intersect(c("g025", "g050", "g100", "g125", "L1_g025", "L1_g050", "L1_g100", "L1_g125", "L1b_g025", "L1b_g050", "L1b_g100", "L1b_g125"), unique(x$set)), function(s) {
  a <- x[x$set == s, ]
  do.call(rbind, lapply(c("sigdots", "scshc", "wald"), function(m) {
    K <- a[[paste0("K_", m)]]; ari <- a[[paste0("ari_", m)]]; n <- sum(!is.na(K)); k3 <- sum(K == 3, na.rm = TRUE); ci <- cp(k3, n)
    data.frame(set = s, gamma = a$gamma[1], method = m, n = n, ari_mean = round(mean(ari, na.rm = TRUE), 3),
               ari_median = round(median(ari, na.rm = TRUE), 3), ari_q25 = round(quantile(ari, .25, na.rm = TRUE), 3),
               ari_q75 = round(quantile(ari, .75, na.rm = TRUE), 3), K3 = k3, K3_rate = round(k3 / n, 3),
               K3_ci_low = round(ci[1], 3), K3_ci_high = round(ci[2], 3), split_rate = round(mean(K > 1, na.rm = TRUE), 3),
               median_K = median(K, na.rm = TRUE), candidate_ari = round(mean(a$ari_candidate, na.rm = TRUE), 3))
  }))
}))
out <- file.path(ROOT, "summary"); dir.create(out, showWarnings = FALSE)
write.csv(x, file.path(out, paste0("20261118_OVSemiSyn_all_rows", TAG, ".csv")), row.names = FALSE)
write.csv(nul, file.path(out, paste0("20261118_OVSemiSyn_null", TAG, ".csv")), row.names = FALSE)
if (!is.null(pw)) write.csv(pw, file.path(out, paste0("20261118_OVSemiSyn_power", TAG, ".csv")), row.names = FALSE)
cat("rows per set:\n"); print(table(x$set))
cat("\nNULL\n"); print(nul, row.names = FALSE)
cat("\nPOWER\n"); print(pw, row.names = FALSE)
