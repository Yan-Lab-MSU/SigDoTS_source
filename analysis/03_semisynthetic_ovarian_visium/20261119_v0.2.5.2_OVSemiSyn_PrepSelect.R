#!/usr/bin/env Rscript
# 20261119_v0.2.5.2_OVSemiSyn_PrepSelect.R
# Selection among the preprocessing candidates given as arguments (default: round 1), on DEVELOPMENT data only; rule fixed 19 Nov before any development result:
#   a candidate qualifies if all 40 development datasets ran without error and SigDoTS split at most 3 of the 30
#   development nulls; among qualifiers, the highest mean SigDoTS ARI on the 10 development gamma = 1 datasets wins.
# Prints the table and ends with "SELECT <PREP>" or "SELECT NONE: <reason>". Read-only.
ROOT <- "/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261118_v0.2.5.2_OVSemiSyn/runs_prep"
args <- commandArgs(trailingOnly = TRUE)
cands <- if (length(args)) args else c("PR15", "PRsnr10", "LOGsnr10")      # round 1; round 2 (19 Nov): PR5 PRsp
rd <- function(prep, set) { f <- list.files(file.path(ROOT, prep, set), "^rep_[0-9]+[.]csv$", full.names = TRUE)
  if (!length(f)) return(NULL); do.call(rbind, lapply(f, function(x) read.csv(x, stringsAsFactors = FALSE)[, c(
    "rep", "n_pc", "pc_last_snr", "pc_depth_maxcor", "sigdots_ok", "sigdots_s", "root_p", "K_sigdots", "ari_sigdots",
    "K_scshc", "ari_scshc", "K_wald", "wald_error", "scshc_error")])) }
tab <- do.call(rbind, lapply(cands, function(cp) {
  a <- rd(cp, "dev_g000"); b <- rd(cp, "dev_g100")
  na <- if (is.null(a)) 0L else nrow(a); nb <- if (is.null(b)) 0L else nrow(b)
  ok <- na == 30L && nb == 10L && all(c(a$sigdots_ok, b$sigdots_ok)) && all(is.na(c(a$wald_error, b$wald_error, a$scshc_error, b$scshc_error)))
  data.frame(prep = cp, null_rows = na, alt_rows = nb, ok = ok,
             null_splits = if (na) sum(a$K_sigdots > 1, na.rm = TRUE) else NA,
             null_p_floor = if (na) sum(a$root_p <= 0.0201, na.rm = TRUE) else NA,
             alt_ari_mean = if (nb) round(mean(b$ari_sigdots, na.rm = TRUE), 3) else NA,
             alt_K = if (nb) paste(names(table(b$K_sigdots)), table(b$K_sigdots), sep = ":", collapse = " ") else NA,
             scshc_null_splits = if (na) sum(a$K_scshc > 1, na.rm = TRUE) else NA,
             scshc_alt_ari = if (nb) round(mean(b$ari_scshc, na.rm = TRUE), 3) else NA,
             n_pc = if (na) paste(range(c(a$n_pc, b$n_pc)), collapse = "-") else NA,
             depth_maxcor = if (na) max(c(a$pc_depth_maxcor, b$pc_depth_maxcor)) else NA,
             sigdots_min_median = if (na) round(median(c(a$sigdots_s, b$sigdots_s)) / 60, 1) else NA)
}))
print(tab, row.names = FALSE)
dir.create(file.path(dirname(ROOT), "summary"), showWarnings = FALSE)
write.csv(tab, file.path(dirname(ROOT), "summary", sprintf("20261119_PrepSelect_dev_%s.csv", paste(cands, collapse = "_"))), row.names = FALSE)
q <- tab[tab$ok & tab$null_splits <= 3, ]
if (!all(tab$ok)) cat("note: incomplete or failed candidates:", paste(tab$prep[!tab$ok], collapse = ", "), "\n")
if (nrow(q) == 0L) cat("SELECT NONE: no candidate split at most 3 of 30 development nulls\n") else
  cat(sprintf("SELECT %s\n", q$prep[which.max(q$alt_ari_mean)]))
