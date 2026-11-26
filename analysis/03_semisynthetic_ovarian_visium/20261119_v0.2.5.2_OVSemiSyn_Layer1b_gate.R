# 20261119_v0.2.5.2_OVSemiSyn_Layer1b_gate.R
# Gate after the layer-1b smoke (array tasks 1 = gamma 0 rep 1, 161 = gamma 1 rep 1). Fixed 19 Nov before any result.
# Passes when (a) both datasets have a log-CPM row (runs/) and a PRsp row (runs_prep/PRsp/) with SigDoTS, HC-Wald and
# scSHC run without error, and (b) the null dataset's gene means match the real ones: median over genes of
# observed mean / (mean library size x exp(b0)) within 0.9-1.1 (checks the centring of exp(Z)). No rule on test results.
ROOT <- "/mnt/research/Yan_Lab/Projects/SigDoTS/results/20261118_v0.2.5.2_OVSemiSyn"
ok <- TRUE
for (s in c("L1b_g000", "L1b_g100")) for (d in c("runs", "runs_prep/PRsp")) {
  f <- file.path(ROOT, d, s, "rep_001.csv")
  if (!file.exists(f)) { cat("missing", f, "\n"); ok <- FALSE; next }
  r <- read.csv(f, stringsAsFactors = FALSE)
  err <- unlist(r[intersect(names(r), c("sigdots_error", "wald_error", "scshc_error"))])
  bad <- !isTRUE(r$sigdots_ok) || any(!is.na(err) & nzchar(err)) || anyNA(unlist(r[c("K_sigdots", "K_wald", "K_scshc")]))
  cat(sprintf("%-9s %-15s ok %s | root p %s | K SigDoTS %s, Wald %s, scSHC %s | ARI SigDoTS %s | %s s\n", s, d,
              !bad, signif(r$root_p, 3), r$K_sigdots, r$K_wald, r$K_scshc, signif(r$ari_sigdots, 3), r$sigdots_s))
  if (bad) ok <- FALSE
}
st <- readRDS(file.path(ROOT, "setup/setup.rds"))
u <- readRDS(file.path(ROOT, "data/L1b_g000/unit_001.rds")); v <- readRDS(file.path(ROOT, "data/g000/unit_001.rds"))
ratio <- colMeans(u$C) / (mean(u$lib_size) * exp(st$b0))
cat(sprintf("gene mean / expected: median %.3f (10-90%%: %.3f-%.3f)\n", median(ratio), quantile(ratio, .1), quantile(ratio, .9)))
cat(sprintf("median UMI per spot (2,000 genes): layer 1b %.0f, layer 2 %.0f; zero fraction: layer 1b %.3f, layer 2 %.3f\n",
            median(rowSums(u$C)), median(rowSums(v$C)), mean(u$C == 0), mean(v$C == 0)))
if (!(median(ratio) >= 0.9 && median(ratio) <= 1.1)) { cat("gene means off\n"); ok <- FALSE }
cat(if (ok) "GATE PASS\n" else "GATE FAIL\n")
