#!/usr/bin/env Rscript
# 20261117_v0.2.5.2_Sim2000_K0PlotInput.R
# Writes experiment 1 (K0 sweep at 2,000 units, bootstrap, v0.2.5.2) in the per-run format that the paper's K0-sweep
# plot script reads (20260821_..._DifferentOverSegK_Plot.R; copy 20261117_v0.2.5.2_Fig3fh_K0Sweep_n2000_Plot.R):
#   null_per_run_metrics.csv            <- results/20261117_v0.2.5.2_Sim2000/k0sweep/null/   (100 datasets x 5 K0)
#   alt_per_run_metrics_with_oracle.csv <- results/20261117_v0.2.5.2_Sim2000/k0labels/three/ (10 datasets x 5 K0)
# The k0labels rows repeat the k0sweep three-domain runs (same data, seeds and call) and add boundary F1 and oracle
# ARI; their K, root p-value and ARI are checked to equal the k0sweep rows.
PROJECT <- "/home/guanao/Projects/spaSigClust"
ROOT <- file.path(PROJECT, "results/20261117_v0.2.5.2_Sim2000")
OUT <- file.path(ROOT, "k0sweep_plotinput"); dir.create(OUT, showWarnings = FALSE)
rd <- function(d) { f <- list.files(d, pattern = "^rep_.*[.]csv$", full.names = TRUE); do.call(rbind, lapply(f, utils::read.csv, stringsAsFactors = FALSE)) }

nl <- rd(file.path(ROOT, "k0sweep/null"))
stopifnot(nrow(nl) == 500L, all(nl$ok), identical(sort(unique(nl$K0)), c(4L, 6L, 9L, 12L, 18L)))
null_out <- data.frame(rep = nl$rep, K_input = nl$K0, K_raw = nl$K_raw, K_certified = nl$K_certified, alpha = 0.05,
                       root_p = nl$root_p, root_reject = nl$root_reject, n_certified_splits = nl$n_significant,
                       failed = !nl$ok, seed_design = nl$seed_design, seed_method = nl$seed_method,
                       pvalue_method = nl$pvalue_method, B_min = nl$B_min, B_max = nl$B_max, n_spots = nl$n_spots,
                       data_unit = nl$data_unit)
null_out <- null_out[order(null_out$K_input, null_out$rep), ]
utils::write.csv(null_out, file.path(OUT, "null_per_run_metrics.csv"), row.names = FALSE)

lb <- rd(file.path(ROOT, "k0labels/three"))
sw <- rd(file.path(ROOT, "k0sweep/three"))
stopifnot(nrow(lb) == 50L, all(lb$ok), nrow(sw) == 50L)
m <- merge(lb, sw[, c("rep", "K0", "K_certified", "root_p", "ari_observed", "ari_certified")], by = c("rep", "K0"), suffixes = c("", ".sweep"))
stopifnot(nrow(m) == 50L, identical(m$K_certified, m$K_certified.sweep), isTRUE(all.equal(m$root_p, m$root_p.sweep)),
          isTRUE(all.equal(m$ari_observed, m$ari_observed.sweep)), isTRUE(all.equal(m$ari_certified, m$ari_certified.sweep)),
          all(m$certified_pruning_found))
alt_out <- data.frame(delta = m$delta, rep = m$rep, K_input = m$K0, K_raw = m$K_raw, K_certified = m$K_certified,
                      K_true = m$n_true, ari_raw = m$ari_observed, ari_certified = m$ari_certified, ari_oracle = m$ari_oracle,
                      K_oracle = m$K_oracle, boundary_f1_raw = m$boundary_f1_raw, boundary_f1_certified = m$boundary_f1_certified,
                      root_p = m$root_p, failed = !m$ok, seed_design = m$seed_design, seed_method = m$seed_method,
                      pvalue_method = m$pvalue_method, B_min = m$B_min, B_max = m$B_max, n_spots = m$n_spots,
                      data_unit = m$data_unit)
alt_out <- alt_out[order(alt_out$K_input, alt_out$rep), ]
utils::write.csv(alt_out, file.path(OUT, "alt_per_run_metrics_with_oracle.csv"), row.names = FALSE)
cat("written", OUT, "\n")
print(aggregate(cbind(ari_raw, ari_certified, ari_oracle, boundary_f1_raw, boundary_f1_certified) ~ K_input, alt_out, mean))
