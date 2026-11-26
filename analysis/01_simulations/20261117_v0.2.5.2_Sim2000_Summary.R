#!/usr/bin/env Rscript
# 20261117_v0.2.5.2_Sim2000_Summary.R
# Summaries of 20261117_v0.2.5.2_Sim2000.R (experiments 1 and 2 at 2,000 units). Read-only on the run files; writes
# results/20261117_v0.2.5.2_Sim2000/summary/*.csv and prints the tables.
#   k0sweep : per K0, global null (rejection, false-split rate, median K) and three domains (ARI, K = 3 rate).
#   pvalcmp : normal-adaptive (this run) against the published 26 Aug bootstrap runs on the same datasets, matched by
#             (scenario, delta, rep): null rejection; alternatives ARI, K, exact-K rate, per-dataset agreement.
#   timing  : per scenario and configuration, median elapsed seconds and null draws; paired ratios to bootstrap 10-50.
PROJECT <- "/home/guanao/Projects/spaSigClust"
ROOT <- file.path(PROJECT, "results/20261117_v0.2.5.2_Sim2000")
OUT <- file.path(ROOT, "summary"); dir.create(OUT, showWarnings = FALSE)
read_all <- function(exp) {
  f <- list.files(file.path(ROOT, exp), pattern = "^rep_.*[.]csv$", recursive = TRUE, full.names = TRUE)
  if (!length(f)) return(NULL)
  do.call(rbind, lapply(f, utils::read.csv, stringsAsFactors = FALSE))
}
ci <- function(x, n) { b <- stats::binom.test(x, n)$conf.int; sprintf("%.2f-%.2f", b[1], b[2]) }
show <- function(d, name) { utils::write.csv(d, file.path(OUT, paste0(name, ".csv")), row.names = FALSE); cat("\n==", name, "\n"); print(d, row.names = FALSE) }

# ---- experiment 1 ----
k0 <- read_all("k0sweep")
if (!is.null(k0)) {
  nl <- k0[k0$scenario == "null", ]
  if (nrow(nl)) show(do.call(rbind, lapply(split(nl, nl$K0), function(d) data.frame(
    K0 = d$K0[1], n = nrow(d), failed = sum(!d$ok), root_rejections = sum(d$root_reject, na.rm = TRUE),
    rejection_rate = mean(d$root_reject, na.rm = TRUE), ci95 = ci(sum(d$root_reject, na.rm = TRUE), sum(d$ok)),
    any_split = mean(d$n_significant > 0, na.rm = TRUE), median_K = stats::median(d$K_certified, na.rm = TRUE),
    median_s = stats::median(d$elapsed_s)))), "exp1_k0sweep_null")
  al <- k0[k0$scenario == "three", ]
  if (nrow(al)) show(do.call(rbind, lapply(split(al, al$K0), function(d) data.frame(
    K0 = d$K0[1], n = nrow(d), failed = sum(!d$ok), mean_ari_candidate = mean(d$ari_observed, na.rm = TRUE),
    mean_ari_retained = mean(d$ari_certified, na.rm = TRUE), K3_rate = mean(d$K_certified == 3, na.rm = TRUE),
    median_K = stats::median(d$K_certified, na.rm = TRUE), median_s = stats::median(d$elapsed_s)))), "exp1_k0sweep_three")
}

# ---- experiment 2: accuracy ----
pv <- read_all("pvalcmp")
if (!is.null(pv)) {
  R <- file.path(PROJECT, "results")
  pub_null <- utils::read.csv(file.path(R, "20260826_spaSigClustHC_PoissonNULL_n2000_p2000_wBaselineWald_v0.2.5.2/null_per_run_metrics.csv"))
  pub_alt <- function(folder, scen) { d <- utils::read.csv(file.path(R, folder, "alt_per_run_metrics.csv")); d$scen <- scen; d }
  pa <- rbind(
    pub_alt("20260826_spaSigClustHC_PoissonALT_n2000_p2000q200_wBaselineWald_v0.2.5.2", "three")[, c("scen", "delta", "rep", "ari_observed", "ari_hssc_certified", "n_hssc_certified")],
    pub_alt("20260826_spaSigClustHC_PoissonALT_n2000_p2000q200_wBaselineWald_v0.2.5.2_Kture=5", "five")[, c("scen", "delta", "rep", "ari_observed", "ari_hssc_certified", "n_hssc_certified")],
    pub_alt("20260826_spaSigClustHC_PoissonALT_n2000_p2000q200_wBaselineWald_v0.2.5.2_varyDelta", "delta")[, c("scen", "delta", "rep", "ari_observed", "ari_hssc_certified", "n_hssc_certified")])
  nl <- merge(pv[pv$scenario == "null", ], pub_null[, c("rep", "hssc_root_p", "hssc_root_reject")], by = "rep")
  if (nrow(nl)) show(data.frame(
    scenario = "null", n = nrow(nl), normal_rejections = sum(nl$root_reject, na.rm = TRUE),
    normal_rate = mean(nl$root_reject, na.rm = TRUE), normal_ci95 = ci(sum(nl$root_reject, na.rm = TRUE), sum(nl$ok)),
    bootstrap_rejections = sum(nl$hssc_root_reject), bootstrap_rate = mean(nl$hssc_root_reject),
    both_reject = sum(nl$root_reject == 1 & nl$hssc_root_reject == 1), normal_only = sum(nl$root_reject == 1 & nl$hssc_root_reject == 0),
    bootstrap_only = sum(nl$root_reject == 0 & nl$hssc_root_reject == 1),
    cor_root_p = stats::cor(nl$root_p, nl$hssc_root_p, method = "spearman")), "exp2_pvalcmp_null")
  al <- pv[pv$scenario != "null", ]
  if (nrow(al)) {
    al$scen <- ifelse(grepl("^delta", al$scenario), "delta", al$scenario)
    m <- merge(al, pa, by = c("scen", "delta", "rep"), suffixes = c("", ".boot"))
    stopifnot(nrow(m) == nrow(al), isTRUE(all.equal(m$ari_observed, m$ari_observed.boot, tolerance = 1e-8)))   # same candidate tree
    m$group <- ifelse(m$scen == "delta", sprintf("delta %.1f", m$delta), m$scen)
    show(do.call(rbind, lapply(split(m, m$group), function(d) data.frame(
      group = d$group[1], n = nrow(d), failed = sum(!d$ok), n_true = d$n_true[1],
      ari_normal = mean(d$ari_certified, na.rm = TRUE), ari_bootstrap = mean(d$ari_hssc_certified),
      exactK_normal = mean(d$K_certified == d$n_true, na.rm = TRUE), exactK_bootstrap = mean(d$n_hssc_certified == d$n_true),
      same_K = mean(d$K_certified == d$n_hssc_certified, na.rm = TRUE),
      median_s_normal = stats::median(d$elapsed_s)))), "exp2_pvalcmp_alternatives")
  }
}

# ---- experiment 2: timing ----
tm <- read_all("timing")
if (!is.null(tm)) {
  show(do.call(rbind, lapply(split(tm, list(tm$scenario, tm$config), drop = TRUE), function(d) data.frame(
    scenario = d$scenario[1], config = d$config[1], n = nrow(d), failed = sum(!d$ok),
    median_elapsed_s = stats::median(d$elapsed_s), median_cpu_s = stats::median(d$cpu_s),
    median_null_draws = stats::median(d$null_draws), rejection_or_exactK = if (d$scenario[1] == "null")
      mean(d$root_reject, na.rm = TRUE) else mean(d$K_certified == d$n_true, na.rm = TRUE),
    median_load1 = stats::median((d$load1_before + d$load1_after) / 2)))), "exp2_timing_by_config")
  w <- reshape(tm[, c("scenario", "rep", "config", "elapsed_s")], idvar = c("scenario", "rep"), timevar = "config", direction = "wide")
  if (all(c("elapsed_s.boot10_50", "elapsed_s.boot20_120", "elapsed_s.normal10_50") %in% names(w))) {
    w$normal_over_boot10_50 <- w$elapsed_s.normal10_50 / w$elapsed_s.boot10_50
    w$boot20_120_over_boot10_50 <- w$elapsed_s.boot20_120 / w$elapsed_s.boot10_50
    show(do.call(rbind, lapply(split(w, w$scenario), function(d) data.frame(
      scenario = d$scenario[1], n_paired = sum(stats::complete.cases(d)),
      median_ratio_normal_vs_boot10_50 = stats::median(d$normal_over_boot10_50, na.rm = TRUE),
      median_ratio_boot20_120_vs_boot10_50 = stats::median(d$boot20_120_over_boot10_50, na.rm = TRUE)))), "exp2_timing_paired_ratios")
  }
}
cat("\nsummary written to", OUT, "\n")
