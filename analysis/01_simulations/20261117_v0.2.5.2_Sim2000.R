#!/usr/bin/env Rscript
# 20261117_v0.2.5.2_Sim2000.R
#
# Two new 2,000-unit simulation experiments for the revised Figures 2-3 and supplement (user, 2026-11-17:
# "1. run a k0 sweep for 2000 2. run a 2000-based ND versus bootrap: timing and accuracy, this goes to supp
#  3. keep new figure 2 and figure 3 bootstrap based and 2k based").
#
# Code: the reference implementation v0.2.5.2 (published kNN5 model: Matern 3/2, eta = 1, ell = median 5th-NN
# distance, gene covariance about the node mean). Settings come from one of the paper's own 26 Aug 50x40 scripts
# (md5 checked): its settings and helper functions are evaluated from its own source (every top-level statement
# before its main loop, except dir.create / message / print), and its SigDoTS call is repeated unchanged. The
# v0.2.5.2 wrapper / core and the paper's simulator are sourced unchanged (md5 checked).
#
# Data: the paper's datasets, read from the 14 Nov data step (results/20261114_v0.2.5.10_Fig2Synthetic/<scenario>_
# 50x40/data/unit_NNN.rds), which simulated them with the paper's simulator and seeds with the BLAS thread count
# unset. Only that reproduces the paper's data: the generator draws the latent field through eigen() of the lattice
# kernel, whose eigenvalues repeat, so with 1 thread the data differ (first smoke test, 17 Nov: rep 1 candidate ARI
# 0.730 against the published 0.826; with the saved data the candidate partition equals the published one).
# Each file's seed_design and thread note are checked.
#
# Experiments:
#   k0sweep  <null|three> : K0 in {4, 6, 9, 12, 18} (the published 144-unit sweep's grid), bootstrap B 10-50,
#                           method seed = seed_design + 100 + K0 (as in the published 144-unit K0 scripts).
#                           Data: the 26 Aug 50x40 global-null datasets / three-domain datasets (delta 1.3).
#   pvalcmp  <null|three|five|delta0.90|delta1.10|delta1.30|delta1.50|delta1.70> :
#                           normal-adaptive p-values (10 initial / 50 refine draws) on the 26 Aug datasets with the
#                           26 Aug method seed (seed_design + 2), so the candidate tree is the one the published
#                           bootstrap run tested; only the p-value method differs.
#   k0labels <three>        : the k0sweep three-domain runs again (same data, seeds and call), also computing the
#                           24 Aug 144-unit K0 script's boundary F1 (raw / retained; its own boundary_metrics(), md5
#                           checked, k_nn 6) and the oracle ARI (oracle_ari_observed_tree() of the v0.2.5.2 tree utils, with
#                           the 24 Aug script's invariant checks), and saving labels and tree to rep_<RRR>_K<KK>_detail.rds.
#                           Needed by the paper's K0-sweep plot script (Figure 3 h); added 17 Nov 19:40.
#   timing   <null|three|five> : three configurations back to back on each dataset in one single-core process:
#                           bootstrap B 10-50 (simulation setting), bootstrap B 20-120 (real-data setting) and
#                           normal-adaptive 10/50; the order rotates with the replicate. Records elapsed and CPU
#                           seconds, null draws used, and the node's 1-minute load average before and after.
#
# Usage (from anywhere): R_LIBS=/home/guanao/R/x86_64-pc-linux-gnu-library/4.2 OMP_NUM_THREADS=1 \
#   OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 Rscript 20261117_v0.2.5.2_Sim2000.R <experiment> <scenario> <first rep> <last rep>
# Writes results/20261117_v0.2.5.2_Sim2000/<experiment>/<scenario>/rep_<RRR>[_<tag>].csv (an existing file is skipped).

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
EXPERIMENT <- args[1]; SCEN <- args[2]; FIRST <- as.integer(args[3]); LAST <- as.integer(args[4])
stopifnot(EXPERIMENT %in% c("k0sweep", "k0labels", "pvalcmp", "timing"), is.finite(FIRST), is.finite(LAST), FIRST >= 1L, LAST >= FIRST)
if (!identical(Sys.getenv("OPENBLAS_NUM_THREADS"), "1")) stop("Export OPENBLAS_NUM_THREADS=1 before starting R.")
if (nzchar(Sys.getenv("SPASIGCLUST_SMOKE")) || nzchar(Sys.getenv("PANEL_SOURCE_ONLY"))) stop("Unset SPASIGCLUST_SMOKE / PANEL_SOURCE_ONLY.")

PROJECT <- "/home/guanao/Projects/spaSigClust"
setwd(file.path(PROJECT, "scripts"))                 # the paper scripts source their files from scripts/
md5_ok <- function(f, h) identical(unname(tools::md5sum(f)), h)
BASES <- list(
  null   = c("20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_NULL_p2000_wBaselineandWald.R", "a2292cadef9bd8a64e8b8dffc1270ffe"),
  three  = c("20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_p2000_wBaselineandWald.R", "9b20c9d823c0dd89e56f0ce64b75f18f"),
  five   = c("20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_p2000_wBaselineandWald_Kture=5.R", "b70a394589d838d4225f6af1ecea5661"),
  delta  = c("20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_p2000_wBaselineandWald_varyDelta.R", "43e12482fb271a0af96ab23a0373a487"))
KIND <- if (grepl("^delta[0-9.]+$", SCEN)) "delta" else SCEN
stopifnot(KIND %in% names(BASES))
if (EXPERIMENT == "k0sweep") stopifnot(KIND %in% c("null", "three"))
if (EXPERIMENT == "k0labels") stopifnot(KIND == "three")
if (EXPERIMENT == "timing") stopifnot(KIND %in% c("null", "three", "five"))
BASE <- BASES[[KIND]][1]
stopifnot(md5_ok(BASE, BASES[[KIND]][2]),
          md5_ok("spaSigClust_core_v0.2.5.2HC_wrapper.R", "54e1f691f8b7c19075ba3b2aa8df6beb"),
          md5_ok("spaSigClust_core_v0.2.5.2.R", "ecea007521048784f303734b3d549b25"),
          md5_ok("simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R", "f937dc62d9f006b3d78129a7f218005d"))

# ---- evaluate the paper script's preamble (everything before its main loop) ----
ex <- parse(BASE, keep.source = FALSE)
head_of <- function(e) if (is.call(e)) paste(deparse(e[[1]]), collapse = "") else ""
first_for <- which(vapply(ex, head_of, "") == "for")[1]
stopifnot(is.finite(first_for))
for (i in seq_len(first_for - 1L)) {
  if (head_of(ex[[i]]) %in% c("dir.create", "message", "print")) next
  eval(ex[[i]], envir = globalenv())
}
stopifnot(exists("spa_sigtest_multicluster", mode = "function"), exists("simulate_alt_data", mode = "function"),
          P == 2000L, Q_SIGNAL == 200L, KERNEL == "matern32", ALPHA == 0.05, B_MIN == 10L, B_MAX == 50L,
          PVALUE_METHOD == "bootstrap", NORMAL_N_INITIAL == 10L, NORMAL_N_REFINE == 50L, KNN_GRAPH == 6L,
          N_COMP_MIN == 0.05, TREE_PCA_DIMS == 15L, MIN_NODE_SIZE == 20L, MIN_CHILD_SIZE == 8L,
          CLUSTER_METHOD == "kmeans", SEED_BASE == 240406L, NX == 50L, NY == 40L)
if (KIND == "null") stopifnot(K0 == 5L)
if (KIND == "three") stopifnot(K0 == 5L, identical(DELTA_GRID, 1.3))
if (KIND == "five") stopifnot(K0 == 8L, K_TRUE == 5L, identical(DELTA_GRID, 1.3),
                              identical(make_vertical_three_domain_labels, make_vertical_five_domain_labels))
if (KIND == "delta") {
  DELTA_THIS <- as.numeric(sub("^delta", "", SCEN))
  stopifnot(K0 == 5L, any(abs(DELTA_GRID - DELTA_THIS) < 1e-9))
}
if (!exists("adjusted_rand_index", mode = "function")) {      # the NULL script has no ARI helper; the ALT scripts' one
  adjusted_rand_index <- function(labels_true, labels_pred) {
    tab <- table(labels_true, labels_pred); s2 <- function(x) sum(x * (x - 1) / 2); n <- sum(tab)
    ex2 <- s2(rowSums(tab)) * s2(colSums(tab)) / (n * (n - 1) / 2)
    den <- 0.5 * (s2(rowSums(tab)) + s2(colSums(tab))) - ex2
    if (den == 0) return(NA_real_); (s2(tab) - ex2) / den
  }
}
cert_labels <- function(n, regions) { out <- integer(n); for (i in seq_along(regions)) out[regions[[i]]$spot_indices] <- i; out }
if (EXPERIMENT == "k0labels") {                              # boundary_metrics() from the published 144-unit K0 script
  K0SCRIPT <- "20260824_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_DifferentOverSegK.R"
  stopifnot(md5_ok(K0SCRIPT, "916601f681e0b4df536c659293f730f0"))
  ek <- parse(K0SCRIPT, keep.source = FALSE)
  is_bm <- vapply(ek, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("boundary_metrics")), TRUE)
  stopifnot(sum(is_bm) == 1L); eval(ek[[which(is_bm)]], envir = globalenv())
  stopifnot(exists("build_knn_graph", mode = "function"), exists("oracle_ari_observed_tree", mode = "function"),
            exists(".partition_adjusted_rand_index", mode = "function"))
}
LAST_FIT <- NULL

# ---- data, exactly as in the paper script's main loop ----
delta_of <- function() switch(KIND, null = NA_real_, three = DELTA_GRID, five = DELTA_GRID, delta = DELTA_THIS)
seed_design_of <- function(rep_id) {
  if (KIND == "null") SEED_BASE + rep_id else SEED_BASE + 10000L * as.integer(round(delta_of() * 100)) + rep_id
}
DATA_ROOT <- file.path(PROJECT, "results/20261114_v0.2.5.10_Fig2Synthetic")
DELTAS <- c(0.9, 1.1, 1.3, 1.5, 1.7)
data_file_of <- function(rep_id) {
  sub <- c(null = "null_50x40", three = "alt3_50x40", five = "alt5_50x40", delta = "delta_50x40")[[KIND]]
  unit <- if (KIND == "delta") (which(abs(DELTAS - DELTA_THIS) < 1e-9) - 1L) * 10L + rep_id else rep_id
  file.path(DATA_ROOT, sub, "data", sprintf("unit_%03d.rds", unit))
}
make_sim <- function(rep_id) {
  u <- readRDS(data_file_of(rep_id))
  stopifnot(identical(as.integer(u$seed_design), as.integer(seed_design_of(rep_id))),
            identical(u$blas_threads, "default (unset)"), nrow(u$X) == NX * NY, ncol(u$X) == P,
            nrow(u$coords) == NX * NY, length(u$true_domain) == NX * NY)
  u
}

load1 <- function() as.numeric(strsplit(readLines("/proc/loadavg"), " ")[[1]][1])
run_one <- function(sim, K_use, seed_method, pmethod, bmin, bmax) {
  l0 <- load1(); t0 <- proc.time()
  hssc <- tryCatch(
    spa_sigtest_multicluster(
      X = sim$X, coords = sim$coords, K0 = K_use, B_min = bmin, B_max = bmax, alpha = ALPHA,
      k_nn = KNN_GRAPH, n_comp_min = N_COMP_MIN, ci_pca_dims = TREE_PCA_DIMS,
      min_node_size = MIN_NODE_SIZE, min_child_size = MIN_CHILD_SIZE,
      seed = seed_method, cluster_method = CLUSTER_METHOD,
      pvalue_method = pmethod,
      normal_n_initial = NORMAL_N_INITIAL,
      normal_n_refine = NORMAL_N_REFINE,
      bayesspace_args = list(),
      null_args = list(kernel = KERNEL, r_cap = 30L,
                       strict = FALSE, allow_fallback = TRUE),
      verbose = FALSE, script_dir = "."),
    error = function(e) e)
  t1 <- proc.time(); l1 <- load1()
  LAST_FIT <<- hssc
  n <- nrow(sim$coords)
  base <- data.frame(K0 = K_use, seed_method = seed_method, pvalue_method = pmethod, B_min = bmin, B_max = bmax,
                     normal_n_initial = NORMAL_N_INITIAL, normal_n_refine = NORMAL_N_REFINE, n_spots = n,
                     n_true = length(unique(sim$true_domain)),
                     elapsed_s = round((t1 - t0)[["elapsed"]], 1),
                     cpu_s = round(sum((t1 - t0)[c("user.self", "sys.self")]), 1),
                     load1_before = l0, load1_after = l1, host = Sys.info()[["nodename"]], stringsAsFactors = FALSE)
  if (inherits(hssc, "error")) {
    return(cbind(base, ok = FALSE, error = conditionMessage(hssc), root_p = NA_real_, root_reject = NA_integer_,
                 n_tested = NA_integer_, n_significant = NA_integer_, null_draws = NA_integer_, K_raw = NA_integer_,
                 K_certified = NA_integer_, ari_observed = NA_real_, ari_certified = NA_real_, match_true_k = NA_integer_))
  }
  nt <- hssc$node_table
  root_p <- nt$raw_p[nt$node_id == hssc$observed_tree$root_id]
  root_p <- if (length(root_p) == 1L) root_p else NA_real_
  raw <- as.integer(factor(hssc$observed_tree$bayesspace$labels))
  cert <- cert_labels(n, hssc$certified_regions)
  K_cert <- length(unique(cert[cert != 0L]))
  draws <- if ("b_valid" %in% names(nt)) sum(nt$b_valid[nt$tested %in% TRUE], na.rm = TRUE) else NA_integer_
  cbind(base, ok = TRUE, error = NA_character_, root_p = root_p,
        root_reject = as.integer(is.finite(root_p) && root_p <= ALPHA),
        n_tested = sum(nt$tested, na.rm = TRUE), n_significant = sum(nt$significant, na.rm = TRUE),
        null_draws = draws, K_raw = length(unique(raw)), K_certified = K_cert,
        ari_observed = if (KIND == "null") NA_real_ else adjusted_rand_index(sim$true_domain, raw),
        ari_certified = if (KIND == "null") NA_real_ else adjusted_rand_index(sim$true_domain, cert),
        match_true_k = as.integer(K_cert == length(unique(sim$true_domain))))
}

OUT <- file.path(PROJECT, "results/20261117_v0.2.5.2_Sim2000", EXPERIMENT, SCEN)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
write_row <- function(row, f) { utils::write.csv(row, paste0(f, ".tmp"), row.names = FALSE); invisible(file.rename(paste0(f, ".tmp"), f)) }
K0_GRID <- c(4L, 6L, 9L, 12L, 18L)
CONFIGS <- data.frame(tag = c("boot10_50", "boot20_120", "normal10_50"), pmethod = c("bootstrap", "bootstrap", "normal_adaptive"),
                      bmin = c(10L, 20L, 10L), bmax = c(50L, 120L, 50L), stringsAsFactors = FALSE)
cat(sprintf("[Sim2000] %s / %s (base %s), reps %d-%d\n", EXPERIMENT, SCEN, BASE, FIRST, LAST))

for (rep_id in FIRST:LAST) {
  sd <- seed_design_of(rep_id)
  units <- switch(EXPERIMENT,
    k0sweep = , k0labels = data.frame(tag = sprintf("K%02d", K0_GRID), K = K0_GRID, seed_method = sd + 100L + K0_GRID,
                         pmethod = "bootstrap", bmin = B_MIN, bmax = B_MAX, stringsAsFactors = FALSE),
    pvalcmp = data.frame(tag = "", K = K0, seed_method = sd + 2L, pmethod = "normal_adaptive",
                         bmin = B_MIN, bmax = B_MAX, stringsAsFactors = FALSE),
    timing  = {
      ord <- ((seq_len(3L) + rep_id - 2L) %% 3L) + 1L                       # rotate the order with the replicate
      cbind(CONFIGS[ord, ], K = K0, seed_method = sd + 2L, order = 1:3)
    })
  files <- file.path(OUT, ifelse(nzchar(units$tag), sprintf("rep_%03d_%s.csv", rep_id, units$tag), sprintf("rep_%03d.csv", rep_id)))
  if (all(file.exists(files))) { cat(sprintf("rep %d: done, skipped\n", rep_id)); next }
  sim <- make_sim(rep_id)
  for (j in seq_len(nrow(units))) {
    if (file.exists(files[j])) next
    u <- units[j, ]
    row <- run_one(sim, u$K, u$seed_method, u$pmethod, u$bmin, u$bmax)
    row <- cbind(experiment = EXPERIMENT, scenario = SCEN, base_script = BASE, data_folder = basename(dirname(dirname(data_file_of(rep_id)))),
                 data_unit = basename(data_file_of(rep_id)), rep = rep_id, seed_design = sd,
                 delta = delta_of(), config = if (nzchar(u$tag)) u$tag else u$pmethod,
                 run_order = if (EXPERIMENT == "timing") u$order else NA_integer_, row, stringsAsFactors = FALSE)
    if (EXPERIMENT == "k0labels" && isTRUE(row$ok)) {        # as the 24 Aug K0 script and its add_oracle_metrics()
      fit <- LAST_FIT; n <- nrow(sim$coords)
      raw <- as.integer(factor(fit$observed_tree$bayesspace$labels)); cert <- cert_labels(n, fit$certified_regions)
      braw <- boundary_metrics(sim$true_domain, raw, sim$coords, k_nn = KNN_GRAPH)
      bcert <- boundary_metrics(sim$true_domain, cert, sim$coords, k_nn = KNN_GRAPH)
      oracle <- oracle_ari_observed_tree(observed_tree = fit$observed_tree, truth_labels = sim$true_domain)
      cnodes <- vapply(fit$certified_regions, function(r) as.integer(r$node_id), integer(1))
      found <- any(vapply(strsplit(oracle$ranking$selected_nodes, ",", fixed = TRUE),
                          function(ns) setequal(as.integer(ns), cnodes), logical(1)))
      tol <- 1e-10
      stopifnot(abs(.partition_adjusted_rand_index(raw, sim$true_domain) - row$ari_observed) <= tol,
                abs(.partition_adjusted_rand_index(cert, sim$true_domain) - row$ari_certified) <= tol, found,
                oracle$oracle_ari + tol >= row$ari_observed, oracle$oracle_ari + tol >= row$ari_certified)
      row <- cbind(row, boundary_precision_raw = unname(braw["boundary_precision"]), boundary_recall_raw = unname(braw["boundary_recall"]),
                   boundary_f1_raw = unname(braw["boundary_f1"]), boundary_precision_certified = unname(bcert["boundary_precision"]),
                   boundary_recall_certified = unname(bcert["boundary_recall"]), boundary_f1_certified = unname(bcert["boundary_f1"]),
                   ari_oracle = oracle$oracle_ari, K_oracle = oracle$oracle_k, n_oracle_prunings = oracle$number_of_prunings,
                   n_oracle_ties = oracle$number_of_oracle_ties, certified_pruning_found = found)
      saveRDS(list(rep = rep_id, K0 = u$K, seed_method = u$seed_method, true_domain = sim$true_domain, coords = sim$coords,
                   raw_labels = raw, certified_labels = cert, certified_nodes = cnodes, observed_tree = fit$observed_tree,
                   node_table = fit$node_table, oracle = oracle), sub("[.]csv$", "_detail.rds", files[j]))
    }
    write_row(row, files[j])
    cat(sprintf("%s %s rep %d %s: K0 %d root p %.3f%s | K %d | ARI %s | draws %s | %.0f s (load %.1f)\n",
                EXPERIMENT, SCEN, rep_id, row$config, u$K, row$root_p, if (isTRUE(row$root_reject == 1L)) " REJECT" else "",
                row$K_certified, format(round(row$ari_certified, 3)), row$null_draws, row$elapsed_s, row$load1_before))
  }
  rm(sim); invisible(gc(verbose = FALSE))
}
cat("worker done\n")
