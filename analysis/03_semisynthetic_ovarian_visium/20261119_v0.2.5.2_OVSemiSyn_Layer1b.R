#!/usr/bin/env Rscript
# 20261119_v0.2.5.2_OVSemiSyn_Layer1b.R
#
# Ovarian semisynthetic study, LAYER 1b = the paper's log-normal latent at real Visium depth (Guanao, 19 Nov: "log normal
# generator but the offset is the log real count depth"). Sits between layer 1 (same latent draws, ~7,000 counts per
# gene per spot) and layer 2 (same depth, gene means and region effects; NB copula with the tissue-fitted covariance).
# Generator, per dataset (seeds identical to layer 1, so Z is the same draw as the layer-1 dataset with that seed):
#   Z = L (W0 sqrt(sigma2) + Wr diag(sqrt(d_r)) U_f')        paper random_spiked_feature_cov (p 2000, 20 spikes var 1.8,
#                                                             sigma2 0.7), L = Cholesky of the Matern 3/2 kernel (as layer 1)
#   Zc_ig = Z_ig - v_ig / 2,  v_ig = K_ii (sigma2 + sum_k d_k U_gk^2)   (centring: E exp(Zc) = 1, so gene means stay real)
#   log lambda_ig = log s_i + b0_g + gamma (beta_{g,r(i)} - b0_g) + Zc_ig,   C_ig ~ Poisson(lambda_ig)
#   s_i = real library sizes resampled with replacement (as layer 2); b0, beta = layer-2 gene baselines and region log
#   rates (setup.rds), so gene means and region effects equal layer 2's.
# Each dataset is analysed twice: log-CPM (this script, MODE log; results runs/L1b_gNNN) and PRsp
# (20261119_v0.2.5.2_OVSemiSyn_RunPrep.R PRsp L1b_gNNN; results runs_prep/PRsp/L1b_gNNN). MODE gen only generates.
# Self-check at start: the paper latent code regenerates bridge rep 1 counts identically (data/d1_bridge/unit_001.rds).
# Seeds: gamma 0 -> 20261118 + 10000 * 901 + rep (reps 1-100); gamma > 0 -> 20261118 + 10000 * (1000 + round(100 gamma))
#        + rep (reps 1-30); covariance seed = seed_design, latent +1, SigDoTS +2, library sizes and counts +3.
# Usage: Rscript scripts/20261119_v0.2.5.2_OVSemiSyn_Layer1b.R <gamma> <first_rep> <last_rep> <gen|log>
# Output: results/20261118_v0.2.5.2_OVSemiSyn/{data,runs}/L1b_g000 | L1b_g025 | L1b_g050 | L1b_g100/

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
GAMMA <- as.numeric(args[1]); FIRST <- as.integer(args[2]); LAST <- as.integer(args[3]); MODE <- args[4]
stopifnot(GAMMA %in% c(0, 0.25, 0.5, 1, 1.25), is.finite(FIRST), is.finite(LAST), FIRST >= 1L, LAST >= FIRST, MODE %in% c("gen", "log"))   # 1.25 added 20 Nov
if (!identical(Sys.getenv("OPENBLAS_NUM_THREADS"), "1")) stop("Export OPENBLAS_NUM_THREADS=1 before starting R.")
if (nzchar(Sys.getenv("SPASIGCLUST_SMOKE")) || nzchar(Sys.getenv("PANEL_SOURCE_ONLY"))) stop("Unset SPASIGCLUST_SMOKE / PANEL_SOURCE_ONLY.")

PROJECT <- "/mnt/research/Yan_Lab/Projects/SigDoTS"
.libPaths(c(file.path(PROJECT, "software/R-4.3.2_library"), .libPaths()))   # GpGp, scry, scSHC
setwd(file.path(PROJECT, "scripts/20261118_sigdots_v0.2.5.2_code"))      # the paper scripts source their files from here
md5_ok <- function(f, h) identical(unname(tools::md5sum(f)), h)
BASE <- "20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_p2000_wBaselineandWald.R"
stopifnot(md5_ok(BASE, "9b20c9d823c0dd89e56f0ce64b75f18f"),
          md5_ok("spaSigClust_core_v0.2.5.2HC_wrapper.R", "54e1f691f8b7c19075ba3b2aa8df6beb"),
          md5_ok("spaSigClust_core_v0.2.5.2.R", "ecea007521048784f303734b3d549b25"),
          md5_ok("simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R", "f937dc62d9f006b3d78129a7f218005d"))

# ---- the paper script's preamble (everything before its main loop) ----
ex <- parse(BASE, keep.source = FALSE)
head_of <- function(e) if (is.call(e)) paste(deparse(e[[1]]), collapse = "") else ""
first_for <- which(vapply(ex, head_of, "") == "for")[1]
stopifnot(is.finite(first_for))
for (i in seq_len(first_for - 1L)) {
  if (head_of(ex[[i]]) %in% c("dir.create", "message", "print")) next
  eval(ex[[i]], envir = globalenv())
}
stopifnot(exists("spa_sigtest_multicluster", mode = "function"), exists("run_wald_on_tree", mode = "function"),
          exists("run_scshc_on_counts", mode = "function"), exists("adjusted_rand_index", mode = "function"),
          exists("lognorm_cpm", mode = "function"), isTRUE(have_scshc),
          KERNEL == "matern32", ALPHA == 0.05, B_MIN == 10L, B_MAX == 50L, PVALUE_METHOD == "bootstrap",
          KNN_GRAPH == 6L, N_COMP_MIN == 0.05, TREE_PCA_DIMS == 15L, WALD_PCA_DIMS == 15L,
          MIN_NODE_SIZE == 20L, MIN_CHILD_SIZE == 8L, CLUSTER_METHOD == "kmeans")
K0_OV <- 15L

# ---- template and generator (identical to the setup script's gen_one) ----
ROOT <- file.path(PROJECT, "results/20261118_v0.2.5.2_OVSemiSyn")
st <- readRDS(file.path(ROOT, "setup/setup.rds"))
L <- readRDS(file.path(ROOT, "setup/spatial_chol.rds"))
sim_env <- globalenv()
bc <- st$barcodes; genes <- st$genes; region <- st$region; lib_real <- st$lib_real
beta <- st$beta; b0 <- st$b0; size <- st$size
Uk <- st$spikes$U; lk <- st$spikes$lambda; dg <- st$spikes$diag; k_spk <- length(lk)
n <- length(bc); p <- length(genes)
stopifnot(nrow(L) == n, ncol(Uk) == k_spk, nrow(beta) == p)
gen_one <- function(seed, gamma) {
  set.seed(seed)
  s <- sample(lib_real, n, replace = TRUE)
  Z1 <- matrix(rnorm(n * k_spk), n, k_spk)
  Z2 <- matrix(rnorm(n * p), n, p)
  G <- Z1 %*% (sqrt(lk) * t(Uk)) + Z2 * rep(sqrt(dg), each = n)        # rows ~ N(0, R_g)
  E <- L %*% G                                                           # E ~ MN(0, K_ell, R_g)
  Ue <- pmin(pmax(pnorm(E), 1e-12), 1 - 1e-12)
  logmu <- b0 + gamma * (beta - b0)                                      # genes x regions
  M <- exp(t(logmu))[as.integer(region), , drop = FALSE] * s             # spots x genes
  C <- matrix(as.integer(qnbinom(Ue, size = rep(size, each = n), mu = M)), n, p,
              dimnames = list(bc, genes))
  list(C = C, X = sim_env$lognorm_cpm(C), lib_size = s, true_domain = as.integer(region),
       gamma = gamma, seed = seed)
}
saved_src <- readLines(file.path(ROOT, "setup/gen_one_source.txt"))
stopifnot(identical(saved_src, deparse(gen_one)))                          # same generator as the setup run

# ---- layer-1b generator (paper latent, real depth offset) ----
ell_chk <- median_5nn_lengthscale(st$coords)
stopifnot(abs(ell_chk - st$ell) < 1e-8 * st$ell)       # spatial_chol.rds = chol of the paper kernel at the paper ell
REG <- as.integer(region)
EFF <- t(beta - b0)                                    # regions x genes: region log-fold change vs the baseline
stopifnot(all(is.finite(EFF)), nrow(EFF) == nlevels(region), ncol(EFF) == p, length(b0) == p)
KD <- rowSums(L^2)                                     # diag of the spatial kernel (1 + nugget)
paper_latent <- function(seed) {                       # identical to the layer-1 / d1 bridge latent
  sp <- random_spiked_feature_cov(p = p, r_spikes = min(20L, max(2L, floor(p / 8L))), spike_var = 1.8,
                                  sigma2 = 0.7, seed = seed)
  set.seed(seed + 1L)                                  # sample_latent_MN with A_s replaced by the Cholesky factor
  W0 <- matrix(rnorm(n * p), n, p)
  Z0 <- (L %*% W0) * sqrt(sp$sigma2)
  Wr <- matrix(rnorm(n * length(sp$d_r)), n, length(sp$d_r))
  Zr <- (L %*% Wr) %*% diag(sqrt(sp$d_r), nrow = length(sp$d_r)) %*% t(sp$U_f)
  list(Z = Z0 + Zr, vg = sp$sigma2 + drop(sp$U_f^2 %*% sp$d_r))
}
gen_bridge0 <- function(seed) {                        # d1 bridge null, for the self-check only
  Z <- paper_latent(seed)$Z                            # evaluate first: a lazy argument would draw after set.seed(seed + 3)
  cnt <- simulate_counts_from_latent(Z, lib_shape = 10, lib_scale = 500, seed = seed + 3L)
  C <- cnt$C; storage.mode(C) <- "integer"; C
}
gen_depth <- function(seed, gamma = 0) {
  lt <- paper_latent(seed)
  Zc <- lt$Z - 0.5 * outer(KD, lt$vg)                  # E exp(Zc) = 1 per spot and gene
  logmu <- b0 + gamma * (beta - b0)                    # genes x regions, as layer 2
  set.seed(seed + 3L)
  s <- sample(lib_real, n, replace = TRUE)             # real library sizes, as layer 2
  lam <- exp(t(logmu)[REG, , drop = FALSE] + Zc) * s
  C <- matrix(as.integer(rpois(n * p, as.vector(lam))), n, p, dimnames = list(bc, genes))
  stopifnot(!anyNA(C))
  list(C = C, lib_size = s)
}
seed_of <- function(rep_id) if (GAMMA == 0) 20261118L + 10000L * 901L + rep_id else
  20261118L + 10000L * (1000L + as.integer(round(100 * GAMMA))) + rep_id
chk <- readRDS(file.path(ROOT, "data/d1_bridge/unit_001.rds"))
stopifnot(identical(as.integer(chk$seed), 20261118L + 10000L * 901L + 1L),
          identical(unname(gen_bridge0(as.integer(chk$seed))), unname(chk$C)))
cat("self-check: paper latent reproduces bridge rep 1 identically\n"); rm(chk)

# ---- one replicate ----
cert_labels <- function(n, regions) { out <- integer(n); for (i in seq_along(regions)) out[regions[[i]]$spot_indices] <- i; out }
n_dom <- function(lab) if (anyNA(lab)) NA_integer_ else length(unique(lab[lab != 0L]))
ari_or_na <- function(truth, lab) if (anyNA(lab) || length(unique(truth)) < 2L) NA_real_ else adjusted_rand_index(truth, lab)
load1 <- function() as.numeric(strsplit(readLines("/proc/loadavg"), " ")[[1]][1])
gtag <- sprintf("L1b_g%03d", as.integer(round(100 * GAMMA)))
DATA_DIR <- file.path(ROOT, "data", gtag); RUN_DIR <- file.path(ROOT, "runs", gtag)
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE); dir.create(RUN_DIR, recursive = TRUE, showWarnings = FALSE)
write_row <- function(row, f) { utils::write.csv(row, paste0(f, ".tmp"), row.names = FALSE); invisible(file.rename(paste0(f, ".tmp"), f)) }
cat(sprintf("[OVSemiSyn layer 1b, %s] %s (gamma %.2f), reps %d-%d, K0 %d\n", MODE, gtag, GAMMA, FIRST, LAST, K0_OV))

for (rep_id in FIRST:LAST) {
  out_csv <- file.path(RUN_DIR, sprintf("rep_%03d.csv", rep_id))
  seed_design <- seed_of(rep_id)
  seed_method <- seed_design + 2L
  data_rds <- file.path(DATA_DIR, sprintf("unit_%03d.rds", rep_id))
  if (MODE == "gen" && file.exists(data_rds)) { cat(sprintf("rep %d: dataset exists, skipped\n", rep_id)); next }
  if (MODE == "log" && file.exists(out_csv)) { cat(sprintf("rep %d: done, skipped\n", rep_id)); next }
  if (file.exists(data_rds)) {
    u <- readRDS(data_rds)
    stopifnot(identical(as.integer(u$seed), as.integer(seed_design)), identical(u$diag, gtag))
    sim <- list(C = u$C, X = lognorm_cpm(u$C), lib_size = u$lib_size, true_domain = as.integer(region))
  } else {
    g <- gen_depth(seed_design, GAMMA)
    sim <- list(C = g$C, X = lognorm_cpm(g$C), lib_size = g$lib_size, true_domain = as.integer(region))
    tmp <- paste0(data_rds, ".tmp")
    saveRDS(list(C = sim$C, lib_size = sim$lib_size, seed = seed_design, gamma = GAMMA, diag = gtag, set = gtag,
                 blas_threads = Sys.getenv("OPENBLAS_NUM_THREADS"), created_at = format(Sys.time())), tmp)
    invisible(file.rename(tmp, data_rds))
    cat(sprintf("rep %d: generated %s (median UMI per spot %.0f, zero fraction %.3f)\n", rep_id, data_rds,
                median(rowSums(sim$C)), mean(sim$C == 0)))
  }
  if (MODE == "gen") next
  sim$coords <- st$coords; sim$C_raw <- sim$C
  truth <- if (GAMMA == 0) rep(1L, n) else sim$true_domain                # the null has one true domain
  n_true <- length(unique(truth))

  l0 <- load1(); t0 <- proc.time()
  hssc <- tryCatch(
    spa_sigtest_multicluster(
      X = sim$X, coords = sim$coords, K0 = K0_OV, B_min = B_MIN, B_max = B_MAX, alpha = ALPHA,
      k_nn = KNN_GRAPH, n_comp_min = N_COMP_MIN, ci_pca_dims = TREE_PCA_DIMS,
      min_node_size = MIN_NODE_SIZE, min_child_size = MIN_CHILD_SIZE,
      seed = seed_method, cluster_method = CLUSTER_METHOD, pvalue_method = PVALUE_METHOD,
      normal_n_initial = NORMAL_N_INITIAL, normal_n_refine = NORMAL_N_REFINE,
      bayesspace_args = list(),
      null_args = list(kernel = KERNEL, r_cap = 30L, strict = FALSE, allow_fallback = TRUE),
      verbose = FALSE, script_dir = "."),
    error = function(e) e)
  t1 <- proc.time()
  row <- data.frame(diag = gtag, gamma = GAMMA, rep = rep_id, seed_design = seed_design, seed_method = seed_method, K0 = K0_OV,
                    n_spots = n, n_true = n_true, sigdots_ok = !inherits(hssc, "error"),
                    sigdots_error = if (inherits(hssc, "error")) conditionMessage(hssc) else NA_character_,
                    sigdots_s = round((t1 - t0)[["elapsed"]], 1), load1_before = l0, stringsAsFactors = FALSE)
  if (inherits(hssc, "error")) { write_row(row, out_csv); next }

  nt <- hssc$node_table
  root_p <- nt$raw_p[nt$node_id == hssc$observed_tree$root_id]; root_p <- if (length(root_p) == 1L) root_p else NA_real_
  raw <- as.integer(factor(hssc$observed_tree$bayesspace$labels))
  cert <- cert_labels(n, hssc$certified_regions)
  draws <- if ("b_valid" %in% names(nt)) sum(nt$b_valid[nt$tested %in% TRUE], na.rm = TRUE) else NA_integer_

  t2 <- proc.time()
  wald <- tryCatch(run_wald_on_tree(sim$X, hssc$observed_tree, alpha = ALPHA, d_pca = WALD_PCA_DIMS, n_total = n),
                   error = function(e) e)
  t3 <- proc.time()
  sc <- tryCatch(run_scshc_on_counts(sim$C_raw, as.character(hssc$observed_tree$bayesspace$labels),
                                     alpha = ALPHA, num_pcs = TREE_PCA_DIMS), error = function(e) e)
  t4 <- proc.time()
  wald_cert <- if (inherits(wald, "error")) rep(NA_integer_, n) else wald$certified
  sc_cert <- if (inherits(sc, "error") || anyNA(sc$certified)) rep(NA_integer_, n) else as.integer(factor(sc$certified))
  wald_root_p <- if (inherits(wald, "error")) NA_real_ else {
    v <- wald$node_table$wald_p[wald$node_table$node_id == hssc$observed_tree$root_id]; if (length(v) == 1L) v else NA_real_ }

  row <- cbind(row,
    root_p = root_p, root_reject = as.integer(is.finite(root_p) && root_p <= ALPHA),
    n_tested = sum(nt$tested, na.rm = TRUE), n_significant = sum(nt$significant, na.rm = TRUE), null_draws = draws,
    K_candidate = length(unique(raw)), ari_candidate = ari_or_na(truth, raw),
    K_sigdots = n_dom(cert), ari_sigdots = ari_or_na(truth, cert),
    K_wald = n_dom(wald_cert), ari_wald = ari_or_na(truth, wald_cert), wald_root_p = wald_root_p,
    wald_error = if (inherits(wald, "error")) conditionMessage(wald) else NA_character_,
    K_scshc = n_dom(sc_cert), ari_scshc = ari_or_na(truth, sc_cert),
    scshc_root_p = if (inherits(sc, "error")) NA_real_ else sc$root_p,
    scshc_error = if (inherits(sc, "error")) conditionMessage(sc) else NA_character_,
    wald_s = round((t3 - t2)[["elapsed"]], 1), scshc_s = round((t4 - t3)[["elapsed"]], 1),
    host = Sys.info()[["nodename"]])
  row$match_true_k_sigdots <- as.integer(row$K_sigdots == n_true)
  row$match_true_k_wald <- as.integer(row$K_wald == n_true)
  row$match_true_k_scshc <- as.integer(row$K_scshc == n_true)
  saveRDS(list(candidate = raw, sigdots = cert, wald = wald_cert, scshc = sc_cert, node_table = nt),
          file.path(RUN_DIR, sprintf("rep_%03d_labels.rds", rep_id)))
  write_row(row, out_csv)
  cat(sprintf("rep %d: root p %.3f | K SigDoTS %s, Wald %s, scSHC %s | %.0f s + %.0f s + %.0f s\n", rep_id, root_p,
              row$K_sigdots, row$K_wald, row$K_scshc, row$sigdots_s, row$wald_s, row$scshc_s))
}
cat("done\n")
