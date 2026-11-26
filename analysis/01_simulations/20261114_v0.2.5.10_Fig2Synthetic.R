#!/usr/bin/env Rscript
# 20261114_v0.2.5.10_Fig2Synthetic.R
#
# The paper's Figure 2 a-i simulations (purely synthetic Poisson log-normal lattices), rerun with
# SigDoTS v0.2.5.10 and with the prototype null (fast). HC-Wald and scSHC are not rerun: they do
# not depend on the SigDoTS null, and the summary script takes them, and the paper's SigDoTS
# (v0.2.5.1), from the paper's per-run files, matched by (delta, rep).
#
# Data: identical to the paper's. The generator is the paper's simulator file, sourced unchanged
# (md5-checked), with the paper's seeds and settings, taken from the scripts behind Figure 2
# (results/20260821_*_v0.2.5.1, per hw_edit/job/1_replot/TASK_LOG.md):
#   null   Fig 2a,b  global null, 12 x 12 lattice, p 2,000, K0 5, 100 reps
#                    seed_design = 240406 + rep           (..._NULL_p2000_wBaselineandWald.R)
#   alt3   Fig 2c-f  three vertical domains, 12 x 12, 200 signal genes, delta 1.3, K0 5, 40 reps
#                    seed_design = 240406 + 10000 * round(100 * delta) + rep   (..._ALT_p2000_...R)
#   alt5   Fig 2g    five vertical domains, 20 x 20, delta 1.3, K0 8, 40 reps; the paper script's
#                    five-band overrides are copied below unchanged   (..._Kture=5.R)
#   delta  Fig 2h    as alt3 with delta in {0.9, 1.1, 1.3, 1.5, 1.7}, 10 reps each   (..._varyDelta.R)
#   size   Fig 2i    three domains on 20x20, 30x30, 40x40, 50x50, 71x71 and 100x100 lattices
#                    (400-10,000 units), 1,000 signal genes, delta 1.3, K0 5, 2 reps each. Its
#                    script is not on jsb1, so the settings follow main.tex Methods ("Fifth ...");
#                    the seeds are new: seed_design = 240406 + 10000 * 130 + 1000 * nx + rep.
#   Every dataset: seed_latent = seed_design + 1, seed_method (SigDoTS seed) = seed_design + 2,
#   seed_counts = seed_design + 3; Matern-3/2 with ell = median 5th-NN distance (eta = 1).
# Lattice (added 2026-11-14 at the user's request): null, alt3, alt5 and delta take any lattice as
# <scenario>:<nx>x<ny>, e.g. alt3:20x20. The default is the Figure 2 lattice (12x12; alt5 20x20).
# The paper's seeds do not depend on the lattice, and its supplementary n = 2,000 runs
# (results/20260826_*_n2000_*_v0.2.5.2, 50x40) use the same formula and settings, so 50x40 here is
# the same data as there. The paper has no 20x20 run of null, alt3 or delta and no 12x12 run of
# alt5; those lattices have no paper results to compare with.
#
# SigDoTS settings: the paper's (k-means on 15 PCs for the candidate domains and every null
# replicate, k_nn 6, n_comp_min 0.05, min_node_size 20, min_child_size 8, alpha 0.05), with
# v0.2.5.10's null estimated as in the real-data runs (task 15's null_args: within-leaf estimator,
# analytic centring, Vecchia with 60 neighbours). P-values: FIG2_PVALUE=bootstrap (default; B in
# [20, 120] with early stopping, as v0.2.5.10 runs the real data) or FIG2_PVALUE=normal_adaptive
# (the paper's Figure 2 setting: 10 initial / 50 refine replicates, B in [10, 50]).
# Nulls: v02510 and prototype (the fast centring expectation, bit-identical to the original);
# prototype_bc is also accepted.
#
# Usage (thread limits must be set before R starts; never use Rscript --vanilla):
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
#     Rscript 20261114_v0.2.5.10_Fig2Synthetic.R <null|alt3|alt5|delta>[:<nx>x<ny>]|size <first_unit> <last_unit> \
#       <n_cores> [nulls, comma-separated; default v02510,prototype] [tag]
# Units are numbered 1..N within a scenario (delta: delta-major, 10 reps per delta; size:
# lattice-major, 2 reps per lattice). Two steps (see the BLAS-thread note below):
#   data   nulls "none", run with OPENBLAS_NUM_THREADS / OMP_NUM_THREADS UNSET: simulates every
#          unit and saves it to <out>/data/unit_<u>.rds (skips units already saved);
#   tests  any other nulls, run with both set to 1: reads the saved data, never simulates. Writes
# results/20261114_v0.2.5.10_Fig2Synthetic/<scenario>_<nx>x<ny>[_<tag>]/ (size: size[_<tag>]/)
# unit_<u>_<null>.csv (an existing
# file is skipped, so a stopped worker restarts cleanly) and, for unit 1, unit_001_<null>_maps.rds
# (true, initial and retained labels and the tested tree, for panels a, c-e).

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 4:6)
SPEC <- strsplit(args[1], ":", fixed = TRUE)[[1]]
SCEN <- SPEC[1]; FIRST <- as.integer(args[2]); LAST <- as.integer(args[3]); CORES <- as.integer(args[4])
NULLS <- if (length(args) >= 5L && nzchar(args[5])) strsplit(args[5], ",", fixed = TRUE)[[1]] else c("v02510", "prototype")
TAG <- if (length(args) == 6L) args[6] else ""
PVALUE <- Sys.getenv("FIG2_PVALUE", "bootstrap")
stopifnot(SCEN %in% c("null", "alt3", "alt5", "delta", "size"), length(SPEC) <= 2L, !(SCEN == "size" && length(SPEC) == 2L),
          is.finite(FIRST), is.finite(LAST), FIRST >= 1L, LAST >= FIRST, is.finite(CORES), CORES >= 1L, CORES <= 48L,
          PVALUE %in% c("bootstrap", "normal_adaptive"))
LATTICE <- if (length(SPEC) == 2L) as.integer(strsplit(SPEC[2], "x", fixed = TRUE)[[1]]) else
  if (SCEN == "alt5") c(20L, 20L) else c(12L, 12L)                  # the Figure 2 lattices
stopifnot(length(LATTICE) == 2L, all(is.finite(LATTICE)), all(LATTICE >= 6L))
# Data and tests run as two separate steps with different BLAS thread settings (checked 2026-11-14):
# the generator draws the latent field through eigen() of the lattice kernel, whose eigenvalues
# repeat on a regular lattice, so the draw depends on OpenBLAS's thread count. With the default
# thread count (OPENBLAS_NUM_THREADS unset), alt3 12x12 reps 1-3 reproduce the paper's data (initial
# k-means domains identical); with 1, 4 or 16 threads they do not. SigDoTS itself must run with 1
# thread (forked workers). So: nulls "none" simulates and saves every dataset with the default
# threads; the test runs read the saved data and never simulate.
DATA_ONLY <- identical(NULLS, "none")
if (DATA_ONLY) {
  if (nzchar(Sys.getenv("OPENBLAS_NUM_THREADS")) || nzchar(Sys.getenv("OMP_NUM_THREADS")))
    stop("Simulate the data with OPENBLAS_NUM_THREADS and OMP_NUM_THREADS unset (the paper's setting).")
} else if (!identical(Sys.getenv("OMP_NUM_THREADS"), "1") || !identical(Sys.getenv("OPENBLAS_NUM_THREADS"), "1")) {
  stop("Export OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1 before starting R.")
}

LIB <- "/home/guanao/Projects/spaSigClust/scripts/20261114_v0.2.5.10_SpikeSpatialNull_Lib.R"
source(LIB)
stopifnot(all(NULLS %in% c(NULL_CHOICES, "none")))   # "none": simulate (and, for size, save) the data only

# ---- the paper's data generator, unchanged ------------------------------------------------------
SIM_FILE <- file.path(PROJECT, "scripts/simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R")
stopifnot(identical(unname(tools::md5sum(SIM_FILE)), "f937dc62d9f006b3d78129a7f218005d"))
source(SIM_FILE)   # defines generate_spatial_design(), simulate_null_data(), simulate_alt_data() here

if (SCEN == "alt5") {
  # copied unchanged from 20260821_spaSigClustHC_v0.2.5.1_SimulationPoisson_ALT_p2000_wBaselineandWald_Kture=5.R
  make_vertical_five_domain_labels <- function(coords) {
    x  <- coords[, 1]
    qs <- as.numeric(stats::quantile(x, probs = c(1, 2, 3, 4) / 5, type = 7))
    lab <- rep(5L, length(x))
    lab[x <= qs[4]] <- 4L
    lab[x <= qs[3]] <- 3L
    lab[x <= qs[2]] <- 2L
    lab[x <= qs[1]] <- 1L
    lab
  }
  apply_five_domain_mean_shift <- function(Z, domain_labels, G, delta) {
    Z2 <- Z
    for (k in 1:5) {
      shift <- (k - 3) * delta
      idx   <- domain_labels == k
      if (any(idx)) Z2[idx, G] <- Z2[idx, G] + shift
    }
    Z2
  }
  assign("make_vertical_three_domain_labels", make_vertical_five_domain_labels, envir = .GlobalEnv)
  assign("apply_three_domain_mean_shift", apply_five_domain_mean_shift, envir = .GlobalEnv)
}

# ---- scenario -> units ---------------------------------------------------------------------------
SEED_BASE <- 240406L
P <- 2000L
units <- switch(SCEN,
  null  = data.frame(delta = NA_real_, nx = LATTICE[1], ny = LATTICE[2], q = 200L, rep = 1:100, K0 = 5L),
  alt3  = data.frame(delta = 1.3, nx = LATTICE[1], ny = LATTICE[2], q = 200L, rep = 1:40, K0 = 5L),
  alt5  = data.frame(delta = 1.3, nx = LATTICE[1], ny = LATTICE[2], q = 200L, rep = 1:40, K0 = 8L),
  delta = data.frame(delta = rep(c(0.9, 1.1, 1.3, 1.5, 1.7), each = 10L), nx = LATTICE[1], ny = LATTICE[2],
                     q = 200L, rep = rep(1:10, 5L), K0 = 5L),
  size  = data.frame(delta = 1.3, nx = rep(c(20L, 30L, 40L, 50L, 71L, 100L), each = 2L), q = 1000L,
                     rep = rep(1:2, 6L), K0 = 5L))
if (SCEN == "size") units$ny <- units$nx
units$unit <- seq_len(nrow(units))
units$seed_design <- if (SCEN == "null") SEED_BASE + units$rep else
  if (SCEN == "size") SEED_BASE + 10000L * 130L + 1000L * units$nx + units$rep else
  SEED_BASE + 10000L * as.integer(round(units$delta * 100)) + units$rep
LAST <- min(LAST, nrow(units))
stopifnot(FIRST <= LAST)

OUT_NAME <- if (SCEN == "size") "size" else sprintf("%s_%dx%d", SCEN, LATTICE[1], LATTICE[2])
OUT <- file.path(PROJECT, "results/20261114_v0.2.5.10_Fig2Synthetic", if (nzchar(TAG)) paste0(OUT_NAME, "_", TAG) else OUT_NAME)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
cat(sprintf("scenario %s (%s), units %d-%d of %d, cores %d, nulls %s, p-values %s, centring %s\n", SCEN, OUT_NAME,
            FIRST, LAST, nrow(units), CORES, paste(NULLS, collapse = ","), PVALUE, if (FAST_CENTRING) "fast" else "original"))

adjusted_rand_index <- function(labels_true, labels_pred) {   # the paper scripts' ARI, unchanged
  labels_true <- as.integer(factor(labels_true))
  labels_pred <- as.integer(factor(labels_pred))
  tab <- table(labels_true, labels_pred)
  n   <- sum(tab)
  if (n <= 1) return(1)
  sc2 <- function(x) sum(x * (x - 1) / 2)
  nij <- sc2(as.vector(tab)); ai <- sc2(rowSums(tab)); bj <- sc2(colSums(tab))
  tp <- n * (n - 1) / 2; ex <- ai * bj / tp
  denom <- 0.5 * (ai + bj) - ex
  if (denom == 0) return(0)
  (nij - ex) / denom
}
certified_labels <- function(n, regions) {                     # as the paper scripts' build_certified_labels()
  out <- integer(n)
  for (i in seq_along(regions)) out[regions[[i]]$spot_indices] <- i
  out
}

run_one <- function(sim, u, nl) {
  set_null(nl)
  seed_method <- u$seed_design + 2L
  t1 <- proc.time()[["elapsed"]]
  fit <- tryCatch(m$spa_sigtest_multicluster(
    X = sim$X, coords = sim$coords, K0 = u$K0,
    B_min = if (PVALUE == "bootstrap") 20L else 10L, B_max = if (PVALUE == "bootstrap") 120L else 50L,
    alpha = 0.05, k_nn = 6L, n_comp_min = 0.05, ci_pca_dims = 15L, min_node_size = 20L, min_child_size = 8L,
    seed = seed_method, cluster_method = "kmeans", bayesspace_args = list(), null_args = NULL_ARGS,
    verbose = FALSE, n_cores = CORES, pvalue_method = PVALUE, normal_n_initial = 10L, normal_n_refine = 50L,
    observed_clustering = NULL, script_dir = V02510_DIR), error = function(e) e)
  el <- proc.time()[["elapsed"]] - t1
  n <- nrow(sim$X); n_true <- length(unique(sim$true_domain))
  base <- data.frame(scenario = SCEN, unit = u$unit, delta = u$delta, nx = u$nx, ny = u$ny, n = n, q = u$q, rep = u$rep,
                     K0 = u$K0, seed_design = u$seed_design, null = nl, pvalue_method = PVALUE,
                     ok = !inherits(fit, "error"), error = if (inherits(fit, "error")) conditionMessage(fit) else "",
                     seconds = round(el, 1), n_true = if (SCEN == "null") 1L else n_true)
  if (inherits(fit, "error"))
    return(list(row = cbind(base, domains = NA_integer_, domains_certified = NA_integer_, n_untested_regions = NA_integer_,
                            ari_observed = NA_real_, ari_certified = NA_real_,
                            match_true_k = NA, n_tests = NA_integer_, n_untested_fit_failed = NA_integer_,
                            root_tested = NA, root_skip_reason = "", root_p = NA_real_, root_B = NA_integer_,
                            t(null_root_params(NULL))), fit = NULL))
  nt <- fit$node_table; root <- nt$node_id[which.max(nt$n_v)]; k <- match(root, nt$node_id)
  rr <- fit$node_results[[as.character(root)]]
  obs <- as.integer(factor(fit$observed_tree$bayesspace$labels))
  # Retained domains = certified regions + untested regions (2026-11-15 fix). A node whose
  # spatial fit fails is left untested and nothing below it is tested, but it is still one
  # retained domain. The first version counted certified regions only; on 12x12 lattices, where
  # 48-unit nodes cannot be fitted, that undercounted v0.2.5.10's domains and lumped the
  # untested regions together in the ARI.
  regions <- c(fit$certified_regions, fit$untested_regions %||% list())
  cert <- certified_labels(n, regions)
  truth <- if (SCEN == "null") rep(1L, n) else sim$true_domain
  reasons <- as.character(nt$reason_skipped); reasons[is.na(reasons)] <- ""
  row <- cbind(base,
    domains = length(regions), domains_certified = length(fit$certified_regions),
    n_untested_regions = length(fit$untested_regions %||% list()),
    ari_observed = if (SCEN == "null") NA_real_ else adjusted_rand_index(truth, obs),
    ari_certified = if (SCEN == "null") NA_real_ else adjusted_rand_index(truth, cert),
    match_true_k = length(regions) == base$n_true,
    n_tests = sum(nt$tested), n_untested_fit_failed = sum(reasons == "spatial_fit_failed"),
    root_tested = nt$tested[k], root_skip_reason = reasons[k],
    root_p = nt$raw_p[k], root_B = nt$b_valid[k],
    t(null_root_params(rr$diagnostics$null_fit)))
  list(row = row, fit = fit, truth = truth, obs = obs, cert = cert)
}

t0 <- proc.time()[["elapsed"]]
for (i in FIRST:LAST) {
  u <- units[i, ]
  todo <- setdiff(NULLS, "none")
  todo <- todo[!file.exists(file.path(OUT, sprintf("unit_%03d_%s.csv", u$unit, todo)))]
  if (!length(todo) && !DATA_ONLY) { cat(sprintf("unit %d: done, skipped\n", u$unit)); next }
  # Every dataset is simulated once by the data step (see the thread note at the top) and read
  # back by the test runs; this also keeps panel i's timing and memory to SigDoTS alone.
  # Data live in the untagged folder, so a tagged rerun reads the same saved datasets.
  data_file <- file.path(dirname(OUT), OUT_NAME, "data", sprintf("unit_%03d.rds", u$unit))
  td <- proc.time()[["elapsed"]]
  if (DATA_ONLY) {
    if (file.exists(data_file)) { cat(sprintf("unit %d: data exist, skipped\n", u$unit)); next }
    sim <- if (SCEN == "null") {
      simulate_null_data(nx = u$nx, ny = u$ny, p = P, q_signal = u$q, kernel = "matern32",
                         seed_design = u$seed_design, seed_latent = u$seed_design + 1L, seed_counts = u$seed_design + 3L)
    } else {
      simulate_alt_data(nx = u$nx, ny = u$ny, p = P, q_signal = u$q, delta = u$delta, kernel = "matern32",
                        seed_design = u$seed_design, seed_latent = u$seed_design + 1L, seed_counts = u$seed_design + 3L)
    }
    sim <- c(sim[c("X", "coords", "true_domain")],
             list(seed_design = u$seed_design, blas = sessionInfo()$BLAS, blas_threads = "default (unset)"))
    dir.create(dirname(data_file), showWarnings = FALSE)
    saveRDS(sim, paste0(data_file, ".tmp")); invisible(file.rename(paste0(data_file, ".tmp"), data_file))
    cat(sprintf("unit %d: data simulated and saved (%.0f s)\n", u$unit, proc.time()[["elapsed"]] - td))
    rm(sim); next
  }
  if (!file.exists(data_file))
    stop(sprintf("no data for unit %d: run the data step first (nulls none, BLAS threads unset): %s", u$unit, data_file))
  sim <- readRDS(data_file)
  stopifnot(identical(sim$seed_design, u$seed_design))
  data_seconds <- proc.time()[["elapsed"]] - td
  for (nl in todo) {
    res <- run_one(sim, u, nl)
    row <- cbind(res$row, data_seconds = round(data_seconds, 1))
    f <- file.path(OUT, sprintf("unit_%03d_%s.csv", u$unit, nl))
    utils::write.csv(row, paste0(f, ".tmp"), row.names = FALSE)
    invisible(file.rename(paste0(f, ".tmp"), f))
    if (u$unit == 1L && !is.null(res$fit))
      saveRDS(list(coords = sim$coords, true_domain = res$truth, initial = res$obs, retained = res$cert,
                   node_table = res$fit$node_table, observed_tree = res$fit$observed_tree, row = row),
              file.path(OUT, sprintf("unit_001_%s_maps.rds", nl)))
    cat(sprintf("unit %d (delta %s, %dx%d, rep %d) %-12s domains %s, ARI %.3f (initial %.3f), root p %.4f%s, %.0f s %s\n",
                u$unit, format(u$delta), u$nx, u$ny, u$rep, nl, row$domains, row$ari_certified, row$ari_observed,
                row$root_p, if (nzchar(row$root_skip_reason)) paste0(" [", row$root_skip_reason, "]") else "",
                row$seconds, row$error))
    rm(res); invisible(gc(verbose = FALSE))
  }
}
cat(sprintf("worker done: %s units %d-%d, %.0f s\n", SCEN, FIRST, LAST, proc.time()[["elapsed"]] - t0))
