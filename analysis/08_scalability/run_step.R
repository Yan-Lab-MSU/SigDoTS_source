# Runs one stage for one dataset in its own process.
#   Rscript --vanilla run_step.R <index> <stage>      stage: generate | sigdots | hcwald | scshc
# Elapsed time covers the method call only. SigDoTS's time includes its k-means candidate clustering and tree
# building; HC-Wald and scSHC test SigDoTS's candidate tree and labels.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: Rscript --vanilla run_step.R <index> <stage>", call. = FALSE)
index <- as.integer(args[1])
stage <- args[2]

source("config.R")
source("common.R")
if (!(stage %in% STAGES)) stop("unknown stage: ", stage, call. = FALSE)
setup_r_env()
check_threads()
check_code()

row <- design_row(index)
ddir <- dataset_dir(row)
dir.create(ddir, recursive = TRUE, showWarnings = FALSE)
message(sprintf("[run_step] index %d stage %s: %s, %d x %d = %d units, rep %d, %d signal genes; host %s",
                index, stage, row$set, row$side, row$side, row$n, row$rep, row$q_signal,
                Sys.info()[["nodename"]]))

data_path <- file.path(ddir, "data.rds")
sigdots_path <- file.path(ddir, "sigdots.rds")

if (stage == "generate") {
  source(file.path(SIM_DIR, "simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R"))
  res <- timed_eval(quote(simulate_alt_data(
    nx = row$side, ny = row$side, p = P, q_signal = row$q_signal, delta = DELTA,
    kernel = KERNEL, seed_design = row$seed_design, seed_latent = row$seed_latent,
    seed_counts = row$seed_counts)))
  sim <- res$value
  ell0 <- sim$design$ell0
  spacing <- 1 / (row$side - 1L)
  data <- list(X = sim$X, C_raw = sim$C_raw, coords = sim$coords,
               true_domain = sim$true_domain, lib_size = sim$lib_size,
               G = sim$design$G, ell0 = ell0, row = row)
  stopifnot(nrow(data$X) == row$n, ncol(data$X) == P, length(data$G) == row$q_signal,
            identical(sort(unique(data$true_domain)), 1:3))
  rm(sim); invisible(gc())
  saveRDS(data, data_path)
  write_record(row, stage, list(
    status = "ok", elapsed_sec = res$elapsed, vmhwm_mib = vmhwm_mib(),
    n_genes = ncol(data$X), n_signal = length(data$G), ell0 = ell0,
    ell0_in_spacings = ell0 / spacing,
    domain_sizes = paste(as.integer(table(data$true_domain)), collapse = "/"),
    mean_library_size = mean(data$lib_size),
    data_md5 = unname(tools::md5sum(data_path))))
  quit(save = "no", status = 0L)
}

data <- readRDS(data_path)
n <- nrow(data$X)

if (stage == "sigdots") {
  source(file.path(CORE_DIR, "spaSigClust_core_v0.2.5.2HC_wrapper.R"))
  ensure_spasigclust_hc_dependencies(script_dir = CORE_DIR)
  source("methods_from_20260826.R")
  invisible(gc())
  res <- timed_eval(quote(spa_sigtest_multicluster(
    X = data$X, coords = data$coords, K0 = K0, B_min = B_MIN, B_max = B_MAX, alpha = ALPHA,
    k_nn = KNN_GRAPH, n_comp_min = N_COMP_MIN, ci_pca_dims = TREE_PCA_DIMS,
    min_node_size = MIN_NODE_SIZE, min_child_size = MIN_CHILD_SIZE,
    seed = row$seed_method, cluster_method = CLUSTER_METHOD,
    pvalue_method = PVALUE_METHOD,
    normal_n_initial = NORMAL_N_INITIAL, normal_n_refine = NORMAL_N_REFINE,
    bayesspace_args = list(), null_args = NULL_ARGS,
    verbose = TRUE, script_dir = CORE_DIR, n_cores = N_CORES)))
  hssc <- res$value
  hwm <- vmhwm_mib()
  nt <- hssc$node_table
  tested <- nt[nt$tested %in% TRUE, , drop = FALSE]
  cert <- build_certified_labels(n, hssc$certified_regions)
  cand <- as.integer(factor(as.character(hssc$observed_tree$bayesspace$labels)))
  backend_summary <- tryCatch(
    lapply(hssc$node_results, function(r) if (is.list(r)) r$diagnostics$spatial_backend else NULL),
    error = function(e) NULL)
  # node_results are reduced to their diagnostics, so no n x n matrix is saved.
  saveRDS(list(observed_tree = hssc$observed_tree, node_table = nt,
               certified_regions = hssc$certified_regions, settings = hssc$settings,
               diagnostics = hssc$diagnostics, backend_summary = backend_summary,
               certified_labels = cert),
          sigdots_path)
  write_record(row, stage, list(
    status = "ok", method = "SigDoTS", elapsed_sec = res$elapsed,
    wrapper_elapsed_sec = unname(hssc$diagnostics$elapsed_seconds), vmhwm_mib = hwm,
    K = length(unique(cert[cert != 0L])), ari = adjusted_rand_index(data$true_domain, cert),
    ari_candidates = adjusted_rand_index(data$true_domain, cand),
    candidate_method = hssc$diagnostics$bayesspace_method_observed,
    n_tested = nrow(tested), n_significant = sum(tested$significant),
    root_p = nt$raw_p[nt$node_id == hssc$observed_tree$root_id],
    b_valid_tested = paste(tested$b_valid, collapse = "/"),
    B_max_effective_tested = paste(tested$B_max_effective, collapse = "/"),
    early_stop_tested = paste(tested$early_stop_reason, collapse = "/"),
    n_failed_reps_total = sum(tested$n_failed_reps),
    backends_tested = paste(sort(unique(tested$spatial_backend)), collapse = "/"),
    backend_fallback = paste(unique(stats::na.omit(tested$spatial_backend_reason)), collapse = "/"),
    n_cores = hssc$settings$n_cores, pvalue_method = hssc$settings$pvalue_method,
    packages = paste(package_versions(c("igraph", "Matrix", "RANN", "irlba")), collapse = ";")))
  quit(save = "no", status = 0L)
}

sig <- readRDS(sigdots_path)
source("methods_from_20260826.R")

if (stage == "hcwald") {
  invisible(gc())
  res <- timed_eval(quote(run_wald_on_tree(
    data$X, sig$observed_tree, alpha = ALPHA, d_pca = WALD_PCA_DIMS, n_total = n)))
  wald <- res$value
  hwm <- vmhwm_mib()
  saveRDS(wald, file.path(ddir, "hcwald.rds"))
  write_record(row, stage, list(
    status = if (anyNA(wald$certified)) "na" else "ok", method = "HC-Wald",
    elapsed_sec = res$elapsed, vmhwm_mib = hwm,
    K = length(unique(wald$certified[wald$certified != 0L])),
    ari = adjusted_rand_index(data$true_domain, wald$certified),
    root_p = wald$root_p, n_tested = sum(wald$node_table$tested)))
  quit(save = "no", status = 0L)
}

if (stage == "scshc") {
  if (!have_scshc) stop("scSHC is not installed in this library path", call. = FALSE)
  labels_chr <- as.character(sig$observed_tree$bayesspace$labels)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(row$seed_scshc)
  invisible(gc())
  res <- timed_eval(quote(run_scshc_on_counts(
    data$C_raw, labels_chr, alpha = ALPHA, num_pcs = TREE_PCA_DIMS,
    parallel = TRUE, cores = N_CORES)))
  sc <- res$value
  hwm <- vmhwm_mib()
  saveRDS(list(certified = sc$certified, root_p = sc$root_p), file.path(ddir, "scshc.rds"))
  ok <- !anyNA(sc$certified)
  sc_int <- if (ok) as.integer(factor(sc$certified)) else rep(NA_integer_, n)
  write_record(row, stage, list(
    status = if (ok) "ok" else "error", method = "scSHC",
    elapsed_sec = res$elapsed, vmhwm_mib = hwm,
    K = if (ok) length(unique(sc_int)) else NA_integer_,
    ari = if (ok) adjusted_rand_index(data$true_domain, sc_int) else NA_real_,
    root_p = sc$root_p,
    packages = paste(package_versions(c("scSHC", "irlba", "Matrix")), collapse = ";")))
  if (!ok) quit(save = "no", status = 1L)
  quit(save = "no", status = 0L)
}
