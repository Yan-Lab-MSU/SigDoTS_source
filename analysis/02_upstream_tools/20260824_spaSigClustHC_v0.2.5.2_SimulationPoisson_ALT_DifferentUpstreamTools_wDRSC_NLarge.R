# 20260824_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_DifferentUpstreamTools_wDRSC_NLarge.R
# Poisson ALT at n=2000 (50x40) across BANKSY, DR-SC, and k-means at fixed
# K_init=10, with strict method dispatch and no clustering fallback.

suppressPackageStartupMessages({
  library(ggplot2)
  library(igraph)
  library(Matrix)
  library(RANN)
  library(scattermore)
  library(wesanderson)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

env_csv <- function(name, default) {
  val <- Sys.getenv(name, unset = NA_character_)
  if (is.na(val) || !nzchar(val)) return(default)
  out <- trimws(strsplit(val, ",", fixed = TRUE)[[1]])
  out[nzchar(out)]
}

# ---- User-configurable ----
today       <- Sys.getenv("SPASIGCLUST_RUN_DATE", unset = "20260824")
EXPERIMENT_VERSION <- "v0.2.5.2"
CHECKPOINT_SCHEMA <- 3L
WRAPPER_SCRIPT <- "spaSigClust_core_v0.2.5.2HC_wrapper.R"
CORE_SCRIPT <- "spaSigClust_core_v0.2.5.2.R"
SIMULATOR_SCRIPT <- "simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R"
SEED_GLOBAL <- 1L
SEED_BASE   <- 240406L

NX       <- 50L
NY       <- 40L
N_SPOTS  <- NX * NY  # 2000
P        <- 2000L
Q_SIGNAL <- 300L
KERNEL   <- "matern32"

DELTA_GRID  <- c(1.3)
N_DATA_ALT  <- 10L

K_INPUT        <- 10L
UPSTREAM_METHODS <- c("banksy", "drsc", "kmeans")
ALPHA          <- 0.05
B_MIN          <- 10L
B_MAX          <- 50L
PVALUE_METHOD  <- "bootstrap"
NORMAL_N_INITIAL <- 10L
NORMAL_N_REFINE  <- 50L
KNN_GRAPH      <- 6L
N_COMP_MIN     <- 0.05
TREE_PCA_DIMS    <- 15L
MIN_NODE_SIZE  <- 20L
MIN_CHILD_SIZE <- 8L
RESUME          <- tolower(Sys.getenv("RESUME", "true")) %in% c("1", "true", "yes", "y")
FORCE_RERUN     <- tolower(Sys.getenv("FORCE_RERUN", "false")) %in% c("1", "true", "yes", "y")
SMOKE_TEST      <- tolower(Sys.getenv("SPASIGCLUST_SMOKE", "false")) %in%
  c("1", "true", "yes", "y")

if (SMOKE_TEST) {
  NX <- 12L
  NY <- 12L
  N_SPOTS <- NX * NY
  P <- 100L
  Q_SIGNAL <- 30L
  N_DATA_ALT <- 1L
  B_MIN <- 2L
  B_MAX <- 3L
  NORMAL_N_INITIAL <- 2L
  NORMAL_N_REFINE <- 3L
}
output_date <- if (SMOKE_TEST) paste0(today, "_smoke") else today

output_dir <- file.path(
  "../results",
  sprintf(
    "%s_spaSigClustHC_PoissonALT_n2000_p2000q300_DifferentUpstreamTools_%s",
    output_date,
    EXPERIMENT_VERSION
  )
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

source(SIMULATOR_SCRIPT)
source(WRAPPER_SCRIPT)
ensure_spasigclust_hc_dependencies(script_dir = ".")

build_knn_graph <- get("build_knn_graph", mode = "function")

assert_knn_graph_alignment <- function() {
  probe_coords <- matrix(
    c(
      0, 0,
      1, 0,
      4, 0,
      0, 3,
      5, 4
    ),
    ncol = 2L,
    byrow = TRUE
  )
  probe_k <- 2L
  nearest <- RANN::nn2(
    probe_coords,
    k = probe_k + 1L
  )$nn.idx[, -1L, drop = FALSE]
  expected <- matrix(FALSE, nrow(probe_coords), nrow(probe_coords))
  for (spot_i in seq_len(nrow(probe_coords))) {
    expected[spot_i, nearest[spot_i, ]] <- TRUE
  }
  expected <- expected | t(expected)
  diag(expected) <- FALSE
  observed <- as.matrix(build_knn_graph(probe_coords, k_nn = probe_k)$adj)
  if (!identical(unname(observed), unname(expected))) {
    stop(
      paste0(
        "Incorrect build_knn_graph implementation is loaded: spot-to-neighbor ",
        "indices are misaligned. Refusing to run the benchmark."
      )
    )
  }
  invisible(TRUE)
}
assert_knn_graph_alignment()
utils::globalVariables(".data")

method_label <- function(method) {
  labels <- c(
    banksy = "BANKSY",
    drsc = "DR-SC",
    kmeans = "k-means"
  )
  labels[[method]] %||% method
}

method_args_for <- function(method) {
  switch(
    method,
    banksy = list(lambda = 0.2, k_geom = 15L, npcs = 20L),
    list()
  )
}

required_upstream_packages <- c("DR.SC", "Banksy", "SingleCellExperiment")
missing_upstream_packages <- required_upstream_packages[
  !vapply(required_upstream_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_upstream_packages)) {
  stop(
    "Missing required upstream package(s): ",
    paste(missing_upstream_packages, collapse = ", "),
    ". All three requested methods must be available; no fallback is allowed."
  )
}

# Add DR-SC to the clustering dispatcher only for this entry-point script.
# DR.SC_fit accepts the already log-normalized n-by-p matrix used throughout
# spaSigClust, so the same adapter can be used for observed and null data.
.run_clustering_without_drsc <- get("run_clustering", mode = "function")

run_drsc_labels <- function(X, coords, q, seed = 1L, pca_dims = 15L,
                            drsc_args = list()) {
  X <- as.matrix(X)
  coords <- as.matrix(coords)
  if (nrow(X) != nrow(coords)) {
    stop("DR-SC requires X and coords to have the same number of rows.")
  }
  if (any(!is.finite(X)) || any(!is.finite(coords))) {
    stop("DR-SC received non-finite values in X or coords.")
  }

  latent_dims <- min(
    as.integer(drsc_args$latent_dims %||% pca_dims),
    ncol(X) - 1L,
    nrow(X) - 1L
  )
  if (latent_dims < 1L) stop("DR-SC requires at least two spots and features.")

  adjacency_args <- drsc_args$adjacency_args %||% list()
  if (is.null(adjacency_args$radius.upper)) {
    adjacency_args$radius.upper <- max(stats::dist(coords))
  }
  adj <- do.call(
    DR.SC::getAdj_auto,
    c(list(pos = coords), adjacency_args)
  )

  set.seed(as.integer(seed))
  fit_t0 <- proc.time()[3]
  fit <- suppressMessages(
    DR.SC::DR.SC_fit(
      X = X,
      K = as.integer(q),
      Adj_sp = adj,
      q = latent_dims,
      error.heter = drsc_args$error_heter %||% TRUE,
      beta_grid = drsc_args$beta_grid %||% seq(0.5, 5, by = 0.5),
      maxIter = as.integer(drsc_args$max_iter %||% 25L),
      epsLogLik = drsc_args$eps_loglik %||% 1e-5,
      verbose = isTRUE(drsc_args$verbose),
      maxIter_ICM = as.integer(drsc_args$max_iter_icm %||% 6L),
      approxPCA = drsc_args$approx_pca %||% TRUE,
      coreNum = 1L
    )
  )

  if (length(fit$Objdrsc) != 1L || is.null(fit$Objdrsc[[1L]]$cluster)) {
    stop("DR-SC did not return one clustering for the requested K.")
  }
  labels <- as.integer(factor(fit$Objdrsc[[1L]]$cluster))
  if (length(labels) != nrow(X) || anyNA(labels)) {
    stop("DR-SC returned invalid cluster labels.")
  }

  list(
    labels = labels,
    method = "drsc",
    diagnostics = list(
      K_requested = as.integer(q),
      K_observed = length(unique(labels)),
      latent_dims = latent_dims,
      adjacency_nnz = Matrix::nnzero(adj),
      elapsed_seconds = proc.time()[3] - fit_t0
    )
  )
}

.upstream_dispatch_audit <- new.env(parent = emptyenv())

run_clustering <- function(X, coords, q, cluster_method = "bayesspace",
                           seed = 1L, pca_dims = 15L,
                           bayesspace_args = list(),
                           allow_fallback = FALSE) {
  if (!cluster_method %in% UPSTREAM_METHODS) {
    stop("Unexpected upstream method requested: ", cluster_method)
  }
  result <- if (identical(cluster_method, "drsc")) {
    run_drsc_labels(
      X = X, coords = coords, q = q, seed = seed, pca_dims = pca_dims,
      drsc_args = bayesspace_args
    )
  } else {
    .run_clustering_without_drsc(
      X = X, coords = coords, q = q, cluster_method = cluster_method,
      seed = seed, pca_dims = pca_dims, bayesspace_args = bayesspace_args,
      allow_fallback = allow_fallback
    )
  }
  actual_method <- as.character(result$method %||% NA_character_)[1L]
  if (!identical(actual_method, cluster_method)) {
    stop(
      "Requested upstream method '", cluster_method,
      "' but dispatcher returned '", actual_method, "'."
    )
  }
  previous_calls <- .upstream_dispatch_audit[[cluster_method]] %||% 0L
  .upstream_dispatch_audit[[cluster_method]] <- previous_calls + 1L
  result
}

# The v0.2.5.2 wrapper validates a closed set of legacy method names before
# calling the global dispatcher. Give this script an isolated copy whose
# method validation also accepts DR-SC; all other match.arg calls are unchanged.
spa_sigtest_multicluster_drsc <- spa_sigtest_multicluster
.drsc_wrapper_env <- new.env(parent = environment(spa_sigtest_multicluster_drsc))
.drsc_wrapper_env$ensure_spasigclust_hc_dependencies <- function(...) {
  invisible(TRUE)
}
.drsc_wrapper_env$match.arg <- function(arg, choices, several.ok = FALSE) {
  if (missing(choices)) {
    return(base::match.arg(
      arg, choices = c("bootstrap", "normal_adaptive"),
      several.ok = several.ok
    ))
  }
  if (length(arg) == 1L && identical(arg, "drsc") &&
      setequal(choices, c("bayesspace", "kmeans", "banksy"))) {
    return("drsc")
  }
  base::match.arg(arg, choices = choices, several.ok = several.ok)
}
environment(spa_sigtest_multicluster_drsc) <- .drsc_wrapper_env

# Baseline methods (HC-Wald and scSHC) are intentionally disabled for this run.

set.seed(SEED_GLOBAL)

# ============================================================
# Helper functions
# ============================================================

adjusted_rand_index <- function(labels_true, labels_pred) {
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

prepare_scshc_counts <- function(C_raw) {
  mat <- t(C_raw)
  rownames(mat) <- paste0("Gene", seq_len(nrow(mat)))
  colnames(mat) <- paste0("Spot", seq_len(ncol(mat)))
  mat
}

parse_scshc_node_pval <- function(node) {
  if (is.null(node)) return(NA_real_)
  m <- regmatches(node$name, regexpr("[0-9]+\\.?[0-9]*$", node$name))
  if (length(m) == 0L) return(NA_real_)
  val <- suppressWarnings(as.numeric(m))
  if (is.na(val)) NA_real_ else val
}

run_scshc_on_counts <- function(C_raw, bs_labels_char, alpha, num_pcs) {
  n <- length(bs_labels_char)
  list(certified = rep(NA_character_, n), root_p = NA_real_, tree = NULL)
}

build_certified_labels <- function(n, certified_regions) {
  out <- integer(n)
  for (i in seq_along(certified_regions))
    out[certified_regions[[i]]$spot_indices] <- i
  out
}

extract_raw_labels <- function(hssc) {
  as.integer(factor(hssc$observed_tree$bayesspace$labels))
}

extract_certified_labels <- function(hssc, n) {
  build_certified_labels(n, hssc$certified_regions)
}

safe_unique_n <- function(x) length(unique(x[!is.na(x)]))

safe_id <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", as.character(x))
  gsub("(^_+|_+$)", "", x)
}

boundary_metrics <- function(labels_true, labels_pred, coords, k_nn = 6L) {
  ok <- !is.na(labels_true) & !is.na(labels_pred)
  labels_true <- labels_true[ok]
  labels_pred <- labels_pred[ok]
  coords <- coords[ok, , drop = FALSE]
  if (length(labels_true) < 3L) {
    return(c(boundary_precision = NA_real_, boundary_recall = NA_real_,
             boundary_f1 = NA_real_))
  }
  g <- build_knn_graph(coords, k_nn = k_nn)$adj
  edge_df <- Matrix::summary(Matrix::triu(g, k = 1))
  if (nrow(edge_df) == 0L) {
    return(c(boundary_precision = NA_real_, boundary_recall = NA_real_,
             boundary_f1 = NA_real_))
  }
  truth_boundary <- labels_true[edge_df$i] != labels_true[edge_df$j]
  pred_boundary <- labels_pred[edge_df$i] != labels_pred[edge_df$j]
  tp <- sum(truth_boundary & pred_boundary)
  precision <- if (sum(pred_boundary) > 0L) tp / sum(pred_boundary) else NA_real_
  recall <- if (sum(truth_boundary) > 0L) tp / sum(truth_boundary) else NA_real_
  f1 <- if (is.finite(precision) && is.finite(recall) && precision + recall > 0) {
    2 * precision * recall / (precision + recall)
  } else {
    NA_real_
  }
  c(boundary_precision = precision, boundary_recall = recall, boundary_f1 = f1)
}

checkpoint_dirs <- function(output_dir) {
  root <- file.path(output_dir, "checkpoint")
  dirs <- list(
    root = root,
    method_metrics = file.path(root, "method_metrics"),
    method_details = file.path(root, "method_details"),
    rep_metrics = file.path(root, "rep_metrics"),
    rep_details = file.path(root, "rep_details"),
    rep_sim = file.path(root, "rep_sim")
  )
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
  dirs
}

method_checkpoint_paths <- function(dirs, delta, rep_id, method) {
  stem <- sprintf("delta_%s_rep_%03d_%s", safe_id(delta), as.integer(rep_id),
                  safe_id(method))
  list(
    metrics = file.path(dirs$method_metrics, paste0(stem, "_metrics.csv")),
    details = file.path(dirs$method_details, paste0(stem, "_details.rds"))
  )
}

rep_checkpoint_paths <- function(dirs, delta, rep_id) {
  stem <- sprintf("delta_%s_rep_%03d", safe_id(delta), as.integer(rep_id))
  list(
    metrics = file.path(dirs$rep_metrics, paste0(stem, "_metrics.csv")),
    details = file.path(dirs$rep_details, paste0(stem, "_details.rds")),
    sim = file.path(dirs$rep_sim, paste0(stem, "_sim.rds"))
  )
}

read_metric_files <- function(metric_dir) {
  files <- list.files(metric_dir, pattern = "_metrics[.]csv$", full.names = TRUE)
  if (length(files) == 0L) return(NULL)
  out <- do.call(rbind, lapply(sort(files), read.csv, stringsAsFactors = FALSE))
  rownames(out) <- NULL
  out
}

write_progress <- function(output_dir, dirs) {
  metrics <- read_metric_files(dirs$method_metrics)
  if (is.null(metrics) || nrow(metrics) == 0L) return(invisible(NULL))
  metrics <- metrics[order(metrics$delta, metrics$rep, metrics$method), , drop = FALSE]
  write.csv(metrics, file.path(output_dir, "per_run_metrics_partial.csv"), row.names = FALSE)
  keep <- intersect(
    c("task", "scenario", "delta", "rep", "method", "method_label", "K_input",
      "seed_method", "elapsed_seconds", "failed", "failure_message",
      "checkpoint_time"),
    colnames(metrics)
  )
  write.csv(metrics[, keep, drop = FALSE],
            file.path(dirs$root, "method_progress.csv"), row.names = FALSE)
  invisible(metrics)
}

make_failure_row <- function(delta, rep_id, method, label, K_input, K_true,
                             seed_design, seed_latent, seed_counts, seed_method,
                             elapsed_seconds, failure_message) {
  data.frame(
    task = "PoissonALT_DifferentUpstreamTools",
    scenario = "alt",
    experiment_version = EXPERIMENT_VERSION,
    checkpoint_schema = CHECKPOINT_SCHEMA,
    wrapper_script = WRAPPER_SCRIPT,
    core_script = CORE_SCRIPT,
    simulator_script = SIMULATOR_SCRIPT,
    pvalue_method = PVALUE_METHOD,
    normal_n_initial = NORMAL_N_INITIAL,
    normal_n_refine = NORMAL_N_REFINE,
    delta = delta,
    rep = rep_id,
    method = method,
    observed_method = NA_character_,
    method_label = label,
    K_input = K_input,
    K_raw = NA_integer_,
    K_certified = NA_integer_,
    K_true = K_true,
    alpha = ALPHA,
    root_p = NA_real_,
    n_tested_splits = NA_integer_,
    n_certified_splits = NA_integer_,
    ari_raw = NA_real_,
    ari_certified = NA_real_,
    boundary_precision_raw = NA_real_,
    boundary_recall_raw = NA_real_,
    boundary_f1_raw = NA_real_,
    boundary_precision_certified = NA_real_,
    boundary_recall_certified = NA_real_,
    boundary_f1_certified = NA_real_,
    seed_design = seed_design,
    seed_latent = seed_latent,
    seed_counts = seed_counts,
    seed_method = seed_method,
    elapsed_seconds = elapsed_seconds,
    failed = TRUE,
    failure_message = failure_message,
    checkpoint_time = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
}

make_success_row <- function(delta, rep_id, method, label, K_input, seed_design,
                             seed_latent, seed_counts, seed_method, sim, hssc) {
  nt <- hssc$node_table
  root_row <- nt[nt$node_id == hssc$observed_tree$root_id, , drop = FALSE]
  root_p <- if (nrow(root_row) == 1L) root_row$raw_p else NA_real_
  raw <- extract_raw_labels(hssc)
  cert <- extract_certified_labels(hssc, nrow(sim$coords))
  braw <- boundary_metrics(sim$true_domain, raw, sim$coords, k_nn = KNN_GRAPH)
  bcert <- boundary_metrics(sim$true_domain, cert, sim$coords, k_nn = KNN_GRAPH)
  data.frame(
    task = "PoissonALT_DifferentUpstreamTools",
    scenario = "alt",
    experiment_version = EXPERIMENT_VERSION,
    checkpoint_schema = CHECKPOINT_SCHEMA,
    wrapper_script = WRAPPER_SCRIPT,
    core_script = CORE_SCRIPT,
    simulator_script = SIMULATOR_SCRIPT,
    pvalue_method = PVALUE_METHOD,
    normal_n_initial = NORMAL_N_INITIAL,
    normal_n_refine = NORMAL_N_REFINE,
    delta = delta,
    rep = rep_id,
    method = method,
    observed_method = as.character(
      hssc$observed_tree$bayesspace$method %||% NA_character_
    )[1L],
    method_label = label,
    K_input = K_input,
    K_raw = safe_unique_n(raw),
    K_certified = safe_unique_n(cert[cert != 0L]),
    K_true = safe_unique_n(sim$true_domain),
    alpha = ALPHA,
    root_p = root_p,
    n_tested_splits = sum(nt$tested, na.rm = TRUE),
    n_certified_splits = sum(nt$significant, na.rm = TRUE),
    ari_raw = adjusted_rand_index(sim$true_domain, raw),
    ari_certified = adjusted_rand_index(sim$true_domain, cert),
    boundary_precision_raw = unname(braw["boundary_precision"]),
    boundary_recall_raw = unname(braw["boundary_recall"]),
    boundary_f1_raw = unname(braw["boundary_f1"]),
    boundary_precision_certified = unname(bcert["boundary_precision"]),
    boundary_recall_certified = unname(bcert["boundary_recall"]),
    boundary_f1_certified = unname(bcert["boundary_f1"]),
    seed_design = seed_design,
    seed_latent = seed_latent,
    seed_counts = seed_counts,
    seed_method = seed_method,
    elapsed_seconds = hssc$diagnostics$elapsed_seconds,
    failed = FALSE,
    failure_message = NA_character_,
    checkpoint_time = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
}

method_detail <- function(row, sim, hssc = NULL, error = NULL, method_args = list()) {
  raw <- if (!is.null(hssc)) extract_raw_labels(hssc) else NULL
  cert <- if (!is.null(hssc)) extract_certified_labels(hssc, nrow(sim$coords)) else NULL
  list(
    row = row,
    provenance = list(
      experiment_version = EXPERIMENT_VERSION,
      checkpoint_schema = CHECKPOINT_SCHEMA,
      wrapper_script = WRAPPER_SCRIPT,
      core_script = CORE_SCRIPT,
      simulator_script = SIMULATOR_SCRIPT,
      pvalue_method = PVALUE_METHOD,
      normal_n_initial = NORMAL_N_INITIAL,
      normal_n_refine = NORMAL_N_REFINE
    ),
    raw_labels = raw,
    certified_labels = cert,
    node_table = if (!is.null(hssc)) hssc$node_table else NULL,
    observed_tree = if (!is.null(hssc)) hssc$observed_tree else NULL,
    certified_regions = if (!is.null(hssc)) hssc$certified_regions else NULL,
    settings = if (!is.null(hssc)) hssc$settings else NULL,
    diagnostics = if (!is.null(hssc)) hssc$diagnostics else NULL,
    method_args = method_args,
    truth = list(
      true_domain = sim$true_domain,
      coords = sim$coords,
      scenario = sim$scenario,
      delta = sim$delta,
      K_true = safe_unique_n(sim$true_domain)
    ),
    error = if (!is.null(error)) conditionMessage(error) else NULL,
    checkpoint_time = row$checkpoint_time[1]
  )
}

# ============================================================
# HC-Wald: multivariate Wald test in PCA space on the HSSC tree
# ============================================================

wald_node_pvalue <- function(Z_left, Z_right) {
  n_L <- nrow(Z_left);  n_R <- nrow(Z_right)
  d   <- ncol(Z_left)
  if (n_L < 2L || n_R < 2L || (n_L + n_R) <= d + 1L) return(NA_real_)
  bar_L <- colMeans(Z_left);  bar_R <- colMeans(Z_right)
  delta_hat <- bar_L - bar_R
  res_L <- sweep(Z_left,  2, bar_L)
  res_R <- sweep(Z_right, 2, bar_R)
  S_p <- (crossprod(res_L) + crossprod(res_R)) / (n_L + n_R - 2)
  V <- (1 / n_L + 1 / n_R) * S_p
  V_inv <- tryCatch(solve(V), error = function(e) NULL)
  if (is.null(V_inv)) return(NA_real_)
  W <- as.numeric(t(delta_hat) %*% V_inv %*% delta_hat)
  stats::pchisq(W, df = d, lower.tail = FALSE)
}

run_wald_on_tree <- function(X, observed_tree, alpha, d_pca, n_total) {
  nt       <- observed_tree$node_table
  node_ids <- nt$node_id

  # PCA on full data once
  pc <- stats::prcomp(X, center = TRUE, scale. = FALSE,
                       rank. = min(d_pca, ncol(X), nrow(X) - 1L))
  Z_all <- pc$x  # n x d

  wald_rows <- vector("list", nrow(nt))
  sig_map   <- rep(FALSE, max(node_ids))
  p_map     <- rep(NA_real_, max(node_ids))
  tested_map <- rep(FALSE, max(node_ids))

  # Top-down BFS
  queue <- observed_tree$root_id
  while (length(queue) > 0L) {
    nid <- queue[1L]; queue <- queue[-1L]
    row <- nt[nt$node_id == nid, , drop = FALSE]

    if (isTRUE(row$is_leaf)) {
      wald_rows[[which(node_ids == nid)]] <- data.frame(
        node_id = nid, wald_p = NA_real_, alpha_star = NA_real_,
        tested = FALSE, significant = FALSE, stringsAsFactors = FALSE)
      next
    }

    lid <- row$left_child_id;  rid <- row$right_child_id
    spots_L <- observed_tree$spot_indices[[lid]]
    spots_R <- observed_tree$spot_indices[[rid]]

    n_v <- length(spots_L) + length(spots_R)
    alpha_star <- alpha * (n_v - 1) / (n_total - 1)

    wp <- wald_node_pvalue(Z_all[spots_L, , drop = FALSE],
                           Z_all[spots_R, , drop = FALSE])
    is_sig <- !is.na(wp) && wp <= alpha_star

    p_map[nid]      <- wp
    tested_map[nid]  <- TRUE
    sig_map[nid]     <- is_sig

    wald_rows[[which(node_ids == nid)]] <- data.frame(
      node_id = nid, wald_p = wp, alpha_star = alpha_star,
      tested = TRUE, significant = is_sig, stringsAsFactors = FALSE)

    if (is_sig) { queue <- c(queue, lid, rid) }
  }

  for (i in seq_along(node_ids)) {
    if (is.null(wald_rows[[i]])) {
      wald_rows[[i]] <- data.frame(
        node_id = node_ids[i], wald_p = NA_real_, alpha_star = NA_real_,
        tested = FALSE, significant = FALSE, stringsAsFactors = FALSE)
    }
  }

  wald_table <- do.call(rbind, wald_rows)

  # Build certified regions from leaves of the pruned subtree
  certified <- build_wald_certified(observed_tree, sig_map, n_total)
  list(node_table = wald_table, certified = certified,
       root_p = p_map[observed_tree$root_id])
}

build_wald_certified <- function(observed_tree, sig_map, n) {
  nt <- observed_tree$node_table
  out <- integer(n)
  cluster_id <- 0L
  queue <- observed_tree$root_id
  while (length(queue) > 0L) {
    nid <- queue[1L]; queue <- queue[-1L]
    row <- nt[nt$node_id == nid, , drop = FALSE]
    if (isTRUE(row$is_leaf) || !isTRUE(sig_map[nid])) {
      cluster_id <- cluster_id + 1L
      spots <- observed_tree$spot_indices[[nid]]
      out[spots] <- cluster_id
    } else {
      queue <- c(queue, row$left_child_id, row$right_child_id)
    }
  }
  out
}

# ============================================================
# Plotting helpers
# ============================================================

plot_domain_map <- function(coords, labels, main, palette = NULL, cex = 1.2) {
  labs <- as.integer(factor(labels))
  u    <- sort(unique(labs))
  if (is.null(palette))
    palette <- grDevices::hcl.colors(max(3L, length(u)), "Set2")[seq_along(u)]
  col_map <- setNames(palette, as.character(u))
  plot(coords[, 1], coords[, 2],
       col = col_map[as.character(labs)], pch = 16, cex = cex,
       asp = 1, xlab = "x", ylab = "y", main = main)
  legend("topright", legend = paste0("D", u), col = palette,
         pch = 16, bty = "n", cex = 0.65)
}

# Generic tree plotter: works for HSSC node_table and Wald node_table
plot_tree_with_pvals <- function(observed_tree, result_table, p_col = "raw_p",
                                 title = "Tree + p-values") {
  nt       <- observed_tree$node_table
  node_ids <- nt$node_id
  internal <- nt[!nt$is_leaf, , drop = FALSE]
  edges <- rbind(
    data.frame(from = internal$node_id, to = internal$left_child_id),
    data.frame(from = internal$node_id, to = internal$right_child_id))
  g <- igraph::graph_from_data_frame(
    d = edges, vertices = data.frame(name = as.character(node_ids)),
    directed = TRUE)
  lay <- igraph::layout_as_tree(g, root = which(node_ids == observed_tree$root_id))

  p_map    <- setNames(result_table[[p_col]], result_table$node_id)
  sig_map  <- setNames(result_table$significant, result_table$node_id)
  leaf_map <- setNames(nt$is_leaf, nt$node_id)

  v_lab <- vapply(node_ids, function(id) {
    p <- p_map[as.character(id)]
    if (!is.na(p)) sprintf("%d\np=%.3f", id, p) else sprintf("%d", id)
  }, character(1L))
  v_col <- vapply(node_ids, function(id) {
    sid <- as.character(id)
    if (isTRUE(leaf_map[sid]))  return("#BDBDBD")
    if (isTRUE(sig_map[sid]))   return("#1B9E77")
    "#D95F02"
  }, character(1L))

  igraph::plot.igraph(g, layout = lay,
    vertex.label = v_lab, vertex.color = v_col,
    vertex.size = 16, vertex.label.cex = 0.52,
    edge.arrow.mode = 0, main = title)
}

# Render scSHC data.tree as an igraph tree (not text)
plot_scshc_tree <- function(tree, title = "scSHC Tree") {
  if (is.null(tree)) {
    plot.new(); text(0.5, 0.5, "scSHC unavailable", cex = 1.1, col = "grey40")
    return(invisible(NULL))
  }
  # Collect edges and labels via recursive traversal of data.tree Node
  edges <- list(); node_labels <- list(); node_colors <- list()
  counter <- 0L
  walk <- function(node, parent_name = NULL) {
    counter <<- counter + 1L
    me <- as.character(counter)
    # Parse p-value from name like "Node 0: 0.03" or "Cluster 1: 0.5"
    raw_name <- node$name
    node_labels[[me]] <<- raw_name
    is_cluster <- grepl("^Cluster", raw_name)
    pval_match <- regmatches(raw_name, regexpr("[0-9]+\\.?[0-9]*$", raw_name))
    p_val <- if (length(pval_match) == 1L) suppressWarnings(as.numeric(pval_match)) else NA_real_
    if (is_cluster) {
      node_colors[[me]] <<- "#BDBDBD"
    } else if (!is.na(p_val) && p_val < 0.05) {
      node_colors[[me]] <<- "#1B9E77"
    } else {
      node_colors[[me]] <<- "#D95F02"
    }
    if (!is.null(parent_name))
      edges[[length(edges) + 1L]] <<- data.frame(from = parent_name, to = me,
                                                   stringsAsFactors = FALSE)
    if (node$count > 1L) {
      for (ch in node$children) walk(ch, me)
    }
  }
  walk(tree)
  if (length(edges) == 0L) {
    plot.new(); text(0.5, 0.5, tree$name, cex = 0.8); title(main = title, line = -1)
    return(invisible(NULL))
  }
  edf   <- do.call(rbind, edges)
  verts <- data.frame(name = names(node_labels), stringsAsFactors = FALSE)
  g     <- igraph::graph_from_data_frame(edf, vertices = verts, directed = TRUE)
  lay   <- igraph::layout_as_tree(g, root = 1L)
  labs  <- unlist(node_labels)[igraph::V(g)$name]
  cols  <- unlist(node_colors)[igraph::V(g)$name]
  # Shorten labels for display
  short <- gsub("Node ([0-9]+): ", "N\\1\np=", labs)
  short <- gsub("Cluster ([0-9]+).*", "C\\1", short)
  igraph::plot.igraph(g, layout = lay,
    vertex.label = short, vertex.color = cols,
    vertex.size = 16, vertex.label.cex = 0.50,
    edge.arrow.mode = 0, main = title)
}

plot_first_rep_diagnostic <- function(sim, hssc, delta, method, label, K_input, output_dir) {
  bs_labels_chr <- as.character(hssc$observed_tree$bayesspace$labels)
  bs_labels_int <- as.integer(factor(bs_labels_chr))
  hssc_cert <- extract_certified_labels(hssc, nrow(sim$coords))
  ari_hssc <- adjusted_rand_index(sim$true_domain, hssc_cert)
  n_hssc <- safe_unique_n(hssc_cert[hssc_cert != 0L])

  tag <- gsub("\\.", "_", format(delta, nsmall = 2))
  png_path <- file.path(output_dir,
                        sprintf("repviz_delta_%s_%s.png", tag, safe_id(method)))
  grDevices::png(filename = png_path, width = 2400, height = 1600, res = 180)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(2, 2), mar = c(3, 3, 3, 1.5))

  plot_domain_map(sim$coords, sim$true_domain,
    main = sprintf("True Domains (delta=%.2f)", delta))
  plot_domain_map(sim$coords, bs_labels_int,
    main = sprintf("%s Labels (K=%d)", label, as.integer(K_input)))

  plot_domain_map(sim$coords, hssc_cert,
    main = sprintf("HSSC Certified  ARI=%.3f  K=%d", ari_hssc, n_hssc))
  plot_tree_with_pvals(hssc$observed_tree, hssc$node_table,
    p_col = "raw_p", title = "HSSC Tree + p-values")
  message(sprintf("  [viz] saved %s", png_path))
}

summarize_alt <- function(per_run) {
  rows <- lapply(split(per_run, per_run$method_label), function(df) {
    ok <- is.na(df$failed) | !df$failed
    data.frame(
      method = df$method[1],
      method_label = df$method_label[1],
      K_input = df$K_input[1],
      n_reps = nrow(df),
      failure_rate = mean(!ok),
      mean_ari_raw = mean(df$ari_raw, na.rm = TRUE),
      mean_ari_certified = mean(df$ari_certified, na.rm = TRUE),
      median_K_certified = median(df$K_certified, na.rm = TRUE),
      median_abs_K_error = median(abs(df$K_certified - df$K_true), na.rm = TRUE),
      prob_K_certified_eq_true = mean(df$K_certified == df$K_true, na.rm = TRUE),
      median_boundary_f1_raw = median(df$boundary_f1_raw, na.rm = TRUE),
      median_boundary_f1_certified = median(df$boundary_f1_certified, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

FIGURE_METHOD_LEVELS <- c("BANKSY", "DR-SC", "k-means")
FIGURE_BASE_SIZE <- 7
FIGURE_WIDTH_MM <- 30
FIGURE_HEIGHT_MM <- 58
FIGURE_POINT_SIZE <- 0.70
FIGURE_LINE_WIDTH <- 0.30

figure_palette <- unname(
  wesanderson::wes_palette("Darjeeling1", 5, type = "discrete")
)
partition_colours <- c(
  Raw = figure_palette[5],
  Certified = figure_palette[4],
  Oracle = figure_palette[2]
)
partition_shapes <- c(Raw = 21, Certified = 22, Oracle = 24)
reference_colours <- c("True K" = figure_palette[2], "Raw K" = "#000000")
reference_linetypes <- c("True K" = "dashed", "Raw K" = "dotdash")

nature_theme <- function(show_legend = FALSE, rotate_x = TRUE) {
  theme_bw(base_size = FIGURE_BASE_SIZE) +
    theme(
      aspect.ratio = 1,
      text = element_text(size = FIGURE_BASE_SIZE, colour = "black"),
      axis.title = element_text(size = FIGURE_BASE_SIZE, colour = "black"),
      axis.text = element_text(size = FIGURE_BASE_SIZE, colour = "black"),
      axis.text.x = if (rotate_x) {
        element_text(angle = 45, hjust = 1, vjust = 1)
      } else {
        element_text()
      },
      legend.title = element_text(size = FIGURE_BASE_SIZE),
      legend.text = element_text(size = FIGURE_BASE_SIZE),
      legend.key.height = grid::unit(2.4, "mm"),
      legend.key.width = grid::unit(3.5, "mm"),
      legend.spacing.x = grid::unit(0.5, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.position = if (show_legend) "bottom" else "none",
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.18),
      plot.title = element_blank(),
      plot.caption = element_text(size = FIGURE_BASE_SIZE, hjust = 0),
      plot.margin = margin(1, 1, 1, 1, "mm")
    )
}

save_nature_figure <- function(plot, output_dir, basename, source_data,
                               width_mm = FIGURE_WIDTH_MM,
                               height_mm = FIGURE_HEIGHT_MM) {
  pdf_path <- file.path(output_dir, paste0(basename, ".pdf"))
  png_path <- file.path(output_dir, paste0(basename, ".png"))
  source_path <- file.path(output_dir, paste0(basename, "_source.csv"))
  ggsave(
    filename = pdf_path,
    plot = plot,
    device = "pdf",
    width = width_mm / 25.4,
    height = height_mm / 25.4,
    units = "in"
  )
  ggsave(
    filename = png_path,
    plot = plot,
    device = "png",
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = 600
  )
  write.csv(source_data, source_path, row.names = FALSE, na = "")
  message("[figure] ", pdf_path)
  message("[source] ", source_path)
  c(pdf = pdf_path, png = png_path, source = source_path)
}

certified_nodes_form_pruning <- function(oracle_ranking, certified_nodes) {
  if (length(certified_nodes) == 0L) return(FALSE)
  candidate_sets <- strsplit(oracle_ranking$selected_nodes, ",", fixed = TRUE)
  any(vapply(candidate_sets, function(node_set) {
    setequal(as.integer(node_set), as.integer(certified_nodes))
  }, logical(1)))
}

add_oracle_metrics <- function(per_run, summary_df, output_dir) {
  oracle_ari_observed_tree <- get("oracle_ari_observed_tree", mode = "function")
  partition_ari <- get(".partition_adjusted_rand_index", mode = "function")
  per_run$ari_oracle <- NA_real_
  per_run$K_oracle <- NA_integer_
  per_run$oracle_gap_certified <- NA_real_
  per_run$oracle_gain_raw <- NA_real_
  per_run$n_oracle_prunings <- NA_integer_
  per_run$n_oracle_ties <- NA_integer_
  per_run$certified_pruning_found <- NA
  per_run$oracle_invariants_pass <- NA
  audit_runs <- list()

  for (row_index in seq_len(nrow(per_run))) {
    metric_row <- per_run[row_index, , drop = FALSE]
    if (isTRUE(as.logical(metric_row$failed))) next
    detail_path <- file.path(
      output_dir,
      "checkpoint",
      "method_details",
      sprintf(
        "delta_%s_rep_%03d_%s_details.rds",
        safe_id(metric_row$delta),
        as.integer(metric_row$rep),
        safe_id(metric_row$method)
      )
    )
    if (!file.exists(detail_path)) {
      stop("Missing successful method detail: ", detail_path)
    }
    detail <- readRDS(detail_path)
    if (!is.null(detail$error) || is.null(detail$observed_tree)) {
      stop("Successful metric row lacks a usable tree: ", detail_path)
    }

    oracle <- oracle_ari_observed_tree(
      observed_tree = detail$observed_tree,
      truth_labels = detail$truth$true_domain
    )
    certified_nodes <- vapply(
      detail$certified_regions,
      function(region) as.integer(region$node_id),
      integer(1)
    )
    certified_found <- certified_nodes_form_pruning(
      oracle$ranking,
      certified_nodes
    )
    raw_recomputed <- partition_ari(
      detail$raw_labels,
      detail$truth$true_domain
    )
    certified_recomputed <- partition_ari(
      detail$certified_labels,
      detail$truth$true_domain
    )
    tolerance <- 1e-10
    invariants_pass <-
      abs(raw_recomputed - metric_row$ari_raw) <= tolerance &&
      abs(certified_recomputed - metric_row$ari_certified) <= tolerance &&
      certified_found &&
      oracle$oracle_ari + tolerance >= metric_row$ari_raw &&
      oracle$oracle_ari + tolerance >= metric_row$ari_certified
    if (!invariants_pass) {
      stop(
        "Oracle invariant failed for rep ", metric_row$rep,
        " method ", metric_row$method
      )
    }

    per_run$ari_oracle[row_index] <- oracle$oracle_ari
    per_run$K_oracle[row_index] <- oracle$oracle_k
    per_run$oracle_gap_certified[row_index] <-
      oracle$oracle_ari - metric_row$ari_certified
    per_run$oracle_gain_raw[row_index] <-
      oracle$oracle_ari - metric_row$ari_raw
    per_run$n_oracle_prunings[row_index] <- oracle$number_of_prunings
    per_run$n_oracle_ties[row_index] <- oracle$number_of_oracle_ties
    per_run$certified_pruning_found[row_index] <- certified_found
    per_run$oracle_invariants_pass[row_index] <- invariants_pass

    audit_key <- sprintf(
      "rep_%03d_%s",
      as.integer(metric_row$rep),
      metric_row$method
    )
    audit_runs[[audit_key]] <- list(
      delta = metric_row$delta,
      rep = metric_row$rep,
      method = metric_row$method,
      detail_path = detail_path,
      certified_nodes = certified_nodes,
      oracle_ari = oracle$oracle_ari,
      oracle_k = oracle$oracle_k,
      oracle_nodes = oracle$oracle_nodes,
      oracle_groups = oracle$oracle_groups,
      oracle_labels = oracle$oracle_labels,
      number_of_prunings = oracle$number_of_prunings,
      number_of_oracle_ties = oracle$number_of_oracle_ties,
      ranking = oracle$ranking
    )
  }

  successful <- !as.logical(per_run$failed)
  if (!all(per_run$oracle_invariants_pass[successful])) {
    stop("Not all successful runs passed oracle invariants.")
  }

  finite_mean <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) NA_real_ else mean(x)
  }
  finite_median <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) NA_real_ else stats::median(x)
  }
  oracle_summary <- do.call(rbind, lapply(summary_df$method, function(method) {
    values <- per_run[per_run$method == method, , drop = FALSE]
    data.frame(
      method = method,
      n_oracle_ready = sum(is.finite(values$ari_oracle)),
      mean_ari_oracle = finite_mean(values$ari_oracle),
      median_ari_oracle = finite_median(values$ari_oracle),
      median_K_oracle = finite_median(values$K_oracle),
      mean_oracle_gap_certified = finite_mean(values$oracle_gap_certified),
      mean_oracle_gain_raw = finite_mean(values$oracle_gain_raw),
      stringsAsFactors = FALSE
    )
  }))
  summary_with_oracle <- merge(
    summary_df,
    oracle_summary,
    by = "method",
    all.x = TRUE,
    sort = FALSE
  )
  summary_with_oracle <- summary_with_oracle[
    match(summary_df$method, summary_with_oracle$method),
    ,
    drop = FALSE
  ]
  rownames(summary_with_oracle) <- NULL

  write.csv(
    per_run,
    file.path(output_dir, "alt_per_run_metrics_with_oracle.csv"),
    row.names = FALSE,
    na = ""
  )
  write.csv(
    summary_with_oracle,
    file.path(output_dir, "alt_summary_by_method_with_oracle.csv"),
    row.names = FALSE,
    na = ""
  )
  saveRDS(
    list(
      source_metrics = file.path(output_dir, "alt_per_run_metrics.csv"),
      per_run = per_run,
      summary = summary_with_oracle,
      runs = audit_runs
    ),
    file.path(output_dir, "oracle_ari_audit.rds")
  )
  list(
    per_run = per_run,
    summary = summary_with_oracle,
    audit_runs = audit_runs
  )
}

distribution_plot <- function(source_data, value_column, y_label, partitions,
                              sample_caption,
                              y_limits = c(0, 1),
                              y_breaks = c(0, 0.5, 1)) {
  plot_data <- source_data
  names(plot_data)[names(plot_data) == value_column] <- "plot_value"
  ggplot(
    plot_data,
    aes(
      x = .data$method_plot,
      y = .data$plot_value,
      fill = .data$partition,
      colour = .data$partition,
      group = interaction(.data$method_plot, .data$partition)
    )
  ) +
    geom_boxplot(
      width = 0.72,
      linewidth = FIGURE_LINE_WIDTH,
      outlier.shape = NA,
      alpha = 0.30,
      position = position_dodge2(width = 0.78, preserve = "single"),
      na.rm = TRUE
    ) +
    geom_point(
      aes(shape = .data$partition),
      size = FIGURE_POINT_SIZE,
      stroke = 0.18,
      alpha = 0.78,
      position = position_jitterdodge(
        jitter.width = 0.07,
        dodge.width = 0.78,
        seed = 20260627
      ),
      na.rm = TRUE
    ) +
    scale_fill_manual(
      name = NULL,
      values = partition_colours[partitions],
      breaks = partitions
    ) +
    scale_colour_manual(
      name = NULL,
      values = partition_colours[partitions],
      breaks = partitions
    ) +
    scale_shape_manual(
      name = NULL,
      values = partition_shapes[partitions],
      breaks = partitions
    ) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(breaks = y_breaks) +
    coord_cartesian(ylim = y_limits) +
    labs(x = NULL, y = y_label, caption = sample_caption) +
    guides(
      fill = guide_legend(nrow = length(partitions), byrow = TRUE),
      colour = guide_legend(nrow = length(partitions), byrow = TRUE),
      shape = guide_legend(nrow = length(partitions), byrow = TRUE)
    ) +
    nature_theme(show_legend = TRUE)
}

certified_k_plot <- function(source_data, true_k, raw_k, sample_caption) {
  reference_data <- data.frame(
    reference = factor(
      c("True K", "Raw K"),
      levels = c("True K", "Raw K")
    ),
    K = c(true_k, raw_k)
  )
  max_k <- max(c(source_data$K_certified, raw_k), na.rm = TRUE)
  ggplot(
    source_data,
    aes(x = .data$method_plot, y = .data$K_certified)
  ) +
    geom_hline(
      data = reference_data,
      aes(
        yintercept = .data$K,
        colour = .data$reference,
        linetype = .data$reference
      ),
      linewidth = FIGURE_LINE_WIDTH
    ) +
    geom_boxplot(
      width = 0.58,
      linewidth = FIGURE_LINE_WIDTH,
      outlier.shape = NA,
      fill = partition_colours["Certified"],
      colour = "black",
      alpha = 0.30,
      na.rm = TRUE
    ) +
    geom_point(
      shape = 22,
      size = FIGURE_POINT_SIZE,
      stroke = 0.18,
      colour = "black",
      fill = partition_colours["Certified"],
      alpha = 0.78,
      position = position_jitter(width = 0.09, height = 0, seed = 20260627),
      na.rm = TRUE
    ) +
    scale_colour_manual(
      name = NULL,
      values = reference_colours,
      breaks = c("True K", "Raw K")
    ) +
    scale_linetype_manual(
      name = NULL,
      values = reference_linetypes,
      breaks = c("True K", "Raw K")
    ) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(
      breaks = sort(unique(c(0, true_k, raw_k))),
      limits = c(0, max_k + 1)
    ) +
    labs(x = NULL, y = "Certified domains", caption = sample_caption) +
    guides(
      colour = guide_legend(nrow = 2, byrow = TRUE),
      linetype = guide_legend(nrow = 2, byrow = TRUE)
    ) +
    nature_theme(show_legend = TRUE)
}

make_nature_alt_figures <- function(per_run, output_dir) {
  successful <- per_run[
    !as.logical(per_run$failed) &
      per_run$method_label %in% FIGURE_METHOD_LEVELS,
    ,
    drop = FALSE
  ]
  method_counts <- table(successful$method_label)
  if (!all(FIGURE_METHOD_LEVELS %in% names(method_counts)) ||
      any(method_counts[FIGURE_METHOD_LEVELS] != N_DATA_ALT)) {
    stop("Nature figures require ten successful runs for each plotted method.")
  }
  successful$method_plot <- factor(
    successful$method_label,
    levels = FIGURE_METHOD_LEVELS
  )
  sample_caption <- sprintf("n = %d", N_DATA_ALT)

  ari_source <- rbind(
    data.frame(
      successful[c("rep", "method", "method_label", "K_input")],
      partition = "Raw",
      ARI = successful$ari_raw
    ),
    data.frame(
      successful[c("rep", "method", "method_label", "K_input")],
      partition = "Certified",
      ARI = successful$ari_certified
    ),
    data.frame(
      successful[c("rep", "method", "method_label", "K_input")],
      partition = "Oracle",
      ARI = successful$ari_oracle
    )
  )
  ari_source$method_plot <- factor(
    ari_source$method_label,
    levels = FIGURE_METHOD_LEVELS
  )
  ari_source$partition <- factor(
    ari_source$partition,
    levels = c("Raw", "Certified", "Oracle")
  )
  ari_plot <- distribution_plot(
    ari_source,
    value_column = "ARI",
    y_label = "Adjusted Rand index",
    partitions = c("Raw", "Certified", "Oracle"),
    sample_caption = sample_caption
  )
  ari_output <- ari_source
  ari_output$method_plot <- NULL
  save_nature_figure(
    ari_plot,
    output_dir,
    "fig_raw_certified_oracle_ari",
    ari_output
  )

  f1_source <- rbind(
    data.frame(
      successful[c("rep", "method", "method_label", "K_input")],
      partition = "Raw",
      boundary_f1 = successful$boundary_f1_raw
    ),
    data.frame(
      successful[c("rep", "method", "method_label", "K_input")],
      partition = "Certified",
      boundary_f1 = successful$boundary_f1_certified
    )
  )
  f1_source$method_plot <- factor(
    f1_source$method_label,
    levels = FIGURE_METHOD_LEVELS
  )
  f1_source$partition <- factor(
    f1_source$partition,
    levels = c("Raw", "Certified")
  )
  f1_plot <- distribution_plot(
    f1_source,
    value_column = "boundary_f1",
    y_label = "Boundary F1",
    partitions = c("Raw", "Certified"),
    sample_caption = sample_caption
  )
  f1_output <- f1_source
  f1_output$method_plot <- NULL
  save_nature_figure(
    f1_plot,
    output_dir,
    "fig_raw_certified_boundary_f1",
    f1_output
  )

  k_source <- successful[c(
    "rep", "method", "method_label", "K_input",
    "K_raw", "K_certified", "K_true"
  )]
  k_source$method_plot <- factor(
    k_source$method_label,
    levels = FIGURE_METHOD_LEVELS
  )
  true_k <- unique(k_source$K_true)
  raw_k <- unique(k_source$K_raw)
  if (length(true_k) != 1L || length(raw_k) != 1L) {
    stop("Nature domain-number figure requires unique true and raw K.")
  }
  k_plot <- certified_k_plot(k_source, true_k, raw_k, sample_caption)
  k_output <- k_source
  k_output$method_plot <- NULL
  save_nature_figure(
    k_plot,
    output_dir,
    "fig_certified_domain_number",
    k_output
  )
  invisible(list(ari = ari_source, boundary_f1 = f1_source, K = k_source))
}

make_spatial_partition_figure <- function(per_run, audit_runs, output_dir,
                                          rep_id = 1L, delta = 1.3,
                                          methods = c("banksy", "drsc", "kmeans")) {
  partition_ari <- get(".partition_adjusted_rand_index", mode = "function")
  method_labels <- c(
    banksy = "BANKSY",
    drsc = "DR-SC",
    kmeans = "k-means"
  )
  partition_levels <- c(
    "Ground truth",
    "Raw partition",
    "DoTS-certified",
    "Oracle pruning"
  )
  plot_rows <- list()

  add_partition <- function(coords, labels, truth_labels, method, partition,
                            expected_k, expected_ari) {
    labels <- as.integer(factor(labels))
    observed_k <- length(unique(labels[!is.na(labels)]))
    observed_ari <- partition_ari(labels, truth_labels)
    if (observed_k != as.integer(expected_k) ||
        abs(observed_ari - expected_ari) > 1e-10) {
      stop(
        "Spatial figure metric mismatch for rep ", rep_id,
        " method ", method, " partition ", partition
      )
    }
    data.frame(
      K_input = as.integer(per_run$K_input[1]),
      delta = delta,
      rep = rep_id,
      method = method,
      method_label = unname(method_labels[method]),
      partition = partition,
      K = observed_k,
      ARI = observed_ari,
      spot = seq_along(labels),
      x = coords[, 1],
      y = coords[, 2],
      cluster = as.character(labels),
      stringsAsFactors = FALSE
    )
  }

  for (method in methods) {
    metric_rows <- per_run[
      per_run$rep == rep_id &
        abs(per_run$delta - delta) < 1e-12 &
        per_run$method == method &
        !as.logical(per_run$failed),
      ,
      drop = FALSE
    ]
    if (nrow(metric_rows) != 1L) {
      stop(
        "Expected one successful spatial-figure run for rep ", rep_id,
        " method ", method, "; found ", nrow(metric_rows)
      )
    }
    metric_row <- metric_rows[1, , drop = FALSE]
    detail_path <- file.path(
      output_dir,
      "checkpoint",
      "method_details",
      sprintf(
        "delta_%s_rep_%03d_%s_details.rds",
        safe_id(metric_row$delta),
        as.integer(metric_row$rep),
        safe_id(method)
      )
    )
    detail <- readRDS(detail_path)
    audit_key <- sprintf("rep_%03d_%s", as.integer(rep_id), method)
    oracle_run <- audit_runs[[audit_key]]
    if (is.null(oracle_run) || is.null(oracle_run$oracle_labels)) {
      stop("Missing spatial-figure oracle labels: ", audit_key)
    }

    partitions <- list(
      list(
        name = "Ground truth",
        labels = detail$truth$true_domain,
        K = metric_row$K_true,
        ARI = 1
      ),
      list(
        name = "Raw partition",
        labels = detail$raw_labels,
        K = metric_row$K_raw,
        ARI = metric_row$ari_raw
      ),
      list(
        name = "DoTS-certified",
        labels = detail$certified_labels,
        K = metric_row$K_certified,
        ARI = metric_row$ari_certified
      ),
      list(
        name = "Oracle pruning",
        labels = oracle_run$oracle_labels,
        K = metric_row$K_oracle,
        ARI = metric_row$ari_oracle
      )
    )
    for (partition in partitions) {
      plot_rows[[length(plot_rows) + 1L]] <- add_partition(
        coords = as.matrix(detail$truth$coords),
        labels = partition$labels,
        truth_labels = detail$truth$true_domain,
        method = method,
        partition = partition$name,
        expected_k = partition$K,
        expected_ari = partition$ARI
      )
    }
  }

  plot_data <- do.call(rbind, plot_rows)
  plot_data$method_label <- factor(
    plot_data$method_label,
    levels = unname(method_labels[methods])
  )
  plot_data$partition <- factor(
    plot_data$partition,
    levels = partition_levels
  )
  panel_metrics <- unique(plot_data[, c(
    "method_label", "partition", "K", "ARI"
  )])
  panel_metrics$metric_label <- sprintf(
    "K = %d\nARI = %.2f",
    panel_metrics$K,
    panel_metrics$ARI
  )
  x_range <- range(plot_data$x, finite = TRUE)
  y_range <- range(plot_data$y, finite = TRUE)
  panel_metrics$x <- mean(x_range)
  panel_metrics$y <- y_range[2] + 0.20 * diff(y_range)

  max_cluster <- max(as.integer(plot_data$cluster), na.rm = TRUE)
  cluster_palette <- grDevices::hcl.colors(
    max(3L, max_cluster),
    "Dark 3"
  )
  names(cluster_palette) <- as.character(seq_along(cluster_palette))
  figure <- ggplot(
    plot_data,
    aes(x = .data$x, y = .data$y, colour = .data$cluster)
  ) +
    scattermore::geom_scattermore(
      pointsize = 4,
      pixels = c(700, 700)
    ) +
    geom_text(
      data = panel_metrics,
      aes(x = .data$x, y = .data$y, label = .data$metric_label),
      inherit.aes = FALSE,
      size = FIGURE_BASE_SIZE / ggplot2::.pt,
      vjust = 0.5,
      lineheight = 0.9
    ) +
    facet_grid(
      rows = vars(.data$method_label),
      cols = vars(.data$partition),
      switch = "y",
      labeller = labeller(partition = c(
        "Ground truth" = "Ground\ntruth",
        "Raw partition" = "Raw\npartition",
        "DoTS-certified" = "DoTS-\ncertified",
        "Oracle pruning" = "Oracle\npruning"
      ))
    ) +
    scale_colour_manual(values = cluster_palette, drop = FALSE) +
    coord_equal(
      xlim = x_range + c(-0.04, 0.04) * diff(x_range),
      ylim = y_range + c(-0.04, 0.40) * diff(y_range),
      expand = FALSE,
      clip = "off"
    ) +
    labs(
      title = sprintf(
        "Initial K = %d; delta = %.2f; replicate %d",
        unique(plot_data$K_input),
        delta,
        rep_id
      ),
      x = NULL,
      y = NULL
    ) +
    theme_bw(base_size = FIGURE_BASE_SIZE) +
    theme(
      legend.position = "none",
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      strip.background = element_blank(),
      strip.placement = "outside",
      strip.text = element_text(size = FIGURE_BASE_SIZE, face = "bold"),
      strip.text.y.left = element_text(angle = 0),
      panel.spacing = grid::unit(1.2, "mm"),
      plot.title = element_text(
        size = FIGURE_BASE_SIZE,
        face = "bold",
        hjust = 0.5
      ),
      plot.margin = margin(1.5, 1.5, 1.5, 1.5, unit = "mm")
    )

  output_stem <- file.path(
    output_dir,
    sprintf(
      "fig_supp_spatial_partitions_Kinit_%d",
      unique(plot_data$K_input)
    )
  )
  write.csv(plot_data, paste0(output_stem, ".csv"), row.names = FALSE)
  ggsave(
    paste0(output_stem, ".pdf"),
    plot = figure,
    device = "pdf",
    width = 90 / 25.4,
    height = 78 / 25.4,
    units = "in"
  )
  ggsave(
    paste0(output_stem, ".png"),
    plot = figure,
    device = "png",
    width = 90,
    height = 78,
    units = "mm",
    dpi = 600
  )
  message("[figure] ", paste0(output_stem, ".pdf"))
  message("[source] ", paste0(output_stem, ".csv"))
  invisible(c(
    pdf = paste0(output_stem, ".pdf"),
    png = paste0(output_stem, ".png"),
    source = paste0(output_stem, ".csv")
  ))
}

# ============================================================
# Main simulation loop
# ============================================================

dirs <- checkpoint_dirs(output_dir)
message(sprintf("[PoissonALT+UpstreamTools+n2000] Output: %s", output_dir))
message(sprintf(
  paste0(
    "[PoissonALT+UpstreamTools+n2000] n=%d (%dx%d) reps=%d methods=%s K=%d ",
    "pvalue=%s normal=%d/%d B=[%d,%d] resume=%s force_rerun=%s"
  ),
  N_SPOTS, NX, NY, N_DATA_ALT, paste(UPSTREAM_METHODS, collapse = ","),
  K_INPUT, PVALUE_METHOD, NORMAL_N_INITIAL, NORMAL_N_REFINE, B_MIN, B_MAX,
  RESUME, FORCE_RERUN
))

for (delta in DELTA_GRID) {
  message(sprintf("\n[PoissonALT+UpstreamTools+n2000] delta=%.2f", delta))

  for (rep_id in seq_len(N_DATA_ALT)) {
    seed_design <- SEED_BASE + 10000L * as.integer(round(delta * 100)) + rep_id
    seed_latent <- seed_design + 1L
    seed_counts <- seed_design + 3L
    rep_paths <- rep_checkpoint_paths(dirs, delta, rep_id)

    sim <- if (RESUME && !FORCE_RERUN && file.exists(rep_paths$sim)) {
      readRDS(rep_paths$sim)
    } else {
      out <- simulate_alt_data(
        nx = NX, ny = NY, p = P, q_signal = Q_SIGNAL, delta = delta,
        kernel = KERNEL, seed_design = seed_design, seed_latent = seed_latent,
        seed_counts = seed_counts
      )
      saveRDS(out, rep_paths$sim)
      out
    }
    if (nrow(sim$X) != N_SPOTS) {
      stop(
        "Expected n=", N_SPOTS, " spots but sim has nrow(X)=", nrow(sim$X),
        " (rep=", rep_id, ", delta=", delta, ")."
      )
    }

    for (method_i in seq_along(UPSTREAM_METHODS)) {
      method <- UPSTREAM_METHODS[method_i]
      label <- if (identical(method, "drsc")) "DR-SC" else method_label(method)
      K_input <- K_INPUT
      seed_method <- seed_design + 100L + as.integer(method_i)
      method_paths <- method_checkpoint_paths(dirs, delta, rep_id, method)
      checkpoint_exists <- file.exists(method_paths$metrics) &&
        file.exists(method_paths$details)
      if (RESUME && !FORCE_RERUN && checkpoint_exists) {
        checkpoint_row <- tryCatch(
          read.csv(method_paths$metrics, stringsAsFactors = FALSE),
          error = function(e) NULL
        )
        checkpoint_succeeded <- !is.null(checkpoint_row) &&
          nrow(checkpoint_row) == 1L &&
          all(c(
            "failed", "experiment_version", "checkpoint_schema",
            "wrapper_script", "core_script", "simulator_script", "pvalue_method",
            "normal_n_initial", "normal_n_refine", "method"
          ) %in% names(checkpoint_row)) &&
          identical(
            as.character(checkpoint_row$experiment_version[1]),
            EXPERIMENT_VERSION
          ) &&
          identical(
            as.integer(checkpoint_row$checkpoint_schema[1]),
            CHECKPOINT_SCHEMA
          ) &&
          identical(as.character(checkpoint_row$wrapper_script[1]), WRAPPER_SCRIPT) &&
          identical(as.character(checkpoint_row$core_script[1]), CORE_SCRIPT) &&
          identical(as.character(checkpoint_row$simulator_script[1]), SIMULATOR_SCRIPT) &&
          identical(as.character(checkpoint_row$pvalue_method[1]), PVALUE_METHOD) &&
          identical(as.integer(checkpoint_row$normal_n_initial[1]), NORMAL_N_INITIAL) &&
          identical(as.integer(checkpoint_row$normal_n_refine[1]), NORMAL_N_REFINE) &&
          identical(as.character(checkpoint_row$method[1]), method) &&
          !isTRUE(as.logical(checkpoint_row$failed[1]))
        if (checkpoint_succeeded) {
          message(sprintf(
            "[PoissonALT+UpstreamTools+n2000] resume: delta=%.2f rep=%d method=%s",
            delta, rep_id, label
          ))
          next
        }
        message(sprintf(
          paste0(
            "[PoissonALT+UpstreamTools+n2000] retrying failed/invalid checkpoint: ",
            "delta=%.2f rep=%d method=%s"
          ),
          delta, rep_id, label
        ))
      }

      message(sprintf(
        "[PoissonALT+UpstreamTools+n2000] delta=%.2f rep=%d/%d method=%s K=%d",
        delta, rep_id, N_DATA_ALT, label, K_input
      ))
      method_args <- if (identical(method, "drsc")) {
        list(
          latent_dims = TREE_PCA_DIMS,
          approx_pca = TRUE,
          max_iter = 25L,
          max_iter_icm = 6L,
          beta_grid = seq(0.5, 5, by = 0.5),
          adjacency_args = list(lower.med = 4L, upper.med = 6L)
        )
      } else {
        method_args_for(method)
      }
      dispatch_before <- .upstream_dispatch_audit[[method]] %||% 0L
      method_t0 <- proc.time()[3]
      hssc <- tryCatch(
        {
          result <- spa_sigtest_multicluster_drsc(
          X = sim$X, coords = sim$coords, K0 = K_input,
          B_min = B_MIN, B_max = B_MAX, alpha = ALPHA,
          k_nn = KNN_GRAPH, n_comp_min = N_COMP_MIN, ci_pca_dims = TREE_PCA_DIMS,
          min_node_size = MIN_NODE_SIZE, min_child_size = MIN_CHILD_SIZE,
          seed = seed_method, cluster_method = method,
          pvalue_method = PVALUE_METHOD,
          normal_n_initial = NORMAL_N_INITIAL,
          normal_n_refine = NORMAL_N_REFINE,
          bayesspace_args = method_args,
          null_args = list(kernel = KERNEL, r_cap = 30L,
                           strict = FALSE, allow_fallback = FALSE),
          verbose = FALSE, script_dir = ".")
          actual_method <- as.character(
            result$observed_tree$bayesspace$method %||% NA_character_
          )[1L]
          if (!identical(actual_method, method)) {
            stop(
              "Requested upstream method '", method,
              "' but HSSC recorded '", actual_method, "'."
            )
          }
          dispatch_calls <- (.upstream_dispatch_audit[[method]] %||% 0L) -
            dispatch_before
          if (SMOKE_TEST && dispatch_calls < 2L) {
            stop(
              "Smoke validation expected observed and inner-null dispatches for '",
              method,
              "', but recorded ",
              dispatch_calls,
              " call(s)."
            )
          }
          result
        },
        error = function(e) e)
      dispatch_calls <- (.upstream_dispatch_audit[[method]] %||% 0L) -
        dispatch_before

      if (inherits(hssc, "error")) {
        row <- make_failure_row(
          delta = delta, rep_id = rep_id, method = method, label = label,
          K_input = K_input,
          K_true = safe_unique_n(sim$true_domain),
          seed_design = seed_design, seed_latent = seed_latent,
          seed_counts = seed_counts, seed_method = seed_method,
          elapsed_seconds = proc.time()[3] - method_t0,
          failure_message = conditionMessage(hssc)
        )
        detail <- method_detail(row, sim, error = hssc, method_args = method_args)
      } else {
        row <- make_success_row(
          delta = delta, rep_id = rep_id, method = method, label = label,
          K_input = K_input,
          seed_design = seed_design, seed_latent = seed_latent,
          seed_counts = seed_counts, seed_method = seed_method,
          sim = sim, hssc = hssc
        )
        detail <- method_detail(row, sim, hssc = hssc, method_args = method_args)
        if (rep_id == 1L) {
          plot_first_rep_diagnostic(sim, hssc, delta, method, label, K_input, output_dir)
        }
      }
      row$dispatch_calls <- dispatch_calls

      write.csv(row, method_paths$metrics, row.names = FALSE)
      saveRDS(detail, method_paths$details)
      write_progress(output_dir, dirs)
    }

    rep_rows <- list()
    rep_details <- list()
    for (method in UPSTREAM_METHODS) {
      method_paths <- method_checkpoint_paths(dirs, delta, rep_id, method)
      if (file.exists(method_paths$metrics)) {
        rep_rows[[method]] <- read.csv(method_paths$metrics, stringsAsFactors = FALSE)
      }
      if (file.exists(method_paths$details)) {
        rep_details[[method]] <- readRDS(method_paths$details)
      }
    }
    rep_complete <- length(rep_rows) == length(UPSTREAM_METHODS) &&
      all(vapply(rep_rows, function(row) {
        nrow(row) == 1L && !isTRUE(as.logical(row$failed[1L]))
      }, logical(1L)))
    if (rep_complete) {
      rep_metrics <- do.call(rbind, rep_rows)
      rownames(rep_metrics) <- NULL
      write.csv(rep_metrics, rep_paths$metrics, row.names = FALSE)
      saveRDS(list(metrics = rep_metrics, details = rep_details),
              rep_paths$details)
    }
  }

  per_delta <- read_metric_files(dirs$method_metrics)
  if (!is.null(per_delta) && nrow(per_delta) > 0L) {
    per_delta <- per_delta[per_delta$delta == delta, , drop = FALSE]
    if (nrow(per_delta) > 0L) {
      tag <- gsub("\\.", "_", format(delta, nsmall = 2))
      write.csv(per_delta[order(per_delta$rep, per_delta$method), , drop = FALSE],
                file.path(output_dir, sprintf("alt_per_run_metrics_delta_%s.csv", tag)),
                row.names = FALSE)
    }
  }
}

# ---- Summary ----
per_run <- read_metric_files(dirs$method_metrics)
if (is.null(per_run) || nrow(per_run) == 0L) {
  stop("No checkpointed ALT runs completed.")
}
per_run <- per_run[order(per_run$delta, per_run$rep, per_run$method), , drop = FALSE]
write.csv(per_run, file.path(output_dir, "alt_per_run_metrics.csv"), row.names = FALSE)
expected_keys <- expand.grid(
  delta = DELTA_GRID,
  rep = seq_len(N_DATA_ALT),
  method = UPSTREAM_METHODS,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
actual_keys <- unique(per_run[c("delta", "rep", "method")])
if (nrow(actual_keys) != nrow(expected_keys) ||
    !setequal(
      do.call(paste, c(actual_keys, sep = "|")),
      do.call(paste, c(expected_keys, sep = "|"))
    )) {
  stop("Results are incomplete or contain methods outside the requested three-method grid.")
}
if (any(per_run$observed_method != per_run$method, na.rm = TRUE)) {
  stop("At least one successful run recorded the wrong observed upstream method.")
}
failed_rows <- !is.na(per_run$failed) & as.logical(per_run$failed)
if (any(failed_rows)) {
  failed_keys <- paste0(
    per_run$method_label[failed_rows],
    " rep ",
    per_run$rep[failed_rows]
  )
  stop(
    sum(failed_rows),
    " upstream-method runs failed (",
    paste(failed_keys, collapse = ", "),
    "). Metrics were saved for diagnosis, but summaries and figures were not generated."
  )
}
alt_summary <- summarize_alt(per_run)
write.csv(alt_summary, file.path(output_dir, "alt_summary_by_method.csv"), row.names = FALSE)
oracle_outputs <- add_oracle_metrics(per_run, alt_summary, output_dir)
make_nature_alt_figures(oracle_outputs$per_run, output_dir)
make_spatial_partition_figure(
  per_run = oracle_outputs$per_run,
  audit_runs = oracle_outputs$audit_runs,
  output_dir = output_dir
)
saveRDS(list(per_run = per_run,
             per_run_with_oracle = oracle_outputs$per_run,
             summary = alt_summary,
             summary_with_oracle = oracle_outputs$summary,
             settings = list(K_INPUT = K_INPUT,
                             run_date = today,
                             experiment_version = EXPERIMENT_VERSION,
                             checkpoint_schema = CHECKPOINT_SCHEMA,
                             wrapper_script = WRAPPER_SCRIPT,
                             core_script = CORE_SCRIPT,
                             simulator_script = SIMULATOR_SCRIPT,
                             DEPENDENCY_SET = "spaSigClust v0.2.5.2 wrapper-managed",
                             KNN_GRAPH_ALIGNMENT_VALIDATED = TRUE,
                             FIGURE_METHODS = FIGURE_METHOD_LEVELS,
                             METHODS_RUN_THIS_INVOCATION = UPSTREAM_METHODS,
                             METHODS_IN_RESULTS = unique(per_run$method),
                             n = N_SPOTS, nx = NX, ny = NY,
                             n_reps = N_DATA_ALT,
                             deltas = DELTA_GRID, B_min = B_MIN, B_max = B_MAX,
                             pvalue_method = PVALUE_METHOD,
                             normal_n_initial = NORMAL_N_INITIAL,
                             normal_n_refine = NORMAL_N_REFINE,
                             alpha = ALPHA,
                             resume = RESUME, force_rerun = FORCE_RERUN)),
        file.path(output_dir, "alt_results.rds"))

message("\n[PoissonALT+UpstreamTools+n2000] Completed.")
print(alt_summary)
