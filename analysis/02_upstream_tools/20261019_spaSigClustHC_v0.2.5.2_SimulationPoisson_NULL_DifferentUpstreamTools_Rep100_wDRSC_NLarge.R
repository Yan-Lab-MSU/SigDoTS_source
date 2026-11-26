# 20261019_spaSigClustHC_v0.2.5.2_SimulationPoisson_NULL_DifferentUpstreamTools_Rep100_wDRSC_NLarge.R
# Poisson NULL benchmark across BANKSY, DR-SC, and k-means with strict method
# dispatch and no clustering fallback, on a 50 x 40 lattice (n = 2000).
# Set REP_START/REP_END to run a subset of replicates; only the full range
# writes the summary.

suppressPackageStartupMessages({
  library(ggplot2)
  library(igraph)
  library(Matrix)
  library(RANN)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ---- User-configurable ----
RUN_DATE <- Sys.getenv("SPASIGCLUST_RUN_DATE", unset = "20261019")
SCRIPTS_DIR <- "/home/guanao/Projects/spaSigClust/scripts"
OUTPUT_ROOT <- "/home/guanao/Projects/spaSigClust/hw_edit/output/2_upstream_null_n2000"
EXPERIMENT_VERSION <- "v0.2.5.2"
CHECKPOINT_SCHEMA <- 3L
WRAPPER_SCRIPT <- "spaSigClust_core_v0.2.5.2HC_wrapper.R"
CORE_SCRIPT <- "spaSigClust_core_v0.2.5.2.R"
SIMULATOR_SCRIPT <- "simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R"
SEED_GLOBAL <- 1L
SEED_BASE   <- 240406L

NX       <- 50L
NY       <- 40L
P        <- 2000L
Q_SIGNAL <- 300L
KERNEL   <- "matern32"

N_DATA_NULL <- 100L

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
  P <- 100L
  Q_SIGNAL <- 30L
  N_DATA_NULL <- 1L
  B_MIN <- 2L
  B_MAX <- 3L
  NORMAL_N_INITIAL <- 2L
  NORMAL_N_REFINE <- 3L
}
REP_START <- as.integer(Sys.getenv("REP_START", "1"))
REP_END   <- as.integer(Sys.getenv("REP_END", as.character(N_DATA_NULL)))
stopifnot(REP_START >= 1L, REP_END <= N_DATA_NULL, REP_START <= REP_END)
FULL_RANGE <- REP_START == 1L && REP_END == N_DATA_NULL
output_date <- if (SMOKE_TEST) paste0(RUN_DATE, "_smoke") else RUN_DATE

output_dir <- file.path(
  OUTPUT_ROOT,
  paste0(
    output_date,
    "_spaSigClustHC_PoissonNULL_n2000_p2000q300_",
    "DifferentUpstreamTools_Rep100_",
    EXPERIMENT_VERSION
  )
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(SCRIPTS_DIR, SIMULATOR_SCRIPT))
source(file.path(SCRIPTS_DIR, WRAPPER_SCRIPT))
ensure_spasigclust_hc_dependencies(script_dir = SCRIPTS_DIR)
build_knn_graph <- get("build_knn_graph", mode = "function")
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

# Extend the legacy wrapper's method validation for this script only.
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

method_checkpoint_paths <- function(dirs, rep_id, method) {
  stem <- sprintf("rep_%03d_%s", as.integer(rep_id), safe_id(method))
  list(
    metrics = file.path(dirs$method_metrics, paste0(stem, "_metrics.csv")),
    details = file.path(dirs$method_details, paste0(stem, "_details.rds"))
  )
}

rep_checkpoint_paths <- function(dirs, rep_id) {
  stem <- sprintf("rep_%03d", as.integer(rep_id))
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
  metrics <- metrics[order(metrics$rep, metrics$method), , drop = FALSE]
  write.csv(metrics, file.path(output_dir, "per_run_metrics_partial.csv"), row.names = FALSE)
  keep <- intersect(
    c("task", "scenario", "rep", "method", "method_label", "K_input",
      "seed_method", "elapsed_seconds", "failed", "failure_message",
      "checkpoint_time"),
    colnames(metrics)
  )
  write.csv(metrics[, keep, drop = FALSE],
            file.path(dirs$root, "method_progress.csv"), row.names = FALSE)
  invisible(metrics)
}

make_failure_row <- function(rep_id, method, label, K_input, seed_design,
                             seed_latent, seed_counts, seed_method,
                             elapsed_seconds, failure_message) {
  data.frame(
    task = "PoissonNULL_DifferentUpstreamTools",
    scenario = "null",
    experiment_version = EXPERIMENT_VERSION,
    checkpoint_schema = CHECKPOINT_SCHEMA,
    wrapper_script = WRAPPER_SCRIPT,
    core_script = CORE_SCRIPT,
    simulator_script = SIMULATOR_SCRIPT,
    pvalue_method = PVALUE_METHOD,
    normal_n_initial = NORMAL_N_INITIAL,
    normal_n_refine = NORMAL_N_REFINE,
    rep = rep_id,
    method = method,
    observed_method = NA_character_,
    method_label = label,
    K_input = K_input,
    K_raw = NA_integer_,
    K_certified = NA_integer_,
    alpha = ALPHA,
    root_p = NA_real_,
    root_reject = NA_integer_,
    n_tested_splits = NA_integer_,
    n_certified_splits = NA_integer_,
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

make_success_row <- function(rep_id, method, label, K_input, seed_design,
                             seed_latent, seed_counts, seed_method, hssc) {
  nt <- hssc$node_table
  root_row <- nt[nt$node_id == hssc$observed_tree$root_id, , drop = FALSE]
  root_p <- if (nrow(root_row) == 1L) root_row$raw_p else NA_real_
  raw <- extract_raw_labels(hssc)
  cert <- extract_certified_labels(hssc, length(raw))
  data.frame(
    task = "PoissonNULL_DifferentUpstreamTools",
    scenario = "null",
    experiment_version = EXPERIMENT_VERSION,
    checkpoint_schema = CHECKPOINT_SCHEMA,
    wrapper_script = WRAPPER_SCRIPT,
    core_script = CORE_SCRIPT,
    simulator_script = SIMULATOR_SCRIPT,
    pvalue_method = PVALUE_METHOD,
    normal_n_initial = NORMAL_N_INITIAL,
    normal_n_refine = NORMAL_N_REFINE,
    rep = rep_id,
    method = method,
    observed_method = as.character(
      hssc$observed_tree$bayesspace$method %||% NA_character_
    )[1L],
    method_label = label,
    K_input = K_input,
    K_raw = safe_unique_n(raw),
    K_certified = safe_unique_n(cert[cert != 0L]),
    alpha = ALPHA,
    root_p = root_p,
    root_reject = as.integer(is.finite(root_p) && root_p <= ALPHA),
    n_tested_splits = sum(nt$tested, na.rm = TRUE),
    n_certified_splits = sum(nt$significant, na.rm = TRUE),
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
      K_true = safe_unique_n(sim$true_domain)
    ),
    error = if (!is.null(error)) conditionMessage(error) else NULL,
    checkpoint_time = row$checkpoint_time[1]
  )
}

# ============================================================
# HC-Wald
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
  pc <- stats::prcomp(X, center = TRUE, scale. = FALSE,
                       rank. = min(d_pca, ncol(X), nrow(X) - 1L))
  Z_all <- pc$x

  wald_rows <- vector("list", nrow(nt))
  sig_map   <- rep(FALSE, max(node_ids))
  p_map     <- rep(NA_real_, max(node_ids))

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
    lid <- row$left_child_id; rid <- row$right_child_id
    spots_L <- observed_tree$spot_indices[[lid]]
    spots_R <- observed_tree$spot_indices[[rid]]
    n_v <- length(spots_L) + length(spots_R)
    alpha_star <- alpha * (n_v - 1) / (n_total - 1)
    wp <- wald_node_pvalue(Z_all[spots_L, , drop = FALSE],
                           Z_all[spots_R, , drop = FALSE])
    is_sig <- !is.na(wp) && wp <= alpha_star
    p_map[nid]  <- wp
    sig_map[nid] <- is_sig
    wald_rows[[which(node_ids == nid)]] <- data.frame(
      node_id = nid, wald_p = wp, alpha_star = alpha_star,
      tested = TRUE, significant = is_sig, stringsAsFactors = FALSE)
    if (is_sig) queue <- c(queue, lid, rid)
  }
  for (i in seq_along(node_ids)) {
    if (is.null(wald_rows[[i]]))
      wald_rows[[i]] <- data.frame(node_id = node_ids[i], wald_p = NA_real_,
        alpha_star = NA_real_, tested = FALSE, significant = FALSE,
        stringsAsFactors = FALSE)
  }
  wald_table <- do.call(rbind, wald_rows)
  certified  <- build_wald_certified(observed_tree, sig_map, nrow(X))
  list(node_table = wald_table, certified = certified,
       root_p = p_map[observed_tree$root_id])
}

build_wald_certified <- function(observed_tree, sig_map, n) {
  nt <- observed_tree$node_table; out <- integer(n); cid <- 0L
  queue <- observed_tree$root_id
  while (length(queue) > 0L) {
    nid <- queue[1L]; queue <- queue[-1L]
    row <- nt[nt$node_id == nid, , drop = FALSE]
    if (isTRUE(row$is_leaf) || !isTRUE(sig_map[nid])) {
      cid <- cid + 1L
      out[observed_tree$spot_indices[[nid]]] <- cid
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

plot_scshc_tree <- function(tree, title = "scSHC Tree") {
  if (is.null(tree)) {
    plot.new(); text(0.5, 0.5, "scSHC unavailable", cex = 1.1, col = "grey40")
    return(invisible(NULL))
  }
  edges <- list(); node_labels <- list(); node_colors <- list()
  counter <- 0L
  walk <- function(node, parent_name = NULL) {
    counter <<- counter + 1L
    me <- as.character(counter)
    raw_name <- node$name
    node_labels[[me]] <<- raw_name
    is_cluster <- grepl("^Cluster", raw_name)
    pval_match <- regmatches(raw_name, regexpr("[0-9]+\\.?[0-9]*$", raw_name))
    p_val <- if (length(pval_match) == 1L) suppressWarnings(as.numeric(pval_match)) else NA_real_
    if (is_cluster) { node_colors[[me]] <<- "#BDBDBD"
    } else if (!is.na(p_val) && p_val < 0.05) { node_colors[[me]] <<- "#1B9E77"
    } else { node_colors[[me]] <<- "#D95F02" }
    if (!is.null(parent_name))
      edges[[length(edges) + 1L]] <<- data.frame(from = parent_name, to = me,
                                                   stringsAsFactors = FALSE)
    if (node$count > 1L) for (ch in node$children) walk(ch, me)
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
  short <- gsub("Node ([0-9]+): ", "N\\1\np=", labs)
  short <- gsub("Cluster ([0-9]+).*", "C\\1", short)
  igraph::plot.igraph(g, layout = lay,
    vertex.label = short, vertex.color = cols,
    vertex.size = 16, vertex.label.cex = 0.50,
    edge.arrow.mode = 0, main = title)
}

plot_first_rep_diagnostic <- function(sim, hssc, method, label, K_input, output_dir) {
  bs_labels_chr <- as.character(hssc$observed_tree$bayesspace$labels)
  bs_labels_int <- as.integer(factor(bs_labels_chr))
  hssc_cert <- extract_certified_labels(hssc, nrow(sim$coords))
  root_row <- hssc$node_table[hssc$node_table$node_id == hssc$observed_tree$root_id, ]
  hssc_root_p <- if (nrow(root_row) == 1L) root_row$raw_p else NA_real_

  png_path <- file.path(output_dir, sprintf("repviz_null_rep1_%s.png", safe_id(method)))
  grDevices::png(filename = png_path, width = 2400, height = 1600, res = 180)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(2, 2), mar = c(3, 3, 3, 1.5))

  plot_domain_map(sim$coords, sim$true_domain,
    main = "Reference Domains (no mean shift)")
  plot_domain_map(sim$coords, bs_labels_int,
    main = sprintf("%s Labels (K=%d)", label, as.integer(K_input)))

  plot_domain_map(sim$coords, hssc_cert,
    main = sprintf("HSSC Certified  (root p=%.3f)", hssc_root_p))
  plot_tree_with_pvals(hssc$observed_tree, hssc$node_table,
    p_col = "raw_p", title = "HSSC Tree + p-values")
  message(sprintf("  [viz] saved %s", png_path))
}

summarize_null <- function(per_run) {
  rows <- lapply(split(per_run, per_run$method_label), function(df) {
    ok <- is.na(df$failed) | !df$failed
    data.frame(
      method = df$method[1],
      method_label = df$method_label[1],
      K_input = df$K_input[1],
      alpha = df$alpha[1],
      n_attempted = nrow(df),
      n_tested = sum(ok),
      n_failed = sum(!ok),
      failure_rate = mean(!ok),
      type1_error = mean(df$n_certified_splits[ok] > 0, na.rm = TRUE),
      split_fpr = sum(df$n_certified_splits, na.rm = TRUE) /
        max(1, sum(df$n_tested_splits, na.rm = TRUE)),
      median_tested_splits = median(df$n_tested_splits, na.rm = TRUE),
      median_K_certified = median(df$K_certified, na.rm = TRUE),
      prob_K_certified_eq_1 = mean(df$K_certified == 1, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

make_null_summary_plots <- function(per_run, summary_df, output_dir) {
  method_levels <- unique(as.character(per_run$method_label))
  per_run$plot_group <- factor(as.character(per_run$method_label),
                               levels = method_levels)
  summary_df$plot_group <- factor(as.character(summary_df$method_label),
                                  levels = levels(per_run$plot_group))
  pal <- setNames(grDevices::hcl.colors(length(method_levels), "Set2"),
                  levels(per_run$plot_group))

  p_type1 <- ggplot(summary_df, aes(x = .data$plot_group, y = .data$type1_error,
                                    fill = .data$plot_group)) +
    geom_col(width = 0.65, alpha = 0.85) +
    geom_hline(aes(yintercept = alpha), linetype = "dashed",
               colour = "red", linewidth = 0.3) +
    scale_fill_manual(values = pal, guide = "none") +
    labs(x = NULL, y = "Type I error") +
    coord_cartesian(ylim = c(0, max(0.1, summary_df$type1_error,
                                    summary_df$alpha, na.rm = TRUE))) +
    theme_bw(base_size = 7)
  ggsave(file.path(output_dir, "fig_type1_error.pdf"), plot = p_type1,
         device = "pdf", width = 90, height = 55, units = "mm")

  qq_df <- do.call(rbind, lapply(split(per_run, per_run$method_label), function(df) {
    pvals <- df$root_p[is.finite(df$root_p)]
    if (length(pvals) == 0L) return(NULL)
    data.frame(group = as.character(df$method_label[1]),
               theoretical = stats::qunif(stats::ppoints(length(pvals))),
               empirical = sort(pvals),
               stringsAsFactors = FALSE)
  }))
  if (!is.null(qq_df) && nrow(qq_df) > 0L) {
    qq_df$group <- factor(qq_df$group, levels = method_levels)
    p_qq <- ggplot(qq_df, aes(.data$theoretical, .data$empirical,
                              colour = .data$group)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                  colour = "grey40", linewidth = 0.3) +
      geom_point(size = 0.7, alpha = 0.85) +
      scale_colour_manual(values = pal, guide = "none") +
      scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
      scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
      facet_wrap(~ group, nrow = 1) +
      labs(x = "Theoretical quantile (Uniform)", y = "Empirical root p-value") +
      theme_bw(base_size = 7)
    ggsave(file.path(output_dir, "fig_root_pvalue_qq.pdf"), plot = p_qq,
           device = "pdf", width = 135, height = 55, units = "mm")
  }
}

# ============================================================
# Main simulation loop
# ============================================================

dirs <- checkpoint_dirs(output_dir)
message(sprintf("[PoissonNULL+DifferentUpstreamTools] Output: %s", output_dir))
message(sprintf(
  "[PoissonNULL+DifferentUpstreamTools] reps=%d methods=%s K=%d pvalue=%s normal=%d/%d B=[%d,%d] resume=%s force_rerun=%s",
  N_DATA_NULL, paste(UPSTREAM_METHODS, collapse = ","), K_INPUT, PVALUE_METHOD,
  NORMAL_N_INITIAL, NORMAL_N_REFINE, B_MIN, B_MAX, RESUME, FORCE_RERUN))

message(sprintf("[PoissonNULL+DifferentUpstreamTools] lattice=%dx%d reps %d-%d",
                NX, NY, REP_START, REP_END))

for (rep_id in seq.int(REP_START, REP_END)) {
  seed_design <- SEED_BASE + rep_id
  seed_latent <- seed_design + 1L
  seed_counts <- seed_design + 3L
  rep_paths <- rep_checkpoint_paths(dirs, rep_id)

  sim <- if (RESUME && !FORCE_RERUN && file.exists(rep_paths$sim)) {
    readRDS(rep_paths$sim)
  } else {
    out <- simulate_null_data(
      nx = NX, ny = NY, p = P, q_signal = Q_SIGNAL, kernel = KERNEL,
      seed_design = seed_design, seed_latent = seed_latent,
      seed_counts = seed_counts)
    saveRDS(out, rep_paths$sim)
    out
  }

  for (method_i in seq_along(UPSTREAM_METHODS)) {
    method <- UPSTREAM_METHODS[method_i]
    label <- if (identical(method, "drsc")) "DR-SC" else method_label(method)
    K_input <- K_INPUT
    seed_method <- seed_design + 100L + as.integer(method_i)
    method_paths <- method_checkpoint_paths(dirs, rep_id, method)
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
        identical(as.character(checkpoint_row$experiment_version[1]), EXPERIMENT_VERSION) &&
        identical(as.integer(checkpoint_row$checkpoint_schema[1]), CHECKPOINT_SCHEMA) &&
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
          "[PoissonNULL+DifferentUpstreamTools] resume: rep=%d method=%s",
          rep_id,
          label
        ))
        next
      }
      message(sprintf(
        "[PoissonNULL+DifferentUpstreamTools] retry invalid checkpoint: rep=%d method=%s",
        rep_id,
        label
      ))
    }

    message(sprintf("[PoissonNULL+DifferentUpstreamTools] rep=%d/%d method=%s K=%d",
                    rep_id, N_DATA_NULL, label, K_input))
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
        verbose = FALSE, script_dir = SCRIPTS_DIR)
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
        rep_id = rep_id, method = method, label = label, K_input = K_input,
        seed_design = seed_design, seed_latent = seed_latent,
        seed_counts = seed_counts, seed_method = seed_method,
        elapsed_seconds = proc.time()[3] - method_t0,
        failure_message = conditionMessage(hssc)
      )
      detail <- method_detail(row, sim, error = hssc, method_args = method_args)
    } else {
      row <- make_success_row(
        rep_id = rep_id, method = method, label = label, K_input = K_input,
        seed_design = seed_design, seed_latent = seed_latent,
        seed_counts = seed_counts, seed_method = seed_method, hssc = hssc
      )
      detail <- method_detail(row, sim, hssc = hssc, method_args = method_args)
      if (rep_id == 1L) {
        plot_first_rep_diagnostic(sim, hssc, method, label, K_input, output_dir)
      }
    }
    row$dispatch_calls <- dispatch_calls

    write.csv(row, method_paths$metrics, row.names = FALSE)
    saveRDS(detail, method_paths$details)
    try(write_progress(output_dir, dirs), silent = TRUE)
  }

  rep_rows <- list()
  rep_details <- list()
  for (method in UPSTREAM_METHODS) {
    method_paths <- method_checkpoint_paths(dirs, rep_id, method)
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

if (!FULL_RANGE) {
  message(sprintf("[PoissonNULL+DifferentUpstreamTools] shard reps %d-%d done; summary skipped.",
                  REP_START, REP_END))
  quit(save = "no", status = 0L)
}

# ---- Summary ----
null_per_run <- read_metric_files(dirs$method_metrics)
if (is.null(null_per_run) || nrow(null_per_run) == 0L) {
  stop("No checkpointed NULL runs completed.")
}
null_per_run <- null_per_run[order(null_per_run$rep, null_per_run$method), , drop = FALSE]
expected_keys <- expand.grid(
  rep = seq_len(N_DATA_NULL),
  method = UPSTREAM_METHODS,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
actual_keys <- unique(null_per_run[c("rep", "method")])
if (nrow(actual_keys) != nrow(expected_keys) ||
    !setequal(
      do.call(paste, c(actual_keys, sep = "|")),
      do.call(paste, c(expected_keys, sep = "|"))
    )) {
  stop("Results are incomplete or contain methods outside the requested three-method grid.")
}
failed_rows <- !is.na(null_per_run$failed) & as.logical(null_per_run$failed)
if (any(failed_rows)) {
  stop(
    sum(failed_rows),
    " upstream-method runs failed. Failure rows were retained but are not type-I non-rejections."
  )
}
if (any(null_per_run$observed_method != null_per_run$method, na.rm = TRUE)) {
  stop("At least one successful run recorded the wrong observed upstream method.")
}
null_summary <- summarize_null(null_per_run)
write.csv(null_per_run, file.path(output_dir, "null_per_run_metrics.csv"), row.names = FALSE)
write.csv(null_summary, file.path(output_dir, "null_summary_by_method.csv"), row.names = FALSE)
make_null_summary_plots(null_per_run, null_summary, output_dir)
saveRDS(list(per_run = null_per_run, summary = null_summary,
             settings = list(K_INPUT = K_INPUT, UPSTREAM_METHODS = UPSTREAM_METHODS,
                             run_date = RUN_DATE,
                             experiment_version = EXPERIMENT_VERSION,
                             checkpoint_schema = CHECKPOINT_SCHEMA,
                             wrapper_script = WRAPPER_SCRIPT,
                             core_script = CORE_SCRIPT,
                             simulator_script = SIMULATOR_SCRIPT,
                             n_reps = N_DATA_NULL,
                             B_min = B_MIN, B_max = B_MAX,
                             pvalue_method = PVALUE_METHOD,
                             normal_n_initial = NORMAL_N_INITIAL,
                             normal_n_refine = NORMAL_N_REFINE,
                             alpha = ALPHA, resume = RESUME,
                             force_rerun = FORCE_RERUN)),
        file.path(output_dir, "null_results.rds"))

message("\n[PoissonNULL+DifferentUpstreamTools] Completed.")
print(null_summary)
