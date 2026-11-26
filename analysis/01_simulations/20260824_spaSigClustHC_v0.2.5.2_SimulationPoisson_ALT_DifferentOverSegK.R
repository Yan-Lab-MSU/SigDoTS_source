# 20260824_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_DifferentOverSegK.R
# April synthetic Poisson ALT benchmark over input oversegmentation K.

suppressPackageStartupMessages({
  library(ggplot2)
  library(igraph)
  library(Matrix)
  library(RANN)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ---- User-configurable ----
today       <- Sys.getenv("SPASIGCLUST_RUN_DATE", unset = "20260824")
EXPERIMENT_VERSION <- "v0.2.5.2"
WRAPPER_SCRIPT <- "spaSigClust_core_v0.2.5.2HC_wrapper.R"
CORE_SCRIPT <- "spaSigClust_core_v0.2.5.2.R"
SIMULATOR_SCRIPT <- "simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R"
SEED_GLOBAL <- 1L
SEED_BASE   <- 240406L

NX       <- 12L
NY       <- 12L
P        <- 2000L
Q_SIGNAL <- 300L
KERNEL   <- "matern32"

DELTA_GRID  <- c(1.3)
N_DATA_ALT  <- 10L

K_INPUT_GRID   <- c(4L, 6L, 9L, 12L, 18L)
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
CLUSTER_METHOD <- "kmeans"
RESUME          <- tolower(Sys.getenv("RESUME", "true")) %in% c("1", "true", "yes", "y")
FORCE_RERUN     <- tolower(Sys.getenv("FORCE_RERUN", "false")) %in% c("1", "true", "yes", "y")
SMOKE_TEST      <- tolower(Sys.getenv("SPASIGCLUST_SMOKE", "false")) %in%
  c("1", "true", "yes", "y")

if (SMOKE_TEST) {
  P <- 100L
  Q_SIGNAL <- 30L
  DELTA_GRID <- DELTA_GRID[1L]
  N_DATA_ALT <- 1L
  K_INPUT_GRID <- K_INPUT_GRID[1L]
  B_MIN <- 2L
  B_MAX <- 3L
  NORMAL_N_INITIAL <- 2L
  NORMAL_N_REFINE <- 3L
}
output_date <- if (SMOKE_TEST) paste0(today, "_smoke") else today

output_dir <- file.path("../results",
  sprintf("%s_spaSigClustHC_PoissonALT_p2000q300_DifferentOverSegK_%s",
          output_date, EXPERIMENT_VERSION))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

source(SIMULATOR_SCRIPT)
source(WRAPPER_SCRIPT)
ensure_spasigclust_hc_dependencies(script_dir = ".")
build_knn_graph <- get("build_knn_graph", mode = "function")
utils::globalVariables(".data")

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

method_checkpoint_paths <- function(dirs, delta, rep_id, K_input) {
  stem <- sprintf("delta_%s_rep_%03d_K%s", safe_id(delta), as.integer(rep_id),
                  safe_id(K_input))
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
  metrics <- metrics[order(metrics$delta, metrics$rep, metrics$K_input), , drop = FALSE]
  write.csv(metrics, file.path(output_dir, "per_run_metrics_partial.csv"), row.names = FALSE)
  keep <- intersect(
    c("task", "scenario", "delta", "rep", "K_input", "seed_method",
      "elapsed_seconds", "failed", "failure_message", "checkpoint_time"),
    colnames(metrics)
  )
  write.csv(metrics[, keep, drop = FALSE],
            file.path(dirs$root, "method_progress.csv"), row.names = FALSE)
  invisible(metrics)
}

make_failure_row <- function(delta, rep_id, K_input, K_true, seed_design,
                             seed_latent, seed_counts, seed_method,
                             elapsed_seconds, failure_message) {
  data.frame(
    task = "PoissonALT_DifferentOverSegK",
    scenario = "alt",
    experiment_version = EXPERIMENT_VERSION,
    wrapper_script = WRAPPER_SCRIPT,
    core_script = CORE_SCRIPT,
    simulator_script = SIMULATOR_SCRIPT,
    pvalue_method = PVALUE_METHOD,
    normal_n_initial = NORMAL_N_INITIAL,
    normal_n_refine = NORMAL_N_REFINE,
    delta = delta,
    rep = rep_id,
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

make_success_row <- function(delta, rep_id, K_input, seed_design, seed_latent,
                             seed_counts, seed_method, sim, hssc) {
  nt <- hssc$node_table
  root_row <- nt[nt$node_id == hssc$observed_tree$root_id, , drop = FALSE]
  root_p <- if (nrow(root_row) == 1L) root_row$raw_p else NA_real_
  raw <- extract_raw_labels(hssc)
  cert <- extract_certified_labels(hssc, nrow(sim$coords))
  braw <- boundary_metrics(sim$true_domain, raw, sim$coords, k_nn = KNN_GRAPH)
  bcert <- boundary_metrics(sim$true_domain, cert, sim$coords, k_nn = KNN_GRAPH)
  data.frame(
    task = "PoissonALT_DifferentOverSegK",
    scenario = "alt",
    experiment_version = EXPERIMENT_VERSION,
    wrapper_script = WRAPPER_SCRIPT,
    core_script = CORE_SCRIPT,
    simulator_script = SIMULATOR_SCRIPT,
    pvalue_method = PVALUE_METHOD,
    normal_n_initial = NORMAL_N_INITIAL,
    normal_n_refine = NORMAL_N_REFINE,
    delta = delta,
    rep = rep_id,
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

method_detail <- function(row, sim, hssc = NULL, error = NULL) {
  raw <- if (!is.null(hssc)) extract_raw_labels(hssc) else NULL
  cert <- if (!is.null(hssc)) extract_certified_labels(hssc, nrow(sim$coords)) else NULL
  list(
    row = row,
    provenance = list(
      experiment_version = EXPERIMENT_VERSION,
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

plot_first_rep_diagnostic <- function(sim, hssc, delta, K_input, output_dir) {
  bs_labels_chr <- as.character(hssc$observed_tree$bayesspace$labels)
  bs_labels_int <- as.integer(factor(bs_labels_chr))
  hssc_cert <- extract_certified_labels(hssc, nrow(sim$coords))
  ari_hssc <- adjusted_rand_index(sim$true_domain, hssc_cert)
  n_hssc <- safe_unique_n(hssc_cert[hssc_cert != 0L])

  tag <- gsub("\\.", "_", format(delta, nsmall = 2))
  png_path <- file.path(output_dir,
                        sprintf("repviz_delta_%s_K%d.png", tag, as.integer(K_input)))
  grDevices::png(filename = png_path, width = 2400, height = 1600, res = 180)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(2, 2), mar = c(3, 3, 3, 1.5))

  plot_domain_map(sim$coords, sim$true_domain,
    main = sprintf("True Domains (delta=%.2f)", delta))
  plot_domain_map(sim$coords, bs_labels_int,
    main = sprintf("k-means Labels (K=%d)", as.integer(K_input)))

  plot_domain_map(sim$coords, hssc_cert,
    main = sprintf("HSSC Certified  ARI=%.3f  K=%d", ari_hssc, n_hssc))
  plot_tree_with_pvals(hssc$observed_tree, hssc$node_table,
    p_col = "raw_p", title = "HSSC Tree + p-values")
  message(sprintf("  [viz] saved %s", png_path))
}

summarize_alt <- function(per_run) {
  rows <- lapply(split(per_run, per_run$K_input), function(df) {
    ok <- is.na(df$failed) | !df$failed
    data.frame(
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
        "delta_%s_rep_%03d_K%s_details.rds",
        safe_id(metric_row$delta),
        as.integer(metric_row$rep),
        safe_id(metric_row$K_input)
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
        " K_input ", metric_row$K_input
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
      "rep_%03d_K%s",
      as.integer(metric_row$rep),
      safe_id(metric_row$K_input)
    )
    audit_runs[[audit_key]] <- list(
      delta = metric_row$delta,
      rep = metric_row$rep,
      K_input = metric_row$K_input,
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

  successful <- is.na(per_run$failed) | !as.logical(per_run$failed)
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
  finite_probability <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0L) NA_real_ else mean(x)
  }
  oracle_summary <- do.call(rbind, lapply(summary_df$K_input, function(K_input) {
    values <- per_run[per_run$K_input == K_input, , drop = FALSE]
    data.frame(
      K_input = K_input,
      n_oracle_ready = sum(is.finite(values$ari_oracle)),
      mean_ari_oracle = finite_mean(values$ari_oracle),
      median_ari_oracle = finite_median(values$ari_oracle),
      median_K_oracle = finite_median(values$K_oracle),
      prob_K_oracle_eq_true = finite_probability(
        values$K_oracle == values$K_true
      ),
      prob_ari_oracle_eq_1 = finite_probability(
        abs(values$ari_oracle - 1) < 1e-12
      ),
      mean_oracle_gap_certified = finite_mean(values$oracle_gap_certified),
      median_oracle_gap_certified = finite_median(values$oracle_gap_certified),
      mean_oracle_gain_raw = finite_mean(values$oracle_gain_raw),
      stringsAsFactors = FALSE
    )
  }))
  summary_with_oracle <- merge(
    summary_df,
    oracle_summary,
    by = "K_input",
    all.x = TRUE,
    sort = FALSE
  )
  summary_with_oracle <- summary_with_oracle[
    match(summary_df$K_input, summary_with_oracle$K_input),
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
    file.path(output_dir, "alt_summary_by_K_input_with_oracle.csv"),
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

make_alt_summary_plots <- function(per_run, summary_df, output_dir) {
  per_run$plot_group <- factor(as.character(per_run$K_input),
                               levels = as.character(K_INPUT_GRID))
  summary_df$plot_group <- factor(as.character(summary_df$K_input),
                                  levels = levels(per_run$plot_group))
  pal <- setNames(grDevices::hcl.colors(length(K_INPUT_GRID), "Set2"),
                  levels(per_run$plot_group))

  ari_long <- rbind(
    data.frame(per_run[, c("rep", "K_input", "plot_group")],
               partition = "Raw", value = per_run$ari_raw,
               stringsAsFactors = FALSE),
    data.frame(per_run[, c("rep", "K_input", "plot_group")],
               partition = "Certified", value = per_run$ari_certified,
               stringsAsFactors = FALSE)
  )
  p_ari <- ggplot(ari_long, aes(x = .data$plot_group, y = .data$value,
                                fill = .data$partition, colour = .data$partition)) +
    geom_boxplot(width = 0.6, linewidth = 0.3, outlier.shape = NA, alpha = 0.35,
                 position = position_dodge(width = 0.7), na.rm = TRUE) +
    geom_point(size = 0.35, alpha = 0.65, position = position_jitterdodge(
      jitter.width = 0.08, dodge.width = 0.7), na.rm = TRUE) +
    scale_fill_manual(values = c(Raw = "#999999", Certified = "#1B9E77")) +
    scale_colour_manual(values = c(Raw = "#666666", Certified = "#1B9E77")) +
    labs(x = NULL, y = "ARI") +
    coord_cartesian(ylim = c(0, 1)) +
    theme_bw(base_size = 7)
  ggsave(file.path(output_dir, "fig_raw_certified_ari.pdf"), plot = p_ari,
         device = "pdf", width = 90, height = 60, units = "mm")

  p_k <- ggplot(per_run, aes(x = .data$plot_group, y = .data$K_certified,
                             fill = .data$plot_group)) +
    geom_boxplot(width = 0.6, linewidth = 0.3, outlier.shape = NA, alpha = 0.35,
                 na.rm = TRUE) +
    geom_jitter(width = 0.08, size = 0.4, alpha = 0.7, na.rm = TRUE) +
    geom_hline(aes(yintercept = .data$K_true), linetype = "dashed",
               colour = "red", linewidth = 0.3) +
    scale_fill_manual(values = pal, guide = "none") +
    labs(x = NULL, y = "Certified domains") +
    theme_bw(base_size = 7)
  ggsave(file.path(output_dir, "fig_certified_domain_number.pdf"), plot = p_k,
         device = "pdf", width = 90, height = 60, units = "mm")

  f1_long <- rbind(
    data.frame(per_run[, c("rep", "K_input", "plot_group")],
               partition = "Raw", value = per_run$boundary_f1_raw,
               stringsAsFactors = FALSE),
    data.frame(per_run[, c("rep", "K_input", "plot_group")],
               partition = "Certified", value = per_run$boundary_f1_certified,
               stringsAsFactors = FALSE)
  )
  p_f1 <- ggplot(f1_long, aes(x = .data$plot_group, y = .data$value,
                              fill = .data$partition, colour = .data$partition)) +
    geom_boxplot(width = 0.6, linewidth = 0.3, outlier.shape = NA, alpha = 0.35,
                 position = position_dodge(width = 0.7), na.rm = TRUE) +
    geom_point(size = 0.35, alpha = 0.65, position = position_jitterdodge(
      jitter.width = 0.08, dodge.width = 0.7), na.rm = TRUE) +
    scale_fill_manual(values = c(Raw = "#999999", Certified = "#1B9E77")) +
    scale_colour_manual(values = c(Raw = "#666666", Certified = "#1B9E77")) +
    labs(x = NULL, y = "Boundary F1") +
    coord_cartesian(ylim = c(0, 1)) +
    theme_bw(base_size = 7)
  ggsave(file.path(output_dir, "fig_raw_certified_boundary_f1.pdf"), plot = p_f1,
         device = "pdf", width = 90, height = 60, units = "mm")
}

# ============================================================
# Main simulation loop
# ============================================================

dirs <- checkpoint_dirs(output_dir)
message(sprintf("[PoissonALT+DifferentOverSegK] Output: %s", output_dir))
message(sprintf(
  "[PoissonALT+DifferentOverSegK] reps=%d K=%s pvalue=%s normal=%d/%d B=[%d,%d] resume=%s force_rerun=%s",
  N_DATA_ALT, paste(K_INPUT_GRID, collapse = ","), PVALUE_METHOD,
  NORMAL_N_INITIAL, NORMAL_N_REFINE, B_MIN, B_MAX, RESUME, FORCE_RERUN))

for (delta in DELTA_GRID) {
  message(sprintf("\n[PoissonALT+DifferentOverSegK] delta=%.2f", delta))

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
        seed_counts = seed_counts)
      saveRDS(out, rep_paths$sim)
      out
    }

    for (K_input in K_INPUT_GRID) {
      seed_method <- seed_design + 100L + as.integer(K_input)
      method_paths <- method_checkpoint_paths(dirs, delta, rep_id, K_input)
      checkpoint_exists <- file.exists(method_paths$metrics) &&
        file.exists(method_paths$details)
      if (RESUME && !FORCE_RERUN && checkpoint_exists) {
        message(sprintf("[PoissonALT+DifferentOverSegK] resume: delta=%.2f rep=%d K=%d",
                        delta, rep_id, K_input))
        next
      }

      message(sprintf("[PoissonALT+DifferentOverSegK] delta=%.2f rep=%d/%d K=%d",
                      delta, rep_id, N_DATA_ALT, K_input))
      method_t0 <- proc.time()[3]
      hssc <- tryCatch(
        spa_sigtest_multicluster(
          X = sim$X, coords = sim$coords, K0 = K_input,
          B_min = B_MIN, B_max = B_MAX, alpha = ALPHA,
          k_nn = KNN_GRAPH, n_comp_min = N_COMP_MIN, ci_pca_dims = TREE_PCA_DIMS,
          min_node_size = MIN_NODE_SIZE, min_child_size = MIN_CHILD_SIZE,
          seed = seed_method, cluster_method = CLUSTER_METHOD,
          pvalue_method = PVALUE_METHOD,
          normal_n_initial = NORMAL_N_INITIAL,
          normal_n_refine = NORMAL_N_REFINE,
          bayesspace_args = list(),
          null_args = list(kernel = KERNEL, r_cap = 30L,
                           strict = FALSE, allow_fallback = TRUE),
          verbose = FALSE, script_dir = "."),
        error = function(e) e)

      if (inherits(hssc, "error")) {
        row <- make_failure_row(
          delta = delta, rep_id = rep_id, K_input = K_input,
          K_true = safe_unique_n(sim$true_domain),
          seed_design = seed_design, seed_latent = seed_latent,
          seed_counts = seed_counts, seed_method = seed_method,
          elapsed_seconds = proc.time()[3] - method_t0,
          failure_message = conditionMessage(hssc)
        )
        detail <- method_detail(row, sim, error = hssc)
      } else {
        row <- make_success_row(
          delta = delta, rep_id = rep_id, K_input = K_input,
          seed_design = seed_design, seed_latent = seed_latent,
          seed_counts = seed_counts, seed_method = seed_method,
          sim = sim, hssc = hssc
        )
        detail <- method_detail(row, sim, hssc = hssc)
        if (rep_id == 1L) {
          plot_first_rep_diagnostic(sim, hssc, delta, K_input, output_dir)
        }
      }

      write.csv(row, method_paths$metrics, row.names = FALSE)
      saveRDS(detail, method_paths$details)
      write_progress(output_dir, dirs)
    }

    rep_rows <- list()
    rep_details <- list()
    for (K_input in K_INPUT_GRID) {
      method_paths <- method_checkpoint_paths(dirs, delta, rep_id, K_input)
      if (file.exists(method_paths$metrics)) {
        rep_rows[[as.character(K_input)]] <- read.csv(method_paths$metrics,
                                                      stringsAsFactors = FALSE)
      }
      if (file.exists(method_paths$details)) {
        rep_details[[as.character(K_input)]] <- readRDS(method_paths$details)
      }
    }
    if (length(rep_rows) == length(K_INPUT_GRID)) {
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
      write.csv(per_delta[order(per_delta$rep, per_delta$K_input), , drop = FALSE],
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
per_run <- per_run[order(per_run$delta, per_run$rep, per_run$K_input), , drop = FALSE]
write.csv(per_run, file.path(output_dir, "alt_per_run_metrics.csv"), row.names = FALSE)
alt_summary <- summarize_alt(per_run)
write.csv(alt_summary, file.path(output_dir, "alt_summary_by_K_input.csv"), row.names = FALSE)
write.csv(alt_summary, file.path(output_dir, "alt_summary_by_delta.csv"), row.names = FALSE)
oracle_outputs <- add_oracle_metrics(per_run, alt_summary, output_dir)
make_alt_summary_plots(per_run, alt_summary, output_dir)
saveRDS(list(per_run = per_run,
             per_run_with_oracle = oracle_outputs$per_run,
             summary = alt_summary,
             summary_with_oracle = oracle_outputs$summary,
             settings = list(K_INPUT_GRID = K_INPUT_GRID, n_reps = N_DATA_ALT,
                             run_date = today,
                             experiment_version = EXPERIMENT_VERSION,
                             wrapper_script = WRAPPER_SCRIPT,
                             core_script = CORE_SCRIPT,
                             simulator_script = SIMULATOR_SCRIPT,
                             deltas = DELTA_GRID, B_min = B_MIN, B_max = B_MAX,
                             pvalue_method = PVALUE_METHOD,
                             normal_n_initial = NORMAL_N_INITIAL,
                             normal_n_refine = NORMAL_N_REFINE,
                             alpha = ALPHA,
                             resume = RESUME, force_rerun = FORCE_RERUN)),
        file.path(output_dir, "alt_results.rds"))

message("\n[PoissonALT+DifferentOverSegK] Completed.")
print(alt_summary)
