# 20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_NULL_p2000_wBaselineandWald.R
# NULL simulation at n=2000 (50x40): HSSC vs HC-Wald vs scSHC on Poisson
# log-normal data. HSSC & HC-Wald receive lognorm_cpm(C); scSHC receives raw
# counts C.

suppressPackageStartupMessages({
  library(ggplot2)
  library(igraph)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

invisible(utils::globalVariables(".data"))

# ---- User-configurable ----
env_flag <- function(name, default = FALSE) {
  val <- Sys.getenv(name, unset = if (default) "1" else "0")
  tolower(val) %in% c("1", "true", "yes", "y")
}

env_int <- function(name, default) {
  val <- Sys.getenv(name, unset = NA_character_)
  if (is.na(val) || !nzchar(val)) return(default)
  as.integer(val)
}

RUN_DATE    <- Sys.getenv("SPASIGCLUST_RUN_DATE", unset = "20260826")
EXPERIMENT_VERSION <- "v0.2.5.2"
WRAPPER_SCRIPT <- "spaSigClust_core_v0.2.5.2HC_wrapper.R"
CORE_SCRIPT <- "spaSigClust_core_v0.2.5.2.R"
SIMULATOR_SCRIPT <- "simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R"
SMOKE_TEST  <- env_flag("SPASIGCLUST_SMOKE", default = FALSE)
PANEL_SOURCE_ONLY <- env_flag("PANEL_SOURCE_ONLY", default = FALSE)
SEED_GLOBAL <- 1L
SEED_BASE   <- 240406L

NX       <- env_int("SPASIGCLUST_NX", 50L)
NY       <- env_int("SPASIGCLUST_NY", 40L)
P        <- env_int("SPASIGCLUST_P", 2000L)
Q_SIGNAL <- env_int("SPASIGCLUST_Q_SIGNAL", 200L)
KERNEL   <- "matern32"

N_DATA_NULL <- env_int("SPASIGCLUST_N_NULL_REPS", 100L)
if (PANEL_SOURCE_ONLY) N_DATA_NULL <- 1L

K0             <- 5L
ALPHA          <- 0.05
B_MIN          <- env_int("SPASIGCLUST_B_MIN", 10L)
B_MAX          <- env_int("SPASIGCLUST_B_MAX", 50L)
PVALUE_METHOD  <- "bootstrap"
NORMAL_N_INITIAL <- env_int("SPASIGCLUST_NORMAL_N_INITIAL", 10L)
NORMAL_N_REFINE  <- env_int("SPASIGCLUST_NORMAL_N_REFINE", 50L)
KNN_GRAPH      <- 6L
N_COMP_MIN     <- 0.05
TREE_PCA_DIMS    <- 15L
WALD_PCA_DIMS  <- 15L
MIN_NODE_SIZE  <- 20L
MIN_CHILD_SIZE <- 8L
CLUSTER_METHOD <- "kmeans"

if (SMOKE_TEST) {
  NX <- env_int("SPASIGCLUST_NX", 10L)
  NY <- env_int("SPASIGCLUST_NY", 10L)
  P <- env_int("SPASIGCLUST_P", 80L)
  Q_SIGNAL <- env_int("SPASIGCLUST_Q_SIGNAL", 8L)
  N_DATA_NULL <- env_int("SPASIGCLUST_N_NULL_REPS", 2L)
  B_MIN <- env_int("SPASIGCLUST_B_MIN", 2L)
  B_MAX <- env_int("SPASIGCLUST_B_MAX", 3L)
  NORMAL_N_INITIAL <- env_int("SPASIGCLUST_NORMAL_N_INITIAL", 2L)
  NORMAL_N_REFINE <- env_int("SPASIGCLUST_NORMAL_N_REFINE", 3L)
  message("[config] SPASIGCLUST_SMOKE=1: using a reduced smoke-test grid.")
}

output_tag <- if (SMOKE_TEST) {
  sprintf("%s_spaSigClustHC_PoissonNULL_n2000_p2000_wBaselineWald_smoke_v0.2.5.2", RUN_DATE)
} else {
  sprintf("%s_spaSigClustHC_PoissonNULL_n2000_p2000_wBaselineWald_v0.2.5.2", RUN_DATE)
}
output_dir <- file.path("../results", output_tag)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

source(SIMULATOR_SCRIPT)
source(WRAPPER_SCRIPT)
ensure_spasigclust_hc_dependencies(script_dir = ".")

have_scshc <- requireNamespace("scSHC", quietly = TRUE)
if (!have_scshc) warning("scSHC not installed -- baseline metrics will be NA.")

set.seed(SEED_GLOBAL)

message(sprintf("[config] run_date=%s nx=%d ny=%d p=%d q=%d reps=%d pvalue=%s normal=%d/%d B=[%d,%d]",
                RUN_DATE, NX, NY, P, Q_SIGNAL, N_DATA_NULL, PVALUE_METHOD,
                NORMAL_N_INITIAL, NORMAL_N_REFINE, B_MIN, B_MAX))

# ============================================================
# Helper functions (shared with ALT script)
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
  na_out <- list(certified = rep(NA_character_, n), root_p = NA_real_, tree = NULL)
  if (!have_scshc) return(na_out)
  data_mat  <- prepare_scshc_counts(C_raw)
  all_genes <- rownames(data_mat)
  result <- tryCatch(
    scSHC::testClusters(
      data = data_mat, cluster_ids = bs_labels_char,
      var.genes = all_genes, alpha = alpha,
      num_PCs = min(num_pcs, min(nrow(data_mat), ncol(data_mat)) - 1L),
      num_features = length(all_genes), parallel = FALSE, cores = 1L),
    error = function(e) { message("  [scSHC] error: ", conditionMessage(e)); NULL })
  if (is.null(result)) return(na_out)
  certified <- if (is.character(result[[1]]) && length(result[[1]]) == n)
    result[[1]] else rep(NA_character_, n)
  list(certified = certified, root_p = parse_scshc_node_pval(result[[2]]),
       tree = result[[2]])
}

build_certified_labels <- function(n, certified_regions) {
  out <- integer(n)
  for (i in seq_along(certified_regions))
    out[certified_regions[[i]]$spot_indices] <- i
  out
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

save_panel_source <- function(path, scenario, sim, bs_labels_int, hssc, hssc_cert,
                              wald, wald_cert, sc, sc_cert_int, metrics,
                              settings) {
  labels <- data.frame(
    x = sim$coords[, 1],
    y = -sim$coords[, 2],
    true_domain = rep(1L, nrow(sim$coords)),
    oversegmentation = as.integer(bs_labels_int),
    SpaSigClust = as.integer(hssc_cert),
    `HC-Wald` = as.integer(wald_cert),
    scSHC = as.integer(sc_cert_int),
    check.names = FALSE
  )
  saveRDS(
    list(
      source_format = "PoissonNULL panel source v1",
      scenario = scenario,
      labels = labels,
      hssc_tree = hssc$observed_tree,
      hssc_node_table = hssc$node_table,
      wald_node_table = if (!is.null(wald)) wald$node_table else NULL,
      scshc_tree = sc$tree,
      metrics = metrics,
      settings = settings
    ),
    path
  )
  message(sprintf("  [source] saved %s", path))
}

# ============================================================
# Main simulation loop
# ============================================================

rows <- vector("list", N_DATA_NULL)

for (rep_id in seq_len(N_DATA_NULL)) {
  seed_design <- SEED_BASE + rep_id
  seed_latent <- seed_design + 1L
  seed_method <- seed_design + 2L
  seed_counts <- seed_design + 3L

  sim <- simulate_null_data(
    nx = NX, ny = NY, p = P, q_signal = Q_SIGNAL, kernel = KERNEL,
    seed_design = seed_design, seed_latent = seed_latent,
    seed_counts = seed_counts)

  hssc <- tryCatch(
    spa_sigtest_multicluster(
      X = sim$X, coords = sim$coords, K0 = K0, B_min = B_MIN, B_max = B_MAX, alpha = ALPHA,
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
    error = function(e) { message("  [HSSC] error: ", e$message); NULL })

  if (is.null(hssc)) {
    rows[[rep_id]] <- data.frame(
      rep = rep_id,
      hssc_root_p = NA_real_, hssc_root_reject = NA_integer_,
      wald_root_p = NA_real_, wald_root_reject = NA_integer_,
      scshc_root_p = NA_real_, scshc_root_reject = NA_integer_,
      stringsAsFactors = FALSE)
    next
  }

  # HSSC root
  root_row      <- hssc$node_table[hssc$node_table$node_id == hssc$observed_tree$root_id, ]
  hssc_root_p   <- if (nrow(root_row) == 1L) root_row$raw_p else NA_real_
  hssc_root_rej <- as.integer(is.finite(hssc_root_p) && hssc_root_p <= ALPHA)

  # HC-Wald
  wald <- tryCatch(
    run_wald_on_tree(sim$X, hssc$observed_tree, alpha = ALPHA,
                     d_pca = WALD_PCA_DIMS, n_total = nrow(sim$X)),
    error = function(e) { message("  [Wald] error: ", e$message); NULL })
  wald_root_p   <- if (!is.null(wald)) wald$root_p else NA_real_
  wald_root_rej <- as.integer(!is.na(wald_root_p) && wald_root_p <= ALPHA)

  # scSHC
  bs_labels_chr  <- as.character(hssc$observed_tree$bayesspace$labels)
  sc             <- run_scshc_on_counts(sim$C_raw, bs_labels_chr,
                                        alpha = ALPHA, num_pcs = TREE_PCA_DIMS)
  scshc_root_p   <- sc$root_p
  scshc_root_rej <- as.integer(!is.na(scshc_root_p) && scshc_root_p < ALPHA)

  rows[[rep_id]] <- data.frame(
    rep               = rep_id,
    hssc_root_p       = hssc_root_p,
    hssc_root_reject  = hssc_root_rej,
    wald_root_p       = wald_root_p,
    wald_root_reject  = wald_root_rej,
    scshc_root_p      = scshc_root_p,
    scshc_root_reject = scshc_root_rej,
    stringsAsFactors = FALSE)

  # --- 8-panel visualization for first replicate ---
  if (rep_id == 1L) {
    bs_labels_int <- as.integer(factor(bs_labels_chr))
    hssc_cert     <- build_certified_labels(nrow(sim$coords), hssc$certified_regions)
    wald_cert     <- if (!is.null(wald)) wald$certified else rep(NA_integer_, nrow(sim$coords))
    sc_cert_int   <- if (anyNA(sc$certified)) rep(NA_integer_, nrow(sim$coords))
                     else as.integer(factor(sc$certified))
    source_path <- file.path(output_dir, "panel_source_null_rep1.rds")
    save_panel_source(
      path = source_path,
      scenario = "null",
      sim = sim,
      bs_labels_int = bs_labels_int,
      hssc = hssc,
      hssc_cert = hssc_cert,
      wald = wald,
      wald_cert = wald_cert,
      sc = sc,
      sc_cert_int = sc_cert_int,
      metrics = list(
        rep = rep_id,
        hssc_root_p = hssc_root_p,
        wald_root_p = wald_root_p,
        scshc_root_p = scshc_root_p
      ),
      settings = list(
        version = "v0.2.5.2",
        scenario = "NULL",
        P = P,
        Q_SIGNAL = Q_SIGNAL,
        KERNEL = KERNEL,
        alpha = ALPHA,
        K0 = K0,
        nx = NX,
        ny = NY,
        seed_design = seed_design,
        seed_latent = seed_latent,
        seed_method = seed_method,
        seed_counts = seed_counts
      )
    )
    if (PANEL_SOURCE_ONLY) {
      message("[source] PANEL_SOURCE_ONLY complete.")
      quit(save = "no", status = 0L)
    }

    png_path <- file.path(output_dir, "repviz_null_rep1.png")
    grDevices::png(filename = png_path, width = 2400, height = 3200, res = 180)
    graphics::par(mfrow = c(4, 2), mar = c(3, 3, 3, 1.5))

    # Row 1: ground truth + observed
    plot_domain_map(sim$coords, sim$true_domain,
      main = "Reference Domains (no mean shift)")
    plot_domain_map(sim$coords, bs_labels_int,
      main = sprintf("BayesSpace Labels (K0=%d)", K0))

    # Row 2: HSSC
    plot_domain_map(sim$coords, hssc_cert,
      main = sprintf("HSSC Certified  (root p=%.3f)", hssc_root_p))
    plot_tree_with_pvals(hssc$observed_tree, hssc$node_table,
      p_col = "raw_p", title = "HSSC Tree + p-values")

    # Row 3: HC-Wald
    if (anyNA(wald_cert)) {
      plot.new(); text(0.5, 0.5, "HC-Wald unavailable", cex = 1.1, col = "grey40")
      plot.new(); text(0.5, 0.5, "HC-Wald tree unavailable", cex = 1.1, col = "grey40")
    } else {
      plot_domain_map(sim$coords, wald_cert,
        main = sprintf("HC-Wald Certified  (root p=%.3f)", wald_root_p))
      plot_tree_with_pvals(hssc$observed_tree, wald$node_table,
        p_col = "wald_p", title = "HC-Wald Tree + p-values")
    }

    # Row 4: scSHC
    if (anyNA(sc_cert_int)) {
      plot.new(); text(0.5, 0.5, "scSHC unavailable", cex = 1.1, col = "grey40")
      plot.new(); text(0.5, 0.5, "scSHC tree unavailable", cex = 1.1, col = "grey40")
    } else {
      plot_domain_map(sim$coords, sc_cert_int,
        main = sprintf("scSHC Certified  (root p=%.3f)", scshc_root_p))
      plot_scshc_tree(sc$tree, title = "scSHC Tree + p-values")
    }

    grDevices::dev.off()
    message(sprintf("  [viz] saved %s", png_path))
  }
}

# ---- Summary ----
null_per_run <- do.call(rbind, rows)
null_per_run$run_date <- RUN_DATE
null_per_run$experiment_version <- EXPERIMENT_VERSION
null_per_run$wrapper_script <- WRAPPER_SCRIPT
null_per_run$core_script <- CORE_SCRIPT
null_per_run$simulator_script <- SIMULATOR_SCRIPT
null_per_run$pvalue_method <- PVALUE_METHOD
null_per_run$normal_n_initial <- NORMAL_N_INITIAL
null_per_run$normal_n_refine <- NORMAL_N_REFINE
write.csv(null_per_run, file.path(output_dir, "null_per_run_metrics.csv"), row.names = FALSE)

null_summary <- data.frame(
  N_reps                     = N_DATA_NULL,
  alpha                      = ALPHA,
  rej_rate_hssc              = mean(null_per_run$hssc_root_reject,  na.rm = TRUE),
  rej_rate_wald              = mean(null_per_run$wald_root_reject,  na.rm = TRUE),
  rej_rate_scshc             = mean(null_per_run$scshc_root_reject, na.rm = TRUE),
  mean_p_hssc                = mean(null_per_run$hssc_root_p,       na.rm = TRUE),
  mean_p_wald                = mean(null_per_run$wald_root_p,       na.rm = TRUE),
  mean_p_scshc               = mean(null_per_run$scshc_root_p,     na.rm = TRUE),
  median_p_hssc              = median(null_per_run$hssc_root_p,     na.rm = TRUE),
  median_p_wald              = median(null_per_run$wald_root_p,     na.rm = TRUE),
  median_p_scshc             = median(null_per_run$scshc_root_p,   na.rm = TRUE),
  stringsAsFactors = FALSE)
write.csv(null_summary, file.path(output_dir, "null_summary.csv"), row.names = FALSE)

# QQ plots
plot_root_qq <- function(pvals, title, outfile) {
  pvals <- pvals[is.finite(pvals)]
  if (length(pvals) <= 1L) return(invisible(NULL))
  qq_df <- data.frame(
    theoretical = stats::qunif(stats::ppoints(length(pvals))),
    empirical   = sort(pvals))
  p <- ggplot(qq_df, aes(x = .data$theoretical, y = .data$empirical)) +
    geom_point(alpha = 0.7, color = "steelblue") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
    labs(title = title, x = "Theoretical Uniform(0,1)", y = "Empirical p-values") +
    theme_minimal(base_size = 13)
  ggplot2::ggsave(outfile, plot = p, width = 8, height = 6, dpi = 300)
}

plot_root_qq(null_per_run$hssc_root_p,
  sprintf("QQ: HSSC [n=%d, rej=%.3f]", N_DATA_NULL, null_summary$rej_rate_hssc),
  file.path(output_dir, "root_pvalue_qqplot_hssc.png"))
plot_root_qq(null_per_run$wald_root_p,
  sprintf("QQ: HC-Wald [n=%d, rej=%.3f]", N_DATA_NULL, null_summary$rej_rate_wald),
  file.path(output_dir, "root_pvalue_qqplot_wald.png"))
plot_root_qq(null_per_run$scshc_root_p,
  sprintf("QQ: scSHC [n=%d, rej=%.3f]", N_DATA_NULL, null_summary$rej_rate_scshc),
  file.path(output_dir, "root_pvalue_qqplot_scshc.png"))

settings <- list(
  version = EXPERIMENT_VERSION,
  run_date = RUN_DATE,
  wrapper_script = WRAPPER_SCRIPT,
  core_script = CORE_SCRIPT,
  simulator_script = SIMULATOR_SCRIPT,
  scenario = if (exists("N_DATA_NULL", inherits = FALSE)) "NULL" else "ALT",
  P = P,
  Q_SIGNAL = Q_SIGNAL,
  KERNEL = KERNEL,
  alpha = ALPHA,
  B_min = B_MIN,
  B_max = B_MAX,
  pvalue_method = PVALUE_METHOD,
  normal_n_initial = NORMAL_N_INITIAL,
  normal_n_refine = NORMAL_N_REFINE,
  K0 = K0,
  K_TRUE = if (exists("K_TRUE", inherits = FALSE)) K_TRUE else NA_integer_,
  k_nn = KNN_GRAPH,
  n_comp_min = N_COMP_MIN,
  ci_pca_dims = TREE_PCA_DIMS,
  wald_pca_dims = WALD_PCA_DIMS,
  min_node_size = MIN_NODE_SIZE,
  min_child_size = MIN_CHILD_SIZE,
  cluster_method = CLUSTER_METHOD,
  n_reps = if (exists("N_DATA_NULL", inherits = FALSE)) N_DATA_NULL else N_DATA_ALT,
  nx = if (exists("NX", inherits = FALSE)) NX else NA_integer_,
  ny = if (exists("NY", inherits = FALSE)) NY else NA_integer_,
  delta_grid = if (exists("DELTA_GRID", inherits = FALSE)) DELTA_GRID else if (exists("DELTA", inherits = FALSE)) DELTA else NA_real_,
  n_grid = if (exists("N_GRID", inherits = FALSE)) N_GRID else NULL,
  n1_grid = if (exists("N1_GRID", inherits = FALSE)) N1_GRID else NULL
)
saveRDS(list(per_run = null_per_run, summary = null_summary, settings = settings),
        file.path(output_dir, "null_results.rds"))

message("\n[PoissonNULL+Wald+scSHC] Completed.")
print(null_summary)
