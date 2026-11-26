# 20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_p2000_wBaselineandWald_UnevenSize.R
# ALT simulation with uneven domain sizes at large n: D2 and D3 are fixed at
# 640 spots each (16 columns x 40 rows), while D1 is grown leftward across 6
# settings. The intermediate n1=18 setting is a 50x40 grid (n=2000).
# HSSC vs HC-Wald vs scSHC on Poisson log-normal data.
# HSSC & HC-Wald receive lognorm_cpm(C); scSHC receives raw counts C.

suppressPackageStartupMessages({
  library(ggplot2)
  library(igraph)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ---- User-configurable ----
today       <- Sys.getenv("RESULT_DATE", unset = "20260826")
EXPERIMENT_VERSION <- "v0.2.5.2"
WRAPPER_SCRIPT <- "spaSigClust_core_v0.2.5.2HC_wrapper.R"
CORE_SCRIPT <- "spaSigClust_core_v0.2.5.2.R"
SIMULATOR_SCRIPT <- "simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R"
SEED_GLOBAL <- 1L
SEED_BASE   <- 240406L
PANEL_SOURCE_ONLY <- identical(Sys.getenv("PANEL_SOURCE_ONLY", unset = "0"), "1")

# Uneven-size sweep: D1 has n1 columns; D2 and D3 each have N_COLS_OTHER columns.
# NX = n1 + 2 * N_COLS_OTHER per setting; NY is constant.
# Intermediate n1=18 yields NX=50, n=2000 (matches the even-size 50x40 grid).
N1_GRID      <- c(6L, 12L, 18L, 24L, 30L, 36L)
if (PANEL_SOURCE_ONLY) {
  N1_GRID <- as.integer(Sys.getenv("PANEL_SOURCE_N1", unset = "36"))
}
N_COLS_OTHER <- 16L
NY           <- 40L
DX           <- 1 / 49   # physical spot spacing (matches 50-col unit interval)
P            <- 2000L
Q_SIGNAL     <- 200L
KERNEL       <- "matern32"

DELTA       <- 1.3
N_DATA_ALT  <- 40L
if (PANEL_SOURCE_ONLY) N_DATA_ALT <- 1L

K0             <- 5L
ALPHA          <- 0.05
B_MIN          <- 10L
B_MAX          <- 50L
PVALUE_METHOD  <- "bootstrap"
NORMAL_N_INITIAL <- 10L
NORMAL_N_REFINE  <- 50L
KNN_GRAPH      <- 6L
N_COMP_MIN     <- 0.05
TREE_PCA_DIMS    <- 15L
WALD_PCA_DIMS  <- 15L
MIN_NODE_SIZE  <- 20L
MIN_CHILD_SIZE <- 8L
CLUSTER_METHOD <- "kmeans"
SMOKE_TEST      <- tolower(Sys.getenv("SPASIGCLUST_SMOKE", "false")) %in%
  c("1", "true", "yes", "y")

if (SMOKE_TEST) {
  P <- 100L
  Q_SIGNAL <- 30L
  N1_GRID <- N1_GRID[1L]
  NY <- 12L
  N_DATA_ALT <- 1L
  B_MIN <- 2L
  B_MAX <- 3L
  NORMAL_N_INITIAL <- 2L
  NORMAL_N_REFINE <- 3L
}
output_date <- if (SMOKE_TEST) paste0(today, "_smoke") else today
output_dir <- file.path("../results",
  sprintf("%s_spaSigClustHC_PoissonALT_n2000_p2000q200_wBaselineWald_UnevenSize_v0.2.5.2",
          output_date))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

source(SIMULATOR_SCRIPT)
source(WRAPPER_SCRIPT)
ensure_spasigclust_hc_dependencies(script_dir = ".")
median_5nn_lengthscale <- get("median_5nn_lengthscale", mode = "function")
random_spiked_feature_cov <- get("random_spiked_feature_cov", mode = "function")
sample_latent_MN <- get("sample_latent_MN", mode = "function")
pick_features_random <- get("pick_features_random", mode = "function")

# ============================================================
# Build a design with uneven D1 size.
# D2 and D3 always get n_cols_other columns (fixed spot count); D1 gets n1_d1.
# Physical spacing `dx` keeps D2/D3 geometry identical across settings.
# Returns a design compatible with simulate_alt_data(design = ...).
# ============================================================
build_design_uneven <- function(n1_d1, n_cols_other = 16L, ny = 40L, dx = 1 / 49,
                                p, q_signal, kernel,
                                seed_design, seed_latent) {
  nx <- n1_d1 + 2L * n_cols_other
  coords <- as.matrix(expand.grid(
    x = seq(0, (nx - 1L) * dx, length.out = nx),
    y = seq(0, (ny - 1L) * dx, length.out = ny)))
  x_unique <- sort(unique(coords[, 1]))
  col_idx  <- match(coords[, 1], x_unique)
  true_domain <- integer(nrow(coords))
  true_domain[col_idx <= n1_d1]                                   <- 1L
  true_domain[col_idx >  n1_d1 & col_idx <= n1_d1 + n_cols_other] <- 2L
  true_domain[col_idx >  n1_d1 + n_cols_other]                    <- 3L

  set.seed(seed_design)
  ell0 <- median_5nn_lengthscale(coords, k = 5L)
  sp   <- random_spiked_feature_cov(
    p = p, r_spikes = min(20L, max(2L, floor(p / 8L))),
    spike_var = 1.8, sigma2 = 0.7, seed = seed_design)
  sim0 <- sample_latent_MN(
    coords = coords, ell_s = ell0, kernel = kernel,
    mu = rep(0, p), U_f = sp$U_f, d_r = sp$d_r, sigma2 = sp$sigma2,
    seed = seed_latent)
  G <- pick_features_random(p = p, q = q_signal, seed = seed_design)
  list(coords = coords, ell0 = ell0, sim0 = sim0, G = G,
       p = p, q_signal = q_signal, kernel = kernel,
       true_domain = true_domain,
       root_structure = "((1,2),3)",
       domain_layout = sprintf("uneven_n1=%d", n1_d1))
}

have_scshc <- requireNamespace("scSHC", quietly = TRUE)
if (!have_scshc) warning("scSHC not installed -- baseline metrics will be NA.")

set.seed(SEED_GLOBAL)

message(sprintf("[config] p=%d q=%d pvalue=%s normal=%d/%d B=[%d,%d]",
                P, Q_SIGNAL, PVALUE_METHOD, NORMAL_N_INITIAL, NORMAL_N_REFINE,
                B_MIN, B_MAX))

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

save_panel_source <- function(path, scenario, sim, bs_labels_int, hssc, hssc_cert,
                              wald, wald_cert, sc, sc_cert_int, metrics,
                              settings) {
  labels <- data.frame(
    x = sim$coords[, 1],
    y = -sim$coords[, 2],
    true_domain = as.integer(sim$true_domain),
    oversegmentation = as.integer(bs_labels_int),
    SpaSigClust = as.integer(hssc_cert),
    `HC-Wald` = as.integer(wald_cert),
    scSHC = as.integer(sc_cert_int),
    check.names = FALSE
  )
  saveRDS(
    list(
      source_format = "PoissonALT panel source v1",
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

rows  <- list()
row_i <- 1L

for (n1 in N1_GRID) {
  nx_iter      <- n1 + 2L * N_COLS_OTHER
  n_spots_iter <- nx_iter * NY
  d1_spots     <- n1 * NY
  message(sprintf(
    "\n[PoissonALT+Wald+scSHC | UnevenSize] n1=%d  (NX=%d, total=%d spots, D1=%d spots)",
    n1, nx_iter, n_spots_iter, d1_spots))

  for (rep_id in seq_len(N_DATA_ALT)) {
    seed_design <- SEED_BASE + 10000L * n1 + rep_id
    seed_latent <- seed_design + 1L
    seed_method <- seed_design + 2L
    seed_counts <- seed_design + 3L

    design <- build_design_uneven(
      n1_d1 = n1, n_cols_other = N_COLS_OTHER, ny = NY, dx = DX,
      p = P, q_signal = Q_SIGNAL, kernel = KERNEL,
      seed_design = seed_design, seed_latent = seed_latent)

    sim <- simulate_alt_data(
      design = design, delta = DELTA, seed_counts = seed_counts)

    # --- HSSC ---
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
      rows[[row_i]] <- data.frame(
        n1_d1 = n1, delta = DELTA, rep = rep_id,
        ari_observed = NA_real_,
        ari_hssc_certified = NA_real_, ari_wald_certified = NA_real_,
        ari_scshc_certified = NA_real_,
        n_hssc_certified = NA_integer_, n_wald_certified = NA_integer_,
        n_scshc_certified = NA_integer_, n_true = NA_integer_,
        match_true_k_hssc = NA_integer_, match_true_k_wald = NA_integer_,
        match_true_k_scshc = NA_integer_,
        stringsAsFactors = FALSE)
      row_i <- row_i + 1L; next
    }

    bs_labels_chr <- as.character(hssc$observed_tree$bayesspace$labels)
    bs_labels_int <- as.integer(factor(bs_labels_chr))
    hssc_cert     <- build_certified_labels(nrow(sim$coords), hssc$certified_regions)

    # --- HC-Wald: same tree, Wald test at each node ---
    wald <- tryCatch(
      run_wald_on_tree(sim$X, hssc$observed_tree, alpha = ALPHA,
                       d_pca = WALD_PCA_DIMS, n_total = nrow(sim$X)),
      error = function(e) { message("  [Wald] error: ", e$message); NULL })
    wald_cert <- if (!is.null(wald)) wald$certified else rep(NA_integer_, nrow(sim$coords))

    # --- scSHC: raw counts ---
    sc <- run_scshc_on_counts(sim$C_raw, bs_labels_chr,
                              alpha = ALPHA, num_pcs = TREE_PCA_DIMS)
    sc_cert_int <- if (anyNA(sc$certified)) rep(NA_integer_, nrow(sim$coords))
                   else as.integer(factor(sc$certified))

    n_true   <- length(unique(sim$true_domain))
    ari_obs  <- adjusted_rand_index(sim$true_domain, bs_labels_int)
    ari_hssc <- adjusted_rand_index(sim$true_domain, hssc_cert)
    ari_wald <- if (anyNA(wald_cert)) NA_real_
                else adjusted_rand_index(sim$true_domain, wald_cert)
    ari_sc   <- if (anyNA(sc_cert_int)) NA_real_
                else adjusted_rand_index(sim$true_domain, sc_cert_int)
    n_hssc <- length(unique(hssc_cert[hssc_cert != 0L]))
    n_wald <- if (anyNA(wald_cert)) NA_integer_ else length(unique(wald_cert[wald_cert != 0L]))
    n_sc   <- if (anyNA(sc_cert_int)) NA_integer_ else length(unique(sc_cert_int))

    rows[[row_i]] <- data.frame(
      n1_d1 = n1, delta = DELTA, rep = rep_id,
      ari_observed        = ari_obs,
      ari_hssc_certified  = ari_hssc,
      ari_wald_certified  = ari_wald,
      ari_scshc_certified = ari_sc,
      n_hssc_certified    = n_hssc,
      n_wald_certified    = n_wald,
      n_scshc_certified   = n_sc,
      n_true              = n_true,
      match_true_k_hssc   = as.integer(n_hssc == n_true),
      match_true_k_wald   = as.integer(!is.na(n_wald) && n_wald == n_true),
      match_true_k_scshc  = as.integer(!is.na(n_sc) && n_sc == n_true),
      stringsAsFactors = FALSE)
    row_i <- row_i + 1L

    # --- 8-panel (4x2) visualization for first replicate ---
    if (rep_id == 1L) {
      tag      <- sprintf("n1_%02d", n1)
      source_path <- file.path(output_dir, sprintf("panel_source_%s.rds", tag))
      save_panel_source(
        path = source_path,
        scenario = "unevenSize",
        sim = sim,
        bs_labels_int = bs_labels_int,
        hssc = hssc,
        hssc_cert = hssc_cert,
        wald = wald,
        wald_cert = wald_cert,
        sc = sc,
        sc_cert_int = sc_cert_int,
        metrics = data.frame(
          method = c("Observed", "SpaSigClust", "HC-Wald", "scSHC"),
          ari = c(ari_obs, ari_hssc, ari_wald, ari_sc),
          certified_k = c(K0, n_hssc, n_wald, n_sc),
          stringsAsFactors = FALSE
        ),
        settings = list(
          n1_d1 = n1, nx = nx_iter, ny = NY, delta = DELTA, rep = rep_id,
          p = P, q_signal = Q_SIGNAL, K0 = K0, alpha = ALPHA,
          seed_design = seed_design, seed_method = seed_method,
          seed_counts = seed_counts
        )
      )
      if (PANEL_SOURCE_ONLY) {
        message("[source] PANEL_SOURCE_ONLY complete.")
        quit(save = "no", status = 0L)
      }
      png_path <- file.path(output_dir, sprintf("repviz_%s.png", tag))
      grDevices::png(filename = png_path, width = 2400, height = 3200, res = 180)
      graphics::par(mfrow = c(4, 2), mar = c(3, 3, 3, 1.5))

      # Row 1: ground truth + observed
      plot_domain_map(sim$coords, sim$true_domain,
        main = sprintf("True Domains (n1=%d, NX=%d, delta=%.2f)",
                       n1, nx_iter, DELTA))
      plot_domain_map(sim$coords, bs_labels_int,
        main = sprintf("BayesSpace Labels (K0=%d)", K0))

      # Row 2: HSSC
      plot_domain_map(sim$coords, hssc_cert,
        main = sprintf("HSSC Certified  ARI=%.3f  K=%d", ari_hssc, n_hssc))
      plot_tree_with_pvals(hssc$observed_tree, hssc$node_table,
        p_col = "raw_p", title = "HSSC Tree + p-values")

      # Row 3: HC-Wald
      if (anyNA(wald_cert)) {
        plot.new(); text(0.5, 0.5, "HC-Wald unavailable", cex = 1.1, col = "grey40")
        plot.new(); text(0.5, 0.5, "HC-Wald tree unavailable", cex = 1.1, col = "grey40")
      } else {
        plot_domain_map(sim$coords, wald_cert,
          main = sprintf("HC-Wald Certified  ARI=%.3f  K=%d", ari_wald, n_wald))
        plot_tree_with_pvals(hssc$observed_tree, wald$node_table,
          p_col = "wald_p", title = "HC-Wald Tree + p-values")
      }

      # Row 4: scSHC
      if (anyNA(sc_cert_int)) {
        plot.new(); text(0.5, 0.5, "scSHC unavailable", cex = 1.1, col = "grey40")
        plot.new(); text(0.5, 0.5, "scSHC tree unavailable", cex = 1.1, col = "grey40")
      } else {
        plot_domain_map(sim$coords, sc_cert_int,
          main = sprintf("scSHC Certified  ARI=%.3f  K=%d", ari_sc, n_sc))
        plot_scshc_tree(sc$tree, title = "scSHC Tree + p-values")
      }

      grDevices::dev.off()
      message(sprintf("  [viz] saved %s", png_path))
    }
  }

  n1_rows <- Filter(function(z) isTRUE(z$n1_d1 == n1), rows)
  if (length(n1_rows) > 0L) {
    tag <- sprintf("n1_%02d", n1)
    write.csv(do.call(rbind, n1_rows),
      file.path(output_dir, sprintf("alt_per_run_metrics_%s.csv", tag)),
      row.names = FALSE)
  }
}

# ---- Summary ----
per_run <- do.call(rbind, rows)
per_run$run_date <- today
per_run$experiment_version <- EXPERIMENT_VERSION
per_run$wrapper_script <- WRAPPER_SCRIPT
per_run$core_script <- CORE_SCRIPT
per_run$simulator_script <- SIMULATOR_SCRIPT
per_run$pvalue_method <- PVALUE_METHOD
per_run$normal_n_initial <- NORMAL_N_INITIAL
per_run$normal_n_refine <- NORMAL_N_REFINE
write.csv(per_run, file.path(output_dir, "alt_per_run_metrics.csv"), row.names = FALSE)

alt_summary <- do.call(rbind, lapply(split(per_run, per_run$n1_d1), function(df) {
  data.frame(
    n1_d1                              = unique(df$n1_d1),
    nx                                 = unique(df$n1_d1) + 2L * N_COLS_OTHER,
    d1_spots                           = unique(df$n1_d1) * NY,
    total_spots                        = (unique(df$n1_d1) + 2L * N_COLS_OTHER) * NY,
    delta                              = unique(df$delta),
    reps_hssc_k_eq_true                = sum(df$match_true_k_hssc,   na.rm = TRUE),
    reps_wald_k_eq_true                = sum(df$match_true_k_wald,   na.rm = TRUE),
    reps_scshc_k_eq_true               = sum(df$match_true_k_scshc,  na.rm = TRUE),
    mean_n_hssc                        = mean(df$n_hssc_certified,    na.rm = TRUE),
    mean_n_wald                        = mean(df$n_wald_certified,    na.rm = TRUE),
    mean_n_scshc                       = mean(df$n_scshc_certified,   na.rm = TRUE),
    mean_ari_observed                  = mean(df$ari_observed,        na.rm = TRUE),
    mean_ari_hssc                      = mean(df$ari_hssc_certified,  na.rm = TRUE),
    mean_ari_wald                      = mean(df$ari_wald_certified,  na.rm = TRUE),
    mean_ari_scshc                     = mean(df$ari_scshc_certified, na.rm = TRUE),
    n_reps                             = nrow(df),
    stringsAsFactors = FALSE)
}))

write.csv(alt_summary, file.path(output_dir, "alt_summary_by_n1.csv"), row.names = FALSE)
settings <- list(
  version = EXPERIMENT_VERSION,
  run_date = today,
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
saveRDS(list(per_run = per_run, summary = alt_summary, settings = settings),
        file.path(output_dir, "alt_results.rds"))

message("\n[PoissonALT+Wald+scSHC | UnevenSize] Completed.")
print(alt_summary)
