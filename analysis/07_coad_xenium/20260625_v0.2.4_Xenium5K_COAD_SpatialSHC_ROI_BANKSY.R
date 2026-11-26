# 20260625_v0.2.4_Xenium5K_COAD_SpatialSHC_ROI_BANKSY.R
# COAD Xenium 5K cell-level Spatial-SHC (BANKSY overseg + HSSC + scSHC baseline).

suppressPackageStartupMessages({
  library(jsonlite)
  library(reticulate)
  library(Matrix)
  library(igraph)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

.cli_args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag) {
  i <- which(.cli_args == flag)
  if (length(i) == 0L) return(NULL)
  if (i + 1L > length(.cli_args)) return(NULL)
  .cli_args[i + 1L]
}

DATE_CODE   <- format(Sys.Date(), "%Y%m%d")
today       <- DATE_CODE
SEED_GLOBAL <- 1L
K_OVERSEG   <- as.integer(get_arg("--K") %||% "15")
ALPHA       <- 0.05
B_MIN       <- 20L
B_MAX       <- 120L
P_VALUE_METHOD <- get_arg("--pvalue-method") %||% "bootstrap"
KNN_GRAPH   <- as.integer(get_arg("--knn") %||% "30")
N_COMP_MIN  <- as.numeric(get_arg("--ncomp-min") %||% "0.01")
N_HVG          <- 2000L
CI_PCA_DIMS    <- 20L   # BANKSY / scSHC / tree PCA dims (not HSSC feature space)
MIN_NODE_SIZE  <- 200L
MIN_CHILD_SIZE <- 100L
KERNEL      <- "matern32"
N_CORES     <- as.integer(get_arg("--cores") %||% "40")

CLUSTER_METHOD <- "banksy"
BANKSY_LAMBDA  <- 0.2
BANKSY_K_GEOM  <- 30L
BANKSY_NPCS    <- 20L

MIN_CELL_UMI       <- 20L
MIN_GENES_PER_CELL <- 10L
MIN_CELLS_PER_GENE <- 15L

SAMPLE_ID    <- "COAD_Xenium5K"
SCRIPT_DIR   <- "/home/guanao/Projects/spaSigClust/scripts"
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results")
DATA_XENIUM  <- file.path(PROJECT_ROOT, "data/spatch/coad_xenium/xenium")
H5AD_DEFAULT <- file.path(DATA_XENIUM, "transcriptome/transcriptome/adata.h5ad")
BOUNDARIES   <- file.path(DATA_XENIUM,
  "segmentation_mask/segmentation_mask/cell_boundaries.csv")
ROI_JSON     <- get_arg("--roi-json") %||% file.path(
  PROJECT_ROOT, "results", paste0(DATE_CODE, "_v0.2.4_coad_xenium"),
  "02_roi", "roi_box.json")
CELL2LOC_PY  <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"

source(file.path(SCRIPT_DIR, "spaSigClust_core_v0.2.4HC_wrapper.R"))
source(file.path(SCRIPT_DIR, "spaSigClust_core_v0.2.4HC_bayesspace_utils.R"))
ensure_spasigclust_hc_dependencies(script_dir = SCRIPT_DIR)

have_scshc <- requireNamespace("scSHC", quietly = TRUE)
if (!have_scshc) warning("scSHC not installed -- baseline will be NA.")
set.seed(SEED_GLOBAL)

OUTPUT_DIR <- file.path(RESULTS_ROOT,
  sprintf("%s_spaSigClustHC_Xenium5K_COAD_v0.2.4_SpatialSHC_ROI_BANKSY_K=%d",
          today, K_OVERSEG))
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
message(sprintf("[Xenium5K] OUTPUT_DIR = %s", OUTPUT_DIR))

lognorm_cpm <- function(C, scale = 1e4) {
  lib <- rowSums(C); lib[lib == 0] <- 1
  log1p(scale * sweep(C, 1, lib, "/"))
}

select_hvgs <- function(X_log, n_top = 2000L) {
  gene_mean <- colMeans(X_log)
  gene_var  <- apply(X_log, 2, var)
  ok <- is.finite(gene_mean) & is.finite(gene_var) & gene_var > 0
  if (sum(ok) < n_top) {
    return(order(gene_var, decreasing = TRUE)[seq_len(min(n_top, ncol(X_log)))])
  }
  fit <- tryCatch(stats::loess(log(gene_var[ok]) ~ gene_mean[ok],
                                span = 0.3, degree = 2),
                  error = function(e) NULL)
  if (is.null(fit)) {
    return(order(gene_var, decreasing = TRUE)[seq_len(n_top)])
  }
  trend <- rep(NA_real_, length(gene_var))
  trend[ok] <- exp(fitted(fit))
  bio_var <- gene_var - trend
  bio_var[is.na(bio_var)] <- -Inf
  order(bio_var, decreasing = TRUE)[seq_len(n_top)]
}

prepare_scshc_counts <- function(C_raw) {
  mat <- t(C_raw)
  rownames(mat) <- colnames(C_raw)
  colnames(mat) <- paste0("Cell", seq_len(ncol(mat)))
  mat
}

parse_scshc_node_pval <- function(node) {
  if (is.null(node)) return(NA_real_)
  m <- regmatches(node$name, regexpr("[0-9]+\\.?[0-9]*$", node$name))
  if (length(m) == 0L) return(NA_real_)
  suppressWarnings(as.numeric(m))
}

run_scshc_on_counts <- function(C_raw, labels_char, alpha, num_pcs) {
  n <- length(labels_char)
  na_out <- list(certified = rep(NA_character_, n), root_p = NA_real_, tree = NULL)
  if (!have_scshc) return(na_out)
  data_mat <- prepare_scshc_counts(C_raw)
  result <- tryCatch(
    scSHC::testClusters(
      data = data_mat,
      cluster_ids = labels_char,
      var.genes = rownames(data_mat),
      alpha = alpha,
      num_PCs = min(num_pcs, ncol(C_raw) - 1L, nrow(C_raw) - 1L),
      num_features = nrow(C_raw),
      parallel = FALSE, cores = 1L
    ),
    error = function(e) { message("  [scSHC] ", conditionMessage(e)); NULL }
  )
  if (is.null(result)) return(na_out)
  list(
    certified = if (length(result[[1]]) == n) result[[1]] else rep(NA_character_, n),
    root_p = parse_scshc_node_pval(result[[2]]),
    tree = result[[2]]
  )
}

build_certified_labels <- function(n, certified_regions) {
  out <- integer(n)
  for (i in seq_along(certified_regions))
    out[certified_regions[[i]]$spot_indices] <- i
  out
}

build_knn_adjacency <- function(coords, k) {
  n <- nrow(coords)
  k <- min(k, n - 1L)
  dmat <- as.matrix(dist(coords))
  adj <- matrix(0L, n, n)
  for (i in seq_len(n)) {
    o <- order(dmat[i, ])
    adj[i, o[2:(k + 1L)]] <- 1L
    adj[o[2:(k + 1L)], i] <- 1L
  }
  adj
}

plot_domain_map <- function(coords, labels, main, cex = 0.4) {
  labs_f <- factor(labels)
  u <- levels(labs_f)
  pal <- hcl.colors(max(3L, length(u)), "Set2")[seq_along(u)]
  plot(coords[, 1], -coords[, 2], col = pal[as.integer(labs_f)],
       pch = 16, cex = cex, asp = 1,
       xlab = "x", ylab = "-y", main = main)
}

plot_hssc_tree <- function(observed_tree, node_table_results, title = "HSSC") {
  nt <- observed_tree$node_table
  node_ids <- nt$node_id
  internal <- nt[!nt$is_leaf, , drop = FALSE]
  edges <- rbind(
    data.frame(from = internal$node_id, to = internal$left_child_id),
    data.frame(from = internal$node_id, to = internal$right_child_id)
  )
  g <- graph_from_data_frame(edges,
    vertices = data.frame(name = as.character(node_ids)), directed = TRUE)
  lay <- layout_as_tree(g, root = which(node_ids == observed_tree$root_id))
  p_map <- setNames(node_table_results$raw_p, node_table_results$node_id)
  sig_map <- setNames(node_table_results$significant, node_table_results$node_id)
  leaf_map <- setNames(nt$is_leaf, nt$node_id)
  v_lab <- vapply(node_ids, function(id) {
    p <- p_map[as.character(id)]
    if (!is.na(p)) sprintf("%d\np=%.3f", id, p) else sprintf("%d", id)
  }, character(1L))
  v_col <- vapply(node_ids, function(id) {
    sid <- as.character(id)
    if (isTRUE(leaf_map[sid])) return("#BDBDBD")
    if (isTRUE(sig_map[sid])) return("#1B9E77")
    "#D95F02"
  }, character(1L))
  plot.igraph(g, layout = lay, vertex.label = v_lab, vertex.color = v_col,
              vertex.size = 18, vertex.label.cex = 0.55,
              edge.arrow.mode = 0, main = title)
}

plot_scshc_tree_text <- function(tree, title = "scSHC") {
  if (is.null(tree)) {
    plot.new(); title(main = title); text(0.5, 0.5, "scSHC NA")
    return(invisible(NULL))
  }
  nodes_list <- list(); edges_list <- list(); counter <- 0L
  traverse <- function(node, parent_id = NA) {
    counter <<- counter + 1L
    my_id <- counter
    nodes_list[[my_id]] <<-
      list(id = my_id, name = node$name, is_leaf = node$isLeaf)
    if (!is.na(parent_id))
      edges_list[[length(edges_list) + 1L]] <<- c(parent_id, my_id)
    for (child in node$children) traverse(child, my_id)
  }
  traverse(tree)
  node_df <- data.frame(
    name    = vapply(nodes_list, function(x) as.character(x$id), character(1)),
    label   = vapply(nodes_list, function(x) x$name, character(1)),
    is_leaf = vapply(nodes_list, function(x) x$is_leaf, logical(1)),
    stringsAsFactors = FALSE)
  if (length(edges_list) > 0L) {
    edge_df <- data.frame(
      from = as.character(vapply(edges_list, `[`, integer(1), 1L)),
      to   = as.character(vapply(edges_list, `[`, integer(1), 2L)),
      stringsAsFactors = FALSE)
    g <- igraph::graph_from_data_frame(edge_df, vertices = node_df, directed = TRUE)
  } else {
    g <- igraph::graph_from_data_frame(
      data.frame(from = character(0), to = character(0)),
      vertices = node_df, directed = TRUE)
  }
  lay <- igraph::layout_as_tree(g, root = 1L)
  trailing <- ifelse(grepl(": ", node_df$label), sub(".*: ", "", node_df$label), NA_character_)
  p_num <- suppressWarnings(as.numeric(trailing))
  v_col <- ifelse(node_df$is_leaf, "#BDBDBD",
    ifelse(!is.na(p_num) & p_num < 0.05, "#1B9E77", "#D95F02"))
  v_lab <- vapply(seq_len(nrow(node_df)), function(i) {
    lab <- node_df$label[i]
    if (grepl("^Cluster", lab)) {
      return(paste0("C", sub("^Cluster ([0-9]+).*", "\\1", lab)))
    }
    nid <- sub("^Node ([0-9]+):.*", "\\1", lab)
    if (!is.na(p_num[i]))
      return(sprintf("N%s\np=%.3f", nid, p_num[i]))
    paste0("N", nid)
  }, character(1L))
  igraph::plot.igraph(g, layout = lay,
    vertex.label = v_lab, vertex.color = v_col,
    vertex.size = 20, vertex.label.cex = 0.45,
    edge.arrow.mode = 0, main = title)
  invisible(NULL)
}

# ---- load h5ad + ROI ----
H5AD_PATH <- get_arg("--h5ad") %||% H5AD_DEFAULT
if (!file.exists(H5AD_PATH)) stop("h5ad not found: ", H5AD_PATH)
if (!file.exists(ROI_JSON)) stop("Run 00_select_ROI first: ", ROI_JSON)
roi <- fromJSON(ROI_JSON)

Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
use_python(CELL2LOC_PY, required = TRUE)
ad_py <- import("anndata")
message("[Xenium5K] Reading h5ad ...")
adata <- ad_py$read_h5ad(H5AD_PATH)
obs <- py_to_r(adata$obs)
coords_all <- as.matrix(py_to_r(adata$obsm[["spatial"]]))
colnames(coords_all) <- c("x_pxl", "y_pxl")
cell_ids <- rownames(obs)

hq <- if ("high_quality" %in% colnames(obs))
  as.integer(obs$high_quality) == 1L else rep(TRUE, nrow(obs))

keep_idx <- which(
  hq &
  coords_all[, 1] >= roi$x_pxl_min & coords_all[, 1] <= roi$x_pxl_max &
  coords_all[, 2] >= roi$y_pxl_min & coords_all[, 2] <= roi$y_pxl_max
)
if (length(keep_idx) < MIN_NODE_SIZE)
  stop(sprintf("ROI has %d cells; need >= %d", length(keep_idx), MIN_NODE_SIZE))
message(sprintf("[Xenium5K] ROI cells: %d", length(keep_idx)))

py_run_string(paste(
  "import numpy as _np",
  "import scipy.sparse as _sp",
  "def _xenium_subset_csr(X, rows):",
  "    if not _sp.issparse(X): X = _sp.csr_matrix(X)",
  "    elif not _sp.isspmatrix_csr(X): X = X.tocsr()",
  "    Xs = X[rows, :]",
  "    return {'data': _np.asarray(Xs.data),",
  "            'indices': _np.asarray(Xs.indices, dtype=_np.int64),",
  "            'indptr': _np.asarray(Xs.indptr, dtype=_np.int64),",
  "            'shape': _np.asarray(Xs.shape, dtype=_np.int64)}",
  sep = "\n"))
csr <- py$`_xenium_subset_csr`(adata$X, np_array(as.integer(keep_idx - 1L)))
C_roi <- sparseMatrix(
  j = as.integer(py_to_r(csr$indices)) + 1L,
  p = as.integer(py_to_r(csr$indptr)),
  x = as.numeric(py_to_r(csr$data)),
  dims = as.integer(py_to_r(csr$shape)),
  index1 = TRUE
)
var_df <- py_to_r(adata$var)
gn <- if ("gene_name" %in% colnames(var_df)) as.character(var_df$gene_name) else rownames(var_df)
colnames(C_roi) <- make.unique(gn)
coords_roi <- coords_all[keep_idx, , drop = FALSE]
cell_ids_roi <- cell_ids[keep_idx]

cell_total <- Matrix::rowSums(C_roi)
cell_ngene <- Matrix::rowSums(C_roi > 0)
gene_ncell <- Matrix::colSums(C_roi > 0)
cell_keep <- cell_total >= MIN_CELL_UMI & cell_ngene >= MIN_GENES_PER_CELL
gene_keep <- gene_ncell >= MIN_CELLS_PER_GENE
C_qc <- C_roi[cell_keep, gene_keep, drop = FALSE]
coords_qc <- coords_roi[cell_keep, , drop = FALSE]
cell_ids_qc <- cell_ids_roi[cell_keep]
if (nrow(C_qc) < MIN_NODE_SIZE) stop("Too few cells after QC.")

message(sprintf("[Xenium5K] Post-QC: %d cells x %d genes", nrow(C_qc), ncol(C_qc)))

# graph diagnostics (kNN on centroids; HSSC uses same kNN internally)
adj_knn <- build_knn_adjacency(coords_qc, KNN_GRAPH)
g_knn <- graph_from_adjacency_matrix(adj_knn, mode = "undirected", diag = FALSE)
deg <- degree(g_knn)
comp <- components(g_knn)
graph_diag <- list(
  graph_type = "knn_centroid",
  k = KNN_GRAPH,
  n_nodes = nrow(coords_qc),
  n_edges = gsize(g_knn) / 2,
  degree_mean = mean(deg), degree_median = median(deg),
  n_components = comp$no,
  largest_component_frac = max(comp$csize) / nrow(coords_qc)
)
saveRDS(graph_diag, file.path(OUTPUT_DIR, "graph_diagnostics.rds"))
png(file.path(OUTPUT_DIR, "graph_roi.png"), 1200, 500, res = 120)
par(mfrow = c(1, 2))
hist(deg, breaks = 40, main = sprintf("kNN degree (k=%d)", KNN_GRAPH), xlab = "degree")
plot(comp$csize, log = "y", main = "Component sizes", xlab = "component", ylab = "size")
dev.off()

# Lognorm -> HVG -> z-score (same frozen representation as OV Visium HD)
C_dense <- as.matrix(C_qc)
X_log <- lognorm_cpm(C_dense)
hvg_idx <- select_hvgs(X_log, n_top = min(N_HVG, ncol(X_log)))
hvg_names <- colnames(X_log)[hvg_idx]
X_hvg <- X_log[, hvg_names, drop = FALSE]
X_scaled <- scale(X_hvg, center = TRUE, scale = TRUE)
X_scaled[is.na(X_scaled)] <- 0
C_raw_hvg <- C_dense[, hvg_names, drop = FALSE]

message(sprintf("[Xenium5K] HVG matrix: %d cells x %d genes (from %d post-QC genes)",
                nrow(X_scaled), ncol(X_scaled), ncol(C_dense)))

banksy_result <- run_banksy_labels(
  X = X_scaled, coords = coords_qc, q = K_OVERSEG,
  seed = SEED_GLOBAL, pca_dims = CI_PCA_DIMS,
  banksy_args = list(lambda = BANKSY_LAMBDA, k_geom = BANKSY_K_GEOM, npcs = BANKSY_NPCS),
  allow_fallback = TRUE
)
cl_labels <- banksy_result$labels
message(sprintf("[Xenium5K] BANKSY: %s (method=%s)",
                paste(table(cl_labels), collapse = "/"), banksy_result$method))

hssc <- tryCatch(
  spa_sigtest_multicluster(
    X = X_scaled, coords = coords_qc, K0 = K_OVERSEG,
    B_min = B_MIN, B_max = B_MAX, alpha = ALPHA,
    k_nn = KNN_GRAPH, n_comp_min = N_COMP_MIN, ci_pca_dims = CI_PCA_DIMS,
    min_node_size = MIN_NODE_SIZE, min_child_size = MIN_CHILD_SIZE,
    seed = SEED_GLOBAL, cluster_method = CLUSTER_METHOD,
    bayesspace_args = list(lambda = BANKSY_LAMBDA, k_geom = BANKSY_K_GEOM, npcs = BANKSY_NPCS),
    null_args = list(kernel = KERNEL, r_cap = 30L, strict = FALSE, allow_fallback = TRUE),
    verbose = TRUE, script_dir = SCRIPT_DIR, n_cores = N_CORES,
    pvalue_method = P_VALUE_METHOD
  ),
  error = function(e) { message("[Xenium5K] HSSC error: ", e$message); NULL }
)
if (is.null(hssc)) stop("HSSC failed.")

hssc_cert <- build_certified_labels(nrow(coords_qc), hssc$certified_regions)
n_hssc <- length(unique(hssc_cert[hssc_cert != 0L]))
hssc_root_p <- hssc$node_table$raw_p[hssc$node_table$node_id == hssc$observed_tree$root_id]
hssc_root_sig <- hssc$node_table$significant[hssc$node_table$node_id == hssc$observed_tree$root_id]
domain_sizes <- if (n_hssc > 0L) {
  tab <- table(hssc_cert[hssc_cert != 0L])
  paste(sprintf("D%s=%d", names(tab), tab), collapse = ", ")
} else "none"

sc <- run_scshc_on_counts(C_raw_hvg, as.character(cl_labels), ALPHA, CI_PCA_DIMS)
sc_cert <- if (anyNA(sc$certified)) rep(NA_integer_, nrow(coords_qc)) else as.integer(factor(sc$certified))

annot_qc <- if ("annotation" %in% colnames(obs))
  as.character(obs$annotation)[keep_idx[cell_keep]] else rep(NA, nrow(coords_qc))

cell_index <- data.frame(
  cell_idx_in_h5ad = keep_idx[cell_keep],
  cell_id = cell_ids_qc,
  x_pxl = coords_qc[, 1], y_pxl = coords_qc[, 2],
  annotation = annot_qc,
  banksy_label = as.integer(cl_labels),
  hssc_cert = as.integer(hssc_cert),
  scshc_cert = sc_cert,
  stringsAsFactors = FALSE
)

summary_df <- data.frame(
  sample_id = SAMPLE_ID, h5ad_path = H5AD_PATH, roi_json = ROI_JSON,
  n_cells_roi = length(keep_idx), n_cells_qc = nrow(coords_qc),
  n_genes_qc = ncol(C_qc), n_hvg = ncol(X_scaled),
  K_overseg = K_OVERSEG, clustering_method = banksy_result$method,
  n_hssc_certified = n_hssc, hssc_domain_sizes = domain_sizes,
  hssc_root_pval = hssc_root_p, hssc_root_significant = as.character(hssc_root_sig),
  graph_knn_k = KNN_GRAPH, graph_n_components = graph_diag$n_components,
  graph_largest_component_frac = graph_diag$largest_component_frac,
  seed_global = SEED_GLOBAL, stringsAsFactors = FALSE
)

write.csv(summary_df, file.path(OUTPUT_DIR, "coad_xenium5k_summary.csv"), row.names = FALSE)
write.csv(hssc$node_table, file.path(OUTPUT_DIR, "coad_xenium5k_hssc_node_table.csv"), row.names = FALSE)
write.csv(cell_index, file.path(OUTPUT_DIR, "coad_xenium5k_roi_cell_index.csv"), row.names = FALSE)

saveRDS(list(
  summary = summary_df, hssc = hssc, sc = sc,
  cl_labels = cl_labels, hssc_cert = hssc_cert, sc_cert = sc_cert,
  coords_qc = coords_qc, coords_all = coords_all, keep_idx = keep_idx,
  cell_keep = cell_keep, gene_keep = gene_keep,
  cell_index = cell_index, graph_diag = graph_diag,
  X_scaled = X_scaled, hvg_names = hvg_names,
  h5ad_path = H5AD_PATH, roi = roi,
  settings = list(K_OVERSEG = K_OVERSEG, ALPHA = ALPHA, KNN_GRAPH = KNN_GRAPH)
), file.path(OUTPUT_DIR, "coad_xenium5k_results.rds"))

png(file.path(OUTPUT_DIR, "coad_xenium5k_spatialshc.png"), 3200, 2000, res = 150)
par(mfrow = c(2, 3), mar = c(3, 3, 3, 1))
gt_col <- rep("grey90", nrow(coords_all))
gt_col[hq] <- "#67A9CF"
gt_col[keep_idx] <- "#D6604D"
plot(coords_all[, 1], -coords_all[, 2], col = gt_col, pch = 16, cex = 0.02,
     asp = 1, main = "Tissue + ROI")
rect(roi$x_pxl_min, -roi$y_pxl_max, roi$x_pxl_max, -roi$y_pxl_min, lwd = 2)
plot_domain_map(coords_qc, cl_labels, sprintf("BANKSY K=%d", K_OVERSEG))
plot_domain_map(coords_qc, hssc_cert, sprintf("HSSC (%d dom)", n_hssc))
plot_hssc_tree(hssc$observed_tree, hssc$node_table)
if (anyNA(sc_cert)) {
  plot.new(); text(0.5, 0.5, "scSHC NA")
} else {
  plot_domain_map(coords_qc, sc_cert, "scSHC")
}
plot_scshc_tree_text(sc$tree)
dev.off()

message("[Xenium5K] Done. Certified domains: ", domain_sizes)
