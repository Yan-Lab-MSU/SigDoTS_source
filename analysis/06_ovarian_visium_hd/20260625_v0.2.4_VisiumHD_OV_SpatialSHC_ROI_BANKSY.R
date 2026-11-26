# 20260625_v0.2.4_VisiumHD_OV_SpatialSHC_ROI_BANKSY.R
# spaSigClust v0.2.4 OV Visium HD 8 um demonstration.
#
# This is the OV analogue of
#   scripts/20260427_v0.2.3.2_DLPFC_Task3_Discovery_LAYER6_BANKSY.R
# but applied to a single ovarian cancer Visium HD section restricted to one
# heterogeneous ROI (selected by
#   scripts/20260625_v0.2.4_VisiumHD_OV_00_select_ROI.R).
#
# Workflow
# --------
#   1. Locate the SPATCH OV 8 um bin h5ad in data/spatch/ov_hd_ffpe/visium_hd/.
#   2. Subset to the ROI bounding box stored in
#      results/{DATE_CODE}_v0.2.4_ov_hd_ffpe/02_roi/roi_box.json.
#   3. QC: drop bins with low total counts, drop genes detected in too few bins.
#   4. Lognorm CPM -> top N_HVG HVGs (residual-of-variance ranking).
#   5. BANKSY K=K_OVERSEG over-segmentation.
#   6. HSSC = spa_sigtest_multicluster(...) using BANKSY at every node.
#   7. scSHC baseline on the same BANKSY labels.
#   8. Save per-section summary CSV / RDS / HSSC node table + 6-panel PNG.
#
# Outputs
# -------
#   results/{DATE_CODE}_spaSigClustHC_VisiumHD_OV_v0.2.4_SpatialSHC_ROI_BANKSY_K=15/
#     ov_visiumhd_summary.csv
#     ov_visiumhd_hssc_node_table.csv
#     ov_visiumhd_results.rds
#     ov_visiumhd_spatialshc.png
#
# Usage
# -----
#   Rscript scripts/20260625_v0.2.4_VisiumHD_OV_SpatialSHC_ROI_BANKSY.R \
#     [--h5ad <path>] [--roi-json <path>] [--K <int>]

suppressPackageStartupMessages({
  library(jsonlite)
  library(reticulate)
  library(Matrix)
  library(igraph)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# -- CLI --
.cli_args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag) {
  i <- which(.cli_args == flag)
  if (length(i) == 0L) return(NULL)
  if (i + 1L > length(.cli_args)) return(NULL)
  .cli_args[i + 1L]
}

# ---- User-configurable ----
today       <- format(Sys.Date(), "%Y%m%d")
SEED_GLOBAL <- 1L

N_HVG          <- 2000L
K_OVERSEG_DEFAULT <- 15L
K_OVERSEG_ARG  <- get_arg("--K")
K_OVERSEG      <- if (is.null(K_OVERSEG_ARG)) K_OVERSEG_DEFAULT else as.integer(K_OVERSEG_ARG)
ALPHA          <- 0.05
B_MIN          <- 20L
B_MAX          <- 120L
P_VALUE_METHOD <- get_arg("--pvalue-method") %||% "bootstrap"
KNN_GRAPH_DEFAULT <- 30
KNN_GRAPH_ARG  <- get_arg("--knn")
KNN_GRAPH      <- if (is.null(KNN_GRAPH_ARG)) KNN_GRAPH_DEFAULT else as.integer(KNN_GRAPH_ARG)
N_COMP_MIN_DEFAULT <- 0.01
N_COMP_MIN_ARG  <- get_arg("--ncomp-min")
N_COMP_MIN      <- if (is.null(N_COMP_MIN_ARG)) N_COMP_MIN_DEFAULT else as.numeric(N_COMP_MIN_ARG)
CI_PCA_DIMS    <- 20L
MIN_NODE_SIZE  <- 40L
MIN_CHILD_SIZE <- 20L
KERNEL         <- "matern32"
N_CORES        <- 40L

CLUSTER_METHOD <- "banksy"
BANKSY_LAMBDA  <- 0.2
BANKSY_K_GEOM  <- 18L
BANKSY_NPCS    <- 20L

# QC thresholds for 8 um bins (fixed and documented in the summary CSV).
MIN_BIN_UMI       <- 100L
MIN_GENES_PER_BIN <- 50L
MIN_BINS_PER_GENE <- 10L

SAMPLE_ID  <- "OV_VisiumHD_FFPE"
SCRIPT_DIR <- "/home/guanao/Projects/spaSigClust/scripts"
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results")
ROI_JSON_CANDIDATES <- c(
  file.path(RESULTS_ROOT, paste0(today, "_v0.2.4_ov_hd_ffpe"),
            "02_roi", "roi_box.json"),
  file.path(RESULTS_ROOT, "20260625_v0.2.4_ov_hd_ffpe",
            "02_roi", "roi_box.json"),
  file.path(RESULTS_ROOT, "20260525_v0.1.0_ov_hd_ffpe",
            "02_roi", "roi_box.json")
)
locate_roi_json <- function(arg = NULL) {
  if (!is.null(arg)) return(arg)
  hit <- ROI_JSON_CANDIDATES[file.exists(ROI_JSON_CANDIDATES)]
  if (length(hit) > 0L) return(hit[1L])
  ROI_JSON_CANDIDATES[1L]
}

ARG_H5AD     <- get_arg("--h5ad")
ARG_ROI_JSON <- get_arg("--roi-json")
ROI_JSON     <- locate_roi_json(ARG_ROI_JSON)

CELL2LOC_PY <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"

source(file.path(SCRIPT_DIR, "spaSigClust_core_v0.2.4HC_wrapper.R"))
ensure_spasigclust_hc_dependencies(script_dir = SCRIPT_DIR)

have_scshc <- requireNamespace("scSHC", quietly = TRUE)
if (!have_scshc) warning("scSHC not installed -- scSHC baseline will be NA.")

set.seed(SEED_GLOBAL)

OUTPUT_DIR <- file.path(RESULTS_ROOT,
  sprintf("%s_spaSigClustHC_VisiumHD_OV_v0.2.4_SpatialSHC_ROI_BANKSY_K=%d",
          today, K_OVERSEG))
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

message(sprintf("[OV-HD] OUTPUT_DIR = %s", OUTPUT_DIR))

# ============================================================
# Helper functions (mirror the DLPFC Task3 helpers)
# ============================================================

lognorm_cpm <- function(C, scale = 1e4) {
  lib <- rowSums(C)
  lib[lib == 0] <- 1
  log1p(scale * sweep(C, 1, lib, "/"))
}

# Per-gene biological variance on the log-normalized matrix.  This is a
# lightweight substitute for scran::modelGeneVar that does not require a
# SpatialExperiment object.  We rank by variance with a mean-trend correction
# (negative residual = highly variable gene).
select_hvgs <- function(X_log, n_top = 2000L) {
  gene_mean <- colMeans(X_log)
  gene_var  <- apply(X_log, 2, var)
  ok <- is.finite(gene_mean) & is.finite(gene_var) & gene_var > 0
  if (sum(ok) < n_top) {
    return(order(gene_var, decreasing = TRUE)[seq_len(min(n_top, ncol(X_log)))])
  }
  # Loess trend on (mean, log-variance).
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
      data         = data_mat,
      cluster_ids  = bs_labels_char,
      var.genes    = all_genes,
      alpha        = alpha,
      num_PCs      = min(num_pcs, min(nrow(data_mat), ncol(data_mat)) - 1L),
      num_features = length(all_genes),
      parallel     = FALSE,
      cores        = 1L
    ),
    error = function(e) {
      message("  [scSHC] testClusters error: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(result)) return(na_out)
  certified <- if (is.character(result[[1]]) && length(result[[1]]) == n)
    result[[1]] else rep(NA_character_, n)
  root_p <- parse_scshc_node_pval(result[[2]])
  list(certified = certified, root_p = root_p, tree = result[[2]])
}

build_certified_labels <- function(n, certified_regions) {
  out <- integer(n)
  for (i in seq_along(certified_regions))
    out[certified_regions[[i]]$spot_indices] <- i
  out
}

plot_domain_map <- function(coords, labels, main, palette = NULL, cex = 1.2,
                            y_flip = TRUE) {
  labs_f <- factor(labels)
  u    <- levels(labs_f)
  if (is.null(palette))
    palette <- grDevices::hcl.colors(max(3L, length(u)), "Set2")[seq_along(u)]
  col_map <- setNames(palette, u)
  yy <- if (y_flip) -coords[, 2] else coords[, 2]
  plot(coords[, 1], yy,
       col = col_map[as.character(labs_f)], pch = 16, cex = cex,
       asp = 1, xlab = "x (pixel)", ylab = ifelse(y_flip, "-y (pixel)", "y (pixel)"),
       main = main)
  legend("topright", legend = u, col = palette[seq_along(u)],
         pch = 16, bty = "n", cex = 0.7, pt.cex = 1.4)
}

plot_hssc_tree <- function(observed_tree, node_table_results,
                           title = "HSSC Tree + p-values") {
  nt       <- observed_tree$node_table
  node_ids <- nt$node_id
  internal <- nt[!nt$is_leaf, , drop = FALSE]
  edges <- rbind(
    data.frame(from = internal$node_id, to = internal$left_child_id),
    data.frame(from = internal$node_id, to = internal$right_child_id)
  )
  g <- igraph::graph_from_data_frame(
    d = edges, vertices = data.frame(name = as.character(node_ids)),
    directed = TRUE)
  lay     <- igraph::layout_as_tree(g, root = which(node_ids == observed_tree$root_id))
  p_map   <- setNames(node_table_results$raw_p,       node_table_results$node_id)
  sig_map <- setNames(node_table_results$significant, node_table_results$node_id)
  leaf_map <- setNames(nt$is_leaf,                    nt$node_id)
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
    vertex.size = 18, vertex.label.cex = 0.58,
    edge.arrow.mode = 0, main = title)
}

plot_scshc_tree_text <- function(tree, title = "scSHC Tree") {
  if (is.null(tree)) {
    plot.new()
    title(main = title, line = -1.5, cex.main = 0.9)
    text(0.5, 0.5, "scSHC unavailable", cex = 1.1, col = "grey40")
    return(invisible(NULL))
  }
  nodes_list <- list(); edges_list <- list(); counter <- 0L
  traverse <- function(node, parent_id = NA) {
    counter <<- counter + 1L; my_id <- counter
    nodes_list[[my_id]] <<- list(id = my_id, name = node$name, is_leaf = node$isLeaf)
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
  if (length(edges_list) > 0) {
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
  lay <- igraph::layout_as_tree(g, root = 1)
  v_col <- ifelse(node_df$is_leaf, "#BDBDBD", "#1B9E77")
  v_lab <- gsub("^Node ",    "N", node_df$label)
  v_lab <- gsub("^Cluster ", "C", v_lab)
  igraph::plot.igraph(g, layout = lay,
    vertex.label = v_lab, vertex.color = v_col,
    vertex.size = 22, vertex.label.cex = 0.65,
    edge.arrow.mode = 0, main = title)
}

# ============================================================
# 1. Locate the h5ad + load ROI subset (counts, coords, gene IDs)
# ============================================================
DATA_VISIUM <- file.path(PROJECT_ROOT, "data", "spatch", "ov_hd_ffpe", "visium_hd")

locate_h5ad <- function(arg) {
  if (!is.null(arg)) {
    if (!file.exists(arg)) stop(sprintf("--h5ad %s not found.", arg))
    return(normalizePath(arg))
  }
  candidates <- list.files(DATA_VISIUM, pattern = "\\.h5ad$",
                           recursive = TRUE, full.names = TRUE)
  if (length(candidates) == 0L)
    stop(sprintf("No .h5ad under %s.  Run the downloader first.", DATA_VISIUM))
  preferred <- candidates[grepl("(?:^|[^0-9])(8um|008um|8\\.0um)",
                                basename(candidates), ignore.case = TRUE)]
  if (length(preferred) > 0L) candidates <- preferred
  normalizePath(candidates[1])
}

H5AD_PATH <- locate_h5ad(ARG_H5AD)
message(sprintf("[OV-HD] h5ad: %s", H5AD_PATH))

if (!file.exists(ROI_JSON))
  stop(sprintf("ROI JSON not found: %s.  Run the ROI selector first.", ROI_JSON))

roi <- jsonlite::fromJSON(ROI_JSON)
message(sprintf("[OV-HD] ROI box [x=(%.0f,%.0f), y=(%.0f,%.0f)] (source: %s)",
                roi$x_pxl_min, roi$x_pxl_max, roi$y_pxl_min, roi$y_pxl_max,
                roi$source))

# Reticulate / anndata.
Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
reticulate::use_python(CELL2LOC_PY, required = TRUE)
ad_py <- reticulate::import("anndata")
np_py <- reticulate::import("numpy")
sp_py <- reticulate::import("scipy.sparse")

message("[OV-HD] Reading h5ad ...")
adata <- ad_py$read_h5ad(H5AD_PATH)
obs <- reticulate::py_to_r(adata$obs)

# Coordinates: same fallback as the ROI script (iterate obsm.keys() because
# reticulate's names() returns char(0) on AnnData's AxisArrays).
obsm_keys <- tryCatch(unlist(reticulate::iterate(adata$obsm$keys())),
                       error = function(e) character(0))
if ("spatial" %in% obsm_keys) {
  coords_all <- as.matrix(reticulate::py_to_r(adata$obsm[["spatial"]]))
} else if (all(c("pxl_col_in_fullres", "pxl_row_in_fullres") %in% colnames(obs))) {
  coords_all <- cbind(as.numeric(obs$pxl_col_in_fullres),
                      as.numeric(obs$pxl_row_in_fullres))
} else if (all(c("array_col", "array_row") %in% colnames(obs))) {
  coords_all <- cbind(as.numeric(obs$array_col), as.numeric(obs$array_row))
} else {
  stop(sprintf("No usable spatial coordinates found (obsm keys: %s).",
               paste(obsm_keys, collapse = ",")))
}
colnames(coords_all) <- c("x_pxl", "y_pxl")

# in_tissue (10x convention) if present.
in_tissue_all <- if ("in_tissue" %in% colnames(obs))
  as.integer(obs$in_tissue) else rep(1L, nrow(coords_all))

# ROI mask (must be on in-tissue bins only).
keep_idx <- which(
  in_tissue_all == 1L &
  coords_all[, "x_pxl"] >= roi$x_pxl_min &
  coords_all[, "x_pxl"] <= roi$x_pxl_max &
  coords_all[, "y_pxl"] >= roi$y_pxl_min &
  coords_all[, "y_pxl"] <= roi$y_pxl_max
)
if (length(keep_idx) < MIN_NODE_SIZE)
  stop(sprintf("ROI contains only %d bins; need >= %d.",
               length(keep_idx), MIN_NODE_SIZE))
message(sprintf("[OV-HD] ROI bins (in-tissue): %d / %d total",
                length(keep_idx), nrow(coords_all)))

# Read the count matrix.  AnnData stores X as (obs, var) = (bins, genes).
# reticulate's S4 dispatch confuses scipy.sparse with R's Matrix, so do the
# row-subset in Python and return the CSR components.
reticulate::py_run_string(paste(
  "import numpy as _np",
  "import scipy.sparse as _sp",
  "def _ov_subset_csr(X, rows):",
  "    if not _sp.issparse(X):",
  "        X = _sp.csr_matrix(X)",
  "    elif not _sp.isspmatrix_csr(X):",
  "        X = X.tocsr()",
  "    Xs = X[rows, :]",
  "    return {",
  "        'data':    _np.asarray(Xs.data),",
  "        'indices': _np.asarray(Xs.indices, dtype=_np.int64),",
  "        'indptr':  _np.asarray(Xs.indptr,  dtype=_np.int64),",
  "        'shape':   _np.asarray(Xs.shape,   dtype=_np.int64),",
  "    }",
  sep = "\n"))
.py_main <- reticulate::py
csr_parts <- .py_main$`_ov_subset_csr`(adata$X,
  reticulate::np_array(as.integer(keep_idx - 1L)))

roi_data    <- as.numeric(reticulate::py_to_r(csr_parts[["data"]]))
roi_indices <- as.integer(reticulate::py_to_r(csr_parts[["indices"]]))
roi_indptr  <- as.integer(reticulate::py_to_r(csr_parts[["indptr"]]))
roi_shape   <- as.integer(reticulate::py_to_r(csr_parts[["shape"]]))

# CSR with shape (n_bins_roi, n_genes).  Convert to dgCMatrix (CSC).
C_roi_csr <- Matrix::sparseMatrix(
  j = roi_indices + 1L,
  p = roi_indptr,
  x = roi_data,
  dims = c(roi_shape[1], roi_shape[2]),
  index1 = TRUE
)
C_roi_csr <- as(C_roi_csr, "CsparseMatrix")
# Gene names from var.
var_df <- reticulate::py_to_r(adata$var)
gene_names <- if ("gene_name" %in% colnames(var_df))
  as.character(var_df$gene_name) else rownames(var_df)
colnames(C_roi_csr) <- make.unique(gene_names)

coords_roi <- coords_all[keep_idx, , drop = FALSE]

message(sprintf("[OV-HD] ROI count matrix: %d bins x %d genes",
                nrow(C_roi_csr), ncol(C_roi_csr)))

# ============================================================
# 2. QC: drop low-quality bins + sparsely detected genes
# ============================================================
bin_total <- Matrix::rowSums(C_roi_csr)
bin_ngene <- Matrix::rowSums(C_roi_csr > 0)
gene_nbin <- Matrix::colSums(C_roi_csr > 0)

bin_keep  <- bin_total >= MIN_BIN_UMI & bin_ngene >= MIN_GENES_PER_BIN
gene_keep <- gene_nbin >= MIN_BINS_PER_GENE

C_qc <- C_roi_csr[bin_keep, gene_keep, drop = FALSE]
coords_qc <- coords_roi[bin_keep, , drop = FALSE]

message(sprintf("[OV-HD] After QC: %d bins x %d genes (dropped %d bins, %d genes)",
                nrow(C_qc), ncol(C_qc),
                sum(!bin_keep), sum(!gene_keep)))

if (nrow(C_qc) < MIN_NODE_SIZE)
  stop("Too few bins after QC; loosen MIN_BIN_UMI / MIN_GENES_PER_BIN.")

# ============================================================
# 3. Lognorm + HVG selection + scaling
# ============================================================
C_dense <- as.matrix(C_qc)
X_log   <- lognorm_cpm(C_dense)
hvg_idx <- select_hvgs(X_log, n_top = min(N_HVG, ncol(X_log)))
hvg_names <- colnames(X_log)[hvg_idx]
X_hvg <- X_log[, hvg_names, drop = FALSE]

# Center + scale the HVG matrix so cluster index lives in a comparable space.
X_scaled <- scale(X_hvg, center = TRUE, scale = TRUE)
X_scaled[is.na(X_scaled)] <- 0

C_raw_hvg <- C_dense[, hvg_names, drop = FALSE]

message(sprintf("[OV-HD] HVG matrix: %d bins x %d genes",
                nrow(X_scaled), ncol(X_scaled)))

# ============================================================
# 4. BANKSY K_OVERSEG over-segmentation (mild)
# ============================================================
message(sprintf("[OV-HD] BANKSY K=%d (lambda=%.2f, k_geom=%d, npcs=%d)",
                K_OVERSEG, BANKSY_LAMBDA, BANKSY_K_GEOM, BANKSY_NPCS))

set.seed(SEED_GLOBAL)
banksy_result <- run_banksy_labels(
  X = X_scaled, coords = coords_qc, q = K_OVERSEG,
  seed = SEED_GLOBAL, pca_dims = CI_PCA_DIMS,
  banksy_args = list(lambda = BANKSY_LAMBDA,
                     k_geom = BANKSY_K_GEOM,
                     npcs   = BANKSY_NPCS),
  allow_fallback = TRUE
)
cl_labels <- banksy_result$labels
message(sprintf("[OV-HD] BANKSY K=%d sizes: %s (method=%s)",
                K_OVERSEG, paste(table(cl_labels), collapse = " / "),
                banksy_result$method))

# Persist BANKSY checkpoint so the HSSC stage can be iterated cheaply.
BANKSY_CHECKPOINT <- file.path(OUTPUT_DIR, "banksy_checkpoint.rds")
saveRDS(list(
  coords     = coords_qc,
  X_scaled   = X_scaled,
  cl_labels  = cl_labels,
  banksy     = banksy_result,
  C_qc       = C_qc,
  bin_keep   = bin_keep,
  gene_keep  = gene_keep,
  K_OVERSEG  = K_OVERSEG
), BANKSY_CHECKPOINT)
message(sprintf("[OV-HD] BANKSY checkpoint -> %s", BANKSY_CHECKPOINT))

# ============================================================
# 5. HSSC (spa_sigtest_multicluster)
# ============================================================
message(sprintf("[OV-HD] Running HSSC K0=%d, B in [%d,%d] (%d cores)...",
                K_OVERSEG, B_MIN, B_MAX, N_CORES))
hssc <- tryCatch(
  spa_sigtest_multicluster(
    X = X_scaled, coords = coords_qc, K0 = K_OVERSEG,
    B_min = B_MIN, B_max = B_MAX, alpha = ALPHA,
    k_nn = KNN_GRAPH, n_comp_min = N_COMP_MIN, ci_pca_dims = CI_PCA_DIMS,
    min_node_size = MIN_NODE_SIZE, min_child_size = MIN_CHILD_SIZE,
    seed = SEED_GLOBAL,
    cluster_method = CLUSTER_METHOD,
    bayesspace_args = list(lambda = BANKSY_LAMBDA,
                           k_geom = BANKSY_K_GEOM,
                           npcs   = BANKSY_NPCS),
    null_args = list(kernel = KERNEL, r_cap = 30L,
                     strict = FALSE, allow_fallback = TRUE),
    verbose = TRUE, script_dir = SCRIPT_DIR,
    n_cores = N_CORES,
    pvalue_method = P_VALUE_METHOD
  ),
  error = function(e) { message(sprintf("[OV-HD] HSSC error: %s", e$message)); NULL }
)

if (is.null(hssc)) stop("HSSC failed; see log.")

hssc_cert     <- build_certified_labels(nrow(coords_qc), hssc$certified_regions)
n_hssc        <- length(unique(hssc_cert[hssc_cert != 0L]))
hssc_root_p   <- hssc$node_table$raw_p[
  hssc$node_table$node_id == hssc$observed_tree$root_id]
hssc_root_sig <- hssc$node_table$significant[
  hssc$node_table$node_id == hssc$observed_tree$root_id]
domain_sizes  <- if (n_hssc > 0L) {
  tab <- table(hssc_cert[hssc_cert != 0L])
  paste(sprintf("D%s=%d", names(tab), as.integer(tab)), collapse = ", ")
} else "none"

message(sprintf("[OV-HD] HSSC root p=%.6g (sig=%s), certified domains: %d [%s]",
                hssc_root_p, as.character(hssc_root_sig),
                n_hssc, domain_sizes))

# ============================================================
# 6. scSHC baseline
# ============================================================
message("[OV-HD] Running scSHC baseline ...")
bs_labels_chr <- as.character(cl_labels)
sc <- run_scshc_on_counts(C_raw_hvg, bs_labels_chr,
                          alpha = ALPHA, num_pcs = CI_PCA_DIMS)
sc_cert_int <- if (anyNA(sc$certified)) {
  rep(NA_integer_, nrow(coords_qc))
} else {
  as.integer(factor(sc$certified))
}
n_sc <- if (anyNA(sc_cert_int)) NA_integer_ else length(unique(sc_cert_int))

message(sprintf("[OV-HD] scSHC root p=%s, certified domains: %s",
                ifelse(is.na(sc$root_p), "NA", sprintf("%.6g", sc$root_p)),
                ifelse(is.na(n_sc), "NA", as.character(n_sc))))

# ============================================================
# 7. Save outputs
# ============================================================
SUMMARY_CSV     <- file.path(OUTPUT_DIR, "ov_visiumhd_summary.csv")
NODE_TABLE_CSV  <- file.path(OUTPUT_DIR, "ov_visiumhd_hssc_node_table.csv")
RESULTS_RDS     <- file.path(OUTPUT_DIR, "ov_visiumhd_results.rds")
FIGURE_PNG      <- file.path(OUTPUT_DIR, "ov_visiumhd_spatialshc.png")

summary_df <- data.frame(
  sample_id              = SAMPLE_ID,
  h5ad_path              = H5AD_PATH,
  roi_json               = ROI_JSON,
  n_bins_roi_raw         = length(keep_idx),
  n_bins_qc              = nrow(coords_qc),
  n_genes_qc             = ncol(C_qc),
  n_hvg                  = ncol(X_hvg),
  K_overseg              = K_OVERSEG,
  clustering_method      = banksy_result$method,
  n_hssc_certified       = n_hssc,
  hssc_domain_sizes      = domain_sizes,
  hssc_root_pval         = hssc_root_p,
  hssc_root_significant  = as.character(hssc_root_sig),
  n_scshc_certified      = ifelse(is.na(n_sc), NA_integer_, n_sc),
  scshc_root_p           = sc$root_p,
  alpha                  = ALPHA,
  B_min                  = B_MIN,
  B_max                  = B_MAX,
  min_bin_umi            = MIN_BIN_UMI,
  min_genes_per_bin      = MIN_GENES_PER_BIN,
  min_bins_per_gene      = MIN_BINS_PER_GENE,
  seed_global            = SEED_GLOBAL,
  stringsAsFactors       = FALSE
)
write.csv(summary_df, SUMMARY_CSV, row.names = FALSE)
write.csv(hssc$node_table, NODE_TABLE_CSV, row.names = FALSE)
message(sprintf("[OV-HD] Wrote %s", SUMMARY_CSV))
message(sprintf("[OV-HD] Wrote %s", NODE_TABLE_CSV))

# Persist the bin index in the original h5ad (and the QC mask) so the
# consolidated biological_verification.R can join cell-type abundances / CODEX
# labels / markers back to bins.
obs_idx_full      <- keep_idx          # 1-based row indices in adata.obs
obs_idx_post_qc   <- keep_idx[bin_keep]
barcode_col <- if ("barcode" %in% colnames(obs)) "barcode" else NULL
barcodes <- if (!is.null(barcode_col)) as.character(obs[[barcode_col]]) else
  rownames(obs)
roi_bin_index <- data.frame(
  bin_idx_in_h5ad = obs_idx_post_qc,
  barcode         = barcodes[obs_idx_post_qc],
  x_pxl           = coords_qc[, 1],
  y_pxl           = coords_qc[, 2],
  banksy_label    = as.integer(cl_labels),
  hssc_cert       = as.integer(hssc_cert),
  scshc_cert      = sc_cert_int,
  stringsAsFactors = FALSE
)
ROI_BIN_INDEX_CSV <- file.path(OUTPUT_DIR, "ov_visiumhd_roi_bin_index.csv")
write.csv(roi_bin_index, ROI_BIN_INDEX_CSV, row.names = FALSE)
message(sprintf("[OV-HD] Wrote %s", ROI_BIN_INDEX_CSV))

saveRDS(list(
    summary           = summary_df,
    hssc              = hssc,
    sc                = sc,
    cl_labels         = cl_labels,
    bs_labels         = as.integer(cl_labels),
    hssc_cert         = hssc_cert,
    sc_cert           = sc_cert_int,
    coords            = coords_all,
    coords_qc         = coords_qc,
    coords_roi        = coords_roi,
    keep_idx          = keep_idx,
    bin_keep          = bin_keep,
    gene_keep         = gene_keep,
    hvg_names         = hvg_names,
    h5ad_path         = H5AD_PATH,
    roi               = roi,
    bin_index         = roi_bin_index,
    settings = list(
      sample_id      = SAMPLE_ID,
      K_OVERSEG      = K_OVERSEG, B_min = B_MIN, B_max = B_MAX,
      alpha = ALPHA, N_HVG = N_HVG,
      kernel = KERNEL, ci_pca_dims = CI_PCA_DIMS,
      cluster_method = CLUSTER_METHOD,
      banksy_lambda = BANKSY_LAMBDA, banksy_k_geom = BANKSY_K_GEOM,
      banksy_npcs   = BANKSY_NPCS,
      min_bin_umi      = MIN_BIN_UMI,
      min_genes_per_bin = MIN_GENES_PER_BIN,
      min_bins_per_gene = MIN_BINS_PER_GENE,
      seed_global = SEED_GLOBAL
    )
  ),
  RESULTS_RDS)
message(sprintf("[OV-HD] Wrote %s", RESULTS_RDS))

# ============================================================
# 8. 6-panel diagnostic figure
# ============================================================
grDevices::png(filename = FIGURE_PNG, width = 3200, height = 2000, res = 180)
graphics::par(mfrow = c(2, 3), mar = c(3.5, 3.5, 3.5, 1.5))

# Panel 1: full tissue with ROI bins highlighted.
full_palette <- c("in-tissue" = "#67A9CF", "ROI" = "#D6604D",
                  "out-of-tissue" = "grey90")
gt_col <- rep(full_palette["out-of-tissue"], nrow(coords_all))
gt_col[in_tissue_all == 1L] <- full_palette["in-tissue"]
gt_col[keep_idx] <- full_palette["ROI"]
plot(coords_all[, 1], -coords_all[, 2], col = gt_col, pch = 16, cex = 0.15,
     asp = 1, xlab = "x (pixel)", ylab = "-y (pixel)",
     main = sprintf("OV Visium HD -- tissue + ROI (%s)", SAMPLE_ID))
graphics::rect(roi$x_pxl_min, -roi$y_pxl_max,
               roi$x_pxl_max, -roi$y_pxl_min,
               border = "black", lwd = 1.5)
graphics::legend("topright", legend = names(full_palette),
                 col = unname(full_palette), pch = 16, bty = "n", cex = 0.6)

# Panel 2: BANKSY oversegmentation inside the ROI.
plot_domain_map(coords_qc, as.integer(cl_labels),
  main = sprintf("BANKSY K=%d (ROI)", K_OVERSEG),
  cex = 0.9)

# Panel 3: HSSC certified domains.
plot_domain_map(coords_qc, hssc_cert,
  main = sprintf("HSSC Certified  K=%d  (root p=%.3g)",
                 n_hssc, hssc_root_p),
  cex = 0.9)

# Panel 4: HSSC tree + p-values.
plot_hssc_tree(hssc$observed_tree, hssc$node_table,
  title = "HSSC Tree + p-values")

# Panel 5: scSHC certified domains.
if (anyNA(sc_cert_int)) {
  plot.new(); text(0.5, 0.5, "scSHC certified: NA", cex = 1.2, col = "grey40")
} else {
  plot_domain_map(coords_qc, sc_cert_int,
    main = sprintf("scSHC Certified  K=%d", n_sc),
    cex = 0.9)
}

# Panel 6: scSHC tree (best-effort text view).
plot_scshc_tree_text(sc$tree, title = "scSHC Tree")

grDevices::dev.off()
message(sprintf("[OV-HD] Figure saved: %s", FIGURE_PNG))

# ============================================================
# Console summary
# ============================================================
message("\n[OV-HD] ---- Section Summary ----")
message(sprintf("  ROI bins (post-QC): %d  |  HVGs: %d", nrow(coords_qc), ncol(X_hvg)))
message(sprintf("  BANKSY K=%d sizes : %s", K_OVERSEG,
                paste(table(cl_labels), collapse = " / ")))
message(sprintf("  HSSC certified   : %d domains [%s], root p=%.6g (sig=%s)",
                n_hssc, domain_sizes, hssc_root_p,
                as.character(hssc_root_sig)))
message(sprintf("  scSHC certified  : %s domains, root p=%s",
                ifelse(is.na(n_sc), "NA", as.character(n_sc)),
                ifelse(is.na(sc$root_p), "NA", sprintf("%.6g", sc$root_p))))
message(sprintf("  Conclusion       : HSSC %s at alpha=%.2f (root)",
                ifelse(!is.na(hssc_root_p) && hssc_root_p < ALPHA,
                       "REJECT", "no reject"),
                ALPHA))

message("\n[OV-HD] All done.")
