# 20260625_v0.2.4_DLPFC_Task2_NegaticeControl_LAYER3_BANKSY.R
# Task 2: Negative-control (double-dipping) illustration on DLPFC,
# applied to the *interior* of Layer 3 across replicate sections
# 151673, 151674, 151675, 151676.
# Uses BANKSY spatially-aware clustering.
#
# Workflow (per section):
#   1. Load full DLPFC dataset via spatialLIBD (once).
#   2. Subset to Layer 3 spots and build an interior-band mask using
#      cortical depth between Layer 2 (inner) and Layer 4 (outer).
#      Spots with depth in [DEPTH_LO, DEPTH_HI] (default 0.25-0.75)
#      are kept. This buffers away from the L2/L3 and L3/L4 boundaries.
#   3. Force K=2 BANKSY over-segmentation inside the mask.
#   4. Test the resulting binary split with four methods:
#        (a) Naive Wald  -- expected to reject (double-dipping artefact).
#        (b) clusterpval -- selection-aware (Gao et al.); BANKSY cl_fun.
#        (c) HSSC (ours) -- post-selection-aware via null reclustering.
#        (d) scSHC       -- hierarchical SHC baseline.
#   5. Save per-section summary CSV / RDS and a 4-panel figure.
#   6. Aggregate a cross-section summary table.
#
# Expected outcome: Wald rejects on every section while HSSC, clusterpval
# and scSHC do NOT reject -- the canonical negative-control message.

suppressPackageStartupMessages({
  library(spatialLIBD)
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(scran)
  library(scuttle)
  library(ggplot2)
  library(igraph)
  library(Matrix)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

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

SECTION_IDS <- c("151673", "151674", "151675", "151676")

N_HVG          <- 2000L
K_OVERSEG      <- 2L
ALPHA          <- 0.05
B_MC           <- 120L
P_VALUE_METHOD <- get_arg("--pvalue-method") %||% "bootstrap"
CPVAL_NDRAWS   <- 500L
KNN_GRAPH      <- 6L
N_COMP_MIN     <- 0.05
CI_PCA_DIMS    <- 15L
WALD_PCA_DIMS  <- 15L
MIN_NODE_SIZE  <- 20L
MIN_CHILD_SIZE <- 8L
KERNEL         <- "matern32"
N_CORES        <- 40L

CLUSTER_METHOD <- "banksy"
BANKSY_LAMBDA  <- 0.2
BANKSY_K_GEOM  <- 15L
BANKSY_NPCS    <- 20L

LAYER_TARGET   <- "Layer3"
LAYER_INNER    <- "Layer2"
LAYER_OUTER    <- "Layer4"
DEPTH_LO       <- 0.25
DEPTH_HI       <- 0.75
DEPTH_WIDEN    <- 0.05
MIN_MASK_SPOTS <- 80L

SCRIPT_DIR <- if (interactive()) {
  tryCatch(dirname(sys.frame(1)$ofile), error = function(e) "scripts")
} else {
  tryCatch(dirname(sys.frame(1)$ofile), error = function(e) "scripts")
}
if (!file.exists(file.path(SCRIPT_DIR, "spaSigClust_core_v0.2.4HC_wrapper.R"))) {
  SCRIPT_DIR <- "/home/guanao/Projects/spaSigClust/scripts"
}

RESULTS_ROOT <- "/home/guanao/Projects/spaSigClust/results"

source(file.path(SCRIPT_DIR, "spaSigClust_core_v0.2.4HC_wrapper.R"))
ensure_spasigclust_hc_dependencies(script_dir = SCRIPT_DIR)

have_clusterpval <- requireNamespace("clusterpval", quietly = TRUE)
if (!have_clusterpval) warning("clusterpval not installed -- clusterpval p-value will be NA.")

have_scshc <- requireNamespace("scSHC", quietly = TRUE)
if (!have_scshc) warning("scSHC not installed -- scSHC baseline will be NA.")

set.seed(SEED_GLOBAL)

# ============================================================
# Helper functions
# ============================================================

lognorm_cpm <- function(C, scale = 1e4) {
  lib <- rowSums(C)
  lib[lib == 0] <- 1
  log1p(scale * sweep(C, 1, lib, "/"))
}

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

# Cortical depth in [0, 1]: 0 near inner-bound layer, 1 near outer-bound layer.
compute_cortical_depth <- function(coords_target, coords_inner, coords_outer) {
  d_inner <- apply(coords_target, 1, function(pt) {
    min(sqrt((coords_inner[, 1] - pt[1])^2 + (coords_inner[, 2] - pt[2])^2))
  })
  d_outer <- apply(coords_target, 1, function(pt) {
    min(sqrt((coords_outer[, 1] - pt[1])^2 + (coords_outer[, 2] - pt[2])^2))
  })
  denom <- d_inner + d_outer
  denom[denom == 0] <- 1
  d_inner / denom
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

plot_domain_map <- function(coords, labels, main, palette = NULL, cex = 1.2) {
  labs_f <- factor(labels)
  u    <- levels(labs_f)
  if (is.null(palette))
    palette <- grDevices::hcl.colors(max(3L, length(u)), "Set2")[seq_along(u)]
  col_map <- setNames(palette, u)
  plot(coords[, 1], coords[, 2],
       col = col_map[as.character(labs_f)], pch = 16, cex = cex,
       asp = 1, xlab = "x (pixel)", ylab = "y (pixel)", main = main)
  legend("topright", legend = u, col = palette[seq_along(u)],
         pch = 16, bty = "n", cex = 0.7, pt.cex = 1.4)
}

layer_palette <- c(
  "Layer1" = "#E41A1C", "Layer2" = "#377EB8", "Layer3" = "#4DAF4A",
  "Layer4" = "#984EA3", "Layer5" = "#FF7F00", "Layer6" = "#FFFF33",
  "WM"     = "#A65628"
)

# ============================================================
# Per-section analysis function
# ============================================================
run_task2_section <- function(spe, sample_id) {

  tag <- sprintf("[Task2/%s]", sample_id)
  message(sprintf("\n%s ======== Starting section %s ========", tag, sample_id))

  output_dir <- file.path(RESULTS_ROOT,
    sprintf("%s_spaSigClustHC_DLPFC_%s_v0.2.4_Task2_NegativeControl_LAYER3_BANKSY_K=%d_depth%.2f-%.2f",
            today, sample_id, K_OVERSEG, DEPTH_LO, DEPTH_HI))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # -- Subset to this section --
  spe_sub <- spe[, spe$sample_id == sample_id]
  message(sprintf("%s Sample %s: %d genes x %d spots", tag, sample_id, nrow(spe_sub), ncol(spe_sub)))

  ground_truth_all <- spe_sub$layer_guess_reordered
  message(sprintf("%s Ground-truth: %d labelled, %d NA",
                  tag, sum(!is.na(ground_truth_all)), sum(is.na(ground_truth_all))))

  C_full <- t(as.matrix(counts(spe_sub)))
  coords <- spatialCoords(spe_sub)
  colnames(coords) <- c("x", "y")

  ground_truth <- as.character(ground_truth_all)
  ground_truth[is.na(ground_truth_all)] <- NA_character_

  # -- Normalize + HVG --
  X_full <- lognorm_cpm(C_full)

  dec <- modelGeneVar(spe_sub)
  hvg_idx <- order(dec$bio, decreasing = TRUE)[seq_len(min(N_HVG, nrow(dec)))]
  hvg_names <- rownames(dec)[hvg_idx]

  X     <- X_full[, hvg_names, drop = FALSE]
  C_raw <- C_full[, hvg_names, drop = FALSE]

  message(sprintf("%s HVG matrix: %d spots x %d genes", tag, nrow(X), ncol(X)))

  # -- Build Layer 3 interior-band mask via cortical depth --
  idx_L3 <- which(ground_truth == LAYER_TARGET)
  idx_L2 <- which(ground_truth == LAYER_INNER)
  idx_L4 <- which(ground_truth == LAYER_OUTER)

  message(sprintf("%s Layer spots: %s=%d, %s=%d, %s=%d", tag,
                  LAYER_INNER,  length(idx_L2),
                  LAYER_TARGET, length(idx_L3),
                  LAYER_OUTER,  length(idx_L4)))

  if (length(idx_L3) < MIN_MASK_SPOTS) {
    warning(sprintf("%s Too few %s spots (%d < %d), skipping.",
                    tag, LAYER_TARGET, length(idx_L3), MIN_MASK_SPOTS))
    return(NULL)
  }
  if (length(idx_L2) == 0L || length(idx_L4) == 0L) {
    warning(sprintf("%s Need both %s and %s spots for depth computation; skipping.",
                    tag, LAYER_INNER, LAYER_OUTER))
    return(NULL)
  }

  cortical_depth <- compute_cortical_depth(
    coords[idx_L3, , drop = FALSE],
    coords[idx_L2, , drop = FALSE],
    coords[idx_L4, , drop = FALSE]
  )

  depth_lo_use <- DEPTH_LO
  depth_hi_use <- DEPTH_HI
  mask_local   <- cortical_depth >= depth_lo_use & cortical_depth <= depth_hi_use
  n_mask       <- sum(mask_local)
  message(sprintf("%s Depth range [%.2f, %.2f]: %d of %d %s spots kept",
                  tag, depth_lo_use, depth_hi_use, n_mask, length(idx_L3), LAYER_TARGET))

  if (n_mask < MIN_MASK_SPOTS) {
    depth_lo_use <- max(0, DEPTH_LO - DEPTH_WIDEN)
    depth_hi_use <- min(1, DEPTH_HI + DEPTH_WIDEN)
    message(sprintf("%s Too few spots; widening depth range to [%.2f, %.2f]...",
                    tag, depth_lo_use, depth_hi_use))
    mask_local <- cortical_depth >= depth_lo_use & cortical_depth <= depth_hi_use
    n_mask     <- sum(mask_local)
    message(sprintf("%s Widened range: %d spots", tag, n_mask))
    if (n_mask < MIN_MASK_SPOTS) {
      warning(sprintf("%s Still too few interior %s spots after widening; skipping.",
                      tag, LAYER_TARGET))
      return(NULL)
    }
  }

  mask_global_idx <- idx_L3[mask_local]

  X_sub      <- X[mask_global_idx, , drop = FALSE]
  C_raw_sub  <- C_raw[mask_global_idx, , drop = FALSE]
  coords_sub <- coords[mask_global_idx, , drop = FALSE]

  message(sprintf("%s Mask subset: %d spots x %d genes", tag, nrow(X_sub), ncol(X_sub)))

  # -- BANKSY K=2 over-segmentation inside the mask --
  message(sprintf("%s Running BANKSY K=%d (lambda=%.2f, k_geom=%d, npcs=%d)...",
                  tag, K_OVERSEG, BANKSY_LAMBDA, BANKSY_K_GEOM, BANKSY_NPCS))

  set.seed(SEED_GLOBAL)
  banksy_result <- run_banksy_labels(
    X = X_sub, coords = coords_sub, q = K_OVERSEG, seed = SEED_GLOBAL,
    pca_dims = CI_PCA_DIMS,
    banksy_args = list(lambda = BANKSY_LAMBDA,
                       k_geom = BANKSY_K_GEOM,
                       npcs   = BANKSY_NPCS),
    allow_fallback = TRUE
  )
  cl_labels <- banksy_result$labels

  message(sprintf("%s BANKSY K=%d cluster sizes: %s (method=%s)",
                  tag, K_OVERSEG, paste(table(cl_labels), collapse = " / "),
                  banksy_result$method))

  # -- Naive Wald test ---
  message(sprintf("%s Running naive Wald test...", tag))
  Z_wald <- stats::prcomp(X_sub, center = TRUE, scale. = FALSE,
                           rank. = min(WALD_PCA_DIMS, ncol(X_sub), nrow(X_sub) - 1L))$x
  wald_p <- wald_node_pvalue(Z_wald[cl_labels == 1L, , drop = FALSE],
                             Z_wald[cl_labels == 2L, , drop = FALSE])
  message(sprintf("%s Wald p-value: %.6g", tag, wald_p))

  # -- clusterpval (Gao et al.) ---
  message(sprintf("%s Running clusterpval::test_clusters_approx (BANKSY cl_fun)...", tag))

  banksy_cluster_fun <- function(X) {
    run_banksy_labels(
      X = X, coords = coords_sub, q = K_OVERSEG, seed = SEED_GLOBAL,
      pca_dims = CI_PCA_DIMS,
      banksy_args = list(lambda = BANKSY_LAMBDA,
                         k_geom = BANKSY_K_GEOM,
                         npcs   = BANKSY_NPCS),
      allow_fallback = TRUE
    )$labels
  }

  if (have_clusterpval) {
    cpval_result <- tryCatch(
      clusterpval::test_clusters_approx(
        X_sub, k1 = 1L, k2 = 2L,
        cl_fun = banksy_cluster_fun, cl = cl_labels,
        ndraws = CPVAL_NDRAWS
      ),
      error = function(e) {
        message(sprintf("%s   [clusterpval] error: %s", tag, conditionMessage(e)))
        NULL
      }
    )
    cpval_p      <- if (!is.null(cpval_result)) cpval_result$pval   else NA_real_
    cpval_stderr <- if (!is.null(cpval_result)) cpval_result$stderr else NA_real_
  } else {
    cpval_p      <- NA_real_
    cpval_stderr <- NA_real_
  }
  message(sprintf("%s clusterpval p-value: %.6g (SE=%.4g)",
                  tag, cpval_p, cpval_stderr))

  # -- HSSC (ours, K0=2) --
  message(sprintf("%s Running HSSC K0=%d, B=%d (%d cores)...", tag, K_OVERSEG, B_MC, N_CORES))

  hssc <- tryCatch(
    spa_sigtest_multicluster(
      X = X_sub, coords = coords_sub, K0 = K_OVERSEG, B = B_MC, alpha = ALPHA,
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
    error = function(e) { message(sprintf("%s HSSC error: %s", tag, e$message)); NULL }
  )

  if (!is.null(hssc)) {
    hssc_root_p <- hssc$node_table$raw_p[
      hssc$node_table$node_id == hssc$observed_tree$root_id]
    hssc_root_sig <- hssc$node_table$significant[
      hssc$node_table$node_id == hssc$observed_tree$root_id]
    hssc_cert <- build_certified_labels(nrow(coords_sub), hssc$certified_regions)
  } else {
    hssc_root_p   <- NA_real_
    hssc_root_sig <- NA
    hssc_cert     <- rep(NA_integer_, nrow(coords_sub))
  }
  message(sprintf("%s HSSC root p=%.6g (sig=%s)",
                  tag, hssc_root_p, as.character(hssc_root_sig)))

  # -- scSHC baseline --
  message(sprintf("%s Running scSHC baseline...", tag))
  bs_labels_chr <- as.character(cl_labels)
  sc <- run_scshc_on_counts(C_raw_sub, bs_labels_chr,
                            alpha = ALPHA, num_pcs = CI_PCA_DIMS)
  sc_cert_int <- if (anyNA(sc$certified)) {
    rep(NA_integer_, nrow(coords_sub))
  } else {
    as.integer(factor(sc$certified))
  }
  n_sc <- if (anyNA(sc_cert_int)) NA_integer_ else length(unique(sc_cert_int))

  message(sprintf("%s scSHC root p=%s, certified domains: %s",
                  tag,
                  ifelse(is.na(sc$root_p), "NA", sprintf("%.6g", sc$root_p)),
                  ifelse(is.na(n_sc), "NA", as.character(n_sc))))

  # -- Save results --
  message(sprintf("%s Saving results to %s", tag, output_dir))

  summary_df <- data.frame(
    sample_id         = sample_id,
    n_layer3_spots    = length(idx_L3),
    n_mask_spots      = nrow(X_sub),
    n_hvg             = ncol(X),
    depth_lo          = depth_lo_use,
    depth_hi          = depth_hi_use,
    K_overseg         = K_OVERSEG,
    clustering_method = banksy_result$method,
    wald_pvalue       = wald_p,
    clusterpval_pval  = cpval_p,
    clusterpval_se    = cpval_stderr,
    hssc_root_pval    = hssc_root_p,
    hssc_significant  = as.character(hssc_root_sig),
    scshc_root_p      = sc$root_p,
    n_scshc_certified = ifelse(is.na(n_sc), NA_integer_, n_sc),
    alpha             = ALPHA,
    B_MC              = B_MC,
    stringsAsFactors  = FALSE
  )

  write.csv(summary_df,
    file.path(output_dir, sprintf("dlpfc_%s_task2_summary.csv", sample_id)),
    row.names = FALSE)

  if (!is.null(hssc)) {
    write.csv(hssc$node_table,
      file.path(output_dir, sprintf("dlpfc_%s_task2_hssc_node_table.csv", sample_id)),
      row.names = FALSE)
  }

  saveRDS(list(
      summary         = summary_df,
      hssc            = hssc,
      sc              = sc,
      wald_p          = wald_p,
      cpval_p         = cpval_p,
      cpval_stderr    = cpval_stderr,
      cl_labels       = cl_labels,
      hssc_cert       = hssc_cert,
      sc_cert         = sc_cert_int,
      mask_global_idx = mask_global_idx,
      cortical_depth  = cortical_depth,
      coords          = coords,
      coords_sub      = coords_sub,
      ground_truth    = ground_truth,
      settings        = list(
        K_OVERSEG = K_OVERSEG, B = B_MC, alpha = ALPHA, N_HVG = N_HVG,
        kernel = KERNEL, ci_pca_dims = CI_PCA_DIMS, wald_pca_dims = WALD_PCA_DIMS,
        depth_lo = depth_lo_use, depth_hi = depth_hi_use,
        layer_target = LAYER_TARGET, layer_inner = LAYER_INNER, layer_outer = LAYER_OUTER,
        cluster_method = CLUSTER_METHOD,
        banksy_lambda = BANKSY_LAMBDA, banksy_k_geom = BANKSY_K_GEOM,
        banksy_npcs = BANKSY_NPCS)
    ),
    file.path(output_dir, sprintf("dlpfc_%s_task2_results.rds", sample_id)))

  # -- Visualization: 4-panel figure --
  png_path <- file.path(output_dir,
    sprintf("dlpfc_%s_task2_layer3_negative_control.png", sample_id))
  grDevices::png(filename = png_path, width = 3200, height = 2000, res = 180)
  graphics::par(mfrow = c(2, 2), mar = c(3.5, 3.5, 3.5, 1.5))

  # Panel 1: full slice with layers + outlined L3 interior mask
  gt_display <- ground_truth
  gt_display[is.na(gt_display)] <- "NA"
  full_palette <- c(layer_palette, "NA" = "grey90")
  gt_col <- full_palette[gt_display]
  gt_col[is.na(gt_col)] <- "grey90"

  plot(coords[, 1], coords[, 2],
       col = gt_col, pch = 16, cex = 0.9,
       asp = 1, xlab = "x (pixel)", ylab = "y (pixel)",
       main = sprintf("Layers + L3 Interior Mask (%s)", sample_id))
  points(coords_sub[, 1], coords_sub[, 2],
         col = "black", pch = 1, cex = 1.2, lwd = 1.2)
  legend("topright",
         legend = c(names(layer_palette), "NA", "L3 mask"),
         col    = c(unname(layer_palette), "grey90", "black"),
         pch    = c(rep(16, length(layer_palette) + 1L), 1),
         bty = "n", cex = 0.6)

  # Panel 2: K=2 BANKSY over-segmentation
  overseg_palette <- c("1" = "#E66101", "2" = "#5E3C99")
  plot(coords_sub[, 1], coords_sub[, 2],
       col = overseg_palette[as.character(cl_labels)],
       pch = 16, cex = 2.0,
       asp = 1, xlab = "x (pixel)", ylab = "y (pixel)",
       main = sprintf("K=%d BANKSY Over-segmentation (L3 interior)", K_OVERSEG))
  legend("topright",
         legend = paste0("Cluster ", 1:K_OVERSEG,
                         " (n=", table(cl_labels)[as.character(1:K_OVERSEG)], ")"),
         col = unname(overseg_palette), pch = 16, bty = "n", cex = 0.7)

  # Panel 3: scSHC certified domains
  if (anyNA(sc_cert_int)) {
    plot.new()
    title(main = "scSHC Certified", line = -1.5, cex.main = 0.95)
    text(0.5, 0.5, "scSHC unavailable", cex = 1.2, col = "grey40")
  } else {
    plot_domain_map(coords_sub, sc_cert_int,
      main = sprintf("scSHC Certified  K=%d  (p=%s)",
                     n_sc,
                     ifelse(is.na(sc$root_p), "NA", sprintf("%.3g", sc$root_p))),
      cex = 2.0)
  }

  # Panel 4: P-value comparison across the four methods
  pvals      <- c(wald_p, cpval_p, hssc_root_p, sc$root_p)
  pval_names <- c("Wald\n(naive)", "clusterpval\n(Gao et al.)",
                  "HSSC\n(ours)", "scSHC")
  pval_cols  <- ifelse(pvals < ALPHA, "#D95F02", "#1B9E77")
  pval_cols[is.na(pvals)] <- "grey60"

  log_p <- -log10(pmax(pvals, 1e-20))
  ymax  <- if (all(is.na(log_p))) 1 else max(log_p, na.rm = TRUE) * 1.35
  bp <- barplot(log_p,
                names.arg = pval_names,
                col = pval_cols, border = NA,
                ylab = expression(-log[10](p)),
                main = sprintf("Negative-Control Test Comparison (%s)", sample_id),
                ylim = c(0, ymax),
                cex.names = 0.75)
  abline(h = -log10(ALPHA), lty = 2, col = "red", lwd = 1.5)
  text(bp, log_p + max(0.3, ymax * 0.04),
       labels = ifelse(is.na(pvals), "NA",
                       ifelse(pvals < 1e-4, sprintf("%.2e", pvals),
                              sprintf("%.4f", pvals))),
       cex = 0.7, font = 2)
  legend("topright",
         legend = c(sprintf("alpha = %.2f", ALPHA), "Significant", "Not significant"),
         col = c("red", "#D95F02", "#1B9E77"),
         lty = c(2, NA, NA), pch = c(NA, 15, 15),
         bty = "n", cex = 0.65)

  grDevices::dev.off()
  message(sprintf("%s Figure saved: %s", tag, png_path))

  # -- Per-section console summary --
  message(sprintf("\n%s ---- Section %s Summary ----", tag, sample_id))
  message(sprintf("%s L3 spots: %d  |  Mask spots: %d  |  HVGs: %d  |  K=%d BANKSY (method=%s)",
                  tag, length(idx_L3), nrow(X_sub), ncol(X), K_OVERSEG, banksy_result$method))
  message(sprintf("%s P-values:  Wald=%.6g  |  clusterpval=%.6g  |  HSSC=%.6g  |  scSHC=%s",
                  tag, wald_p, cpval_p, hssc_root_p,
                  ifelse(is.na(sc$root_p), "NA", sprintf("%.6g", sc$root_p))))
  message(sprintf("%s Conclusion at alpha=%.2f:  Wald %s  |  clusterpval %s  |  HSSC %s  |  scSHC %s",
                  tag, ALPHA,
                  ifelse(!is.na(wald_p) && wald_p < ALPHA, "REJECT", "no reject"),
                  ifelse(!is.na(cpval_p) && cpval_p < ALPHA, "REJECT", "no reject"),
                  ifelse(!is.na(hssc_root_p) && hssc_root_p < ALPHA, "REJECT", "no reject"),
                  ifelse(!is.na(sc$root_p) && sc$root_p < ALPHA, "REJECT", "no reject")))

  summary_df
}

# ============================================================
# 1. Load full dataset once
# ============================================================
message("[Task2] Fetching data via spatialLIBD::fetch_data('spe')...")
spe <- fetch_data(type = "spe")
message(sprintf("[Task2] Full dataset: %d genes x %d spots across %d samples",
                nrow(spe), ncol(spe), length(unique(spe$sample_id))))

# ============================================================
# 2. Run all four sections sequentially
# ============================================================
message(sprintf("\n[Task2] Processing %d sections: %s\n",
                length(SECTION_IDS), paste(SECTION_IDS, collapse = ", ")))

all_summaries <- list()

for (sid in SECTION_IDS) {
  res <- tryCatch(
    run_task2_section(spe, sid),
    error = function(e) {
      message(sprintf("[Task2/%s] FAILED: %s", sid, e$message))
      NULL
    }
  )
  all_summaries[[sid]] <- res
}

# ============================================================
# 3. Cross-section summary table
# ============================================================
valid <- Filter(Negate(is.null), all_summaries)

if (length(valid) > 0L) {
  combined_df <- do.call(rbind, valid)
  combined_path <- file.path(RESULTS_ROOT,
    sprintf("%s_spaSigClustHC_DLPFC_v0.2.4_Task2_NegativeControl_LAYER3_BANKSY_cross_section_summary.csv",
            today))
  write.csv(combined_df, combined_path, row.names = FALSE)

  message("\n\n========== Task 2: Cross-Section Layer 3 Negative-Control Summary ==========")
  message(sprintf("Sections processed: %d / %d", length(valid), length(SECTION_IDS)))
  message(sprintf("Combined summary saved: %s\n", combined_path))
  print(combined_df[, c("sample_id", "n_mask_spots",
                         "wald_pvalue", "clusterpval_pval",
                         "hssc_root_pval", "hssc_significant",
                         "scshc_root_p")])
} else {
  message("\n[Task2] No sections completed successfully.")
}

message("\n[Task2] All done.")
