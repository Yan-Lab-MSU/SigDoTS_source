# 20260625_v0.2.4_DLPFC_Task2_NegativeControl_LAYER3_Replicate151673_BANKSY_remakeFigure.R
# Task 2 (DLPFC 151673, replicate-only):
#   K-oversegmentation sweep on the Layer-3 interior negative control.
#
# Goal: at K_overseg in {2, 3, 4}, force BANKSY to produce K clusters inside
# the L3 interior band (depth 0.25-0.75) and ask:
#
#   - Does HSSC still certify a single domain? (expected: yes for all K)
#   - Does the naive Wald reject every binary split in the HSSC tree?
#     (expected: yes for all K, i.e. K-1 rejected splits)
#
# Outputs: two Nature-formatted PDFs (90 mm wide each):
#   - figA_l3_context.pdf      : 1 row x 2 cols (Layers / L3 interior).
#                                 Layer color legend collected at the bottom;
#                                 L3 interior panel relies on its title.
#   - figB_K_sweep_trees.pdf   : 3 rows x 4 cols. Each row is one K_overseg.
#                                 Cols: oversegmentation / Wald tree /
#                                 HSSC certified / HSSC tree. Single shared
#                                 4-entry cluster legend at the bottom.

suppressPackageStartupMessages({
  library(spatialLIBD)
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(scran)
  library(scuttle)
  library(ggplot2)
  library(patchwork)
  library(ggraph)
  library(tidygraph)
  library(igraph)
  library(wesanderson)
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
SAMPLE_ID   <- "151673"

K_OVERSEG_GRID <- c(2L, 3L, 4L)

N_HVG          <- 2000L
ALPHA          <- 0.05
B_MC           <- 120L
P_VALUE_METHOD <- get_arg("--pvalue-method") %||% "bootstrap"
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

# Figure (Nature 90 mm = 1/2 column). Heights scale with number of K values.
NATURE_FONT          <- "Helvetica"
NATURE_FULL_WIDTH_MM <- 180
WIDTH_FRAC           <- 1 / 2
FIG_WIDTH_MM         <- NATURE_FULL_WIDTH_MM * WIDTH_FRAC      # 90 mm
ROW_HEIGHT_MM        <- 28                                      # per-K row height
PT_MASK              <- 0.30

# All categorical / ordered palettes are pulled from the wesanderson package
# (Wes Anderson film color palettes) for visual consistency between Figure A
# (layers + L3 interior) and Figure B (oversegmentation, certified region,
# tree fills).

# Seven-layer palette: Zissou1 interpolated to 7 (cool blue -> warm red),
# matching the natural superficial -> deep cortical-depth ordering.
layer_palette <- setNames(
  as.character(wesanderson::wes_palette("Zissou1", 7, type = "continuous")),
  c("Layer1", "Layer2", "Layer3", "Layer4", "Layer5", "Layer6", "WM")
)
LAYER3_COLOR       <- unname(layer_palette["Layer3"])
LAYER3_OTHER_COLOR <- grDevices::colorRampPalette(c(LAYER3_COLOR, "white"))(4)[2]
OTHER_COLOR        <- "grey85"

# Cluster palette for BANKSY oversegmentation (always 4 entries so the
# collected legend in Figure B is stable across K = 2, 3, 4).
CLUSTER_PALETTE <- setNames(
  as.character(wesanderson::wes_palette("GrandBudapest1", 4)),
  paste0("Cluster ", 1:4)
)

# Tree node fill: leaf = neutral grey, sig / nonsig = two well-separated
# Wes Anderson hues (FantasticFox1[3] teal / FantasticFox1[5] red).
TREE_FILL <- c(
  leaf   = "#BDBDBD",
  sig    = unname(wesanderson::wes_palette("FantasticFox1", 5)[3]),
  nonsig = unname(wesanderson::wes_palette("FantasticFox1", 5)[5])
)

SCRIPT_DIR <- if (interactive()) {
  tryCatch(dirname(sys.frame(1)$ofile), error = function(e) "scripts")
} else {
  tryCatch(dirname(sys.frame(1)$ofile), error = function(e) "scripts")
}
if (!file.exists(file.path(SCRIPT_DIR, "spaSigClust_core_v0.2.4HC_wrapper.R"))) {
  SCRIPT_DIR <- "/home/guanao/Projects/spaSigClust/scripts"
}

RESULTS_ROOT <- "/home/guanao/Projects/spaSigClust/results"
output_dir <- file.path(RESULTS_ROOT,
  sprintf("%s_spaSigClustHC_DLPFC_%s_v0.2.4_Task2_NegativeControl_LAYER3_BANKSY_K_sweep_depth%.2f-%.2f",
          today, SAMPLE_ID, DEPTH_LO, DEPTH_HI))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(SCRIPT_DIR, "spaSigClust_core_v0.2.4HC_wrapper.R"))
ensure_spasigclust_hc_dependencies(script_dir = SCRIPT_DIR)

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

build_certified_labels <- function(n, certified_regions) {
  out <- integer(n)
  for (i in seq_along(certified_regions))
    out[certified_regions[[i]]$spot_indices] <- i
  out
}

# Mirror HSSC tree -> Wald p at every internal node (using observed_tree's
# stored spot_indices for each node).
wald_pvals_per_internal_node <- function(observed_tree, Z) {
  nt <- observed_tree$node_table
  internal <- nt[!nt$is_leaf, , drop = FALSE]
  if (nrow(internal) == 0L) return(data.frame())
  rows <- lapply(seq_len(nrow(internal)), function(i) {
    nid <- internal$node_id[i]
    lid <- internal$left_child_id[i]
    rid <- internal$right_child_id[i]
    li  <- observed_tree$spot_indices[[lid]]
    ri  <- observed_tree$spot_indices[[rid]]
    p   <- wald_node_pvalue(Z[li, , drop = FALSE], Z[ri, , drop = FALSE])
    data.frame(node_id = nid,
               left_child_id  = lid, right_child_id = rid,
               n_left = length(li), n_right = length(ri),
               wald_raw_p = p)
  })
  do.call(rbind, rows)
}

format_p_plain <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 1e-4) sprintf("p = %s", formatC(p, format = "e", digits = 1))
  else sprintf("p = %.3f", p)
}

# ---- HSSC tree helpers (ported from
# scripts/20260423_v0.2.3.1_makeplot_PoissonALT_UnevenSize_repviz.R) ----
# build_hssc_tbl_graph takes a result table with columns `node_id`, <p_col>
# and a sig_col (defaulting to "significant") so the same helper can render
# both the Wald and HSSC trees off the same per_node table.
build_hssc_tbl_graph <- function(observed_tree, result_table, p_col,
                                 sig_col = "significant",
                                 cl_labels = NULL) {
  nt <- observed_tree$node_table
  internal <- nt[!nt$is_leaf, , drop = FALSE]
  edges <- rbind(
    data.frame(from = internal$node_id, to = internal$left_child_id),
    data.frame(from = internal$node_id, to = internal$right_child_id)
  )
  p_lookup   <- setNames(result_table[[p_col]], result_table$node_id)
  sig_lookup <- setNames(result_table[[sig_col]], result_table$node_id)

  cluster_id <- rep(NA_integer_, nrow(nt))
  if (!is.null(cl_labels)) {
    for (i in which(nt$is_leaf)) {
      spots <- observed_tree$spot_indices[[ nt$node_id[i] ]]
      if (length(spots) > 0L)
        cluster_id[i] <- as.integer(cl_labels[spots[1]])
    }
  }

  nodes <- data.frame(
    name       = as.character(nt$node_id),
    node_id    = nt$node_id,
    is_leaf    = nt$is_leaf,
    p_val      = unname(p_lookup[as.character(nt$node_id)]),
    sig        = unname(sig_lookup[as.character(nt$node_id)]),
    cluster_id = cluster_id
  )
  nodes$fill_cat <- ifelse(
    nodes$is_leaf,
    ifelse(!is.na(nodes$cluster_id),
           sprintf("Cluster %d", nodes$cluster_id),
           NA_character_),
    ifelse(isTRUE(nodes$sig) | (!is.na(nodes$sig) & nodes$sig),
           "Significant", "Not significant")
  )
  nodes$lbl <- ifelse(!is.na(nodes$p_val),
                      sprintf("%d\np=%.3f", nodes$node_id, nodes$p_val),
                      as.character(nodes$node_id))
  edges$from <- as.character(edges$from)
  edges$to   <- as.character(edges$to)
  tidygraph::tbl_graph(nodes = nodes, edges = edges, directed = TRUE)
}

FILL_ALL <- c(
  CLUSTER_PALETTE,
  "Significant"     = unname(TREE_FILL[["sig"]]),
  "Not significant" = unname(TREE_FILL[["nonsig"]])
)

plot_tree_gg <- function(tg, title = NULL) {
  if (is.null(tg)) {
    return(ggplot() + annotate("text", x = 0, y = 0,
                               label = "(tree unavailable)",
                               size = 8 / .pt,
                               family = NATURE_FONT,
                               colour = "grey40") +
             labs(title = title) + nature_theme +
             theme(panel.border = element_blank(),
                   panel.grid   = element_blank(),
                   axis.text    = element_blank(),
                   axis.ticks   = element_blank(),
                   axis.title   = element_blank()))
  }
  ggraph::ggraph(tg, layout = "tree") +
    ggraph::geom_edge_link(edge_colour = "grey70", edge_width = 0.3) +
    ggraph::geom_node_point(aes(fill = fill_cat), shape = 21,
                            size = 2.8, colour = "grey30", stroke = 0.25) +
    ggraph::geom_node_text(aes(label = lbl), size = 7 / .pt,
                           family = NATURE_FONT,
                           vjust = 0.5, lineheight = 0.85) +
    scale_fill_manual(name     = NULL,
                      values   = FILL_ALL,
                      limits   = c(names(CLUSTER_PALETTE),
                                   "Significant", "Not significant"),
                      breaks   = c("Significant", "Not significant"),
                      drop     = FALSE,
                      na.value = TREE_FILL[["leaf"]]) +
    guides(fill = guide_legend(order = 1, nrow = 1, byrow = TRUE,
                               override.aes = list(size = 2,
                                                   colour = "grey30",
                                                   stroke = 0.25))) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = 0.15)) +
    coord_cartesian(clip = "off") +
    labs(title = title) +
    nature_theme +
    theme(aspect.ratio = 1,
          axis.text    = element_blank(),
          axis.ticks   = element_blank(),
          axis.title   = element_blank(),
          panel.grid   = element_blank(),
          panel.border = element_blank())
}

# ---- Nature theme (8 pt Helvetica, theme_bw, square panels) ----
nature_theme <- theme_bw(base_size = 8, base_family = NATURE_FONT) +
  theme(
    aspect.ratio       = 1,
    text               = element_text(family = NATURE_FONT, size = 8, colour = "black"),
    axis.title         = element_text(family = NATURE_FONT, size = 8, colour = "black"),
    axis.text          = element_blank(),
    axis.ticks         = element_blank(),
    strip.text         = element_text(family = NATURE_FONT, size = 8, colour = "black"),
    strip.background   = element_rect(fill = "grey92", colour = NA),
    legend.text        = element_text(family = NATURE_FONT, size = 8, colour = "black"),
    legend.title       = element_text(family = NATURE_FONT, size = 8, colour = "black"),
    legend.key.size    = unit(2.2, "mm"),
    legend.spacing.x   = unit(0.5, "mm"),
    legend.spacing.y   = unit(0.5, "mm"),
    legend.margin      = margin(0, 0, 0, 0),
    legend.box.margin  = margin(0, 0, 0, 0),
    legend.box.spacing = unit(1, "mm"),
    legend.position    = "bottom",
    legend.direction   = "horizontal",
    plot.title         = element_text(family = NATURE_FONT, size = 8,
                                      hjust = 0.5, face = "plain",
                                      colour = "black",
                                      margin = margin(b = 0.5, unit = "mm")),
    plot.margin        = margin(1, 1, 1, 1, "mm"),
    panel.grid         = element_blank()
  )

# ============================================================
# 1. Load data once
# ============================================================
message("[Task2/Ksweep] Fetching DLPFC via spatialLIBD...")
spe <- fetch_data(type = "spe")
spe_sub <- spe[, spe$sample_id == SAMPLE_ID]
message(sprintf("[Task2/Ksweep] Sample %s: %d genes x %d spots",
                SAMPLE_ID, nrow(spe_sub), ncol(spe_sub)))

ground_truth_all <- spe_sub$layer_guess_reordered
ground_truth     <- as.character(ground_truth_all)
ground_truth[is.na(ground_truth_all)] <- NA_character_

C_full <- t(as.matrix(counts(spe_sub)))
coords <- spatialCoords(spe_sub)
colnames(coords) <- c("x", "y")
X_full <- lognorm_cpm(C_full)

dec       <- modelGeneVar(spe_sub)
hvg_idx   <- order(dec$bio, decreasing = TRUE)[seq_len(min(N_HVG, nrow(dec)))]
hvg_names <- rownames(dec)[hvg_idx]
X         <- X_full[, hvg_names, drop = FALSE]
C_raw     <- C_full[, hvg_names, drop = FALSE]

message(sprintf("[Task2/Ksweep] HVG matrix: %d spots x %d genes", nrow(X), ncol(X)))

# ---- L3 interior mask ----
idx_L3 <- which(ground_truth == LAYER_TARGET)
idx_L2 <- which(ground_truth == LAYER_INNER)
idx_L4 <- which(ground_truth == LAYER_OUTER)

stopifnot(length(idx_L3) >= MIN_MASK_SPOTS,
          length(idx_L2) > 0L, length(idx_L4) > 0L)

cortical_depth <- compute_cortical_depth(
  coords[idx_L3, , drop = FALSE],
  coords[idx_L2, , drop = FALSE],
  coords[idx_L4, , drop = FALSE]
)

depth_lo_use <- DEPTH_LO; depth_hi_use <- DEPTH_HI
mask_local   <- cortical_depth >= depth_lo_use & cortical_depth <= depth_hi_use
if (sum(mask_local) < MIN_MASK_SPOTS) {
  depth_lo_use <- max(0, DEPTH_LO - DEPTH_WIDEN)
  depth_hi_use <- min(1, DEPTH_HI + DEPTH_WIDEN)
  mask_local <- cortical_depth >= depth_lo_use & cortical_depth <= depth_hi_use
}
mask_global_idx <- idx_L3[mask_local]

X_sub      <- X[mask_global_idx, , drop = FALSE]
coords_sub <- coords[mask_global_idx, , drop = FALSE]

message(sprintf("[Task2/Ksweep] L3 interior mask: %d spots (depth %.2f-%.2f)",
                nrow(X_sub), depth_lo_use, depth_hi_use))

# ---- Shared PCA basis for the Wald test (same dims as HSSC's CI_PCA) ----
Z_wald <- stats::prcomp(X_sub, center = TRUE, scale. = FALSE,
                         rank. = min(WALD_PCA_DIMS, ncol(X_sub),
                                     nrow(X_sub) - 1L))$x

# ============================================================
# 2. Per-K analysis
# ============================================================
run_one_K <- function(K) {
  tag <- sprintf("[Ksweep/K=%d]", K)
  message(sprintf("\n%s ======== K_overseg = %d ========", tag, K))

  set.seed(SEED_GLOBAL)
  banksy_result <- run_banksy_labels(
    X = X_sub, coords = coords_sub, q = K, seed = SEED_GLOBAL,
    pca_dims = CI_PCA_DIMS,
    banksy_args = list(lambda = BANKSY_LAMBDA,
                       k_geom = BANKSY_K_GEOM,
                       npcs   = BANKSY_NPCS),
    allow_fallback = TRUE
  )
  cl_labels <- banksy_result$labels
  message(sprintf("%s BANKSY cluster sizes: %s (method=%s)",
                  tag, paste(table(cl_labels), collapse = " / "),
                  banksy_result$method))

  message(sprintf("%s Running HSSC K0=%d, B=%d (%d cores)...",
                  tag, K, B_MC, N_CORES))

  hssc <- spa_sigtest_multicluster(
    X = X_sub, coords = coords_sub, K0 = K, B = B_MC, alpha = ALPHA,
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
  )

  hssc_cert <- build_certified_labels(nrow(coords_sub), hssc$certified_regions)
  n_hssc    <- length(unique(hssc_cert[hssc_cert != 0L]))

  hssc_root_p <- hssc$node_table$raw_p[
    hssc$node_table$node_id == hssc$observed_tree$root_id]
  hssc_root_sig <- hssc$node_table$significant[
    hssc$node_table$node_id == hssc$observed_tree$root_id]

  # ---- Wald p-values that mirror HSSC's internal-node splits ----
  wald_tab <- wald_pvals_per_internal_node(hssc$observed_tree, Z_wald)

  # `hssc$node_table` only contains internal (tested) nodes already; no need
  # to filter on is_leaf (which lives on observed_tree$node_table).
  hssc_int <- hssc$node_table[, c("node_id", "raw_p", "significant"),
                               drop = FALSE]
  names(hssc_int)[2:3] <- c("hssc_raw_p", "hssc_significant")
  per_node <- merge(wald_tab, hssc_int, by = "node_id", all.x = TRUE)
  per_node <- per_node[order(per_node$node_id), ]
  per_node$wald_significant <- !is.na(per_node$wald_raw_p) &
                                per_node$wald_raw_p < ALPHA

  message(sprintf("%s HSSC: %d certified domain(s), root p=%.6g (sig=%s)",
                  tag, n_hssc, hssc_root_p, as.character(hssc_root_sig)))
  message(sprintf("%s Wald rejects %d / %d internal nodes",
                  tag, sum(per_node$wald_significant, na.rm = TRUE),
                  nrow(per_node)))

  list(
    K                = K,
    cl_labels        = cl_labels,
    banksy_result    = banksy_result,
    hssc             = hssc,
    hssc_cert        = hssc_cert,
    n_hssc_certified = n_hssc,
    hssc_root_p      = hssc_root_p,
    hssc_root_sig    = hssc_root_sig,
    per_node         = per_node
  )
}

per_K_results <- list()
for (K in K_OVERSEG_GRID) {
  per_K_results[[as.character(K)]] <- tryCatch(
    run_one_K(K),
    error = function(e) {
      message(sprintf("[Ksweep/K=%d] FAILED: %s", K, e$message))
      NULL
    }
  )
}

per_K_results <- Filter(Negate(is.null), per_K_results)
stopifnot(length(per_K_results) > 0L)

# ============================================================
# 3. Save aggregated outputs
# ============================================================
summary_rows <- lapply(per_K_results, function(r) {
  data.frame(
    sample_id            = SAMPLE_ID,
    K_overseg            = r$K,
    n_mask_spots         = nrow(coords_sub),
    n_internal_nodes     = nrow(r$per_node),
    n_wald_significant   = sum(r$per_node$wald_significant, na.rm = TRUE),
    n_hssc_significant   = sum(r$per_node$hssc_significant, na.rm = TRUE),
    n_hssc_certified     = r$n_hssc_certified,
    hssc_root_pval       = r$hssc_root_p,
    hssc_root_significant = as.character(r$hssc_root_sig),
    alpha                = ALPHA,
    B_MC                 = B_MC,
    stringsAsFactors     = FALSE
  )
})
summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(output_dir, "K_sweep_summary.csv"),
          row.names = FALSE)

per_node_all <- do.call(rbind, lapply(per_K_results, function(r) {
  cbind(K_overseg = r$K, r$per_node)
}))
write.csv(per_node_all, file.path(output_dir, "K_sweep_per_node_pvalues.csv"),
          row.names = FALSE)

saveRDS(list(
    sample_id        = SAMPLE_ID,
    coords           = coords,
    coords_sub       = coords_sub,
    ground_truth     = ground_truth,
    mask_global_idx  = mask_global_idx,
    cortical_depth   = cortical_depth,
    K_grid           = K_OVERSEG_GRID,
    per_K_results    = per_K_results,
    summary          = summary_df,
    settings         = list(
      depth_lo = depth_lo_use, depth_hi = depth_hi_use,
      banksy_lambda = BANKSY_LAMBDA, banksy_k_geom = BANKSY_K_GEOM,
      banksy_npcs = BANKSY_NPCS,
      kernel = KERNEL, ci_pca_dims = CI_PCA_DIMS,
      wald_pca_dims = WALD_PCA_DIMS,
      alpha = ALPHA, B_MC = B_MC, N_HVG = N_HVG)
  ),
  file.path(output_dir,
    sprintf("dlpfc_%s_task2_K_sweep_results.rds", SAMPLE_ID)))

message(sprintf("\n========== K-sweep summary (%s) ==========", SAMPLE_ID))
print(summary_df)

# ============================================================
# 4. Figure A: L3-interior context (90 mm wide, 1 x 2 panels).
#    Panel 1: full slice coloured by ground-truth layer
#             (legend collected at the bottom).
#    Panel 2: L3 interior highlight, no legend (relies on title).
# ============================================================
df_layers <- data.frame(
  x     = coords[, 1],
  y     = coords[, 2],
  layer = factor(ground_truth, levels = names(layer_palette))
)

p_layers <- ggplot(df_layers, aes(x = x, y = y, color = layer)) +
  geom_point(size = PT_MASK, shape = 16, na.rm = FALSE) +
  scale_color_manual(name = NULL, values = layer_palette,
                     na.value = "grey90", drop = FALSE,
                     na.translate = FALSE) +
  scale_y_reverse() +
  guides(color = guide_legend(nrow = 2, byrow = TRUE,
                              override.aes = list(size = 1.2))) +
  labs(title = "Layers", x = NULL, y = NULL) +
  nature_theme

l3_status <- rep("Other", nrow(coords))
l3_status[ground_truth == LAYER_TARGET] <- "L3 (other)"
l3_status[mask_global_idx]              <- "L3 interior"
l3_status <- factor(l3_status, levels = c("Other", "L3 (other)", "L3 interior"))
l3_order <- order(l3_status)  # bottom-up Z-order

df_l3 <- data.frame(
  x      = coords[l3_order, 1],
  y      = coords[l3_order, 2],
  status = l3_status[l3_order]
)

p_l3 <- ggplot(df_l3, aes(x = x, y = y, color = status)) +
  geom_point(size = PT_MASK, shape = 16) +
  scale_color_manual(name = NULL,
                     values = c("L3 interior" = LAYER3_COLOR,
                                "L3 (other)"  = LAYER3_OTHER_COLOR,
                                "Other"       = OTHER_COLOR),
                     guide = "none") +
  scale_y_reverse() +
  labs(title = "L3 interior", x = NULL, y = NULL) +
  nature_theme

figA <- (p_layers + p_l3) +
  plot_layout(nrow = 1, ncol = 2, guides = "collect") &
  theme(legend.position = "bottom",
        legend.box      = "horizontal")

figA_path <- file.path(output_dir,
  sprintf("dlpfc_%s_task2_figA_l3_context.pdf", SAMPLE_ID))

ggsave(figA_path, figA,
       width = FIG_WIDTH_MM, height = 55,
       units = "mm", device = "pdf")

message(sprintf("\n[Ksweep] Figure A saved: %s  (%.1f x 55 mm)",
                figA_path, FIG_WIDTH_MM))

# ============================================================
# 5. Figure B: K-sweep trees (90 mm wide, 3 rows x 4 cols of data panels
#    plus a top header row with column titles and a narrow left column
#    with row labels "K = 2" / "K = 3" / "K = 4").
#    Cols: Oversegmentation / HC-Wald / SpaSigClust certified /
#    SpaSigClust tree. The collected bottom legend shows the cluster
#    palette (from the oversegmentation panels) plus Significant /
#    Not significant (from the tree panels), stacked on two rows.
# ============================================================
make_overseg_panel <- function(r, show_legend = TRUE) {
  df <- data.frame(
    x = coords_sub[, 1], y = coords_sub[, 2],
    cluster = factor(paste0("Cluster ", r$cl_labels),
                     levels = names(CLUSTER_PALETTE))
  )
  ggplot(df, aes(x = x, y = y, color = cluster)) +
    geom_point(size = PT_MASK, shape = 16) +
    scale_color_manual(name = NULL, values = CLUSTER_PALETTE, drop = FALSE,
                       na.translate = FALSE,
                       guide = if (show_legend) "legend" else "none") +
    scale_y_reverse() +
    guides(color = if (show_legend)
             guide_legend(order = 2, nrow = 1, byrow = TRUE,
                          override.aes = list(size = 1.2))
           else "none") +
    labs(title = NULL, x = NULL, y = NULL) +
    nature_theme
}

make_wald_tree_panel <- function(r) {
  result_table <- data.frame(
    node_id     = r$per_node$node_id,
    wald_raw_p  = r$per_node$wald_raw_p,
    significant = r$per_node$wald_significant
  )
  tg <- build_hssc_tbl_graph(r$hssc$observed_tree, result_table,
                             p_col = "wald_raw_p", sig_col = "significant",
                             cl_labels = r$cl_labels)
  plot_tree_gg(tg, title = NULL)
}

make_certified_panel <- function(r) {
  df <- data.frame(
    x = coords_sub[, 1], y = coords_sub[, 2],
    certified = factor(ifelse(r$hssc_cert > 0L, "Certified L3", "Not certified"),
                       levels = c("Certified L3", "Not certified"))
  )
  ggplot(df, aes(x = x, y = y, color = certified)) +
    geom_point(size = PT_MASK, shape = 16) +
    scale_color_manual(name = NULL,
                       values = c("Certified L3"  = LAYER3_COLOR,
                                  "Not certified" = "grey80"),
                       breaks = "Certified L3",
                       drop = FALSE,
                       guide = "none") +
    scale_y_reverse() +
    labs(title = NULL, x = NULL, y = NULL) +
    nature_theme
}

make_hssc_tree_panel <- function(r) {
  result_table <- data.frame(
    node_id     = r$per_node$node_id,
    hssc_raw_p  = r$per_node$hssc_raw_p,
    significant = r$per_node$hssc_significant
  )
  tg <- build_hssc_tbl_graph(r$hssc$observed_tree, result_table,
                             p_col = "hssc_raw_p", sig_col = "significant",
                             cl_labels = r$cl_labels)
  plot_tree_gg(tg, title = NULL)
}

# ---- Column / row header helpers (text-only ggplots) ----
# `coord_cartesian(clip = "off")` lets long column titles (e.g. "SpaSigClust
# certified") overflow the narrow column cell, and lets the short "K = N" row
# labels render in full even when the left column is narrow.
col_hdr <- function(lbl) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = lbl,
             family = NATURE_FONT, size = 8 / .pt,
             lineheight = 0.95, hjust = 0.5, vjust = 0.5) +
    xlim(0, 1) + ylim(0, 1) +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0, "mm"))
}

row_hdr <- function(lbl) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = lbl,
             family = NATURE_FONT, size = 8 / .pt,
             hjust = 0.5, vjust = 0.5) +
    xlim(0, 1) + ylim(0, 1) +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0, "mm"))
}

blank_plot <- ggplot() + theme_void()

# Build the 5-column grid: [row_hdr | overseg | wald | certified | hssc]
# with a top header row.
header_cells <- list(
  blank_plot,
  col_hdr("Over-\nsegmentation"),
  col_hdr("HC-Wald"),
  col_hdr("SpaSigClust\ncertified"),
  col_hdr("SpaSigClust\ntree")
)

data_cells <- list()
for (i in seq_along(per_K_results)) {
  r <- per_K_results[[i]]
  data_cells <- c(data_cells, list(
    row_hdr(sprintf("K = %d", r$K)),
    make_overseg_panel(r, show_legend = (i == length(per_K_results))),
    make_wald_tree_panel(r),
    make_certified_panel(r),
    make_hssc_tree_panel(r)
  ))
}

n_K <- length(per_K_results)
figB <- wrap_plots(c(header_cells, data_cells),
                   nrow = n_K + 1L, ncol = 5L,
                   byrow = TRUE,
                   widths  = c(0.25, 1, 1, 1, 1),
                   heights = c(0.28, rep(1, n_K))) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        legend.box      = "vertical",
        legend.box.just = "center")

figB_path <- file.path(output_dir,
  sprintf("dlpfc_%s_task2_figB_K_sweep_trees.pdf", SAMPLE_ID))

ggsave(figB_path, figB,
       width = FIG_WIDTH_MM, height = 100,
       units = "mm", device = "pdf")

message(sprintf("[Ksweep] Figure B saved: %s  (%.1f x 100 mm)",
                figB_path, FIG_WIDTH_MM))
message(sprintf("[Ksweep] Summary CSV: %s",
                file.path(output_dir, "K_sweep_summary.csv")))
message(sprintf("[Ksweep] Per-node CSV: %s",
                file.path(output_dir, "K_sweep_per_node_pvalues.csv")))
message("[Ksweep] Done.")
