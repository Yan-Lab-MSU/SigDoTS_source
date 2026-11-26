# 20260625_v0.2.4_DLPFC_Task2_NegaticeControl_LAYER3_BANKSY_K_sweep_scSHC.R
# Nature-style Task 2 K-sweep remake with scSHC panels.
#
# Inputs:
#   results/.../dlpfc_151673_task2_K_sweep_results.rds
#
# Outputs:
#   - dlpfc_151673_task2_figA_l3_context.pdf
#   - dlpfc_151673_task2_figA_l3_context_source.rds
#   - dlpfc_151673_task2_figB_K_sweep_trees.pdf
#   - dlpfc_151673_task2_figB_K_sweep_trees_source.rds
#
# FigA is exported at 1/3 * 180 mm = 60 mm.
# FigB is exported at 1/2 * 180 mm = 90 mm.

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
invisible(utils::globalVariables(c(
  ".data"
)))
mm_to_in <- function(x) x / 25.4

# ---- Settings ----
SAMPLE_ID <- "151673"
N_HVG <- 2000L
ALPHA <- 0.05
DEPTH_LO <- 0.25
DEPTH_HI <- 0.75
LAYER_TARGET <- "Layer3"
LAYER_INNER <- "Layer2"
LAYER_OUTER <- "Layer4"

NATURE_FONT <- "Helvetica"
FIGA_WIDTH_MM <- 180 / 3
FIGA_HEIGHT_MM <- 60
FIGB_WIDTH_MM <- 180 * 2 / 3
FIGB_HEIGHT_MM <- 100
PT_MASK <- 0.22

RESULTS_ROOT <- "/home/guanao/Projects/spaSigClust/results"
output_dir <- file.path(
  RESULTS_ROOT,
  sprintf("20260625_spaSigClustHC_DLPFC_%s_v0.2.4_Task2_NegativeControl_LAYER3_BANKSY_K_sweep_depth%.2f-%.2f",
          SAMPLE_ID, DEPTH_LO, DEPTH_HI)
)
rds_path <- file.path(output_dir, sprintf("dlpfc_%s_task2_K_sweep_results.rds", SAMPLE_ID))
stopifnot(file.exists(rds_path))

figA_path <- file.path(output_dir, sprintf("dlpfc_%s_task2_figA_l3_context.pdf", SAMPLE_ID))
figB_path <- file.path(output_dir, sprintf("dlpfc_%s_task2_figB_K_sweep_trees.pdf", SAMPLE_ID))

layer_palette <- setNames(
  as.character(wesanderson::wes_palette("Zissou1", 7, type = "continuous")),
  c("Layer1", "Layer2", "Layer3", "Layer4", "Layer5", "Layer6", "WM")
)
LAYER3_COLOR <- unname(layer_palette["Layer3"])
LAYER3_OTHER_COLOR <- grDevices::colorRampPalette(c(LAYER3_COLOR, "white"))(4)[2]
OTHER_COLOR <- "grey85"

CLUSTER_PALETTE <- setNames(
  as.character(wesanderson::wes_palette("GrandBudapest1", 4)),
  paste0("Cluster ", 1:4)
)

TREE_NODE_COLOURS <- c(
  leaf = "#BDBDBD",
  sig = "#00A08A",
  nsig = "#F98400",
  untested = "white"
)

FILL_ALL <- c(
  CLUSTER_PALETTE,
  "Significant" = unname(TREE_NODE_COLOURS[["sig"]]),
  "Not significant" = unname(TREE_NODE_COLOURS[["nsig"]]),
  "Untested" = unname(TREE_NODE_COLOURS[["untested"]])
)

SCSHC_TREE_FILL_ALL <- c(
  CLUSTER_PALETTE,
  "Significant" = unname(TREE_NODE_COLOURS[["sig"]]),
  "Not significant" = unname(TREE_NODE_COLOURS[["nsig"]]),
  "Untested" = unname(TREE_NODE_COLOURS[["untested"]])
)

SCSHC_PAL_FN <- function(levels_chr) {
  base <- wesanderson::wes_palette("Royal1", 4, type = "discrete")
  n <- length(levels_chr)
  if (n <= length(base)) {
    setNames(base[seq_len(n)], levels_chr)
  } else {
    setNames(grDevices::colorRampPalette(base)(n), levels_chr)
  }
}

nature_theme <- theme_bw(base_size = 7, base_family = NATURE_FONT) +
  theme(
    aspect.ratio = 1,
    text = element_text(family = NATURE_FONT, size = 7, colour = "black"),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    strip.text = element_text(family = NATURE_FONT, size = 7, colour = "black"),
    strip.background = element_rect(fill = "grey92", colour = NA),
    legend.title = element_text(family = NATURE_FONT, size = 7, colour = "black"),
    legend.text = element_text(family = NATURE_FONT, size = 7, colour = "black"),
    legend.key.size = unit(2.0, "mm"),
    legend.spacing.x = unit(0.4, "mm"),
    legend.spacing.y = unit(0.4, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(0.6, "mm"),
    legend.position = "bottom",
    plot.title = element_blank(),
    plot.margin = margin(0.6, 0.6, 0.6, 0.6, "mm"),
    panel.grid = element_blank()
  )

# ---- Helpers ----
lognorm_cpm <- function(C, scale = 1e4) {
  lib <- rowSums(C)
  lib[lib == 0] <- 1
  log1p(scale * sweep(C, 1, lib, "/"))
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

build_scshc_comparison_tree <- function(data_mat, bs_labels_char, sc_tree) {
  pseudobulk <- aggregate(t(as.matrix(data_mat)), by = list(bs_labels_char), sum)
  rownames(pseudobulk) <- pseudobulk[, 1]
  pseudobulk <- pseudobulk[, 2:ncol(pseudobulk), drop = FALSE]
  pseudobulk <- sweep(pseudobulk, 1, rowSums(pseudobulk), "/")

  dend <- as.dendrogram(hclust(dist(pseudobulk), method = "ward.D"))
  counter <- -1L

  make_node <- function(d, sc_node = NULL) {
    is_leaf <- isTRUE(attr(d, "leaf"))
    if (is_leaf) {
      return(list(
        label = as.character(attr(d, "label")),
        raw_p = NA_real_,
        tested = FALSE,
        is_leaf = TRUE,
        children = list()
      ))
    }

    counter <<- counter + 1L
    raw_p <- parse_scshc_node_pval(sc_node)
    tested <- !is.na(raw_p)
    sc_children <- if (!is.null(sc_node) && !isTRUE(sc_node$isLeaf)) sc_node$children else list()

    children <- vector("list", length(d))
    for (i in seq_along(d)) {
      child_sc <- if (length(sc_children) >= i) sc_children[[i]] else NULL
      children[[i]] <- make_node(d[[i]], child_sc)
    }

    list(
      label = if (tested) as.character(counter) else "",
      raw_p = raw_p,
      tested = tested,
      is_leaf = FALSE,
      children = children
    )
  }

  make_node(dend, sc_tree)
}

scshc_comparison_tree_to_tidygraph <- function(comparison_tree, alpha = 0.05) {
  if (is.null(comparison_tree)) return(NULL)

  nodes_list <- list()
  edges_list <- list()
  counter <- 0L
  traverse <- function(node, parent_id = NA) {
    counter <<- counter + 1L
    my_id <- counter
    nodes_list[[my_id]] <<- list(
      id = my_id,
      label = node$label %||% "",
      is_leaf = isTRUE(node$is_leaf),
      tested = isTRUE(node$tested),
      raw_p = node$raw_p %||% NA_real_
    )
    if (!is.na(parent_id)) edges_list[[length(edges_list) + 1L]] <<- c(parent_id, my_id)
    for (child in node$children %||% list()) traverse(child, my_id)
  }
  traverse(comparison_tree)

  nodes <- data.frame(
    name = vapply(nodes_list, function(x) as.character(x$id), character(1)),
    raw_lab = vapply(nodes_list, function(x) x$label, character(1)),
    is_leaf = vapply(nodes_list, function(x) x$is_leaf, logical(1)),
    tested = vapply(nodes_list, function(x) x$tested, logical(1)),
    raw_p = vapply(nodes_list, function(x) x$raw_p, numeric(1)),
    stringsAsFactors = FALSE
  )
  nodes$status <- ifelse(
    nodes$is_leaf, "leaf",
    ifelse(!nodes$tested, "untested",
           ifelse(!is.na(nodes$raw_p) & nodes$raw_p < alpha, "sig", "nsig"))
  )
  nodes$fill_cat <- ifelse(
    nodes$is_leaf,
    paste0("Cluster ", nodes$raw_lab),
    ifelse(!nodes$tested, "Untested",
           ifelse(!is.na(nodes$raw_p) & nodes$raw_p < alpha,
                  "Significant", "Not significant"))
  )
  nodes$label <- ifelse(
    nodes$is_leaf,
    nodes$raw_lab,
    ifelse(nodes$tested, sprintf("%s\np=%.3f", nodes$raw_lab, nodes$raw_p), "")
  )
  nodes$lbl <- nodes$label

  edges <- if (length(edges_list) > 0L) {
    data.frame(
      from = as.character(vapply(edges_list, `[`, integer(1), 1L)),
      to = as.character(vapply(edges_list, `[`, integer(1), 2L)),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(from = character(0), to = character(0), stringsAsFactors = FALSE)
  }
  tidygraph::tbl_graph(nodes = nodes, edges = edges, directed = TRUE)
}

build_hssc_tbl_graph <- function(observed_tree, result_table, p_col,
                                 sig_col = "significant",
                                 cl_labels = NULL) {
  nt <- observed_tree$node_table
  internal <- nt[!nt$is_leaf, , drop = FALSE]
  edges <- rbind(
    data.frame(from = internal$node_id, to = internal$left_child_id),
    data.frame(from = internal$node_id, to = internal$right_child_id)
  )
  p_lookup <- setNames(result_table[[p_col]], result_table$node_id)
  sig_lookup <- setNames(result_table[[sig_col]], result_table$node_id)

  cluster_id <- rep(NA_integer_, nrow(nt))
  if (!is.null(cl_labels)) {
    for (i in which(nt$is_leaf)) {
      spots <- observed_tree$spot_indices[[nt$node_id[i]]]
      if (length(spots) > 0L) cluster_id[i] <- as.integer(cl_labels[spots[1]])
    }
  }

  nodes <- data.frame(
    name = as.character(nt$node_id),
    node_id = nt$node_id,
    is_leaf = nt$is_leaf,
    p_val = unname(p_lookup[as.character(nt$node_id)]),
    sig = unname(sig_lookup[as.character(nt$node_id)]),
    cluster_id = cluster_id
  )
  nodes$fill_cat <- ifelse(
    nodes$is_leaf,
    ifelse(!is.na(nodes$cluster_id), sprintf("Cluster %d", nodes$cluster_id), NA_character_),
    ifelse(is.na(nodes$p_val) | is.na(nodes$sig), "Untested",
           ifelse(nodes$sig, "Significant", "Not significant"))
  )
  nodes$lbl <- ifelse(!is.na(nodes$p_val),
                      sprintf("%d\np=%.3f", nodes$node_id, nodes$p_val),
                      as.character(nodes$node_id))
  edges$from <- as.character(edges$from)
  edges$to <- as.character(edges$to)
  tidygraph::tbl_graph(nodes = nodes, edges = edges, directed = TRUE)
}

tree_panel <- function(tg) {
  if (is.null(tg)) {
    return(ggplot() +
             annotate("text", x = 0, y = 0, label = "tree unavailable",
                      size = 7 / .pt, family = NATURE_FONT, colour = "grey40") +
             nature_theme +
             theme(panel.border = element_blank()))
  }
  ggraph::ggraph(tg, layout = "tree") +
    ggraph::geom_edge_link(edge_colour = "grey70", edge_width = 0.25) +
    ggraph::geom_node_point(aes(fill = .data$fill_cat), shape = 21,
                            size = 1.8, colour = "grey30", stroke = 0.2) +
    ggraph::geom_node_text(aes(label = .data$lbl), size = 7 / .pt,
                           family = NATURE_FONT, vjust = 0.5,
                           lineheight = 0.8) +
    scale_fill_manual(
      name = NULL,
      values = FILL_ALL,
      limits = c(names(CLUSTER_PALETTE), "Significant", "Not significant", "Untested"),
      breaks = c("Significant", "Not significant", "Untested"),
      drop = FALSE,
      na.value = TREE_NODE_COLOURS[["leaf"]]
    ) +
    scale_x_continuous(expand = expansion(mult = 0.08)) +
    scale_y_continuous(expand = expansion(mult = 0.10)) +
    coord_cartesian(clip = "off") +
    nature_theme +
    theme(panel.border = element_blank())
}

scshc_tree_panel <- function(tg) {
  if (is.null(tg)) {
    return(ggplot() +
             annotate("text", x = 0, y = 0, label = "scSHC unavailable",
                      size = 7 / .pt, family = NATURE_FONT, colour = "grey40") +
             nature_theme +
             theme(panel.border = element_blank()))
  }
  ggraph::ggraph(tg, layout = "tree") +
    ggraph::geom_edge_diagonal(edge_colour = "grey60", edge_width = 0.25) +
    ggraph::geom_node_point(aes(fill = .data$fill_cat), shape = 21,
                            size = 1.8, colour = "grey25", stroke = 0.2) +
    ggraph::geom_node_text(aes(label = .data$label), size = 7 / .pt,
                           family = NATURE_FONT, lineheight = 0.8,
                           colour = "grey10") +
    scale_fill_manual(
      name = NULL,
      values = SCSHC_TREE_FILL_ALL,
      limits = c(names(CLUSTER_PALETTE), "Significant", "Not significant", "Untested"),
      breaks = c("Significant", "Not significant", "Untested"),
      drop = FALSE,
      na.value = TREE_NODE_COLOURS[["leaf"]]
    ) +
    scale_x_continuous(expand = expansion(mult = 0.08)) +
    scale_y_continuous(expand = expansion(mult = 0.10)) +
    coord_cartesian(clip = "off") +
    nature_theme +
    theme(panel.border = element_blank())
}

text_cell <- function(lbl, size = 7, face = "plain") {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = lbl,
             family = NATURE_FONT, size = size / .pt, fontface = face,
             lineheight = 0.95, hjust = 0.5, vjust = 0.5) +
    xlim(0, 1) + ylim(0, 1) +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0, "mm"))
}

# ---- Load results and rebuild scSHC comparison trees ----
message("[Nature remake] Loading K-sweep RDS...")
res <- readRDS(rds_path)
per_K_results <- res$per_K_results
summary_df <- res$summary
coords <- res$coords
coords_sub <- res$coords_sub
ground_truth <- res$ground_truth
mask_global_idx <- res$mask_global_idx

message("[Nature remake] Fetching DLPFC counts for scSHC comparison trees...")
spe <- fetch_data(type = "spe")
spe_sub <- spe[, spe$sample_id == SAMPLE_ID]
C_full <- t(as.matrix(counts(spe_sub)))
X_full <- lognorm_cpm(C_full)
dec <- modelGeneVar(spe_sub)
hvg_idx <- order(dec$bio, decreasing = TRUE)[seq_len(min(N_HVG, nrow(dec)))]
hvg_names <- rownames(dec)[hvg_idx]
C_raw <- C_full[, hvg_names, drop = FALSE]
C_raw_sub <- C_raw[mask_global_idx, , drop = FALSE]
data_mat <- prepare_scshc_counts(C_raw_sub)

for (nm in names(per_K_results)) {
  r <- per_K_results[[nm]]
  per_K_results[[nm]]$sc$comparison_tree <- tryCatch(
    build_scshc_comparison_tree(data_mat, as.character(r$cl_labels), r$sc$tree),
    error = function(e) {
      message(sprintf("[Nature remake/K=%s] scSHC comparison tree error: %s", nm, conditionMessage(e)))
      NULL
    }
  )
}

# ---- FigA source and plot ----
df_layers <- data.frame(
  x = coords[, 1],
  y = coords[, 2],
  layer = factor(ground_truth, levels = names(layer_palette))
)

l3_status <- rep("Other", nrow(coords))
l3_status[ground_truth == LAYER_TARGET] <- "L3 (other)"
l3_status[mask_global_idx] <- "L3 interior"
l3_status <- factor(l3_status, levels = c("Other", "L3 (other)", "L3 interior"))
l3_order <- order(l3_status)
df_l3 <- data.frame(
  x = coords[l3_order, 1],
  y = coords[l3_order, 2],
  status = l3_status[l3_order]
)

p_layers <- ggplot(df_layers, aes(x = .data[["x"]], y = .data[["y"]],
                                  color = .data[["layer"]])) +
  geom_point(size = PT_MASK, shape = 16, na.rm = FALSE) +
  scale_color_manual(name = NULL, values = layer_palette,
                     na.value = "grey90", drop = FALSE,
                     na.translate = FALSE) +
  scale_y_reverse() +
  guides(color = guide_legend(nrow = 2, byrow = TRUE,
                              override.aes = list(size = 1.0))) +
  nature_theme

p_l3 <- ggplot(df_l3, aes(x = .data[["x"]], y = .data[["y"]],
                          color = .data[["status"]])) +
  geom_point(size = PT_MASK, shape = 16) +
  scale_color_manual(
    name = NULL,
    values = c("L3 interior" = LAYER3_COLOR,
               "L3 (other)" = LAYER3_OTHER_COLOR,
               "Other" = OTHER_COLOR),
    guide = "none"
  ) +
  scale_y_reverse() +
  nature_theme

figA <- (p_layers + p_l3) +
  plot_layout(nrow = 1, ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")

ggsave(figA_path, figA, device = "pdf",
       width = mm_to_in(FIGA_WIDTH_MM), height = mm_to_in(FIGA_HEIGHT_MM),
       units = "in")
saveRDS(
  list(df_layers = df_layers, df_l3 = df_l3,
       dimensions_mm = c(width = FIGA_WIDTH_MM, height = FIGA_HEIGHT_MM)),
  sub("\\.pdf$", "_source.rds", figA_path)
)
message(sprintf("[Nature remake] FigA saved: %s (%.1f x %.1f mm)",
                figA_path, FIGA_WIDTH_MM, FIGA_HEIGHT_MM))

# ---- FigB panels ----
make_overseg_panel <- function(r, show_legend = TRUE) {
  df <- data.frame(
    x = coords_sub[, 1],
    y = coords_sub[, 2],
    cluster = factor(paste0("Cluster ", r$cl_labels), levels = names(CLUSTER_PALETTE))
  )
  ggplot(df, aes(x = .data[["x"]], y = .data[["y"]],
                 color = .data[["cluster"]])) +
    geom_point(size = PT_MASK, shape = 16) +
    scale_color_manual(name = NULL, values = CLUSTER_PALETTE, drop = FALSE,
                       na.translate = FALSE,
                       guide = if (show_legend) "legend" else "none") +
    scale_y_reverse() +
    guides(color = if (show_legend) {
      guide_legend(order = 2, nrow = 1, byrow = TRUE,
                   override.aes = list(size = 1.0))
    } else {
      "none"
    }) +
    nature_theme
}

make_wald_tree_panel <- function(r) {
  result_table <- data.frame(
    node_id = r$per_node$node_id,
    wald_raw_p = r$per_node$wald_raw_p,
    significant = r$per_node$wald_significant
  )
  tg <- build_hssc_tbl_graph(r$hssc$observed_tree, result_table,
                             p_col = "wald_raw_p", sig_col = "significant",
                             cl_labels = r$cl_labels)
  tree_panel(tg)
}

make_certified_panel <- function(r) {
  df <- data.frame(
    x = coords_sub[, 1],
    y = coords_sub[, 2],
    certified = factor(ifelse(r$hssc_cert > 0L, "Certified L3", "Not certified"),
                       levels = c("Certified L3", "Not certified"))
  )
  ggplot(df, aes(x = .data[["x"]], y = .data[["y"]],
                 color = .data[["certified"]])) +
    geom_point(size = PT_MASK, shape = 16) +
    scale_color_manual(name = NULL,
                       values = c("Certified L3" = LAYER3_COLOR,
                                  "Not certified" = "grey80"),
                       breaks = "Certified L3",
                       drop = FALSE,
                       guide = "none") +
    scale_y_reverse() +
    nature_theme
}

make_hssc_tree_panel <- function(r) {
  result_table <- data.frame(
    node_id = r$per_node$node_id,
    hssc_raw_p = r$per_node$hssc_raw_p,
    significant = r$per_node$hssc_significant
  )
  tg <- build_hssc_tbl_graph(r$hssc$observed_tree, result_table,
                             p_col = "hssc_raw_p", sig_col = "significant",
                             cl_labels = r$cl_labels)
  tree_panel(tg)
}

make_scshc_certified_panel <- function(r) {
  if (is.null(r$sc_cert) || anyNA(r$sc_cert)) {
    return(ggplot() +
             annotate("text", x = 0, y = 0, label = "scSHC unavailable",
                      size = 7 / .pt, family = NATURE_FONT, colour = "grey40") +
             nature_theme +
             theme(panel.border = element_blank()))
  }
  sc_levels <- as.character(sort(unique(r$sc_cert)))
  df <- data.frame(
    x = coords_sub[, 1],
    y = coords_sub[, 2],
    scSHC = factor(as.character(r$sc_cert), levels = sc_levels)
  )
  ggplot(df, aes(x = .data[["x"]], y = .data[["y"]],
                 color = .data[["scSHC"]])) +
    geom_point(size = PT_MASK, shape = 16) +
    scale_color_manual(name = NULL, values = SCSHC_PAL_FN(sc_levels), guide = "none") +
    scale_y_reverse() +
    nature_theme
}

make_scshc_tree_panel <- function(r) {
  tg <- scshc_comparison_tree_to_tidygraph(r$sc$comparison_tree, alpha = ALPHA)
  tree_panel(tg)
}

header_cells <- list(
  text_cell(""),
  text_cell("Over-segmentation"),
  text_cell("HC-Wald"),
  text_cell("SpaSigClust\ncert."),
  text_cell("SpaSigClust\ntree"),
  text_cell("scSHC\ncert."),
  text_cell("scSHC\ntree")
)

data_cells <- list()
for (i in seq_along(per_K_results)) {
  r <- per_K_results[[i]]
  data_cells <- c(data_cells, list(
    text_cell(sprintf("K=%d", r$K), size = 7, face = "bold"),
    make_overseg_panel(r, show_legend = (i == length(per_K_results))),
    make_wald_tree_panel(r),
    make_certified_panel(r),
    make_hssc_tree_panel(r),
    make_scshc_certified_panel(r),
    make_scshc_tree_panel(r)
  ))
}

n_K <- length(per_K_results)
figB <- wrap_plots(c(header_cells, data_cells),
                   nrow = n_K + 1L, ncol = 7L,
                   byrow = TRUE,
                   widths = c(0.20, rep(1, 6)),
                   heights = c(0.22, rep(1, n_K))) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        legend.box = "vertical",
        legend.box.just = "center")

ggsave(figB_path, figB, device = "pdf",
       width = mm_to_in(FIGB_WIDTH_MM), height = mm_to_in(FIGB_HEIGHT_MM),
       units = "in")
saveRDS(
  list(coords_sub = coords_sub,
       per_K_results = per_K_results,
       summary = summary_df,
       dimensions_mm = c(width = FIGB_WIDTH_MM, height = FIGB_HEIGHT_MM),
       rows = "K_overseg",
       columns = c("oversegmentation", "wald_tree", "spasigclust_certified",
                   "spasigclust_tree", "scshc_certified", "scshc_tree")),
  sub("\\.pdf$", "_source.rds", figB_path)
)
message(sprintf("[Nature remake] FigB saved: %s (%.1f x %.1f mm)",
                figB_path, FIGB_WIDTH_MM, FIGB_HEIGHT_MM))

message("[Nature remake] Done.")
