# 20260625_v0.2.4_DLPFC_Task3_Discovery_LAYER6_BANKSY.R
# Task 3: Layer 6 substructure discovery on DLPFC.
# Uses BANKSY spatially-aware clustering.
#
# Workflow:
#   1. Load full DLPFC dataset via spatialLIBD (once).
#   2. For each section (151673, 151674, 151675, 151676):
#      a. Subset to full Layer 6 only.
#      b. Cluster with K=3 BANKSY (mild oversegmentation).
#      c. Run HSSC (ours) to test whether the Layer 6 splits are certified.
#      d. Run scSHC baseline for comparison.
#      e. Produce a 6-panel figure and save per-section results.
#   3. Print cross-section summary table.
#
# Rationale: Layer 6 is a plausible site for subtle within-layer
# structure. We use mild K=3 oversegmentation within Layer 6 and test
# whether certified subdomains emerge reproducibly across adjacent
# sections/donors.
#
# Sections (donor 3):
#   151673, 151674 -- discovery pair (directly adjacent serial sections)
#   151675, 151676 -- confirmation pair (same donor, ~300 um away)
#
# Expected outcome: HSSC may certify 2-3 Layer 6 subdomains if real
# substructure exists. Cross-section reproducibility is assessed
# by comparing per-section results downstream.

suppressPackageStartupMessages({
  library(spatialLIBD)
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(scran)
  library(scuttle)
  library(ggplot2)
  library(igraph)
  library(Matrix)
  library(patchwork)
  library(ggraph)
  library(tidygraph)
  library(wesanderson)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ---- CLI ----
.cli_args      <- commandArgs(trailingOnly = TRUE)
MAKE_PLOT_ONLY <- "--make-plot-only" %in% .cli_args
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
K_OVERSEG      <- 3L
ALPHA          <- 0.05
B_MIN          <- 20L
B_MAX          <- 120L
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

prepare_scshc_counts <- function(C_raw) {
  mat <- t(C_raw)
  rownames(mat) <- paste0("Gene", seq_len(nrow(mat)))
  colnames(mat) <- paste0("Spot", seq_len(ncol(mat)))
  mat
}

parse_scshc_node_pval <- function(node) {
  if (is.null(node)) return(NA_real_)
  m <- regmatches(node$name, regexpr("[0-9.eE+-]+$", node$name))
  if (length(m) == 0L) return(NA_real_)
  val <- suppressWarnings(as.numeric(m))
  if (is.na(val)) NA_real_ else val
}

build_scshc_comparison_tree <- function(data_mat, bs_labels_char, sc_tree) {
  pseudobulk <- aggregate(t(as.matrix(data_mat)),
                          by = list(bs_labels_char), sum)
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

    sc_children <- if (!is.null(sc_node) && !isTRUE(sc_node$isLeaf)) {
      sc_node$children
    } else {
      list()
    }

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

run_scshc_on_counts <- function(C_raw, bs_labels_char, alpha, num_pcs) {
  n <- length(bs_labels_char)
  na_out <- list(certified = rep(NA_character_, n), root_p = NA_real_,
                 tree = NULL, comparison_tree = NULL)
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
  comparison_tree <- tryCatch(
    build_scshc_comparison_tree(data_mat, bs_labels_char, result[[2]]),
    error = function(e) {
      message("  [scSHC] comparison tree error: ", conditionMessage(e))
      NULL
    }
  )
  list(certified = certified, root_p = root_p, tree = result[[2]],
       comparison_tree = comparison_tree)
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
  lay      <- igraph::layout_as_tree(g, root = which(node_ids == observed_tree$root_id))
  p_map    <- setNames(node_table_results$raw_p,       node_table_results$node_id)
  sig_map  <- setNames(node_table_results$significant, node_table_results$node_id)
  leaf_map <- setNames(nt$is_leaf,                     nt$node_id)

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
  v_lab <- gsub("^Node ", "N", node_df$label)
  v_lab <- gsub("^Cluster ", "C", v_lab)
  igraph::plot.igraph(g, layout = lay,
    vertex.label = v_lab, vertex.color = v_col,
    vertex.size = 22, vertex.label.cex = 0.65,
    edge.arrow.mode = 0, main = title)
}

plot_scshc_comparison_tree_text <- function(comparison_tree, tree = NULL,
                                            title = "scSHC Tree") {
  g <- tryCatch(scshc_comparison_tree_to_tidygraph(comparison_tree,
                                                   alpha = ALPHA),
                error = function(e) NULL)
  if (is.null(g)) {
    return(plot_scshc_tree_text(tree, title = title))
  }

  lay <- igraph::layout_as_tree(g, root = 1)
  node_df <- igraph::vertex_attr(g)
  v_col <- unname(TREE_NODE_COLOURS[node_df$status])
  v_col[is.na(v_col)] <- "#BDBDBD"
  igraph::plot.igraph(g, layout = lay,
    vertex.label = node_df$label, vertex.color = v_col,
    vertex.size = 22, vertex.label.cex = 0.65,
    edge.arrow.mode = 0, main = title)
}

layer_palette <- c(
  "Layer1" = "#E41A1C", "Layer2" = "#377EB8", "Layer3" = "#4DAF4A",
  "Layer4" = "#984EA3", "Layer5" = "#FF7F00", "Layer6" = "#FFFF33",
  "WM"     = "#A65628"
)

# ============================================================
# Nature-style palettes / themes / panel builders for the
# combined 4 x 6 figure (mirrors A1 orientation + HSSC colors).
# ============================================================

# Match A1 (Track A): superficial = teal, deep = orange (Darjeeling 1).
HSSC_PAL <- c(`superficial-L6` = "#00A08A",
              `deep-L6`        = "#F98400",
              `unassigned`     = "#BDBDBD",
              `domain-1`       = "#7570B3")

# Match A1: BANKSY K=3 with Cavalcanti1 (3 distinct hues).
BANKSY_PAL <- setNames(
  wesanderson::wes_palette("Cavalcanti1", 3, type = "discrete"),
  c("1", "2", "3")
)

# scSHC clusters: a different wes palette (Royal1) so it's visually
# distinct from BANKSY (Cavalcanti1) and from HSSC (teal/orange).
SCSHC_PAL_FN <- function(levels_chr) {
  base <- wesanderson::wes_palette("Royal1", 4, type = "discrete")
  n <- length(levels_chr)
  if (n <= 4L) {
    setNames(base[seq_len(n)], levels_chr)
  } else {
    setNames(grDevices::colorRampPalette(base)(n), levels_chr)
  }
}

# HSSC / scSHC tree node colors (sig + non-sig + leaf), aligned with
# A1 HSSC palette so the entire row reads as one story.
TREE_NODE_COLOURS <- c(leaf = "#BDBDBD",
                       sig  = "#00A08A",
                       nsig = "#F98400",
                       untested = "white")

mm_to_in <- function(x) x / 25.4

# ---- align_subdomains (ported from Track A MakePlot) ----
# Given full-tissue coords + ground-truth layers + L6-only coords +
# integer hssc_cert (0 = uncertified, >=1 = certified domains), returns
# a list with $superficial = domain id closer to Layer5 and $deep =
# domain id closer to WM.  Returns NULL if there are not exactly 2
# certified domains.
align_subdomains <- function(coords_full, ground_truth, coords_sub,
                             hssc_cert, k_nn = 20L) {
  l5_idx <- which(ground_truth == "Layer5")
  wm_idx <- which(ground_truth == "WM")
  if (length(l5_idx) == 0L || length(wm_idx) == 0L) return(NULL)
  l5_xy <- coords_full[l5_idx, , drop = FALSE]
  wm_xy <- coords_full[wm_idx, , drop = FALSE]
  cert_levels <- sort(unique(hssc_cert[hssc_cert != 0L]))
  if (length(cert_levels) != 2L) return(NULL)
  per_dom <- lapply(cert_levels, function(d) {
    sel <- which(hssc_cert == d)
    centroid <- colMeans(coords_sub[sel, , drop = FALSE])
    d_l5 <- sqrt(rowSums((sweep(l5_xy, 2, centroid, "-"))^2))
    d_wm <- sqrt(rowSums((sweep(wm_xy, 2, centroid, "-"))^2))
    k <- min(k_nn, length(d_l5), length(d_wm))
    list(domain = d, n = length(sel), centroid = centroid,
         mean_dist_l5 = mean(sort(d_l5)[seq_len(k)]),
         mean_dist_wm = mean(sort(d_wm)[seq_len(k)]))
  })
  d1 <- per_dom[[1]]; d2 <- per_dom[[2]]
  s1 <- d1$mean_dist_wm - d1$mean_dist_l5
  s2 <- d2$mean_dist_wm - d2$mean_dist_l5
  if (s1 > s2) list(superficial = d1$domain, deep = d2$domain)
  else         list(superficial = d2$domain, deep = d1$domain)
}

# ---- Themes ----
theme_pub_spatial <- function(base = 8) {
  theme_bw(base_size = base) +
    theme(
      aspect.ratio    = 1,
      panel.grid      = element_blank(),
      axis.text       = element_blank(),
      axis.ticks      = element_blank(),
      axis.title      = element_blank(),
      panel.border    = element_rect(colour = "grey30",
                                     linewidth = 0.3, fill = NA),
      plot.title      = element_text(size = base, hjust = 0.5,
                                     margin = margin(0, 0, 1, 0)),
      plot.tag        = element_text(size = base, face = "plain",
                                     angle = 90,
                                     hjust = 0.5, vjust = 0.5),
      plot.tag.position = "left",
      plot.margin     = margin(1, 1, 1, 1, "mm"),
      legend.text     = element_text(size = base),
      legend.title    = element_text(size = base),
      legend.key.size = unit(2.5, "mm"),
      legend.position = "bottom",
      legend.box      = "horizontal",
      legend.margin   = margin(0, 0, 0, 0)
    )
}

theme_pub_tree <- function(base = 8) {
  theme_void(base_size = base) +
    theme(
      aspect.ratio    = 1,
      plot.title      = element_text(size = base, hjust = 0.5,
                                     margin = margin(0, 0, 1, 0)),
      plot.margin     = margin(1, 1, 1, 1, "mm"),
      legend.position = "none"
    )
}

# ---- ggraph tree builders ----
hssc_tree_to_tidygraph <- function(observed_tree, node_table_results) {
  nt <- observed_tree$node_table
  internal <- nt[!nt$is_leaf, , drop = FALSE]
  edges <- rbind(
    data.frame(from = as.character(internal$node_id),
               to   = as.character(internal$left_child_id)),
    data.frame(from = as.character(internal$node_id),
               to   = as.character(internal$right_child_id))
  )
  p_map   <- setNames(node_table_results$raw_p,       node_table_results$node_id)
  sig_map <- setNames(node_table_results$significant, node_table_results$node_id)
  nodes <- data.frame(
    name   = as.character(nt$node_id),
    is_leaf = nt$is_leaf,
    raw_p   = unname(p_map[as.character(nt$node_id)]),
    sig     = unname(sig_map[as.character(nt$node_id)]),
    stringsAsFactors = FALSE
  )
  nodes$status <- ifelse(nodes$is_leaf, "leaf",
                  ifelse(isTRUE_vec(nodes$sig), "sig", "nsig"))
  nodes$label <- ifelse(
    nodes$is_leaf, nodes$name,
    ifelse(is.na(nodes$raw_p), nodes$name,
           sprintf("%s\np=%.3f", nodes$name, nodes$raw_p))
  )
  igraph::graph_from_data_frame(d = edges, vertices = nodes,
                                directed = TRUE)
}

# Vectorized isTRUE for logicals possibly carrying NA.
isTRUE_vec <- function(x) !is.na(x) & x

scshc_tree_to_tidygraph <- function(sc_tree, alpha = 0.05) {
  if (is.null(sc_tree)) return(NULL)
  nodes_list <- list(); edges_list <- list(); counter <- 0L
  traverse <- function(node, parent_id = NA) {
    counter <<- counter + 1L
    my_id <- counter
    nodes_list[[my_id]] <<- list(
      id = my_id, name = node$name, is_leaf = isTRUE(node$isLeaf)
    )
    if (!is.na(parent_id))
      edges_list[[length(edges_list) + 1L]] <<- c(parent_id, my_id)
    for (child in node$children) traverse(child, my_id)
  }
  traverse(sc_tree)

  # Internal scSHC names look like "Node N: P" where N is the internal
  # split id and P is the test's p-value.  Leaves look like
  # "Cluster K" or "Cluster K: P" (we ignore any trailing P at leaves).
  parse_internal <- function(nm) {
    m_id <- regmatches(nm, regexpr("(?<=Node )[0-9]+", nm, perl = TRUE))
    m_p  <- regmatches(nm, regexpr(":\\s*[0-9.eE+-]+$", nm))
    id   <- if (length(m_id) > 0L) m_id else NA_character_
    p    <- if (length(m_p)  > 0L)
              suppressWarnings(as.numeric(sub("^:\\s*", "", m_p)))
            else NA_real_
    list(id = id, p = p)
  }
  parse_leaf_id <- function(nm) {
    m <- regmatches(nm, regexpr("(?<=Cluster )[0-9]+", nm, perl = TRUE))
    if (length(m) > 0L) m else nm
  }

  raw_lab <- vapply(nodes_list, function(x) x$name, character(1))
  is_leaf <- vapply(nodes_list, function(x) x$is_leaf, logical(1))
  internal_parsed <- lapply(seq_along(raw_lab), function(i) {
    if (is_leaf[i]) list(id = NA_character_, p = NA_real_)
    else parse_internal(raw_lab[i])
  })
  raw_p <- vapply(internal_parsed, function(x) x$p, numeric(1))
  int_id <- vapply(internal_parsed, function(x) x$id, character(1))

  display_id <- ifelse(is_leaf,
                       vapply(raw_lab, parse_leaf_id, character(1)),
                       int_id)
  display_id[is.na(display_id) | display_id == ""] <-
    vapply(nodes_list, function(x) as.character(x$id),
           character(1))[is.na(display_id) | display_id == ""]

  nodes <- data.frame(
    name    = vapply(nodes_list, function(x) as.character(x$id), character(1)),
    raw_lab = raw_lab,
    is_leaf = is_leaf,
    raw_p   = raw_p,
    stringsAsFactors = FALSE
  )
  # Match SpaSigClust tree coloring: leaf grey, sig (p < alpha) teal,
  # otherwise orange.  When p is unknown for an internal node, mark it
  # nsig so it shows up but does not claim significance.
  nodes$status <- ifelse(
    nodes$is_leaf, "leaf",
    ifelse(!is.na(nodes$raw_p) & nodes$raw_p < alpha, "sig", "nsig")
  )
  # Internal: "id\np=0.025" (matches SpaSigClust); leaves: just the
  # cluster number.
  nodes$label <- ifelse(
    nodes$is_leaf,
    display_id,
    ifelse(is.na(nodes$raw_p),
           display_id,
           sprintf("%s\np=%.3f", display_id, nodes$raw_p))
  )
  if (length(edges_list) > 0L) {
    edges <- data.frame(
      from = as.character(vapply(edges_list, `[`, integer(1), 1L)),
      to   = as.character(vapply(edges_list, `[`, integer(1), 2L)),
      stringsAsFactors = FALSE
    )
  } else {
    edges <- data.frame(from = character(0), to = character(0),
                        stringsAsFactors = FALSE)
  }
  igraph::graph_from_data_frame(d = edges, vertices = nodes,
                                directed = TRUE)
}

scshc_comparison_tree_to_tidygraph <- function(comparison_tree,
                                               alpha = 0.05) {
  if (is.null(comparison_tree)) return(NULL)

  nodes_list <- list(); edges_list <- list(); counter <- 0L
  traverse <- function(node, parent_id = NA) {
    counter <<- counter + 1L
    my_id <- counter
    nodes_list[[my_id]] <<- list(
      id      = my_id,
      label   = node$label %||% "",
      is_leaf = isTRUE(node$is_leaf),
      tested  = isTRUE(node$tested),
      raw_p   = node$raw_p %||% NA_real_
    )
    if (!is.na(parent_id)) {
      edges_list[[length(edges_list) + 1L]] <<- c(parent_id, my_id)
    }
    for (child in node$children %||% list()) traverse(child, my_id)
  }
  traverse(comparison_tree)

  nodes <- data.frame(
    name    = vapply(nodes_list, function(x) as.character(x$id),
                     character(1)),
    raw_lab = vapply(nodes_list, function(x) x$label, character(1)),
    is_leaf = vapply(nodes_list, function(x) x$is_leaf, logical(1)),
    tested  = vapply(nodes_list, function(x) x$tested, logical(1)),
    raw_p   = vapply(nodes_list, function(x) x$raw_p, numeric(1)),
    stringsAsFactors = FALSE
  )
  nodes$status <- ifelse(
    nodes$is_leaf, "leaf",
    ifelse(!nodes$tested, "untested",
           ifelse(!is.na(nodes$raw_p) & nodes$raw_p < alpha, "sig", "nsig"))
  )
  nodes$label <- ifelse(
    nodes$is_leaf,
    nodes$raw_lab,
    ifelse(nodes$tested,
           sprintf("%s\np=%.3f", nodes$raw_lab, nodes$raw_p),
           "")
  )

  if (length(edges_list) > 0L) {
    edges <- data.frame(
      from = as.character(vapply(edges_list, `[`, integer(1), 1L)),
      to   = as.character(vapply(edges_list, `[`, integer(1), 2L)),
      stringsAsFactors = FALSE
    )
  } else {
    edges <- data.frame(from = character(0), to = character(0),
                        stringsAsFactors = FALSE)
  }
  igraph::graph_from_data_frame(d = edges, vertices = nodes,
                                directed = TRUE)
}

ggraph_tree_panel <- function(g, base = 8) {
  if (is.null(g) || igraph::vcount(g) == 0L) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "scSHC unavailable",
                 size = base / ggplot2::.pt, colour = "grey40") +
        coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1)) +
        theme_pub_tree(base)
    )
  }
  ggraph::ggraph(g, layout = "tree") +
    ggraph::geom_edge_diagonal(edge_width = 0.3, colour = "grey40") +
    ggraph::geom_node_point(aes(fill = status),
                            shape = 21, size = 5, stroke = 0.2,
                            colour = "grey20") +
    ggraph::geom_node_text(aes(label = label),
                           size = base / ggplot2::.pt,
                           lineheight = 0.85,
                           colour = "grey10") +
    scale_fill_manual(values = TREE_NODE_COLOURS,
                      breaks = c("sig", "nsig", "untested", "leaf"),
                      labels = c("certified split",
                                 "non-significant",
                                 "untested internal",
                                 "leaf"),
                      name   = NULL,
                      drop   = FALSE) +
    coord_cartesian(clip = "off") +
    theme_pub_tree(base)
}

# ---- build_section_df ----
# Combines per-spot info from a Task3 RDS into a single long data frame
# keyed by spot index in the section.  Adds:
#   - full-tissue coords (x, y)
#   - layer guess
#   - is_l6_mask (TRUE for Layer 6 spots)
#   - bs_label (BANKSY K=3) -- NA outside the L6 mask
#   - hssc_label : superficial-L6 / deep-L6 / unassigned (after
#                  align_subdomains).  Falls back to "domain-1" /
#                  "unassigned" when alignment is not possible.
#   - sc_label : scSHC integer-as-character or NA for spots outside
#                the L6 mask, or NA across the whole section if scSHC
#                returned NA.
build_section_df <- function(sid, res) {
  n_spots <- nrow(res$coords)
  hssc_label <- rep("not-L6", n_spots)
  align <- align_subdomains(coords_full  = res$coords,
                            ground_truth = res$ground_truth,
                            coords_sub   = res$coords_sub,
                            hssc_cert    = res$hssc_cert)
  if (!is.null(align)) {
    hssc_label[res$mask_global_idx[res$hssc_cert == align$superficial]] <-
      "superficial-L6"
    hssc_label[res$mask_global_idx[res$hssc_cert == align$deep]] <-
      "deep-L6"
  } else {
    cert_levels <- sort(unique(res$hssc_cert[res$hssc_cert != 0L]))
    if (length(cert_levels) == 1L) {
      hssc_label[res$mask_global_idx[res$hssc_cert == cert_levels]] <-
        "domain-1"
    }
  }
  hssc_label[res$mask_global_idx[res$hssc_cert == 0L]] <- "unassigned"

  bs_label <- rep(NA_character_, n_spots)
  if (length(res$bs_labels) == length(res$mask_global_idx)) {
    bs_label[res$mask_global_idx] <- as.character(res$bs_labels)
  }

  sc_label <- rep(NA_character_, n_spots)
  if (!is.null(res$sc_cert) && !anyNA(res$sc_cert) &&
      length(res$sc_cert) == length(res$mask_global_idx)) {
    sc_label[res$mask_global_idx] <- as.character(res$sc_cert)
  }

  data.frame(
    sample_id   = sid,
    x           = res$coords[, 1],
    y           = res$coords[, 2],
    layer_guess = as.character(res$ground_truth),
    is_l6_mask  = seq_len(n_spots) %in% res$mask_global_idx,
    bs_label    = bs_label,
    hssc_label  = hssc_label,
    sc_label    = sc_label,
    stringsAsFactors = FALSE
  )
}

# ---- Per-panel ggplot builders ----
.col_titles <- c(
  "Manual layers + L6",
  "BANKSY K=3 (L6)",
  "SpaSigClust L6 split",
  "SpaSigClust tree",
  "scSHC clusters (L6)",
  "scSHC tree"
)

panel_layers_full <- function(df, sid, is_first_row, is_first_col) {
  df1 <- df
  df1$layer_guess <- factor(df1$layer_guess,
                            levels = names(layer_palette))
  l6_pts <- df1[which(df1$layer_guess == "Layer6"), , drop = FALSE]
  p <- ggplot(df1, aes(x = x, y = y, colour = layer_guess)) +
    geom_point(size = 0.18, stroke = 0, shape = 16,
               na.rm = TRUE) +
    geom_point(data = l6_pts, aes(x = x, y = y),
               inherit.aes = FALSE,
               shape = 1, size = 0.55, stroke = 0.12,
               colour = "black") +
    scale_colour_manual(values = layer_palette,
                        name   = "Manual layer",
                        drop   = FALSE,
                        na.translate = FALSE,
                        guide  = guide_legend(
                          override.aes = list(size = 1.4),
                          nrow = 1, byrow = TRUE,
                          keyheight = unit(2.5, "mm"))) +
    scale_y_reverse() +
    coord_cartesian(clip = "off") +
    theme_pub_spatial(8)
  if (is_first_row) p <- p + labs(title = .col_titles[1])
  if (is_first_col) p <- p + labs(tag = sid)
  p
}

panel_banksy <- function(df, sid, is_first_row, is_first_col) {
  d <- df[df$is_l6_mask, , drop = FALSE]
  d$bs_label <- factor(d$bs_label, levels = c("1", "2", "3"))
  p <- ggplot(d, aes(x = x, y = y, colour = bs_label)) +
    geom_point(size = 0.7, stroke = 0, shape = 16, na.rm = TRUE) +
    scale_colour_manual(values = BANKSY_PAL,
                        name   = "BANKSY K=3",
                        drop   = FALSE, na.value = "grey85",
                        labels = c("1" = "BANKSY-1",
                                   "2" = "BANKSY-2",
                                   "3" = "BANKSY-3"),
                        guide  = guide_legend(
                          override.aes = list(size = 1.4),
                          nrow = 1, byrow = TRUE,
                          keyheight = unit(2.5, "mm"))) +
    scale_y_reverse() +
    coord_cartesian(clip = "off") +
    theme_pub_spatial(8)
  if (is_first_row) p <- p + labs(title = .col_titles[2])
  if (is_first_col) p <- p + labs(tag = sid)
  p
}

panel_hssc <- function(df, sid, is_first_row, is_first_col) {
  d <- df[df$is_l6_mask, , drop = FALSE]
  d$hssc_label <- factor(d$hssc_label,
                         levels = c("superficial-L6", "deep-L6",
                                    "domain-1", "unassigned"))
  p <- ggplot(d, aes(x = x, y = y, colour = hssc_label)) +
    geom_point(size = 0.7, stroke = 0, shape = 16, na.rm = TRUE) +
    scale_colour_manual(values = HSSC_PAL,
                        name   = "SpaSigClust L6 split",
                        drop   = FALSE, na.value = "grey85",
                        guide  = guide_legend(
                          override.aes = list(size = 1.4),
                          nrow = 1, byrow = TRUE,
                          keyheight = unit(2.5, "mm"))) +
    scale_y_reverse() +
    coord_cartesian(clip = "off") +
    theme_pub_spatial(8)
  if (is_first_row) p <- p + labs(title = .col_titles[3])
  if (is_first_col) p <- p + labs(tag = sid)
  p
}

panel_scshc <- function(df, sid, is_first_row, is_first_col) {
  d <- df[df$is_l6_mask, , drop = FALSE]
  if (all(is.na(d$sc_label))) {
    p <- ggplot() +
      annotate("text", x = 0, y = 0, label = "scSHC\nunavailable",
               size = 8 / ggplot2::.pt, colour = "grey40",
               lineheight = 0.9) +
      coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1)) +
      theme_pub_spatial(8)
    if (is_first_row) p <- p + labs(title = .col_titles[5])
    if (is_first_col) p <- p + labs(tag = sid)
    return(p)
  }
  lvls <- sort(unique(d$sc_label))
  pal <- SCSHC_PAL_FN(lvls)
  d$sc_label <- factor(d$sc_label, levels = lvls)
  p <- ggplot(d, aes(x = x, y = y, colour = sc_label)) +
    geom_point(size = 0.7, stroke = 0, shape = 16, na.rm = TRUE) +
    scale_colour_manual(values = pal,
                        name   = "scSHC clusters",
                        drop   = FALSE, na.value = "grey85",
                        labels = setNames(paste0("scSHC-", lvls), lvls),
                        guide  = guide_legend(
                          override.aes = list(size = 1.4),
                          nrow = 1, byrow = TRUE,
                          keyheight = unit(2.5, "mm"))) +
    scale_y_reverse() +
    coord_cartesian(clip = "off") +
    theme_pub_spatial(8)
  if (is_first_row) p <- p + labs(title = .col_titles[5])
  if (is_first_col) p <- p + labs(tag = sid)
  p
}

panel_hssc_tree <- function(res, sid, is_first_row) {
  g <- tryCatch(
    hssc_tree_to_tidygraph(res$hssc$observed_tree, res$hssc$node_table),
    error = function(e) NULL
  )
  p <- ggraph_tree_panel(g, base = 8)
  if (is_first_row) p <- p + labs(title = .col_titles[4])
  p
}

panel_scshc_tree <- function(res, sid, is_first_row) {
  alpha <- (res$summary$alpha[1] %||% ALPHA)
  g <- tryCatch(
    scshc_comparison_tree_to_tidygraph(res$sc$comparison_tree,
                                       alpha = alpha),
    error = function(e) NULL
  )
  if (is.null(g)) {
    g <- tryCatch(scshc_tree_to_tidygraph(res$sc$tree),
                  error = function(e) NULL)
  }
  p <- ggraph_tree_panel(g, base = 8)
  if (is_first_row) p <- p + labs(title = .col_titles[6])
  p
}

# ---- Combined 4 x 6 PDF ----
make_combined_task3_pdf <- function(per_section, out_pdf,
                                    width_mm = 180, height_mm = 150) {
  sids <- names(per_section)
  panels <- list()
  for (i in seq_along(sids)) {
    sid <- sids[i]; res <- per_section[[sid]]
    if (is.null(res)) next
    df <- build_section_df(sid, res)
    is_first <- i == 1L
    panels <- c(panels, list(
      panel_layers_full(df, sid, is_first, TRUE),
      panel_banksy     (df, sid, is_first, FALSE),
      panel_hssc       (df, sid, is_first, FALSE),
      panel_hssc_tree  (res, sid, is_first),
      panel_scshc      (df, sid, is_first, FALSE),
      panel_scshc_tree (res, sid, is_first)
    ))
  }
  if (length(panels) == 0L) {
    warning("[Task3] no panels built; skipping combined PDF.")
    return(invisible(NULL))
  }
  combined <- patchwork::wrap_plots(panels, ncol = 6, byrow = TRUE) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom",
          legend.box      = "horizontal",
          legend.margin   = margin(0, 0, 0, 0))

  message(sprintf("[Task3] writing combined PDF: %s (%g x %g mm)",
                  out_pdf, width_mm, height_mm))
  pdf(file = out_pdf,
      width  = mm_to_in(width_mm),
      height = mm_to_in(height_mm), onefile = FALSE)
  print(combined)
  invisible(dev.off())
}

# ============================================================
# Per-section analysis function
# ============================================================
run_task3_section <- function(spe, sample_id) {

  tag <- sprintf("[Task3/%s]", sample_id)
  message(sprintf("\n%s ======== Starting section %s ========", tag, sample_id))

  output_dir <- file.path(RESULTS_ROOT,
    sprintf("%s_spaSigClustHC_DLPFC_%s_v0.2.4_Task3_Discovery_LAYER6_BANKSY_K=%d", today, sample_id, K_OVERSEG))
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

  # -- Subset to full Layer 6 only --
  mask_global_idx <- which(ground_truth == "Layer6")
  message(sprintf("%s Layer 6 spots: %d", tag, length(mask_global_idx)))

  if (length(mask_global_idx) < MIN_MASK_SPOTS) {
    warning(sprintf("%s Too few Layer 6 spots (%d < %d), skipping.",
                    tag, length(mask_global_idx), MIN_MASK_SPOTS))
    return(NULL)
  }

  X_sub      <- X[mask_global_idx, , drop = FALSE]
  C_raw_sub  <- C_raw[mask_global_idx, , drop = FALSE]
  coords_sub <- coords[mask_global_idx, , drop = FALSE]

  message(sprintf("%s Layer 6 subset: %d spots x %d genes", tag, nrow(X_sub), ncol(X_sub)))

  # -- BANKSY K=3 clustering --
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

  # -- HSSC (K0=3) --
  message(sprintf("%s Running HSSC K0=%d (%d cores)...", tag, K_OVERSEG, N_CORES))

  hssc <- tryCatch(
    spa_sigtest_multicluster(
      X = X_sub, coords = coords_sub, K0 = K_OVERSEG,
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
    error = function(e) { message(sprintf("%s HSSC error: %s", tag, e$message)); NULL }
  )

  if (is.null(hssc)) {
    warning(sprintf("%s HSSC failed, skipping.", tag))
    return(NULL)
  }

  bs_labels_chr <- as.character(cl_labels)
  bs_labels_int <- as.integer(factor(bs_labels_chr))
  hssc_cert     <- build_certified_labels(nrow(coords_sub), hssc$certified_regions)
  n_hssc        <- length(unique(hssc_cert[hssc_cert != 0L]))

  hssc_root_p <- hssc$node_table$raw_p[
    hssc$node_table$node_id == hssc$observed_tree$root_id]
  hssc_root_sig <- hssc$node_table$significant[
    hssc$node_table$node_id == hssc$observed_tree$root_id]

  domain_sizes <- if (n_hssc > 0L) {
    tab <- table(hssc_cert[hssc_cert != 0L])
    paste(sprintf("D%s=%d", names(tab), as.integer(tab)), collapse = ", ")
  } else {
    "none"
  }

  message(sprintf("%s HSSC root p=%.6g (sig=%s), certified domains: %d [%s]",
                  tag, hssc_root_p, as.character(hssc_root_sig), n_hssc, domain_sizes))

  # -- scSHC baseline --
  message(sprintf("%s Running scSHC baseline...", tag))
  sc <- run_scshc_on_counts(C_raw_sub, bs_labels_chr,
                            alpha = ALPHA, num_pcs = CI_PCA_DIMS)
  sc_cert_int <- if (anyNA(sc$certified)) {
    rep(NA_integer_, nrow(coords_sub))
  } else {
    as.integer(factor(sc$certified))
  }
  n_sc <- if (anyNA(sc_cert_int)) NA_integer_ else length(unique(sc_cert_int))

  message(sprintf("%s scSHC root p=%.6g, certified domains: %s",
                  tag,
                  ifelse(is.na(sc$root_p), NA_real_, sc$root_p),
                  ifelse(is.na(n_sc), "NA", as.character(n_sc))))

  # -- Save results --
  message(sprintf("%s Saving results to %s", tag, output_dir))

  summary_df <- data.frame(
    sample_id             = sample_id,
    n_spots_full          = nrow(X),
    n_layer6_spots        = nrow(X_sub),
    n_hvg                 = ncol(X),
    K_overseg             = K_OVERSEG,
    clustering_method     = banksy_result$method,
    n_hssc_certified      = n_hssc,
    n_scshc_certified     = ifelse(is.na(n_sc), NA_integer_, n_sc),
    hssc_domain_sizes     = domain_sizes,
    hssc_root_pval        = hssc_root_p,
    hssc_root_significant = as.character(hssc_root_sig),
    scshc_root_p          = sc$root_p,
    alpha                 = ALPHA,
    B_min                 = B_MIN,
    B_max                 = B_MAX,
    stringsAsFactors      = FALSE
  )

  write.csv(summary_df,
    file.path(output_dir, sprintf("dlpfc_%s_task3_summary.csv", sample_id)),
    row.names = FALSE)

  write.csv(hssc$node_table,
    file.path(output_dir, sprintf("dlpfc_%s_task3_hssc_node_table.csv", sample_id)),
    row.names = FALSE)

  saveRDS(list(
      summary      = summary_df,
      hssc         = hssc,
      sc           = sc,
      cl_labels    = cl_labels,
      bs_labels    = bs_labels_int,
      hssc_cert    = hssc_cert,
      sc_cert      = sc_cert_int,
      mask_global_idx = mask_global_idx,
      coords       = coords,
      coords_sub   = coords_sub,
      ground_truth = ground_truth,
      settings     = list(
        K_OVERSEG = K_OVERSEG, B_min = B_MIN, B_max = B_MAX,
        alpha = ALPHA, N_HVG = N_HVG,
        kernel = KERNEL, ci_pca_dims = CI_PCA_DIMS,
        cluster_method = CLUSTER_METHOD,
        banksy_lambda = BANKSY_LAMBDA, banksy_k_geom = BANKSY_K_GEOM,
        banksy_npcs = BANKSY_NPCS)
    ),
    file.path(output_dir, sprintf("dlpfc_%s_task3_results.rds", sample_id)))

  # -- Visualization: 6-panel figure --
  png_path <- file.path(output_dir,
    sprintf("dlpfc_%s_task3_layer6_discovery.png", sample_id))
  grDevices::png(filename = png_path, width = 3200, height = 2000, res = 180)
  graphics::par(mfrow = c(2, 3), mar = c(3.5, 3.5, 3.5, 1.5))

  gt_display <- ground_truth
  gt_display[is.na(gt_display)] <- "NA"
  full_palette <- c(layer_palette, "NA" = "grey90")
  gt_col <- full_palette[gt_display]
  gt_col[is.na(gt_col)] <- "grey90"

  plot(coords[, 1], coords[, 2],
       col = gt_col, pch = 16, cex = 0.9,
       asp = 1, xlab = "x (pixel)", ylab = "y (pixel)",
       main = sprintf("Layers + L6 Region (%s)", sample_id))
  points(coords_sub[, 1], coords_sub[, 2],
         col = "black", pch = 1, cex = 1.2, lwd = 1.2)
  legend("topright",
         legend = c(names(layer_palette), "NA", "L6 region"),
         col    = c(unname(layer_palette), "grey90", "black"),
         pch    = c(rep(16, length(layer_palette) + 1L), 1),
         bty = "n", cex = 0.6)

  plot_domain_map(coords_sub, bs_labels_int,
    main = sprintf("K=%d BANKSY Clustering (L6)", K_OVERSEG), cex = 2.2)

  plot_domain_map(coords_sub, hssc_cert,
    main = sprintf("HSSC Certified  K=%d  (p=%.3g)", n_hssc, hssc_root_p), cex = 2.2)

  plot_hssc_tree(hssc$observed_tree, hssc$node_table,
    title = "HSSC Tree + p-values")

  if (anyNA(sc_cert_int)) {
    plot.new()
    text(0.5, 0.5, "scSHC certified: NA", cex = 1.2, col = "grey40")
  } else {
    plot_domain_map(coords_sub, sc_cert_int,
      main = sprintf("scSHC Certified  K=%d", n_sc), cex = 2.2)
  }

  plot_scshc_comparison_tree_text(sc$comparison_tree, sc$tree,
                                  title = "scSHC Tree")

  grDevices::dev.off()
  message(sprintf("%s Figure saved: %s", tag, png_path))

  # -- Per-section summary --
  message(sprintf("\n%s ---- Section %s Summary ----", tag, sample_id))
  message(sprintf("%s Layer 6 spots: %d  |  HVGs: %d  |  K=%d BANKSY (method=%s)",
                  tag, nrow(X_sub), ncol(X), K_OVERSEG, banksy_result$method))
  message(sprintf("%s HSSC: %d certified domains [%s], root p=%.6g (sig=%s)",
                  tag, n_hssc, domain_sizes, hssc_root_p, as.character(hssc_root_sig)))
  message(sprintf("%s scSHC: %s certified domains, root p=%s",
                  tag,
                  ifelse(is.na(n_sc), "NA", as.character(n_sc)),
                  ifelse(is.na(sc$root_p), "NA", sprintf("%.6g", sc$root_p))))
  message(sprintf("%s Conclusion: HSSC %s at alpha=%.2f, recovered %d certified Layer 6 subdomain(s)",
                  tag,
                  ifelse(!is.na(hssc_root_p) && hssc_root_p < ALPHA, "REJECT", "no reject"),
                  ALPHA, n_hssc))

  summary_df
}

# ============================================================
# 1. Load full dataset once (skipped in --make-plot-only)
# ============================================================
if (!MAKE_PLOT_ONLY) {
  message("[Task3] Fetching data via spatialLIBD::fetch_data('spe')...")
  spe <- fetch_data(type = "spe")
  message(sprintf("[Task3] Full dataset: %d genes x %d spots across %d samples",
                  nrow(spe), ncol(spe), length(unique(spe$sample_id))))
} else {
  message("[Task3] --make-plot-only: skipping fetch_data + per-section compute.")
}

# ============================================================
# 2. Run all four sections sequentially (skipped in --make-plot-only)
# ============================================================
all_summaries <- list()

if (!MAKE_PLOT_ONLY) {
  message(sprintf("\n[Task3] Processing %d sections: %s\n",
                  length(SECTION_IDS), paste(SECTION_IDS, collapse = ", ")))
  for (sid in SECTION_IDS) {
    res <- tryCatch(
      run_task3_section(spe, sid),
      error = function(e) {
        message(sprintf("[Task3/%s] FAILED: %s", sid, e$message))
        NULL
      }
    )
    all_summaries[[sid]] <- res
  }
}

# ============================================================
# 3. Cross-section summary table (skipped in --make-plot-only)
# ============================================================
valid <- Filter(Negate(is.null), all_summaries)

if (!MAKE_PLOT_ONLY && length(valid) > 0L) {
  combined_df <- do.call(rbind, valid)
  combined_path <- file.path(RESULTS_ROOT,
    sprintf("%s_spaSigClustHC_DLPFC_v0.2.4_Task3_Discovery_LAYER6_BANKSY_cross_section_summary.csv", today))
  write.csv(combined_df, combined_path, row.names = FALSE)

  message("\n\n========== Task 3: Cross-Section Layer 6 Discovery Summary ==========")
  message(sprintf("Sections processed: %d / %d", length(valid), length(SECTION_IDS)))
  message(sprintf("Combined summary saved: %s\n", combined_path))
  print(combined_df[, c("sample_id", "n_layer6_spots", "n_hssc_certified",
                         "hssc_domain_sizes", "hssc_root_pval",
                         "hssc_root_significant", "n_scshc_certified")])
} else if (!MAKE_PLOT_ONLY) {
  message("\n[Task3] No sections completed successfully.")
}

# ============================================================
# 4. Combined Nature-style 4 x 6 PDF (always produced if RDS exist)
# ============================================================
# Locate cached RDS files: prefer today's run; otherwise fall back to
# the most recent matching directory in RESULTS_ROOT.
locate_task3_rds <- function(sid) {
  preferred <- file.path(
    RESULTS_ROOT,
    sprintf("%s_spaSigClustHC_DLPFC_%s_v0.2.4_Task3_Discovery_LAYER6_BANKSY_K=%d",
            today, sid, K_OVERSEG),
    sprintf("dlpfc_%s_task3_results.rds", sid)
  )
  if (file.exists(preferred)) return(preferred)
  candidates <- list.files(
    RESULTS_ROOT,
    pattern = sprintf(
      "^[0-9]{8}_spaSigClustHC_DLPFC_%s_v0\\.2\\.4_Task3_Discovery_LAYER6_BANKSY_K=%d$",
      sid, K_OVERSEG),
    full.names = TRUE
  )
  if (length(candidates) == 0L) return(NA_character_)
  candidates <- sort(candidates, decreasing = TRUE)
  for (cand in candidates) {
    rds <- file.path(cand, sprintf("dlpfc_%s_task3_results.rds", sid))
    if (file.exists(rds)) return(rds)
  }
  NA_character_
}

per_section <- lapply(setNames(SECTION_IDS, SECTION_IDS), function(sid) {
  rds_path <- locate_task3_rds(sid)
  if (is.na(rds_path)) {
    message(sprintf("[Task3] No cached RDS found for %s; skipping in combined PDF.",
                    sid))
    return(NULL)
  }
  message(sprintf("[Task3] Loading cached RDS for %s: %s", sid, rds_path))
  readRDS(rds_path)
})
per_section <- per_section[!vapply(per_section, is.null, logical(1))]

if (length(per_section) >= 1L) {
  combined_pdf <- file.path(RESULTS_ROOT, sprintf(
    "%s_spaSigClustHC_DLPFC_v0.2.4_Task3_Discovery_LAYER6_BANKSY_combined.pdf",
    today))
  make_combined_task3_pdf(per_section, combined_pdf,
                          width_mm = 180, height_mm = 150)
  message(sprintf("[Task3] Combined PDF saved: %s", combined_pdf))
} else {
  message("[Task3] No cached per-section RDS available; combined PDF skipped.")
}

message("\n[Task3] All done.")
