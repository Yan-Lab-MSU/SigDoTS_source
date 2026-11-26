#!/usr/bin/env Rscript
# 20261124_v0.2.5.2_SimTestingTrees_hctree.R (24 Nov 2026; Guanao: "point me the code that my student can build Figure 2
# panel e with").
#
# Draws the testing trees of one simulated example (SigDoTS, HC-Wald and scSHC, side by side, one shared node legend) in
# the style of the real-data trees, with the hctree-plot skill. Same code as Figure 3 k (make_certified_trees_k in
# scripts/20261123_v0.2.5.2_Fig3ijk_resize_makeplot.R), as one stand-alone script:
#   - hctree-plot skill, four type node mode: jsb1 ~/.cursor/skills/hctree-plot/scripts/hctree_plot.R (SKILL.md beside it)
#   - restyled as the real-data trees (Dropbox Scripts/RealApplication_VisiumHD_OV/
#     20261119_v0.2.4_VisiumHD_OV_HCtree_D6_NegativeControl_remake.R, make_dual_p_tree): horizontal rectangular tree,
#     root on the left; node fill orange = adjusted rejection, blue = non-rejection (orange ring = raw-only rejection),
#     grey = not tested; tested nodes labelled raw= / adj.= p; leaves = candidate domain IDs in the colours of the
#     candidate (oversegmentation) map; 0.5 pt branches; 7 pt text
#   - adjusted p = min(1, p (n - 1)/(n_v - 1)), n = number of spots, as in the real-data trees; the decisions are checked
#     against the stored ones (SigDoTS, HC-Wald) and against scSHC's retained K
#   - HC-Wald uses the SigDoTS hierarchy with its own p-values; scSHC's tree object stores only "Node k: p" and
#     "Cluster m" names, so its hierarchy is rebuilt from them (n_v from the candidate labels)
# Palettes, theme and readers come from scripts/20261117_v0.2.5.2_Fig2_Fig3il_n2000_makeplot.R (its definitions up to the
# main section are evaluated unchanged; no panel of that script is drawn).
#
# Usage (jsb1, from ~/Projects/spaSigClust):
#   Rscript scripts/20261124_v0.2.5.2_SimTestingTrees_hctree.R <panel source .rds> <output dir> <basename> [width_mm] [height_mm]
#   <panel source .rds>: a panel source written by the simulation runs (e.g. results/<run>/panel_source_delta_1_30.rds) or
#                        a figure _source.rds that contains it as $panel_source
# Figure 2 e (three-domain example of Figure 2 c, delta 1.3, replicate 1):
#   Rscript scripts/20261124_v0.2.5.2_SimTestingTrees_hctree.R \
#     results/20260826_spaSigClustHC_PoissonALT_n2000_p2000q200_wBaselineWald_v0.2.5.2/panel_source_delta_1_30.rds \
#     results/figures/simulation/20261124/Fig2 PoissonALT_even_certified_trees 115 50
# Figure 3 k (as drawn on 24 Nov):
#   Rscript scripts/20261124_v0.2.5.2_SimTestingTrees_hctree.R \
#     results/20260826_spaSigClustHC_PoissonALT_n2000_p2000q200_wBaselineWald_UnevenSize_v0.2.5.2/panel_source_n1_18.rds \
#     <output dir> PoissonALT_unevenSize_n1_18_certified_trees 115 50
# Output: <output dir>/<basename>.pdf and <basename>_source.rds (panel source + the decision tables of the three trees).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) stop("Usage: Rscript 20261124_v0.2.5.2_SimTestingTrees_hctree.R <panel source .rds> <output dir> <basename> [width_mm] [height_mm]")
SRC_PATH <- args[1]; OUT_DIR <- args[2]; BASENAME <- args[3]
W_MM <- if (length(args) >= 4L) as.numeric(args[4]) else 115
H_MM <- if (length(args) >= 5L) as.numeric(args[5]) else 50

src_script <- file.path("scripts", "20261117_v0.2.5.2_Fig2_Fig3il_n2000_makeplot.R")
code <- readLines(src_script)
stop_at <- grep("^message\\(sprintf\\(\"\\[makeplot\\] writing publication figures", code)[1]
stopifnot(!is.na(stop_at))
eval(parse(text = code[seq_len(stop_at - 1L)]), envir = globalenv())   # definitions only
source("/home/guanao/.cursor/skills/hctree-plot/scripts/hctree_plot.R")
figure_dir <- OUT_DIR
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

ALPHA <- 0.05
STATE_FILL <- c("Adjusted rejection" = "#D55E00", "Raw-only rejection" = "#0072B2",
                "Non-rejection" = "#0072B2", "Not tested" = "grey70")
format_p_value <- function(p) {          # as in the real-data tree script
  if (!is.finite(p)) return("")
  if (p == 0) return("0")
  if (p < 0.001) return(formatC(p, format = "e", digits = 1))
  formatC(p, format = "f", digits = 3)
}
tree_decisions <- function(nodes, node_id, tested, raw_p, n_v, stored_sig, n_total) {
  d <- data.frame(node_id = nodes$node_id, tested = FALSE, raw_p = NA_real_, n_v = NA_real_, stringsAsFactors = FALSE)
  i <- match(node_id, d$node_id); stopifnot(!anyNA(i))
  d$tested[i] <- tested %in% TRUE; d$raw_p[i] <- raw_p; d$n_v[i] <- n_v
  t <- d$tested
  d$adjusted_p <- NA_real_
  d$adjusted_p[t] <- pmin(1, d$raw_p[t] * (n_total - 1) / (d$n_v[t] - 1))
  d$significant <- t & d$adjusted_p < ALPHA
  d$state <- ifelse(!t, "Not tested", ifelse(d$significant, "Adjusted rejection",
                    ifelse(d$raw_p < ALPHA, "Raw-only rejection", "Non-rejection")))
  if (!is.null(stored_sig)) {
    stopifnot(all(d$significant[i][tested %in% TRUE] == (stored_sig[tested %in% TRUE] %in% TRUE)))
  }
  d
}
make_k_tree <- function(nodes, decisions, root_id, title, palette) {
  contract <- make_hctree_plot(nodes = nodes, decisions = decisions[, c("node_id", "tested", "significant", "raw_p", "adjusted_p")],
                               root_id = root_id, domain_palette = palette, title = "", base_size = BASE_SIZE,
                               node_mode = "four type node", alpha = ALPHA)
  tn <- contract$source$tree_nodes; edges <- contract$source$tree_edges
  tn$state <- decisions$state[match(tn$node_id, decisions$node_id)]
  internal <- tn[!tn$is_leaf, , drop = FALSE]
  tested <- internal[internal$tested %in% TRUE, , drop = FALSE]
  leaves <- tn[tn$is_leaf, , drop = FALSE]
  raw_only <- internal[internal$state == "Raw-only rejection", , drop = FALSE]
  tested$p_label <- sprintf("raw=%s\nadj.=%s", vapply(tested$raw_p, format_p_value, ""),
                            vapply(tested$adjusted_p, format_p_value, ""))
  md <- max(tn$x); tsz <- BASE_SIZE / 2.845276
  ggplot() +
    geom_segment(data = data.frame(x = edges$parent_x, xend = edges$child_x, y = edges$child_y, yend = edges$child_y),
                 aes(x, y, xend = xend, yend = yend), linewidth = 0.5, colour = "grey45") +
    geom_segment(data = data.frame(x = edges$parent_x, xend = edges$parent_x, y = edges$parent_y, yend = edges$child_y),
                 aes(x, y, xend = xend, yend = yend), linewidth = 0.5, colour = "grey45") +
    geom_point(data = raw_only, aes(x, y), shape = 21, size = 3.2, stroke = 0.65, fill = NA, colour = "#D55E00") +
    geom_point(data = internal, aes(x, y, fill = state), shape = 21, size = 2.0, stroke = 0.35, colour = "black") +
    geom_label(data = tested, aes(x = x + 0.12, y = y, label = p_label), size = tsz, lineheight = 0.9, hjust = 0,
               vjust = 0.5, colour = "black", fill = "white", linewidth = 0, label.padding = grid::unit(0.12, "mm")) +
    geom_text(data = leaves, aes(x = md + 0.12, y = y, label = domain_label, colour = domain_label),
              size = tsz, fontface = "bold", hjust = 0) +
    scale_fill_manual(values = STATE_FILL, guide = "none") +
    scale_colour_manual(values = palette, guide = "none") +
    scale_x_continuous(limits = c(-0.1, md + 0.45), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.4, nrow(leaves) + 0.6), expand = c(0, 0)) +
    labs(title = title) +
    theme_bw(base_size = BASE_SIZE) +
    theme(panel.grid = element_blank(), panel.border = element_blank(), axis.title = element_blank(),
          axis.text = element_blank(), axis.ticks = element_blank(),
          plot.title = element_text(size = BASE_SIZE, hjust = 0.5, margin = margin(0, 0, 1, 0)),
          plot.margin = margin(0.5, 1, 0.5, 0.5, "mm"))
}
make_k_legend <- function() {
  states <- names(STATE_FILL)
  d <- data.frame(x = c(0.02, 0.27, 0.52, 0.74), y = 0.5, state = factor(states, levels = states))
  ggplot(d, aes(x, y)) +
    geom_point(data = d[d$state == "Raw-only rejection", ], shape = 21, size = 3.2, stroke = 0.65, fill = NA,
               colour = "#D55E00") +
    geom_point(aes(fill = state), shape = 21, size = 2.0, stroke = 0.35, colour = "black") +
    geom_text(aes(label = state), nudge_x = 0.02, hjust = 0, size = BASE_SIZE / 2.845276) +
    scale_fill_manual(values = STATE_FILL, guide = "none") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off", expand = FALSE) +
    theme_void(base_size = BASE_SIZE) + theme(plot.margin = margin(0, 1, 0, 1, "mm"))
}
scshc_node_table <- function(tree, labels) {
  rows <- list(); next_id <- 100L
  walk <- function(node) {
    nm <- node$name
    if (grepl("^Cluster ", nm)) {
      id <- as.integer(sub("^Cluster ([0-9]+).*", "\\1", nm))
      rows[[length(rows) + 1L]] <<- data.frame(node_id = id, left_child_id = NA_integer_, right_child_id = NA_integer_,
                                              is_leaf = TRUE, raw_p = NA_real_, members = I(list(id)))
      return(list(id = id, members = id))
    }
    stopifnot(grepl("^Node [0-9]+: ", nm), length(node$children) == 2L)
    id <- next_id + as.integer(sub("^Node ([0-9]+): .*", "\\1", nm))
    kids <- lapply(node$children, walk)
    members <- c(kids[[1]]$members, kids[[2]]$members)
    rows[[length(rows) + 1L]] <<- data.frame(node_id = id, left_child_id = kids[[1]]$id, right_child_id = kids[[2]]$id,
                                            is_leaf = FALSE, raw_p = as.numeric(sub("^Node [0-9]+: ", "", nm)),
                                            members = I(list(members)))
    list(id = id, members = members)
  }
  root <- walk(tree)
  nt <- do.call(rbind, rows)
  nt$n_v <- vapply(nt$members, function(m) sum(labels %in% m), numeric(1))
  list(nodes = nt, root_id = root$id)
}
make_certified_trees_k <- function(src) {
  labels <- src$labels$oversegmentation
  n_total <- length(labels)
  cand <- sort(unique(labels))
  pal <- setNames(overseg_spatial_palette(length(cand)), as.character(cand))   # colours of the candidate map
  ht <- src$hssc_tree
  nt <- ht$node_table[, c("node_id", "left_child_id", "right_child_id", "is_leaf")]
  for (lf in nt$node_id[nt$is_leaf]) {                                          # leaf node ID = candidate domain label
    stopifnot(all(labels[ht$spot_indices[[lf]]] == lf))
  }
  nt$domain_label <- ifelse(nt$is_leaf, as.character(nt$node_id), NA_character_)
  sh <- src$hssc_node_table
  d_sig <- tree_decisions(nt, sh$node_id, sh$tested, sh$raw_p, sh$n_v, sh$significant, n_total)
  wn <- src$wald_node_table; wn <- wn[wn$tested %in% TRUE, ]
  d_wald <- tree_decisions(nt, wn$node_id, wn$tested, wn$wald_p, sh$n_v[match(wn$node_id, sh$node_id)], wn$significant, n_total)
  sc <- scshc_node_table(src$scshc_tree, labels)
  sn <- sc$nodes
  sn_nodes <- data.frame(node_id = sn$node_id, left_child_id = sn$left_child_id, right_child_id = sn$right_child_id,
                         is_leaf = sn$is_leaf, domain_label = ifelse(sn$is_leaf, as.character(sn$node_id), NA_character_))
  si <- !sn$is_leaf
  d_sc <- tree_decisions(sn_nodes, sn$node_id[si], rep(TRUE, sum(si)), sn$raw_p[si], sn$n_v[si], NULL, n_total)
  stopifnot(sum(!sn_nodes$is_leaf & d_sc$significant[match(sn_nodes$node_id, d_sc$node_id)]) + 1L ==
              src$metrics$certified_k[src$metrics$method == "scSHC"])          # scSHC kept K = rejected splits + 1
  trees <- list(make_k_tree(nt, d_sig, ht$root_id, "SigDoTS", pal),
                make_k_tree(nt, d_wald, ht$root_id, "HC-Wald", pal),
                make_k_tree(sn_nodes, d_sc, sc$root_id, "scSHC", pal))
  p <- (wrap_plots(trees, ncol = 3) / make_k_legend()) + plot_layout(heights = c(1, 0.09))
  list(plot = p, source = list(sigdots = d_sig, hc_wald = d_wald, scshc = d_sc, scshc_nodes = sn_nodes,
                               sigdots_nodes = nt, n_total = n_total, alpha = ALPHA, palette = pal))
}

x <- readRDS(SRC_PATH)
src <- if (!is.null(x$panel_source)) x$panel_source else read_panel_source(SRC_PATH)
out <- make_certified_trees_k(src)
save_pub_plot(out$plot, BASENAME, W_MM, H_MM,
              list(panel_source = src, input_path = normalizePath(SRC_PATH), tree_decisions = out$source))
for (m in c("sigdots", "hc_wald", "scshc")) {
  d <- out$source[[m]]; d <- d[d$tested, c("node_id", "raw_p", "n_v", "adjusted_p", "state")]
  message("[trees] ", m, " (tested nodes):")
  print(d, row.names = FALSE)
}
