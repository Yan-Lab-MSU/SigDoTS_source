#!/usr/bin/env Rscript
# 20261123_v0.2.5.2_Fig3ijk_resize_makeplot.R (23-24 Nov 2026; Guanao: Figure 3 layout. 23 Nov: "move panel i up to the
# g-h row, and enlarge j and k to fill the last row"; 24 Nov: "i is too small, we don't need l to be this large; adjust
# without changing the order"; 24 Nov later: "enlarge g-h to use the whole row, i j one row, and then k l one row").
#
# Redraws Figure 3 i, j-k and l at new sizes with the plotting functions of
# scripts/20261117_v0.2.5.2_Fig2_Fig3il_n2000_makeplot.R (md5 9635c8aa...): the definitions in that script up to its main
# section are evaluated unchanged (same inputs, palettes and theme), then only these panels are drawn:
#   i    PoissonALT_unevenSize_n1_18_true_overseg            60 x 34 -> I_W x MAP_H mm: the two maps side by side
#   j    PoissonALT_unevenSize_n1_18_certified_maps          the three maps of the 17 Nov j-k panel, J_W x MAP_H mm;
#        i and j share one row and one map size (about 33 mm)
#   k    PoissonALT_unevenSize_n1_18_certified_trees         the three testing trees (SigDoTS, HC-Wald, scSHC), K_W x K_H
#        mm, beside l. 24 Nov (Guanao: "update panel k using our hc tree skill that resembles our real data tree form";
#        "if we draw the trees horizontally the space should be filled better"): drawn with the hctree-plot skill
#        (jsb1 ~/.cursor/skills/hctree-plot/scripts/hctree_plot.R, four type node mode) and restyled as the real-data
#        trees (scripts/20261119_v0.2.4_VisiumHD_OV_HCtree_D6_NegativeControl_remake.R, make_dual_p_tree): horizontal
#        rectangular tree, root on the left; node fill orange = adjusted rejection, blue = non-rejection (with an orange
#        ring = raw-only rejection), grey = not tested; tested nodes labelled raw= / adj.= p; leaves = candidate domain
#        IDs in the colours of the oversegmentation map in i; one shared legend. Adjusted p = min(1, p (n - 1)/(n_v - 1)),
#        n = 2,000 spots, as in the real-data trees; its decisions are checked against the stored ones. HC-Wald uses the
#        SigDoTS hierarchy with its own p-values. scSHC: its tree object stores only "Node k: p" names (p = 0 at every
#        split) and "Cluster m" leaves; its hierarchy is rebuilt from them, n_v from the candidate labels. The 17 Nov
#        drawing coloured every scSHC node as a non-rejection (build_scshc_graph set all internal nodes to "nsig"),
#        although scSHC kept all five candidate domains.
#   l    PoissonALT_unevenSize_line_ari_k_vs_n1              90 x 62 -> fitted to L_PANEL_MM square plot panels (29 mm,
#        filling row 5 beside k; 19 mm until 24 Nov)
#        (same plot code as make_uneven_size_figures; facet titles wrapped; legend in 3 rows)
# The 17 Nov Figure 2 panels are not redrawn.
# Output: results/figures/simulation/20261123/Fig3/ (PDF + _source, as in the 17 Nov script).
# Usage (jsb1, from ~/Projects/spaSigClust): Rscript scripts/20261123_v0.2.5.2_Fig3ijk_resize_makeplot.R
I_W <- 70; J_W <- 106; MAP_H <- 39   # five maps of about 33 mm in one row (i and j)
K_W <- 115; K_H <- 50               # three trees beside l, with the shared legend (24 Nov: narrower, so l can be larger)
L_PANEL_MM <- 29                    # l plot panels (24 Nov: "k and l middle space can be reduced so that l can be enlarged";
                                    # 29 mm fills row 5 beside k)
PANEL_MM <- 19

src_script <- file.path("scripts", "20261117_v0.2.5.2_Fig2_Fig3il_n2000_makeplot.R")
code <- readLines(src_script)
stop_at <- grep("^message\\(sprintf\\(\"\\[makeplot\\] writing publication figures", code)[1]
stopifnot(!is.na(stop_at))
eval(parse(text = code[seq_len(stop_at - 1L)]), envir = globalenv())   # definitions only (no panel is drawn)

figure_dir <- file.path(results_root, "figures", "simulation", "20261123", "Fig3")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# ---- fixed panel size and fitted canvas (as in 20261123_v0.2.5.2_Fig3ae_* and _Fig3fh_*) ----
fix_panels <- function(plot, panel_mm = PANEL_MM) {
  plot <- plot + ggplot2::theme(legend.location = "plot")
  g <- ggplot2::ggplotGrob(plot)
  is_panel <- grepl("^panel", g$layout$name)
  g$widths[unique(g$layout$l[is_panel])] <- grid::unit(panel_mm, "mm")
  g$heights[unique(g$layout$t[is_panel])] <- grid::unit(panel_mm, "mm")
  g$respect <- FALSE
  g
}
pad_to_fit <- function(g) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  mmw <- function(u) grid::convertWidth(u, "mm", valueOnly = TRUE)
  w <- mmw(g$widths)
  pad <- c(l = 0, r = 0)
  for (i in which(grepl("^guide-box", g$layout$name))) {
    lw <- mmw(grid::grobWidth(g$grobs[[i]]))
    if (!is.finite(lw) || lw <= 0) next
    cell <- g$layout[i, ]
    centre <- (sum(w[seq_len(cell$l - 1L)]) + sum(w[seq_len(cell$r)])) / 2
    pad[["l"]] <- max(pad[["l"]], lw / 2 - centre + 0.5)
    pad[["r"]] <- max(pad[["r"]], centre + lw / 2 - sum(w) + 0.5)
  }
  if (pad[["l"]] > 0) g <- gtable::gtable_add_cols(g, grid::unit(pad[["l"]], "mm"), pos = 0)
  if (pad[["r"]] > 0) g <- gtable::gtable_add_cols(g, grid::unit(pad[["r"]], "mm"), pos = -1)
  g
}
save_fixed_plot <- function(plot, base_name, source_data, panel_mm = PANEL_MM) {
  g <- pad_to_fit(fix_panels(plot, panel_mm))
  grDevices::pdf(NULL)
  w <- sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)) + 1
  h <- sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)) + 1
  grDevices::dev.off()
  out_path <- file.path(figure_dir, paste0(base_name, ".pdf"))
  ggsave(filename = out_path, plot = g, device = "pdf", width = w, height = h, units = "mm")
  write_source(base_name, source_data)
  message(sprintf("[Fig] saved %s (%.1f x %.1f mm)", out_path, w, h))
}

# ---- i: two maps side by side ----
make_true_overseg_figure_i <- function(src, title_prefix) {
  true_pal <- setNames(wes_palette("Darjeeling1", 3, type = "discrete"), paste0("D", seq_len(3L)))
  overseg_k <- length(unique(src$labels$oversegmentation))
  overseg_pal <- setNames(overseg_spatial_palette(overseg_k), paste0("D", sort(unique(src$labels$oversegmentation))))
  (make_label_map(src, "true_domain", paste0(title_prefix, ": true domain"), true_pal) +
     make_label_map(src, "oversegmentation", "oversegmentation", overseg_pal, label_domains = TRUE) +
     plot_layout(ncol = 2)) &
    theme(plot.margin = margin(0.5, 0.5, 0.5, 0.5, "mm"))
}

# ---- j: the three maps; k: the three trees (no "tree" titles); as in make_certified_tree_figure ----
make_certified_maps_j <- function(src) {
  map_cols <- c("SpaSigClust", "HC-Wald", "scSHC")
  map_titles <- c("SigDoTS", "HC-Wald", "scSHC")
  max_domain <- max(unlist(lapply(map_cols, function(col) {
    vals <- src$labels[[col]]
    vals[!is.na(vals) & vals > 0L]
  })), na.rm = TRUE)
  certified_pal <- setNames(certified_spatial_palette(max_domain), paste0("D", seq_len(max_domain)))
  maps <- Map(function(col, title) make_label_map(src, col, title, certified_pal), map_cols, map_titles)
  wrap_plots(maps, ncol = 3) & theme(plot.margin = margin(0.5, 0.5, 0.5, 0.5, "mm"))
}
# ---- k: hctree-plot skill, real-data tree style ----
source("/home/guanao/.cursor/skills/hctree-plot/scripts/hctree_plot.R")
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
  pal <- setNames(overseg_spatial_palette(length(cand)), as.character(cand))   # colours of the oversegmentation map in i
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
  attr_src <- list(sigdots = d_sig, hc_wald = d_wald, scshc = d_sc, scshc_nodes = sn_nodes, sigdots_nodes = nt,
                   n_total = n_total, alpha = ALPHA, palette = pal)
  p <- (wrap_plots(trees, ncol = 3) / make_k_legend()) + plot_layout(heights = c(1, 0.09))
  list(plot = p, source = attr_src)
}

# ---- l: line plot of make_uneven_size_figures, with 19 mm panels ----
make_line_l <- function(bootstrap_dir) {
  per_run_bootstrap <- read_required_csv(file.path(bootstrap_dir, "alt_per_run_metrics.csv"))
  dat <- prepare_uneven_size_data(per_run_bootstrap, bootstrap_dir)
  summary_df <- dat$combined_long %>%
    mutate(n1_d1 = as.integer(as.character(n1_d1))) %>%
    group_by(n1_d1, metric, method, run_date, experiment_version, pvalue_method, input_dir) %>%
    summarise(mean = mean(value, na.rm = TRUE), sd = sd(value, na.rm = TRUE), .groups = "drop")
  p_line <- ggplot(summary_df, aes(x = n1_d1, y = mean, colour = method, group = method,
                                   linetype = method, shape = method)) +
    true_k_line_layer(dat$k_true_df, show.legend = TRUE) +
    geom_hline(
      data = data.frame(
        metric = factor("Number of domains (K)", levels = levels(dat$combined_long$metric)),
        yint = dat$k0_observed
      ),
      aes(yintercept = yint), linetype = "dotted", colour = "#555555", linewidth = 0.3, inherit.aes = FALSE
    ) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.6, linewidth = 0.3,
                  position = position_dodge(width = 0.4)) +
    geom_line(linewidth = 0.4, position = position_dodge(width = 0.4)) +
    geom_point(size = 0.9, position = position_dodge(width = 0.4)) +
    scale_x_continuous(breaks = dat$n1_levels) +
    scale_colour_manual(values = method_colours, drop = FALSE, name = NULL) +
    comparison_linetype_scale() +
    comparison_shape_scale() +
    facet_wrap(~ metric, ncol = 2, scales = "free_y", labeller = label_wrap_gen(width = 12)) +
    labs(x = expression(paste("D1 columns (", n[1], ")")), y = NULL) +
    nature_theme() +
    theme(legend.position = "bottom", legend.direction = "horizontal", legend.box.spacing = unit(1, "mm"),
          legend.key.width = unit(4, "mm")) +
    guides(colour = guide_legend(nrow = 3, byrow = TRUE), shape = guide_legend(nrow = 3, byrow = TRUE))
  save_fixed_plot(p_line, "PoissonALT_unevenSize_line_ari_k_vs_n1",
                  list(summary = summary_df, true_k = dat$k_true_df, observed_k = dat$k_observed_mark,
                       source_metadata = dat$source_metadata), panel_mm = L_PANEL_MM)
}

uneven_src_path <- file.path(input_dirs$alt_uneven_size, "panel_source_n1_18.rds")
uneven_src <- read_panel_source(uneven_src_path)
save_pub_plot(
  make_true_overseg_figure_i(uneven_src, title_prefix = "n1 = 18"),
  "PoissonALT_unevenSize_n1_18_true_overseg",
  I_W, MAP_H,
  list(panel_source = uneven_src, input_path = uneven_src_path)
)
save_pub_plot(
  make_certified_maps_j(uneven_src),
  "PoissonALT_unevenSize_n1_18_certified_maps",
  J_W, MAP_H,
  list(panel_source = uneven_src, input_path = uneven_src_path)
)
k_out <- make_certified_trees_k(uneven_src)
save_pub_plot(
  k_out$plot,
  "PoissonALT_unevenSize_n1_18_certified_trees",
  K_W, K_H,
  list(panel_source = uneven_src, input_path = uneven_src_path, tree_decisions = k_out$source)
)
# the combined j-k file of the 23 Nov layout is replaced by the two files above
unlink(file.path(figure_dir, paste0("PoissonALT_unevenSize_n1_18_certified_maps_trees", c(".pdf", "_source.rds"))))
make_line_l(input_dirs$alt_uneven_size)
message("[makeplot] i, j, k and l written to ", figure_dir)
