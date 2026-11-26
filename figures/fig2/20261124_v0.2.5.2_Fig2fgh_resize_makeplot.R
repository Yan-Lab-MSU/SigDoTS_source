#!/usr/bin/env Rscript
# 20261124_v0.2.5.2_Fig2fgh_resize_makeplot.R (24 Nov 2026; Guanao: "split figure f into K = 3 and K = 5, right now that
# panel is hard to see, and keep those three panels in one row").
#
# Redraws, for one row of Figure 2 (version 4): f = three domains (ARI and retained K), g = five domains (same), h = delta
# sweep, with the plot functions of scripts/20261117_v0.2.5.2_Fig2_Fig3il_n2000_makeplot.R (make_alt_baseline_figures,
# make_vary_delta_figure; definitions evaluated unchanged, same inputs: the 26 Aug 2,000-unit runs). Only the saving step
# is replaced (save_pub_plot below):
#   - every plot panel is PANEL_W x PANEL_H mm, so the three panels share one 180 mm row; canvas fitted to the plot,
#     widened where a legend is wider than the plot
#   - square plot panels (18 x 18 mm); facet titles wrapped; the delta legend in 3 rows and its x axis labelled at 0.9, 1.3, 1.7 (ticks at all five
#     values; five labels do not fit 18 mm); no panel titles (f = three domains, g = five domains are named in the caption)
#   - the violin versions are not written (their density smoothing draws ARI above 1 and K below 0)
# Output: results/figures/simulation/20261124/Fig2/ (PoissonALT_baseline_K3_boxplot_ari_k, _K5_,
#         PoissonALT_varyDelta_line_metrics_vs_delta; PDF + source).
# Usage (jsb1, from ~/Projects/spaSigClust): Rscript scripts/20261124_v0.2.5.2_Fig2fgh_resize_makeplot.R
PANEL_W <- 18; PANEL_H <- 18   # square plots (Guanao, 24 Nov: aspect ratio 1 for f, g, h)

code <- readLines(file.path("scripts", "20261117_v0.2.5.2_Fig2_Fig3il_n2000_makeplot.R"))
stop_at <- grep("^message\\(sprintf\\(\"\\[makeplot\\] writing publication figures", code)[1]
stopifnot(!is.na(stop_at))
eval(parse(text = code[seq_len(stop_at - 1L)]), envir = globalenv())   # definitions only
figure_dir <- file.path(results_root, "figures", "simulation", "20261124", "Fig2")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

fix_panels <- function(plot) {
  plot <- plot + ggplot2::theme(legend.location = "plot")
  g <- ggplot2::ggplotGrob(plot)
  is_panel <- grepl("^panel", g$layout$name)
  g$widths[unique(g$layout$l[is_panel])] <- grid::unit(PANEL_W, "mm")
  g$heights[unique(g$layout$t[is_panel])] <- grid::unit(PANEL_H, "mm")
  g$respect <- FALSE
  g
}
pad_to_fit <- function(g) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  w <- grid::convertWidth(g$widths, "mm", valueOnly = TRUE)
  pad <- c(l = 0, r = 0)
  for (i in which(grepl("^guide-box", g$layout$name))) {
    lw <- grid::convertWidth(grid::grobWidth(g$grobs[[i]]), "mm", valueOnly = TRUE)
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
TITLES <- c(PoissonALT_baseline_K3_boxplot_ari_k = "Three domains", PoissonALT_baseline_K5_boxplot_ari_k = "Five domains")
save_pub_plot <- function(plot, base_name, width_mm, height_mm, source_data) {   # replaces the 17 Nov saver
  if (grepl("violin", base_name)) return(invisible(NULL))
  if (base_name %in% names(TITLES)) {
    plot <- plot + facet_wrap(~ metric, ncol = 2, scales = "free_y", labeller = label_wrap_gen(width = 12))
    # no "Three domains" / "Five domains" titles (Guanao, 24 Nov: removed so all plots of f, g, h can be square)
  } else if (grepl("varyDelta", base_name)) {
    plot <- plot + facet_wrap(~ metric, ncol = 3, scales = "free_y", labeller = label_wrap_gen(width = 12)) +
      guides(colour = guide_legend(nrow = 3, byrow = TRUE), shape = guide_legend(nrow = 3, byrow = TRUE)) +
      scale_x_continuous(breaks = c(0.9, 1.1, 1.3, 1.5, 1.7), labels = c("0.9", "", "1.3", "", "1.7"))   # ticks at all 5
  } else {
    return(invisible(NULL))
  }
  g <- pad_to_fit(fix_panels(plot))
  grDevices::pdf(NULL)
  w <- sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)) + 1
  h <- sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)) + 1
  grDevices::dev.off()
  out_path <- file.path(figure_dir, paste0(base_name, ".pdf"))
  ggsave(filename = out_path, plot = g, device = "pdf", width = w, height = h, units = "mm")
  write_source(base_name, source_data)
  message(sprintf("[Fig] saved %s (%.1f x %.1f mm)", out_path, w, h))
}

make_alt_baseline_figures(input_dirs$alt_baseline_k3, "PoissonALT_baseline_K3", k0_observed = 5L)
make_alt_baseline_figures(input_dirs$alt_baseline_k5, "PoissonALT_baseline_K5", k0_observed = 8L)
make_vary_delta_figure(input_dirs$alt_vary_delta)
message("[makeplot] f, g, h written to ", figure_dir)
