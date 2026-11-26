# Draws runtime and peak memory against the number of spatial units (Supplementary Fig. 1 a).
# Peak memory is the R process's high-water mark (VmHWM): each method runs in one R process on one core.
# Points are means of the two datasets per lattice size; error bars are +-1 s.d.
#   Rscript --vanilla makeplot_panel_i.R

source("config.R")
source("common.R")
setup_r_env()
suppressPackageStartupMessages(library(ggplot2))

BASE_SIZE <- 7
PANEL_SQUARE_MM <- 58.19 * 25.4 / 72  # 20.528 mm plotting area
method_levels <- c("SigDoTS", "HC-Wald", "scSHC")
method_colours <- c(SigDoTS = "#00A08A", `HC-Wald` = "#F2AD00", scSHC = "#F98400")
method_shapes <- c(SigDoTS = 16, `HC-Wald` = 15, scSHC = 17)
method_linetypes <- c(SigDoTS = "solid", `HC-Wald` = "dotdash", scSHC = "twodash")

nature_theme <- function(base_size = BASE_SIZE) {
  theme_bw(base_size = base_size) +
    theme(
      aspect.ratio = 1,
      text = element_text(size = base_size, colour = "black"),
      axis.text = element_text(size = base_size, colour = "black"),
      axis.title = element_text(size = base_size),
      strip.text = element_text(size = base_size),
      strip.background = element_rect(fill = "grey92", colour = NA),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size),
      legend.key.size = unit(3, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      plot.title = element_blank(),
      plot.margin = margin(1, 1, 1, 1, "mm"),
      panel.grid.major = element_line(colour = "grey86", linewidth = 0.2),
      panel.grid.minor = element_blank()
    )
}

save_square <- function(plot, out_path, panel_mm) {
  g <- ggplotGrob(plot)
  panels <- g$layout[grepl("^panel", g$layout$name), , drop = FALSE]
  g$widths[sort(unique(panels$l))] <- grid::unit(panel_mm, "mm")
  g$heights[sort(unique(panels$t))] <- grid::unit(panel_mm, "mm")
  g$respect <- FALSE
  grDevices::pdf(NULL)
  w <- grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE)
  h <- grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE)
  invisible(grDevices::dev.off())
  grDevices::pdf(file = out_path, width = w / 25.4, height = h / 25.4, bg = "white", version = "1.4")
  grid::grid.newpage(); grid::grid.draw(g)
  invisible(grDevices::dev.off())
  message(sprintf("[Fig] %s: page %.2f x %.2f mm, %d plotting areas of %.3f mm", out_path, w, h,
                  nrow(panels), panel_mm))
}

summ <- read.csv(file.path(OUT_DIR, "tables", "timing_summary.csv"), stringsAsFactors = FALSE)
gate_files <- file.path(OUT_DIR, "validation", c("gates.csv", "onecore_gates.csv"))
status <- if (all(file.exists(gate_files)) &&
              all(vapply(gate_files, function(p) read.csv(p, stringsAsFactors = FALSE)$status[1], "") == "COMPLETE")) {
  "COMPLETE"
} else "PROVISIONAL"
fig_dir <- file.path(OUT_DIR, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

draw <- function(tab, set, labels, stem) {
  d <- tab[tab$set == set, , drop = FALSE]
  long <- rbind(
    data.frame(n = d$n, method = d$method, metric = "time", mean = d$mean_elapsed_sec, sd = d$sd_elapsed_sec,
               n_datasets = d$n_datasets, stringsAsFactors = FALSE),
    data.frame(n = d$n, method = d$method, metric = "memory", mean = d$mean_vmhwm_mib, sd = d$sd_vmhwm_mib,
               n_datasets = d$n_datasets, stringsAsFactors = FALSE))
  long <- long[is.finite(long$mean), , drop = FALSE]
  if (nrow(long) == 0L) { message("[Fig] nothing to draw for ", stem); return(invisible(NULL)) }
  long$sd[!is.finite(long$sd)] <- 0
  long$ymin <- pmax(long$mean - long$sd, long$mean / 10)  # log axis: never at or below 0
  long$ymax <- long$mean + long$sd
  long$method <- factor(long$method, levels = method_levels)
  long$metric <- factor(long$metric, levels = c("time", "memory"))
  long$n_factor <- factor(long$n, levels = sort(unique(long$n)))
  dodge <- position_dodge(width = 0.35)
  base <- ggplot(long, aes(x = n_factor, y = mean, colour = method, shape = method,
                           linetype = method, group = method)) +
    geom_line(linewidth = 0.45, position = dodge) +
    geom_errorbar(aes(ymin = ymin, ymax = ymax), width = 0.25, linewidth = 0.3,
                  linetype = "solid", position = dodge) +
    geom_point(size = 1.0, position = dodge) +
    facet_wrap(~ metric, nrow = 1, scales = "free_y", labeller = as_labeller(labels)) +
    scale_y_log10(labels = function(x) vapply(x, function(v) {
      if (is.na(v)) return(NA_character_)
      format(v, big.mark = ",", scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
    }, character(1))) +
    scale_colour_manual(values = method_colours, drop = FALSE) +
    scale_shape_manual(values = method_shapes, drop = FALSE) +
    scale_linetype_manual(values = method_linetypes, drop = FALSE) +
    labs(x = "Number of spatial units", y = NULL) +
    nature_theme() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  save_square(base + theme(legend.position = "none"), file.path(fig_dir, paste0(stem, ".pdf")), PANEL_SQUARE_MM)
  save_square(base + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 1)),
              file.path(fig_dir, paste0(stem, "_with_legend.pdf")), PANEL_SQUARE_MM)
  src <- long[order(long$metric, long$method, long$n), c("metric", "method", "n", "n_datasets", "mean", "sd", "ymin", "ymax")]
  src$metric <- unname(labels[as.character(src$metric)])
  src$run_status <- status
  write.csv(src, file.path(fig_dir, paste0(stem, "_source.csv")), row.names = FALSE)
}

for (set in intersect(names(SETS), unique(summ$set))) {
  draw(summ, set, c(time = "Time (s)", memory = "Peak memory\n(MiB)"),
       sprintf("Fig2i_timing_v0.2.5.2_%s_square_onecore", set))
}
message("[Fig] run status: ", status)
