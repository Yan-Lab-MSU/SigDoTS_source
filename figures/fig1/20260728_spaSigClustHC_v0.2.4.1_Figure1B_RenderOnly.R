#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) {
  normalizePath(sub("^--file=", "", file_arg[1]))
} else {
  normalizePath(
    "scripts/20260728_spaSigClustHC_v0.2.4.1_Figure1B_RenderOnly.R"
  )
}
project_dir <- dirname(dirname(script_path))
output_dir <- file.path(
  project_dir,
  "results",
  "20260727_spaSigClustHC_PoissonNULL_Figure1A_K2_p2000_v0.2.4.1"
)
output_stem <- file.path(
  output_dir,
  "Figure1B_spatial_dependence_naive_testing"
)
source_rds <- paste0(output_stem, ".rds")
output_pdf <- paste0(output_stem, ".pdf")

source_data <- readRDS(source_rds)
stopifnot(
  identical(as.integer(source_data$mapped_genes$ids), c(1232L, 40L)),
  nrow(source_data$maps) == 800L
)

spots <- source_data$spots
maps <- source_data$maps
centroids <- source_data$centroids
null_curve <- source_data$fixed_label_null
wald <- source_data$fixed_label_wald
cutoff <- source_data$cutoff_0.05
paloma <- source_data$palette$paloma
map_limit <- max(abs(maps$score))
null_x_max <- max(null_curve$statistic)

nature_theme <- function(base_size = 7) {
  theme_bw(base_size = base_size) +
    theme(
      text = element_text(size = base_size, colour = "black"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size, face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey92", linewidth = 0.2),
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size),
      legend.key.height = grid::unit(2.5, "mm"),
      legend.key.width = grid::unit(4.5, "mm"),
      plot.margin = margin(1.2, 1.2, 1.2, 1.2, unit = "mm")
    )
}

build_gene_map <- function(feature, show_legend = FALSE) {
  map_plot <- ggplot(
    maps[maps$feature == feature, ],
    aes(x = .data$x, y = .data$y, colour = .data$score)
  ) +
    geom_point(size = 0.85) +
    facet_wrap(vars(.data$feature)) +
    scale_colour_distiller(
      palette = "RdBu",
      direction = 1,
      limits = c(-map_limit, map_limit),
      name = "Centered score"
    ) +
    scale_x_continuous(expand = expansion(mult = 0.025)) +
    scale_y_continuous(expand = expansion(mult = 0.025)) +
    coord_fixed() +
    labs(x = NULL, y = NULL) +
    nature_theme() +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank()
    )

  if (show_legend) {
    map_plot +
      guides(colour = guide_colourbar(
        title.position = "top",
        barwidth = grid::unit(22, "mm"),
        barheight = grid::unit(2.2, "mm")
      )) +
      theme(
        legend.position = "bottom",
        legend.title = element_text(hjust = 0.5)
      )
  } else {
    map_plot + theme(legend.position = "none")
  }
}

gene_map_1 <- build_gene_map(source_data$mapped_genes$labels[1], TRUE)
gene_map_2 <- build_gene_map(source_data$mapped_genes$labels[2])

pca_plot <- ggplot(
  spots,
  aes(
    x = .data$PC1,
    y = .data$PC2,
    colour = factor(.data$BANKSY),
    shape = factor(.data$BANKSY)
  )
) +
  geom_point(size = 0.7, alpha = 0.55, stroke = 0.25) +
  geom_line(
    data = centroids,
    aes(x = .data$PC1, y = .data$PC2, group = 1),
    inherit.aes = FALSE,
    colour = "black",
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_point(
    data = centroids,
    aes(x = .data$PC1, y = .data$PC2, fill = factor(.data$BANKSY)),
    inherit.aes = FALSE,
    shape = 21,
    size = 2,
    stroke = 0.5,
    colour = "black"
  ) +
  scale_colour_manual(
    values = c(
      "1" = unname(paloma["muted_teal"]),
      "2" = unname(paloma["coral_pink"])
    ),
    labels = c("Detected 1", "Detected 2"),
    name = NULL
  ) +
  scale_fill_manual(
    values = c(
      "1" = unname(paloma["muted_teal"]),
      "2" = unname(paloma["coral_pink"])
    ),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c("1" = 16, "2" = 17),
    labels = c("Detected 1", "Detected 2"),
    name = NULL
  ) +
  labs(x = "PC1", y = "PC2") +
  guides(
    colour = guide_legend(nrow = 1, byrow = TRUE),
    shape = guide_legend(nrow = 1, byrow = TRUE)
  ) +
  nature_theme() +
  theme(
    aspect.ratio = 1,
    legend.position = "bottom",
    legend.spacing.x = grid::unit(1, "mm")
  )

null_plot <- ggplot(
  null_curve,
  aes(x = .data$statistic, y = .data$density)
) +
  geom_area(fill = unname(paloma["sage_beige"]), alpha = 0.75) +
  geom_line(linewidth = 0.55, colour = "black") +
  geom_vline(
    xintercept = cutoff,
    linetype = "dashed",
    linewidth = 0.5,
    colour = "grey35"
  ) +
  annotate(
    "text",
    x = cutoff,
    y = max(null_curve$density) * 0.04,
    label = "5% cutoff",
    angle = 90,
    hjust = 0,
    vjust = -0.35,
    size = 7 / ggplot2::.pt
  ) +
  annotate(
    "segment",
    x = null_x_max * 0.66,
    xend = null_x_max * 0.98,
    y = max(null_curve$density) * 0.72,
    yend = max(null_curve$density) * 0.72,
    arrow = grid::arrow(length = grid::unit(1.3, "mm")),
    linewidth = 0.5,
    colour = unname(paloma["coral_pink"])
  ) +
  annotate(
    "text",
    x = null_x_max * 0.98,
    y = max(null_curve$density) * 0.96,
    label = sprintf("Observed W = %.0f\n(off-scale)", wald$statistic),
    hjust = 1,
    vjust = 1,
    size = 7 / ggplot2::.pt,
    colour = "black"
  ) +
  scale_x_continuous(
    limits = c(0, null_x_max),
    expand = expansion(mult = c(0, 0.015))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
  labs(x = "Wald statistic", y = "Density") +
  nature_theme() +
  theme(aspect.ratio = 1, legend.position = "none")

figure <- wrap_plots(
  gene_map_1,
  gene_map_2,
  pca_plot,
  null_plot,
  nrow = 1,
  widths = rep(1, 4)
)

width_mm <- 180
height_mm <- 55
ggsave(
  filename = output_pdf,
  plot = figure,
  device = "pdf",
  width = width_mm / 25.4,
  height = height_mm / 25.4,
  units = "in",
  limitsize = FALSE
)

source_data$export$width_mm <- width_mm
source_data$export$height_mm <- height_mm
saveRDS(source_data, source_rds)

message(sprintf("[Figure 1b render only] PDF: %s", output_pdf))
