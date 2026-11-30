#!/usr/bin/env Rscript
# 20261127_v0.2.4_Xenium5K_COAD_FigureI_expanded_refined_12Domains.R
# 27 Nov 2026 copy of scripts/20261119_v0.2.4_Xenium5K_COAD_FigureI_expanded_refined.R (md5 511c597a) for the 25 Nov
# attempt-cap rerun (COAD 12 domains). Changes: input = results/20261125_v0.2.5.2_COADFigures_12Domains/core_export,
# output = results/20261127_v0.2.5.2_COADFigures_12Domains_Panels/figures/figure2; 12 rows in the same scheme (1-unit
# rows, 1.5-unit gaps between groups): D1/D4/D5 | D2/D3 | D6/D8/D12 (T cell, neutrophil, macrophage) |
# D7/D11/D10/D9 (fibroblast, fibroblast, smooth muscle, endothelial); y limits and group titles moved up 3 units and
# the height raised 92 -> 107 mm so rows keep their spacing. The per-gene z-score is now across 12 domain means.
# ----- header of the 19 Nov copy -----

# 20261119_v0.2.4_Xenium5K_COAD_FigureI_expanded_refined.R
# 19 Nov 2026 copy of scripts/20260626_v0.2.4_Xenium5K_COAD_FigureI_expanded_refined.R (md5 01d2ccc6, jsb1) for
# the valid-budget floor rerun (COAD 9 domains). Changes: input = the patched result, output folder =
# results/20261119_v0.2.5.2_FloorRerun_COADFigures/figures/figure2; nine rows in the same scheme (1-unit rows,
# 1.5-unit gaps): D1/D4/D5 | D2/D3 | D6/D8 | D7/D9 (D8 from old D6, D9 from old D7); y limits and group titles
# moved up 2 units and the height raised 82 -> 92 mm so rows keep their spacing. The per-gene z-score is now
# across nine domain means.
# Refined Figure 2I RNA marker dot matrix.
# Rows are certified domains, columns are genes, colour is the per-gene
# seven-domain z-score, and point size is percentage of domain cells expressing.
# The existing Figure 2I outputs are never overwritten.
# nolint start: object_usage_linter

suppressPackageStartupMessages({
  library(ggplot2)
  library(reticulate)
})

invisible(utils::globalVariables(c(
  "domain_index", "gene_index", "pct_expressing", "row_z"
)))

args <- commandArgs(trailingOnly = TRUE)
LOGCPM_ONLY <- "--logcpm-only" %in% args
GENE_Z_ONLY <- "--gene-z-only" %in% args
if (LOGCPM_ONLY && GENE_Z_ONLY) {
  stop("--logcpm-only and --gene-z-only cannot be used together.")
}

# -----------------------------------------------------------------------------
# Pinned inputs and independent output
# -----------------------------------------------------------------------------
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results")
CORE_RDS <- file.path(
  RESULTS_ROOT, "20261125_v0.2.5.2_COADFigures_12Domains", "core_export", "coad_xenium5k_results.rds"
)
H5AD_PATH <- file.path(
  PROJECT_ROOT,
  "data/spatch/coad_xenium/xenium/transcriptome/transcriptome/adata.h5ad"
)
FIGURE_DIR <- file.path(
  RESULTS_ROOT,
  "20261127_v0.2.5.2_COADFigures_12Domains_Panels",
  "figures", "figure2"
)
OUTPUT_BASE <- file.path(
  FIGURE_DIR,
  "Fig2_I_expanded_marker_signature_heatmap_refined"
)
LOGCPM_OUTPUT_BASE <- file.path(
  FIGURE_DIR,
  "Fig2_I_expanded_marker_signature_heatmap_refined_logCPM"
)
GENE_Z_OUTPUT_BASE <- file.path(
  FIGURE_DIR,
  "Fig2_I_expanded_marker_signature_heatmap_refined_gene_wise_zscore"
)
CELL2LOC_PY <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"

required_files <- c(CORE_RDS, H5AD_PATH, CELL2LOC_PY)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop("Missing required input(s): ", paste(missing_files, collapse = ", "))
}
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

BASE_PT <- 7
WIDTH_MM <- 120
HEIGHT_MM <- 107   # 27 Nov 2026: 12 rows (was 92 for 9)
if (WIDTH_MM > 180 || HEIGHT_MM > 170) {
  stop("Nature dimensions must not exceed 180 x 170 mm.")
}

# Top-to-bottom domain order requested for the refined panel.
DOMAIN_ORDER <- c("D1", "D4", "D5", "D2", "D3", "D6", "D8", "D12", "D7", "D11", "D10", "D9")

# Final 18-gene panel; no B-cell block.
GENE_GROUPS <- list(
  Proliferation = c("MKI67", "TOP2A"),
  Differentiated = c("KRT20", "DUOX2"),
  `Mucin-associated` = c("MUC4", "FCGBP"),
  Epithelium = c("EPCAM", "CDH1"),
  Plasma = c("XBP1", "MZB1"),
  `Antibody secretion/ER` = c("DERL3", "TENT5C"),
  Myeloid = c("CD14", "CD68"),
  `Vascular/mural` = c("PDGFRB", "MCAM"),
  Endothelium = c("CDH5", "CLDN5")
)
GENE_ORDER <- unname(unlist(GENE_GROUPS, use.names = FALSE))
if (length(GENE_ORDER) != 18L || anyDuplicated(GENE_ORDER)) {
  stop("The refined marker panel must contain 18 unique genes.")
}

group_display <- c(
  Proliferation = "Proliferation",
  Differentiated = "Differentiated",
  `Mucin-associated` = "Mucin-\nassociated",
  Epithelium = "Epithelium",
  Plasma = "Plasma",
  `Antibody secretion/ER` = "Antibody\nsecretion ER",
  Myeloid = "Myeloid",
  `Vascular/mural` = "Vascular\nmural",
  Endothelium = "Endothelium"
)

# -----------------------------------------------------------------------------
# Load raw counts for selected genes and normalize exactly as the original panel
# -----------------------------------------------------------------------------
message("[Figure I refined] loading stored domains and Xenium counts")
core <- readRDS(CORE_RDS)
if (length(core$hssc_cert) != nrow(core$cell_index)) {
  stop("Stored HSSC labels do not align with core$cell_index.")
}
if (!setequal(sort(unique(core$hssc_cert)), 1:12)) {
  stop("Expected exactly 12 certified domains.")
}

Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
reticulate::use_python(CELL2LOC_PY, required = TRUE)
anndata <- reticulate::import("anndata")
numpy <- reticulate::import("numpy")
adata <- anndata$read_h5ad(H5AD_PATH, backed = "r")
all_genes <- as.character(reticulate::py_to_r(adata$var_names$to_list()))
missing_genes <- setdiff(GENE_ORDER, all_genes)
if (length(missing_genes) > 0L) {
  stop("Panel genes absent from h5ad: ", paste(missing_genes, collapse = ", "))
}

row_indices <- as.integer(core$cell_index$cell_idx_in_h5ad - 1L)
gene_indices <- as.integer(match(GENE_ORDER, all_genes) - 1L)
reticulate::py_run_string("
import numpy as np
import scipy.sparse as sp

def _figure_i_expression(adata, rows, cols):
    rows = np.asarray(rows, dtype=np.int64).ravel()
    cols = np.asarray(cols, dtype=np.int64).ravel()
    x_rows = adata.X[rows, :]
    if not sp.issparse(x_rows):
        x_rows = sp.csr_matrix(x_rows)
    library_size = np.asarray(x_rows.sum(axis=1)).ravel()
    library_size[library_size == 0] = 1.0
    x_selected = x_rows[:, cols]
    if sp.issparse(x_selected):
        x_selected = x_selected.toarray()
    else:
        x_selected = np.asarray(x_selected)
    x_log = np.log1p(1e4 * x_selected / library_size[:, None])
    x_logcpm = np.log1p(1e6 * x_selected / library_size[:, None])
    detected = x_selected > 0
    return x_log, x_logcpm, detected, library_size
")
expression_result <- reticulate::py$`_figure_i_expression`(
  adata,
  numpy$array(row_indices, dtype = "int64"),
  numpy$array(gene_indices, dtype = "int64")
)
x_log <- reticulate::py_to_r(expression_result[[1L]])
x_logcpm <- reticulate::py_to_r(expression_result[[2L]])
x_detected <- reticulate::py_to_r(expression_result[[3L]])
library_size <- as.numeric(reticulate::py_to_r(expression_result[[4L]]))
colnames(x_log) <- GENE_ORDER
colnames(x_logcpm) <- GENE_ORDER
colnames(x_detected) <- GENE_ORDER

if (nrow(x_log) != nrow(core$cell_index) ||
    ncol(x_log) != length(GENE_ORDER) ||
    !identical(dim(x_log), dim(x_logcpm))) {
  stop("Extracted expression matrix has unexpected dimensions.")
}

# -----------------------------------------------------------------------------
# Per-domain mean expression, percentage expressed, and global row z-scores
# -----------------------------------------------------------------------------
plot_data <- do.call(rbind, lapply(DOMAIN_ORDER, function(domain) {
  domain_id <- as.integer(sub("^D", "", domain))
  selected <- as.integer(core$hssc_cert) == domain_id
  data.frame(
    domain = domain,
    gene = GENE_ORDER,
    n_cells = sum(selected),
    mean_log1p = colMeans(x_log[selected, , drop = FALSE]),
    mean_logcpm = colMeans(x_logcpm[selected, , drop = FALSE]),
    pct_expressing = 100 * colMeans(
      x_detected[selected, , drop = FALSE]
    ),
    stringsAsFactors = FALSE
  )
}))
plot_data$row_z <- ave(
  plot_data$mean_log1p,
  plot_data$gene,
  FUN = function(values) {
    standard_deviation <- stats::sd(values, na.rm = TRUE)
    if (!is.finite(standard_deviation) || standard_deviation == 0) {
      return(rep(0, length(values)))
    }
    (values - mean(values, na.rm = TRUE)) / standard_deviation
  }
)

# D1 is top and D7 is bottom, with visible gaps between domain chunks.
domain_y <- c(
  D1 = 13.5, D4 = 12.5, D5 = 11.5,
  D2 = 10.0, D3 = 9.0,
  D6 = 7.5, D8 = 6.5, D12 = 5.5,
  D7 = 4.0, D11 = 3.0, D10 = 2.0, D9 = 1.0
)
plot_data$domain_index <- unname(domain_y[plot_data$domain])
plot_data$gene_index <- match(plot_data$gene, GENE_ORDER)

gene_groups <- do.call(rbind, lapply(seq_along(GENE_GROUPS), function(i) {
  group_name <- names(GENE_GROUPS)[i]
  genes <- GENE_GROUPS[[i]]
  indices <- match(genes, GENE_ORDER)
  data.frame(
    group = group_name,
    display = unname(group_display[group_name]),
    xmin = min(indices) - 0.5,
    xmax = max(indices) + 0.5,
    xmid = mean(indices),
    title_y = if (i %% 2L == 1L) 14.85 else 15.85,
    stringsAsFactors = FALSE
  )
}))

# Separate boxes delimit D1/D4/D5 | D2/D3 | D6 | D7.
vertical_separators <- data.frame(
  x = seq(2.5, length(GENE_ORDER) - 0.5, by = 2)
)
domain_boxes <- data.frame(
  chunk = c("D1/D4/D5", "D2/D3", "D6/D8/D12", "D7/D11/D10/D9"),
  ymin = c(11.0, 8.5, 5.0, 0.5),
  ymax = c(14.0, 10.5, 8.0, 4.5),
  stringsAsFactors = FALSE
)
grid_vertical <- data.frame(x = seq_along(GENE_ORDER))
grid_vertical <- merge(grid_vertical, domain_boxes, all = TRUE)
black_vertical <- merge(vertical_separators, domain_boxes, all = TRUE)
grid_horizontal <- data.frame(
  y = unname(domain_y[DOMAIN_ORDER])
)
heatmap_borders <- transform(
  domain_boxes,
  xmin = 0.5,
  xmax = length(GENE_ORDER) + 0.5
)

# -----------------------------------------------------------------------------
# Original Figure I style with percentage-expressed point sizes
# -----------------------------------------------------------------------------
have_wes <- requireNamespace("wesanderson", quietly = TRUE)
if (have_wes) {
  z_colours <- as.character(wesanderson::wes_palette(
    "Zissou1", n = 64, type = "continuous"
  ))
} else {
  warning("wesanderson unavailable; using pinned Zissou1 colours.")
  z_colours <- grDevices::colorRampPalette(
    c("#3B9AB2", "#78B7C5", "#EBCC2A", "#E1AF00", "#F21A00")
  )(64)
}

plot_refined <- ggplot(
  plot_data,
  aes(x = gene_index, y = domain_index)
) +
  geom_segment(
    data = grid_vertical,
    aes(x = x, xend = x, y = ymin, yend = ymax),
    inherit.aes = FALSE,
    colour = "grey90", linewidth = 0.2
  ) +
  geom_segment(
    data = grid_horizontal,
    aes(
      x = 0.5, xend = length(GENE_ORDER) + 0.5,
      y = y, yend = y
    ),
    inherit.aes = FALSE,
    colour = "grey90", linewidth = 0.2
  ) +
  geom_point(
    aes(fill = row_z, size = pct_expressing),
    shape = 21, colour = "black", stroke = 0.25
  ) +
  geom_segment(
    data = black_vertical,
    aes(x = x, xend = x, y = ymin, yend = ymax),
    inherit.aes = FALSE,
    colour = "black", linewidth = 0.45
  ) +
  geom_rect(
    data = heatmap_borders,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = NA, colour = "black", linewidth = 0.5
  ) +
  geom_text(
    data = gene_groups,
    aes(x = xmid, y = title_y, label = display),
    inherit.aes = FALSE,
    colour = "black",
    size = (BASE_PT - 0.5) / ggplot2::.pt,
    lineheight = 0.9
  ) +
  scale_fill_gradientn(
    colours = z_colours,
    limits = c(-2, 2),
    oob = scales::squish,
    name = "Row z-score",
    guide = guide_colorbar(
      order = 1,
      direction = "horizontal",
      title.position = "top",
      title.hjust = 0,
      barwidth = grid::unit(26, "mm"),
      barheight = grid::unit(2.2, "mm")
    )
  ) +
  scale_size_area(
    limits = c(0, 100),
    breaks = c(10, 25, 50, 75, 100),
    max_size = 3.5,
    name = "% expressing",
    guide = guide_legend(
      order = 2,
      direction = "horizontal",
      title.position = "top",
      nrow = 1,
      override.aes = list(
        shape = 21, fill = "grey75", colour = "black", stroke = 0.25
      )
    )
  ) +
  scale_x_continuous(
    breaks = seq_along(GENE_ORDER),
    labels = GENE_ORDER,
    limits = c(0.5, length(GENE_ORDER) + 0.5),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = unname(domain_y[DOMAIN_ORDER]),
    labels = DOMAIN_ORDER,
    limits = c(0.35, 16.25),
    expand = c(0, 0)
  ) +
  coord_fixed(
    ratio = 0.55,
    clip = "off"
  ) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = BASE_PT) +
  theme(
    text = element_text(size = BASE_PT, colour = "black"),
    axis.text.x = element_text(
      angle = 90, hjust = 1, vjust = 0.5,
      size = BASE_PT, colour = "black"
    ),
    axis.text.y = element_text(size = BASE_PT, colour = "black"),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.box.just = "center",
    legend.title = element_text(size = BASE_PT),
    legend.text = element_text(size = BASE_PT),
    legend.key.height = grid::unit(3, "mm"),
    legend.spacing.x = grid::unit(3, "mm"),
    plot.margin = margin(t = 13, r = 2, b = 1, l = 2, "mm")
  )

# Absolute-expression companion: retain the same layout and point-size
# encoding, but replace per-gene z-scores with mean ln(CPM + 1).
plot_logcpm <- plot_refined + transform(plot_data, row_z = mean_logcpm)
plot_logcpm$scales$scales <- Filter(
  function(scale) !"fill" %in% scale$aesthetics,
  plot_logcpm$scales$scales
)
plot_logcpm <- plot_logcpm +
  scale_fill_gradientn(
    colours = z_colours,
    name = "Mean ln(CPM + 1)",
    guide = guide_colorbar(
      order = 1,
      direction = "horizontal",
      title.position = "top",
      title.hjust = 0,
      barwidth = grid::unit(26, "mm"),
      barheight = grid::unit(2.2, "mm")
    )
  )

plot_gene_z <- plot_refined
plot_gene_z$scales$scales <- Filter(
  function(scale) !"fill" %in% scale$aesthetics,
  plot_gene_z$scales$scales
)
plot_gene_z <- plot_gene_z +
  scale_fill_gradientn(
    colours = z_colours,
    limits = c(-2, 2),
    oob = scales::squish,
    name = "Gene-wise z-score",
    guide = guide_colorbar(
      order = 1,
      direction = "horizontal",
      title.position = "top",
      title.hjust = 0,
      barwidth = grid::unit(26, "mm"),
      barheight = grid::unit(2.2, "mm")
    )
  )

# -----------------------------------------------------------------------------
# Independent Nature-style export with exact source data
# -----------------------------------------------------------------------------
source_data <- list(
  plotted_data = plot_data,
  gene_groups = gene_groups,
  gene_order = GENE_ORDER,
  domain_order_top_to_bottom = DOMAIN_ORDER,
  domain_group_separators = c(
    "D1/D4/D5", "D2/D3", "D6/D8/D12", "D7/D11/D10/D9"
  ),
  selected_library_sizes = library_size,
  normalization = "log1p(10000 * raw_count / per-cell library size)",
  z_score_definition = paste(
    "For each gene, standardize the 12 certified-domain mean",
    "log1p-normalized expression values."
  ),
  percentage_definition = "100 * cells with raw count > 0 / domain cells",
  palette = list(
    family = "wesanderson::Zissou1",
    colours = z_colours
  ),
  dimensions_mm = c(width = WIDTH_MM, height = HEIGHT_MM)
)

if (!LOGCPM_ONLY && !GENE_Z_ONLY) {
  ggsave(
    paste0(OUTPUT_BASE, ".pdf"),
    plot = plot_refined,
    device = "pdf",
    width = WIDTH_MM / 25.4,
    height = HEIGHT_MM / 25.4,
    units = "in",
    limitsize = FALSE
  )
  ggsave(
    paste0(OUTPUT_BASE, ".png"),
    plot = plot_refined,
    device = "png",
    width = WIDTH_MM,
    height = HEIGHT_MM,
    units = "mm",
    dpi = 600,
    limitsize = FALSE
  )
  saveRDS(
    source_data,
    paste0(OUTPUT_BASE, ".rds"),
    compress = "xz"
  )
  message(
    "[Figure I refined] wrote ", OUTPUT_BASE,
    ".{pdf,png,rds} (", WIDTH_MM, " x ", HEIGHT_MM, " mm)"
  )
}

if (GENE_Z_ONLY) {
  gene_z_source_data <- source_data
  gene_z_source_data$scaling_axis <- paste(
    "Per gene across the 12 domains;",
    "column-wise in the displayed domain-by-gene matrix."
  )
  ggsave(
    paste0(GENE_Z_OUTPUT_BASE, ".pdf"),
    plot = plot_gene_z,
    device = "pdf",
    width = WIDTH_MM / 25.4,
    height = HEIGHT_MM / 25.4,
    units = "in",
    limitsize = FALSE
  )
  ggsave(
    paste0(GENE_Z_OUTPUT_BASE, ".png"),
    plot = plot_gene_z,
    device = "png",
    width = WIDTH_MM,
    height = HEIGHT_MM,
    units = "mm",
    dpi = 600,
    limitsize = FALSE
  )
  saveRDS(
    gene_z_source_data,
    paste0(GENE_Z_OUTPUT_BASE, ".rds"),
    compress = "xz"
  )
  message(
    "[Figure I refined] wrote ", GENE_Z_OUTPUT_BASE,
    ".{pdf,png,rds} (", WIDTH_MM, " x ", HEIGHT_MM, " mm)"
  )
}

if (!GENE_Z_ONLY) {
  logcpm_source_data <- source_data
  logcpm_source_data$normalization <- paste(
    "For each cell and gene: ln(1 + 1e6 * raw_count /",
    "per-cell library size); colour is the domain mean."
  )
  logcpm_source_data$z_score_definition <- NULL
  logcpm_source_data$colour_encoding <- "Mean ln(CPM + 1), without z-scoring"

  ggsave(
    paste0(LOGCPM_OUTPUT_BASE, ".pdf"),
    plot = plot_logcpm,
    device = "pdf",
    width = WIDTH_MM / 25.4,
    height = HEIGHT_MM / 25.4,
    units = "in",
    limitsize = FALSE
  )
  ggsave(
    paste0(LOGCPM_OUTPUT_BASE, ".png"),
    plot = plot_logcpm,
    device = "png",
    width = WIDTH_MM,
    height = HEIGHT_MM,
    units = "mm",
    dpi = 600,
    limitsize = FALSE
  )
  saveRDS(
    logcpm_source_data,
    paste0(LOGCPM_OUTPUT_BASE, ".rds"),
    compress = "xz"
  )

  message(
    "[Figure I refined] wrote ", LOGCPM_OUTPUT_BASE,
    ".{pdf,png,rds} (", WIDTH_MM, " x ", HEIGHT_MM, " mm)"
  )
}

# nolint end
