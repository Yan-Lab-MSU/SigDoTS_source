# 20260625_v0.2.4_DLPFC_Task3_PositiveControl_marker_programs_verification.R
#
# Track B of the HSSC-certified L6 subdomain biological verification:
#   predefined-marker-program module scoring with curated cell-type and
#   layer panels (no same-data marker discovery).
#
# Inputs
# ------
#   - Visium SpatialExperiment via spatialLIBD::fetch_data("spe").
#   - 4 per-section HSSC RDS files (Task 3 LAYER6 BANKSY K=3).
#
# Outputs
# -------
#   results/{DATE_CODE}_v0.2.4_DLPFC_l6_biological_verification/trackB_marker_programs/
#     <sid>/module_scores_per_spot.csv
#     <sid>/B1_marker_maps.pdf       (per-section spatial map, 4 panels)
#     B1a_celltype_spatial_grid.pdf  (4 sections x 6 cell types
#                                      spatial grid w/ HSSC overlay,
#                                      90 x 80 mm)
#     B1b_celltype_subdomain_violins.pdf  (paired cell-type violins +
#                                           per-section paired means)
#     B1c_program_spatial_grid.pdf   (4 sections x 4 laminar/program
#                                      panels incl. L6b/subplate,
#                                      90 x 110 mm)
#     B2_domain_program_heatmap.png + B2_domain_program_table.csv
#     B3_cross_section_contrast.png  + B3_contrast_table.csv
#     B3a_celltype_contrast.pdf      (6 cell-type panels, 90 x 70 mm)
#     B3b_program_contrast.pdf       (4 laminar/program panels incl.
#                                      L6b/subplate, 90 x 70 mm)
#     B4_DLPFC_L6_marker_signature_heatmap.pdf
#     B5_DLPFC_L6_representative_gene_spatial.pdf
#     pattern_classification.txt
#
# Run
# ---
#   # Full pipeline (loads SPE, computes scores, writes everything):
#   Rscript scripts/20260625_v0.2.4_DLPFC_Task3_PositiveControl_marker_programs_verification.R
#
#   # Re-render the B1 publication PDFs (B1, B1a, B1b, B1c) only, from
#   # cached per-spot CSVs:
#   Rscript scripts/20260625_v0.2.4_DLPFC_Task3_PositiveControl_marker_programs_verification.R --b1-only
#
# NOTE: --b1-only re-uses cached per-spot CSVs.  When MARKER_PANELS gains
# a new entry (e.g. L6b/subplate was added on 2026-04-30), the cached
# CSVs do not yet contain that column, so a full pipeline re-run is
# required once to recompute scores; --b1-only is sufficient afterwards.

suppressPackageStartupMessages({
  library(spatialLIBD)
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(Matrix)
  library(ggplot2)
  library(grid)
  library(patchwork)
  library(igraph)
  library(ggraph)
})

# ---- CLI ----
.cli_args <- commandArgs(trailingOnly = TRUE)
B1_ONLY   <- "--b1-only" %in% .cli_args
A1_ONLY <- "--a1-only" %in% .cli_args
HEATMAP_ONLY <- "--heatmap-only" %in% .cli_args
B5_ONLY <- "--b5-only" %in% .cli_args
B6_ONLY <- "--b6-only" %in% .cli_args

# ---- Config ----
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
TASK3_ROOT   <- file.path(PROJECT_ROOT, "results")
TASK3_TAG    <- "%s_spaSigClustHC_DLPFC_%s_v0.2.4_Task3_Discovery_LAYER6_BANKSY_K=3"
TASK3_RDS    <- "dlpfc_%s_task3_results.rds"

OUT_ROOT <- file.path(PROJECT_ROOT, "results",
                      paste0(format(Sys.Date(), "%Y%m%d"),
                             "_v0.2.4_DLPFC_l6_biological_verification"),
                      "trackB_marker_programs")
TRACKB_OUT_ROOT <- Sys.getenv("TRACKB_OUT_ROOT", unset = "")
if (nzchar(TRACKB_OUT_ROOT)) {
  OUT_ROOT <- normalizePath(TRACKB_OUT_ROOT, mustWork = FALSE)
}
dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
VERIFICATION_ROOT <- dirname(OUT_ROOT)
A1_SPLIT_ROOT <- Sys.getenv("A1_SPLIT_ROOT", unset = "")
if (nzchar(A1_SPLIT_ROOT)) {
  VERIFICATION_ROOT <- normalizePath(A1_SPLIT_ROOT, mustWork = FALSE)
}
A1_CACHE <- file.path(VERIFICATION_ROOT, "_cache",
                      "A1_prepared_intermediate.rds")

SECTION_IDS <- c("151673", "151674", "151675", "151676")
K_NN_LAYER  <- 20L

# ---- Marker panels (predefined per the verification plan) ----
MARKER_PANELS <- list(
  `Pan-neuronal` = c("SNAP25", "SYT1", "RBFOX3", "MAP2", "NEFL"),
  `Deep-layer/L6` = c("TLE4", "FOXP2", "BCL11B", "FEZF2", "TBR1",
                       "NTNG2", "EPHA5", "THEMIS"),
  `L5/6 excitatory` = c("PCP4", "BCL11B", "FEZF2", "TLE4", "EFNA5"),
  `Oligodendrocyte/myelin` = c("MOBP", "MBP", "PLP1", "MAG", "MOG",
                                "CNP", "CLDN11", "SOX10"),
  OPC = c("PDGFRA", "CSPG4", "VCAN", "OLIG1", "OLIG2"),
  Astrocyte = c("AQP4", "GFAP", "ALDH1L1", "SLC1A2", "SLC1A3", "ALDOC"),
  Microglia = c("CX3CR1", "P2RY12", "C1QA", "C1QB", "AIF1", "TYROBP"),
  `Endothelial/mural` = c("CLDN5", "PECAM1", "VWF", "FLT1",
                           "RGS5", "PDGFRB", "ACTA2"),
  `Inhibitory neuron` = c("GAD1", "GAD2", "SLC6A1", "PVALB", "SST",
                           "VIP", "LAMP5"),
  # L6b / subplate-derived neurons.  Both CTGF and the renamed symbol
  # CCN2 are listed so the gene-name lookup picks up whichever the
  # spatialLIBD spe uses.  See:
  #   Hoerder-Suabedissen & Molnar 2015 (Frontiers Neuroanat)
  #   Hodge et al. 2019 (Allen MTG)
  #   Bakken et al. 2021 (Cell)
  `L6b/subplate` = c("CTGF", "CCN2", "NXPH4", "CPLX3", "TRH", "LPAR1")
)
B1_HIGHLIGHT <- c("Deep-layer/L6", "L5/6 excitatory",
                  "Oligodendrocyte/myelin", "Astrocyte")
# Display labels for B1: clarify that the first two are NEURONAL marker
# panels (not cell-type modules), to avoid the "is this a cell type?"
# confusion.  Two-line so they fit in narrow Nature panels.
# The data column names themselves stay unchanged.
B1_DISPLAY <- c(
  `Deep-layer/L6`          = "L6 neurons\n(deep-layer)",
  `L5/6 excitatory`        = "L5/6 excit.\nneurons",
  `Oligodendrocyte/myelin` = "Oligo /\nmyelin",
  `Astrocyte`              = "Astrocyte\n"
)

# ---- B1b panels: pure cell-type modules, ordered deep -> superficial ----
# Used by the paired-violin figure (B1b), the cell-type spatial grid
# (B1a), and the cell-type contrast figure (B3a).  Order is chosen so
# that the deep-vs-superficial contrast in B3a falls roughly monotonically
# from left (most deep-L6-enriched) to right (most superficial-L6-enriched).
# Note: Deep-layer/L6 is a *layer/program* marker (lives in B1C/B3b
# instead) and Inhibitory neuron is a true cell type, so the cell-type
# panel set is: Oligo/myelin, OPC, Astrocyte, Microglia, Endothelial/mural,
# Inhibitory neuron.
B1B_PANELS <- c("Oligodendrocyte/myelin", "OPC", "Microglia",
                "Astrocyte", "Endothelial/mural", "Inhibitory neuron")
B1B_DISPLAY <- c(
  `Oligodendrocyte/myelin` = "Oligo /\nmyelin",
  `OPC`                    = "OPC\n",
  `Microglia`              = "Microglia\n",
  `Astrocyte`              = "Astrocyte\n",
  `Endothelial/mural`      = "Endothelial\n/ mural",
  `Inhibitory neuron`      = "Inhibitory\nneuron"
)

# ---- B1c panels: laminar / program panels (incl. new L6b/subplate) ----
# Used for the laminar-program spatial grid (B1c) and the laminar
# contrast figure (B3b).  Order is deep -> superficial so that the
# B3b contrast line is monotone from left (most deep-L6-enriched)
# to right (most superficial-L6-enriched).
# Together with B1a this gives a complete L6 sublamination story:
#   deep-L6       = L6b/subplate-derived neurons + WM/myelin transition,
#     enriched in the L6b/subplate panel and in the cell-type
#     Oligo/myelin + OPC panels shown in B1a.
#   superficial-L6 = L6a (CT/IT projection neurons), enriched in
#     L5/6 excitatory + Deep-layer/L6 + Pan-neuronal programs.
B1C_PANELS  <- c("L6b/subplate", "L5/6 excitatory",
                 "Deep-layer/L6", "Pan-neuronal")
B1C_DISPLAY <- c(
  `L6b/subplate`     = "L6b /\nsubplate",
  `L5/6 excitatory`  = "L5/6 excit.\nneurons",
  `Deep-layer/L6`    = "L6 excit.\nneurons (CT)",
  `Pan-neuronal`     = "Pan-\nneuronal"
)

# ---- B4 marker-gene heatmap: three principal programs ----
BASE_PT <- 7
B4_PDF <- file.path(OUT_ROOT, "B4_DLPFC_L6_marker_signature_heatmap.pdf")
B4_SOURCE_RDS <- file.path(
  OUT_ROOT, "B4_DLPFC_L6_marker_signature_heatmap_source.rds")
B4_SOURCE_CSV <- file.path(
  OUT_ROOT, "B4_DLPFC_L6_marker_signature_heatmap_source.csv")

B4_MARKER_PROGRAMS <- list(
  `Broad excitatory-neuronal` = c("SLC17A7", "CAMK2A", "SNAP25", "SYT1",
                                  "RBFOX3"),
  `Oligodendrocyte/myelination` = c("MBP", "PLP1", "MOBP", "MOG", "MAG")
)
B4_PROGRAM_DISPLAY <- c(
  `Broad excitatory-neuronal` = "Excitatory neuronal",
  `Oligodendrocyte/myelination` = "Oligodendrocyte"
)
B4_ROW_DOMAINS <- c("superficial-L6", "deep-L6")
B4_ROW_LABELS <- unlist(lapply(SECTION_IDS, function(sid) {
  paste(sid, B4_ROW_DOMAINS)
}), use.names = FALSE)

build_b4_requested_markers <- function() {
  out <- do.call(rbind, lapply(names(B4_MARKER_PROGRAMS), function(program) {
    data.frame(
      display_group = program,
      marker        = B4_MARKER_PROGRAMS[[program]],
      stringsAsFactors = FALSE
    )
  }))
  out$marker_key <- paste(out$display_group, out$marker, sep = "::")
  out
}

B4_REQUESTED_MARKERS <- build_b4_requested_markers()

# ---- B6 depth-binned gene-program line plots ----
B6_PDF <- file.path(OUT_ROOT, "B6_DLPFC_L6_depth_program_lines.pdf")
B6_SOURCE_RDS <- file.path(
  OUT_ROOT, "B6_DLPFC_L6_depth_program_lines_source.rds")
B6_SOURCE_CSV <- file.path(
  OUT_ROOT, "B6_DLPFC_L6_depth_program_lines_source.csv")
B6_N_BINS <- 10L
B6_KNN_GRAPH <- 8L

b6_line_colors <- function() {
  if (requireNamespace("wesanderson", quietly = TRUE)) {
    darj <- tryCatch(wesanderson::wes_palette("Darjeeling1"),
                     error = function(e) NULL)
    if (!is.null(darj) && length(darj) >= 5L) {
      return(c(`Excitatory neuronal` = as.character(darj[1]),
               Oligodendrocyte = as.character(darj[5])))
    }
  }
  c(`Excitatory neuronal` = "#FF0000", Oligodendrocyte = "#5AB4C5")
}

# ---- B5 representative marker-gene spatial maps ----
B5_PDF <- file.path(OUT_ROOT, "B5_DLPFC_L6_representative_gene_spatial.pdf")
B5_SOURCE_RDS <- file.path(
  OUT_ROOT, "B5_DLPFC_L6_representative_gene_spatial_source.rds")
B5_SOURCE_CSV <- file.path(
  OUT_ROOT, "B5_DLPFC_L6_representative_gene_spatial_source.csv")
B5B_PDF <- file.path(
  OUT_ROOT, "B5b_DLPFC_L6_representative_gene_spatial_L6only.pdf")
B5B_SOURCE_RDS <- file.path(
  OUT_ROOT, "B5b_DLPFC_L6_representative_gene_spatial_L6only_source.rds")
B5B_SOURCE_CSV <- file.path(
  OUT_ROOT, "B5b_DLPFC_L6_representative_gene_spatial_L6only_source.csv")
B5C_PDF <- file.path(
  OUT_ROOT, "B5c_DLPFC_L6_representative_gene_spatial_SNAP25_MBP.pdf")
B5C_SOURCE_RDS <- file.path(
  OUT_ROOT, "B5c_DLPFC_L6_representative_gene_spatial_SNAP25_MBP_source.rds")
B5C_SOURCE_CSV <- file.path(
  OUT_ROOT, "B5c_DLPFC_L6_representative_gene_spatial_SNAP25_MBP_source.csv")
B5D_PDF <- file.path(
  OUT_ROOT, "B5d_DLPFC_L6_representative_gene_spatial_SLC17A7_PLP1.pdf")
B5D_SOURCE_RDS <- file.path(
  OUT_ROOT, "B5d_DLPFC_L6_representative_gene_spatial_SLC17A7_PLP1_source.rds")
B5D_SOURCE_CSV <- file.path(
  OUT_ROOT, "B5d_DLPFC_L6_representative_gene_spatial_SLC17A7_PLP1_source.csv")

B5_MARKER_PROGRAMS <- list(
  `Superficial-L6` = c("SLC17A7", "SNAP25"),
  `Deep-L6`        = c("MBP", "PLP1")
)
B5_GENE_ORDER <- unlist(B5_MARKER_PROGRAMS, use.names = FALSE)
B5_GENE_GROUP <- setNames(
  rep(names(B5_MARKER_PROGRAMS), lengths(B5_MARKER_PROGRAMS)),
  B5_GENE_ORDER
)

b5_continuous_fill <- function(n = 100L) {
  if (requireNamespace("wesanderson", quietly = TRUE)) {
    pal <- tryCatch(
      wesanderson::wes_palette("Darjeeling1", n = n, type = "continuous"),
      error = function(e) NULL
    )
    if (!is.null(pal)) return(as.character(pal))
  }
  grDevices::colorRampPalette(c("#F3CFCB", "#F98400", "#00A08A"))(n)
}

b5_significance_fill <- function() {
  if (requireNamespace("wesanderson", quietly = TRUE)) {
    darj <- tryCatch(wesanderson::wes_palette("Darjeeling1"),
                     error = function(e) NULL)
    yellow <- if (!is.null(darj)) darj[3] else NA_character_
    red <- if (!is.null(darj)) darj[1] else NA_character_
    if (!is.na(yellow) && !is.na(red))
      return(list(low = as.character(yellow), mid = "#F7F7F7",
                  high = as.character(red)))
  }
  list(low = "#F2AD00", mid = "#F7F7F7", high = "#FF0000")
}

HSSC_PALETTE <- c(`superficial-L6` = "#1B9E77", `deep-L6` = "#D95F02",
                  unassigned = "#BDBDBD", `not-L6` = "grey90")

LAYER_PALETTE <- c(Layer1 = "#E41A1C", Layer2 = "#377EB8", Layer3 = "#4DAF4A",
                   Layer4 = "#984EA3", Layer5 = "#FF7F00", Layer6 = "#FFFF33",
                   WM = "#A65628")

# ---- B1 publication-quality plotter (Nature format) ----
#
# Builds a 1-row x 4-column ggplot of marker-module spatial maps for one
# section, with HSSC subdomain identity drawn as a colored ring around the
# spot fill (so that *both* the module score and the subdomain are
# decodable).  Output is a 90 mm wide PDF using theme_bw() with
# 8 pt text and aspect.ratio = 1 per panel, per Nature figure guidelines
# (90 mm single-column / 180 mm double-column / 170 mm full page depth).
#
# Args
#   per_spot_df : data.frame with columns x_pxl, y_pxl, hssc_label and
#                 each of `panel_names`.
#   sid         : section id (string), used in the caption.
#   panel_names : character vector of column names to plot, in column
#                 order.  Display labels come from B1_DISPLAY.
#   out_path    : output PDF path.
#   width_mm    : canvas width in mm (default 90 = half of Nature double
#                 column).
#   height_mm   : canvas height in mm (default 45).
#   base_size_pt: ggplot base font size in pt (default 8).
make_b1_publication_pdf <- function(per_spot_df, sid, panel_names,
                                    out_path,
                                    width_mm    = 90,
                                    height_mm   = 50,
                                    base_size_pt = 8) {
  panel_names <- intersect(panel_names, colnames(per_spot_df))
  if (length(panel_names) == 0L) {
    warning(sprintf("[trackB][B1pub] %s: no requested panels present.", sid))
    return(invisible(NULL))
  }
  display <- B1_DISPLAY[panel_names]
  display[is.na(display)] <- panel_names[is.na(display)]

  # Long-form for facet_wrap.
  long_list <- lapply(panel_names, function(p) {
    df <- per_spot_df[, c("x_pxl", "y_pxl", "hssc_label"), drop = FALSE]
    df$value <- per_spot_df[[p]]
    df$panel <- p
    df
  })
  df_long <- do.call(rbind, long_list)
  df_long$panel  <- factor(df_long$panel, levels = panel_names)
  df_long$y_plot <- -df_long$y_pxl  # flip image y so spot 1 is at top

  # Square data box so coord_cartesian + aspect.ratio = 1 don't distort.
  xr <- range(df_long$x_pxl,  na.rm = TRUE)
  yr <- range(df_long$y_plot, na.rm = TRUE)
  side <- max(diff(xr), diff(yr)) * 1.02
  xc <- mean(xr); yc <- mean(yr)
  xlim <- xc + c(-1, 1) * side / 2
  ylim <- yc + c(-1, 1) * side / 2

  # Symmetric color limits clipped at the 99th percentile of |z|.
  rng <- max(stats::quantile(abs(df_long$value), 0.99, na.rm = TRUE), 0.5,
             na.rm = TRUE)

  is_l6   <- df_long$hssc_label %in% c("superficial-L6", "deep-L6")
  df_bg   <- df_long[!is_l6, , drop = FALSE]
  df_l6   <- df_long[ is_l6, , drop = FALSE]
  df_l6$hssc_label <- factor(df_l6$hssc_label,
                             levels = c("superficial-L6", "deep-L6"))

  hssc_pal <- c(`superficial-L6` = "#1B9E77", `deep-L6` = "#D95F02")

  base_text <- ggplot2::element_text(size = base_size_pt)

  p <- ggplot() +
    # Background spots: filled circle, fill = module score, no border.
    geom_point(data = df_bg,
               aes(x = x_pxl, y = y_plot, fill = value),
               shape = 21, size = 0.45, stroke = 0,
               color = "transparent") +
    # L6 subdomain spots: same fill (so the value is decodable), plus a
    # thin colored ring keyed to the HSSC subdomain.  Larger size + thinner
    # stroke than the background spots so the fill stays visible.
    geom_point(data = df_l6,
               aes(x = x_pxl, y = y_plot,
                   fill = value, color = hssc_label),
               shape = 21, size = 1.0, stroke = 0.25) +
    facet_wrap(~ panel, nrow = 1,
               labeller = labeller(panel = display)) +
    scale_fill_gradient2(
      low = "#053061", mid = "#F7F7F7", high = "#67000D",
      midpoint = 0, limits = c(-rng, rng), oob = scales::squish,
      name = "Module score (z)",
      guide = guide_colorbar(
        barwidth     = unit(20, "mm"),
        barheight    = unit(1.6, "mm"),
        title.position = "top",
        title.hjust  = 0.5,
        title.theme  = base_text,
        label.theme  = base_text,
        order        = 1
      )
    ) +
    scale_color_manual(
      values = hssc_pal,
      name   = "HSSC L6 subdomain",
      guide  = guide_legend(
        override.aes = list(fill = "white", size = 2.2, stroke = 0.7),
        keywidth     = unit(3, "mm"),
        keyheight    = unit(3, "mm"),
        title.position = "top",
        title.hjust  = 0.5,
        title.theme  = base_text,
        label.theme  = base_text,
        order        = 2
      )
    ) +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(
      x = NULL, y = NULL,
      subtitle = sprintf("DLPFC %s", sid)
    ) +
    theme_bw(base_size = base_size_pt) +
    theme(
      aspect.ratio       = 1,
      axis.text          = element_blank(),
      axis.ticks         = element_blank(),
      axis.title         = element_blank(),
      panel.grid         = element_blank(),
      panel.spacing      = unit(1, "mm"),
      panel.border       = element_rect(color = "grey30",
                                        linewidth = 0.3, fill = NA),
      strip.background   = element_rect(fill = "grey92", color = NA),
      strip.text         = element_text(size = base_size_pt,
                                        lineheight = 0.85,
                                        margin = margin(1.5, 1, 1.5, 1)),
      legend.position    = "bottom",
      legend.box         = "horizontal",
      legend.box.spacing = unit(1, "mm"),
      legend.spacing.x   = unit(2, "mm"),
      legend.spacing.y   = unit(0.5, "mm"),
      legend.margin      = margin(0, 0, 0, 0),
      legend.text        = base_text,
      legend.title       = base_text,
      plot.subtitle      = element_text(size = base_size_pt,
                                        hjust = 0, color = "grey20",
                                        margin = margin(0, 0, 1, 1)),
      plot.margin        = margin(2, 2, 2, 2)
    )

  width_in  <- width_mm  / 25.4
  height_in <- height_mm / 25.4
  ggsave(out_path, plot = p,
         width = width_in, height = height_in, units = "in",
         device = cairo_pdf)
  invisible(out_path)
}

# ---- B1b publication-quality plotter (paired cell-type violins) ----
#
# For each requested cell-type marker module, draws a panel comparing the
# pooled spot-level z-score distribution between the two HSSC L6
# subdomains (superficial-L6 vs deep-L6), with the four per-section means
# overlaid as paired dots + connecting lines.  This is the figure that
# directly answers "is the L6 split meaningful by cell type?", whereas
# B1 (spatial maps) shows where each program lights up in tissue.
#
# Args
#   long_df     : data.frame of L6 spots only (sample_id, hssc_label, ...,
#                 plus one column per marker panel).  Must contain at
#                 least the columns sample_id, hssc_label, and each name
#                 in `panel_names`.
#   panel_names : ordered vector of column names to plot, one per panel.
#                 Display labels come from B1B_DISPLAY.
#   out_path    : output PDF path.
#   width_mm    : canvas width (default 180 = Nature double-column).
#   height_mm   : canvas height (default 65).
#   base_size_pt: ggplot base font size (default 8).
make_b1b_publication_pdf <- function(long_df, panel_names, out_path,
                                     width_mm     = 180,
                                     height_mm    = 65,
                                     base_size_pt = 8) {
  panel_names <- intersect(panel_names, colnames(long_df))
  if (length(panel_names) == 0L) {
    warning("[trackB][B1b] no requested panels present in long_df.")
    return(invisible(NULL))
  }
  long_df <- long_df[long_df$hssc_label %in%
                       c("superficial-L6", "deep-L6"), , drop = FALSE]
  if (nrow(long_df) == 0L) {
    warning("[trackB][B1b] no L6 rows in long_df.")
    return(invisible(NULL))
  }

  per_spot_long <- do.call(rbind, lapply(panel_names, function(p) {
    data.frame(
      sample_id  = as.character(long_df$sample_id),
      hssc_label = long_df$hssc_label,
      panel      = p,
      value      = long_df[[p]],
      stringsAsFactors = FALSE
    )
  }))
  per_spot_long$panel      <- factor(per_spot_long$panel,
                                     levels = panel_names)
  per_spot_long$hssc_label <- factor(per_spot_long$hssc_label,
                                     levels = c("superficial-L6",
                                                "deep-L6"))

  section_means <- aggregate(value ~ sample_id + panel + hssc_label,
                             data = per_spot_long,
                             FUN  = function(x) mean(x, na.rm = TRUE))
  section_means$sample_id <- factor(section_means$sample_id,
                                    levels = SECTION_IDS)

  hssc_pal  <- c(`superficial-L6` = "#1B9E77", `deep-L6` = "#D95F02")
  shape_pal <- c(`151673` = 21, `151674` = 22,
                 `151675` = 23, `151676` = 24)

  display <- B1B_DISPLAY[panel_names]
  display[is.na(display)] <- panel_names[is.na(display)]

  base_text <- ggplot2::element_text(size = base_size_pt)

  p <- ggplot(per_spot_long, aes(x = hssc_label, y = value)) +
    geom_hline(yintercept = 0, linetype = "dashed",
               color = "grey60", linewidth = 0.25) +
    geom_violin(aes(fill = hssc_label),
                color = NA, alpha = 0.45,
                trim = FALSE, scale = "width") +
    geom_boxplot(width = 0.16, outlier.shape = NA,
                 color = "grey20", linewidth = 0.3,
                 fill = "white") +
    geom_line(data = section_means,
              aes(x = hssc_label, y = value, group = sample_id),
              color = "grey15", linewidth = 0.5, alpha = 0.85,
              inherit.aes = FALSE) +
    geom_point(data = section_means,
               aes(x = hssc_label, y = value, shape = sample_id),
               color = "black", fill = "white",
               size = 1.9, stroke = 0.5,
               inherit.aes = FALSE) +
    coord_cartesian(ylim = c(-2.5, 2.5), expand = TRUE) +
    facet_wrap(~ panel, nrow = 1,
               labeller = labeller(panel = display)) +
    scale_fill_manual(
      values = hssc_pal,
      name   = "HSSC L6 subdomain",
      guide  = guide_legend(
        order        = 1,
        title.position = "top",
        title.hjust  = 0.5,
        keywidth     = unit(3, "mm"),
        keyheight    = unit(3, "mm"),
        title.theme  = base_text,
        label.theme  = base_text
      )
    ) +
    scale_shape_manual(
      values = shape_pal,
      name   = "Section",
      drop   = FALSE,
      guide  = guide_legend(
        order        = 2,
        nrow         = 1,
        title.position = "top",
        title.hjust  = 0.5,
        override.aes = list(size = 1.6, color = "black",
                            fill = "white", stroke = 0.4),
        title.theme  = base_text,
        label.theme  = base_text
      )
    ) +
    scale_x_discrete(labels = c(`superficial-L6` = "super",
                                `deep-L6`        = "deep")) +
    labs(x = NULL, y = "Module score (z)",
         subtitle = "Track B / B1b: cell-type module scores per HSSC L6 subdomain (4 sections)") +
    theme_bw(base_size = base_size_pt) +
    theme(
      aspect.ratio       = 1,
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey92",
                                        linewidth = 0.2),
      panel.spacing      = unit(1.5, "mm"),
      panel.border       = element_rect(color = "grey30",
                                        linewidth = 0.3, fill = NA),
      strip.background   = element_rect(fill = "grey92", color = NA),
      strip.text         = element_text(size = base_size_pt,
                                        lineheight = 0.85,
                                        margin = margin(1.5, 1, 1.5, 1)),
      axis.text          = base_text,
      axis.title.y       = base_text,
      axis.ticks.length  = unit(0.6, "mm"),
      legend.position    = "bottom",
      legend.box         = "horizontal",
      legend.box.spacing = unit(1, "mm"),
      legend.spacing.x   = unit(2, "mm"),
      legend.spacing.y   = unit(0.5, "mm"),
      legend.margin      = margin(0, 0, 0, 0),
      legend.text        = base_text,
      legend.title       = base_text,
      plot.subtitle      = element_text(size = base_size_pt,
                                        hjust = 0, color = "grey20",
                                        margin = margin(0, 0, 1, 1)),
      plot.margin        = margin(2, 2, 2, 2)
    )

  width_in  <- width_mm  / 25.4
  height_in <- height_mm / 25.4
  ggsave(out_path, plot = p,
         width = width_in, height = height_in, units = "in",
         device = cairo_pdf)
  invisible(out_path)
}

# ---- B1a publication-quality plotter (4 sections x 6 cell types grid) ----
#
# Builds a single PDF with `facet_grid(sample_id ~ panel)`: rows are the
# 4 DLPFC sections, columns are the 6 pure cell-type marker modules.
# Each cell shows a spatial map with HSSC L6 subdomain identity drawn as
# a thin colored ring around the spot fill (so module score AND
# subdomain are decodable in the same panel).  Coordinates are
# normalized per section to a unit square so each section's tissue keeps
# its true aspect within square panels.
#
# Args
#   per_section_dfs : named list of per-spot data.frames, one per
#                     section (names = sample IDs).  Each must contain
#                     x_pxl, y_pxl, hssc_label, and each panel column.
#   panel_names     : ordered cell-type module column names.  Display
#                     labels come from B1B_DISPLAY.
#   out_path        : output PDF path.
#   width_mm        : canvas width (default 180).
#   height_mm       : canvas height (default 130).
#   base_size_pt    : ggplot base font size in pt (default 8).
#   bg_size, l6_size: background-spot and L6-spot point sizes.  Auto-
#                     scaled to roughly preserve appearance across
#                     canvas widths if left NULL (defaults tuned for
#                     180 mm wide; halved for 90 mm wide, etc.).
#   l6_stroke       : ring stroke width for L6 spots; auto-scaled like
#                     l6_size when NULL.
#   colorbar_width_mm: width of the module-score colorbar (auto = 28
#                     at 180 mm, scales linearly with canvas width).
make_b1a_publication_pdf <- function(per_section_dfs,
                                     panel_names,
                                     out_path,
                                     display_labels = B1B_DISPLAY,
                                     width_mm     = 180,
                                     height_mm    = 130,
                                     base_size_pt = 8,
                                     bg_size      = NULL,
                                     l6_size      = NULL,
                                     l6_stroke    = NULL,
                                     colorbar_width_mm = NULL) {
  scale_w     <- width_mm / 180
  if (is.null(bg_size))           bg_size           <- 0.22 * scale_w
  if (is.null(l6_size))           l6_size           <- 0.55 * scale_w
  if (is.null(l6_stroke))         l6_stroke         <- 0.20 * scale_w
  if (is.null(colorbar_width_mm)) colorbar_width_mm <- 28   * scale_w
  if (length(per_section_dfs) == 0L) {
    warning("[trackB][B1a] no per-section data frames supplied.")
    return(invisible(NULL))
  }
  available <- Reduce(intersect, lapply(per_section_dfs, colnames))
  panel_names <- intersect(panel_names, available)
  if (length(panel_names) == 0L) {
    warning("[trackB][B1a] no requested panels present in all sections.")
    return(invisible(NULL))
  }
  display <- display_labels[panel_names]
  display[is.na(display)] <- panel_names[is.na(display)]

  # Build a long-form data frame with per-section *normalized* coords so
  # facet_grid(... scales = "fixed") yields square panels with the
  # tissue's true aspect ratio preserved within each section.
  build_section_long <- function(sid, df) {
    if (is.null(df) || nrow(df) == 0L) return(NULL)
    xv <- df$x_pxl
    yv <- -df$y_pxl  # flip image y (origin top-left -> bottom-left)
    xr <- range(xv, na.rm = TRUE)
    yr <- range(yv, na.rm = TRUE)
    side <- max(diff(xr), diff(yr)) * 1.02
    xc <- mean(xr); yc <- mean(yr)
    x_norm <- (xv - xc) / side + 0.5
    y_norm <- (yv - yc) / side + 0.5
    do.call(rbind, lapply(panel_names, function(p) {
      data.frame(
        sample_id  = as.character(sid),
        x_norm     = x_norm,
        y_norm     = y_norm,
        hssc_label = df$hssc_label,
        panel      = p,
        value      = df[[p]],
        stringsAsFactors = FALSE
      )
    }))
  }
  long_list <- lapply(names(per_section_dfs), function(sid) {
    build_section_long(sid, per_section_dfs[[sid]])
  })
  df_long <- do.call(rbind, long_list)
  if (is.null(df_long) || nrow(df_long) == 0L) {
    warning("[trackB][B1a] no rows in long-form data.")
    return(invisible(NULL))
  }
  df_long$panel     <- factor(df_long$panel,     levels = panel_names)
  df_long$sample_id <- factor(df_long$sample_id,
                              levels = names(per_section_dfs))

  rng <- max(stats::quantile(abs(df_long$value), 0.99, na.rm = TRUE), 0.5,
             na.rm = TRUE)

  is_l6 <- df_long$hssc_label %in% c("superficial-L6", "deep-L6")
  df_bg <- df_long[!is_l6, , drop = FALSE]
  df_l6 <- df_long[ is_l6, , drop = FALSE]
  df_l6$hssc_label <- factor(df_l6$hssc_label,
                             levels = c("superficial-L6", "deep-L6"))

  hssc_pal <- c(`superficial-L6` = "#1B9E77", `deep-L6` = "#D95F02")
  base_text <- ggplot2::element_text(size = base_size_pt)

  p <- ggplot() +
    geom_point(data = df_bg,
               aes(x = x_norm, y = y_norm, fill = value),
               shape = 21, size = bg_size, stroke = 0,
               color = "transparent") +
    geom_point(data = df_l6,
               aes(x = x_norm, y = y_norm,
                   fill = value, color = hssc_label),
               shape = 21, size = l6_size, stroke = l6_stroke) +
    facet_grid(sample_id ~ panel,
               labeller = labeller(panel = display),
               switch = "y") +
    scale_fill_gradient2(
      low = "#053061", mid = "#F7F7F7", high = "#67000D",
      midpoint = 0, limits = c(-rng, rng), oob = scales::squish,
      name = "Module score (z)",
      guide = guide_colorbar(
        barwidth     = unit(colorbar_width_mm, "mm"),
        barheight    = unit(1.6, "mm"),
        title.position = "top",
        title.hjust  = 0.5,
        title.theme  = base_text,
        label.theme  = base_text,
        order        = 1
      )
    ) +
    scale_color_manual(
      values = hssc_pal,
      name   = "HSSC L6 subdomain",
      guide  = guide_legend(
        override.aes = list(fill = "white", size = 2.0, stroke = 0.6),
        keywidth     = unit(3, "mm"),
        keyheight    = unit(3, "mm"),
        title.position = "top",
        title.hjust  = 0.5,
        title.theme  = base_text,
        label.theme  = base_text,
        order        = 2
      )
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    labs(x = NULL, y = NULL,
         subtitle = sprintf(
           "Track B: HSSC L6 marker maps (%dx%d)",
           length(per_section_dfs), length(panel_names))) +
    theme_bw(base_size = base_size_pt) +
    theme(
      aspect.ratio       = 1,
      axis.text          = element_blank(),
      axis.ticks         = element_blank(),
      axis.title         = element_blank(),
      panel.grid         = element_blank(),
      panel.spacing      = unit(0.8, "mm"),
      panel.border       = element_rect(color = "grey30",
                                        linewidth = 0.3, fill = NA),
      strip.background   = element_rect(fill = "grey92", color = NA),
      strip.placement    = "outside",
      strip.text.x       = element_text(size = base_size_pt,
                                        lineheight = 0.85,
                                        margin = margin(1.5, 1, 1.5, 1)),
      strip.text.y.left  = element_text(size = base_size_pt,
                                        angle = 90,
                                        margin = margin(1, 1.5, 1, 1.5)),
      legend.position    = "bottom",
      legend.box         = "horizontal",
      legend.box.spacing = unit(1, "mm"),
      legend.spacing.x   = unit(2, "mm"),
      legend.spacing.y   = unit(0.5, "mm"),
      legend.margin      = margin(0, 0, 0, 0),
      legend.text        = base_text,
      legend.title       = base_text,
      plot.subtitle      = element_text(size = base_size_pt,
                                        hjust = 0, color = "grey20",
                                        margin = margin(0, 0, 1, 1)),
      plot.margin        = margin(2, 2, 2, 2)
    )

  width_in  <- width_mm  / 25.4
  height_in <- height_mm / 25.4
  ggsave(out_path, plot = p,
         width = width_in, height = height_in, units = "in",
         device = cairo_pdf)
  invisible(out_path)
}

# ---- Helper: B3-style cross-section contrast as Nature-style PDF ----
# Renders a single-panel deep-vs-superficial contrast line plot for an
# arbitrary subset of marker panels, mirroring the styling of B1a/B1c.
# Used to split the original 10-panel B3 into B3a (cell types) and
# B3b (laminar/program panels).
#
# Args:
#   contrasts_df   : long data.frame with columns sample_id, panel,
#                    delta_deep_minus_superficial.  Same object used
#                    for the existing B3 PNG.
#   panel_names    : ordered character vector of panels to keep
#                    (e.g. B1B_PANELS or B1C_PANELS).  Sets the
#                    x-axis order.
#   out_path       : output PDF path.
#   display_labels : named character vector mapping panel -> two-line
#                    display label (e.g. B1B_DISPLAY, B1C_DISPLAY).
#                    Falls back to the raw panel name when missing.
#   width_mm       : canvas width (default 180, matches B1a / B1c).
#   height_mm      : canvas height (default 80; the plot panel fills the
#                    full canvas width since aspect.ratio is intentionally
#                    NOT enforced here -- a single-panel line chart reads
#                    better as a wide rectangle than a square).
#   base_size_pt   : ggplot base font size in pt (default 8).
#   x_angle        : angle (deg) for x-tick labels.  0 keeps the existing
#                    horizontal two-line layout (works at >=180 mm canvas).
#                    Use 45 for narrow canvases (e.g. 90 mm) to avoid
#                    overlap.  When non-zero, the function also strips
#                    embedded newlines from display labels so the angled
#                    text is single-line.
make_b3_publication_pdf <- function(contrasts_df,
                                    panel_names,
                                    out_path,
                                    display_labels,
                                    width_mm     = 180,
                                    height_mm    = 80,
                                    base_size_pt = 8,
                                    x_angle      = 0) {
  if (is.null(contrasts_df) || nrow(contrasts_df) == 0L) {
    warning("[trackB][B3pub] empty contrasts_df; skipping ", out_path)
    return(invisible(NULL))
  }
  panel_names <- intersect(panel_names, unique(as.character(contrasts_df$panel)))
  if (length(panel_names) == 0L) {
    warning("[trackB][B3pub] no requested panels present; skipping ",
            out_path)
    return(invisible(NULL))
  }
  df <- contrasts_df[as.character(contrasts_df$panel) %in% panel_names, ,
                     drop = FALSE]
  display <- display_labels[panel_names]
  display[is.na(display)] <- panel_names[is.na(display)]
  if (x_angle != 0) {
    # Angled labels read better as single-line text.
    display <- gsub("\n", " ", display, fixed = TRUE)
  }
  df$panel <- factor(as.character(df$panel),
                     levels = panel_names,
                     labels = display)
  df$sample_id <- factor(as.character(df$sample_id),
                         levels = sort(unique(as.character(df$sample_id))))

  base_text <- ggplot2::element_text(size = base_size_pt)
  n_sec <- length(levels(df$sample_id))
  n_pan <- length(panel_names)

  p <- ggplot2::ggplot(df,
                       ggplot2::aes(x = panel,
                                    y = delta_deep_minus_superficial,
                                    color = sample_id,
                                    group = sample_id)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        color = "grey50", linewidth = 0.3) +
    ggplot2::geom_line(alpha = 0.7, linewidth = 0.4) +
    ggplot2::geom_point(size = 1.2) +
    ggplot2::stat_summary(ggplot2::aes(group = 1), fun = mean,
                          geom = "line", color = "black",
                          linewidth = 0.5, linetype = "solid") +
    ggplot2::stat_summary(ggplot2::aes(group = 1), fun = mean,
                          geom = "point", color = "black",
                          shape = 18, size = 1.6) +
    ggplot2::scale_color_brewer(palette = "Dark2",
                                name = "Section",
                                guide = ggplot2::guide_legend(
                                  keywidth   = ggplot2::unit(3, "mm"),
                                  keyheight  = ggplot2::unit(3, "mm"),
                                  title.position = "left",
                                  title.theme = base_text,
                                  label.theme = base_text,
                                  nrow = 1
                                )) +
    ggplot2::labs(
      x = NULL,
      y = expression(Delta~("deep - superficial")),
      subtitle = sprintf(
        "Track B: deep - superficial contrast (%dx%d)",
        n_sec, n_pan)
    ) +
    ggplot2::theme_bw(base_size = base_size_pt) +
    ggplot2::theme(
      axis.text          = base_text,
      axis.text.x        = ggplot2::element_text(
                            size       = base_size_pt,
                            lineheight = 0.85,
                            angle      = x_angle,
                            hjust      = if (x_angle != 0) 1 else 0.5,
                            vjust      = if (x_angle != 0) 1 else 1,
                            margin     = ggplot2::margin(1, 0, 0, 0)),
      axis.title         = base_text,
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.border       = ggplot2::element_rect(color = "grey30",
                                                 linewidth = 0.3,
                                                 fill = NA),
      legend.position    = "bottom",
      legend.box         = "horizontal",
      legend.box.spacing = ggplot2::unit(1, "mm"),
      legend.margin      = ggplot2::margin(0, 0, 0, 0),
      legend.text        = base_text,
      legend.title       = base_text,
      plot.subtitle      = ggplot2::element_text(size = base_size_pt,
                                                 hjust = 0,
                                                 color = "grey20",
                                                 margin = ggplot2::margin(0, 0, 1, 1)),
      plot.margin        = ggplot2::margin(2, 4, 2, 2)
    )

  width_in  <- width_mm  / 25.4
  height_in <- height_mm / 25.4
  ggsave(out_path, plot = p,
         width = width_in, height = height_in, units = "in",
         device = cairo_pdf)
  invisible(out_path)
}

# ---- B4 marker-gene heatmap in the VisiumHD Fig1_I style ----
b4_diverging_fill <- function() {
  if (requireNamespace("wesanderson", quietly = TRUE)) {
    darj <- tryCatch(wesanderson::wes_palette("Darjeeling1"),
                     error = function(e) NULL)
    low <- if (!is.null(darj)) darj[5] else NA_character_
    high <- if (!is.null(darj)) darj[1] else NA_character_
    if (!is.na(low) && !is.na(high))
      return(list(low = as.character(low), mid = "#F7F7F7",
                  high = as.character(high)))
  }
  list(low = "#5AB4C5", mid = "#F7F7F7", high = "#FF0000")
}

collect_b4_marker_means <- function(X_full, C_full, gene_name_to_id,
                                    hssc_label, sid) {
  rows <- list()
  l6_mask <- hssc_label %in% B4_ROW_DOMAINS
  for (i in seq_len(nrow(B4_REQUESTED_MARKERS))) {
    marker <- B4_REQUESTED_MARKERS$marker[i]
    gene_id <- unname(gene_name_to_id[marker])
    available <- !is.na(gene_id) && gene_id %in% colnames(X_full)
    spot_z <- rep(NA_real_, nrow(X_full))
    if (available && any(l6_mask)) {
      x <- X_full[l6_mask, gene_id]
      s <- stats::sd(x, na.rm = TRUE)
      z <- if (!is.finite(s) || s == 0) {
        rep(0, length(x))
      } else {
        (x - mean(x, na.rm = TRUE)) / s
      }
      spot_z[l6_mask] <- z
    }
    for (domain in B4_ROW_DOMAINS) {
      mask <- hssc_label == domain
      mean_log1p <- NA_real_
      mean_z_score <- NA_real_
      fraction_detected <- NA_real_
      if (available && any(mask)) {
        mean_log1p <- mean(X_full[mask, gene_id], na.rm = TRUE)
        mean_z_score <- mean(spot_z[mask], na.rm = TRUE)
        fraction_detected <- mean(C_full[mask, gene_id] > 0, na.rm = TRUE)
      }
      rows[[length(rows) + 1L]] <- data.frame(
        sample_id        = sid,
        hssc_label       = domain,
        row_label        = paste(sid, domain),
        display_group    = B4_REQUESTED_MARKERS$display_group[i],
        marker           = marker,
        marker_key       = B4_REQUESTED_MARKERS$marker_key[i],
        gene_id          = if (available) gene_id else NA_character_,
        mean_log1p       = mean_log1p,
        mean_z_score     = mean_z_score,
        fraction_detected = fraction_detected,
        n_spots          = sum(mask),
        marker_available = available,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

write_b4_marker_signature_heatmap <- function(marker_long,
                                              out_pdf = B4_PDF,
                                              out_csv = B4_SOURCE_CSV,
                                              out_rds = B4_SOURCE_RDS,
                                              width_mm = 90,
                                              height_mm = 65,
                                              base_size_pt = BASE_PT) {
  if (is.null(marker_long) || nrow(marker_long) == 0L) {
    warning("[trackB][B4] empty marker_long; skipping marker heatmap.")
    return(invisible(NULL))
  }

  marker_levels <- B4_REQUESTED_MARKERS$marker_key
  marker_labels <- B4_REQUESTED_MARKERS$marker
  group_levels  <- names(B4_MARKER_PROGRAMS)
  row_levels    <- B4_ROW_LABELS

  marker_long$display_group <- factor(marker_long$display_group,
                                      levels = group_levels)
  marker_long$marker_key <- factor(as.character(marker_long$marker_key),
                                   levels = marker_levels)
  marker_long$row_label <- factor(marker_long$row_label,
                                  levels = row_levels)
  marker_long <- marker_long[
    !is.na(marker_long$marker_key) & !is.na(marker_long$row_label), ,
    drop = FALSE
  ]

  if (!all(c("mean_z_score", "fraction_detected") %in%
           colnames(marker_long))) {
    stop("[trackB][B4] marker_long must contain mean_z_score and ",
         "fraction_detected. Run the full refined script once to rebuild ",
         "the B4 source CSV.")
  }

  n_genes <- length(marker_levels)
  n_rows  <- length(row_levels)
  marker_long$marker_idx <- as.integer(marker_long$marker_key)
  marker_long$row_idx <- match(as.character(marker_long$row_label),
                               rev(row_levels))

  gene_idx <- setNames(seq_len(n_genes), marker_levels)
  group_ann <- do.call(rbind, lapply(group_levels, function(g) {
    genes <- B4_REQUESTED_MARKERS$marker_key[
      B4_REQUESTED_MARKERS$display_group == g]
    idx <- unname(gene_idx[genes])
    data.frame(
      label = unname(B4_PROGRAM_DISPLAY[g]),
      xmin  = min(idx) - 0.5,
      xmax  = max(idx) + 0.5,
      x_mid = mean(idx),
      stringsAsFactors = FALSE
    )
  }))
  group_sizes <- vapply(group_levels, function(g) {
    sum(B4_REQUESTED_MARKERS$display_group == g)
  }, integer(1))
  group_sep <- data.frame(x = head(cumsum(group_sizes), -1L) + 0.5)
  group_sep <- group_sep[is.finite(group_sep$x), , drop = FALSE]
  row_sep <- data.frame(y = seq(2.5, n_rows - 0.5, by = 2))
  row_sep <- row_sep[is.finite(row_sep$y), , drop = FALSE]

  finite_z <- marker_long$mean_z_score[is.finite(marker_long$mean_z_score)]
  lim <- if (length(finite_z) == 0L) {
    1
  } else {
    max(1, min(max(stats::quantile(abs(finite_z), 0.95,
                                   names = FALSE), na.rm = TRUE), 2))
  }
  y_panel_top <- n_rows + 0.5
  bracket_ymin <- y_panel_top + 0.10
  bracket_ymax <- y_panel_top + 0.28
  label_y <- y_panel_top + 0.55
  wes_div <- b4_diverging_fill()
  point_df <- marker_long[
    marker_long$marker_available & is.finite(marker_long$mean_z_score), ,
    drop = FALSE
  ]

  p <- ggplot() +
    geom_segment(data = group_sep,
                 aes(x = .data$x, xend = .data$x,
                     y = 0.5, yend = bracket_ymax),
                 inherit.aes = FALSE, colour = "grey40", linewidth = 0.35) +
    geom_segment(data = row_sep,
                 aes(x = 0.5, xend = n_genes + 0.5,
                     y = .data$y, yend = .data$y),
                 inherit.aes = FALSE, colour = "grey40", linewidth = 0.35) +
    geom_point(data = point_df,
               aes(x = .data$marker_idx, y = .data$row_idx,
                   colour = .data$mean_z_score,
                   size = .data$fraction_detected),
               shape = 16) +
    geom_rect(data = group_ann,
              aes(xmin = .data$xmin, xmax = .data$xmax,
                  ymin = bracket_ymin, ymax = bracket_ymax),
              inherit.aes = FALSE, fill = NA, colour = "grey55",
              linewidth = 0.25) +
    geom_text(data = group_ann,
              aes(x = .data$x_mid, y = label_y, label = .data$label),
              inherit.aes = FALSE,
              size = base_size_pt / ggplot2::.pt,
              colour = "black", fontface = "plain", vjust = 0,
              lineheight = 0.85) +
    scale_x_continuous(breaks = seq_len(n_genes), labels = marker_labels,
                       expand = expansion(mult = c(0.02, 0.02))) +
    scale_y_continuous(breaks = seq_len(n_rows), labels = rev(row_levels),
                       expand = expansion(mult = c(0.02, 0.02))) +
    scale_colour_gradient2(low = wes_div$low, mid = wes_div$mid,
                           high = wes_div$high,
                           midpoint = 0, limits = c(-lim, lim),
                           oob = scales::squish,
                           name = "mean z-score",
                           guide = guide_colorbar(
                             barwidth = unit(18, "mm"),
                             barheight = unit(2, "mm"))) +
    scale_size_continuous(
      range = c(0.5, 3.5),
      limits = c(0, 1),
      labels = scales::percent_format(accuracy = 1),
      name = "detected spots",
      guide = guide_legend(
        override.aes = list(colour = "grey35"),
        keywidth = unit(3, "mm"),
        keyheight = unit(3, "mm")
      )
    ) +
    coord_cartesian(xlim = c(0.5, n_genes + 0.5),
                    ylim = c(0.5, y_panel_top),
                    clip = "off") +
    theme_bw(base_size = base_size_pt) +
    theme(text              = element_text(size = base_size_pt,
                                           colour = "black"),
          axis.title        = element_blank(),
          axis.text.x       = element_text(angle = 90, hjust = 1,
                                           vjust = 0.5,
                                           size = base_size_pt),
          axis.text.y       = element_text(size = base_size_pt),
          panel.grid        = element_line(colour = "grey92",
                                           linewidth = 0.2),
          legend.position   = "bottom",
          legend.title      = element_text(size = base_size_pt),
          legend.text       = element_text(size = base_size_pt),
          legend.key.width  = unit(8, "mm"),
          legend.key.height = unit(2, "mm"),
          plot.margin       = margin(t = 12, r = 2, b = 2, l = 2, "mm")) +
    labs(x = NULL, y = NULL)

  source_data <- list(
    panel = "B4_DLPFC_L6_marker_signature_heatmap",
    plot_data = marker_long,
    group_annotation = group_ann,
    group_separators = group_sep,
    row_separators = row_sep,
    marker_programs = B4_MARKER_PROGRAMS,
    marker_program_display = B4_PROGRAM_DISPLAY,
    marker_levels = marker_levels,
    marker_labels = marker_labels,
    row_levels = row_levels,
    missing_markers = unique(marker_long$marker[
      !marker_long$marker_available]),
    color_statistic = "mean spot-level z-score within replicate",
    size_statistic = "fraction of spots with detectable expression",
    z_score_limit = lim,
    fill_palette = wes_div,
    base_size_pt = base_size_pt,
    dimensions_mm = c(width = width_mm, height = height_mm)
  )

  ggsave(out_pdf, plot = p, device = "pdf",
         width = width_mm / 25.4, height = height_mm / 25.4,
         units = "in", limitsize = FALSE)
  write.csv(marker_long, out_csv, row.names = FALSE)
  saveRDS(source_data, out_rds)
  message(sprintf("[trackB] B4 marker heatmap saved: %s", out_pdf))
  message(sprintf("[trackB] B4 marker source CSV saved: %s", out_csv))
  message(sprintf("[trackB] B4 marker source RDS saved: %s", out_rds))
  invisible(out_pdf)
}

# ---- B5 representative marker-gene spatial maps in the VisiumHD G5 style ----
rescale_0_1 <- function(x, reference) {
  q <- stats::quantile(reference, c(0.02, 0.98), na.rm = TRUE,
                       names = FALSE)
  if (!all(is.finite(q)) || diff(q) < 1e-9) return(rep(0.5, length(x)))
  pmax(0, pmin(1, (x - q[1]) / diff(q)))
}

collect_b5_marker_spatial <- function(X_full, gene_name_to_id, coords_section,
                                      hssc_label, sid) {
  if (nrow(X_full) == 0L) return(NULL)
  xv <- coords_section[, "pxl_col_in_fullres"]
  yv <- -coords_section[, "pxl_row_in_fullres"]
  xr <- range(xv, na.rm = TRUE)
  yr <- range(yv, na.rm = TRUE)
  side <- max(diff(xr), diff(yr)) * 1.02
  xc <- mean(xr); yc <- mean(yr)
  x_norm <- (xv - xc) / side + 0.5
  y_norm <- (yv - yc) / side + 0.5
  l6_mask <- hssc_label %in% B4_ROW_DOMAINS

  rows <- lapply(B5_GENE_ORDER, function(gene) {
    gene_id <- unname(gene_name_to_id[gene])
    available <- !is.na(gene_id) && gene_id %in% colnames(X_full)
    log1p_cpm <- rep(NA_real_, nrow(X_full))
    score <- rep(NA_real_, nrow(X_full))
    z_score <- rep(NA_real_, nrow(X_full))
    if (available) {
      log1p_cpm <- as.numeric(X_full[, gene_id])
      if (any(l6_mask)) {
        score <- rescale_0_1(log1p_cpm, log1p_cpm[l6_mask])
        x <- log1p_cpm[l6_mask]
        s <- stats::sd(x, na.rm = TRUE)
        z <- if (!is.finite(s) || s == 0) {
          rep(0, length(x))
        } else {
          (x - mean(x, na.rm = TRUE)) / s
        }
        z_score[l6_mask] <- z
      }
    }
    data.frame(
      sample_id = as.character(sid),
      x_pxl = coords_section[, "pxl_col_in_fullres"],
      y_pxl = coords_section[, "pxl_row_in_fullres"],
      x_norm = x_norm,
      y_norm = y_norm,
      hssc_label = hssc_label,
      gene = gene,
      gene_group = unname(B5_GENE_GROUP[gene]),
      gene_id = if (available) gene_id else NA_character_,
      log1p_cpm = log1p_cpm,
      definition_enrichment_score = score,
      representative_gene_z_score = z_score,
      marker_available = available,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

write_b5_representative_gene_spatial <- function(
    spatial_long,
    out_pdf = B5_PDF,
    out_csv = B5_SOURCE_CSV,
    out_rds = B5_SOURCE_RDS,
    panel_name = "B5_DLPFC_L6_representative_gene_spatial",
    show_background = TRUE,
    genes_keep = NULL,
    transpose_facets = FALSE,
    z_lim_override = NULL,
    width_mm = 90,
    height_mm = 110,
    base_size_pt = BASE_PT) {
  if (is.null(spatial_long) || nrow(spatial_long) == 0L) {
    warning("[trackB][B5] empty spatial_long; skipping representative gene maps.")
    return(invisible(NULL))
  }

  spatial_long$sample_id <- factor(as.character(spatial_long$sample_id),
                                   levels = SECTION_IDS)
  gene_levels <- if (is.null(genes_keep)) B5_GENE_ORDER else genes_keep
  spatial_long <- spatial_long[
    as.character(spatial_long$gene) %in% gene_levels, ,
    drop = FALSE
  ]
  spatial_long$gene <- factor(as.character(spatial_long$gene),
                              levels = gene_levels)
  spatial_long$hssc_label <- factor(as.character(spatial_long$hssc_label),
                                    levels = c(B4_ROW_DOMAINS,
                                               "unassigned", "not-L6"))
  spatial_long <- spatial_long[
    !is.na(spatial_long$sample_id) & !is.na(spatial_long$gene), ,
    drop = FALSE
  ]
  if (!"representative_gene_z_score" %in% colnames(spatial_long)) {
    spatial_long$representative_gene_z_score <- NA_real_
    split_idx <- split(seq_len(nrow(spatial_long)),
                       interaction(spatial_long$sample_id, spatial_long$gene,
                                   drop = TRUE))
    for (idx in split_idx) {
      ref <- idx[spatial_long$hssc_label[idx] %in% B4_ROW_DOMAINS]
      x <- spatial_long$log1p_cpm[ref]
      if (length(ref) == 0L || !any(is.finite(x))) next
      s <- stats::sd(x, na.rm = TRUE)
      z <- if (!is.finite(s) || s == 0) {
        rep(0, length(x))
      } else {
        (x - mean(x, na.rm = TRUE)) / s
      }
      spatial_long$representative_gene_z_score[ref] <- z
    }
  }

  df_bg <- spatial_long[!spatial_long$hssc_label %in% B4_ROW_DOMAINS, ,
                        drop = FALSE]
  df_l6 <- spatial_long[
    spatial_long$hssc_label %in% B4_ROW_DOMAINS &
      spatial_long$marker_available &
      is.finite(spatial_long$representative_gene_z_score), ,
    drop = FALSE
  ]
  df_bg$plot_x <- df_bg$x_norm
  df_bg$plot_y <- df_bg$y_norm
  df_l6$plot_x <- df_l6$x_norm
  df_l6$plot_y <- df_l6$y_norm
  if (!show_background && nrow(df_l6) > 0L) {
    split_idx <- split(seq_len(nrow(df_l6)),
                       interaction(df_l6$sample_id, df_l6$gene,
                                   drop = TRUE))
    for (idx in split_idx) {
      x_range <- range(df_l6$x_norm[idx], na.rm = TRUE)
      y_range <- range(df_l6$y_norm[idx], na.rm = TRUE)
      side <- max(diff(x_range), diff(y_range))
      if (!is.finite(side) || side <= 0) next
      x_mid <- mean(x_range)
      y_mid <- mean(y_range)
      df_l6$plot_x[idx] <- (df_l6$x_norm[idx] - x_mid) / side + 0.5
      df_l6$plot_y[idx] <- (df_l6$y_norm[idx] - y_mid) / side + 0.5
    }
  }
  missing_markers <- unique(as.character(spatial_long$gene[
    !spatial_long$marker_available]))
  b5_fill <- b4_diverging_fill()
  finite_z <- df_l6$representative_gene_z_score[
    is.finite(df_l6$representative_gene_z_score)]
  z_lim <- if (length(finite_z) == 0L) {
    1
  } else {
    max(1, min(max(stats::quantile(abs(finite_z), 0.95,
                                   names = FALSE), na.rm = TRUE), 2))
  }
  if (!is.null(z_lim_override)) {
    z_lim <- z_lim_override
  }
  base_text <- ggplot2::element_text(size = base_size_pt)
  b5_point_size <- if (show_background) 0.28 else A1_L6_POINT_SIZE
  if (!requireNamespace("ggrastr", quietly = TRUE)) {
    stop("[trackB][B5] Package 'ggrastr' is required for 600 dpi rasterized ",
         "point layers.")
  }

  p <- ggplot()
  if (show_background) {
    p <- p +
      ggrastr::rasterise(
      geom_point(data = df_bg,
                 aes(x = .data$plot_x, y = .data$plot_y),
                 colour = "grey82", size = b5_point_size, stroke = 0,
                 shape = 16, alpha = 0.95),
      dpi = 600
    )
  }
  p <- p +
    ggrastr::rasterise(
      geom_point(data = df_l6,
                 aes(x = .data$plot_x, y = .data$plot_y,
                     colour = .data$representative_gene_z_score),
                 size = b5_point_size, stroke = 0, shape = 16, alpha = 1),
      dpi = 600
    ) +
    {
      if (transpose_facets) {
        facet_grid(gene ~ sample_id, switch = "y")
      } else {
        facet_grid(sample_id ~ gene, switch = "y")
      }
    } +
    scale_colour_gradient2(
      low = b5_fill$low, mid = b5_fill$mid, high = b5_fill$high,
      midpoint = 0,
      limits = c(-z_lim, z_lim),
      breaks = c(-z_lim, 0, z_lim),
      oob = scales::squish,
      name = "z-score",
      guide = guide_colorbar(
        barwidth = unit(28, "mm"),
        barheight = unit(1.8, "mm"),
        title.position = "top",
        title.hjust = 0.5,
        title.theme = base_text,
        label.theme = base_text
      )
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_bw(base_size = base_size_pt) +
    theme(
      aspect.ratio       = 1,
      axis.text          = element_blank(),
      axis.ticks         = element_blank(),
      axis.title         = element_blank(),
      panel.grid         = element_blank(),
      panel.spacing      = unit(0.8, "mm"),
      panel.border       = element_rect(color = "grey30",
                                        linewidth = 0.25, fill = NA),
      strip.background   = element_rect(fill = "grey92", color = NA),
      strip.placement    = "outside",
      strip.text.x       = element_text(size = base_size_pt,
                                        margin = margin(1.2, 1, 1.2, 1)),
      strip.text.y.left  = element_text(size = base_size_pt,
                                        angle = 90,
                                        margin = margin(1, 1.2, 1, 1.2)),
      legend.position    = "bottom",
      legend.direction   = "horizontal",
      legend.margin      = margin(0, 0, 0, 0),
      legend.text        = base_text,
      legend.title       = base_text,
      plot.title         = element_blank(),
      plot.subtitle      = element_blank(),
      plot.margin        = margin(2, 2, 2, 2)
    )

  source_data <- list(
    panel = panel_name,
    plot_data = spatial_long,
    marker_programs = B5_MARKER_PROGRAMS,
    gene_order = B5_GENE_ORDER,
    genes_shown = gene_levels,
    transpose_facets = transpose_facets,
    normalization = paste(
      "Per section and gene, log1p(CPM) standardized to z-scores",
      "using HSSC L6 spots only."
    ),
    masked_spots = if (show_background) {
      "Non-L6 and unassigned spots are drawn in grey."
    } else {
      "Non-L6 and unassigned spots are omitted."
    },
    show_background = show_background,
    l6_only_panel_scaling = if (show_background) {
      "Full-section normalized coordinates are preserved."
    } else {
      "L6 coordinates are re-normalized within each sample-by-gene subpanel."
    },
    missing_markers = missing_markers,
    continuous_palette = b5_fill,
    z_score_limit = z_lim,
    rasterized_point_layers = TRUE,
    raster_dpi = 600L,
    point_size = b5_point_size,
    dimensions_mm = c(width = width_mm, height = height_mm)
  )

  ggsave(out_pdf, plot = p, device = "pdf",
         width = width_mm / 25.4, height = height_mm / 25.4,
         units = "in", limitsize = FALSE)
  write.csv(spatial_long, out_csv, row.names = FALSE)
  saveRDS(source_data, out_rds)
  message(sprintf("[trackB] B5 representative gene spatial saved: %s", out_pdf))
  message(sprintf("[trackB] B5 source CSV saved: %s", out_csv))
  message(sprintf("[trackB] B5 source RDS saved: %s", out_rds))
  invisible(out_pdf)
}

write_b5_l6only_variants <- function(spatial_long) {
  write_b5_representative_gene_spatial(
    spatial_long = spatial_long,
    out_pdf = B5B_PDF,
    out_csv = B5B_SOURCE_CSV,
    out_rds = B5B_SOURCE_RDS,
    panel_name = "B5b_DLPFC_L6_representative_gene_spatial_L6only",
    show_background = FALSE
  )
  write_b5_representative_gene_spatial(
    spatial_long = spatial_long,
    out_pdf = B5C_PDF,
    out_csv = B5C_SOURCE_CSV,
    out_rds = B5C_SOURCE_RDS,
    panel_name = "B5c_DLPFC_L6_representative_gene_spatial_SNAP25_MBP",
    show_background = FALSE,
    genes_keep = c("SNAP25", "MBP"),
    transpose_facets = TRUE,
    z_lim_override = 1.8,
    width_mm = 90,
    height_mm = 70
  )
  write_b5_representative_gene_spatial(
    spatial_long = spatial_long,
    out_pdf = B5D_PDF,
    out_csv = B5D_SOURCE_CSV,
    out_rds = B5D_SOURCE_RDS,
    panel_name = "B5d_DLPFC_L6_representative_gene_spatial_SLC17A7_PLP1",
    show_background = FALSE,
    genes_keep = c("SLC17A7", "PLP1"),
    transpose_facets = TRUE,
    z_lim_override = 1.8,
    width_mm = 90,
    height_mm = 70
  )
}

# ---- B6 normalized L6 depth and depth-binned program scores ----
nearest_distance <- function(from, to) {
  if (is.null(from) || is.null(to) || nrow(from) == 0L || nrow(to) == 0L)
    return(rep(NA_real_, nrow(from)))
  vapply(seq_len(nrow(from)), function(i) {
    min(sqrt(rowSums(sweep(to, 2, from[i, ], "-")^2)), na.rm = TRUE)
  }, numeric(1))
}

build_knn_adjacency <- function(coords, k = B6_KNN_GRAPH) {
  n <- nrow(coords)
  adj <- vector("list", n)
  if (n <= 1L) return(adj)
  k <- max(1L, min(as.integer(k), n - 1L))
  D <- as.matrix(stats::dist(coords))
  diag(D) <- Inf
  for (i in seq_len(n)) {
    nbr <- order(D[i, ])[seq_len(k)]
    for (j in nbr) {
      w <- D[i, j]
      adj[[i]] <- rbind(adj[[i]], c(node = j, weight = w))
      adj[[j]] <- rbind(adj[[j]], c(node = i, weight = w))
    }
  }
  lapply(adj, function(x) {
    if (is.null(x)) return(matrix(numeric(0), ncol = 2L,
                                  dimnames = list(NULL,
                                                  c("node", "weight"))))
    x <- as.matrix(x)
    x[!duplicated(x[, "node"]), , drop = FALSE]
  })
}

multi_source_shortest_path <- function(adj, sources) {
  n <- length(adj)
  d <- rep(Inf, n)
  visited <- rep(FALSE, n)
  sources <- unique(as.integer(sources))
  sources <- sources[is.finite(sources) & sources >= 1L & sources <= n]
  if (length(sources) == 0L) return(d)
  d[sources] <- 0
  for (step in seq_len(n)) {
    candidates <- which(!visited)
    if (length(candidates) == 0L) break
    u <- candidates[which.min(d[candidates])]
    if (!is.finite(d[u])) break
    visited[u] <- TRUE
    edges <- adj[[u]]
    if (length(edges) == 0L) next
    for (e in seq_len(nrow(edges))) {
      v <- as.integer(edges[e, "node"])
      alt <- d[u] + edges[e, "weight"]
      if (!visited[v] && alt < d[v]) d[v] <- alt
    }
  }
  d
}

compute_b6_l6_depth <- function(coords_section, ground_truth,
                                k_graph = B6_KNN_GRAPH) {
  l6_idx <- which(ground_truth == "Layer6")
  if (length(l6_idx) < 3L) return(NULL)
  l5_idx <- which(ground_truth == "Layer5")
  wm_idx <- which(ground_truth == "WM")
  if (length(l5_idx) == 0L || length(wm_idx) == 0L) return(NULL)

  l6_xy <- coords_section[l6_idx, , drop = FALSE]
  l5_xy <- coords_section[l5_idx, , drop = FALSE]
  wm_xy <- coords_section[wm_idx, , drop = FALSE]
  d_l5_euclid <- nearest_distance(l6_xy, l5_xy)
  d_wm_euclid <- nearest_distance(l6_xy, wm_xy)

  n_l6 <- nrow(l6_xy)
  n_boundary <- min(n_l6, max(8L, ceiling(0.08 * n_l6)))
  superficial_sources <- order(d_l5_euclid)[seq_len(n_boundary)]
  deep_sources <- order(d_wm_euclid)[seq_len(n_boundary)]

  adj <- build_knn_adjacency(l6_xy, k = k_graph)
  d_superficial <- multi_source_shortest_path(adj, superficial_sources)
  d_deep <- multi_source_shortest_path(adj, deep_sources)

  fallback <- !is.finite(d_superficial) | !is.finite(d_deep) |
    (d_superficial + d_deep <= 0)
  if (any(fallback)) {
    d_superficial[fallback] <- d_l5_euclid[fallback]
    d_deep[fallback] <- d_wm_euclid[fallback]
  }

  depth <- d_superficial / (d_superficial + d_deep)
  depth <- pmax(0, pmin(1, depth))
  data.frame(
    spot_idx_in_section = l6_idx,
    normalized_depth = depth,
    d_superficial = d_superficial,
    d_deep = d_deep,
    boundary_method = sprintf("KNN%d shortest-path to nearest Layer5/WM L6 boundary spots",
                              as.integer(k_graph)),
    stringsAsFactors = FALSE
  )
}

collect_b6_depth_programs <- function(X_full, gene_name_to_id,
                                      coords_section, ground_truth, sid,
                                      n_bins = B6_N_BINS) {
  depth_df <- compute_b6_l6_depth(coords_section, ground_truth)
  if (is.null(depth_df) || nrow(depth_df) == 0L) return(NULL)
  l6_idx <- depth_df$spot_idx_in_section

  depth_breaks <- seq(0, 1, length.out = n_bins + 1L)
  bin_id <- pmin(n_bins, floor(depth_df$normalized_depth * n_bins) + 1L)
  bin_id <- pmax(1L, bin_id)
  depth_df$depth_bin <- bin_id
  depth_df$depth_bin_start <- depth_breaks[bin_id]
  depth_df$depth_bin_end <- depth_breaks[bin_id + 1L]
  depth_df$depth_bin_center <- (depth_df$depth_bin_start +
                                  depth_df$depth_bin_end) / 2

  spot_rows <- list()
  for (program in names(B4_MARKER_PROGRAMS)) {
    genes <- B4_MARKER_PROGRAMS[[program]]
    gene_ids <- unname(gene_name_to_id[genes])
    names(gene_ids) <- genes
    present <- gene_ids[!is.na(gene_ids) & gene_ids %in% colnames(X_full)]
    if (length(present) == 0L) next
    Z <- vapply(present, function(gene_id) {
      x <- X_full[l6_idx, gene_id]
      s <- stats::sd(x, na.rm = TRUE)
      if (!is.finite(s) || s == 0) return(rep(0, length(x)))
      (x - mean(x, na.rm = TRUE)) / s
    }, numeric(length(l6_idx)))
    if (is.null(dim(Z))) Z <- matrix(Z, ncol = 1L)
    program_score <- rowMeans(Z, na.rm = TRUE)
    spot_rows[[length(spot_rows) + 1L]] <- data.frame(
      sample_id = sid,
      spot_idx_in_section = l6_idx,
      program = program,
      program_label = unname(B4_PROGRAM_DISPLAY[program]),
      program_score = program_score,
      n_genes_present = length(present),
      genes_present = paste(names(present), collapse = ";"),
      normalized_depth = depth_df$normalized_depth,
      depth_bin = depth_df$depth_bin,
      depth_bin_start = depth_df$depth_bin_start,
      depth_bin_end = depth_df$depth_bin_end,
      depth_bin_center = depth_df$depth_bin_center,
      d_superficial = depth_df$d_superficial,
      d_deep = depth_df$d_deep,
      stringsAsFactors = FALSE
    )
  }
  spot_long <- if (length(spot_rows) > 0L) do.call(rbind, spot_rows) else NULL
  if (is.null(spot_long) || nrow(spot_long) == 0L) return(NULL)

  split_key <- interaction(spot_long$sample_id, spot_long$program,
                           spot_long$program_label, spot_long$depth_bin,
                           drop = TRUE)
  binned <- do.call(rbind, lapply(split(spot_long, split_key), function(df) {
    data.frame(
      sample_id = df$sample_id[1],
      program = df$program[1],
      program_label = df$program_label[1],
      depth_bin = df$depth_bin[1],
      depth_bin_start = df$depth_bin_start[1],
      depth_bin_end = df$depth_bin_end[1],
      depth_bin_center = df$depth_bin_center[1],
      mean_program_score = mean(df$program_score, na.rm = TRUE),
      sd_program_score = stats::sd(df$program_score, na.rm = TRUE),
      n_spots = nrow(df),
      stringsAsFactors = FALSE
    )
  }))
  binned <- binned[order(binned$sample_id, binned$program,
                         binned$depth_bin), , drop = FALSE]
  list(spot = spot_long, binned = binned)
}

write_b6_depth_program_lines <- function(
    binned_long,
    spot_long = NULL,
    out_pdf = B6_PDF,
    out_csv = B6_SOURCE_CSV,
    out_rds = B6_SOURCE_RDS,
    width_mm = 90,
    height_mm = 42,
    base_size_pt = BASE_PT) {
  if (is.null(binned_long) || nrow(binned_long) == 0L) {
    warning("[trackB][B6] empty binned data; skipping B6.")
    return(invisible(NULL))
  }
  binned_long$sample_id <- factor(as.character(binned_long$sample_id),
                                  levels = SECTION_IDS)
  binned_long$program_label <- factor(as.character(binned_long$program_label),
                                      levels = unname(B4_PROGRAM_DISPLAY))
  binned_long <- binned_long[!is.na(binned_long$sample_id) &
                               !is.na(binned_long$program_label), ,
                             drop = FALSE]
  pal <- b6_line_colors()
  base_text <- ggplot2::element_text(size = base_size_pt)

  p <- ggplot(
    binned_long,
    aes(x = .data$depth_bin_center,
        y = .data$mean_program_score,
        color = .data$program_label,
        linetype = .data$program_label,
        shape = .data$program_label,
        group = .data$program_label)
  ) +
    geom_hline(yintercept = 0, linetype = "dashed",
               color = "grey60", linewidth = 0.25) +
    geom_line(linewidth = 0.45, na.rm = TRUE) +
    geom_point(size = 1.0, stroke = 0.25, na.rm = TRUE) +
    facet_wrap(~ sample_id, nrow = 1) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                       expand = expansion(mult = c(0.02, 0.02))) +
    scale_color_manual(values = pal, name = NULL, drop = FALSE) +
    scale_linetype_manual(values = c(`Excitatory neuronal` = "solid",
                                     Oligodendrocyte = "22"),
                          name = NULL, drop = FALSE) +
    scale_shape_manual(values = c(`Excitatory neuronal` = 16,
                                  Oligodendrocyte = 17),
                       name = NULL, drop = FALSE) +
    labs(x = "Normalized cortical depth",
         y = "Mean program score (z)") +
    theme_bw(base_size = base_size_pt) +
    theme(
      aspect.ratio = 1,
      text = element_text(size = base_size_pt, colour = "black"),
      axis.text = base_text,
      axis.title = base_text,
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.2),
      panel.border = element_rect(color = "grey30", linewidth = 0.3,
                                  fill = NA),
      strip.background = element_rect(fill = "grey92", color = NA),
      strip.text = element_text(size = base_size_pt,
                                margin = margin(1.2, 1, 1.2, 1)),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.key.width = unit(6, "mm"),
      legend.key.height = unit(2.5, "mm"),
      legend.text = base_text,
      legend.title = base_text,
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.margin = margin(2, 2, 2, 2)
    )

  source_data <- list(
    panel = "B6_DLPFC_L6_depth_program_lines",
    binned_data = binned_long,
    spot_data = spot_long,
    marker_programs = B4_MARKER_PROGRAMS,
    program_display = B4_PROGRAM_DISPLAY,
    line_palette = pal,
    n_depth_bins = B6_N_BINS,
    x_axis = "Normalized cortical depth: 0 = Layer5-facing L6 edge; 1 = WM-facing L6 edge.",
    y_axis = "Mean within-replicate standardized gene-program score.",
    dimensions_mm = c(width = width_mm, height = height_mm),
    panel_aspect_ratio = 1
  )

  ggsave(out_pdf, plot = p, device = "pdf",
         width = width_mm / 25.4, height = height_mm / 25.4,
         units = "in", limitsize = FALSE)
  write.csv(binned_long, out_csv, row.names = FALSE)
  saveRDS(source_data, out_rds)
  message(sprintf("[trackB] B6 depth program lines saved: %s", out_pdf))
  message(sprintf("[trackB] B6 source CSV saved: %s", out_csv))
  message(sprintf("[trackB] B6 source RDS saved: %s", out_rds))
  invisible(out_pdf)
}

# ---- Geometric alignment (same logic as Track A helper) ----
align_subdomains <- function(coords_full, ground_truth, coords_sub,
                             hssc_cert, k_nn = K_NN_LAYER) {
  l5_idx <- which(ground_truth == "Layer5")
  wm_idx <- which(ground_truth == "WM")
  stopifnot(length(l5_idx) > 0L, length(wm_idx) > 0L)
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
  if (s1 > s2) {
    list(superficial = d1$domain, deep = d2$domain)
  } else {
    list(superficial = d2$domain, deep = d1$domain)
  }
}

# ---- Module score -- z-score per gene, mean across panel genes ----
lognorm_cpm <- function(C, scale = 1e4) {
  lib <- rowSums(C)
  lib[lib == 0] <- 1
  log1p(scale * sweep(C, 1, lib, "/"))
}

z_score_genes <- function(X) {
  mu <- colMeans(X)
  sigma <- apply(X, 2, sd)
  sigma[sigma < 1e-12] <- 1e-12
  Z <- sweep(X, 2, mu, "-")
  Z <- sweep(Z, 2, sigma, "/")
  Z
}

module_score <- function(Z, panel_genes) {
  present <- intersect(panel_genes, colnames(Z))
  missing <- setdiff(panel_genes, colnames(Z))
  if (length(missing) > 0L)
    message(sprintf("    [B] missing %d genes from panel: %s",
                    length(missing), paste(missing, collapse = ", ")))
  if (length(present) == 0L) return(rep(NA_real_, nrow(Z)))
  rowMeans(Z[, present, drop = FALSE])
}

# ---- A1 split panels: manual/BANKSY, SpaSigClust tree, scSHC tree ----
mm_to_in <- function(x) x / 25.4

a1_theme_pub <- function(base = 7) {
  theme_bw(base_size = base) +
    theme(
      aspect.ratio     = 1,
      panel.grid       = element_blank(),
      strip.background = element_rect(fill = NA, colour = NA),
      strip.text       = element_text(size = base, face = "plain"),
      axis.text        = element_blank(),
      axis.ticks       = element_blank(),
      axis.title       = element_blank(),
      plot.title       = element_blank(),
      legend.text      = element_text(size = base),
      legend.title     = element_text(size = base),
      legend.key.size  = unit(2.5, "mm"),
      legend.position  = "bottom",
      plot.margin      = margin(1, 1, 1, 1, "mm")
    )
}

a1_theme_tree <- function(base = 7) {
  theme_void(base_size = base) +
    theme(
      aspect.ratio = 1,
      legend.position = "none",
      plot.margin = margin(1, 1, 1, 1, "mm")
    )
}

a1_is_true <- function(x) !is.na(x) & x

A1_LAYER_COLOURS <- c(
  Layer1 = "#3A9AB2", Layer2 = "#85B7B9", Layer3 = "#ADC397",
  Layer4 = "#DCCB4E", Layer5 = "#E5A208", Layer6 = "#ED6E04",
  WM = "#F11B00"
)
A1_BANKSY_COLOURS <- c("1" = "#5BBCD6", "2" = "#F98400", "3" = "#ABDDDE")
A1_SPASIGCLUST_COLOURS <- c(
  `superficial-L6` = "#5BBCD6",
  `deep-L6` = "#F98400",
  unassigned = "#BDBDBD"
)
A1_TREE_NODE_COLOURS <- c(
  leaf = "#BDBDBD",
  sig = "#046C9A",
  nsig = "#F2AD00",
  untested = "white"
)
A1_BG_GREY <- "#EEEEEE"
A1_POINT_SIZE <- 0.32
A1_L6_POINT_SIZE <- 0.52

a1_scshc_colours <- function(levels_chr) {
  base <- c("#5BBCD6", "#F98400", "#ABDDDE", "#F2AD00",
            "#046C9A", "#D8A499", "#FF0000", "#D6C1DE")
  n <- length(levels_chr)
  if (n <= length(base)) {
    setNames(base[seq_len(n)], levels_chr)
  } else {
    setNames(grDevices::colorRampPalette(base)(n), levels_chr)
  }
}

a1_task3_rds_path <- function(sid) {
  file.path(
    TASK3_ROOT,
    sprintf(TASK3_TAG, format(Sys.Date(), "%Y%m%d"), sid),
    sprintf(TASK3_RDS, sid)
  )
}

a1_load_task3_result <- function(sid) {
  rds_path <- a1_task3_rds_path(sid)
  if (!file.exists(rds_path)) {
    stop(sprintf("[A1] missing Task3 RDS for %s: %s", sid, rds_path))
  }
  readRDS(rds_path)
}

a1_load_section_df <- function(sid, spe) {
  res <- a1_load_task3_result(sid)
  spe_sub <- spe[, spe$sample_id == sid]
  if (ncol(spe_sub) != length(res$ground_truth)) {
    warning(sprintf("[A1] %s: spe_sub spots (%d) != RDS ground_truth (%d)",
                    sid, ncol(spe_sub), length(res$ground_truth)))
  }

  align <- align_subdomains(
    coords_full = res$coords,
    ground_truth = res$ground_truth,
    coords_sub = res$coords_sub,
    hssc_cert = res$hssc_cert
  )
  if (is.null(align)) stop(sprintf("[A1] could not align section %s", sid))

  n_spots <- ncol(spe_sub)
  hssc_label <- rep("not-L6", n_spots)
  hssc_label[res$mask_global_idx[res$hssc_cert == align$superficial]] <- "superficial-L6"
  hssc_label[res$mask_global_idx[res$hssc_cert == align$deep]] <- "deep-L6"
  hssc_label[res$mask_global_idx[res$hssc_cert == 0L]] <- "unassigned"

  bs_label <- rep(NA_character_, n_spots)
  bs_label[res$mask_global_idx] <- as.character(res$bs_labels)

  sc_label <- rep(NA_character_, n_spots)
  if (!is.null(res$sc_cert) && !anyNA(res$sc_cert) &&
      length(res$sc_cert) == length(res$mask_global_idx)) {
    sc_label[res$mask_global_idx] <- as.character(res$sc_cert)
  }

  coords_section <- spatialCoords(spe_sub)
  data.frame(
    sample_id = sid,
    x = coords_section[, "pxl_col_in_fullres"],
    y = coords_section[, "pxl_row_in_fullres"],
    layer_guess = as.character(res$ground_truth),
    is_l6_mask = seq_len(n_spots) %in% res$mask_global_idx,
    bs_label = bs_label,
    hssc_label = hssc_label,
    sc_label = sc_label,
    stringsAsFactors = FALSE
  )
}

a1_load_or_build_data <- function(spe = NULL) {
  if (file.exists(A1_CACHE)) {
    message(sprintf("[A1] loading prepared intermediate cache: %s", A1_CACHE))
    return(readRDS(A1_CACHE))
  }
  if (is.null(spe)) {
    message("[A1] loading Visium SPE via spatialLIBD::fetch_data('spe')...")
    spe <- fetch_data(type = "spe")
  }
  per_sec <- lapply(SECTION_IDS, function(sid) {
    message(sprintf("[A1] building section %s", sid))
    a1_load_section_df(sid, spe)
  })
  names(per_sec) <- SECTION_IDS
  df_all <- do.call(rbind, per_sec)
  df_all$sample_id <- factor(df_all$sample_id, levels = SECTION_IDS)
  df_all$layer_guess <- factor(df_all$layer_guess,
                               levels = names(A1_LAYER_COLOURS))
  task3 <- lapply(SECTION_IDS, a1_load_task3_result)
  names(task3) <- SECTION_IDS
  out <- list(df_all = df_all, task3 = task3)
  dir.create(dirname(A1_CACHE), recursive = TRUE, showWarnings = FALSE)
  saveRDS(out, A1_CACHE)
  message(sprintf("[A1] saved prepared intermediate cache: %s", A1_CACHE))
  out
}

a1_hssc_tree_to_igraph <- function(observed_tree, node_table_results) {
  nt <- observed_tree$node_table
  internal <- nt[!nt$is_leaf, , drop = FALSE]
  edges <- rbind(
    data.frame(from = as.character(internal$node_id),
               to = as.character(internal$left_child_id)),
    data.frame(from = as.character(internal$node_id),
               to = as.character(internal$right_child_id))
  )
  p_map <- setNames(node_table_results$raw_p, node_table_results$node_id)
  sig_map <- setNames(node_table_results$significant, node_table_results$node_id)
  nodes <- data.frame(
    name = as.character(nt$node_id),
    is_leaf = nt$is_leaf,
    raw_p = unname(p_map[as.character(nt$node_id)]),
    sig = unname(sig_map[as.character(nt$node_id)]),
    stringsAsFactors = FALSE
  )
  nodes$status <- ifelse(nodes$is_leaf, "leaf",
                         ifelse(a1_is_true(nodes$sig), "sig", "nsig"))
  nodes$label <- ifelse(
    nodes$is_leaf,
    nodes$name,
    ifelse(is.na(nodes$raw_p), nodes$name,
           sprintf("%s\np=%.3f", nodes$name, nodes$raw_p))
  )
  igraph::graph_from_data_frame(d = edges, vertices = nodes, directed = TRUE)
}

a1_scshc_comparison_tree_to_igraph <- function(comparison_tree, alpha = 0.05) {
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
    if (!is.na(parent_id)) {
      edges_list[[length(edges_list) + 1L]] <<- c(parent_id, my_id)
    }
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
  nodes$label <- ifelse(
    nodes$is_leaf, nodes$raw_lab,
    ifelse(nodes$tested, sprintf("%s\np=%.3f", nodes$raw_lab, nodes$raw_p), "")
  )
  edges <- if (length(edges_list) > 0L) {
    data.frame(
      from = as.character(vapply(edges_list, `[`, integer(1), 1L)),
      to = as.character(vapply(edges_list, `[`, integer(1), 2L)),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(from = character(0), to = character(0), stringsAsFactors = FALSE)
  }
  igraph::graph_from_data_frame(d = edges, vertices = nodes, directed = TRUE)
}

a1_tree_panel <- function(g, sid, base = 7) {
  if (is.null(g) || igraph::vcount(g) == 0L) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "tree unavailable",
                 size = base / ggplot2::.pt, colour = "grey40") +
        labs(title = sid) +
        coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1)) +
        a1_theme_tree(base)
    )
  }
  ggraph::ggraph(g, layout = "tree") +
    ggraph::geom_edge_diagonal(edge_width = 0.3, colour = "grey40") +
    ggraph::geom_node_point(aes(fill = status),
                            shape = 21, size = 5, stroke = 0.2,
                            colour = "grey20") +
    ggraph::geom_node_text(aes(label = label),
                           size = base / ggplot2::.pt,
                           lineheight = 0.85, colour = "grey10") +
    scale_fill_manual(values = A1_TREE_NODE_COLOURS,
                      breaks = c("sig", "nsig", "untested", "leaf"),
                      labels = c("certified split", "non-significant",
                                 "untested internal", "leaf"),
                      name = NULL, drop = FALSE) +
    labs(title = sid) +
    coord_cartesian(clip = "off") +
    a1_theme_tree(base) +
    theme(plot.title = element_text(size = base, hjust = 0.5,
                                    margin = margin(0, 0, 1, 0)))
}

a1_build_components <- function(spe = NULL) {
  prepared <- a1_load_or_build_data(spe)
  df_all <- prepared$df_all
  task3 <- prepared$task3

  base_facet <- function(p, scales = "fixed") {
    p +
      facet_wrap(~ sample_id, nrow = 1, drop = TRUE, scales = scales) +
      scale_y_reverse() +
      a1_theme_pub(7) +
      theme(panel.border = element_rect(colour = "black", fill = NA,
                                        linewidth = 0.3))
  }
  row_tag_theme <- theme(
    plot.tag.position = "left",
    plot.tag = element_text(size = 7, angle = 90, hjust = 0.5,
                            vjust = 0.5,
                            margin = margin(r = 1, unit = "mm"))
  )

  l6_pts <- df_all[which(df_all$layer_guess == "Layer6"), , drop = FALSE]
  p_manual <- ggplot(df_all, aes(x = x, y = y, colour = layer_guess)) +
    geom_point(size = A1_POINT_SIZE, stroke = 0, shape = 16) +
    geom_point(data = l6_pts, aes(x = x, y = y), inherit.aes = FALSE,
               shape = 1, size = 0.34, stroke = 0.07, colour = "black") +
    scale_colour_manual(values = A1_LAYER_COLOURS, name = "Manual layer",
                        drop = FALSE, na.translate = FALSE,
                        guide = guide_legend(override.aes = list(size = 1.4),
                                             nrow = 1, byrow = TRUE))
  p_manual <- base_facet(p_manual) + labs(tag = "Manual layers + L6 outline")

  df_banksy <- df_all[df_all$is_l6_mask, , drop = FALSE]
  df_banksy$bs_label <- factor(df_banksy$bs_label, levels = c("1", "2", "3"))
  p_banksy <- ggplot(df_banksy, aes(x = x, y = y, colour = bs_label)) +
    geom_point(size = A1_L6_POINT_SIZE, stroke = 0, shape = 16) +
    scale_colour_manual(values = A1_BANKSY_COLOURS, name = "BANKSY K=3",
                        drop = FALSE, na.value = A1_BG_GREY,
                        labels = c("1" = "BANKSY-1", "2" = "BANKSY-2",
                                   "3" = "BANKSY-3"),
                        guide = guide_legend(override.aes = list(size = 1.4),
                                             nrow = 1, byrow = TRUE))
  p_banksy <- base_facet(p_banksy, scales = "free") +
    labs(tag = "BANKSY K=3 (L6 only)")

  df_spa <- df_all[df_all$is_l6_mask, , drop = FALSE]
  df_spa$hssc_label <- factor(
    df_spa$hssc_label,
    levels = c("superficial-L6", "deep-L6", "unassigned")
  )
  p_spa <- ggplot(df_spa, aes(x = x, y = y, colour = hssc_label)) +
    geom_point(size = A1_L6_POINT_SIZE, stroke = 0, shape = 16) +
    scale_colour_manual(values = A1_SPASIGCLUST_COLOURS,
                        name = "SpaSigClust L6 split",
                        drop = FALSE, na.value = A1_BG_GREY,
                        guide = guide_legend(override.aes = list(size = 1.4),
                                             nrow = 1, byrow = TRUE))
  p_spa <- base_facet(p_spa, scales = "free") +
    labs(tag = "SpaSigClust L6 split")

  df_sc <- df_all[df_all$is_l6_mask, , drop = FALSE]
  sc_lvls <- sort(unique(df_sc$sc_label[!is.na(df_sc$sc_label)]))
  df_sc$sc_label <- factor(df_sc$sc_label, levels = sc_lvls)
  p_sc <- ggplot(df_sc, aes(x = x, y = y, colour = sc_label)) +
    geom_point(size = A1_L6_POINT_SIZE, stroke = 0, shape = 16,
               na.rm = TRUE) +
    scale_colour_manual(values = a1_scshc_colours(sc_lvls),
                        name = "scSHC clusters",
                        drop = FALSE, na.value = A1_BG_GREY,
                        labels = setNames(paste0("scSHC-", sc_lvls), sc_lvls),
                        guide = guide_legend(override.aes = list(size = 1.4),
                                             nrow = 1, byrow = TRUE))
  p_sc <- base_facet(p_sc, scales = "free") + labs(tag = "scSHC clusters")

  p_spa_tree <- patchwork::wrap_plots(lapply(SECTION_IDS, function(sid) {
    res <- task3[[sid]]
    g <- tryCatch(a1_hssc_tree_to_igraph(res$hssc$observed_tree,
                                         res$hssc$node_table),
                  error = function(e) NULL)
    a1_tree_panel(g, sid, base = 7)
  }), nrow = 1) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  p_spa_tree <- p_spa_tree + labs(tag = "SpaSigClust tree")

  p_sc_tree <- patchwork::wrap_plots(lapply(SECTION_IDS, function(sid) {
    res <- task3[[sid]]
    alpha <- res$summary$alpha[1] %||% 0.05
    g <- tryCatch(a1_scshc_comparison_tree_to_igraph(res$sc$comparison_tree,
                                                     alpha = alpha),
                  error = function(e) NULL)
    a1_tree_panel(g, sid, base = 7)
  }), nrow = 1) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  p_sc_tree <- p_sc_tree + labs(tag = "scSHC tree")

  list(
    df_all = df_all,
    task3 = task3,
    row_tag_theme = row_tag_theme,
    p_manual = p_manual,
    p_banksy = p_banksy,
    p_spa = p_spa,
    p_spa_tree = p_spa_tree,
    p_sc = p_sc,
    p_sc_tree = p_sc_tree
  )
}

a1_write_pdf <- function(plot, out_pdf, width_mm, height_mm) {
  grDevices::pdf(file = out_pdf, width = mm_to_in(width_mm),
                 height = mm_to_in(height_mm), onefile = FALSE)
  print(plot)
  invisible(dev.off())
}

make_a1_split_pdfs <- function(spe = NULL, split_root = VERIFICATION_ROOT) {
  dir.create(split_root, recursive = TRUE, showWarnings = FALSE)
  comp <- a1_build_components(spe)
  row_tag_theme <- comp$row_tag_theme
  split_width_mm <- 90
  split_height_mm <- 80
  split_specs <- list(
    A1a_certified_l6_manual_banksy = list(
      plot = comp$p_manual / comp$p_banksy + plot_layout(heights = c(1, 1)) &
        row_tag_theme,
      source = list(df_all = comp$df_all,
                    rows = c("manual_layers_l6_outline", "banksy_k3"))
    ),
    A1b_spasigclust_l6_tree = list(
      plot = comp$p_spa / comp$p_spa_tree + plot_layout(heights = c(1, 1)) &
        row_tag_theme,
      source = list(df_all = comp$df_all, task3 = comp$task3,
                    rows = c("spasigclust_l6_split", "spasigclust_tree"))
    ),
    A1c_scshc_l6_tree = list(
      plot = comp$p_sc / comp$p_sc_tree + plot_layout(heights = c(1, 1)) &
        row_tag_theme,
      source = list(df_all = comp$df_all, task3 = comp$task3,
                    rows = c("scshc_clusters", "scshc_tree"))
    )
  )
  for (nm in names(split_specs)) {
    out_split <- file.path(split_root, paste0(nm, ".pdf"))
    src_split <- file.path(split_root, paste0(nm, "_source.rds"))
    message(sprintf("[A1] writing split %s (%g x %g mm)",
                    out_split, split_width_mm, split_height_mm))
    a1_write_pdf(split_specs[[nm]]$plot, out_split,
                 width_mm = split_width_mm, height_mm = split_height_mm)
    saveRDS(split_specs[[nm]]$source, src_split)
  }
  invisible(split_specs)
}

# ---- Main ----
if (A1_ONLY) {
  message("[trackB] --a1-only: generating A1a/A1b/A1c split PDFs.")
  make_a1_split_pdfs()
  message("[trackB] --a1-only: done.")
  q(save = "no")
}

if (HEATMAP_ONLY) {
  message("[trackB] --heatmap-only: regenerating B4 marker heatmap from ",
          "cached source CSV.")
  if (!file.exists(B4_SOURCE_CSV)) {
    stop("[trackB] --heatmap-only: missing cached B4 source CSV: ",
         B4_SOURCE_CSV, ". Run the full refined script once first.")
  }
  marker_long <- read.csv(B4_SOURCE_CSV, stringsAsFactors = FALSE)
  write_b4_marker_signature_heatmap(marker_long = marker_long)
  message("[trackB] --heatmap-only: done.")
  q(save = "no")
}

if (B5_ONLY) {
  message("[trackB] --b5-only: regenerating B5 representative gene spatial ",
          "from cached source CSV.")
  if (!file.exists(B5_SOURCE_CSV)) {
    stop("[trackB] --b5-only: missing cached B5 source CSV: ",
         B5_SOURCE_CSV, ". Run the full refined script once first.")
  }
  spatial_long <- read.csv(B5_SOURCE_CSV, stringsAsFactors = FALSE)
  write_b5_representative_gene_spatial(spatial_long = spatial_long)
  write_b5_l6only_variants(spatial_long)
  message("[trackB] --b5-only: done.")
  q(save = "no")
}

if (B6_ONLY) {
  message("[trackB] --b6-only: regenerating B6 depth program lines from ",
          "cached source CSV.")
  if (!file.exists(B6_SOURCE_CSV)) {
    stop("[trackB] --b6-only: missing cached B6 source CSV: ",
         B6_SOURCE_CSV, ". Run the full refined script once first.")
  }
  b6_binned <- read.csv(B6_SOURCE_CSV, stringsAsFactors = FALSE)
  write_b6_depth_program_lines(binned_long = b6_binned)
  message("[trackB] --b6-only: done.")
  q(save = "no")
}

if (B1_ONLY) {
  message("[trackB] --b1-only: regenerating B1 + B1a + B1b publication PDFs ",
          "from cached per-spot CSVs (no SPE load).")
  any_done       <- FALSE
  l6_chunks      <- list()
  full_per_spot  <- list()
  for (sid in SECTION_IDS) {
    csv_path <- file.path(OUT_ROOT, sid, "module_scores_per_spot.csv")
    if (!file.exists(csv_path)) {
      warning(sprintf("[trackB] --b1-only: missing %s; skipping section %s.",
                      csv_path, sid))
      next
    }
    per_spot_df <- read.csv(csv_path, check.names = FALSE,
                            stringsAsFactors = FALSE)
    highlight <- intersect(B1_HIGHLIGHT, colnames(per_spot_df))
    if (length(highlight) == 0L) {
      warning(sprintf("[trackB] --b1-only: %s has no B1 panels; skipping.",
                      sid))
      next
    }
    pdf_path <- file.path(OUT_ROOT, sid, "B1_marker_maps.pdf")
    make_b1_publication_pdf(per_spot_df = per_spot_df,
                            sid         = sid,
                            panel_names = highlight,
                            out_path    = pdf_path)
    message(sprintf("[trackB] --b1-only: wrote %s", pdf_path))
    l6_chunks[[sid]] <- per_spot_df[
      per_spot_df$hssc_label %in% c("superficial-L6", "deep-L6"), ,
      drop = FALSE
    ]
    full_per_spot[[sid]] <- per_spot_df
    any_done <- TRUE
  }
  if (!any_done)
    stop("[trackB] --b1-only: no per-spot CSVs found; run the full ",
         "pipeline at least once before using --b1-only.")

  if (length(full_per_spot) > 0L) {
    b1a_path <- file.path(OUT_ROOT, "B1a_celltype_spatial_grid.pdf")
    make_b1a_publication_pdf(
      per_section_dfs = full_per_spot,
      panel_names     = B1B_PANELS,
      out_path        = b1a_path,
      width_mm        = 90,
      height_mm       = 80
    )
    message(sprintf("[trackB] --b1-only: wrote %s", b1a_path))

    # B1c: 4 sections x 4 laminar/program panels (incl. L6b/subplate).
    # Requires that cached per-spot CSVs already contain a
    # `L6b/subplate` column.  If they don't (e.g. CSVs were written
    # before the panel was added), the function will warn and skip.
    b1c_path <- file.path(OUT_ROOT, "B1c_program_spatial_grid.pdf")
    make_b1a_publication_pdf(
      per_section_dfs = full_per_spot,
      panel_names     = B1C_PANELS,
      out_path        = b1c_path,
      display_labels  = B1C_DISPLAY,
      width_mm        = 90,
      height_mm       = 110
    )
    message(sprintf("[trackB] --b1-only: wrote %s", b1c_path))
  }

  combined <- do.call(rbind, l6_chunks)
  if (!is.null(combined) && nrow(combined) > 0L) {
    b1b_path <- file.path(OUT_ROOT, "B1b_celltype_subdomain_violins.pdf")
    make_b1b_publication_pdf(
      long_df     = combined,
      panel_names = intersect(B1B_PANELS, colnames(combined)),
      out_path    = b1b_path
    )
    message(sprintf("[trackB] --b1-only: wrote %s", b1b_path))
  } else {
    warning("[trackB] --b1-only: no L6 spots found across cached CSVs; ",
            "skipping B1b.")
  }

  message("[trackB] --b1-only: done.")
  q(save = "no")
}

message("[trackB] Loading Visium SPE via spatialLIBD::fetch_data('spe')...")
spe <- fetch_data(type = "spe")
gene_name_to_id <- setNames(rownames(spe), rowData(spe)$gene_name)
gene_name_to_id <- gene_name_to_id[!is.na(names(gene_name_to_id))]
gene_name_to_id <- gene_name_to_id[!duplicated(names(gene_name_to_id))]

message(sprintf("[trackB] Visium spe: %d genes x %d spots", nrow(spe), ncol(spe)))

cross_section_means <- list()
all_module_scores   <- list()
all_per_spot_dfs    <- list()
adatas_meta         <- list()
all_marker_gene_means <- list()
all_marker_gene_spatial <- list()
all_b6_depth_programs <- list()

for (sid in SECTION_IDS) {
  message(sprintf("\n[trackB] === Section %s ===", sid))
  rds_dir  <- file.path(TASK3_ROOT, sprintf(TASK3_TAG, format(Sys.Date(), "%Y%m%d"), sid))
  rds_path <- file.path(rds_dir, sprintf(TASK3_RDS, sid))
  if (!file.exists(rds_path)) {
    warning(sprintf("Missing HSSC RDS for %s: %s; skipping.", sid, rds_path))
    next
  }
  res <- readRDS(rds_path)

  spe_sub <- spe[, spe$sample_id == sid]
  if (ncol(spe_sub) != length(res$ground_truth))
    warning(sprintf("[trackB] %s: spe_sub spots (%d) != RDS ground_truth (%d)",
                    sid, ncol(spe_sub), length(res$ground_truth)))

  align <- align_subdomains(
    coords_full   = res$coords,
    ground_truth  = res$ground_truth,
    coords_sub    = res$coords_sub,
    hssc_cert     = res$hssc_cert
  )
  if (is.null(align)) {
    warning(sprintf("[trackB] Could not align section %s; skipping.", sid))
    next
  }
  message(sprintf("  alignment: superficial-L6 = HSSC domain %d, deep-L6 = HSSC domain %d",
                  align$superficial, align$deep))

  hssc_label <- rep("not-L6", ncol(spe_sub))
  hssc_label[res$mask_global_idx[res$hssc_cert == align$superficial]] <- "superficial-L6"
  hssc_label[res$mask_global_idx[res$hssc_cert == align$deep       ]] <- "deep-L6"
  hssc_label[res$mask_global_idx[res$hssc_cert == 0L               ]] <- "unassigned"

  message(sprintf("  hssc label table: %s",
                  paste(sprintf("%s=%d", names(table(hssc_label)),
                                as.integer(table(hssc_label))),
                        collapse = ", ")))

  coords_section <- spatialCoords(spe_sub)
  C_full <- t(as.matrix(counts(spe_sub)))            # spots x genes
  X_full <- lognorm_cpm(C_full)                       # log1p(CPM)
  colnames(X_full) <- rownames(spe_sub)
  all_marker_gene_means[[sid]] <- collect_b4_marker_means(
    X_full = X_full,
    C_full = C_full,
    gene_name_to_id = gene_name_to_id,
    hssc_label = hssc_label,
    sid = sid
  )
  all_marker_gene_spatial[[sid]] <- collect_b5_marker_spatial(
    X_full = X_full,
    gene_name_to_id = gene_name_to_id,
    coords_section = coords_section,
    hssc_label = hssc_label,
    sid = sid
  )
  all_b6_depth_programs[[sid]] <- collect_b6_depth_programs(
    X_full = X_full,
    gene_name_to_id = gene_name_to_id,
    coords_section = coords_section,
    ground_truth = as.character(res$ground_truth),
    sid = sid
  )
  Z_full <- z_score_genes(X_full)                     # z across all spots

  panel_id_lists <- lapply(MARKER_PANELS, function(panel) {
    ids <- gene_name_to_id[panel]
    ids <- ids[!is.na(ids)]
    unname(ids)
  })

  scores <- vapply(names(MARKER_PANELS), function(p) {
    module_score(Z_full, panel_id_lists[[p]])
  }, numeric(ncol(spe_sub)))
  colnames(scores) <- names(MARKER_PANELS)

  per_spot_df <- data.frame(
    sample_id           = sid,
    spot_idx_in_section = seq_len(ncol(spe_sub)),
    barcode             = colnames(spe_sub),
    x_pxl               = coords_section[, "pxl_col_in_fullres"],
    y_pxl               = coords_section[, "pxl_row_in_fullres"],
    layer_guess         = as.character(res$ground_truth),
    hssc_label          = hssc_label,
    stringsAsFactors    = FALSE
  )
  per_spot_df <- cbind(per_spot_df, scores)

  out_dir_sec <- file.path(OUT_ROOT, sid)
  dir.create(out_dir_sec, showWarnings = FALSE, recursive = TRUE)
  write.csv(per_spot_df,
            file.path(out_dir_sec, "module_scores_per_spot.csv"),
            row.names = FALSE)

  # ---- B1 publication PDF (Nature format, 90 mm wide, 4 columns) ----
  l6_mask  <- per_spot_df$hssc_label %in% c("superficial-L6", "deep-L6")
  highlight <- intersect(B1_HIGHLIGHT, colnames(scores))
  if (length(highlight) == 0L) {
    warning(sprintf("[trackB] %s: none of the B1 panels available", sid))
  } else {
    pdf_path <- file.path(out_dir_sec, "B1_marker_maps.pdf")
    make_b1_publication_pdf(per_spot_df = per_spot_df,
                            sid         = sid,
                            panel_names = highlight,
                            out_path    = pdf_path)
    message(sprintf("  B1 (PDF) saved: %s", pdf_path))
  }

  l6_df <- per_spot_df[l6_mask, , drop = FALSE]
  if (nrow(l6_df) > 0L) {
    means <- aggregate(l6_df[, names(MARKER_PANELS), drop = FALSE],
                       by = list(domain = l6_df$hssc_label),
                       FUN = function(x) mean(x, na.rm = TRUE))
    means$sample_id <- sid
    cross_section_means[[sid]] <- means
  }

  per_spot_df_l6 <- per_spot_df[l6_mask, , drop = FALSE]
  all_module_scores[[sid]] <- per_spot_df_l6
  all_per_spot_dfs[[sid]]  <- per_spot_df

  adatas_meta[[sid]] <- list(coords = coords_section,
                             hssc_label = hssc_label,
                             ground_truth = as.character(res$ground_truth))
}

# ---- B4 (section x HSSC L6 subdomain marker-gene signature heatmap) ----
if (length(all_marker_gene_means) > 0L) {
  marker_long <- do.call(rbind, all_marker_gene_means)
  write_b4_marker_signature_heatmap(marker_long = marker_long)
} else {
  warning("[trackB] B4 marker heatmap skipped: no marker-gene means collected.")
}

# ---- B5 (4 sections x 4 representative marker-gene spatial maps) ----
if (length(all_marker_gene_spatial) > 0L) {
  spatial_long <- do.call(rbind, all_marker_gene_spatial)
  write_b5_representative_gene_spatial(spatial_long = spatial_long)
  write_b5_l6only_variants(spatial_long)
} else {
  warning("[trackB] B5 representative gene spatial skipped: no marker-gene ",
          "spatial data collected.")
}

# ---- B6 (program scores over normalized manual-L6 cortical depth) ----
if (length(all_b6_depth_programs) > 0L) {
  b6_parts <- all_b6_depth_programs[!vapply(all_b6_depth_programs, is.null,
                                           logical(1))]
  if (length(b6_parts) > 0L) {
    b6_binned <- do.call(rbind, lapply(b6_parts, `[[`, "binned"))
    b6_spot <- do.call(rbind, lapply(b6_parts, `[[`, "spot"))
    write_b6_depth_program_lines(binned_long = b6_binned,
                                 spot_long = b6_spot)
  } else {
    warning("[trackB] B6 depth program lines skipped: all sections returned ",
            "empty B6 data.")
  }
} else {
  warning("[trackB] B6 depth program lines skipped: no B6 data collected.")
}

# ---- B1a (combined 4 sections x 6 cell types spatial grid) ----
# Canvas: 90 mm wide (single Nature column), height tuned so the
# aspect.ratio = 1 panels (4 rows x 6 cols) fit with chrome.
if (length(all_per_spot_dfs) > 0L) {
  b1a_path <- file.path(OUT_ROOT, "B1a_celltype_spatial_grid.pdf")
  make_b1a_publication_pdf(
    per_section_dfs = all_per_spot_dfs,
    panel_names     = B1B_PANELS,
    out_path        = b1a_path,
    width_mm        = 90,
    height_mm       = 80
  )
  message(sprintf("[trackB] B1a (PDF) saved: %s", b1a_path))

  # ---- B1c (combined 4 sections x 4 laminar/program panels) ----
  # Canvas: 90 mm wide; taller than B1a because fewer columns means
  # the square panels are bigger (~22 mm vs ~14 mm side).
  b1c_path <- file.path(OUT_ROOT, "B1c_program_spatial_grid.pdf")
  make_b1a_publication_pdf(
    per_section_dfs = all_per_spot_dfs,
    panel_names     = B1C_PANELS,
    out_path        = b1c_path,
    display_labels  = B1C_DISPLAY,
    width_mm        = 90,
    height_mm       = 110
  )
  message(sprintf("[trackB] B1c (PDF) saved: %s", b1c_path))
}

# ---- B2 / B3 ----
if (length(cross_section_means) > 0L) {
  cs_long <- do.call(rbind, lapply(cross_section_means, as.data.frame))
  rownames(cs_long) <- NULL

  panel_cols <- names(MARKER_PANELS)

  cs_long_path <- file.path(OUT_ROOT, "B2_domain_program_table.csv")
  write.csv(cs_long, cs_long_path, row.names = FALSE)

  # B2 heatmap
  long_for_plot <- reshape(cs_long,
                            direction = "long",
                            varying   = panel_cols,
                            v.names   = "value",
                            times     = panel_cols,
                            timevar   = "panel",
                            idvar     = c("sample_id", "domain"))
  long_for_plot$row_label <- paste(long_for_plot$sample_id,
                                    long_for_plot$domain)
  ord_panel <- panel_cols
  ord_row   <- unique(long_for_plot$row_label)

  # z-score within column (panel) across all rows
  zmat <- as.matrix(reshape(long_for_plot[, c("row_label", "panel", "value")],
                             direction = "wide", idvar = "row_label",
                             timevar = "panel"))
  rn <- zmat[, 1]
  zmat <- zmat[, -1, drop = FALSE]
  zmat <- apply(zmat, 2, function(x) as.numeric(x))
  rownames(zmat) <- rn
  colnames(zmat) <- gsub("^value\\.", "", colnames(zmat))
  zmat <- zmat[, panel_cols, drop = FALSE]
  zmat_z <- scale(zmat, center = TRUE, scale = TRUE)

  png_b2 <- file.path(OUT_ROOT, "B2_domain_program_heatmap.png")
  grDevices::png(png_b2, width = 950, height = 90 * nrow(zmat_z) + 220,
                 res = 130)
  graphics::par(mar = c(8.5, 8, 2.5, 4.5))
  pal <- grDevices::colorRampPalette(c("#053061", "#2166AC", "#92C5DE",
                                       "#F7F7F7", "#F4A582", "#B2182B",
                                       "#67000D"))(101)
  v <- pmax(pmin(zmat_z, 2), -2)
  bin <- as.integer(round(50 * (v + 2) / 4))
  bin <- pmax(1L, pmin(101L, bin + 1L))
  graphics::image(t(v[nrow(v):1, ]),
                   col = pal, axes = FALSE,
                   xlab = "", ylab = "")
  graphics::axis(1, at = seq(0, 1, length.out = ncol(v)),
                 labels = colnames(v), las = 2, cex.axis = 0.85)
  graphics::axis(2, at = seq(0, 1, length.out = nrow(v)),
                 labels = rev(rownames(v)), las = 2, cex.axis = 0.85)
  graphics::title(main = "Track B / B2: domain x marker-program (z)")
  grDevices::dev.off()
  message(sprintf("[trackB] B2 saved: %s", png_b2))

  # B3 contrast
  rows <- list()
  for (sid in unique(cs_long$sample_id)) {
    sub <- cs_long[cs_long$sample_id == sid, , drop = FALSE]
    if (!all(c("superficial-L6", "deep-L6") %in% sub$domain)) next
    super <- sub[sub$domain == "superficial-L6", panel_cols]
    deep  <- sub[sub$domain == "deep-L6",        panel_cols]
    diff  <- as.numeric(deep) - as.numeric(super)
    for (i in seq_along(panel_cols)) {
      rows[[length(rows) + 1L]] <- data.frame(
        sample_id  = sid,
        panel      = panel_cols[i],
        delta_deep_minus_superficial = diff[i],
        mean_deep         = as.numeric(deep)[i],
        mean_superficial  = as.numeric(super)[i],
        stringsAsFactors  = FALSE
      )
    }
  }
  contrasts_df <- if (length(rows) > 0L) do.call(rbind, rows) else
    data.frame()
  write.csv(contrasts_df,
            file.path(OUT_ROOT, "B3_contrast_table.csv"),
            row.names = FALSE)

  if (nrow(contrasts_df) > 0L) {
    contrasts_df$panel <- factor(contrasts_df$panel, levels = panel_cols)
    contrasts_df$sample_id <- factor(contrasts_df$sample_id,
                                     levels = SECTION_IDS)

    p <- ggplot(contrasts_df,
                aes(panel, delta_deep_minus_superficial,
                    color = sample_id, group = sample_id)) +
      geom_hline(yintercept = 0, linetype = "dashed",
                 color = "grey50") +
      geom_line(linewidth = 0.4, alpha = 0.6) +
      geom_point(size = 2.2) +
      stat_summary(aes(group = 1), fun = mean,
                   geom = "line", color = "black",
                   linewidth = 0.6, linetype = "solid") +
      stat_summary(aes(group = 1), fun = mean,
                   geom = "point", color = "black", size = 2.6,
                   shape = 18) +
      labs(x = NULL,
           y = expression(Delta~(deep - superficial)),
           title = "Track B / B3: cross-section deep - superficial contrast") +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "bottom")

    ggsave(file.path(OUT_ROOT, "B3_cross_section_contrast.png"),
           p, width = 7, height = 4.5, dpi = 180)
    message(sprintf("[trackB] B3 saved: %s",
                    file.path(OUT_ROOT, "B3_cross_section_contrast.png")))

    # ---- B3a: cell-type panels only (mirrors B1a / B1b coverage) ----
    # Canvas: 90 mm wide, 70 mm tall (extra height for 45-deg x-tick
    # labels).  Plot panel fills the canvas (no aspect.ratio constraint).
    b3a_path <- file.path(OUT_ROOT, "B3a_celltype_contrast.pdf")
    make_b3_publication_pdf(
      contrasts_df   = contrasts_df,
      panel_names    = B1B_PANELS,
      out_path       = b3a_path,
      display_labels = B1B_DISPLAY,
      width_mm       = 90,
      height_mm      = 70,
      x_angle        = 45
    )
    message(sprintf("[trackB] B3a (PDF) saved: %s", b3a_path))

    # ---- B3b: laminar / program panels only (mirrors B1c coverage) ----
    b3b_path <- file.path(OUT_ROOT, "B3b_program_contrast.pdf")
    make_b3_publication_pdf(
      contrasts_df   = contrasts_df,
      panel_names    = B1C_PANELS,
      out_path       = b3b_path,
      display_labels = B1C_DISPLAY,
      width_mm       = 90,
      height_mm      = 70,
      x_angle        = 45
    )
    message(sprintf("[trackB] B3b (PDF) saved: %s", b3b_path))

    # Pattern classification
    mean_per_panel <- tapply(contrasts_df$delta_deep_minus_superficial,
                             contrasts_df$panel, mean, na.rm = TRUE)
    # Safe lookup: returns NA if a panel is missing rather than erroring.
    mp <- function(name) {
      v <- mean_per_panel[name]
      if (length(v) == 0L) NA_real_ else as.numeric(v)
    }
    txt <- c("[Pattern classification - Track B]",
             sprintf("  mean Delta(Deep-layer/L6)         = %+0.3f",
                     mp("Deep-layer/L6")),
             sprintf("  mean Delta(L5/6 excitatory)       = %+0.3f",
                     mp("L5/6 excitatory")),
             sprintf("  mean Delta(L6b/subplate)          = %+0.3f",
                     mp("L6b/subplate")),
             sprintf("  mean Delta(Oligodendrocyte/myelin)= %+0.3f",
                     mp("Oligodendrocyte/myelin")),
             sprintf("  mean Delta(OPC)                   = %+0.3f",
                     mp("OPC")),
             sprintf("  mean Delta(Astrocyte)             = %+0.3f",
                     mp("Astrocyte")),
             sprintf("  mean Delta(Endothelial/mural)     = %+0.3f",
                     mp("Endothelial/mural")))
    if (isTRUE(mp("Deep-layer/L6") >  0.05))
      txt <- c(txt, "  -> Pattern 1 (deep L6 enriched in L6 neurons).")
    if (isTRUE(mp("Deep-layer/L6") < -0.05))
      txt <- c(txt, "  -> Pattern 1 (superficial L6 enriched in L6 neurons).")
    if (isTRUE(mp("L6b/subplate") > 0.05))
      txt <- c(txt,
               paste0("  -> Pattern 1b (deep L6 enriched in L6b/subplate ",
                      "neurons -> L6a vs L6b sublamination)."))
    if (isTRUE(mp("Oligodendrocyte/myelin") > 0.05) ||
        isTRUE(mp("OPC") > 0.05))
      txt <- c(txt, "  -> Pattern 2 (deep L6 enriched in glia / WM-adjacent).")
    if (isTRUE(mp("Endothelial/mural") > 0.02))
      txt <- c(txt, "  -> Pattern 3 (deep L6 enriched in vascular signal).")

    writeLines(txt, file.path(OUT_ROOT, "pattern_classification.txt"))
    message(sprintf("[trackB] pattern_classification: %s",
                    file.path(OUT_ROOT, "pattern_classification.txt")))
  }
}

if (length(all_module_scores) > 0L) {
  combined <- do.call(rbind, all_module_scores)
  write.csv(combined, file.path(OUT_ROOT, "module_scores_l6_long.csv"),
            row.names = FALSE)

  b1b_path <- file.path(OUT_ROOT, "B1b_celltype_subdomain_violins.pdf")
  make_b1b_publication_pdf(
    long_df     = combined,
    panel_names = intersect(B1B_PANELS, colnames(combined)),
    out_path    = b1b_path
  )
  message(sprintf("[trackB] B1b (PDF) saved: %s", b1b_path))
}

message("[trackB] All done.")
