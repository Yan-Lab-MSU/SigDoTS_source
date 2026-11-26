#!/usr/bin/env Rscript
# 20261119_v0.2.4_VisiumHD_OV_RasterizedSelectedFigures.R
# 19 Nov 2026 copy of scripts/20260625_v0.2.4_VisiumHD_OV_RasterizedSelectedFigures.R (md5 2871178a, jsb1) for
# the valid-budget floor rerun (HD node 25 = D6: p 0.019, p_adj 0.22). Run with --nc-only. Changes: result object
# = results/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget/HD/core_export; NC outputs =
# results/20261119_v0.2.5.2_FloorRerun_HDFigures/figures/negative_control. Everything else as published.

# Rebuild only the selected OV Visium HD spatial figures with Nature-ready
# raster layers. Dense point clouds are rasterized at 600 dpi and the H&E
# image at 300 dpi, following Nature guidance for point maps and colour
# histology, while text, legends, labels, and borders remain vector.
#
# Outputs are written to their existing figure directories and keep the
# dimensions, styling, labels, palettes, and filenames of the source scripts.

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})

ARGS <- commandArgs(trailingOnly = TRUE)
NC_ONLY <- "--nc-only" %in% ARGS

if (!requireNamespace("ggrastr", quietly = TRUE)) {
  stop("ggrastr is required for 600-dpi spatial rasterization.")
}
if (!requireNamespace("magick", quietly = TRUE)) {
  stop("magick is required for the H&E panel.")
}

PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results")
RASTER_DPI <- 600L
HE_RASTER_DPI <- 300L

CORE_RDS <- file.path(
  RESULTS_ROOT, "20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget", "HD", "core_export", "ov_visiumhd_results.rds"
)
BV_ROOT <- file.path(
  RESULTS_ROOT,
  "20260627_v0.2.4_VisiumHD_OV_biological_verification"
)
FIGURE1_DIR <- file.path(BV_ROOT, "figure1")
NC_FIGURE_DIR <- file.path(
  RESULTS_ROOT,
  "20261119_v0.2.5.2_FloorRerun_HDFigures",
  "figures", "negative_control"
)
HE_PATH <- file.path(
  PROJECT_ROOT,
  "data/spatch/ov_hd_ffpe/visium_hd/HE.tif"
)
HE_CACHE_PNG <- file.path(
  RESULTS_ROOT,
  "20260627_v0.2.4_ov_hd_ffpe/02_roi/HE_thumbnail.png"
)
HE_CACHE_META <- file.path(
  RESULTS_ROOT,
  "20260627_v0.2.4_ov_hd_ffpe/02_roi/HE_thumbnail.meta.rds"
)

required_files <- c(
  CORE_RDS,
  HE_PATH,
  HE_CACHE_PNG,
  HE_CACHE_META,
  file.path(
    BV_ROOT,
    "82_scRNAseq/per_bin_annotation.csv"
  ),
  file.path(
    BV_ROOT,
    "81_CODEX/codex_celltype_spatial.csv"
  )
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop("Missing required input(s): ", paste(missing_files, collapse = ", "))
}

load_script_prefix <- function(path, marker, cli_args,
                               date_override = NULL) {
  lines <- readLines(path, warn = FALSE)
  marker_line <- grep(marker, lines, fixed = TRUE)
  if (length(marker_line) != 1L) {
    stop("Expected one prefix marker in ", path, ": ", marker)
  }
  env <- new.env(parent = globalenv())
  env$commandArgs <- function(trailingOnly = FALSE) {
    if (trailingOnly) cli_args else c("Rscript", path, cli_args)
  }
  if (!is.null(date_override)) {
    env$Sys.Date <- function() as.Date(date_override)
  }
  eval(
    parse(text = paste(lines[seq_len(marker_line - 1L)], collapse = "\n")),
    envir = env
  )
  env
}

rasterise_point_layers <- function(plot, panel_name) {
  point_layers <- which(vapply(
    plot$layers,
    function(layer) inherits(layer$geom, "GeomPoint"),
    logical(1)
  ))
  if (length(point_layers) == 0L) {
    stop(panel_name, " has no point layer to rasterize.")
  }
  for (i in point_layers) {
    plot$layers[[i]] <- ggrastr::rasterise(
      plot$layers[[i]],
      dpi = RASTER_DPI
    )
  }
  source_data <- attr(plot, "source_data", exact = TRUE)
  if (is.null(source_data)) {
    source_data <- list(plotted_data = plot$data)
  }
  source_data$raster_dpi <- RASTER_DPI
  source_data$rasterized_point_layers <- point_layers
  attr(plot, "source_data") <- source_data
  plot
}

relabel_nc_facets <- function(plot, focal_domain) {
  facet_labels <- setNames(
    c(
      sprintf("SigDoTS D%d", focal_domain),
      "Merged cand. domains",
      "CODEX cell context"
    ),
    1:3
  )
  plot <- plot +
    facet_wrap(
      ~panel_idx,
      ncol = 3,
      labeller = ggplot2::as_labeller(facet_labels)
    )
  source_data <- attr(plot, "source_data", exact = TRUE)
  source_data$facet_labels <- facet_labels
  attr(plot, "source_data") <- source_data
  plot
}

if (!NC_ONLY) {
main_script <- file.path(
  PROJECT_ROOT,
  "scripts/20260625_v0.2.4_VisiumHD_OV_MakeFigure1.R"
)
main <- load_script_prefix(
  main_script,
  "# Render and save each panel as its own PDF",
  c(
    "--rds", CORE_RDS,
    "--he", HE_PATH,
    "--bv-dir", BV_ROOT,
    "--fig-dir", FIGURE1_DIR
  )
)

# Reproduce the shared palette setup used by the source script.
spatch_csv <- file.path(main$DIR_82, "per_bin_annotation.csv")
codex_csv <- file.path(main$DIR_81, "codex_celltype_spatial.csv")
spatch_ct <- read.csv(
  spatch_csv,
  stringsAsFactors = FALSE
)$cell_type
codex_ct <- read.csv(
  codex_csv,
  stringsAsFactors = FALSE
)$cell_type
ct_abundance <- table(c(spatch_ct, codex_ct))
storage.mode(ct_abundance) <- "integer"
ct_palette <- main$build_celltype_palette(
  setNames(as.integer(ct_abundance), names(ct_abundance))
)
ct_per_bin <- main$load_ct_per_bin(main$core)
if (is.null(ct_per_bin)) {
  stop("Could not align per-bin annotations to the core result.")
}

# Panel A is already a raster image. Size the full thumbnail so the square
# tissue crop embedded in the PDF has 300 dpi at its final panel width.
he_cached <- main$get_he_thumbnail(
  he_path = HE_PATH,
  cache_png = HE_CACHE_PNG,
  cache_meta = HE_CACHE_META
)
he_limits <- main$panel_A_tissue_limits(main$core)
he_crop_fraction <- diff(he_limits$xlim) /
  (he_cached$orig_w * main$HE_RES_UM_PER_PX)
he_panel_width_mm <- main$PANEL_DIMS$A[1] - 2
he_crop_target_px <- ceiling(
  he_panel_width_mm / 25.4 * HE_RASTER_DPI
)
he_width_px <- ceiling(he_crop_target_px / he_crop_fraction)
he_source_png <- file.path(
  FIGURE1_DIR,
  "Fig1_A_HE_tissue_with_ROI_source.png"
)
he_600 <- he_cached
he_600$img <- magick::image_resize(
  he_cached$img,
  sprintf("%dx", he_width_px)
)
magick::image_write(he_600$img, he_source_png, format = "png")

panel_a <- main$panel_A(main$core, he_600)
panel_a_source <- attr(panel_a, "source_data", exact = TRUE)
panel_a_source$he_thumbnail_cache <- normalizePath(he_source_png)
panel_a_source$raster_dpi <- HE_RASTER_DPI
panel_a_source$embedded_width_px_target <- he_crop_target_px
panel_a_source$thumbnail_width_px <- he_width_px
attr(panel_a, "source_data") <- panel_a_source

panel_b <- rasterise_point_layers(
  main$panel_B(main$core, ct_per_bin, ct_palette),
  "Fig1_B_BANKSY_K15"
)
panel_c <- rasterise_point_layers(
  main$panel_C(main$core, ct_per_bin, ct_palette),
  "Fig1_C_HSSC_certified"
)

main$save_panel(panel_a, "A")
main$save_panel(panel_b, "B")
main$save_panel(panel_c, "C")
}

nc_script <- file.path(
  PROJECT_ROOT,
  "scripts/20260625_v0.2.4_VisiumHD_OV_NegativControl_MakeFigure.R"
)
nc <- load_script_prefix(
  nc_script,
  "# 6. Render loop",
  c(
    "--rds", CORE_RDS,
    "--bv-dir", BV_ROOT,
    "--out-dir", NC_FIGURE_DIR
  ),
  date_override = "2026-06-27"
)

for (focal_domain in c(1L, 6L)) {
  domain_mask <- nc$hssc == focal_domain
  children <- as.integer(names(sort(
    table(nc$bs[domain_mask]),
    decreasing = TRUE
  )))
  panel <- rasterise_point_layers(
    relabel_nc_facets(
      nc$panel_regions(focal_domain, children),
      focal_domain
    ),
    sprintf("Fig_NC_D%d_regions", focal_domain)
  )
  nc$save_pdf(
    panel,
    sprintf("Fig_NC_D%d_regions.pdf", focal_domain),
    90,
    65
  )
}

message(
  "[OV rasterized selected] wrote spatial maps at ",
  RASTER_DPI,
  " dpi and H&E at ",
  HE_RASTER_DPI,
  " dpi."
)
