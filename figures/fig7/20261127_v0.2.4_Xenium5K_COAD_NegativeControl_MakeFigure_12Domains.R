#!/usr/bin/env Rscript
# =============================================================================
# 20261127_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure_12Domains.R
# 27 Nov 2026 copy of scripts/20261123_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure_D5toD8_v4.R (md5 8cb2b946) for
# the 25 Nov attempt-cap rerun (COAD 12 domains). The domains that merge candidate domains are now D5 = 11 + 12
# (node 16), D6 = 7 + 9 (node 17) and D8 = 6 + 8 (node 21, not tested: candidate 6 has 52 cells, below the minimum
# child size of 100). Changes: FOCAL_DOMAINS 5, 6, 8; D8 candidates 6 + 8; MAIN_DOMAIN_COLS adds D10-D12 (same values as
# ..._MakeFigure_12Domains.R); the p-value box reads "not tested" when the node has no p-value. Colours, sizes and
# everything else unchanged. Run with --rds, --core-dir, --bv-dir (12-domain inputs) and --out-dir.
# =============================================================================
# 20261123_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure_D5toD8_v4.R
# Same as ..._D5toD8_v3.R with candidates 9, 8 and 6 in the re-shaded main panel b colours (Guanao, 23 Nov: "yes,
# re-shade"; ..._MakeFigure_PanelB_Reshade.R): 9 #012610 -> #749682, 8 #55A7BC -> #1E4D59, 6 #2B7183 -> #9DCDD9.
# ----- header of ..._D5toD8_v3.R -----
# 20261123_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure_D5toD8_v3.R
# Same as ..._D5toD8_v2.R except the colours of the left and middle maps, which now use the main-figure palette exactly
# (Guanao, 23 Nov: the D6-D8 candidate colours were "basically the same, hard to distinguish in the central panel" and
# "the color should map the main figure candidate domain colors"). In v2 both maps took colours computed in this script
# (tints of each cluster's majority cell type, with CODEX cells counted in the abundances), which differ from main panel b
# and the Sankey: e.g. D7 was orange here but dark green (#354823) in panel b, and the middle map averaged the colours
# of the candidates on each side of the split (Group A / Group B), making the two sides near-identical. v3:
#   left map   = SigDoTS domain in its panel b colour (MAIN_DOMAIN_COLS, read from Fig2_C_HSSC_certified.pdf);
#   middle map = each candidate domain in its panel b colour (MAIN_CAND_COLS, read from Fig2_B_BANKSY_K15.pdf, the same
#                values as the Sankey), one legend entry per candidate (no Group A / Group B averaging).
# The CODEX map (right) and the enrichment panels are unchanged.
# ----- header of ..._D5toD8_v2.R -----
# 20261121_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure_D5toD8_v2.R
# Same as ..._D5toD8.R except that the legend of the group-coloured maps (D7, D8: three or more candidates) is laid out
# in 3 horizontal rows instead of 2 columns (Guanao, 21 Nov: "for D7 and D8, lay out the legends horizontally").
# Run with --out-dir .../figures/negative_control_hlegend so the first version's outputs are kept.
# ----- header of ..._D5toD8.R -----
# 20261121_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure_D5toD8.R
# 21 Nov 2026 copy of scripts/20261119_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure.R (Guanao, 21 Nov: "draw separate
# panels like h, i for D6, 7, 8 too; I will decide which to put into the main figure"). Changes: no split parents (each
# merged domain is shown on its own: D5 = 11+12, D6 = 7+9, D7 = 1+2+13, D8 = 6+8+10); the refined region map (h style)
# and the refined SPATCH enrichment (i style) are drawn for D5-D8, the split shown is the domain's certified node
# (D5 node 16, D6 node 17, D7 node 22, D8 node 23); the old 130 mm panels run only with --full. Inputs unchanged.
# ----- header of the 19 Nov copy -----
# 20261119_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure.R
# 19 Nov 2026 copy of scripts/20260625_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure.R (md5 fd909be8, jsb1)
# for the valid-budget floor rerun (COAD 9 domains). Old D6 (node 24) is now a retained split into D6 (cand. 7+9)
# and D8 (cand. 6+8+10); the D6 refined-regions panel therefore shows node 24 (SPLIT_PARENTS): cells coloured by
# D6/D8, title 'SigDoTS D6 + D8', middle facet 'Retained split', node 24's p and p_adj. D5 is unchanged and runs
# exactly as before. The p / p_adj box gets a 4th decimal only where 3 decimals would cross alpha (0.0498 printed
# as 0.050). Run with --rds/--core-dir/--bv-dir/--out-dir --refined-regions-only.
# -----------------------------------------------------------------------------
# Characterization of non-certified refinements for COAD Xenium 5K
# (cell-level). D5 provides a small-effect epithelial refinement, whereas D6
# provides structured adaptive--innate variation that does not pass
# hierarchical adjustment.
#
# Outputs (per oversegmented parent D*) in
#   results/{DATE_CODE}_v0.2.4_Xenium5K_COAD_NegativeControl/figures/
#   Fig_NC_D{X}_regions.pdf              130 x 65 mm
#   Fig_NC_D{X}_CODEX_composition.pdf    70 x 55 mm
#   Fig_NC_D{X}_SPATCH_enrichment.pdf    70 x 65 mm
#   Fig_NC_D{X}_marker_signature.pdf     55 x 75 mm
#
# Inputs (no rerun of biological_verification.R):
#   - coad_xenium5k_results.rds, when retained; otherwise the exported
#     coad_xenium5k_roi_cell_index.csv and coad_xenium5k_hssc_node_table.csv
#   - 92_annotation/per_cell_annotation.csv
#   - 91_CODEX/codex_celltype_spatial.csv (+ ROI filter)
#
# Use --refined-regions-only to rebuild only the D5/D6 refined region maps.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(reshape2)
  library(scales)
})

# -----------------------------------------------------------------------------
# CLI helper
# -----------------------------------------------------------------------------
`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0L) a else b
get_arg <- function(flag) {
  a <- commandArgs(trailingOnly = TRUE)
  i <- match(flag, a)
  if (is.na(i) || i + 1L > length(a)) return(NULL)
  a[i + 1L]
}
REFINED_REGIONS_ONLY <- "--refined-regions-only" %in%
  commandArgs(trailingOnly = TRUE)
# 19 Nov 2026: refined-region parents that are now retained splits (node and the domains it splits into).
SPLIT_PARENTS <- list()   # 21 Nov 2026: none; each merged domain is drawn on its own
FULL_OUTPUTS <- "--full" %in% commandArgs(trailingOnly = TRUE)

# -----------------------------------------------------------------------------
# Paths
# -----------------------------------------------------------------------------
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results")
DATE_CODE    <- format(Sys.Date(), "%Y%m%d")
OUT_DIR      <- get_arg("--out-dir") %||%
                file.path(RESULTS_ROOT,
                          paste0(DATE_CODE, "_v0.2.4_Xenium5K_COAD_NegativeControl"),
                          "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

locate_core_rds <- function() {
  pat <- "Xenium5K_COAD_v0\\.2\\.4_SpatialSHC_ROI_BANKSY"
  cand <- list.files(RESULTS_ROOT, pattern = pat, full.names = TRUE)
  cand <- sort(cand, decreasing = TRUE)
  for (d in cand) {
    rds <- file.path(d, "coad_xenium5k_results.rds")
    if (file.exists(rds)) return(rds)
  }
  NA_character_
}

locate_core_export_dir <- function() {
  pat <- "Xenium5K_COAD_v0\\.2\\.4_SpatialSHC_ROI_BANKSY"
  cand <- list.files(RESULTS_ROOT, pattern = pat, full.names = TRUE)
  cand <- cand[dir.exists(cand)]
  cand <- sort(cand, decreasing = TRUE)
  for (d in cand) {
    idx <- file.path(d, "coad_xenium5k_roi_cell_index.csv")
    nt  <- file.path(d, "coad_xenium5k_hssc_node_table.csv")
    if (file.exists(idx) && file.exists(nt)) return(d)
  }
  NA_character_
}

locate_roi_json <- function() {
  dirs <- list.files(
    RESULTS_ROOT,
    pattern = "^[0-9]{8}_v0\\.2\\.4_coad_xenium$",
    full.names = TRUE)
  dirs <- sort(dirs[dir.exists(dirs)], decreasing = TRUE)
  for (d in dirs) {
    f <- file.path(d, "02_roi", "roi_box.json")
    if (file.exists(f)) return(f)
  }
  NA_character_
}

locate_bv_root <- function(core_path) {
  core_dir <- if (dir.exists(core_path)) core_path else dirname(core_path)
  core_date <- regmatches(basename(core_dir),
                          regexpr("^[0-9]{8}", basename(core_dir)))
  if (length(core_date) == 1L && nzchar(core_date)) {
    cand <- file.path(RESULTS_ROOT,
                      paste0(core_date, "_v0.2.4_Xenium5K_COAD_biological_verification"))
    if (dir.exists(cand)) return(cand)
  }
  pat <- "_v0\\.2\\.4_Xenium5K_COAD_biological_verification$"
  dirs <- list.files(RESULTS_ROOT, pattern = pat, full.names = TRUE)
  dirs <- dirs[dir.exists(dirs)]
  if (length(dirs) == 0L) return(NA_character_)
  dirs[order(file.info(dirs)$mtime, decreasing = TRUE)][1L]
}

RDS_PATH <- get_arg("--rds") %||% locate_core_rds()
CORE_DIR <- get_arg("--core-dir") %||% locate_core_export_dir()
have_rds <- !is.na(RDS_PATH) && file.exists(RDS_PATH)
if (!have_rds && (is.na(CORE_DIR) || !dir.exists(CORE_DIR)))
  stop("[NC] No HSSC RDS or exported core CSVs found.")
CORE_PATH <- if (have_rds) RDS_PATH else CORE_DIR

BV_ROOT <- get_arg("--bv-dir") %||% locate_bv_root(CORE_PATH)
if (is.na(BV_ROOT) || !dir.exists(BV_ROOT))
  stop("[NC] Biological verification dir not found. Run biological_verification.R first.")
DIR_91 <- file.path(BV_ROOT, "91_CODEX")
DIR_92 <- file.path(BV_ROOT, "92_annotation")

NN_RADIUS_PX <- as.numeric(get_arg("--max-radius-px") %||% "4")

CODEX_H5AD <- file.path(PROJECT_ROOT,
  "data/spatch/coad_xenium/codex/proteome/proteome/adata_codex.h5ad")
CELL2LOC_PY <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"

detect_oversegmented_parents <- function(hssc, bs, min_children = 2L) {
  parents <- sort(unique(hssc[hssc > 0L]))
  Filter(function(d) length(unique(bs[hssc == d])) >= min_children, parents)
}

message(sprintf("[NC] Core input: %s", CORE_PATH))
message(sprintf("[NC] BV dir:    %s", BV_ROOT))
message(sprintf("[NC] Out dir:   %s", OUT_DIR))

# -----------------------------------------------------------------------------
# Theme (Nature biotech: theme_bw, 7 pt, mm units)
# -----------------------------------------------------------------------------
BASE_PT <- 7
SPATIAL_RASTER_DPI <- 600L

rasterise_spatial_layer <- function(layer, dpi = SPATIAL_RASTER_DPI) {
  if (!requireNamespace("ggrastr", quietly = TRUE))
    stop("[NC] ggrastr is required for Nature-resolution spatial PDFs.")
  ggrastr::rasterise(layer, dpi = dpi)
}

have_wes <- requireNamespace("wesanderson", quietly = TRUE)
if (!have_wes)
  warning("[NC] wesanderson not installed; falling back to viridis for dot heatmaps.")

wes_continuous <- function(n = 100L, name = "Zissou1Continuous") {
  if (have_wes) {
    pal <- tryCatch(
      wesanderson::wes_palette(name, n = n, type = "continuous"),
      error = function(e) NULL)
    if (!is.null(pal)) return(as.character(pal))
  }
  viridisLite::viridis(n)
}

.symmetric_winsorized_lim <- function(x, q = 0.95) {
  ax <- abs(x)
  ax <- ax[is.finite(ax)]
  if (length(ax) == 0L) return(1)
  max(stats::quantile(ax, q, names = FALSE), 1e-6)
}

D5_BS_ORDER <- c(11L, 12L)
D6_BS_ORDER <- c(7L, 9L)              # 21 Nov 2026: new D6 (node 17)
D7_BS_ORDER <- c(1L, 2L, 13L)         # new D7 (node 22)
D8_BS_ORDER <- c(6L, 8L)              # 27 Nov 2026: D8 = candidates 6 + 8 (node 21, not tested)
REFINEMENT_SPECS <- list(
  `5` = list(
    node_id = 16L,
    group_a = 11L,
    group_b = 12L,
    labels = c("BS11", "BS12")),
  `6` = list(                     # 21 Nov 2026: new D6 = candidates 7 + 9 (node 17); fallback only
    node_id = 17L,
    group_a = 7L,
    group_b = 9L,
    labels = c("BS7", "BS9"))
)

.nc_spatch_dotmatrix_dims <- function(n_ct, n_child, width_mm = 90,
                                      xlab_mm = 24, legend_mm = 10,
                                      margin_mm = 4) {
  panel_h <- width_mm * (n_child / n_ct)
  height_mm <- round(panel_h + xlab_mm + legend_mm + margin_mm, 1)
  list(width_mm = width_mm, height_mm = height_mm)
}

theme_pub_base <- function() {
  theme_bw(base_size = BASE_PT) +
    theme(
      text              = element_text(size = BASE_PT, colour = "black"),
      plot.title        = element_text(size = BASE_PT, hjust = 0,
                                       face = "plain",
                                       margin = margin(0, 0, 1, 0)),
      plot.subtitle     = element_blank(),
      axis.text         = element_text(size = BASE_PT, colour = "black"),
      axis.title        = element_text(size = BASE_PT),
      legend.title      = element_text(size = BASE_PT),
      legend.text       = element_text(size = BASE_PT),
      legend.key.size   = unit(2.5, "mm"),
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(1, "mm"),
      strip.text        = element_text(size = BASE_PT),
      strip.background  = element_rect(fill = "grey92", colour = NA),
      panel.grid        = element_blank(),
      plot.margin       = margin(1, 1, 1, 1, "mm"))
}
theme_pub_spatial <- function() theme_pub_base() +
  theme(aspect.ratio = 1,
        axis.text  = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank())
theme_pub_heatmap <- function() theme_pub_base() +
  theme(axis.text.x = element_text(angle = 0))

# -----------------------------------------------------------------------------
# Semantic cell-type palette (mirrors MakeFigure2.R)
# -----------------------------------------------------------------------------
CELLTYPE_GROUPS <- list(
  Tumor       = c("Epithelial"),
  Fibroblast  = c("Fibroblast"),
  SMC         = c("SMC"),
  Endothelial = c("Endothelial"),
  Myeloid     = c("Macrophage", "Monocyte", "cDC2", "mregDC", "pDC",
                  "Neutrophil", "Mast"),
  TCells      = c("CD4T", "CD8T", "Tprolif"),
  BPlasma     = c("B", "Plasma"))

GROUP_BASE_HUES <- c(
  Tumor       = "#C93312",
  Fibroblast  = "#F98400",
  SMC         = "#C27D38",
  Endothelial = "#000000",
  Myeloid     = "#3B9AB2",
  TCells      = "#02401B",
  BPlasma     = "#6A3D9A")
UNCERT_COL <- "#BDBDBD"
# 23 Nov 2026 (v3): main-figure colours, read from the legends of the main panel b files (20261119/Fig2_C_HSSC_certified.pdf,
# 20261119/Fig2_B_BANKSY_K15.pdf); the Sankey (Fig2_BC_BANKSY15_to_SigDoTS_sankey_remake.pdf) uses the same values.
MAIN_DOMAIN_COLS <- c(D1 = "#FF0000", D2 = "#F2AD00", D3 = "#F98400", D4 = "#9AA57B", D5 = "#92A681",
                      D6 = "#78B7C5", D7 = "#354823", D8 = "#3B9AB2", D9 = "#00A08A",
                      D10 = "#79402E", D11 = "#E6A0C4", D12 = "#35274A")   # 27 Nov 2026
MAIN_CAND_COLS <- c(`1` = "#C27D38", `2` = "#7D4200", `3` = "#D25539", `4` = "#A092AE", `5` = "#20132E",
                    `6` = "#9DCDD9", `7` = "#02401B", `8` = "#1E4D59", `9` = "#749682", `10` = "#3B9AB2",   # v4: 6, 8, 9 re-shaded
                    `11` = "#651A09", `12` = "#E49989", `13` = "#FCC280", `14` = "#000000", `15` = "#A72B0F")

.tint <- function(hex, amount = 0) {
  rgb <- grDevices::col2rgb(hex) / 255
  if (amount >= 0) rgb <- rgb + (1 - rgb) * amount
  else             rgb <- rgb * (1 + amount)
  grDevices::rgb(rgb[1], rgb[2], rgb[3])
}
.shade_offsets <- function(k, shade_range = 0.40) {
  if (k <= 1L) return(0)
  offsets <- seq(-shade_range, shade_range, length.out = k)
  offsets[order(abs(offsets))]
}
build_celltype_palette <- function(abundance_per_celltype,
                                    shade_range = 0.40) {
  cts <- names(abundance_per_celltype)
  pal <- setNames(rep(UNCERT_COL, length(cts)), cts)
  for (grp in names(CELLTYPE_GROUPS)) {
    members <- intersect(CELLTYPE_GROUPS[[grp]], cts)
    if (length(members) == 0L) next
    ord <- members[order(-abundance_per_celltype[members])]
    base_col <- GROUP_BASE_HUES[[grp]]
    offs <- .shade_offsets(length(ord), shade_range = shade_range)
    for (i in seq_along(ord))
      pal[ord[i]] <- .tint(base_col, offs[i])
  }
  pal
}
cluster_palette_by_celltype <- function(cluster_labels, cell_type_per_bin,
                                         ct_palette, shade_range = 0.40) {
  stopifnot(length(cluster_labels) == length(cell_type_per_bin))
  cluster_labels    <- as.character(cluster_labels)
  cell_type_per_bin <- as.character(cell_type_per_bin)
  tab <- table(cluster = cluster_labels, ct = cell_type_per_bin,
               useNA = "no")
  if (length(dim(tab)) < 2L)
    return(setNames(rep(UNCERT_COL, length(unique(cluster_labels))),
                    unique(cluster_labels)))
  clust_levels <- rownames(tab)
  size         <- rowSums(tab)
  maj_ct       <- colnames(tab)[max.col(tab, ties.method = "first")]
  pal <- setNames(rep(UNCERT_COL, length(clust_levels)), clust_levels)
  for (ct in unique(maj_ct)) {
    members  <- clust_levels[maj_ct == ct]
    members  <- members[order(-size[members])]
    base_col <- ct_palette[[ct]] %||% UNCERT_COL
    offs <- .shade_offsets(length(members), shade_range = shade_range)
    for (i in seq_along(members))
      pal[members[i]] <- .tint(base_col, offs[i])
  }
  pal
}

# -----------------------------------------------------------------------------
# 1. Load data
# -----------------------------------------------------------------------------
if (have_rds) {
  core <- readRDS(RDS_PATH)
} else {
  idx_path <- file.path(CORE_DIR, "coad_xenium5k_roi_cell_index.csv")
  nt_path  <- file.path(CORE_DIR, "coad_xenium5k_hssc_node_table.csv")
  roi_path <- locate_roi_json()
  if (!file.exists(idx_path) || !file.exists(nt_path))
    stop("[NC] Exported cell-index or node-table CSV is missing.")
  if (is.na(roi_path) || !file.exists(roi_path))
    stop("[NC] ROI JSON is missing.")
  idx <- read.csv(idx_path, stringsAsFactors = FALSE)
  nt  <- read.csv(nt_path, stringsAsFactors = FALSE)
  roi_export <- jsonlite::fromJSON(roi_path, simplifyVector = TRUE)
  core <- list(
    coords_qc = as.matrix(idx[, c("x_pxl", "y_pxl")]),
    hssc_cert = as.integer(idx$hssc_cert),
    cl_labels = as.integer(idx$banksy_label),
    cell_index = idx[, c("cell_id"), drop = FALSE],
    roi = roi_export,
    hssc = list(node_table = nt),
    input_source = "exported_csv")
  message(sprintf("[NC] reconstructed core from %s", CORE_DIR))
}
coords_qc <- core$coords_qc
hssc      <- as.integer(core$hssc_cert)
bs        <- as.integer(core$cl_labels)
roi       <- core$roi

pb_csv <- file.path(DIR_92, "per_cell_annotation.csv")
ct_csv <- file.path(DIR_91, "codex_celltype_spatial.csv")
if (!file.exists(pb_csv) || !file.exists(ct_csv))
  stop("[NC] Required CSVs missing. Run biological_verification.R first.")

pb    <- read.csv(pb_csv, stringsAsFactors = FALSE)
codex <- read.csv(ct_csv, stringsAsFactors = FALSE)

CT_PER_CELL <- pb$annotation[match(core$cell_index$cell_id, pb$cell_id)]
CT_PER_CELL[is.na(CT_PER_CELL)] <- "Unknown"

FOCAL_DOMAINS <- intersect(detect_oversegmented_parents(hssc, bs), c(5L, 6L, 8L))   # 27 Nov 2026
if (length(FOCAL_DOMAINS) == 0L)
  stop("[NC] No oversegmented (multi-child) HSSC parents found.")
message(sprintf("[NC] oversegmented parents: %s",
                paste(sprintf("D%d", FOCAL_DOMAINS), collapse = ", ")))

# -----------------------------------------------------------------------------
# 2. Palette (shared with Figure 1)
# -----------------------------------------------------------------------------
ct_abund <- table(c(pb$annotation, codex$cell_type))
CT_PALETTE <- build_celltype_palette(setNames(as.integer(ct_abund),
                                               names(ct_abund)))
.order_ct_levels <- function(abundance) {
  out <- character(0); cts <- names(abundance)
  for (grp in names(CELLTYPE_GROUPS)) {
    members <- intersect(CELLTYPE_GROUPS[[grp]], cts)
    if (length(members) == 0L) next
    out <- c(out, members[order(-abundance[members])])
  }
  unknowns <- setdiff(cts, out)
  if (length(unknowns) > 0L)
    out <- c(out, unknowns[order(-abundance[unknowns])])
  out
}
CT_LEVELS  <- .order_ct_levels(setNames(as.integer(ct_abund),
                                         names(ct_abund)))

in_cert  <- hssc > 0L
HSSC_PAL <- cluster_palette_by_celltype(
  paste0("D", hssc[in_cert]),
  CT_PER_CELL[in_cert], CT_PALETTE, shade_range = 0.40)
BANKSY_PAL <- cluster_palette_by_celltype(
  as.character(bs), CT_PER_CELL, CT_PALETTE, shade_range = 0.50)

# -----------------------------------------------------------------------------
# 3. CODEX projection to Xenium cells (nearest-cell, radius-clipped)
# -----------------------------------------------------------------------------
# Match biological_verification.R: k=1 NN in shared pixel frame, then clip.
if (!requireNamespace("RANN", quietly = TRUE))
  stop("[NC] RANN required for CODEX projection.")
codex$orig_row <- seq_len(nrow(codex))
in_roi <- codex$x_um >= roi$x_pxl_min & codex$x_um <= roi$x_pxl_max &
  codex$y_um >= roi$y_pxl_min & codex$y_um <= roi$y_pxl_max
codex <- codex[in_roi, , drop = FALSE]
message(sprintf("[NC] CODEX cells in ROI: %d", nrow(codex)))
message(sprintf("[NC] Projecting %d CODEX cells onto %d Xenium cells (radius %.1f px) ...",
                nrow(codex), nrow(coords_qc), NN_RADIUS_PX))
nn <- RANN::nn2(coords_qc, query = as.matrix(codex[, c("x_um", "y_um")]),
                k = 1L)
keep <- nn$nn.dists[, 1] <= NN_RADIUS_PX
codex$cell_idx  <- ifelse(keep, nn$nn.idx[, 1], NA_integer_)
codex$hssc_cert <- ifelse(keep, hssc[nn$nn.idx[, 1]], NA_integer_)
codex$bs_label  <- ifelse(keep, bs[nn$nn.idx[, 1]],   NA_integer_)
codex <- codex[!is.na(codex$cell_idx), , drop = FALSE]
message(sprintf("[NC]   -> %d CODEX cells assigned to Xenium cells", nrow(codex)))

# -----------------------------------------------------------------------------
# 4. Save helper
# -----------------------------------------------------------------------------
save_pdf <- function(p, name, w_mm, h_mm) {
  out <- file.path(OUT_DIR, name)
  ggsave(out, p,
         width = w_mm, height = h_mm, units = "mm",
         device = "pdf", limitsize = FALSE)
  source_data <- attr(p, "source_data", exact = TRUE)
  if (!is.null(source_data)) {
    source_out <- sub("\\.pdf$", "_source.rds", out)
    saveRDS(source_data, source_out)
    message(sprintf("[NC] wrote %s", source_out))
  }
  message(sprintf("[NC] wrote %s (%.0fx%.1f mm)", out, w_mm, h_mm))
}

# -----------------------------------------------------------------------------
# 5. Panel renderers
# -----------------------------------------------------------------------------
.hssc_adjusted_p <- function(raw_p, n_v, n_total) {
  if (length(raw_p) != 1L || length(n_v) != 1L || length(n_total) != 1L)
    return(NA_real_)
  if (is.na(raw_p) || is.na(n_v) || n_v <= 1L || is.na(n_total) || n_total <= 1L)
    return(NA_real_)
  min(1, (as.numeric(n_total) - 1) / (as.numeric(n_v) - 1) * as.numeric(raw_p))
}

.banksy_group_colour <- function(bs_ids, banksy_pal) {
  bs_chr <- as.character(bs_ids)
  cols <- unname(banksy_pal[bs_chr])
  cols <- cols[!is.na(cols) & nzchar(cols)]
  if (length(cols) == 0L)
    return("#808080")
  rgb <- grDevices::col2rgb(cols) / 255
  m <- rowMeans(rgb)
  grDevices::rgb(m[1], m[2], m[3])
}

.hssc_domain_split_groups <- function(core, bs, focal_dom) {
  cr <- core$hssc$certified_regions
  ot <- core$hssc$observed_tree
  nt <- core$hssc$node_table
  if (is.null(nt))
    stop("[NC] HSSC node table unavailable for split-group panel")
  if (is.null(cr) || is.null(ot)) {
    spec <- REFINEMENT_SPECS[[as.character(focal_dom)]]
    if (is.null(spec))
      stop(sprintf("[NC] no exported refinement specification for D%d", focal_dom))
    row <- nt[nt$node_id == spec$node_id, , drop = FALSE]
    if (nrow(row) != 1L)
      stop(sprintf("[NC] node %d not found in node_table", spec$node_id))
    raw_p <- as.numeric(row$raw_p)
    return(list(
      node_id = spec$node_id,
      group_a = spec$group_a,
      group_b = spec$group_b,
      raw_p = raw_p,
      p_adj = .hssc_adjusted_p(raw_p, row$n_v, nrow(core$coords_qc))
    ))
  }
  if (focal_dom < 1L || focal_dom > length(cr))
    stop(sprintf("[NC] invalid focal domain D%d", focal_dom))
  node_id <- cr[[focal_dom]]$node_id
  if (!is.null(SPLIT_PARENTS[[as.character(focal_dom)]]))
    node_id <- SPLIT_PARENTS[[as.character(focal_dom)]]$node_id
  row <- nt[nt$node_id == node_id, , drop = FALSE]
  if (nrow(row) != 1L)
    stop(sprintf("[NC] node %d not found in node_table", node_id))
  left_id  <- row$left_child_id
  right_id <- row$right_child_id
  bs_left  <- sort(unique(as.integer(bs[ot$spot_indices[[left_id]]])))
  bs_right <- sort(unique(as.integer(bs[ot$spot_indices[[right_id]]])))
  n_total  <- nrow(core$coords_qc)
  raw_p    <- as.numeric(row$raw_p)
  p_adj    <- .hssc_adjusted_p(raw_p, row$n_v, n_total)
  list(
    node_id  = node_id,
    group_a  = bs_left,
    group_b  = bs_right,
    raw_p    = raw_p,
    p_adj    = p_adj
  )
}

.panel_regions_refined <- function(core, focal_dom) {
  split <- .hssc_domain_split_groups(core, bs, focal_dom)
  children <- c(split$group_a, split$group_b)
  children <- unique(as.integer(children))
  use_per_bs <- TRUE   # v3: one colour per candidate domain, as in main panel b (v2: groups when > 2 candidates)

  if (use_per_bs) {
    child_chr <- as.character(children)
    child_lab <- child_chr
    bs_to_category <- function(b) {
      as.character(as.integer(b))
    }
  } else {
    lab_a <- sprintf("Group A (%s)", paste(split$group_a, collapse = "+"))
    lab_b <- sprintf("Group B (%s)", paste(split$group_b, collapse = "+"))
    bs_to_category <- function(b) {
      b <- as.integer(b)
      ifelse(b %in% split$group_a, lab_a,
             ifelse(b %in% split$group_b, lab_b, NA_character_))
    }
    child_lab <- NULL
  }

  dom_set <- SPLIT_PARENTS[[as.character(focal_dom)]]$domains %||% focal_dom
  in_dom <- hssc %in% dom_set
  xlim <- range(coords_qc[, 1])
  ylim <- range(-coords_qc[, 2])
  pad  <- 0.02 * max(diff(xlim), diff(ylim))
  xlim <- xlim + c(-pad, pad)
  ylim <- ylim + c(-pad, pad)
  BG_COL <- "#E8E8E8"

  lab_hssc   <- paste("SigDoTS", paste0("D", dom_set, collapse = " + "))
  lab_banksy <- if (length(dom_set) > 1L) "Retained split" else "Merged cand. domains"
  lab_codex  <- "CODEX cell context"
  panel_levels <- c(lab_hssc, lab_banksy, lab_codex)

  bg_df <- data.frame(
    x = coords_qc[, 1], y = -coords_qc[, 2],
    category = "background", layer = "bg", stringsAsFactors = FALSE)

  fg1 <- data.frame(
    x = coords_qc[in_dom, 1], y = -coords_qc[in_dom, 2],
    category = paste0("D", hssc[in_dom]), layer = "fg",
    stringsAsFactors = FALSE)

  in_child <- in_dom & as.integer(bs) %in% children
  fg2 <- data.frame(
    x = coords_qc[in_child, 1], y = -coords_qc[in_child, 2],
    category = bs_to_category(bs[in_child]), layer = "fg",
    stringsAsFactors = FALSE)

  ce <- codex[codex$hssc_cert %in% dom_set, , drop = FALSE]
  fg3 <- data.frame(
    x = ce$x_um, y = -ce$y_um,
    category = ce$cell_type, layer = "fg", stringsAsFactors = FALSE)

  build_panel <- function(label, fg) {
    rbind(cbind(panel = label, bg_df), cbind(panel = label, fg))
  }
  all_df <- rbind(
    build_panel(lab_hssc,   fg1),
    build_panel(lab_banksy, fg2),
    build_panel(lab_codex,  fg3))
  panel_labeller <- setNames(panel_levels, seq_along(panel_levels))
  all_df$panel_idx <- match(all_df$panel, panel_levels)

  ct_present <- intersect(CT_LEVELS, unique(ce$cell_type))
  if (use_per_bs) {
    banksy_breaks <- child_lab
    stopifnot(all(paste0("D", dom_set) %in% names(MAIN_DOMAIN_COLS)), all(child_chr %in% names(MAIN_CAND_COLS)))
    pal <- c(
      background = BG_COL,
      setNames(unname(MAIN_DOMAIN_COLS[paste0("D", dom_set)]), paste0("D", dom_set)),   # v3: was HSSC_PAL
      setNames(unname(MAIN_CAND_COLS[child_chr]), child_lab),                            # v3: was BANKSY_PAL
      CT_PALETTE[ct_present])
  } else {
    col_a <- .banksy_group_colour(split$group_a, BANKSY_PAL)
    col_b <- .banksy_group_colour(split$group_b, BANKSY_PAL)
    banksy_breaks <- c(lab_a, lab_b)
    pal <- c(
      background = BG_COL,
      setNames(unname(HSSC_PAL[paste0("D", dom_set)]), paste0("D", dom_set)),
      setNames(col_a, lab_a),
      setNames(col_b, lab_b),
      CT_PALETTE[ct_present])
  }
  cat_breaks <- c(paste0("D", dom_set), banksy_breaks, ct_present)
  legend_guide <- if (use_per_bs) {
    guide_legend(
      override.aes = list(size = 1.6),
      keywidth = unit(2, "mm"), keyheight = unit(2, "mm"),
      nrow = 3, byrow = TRUE)   # v3: 3 rows in every map (v2: 2 rows; D6's legend ran past the panel edge)
  } else {
    guide_legend(
      override.aes = list(size = 1.6),
      keywidth = unit(2, "mm"), keyheight = unit(2, "mm"),
      nrow = 3, byrow = TRUE)   # 21 Nov v2: horizontal rows (was ncol = 2)
  }

  all_df$category <- factor(all_df$category,
                             levels = c("background", cat_breaks))
  all_df$layer    <- factor(all_df$layer, levels = c("bg", "fg"))
  all_df <- all_df[order(all_df$panel_idx, all_df$layer, all_df$category), ]
  all_df$size_class <- ifelse(all_df$panel == lab_codex & all_df$layer == "fg",
                               "codex", "xenium")

  fmt_alpha <- function(p, decimals = 3L, alpha = 0.05) {
    out <- sprintf("%.*f", decimals, p)
    while (is.finite(p) && decimals < 6L && (as.numeric(out) < alpha) != (p < alpha)) {
      decimals <- decimals + 1L
      out <- sprintf("%.*f", decimals, p)
    }
    out
  }
  pval_lab <- if (is.finite(split$raw_p))
    sprintf("p = %s\np_adj = %s", fmt_alpha(split$raw_p), fmt_alpha(split$p_adj)) else "not tested"   # 27 Nov 2026
  pad_x <- 0.012 * diff(xlim)
  pad_y <- 0.012 * diff(ylim)
  pval_df <- data.frame(
    panel_idx = match(lab_banksy, panel_levels),
    x = xlim[2] - pad_x,
    y = ylim[2] - pad_y,
    label = pval_lab,
    stringsAsFactors = FALSE)

  p <- ggplot(all_df, aes(x = x, y = y, colour = category,
                          size = size_class)) +
    rasterise_spatial_layer(
      geom_point(data = all_df[all_df$layer == "bg", , drop = FALSE],
                 stroke = 0, shape = 16)) +
    rasterise_spatial_layer(
      geom_point(data = all_df[all_df$layer == "fg", , drop = FALSE],
                 stroke = 0, shape = 16)) +
    geom_label(data = pval_df, aes(x = x, y = y, label = label),
               inherit.aes = FALSE, hjust = 1, vjust = 1,
               size = BASE_PT / ggplot2::.pt,
               colour = "black", fill = "white", alpha = 0.92,
               linewidth = 0.25, label.padding = unit(1, "mm"),
               fontface = "bold", lineheight = 0.95) +
    facet_wrap(~ panel_idx, ncol = 3,
               labeller = ggplot2::as_labeller(panel_labeller)) +
    scale_colour_manual(values = pal, breaks = cat_breaks, name = NULL,
                        guide = legend_guide) +
    scale_size_manual(values = c(xenium = 0.45, codex = 0.55),
                      guide = "none") +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
    theme_pub_spatial() +
    theme(legend.position = "bottom",
          legend.box      = "horizontal",
          legend.box.just = "center",
          panel.spacing   = unit(2, "mm"),
          strip.text      = element_text(size = BASE_PT))
  attr(p, "source_data") <- list(
    plotted_data = all_df,
    p_value_label = pval_df,
    palette = pal,
    colour_breaks = cat_breaks,
    raster_dpi = SPATIAL_RASTER_DPI,
    focal_domain = focal_dom,
    split = split
  )
  p
}

panel_regions_D5_refined <- function(core) {
  .panel_regions_refined(core, 5L)
}

panel_regions_D6_refined <- function(core) {
  .panel_regions_refined(core, 6L)
}

panel_regions <- function(focal_dom, children) {
  # Three-panel facet_wrap layout (HSSC | BANKSY children | CODEX cell types)
  # with a single combined legend below the figure.  Each panel renders the
  # full ROI as a grey bin background; on top, panel 1 highlights the focal
  # HSSC parent, panel 2 highlights its BANKSY children, and panel 3
  # overlays the projected CODEX cells (only those inside the parent
  # domain, coloured by their CODEX cell-type label) so the stacked-bar
  # composition Fig_NC_D{focal}_CODEX_composition.pdf reads as a
  # quantitative annotation of this spatial map.
  in_dom <- hssc == focal_dom
  xlim <- range(coords_qc[, 1])
  ylim <- range(-coords_qc[, 2])
  pad  <- 0.02 * max(diff(xlim), diff(ylim))
  xlim <- xlim + c(-pad, pad); ylim <- ylim + c(-pad, pad)
  BG_COL <- "#E8E8E8"

  hssc_col  <- unname(HSSC_PAL[paste0("D", focal_dom)])
  child_chr <- as.character(children)
  child_lab <- sprintf("BS%s", child_chr)

  # Facet labels.
  lab_hssc   <- sprintf("HSSC certified D%d", focal_dom)
  lab_banksy <- sprintf("BANKSY sub-splits in D%d", focal_dom)
  lab_codex  <- sprintf("CODEX cells in D%d", focal_dom)
  panel_levels <- c(lab_hssc, lab_banksy, lab_codex)

  # Shared grey-bin background.
  bg_df <- data.frame(
    x = coords_qc[, 1], y = -coords_qc[, 2],
    category = "background",
    layer    = "bg",
    stringsAsFactors = FALSE)

  # Panel 1: HSSC focal-domain highlight.
  fg1 <- data.frame(
    x = coords_qc[in_dom, 1], y = -coords_qc[in_dom, 2],
    category = paste0("D", focal_dom),
    layer    = "fg",
    stringsAsFactors = FALSE)

  # Panel 2: BANKSY child highlights inside the parent domain.
  in_child <- in_dom & as.character(bs) %in% child_chr
  fg2 <- data.frame(
    x = coords_qc[in_child, 1], y = -coords_qc[in_child, 2],
    category = sprintf("BS%s", as.character(bs[in_child])),
    layer    = "fg",
    stringsAsFactors = FALSE)

  # Panel 3: CODEX cells inside the parent domain (per-cell labels).
  ce <- codex[codex$hssc_cert == focal_dom, , drop = FALSE]
  fg3 <- data.frame(
    x = ce$x_um, y = -ce$y_um,
    category = ce$cell_type,
    layer    = "fg",
    stringsAsFactors = FALSE)

  # Combine -- one row per (panel, point) so facet_wrap knows the layout.
  build_panel <- function(label, fg) {
    rbind(cbind(panel = label, bg_df),
          cbind(panel = label, fg))
  }
  all_df <- rbind(
    build_panel(lab_hssc,   fg1),
    build_panel(lab_banksy, fg2),
    build_panel(lab_codex,  fg3))
  all_df$panel <- factor(all_df$panel, levels = panel_levels)

  # Cell types that actually appear inside the parent domain (in CT_LEVELS
  # order so the legend matches Fig_NC_*_CODEX_composition.pdf).
  ct_present <- intersect(CT_LEVELS, unique(ce$cell_type))

  # Unified colour palette covering every category drawn anywhere.
  pal <- c(
    background = BG_COL,
    setNames(hssc_col, paste0("D", focal_dom)),
    setNames(unname(BANKSY_PAL[child_chr]), child_lab),
    CT_PALETTE[ct_present])

  # Legend ordering: HSSC -> BANKSY children -> CODEX cell types.
  cat_breaks <- c(paste0("D", focal_dom), child_lab, ct_present)

  # Draw background first (underneath), then foreground points.  Within
  # each layer we want a deterministic order so colours don't jitter
  # between renders.
  all_df$category <- factor(all_df$category,
                             levels = c("background", cat_breaks))
  all_df$layer    <- factor(all_df$layer, levels = c("bg", "fg"))
  all_df <- all_df[order(all_df$panel, all_df$layer, all_df$category), ]

  # Slightly larger points for the CODEX panel -- single cells should be
  # individually legible at the same canvas width as the bin grid.
  all_df$size_class <- ifelse(all_df$panel == lab_codex & all_df$layer == "fg",
                               "codex", "xenium")

  ggplot(all_df, aes(x = x, y = y, colour = category, size = size_class)) +
    geom_point(stroke = 0, shape = 16) +
    facet_wrap(~ panel, ncol = 3) +
    scale_colour_manual(values = pal, breaks = cat_breaks, name = NULL,
                        guide = guide_legend(
                          override.aes = list(size = 1.6),
                          keywidth  = unit(2, "mm"),
                          keyheight = unit(2, "mm"),
                          nrow = 2, byrow = TRUE)) +
    scale_size_manual(values = c(xenium = 0.45, codex = 0.55),
                      guide = "none") +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
    theme_pub_spatial() +
    theme(legend.position = "bottom",
          legend.box      = "horizontal",
          legend.box.just = "center",
          panel.spacing   = unit(2, "mm"),
          strip.text      = element_text(size = BASE_PT))
}

panel_codex_composition <- function(focal_dom, children) {
  ce <- codex[codex$hssc_cert == focal_dom &
              codex$bs_label %in% children, , drop = FALSE]
  if (nrow(ce) == 0L)
    return(ggplot() + annotate("text", x = 0, y = 0,
                               label = "no CODEX cells in domain",
                               size = BASE_PT / ggplot2::.pt) +
             theme_void())
  tab <- as.data.frame(table(bs = ce$bs_label, ct = ce$cell_type),
                        stringsAsFactors = FALSE)
  tab$bs <- as.character(tab$bs)
  totals <- aggregate(Freq ~ bs, tab, sum)
  tab    <- merge(tab, totals, by = "bs", suffixes = c("", "_total"))
  tab$frac <- tab$Freq / tab$Freq_total
  ct_present <- intersect(CT_LEVELS, unique(tab$ct))
  tab <- tab[tab$ct %in% ct_present, , drop = FALSE]
  # Bottom-up stacking: reverse factor so most-abundant cell type plots
  # at the bottom of each bar (matches the top-down legend reading).
  tab$ct <- factor(tab$ct, levels = rev(ct_present))
  child_chr <- as.character(children)
  child_lab <- sprintf("%s\nBS %s",
                       LETTERS[seq_along(children)], child_chr)
  tab$bs <- factor(tab$bs, levels = child_chr, labels = child_lab)
  ggplot(tab, aes(x = bs, y = frac, fill = ct)) +
    geom_col(width = 0.7, colour = NA) +
    scale_fill_manual(values = CT_PALETTE[ct_present],
                      breaks = ct_present, drop = FALSE, name = NULL,
                      guide = guide_legend(
                        keywidth  = unit(2, "mm"),
                        keyheight = unit(2, "mm"))) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1.001)) +
    theme_pub_heatmap() +
    theme(legend.position = "right",
          legend.text = element_text(size = BASE_PT - 1L)) +
    labs(x = NULL, y = "fraction (CODEX)")
}

.refinement_group <- function(focal_dom, bs_label) {
  spec <- REFINEMENT_SPECS[[as.character(focal_dom)]]
  if (is.null(spec))
    stop(sprintf("[NC] no refinement specification for D%d", focal_dom))
  out <- rep(NA_character_, length(bs_label))
  out[bs_label %in% spec$group_a] <- spec$labels[1]
  out[bs_label %in% spec$group_b] <- spec$labels[2]
  factor(out, levels = spec$labels)
}

grouped_codex_counts <- function(focal_dom) {
  ce <- codex[codex$hssc_cert == focal_dom, , drop = FALSE]
  ce$refinement_group <- .refinement_group(focal_dom, ce$bs_label)
  ce <- ce[!is.na(ce$refinement_group), , drop = FALSE]
  if (nrow(ce) == 0L) return(NULL)
  counts <- table(
    group = ce$refinement_group,
    cell_type = factor(ce$cell_type))
  counts <- counts[, colSums(counts) > 0L, drop = FALSE]
  list(cells = ce, counts = counts)
}

panel_grouped_codex_composition <- function(focal_dom) {
  dat <- grouped_codex_counts(focal_dom)
  if (is.null(dat))
    return(ggplot() + annotate("text", x = 0, y = 0,
                               label = "no CODEX cells in refinement",
                               size = BASE_PT / ggplot2::.pt) +
             theme_void())
  tab <- as.data.frame(dat$counts, stringsAsFactors = FALSE)
  colnames(tab) <- c("group", "cell_type", "n")
  totals <- aggregate(n ~ group, tab, sum)
  tab <- merge(tab, totals, by = "group", suffixes = c("", "_total"))
  tab$frac <- tab$n / tab$n_total
  ct_present <- intersect(CT_LEVELS, unique(tab$cell_type))
  tab <- tab[tab$cell_type %in% ct_present, , drop = FALSE]
  tab$cell_type <- factor(tab$cell_type, levels = rev(ct_present))
  spec <- REFINEMENT_SPECS[[as.character(focal_dom)]]
  tab$group <- factor(tab$group, levels = spec$labels)
  write.csv(
    tab[, c("group", "cell_type", "n", "n_total", "frac")],
    file.path(OUT_DIR,
              sprintf("Fig_NC_D%d_group_CODEX_composition.csv", focal_dom)),
    row.names = FALSE)
  ggplot(tab, aes(x = group, y = frac, fill = cell_type)) +
    geom_col(width = 0.7, colour = NA) +
    scale_fill_manual(
      values = CT_PALETTE[ct_present],
      breaks = ct_present,
      drop = FALSE,
      name = NULL,
      guide = guide_legend(
        keywidth = unit(2, "mm"),
        keyheight = unit(2, "mm"))) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1.001)) +
    theme_pub_heatmap() +
    theme(
      axis.text.x = element_text(lineheight = 0.9),
      legend.position = "right",
      legend.text = element_text(size = BASE_PT - 1L)) +
    labs(x = NULL, y = "fraction (CODEX)")
}

grouped_composition_test <- function(focal_dom, B = 10000L) {
  dat <- grouped_codex_counts(focal_dom)
  if (is.null(dat) || nrow(dat$counts) < 2L || ncol(dat$counts) < 2L)
    return(NULL)
  set.seed(1L + focal_dom)
  test <- suppressWarnings(chisq.test(
    dat$counts, simulate.p.value = TRUE, B = B))
  n_total <- sum(dat$counts)
  cramers_v <- sqrt(
    unname(test$statistic) /
      (n_total * (min(nrow(dat$counts), ncol(dat$counts)) - 1L)))
  out <- data.frame(
    parent = paste0("D", focal_dom),
    comparison = paste(rownames(dat$counts), collapse = " vs "),
    n_cells = n_total,
    chisq = unname(test$statistic),
    df = (nrow(dat$counts) - 1L) * (ncol(dat$counts) - 1L),
    p_value = unname(test$p.value),
    cramers_v = cramers_v,
    stringsAsFactors = FALSE)
  write.csv(
    out,
    file.path(OUT_DIR,
              sprintf("Fig_NC_D%d_group_composition_test.csv", focal_dom)),
    row.names = FALSE)
  out
}

# -----------------------------------------------------------------------------
# Composition test: one p-value per BANKSY child vs rest-of-parent, plus an
# overall K x |CT| chi-squared on all children.  Both use Monte-Carlo
# p-values (B = 10000) so small counts (e.g. BS14 with ~60 cells in D2)
# don't blow up the asymptotic chi-squared distribution.  Effect size =
# Cramer's V = sqrt(chisq / (n * min(R-1, C-1))), reported alongside the
# p-value so a near-zero V flags "BANKSY children are compositionally
# indistinguishable from the rest of the parent" (the negative-control
# thesis) regardless of n.  BH-correction is applied within each parent.
composition_chisq_per_child <- function(focal_dom, children, B = 10000L,
                                         min_cells = 5L) {
  ce <- codex[codex$hssc_cert == focal_dom &
                codex$bs_label %in% children, , drop = FALSE]
  if (nrow(ce) == 0L) return(NULL)

  counts <- table(child = factor(ce$bs_label, levels = children),
                   cell_type = factor(ce$cell_type))
  counts <- counts[, colSums(counts) > 0L, drop = FALSE]

  # ---- Per-child test: 2 x |CT| (child_k vs parent \ child_k) ----
  per_child <- do.call(rbind, lapply(children, function(k) {
    rkey <- as.character(k)
    if (!(rkey %in% rownames(counts))) {
      return(data.frame(parent = paste0("D", focal_dom),
                        child = paste0("BS", k),
                        n_cells_child = 0L, n_cells_rest = sum(counts),
                        chisq = NA_real_, df = NA_integer_,
                        p_value = NA_real_, cramers_v = NA_real_,
                        stringsAsFactors = FALSE))
    }
    row_k    <- as.numeric(counts[rkey, , drop = TRUE])
    row_rest <- colSums(counts) - row_k
    tab2 <- rbind(child_k = row_k, rest = row_rest)
    colnames(tab2) <- colnames(counts)
    keep <- colSums(tab2) > 0L
    tab2 <- tab2[, keep, drop = FALSE]
    n_total  <- sum(tab2)
    n_child  <- sum(row_k)
    n_rest   <- sum(row_rest)
    if (n_child < min_cells || ncol(tab2) < 2L) {
      # Underpowered -- we still report n but skip the test.
      return(data.frame(parent = paste0("D", focal_dom),
                        child = paste0("BS", k),
                        n_cells_child = n_child, n_cells_rest = n_rest,
                        chisq = NA_real_, df = NA_integer_,
                        p_value = NA_real_, cramers_v = NA_real_,
                        stringsAsFactors = FALSE))
    }
    test <- suppressWarnings(chisq.test(tab2, simulate.p.value = TRUE,
                                         B = B))
    cramers_v <- sqrt(unname(test$statistic) / n_total)
    data.frame(parent = paste0("D", focal_dom),
               child = paste0("BS", k),
               n_cells_child = n_child, n_cells_rest = n_rest,
               chisq = unname(test$statistic),
               df = (nrow(tab2) - 1L) * (ncol(tab2) - 1L),
               p_value = unname(test$p.value),
               cramers_v = cramers_v,
               stringsAsFactors = FALSE)
  }))

  # BH adjustment within parent.
  if (any(!is.na(per_child$p_value)))
    per_child$bh_q <- p.adjust(per_child$p_value, method = "BH")
  else
    per_child$bh_q <- NA_real_

  # ---- Overall test: K x |CT| (any child differs?) ----
  overall_p <- NA_real_; overall_chisq <- NA_real_
  overall_df <- NA_integer_; overall_v <- NA_real_
  if (nrow(counts) >= 2L && ncol(counts) >= 2L) {
    test_all <- suppressWarnings(chisq.test(counts,
                                              simulate.p.value = TRUE,
                                              B = B))
    overall_chisq <- unname(test_all$statistic)
    overall_p     <- unname(test_all$p.value)
    overall_df    <- (nrow(counts) - 1L) * (ncol(counts) - 1L)
    overall_v     <- sqrt(overall_chisq /
                          (sum(counts) * (min(nrow(counts), ncol(counts)) - 1L)))
  }
  overall <- data.frame(parent = paste0("D", focal_dom),
                        child = "ALL",
                        n_cells_child = sum(counts), n_cells_rest = NA_integer_,
                        chisq = overall_chisq, df = overall_df,
                        p_value = overall_p, cramers_v = overall_v,
                        bh_q = NA_real_,
                        stringsAsFactors = FALSE)

  list(per_child = per_child, overall = overall, counts = counts)
}

save_composition_test <- function(test, focal_dom) {
  if (is.null(test)) return(invisible(NULL))
  out <- rbind(test$per_child, test$overall)
  csv <- file.path(OUT_DIR,
                   sprintf("Fig_NC_D%d_composition_test.csv", focal_dom))
  write.csv(out, csv, row.names = FALSE)
  message(sprintf("[NC] wrote %s", csv))
  cat(sprintf("[NC] D%d composition test (chi-squared, MC p-value):\n",
              focal_dom))
  print(format(out, digits = 3, nsmall = 0L), row.names = FALSE)
  invisible(out)
}

# Lazy load of the CODEX h5ad intensity matrix.  Cached across parent calls.
# Z-score per marker using mu / sigma on the parent pool (Fig2 G1 convention).
.codex_intensity_cache <- new.env(parent = emptyenv())
load_codex_intensity_matrix <- function() {
  if (!is.null(.codex_intensity_cache$X))
    return(list(X = .codex_intensity_cache$X,
                markers = .codex_intensity_cache$markers))
  if (!requireNamespace("reticulate", quietly = TRUE))
    stop("[NC] reticulate required to load CODEX h5ad.")
  Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
  reticulate::use_python(CELL2LOC_PY, required = TRUE)
  reticulate::py_run_string(paste(
    "def _ov_slice(adata_X, rows, cols):",
    "    import scipy.sparse as _sp",
    "    if _sp.issparse(adata_X):",
    "        X = adata_X",
    "        if rows is not None: X = X[rows, :]",
    "        if cols is not None: X = X[:, cols]",
    "        return X.toarray()",
    "    X = adata_X",
    "    if rows is not None: X = X[rows, :]",
    "    if cols is not None: X = X[:, cols]",
    "    return X",
    sep = "\n"))
  ad <- reticulate::import("anndata")
  message(sprintf("[NC] reading CODEX h5ad (%s) ...", basename(CODEX_H5AD)))
  adata <- ad$read_h5ad(CODEX_H5AD)
  var_df <- reticulate::py_to_r(adata$var)
  if ("marker" %in% colnames(var_df))
    markers <- as.character(var_df$marker)
  else if ("name" %in% colnames(var_df))
    markers <- as.character(var_df$name)
  else
    markers <- rownames(var_df)
  markers <- make.unique(markers)
  X <- reticulate::py_to_r(reticulate::py$`_ov_slice`(
    adata$X, NULL,
    reticulate::np_array(seq_along(markers) - 1L)))
  storage.mode(X) <- "double"
  colnames(X) <- markers
  message(sprintf("[NC]   -> %d cells x %d markers loaded",
                  nrow(X), ncol(X)))
  .codex_intensity_cache$X       <- X
  .codex_intensity_cache$markers <- markers
  list(X = X, markers = markers)
}

panel_codex_marker_signature <- function(focal_dom, children) {
  cx        <- load_codex_intensity_matrix()
  X_in      <- cx$X[codex$orig_row, , drop = FALSE]
  markers_x <- colnames(X_in)

  parent_sel <- codex$hssc_cert == focal_dom
  n_parent   <- sum(parent_sel, na.rm = TRUE)
  if (n_parent < 1L)
    stop(sprintf("[NC] D%d: zero CODEX cells in parent pool", focal_dom))
  message(sprintf("[NC] D%d parent pool: %d projected CODEX cells",
                  focal_dom, n_parent))
  X_par <- X_in[parent_sel, , drop = FALSE]

  mu <- colMeans(X_par, na.rm = TRUE)
  sd_vec <- apply(X_par, 2L, stats::sd, na.rm = TRUE)
  sd_vec[!is.finite(sd_vec) | sd_vec == 0] <- 1e-6

  rows <- do.call(rbind, lapply(children, function(k) {
    sel  <- parent_sel & codex$bs_label == k
    nsel <- sum(sel, na.rm = TRUE)
    message(sprintf("[NC] D%d BS %d: %d projected CODEX cells",
                    focal_dom, k, nsel))
    vals <- if (nsel == 0L)
              setNames(rep(NA_real_, length(markers_x)), markers_x)
            else
              colMeans(X_in[sel, , drop = FALSE])
    data.frame(child = k, marker = names(vals),
               mean_intensity = as.numeric(vals),
               stringsAsFactors = FALSE)
  }))
  rows$mu <- mu[rows$marker]
  rows$sd <- sd_vec[rows$marker]
  rows$z  <- (rows$mean_intensity - rows$mu) / rows$sd

  marker_levels <- sort(unique(rows$marker))
  rows$marker <- factor(rows$marker, levels = rev(marker_levels))
  child_lab <- sprintf("%s\nBS %s",
                       LETTERS[seq_along(children)], as.character(children))
  rows$child <- factor(rows$child, levels = children, labels = child_lab)

  lim <- max(abs(rows$z), na.rm = TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- 1

  ggplot(rows, aes(x = child, y = marker, fill = z)) +
    geom_tile() +
    scale_fill_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426",
                         midpoint = 0, limits = c(-lim, lim),
                         oob = scales::squish,
                         name = "z",
                         guide = guide_colorbar(barwidth  = unit(2, "mm"),
                                                barheight = unit(20, "mm"))) +
    theme_pub_heatmap() +
    labs(x = NULL, y = NULL)
}

.spatch_enrichment_rows <- function(focal_dom, children) {
  cell_mask <- hssc == focal_dom
  ct_dom    <- CT_PER_CELL[cell_mask]
  bs_dom    <- bs[cell_mask]
  ct_all    <- CT_PER_CELL[CT_PER_CELL != "Unknown"]
  global    <- prop.table(table(ct_all))
  ct_use    <- intersect(CT_LEVELS, names(global))
  rows <- do.call(rbind, lapply(children, function(k) {
    ck <- ct_dom[bs_dom == k]
    fk <- prop.table(table(factor(ck, levels = ct_use)))
    data.frame(child = k,
               cell_type = ct_use,
               log2OE = log2((as.numeric(fk) + 1e-3) /
                              (as.numeric(global[ct_use]) + 1e-3)),
               stringsAsFactors = FALSE)
  }))
  list(rows = rows, ct_use = ct_use)
}

panel_spatch_enrichment <- function(focal_dom, children) {
  if (!requireNamespace("ggtext", quietly = TRUE))
    stop("[NC] ggtext required for SPATCH enrichment panel.")
  dat <- .spatch_enrichment_rows(focal_dom, children)
  rows <- dat$rows
  ct_use <- dat$ct_use
  rows$cell_type <- factor(rows$cell_type, levels = rev(ct_use))
  child_chr <- as.character(children)
  child_lab <- sprintf("%s\nBS %s",
                       LETTERS[seq_along(children)], child_chr)
  rows$child <- factor(rows$child, levels = children, labels = child_lab)

  label_html <- sprintf(
    "<span style='color:%s;'><b>%s</b></span>",
    unname(CT_PALETTE[as.character(levels(rows$cell_type))]),
    as.character(levels(rows$cell_type)))
  names(label_html) <- as.character(levels(rows$cell_type))

  lim <- min(2, max(abs(rows$log2OE), na.rm = TRUE))
  if (!is.finite(lim) || lim <= 0) lim <- 1
  ggplot(rows, aes(x = child, y = cell_type, fill = log2OE)) +
    geom_tile() +
    scale_y_discrete(labels = label_html) +
    scale_fill_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426",
                         midpoint = 0, limits = c(-lim, lim),
                         oob = scales::squish,
                         name = "log2 O/E",
                         guide = guide_colorbar(barwidth  = unit(2, "mm"),
                                                barheight = unit(20, "mm"))) +
    theme_pub_heatmap() +
    theme(axis.text.y = ggtext::element_markdown()) +
    labs(x = NULL, y = NULL)
}

.panel_spatch_enrichment_refined <- function(focal_dom, children) {
  dat <- .spatch_enrichment_rows(focal_dom, children)
  rows <- dat$rows
  ct_use <- dat$ct_use

  child_labels <- sprintf("BS %s", children)
  rows$child <- factor(rows$child, levels = children, labels = child_labels)
  rows$cell_type <- factor(rows$cell_type, levels = ct_use)

  n_ct    <- length(ct_use)
  n_child <- length(children)
  rows$ct_idx    <- as.integer(rows$cell_type)
  rows$child_idx <- as.integer(rows$child)

  grid_df <- expand.grid(
    ct_idx = seq_len(n_ct),
    child_idx = seq_len(n_child),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)

  lim <- min(2, max(abs(rows$log2OE), na.rm = TRUE))
  if (!is.finite(lim) || lim <= 0) lim <- 1
  size_breaks <- sort(unique(c(0, 0.5, 1, 1.5, 2)))
  size_breaks <- size_breaks[size_breaks <= lim + 1e-9]
  dims <- .nc_spatch_dotmatrix_dims(n_ct, n_child)

  p <- ggplot(rows, aes(x = .data$ct_idx, y = .data$child_idx,
                        colour = .data$log2OE,
                        size = abs(.data$log2OE))) +
    geom_tile(data = grid_df,
              aes(x = .data$ct_idx, y = .data$child_idx),
              inherit.aes = FALSE, fill = NA, colour = "grey40",
              linewidth = 0.25) +
    geom_point(shape = 16) +
    scale_x_continuous(breaks = seq_len(n_ct), labels = ct_use,
                       expand = expansion(mult = 0, add = 0)) +
    scale_y_continuous(
      breaks = seq_len(n_child),
      labels = child_labels,
      trans  = "reverse",
      expand = expansion(mult = 0, add = 0)) +
    scale_colour_gradientn(colours = wes_continuous(64),
                           name = "log2 O/E",
                           limits = c(-lim, lim),
                           oob = scales::squish,
                           guide = guide_colorbar(
                             barwidth  = unit(18, "mm"),
                             barheight = unit(1.5, "mm"),
                             title.theme = element_text(size = BASE_PT),
                             label.theme = element_text(size = BASE_PT))) +
    scale_size_continuous(name = "|log2 O/E|",
                          range = c(0.5, 3.5),
                          breaks = size_breaks,
                          guide = guide_legend(
                            title.theme = element_text(size = BASE_PT),
                            label.theme = element_text(size = BASE_PT),
                            override.aes = list(colour = "grey35"),
                            nrow = 1,
                            keyheight = unit(3, "mm"),
                            keywidth = unit(3, "mm"))) +
    coord_fixed(ratio = 1,
                xlim = c(0.5, n_ct + 0.5),
                ylim = c(0.5, n_child + 0.5),
                clip = "off") +
    theme_bw(base_size = BASE_PT) +
    theme(text            = element_text(size = BASE_PT, colour = "black"),
          axis.title      = element_blank(),
          axis.text.x     = element_text(angle = 90, hjust = 1,
                                         vjust = 0.5, size = BASE_PT,
                                         colour = "black", face = "plain"),
          axis.text.y     = element_text(size = BASE_PT, colour = "black",
                                         face = "plain"),
          panel.grid      = element_blank(),
          legend.position = "bottom",
          legend.box      = "horizontal",
          legend.box.just = "center",
          legend.margin   = margin(t = 0, b = 0, l = 0, r = 0),
          legend.key.width  = unit(3, "mm"),
          legend.key.height = unit(1.5, "mm"),
          plot.margin     = margin(1, 1, 0.5, 1, "mm")) +
    labs(x = NULL, y = NULL)

  list(plot = p, width_mm = dims$width_mm, height_mm = dims$height_mm,
       n_ct = n_ct, n_child = n_child)
}

panel_spatch_enrichment_D5_refined <- function() {
  .panel_spatch_enrichment_refined(5L, D5_BS_ORDER)
}

panel_spatch_enrichment_D6_refined <- function() {
  .panel_spatch_enrichment_refined(6L, D6_BS_ORDER)
}

# -----------------------------------------------------------------------------
# 6. Render loop
# -----------------------------------------------------------------------------
if (FULL_OUTPUTS) {
  for (focal in FOCAL_DOMAINS) {
    cell_mask <- hssc == focal
    bs_in     <- bs[cell_mask]
    children  <- as.integer(names(sort(table(bs_in), decreasing = TRUE)))
    message(sprintf("[NC] D%d: %d cells, BANKSY children = %s",
                    focal, sum(cell_mask),
                    paste(children, collapse = ",")))

    p1 <- panel_regions(focal, children)
    save_pdf(p1, sprintf("Fig_NC_D%d_regions.pdf", focal), 130, 65)

    p2 <- panel_codex_composition(focal, children)
    save_pdf(p2, sprintf("Fig_NC_D%d_CODEX_composition.pdf", focal), 70, 55)

    comp_test <- composition_chisq_per_child(focal, children)
    save_composition_test(comp_test, focal)

    p3 <- panel_spatch_enrichment(focal, children)
    save_pdf(p3, sprintf("Fig_NC_D%d_SPATCH_enrichment.pdf", focal), 70, 65)

    p4 <- panel_codex_marker_signature(focal, children)
    save_pdf(p4, sprintf("Fig_NC_D%d_marker_signature.pdf", focal), 55, 75)
  }
}

# 21 Nov 2026: refined region map (h style) and refined SPATCH enrichment (i style) for every merged domain.
REFINED_BS_ORDER <- list(`5` = D5_BS_ORDER, `6` = D6_BS_ORDER, `7` = D7_BS_ORDER, `8` = D8_BS_ORDER)
for (fd in FOCAL_DOMAINS) {
  sp_info <- .hssc_domain_split_groups(core, bs, fd)
  children_fd <- REFINED_BS_ORDER[[as.character(fd)]]
  in_fd <- sort(unique(as.integer(bs[hssc == fd])))
  if (!setequal(in_fd, children_fd))
    stop(sprintf("[NC] D%d candidates are %s, expected %s", fd, paste(in_fd, collapse = ","),
                 paste(children_fd, collapse = ",")))
  message(sprintf("[NC] D%d: node %d, group A = %s, group B = %s, p = %.4g, p_adj = %.4g", fd, sp_info$node_id,
                  paste(sp_info$group_a, collapse = "+"), paste(sp_info$group_b, collapse = "+"),
                  sp_info$raw_p, sp_info$p_adj))
  save_pdf(.panel_regions_refined(core, fd), sprintf("Fig_NC_D%d_regions_refined.pdf", fd), 90, 65)
  sp <- .panel_spatch_enrichment_refined(fd, children_fd)
  save_pdf(sp$plot, sprintf("Fig_NC_D%d_SPATCH_enrichment_refined.pdf", fd), sp$width_mm, sp$height_mm)
}

message("[NC] done. Outputs in: ", OUT_DIR)
