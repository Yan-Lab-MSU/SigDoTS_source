# 20260625_v0.2.4_VisiumHD_OV_MakeFigure1.R
# Build Figure 1 panels as INDIVIDUAL PDFs (one per panel) for the
# spaSigClust v0.2.4 OV Visium HD 8 um demonstration.  The user composes
# the final layout downstream; this script only produces uniformly-themed
# Nature-biotech-quality panels named by content.
#
# Panels (each its own PDF)
# -------------------------
#   A  H&E cropped to the tissue extent (square) with the analysis ROI
#      marked in red.
#   A2 H&E zoom-in around the analysis ROI, styled and sized like panel A.
#   B  BANKSY K=15 oversegmentation map inside the ROI.
#   C  HSSC certified domain map.
#   D  HSSC hierarchical-testing tree with per-node p-values.
#   E  scSHC certified-domain map (sanity-check baseline).
#   F  scSHC dendrogram (sanity-check baseline tree).
#   G1 CODEX marker-intensity heatmap (markers x certified domains).
#   G2 CODEX cell-label composition stacked bar (composition per domain).
#   G3 CODEX cell-type spatial scatter restricted to the ROI bbox.
#   G4 CODEX domain-marker lollipop (fold-change vs other domains).
#   G5 CODEX spatial protein abundance maps (six facets, ROI bbox).
#   H  SPATCH per-bin cell-type log2 O/E enrichment per certified domain.
#   I  Marker / signature heatmap (faceted by marker group).
#   J  SPATCH per-bin transcriptomic cell-type spatial scatter (sister to G3
#      but using the Visium HD bin h5ad obs$annotation, not CODEX).
#
# Inputs
# ------
#   results/<date>_spaSigClustHC_VisiumHD_OV_v0.2.4_SpatialSHC_ROI_BANKSY_K=*/
#     ov_visiumhd_results.rds            (A-F)
#   data/spatch/ov_hd_ffpe/visium_hd/HE.tif (A, optional)
#   results/{DATE_CODE}_v0.2.4_VisiumHD_OV_biological_verification/
#     81_CODEX/codex_marker_intensity_long.csv   (G1)
#     81_CODEX/codex_composition_by_domain.csv   (G2)
#     81_CODEX/codex_celltype_spatial.csv        (G3)
#     data/.../adata_codex.h5ad                  (G5, lazy load)
#     82_scRNAseq/F1_celltype_heatmap.csv        (H)
#     82_scRNAseq/per_bin_annotation.csv         (J)
#     83_marker/marker_by_domain_long.csv        (I)
#
# Outputs
# -------
#   <fig-dir>/Fig1_A_HE_tissue_with_ROI.pdf
#   <fig-dir>/Fig1_A2_HE_ROI_zoom.pdf
#   <fig-dir>/Fig1_B_BANKSY_K15.pdf
#   <fig-dir>/Fig1_C_HSSC_certified.pdf
#   <fig-dir>/Fig1_D_HSSC_tree.pdf
#   <fig-dir>/Fig1_E_scSHC_certified.pdf
#   <fig-dir>/Fig1_F_scSHC_tree.pdf
#   <fig-dir>/Fig1_G1_CODEX_marker_heatmap.pdf
#   <fig-dir>/Fig1_G2_CODEX_composition_stackedbar.pdf
#   <fig-dir>/Fig1_G3_CODEX_celltype_spatial.pdf
#   <fig-dir>/Fig1_G4_CODEX_lollipop.pdf
#   <fig-dir>/Fig1_G5_CODEX_spatial.pdf
#   <fig-dir>/Fig1_H_SPATCH_celltype_enrichment.pdf
#   <fig-dir>/Fig1_I_marker_signature_heatmap.pdf
#   <fig-dir>/Fig1_J_SPATCH_bin_celltype_spatial.pdf
#
# Usage
# -----
#   Rscript scripts/20260625_v0.2.4_VisiumHD_OV_MakeFigure1.R \
#       [--rds <path>] [--he <path>] [--bv-dir <path>] [--fig-dir <path>] \
#       [--panel-i-only]

suppressPackageStartupMessages({
  library(ggplot2)
  library(reshape2)
  library(grid)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

.cli_args <- commandArgs(trailingOnly = TRUE)
PANEL_I_ONLY <- "--panel-i-only" %in% .cli_args
get_arg <- function(flag, default = NULL) {
  i <- which(.cli_args == flag)
  if (length(i) == 0L) return(default)
  if (i + 1L > length(.cli_args)) return(default)
  .cli_args[i + 1L]
}

# ----------------------------------------------------------------------------
# Paths
# ----------------------------------------------------------------------------
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results")

# H&E pixel size in micrometres (bin h5ad uns["H&E resolution"] for the
# SPATCH OV sample).  Bin coords are in um; H&E pixels need scaling by
# HE_RES_UM_PER_PX to live in the same coord frame.
HE_RES_UM_PER_PX <- 0.26194

BV_ROOT_DEFAULT <- file.path(RESULTS_ROOT,
                              paste0(format(Sys.Date(), "%Y%m%d"),
                                     "_v0.2.4_VisiumHD_OV_biological_verification"))
BV_ROOT  <- get_arg("--bv-dir") %||% BV_ROOT_DEFAULT
DIR_81   <- file.path(BV_ROOT, "81_CODEX")
DIR_82   <- file.path(BV_ROOT, "82_scRNAseq")
DIR_83   <- file.path(BV_ROOT, "83_marker")
FIG_DIR  <- get_arg("--fig-dir") %||% file.path(BV_ROOT, "figure1")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

ROI_DIR  <- file.path(RESULTS_ROOT,
                      paste0(format(Sys.Date(), "%Y%m%d"), "_v0.2.4_ov_hd_ffpe"),
                      "02_roi")
HE_TIF   <- file.path(PROJECT_ROOT,
                      "data/spatch/ov_hd_ffpe/visium_hd/HE.tif")
HE_CACHE_PNG  <- file.path(ROI_DIR, "HE_thumbnail.png")
HE_CACHE_META <- file.path(ROI_DIR, "HE_thumbnail.meta.rds")
CODEX_H5AD <- file.path(PROJECT_ROOT,
  "data/spatch/ov_hd_ffpe/codex/proteome/proteome/adata_codex.h5ad")
CELL2LOC_PY <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"

CODEX_PROTEIN_MARKERS <- c(
  "Pan-Cytokeratin", "HLA-DR", "CD163", "SMA", "FOXP3", "CD34")

build_codex_protein_panels <- function() {
  list(
    list(id = "Pan-Cytokeratin", label = "Pan-Cytokeratin",
         marker = "Pan-Cytokeratin", domain = "D1",
         message = "epithelial/tumor"),
    list(id = "HLA-DR", label = "HLA-DR",
         marker = "HLA-DR", domain = "D2",
         message = "immune-associated epithelial state"),
    list(id = "CD163", label = "CD163",
         marker = "CD163", domain = "D3",
         message = "macrophage/myeloid"),
    list(id = "SMA", label = "SMA",
         marker = "SMA", domain = "D4",
         message = "stromal / fibroblast-like contractile niche"),
    list(id = "FOXP3", label = "FOXP3",
         marker = "FOXP3", domain = "D5",
         message = "immune/T-cell-rich niche"),
    list(id = "CD34", label = "CD34",
         marker = "CD34", domain = "D6",
         message = "vascular/endothelial niche")
  )
}

locate_core_rds <- function() {
  pat <- paste0(
    "^[0-9]{8}_spaSigClustHC_(VisiumHD_OV|OV_VisiumHD)_",
    "v0\\.2\\.4(\\.1)?_SpatialSHC_ROI_BANKSY_K=[0-9]+$"
  )
  cand <- list.files(RESULTS_ROOT, pattern = pat, full.names = TRUE)
  cand <- cand[order(file.info(cand)$mtime, decreasing = TRUE)]
  for (d in cand) {
    rds <- file.path(d, "ov_visiumhd_results.rds")
    if (file.exists(rds)) return(rds)
  }
  NA_character_
}

RDS_PATH <- get_arg("--rds") %||% locate_core_rds()
if (is.na(RDS_PATH) || !file.exists(RDS_PATH))
  stop("[fig1] No HSSC results RDS found. Run the core OV demo first.")
HE_PATH  <- get_arg("--he")  %||% HE_TIF

message(sprintf("[fig1] HSSC RDS: %s", RDS_PATH))
message(sprintf("[fig1] BV dir:   %s", BV_ROOT))
message(sprintf("[fig1] Fig dir:  %s", FIG_DIR))
core <- readRDS(RDS_PATH)

# ----------------------------------------------------------------------------
# Publication theme (Nature biotech: theme_bw, 7 pt, mm units)
# ----------------------------------------------------------------------------
BASE_PT <- 7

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
      plot.margin       = margin(1, 1, 1, 1, "mm")
    )
}

theme_pub_spatial <- function() {
  theme_pub_base() +
    theme(aspect.ratio = 1,
          axis.text  = element_blank(),
          axis.ticks = element_blank(),
          axis.title = element_blank())
}

theme_pub_tree <- function() {
  theme_pub_base() +
    theme(axis.text   = element_blank(),
          axis.ticks  = element_blank(),
          axis.title  = element_blank(),
          panel.border = element_blank())
}

theme_pub_heatmap <- function() {
  theme_pub_base() +
    theme(axis.text.x = element_text(angle = 0))
}

# ----------------------------------------------------------------------------
# Wes Anderson palettes
# ----------------------------------------------------------------------------
have_wes <- requireNamespace("wesanderson", quietly = TRUE)
if (!have_wes)
  warning("wesanderson not installed; falling back to hcl.colors().")

wes_continuous <- function(n = 100L, name = "Zissou1Continuous") {
  if (have_wes) {
    pal <- tryCatch(
      wesanderson::wes_palette(name, n = n, type = "continuous"),
      error = function(e) NULL)
    if (!is.null(pal)) return(as.character(pal))
  }
  viridisLite::viridis(n)
}

wes_diverging_fill <- function() {
  if (have_wes) {
    # Derived Wes scale: use the darker teal/blue-green and deep red tones
    # that sit closer to the saturated but less-bright Panel B/C palette.
    dj2 <- wesanderson::wes_palette("Darjeeling2")
    roy <- wesanderson::wes_palette("Royal1")
    list(low = as.character(dj2[2]), mid = "white", high = as.character(roy[2]))
  } else {
    list(low = "#3B4CC0", mid = "white", high = "#B40426")
  }
}

# Stitched high-contrast qualitative palette (Wes Anderson sources) for
# spatial categorical maps.  Previous Cavalcanti1 / FantasticFox1 palettes
# included near-white / pale-khaki swatches that washed out the clusters
# at small point sizes.  We deliberately drop the lightest swatch from
# each source and keep saturated tones.
.STRONG_BASE <- if (have_wes) {
  c(wesanderson::wes_palette("Darjeeling1"),     # 5 strong colors
    wesanderson::wes_palette("Darjeeling2"),     # 5
    wesanderson::wes_palette("BottleRocket2"),   # 5
    wesanderson::wes_palette("Royal1"),          # 4
    wesanderson::wes_palette("Zissou1"),         # 5
    wesanderson::wes_palette("Moonrise2"),       # 4
    wesanderson::wes_palette("GrandBudapest1"))  # 4
} else {
  grDevices::hcl.colors(20L, "Dark 3")
}
# Drop lightnesses > 0.85 (near-white) and duplicates while keeping order.
.STRONG_LUM <- vapply(.STRONG_BASE, function(col) {
  rgb <- grDevices::col2rgb(col) / 255
  max(rgb)
}, numeric(1))
STRONG_PALETTE <- unique(.STRONG_BASE[.STRONG_LUM < 0.92])

strong_discrete <- function(n) {
  pal <- STRONG_PALETTE
  if (n <= length(pal)) return(pal[seq_len(n)])
  # Interpolate when we need more colors than we have.
  grDevices::colorRampPalette(pal, space = "Lab")(n)
}

HSSC_DOMAIN_LEVELS <- paste0("D", seq_along(CODEX_PROTEIN_MARKERS))
HSSC_DOMAIN_PALETTE <- setNames(strong_discrete(length(HSSC_DOMAIN_LEVELS)),
                                HSSC_DOMAIN_LEVELS)

TREE_NODE_COLOURS <- if (have_wes) {
  cav <- wesanderson::wes_palette("Cavalcanti1")
  c(sig  = as.character(cav[2]),   # deep green = certified split
    nsig = as.character(cav[3]),   # khaki      = not significant
    leaf = "#D3DDDC")              # light grey = leaf
} else {
  c(sig = "#02401B", nsig = "#A2A475", leaf = "#D3DDDC")
}

# ----------------------------------------------------------------------------
# Semantic cell-type palette
# ----------------------------------------------------------------------------
# Each broad cell-type group gets one maximally-distinct hue.  Subtypes
# inside a group get luminance-shaded variants (most-abundant member keeps
# the base hue).  The spatial-domain panels (B BANKSY, C HSSC, E scSHC)
# inherit cluster colours from the majority SPATCH transcriptomic cell type
# so the same biological region reads as the same colour across panels
# B, C, E, G3, J.
CELLTYPE_GROUPS <- list(
  Tumor       = c("Epithelial"),
  Fibroblast  = c("Fibroblast"),
  SMC         = c("SMC"),
  Endothelial = c("Endothelial"),
  Myeloid     = c("Macrophage", "Monocyte", "DC", "Neutrophil", "Mast"),
  TCells      = c("CD4T", "CD8T", "Treg", "T"),
  BPlasma     = c("B", "Plasma"),
  NKCells     = c("NK"))

MAIN_FIG_CT_LEVELS <- c(
  "Epithelial",
  "Fibroblast",
  "Macrophage",
  "Plasma",
  "SMC",
  "Endothelial")

GROUP_BASE_HUES <- c(
  Tumor       = "#C93312",  # Wes Royal1
  Fibroblast  = "#F98400",  # Wes Darjeeling1
  SMC         = "#C27D38",  # Wes Moonrise2
  Endothelial = "#000000",  # Wes Darjeeling2 (vessels)
  Myeloid     = "#3B9AB2",  # Wes Zissou1
  TCells      = "#02401B",  # Wes Cavalcanti1
  BPlasma     = "#6A3D9A",  # custom (Wes lacks strong purples)
  NKCells     = "#EBCC2A")  # Wes Zissou1

GROUP_DISPLAY_LABELS <- c(
  Tumor       = "Tumor / epithelial",
  Fibroblast  = "Fibroblast / stromal",
  SMC         = "Vascular mural / SMC",
  Endothelial = "Endothelial",
  Myeloid     = "Myeloid",
  TCells      = "T cells",
  BPlasma     = "Plasma / B",
  NKCells     = "NK")

PANEL_I_MIN_MAX_MEAN_LOG1P <- 0.05

UNCERT_COL <- "#BDBDBD"

# Inverse lookup: cell-type label -> group name.
.CT_TO_GROUP <- unlist(lapply(names(CELLTYPE_GROUPS), function(g)
  setNames(rep(g, length(CELLTYPE_GROUPS[[g]])), CELLTYPE_GROUPS[[g]])))

# Lighten/darken a hex colour by mixing it with white/black.  We avoid
# requiring colorspace; this stays in RGB space which is close enough at
# the small shifts we use here.
.tint <- function(hex, amount = 0) {
  # amount in [-1, 1]; positive lightens (mix with white), negative darkens.
  rgb <- grDevices::col2rgb(hex) / 255
  if (amount >= 0) {
    rgb <- rgb + (1 - rgb) * amount
  } else {
    rgb <- rgb * (1 + amount)
  }
  grDevices::rgb(rgb[1], rgb[2], rgb[3])
}

# Distribute even shade offsets in [-shade_range, +shade_range] so that the
# largest member (index 1) keeps the base hue and siblings receive
# alternating +/- shifts outward.
.shade_offsets <- function(k, shade_range = 0.40) {
  if (k <= 1L) return(0)
  offsets <- seq(-shade_range, shade_range, length.out = k)
  offsets[order(abs(offsets))]
}

# Given a named integer vector (cell_type -> abundance), return a named
# character vector (cell_type -> hex) that respects the semantic groupings.
# Cell types not present in any group fall back to UNCERT_COL.
build_celltype_palette <- function(abundance_per_celltype,
                                    shade_range = 0.40) {
  cts <- names(abundance_per_celltype)
  pal <- setNames(rep(UNCERT_COL, length(cts)), cts)
  for (grp in names(CELLTYPE_GROUPS)) {
    members <- intersect(CELLTYPE_GROUPS[[grp]], cts)
    if (length(members) == 0L) next
    # Largest -> base hue; siblings get shaded.
    ord <- members[order(-abundance_per_celltype[members])]
    base_col <- GROUP_BASE_HUES[[grp]]
    offs <- .shade_offsets(length(ord), shade_range = shade_range)
    for (i in seq_along(ord))
      pal[ord[i]] <- .tint(base_col, offs[i])
  }
  pal
}

# Given a per-bin cluster label vector and a per-bin cell-type vector
# (same length, in matching bin order) plus a cell-type palette, return
# a named colour vector cluster_id -> hex.  Each cluster's colour is the
# hue of its majority cell type; clusters sharing one majority receive
# even luminance offsets so they remain visually distinguishable while
# staying inside the same semantic family.
cluster_palette_by_celltype <- function(cluster_labels, cell_type_per_bin,
                                         ct_palette,
                                         shade_range = 0.40) {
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

# ----------------------------------------------------------------------------
# Per-panel PDF dimensions (mm)
# ----------------------------------------------------------------------------
FIG_W_G45_MM     <- 180 * 2 / 3
G45_FACET_NCOL   <- 6L
G45_LEGEND_SCALE <- FIG_W_G45_MM / 180
G5_CODEX_RASTER_DPI <- 400

.g45_row_height_mm <- function(fig_width_mm,
                               ncol = G45_FACET_NCOL,
                               side_margin_mm = 8,
                               strip_mm = 4,
                               bottom_mm = 3,
                               legend_mm = 0) {
  spacing_mm <- 1.5 * G45_LEGEND_SCALE
  panel_mm <- (fig_width_mm - side_margin_mm - (ncol - 1L) * spacing_mm) / ncol
  round(panel_mm + strip_mm + bottom_mm + legend_mm + 2, 1)
}

PANEL_G4_DIMS <- c(
  FIG_W_G45_MM,
  .g45_row_height_mm(FIG_W_G45_MM,
                     side_margin_mm = 14,
                     bottom_mm = 4))
PANEL_G5_DIMS <- c(
  FIG_W_G45_MM,
  .g45_row_height_mm(FIG_W_G45_MM,
                     side_margin_mm = 6,
                     bottom_mm = 2,
                     legend_mm = 6 * G45_LEGEND_SCALE))

PANEL_DIMS <- list(
  A  = c(60,  60),
  A2 = c(60,  60),
  B  = c(80,  60),
  C  = c(80,  60),
  D  = c(90,  65),
  E  = c(80,  60),
  F  = c(60,  65),
  G1 = c(75,  60),
  G2 = c(95,  50),
  G3 = c(80,  60),
  G4 = PANEL_G4_DIMS,
  G5 = PANEL_G5_DIMS,
  H  = c(85,  65),
  H2 = c(90,  60),
  I  = c(120, 55),
  J  = c(80,  60)
)

save_panel <- function(p, key) {
  dims <- PANEL_DIMS[[key]]
  if (is.null(dims))
    stop(sprintf("[fig1] no PANEL_DIMS entry for %s", key))
  fname <- list(
    A  = "Fig1_A_HE_tissue_with_ROI.pdf",
    A2 = "Fig1_A2_HE_ROI_zoom.pdf",
    B  = "Fig1_B_BANKSY_K15.pdf",
    C  = "Fig1_C_HSSC_certified.pdf",
    D  = "Fig1_D_HSSC_tree.pdf",
    E  = "Fig1_E_scSHC_certified.pdf",
    F  = "Fig1_F_scSHC_tree.pdf",
    G1 = "Fig1_G1_CODEX_marker_heatmap.pdf",
    G2 = "Fig1_G2_CODEX_composition_stackedbar.pdf",
    G3 = "Fig1_G3_CODEX_celltype_spatial.pdf",
    G4 = "Fig1_G4_CODEX_lollipop.pdf",
    G5 = "Fig1_G5_CODEX_spatial.pdf",
    H  = "Fig1_H_SPATCH_celltype_enrichment.pdf",
    H2 = "Fig1_H2_SPATCH_celltype_enrichment.pdf",
    I  = "Fig1_I_marker_signature_heatmap.pdf",
    J  = "Fig1_J_SPATCH_bin_celltype_spatial.pdf"
  )[[key]]
  out <- file.path(FIG_DIR, fname)
  ggsave(out, p,
         width  = dims[1],
         height = dims[2],
         units  = "mm",
         device = "pdf",
         limitsize = FALSE)
  source_data <- attr(p, "source_data", exact = TRUE)
  if (!is.null(source_data)) {
    source_out <- sub("\\.pdf$", "_source.rds", out)
    saveRDS(source_data, source_out)
    message(sprintf("[fig1] wrote %s", source_out))
  }
  message(sprintf("[fig1] wrote %s (%.1fx%.1f mm)", out, dims[1], dims[2]))
}

# ----------------------------------------------------------------------------
# H&E thumbnail helper (cached)
# ----------------------------------------------------------------------------
# Override ImageMagick policy limits for the multi-GB SPATCH OV TIFF (set
# BEFORE the magick R wrapper loads its DSO).
.MAGICK_DIR <- file.path(tempdir(), "imagemagick_override")
dir.create(.MAGICK_DIR, recursive = TRUE, showWarnings = FALSE)
.MAGICK_POLICY <- file.path(.MAGICK_DIR, "policy.xml")
writeLines(c(
  '<?xml version="1.0" encoding="UTF-8"?>',
  '<!DOCTYPE policymap [',
  '  <!ELEMENT policymap (policy)*>',
  '  <!ELEMENT policy EMPTY>',
  '  <!ATTLIST policy domain CDATA #IMPLIED>',
  '  <!ATTLIST policy name CDATA #IMPLIED>',
  '  <!ATTLIST policy value CDATA #IMPLIED>',
  ']>',
  '<policymap>',
  '  <policy domain="resource" name="width"  value="500KP"/>',
  '  <policy domain="resource" name="height" value="500KP"/>',
  '  <policy domain="resource" name="area"   value="100GP"/>',
  '  <policy domain="resource" name="memory" value="32GiB"/>',
  '  <policy domain="resource" name="map"    value="64GiB"/>',
  '  <policy domain="resource" name="disk"   value="128GiB"/>',
  '</policymap>'
), .MAGICK_POLICY)
Sys.setenv(MAGICK_CONFIGURE_PATH = .MAGICK_DIR)

get_he_thumbnail <- function(he_path = HE_PATH,
                              cache_png  = HE_CACHE_PNG,
                              cache_meta = HE_CACHE_META,
                              max_width  = 2400L) {
  have_magick <- requireNamespace("magick", quietly = TRUE)
  if (!have_magick) {
    message("[fig1] magick not installed; panel A will use bin scatter only.")
    return(NULL)
  }
  if (file.exists(cache_png) && file.exists(cache_meta)) {
    img  <- magick::image_read(cache_png)
    meta <- readRDS(cache_meta)
    return(list(img = img, orig_w = meta$orig_w, orig_h = meta$orig_h))
  }
  if (!file.exists(he_path)) {
    message(sprintf("[fig1] H&E not found at %s; panel A will fall back.",
                    he_path))
    return(NULL)
  }
  message(sprintf("[fig1] downsampling H&E (%s) -> %s",
                  basename(he_path), basename(cache_png)))
  dir.create(dirname(cache_png), recursive = TRUE, showWarnings = FALSE)
  full <- tryCatch(magick::image_read(he_path),
                   error = function(e) {
                     message("[fig1] magick::image_read failed: ",
                             conditionMessage(e))
                     NULL
                   })
  if (is.null(full)) return(NULL)
  info <- magick::image_info(full)
  thumb <- magick::image_resize(full, sprintf("%dx", max_width))
  magick::image_write(thumb, cache_png, format = "png")
  saveRDS(list(orig_w = as.integer(info$width[1]),
               orig_h = as.integer(info$height[1])),
          cache_meta)
  list(img = thumb,
       orig_w = as.integer(info$width[1]),
       orig_h = as.integer(info$height[1]))
}

# ----------------------------------------------------------------------------
# Placeholder renderer for missing inputs
# ----------------------------------------------------------------------------
placeholder_panel <- function(msg) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = msg,
             size = BASE_PT / ggplot2::.pt, colour = "grey40") +
    coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1), expand = FALSE) +
    theme_pub_base() +
    theme(panel.border = element_rect(fill = NA, colour = "grey80",
                                      linewidth = 0.3),
          axis.text   = element_blank(),
          axis.ticks  = element_blank(),
          axis.title  = element_blank())
}

# ============================================================================
# Panel A / A2 -- H&E tissue view and ROI zoom-in
# ============================================================================
# Panel A shows the H&E sub-image that contains the measured 8 um bins
# (tissue bounding box in bin-coord space), with the analysis ROI marked in
# red.  Panel A2 keeps the same style and 60 mm square size, but shows only
# the H&E region inside the ROI.
.square_limits <- function(x_range, y_range, padding_fraction = 0) {
  side <- max(diff(x_range), diff(y_range))
  side <- side * (1 + 2 * padding_fraction)
  cx <- mean(x_range)
  cy <- mean(y_range)
  list(xlim = c(cx - 0.5 * side, cx + 0.5 * side),
       ylim = c(cy - 0.5 * side, cy + 0.5 * side))
}

panel_A_tissue_limits <- function(core) {
  roi <- core$roi
  tx <- roi$tissue_x_range %||% range(core$coords[, 1])
  ty <- roi$tissue_y_range %||% range(core$coords[, 2])
  .square_limits(tx, ty)
}

panel_A_roi_zoom_limits <- function(core) {
  roi <- core$roi
  list(xlim = c(roi$x_pxl_min, roi$x_pxl_max),
       ylim = c(roi$y_pxl_min, roi$y_pxl_max))
}

he_crop_metadata <- function(he, xlim, ylim) {
  if (is.null(he)) return(NULL)
  thumb_info <- magick::image_info(he$img)
  thumb_w <- thumb_info$width[1]
  thumb_h <- thumb_info$height[1]
  px_per_um_thumb <- (thumb_w / he$orig_w) / HE_RES_UM_PER_PX
  crop_w  <- (xlim[2] - xlim[1]) * px_per_um_thumb
  crop_h  <- (ylim[2] - ylim[1]) * px_per_um_thumb
  crop_x  <- xlim[1] * px_per_um_thumb
  crop_y  <- ylim[1] * px_per_um_thumb
  # Clamp crop window to thumbnail bounds.
  crop_x <- max(0, min(crop_x, thumb_w - 1))
  crop_y <- max(0, min(crop_y, thumb_h - 1))
  crop_w <- max(1, min(crop_w, thumb_w - crop_x))
  crop_h <- max(1, min(crop_h, thumb_h - crop_y))
  crop_geom <- sprintf("%dx%d+%d+%d",
                       round(crop_w), round(crop_h),
                       round(crop_x), round(crop_y))
  list(thumb_w = thumb_w,
       thumb_h = thumb_h,
       orig_w = he$orig_w,
       orig_h = he$orig_h,
       px_per_um_thumb = px_per_um_thumb,
       crop_x = crop_x,
       crop_y = crop_y,
       crop_w = crop_w,
       crop_h = crop_h,
       crop_geom = crop_geom)
}

panel_A_he_view <- function(core, he, limits, source_label,
                            show_roi_rect = TRUE) {
  roi <- core$roi
  xlim <- limits$xlim
  ylim <- limits$ylim
  source_data <- list(
    panel = source_label,
    he_path = HE_PATH,
    he_resolution_um_per_px = HE_RES_UM_PER_PX,
    roi = roi,
    xlim_um = xlim,
    ylim_um = ylim,
    show_roi_rect = show_roi_rect,
    y_axis_is_flipped = TRUE
  )
  if (!is.null(he)) {
    crop_meta <- he_crop_metadata(he, xlim, ylim)
    crop_img <- magick::image_crop(he$img, crop_meta$crop_geom)
    rgb <- grDevices::as.raster(crop_img)
    source_data$he_thumbnail_cache <- HE_CACHE_PNG
    source_data$he_crop_metadata <- crop_meta
    # rgb is in [-ylim, -xlim] image-style (origin top-left), so we flip y.
    p <- ggplot() +
      annotation_custom(grid::rasterGrob(rgb, interpolate = TRUE),
                        xmin = xlim[1], xmax = xlim[2],
                        ymin = -ylim[2], ymax = -ylim[1])
    if (show_roi_rect) {
      p <- p +
        annotate("rect",
                 xmin = roi$x_pxl_min, xmax = roi$x_pxl_max,
                 ymin = -roi$y_pxl_max, ymax = -roi$y_pxl_min,
                 fill = NA, colour = "#C93312", linewidth = 0.7)
    }
    p <- p +
      coord_cartesian(xlim = xlim, ylim = c(-ylim[2], -ylim[1]),
                      expand = FALSE) +
      theme_pub_spatial()
    attr(p, "source_data") <- source_data
    return(p)
  }
  # Fallback: tissue-bin scatter cropped to tissue bbox.
  coords_all <- core$coords
  df <- data.frame(x = coords_all[, 1], y = -coords_all[, 2])
  source_data$fallback_coords <- df
  p <- ggplot(df, aes(x = x, y = y)) +
    geom_point(size = 0.10, stroke = 0, shape = 16, colour = "#446455")
  if (show_roi_rect) {
    p <- p +
      annotate("rect",
               xmin = roi$x_pxl_min, xmax = roi$x_pxl_max,
               ymin = -roi$y_pxl_max, ymax = -roi$y_pxl_min,
               fill = NA, colour = "#C93312", linewidth = 0.7)
  }
  p <- p +
    coord_cartesian(xlim = xlim, ylim = c(-ylim[2], -ylim[1]),
                    expand = FALSE) +
    theme_pub_spatial()
  attr(p, "source_data") <- source_data
  p
}

panel_A <- function(core, he) {
  panel_A_he_view(core, he, panel_A_tissue_limits(core), "Fig1_A")
}

panel_A2 <- function(core, he) {
  panel_A_he_view(core, he, panel_A_roi_zoom_limits(core), "Fig1_A2",
                  show_roi_rect = FALSE)
}

# ----------------------------------------------------------------------------
# Per-bin SPATCH cell-type lookup (used by Panels B / C / E)
# ----------------------------------------------------------------------------
load_ct_per_bin <- function(core) {
  csv <- file.path(DIR_82, "per_bin_annotation.csv")
  if (!file.exists(csv)) return(NULL)
  pb <- read.csv(csv, stringsAsFactors = FALSE)
  m  <- match(core$bin_index$bin_idx_in_h5ad, pb$bin_idx_in_h5ad)
  out <- pb$cell_type[m]
  out[is.na(out)] <- "Unknown"
  out
}

# Order a set of cluster labels so the legend reads as semantic groups:
# clusters majoring on Tumor first, then Fibroblast, then SMC, etc.; within
# each majority cell type sort by cluster size (largest first).
order_clusters_by_celltype <- function(cluster_labels, ct_per_bin) {
  cluster_labels <- as.character(cluster_labels)
  ct_per_bin     <- as.character(ct_per_bin)
  tab <- table(cluster = cluster_labels, ct = ct_per_bin, useNA = "no")
  if (length(dim(tab)) < 2L) return(unique(cluster_labels))
  size   <- rowSums(tab)
  maj_ct <- colnames(tab)[max.col(tab, ties.method = "first")]
  ct_order <- unlist(CELLTYPE_GROUPS, use.names = FALSE)
  ord_ct <- match(maj_ct, ct_order, nomatch = length(ct_order) + 1L)
  df <- data.frame(cluster = rownames(tab), size = size, ord_ct = ord_ct,
                   stringsAsFactors = FALSE)
  df$cluster[order(df$ord_ct, -df$size)]
}

# ============================================================================
# Panel B -- BANKSY oversegmentation (coloured by majority SPATCH cell type)
# ============================================================================
panel_B <- function(core, ct_per_bin, ct_palette) {
  coords <- core$coords_qc
  bs     <- as.character(as.integer(core$bs_labels))
  pal_named <- cluster_palette_by_celltype(bs, ct_per_bin, ct_palette,
                                            shade_range = 0.50)
  lvl <- order_clusters_by_celltype(bs, ct_per_bin)
  pal_named <- pal_named[lvl]
  df <- data.frame(x = coords[, 1], y = -coords[, 2],
                   label = factor(bs, levels = lvl))
  ggplot(df, aes(x = x, y = y, colour = label)) +
    geom_point(size = 0.55, stroke = 0, shape = 16, alpha = 1) +
    scale_colour_manual(values = pal_named, name = NULL,
                        guide = guide_legend(
                          override.aes = list(size = 1.6),
                          ncol = 2,
                          keywidth  = unit(2, "mm"),
                          keyheight = unit(2, "mm"))) +
    coord_cartesian(clip = "off") +
    theme_pub_spatial() +
    theme(legend.position = "right",
          legend.text = element_text(size = BASE_PT - 1L))
}

# ============================================================================
# Panel C -- HSSC certified domains (coloured by majority SPATCH cell type)
# ============================================================================
hssc_domain_palette_for_panel_C <- function(core, ct_per_bin, ct_palette) {
  cert   <- as.integer(core$hssc_cert)
  has_uncert <- any(cert == 0L)
  dom_lab <- ifelse(cert > 0L, paste0("D", cert), "uncert")
  in_cert <- cert > 0L
  pal_named <- cluster_palette_by_celltype(
    cluster_labels    = dom_lab[in_cert],
    cell_type_per_bin = ct_per_bin[in_cert],
    ct_palette        = ct_palette,
    shade_range       = 0.40)
  lvl <- order_clusters_by_celltype(dom_lab[in_cert],
                                     ct_per_bin[in_cert])
  if (has_uncert) {
    pal_named <- c(pal_named, uncert = UNCERT_COL)
    lvl <- c(lvl, "uncert")
  }
  pal_named[lvl]
}

panel_C <- function(core, ct_per_bin, ct_palette) {
  coords <- core$coords_qc
  cert   <- as.integer(core$hssc_cert)
  dom_lab <- ifelse(cert > 0L, paste0("D", cert), "uncert")
  pal_named <- hssc_domain_palette_for_panel_C(core, ct_per_bin, ct_palette)
  lvl <- names(pal_named)
  df <- data.frame(x = coords[, 1], y = -coords[, 2],
                   domain = factor(dom_lab, levels = lvl))
  ggplot(df, aes(x = x, y = y, colour = domain)) +
    geom_point(size = 0.55, stroke = 0, shape = 16, alpha = 1) +
    scale_colour_manual(values = pal_named, name = NULL,
                        guide = guide_legend(
                          override.aes = list(size = 1.6),
                          ncol = 1,
                          keywidth  = unit(2, "mm"),
                          keyheight = unit(2, "mm"))) +
    coord_cartesian(clip = "off") +
    theme_pub_spatial() +
    theme(legend.position = "right")
}

# ============================================================================
# Panel D -- HSSC tree + p-values
# ============================================================================
panel_D <- function(core) {
  observed_tree <- core$hssc$observed_tree
  node_table    <- core$hssc$node_table
  if (is.null(observed_tree))
    return(placeholder_panel("HSSC tree unavailable"))

  nt <- observed_tree$node_table
  internal <- nt[!nt$is_leaf, , drop = FALSE]
  edges <- rbind(
    data.frame(from = as.character(internal$node_id),
               to   = as.character(internal$left_child_id)),
    data.frame(from = as.character(internal$node_id),
               to   = as.character(internal$right_child_id))
  )
  p_map   <- setNames(node_table$raw_p,       node_table$node_id)
  sig_map <- setNames(node_table$significant, node_table$node_id)
  nodes <- data.frame(
    name    = as.character(nt$node_id),
    is_leaf = nt$is_leaf,
    raw_p   = unname(p_map[as.character(nt$node_id)]),
    sig     = unname(sig_map[as.character(nt$node_id)]),
    stringsAsFactors = FALSE
  )
  nodes$status <- ifelse(nodes$is_leaf, "leaf",
                  ifelse(!is.na(nodes$sig) & nodes$sig, "sig", "nsig"))
  nodes$label  <- ifelse(
    nodes$is_leaf, nodes$name,
    ifelse(is.na(nodes$raw_p), nodes$name,
           sprintf("%s\np=%.3f", nodes$name, nodes$raw_p)))

  if (!requireNamespace("ggraph", quietly = TRUE) ||
      !requireNamespace("igraph", quietly = TRUE))
    return(placeholder_panel("install ggraph + igraph"))

  g <- igraph::graph_from_data_frame(d = edges, vertices = nodes,
                                      directed = TRUE)
  ggraph::ggraph(g, layout = "tree") +
    ggraph::geom_edge_diagonal(edge_width = 0.3, colour = "grey50") +
    ggraph::geom_node_point(aes(fill = status),
                            shape = 21, size = 3.5, stroke = 0.3,
                            colour = "grey20") +
    ggraph::geom_node_text(aes(label = label),
                           size = (BASE_PT - 1L) / ggplot2::.pt,
                           lineheight = 0.85, colour = "grey10") +
    scale_fill_manual(values = TREE_NODE_COLOURS,
                      breaks = c("sig", "nsig", "leaf"),
                      labels = c("certified split",
                                 "not significant",
                                 "leaf"),
                      name = NULL, drop = FALSE) +
    coord_cartesian(clip = "off") +
    theme_pub_tree() +
    theme(legend.position = "bottom")
}

# ============================================================================
# Panel E -- scSHC certified domains (coloured by majority SPATCH cell type)
# ============================================================================
panel_E <- function(core, ct_per_bin, ct_palette) {
  coords <- core$coords_qc
  cert <- core$sc_cert %||% core$sc$certified
  if (is.null(cert))
    return(placeholder_panel("scSHC unavailable"))
  cert <- as.character(cert)
  pal_named <- cluster_palette_by_celltype(
    cluster_labels    = cert,
    cell_type_per_bin = ct_per_bin,
    ct_palette        = ct_palette,
    shade_range       = 0.45)
  lvl <- order_clusters_by_celltype(cert, ct_per_bin)
  pal_named <- pal_named[lvl]
  df <- data.frame(x = coords[, 1], y = -coords[, 2],
                   domain = factor(cert, levels = lvl))
  ggplot(df, aes(x = x, y = y, colour = domain)) +
    geom_point(size = 0.55, stroke = 0, shape = 16, alpha = 1) +
    scale_colour_manual(values = pal_named, name = NULL,
                        guide = guide_legend(
                          override.aes = list(size = 1.6),
                          ncol = 1,
                          keywidth  = unit(2, "mm"),
                          keyheight = unit(2, "mm"))) +
    coord_cartesian(clip = "off") +
    theme_pub_spatial() +
    theme(legend.position = "right")
}

# ============================================================================
# Panel F -- scSHC tree
# ============================================================================
build_scshc_graph <- function(tree) {
  nodes_list <- list()
  edges_list <- list()
  counter <- 0L
  traverse <- function(node, parent_id = NA) {
    counter <<- counter + 1L; my_id <- counter
    is_leaf <- isTRUE(node$isLeaf) ||
               (is.null(node$children) || length(node$children) == 0L)
    nodes_list[[my_id]] <<- list(id = my_id,
                                  name = as.character(node$name %||% my_id),
                                  is_leaf = is_leaf)
    if (!is.na(parent_id))
      edges_list[[length(edges_list) + 1L]] <<- c(parent_id, my_id)
    if (!is_leaf)
      for (ch in node$children) traverse(ch, my_id)
  }
  traverse(tree)
  nodes <- do.call(rbind, lapply(nodes_list, function(x)
    data.frame(name = as.character(x$id),
               label = x$name,
               is_leaf = x$is_leaf,
               stringsAsFactors = FALSE)))
  edges <- if (length(edges_list) == 0L)
    data.frame(from = character(0), to = character(0))
  else
    do.call(rbind, lapply(edges_list, function(e)
      data.frame(from = as.character(e[1]),
                 to   = as.character(e[2]),
                 stringsAsFactors = FALSE)))
  list(nodes = nodes, edges = edges)
}

panel_F <- function(core) {
  if (is.null(core$sc) || is.null(core$sc$tree))
    return(placeholder_panel("scSHC tree unavailable"))
  if (!requireNamespace("ggraph", quietly = TRUE) ||
      !requireNamespace("igraph", quietly = TRUE))
    return(placeholder_panel("install ggraph + igraph"))

  ge <- build_scshc_graph(core$sc$tree)
  ge$nodes$status <- ifelse(ge$nodes$is_leaf, "leaf", "nsig")

  g <- igraph::graph_from_data_frame(d = ge$edges, vertices = ge$nodes,
                                      directed = TRUE)
  ggraph::ggraph(g, layout = "tree") +
    ggraph::geom_edge_diagonal(edge_width = 0.3, colour = "grey50") +
    ggraph::geom_node_point(aes(fill = status),
                            shape = 21, size = 2.5, stroke = 0.25,
                            colour = "grey20") +
    scale_fill_manual(values = TREE_NODE_COLOURS,
                      breaks = c("nsig", "leaf"),
                      labels = c("internal", "leaf"),
                      name = NULL, drop = FALSE) +
    coord_cartesian(clip = "off") +
    theme_pub_tree() +
    theme(legend.position = "bottom")
}

.symmetric_winsorized_lim <- function(x, q = 0.95) {
  ax <- abs(x)
  ax <- ax[is.finite(ax)]
  if (length(ax) == 0L) return(1)
  max(stats::quantile(ax, q, names = FALSE), 1e-6)
}

# ============================================================================
# Panel G1 -- CODEX marker-intensity heatmap (markers x certified domains)
# ============================================================================
panel_G1 <- function() {
  csv <- file.path(DIR_81, "codex_marker_intensity_long.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R"))
  long <- read.csv(csv, stringsAsFactors = FALSE)
  long$domain <- factor(long$domain, levels = sort(unique(long$domain)))
  long$marker <- factor(long$marker, levels = sort(unique(long$marker)))
  # z-score across domains per marker (raw CODEX intensity spans orders of
  # magnitude across markers, so per-marker scaling exposes the cross-
  # domain pattern).
  long <- do.call(rbind, lapply(split(long, long$marker), function(d) {
    mu <- mean(d$mean_intensity, na.rm = TRUE)
    sd <- stats::sd(d$mean_intensity, na.rm = TRUE)
    if (is.na(sd) || sd == 0) sd <- 1
    d$z <- (d$mean_intensity - mu) / sd
    d
  }))
  lim <- .symmetric_winsorized_lim(long$z, q = 0.98)
  ggplot(long, aes(x = domain, y = marker, fill = z)) +
    geom_tile() +
    scale_fill_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426",
                         midpoint = 0, limits = c(-lim, lim),
                         oob = scales::squish,
                         name = "z",
                         guide = guide_colorbar(barwidth = unit(2, "mm"),
                                                barheight = unit(20, "mm"))) +
    theme_pub_heatmap() +
    labs(x = NULL, y = NULL)
}

# ============================================================================
# Panel G2 -- CODEX cell-label composition stacked bar
# Shares the cell-type palette + level ordering with Panel G3.
# ============================================================================
panel_G2 <- function(ct_palette, ct_levels) {
  csv <- file.path(DIR_81, "codex_composition_by_domain.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R"))
  comp <- read.csv(csv, stringsAsFactors = FALSE)
  preferred <- if (any(comp$source == "per_bin"))
    "per_bin" else "nearest_cell"
  comp <- comp[comp$source == preferred, , drop = FALSE]
  totals <- aggregate(n ~ domain, comp, sum)
  comp <- merge(comp, totals, by = "domain", suffixes = c("", "_total"))
  comp$frac <- comp$n / comp$n_total
  present <- intersect(ct_levels, unique(comp$cell_type))
  comp <- comp[comp$cell_type %in% present, , drop = FALSE]
  # Stacked bar reads bottom-up, so reverse the factor so that the most
  # abundant cell type (Epithelial) plots at the bottom of each bar -- this
  # matches the top-down legend order shared with Panel G3.
  comp$cell_type <- factor(comp$cell_type, levels = rev(present))
  comp$domain    <- factor(comp$domain, levels = sort(unique(comp$domain)))
  pal <- ct_palette[present]
  ggplot(comp, aes(x = domain, y = frac, fill = cell_type)) +
    geom_bar(stat = "identity", width = 0.85, colour = NA) +
    scale_fill_manual(values = pal, name = "cell type",
                      breaks = present, drop = FALSE,
                      guide = guide_legend(ncol = 2,
                        keywidth = unit(2, "mm"),
                        keyheight = unit(2, "mm"))) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1.001)) +
    theme_pub_heatmap() +
    theme(legend.position = "right",
          legend.text = element_text(size = BASE_PT - 1L)) +
    labs(x = NULL, y = "fraction")
}

# ============================================================================
# Panel G3 -- CODEX cell-type spatial scatter (ROI bbox)
# ============================================================================
panel_G3 <- function(core, ct_palette, ct_levels) {
  csv <- file.path(DIR_81, "codex_celltype_spatial.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R"))
  ct <- read.csv(csv, stringsAsFactors = FALSE)
  roi <- core$roi
  in_roi <- ct$x_um >= roi$x_pxl_min & ct$x_um <= roi$x_pxl_max &
            ct$y_um >= roi$y_pxl_min & ct$y_um <= roi$y_pxl_max
  ct <- ct[in_roi, , drop = FALSE]
  if (nrow(ct) == 0L)
    return(placeholder_panel("no CODEX cells in ROI"))
  present  <- intersect(ct_levels, unique(ct$cell_type))
  ct <- ct[ct$cell_type %in% present, , drop = FALSE]
  ct$cell_type <- factor(ct$cell_type, levels = present)
  pal <- ct_palette[present]
  ggplot(ct, aes(x = x_um, y = -y_um, colour = cell_type)) +
    geom_point(size = 0.45, stroke = 0, shape = 16, alpha = 1) +
    scale_colour_manual(values = pal, name = NULL, drop = FALSE,
                        guide = guide_legend(
                          override.aes = list(size = 1.6),
                          ncol = 1,
                          keywidth  = unit(2, "mm"),
                          keyheight = unit(2, "mm"))) +
    coord_cartesian(xlim = c(roi$x_pxl_min, roi$x_pxl_max),
                    ylim = c(-roi$y_pxl_max, -roi$y_pxl_min),
                    expand = FALSE) +
    theme_pub_spatial() +
    theme(legend.position = "right")
}

.domain_fc_vs_others <- function(df) {
  vals <- df$mean_intensity
  out <- vapply(seq_along(vals), function(i) {
    bg <- mean(vals[-i], na.rm = TRUE)
    if (!is.finite(bg) || bg <= 0) return(NA_real_)
    vals[i] / bg
  }, numeric(1))
  out
}

load_codex_marker_mean_long <- function() {
  csv <- file.path(DIR_81, "codex_marker_intensity_long.csv")
  if (!file.exists(csv)) return(NULL)
  long <- read.csv(csv, stringsAsFactors = FALSE)
  required <- c("domain", "marker", "mean_intensity")
  if (!all(required %in% colnames(long))) return(NULL)
  long$domain <- factor(as.character(long$domain),
                        levels = sort(unique(as.character(long$domain))))
  long
}

.codex_h5ad_cache <- new.env(parent = emptyenv())

load_codex_h5ad_cached <- function() {
  if (!is.null(.codex_h5ad_cache$X))
    return(list(X = .codex_h5ad_cache$X,
                coords = .codex_h5ad_cache$coords,
                markers = .codex_h5ad_cache$markers))
  if (!file.exists(CODEX_H5AD))
    stop("[fig1] CODEX h5ad not found: ", CODEX_H5AD)
  if (!setup_reticulate())
    stop("[fig1] reticulate required for CODEX Panel G5")
  .ensure_ov_slice_helper()
  ad <- reticulate::import("anndata")
  message(sprintf("[fig1] reading CODEX h5ad (%s) ...", basename(CODEX_H5AD)))
  adata <- ad$read_h5ad(CODEX_H5AD)
  obsm_keys <- tryCatch(
    unlist(reticulate::iterate(adata$obsm$keys())),
    error = function(e) character(0))
  if (!"spatial" %in% obsm_keys)
    stop("[fig1] obsm['spatial'] missing in CODEX h5ad")
  coords <- as.matrix(reticulate::py_to_r(adata$obsm[["spatial"]]))
  colnames(coords) <- c("x", "y")
  var_df <- reticulate::py_to_r(adata$var)
  if ("marker" %in% colnames(var_df))
    markers <- as.character(var_df$marker)
  else if ("name" %in% colnames(var_df))
    markers <- as.character(var_df$name)
  else
    markers <- rownames(var_df)
  markers <- make.unique(markers)
  X <- reticulate::py_to_r(reticulate::py$`_ov_slice_rows_cols`(
    adata$X, NULL, reticulate::np_array(seq_along(markers) - 1L)))
  storage.mode(X) <- "double"
  colnames(X) <- markers
  message(sprintf("[fig1]   -> %d cells x %d markers loaded",
                  nrow(X), ncol(X)))
  .codex_h5ad_cache$X       <- X
  .codex_h5ad_cache$coords  <- coords
  .codex_h5ad_cache$markers <- markers
  list(X = X, coords = coords, markers = markers)
}

load_codex_roi_intensities <- function(core,
                                       markers = CODEX_PROTEIN_MARKERS) {
  cx <- load_codex_h5ad_cached()
  roi <- core$roi
  in_roi <- cx$coords[, 1] >= roi$x_pxl_min & cx$coords[, 1] <= roi$x_pxl_max &
            cx$coords[, 2] >= roi$y_pxl_min & cx$coords[, 2] <= roi$y_pxl_max
  if (!any(in_roi)) return(NULL)
  miss <- setdiff(markers, cx$markers)
  if (length(miss) > 0L)
    stop("[fig1] CODEX markers missing from h5ad: ",
         paste(miss, collapse = ", "))
  df <- data.frame(
    x_um = cx$coords[in_roi, 1],
    y_um = cx$coords[in_roi, 2],
    stringsAsFactors = FALSE)
  for (m in markers)
    df[[m]] <- cx$X[in_roi, m, drop = TRUE]
  df
}

# ============================================================================
# Panel G4 -- CODEX domain-marker lollipop
# ============================================================================
panel_G4 <- function(domain_palette = HSSC_DOMAIN_PALETTE) {
  panels <- build_codex_protein_panels()
  long <- load_codex_marker_mean_long()
  if (is.null(long))
    return(placeholder_panel("run biological_verification.R"))
  domain_levels <- intersect(HSSC_DOMAIN_LEVELS, sort(unique(as.character(long$domain))))
  if (length(domain_levels) == 0L)
    return(placeholder_panel("domain-marker data missing"))
  domain_palette <- domain_palette[domain_levels]
  missing_cols <- is.na(domain_palette) | !nzchar(domain_palette)
  if (any(missing_cols))
    domain_palette[missing_cols] <- HSSC_DOMAIN_PALETTE[names(domain_palette)[missing_cols]]
  rows <- lapply(panels, function(p) {
    sub <- long[as.character(long$marker) == p$marker &
                  as.character(long$domain) %in% domain_levels, ,
                drop = FALSE]
    if (nrow(sub) == 0L) return(NULL)
    sub$domain <- as.character(sub$domain)
    sub <- sub[match(domain_levels, sub$domain), , drop = FALSE]
    sub <- sub[!is.na(sub$domain), , drop = FALSE]
    data.frame(
      protein_label = p$label,
      marker = p$marker,
      domain_raw = sub$domain,
      domain = gsub("^D", "", sub$domain),
      fc = .domain_fc_vs_others(sub),
      domain_color = unname(domain_palette[sub$domain]),
      is_focal = sub$domain == p$domain,
      message = p$message,
      stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, rows)
  if (is.null(df) || nrow(df) == 0L)
    return(placeholder_panel("domain-marker data missing"))
  df$domain <- factor(df$domain, levels = gsub("^D", "", domain_levels))
  df$protein_label <- factor(
    df$protein_label,
    levels = vapply(panels, function(p) p$label, character(1)))
  p <- ggplot(df, aes(x = .data$domain, y = .data$fc)) +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.2,
               colour = "grey70") +
    geom_segment(aes(xend = .data$domain, y = 0, yend = .data$fc,
                     colour = .data$domain_color),
                 linewidth = 0.25) +
    geom_point(aes(colour = .data$domain_color,
                   size = ifelse(.data$is_focal, "focal", "other"))) +
    facet_wrap(~ protein_label, ncol = G45_FACET_NCOL, scales = "free_y") +
    scale_colour_identity() +
    scale_size_manual(values = c(other = 0.7, focal = 1.3), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.08))) +
    theme_pub_base() +
    theme(aspect.ratio = 1,
          strip.text = element_text(size = BASE_PT, lineheight = 0.9),
          panel.spacing = unit(1.5 * G45_LEGEND_SCALE, "mm")) +
    labs(x = NULL, y = "fold change")
  attr(p, "source_data") <- list(
    panel = "Fig1_G4",
    csv = file.path(DIR_81, "codex_marker_intensity_long.csv"),
    plot_data = df,
    protein_panels = panels,
    domain_levels = domain_levels,
    domain_palette = domain_palette
  )
  p
}

# ============================================================================
# Panel G5 -- CODEX spatial protein abundance
# ============================================================================
panel_G5 <- function(core) {
  panels <- build_codex_protein_panels()
  g5_palette <- with(wes_diverging_fill(), c(low, mid, high))
  roi_df <- tryCatch(
    load_codex_roi_intensities(core),
    error = function(e) {
      warning("[fig1] G5: ", conditionMessage(e))
      NULL
    })
  if (is.null(roi_df) || nrow(roi_df) == 0L)
    return(placeholder_panel("CODEX h5ad / ROI cells unavailable"))
  roi <- core$roi
  panel_labels <- vapply(panels, function(p) p$label, character(1))
  long <- do.call(rbind, lapply(panels, function(p) {
    if (!p$marker %in% colnames(roi_df)) return(NULL)
    data.frame(
      x_um = roi_df$x_um,
      y_um = roi_df$y_um,
      intensity = roi_df[[p$marker]],
      protein_label = p$label,
      domain = p$domain,
      message = p$message,
      stringsAsFactors = FALSE)
  }))
  if (is.null(long) || nrow(long) == 0L)
    return(placeholder_panel("no mapped CODEX markers in ROI"))
  long$protein_label <- factor(long$protein_label, levels = panel_labels)
  long$intensity_norm <- ave(long$intensity, long$protein_label, FUN = function(v) {
    q <- stats::quantile(v, c(0.02, 0.98), na.rm = TRUE, names = FALSE)
    if (!all(is.finite(q)) || diff(q) < 1e-9) return(rep(0.5, length(v)))
    scales::rescale(v, to = c(0, 1), from = q)
  })
  pt_layer <- if (requireNamespace("ggrastr", quietly = TRUE)) {
    ggrastr::geom_point_rast(
      size = 0.4, stroke = 0, shape = 16, alpha = 1,
      raster.dpi = G5_CODEX_RASTER_DPI)
  } else {
    warning("[fig1] ggrastr unavailable; plotting vector points (large G5 PDF)")
    geom_point(size = 0.4, stroke = 0, shape = 16, alpha = 1)
  }
  p <- ggplot(long, aes(x = .data$x_um, y = -.data$y_um,
                        colour = .data$intensity_norm)) +
    pt_layer +
    scale_colour_gradientn(colours = g5_palette,
                           limits = c(0, 1), oob = scales::squish,
                           name = NULL,
                           guide = guide_colorbar(
                             barwidth  = unit(40 * G45_LEGEND_SCALE, "mm"),
                             barheight = unit(2 * G45_LEGEND_SCALE, "mm"))) +
    coord_cartesian(xlim = c(roi$x_pxl_min, roi$x_pxl_max),
                    ylim = c(-roi$y_pxl_max, -roi$y_pxl_min),
                    expand = FALSE) +
    facet_wrap(~ protein_label, ncol = G45_FACET_NCOL) +
    theme_pub_spatial() +
    theme(strip.text = element_text(size = BASE_PT, lineheight = 0.9),
          panel.spacing = unit(1.5 * G45_LEGEND_SCALE, "mm"),
          legend.position = "bottom",
          legend.direction = "horizontal",
          legend.box = "horizontal",
          legend.key.size = unit(2.5 * G45_LEGEND_SCALE, "mm"),
          legend.margin = margin(t = 1 * G45_LEGEND_SCALE, unit = "mm"))
  attr(p, "source_data") <- list(
    panel = "Fig1_G5",
    h5ad = CODEX_H5AD,
    plot_data = long,
    protein_panels = panels,
    roi = roi,
    raster_dpi = if (requireNamespace("ggrastr", quietly = TRUE))
      G5_CODEX_RASTER_DPI else NA_integer_,
    continuous_palette = g5_palette
  )
  p
}

# ============================================================================
# Panel H -- SPATCH per-bin cell-type log2 O/E heatmap
# Row order + row-label colour are inherited from the shared CT_PALETTE
# and CT_LEVELS so the cell-type identity reads consistently between
# Panel H (enrichment) and Panel J (spatial map).
# ============================================================================
.panel_H_plot <- function(ct_palette, ct_levels_use,
                          coloured_labels = FALSE, transposed = FALSE,
                          source_label = "Fig1_H") {
  csv <- file.path(DIR_82, "F1_celltype_heatmap.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R"))
  long <- read.csv(csv, stringsAsFactors = FALSE)
  if (!("log2OE" %in% colnames(long)))
    return(placeholder_panel("F1 CSV missing log2OE"))
  present <- intersect(ct_levels_use, unique(long$cell_type))
  if (length(present) == 0L)
    return(placeholder_panel("no cell types for Panel H"))
  long <- long[long$cell_type %in% present, , drop = FALSE]
  domain_levels <- sort(unique(long$domain))
  if (transposed) {
    long$cell_type <- factor(long$cell_type, levels = present)
    long$domain    <- factor(long$domain,    levels = domain_levels)
  } else {
    # Heatmap convention: largest abundance at the top -> reverse factor levels
    # so that level[1] plots at the top of the y-axis.
    long$cell_type <- factor(long$cell_type, levels = rev(present))
    long$domain    <- factor(long$domain,    levels = domain_levels)
  }
  lim <- min(.symmetric_winsorized_lim(long$log2OE, q = 0.75), 2)
  long$log2OE_label <- sprintf("%.1f", long$log2OE)
  wes_div <- wes_diverging_fill()
  fill_scale <- scale_fill_gradient2(
    low = wes_div$low, mid = wes_div$mid, high = wes_div$high,
    midpoint = 0, limits = c(-lim, lim),
    oob = scales::squish,
    name = "log2 O/E",
    guide = guide_colorbar(barwidth = unit(2, "mm"),
                           barheight = unit(20, "mm")))
  if (transposed) {
    tile_aspect <- length(domain_levels) / length(present)
    p <- ggplot(long, aes(x = .data$cell_type, y = .data$domain,
                          fill = .data$log2OE)) +
      geom_tile() +
      # geom_text(aes(label = .data$log2OE_label),
      #           size = BASE_PT / ggplot2::.pt, colour = "black",
      #           show.legend = FALSE) +
      fill_scale +
      theme_pub_heatmap() +
      theme(aspect.ratio = tile_aspect,
            axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                       colour = "black", face = "plain"),
            axis.text.y = element_text(colour = "black", face = "plain")) +
      labs(x = NULL, y = NULL)
  } else {
    p <- ggplot(long, aes(x = .data$domain, y = .data$cell_type,
                          fill = .data$log2OE)) +
      geom_tile() +
      # geom_text(aes(label = .data$log2OE_label),
      #           size = BASE_PT / ggplot2::.pt, colour = "black",
      #           show.legend = FALSE) +
      fill_scale +
      theme_pub_heatmap() +
      labs(x = NULL, y = NULL)
    if (coloured_labels) {
      if (!requireNamespace("ggtext", quietly = TRUE))
        return(placeholder_panel("install ggtext for Panel H"))
      label_html <- sprintf(
        "<span style='color:%s;'><b>%s</b></span>",
        unname(ct_palette[as.character(levels(long$cell_type))]),
        as.character(levels(long$cell_type)))
      names(label_html) <- as.character(levels(long$cell_type))
      p <- p +
        scale_y_discrete(labels = label_html) +
        theme(axis.text.y = ggtext::element_markdown())
    } else {
      ytick_cols <- unname(ct_palette[rev(present)])
      p <- p + theme(axis.text.y = element_text(colour = ytick_cols,
                                                face = "bold"))
    }
  }
  attr(p, "source_data") <- list(
    panel = source_label,
    csv = csv,
    plot_data = long,
    ct_levels_use = ct_levels_use,
    present = present,
    domain_levels = domain_levels,
    log2OE_limit = lim,
    transposed = transposed,
    fill_palette = wes_div
  )
  p
}

panel_H <- function(ct_palette, ct_levels) {
  main_levels <- MAIN_FIG_CT_LEVELS[MAIN_FIG_CT_LEVELS %in% ct_levels]
  .panel_H_plot(ct_palette, main_levels,
                coloured_labels = FALSE, transposed = TRUE,
                source_label = "Fig1_H")
}

panel_H2 <- function(ct_palette, ct_levels) {
  .panel_H_plot(ct_palette, ct_levels,
                coloured_labels = FALSE, transposed = TRUE,
                source_label = "Fig1_H2")
}

# Lazy h5ad extraction for Panel I markers that were not exported in the
# original marker CSV.  This mirrors section 8.3's log1p CPM calculation, but
# uses the currently requested Panel I marker set.
setup_reticulate <- function() {
  if (!requireNamespace("reticulate", quietly = TRUE))
    return(FALSE)
  Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
  reticulate::use_python(CELL2LOC_PY, required = TRUE)
  TRUE
}

.ensure_ov_slice_helper <- function() {
  reticulate::py_run_string(paste(
    "def _ov_slice_rows_cols(adata_X, rows, cols):",
    "    import numpy as _np",
    "    import scipy.sparse as _sp",
    "    X = adata_X",
    "    if rows is not None:",
    "        X = X[rows, :]",
    "    if cols is not None:",
    "        X = X[:, cols]",
    "    if _sp.issparse(X):",
    "        X = X.toarray()",
    "    return _np.asarray(X)",
    sep = "\n"))
}

load_panel_I_h5ad_means <- function(core, requested_markers) {
  h5ad_path <- core$h5ad_path %||% NA_character_
  if (is.na(h5ad_path) || !file.exists(h5ad_path))
    return(NULL)
  if (!setup_reticulate())
    return(NULL)
  out <- tryCatch({
    ad <- reticulate::import("anndata")
    adata <- ad$read_h5ad(h5ad_path, backed = "r")
    var_df <- reticulate::py_to_r(adata$var)
    gene_names <- tryCatch(
      as.character(unlist(reticulate::iterate(adata$var_names),
                          use.names = FALSE)),
      error = function(e) {
        if ("gene_name" %in% colnames(var_df)) as.character(var_df$gene_name)
        else rownames(var_df)
      })
    gene_names <- make.unique(gene_names)
    markers <- unique(requested_markers$marker)
    present <- intersect(markers, gene_names)
    if (length(present) == 0L)
      return(NULL)

    bin_index <- core$bin_index
    cert <- bin_index$hssc_cert
    mask <- cert > 0L
    if (sum(mask) == 0L)
      return(NULL)
    rows <- as.integer(bin_index$bin_idx_in_h5ad[mask] - 1L)
    cert <- cert[mask]
    ord <- order(rows)
    rows <- rows[ord]
    cert <- cert[ord]
    cols <- as.integer(match(present, gene_names) - 1L)

    .ensure_ov_slice_helper()
    counts <- reticulate::py_to_r(reticulate::py$`_ov_slice_rows_cols`(
      adata$X,
      reticulate::np_array(rows),
      reticulate::np_array(cols)))
    storage.mode(counts) <- "double"
    colnames(counts) <- present
    lib <- rowSums(counts)
    lib[lib == 0] <- 1
    x_log <- log1p(1e4 * counts / lib)
    dom_levels <- sort(unique(cert))
    dom_means <- vapply(dom_levels, function(d) colMeans(
      x_log[cert == d, , drop = FALSE]),
      numeric(ncol(x_log)))
    dom_pct <- vapply(dom_levels, function(d) 100 * colMeans(
      counts[cert == d, , drop = FALSE] > 0),
      numeric(ncol(counts)))
    if (length(dom_levels) == 1L)
      dom_means <- matrix(dom_means, ncol = 1,
                          dimnames = list(colnames(x_log),
                                          paste0("D", dom_levels)))
    dom_means <- t(dom_means)
    rownames(dom_means) <- paste0("D", dom_levels)
    dom_pct <- t(dom_pct)
    rownames(dom_pct) <- paste0("D", dom_levels)
    long <- reshape2::melt(
      dom_means,
      varnames = c("domain", "marker"),
      value.name = "mean_log1p")
    pct_long <- reshape2::melt(
      dom_pct,
      varnames = c("domain", "marker"),
      value.name = "pct_expressing")
    long <- merge(
      long,
      pct_long,
      by = c("domain", "marker"),
      sort = FALSE)
    long$source <- "h5ad"
    long
  }, error = function(e) {
    message("[fig1] Panel I h5ad marker lookup failed: ",
            conditionMessage(e))
    NULL
  })
  out
}

# ============================================================================
# Panel I -- marker / signature heatmap (faceted by general cell-type group).
# Group keys match `names(CELLTYPE_GROUPS)` so each facet strip + row label
# is coloured by the same hue used in Panels G2 / G3 / H / J.  We embed
# HTML colour tags in the y-axis tick labels (via ggtext::element_markdown)
# so per-row colours render reliably even inside a faceted grid -- the
# native `element_text(colour = vec)` recycles to the first element when
# applied to faceted axes / strips.
# ============================================================================
panel_I <- function(core, group_hues = GROUP_BASE_HUES) {
  csv <- file.path(DIR_83, "marker_by_domain_long.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R"))
  requested_markers <- data.frame(
    display_group = rep(
      c("Epithelial", "Myeloid", "Fibroblast", "CD8T",
        "CD4T", "Plasma", "SMC", "Endothelial"),
      each = 3),
    marker = c(
      "EPCAM", "KRT19", "PAX8",
      "C1QC", "APOE", "CD68",
      "COL1A1", "DCN", "LUM",
      "CD3D", "CD8A", "TRAC",
      "CD3D", "CD4", "IL7R",
      "MZB1", "JCHAIN", "IGHG1",
      "ACTA2", "MCAM", "MYH11",
      "PECAM1", "VWF", "CLDN5"),
    stringsAsFactors = FALSE)
  requested_markers$marker_key <- paste(requested_markers$display_group,
                                        requested_markers$marker,
                                        sep = "::")
  group_levels <- unique(requested_markers$display_group)
  h5ad_long <- load_panel_I_h5ad_means(core, requested_markers)
  if (is.null(h5ad_long))
    return(placeholder_panel("h5ad required for % expressing"))
  marker_source <- if (!is.null(h5ad_long)) "h5ad" else "marker_csv"
  raw_use <- h5ad_long
  domain_levels <- sort(unique(raw_use$domain))
  marker_levels <- requested_markers$marker_key
  marker_labels <- requested_markers$marker

  grid <- merge(
    requested_markers,
    data.frame(domain = domain_levels, stringsAsFactors = FALSE),
    by = NULL)
  long <- merge(
    grid,
    raw_use[, c("domain", "marker", "mean_log1p", "pct_expressing"),
            drop = FALSE],
    by = c("domain", "marker"),
    all.x = TRUE,
    sort = FALSE)
  if (nrow(long) == 0L)
    return(placeholder_panel("no requested markers for Panel I"))

  long$marker_available <- !is.na(long$mean_log1p)
  domain_levels <- sort(unique(long$domain))
  long$display_group <- factor(long$display_group, levels = group_levels)
  long$marker_key <- factor(as.character(long$marker_key),
                            levels = marker_levels)
  long$domain <- factor(long$domain, levels = domain_levels)

  long$z_score <- ave(long$mean_log1p, long$marker_key, FUN = function(x) {
    if (all(is.na(x))) return(rep(NA_real_, length(x)))
    s <- sd(x, na.rm = TRUE)
    if (!is.finite(s) || s == 0) return(rep(0, length(x)))
    (x - mean(x, na.rm = TRUE)) / s
  })

  n_genes <- length(marker_levels)
  n_domains <- length(domain_levels)
  long$marker_idx <- as.integer(long$marker_key)
  long$domain_idx <- as.integer(long$domain)

  gene_idx <- setNames(seq_len(n_genes), marker_levels)
  group_ann <- do.call(rbind, lapply(group_levels, function(g) {
    genes <- requested_markers$marker_key[requested_markers$display_group == g]
    idx <- unname(gene_idx[genes])
    data.frame(
      label = g,
      xmin  = min(idx) - 0.5,
      xmax  = max(idx) + 0.5,
      x_mid = mean(idx),
      stringsAsFactors = FALSE)
  }))
  group_sizes <- vapply(group_levels, function(g) {
    sum(requested_markers$display_group == g)
  }, integer(1))
  group_sep <- data.frame(
    x = head(cumsum(group_sizes), -1L) + 0.5)
  group_sep <- group_sep[is.finite(group_sep$x), , drop = FALSE]

  lim <- max(1, min(.symmetric_winsorized_lim(long$z_score, q = 0.95), 2))
  y_panel_top <- n_domains + 0.5
  bracket_ymin <- y_panel_top + 0.10
  bracket_ymax <- y_panel_top + 0.28
  label_y <- y_panel_top + 0.55
  wes_div <- wes_diverging_fill()
  point_df <- long[
    long$marker_available &
      is.finite(long$z_score) &
      is.finite(long$pct_expressing), ,
    drop = FALSE]

  p <- ggplot() +
    geom_segment(data = group_sep,
                 aes(x = .data$x, xend = .data$x, y = 0.5, yend = bracket_ymax),
                 inherit.aes = FALSE, colour = "grey40", linewidth = 0.35) +
    geom_point(data = point_df,
               aes(x = .data$marker_idx, y = .data$domain_idx,
                   fill = .data$z_score, size = .data$pct_expressing),
               shape = 21, colour = "black", stroke = 0.25) +
    geom_rect(data = group_ann,
              aes(xmin = .data$xmin, xmax = .data$xmax,
                  ymin = bracket_ymin, ymax = bracket_ymax),
              inherit.aes = FALSE, fill = NA, colour = "grey55",
              linewidth = 0.25) +
    geom_text(data = group_ann,
              aes(x = .data$x_mid, y = label_y, label = .data$label),
              inherit.aes = FALSE, size = BASE_PT / ggplot2::.pt,
              colour = "black", fontface = "plain", vjust = 0) +
    scale_x_continuous(breaks = seq_len(n_genes), labels = marker_labels,
                       expand = expansion(mult = c(0.02, 0.02))) +
    scale_y_continuous(breaks = seq_len(n_domains), labels = domain_levels,
                       expand = expansion(mult = c(0.02, 0.02))) +
    scale_fill_gradient2(low = wes_div$low, mid = wes_div$mid,
                         high = wes_div$high,
                         midpoint = 0, limits = c(-lim, lim),
                         oob = scales::squish,
                         name = "Gene-wise z-score",
                         guide = guide_colorbar(
                           order = 1,
                           direction = "horizontal",
                           title.position = "top",
                           title.hjust = 0,
                           barwidth = unit(18, "mm"),
                           barheight = unit(2, "mm"))) +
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
          shape = 21, fill = "grey75", colour = "black", stroke = 0.25))) +
    coord_cartesian(xlim = c(0.5, n_genes + 0.5),
                    ylim = c(0.5, y_panel_top),
                    clip = "off") +
    theme_bw(base_size = BASE_PT) +
    theme(text              = element_text(size = BASE_PT, colour = "black"),
          axis.title        = element_blank(),
          axis.text.x       = element_text(angle = 90, hjust = 1,
                                           vjust = 0.5, size = BASE_PT),
          axis.text.y       = element_text(size = BASE_PT),
          panel.grid        = element_line(colour = "grey92", linewidth = 0.2),
          legend.position   = "bottom",
          legend.box        = "horizontal",
          legend.box.just   = "center",
          legend.title      = element_text(size = BASE_PT),
          legend.text       = element_text(size = BASE_PT),
          legend.key.width  = unit(8, "mm"),
          legend.key.height = unit(2, "mm"),
          plot.margin       = margin(t = 12, r = 2, b = 2, l = 2, "mm")) +
    labs(x = NULL, y = NULL)
  attr(p, "source_data") <- list(
    panel = "Fig1_I",
    csv = csv,
    plot_data = long,
    group_annotation = group_ann,
    group_separators = group_sep,
    marker_levels = marker_levels,
    marker_labels = marker_labels,
    marker_source = marker_source,
    missing_markers = requested_markers$marker[
      !requested_markers$marker_key %in%
        unique(long$marker_key[long$marker_available])],
    domain_levels = domain_levels,
    z_score_limit = lim,
    fill_palette = wes_div,
    colour_encoding = "Gene-wise z-score across certified domains",
    size_encoding = "% expressing (raw count > 0)",
    point_style = list(shape = 21, outline = "black", stroke = 0.25)
  )
  p
}

# ============================================================================
# Panel J -- SPATCH per-bin transcriptomic cell-type spatial scatter
# (the transcriptomic sister of Panel G3 -- bins coloured by SPATCH's
# Visium HD bin h5ad obs$annotation column, restricted to the ROI).
# ============================================================================
panel_J <- function(core, ct_palette, ct_levels) {
  csv <- file.path(DIR_82, "per_bin_annotation.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R 8.2"))
  bn <- read.csv(csv, stringsAsFactors = FALSE)
  roi <- core$roi
  main_levels <- MAIN_FIG_CT_LEVELS[MAIN_FIG_CT_LEVELS %in% ct_levels]
  present <- intersect(main_levels, unique(bn$cell_type))
  bn <- bn[bn$cell_type %in% present, , drop = FALSE]
  bn$cell_type <- factor(bn$cell_type, levels = present)
  pal <- ct_palette[present]
  ggplot(bn, aes(x = x_um, y = -y_um, colour = cell_type)) +
    geom_point(size = 0.55, stroke = 0, shape = 16, alpha = 1) +
    scale_colour_manual(values = pal, name = NULL, drop = FALSE,
                        guide = guide_legend(
                          override.aes = list(size = 1.6),
                          ncol = 1,
                          keywidth  = unit(2, "mm"),
                          keyheight = unit(2, "mm"))) +
    coord_cartesian(xlim = c(roi$x_pxl_min, roi$x_pxl_max),
                    ylim = c(-roi$y_pxl_max, -roi$y_pxl_min),
                    expand = FALSE) +
    theme_pub_spatial() +
    theme(legend.position = "right")
}

# ============================================================================
# Render and save each panel as its own PDF
# ============================================================================
he <- NULL
if (!PANEL_I_ONLY) {
  message("[fig1] Loading H&E thumbnail (cache or downsample)...")
  he <- get_he_thumbnail()
}

# --- Build the shared cell-type palette + canonical level order ---------
# Combined abundance is the sum of CODEX nearest-cell counts (Panel G3) and
# SPATCH per-bin counts (Panel J).  The level order walks CELLTYPE_GROUPS
# so subtypes within a category stay adjacent in legends.
.spatch_ct  <- character(0)
.spatch_csv <- file.path(DIR_82, "per_bin_annotation.csv")
if (file.exists(.spatch_csv))
  .spatch_ct <- read.csv(.spatch_csv, stringsAsFactors = FALSE)$cell_type
.codex_ct  <- character(0)
.codex_csv <- file.path(DIR_81, "codex_celltype_spatial.csv")
if (file.exists(.codex_csv))
  .codex_ct <- read.csv(.codex_csv, stringsAsFactors = FALSE)$cell_type
.ct_abundance <- table(c(.spatch_ct, .codex_ct))
storage.mode(.ct_abundance) <- "integer"

CT_PALETTE <- build_celltype_palette(setNames(as.integer(.ct_abundance),
                                              names(.ct_abundance)))
# Canonical level order: walk groups in CELLTYPE_GROUPS order, sort by
# abundance descending within each group, then append unknowns.
.order_ct_levels <- function(abundance) {
  out <- character(0)
  cts <- names(abundance)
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
CT_LEVELS <- .order_ct_levels(setNames(as.integer(.ct_abundance),
                                        names(.ct_abundance)))

# Per-bin SPATCH cell type aligned with core$coords_qc order.
CT_PER_BIN <- load_ct_per_bin(core)
if (is.null(CT_PER_BIN))
  CT_PER_BIN <- rep("Unknown", nrow(core$coords_qc))
HSSC_PANEL_C_PALETTE <- hssc_domain_palette_for_panel_C(core, CT_PER_BIN,
                                                        CT_PALETTE)

message("[fig1] Building + saving panels A-A2 and B-J ...")
if (PANEL_I_ONLY) {
  save_panel(panel_I(core, GROUP_BASE_HUES), "I")
} else {
  save_panel(panel_A(core, he), "A")
  save_panel(panel_A2(core, he), "A2")
  save_panel(panel_B(core, CT_PER_BIN, CT_PALETTE), "B")
  save_panel(panel_C(core, CT_PER_BIN, CT_PALETTE), "C")
  save_panel(panel_D(core),     "D")
  save_panel(panel_E(core, CT_PER_BIN, CT_PALETTE), "E")
  save_panel(panel_F(core),     "F")
  save_panel(panel_G1(),        "G1")
  save_panel(panel_G2(CT_PALETTE, CT_LEVELS), "G2")
  save_panel(panel_G3(core, CT_PALETTE, CT_LEVELS), "G3")
  save_panel(panel_G4(HSSC_PANEL_C_PALETTE), "G4")
  save_panel(panel_G5(core),    "G5")
  save_panel(panel_H(CT_PALETTE, CT_LEVELS), "H")
  save_panel(panel_H2(CT_PALETTE, CT_LEVELS), "H2")
  save_panel(panel_I(core, GROUP_BASE_HUES), "I")
  save_panel(panel_J(core, CT_PALETTE, CT_LEVELS), "J")
}
message("[fig1] all panels written to ", FIG_DIR)
