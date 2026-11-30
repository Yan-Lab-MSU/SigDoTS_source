# 20261128_v0.2.4_Xenium5K_COAD_MakeFigure_12Domains_PanelE_v4.R
# v4 (28 Nov; Guanao: "go with A, swap CD163 to MPO"): the DomainSpecific set shows MPO for D8 instead of CD163.
# D8 is now candidates 6 + 8 (74% SPATCH neutrophils); CD163 was chosen on 19 Nov when D8 also held the macrophage-
# rich candidate 10 (now D12). MPO peaks in D8 (fold change 1.67), the same rule as the other five proteins. Panels G4
# and G5 are drawn (same sizes as 27 Nov; G4 as v3); everything else as v3.
# v3 (28 Nov; Guanao: "make the height the same as before", "aspect ratio = 1"): G4 back to 35.8 mm tall with square
# facets (aspect.ratio = 1, as in the 27 Nov panel). To fit the 12 rows, the strip padding is 0.4 mm and the y axis
# expands by 0.3 row at each end; everything else as v2.
# v2 (28 Nov): x axis of each protein has about three breaks from 0 (pretty(), n = 3) without trailing zeros, because
# in v1 the end labels of neighbouring facets touched ("2.0" next to "0", "6" next to "0.0").
# 28 Nov 2026 copy of scripts/20261127_v0.2.4_Xenium5K_COAD_MakeFigure_12Domains.R (md5 80e9c464). Guanao, 28 Nov:
# "the domain labels are chaotic" in panel e (12 domain numbers staggered on three lines). Change: panel G4 draws
# horizontal lollipops, with the domains D1-D12 on a shared y axis (labelled once, D1 at the top) and fold change on
# the x axis of each protein (free x scales); same six proteins, colours, dashed line at 1 and point sizes.
# G4 is 47 mm tall (was 35.8) so the 12 rows fit at 7 pt. Same data; run with --panels G4 only.
# ----- header of the 27 Nov copy -----
# 20261127_v0.2.4_Xenium5K_COAD_MakeFigure_12Domains.R
# 27 Nov 2026 copy of scripts/20261123_v0.2.4_Xenium5K_COAD_MakeFigure_PanelB_Reshade.R (md5 2c982c21) for the 25 Nov
# attempt-cap rerun of nodes 22 and 23 (COAD 9 -> 12 domains; Guanao, 25 Nov: "Keep D1-D9, add D10-D12"; 27 Nov: "Yes,
# remake now"). Changes, all for 12 domains (styling otherwise identical):
#   - HSSC_DOMAIN_LEVELS D1-D12. Palette keeps D1-D9 and adds D10 #79402E (IsleofDogs1), D11 #E6A0C4 (GrandBudapest2),
#     D12 #35274A (Rushmore1); each is >= 25 CIEDE2000 units from every D1-D9 colour (>= 33 from its spatial neighbours).
#   - Domain levels are ordered by number (dom_sort) wherever the script sorted them as strings ("D10" < "D2").
#   - DomainSpecific CODEX markers: SMA -> D11 (fold change 4.92) and IDO1 -> D10 (1.43), where they now peak; the
#     others are unchanged (CD20 D1, Pan-CK D4/D5, CD3e D6, CD163 D8). Only this marker set is drawn for G4/G5, and G4
#     writes the selection table Fig2_G4_CODEX_marker_selection_source.csv.
#   - G4 x labels are staggered on three lines (guide_axis(n.dodge = 3)) so the 12 labels fit at 7 pt without touching
#     (on two lines '10' and '12' touched); G4 is 5 mm taller.
# Run with --rds <12-domain core> --bv-dir <12-domain BV> --fig-dir <out> --panels C,G3B,G4,G5,H.
# ----- header of the 23 Nov copy -----
# 20261123_v0.2.4_Xenium5K_COAD_MakeFigure_PanelB_Reshade.R
# 23 Nov 2026 copy of scripts/20261121_v0.2.4_Xenium5K_COAD_MakeFigure_PanelC_Neutrophil.R for main panel b's candidate
# map (Fig2_B) only. One change (Guanao, 23 Nov: "yes, re-shade"): three candidate domains get shades further from
# their neighbours in the same colour family, so they can be told apart on the maps: 9 (T-cell family, was #012610,
# almost black) -> #749682 = tint(#02401B, +0.45); 8 (myeloid family, was #55A7BC) -> #1E4D59 = tint(#3B9AB2, -0.50);
# 6 (myeloid family, was #2B7183) -> #9DCDD9 = tint(#3B9AB2, +0.50). Every other colour is unchanged. Run with --panels B.
# The Sankey/tree (..._HCtree_D7D8_reshade.R) and the merged-domain maps (..._D5toD8_v4.R) use the same three values.
#
# 20261121_v0.2.4_Xenium5K_COAD_MakeFigure_PanelC_Neutrophil.R
# 21 Nov 2026 copy of scripts/20261119_v0.2.4_Xenium5K_COAD_MakeFigure.R (md5 5334d827) for main panel c (Fig2_H) only.
# One change (Guanao, 21 Nov: add a neutrophil column to panel c): MAIN_FIG_CT_LEVELS gains "Neutrophil" after
# "Macrophage" (D8 is 41% neutrophils). Everything else is identical. Run with --panels H.
#
# 20261119_v0.2.4_Xenium5K_COAD_MakeFigure.R
# 19 Nov 2026 copy of scripts/20260625_v0.2.4_Xenium5K_COAD_MakeFigure.R (md5 d365fa9f, jsb1) for the valid-budget
# floor rerun (COAD 9 domains: D1-D5 unchanged, D6 = cand. 7+9, D7 = cand. 1+2+13, D8 = cand. 6+8+10, D9 = cand. 14).
# Changes, all for 9 domains (styling otherwise identical): HSSC_DOMAIN_LEVELS D1-D9; palette adds D8 = Zissou1[1]
# (dark blue, from the D6 family) and D9 = Darjeeling1[2] (teal); domain-hull loop and G6 facets use the number of
# levels instead of 7. Run with --rds (patched result), --bv-dir and --fig-dir.
# Panels G4/G5 also have a third marker set, 'DomainSpecific' (Guanao, 19 Nov: domain-specific marker proteins),
# written as *_DomainSpecific.pdf; facet count and panel height follow the number of markers. Its width is 144 mm
# (Guanao, 19 Nov) so six facets keep about the published facet size; strip title 'Pan-CK'.
# Build Figure 2 panels as INDIVIDUAL PDFs (one per panel) for the COAD
# Xenium 5K cell-level Spatial-SHC demonstration.  Panel types mirror
# 20260525_v0.2.3.2_VisiumHD_OV_MakeFigure1.R; styling is identical
# (theme_bw, 7 pt, mm canvas, Wes Anderson, default pdf device).
#
# Panels (each its own PDF)
# -------------------------
#   A  Registered H&E tissue image with analysis ROI box.
#   B  BANKSY K=15 oversegmentation map inside the ROI.
#   C  HSSC certified domain map.
#   D  HSSC hierarchical-testing tree with per-node p-values.
#   E  scSHC certified-domain map (sanity-check baseline).
#   F  scSHC dendrogram (sanity-check baseline tree).
#   G1 CODEX marker-intensity heatmap (markers x certified domains).
#   G2 CODEX cell-label composition stacked bar (composition per domain).
#   G3 CODEX cell-type spatial scatter restricted to the ROI bbox.
#   G3b CODEX B cells + epithelial spatial + D1 hull + B-share lollipop (45 mm).
#   G4 CODEX domain-marker lollipop (z-score across domains, 1x7 facets).
#   G5 CODEX spatial protein abundance maps (1x7 facets, ROI bbox).
#   H  SPATCH per-bin cell-type log2 O/E enrichment per certified domain.
#   I  Marker / signature heatmap (faceted by marker group).
#   J  SPATCH per-cell transcriptomic cell-type spatial scatter (sister to G3).
#   Complete  Whole-slice SPATCH cell-type spatial (HQ cells, ggrastr).
#
# Inputs
# ------
#   results/<date>_spaSigClustHC_Xenium5K_COAD_v0.2.4_SpatialSHC_ROI_BANKSY_K=*/
#     coad_xenium5k_results.rds            (A-F)
#   results/{DATE_CODE}_v0.2.4_coad_xenium/02_roi/cell_metadata.csv (A)
#   results/{DATE_CODE}_v0.2.4_Xenium5K_COAD_biological_verification/
#     91_CODEX/codex_marker_intensity_long.csv   (G1)
#     91_CODEX/codex_composition_by_domain.csv   (G2)
#     91_CODEX/codex_celltype_spatial.csv        (G3)
#     data/.../adata_codex.h5ad                  (G5, lazy load)
#     92_annotation/annotation_by_domain_long.csv (H)
#     92_annotation/per_cell_annotation.csv      (J)
#     93_marker/marker_by_domain_long.csv        (I)
#
# Outputs
# -------
#   <fig-dir>/Fig2_A_tissue_with_ROI.pdf
#   <fig-dir>/Fig2_B_BANKSY_K15.pdf
#   <fig-dir>/Fig2_C_HSSC_certified.pdf
#   <fig-dir>/Fig2_D_HSSC_tree.pdf
#   <fig-dir>/Fig2_E_scSHC_certified.pdf
#   <fig-dir>/Fig2_F_scSHC_tree.pdf
#   <fig-dir>/Fig2_G1_CODEX_marker_heatmap.pdf
#   <fig-dir>/Fig2_G2_CODEX_composition_stackedbar.pdf
#   <fig-dir>/Fig2_G3_CODEX_celltype_spatial.pdf
#   <fig-dir>/Fig2_G3b_CODEX_B_epi_domains.pdf
#   <fig-dir>/Fig2_G4_CODEX_lollipop.pdf
#   <fig-dir>/Fig2_G5_CODEX_spatial.pdf
#   <fig-dir>/Fig2_H_SPATCH_celltype_enrichment.pdf
#   <fig-dir>/Fig2_H2_SPATCH_celltype_enrichment.pdf
#   <fig-dir>/Fig2_I_marker_signature_heatmap.pdf
#   <fig-dir>/Fig2_I_expanded_marker_signature_heatmap.pdf
#   <fig-dir>/Fig2_J_SPATCH_celltype_spatial.pdf
#   <fig-dir>/Fig2_Complete_SPATCH_celltype_spatial.pdf
#
# Usage
# -----
#   Rscript scripts/20260625_v0.2.4_Xenium5K_COAD_MakeFigure.R \
#       [--rds <path>] [--bv-dir <path>] [--fig-dir <path>] \
#       [--he <HE.tif>] [--panels A,B,C,G3B]

suppressPackageStartupMessages({
  library(ggplot2)
  library(reshape2)
  library(grid)
  library(patchwork)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

.cli_args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- which(.cli_args == flag)
  if (length(i) == 0L) return(default)
  if (i + 1L > length(.cli_args)) return(default)
  .cli_args[i + 1L]
}

parse_panel_selection <- function(x) {
  if (is.null(x) || !nzchar(trimws(x))) return(character(0))
  unique(toupper(trimws(unlist(strsplit(x, ",", fixed = TRUE)))))
}

REQUESTED_PANELS <- parse_panel_selection(get_arg("--panels"))
want_panel <- function(key) {
  length(REQUESTED_PANELS) == 0L || toupper(key) %in% REQUESTED_PANELS
}

# ----------------------------------------------------------------------------
# Paths
# ----------------------------------------------------------------------------
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results")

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

RDS_PATH <- get_arg("--rds") %||% locate_core_rds()
if (is.na(RDS_PATH) || !file.exists(RDS_PATH))
  stop("[fig2] No coad_xenium5k_results.rds found. Run the core COAD demo first.")

locate_bv_root <- function(rds_path) {
  rds_date <- regmatches(basename(dirname(rds_path)),
                         regexpr("^[0-9]{8}", basename(dirname(rds_path))))
  if (length(rds_date) == 1L && nzchar(rds_date)) {
    cand <- file.path(RESULTS_ROOT,
                      paste0(rds_date, "_v0.2.4_Xenium5K_COAD_biological_verification"))
    if (dir.exists(cand)) return(cand)
  }
  pat <- "_v0\\.2\\.4_Xenium5K_COAD_biological_verification$"
  dirs <- list.files(RESULTS_ROOT, pattern = pat, full.names = TRUE)
  dirs <- dirs[dir.exists(dirs)]
  if (length(dirs) == 0L) return(NA_character_)
  dirs <- dirs[file.info(dirs)$mtime]
  dirs[order(dirs, decreasing = TRUE)][1L]
}

locate_cell_metadata <- function(core, arg_path = NULL) {
  if (!is.null(arg_path) && file.exists(arg_path)) return(normalizePath(arg_path))
  roi_json <- NULL
  if (!is.null(core$summary) && "roi_json" %in% colnames(core$summary))
    roi_json <- core$summary$roi_json[1]
  if (!is.null(roi_json) && nzchar(roi_json)) {
    cand <- sub("roi_box\\.json$", "cell_metadata.csv", roi_json)
    if (file.exists(cand)) return(normalizePath(cand))
  }
  pat <- "_v0\\.2\\.4_coad_xenium/02_roi/cell_metadata\\.csv$"
  hits <- list.files(RESULTS_ROOT, pattern = pat, full.names = TRUE, recursive = TRUE)
  if (length(hits) == 0L) return(NA_character_)
  hits <- hits[file.info(hits)$mtime]
  normalizePath(hits[order(hits, decreasing = TRUE)][1L])
}

core <- readRDS(RDS_PATH)

BV_ROOT_DEFAULT <- locate_bv_root(RDS_PATH)
if (is.na(BV_ROOT_DEFAULT))
  BV_ROOT_DEFAULT <- file.path(RESULTS_ROOT,
                               paste0(format(Sys.Date(), "%Y%m%d"),
                                      "_v0.2.4_Xenium5K_COAD_biological_verification"))
BV_ROOT  <- get_arg("--bv-dir") %||% BV_ROOT_DEFAULT
DIR_91   <- file.path(BV_ROOT, "91_CODEX")
DIR_92   <- file.path(BV_ROOT, "92_annotation")
DIR_93   <- file.path(BV_ROOT, "93_marker")
FIG_DIR  <- get_arg("--fig-dir") %||% file.path(BV_ROOT, "figure2")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

D23_MARKER <- get_arg("--d23-marker", "CD163")
if (!D23_MARKER %in% c("CD163", "MPO"))
  stop("[fig2] --d23-marker must be CD163 or MPO")

CODEX_H5AD <- file.path(PROJECT_ROOT,
  "data/spatch/coad_xenium/codex/proteome/proteome/adata_codex.h5ad")
XENIUM_H5AD <- file.path(PROJECT_ROOT,
  "data/spatch/coad_xenium/xenium/transcriptome/transcriptome/adata.h5ad")
HE_PATH <- get_arg("--he") %||% file.path(
  PROJECT_ROOT, "data/spatch/coad_xenium/xenium/HE.tif")
HE_SOURCE_PNG <- file.path(FIG_DIR, "Fig2_A_tissue_with_ROI_source.png")
HE_CACHE_META <- file.path(FIG_DIR, "Fig2_A_tissue_with_ROI_source.meta.rds")
CELL2LOC_PY <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"

# CODEX protein panels for Fig2 G4 / G5 (5 groups x 7 domain x-levels).
CODEX_PROTEIN_MARKERS <- c(
  "CD20", "CD163", "MPO", "Pan-Cytokeratin", "HLA-DR", "SMA", "CD3e", "IDO1")

# Domain-specific marker set (19 Nov 2026). For each domain, candidate markers are those whose fold change vs the
# other domains (the G4 statistic) is highest in that domain; per domain the largest is shown. Exceptions, by
# biology: D4/D5 use Pan-Cytokeratin (3.75 / 5.10; CD11c 5.57 and CD56 also peak in D5 but are immune markers,
# likely nonspecific signal in epithelium). D2/D3 (plasma) have no marker peaking there (the CODEX panel has no
# plasma-cell marker) and get no facet. D9: IDO1 is the only marker peaking there (1.37, weak).
CODEX_DOMAIN_SPECIFIC_PANELS <- list(
  list(id = "CD20", label = "CD20", markers = "CD20", domains = "D1"),
  list(id = "Pan-Cytokeratin", label = "Pan-CK", markers = "Pan-Cytokeratin", domains = c("D4", "D5")),
  list(id = "CD3e", label = "CD3e", markers = "CD3e", domains = "D6"),
  list(id = "SMA", label = "SMA", markers = "SMA", domains = "D11"),     # 27 Nov 2026: peaks in D11 (was D7)
  list(id = "MPO", label = "MPO", markers = "MPO", domains = "D8"),   # 28 Nov 2026 v4: was CD163
  list(id = "IDO1", label = "IDO1", markers = "IDO1", domains = "D10"))  # 27 Nov 2026: peaks in D10 (was D9)

build_codex_protein_panels <- function(d23_marker = "CD163") {
  if (identical(d23_marker, "DomainSpecific")) return(CODEX_DOMAIN_SPECIFIC_PANELS)
  if (!d23_marker %in% c("CD163", "MPO"))
    stop("[fig2] d23_marker must be CD163 or MPO")
  list(
    list(id = "CD20",            label = "CD20",
         markers = "CD20",            domains = "D1"),
    list(id = "D23",             label = d23_marker,
         markers = d23_marker,        domains = c("D2", "D3")),
    list(id = "Pan-Cytokeratin", label = "Pan-Cytokeratin",
         markers = "Pan-Cytokeratin", domains = c("D4", "D5")),
    list(id = "HLA-DR",          label = "HLA-DR",
         markers = "HLA-DR",          domains = "D6"),
    list(id = "SMA",             label = "SMA",
         markers = "SMA",             domains = "D7")
  )
}

CELL_META <- locate_cell_metadata(core, get_arg("--cell-meta"))

message(sprintf("[fig2] HSSC RDS: %s", RDS_PATH))
message(sprintf("[fig2] BV dir:   %s", BV_ROOT))
message(sprintf("[fig2] Fig dir:  %s", FIG_DIR))
message(sprintf("[fig2] cell meta: %s",
                if (is.na(CELL_META)) "(not found)" else CELL_META))

# ----------------------------------------------------------------------------
# Publication theme (Nature biotech: theme_bw, 7 pt, mm units)
# ----------------------------------------------------------------------------
BASE_PT <- 7

# Xenium ROI maps are dense; use larger, fully opaque points so domain
# structure reads clearly in panels B / C / E (Fig1 uses 0.55 for sparse bins).
SPATIAL_DOMAIN_PT_SIZE  <- 0.45
SPATIAL_DOMAIN_PT_ALPHA <- 1
SPATIAL_DOMAIN_RASTER_DPI <- 600L
HE_RASTER_DPI <- 600L
# Whole-slice maps are ~18x denser than the ROI; keep points small and rasterize.
SPATIAL_COMPLETE_PT_SIZE  <- 0.08
SPATIAL_COMPLETE_MAX_W_MM <- 180
SPATIAL_COMPLETE_RASTER_DPI <- 450
# CODEX ROI spatial (G5): many cells per facet; rasterize to keep PDF size down.
G5_CODEX_RASTER_DPI <- 400

rasterise_spatial_layer <- function(layer,
                                    dpi = SPATIAL_DOMAIN_RASTER_DPI) {
  if (!requireNamespace("ggrastr", quietly = TRUE))
    stop("[fig2] ggrastr is required for Nature-resolution spatial PDFs.")
  ggrastr::rasterise(layer, dpi = dpi)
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
    z <- wesanderson::wes_palette("Zissou1")
    list(low = as.character(z[1]), mid = "white", high = as.character(z[5]))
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

HSSC_DOMAIN_LEVELS <- paste0("D", 1:12)   # 27 Nov 2026: 12 domains
# 27 Nov 2026: order domain labels by number (sort() would put D10-D12 before D2).
dom_sort <- function(x) {
  x <- unique(as.character(x))
  x[order(as.integer(base::sub("^D", "", x)))]
}

build_hssc_domain_palette <- function() {
  if (have_wes) {
    dj <- wesanderson::wes_palette("Darjeeling1")
    cav <- wesanderson::wes_palette("Cavalcanti1")
    zs <- wesanderson::wes_palette("Zissou1")
    br <- wesanderson::wes_palette("BottleRocket2")
    # D4/D5: adjacent sage greens (Cavalcanti1), distinct from gold D2/D3.
    cav_pair <- grDevices::colorRampPalette(cav[c(3, 4)], space = "Lab")(5L)
    c(D1 = as.character(dj[1]),
      D2 = as.character(dj[3]), D3 = as.character(dj[4]),
      D4 = as.character(cav_pair[2]), D5 = as.character(cav_pair[3]),
      D6 = as.character(zs[2]),
      D7 = as.character(br[4]),
      D8 = as.character(zs[1]),
      D9 = as.character(dj[2]),
      D10 = "#79402E", D11 = "#E6A0C4", D12 = "#35274A")   # 27 Nov 2026
  } else {
    setNames(strong_discrete(length(HSSC_DOMAIN_LEVELS)), HSSC_DOMAIN_LEVELS)
  }
}

HSSC_DOMAIN_PALETTE <- build_hssc_domain_palette()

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
  Myeloid     = c("Macrophage", "Monocyte", "cDC2", "mregDC", "pDC",
                  "Neutrophil", "Mast"),
  TCells      = c("CD4T", "CD8T", "Tprolif"),
  BPlasma     = c("B", "Plasma"))

MAIN_FIG_CT_LEVELS <- c(
  "Epithelial",
  "Fibroblast",
  "Plasma",
  "Macrophage",
  "Neutrophil",
  "CD4T",
  "CD8T",
  "SMC",
  "Endothelial")

GROUP_BASE_HUES <- c(
  Tumor       = "#C93312",  # Wes Royal1
  Fibroblast  = "#F98400",  # Wes Darjeeling1
  SMC         = "#C27D38",  # Wes Moonrise2
  Endothelial = "#000000",  # Wes Darjeeling2 (vessels)
  Myeloid     = "#3B9AB2",  # Wes Zissou1
  TCells      = "#02401B",  # Wes Cavalcanti1
  BPlasma     = "#6A3D9A")  # custom (Wes lacks strong purples)

GROUP_DISPLAY_LABELS <- c(
  Tumor       = "Tumor / epithelial",
  Fibroblast  = "Fibroblast / stromal",
  SMC         = "Vascular mural / SMC",
  Endothelial = "Endothelial",
  Myeloid     = "Myeloid",
  TCells      = "T cells",
  BPlasma     = "Plasma / B")

PANEL_I_MIN_MAX_MEAN_LOG1P <- 0.05

PANEL_I_EXPANDED_MARKERS <- list(
  Epithelial_intestinal = c("EPCAM", "KRT20"),
  Tumor_associated_epi  = c("MUC1", "MUC4"),
  Proliferation         = c("MKI67", "TOP2A"),
  SMC                   = c("PDGFRB", "MCAM"),
  Endothelial           = c("CDH5", "CLDN5"),
  Myeloid               = c("CD14", "CD68"),
  Plasma                = c("MZB1", "XBP1"),
  B_cell                = c("CD79A", "MS4A1")
)
PANEL_I_EXPANDED_GROUP_ORDER <- c(
  "Proliferation", "Plasma", "B_cell", "Epithelial_intestinal",
  "Tumor_associated_epi", "Myeloid", "SMC", "Endothelial")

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

PANEL_I_EXPANDED_DISPLAY_LABELS <- c(
  Epithelial_intestinal = "Epithelium",
  Tumor_associated_epi  = "Tumor mucin",
  Proliferation         = "Proliferation",
  SMC                   = "Mural",
  Endothelial           = "Endothelium",
  Myeloid               = "Myeloid",
  Plasma                = "Plasma",
  B_cell                = "B cell")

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
PANEL_DIMS <- list(
  A  = c(60,  60),
  B  = c(80,  60),
  C  = c(80,  60),
  D  = c(90,  65),
  E  = c(80,  60),
  F  = c(60,  65),
  G1 = c(75,  60),
  G2 = c(95,  50),
  G3 = c(80,  60),
  H  = c(60,  60),
  I  = c(90, 130),
  J  = c(80,  60)
)

# G4 / G5 wide CODEX panels: 2/3 of Nature double-column (180 mm).
FIG_W_G45_MM     <- 180 * 2 / 3
G45_FACET_NCOL   <- 5L
G45_LEGEND_SCALE <- FIG_W_G45_MM / 180

# With aspect.ratio = 1, facet height equals facet width.  If the PDF height is
# too small, ggplot shrinks the squares to fit vertically and leaves empty
# horizontal margin.  Derive height from width so the row of five panels spans
# the full figure width.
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
                     side_margin_mm = 14,  # y tick labels + "fold change"
                     bottom_mm = 4))
PANEL_G5_DIMS <- c(
  FIG_W_G45_MM,
  .g45_row_height_mm(FIG_W_G45_MM,
                     side_margin_mm = 6,   # spatial panels: no axis text
                     bottom_mm = 2,
                     legend_mm = 6 * G45_LEGEND_SCALE))

save_panel <- function(p, key) {
  dims <- PANEL_DIMS[[key]]
  if (is.null(dims))
    stop(sprintf("[fig2] no PANEL_DIMS entry for %s", key))
  fname <- list(
    A  = "Fig2_A_tissue_with_ROI.pdf",
    B  = "Fig2_B_BANKSY_K15.pdf",
    C  = "Fig2_C_HSSC_certified.pdf",
    D  = "Fig2_D_HSSC_tree.pdf",
    E  = "Fig2_E_scSHC_certified.pdf",
    F  = "Fig2_F_scSHC_tree.pdf",
    G1 = "Fig2_G1_CODEX_marker_heatmap.pdf",
    G2 = "Fig2_G2_CODEX_composition_stackedbar.pdf",
    G3 = "Fig2_G3_CODEX_celltype_spatial.pdf",
    H  = "Fig2_H_SPATCH_celltype_enrichment.pdf",
    I  = "Fig2_I_marker_signature_heatmap.pdf",
    J  = "Fig2_J_SPATCH_celltype_spatial.pdf"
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
    message(sprintf("[fig2] wrote %s", source_out))
  }
  message(sprintf("[fig2] wrote %s (%dx%d mm)", out, dims[1], dims[2]))
}

save_panel_custom <- function(p, fname, width_mm, height_mm) {
  out <- file.path(FIG_DIR, fname)
  ggsave(out, p,
         width  = width_mm,
         height = height_mm,
         units  = "mm",
         device = "pdf",
         limitsize = FALSE)
  source_data <- attr(p, "source_data", exact = TRUE)
  if (!is.null(source_data)) {
    source_out <- sub("\\.pdf$", "_source.rds", out)
    saveRDS(source_data, source_out)
    message(sprintf("[fig2] wrote %s", source_out))
  }
  message(sprintf("[fig2] wrote %s (%.1fx%.1f mm)", out, width_mm, height_mm))
}

.downsample_cells <- function(df, n_max = 50000L, strata_col = "state") {
  if (nrow(df) <= n_max) return(df)
  tab <- table(df[[strata_col]])
  n_take <- pmax(1L, round(n_max * as.numeric(tab) / sum(tab)))
  names(n_take) <- names(tab)
  idx <- unlist(lapply(names(tab), function(s) {
    ii <- which(df[[strata_col]] == s)
    k <- n_take[[s]]
    if (length(ii) <= k) return(ii)
    sample(ii, k)
  }), use.names = FALSE)
  df[idx, , drop = FALSE]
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
# Panel A -- registered H&E tissue image with ROI rectangle
# ============================================================================
.configure_magick_policy <- function() {
  policy_dir <- file.path(tempdir(), "imagemagick_spasigclust")
  dir.create(policy_dir, recursive = TRUE, showWarnings = FALSE)
  policy_file <- file.path(policy_dir, "policy.xml")
  if (!file.exists(policy_file)) {
    writeLines(c(
      '<?xml version="1.0" encoding="UTF-8"?>',
      '<policymap>',
      '  <policy domain="resource" name="width" value="500KP"/>',
      '  <policy domain="resource" name="height" value="500KP"/>',
      '  <policy domain="resource" name="area" value="100GP"/>',
      '  <policy domain="resource" name="memory" value="32GiB"/>',
      '  <policy domain="resource" name="map" value="64GiB"/>',
      '  <policy domain="resource" name="disk" value="128GiB"/>',
      '</policymap>'
    ), policy_file)
  }
  Sys.setenv(MAGICK_CONFIGURE_PATH = policy_dir)
}

read_he_resolution <- function(h5ad_path = XENIUM_H5AD) {
  if (!file.exists(h5ad_path))
    stop("[fig2] Xenium h5ad not found: ", h5ad_path)
  if (!requireNamespace("reticulate", quietly = TRUE))
    stop("[fig2] reticulate is required to read H&E resolution metadata.")
  Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
  reticulate::use_python(CELL2LOC_PY, required = TRUE)
  ad <- reticulate::import("anndata")
  obj <- ad$read_h5ad(h5ad_path, backed = "r")
  on.exit(try(obj$file$close(), silent = TRUE), add = TRUE)
  res <- as.numeric(reticulate::py_to_r(obj$uns[["H&E resolution"]]))
  if (length(res) == 1L) res <- rep(res, 2L)
  if (length(res) < 2L || any(!is.finite(res[1:2])) || any(res[1:2] <= 0))
    stop("[fig2] invalid uns['H&E resolution'] in ", h5ad_path)
  setNames(res[1:2], c("x", "y"))
}

load_he_thumbnail <- function(he_path = HE_PATH,
                              cache_png = HE_SOURCE_PNG,
                              cache_meta = HE_CACHE_META,
                              max_width = ceiling(
                                PANEL_DIMS$A[1] / 25.4 * HE_RASTER_DPI)) {
  if (!file.exists(he_path))
    stop("[fig2] COAD H&E not found: ", he_path)
  .configure_magick_policy()
  if (!requireNamespace("magick", quietly = TRUE))
    stop("[fig2] magick is required to render the COAD H&E.")

  source_info <- file.info(he_path)
  if (file.exists(cache_png) && file.exists(cache_meta)) {
    meta <- readRDS(cache_meta)
    cache_ok <- identical(normalizePath(he_path), meta$he_path) &&
      identical(as.numeric(source_info$size), meta$source_size) &&
      identical(as.numeric(source_info$mtime), meta$source_mtime) &&
      identical(as.integer(max_width), meta$max_width)
    if (isTRUE(cache_ok)) {
      return(list(
        img = magick::image_read(cache_png),
        orig_w = meta$orig_w,
        orig_h = meta$orig_h,
        max_width = meta$max_width
      ))
    }
  }

  message(sprintf("[fig2] downsampling H&E (%s) to %d px width",
                  basename(he_path), max_width))
  full <- magick::image_read(he_path)
  info <- magick::image_info(full)
  thumb <- magick::image_resize(full[1], sprintf("%dx", max_width))
  magick::image_write(thumb, cache_png, format = "png")
  meta <- list(
    he_path = normalizePath(he_path),
    source_size = as.numeric(source_info$size),
    source_mtime = as.numeric(source_info$mtime),
    orig_w = as.integer(info$width[1]),
    orig_h = as.integer(info$height[1]),
    max_width = as.integer(max_width)
  )
  saveRDS(meta, cache_meta)
  list(img = thumb, orig_w = meta$orig_w, orig_h = meta$orig_h,
       max_width = meta$max_width)
}

validate_he_extent <- function(he, resolution, tissue_x, tissue_y) {
  image_x <- c(0, he$orig_w * resolution[["x"]])
  image_y <- c(0, he$orig_h * resolution[["y"]])
  tol_x <- 0.01 * diff(image_x)
  tol_y <- 0.01 * diff(image_y)
  if (tissue_x[1] < image_x[1] - tol_x ||
      tissue_x[2] > image_x[2] + tol_x ||
      tissue_y[1] < image_y[1] - tol_y ||
      tissue_y[2] > image_y[2] + tol_y) {
    stop(sprintf(
      paste0("[fig2] H&E extent (%.1f x %.1f um) does not contain ",
             "Xenium tissue bounds x=(%.1f, %.1f), y=(%.1f, %.1f); ",
             "an affine registration is required."),
      image_x[2], image_y[2], tissue_x[1], tissue_x[2],
      tissue_y[1], tissue_y[2]))
  }
  list(image_x_um = image_x, image_y_um = image_y)
}

panel_A <- function(core, he_path = HE_PATH) {
  roi <- core$roi
  tissue_x <- as.numeric(roi$tissue_x_range %||% range(core$coords_qc[, 1]))
  tissue_y <- as.numeric(roi$tissue_y_range %||% range(core$coords_qc[, 2]))
  resolution <- read_he_resolution()
  he <- load_he_thumbnail(he_path)
  extent <- validate_he_extent(he, resolution, tissue_x, tissue_y)
  rgb <- grDevices::as.raster(he$img)
  roi_col <- if (have_wes) {
    as.character(wesanderson::wes_palette("Royal1")[1])
  } else {
    "#C93312"
  }

  p <- ggplot() +
    annotation_custom(
      grid::rasterGrob(
        rgb,
        width = unit(1, "npc"),
        height = unit(1, "npc"),
        interpolate = TRUE),
      xmin = extent$image_x_um[1], xmax = extent$image_x_um[2],
      ymin = -extent$image_y_um[2], ymax = -extent$image_y_um[1]) +
    annotate(
      "rect",
      xmin = roi$x_pxl_min, xmax = roi$x_pxl_max,
      ymin = -roi$y_pxl_max, ymax = -roi$y_pxl_min,
      fill = NA, colour = roi_col, linewidth = 0.7) +
    coord_cartesian(
      xlim = tissue_x,
      ylim = c(-tissue_y[2], -tissue_y[1]),
      expand = FALSE,
      clip = "on") +
    theme_pub_spatial() +
    theme(legend.position = "none")

  attr(p, "source_data") <- list(
    he_path = normalizePath(he_path),
    embedded_raster = normalizePath(HE_SOURCE_PNG),
    raster_dpi = HE_RASTER_DPI,
    original_pixels = c(width = he$orig_w, height = he$orig_h),
    he_resolution_um_per_px = resolution,
    image_extent_um = extent,
    tissue_x_range_um = tissue_x,
    tissue_y_range_um = tissue_y,
    roi = roi,
    transform = paste(
      "scale from image origin; display y = -y;",
      "x/y display scales stretched independently to fill square canvas"),
    h5ad_path = normalizePath(XENIUM_H5AD)
  )
  p
}

# ----------------------------------------------------------------------------
# Per-cell SPATCH annotation lookup (used by Panels B / C / E)
# ----------------------------------------------------------------------------
load_ct_per_cell <- function(core) {
  csv <- file.path(DIR_92, "per_cell_annotation.csv")
  if (!file.exists(csv)) return(NULL)
  pb <- read.csv(csv, stringsAsFactors = FALSE)
  m  <- match(core$cell_index$cell_id, pb$cell_id)
  out <- pb$annotation[m]
  out[is.na(out)] <- "Unknown"
  out
}

# Order a set of cluster labels so the legend reads as semantic groups:
# clusters majoring on Tumor first, then Fibroblast, then SMC, etc.; within
# each majority cell type sort by cluster size (largest first).
order_clusters_by_celltype <- function(cluster_labels, ct_per_cell) {
  cluster_labels <- as.character(cluster_labels)
  ct_per_cell    <- as.character(ct_per_cell)
  tab <- table(cluster = cluster_labels, ct = ct_per_cell, useNA = "no")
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
panel_B <- function(core, ct_per_cell, ct_palette) {
  coords <- core$coords_qc
  bs     <- as.character(as.integer(core$cl_labels))
  pal_named <- cluster_palette_by_celltype(bs, ct_per_cell, ct_palette,
                                            shade_range = 0.50)
  # 23 Nov 2026: re-shade candidates 9, 8 and 6 (see header); stop if the palette they replace has changed.
  # (values read from the 19 Nov Fig2_B legend, 3-decimal precision, so allow 2/255 per channel)
  stopifnot(max(abs(grDevices::col2rgb(unname(pal_named[c("9", "8", "6")])) -
                    grDevices::col2rgb(c("#012610", "#55A7BC", "#2B7183")))) <= 2)
  pal_named[c("9", "8", "6")] <- c("#749682", "#1E4D59", "#9DCDD9")
  lvl <- order_clusters_by_celltype(bs, ct_per_cell)
  pal_named <- pal_named[lvl]
  df <- data.frame(x = coords[, 1], y = -coords[, 2],
                   label = factor(bs, levels = lvl))
  p <- ggplot(df, aes(x = x, y = y, colour = label)) +
    rasterise_spatial_layer(
      geom_point(size = SPATIAL_DOMAIN_PT_SIZE, stroke = 0, shape = 16,
                 alpha = SPATIAL_DOMAIN_PT_ALPHA)) +
    scale_colour_manual(values = pal_named, name = NULL,
                        guide = guide_legend(
                          override.aes = list(size = 1.6, alpha = 1),
                          ncol = 2,
                          keywidth  = unit(2, "mm"),
                          keyheight = unit(2, "mm"))) +
    coord_cartesian(clip = "off") +
    theme_pub_spatial() +
    theme(legend.position = "right",
          legend.text = element_text(size = BASE_PT - 1L))
  attr(p, "source_data") <- list(
    plotted_data = df,
    palette = pal_named,
    raster_dpi = SPATIAL_DOMAIN_RASTER_DPI
  )
  p
}

# ============================================================================
# Panel C -- HSSC certified domains (7-domain Wes palette + uncert)
# ============================================================================
panel_C <- function(core, hssc_palette = HSSC_DOMAIN_PALETTE) {
  coords <- core$coords_qc
  cert   <- as.integer(core$hssc_cert)
  has_uncert <- any(cert == 0L)
  dom_lab <- ifelse(cert > 0L, paste0("D", cert), "uncert")
  lvl <- HSSC_DOMAIN_LEVELS
  pal_named <- hssc_palette[lvl]
  if (has_uncert) {
    pal_named <- c(pal_named, uncert = UNCERT_COL)
    lvl <- c(lvl, "uncert")
  }
  df <- data.frame(x = coords[, 1], y = -coords[, 2],
                   domain = factor(dom_lab, levels = lvl))
  p <- ggplot(df, aes(x = x, y = y, colour = domain)) +
    rasterise_spatial_layer(
      geom_point(size = SPATIAL_DOMAIN_PT_SIZE, stroke = 0, shape = 16,
                 alpha = SPATIAL_DOMAIN_PT_ALPHA)) +
    scale_colour_manual(values = pal_named, name = NULL,
                        guide = guide_legend(
                          override.aes = list(size = 1.6, alpha = 1),
                          ncol = 1,
                          keywidth  = unit(2, "mm"),
                          keyheight = unit(2, "mm"))) +
    coord_cartesian(clip = "off") +
    theme_pub_spatial() +
    theme(legend.position = "right")
  attr(p, "source_data") <- list(
    plotted_data = df,
    palette = pal_named,
    raster_dpi = SPATIAL_DOMAIN_RASTER_DPI
  )
  p
}

# ============================================================================
# Panel D -- HSSC tree + p-values (raw or SHC size-adjusted)
# ============================================================================
# SHC adjusted p-value (compare to nominal alpha): padj = (N-1)/(N_k-1) * p_k
.hssc_tree_adjusted_p <- function(node_table, n_total) {
  n_total <- as.numeric(n_total)
  n_v <- as.numeric(node_table$n_v)
  raw_p <- as.numeric(node_table$raw_p)
  adj <- (n_total - 1) / (n_v - 1) * raw_p
  adj[!is.finite(adj) | is.na(raw_p) | n_v <= 1L] <- NA_real_
  setNames(adj, node_table$node_id)
}

.panel_D_tree <- function(core, use_adjusted_p = FALSE) {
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
  p_map   <- if (use_adjusted_p) {
    .hssc_tree_adjusted_p(node_table, nrow(core$coords_qc))
  } else {
    setNames(node_table$raw_p, node_table$node_id)
  }
  sig_map <- setNames(node_table$significant, node_table$node_id)
  p_tag   <- if (use_adjusted_p) "p_adj" else "p"
  nodes <- data.frame(
    name    = as.character(nt$node_id),
    is_leaf = nt$is_leaf,
    disp_p  = unname(p_map[as.character(nt$node_id)]),
    sig     = unname(sig_map[as.character(nt$node_id)]),
    stringsAsFactors = FALSE
  )
  nodes$status <- ifelse(nodes$is_leaf, "leaf",
                  ifelse(!is.na(nodes$sig) & nodes$sig, "sig", "nsig"))
  nodes$label  <- ifelse(
    nodes$is_leaf, nodes$name,
    ifelse(is.na(nodes$disp_p), nodes$name,
           sprintf("%s\n%s=%.3f", nodes$name, p_tag, nodes$disp_p)))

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

panel_D <- function(core) {
  .panel_D_tree(core, use_adjusted_p = FALSE)
}

panel_D_adjustedpvalue <- function(core) {
  .panel_D_tree(core, use_adjusted_p = TRUE)
}

# ============================================================================
# Panel E -- scSHC certified domains (coloured by majority SPATCH cell type)
# ============================================================================
panel_E <- function(core, ct_per_cell, ct_palette) {
  coords <- core$coords_qc
  cert <- core$sc_cert %||% core$sc$certified
  if (is.null(cert))
    return(placeholder_panel("scSHC unavailable"))
  cert <- as.character(cert)
  pal_named <- cluster_palette_by_celltype(
    cluster_labels    = cert,
    cell_type_per_bin = ct_per_cell,
    ct_palette        = ct_palette,
    shade_range       = 0.45)
  lvl <- order_clusters_by_celltype(cert, ct_per_cell)
  pal_named <- pal_named[lvl]
  df <- data.frame(x = coords[, 1], y = -coords[, 2],
                   domain = factor(cert, levels = lvl))
  ggplot(df, aes(x = x, y = y, colour = domain)) +
    geom_point(size = SPATIAL_DOMAIN_PT_SIZE, stroke = 0, shape = 16,
               alpha = SPATIAL_DOMAIN_PT_ALPHA) +
    scale_colour_manual(values = pal_named, name = NULL,
                        guide = guide_legend(
                          override.aes = list(size = 1.6, alpha = 1),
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

.preferred_codex_roi_source <- function(sources) {
  for (p in c("roi_nearest_cell_px", "roi_cell_id_join", "roi_normalized_nn"))
    if (p %in% sources) return(p)
  NULL
}

load_codex_marker_mean_long <- function() {
  csv <- file.path(DIR_91, "codex_marker_intensity_long.csv")
  if (!file.exists(csv)) return(NULL)
  long <- read.csv(csv, stringsAsFactors = FALSE)
  if ("source" %in% colnames(long)) {
    preferred <- .preferred_codex_roi_source(unique(long$source))
    if (!is.null(preferred))
      long <- long[long$source == preferred, , drop = FALSE]
  }
  if (nrow(long) == 0L) return(NULL)
  long
}

load_codex_marker_z_long <- function() {
  long <- load_codex_marker_mean_long()
  if (is.null(long)) return(NULL)
  do.call(rbind, lapply(split(long, long$marker), function(d) {
    mu <- mean(d$mean_intensity, na.rm = TRUE)
    sd <- stats::sd(d$mean_intensity, na.rm = TRUE)
    if (is.na(sd) || sd == 0) sd <- 1
    d$z <- (d$mean_intensity - mu) / sd
    d
  }))
}

.domain_fc_vs_others <- function(mean_df, pseudocount = 0.5) {
  n <- nrow(mean_df)
  vapply(seq_len(n), function(i) {
    mu_j <- mean_df$mean_intensity[i]
    mu_o <- mean(mean_df$mean_intensity[-i], na.rm = TRUE)
    (mu_j + pseudocount) / (mu_o + pseudocount)
  }, numeric(1))
}

.codex_h5ad_cache <- new.env(parent = emptyenv())

load_codex_h5ad_cached <- function() {
  if (!is.null(.codex_h5ad_cache$X))
    return(list(X = .codex_h5ad_cache$X,
                coords = .codex_h5ad_cache$coords,
                markers = .codex_h5ad_cache$markers))
  if (!file.exists(CODEX_H5AD))
    stop("[fig2] CODEX h5ad not found: ", CODEX_H5AD)
  if (!requireNamespace("reticulate", quietly = TRUE))
    stop("[fig2] reticulate required for CODEX panel G5")
  Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
  reticulate::use_python(CELL2LOC_PY, required = TRUE)
  reticulate::py_run_string(paste(
    "def _fig2_slice(adata_X, rows, cols):",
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
  message(sprintf("[fig2] reading CODEX h5ad (%s) ...", basename(CODEX_H5AD)))
  adata <- ad$read_h5ad(CODEX_H5AD)
  obsm_keys <- tryCatch(
    unlist(reticulate::iterate(adata$obsm$keys())),
    error = function(e) character(0))
  if (!"spatial" %in% obsm_keys)
    stop("[fig2] obsm['spatial'] missing in CODEX h5ad")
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
  X <- reticulate::py_to_r(reticulate::py$`_fig2_slice`(
    adata$X, NULL,
    reticulate::np_array(seq_along(markers) - 1L)))
  storage.mode(X) <- "double"
  colnames(X) <- markers
  message(sprintf("[fig2]   -> %d cells x %d markers loaded",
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
    stop("[fig2] CODEX markers missing from h5ad: ", paste(miss, collapse = ", "))
  df <- data.frame(
    x_um = cx$coords[in_roi, 1],
    y_um = cx$coords[in_roi, 2],
    stringsAsFactors = FALSE)
  for (m in markers)
    df[[m]] <- cx$X[in_roi, m, drop = TRUE]
  df
}

build_domain_hull_polygons <- function(core) {
  coords <- core$coords_qc
  cert <- as.integer(core$hssc_cert)
  rows <- lapply(seq_along(HSSC_DOMAIN_LEVELS), function(d) {
    idx <- which(cert == d)
    if (length(idx) < 3L) return(NULL)
    x <- coords[idx, 1]
    y <- -coords[idx, 2]
    ii <- grDevices::chull(x, y)
    data.frame(
      domain = paste0("D", d),
      domain_color = unname(HSSC_DOMAIN_PALETTE[paste0("D", d)]),
      x = x[ii], y = y[ii],
      stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

G6_DOMAIN_BG_COL <- "#D8D8D8"

G3B_EPI_OUTLINE_COL <- "#E07A6A"
G3B_D1_HULL         <- "D1"
G3B_LOLLIPOP_FOCAL  <- "D1"
G3B_OTHER_BG_COL    <- "#D8D8D8"

.g3b_b_fraction_long <- function() {
  csv <- file.path(DIR_91, "codex_composition_by_domain.csv")
  if (!file.exists(csv)) return(NULL)
  comp <- read.csv(csv, stringsAsFactors = FALSE)
  if ("source" %in% colnames(comp)) {
    preferred <- .preferred_codex_roi_source(unique(comp$source))
    if (is.null(preferred)) {
      for (p in c("per_bin", "nearest_cell", "nearest_cell_px"))
        if (p %in% comp$source) {
          preferred <- p
          break
        }
    }
    if (!is.null(preferred))
      comp <- comp[comp$source == preferred, , drop = FALSE]
  }
  if (nrow(comp) == 0L) return(NULL)
  b <- comp[comp$cell_type == "B", c("domain", "n"), drop = FALSE]
  if (nrow(b) == 0L) return(NULL)
  out <- merge(data.frame(domain = HSSC_DOMAIN_LEVELS, stringsAsFactors = FALSE),
               b, by = "domain", all.x = TRUE)
  out$n[is.na(out$n)] <- 0L
  b_total <- sum(out$n)
  if (b_total <= 0L) return(NULL)
  out$frac <- out$n / b_total
  out$domain <- factor(out$domain, levels = HSSC_DOMAIN_LEVELS)
  out$domain_color <- unname(HSSC_DOMAIN_PALETTE[as.character(out$domain)])
  out$is_focal <- as.character(out$domain) == G3B_LOLLIPOP_FOCAL
  out
}

# ============================================================================
# Panel G1 -- CODEX marker-intensity heatmap (markers x certified domains)
# ============================================================================
panel_G1 <- function() {
  long <- load_codex_marker_z_long()
  if (is.null(long))
    return(placeholder_panel("run biological_verification.R"))
  long$domain <- factor(long$domain, levels = dom_sort(long$domain))
  long$marker <- factor(long$marker, levels = sort(unique(long$marker)))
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
  csv <- file.path(DIR_91, "codex_composition_by_domain.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R"))
  comp <- read.csv(csv, stringsAsFactors = FALSE)
  if ("source" %in% colnames(comp)) {
    preferred <- .preferred_codex_roi_source(unique(comp$source))
    if (is.null(preferred)) {
      for (p in c("per_bin", "nearest_cell", "nearest_cell_px"))
        if (p %in% comp$source) {
          preferred <- p
          break
        }
    }
    if (!is.null(preferred))
      comp <- comp[comp$source == preferred, , drop = FALSE]
  }
  totals <- aggregate(n ~ domain, comp, sum)
  comp <- merge(comp, totals, by = "domain", suffixes = c("", "_total"))
  comp$frac <- comp$n / comp$n_total
  present <- intersect(ct_levels, unique(comp$cell_type))
  comp <- comp[comp$cell_type %in% present, , drop = FALSE]
  # Stacked bar reads bottom-up, so reverse the factor so that the most
  # abundant cell type (Epithelial) plots at the bottom of each bar -- this
  # matches the top-down legend order shared with Panel G3.
  comp$cell_type <- factor(comp$cell_type, levels = rev(present))
  comp$domain    <- factor(comp$domain, levels = dom_sort(comp$domain))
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
  csv <- file.path(DIR_91, "codex_celltype_spatial.csv")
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

# ============================================================================
# Panel G3b -- CODEX B cells + epithelial spatial + B-fraction lollipop
# ============================================================================
panel_G3b_spatial <- function(core, ct_palette) {
  csv <- file.path(DIR_91, "codex_celltype_spatial_roi.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R"))
  ct <- read.csv(csv, stringsAsFactors = FALSE)
  if (nrow(ct) == 0L)
    return(placeholder_panel("no CODEX cells in ROI"))
  roi <- core$roi
  is_b   <- ct$cell_type == "B"
  is_epi <- ct$cell_type == "Epithelial"
  other  <- ct[!is_b & !is_epi, , drop = FALSE]
  epi    <- ct[is_epi, , drop = FALSE]
  b_df   <- ct[is_b, , drop = FALSE]
  b_col  <- unname(ct_palette[["B"]])
  if (is.na(b_col) || !nzchar(b_col))
    b_col <- GROUP_BASE_HUES["BPlasma"]

  hulls <- build_domain_hull_polygons(core)
  if (!is.null(hulls))
    hulls <- hulls[hulls$domain == G3B_D1_HULL, , drop = FALSE]

  p <- ggplot() +
    rasterise_spatial_layer(
      geom_point(data = other, aes(x = .data$x_um, y = -.data$y_um),
                 colour = G3B_OTHER_BG_COL, alpha = 0.35,
                 size = 0.25, stroke = 0, shape = 16)) +
    rasterise_spatial_layer(
      geom_point(data = epi, aes(x = .data$x_um, y = -.data$y_um),
                 colour = G3B_EPI_OUTLINE_COL,
                 size = 0.45, stroke = 0, shape = 16)) +
    rasterise_spatial_layer(
      geom_point(data = b_df, aes(x = .data$x_um, y = -.data$y_um),
                 colour = b_col, size = 0.65, stroke = 0, shape = 16))
  if (!is.null(hulls) && nrow(hulls) > 0L) {
    p <- p + geom_polygon(
      data = hulls,
      aes(x = .data$x, y = .data$y, group = .data$domain),
      inherit.aes = FALSE, fill = NA,
      colour = unname(HSSC_DOMAIN_PALETTE[G3B_D1_HULL]),
      linewidth = 0.35, linetype = "dashed")
  }
  p +
    coord_cartesian(xlim = c(roi$x_pxl_min, roi$x_pxl_max),
                    ylim = c(-roi$y_pxl_max, -roi$y_pxl_min),
                    expand = FALSE) +
    theme_pub_spatial() +
    theme(legend.position = "none")
}

panel_G3b_spatial_legend <- function(ct_palette) {
  b_col <- unname(ct_palette[["B"]])
  if (is.na(b_col) || !nzchar(b_col))
    b_col <- GROUP_BASE_HUES["BPlasma"]
  d1_col <- unname(HSSC_DOMAIN_PALETTE[G3B_D1_HULL])
  pt <- BASE_PT / ggplot2::.pt
  ggplot() +
    geom_point(aes(0.9, 1.2, colour = "Epithelial"), size = 1.8, stroke = 0) +
    geom_point(aes(0.9, 0.35, colour = "B cell"), size = 1.8, stroke = 0) +
    geom_segment(aes(x = 3.4, xend = 4.2, y = 0.35, yend = 0.35),
                 colour = d1_col, linewidth = 0.4, linetype = "dashed") +
    annotate("text", x = 1.15, y = 1.2, label = "Epithelial",
             hjust = 0, vjust = 0.5, size = pt, colour = "black") +
    annotate("text", x = 1.15, y = 0.35, label = "B cell",
             hjust = 0, vjust = 0.5, size = pt, colour = "black") +
    annotate("text", x = 4.45, y = 0.35, label = "D1",
             hjust = 0, vjust = 0.5, size = pt, colour = "black") +
    scale_colour_manual(
      values = c(Epithelial = G3B_EPI_OUTLINE_COL, `B cell` = b_col),
      guide = "none") +
    coord_cartesian(xlim = c(0.5, 5.6), ylim = c(0.05, 1.55), expand = FALSE,
                    clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0, 0, 1, 2, "mm"))
}

panel_G3b_lollipop <- function() {
  df <- .g3b_b_fraction_long()
  if (is.null(df) || nrow(df) == 0L)
    return(placeholder_panel("CODEX B composition missing"))
  ggplot(df, aes(x = .data$frac, y = .data$domain)) +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey70") +
    geom_segment(aes(y = .data$domain, yend = .data$domain, x = 0, xend = .data$frac,
                     colour = .data$domain_color),
                 linewidth = 0.25) +
    geom_point(aes(colour = .data$domain_color, size = .data$is_focal)) +
    scale_colour_identity(guide = "none") +
    scale_size_manual(values = c(`FALSE` = 0.6, `TRUE` = 1.2), guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.08)),
                       labels = scales::label_percent(accuracy = 1)) +
    theme_pub_base() +
    theme(aspect.ratio = NULL,
          axis.text.y = element_text(size = BASE_PT),
          axis.text.x = element_text(size = BASE_PT, angle = 90, hjust = 1),
          plot.margin = margin(1, 1, 1, 0.5, "mm")) +
    labs(x = "B cell\nshare", y = NULL)
}

panel_G3b <- function(core, ct_palette) {
  spatial <- panel_G3b_spatial(core, ct_palette)
  spatial_legend <- panel_G3b_spatial_legend(ct_palette)
  lollipop <- panel_G3b_lollipop()
  left <- patchwork::wrap_plots(
    spatial,
    spatial_legend,
    ncol = 1,
    heights = c(5, 0.9))
  p <- patchwork::wrap_plots(
    left,
    lollipop,
    nrow = 1,
    widths = c(3.4, 1))
  spatial_csv <- file.path(DIR_91, "codex_celltype_spatial_roi.csv")
  source_hull <- build_domain_hull_polygons(core)
  if (!is.null(source_hull))
    source_hull <- source_hull[
      source_hull$domain == G3B_D1_HULL, , drop = FALSE]
  attr(p, "source_data") <- list(
    codex_spatial = read.csv(spatial_csv, stringsAsFactors = FALSE),
    d1_hull = source_hull,
    b_fraction = .g3b_b_fraction_long(),
    raster_dpi = SPATIAL_DOMAIN_RASTER_DPI
  )
  p
}

# ============================================================================
# Panel G4 -- protein-group CODEX lollipop (FC vs others, 5 x 7 facets)
# ============================================================================
panel_G4 <- function(d23_marker = "CD163") {
  panels <- build_codex_protein_panels(d23_marker)
  long <- load_codex_marker_mean_long()
  if (is.null(long))
    return(placeholder_panel("run biological_verification.R"))
  domain_levels <- dom_sort(long$domain)
  domain_labels <- gsub("^D", "", domain_levels)
  rows <- lapply(panels, function(p) {
    mk <- p$markers
    sub <- long[long$marker == mk, , drop = FALSE]
    if (nrow(sub) == 0L) return(NULL)
    sub <- sub[order(as.integer(base::sub("^D", "", sub$domain))), , drop = FALSE]
    data.frame(
      protein_label = p$label,
      marker = mk,
      domain_raw = sub$domain,
      domain = gsub("^D", "", sub$domain),
      fc = .domain_fc_vs_others(sub),
      domain_color = unname(HSSC_DOMAIN_PALETTE[sub$domain]),
      is_focal = sub$domain %in% p$domains,
      stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, rows)
  if (is.null(df) || nrow(df) == 0L)
    return(placeholder_panel("domain-marker data missing"))
  df$domain <- factor(df$domain, levels = domain_labels)
  df$protein_label <- factor(
    df$protein_label,
    levels = vapply(panels, function(p) p$label, character(1)))
  # 28 Nov 2026: horizontal lollipops; domains on a shared y axis (D1 at the top), labelled once
  df$domain <- factor(df$domain_raw, levels = rev(domain_levels))
  ggplot(df, aes(x = fc, y = domain)) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.2,
               colour = "grey70") +
    geom_segment(aes(x = 0, xend = fc, yend = domain, colour = domain_color),
                 linewidth = 0.25) +
    geom_point(aes(colour = domain_color,
                   size = ifelse(is_focal, "focal", "other"))) +
    facet_wrap(~ protein_label, ncol = length(panels), scales = "free_x") +
    scale_colour_identity() +
    scale_size_manual(values = c(other = 0.7, focal = 1.3), guide = "none") +
    scale_x_continuous(breaks = function(lim) {   # v2: about three breaks from 0
                         b <- pretty(c(0, lim[2]), n = 3)
                         b[b >= 0 & b <= lim[2]]
                       },
                       labels = function(x) formatC(x, format = "g"),
                       expand = expansion(mult = c(0.05, 0.08))) +
    theme_pub_base() +
    scale_y_discrete(expand = expansion(add = 0.3)) +   # v3
    theme(aspect.ratio = 1,   # v3
          strip.text = element_text(size = BASE_PT, lineheight = 0.9,
                                    margin = margin(0.4, 0, 0.4, 0, "mm")),   # v3
          panel.spacing = unit(1.5 * G45_LEGEND_SCALE, "mm")) +
    labs(x = "fold change", y = NULL)
}

# ============================================================================
# Panel G5 -- CODEX spatial protein abundance (5 facets, ROI bbox)
# ============================================================================
panel_G5 <- function(core, d23_marker = "CD163") {
  panels <- build_codex_protein_panels(d23_marker)
  roi_df <- tryCatch(
    load_codex_roi_intensities(core),
    error = function(e) {
      warning("[fig2] G5: ", conditionMessage(e))
      NULL
    })
  if (is.null(roi_df) || nrow(roi_df) == 0L)
    return(placeholder_panel("CODEX h5ad / ROI cells unavailable"))
  roi <- core$roi
  panel_labels <- vapply(panels, function(p) p$label, character(1))
  long <- do.call(rbind, lapply(panels, function(p) {
    mk <- p$markers
    if (!mk %in% colnames(roi_df)) return(NULL)
    data.frame(
      x_um = roi_df$x_um,
      y_um = roi_df$y_um,
      intensity = roi_df[[mk]],
      protein_label = p$label,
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
      size = 0.4, stroke = 0, shape = 16,
      alpha = SPATIAL_DOMAIN_PT_ALPHA,
      raster.dpi = G5_CODEX_RASTER_DPI)
  } else {
    warning("[fig2] ggrastr unavailable; plotting vector points (large G5 PDF)")
    geom_point(size = 0.4, stroke = 0, shape = 16,
               alpha = SPATIAL_DOMAIN_PT_ALPHA)
  }
  ggplot(long, aes(x = x_um, y = -y_um, colour = intensity_norm)) +
    pt_layer +
    scale_colour_gradientn(colours = wes_continuous(64),
                           limits = c(0, 1), oob = scales::squish,
                           name = NULL,
                           guide = guide_colorbar(
                             barwidth  = unit(40 * G45_LEGEND_SCALE, "mm"),
                             barheight = unit(2 * G45_LEGEND_SCALE, "mm"))) +
    coord_cartesian(xlim = c(roi$x_pxl_min, roi$x_pxl_max),
                    ylim = c(-roi$y_pxl_max, -roi$y_pxl_min),
                    expand = FALSE) +
    facet_wrap(~ protein_label, ncol = length(panels)) +
    theme_pub_spatial() +
    theme(strip.text = element_text(size = BASE_PT, lineheight = 0.9),
          panel.spacing = unit(1.5 * G45_LEGEND_SCALE, "mm"),
          legend.position = "bottom",
          legend.direction = "horizontal",
          legend.box = "horizontal",
          legend.key.size = unit(2.5 * G45_LEGEND_SCALE, "mm"),
          legend.margin = margin(t = 1 * G45_LEGEND_SCALE, unit = "mm"))
}

# ============================================================================
# Panel G6 -- HSSC domain spatial indicators (7 facets, ROI bbox)
# Discrete Wes domain colours on grey background (distinct from G5 gradient).
# ============================================================================
panel_G6 <- function(core, hssc_palette = HSSC_DOMAIN_PALETTE) {
  coords <- core$coords_qc
  cert <- as.integer(core$hssc_cert)
  roi <- core$roi
  x_all <- coords[, 1]
  y_all <- -coords[, 2]
  bg <- do.call(rbind, lapply(HSSC_DOMAIN_LEVELS, function(dom) {
    data.frame(x = x_all, y = y_all, domain = dom, stringsAsFactors = FALSE)
  }))
  bg$domain <- factor(bg$domain, levels = HSSC_DOMAIN_LEVELS)
  fg_rows <- lapply(HSSC_DOMAIN_LEVELS, function(dom) {
    d <- as.integer(sub("^D", "", dom))
    idx <- which(cert == d)
    if (length(idx) == 0L) return(NULL)
    data.frame(
      x = x_all[idx], y = y_all[idx],
      domain = dom,
      colour = unname(hssc_palette[dom]),
      stringsAsFactors = FALSE)
  })
  fg <- do.call(rbind, fg_rows)
  if (is.null(fg) || nrow(fg) == 0L)
    return(placeholder_panel("no certified HSSC domains"))
  fg$domain <- factor(fg$domain, levels = HSSC_DOMAIN_LEVELS)
  ggplot() +
    geom_point(data = bg, aes(x = x, y = y),
               colour = G6_DOMAIN_BG_COL, size = SPATIAL_DOMAIN_PT_SIZE * 0.65,
               stroke = 0, shape = 16, alpha = 0.55) +
    geom_point(data = fg, aes(x = x, y = y, colour = I(colour)),
               size = SPATIAL_DOMAIN_PT_SIZE, stroke = 0, shape = 16,
               alpha = SPATIAL_DOMAIN_PT_ALPHA) +
    facet_wrap(~ domain, ncol = length(HSSC_DOMAIN_LEVELS)) +
    coord_cartesian(xlim = c(roi$x_pxl_min, roi$x_pxl_max),
                    ylim = c(-roi$y_pxl_max, -roi$y_pxl_min),
                    expand = FALSE) +
    theme_pub_spatial() +
    theme(strip.text = element_text(size = BASE_PT, lineheight = 0.9),
          panel.spacing = unit(1.5, "mm"),
          legend.position = "none")
}

# ============================================================================
# Panel H -- SPATCH per-bin cell-type log2 O/E heatmap
# Row order + row-label colour are inherited from the shared CT_PALETTE
# and CT_LEVELS so the cell-type identity reads consistently between
# Panel H (enrichment) and Panel J (spatial map).
# ============================================================================
.panel_H_plot <- function(ct_palette, ct_levels_use,
                          coloured_labels = FALSE, transposed = FALSE) {
  csv <- file.path(DIR_92, "annotation_by_domain_long.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R"))
  long <- read.csv(csv, stringsAsFactors = FALSE)
  if (!("log2OE" %in% colnames(long)))
    return(placeholder_panel("annotation CSV missing log2OE"))
  present <- intersect(ct_levels_use, unique(long$cell_type))
  if (length(present) == 0L)
    return(placeholder_panel("no cell types for Panel H"))
  long <- long[long$cell_type %in% present, , drop = FALSE]
  domain_levels <- dom_sort(long$domain)
  if (transposed) {
    long$cell_type <- factor(long$cell_type, levels = present)
    long$domain    <- factor(long$domain,    levels = domain_levels)
  } else {
    # Heatmap convention: largest abundance at the top -> reverse factor levels
    # so that level[1] (Epithelial) plots at the top of the y-axis.
    long$cell_type <- factor(long$cell_type, levels = rev(present))
    long$domain    <- factor(long$domain,    levels = domain_levels)
  }
  lim <- min(.symmetric_winsorized_lim(long$log2OE, q = 0.75), 2)
  wes_div <- wes_diverging_fill()
  fill_scale <- scale_fill_gradient2(
    low = wes_div$low, mid = wes_div$mid, high = wes_div$high,
    midpoint = 0, limits = c(-lim, lim),
    oob = scales::squish,
    name = "log2 O/E",
    guide = guide_colorbar(barwidth = unit(2, "mm"),
                           barheight = unit(20, "mm")))
  if (transposed) {
  p <- ggplot(long, aes(x = cell_type, y = domain, fill = log2OE)) +
    geom_tile() +
    fill_scale +
    theme_pub_heatmap() +
    theme(aspect.ratio = 1,
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                     colour = "black", face = "plain"),
          axis.text.y = element_text(colour = "black", face = "plain")) +
    labs(x = NULL, y = NULL)
  } else {
  p <- ggplot(long, aes(x = domain, y = cell_type, fill = log2OE)) +
    geom_tile() +
    fill_scale +
    theme_pub_heatmap() +
    labs(x = NULL, y = NULL)
  if (coloured_labels) {
    if (!requireNamespace("ggtext", quietly = TRUE))
      return(placeholder_panel("install ggtext for Panel H2"))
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
    p <- p + theme(axis.text.y = element_text(colour = ytick_cols, face = "bold"))
  }
  }
  p
}

panel_H <- function(ct_palette, ct_levels) {
  main_levels <- MAIN_FIG_CT_LEVELS[MAIN_FIG_CT_LEVELS %in% ct_levels]
  .panel_H_plot(ct_palette, main_levels,
                coloured_labels = FALSE, transposed = TRUE)
}

# Panel H2 -- full SPATCH cell-type log2 O/E (all CT_LEVELS, as in NC D5).
panel_H_expanded <- function(ct_palette, ct_levels) {
  .panel_H_plot(ct_palette, ct_levels, coloured_labels = TRUE)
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
panel_I <- function(group_hues = GROUP_BASE_HUES) {
  csv <- file.path(DIR_93, "marker_by_domain_long.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R"))
  if (!requireNamespace("ggtext", quietly = TRUE))
    return(placeholder_panel("install ggtext for Panel I"))
  long <- read.csv(csv, stringsAsFactors = FALSE)
  long$domain <- factor(long$domain, levels = dom_sort(long$domain))
  group_levels <- intersect(names(CELLTYPE_GROUPS), unique(long$group))
  long <- long[long$group %in% group_levels, , drop = FALSE]

  marker_max <- tapply(long$mean_log1p, long$marker, max, na.rm = TRUE)
  keep_markers <- names(marker_max)[
    is.finite(marker_max) & marker_max >= PANEL_I_MIN_MAX_MEAN_LOG1P]
  long <- long[long$marker %in% keep_markers, , drop = FALSE]
  if (nrow(long) == 0L)
    return(placeholder_panel("no marker passes Panel I filter"))

  group_levels <- intersect(names(CELLTYPE_GROUPS), unique(long$group))
  long$group <- factor(long$group, levels = group_levels)
  long <- long[order(long$group, match(long$marker, unique(long$marker))), ]
  marker_levels <- unique(long$marker)
  long$marker   <- factor(long$marker, levels = marker_levels)

  long$z_domain <- ave(long$mean_log1p, long$marker, FUN = function(x) {
    s <- sd(x, na.rm = TRUE)
    if (!is.finite(s) || s == 0) return(rep(0, length(x)))
    (x - mean(x, na.rm = TRUE)) / s
  })

  marker_group  <- long$group[match(marker_levels, long$marker)]
  marker_cols   <- unname(group_hues[as.character(marker_group)])

  # Per-row coloured labels via HTML spans.
  label_html <- sprintf(
    "<span style='color:%s;'><b>%s</b></span>",
    marker_cols, as.character(marker_levels))
  names(label_html) <- as.character(marker_levels)

  # Per-facet coloured strip labels: rename factor levels so each level
  # carries its own HTML colour wrapper, then render with element_markdown.
  strip_cols   <- unname(group_hues[group_levels])
  strip_labels <- unname(GROUP_DISPLAY_LABELS[group_levels])
  strip_labels[is.na(strip_labels)] <- group_levels[is.na(strip_labels)]
  strip_html   <- sprintf(
    "<span style='color:%s;'><b>%s</b></span>",
    strip_cols, strip_labels)
  long$group <- factor(strip_html[as.integer(long$group)],
                       levels = strip_html)

  lim <- max(1, min(.symmetric_winsorized_lim(long$z_domain, q = 0.95), 2))

  ggplot(long, aes(x = .data$domain, y = .data$marker,
                   fill = .data$z_domain)) +
    geom_tile() +
    facet_grid(group ~ ., scales = "free_y", space = "free_y",
               switch = "y") +
    scale_y_discrete(labels = label_html) +
    scale_fill_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426",
                         midpoint = 0, limits = c(-lim, lim),
                         oob = scales::squish,
                         name = "row\nz-score",
                         guide = guide_colorbar(barwidth = unit(2, "mm"),
                                                barheight = unit(20, "mm"))) +
    theme_pub_heatmap() +
    theme(strip.placement   = "outside",
          strip.text.y.left = ggtext::element_markdown(
            angle = 0, hjust = 1, size = BASE_PT - 1L),
          axis.text.y       = ggtext::element_markdown()) +
    labs(x = NULL, y = NULL)
}

# ============================================================================
# Panel I (expanded) -- transposed dot matrix (genes x domains).
# ============================================================================
panel_I_expanded <- function(group_labels = PANEL_I_EXPANDED_DISPLAY_LABELS) {
  csv <- file.path(DIR_93, "marker_by_domain_long.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R"))
  raw <- read.csv(csv, stringsAsFactors = FALSE)

  group_levels <- intersect(PANEL_I_EXPANDED_GROUP_ORDER, unique(raw$group))
  long <- raw[raw$group %in% group_levels, , drop = FALSE]
  keep <- vapply(seq_len(nrow(long)), function(i) {
    long$marker[i] %in% PANEL_I_EXPANDED_MARKERS[[long$group[i]]]
  }, logical(1))
  long <- long[keep, , drop = FALSE]
  if (nrow(long) == 0L)
    return(placeholder_panel("no curated markers in marker_by_domain_long.csv"))

  marker_levels <- unlist(lapply(group_levels, function(g) {
    intersect(PANEL_I_EXPANDED_MARKERS[[g]],
              unique(long$marker[long$group == g]))
  }), use.names = FALSE)
  domain_levels <- dom_sort(long$domain)
  long$marker <- factor(as.character(long$marker), levels = marker_levels)
  long$domain <- factor(long$domain, levels = domain_levels)

  long$z_score <- ave(long$mean_log1p, long$marker, FUN = function(x) {
    s <- sd(x, na.rm = TRUE)
    if (!is.finite(s) || s == 0) return(rep(0, length(x)))
    (x - mean(x, na.rm = TRUE)) / s
  })

  n_genes <- length(marker_levels)
  n_domains <- length(domain_levels)
  long$marker_idx <- as.integer(long$marker)
  long$domain_idx <- as.integer(long$domain)

  gene_idx <- setNames(seq_len(n_genes), marker_levels)
  group_ann <- do.call(rbind, lapply(group_levels, function(g) {
    genes <- intersect(PANEL_I_EXPANDED_MARKERS[[g]], marker_levels)
    idx <- unname(gene_idx[genes])
    data.frame(
      label = unname(group_labels[[g]]),
      xmin  = min(idx) - 0.5,
      xmax  = max(idx) + 0.5,
      x_mid = mean(idx),
      stringsAsFactors = FALSE)
  }))

  lim <- max(1, min(.symmetric_winsorized_lim(long$z_score, q = 0.95), 2))
  y_panel_top <- n_domains + 0.5
  bracket_ymin <- y_panel_top + 0.10
  bracket_ymax <- y_panel_top + 0.28
  label_y <- y_panel_top + 0.55
  group_sep_x <- seq(2.5, n_genes - 0.5, by = 2)
  group_sep <- data.frame(x = group_sep_x)

  ggplot(long, aes(x = .data$marker_idx, y = .data$domain_idx,
                   colour = .data$z_score, size = .data$z_score)) +
    geom_segment(data = group_sep,
                 aes(x = .data$x, xend = .data$x, y = 0.5, yend = bracket_ymax),
                 inherit.aes = FALSE, colour = "grey40", linewidth = 0.35) +
    geom_point(shape = 16) +
    geom_rect(data = group_ann,
              aes(xmin = .data$xmin, xmax = .data$xmax,
                  ymin = bracket_ymin, ymax = bracket_ymax),
              inherit.aes = FALSE, fill = NA, colour = "grey55",
              linewidth = 0.25) +
    geom_text(data = group_ann,
              aes(x = .data$x_mid, y = label_y, label = .data$label),
              inherit.aes = FALSE, size = BASE_PT / ggplot2::.pt,
              colour = "black", fontface = "plain", vjust = 0) +
    scale_x_continuous(breaks = seq_len(n_genes), labels = marker_levels,
                       expand = expansion(mult = c(0.02, 0.02))) +
    scale_y_continuous(breaks = seq_len(n_domains), labels = domain_levels,
                       expand = expansion(mult = c(0.02, 0.02))) +
    scale_colour_gradientn(colours = wes_continuous(64),
                           name = "z-score",
                           limits = c(-lim, lim),
                           oob = scales::squish) +
    scale_size_continuous(range = c(0.5, 3.5), guide = "none") +
    coord_fixed(ratio = n_domains / n_genes,
                xlim = c(0.5, n_genes + 0.5),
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
          legend.title      = element_text(size = BASE_PT),
          legend.text       = element_text(size = BASE_PT),
          legend.key.width  = unit(8, "mm"),
          legend.key.height = unit(2, "mm"),
          plot.margin       = margin(t = 12, r = 2, b = 2, l = 2, "mm")) +
    labs(x = NULL, y = NULL)
}

# ============================================================================
# Panel J -- SPATCH per-bin transcriptomic cell-type spatial scatter
# (the transcriptomic sister of Panel G3 -- bins coloured by SPATCH's
# Visium HD bin h5ad obs$annotation column, restricted to the ROI).
# ============================================================================
panel_J <- function(core, ct_palette, ct_levels) {
  csv <- file.path(DIR_92, "per_cell_annotation.csv")
  if (!file.exists(csv))
    return(placeholder_panel("run biological_verification.R"))
  bn <- read.csv(csv, stringsAsFactors = FALSE)
  bn$cell_type <- bn$annotation
  bn$x_um <- bn$x_pxl
  bn$y_um <- bn$y_pxl
  roi <- core$roi
  present <- intersect(ct_levels, unique(bn$cell_type))
  bn <- bn[bn$cell_type %in% present, , drop = FALSE]
  bn$cell_type <- factor(bn$cell_type, levels = present)
  pal <- ct_palette[present]
  ggplot(bn, aes(x = x_um, y = -y_um, colour = cell_type)) +
    geom_point(size = SPATIAL_DOMAIN_PT_SIZE, stroke = 0, shape = 16,
               alpha = SPATIAL_DOMAIN_PT_ALPHA) +
    scale_colour_manual(values = pal, name = NULL, drop = FALSE,
                        guide = guide_legend(
                          override.aes = list(size = 1.6, alpha = 1),
                          ncol = 1,
                          keywidth  = unit(2, "mm"),
                          keyheight = unit(2, "mm"))) +
    coord_cartesian(xlim = c(roi$x_pxl_min, roi$x_pxl_max),
                    ylim = c(-roi$y_pxl_max, -roi$y_pxl_min),
                    expand = FALSE) +
    theme_pub_spatial() +
    theme(legend.position = "right",
          legend.text = element_text(size = BASE_PT - 1L))
}

# ============================================================================
# Whole-slice SPATCH cell-type spatial (sister to Panel J, tissue-wide)
# ============================================================================
.complete_spatch_placeholder <- function(msg) {
  list(plot = placeholder_panel(msg),
       width_mm = SPATIAL_COMPLETE_MAX_W_MM,
       height_mm = SPATIAL_COMPLETE_MAX_W_MM * 0.75,
       n_cells = 0L)
}

panel_complete_spatch <- function(cell_df, ct_palette, ct_levels,
                                  hq_only = TRUE) {
  if (is.null(cell_df) || nrow(cell_df) == 0L)
    return(.complete_spatch_placeholder("cell_metadata.csv missing"))
  df <- cell_df
  if (hq_only)
    df <- df[df$high_quality == 1L, , drop = FALSE]
  df <- df[!is.na(df$annotation) & nzchar(df$annotation), , drop = FALSE]
  if (nrow(df) == 0L)
    return(.complete_spatch_placeholder("no annotated cells"))
  present <- intersect(ct_levels, unique(df$annotation))
  df <- df[df$annotation %in% present, , drop = FALSE]
  df$cell_type <- factor(df$annotation, levels = present)
  pal <- ct_palette[present]
  xr <- range(df$x_pxl, na.rm = TRUE)
  yr <- range(df$y_pxl, na.rm = TRUE)
  aspect <- diff(xr) / max(diff(yr), 1e-9)
  width_mm <- SPATIAL_COMPLETE_MAX_W_MM
  height_mm <- round(width_mm / aspect, 1)

  pt_layer <- if (requireNamespace("ggrastr", quietly = TRUE)) {
    ggrastr::geom_point_rast(
      size = SPATIAL_COMPLETE_PT_SIZE, stroke = 0, shape = 16,
      alpha = SPATIAL_DOMAIN_PT_ALPHA,
      raster.dpi = SPATIAL_COMPLETE_RASTER_DPI)
  } else {
    warning("[fig2] ggrastr unavailable; plotting vector points (slow PDF)")
    geom_point(size = SPATIAL_COMPLETE_PT_SIZE, stroke = 0, shape = 16,
               alpha = SPATIAL_DOMAIN_PT_ALPHA)
  }

  list(
    plot = ggplot(df, aes(x = x_pxl, y = -y_pxl, colour = cell_type)) +
      pt_layer +
      scale_colour_manual(values = pal, name = NULL, drop = FALSE,
                          guide = guide_legend(
                            override.aes = list(size = 1.6, alpha = 1),
                            ncol = 1,
                            keywidth  = unit(2, "mm"),
                            keyheight = unit(2, "mm"))) +
      coord_cartesian(xlim = xr,
                      ylim = c(-max(yr), -min(yr)),
                      expand = FALSE) +
      theme_pub_spatial() +
      theme(legend.position = "right",
            legend.text = element_text(size = BASE_PT - 1L)),
    width_mm = width_mm,
    height_mm = height_mm,
    n_cells = nrow(df))
}

# ============================================================================
# Render and save each panel as its own PDF
# ============================================================================
cell_df <- if (!is.na(CELL_META) && file.exists(CELL_META)) {
  read.csv(CELL_META, stringsAsFactors = FALSE)
} else {
  warning("[fig2] cell_metadata.csv not found (tried RDS roi_json and latest 02_roi/)")
  NULL
}

# --- Build the shared cell-type palette + canonical level order ---------
.spatch_ct  <- character(0)
.spatch_csv <- file.path(DIR_92, "per_cell_annotation.csv")
if (file.exists(.spatch_csv))
  .spatch_ct <- read.csv(.spatch_csv, stringsAsFactors = FALSE)$annotation
.codex_ct  <- character(0)
.codex_csv <- file.path(DIR_91, "codex_celltype_spatial.csv")
if (file.exists(.codex_csv))
  .codex_ct <- read.csv(.codex_csv, stringsAsFactors = FALSE)$cell_type
.cellmeta_ct <- character(0)
if (!is.null(cell_df) && nrow(cell_df) > 0L)
  .cellmeta_ct <- cell_df$annotation[cell_df$high_quality == 1L]
.ct_abundance <- table(c(.spatch_ct, .codex_ct, .cellmeta_ct))
storage.mode(.ct_abundance) <- "integer"

CT_PALETTE <- build_celltype_palette(setNames(as.integer(.ct_abundance),
                                              names(.ct_abundance)))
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

CT_PER_CELL <- load_ct_per_cell(core)
if (is.null(CT_PER_CELL))
  CT_PER_CELL <- rep("Unknown", nrow(core$coords_qc))

message("[fig2] Building + saving panels A-J, G4, G5, G6 ...")
if (want_panel("A"))
  save_panel(panel_A(core), "A")
if (want_panel("B"))
  save_panel(panel_B(core, CT_PER_CELL, CT_PALETTE), "B")
if (want_panel("C"))
  save_panel(panel_C(core), "C")
if (want_panel("D")) {
  save_panel(panel_D(core), "D")
  save_panel_custom(
    panel_D_adjustedpvalue(core),
    "Fig2_D_HSSC_tree_adjustedpvalue.pdf",
    PANEL_DIMS$D[1], PANEL_DIMS$D[2])
}
if (want_panel("E"))
  save_panel(panel_E(core, CT_PER_CELL, CT_PALETTE), "E")
if (want_panel("F"))
  save_panel(panel_F(core), "F")
if (want_panel("G1"))
  save_panel(panel_G1(), "G1")
if (want_panel("G2"))
  save_panel(panel_G2(CT_PALETTE, CT_LEVELS), "G2")
if (want_panel("G3"))
  save_panel(panel_G3(core, CT_PALETTE, CT_LEVELS), "G3")
if (want_panel("G3B"))
  save_panel_custom(
    panel_G3b(core, CT_PALETTE),
    "Fig2_G3b_CODEX_B_epi_domains.pdf",
    45, 50)
if (want_panel("G4") || want_panel("G5")) {
  for (d23_marker in c("DomainSpecific")) {   # 27 Nov 2026: only the set used in the figure
    suffix <- switch(d23_marker, CD163 = "", MPO = "_MPO", DomainSpecific = "_DomainSpecific")
    n_fac <- length(build_codex_protein_panels(d23_marker))
    w_g45 <- if (identical(d23_marker, "DomainSpecific")) 144 else FIG_W_G45_MM
    g4_dims <- c(w_g45, .g45_row_height_mm(w_g45, ncol = n_fac,   # v3: the 27 Nov size (144 x 35.8 mm)
                                           side_margin_mm = 14, bottom_mm = 9))
    g5_dims <- c(w_g45, .g45_row_height_mm(w_g45, ncol = n_fac,
                                           side_margin_mm = 6, bottom_mm = 2,
                                           legend_mm = 6 * G45_LEGEND_SCALE))
    if (want_panel("G4"))
      save_panel_custom(
        panel_G4(d23_marker),
        paste0("Fig2_G4_CODEX_lollipop", suffix, ".pdf"),
        g4_dims[1], g4_dims[2])
    if (want_panel("G5"))
      save_panel_custom(
        panel_G5(core, d23_marker),
        paste0("Fig2_G5_CODEX_spatial", suffix, ".pdf"),
        g5_dims[1], g5_dims[2])
  }
}
if (want_panel("G6"))
  save_panel_custom(
    panel_G6(core),
    "Fig2_G6_HSSC_domain_indicators.pdf",
    180, 32)
if (want_panel("H")) {
  save_panel(panel_H(CT_PALETTE, CT_LEVELS), "H")
  save_panel_custom(
    panel_H_expanded(CT_PALETTE, CT_LEVELS),
    "Fig2_H2_SPATCH_celltype_enrichment.pdf",
    85, 130)
}
if (want_panel("I")) {
  save_panel(panel_I(GROUP_BASE_HUES), "I")
  save_panel_custom(
    panel_I_expanded(),
    "Fig2_I_expanded_marker_signature_heatmap.pdf",
    120, 78)
}
if (want_panel("J"))
  save_panel(panel_J(core, CT_PALETTE, CT_LEVELS), "J")

if (want_panel("COMPLETE")) {
  complete <- panel_complete_spatch(cell_df, CT_PALETTE, CT_LEVELS)
  message(sprintf("[fig2] whole-slice SPATCH map: %d HQ cells",
                  complete$n_cells %||% 0L))
  save_panel_custom(
    complete$plot,
    "Fig2_Complete_SPATCH_celltype_spatial.pdf",
    complete$width_mm,
    complete$height_mm)
}

# 27 Nov 2026: marker-selection table for the DomainSpecific set: fold change of each CODEX marker in each domain
# vs the mean of the other domains (the G4 statistic) and the domain where it peaks.
if (want_panel("G4")) {
  .long <- load_codex_marker_mean_long()
  .sel <- do.call(rbind, lapply(split(.long, .long$marker), function(d) {
    d <- d[order(as.integer(base::sub("^D", "", d$domain))), , drop = FALSE]
    d$fc_vs_others <- .domain_fc_vs_others(d)
    d$peak_domain <- d$domain[which.max(d$fc_vs_others)]
    d
  }))
  .sel$in_domain_specific_set <- .sel$marker %in%
    vapply(CODEX_DOMAIN_SPECIFIC_PANELS, function(p) p$markers, character(1))
  write.csv(.sel, file.path(FIG_DIR, "Fig2_G4_CODEX_marker_selection_source.csv"), row.names = FALSE)
  message("[fig2] wrote ", file.path(FIG_DIR, "Fig2_G4_CODEX_marker_selection_source.csv"))
}
message("[fig2] all panels written to ", FIG_DIR)
