#!/usr/bin/env Rscript
# =============================================================================
# 20260625_v0.2.4_VisiumHD_OV_NegativControl_MakeFigure.R
# -----------------------------------------------------------------------------
# Negative-control demonstration: HSSC-certified domains D2 (Epithelial-tumor)
# and D4 (Fibroblast-stroma) are each oversegmented by BANKSY (K=15) into 2-3
# children whose cell-type composition and SPATCH transcriptomic enrichment
# are indistinguishable from each other and from the parent HSSC domain.
#
# Outputs six PDFs in
#   results/{DATE_CODE}_v0.2.4_VisiumHD_OV_NegativeControl/figures/
# named
#   Fig_NC_D{X}_regions.pdf                90 x 50 mm
#   Fig_NC_D{X}_CODEX_composition.pdf      90 x 55 mm
#   Fig_NC_D{X}_SPATCH_enrichment.pdf      90 x dynamic mm
# for X in {2, 4}.
#
# Inputs (all already on disk -- no rerun of biological_verification.R):
#   - HSSC results RDS (coords_qc, hssc_cert, bs_labels, bin_index)
#   - per_bin_annotation.csv (SPATCH transcriptomic cell type per certified bin)
#   - codex_celltype_spatial.csv (167K CODEX cells with x_um, y_um, cell_type)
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

# -----------------------------------------------------------------------------
# Paths
# -----------------------------------------------------------------------------
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results")
DATE_CODE    <- format(Sys.Date(), "%Y%m%d")
BV_ROOT      <- file.path(RESULTS_ROOT,
                          paste0(DATE_CODE, "_v0.2.4_VisiumHD_OV_biological_verification"))
DIR_81       <- file.path(BV_ROOT, "81_CODEX")
DIR_82       <- file.path(BV_ROOT, "82_scRNAseq")
OUT_DIR      <- get_arg("--out-dir") %||%
                file.path(RESULTS_ROOT,
                          paste0(DATE_CODE, "_v0.2.4_VisiumHD_OV_NegativeControl"),
                          "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

locate_core_rds <- function() {
  pat <- "^[0-9]{8}_spaSigClustHC_(VisiumHD_OV|OV_VisiumHD)_v0\\.2\\.4_SpatialSHC_ROI_BANKSY_K=[0-9]+$"
  cand <- list.files(RESULTS_ROOT, pattern = pat, full.names = TRUE)
  cand <- sort(cand, decreasing = TRUE)
  for (d in cand) {
    rds <- file.path(d, "ov_visiumhd_results.rds")
    if (file.exists(rds)) return(rds)
  }
  NA_character_
}
RDS_PATH <- get_arg("--rds") %||% locate_core_rds()
if (is.na(RDS_PATH) || !file.exists(RDS_PATH))
  stop("[NC] No HSSC results RDS found.")

FOCAL_DOMAINS <- c(2L, 4L)
NN_RADIUS_UM  <- 12

# CODEX h5ad (per-cell protein intensities).  Read once per run to compute
# the per-BANKSY-child marker signature in the negative-control panel.
CODEX_H5AD <- file.path(PROJECT_ROOT,
  "data/spatch/ov_hd_ffpe/codex/proteome/proteome/adata_codex.h5ad")
CELL2LOC_PY <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"

message(sprintf("[NC] HSSC RDS:  %s", RDS_PATH))
message(sprintf("[NC] BV dir:    %s", BV_ROOT))
message(sprintf("[NC] Out dir:   %s", OUT_DIR))

# -----------------------------------------------------------------------------
# Theme (Nature biotech: theme_bw, 7 pt, mm units)
# -----------------------------------------------------------------------------
BASE_PT <- 7

have_wes <- requireNamespace("wesanderson", quietly = TRUE)
if (!have_wes)
  warning("[NC] wesanderson not installed; falling back to blue-white-red.")

wes_diverging_fill <- function() {
  if (have_wes) {
    dj2 <- wesanderson::wes_palette("Darjeeling2")
    roy <- wesanderson::wes_palette("Royal1")
    list(low = as.character(dj2[2]), mid = "white", high = as.character(roy[2]))
  } else {
    list(low = "#3B4CC0", mid = "white", high = "#B40426")
  }
}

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
# Semantic cell-type palette (mirrors MakeFigure1.R)
# -----------------------------------------------------------------------------
CELLTYPE_GROUPS <- list(
  Tumor       = c("Epithelial"),
  Fibroblast  = c("Fibroblast"),
  SMC         = c("SMC"),
  Endothelial = c("Endothelial"),
  Myeloid     = c("Macrophage", "Monocyte", "DC", "Neutrophil", "Mast"),
  TCells      = c("CD4T", "CD8T", "Treg", "T"),
  BPlasma     = c("B", "Plasma"),
  NKCells     = c("NK"))

GROUP_BASE_HUES <- c(
  Tumor       = "#C93312",
  Fibroblast  = "#F98400",
  SMC         = "#C27D38",
  Endothelial = "#000000",
  Myeloid     = "#3B9AB2",
  TCells      = "#02401B",
  BPlasma     = "#6A3D9A",
  NKCells     = "#EBCC2A")
UNCERT_COL <- "#BDBDBD"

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
core <- readRDS(RDS_PATH)
coords_qc <- core$coords_qc
hssc      <- as.integer(core$hssc_cert)
bs        <- as.integer(core$bs_labels)

pb_csv <- file.path(DIR_82, "per_bin_annotation.csv")
ct_csv <- file.path(DIR_81, "codex_celltype_spatial.csv")
if (!file.exists(pb_csv) || !file.exists(ct_csv))
  stop("[NC] Required CSVs missing. Run biological_verification.R first.")

pb     <- read.csv(pb_csv, stringsAsFactors = FALSE)
codex  <- read.csv(ct_csv, stringsAsFactors = FALSE)

CT_PER_BIN <- pb$cell_type[match(core$bin_index$bin_idx_in_h5ad,
                                  pb$bin_idx_in_h5ad)]
CT_PER_BIN[is.na(CT_PER_BIN)] <- "Unknown"

# -----------------------------------------------------------------------------
# 2. Palette (shared with Figure 1)
# -----------------------------------------------------------------------------
ct_abund <- table(c(pb$cell_type, codex$cell_type))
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

HSSC_PAL   <- cluster_palette_by_celltype(
  paste0("D", ifelse(hssc > 0L, hssc, NA_integer_)),
  CT_PER_BIN, CT_PALETTE, shade_range = 0.40)
BANKSY_PAL <- cluster_palette_by_celltype(
  as.character(bs), CT_PER_BIN, CT_PALETTE, shade_range = 0.50)

# -----------------------------------------------------------------------------
# 3. CODEX projection to bins (true nearest-bin, radius-clipped)
# -----------------------------------------------------------------------------
# IMPORTANT: RANN::nn2(searchtype = "radius", k = 1) does NOT return the
# *nearest* in-radius point -- it returns *some* in-radius point, which
# disagrees with the canonical biological_verification.R projection
# (BV uses bucket-based true-nearest, then radius-clip; that build wrote
# codex_composition_by_domain.csv).  We use k=1 standard NN and then
# clip by NN_RADIUS_UM so per-domain composition here matches Fig1_G2.
if (!requireNamespace("RANN", quietly = TRUE))
  stop("[NC] RANN required for CODEX projection.")
message(sprintf("[NC] Projecting %d CODEX cells onto %d bins (radius %.0f um) ...",
                nrow(codex), nrow(coords_qc), NN_RADIUS_UM))
# Snapshot the CODEX-h5ad-row index BEFORE any filtering so we can later
# slice the protein intensity matrix loaded by load_codex_intensity_matrix.
# `codex` was read from codex_celltype_spatial.csv which preserves the
# h5ad row order (one row per CODEX cell, no reordering in section 8.1).
codex$orig_row <- seq_len(nrow(codex))
nn <- RANN::nn2(coords_qc, query = as.matrix(codex[, c("x_um", "y_um")]),
                k = 1L)
keep <- nn$nn.dists[, 1] <= NN_RADIUS_UM
codex$bin_idx   <- ifelse(keep, nn$nn.idx[, 1], NA_integer_)
codex$hssc_cert <- ifelse(keep, hssc[nn$nn.idx[, 1]], NA_integer_)
codex$bs_label  <- ifelse(keep, bs[nn$nn.idx[, 1]],   NA_integer_)
codex <- codex[!is.na(codex$bin_idx), , drop = FALSE]
message(sprintf("[NC]   -> %d CODEX cells inside the bin field", nrow(codex)))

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
  if (is.na(raw_p) || is.na(n_v) || n_v <= 1L ||
      is.na(n_total) || n_total <= 1L)
    return(NA_real_)
  (as.numeric(n_total) - 1) / (as.numeric(n_v) - 1) * as.numeric(raw_p)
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
  if (is.null(cr) || is.null(ot) || is.null(nt))
    stop("[NC] HSSC tree unavailable for split-group panel")
  if (focal_dom < 1L || focal_dom > length(cr))
    stop(sprintf("[NC] invalid focal domain D%d", focal_dom))
  node_id <- cr[[focal_dom]]$node_id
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
    node_id = node_id,
    group_a = bs_left,
    group_b = bs_right,
    raw_p = raw_p,
    p_adj = p_adj
  )
}

panel_regions <- function(focal_dom, children) {
  split <- .hssc_domain_split_groups(core, bs, focal_dom)
  split_children <- unique(as.integer(c(split$group_a, split$group_b)))
  children <- unique(as.integer(children))
  children <- children[children %in% split_children]
  if (length(children) == 0L)
    children <- split_children
  use_per_bs <- length(children) <= 2L

  if (use_per_bs) {
    child_chr <- as.character(children)
    child_lab <- sprintf("BS %s", child_chr)
    bs_to_category <- function(b) sprintf("BS %s", as.integer(b))
  } else {
    lab_a <- sprintf("Group A (BS%s)", paste(split$group_a, collapse = "+"))
    lab_b <- sprintf("Group B (BS%s)", paste(split$group_b, collapse = "+"))
    bs_to_category <- function(b) {
      b <- as.integer(b)
      ifelse(b %in% split$group_a, lab_a,
             ifelse(b %in% split$group_b, lab_b, NA_character_))
    }
    child_lab <- NULL
  }

  in_dom <- hssc == focal_dom
  xlim <- range(coords_qc[, 1])
  ylim <- range(-coords_qc[, 2])
  pad  <- 0.02 * max(diff(xlim), diff(ylim))
  xlim <- xlim + c(-pad, pad)
  ylim <- ylim + c(-pad, pad)
  BG_COL <- "#E8E8E8"

  hssc_col <- unname(HSSC_PAL[paste0("D", focal_dom)])
  lab_hssc   <- sprintf("Certified D%d", focal_dom)
  lab_banksy <- "Candidate refinement"
  lab_codex  <- "CODEX cell context"
  panel_levels <- c(lab_hssc, lab_banksy, lab_codex)

  bg_df <- data.frame(
    x = coords_qc[, 1], y = -coords_qc[, 2],
    category = "background", layer = "bg", stringsAsFactors = FALSE)

  fg1 <- data.frame(
    x = coords_qc[in_dom, 1], y = -coords_qc[in_dom, 2],
    category = paste0("D", focal_dom), layer = "fg",
    stringsAsFactors = FALSE)

  in_child <- in_dom & as.integer(bs) %in% children
  fg2 <- data.frame(
    x = coords_qc[in_child, 1], y = -coords_qc[in_child, 2],
    category = bs_to_category(bs[in_child]), layer = "fg",
    stringsAsFactors = FALSE)

  ce <- codex[codex$hssc_cert == focal_dom, , drop = FALSE]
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
    pal <- c(
      background = BG_COL,
      setNames(hssc_col, paste0("D", focal_dom)),
      setNames(unname(BANKSY_PAL[child_chr]), child_lab),
      CT_PALETTE[ct_present])
  } else {
    col_a <- .banksy_group_colour(split$group_a, BANKSY_PAL)
    col_b <- .banksy_group_colour(split$group_b, BANKSY_PAL)
    banksy_breaks <- c(lab_a, lab_b)
    pal <- c(
      background = BG_COL,
      setNames(hssc_col, paste0("D", focal_dom)),
      setNames(col_a, lab_a),
      setNames(col_b, lab_b),
      CT_PALETTE[ct_present])
  }
  cat_breaks <- c(paste0("D", focal_dom), banksy_breaks, ct_present)

  all_df$category <- factor(all_df$category,
                             levels = c("background", cat_breaks))
  all_df$layer    <- factor(all_df$layer, levels = c("bg", "fg"))
  all_df <- all_df[order(all_df$panel_idx, all_df$layer, all_df$category), ]
  all_df$size_class <- ifelse(all_df$panel == lab_codex & all_df$layer == "fg",
                               "cell", "bin")

  pval_lab <- sprintf("p = %.3f\np_adj = %.3f", split$raw_p, split$p_adj)
  pval_df <- data.frame(
    panel_idx = match(lab_banksy, panel_levels),
    x = xlim[2] - 0.012 * diff(xlim),
    y = ylim[2] - 0.012 * diff(ylim),
    label = pval_lab,
    stringsAsFactors = FALSE)

  p <- ggplot(all_df, aes(x = .data$x, y = .data$y,
                          colour = .data$category,
                          size = .data$size_class)) +
    geom_point(stroke = 0, shape = 16) +
    geom_label(data = pval_df, aes(x = .data$x, y = .data$y,
                                   label = .data$label),
               inherit.aes = FALSE, hjust = 1, vjust = 1,
               size = BASE_PT / ggplot2::.pt,
               colour = "black", fill = "white", alpha = 0.92,
               linewidth = 0.25, label.padding = unit(1, "mm"),
               fontface = "bold", lineheight = 0.95) +
    facet_wrap(~ panel_idx, ncol = 3,
               labeller = ggplot2::as_labeller(panel_labeller)) +
    scale_colour_manual(values = pal, breaks = cat_breaks, name = NULL,
                        guide = guide_legend(
                          override.aes = list(size = 1.6),
                          keywidth  = unit(2, "mm"),
                          keyheight = unit(2, "mm"),
                          nrow = 2, byrow = TRUE)) +
    scale_size_manual(values = c(bin = 0.40, cell = 0.55),
                      guide = "none") +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
    theme_pub_spatial() +
    theme(legend.position = "bottom",
          legend.box      = "horizontal",
          legend.box.just = "center",
          panel.spacing   = unit(2, "mm"),
          strip.text      = element_text(size = BASE_PT))
  attr(p, "source_data") <- list(
    panel = sprintf("Fig_NC_D%d_regions", focal_dom),
    plot_data = all_df,
    p_value_label = pval_df,
    split = split,
    children = children,
    palette = pal
  )
  p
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

# Lazy load of the CODEX h5ad's intensity matrix (167K cells x 16 markers).
# Cached so the D2 + D4 calls share one read.  We deliberately do NOT
# normalize here -- we will z-score per marker using mu / sigma computed
# across the 6 HSSC domains (Panel G1 convention) so the colour scale is
# directly comparable to Figure 1's Panel G1.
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
  bin_mask <- hssc == focal_dom
  ct_dom   <- CT_PER_BIN[bin_mask]
  bs_dom   <- bs[bin_mask]
  ct_all   <- CT_PER_BIN[CT_PER_BIN != "Unknown"]
  global   <- prop.table(table(ct_all))
  ct_use   <- intersect(CT_LEVELS, names(global))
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
  wes_div <- wes_diverging_fill()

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
    scale_colour_gradient2(low = wes_div$low, mid = wes_div$mid,
                           high = wes_div$high,
                           midpoint = 0, limits = c(-lim, lim),
                           oob = scales::squish,
                           name = "log2 O/E",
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
  attr(p, "source_data") <- list(
    panel = sprintf("Fig_NC_D%d_SPATCH_enrichment", focal_dom),
    plot_data = rows,
    grid_data = grid_df,
    ct_use = ct_use,
    children = children,
    log2OE_limit = lim,
    fill_palette = wes_div
  )
  list(plot = p, width_mm = dims$width_mm, height_mm = dims$height_mm,
       n_ct = n_ct, n_child = n_child)
}

# -----------------------------------------------------------------------------
# 6. Render loop
# -----------------------------------------------------------------------------
for (focal in FOCAL_DOMAINS) {
  bin_mask <- hssc == focal
  bs_in    <- bs[bin_mask]
  children <- as.integer(names(sort(table(bs_in), decreasing = TRUE)))
  message(sprintf("[NC] D%d: %d bins, BANKSY children = %s",
                  focal, sum(bin_mask),
                  paste(children, collapse = ",")))

  p1 <- panel_regions(focal, children)
  save_pdf(p1, sprintf("Fig_NC_D%d_regions.pdf", focal), 90, 65)

  p2 <- panel_codex_composition(focal, children)
  save_pdf(p2, sprintf("Fig_NC_D%d_CODEX_composition.pdf", focal), 90, 55)

  comp_test <- composition_chisq_per_child(focal, children)
  save_composition_test(comp_test, focal)

  p3 <- panel_spatch_enrichment(focal, children)
  save_pdf(p3$plot, sprintf("Fig_NC_D%d_SPATCH_enrichment.pdf", focal),
           p3$width_mm, p3$height_mm)

  p4 <- panel_codex_marker_signature(focal, children)
  save_pdf(p4, sprintf("Fig_NC_D%d_marker_signature.pdf", focal), 90, 75)
}
message("[NC] done. Outputs in: ", OUT_DIR)
