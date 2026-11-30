#!/usr/bin/env Rscript
# 20261127_v0.2.4_Xenium5K_COAD_HCtree_12Domains.R
# 27 Nov 2026 copy of scripts/20261123_v0.2.4_Xenium5K_COAD_HCtree_D7D8_reshade.R (md5 c3981ca6) for the 25 Nov
# attempt-cap rerun (COAD 12 domains). Changes: core = results/20261125_v0.2.5.2_COADFigures_12Domains/core_export
# (nodes 22, 19 and 23 now rejected); biological verification from the same folder; SigDoTS levels D1-D12 with the
# 12-domain map palette (read from the 27 Nov Fig2_C_HSSC_certified_source.rds); the tree's sanity check expects no
# raw-only nodes (was 22 and 23); DOMAIN_CHILDREN is empty, so the candidate-level CODEX panels of S21/S22 are not
# redrawn (they use only candidates 1, 2, 13 and 6, 8, 10 and are unchanged). Outputs in
# results/20261127_v0.2.5.2_COADFigures_12Domains_Panels/figures/tree_sankey/. Candidate colours unchanged.
# ----- header of the 23 Nov copy -----

# 20261123_v0.2.4_Xenium5K_COAD_HCtree_D7D8_reshade.R
# 23 Nov 2026 copy of scripts/20261121_v0.2.4_Xenium5K_COAD_HCtree_D7D8_remake.R (Guanao, 23 Nov: "yes, re-shade").
# Changes: candidates 9, 8 and 6 take the re-shaded colours of main panel b (..._MakeFigure_PanelB_Reshade.R):
# 9 #012610 -> #749682, 8 #55A7BC -> #1E4D59, 6 #2B7183 -> #9DCDD9; they reach the Sankey strata/flows and the tree
# leaves. Outputs in results/20261123_v0.2.5.2_COADFigures_MergedDomainColours/. Inputs and everything else unchanged
# (the D7/D8 CODEX panels are redrawn with the same seeds and do not use candidate colours).
# ----- header of the 21 Nov copy -----
# 20261121_v0.2.4_Xenium5K_COAD_HCtree_D7D8_remake.R
# 21 Nov 2026 copy of scripts/20261119_v0.2.4_Xenium5K_COAD_HCtree_D6_NegativeControl_remake.R (Guanao, 21 Nov: the red
# box goes on the nodes where only the adjusted p fails to reject, so remake the two CODEX supplementary figures for
# the D7 node and the D8 node). Changes: DOMAIN_CHILDREN = new D7 (candidates 1, 2, 13; node 22) and new D8 (6, 8, 10;
# node 23); the composition test is computed for both (the published D7 CSV was for old D7 = 2, 14, 13, 1; Monte Carlo
# seed 1 + domain); outputs in results/20261121_v0.2.5.2_FloorRerun_COADFigures_MergedDomains/; inputs as in the 19 Nov copy.
# ----- header of the 19 Nov copy -----
# 20261119_v0.2.4_Xenium5K_COAD_HCtree_D6_NegativeControl_remake.R
# 19 Nov 2026 copy of scripts/20260625_v0.2.4_Xenium5K_COAD_HCtree_D6_NegativeControl_remake.R (md5 2c7ed9bd,
# jsb1) for the valid-budget floor rerun (COAD 9 domains). Changes: inputs = the patched result
# (results/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget/COAD/core_export) and today's biological
# verification and panel sources (results/20261119_v0.2.5.2_FloorRerun_COADFigures); outputs there; SigDoTS
# levels D1-D9; the tree's sanity check now expects raw-only nodes 22 and 23 (was 24 and 25); tree p-value labels
# get extra digits only where rounding would cross alpha (helper loaded with that one change). The old D6/D7
# candidate panels are skipped (DOMAIN_CHILDREN empty): they depend only on the unchanged candidate domains.
# Nature-style remakes for the Xenium5K COAD HSSC hierarchy and D6 negative
# control. Inputs are pinned to the 20260625/20260626 v0.2.4 result set.
# The script uses the study-provided CODEX annotations and registered
# coordinates; nearest-neighbor projection transfers only Xenium domain IDs.
# nolint start: object_usage_linter

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggalluvial)
  library(patchwork)
})

invisible(utils::globalVariables(c(
  "banksy_domain", "cell_type", "child", "cramers_v", "display",
  "domain_label", "fraction", "n_cells", "n_label", "q_label",
  "sigdots_domain", "significant", "stratum", "v_label",
  "x", "xend", "y", "yend", "z"
)))

`%||%` <- function(a, b) {
  if (!is.null(a) && length(a) > 0L) a else b
}

# -----------------------------------------------------------------------------
# Pinned inputs and outputs
# -----------------------------------------------------------------------------
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results")
CORE_RDS <- file.path(
  RESULTS_ROOT, "20261125_v0.2.5.2_COADFigures_12Domains", "core_export", "coad_xenium5k_results.rds"
)
FIG_ROOT <- file.path(RESULTS_ROOT, "20261119_v0.2.5.2_FloorRerun_COADFigures")
BV_ROOT <- file.path(RESULTS_ROOT, "20261125_v0.2.5.2_COADFigures_12Domains", "biological_verification")   # 27 Nov
TREE_IN_DIR <- file.path(FIG_ROOT, "figures", "figure2")              # 19 Nov panel sources (inputs)
OUT_ROOT <- file.path(RESULTS_ROOT, "20261127_v0.2.5.2_COADFigures_12Domains_Panels")   # 27 Nov outputs
TREE_OUT_DIR <- file.path(OUT_ROOT, "figures", "tree_sankey")
NC_OUT_DIR <- TREE_OUT_DIR   # 27 Nov: no CODEX panels drawn
PUBLISHED_NC_DIR <- file.path(
  RESULTS_ROOT,
  "20260626_v0.2.4_Xenium5K_COAD_NegativeControl",
  "figures"
)
PER_CELL_CSV <- file.path(
  BV_ROOT, "92_annotation", "per_cell_annotation.csv"
)
CODEX_CELL_CSV <- file.path(
  BV_ROOT, "91_CODEX", "codex_celltype_spatial.csv"
)
D7_COMPOSITION_TEST_CSV <- file.path(
  PUBLISHED_NC_DIR, "Fig_NC_D7_composition_test.csv"
)
CELL_META_CSV <- file.path(
  RESULTS_ROOT,
  "20260625_v0.2.4_coad_xenium",
  "02_roi", "cell_metadata.csv"
)
REFERENCE_BANKSY_RDS <- file.path(
  TREE_IN_DIR, "Fig2_B_BANKSY_K15_source.rds"
)
REFERENCE_SIGDOTS_RDS <- file.path(   # 27 Nov: the 12-domain map from ..._MakeFigure_12Domains.R
  OUT_ROOT, "figures", "figure2", "Fig2_C_HSSC_certified_source.rds"
)
CODEX_H5AD <- file.path(
  PROJECT_ROOT,
  "data/spatch/coad_xenium/codex/proteome/proteome/adata_codex.h5ad"
)
HCTREE_HELPER <- file.path(
  "/home/guanao/.cursor/skills/hctree-plot",
  "scripts", "hctree_plot.R"
)
CELL2LOC_PY <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"

required_files <- c(
  CORE_RDS, PER_CELL_CSV, CODEX_CELL_CSV, D7_COMPOSITION_TEST_CSV,
  CELL_META_CSV,
  REFERENCE_BANKSY_RDS, REFERENCE_SIGDOTS_RDS, CODEX_H5AD, HCTREE_HELPER
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop("Missing required input(s): ", paste(missing_files, collapse = ", "))
}
dir.create(TREE_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(NC_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
# 19 Nov 2026: p-value labels get extra significant digits only when rounding would put the shown value on the
# other side of alpha (p_adj 0.0498 printed as "0.05"; now "0.0498"). Every other label is unchanged.
format_p_alpha_g <- function(p, digits = 2L, alpha = 0.05) {
  out <- formatC(p, digits = digits, format = "g")
  for (i in seq_along(p)) {
    d <- digits
    while (is.finite(p[i]) && d < 6L &&
           (suppressWarnings(as.numeric(out[i])) < alpha) != (p[i] < alpha)) {
      d <- d + 1L
      out[i] <- formatC(p[i], digits = d, format = "g")
    }
  }
  out
}
.helper_src <- paste(readLines(HCTREE_HELPER), collapse = "\n")
.helper_old <- c(
  "adjusted_labels <- formatC(\n    tested_data$adjusted_p, digits = 2, format = \"g\"\n  )",
  "raw_labels <- formatC(\n      tested_data$raw_p, digits = 2, format = \"g\"\n    )")
.helper_new <- c(
  "adjusted_labels <- format_p_alpha_g(tested_data$adjusted_p, digits = 2L)",
  "raw_labels <- format_p_alpha_g(tested_data$raw_p, digits = 2L)")
for (.k in seq_along(.helper_old)) {
  if (lengths(regmatches(.helper_src, gregexpr(.helper_old[.k], .helper_src, fixed = TRUE))) != 1L)
    stop("hctree helper changed: label code not found exactly once")
  .helper_src <- sub(.helper_old[.k], .helper_new[.k], .helper_src, fixed = TRUE)
}
eval(parse(text = .helper_src), envir = globalenv())

BASE_PT <- 7
ALPHA <- 0.05
# 19 Nov 2026: old D6 (candidates 7, 9, 6, 8, 10) and old D7 (2, 14, 13, 1) are now split; their candidate
# panels depend only on the unchanged candidate domains, so this copy skips them (published panels reused).
DOMAIN_CHILDREN <- list()   # 27 Nov 2026: CODEX panels for candidates 1, 2, 13 and 6, 8, 10 unchanged; not redrawn
NN_RADIUS <- 4
MONTE_CARLO_B <- 10000L

TREE_HEIGHT_MM <- 145
SANKEY_HEIGHT_MM <- TREE_HEIGHT_MM
COMPOSITION_HEIGHT_MM <- 43
MARKER_HEIGHT_MM <- 51
TEST_HEIGHT_MM <- 51
stopifnot(
  COMPOSITION_HEIGHT_MM + MARKER_HEIGHT_MM + TEST_HEIGHT_MM ==
    TREE_HEIGHT_MM
)

TREE_BASE <- file.path(TREE_OUT_DIR, "Fig2_D_HSSC_tree_remake")
SANKEY_BASE <- file.path(
  TREE_OUT_DIR, "Fig2_BC_BANKSY15_to_SigDoTS_sankey_remake"
)

panel_output_base <- function(focal_domain, panel_name) {
  file.path(
    NC_OUT_DIR,
    sprintf("Fig_NC_D%d_%s_remake", focal_domain, panel_name)
  )
}

# -----------------------------------------------------------------------------
# Nature-style themes and export
# -----------------------------------------------------------------------------
nature_theme <- function(base_size = BASE_PT) {
  theme_bw(base_size = base_size) +
    theme(
      text = element_text(size = base_size, colour = "black"),
      axis.title = element_text(size = base_size, colour = "black"),
      axis.text = element_text(size = base_size, colour = "black"),
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size),
      strip.text = element_text(size = base_size),
      panel.grid = element_blank(),
      plot.margin = margin(1, 1, 1, 1, "mm")
    )
}

save_nature_plot <- function(
    plot,
    output_base,
    source_data,
    width_mm = 90,
    height_mm,
    dpi = 600) {
  if (width_mm > 180 || height_mm > 170) {
    stop("Nature figure dimensions cannot exceed 180 x 170 mm.")
  }
  ggsave(
    paste0(output_base, ".pdf"),
    plot = plot,
    device = "pdf",
    width = width_mm / 25.4,
    height = height_mm / 25.4,
    units = "in",
    limitsize = FALSE
  )
  ggsave(
    paste0(output_base, ".png"),
    plot = plot,
    device = "png",
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = dpi,
    limitsize = FALSE
  )
  source_data$dimensions_mm <- c(width = width_mm, height = height_mm)
  saveRDS(source_data, paste0(output_base, ".rds"), compress = "xz")
  message(sprintf(
    "[COAD remake] wrote %s.{pdf,png,rds} (%.0f x %.0f mm)",
    output_base, width_mm, height_mm
  ))
  invisible(output_base)
}

format_p_value <- function(p) {
  if (!is.finite(p)) return("")
  if (p == 0) return("0")
  if (p < 0.001) return(formatC(p, format = "e", digits = 1))
  formatC(p, format = "f", digits = 3)
}

# -----------------------------------------------------------------------------
# Load and validate the pinned data
# -----------------------------------------------------------------------------
message("[COAD remake] loading hierarchy and verification inputs")
core <- readRDS(CORE_RDS)
per_cell <- read.csv(PER_CELL_CSV, stringsAsFactors = FALSE)
codex_all <- read.csv(CODEX_CELL_CSV, stringsAsFactors = FALSE)
cell_metadata <- read.csv(CELL_META_CSV, stringsAsFactors = FALSE)
reference_banksy <- readRDS(REFERENCE_BANKSY_RDS)
reference_sigdots <- readRDS(REFERENCE_SIGDOTS_RDS)

if (is.null(core$hssc$observed_tree) || is.null(core$hssc$node_table)) {
  stop("The core RDS does not contain the stored HSSC hierarchy.")
}
if (length(core$hssc_cert) != nrow(core$coords_qc) ||
    length(core$cl_labels) != nrow(core$coords_qc)) {
  stop("Core label vectors do not match coords_qc.")
}
if (!all(c("cell_id", "annotation") %in% names(per_cell))) {
  stop("The per-cell annotation CSV lacks cell_id or annotation.")
}
if (!all(c("x_um", "y_um", "cell_type") %in% names(codex_all))) {
  stop("The CODEX CSV lacks registered coordinates or cell_type.")
}
if (!all(c("annotation", "high_quality") %in% names(cell_metadata))) {
  stop("The full cell metadata lacks annotation or high_quality.")
}
if (is.null(reference_banksy$palette) ||
    is.null(names(reference_banksy$palette))) {
  stop("The BANKSY source RDS lacks a named candidate-domain palette.")
}
if (is.null(reference_sigdots$palette) ||
    is.null(names(reference_sigdots$palette))) {
  stop("The SigDoTS source RDS lacks a named certified-domain palette.")
}

for (domain_name in names(DOMAIN_CHILDREN)) {
  focal_domain <- as.integer(domain_name)
  children <- DOMAIN_CHILDREN[[domain_name]]
  xenium_counts <- table(factor(
    as.integer(core$cl_labels[core$hssc_cert == focal_domain]),
    levels = children
  ))
  if (any(xenium_counts == 0L)) {
    stop(
      "D", focal_domain, " lacks candidate(s): ",
      paste(children[xenium_counts == 0L], collapse = ", ")
    )
  }
  message(
    "[COAD remake] D", focal_domain, " Xenium cells: ",
    paste(names(xenium_counts), xenium_counts, sep = "=", collapse = ", ")
  )
}

# -----------------------------------------------------------------------------
# Shared semantic palette; candidate colors match the COAD BANKSY map
# -----------------------------------------------------------------------------
CELLTYPE_GROUPS <- list(
  Tumor = c("Epithelial"),
  Fibroblast = c("Fibroblast"),
  SMC = c("SMC"),
  Endothelial = c("Endothelial"),
  Myeloid = c(
    "Macrophage", "Monocyte", "cDC2", "mregDC", "pDC",
    "Neutrophil", "Mast"
  ),
  TCells = c("CD4T", "CD8T", "Tprolif"),
  BPlasma = c("B", "Plasma")
)
GROUP_BASE_HUES <- c(
  Tumor = "#C93312",
  Fibroblast = "#F98400",
  SMC = "#C27D38",
  Endothelial = "#000000",
  Myeloid = "#3B9AB2",
  TCells = "#02401B",
  BPlasma = "#6A3D9A"
)
UNCERT_COL <- "#BDBDBD"

tint_colour <- function(hex, amount = 0) {
  rgb <- grDevices::col2rgb(hex) / 255
  if (amount >= 0) {
    rgb <- rgb + (1 - rgb) * amount
  } else {
    rgb <- rgb * (1 + amount)
  }
  grDevices::rgb(rgb[1], rgb[2], rgb[3])
}

shade_offsets <- function(k, shade_range = 0.40) {
  if (k <= 1L) return(0)
  offsets <- seq(-shade_range, shade_range, length.out = k)
  offsets[order(abs(offsets))]
}

build_celltype_palette <- function(abundance, shade_range = 0.40) {
  cell_types <- names(abundance)
  palette <- setNames(rep(UNCERT_COL, length(cell_types)), cell_types)
  for (group in names(CELLTYPE_GROUPS)) {
    members <- intersect(CELLTYPE_GROUPS[[group]], cell_types)
    if (length(members) == 0L) next
    ordered <- members[order(-abundance[members])]
    offsets <- shade_offsets(length(ordered), shade_range)
    for (i in seq_along(ordered)) {
      palette[ordered[i]] <- tint_colour(
        GROUP_BASE_HUES[[group]], offsets[i]
      )
    }
  }
  palette
}

order_celltypes <- function(abundance) {
  out <- character(0)
  cell_types <- names(abundance)
  for (group in names(CELLTYPE_GROUPS)) {
    members <- intersect(CELLTYPE_GROUPS[[group]], cell_types)
    if (length(members) > 0L) {
      out <- c(out, members[order(-abundance[members])])
    }
  }
  other <- setdiff(cell_types, out)
  if (length(other) > 0L) {
    out <- c(out, other[order(-abundance[other])])
  }
  out
}

cluster_palette_by_celltype <- function(
    cluster_labels,
    cell_type_per_cell,
    celltype_palette,
    shade_range = 0.40) {
  stopifnot(length(cluster_labels) == length(cell_type_per_cell))
  tab <- table(
    cluster = as.character(cluster_labels),
    cell_type = as.character(cell_type_per_cell),
    useNA = "no"
  )
  cluster_levels <- rownames(tab)
  cluster_sizes <- rowSums(tab)
  majority_celltype <- colnames(tab)[max.col(tab, ties.method = "first")]
  palette <- setNames(rep(UNCERT_COL, length(cluster_levels)), cluster_levels)
  for (celltype in unique(majority_celltype)) {
    members <- cluster_levels[majority_celltype == celltype]
    members <- members[order(-cluster_sizes[members])]
    offsets <- shade_offsets(length(members), shade_range)
    base_colour <- celltype_palette[[celltype]] %||% UNCERT_COL
    for (i in seq_along(members)) {
      palette[members[i]] <- tint_colour(base_colour, offsets[i])
    }
  }
  palette
}

celltype_abundance <- table(c(
  per_cell$annotation,
  codex_all$cell_type,
  cell_metadata$annotation[cell_metadata$high_quality == 1L]
))
celltype_abundance <- setNames(
  as.integer(celltype_abundance), names(celltype_abundance)
)
CT_PALETTE <- build_celltype_palette(celltype_abundance)
CT_LEVELS <- order_celltypes(celltype_abundance)
ct_match <- match(core$cell_index$cell_id, per_cell$cell_id)
ct_per_cell <- per_cell$annotation[ct_match]
ct_per_cell[is.na(ct_per_cell)] <- "Unknown"
computed_banksy_palette <- cluster_palette_by_celltype(
  cluster_labels = as.character(as.integer(core$cl_labels)),
  cell_type_per_cell = ct_per_cell,
  celltype_palette = CT_PALETTE,
  shade_range = 0.50
)
reference_banksy_palette <- reference_banksy$palette
names(reference_banksy_palette) <- as.character(
  as.integer(names(reference_banksy_palette))
)
missing_reference <- setdiff(
  unique(as.character(as.integer(core$cl_labels))),
  names(reference_banksy_palette)
)
if (length(missing_reference) > 0L) {
  stop(
    "The BANKSY reference palette is missing candidate(s): ",
    paste(missing_reference, collapse = ", ")
  )
}
if (!identical(
  unname(computed_banksy_palette[names(reference_banksy_palette)]),
  unname(reference_banksy_palette)
)) {
  stop(
    "Recomputed candidate colors differ from Fig2_B_BANKSY_K15; ",
    "check the shared annotation inputs."
  )
}
BANKSY_CANDIDATE_PALETTE <- reference_banksy_palette
# 23 Nov 2026: re-shade candidates 9, 8, 6 as in main panel b; stop if the colours they replace have changed.
stopifnot(max(abs(grDevices::col2rgb(unname(BANKSY_CANDIDATE_PALETTE[c("9", "8", "6")])) -
                  grDevices::col2rgb(c("#012610", "#55A7BC", "#2B7183")))) <= 2)
BANKSY_CANDIDATE_PALETTE[c("9", "8", "6")] <- c("#749682", "#1E4D59", "#9DCDD9")

# -----------------------------------------------------------------------------
# BANKSY K=15 to SigDoTS certified-domain Sankey
# -----------------------------------------------------------------------------
SIGDOTS_DOMAIN_LEVELS <- paste0("D", 1:12)   # 27 Nov 2026
SIGDOTS_DOMAIN_PALETTE <- reference_sigdots$palette
names(SIGDOTS_DOMAIN_PALETTE) <- as.character(
  names(SIGDOTS_DOMAIN_PALETTE)
)
missing_sigdots_colours <- setdiff(
  SIGDOTS_DOMAIN_LEVELS, names(SIGDOTS_DOMAIN_PALETTE)
)
if (length(missing_sigdots_colours) > 0L) {
  stop(
    "The SigDoTS spatial-map palette is missing: ",
    paste(missing_sigdots_colours, collapse = ", ")
  )
}
SIGDOTS_DOMAIN_PALETTE <- SIGDOTS_DOMAIN_PALETTE[
  SIGDOTS_DOMAIN_LEVELS
]

sankey_cells <- data.frame(
  banksy_domain = as.character(as.integer(core$cl_labels)),
  sigdots_domain = paste0("D", as.integer(core$hssc_cert)),
  stringsAsFactors = FALSE
)
if (nrow(sankey_cells) != 25343L) {
  stop(
    "Expected 25,343 cells for the BANKSY-SigDoTS Sankey; observed ",
    nrow(sankey_cells), "."
  )
}
if (anyNA(sankey_cells$banksy_domain) ||
    any(!sankey_cells$banksy_domain %in%
      names(BANKSY_CANDIDATE_PALETTE))) {
  stop("Every Sankey cell must have a BANKSY K=15 candidate-domain color.")
}
if (anyNA(sankey_cells$sigdots_domain) ||
    any(!sankey_cells$sigdots_domain %in% SIGDOTS_DOMAIN_LEVELS)) {
  stop("Every Sankey cell must map to one of SigDoTS D1-D12.")
}

sankey_links <- aggregate(
  rep(1L, nrow(sankey_cells)),
  by = sankey_cells,
  FUN = sum
)
names(sankey_links)[3] <- "n_cells"
sankey_links <- sankey_links[sankey_links$n_cells > 0L, , drop = FALSE]

candidate_mapping <- unique(sankey_links[
  , c("banksy_domain", "sigdots_domain")
])
candidate_mapping_count <- table(candidate_mapping$banksy_domain)
if (length(candidate_mapping_count) != 15L ||
    any(candidate_mapping_count != 1L)) {
  stop("Each of the 15 BANKSY domains must map to exactly one SigDoTS domain.")
}
if (sum(sankey_links$n_cells) != nrow(sankey_cells)) {
  stop("Sankey link counts do not recover all analysis cells.")
}

# Keep candidates from the same certified domain adjacent, while preserving the
# within-domain order used by the BANKSY spatial-map palette.
candidate_reference_order <- names(BANKSY_CANDIDATE_PALETTE)
candidate_order <- unlist(lapply(SIGDOTS_DOMAIN_LEVELS, function(domain) {
  members <- candidate_mapping$banksy_domain[
    candidate_mapping$sigdots_domain == domain
  ]
  candidate_reference_order[candidate_reference_order %in% members]
}), use.names = FALSE)
if (length(candidate_order) != 15L ||
    !setequal(candidate_order, names(BANKSY_CANDIDATE_PALETTE))) {
  stop("Failed to derive a complete crossing-minimizing BANKSY order.")
}

sankey_links$banksy_domain <- factor(
  sankey_links$banksy_domain,
  levels = candidate_order
)
sankey_links$sigdots_domain <- factor(
  sankey_links$sigdots_domain,
  levels = SIGDOTS_DOMAIN_LEVELS
)
sankey_links <- sankey_links[
  order(sankey_links$sigdots_domain, sankey_links$banksy_domain),
  ,
  drop = FALSE
]

sankey_palette <- c(
  BANKSY_CANDIDATE_PALETTE[candidate_order],
  SIGDOTS_DOMAIN_PALETTE[SIGDOTS_DOMAIN_LEVELS]
)
relative_luminance <- function(hex) {
  rgb <- grDevices::col2rgb(hex) / 255
  rgb <- ifelse(
    rgb <= 0.04045,
    rgb / 12.92,
    ((rgb + 0.055) / 1.055)^2.4
  )
  as.numeric(c(0.2126, 0.7152, 0.0722) %*% rgb)
}
sankey_text_palette <- setNames(
  vapply(
    sankey_palette,
    function(colour) {
      if (relative_luminance(colour) < 0.36) "white" else "black"
    },
    character(1)
  ),
  names(sankey_palette)
)

sankey_plot <- ggplot(
  sankey_links,
  aes(
    y = n_cells,
    axis1 = banksy_domain,
    axis2 = sigdots_domain
  )
) +
  geom_alluvium(
    aes(fill = banksy_domain),
    width = 0.30,
    alpha = 0.58,
    knot.pos = 0.45,
    curve_type = "xspline",
    colour = NA
  ) +
  geom_stratum(
    aes(fill = after_stat(stratum)),
    width = 0.30,
    colour = "black",
    linewidth = 0.30
  ) +
  geom_text(
    stat = "stratum",
    aes(
      label = after_stat(stratum),
      colour = after_stat(stratum)
    ),
    size = BASE_PT / ggplot2::.pt,
    fontface = "plain"
  ) +
  scale_fill_manual(
    values = sankey_palette,
    breaks = names(sankey_palette),
    guide = "none"
  ) +
  scale_colour_manual(
    values = sankey_text_palette,
    breaks = names(sankey_text_palette),
    guide = "none"
  ) +
  scale_x_discrete(
    limits = c("BANKSY K=15", "SigDoTS"),
    position = "top",
    expand = expansion(mult = c(0.09, 0.09))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.005, 0.005))) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL) +
  nature_theme(BASE_PT) +
  theme(
    axis.text.x = element_text(
      size = BASE_PT, face = "bold", colour = "black",
      margin = margin(b = 2, unit = "mm")
    ),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_blank(),
    panel.grid = element_blank(),
    plot.margin = margin(3, 3, 3, 3, "mm")
  )

sankey_source <- list(
  link_counts = transform(
    sankey_links,
    banksy_domain = as.character(banksy_domain),
    sigdots_domain = as.character(sigdots_domain)
  ),
  candidate_to_sigdots = candidate_mapping,
  banksy_palette = BANKSY_CANDIDATE_PALETTE,
  sigdots_palette = SIGDOTS_DOMAIN_PALETTE,
  stratum_text_palette = sankey_text_palette,
  banksy_order_top_to_bottom = candidate_order,
  sigdots_order_top_to_bottom = SIGDOTS_DOMAIN_LEVELS,
  n_cells = nrow(sankey_cells),
  inputs = c(
    core = CORE_RDS,
    banksy_spatial_source = REFERENCE_BANKSY_RDS,
    sigdots_spatial_source = REFERENCE_SIGDOTS_RDS
  )
)
save_nature_plot(
  sankey_plot,
  SANKEY_BASE,
  sankey_source,
  width_mm = 90,
  height_mm = SANKEY_HEIGHT_MM
)

# -----------------------------------------------------------------------------
# Four-type HSSC hierarchy from the stored topology
# -----------------------------------------------------------------------------
make_tree_inputs <- function(core_object) {
  observed_tree <- core_object$hssc$observed_tree
  topology <- observed_tree$node_table
  inference <- core_object$hssc$node_table
  n_total <- nrow(core_object$coords_qc)

  if (anyDuplicated(topology$node_id)) {
    stop("Tree topology contains duplicated node IDs.")
  }
  if (!observed_tree$root_id %in% topology$node_id) {
    stop("Tree root is absent from the topology.")
  }
  internal <- !topology$is_leaf
  child_ids <- c(
    topology$left_child_id[internal],
    topology$right_child_id[internal]
  )
  if (anyNA(child_ids) || !all(child_ids %in% topology$node_id)) {
    stop("Every internal node must reference two existing children.")
  }

  leaf_candidates <- rep(NA_character_, nrow(topology))
  for (i in which(topology$is_leaf)) {
    node_id <- topology$node_id[i]
    cell_ids <- observed_tree$spot_indices[[node_id]]
    candidates <- unique(as.integer(core_object$cl_labels[cell_ids]))
    candidates <- candidates[is.finite(candidates) & candidates > 0L]
    if (length(candidates) != 1L) {
      stop("Leaf ", node_id, " does not map to one candidate domain.")
    }
    leaf_candidates[i] <- as.character(candidates)
  }
  if (!all(
    leaf_candidates[topology$is_leaf] %in%
      names(BANKSY_CANDIDATE_PALETTE)
  )) {
    stop("A leaf candidate is missing from BANKSY_CANDIDATE_PALETTE.")
  }

  nodes <- data.frame(
    node_id = topology$node_id,
    left_child_id = topology$left_child_id,
    right_child_id = topology$right_child_id,
    is_leaf = topology$is_leaf,
    domain_label = leaf_candidates,
    stringsAsFactors = FALSE
  )
  decisions <- data.frame(
    node_id = topology$node_id,
    tested = FALSE,
    significant = FALSE,
    raw_p = NA_real_,
    adjusted_p = NA_real_,
    n_v = NA_integer_,
    alpha_star = NA_real_,
    reason_skipped = NA_character_,
    stringsAsFactors = FALSE
  )
  idx <- match(inference$node_id, decisions$node_id)
  if (anyNA(idx)) stop("An inference node is absent from the topology.")
  decisions$tested[idx] <- inference$tested %in% TRUE
  decisions$raw_p[idx] <- inference$raw_p
  decisions$n_v[idx] <- inference$n_v
  decisions$alpha_star[idx] <- inference$alpha_star
  decisions$reason_skipped[idx] <- inference$reason_skipped

  tested <- decisions$tested
  if (any(tested & !is.finite(decisions$raw_p))) {
    stop("Every tested internal node must have a finite raw p-value.")
  }
  decisions$adjusted_p[tested] <- pmin(
    1,
    decisions$raw_p[tested] *
      (n_total - 1) / (decisions$n_v[tested] - 1)
  )
  decisions$significant <- tested & decisions$adjusted_p < ALPHA
  stored_significant <- inference$significant %in% TRUE
  if (!all(decisions$significant[idx] == stored_significant)) {
    stop("Computed adjusted decisions disagree with stored decisions.")
  }
  raw_only_nodes <- decisions$node_id[
    tested & decisions$raw_p < ALPHA & decisions$adjusted_p >= ALPHA
  ]
  if (length(raw_only_nodes) != 0L) {   # 27 Nov 2026: nodes 22, 19 and 23 rejected
    stop(
      "Expected no raw-only nodes; observed: ",
      paste(raw_only_nodes, collapse = ", ")
    )
  }
  list(
    nodes = nodes,
    decisions = decisions,
    root_id = observed_tree$root_id,
    n_total = n_total,
    raw_only_nodes = raw_only_nodes
  )
}

tree_input <- make_tree_inputs(core)
tree_result <- make_hctree_plot(
  nodes = tree_input$nodes,
  decisions = tree_input$decisions[
    , c("node_id", "tested", "significant", "raw_p", "adjusted_p")
  ],
  root_id = tree_input$root_id,
  domain_palette = BANKSY_CANDIDATE_PALETTE,
  title = "",
  base_size = BASE_PT,
  node_mode = "four type node",
  alpha = ALPHA
)
tree_result$plot <- tree_result$plot +
  theme(
    plot.title = element_blank(),
    plot.margin = margin(1, 2, 1, 1, "mm")
  )
tree_source <- c(
  tree_result$source,
  list(
    nodes = tree_input$nodes,
    decisions = tree_input$decisions,
    n_total = tree_input$n_total
  )
)
save_nature_plot(
  tree_result$plot,
  TREE_BASE,
  tree_source,
  width_mm = 90,
  height_mm = TREE_HEIGHT_MM
)

# -----------------------------------------------------------------------------
# Assign registered CODEX cells to Xenium domains using the established rule
# -----------------------------------------------------------------------------
if (!requireNamespace("RANN", quietly = TRUE)) {
  stop("The RANN package is required for CODEX projection.")
}
codex <- codex_all
codex$orig_row <- seq_len(nrow(codex))
roi <- core$roi
in_roi <- codex$x_um >= roi$x_pxl_min & codex$x_um <= roi$x_pxl_max &
  codex$y_um >= roi$y_pxl_min & codex$y_um <= roi$y_pxl_max
codex <- codex[in_roi, , drop = FALSE]
nearest <- RANN::nn2(
  core$coords_qc,
  query = as.matrix(codex[, c("x_um", "y_um")]),
  k = 1L
)
keep <- nearest$nn.dists[, 1] <= NN_RADIUS
codex$cell_idx <- ifelse(keep, nearest$nn.idx[, 1], NA_integer_)
codex$hssc_cert <- ifelse(
  keep, as.integer(core$hssc_cert[nearest$nn.idx[, 1]]), NA_integer_
)
codex$candidate <- ifelse(
  keep, as.integer(core$cl_labels[nearest$nn.idx[, 1]]), NA_integer_
)
codex <- codex[!is.na(codex$cell_idx), , drop = FALSE]

DOMAIN_CODEX_COUNTS <- lapply(names(DOMAIN_CHILDREN), function(domain_name) {
  focal_domain <- as.integer(domain_name)
  children <- DOMAIN_CHILDREN[[domain_name]]
  mapped_counts <- table(factor(
    codex$candidate[codex$hssc_cert == focal_domain],
    levels = children
  ))
  if (any(mapped_counts == 0L)) {
    stop(
      "No CODEX cells mapped to D", focal_domain, " candidate(s): ",
      paste(children[mapped_counts == 0L], collapse = ", ")
    )
  }
  message(
    "[COAD remake] D", focal_domain, " mapped CODEX cells: ",
    paste(
      names(mapped_counts), mapped_counts,
      sep = "=", collapse = ", "
    )
  )
  mapped_counts
})
names(DOMAIN_CODEX_COUNTS) <- names(DOMAIN_CHILDREN)

# -----------------------------------------------------------------------------
# CODEX composition
# -----------------------------------------------------------------------------
# Use the same Wes Anderson Zissou1 family as the Fig2_H2 and marker-signature
# heatmaps. Generate the palette once across all CODEX categories so a cell
# type keeps the same colour in D6 and D7.
CODEX_CELLTYPE_LEVELS <- intersect(
  CT_LEVELS, unique(as.character(codex_all$cell_type))
)
if (requireNamespace("wesanderson", quietly = TRUE)) {
  codex_wes_colors <- wesanderson::wes_palette(
    "Zissou1",
    n = length(CODEX_CELLTYPE_LEVELS),
    type = "continuous"
  )
} else {
  codex_wes_colors <- grDevices::colorRampPalette(
    c("#3B9AB2", "#78B7C5", "#EBCC2A", "#E1AF00", "#F21A00")
  )(length(CODEX_CELLTYPE_LEVELS))
}
CODEX_CELLTYPE_PALETTE <- setNames(
  as.character(codex_wes_colors), CODEX_CELLTYPE_LEVELS
)

make_codex_composition <- function(
    focal_domain,
    children,
    mapped_counts) {
  selected <- codex[
    codex$hssc_cert == focal_domain &
      codex$candidate %in% children,
    ,
    drop = FALSE
  ]
  composition <- as.data.frame(
    table(
      child = factor(selected$candidate, levels = children),
      cell_type = factor(selected$cell_type)
    ),
    stringsAsFactors = FALSE
  )
  names(composition)[3] <- "n_cells"
  composition <- composition[composition$n_cells > 0L, , drop = FALSE]
  totals <- aggregate(n_cells ~ child, composition, sum)
  names(totals)[2] <- "n_total"
  composition <- merge(composition, totals, by = "child")
  composition$fraction <- composition$n_cells / composition$n_total
  present <- intersect(CT_LEVELS, unique(composition$cell_type))
  missing_palette <- setdiff(present, names(CODEX_CELLTYPE_PALETTE))
  if (length(missing_palette) > 0L) {
    stop(
      "The shared Fig2_H2 cell-type palette is missing: ",
      paste(missing_palette, collapse = ", ")
    )
  }
  composition$cell_type <- factor(
    composition$cell_type, levels = rev(present)
  )
  composition$child <- factor(
    composition$child,
    levels = as.character(children),
    labels = as.character(children)
  )
  plot <- ggplot(
    composition,
    aes(x = child, y = fraction, fill = cell_type)
  ) +
    geom_col(width = 0.70, colour = "white", linewidth = 0.18) +
    scale_fill_manual(
      values = CODEX_CELLTYPE_PALETTE[present],
      breaks = present,
      drop = FALSE,
      name = NULL,
      guide = guide_legend(
        keywidth = grid::unit(2, "mm"),
        keyheight = grid::unit(2, "mm")
      )
    ) +
    scale_y_continuous(
      expand = c(0, 0),
      limits = c(0, 1.001),
      breaks = seq(0, 1, 0.25)
    ) +
    labs(x = NULL, y = "Fraction (CODEX)") +
    nature_theme() +
    theme(
      legend.position = "right",
      legend.key.size = grid::unit(2.2, "mm"),
      axis.text.x = element_text(size = BASE_PT),
      panel.border = element_rect(
        fill = NA, colour = "black", linewidth = 0.4
      )
    )
  list(
    plot = plot,
    source = list(
      composition = composition,
      projected_cells = selected,
      parent_domain = focal_domain,
      children = children,
      mapped_counts = mapped_counts,
      palette = CODEX_CELLTYPE_PALETTE[present],
      palette_family = "wesanderson::Zissou1",
      projection_radius = NN_RADIUS
    )
  )
}

# -----------------------------------------------------------------------------
# CODEX marker-signature heatmap
# -----------------------------------------------------------------------------
.codex_intensity_cache <- NULL

load_codex_intensity_matrix <- function() {
  if (!is.null(.codex_intensity_cache)) {
    return(.codex_intensity_cache)
  }
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    stop("The reticulate package is required to load the CODEX h5ad.")
  }
  Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
  reticulate::use_python(CELL2LOC_PY, required = TRUE)
  reticulate::py_run_string(paste(
    "def _coad_slice(adata_X):",
    "    import scipy.sparse as _sp",
    "    if _sp.issparse(adata_X):",
    "        return adata_X.toarray()",
    "    return adata_X",
    sep = "\n"
  ))
  anndata <- reticulate::import("anndata")
  message("[COAD remake] reading CODEX marker intensities")
  adata <- anndata$read_h5ad(CODEX_H5AD)
  variable_data <- reticulate::py_to_r(adata$var)
  if ("marker" %in% colnames(variable_data)) {
    markers <- as.character(variable_data$marker)
  } else if ("name" %in% colnames(variable_data)) {
    markers <- as.character(variable_data$name)
  } else {
    markers <- rownames(variable_data)
  }
  markers <- make.unique(markers)
  matrix_data <- reticulate::py_to_r(
    reticulate::py$`_coad_slice`(adata$X)
  )
  storage.mode(matrix_data) <- "double"
  colnames(matrix_data) <- markers
  if (nrow(matrix_data) != nrow(codex_all)) {
    stop(
      "CODEX h5ad and codex_celltype_spatial.csv rows do not align: ",
      nrow(matrix_data), " vs ", nrow(codex_all)
    )
  }
  .codex_intensity_cache <<- list(
    matrix = matrix_data, markers = markers
  )
  .codex_intensity_cache
}

wes_diverging_fill <- function() {
  if (requireNamespace("wesanderson", quietly = TRUE)) {
    zissou <- wesanderson::wes_palette("Zissou1")
    return(list(
      low = as.character(zissou[1]),
      mid = "white",
      high = as.character(zissou[5])
    ))
  }
  list(low = "#3B9AB2", mid = "white", high = "#F21A00")
}

make_marker_signature <- function(
    focal_domain,
    children,
    mapped_counts) {
  intensity <- load_codex_intensity_matrix()
  matrix_in_field <- intensity$matrix[codex$orig_row, , drop = FALSE]
  parent_selected <- codex$hssc_cert == focal_domain
  if (sum(parent_selected, na.rm = TRUE) < 1L) {
    stop("No CODEX cells were projected to D", focal_domain, ".")
  }
  parent_matrix <- matrix_in_field[parent_selected, , drop = FALSE]
  parent_mean <- colMeans(parent_matrix, na.rm = TRUE)
  parent_sd <- apply(parent_matrix, 2L, stats::sd, na.rm = TRUE)
  parent_sd[!is.finite(parent_sd) | parent_sd == 0] <- 1e-6

  marker_rows <- do.call(
    rbind,
    lapply(children, function(candidate_id) {
      selected <- parent_selected & codex$candidate == candidate_id
      n_selected <- sum(selected, na.rm = TRUE)
      means <- if (n_selected == 0L) {
        setNames(rep(NA_real_, ncol(matrix_in_field)), colnames(matrix_in_field))
      } else {
        colMeans(matrix_in_field[selected, , drop = FALSE], na.rm = TRUE)
      }
      data.frame(
        child = candidate_id,
        marker = names(means),
        n_cells = n_selected,
        mean_intensity = as.numeric(means),
        stringsAsFactors = FALSE
      )
    })
  )
  marker_rows$parent_mean <- parent_mean[marker_rows$marker]
  marker_rows$parent_sd <- parent_sd[marker_rows$marker]
  marker_rows$z <- (
    marker_rows$mean_intensity - marker_rows$parent_mean
  ) / marker_rows$parent_sd
  marker_levels <- sort(unique(marker_rows$marker))
  marker_rows$marker <- factor(
    marker_rows$marker, levels = rev(marker_levels)
  )
  marker_rows$child <- factor(
    marker_rows$child,
    levels = children,
    labels = as.character(children)
  )
  limit <- max(abs(marker_rows$z), na.rm = TRUE)
  if (!is.finite(limit) || limit <= 0) limit <- 1
  colors <- wes_diverging_fill()
  plot <- ggplot(
    marker_rows,
    aes(x = child, y = marker, fill = z)
  ) +
    geom_tile(colour = "white", linewidth = 0.25) +
    scale_fill_gradient2(
      low = colors$low,
      mid = colors$mid,
      high = colors$high,
      midpoint = 0,
      limits = c(-limit, limit),
      oob = scales::squish,
      name = "z",
      guide = guide_colorbar(
        barwidth = grid::unit(2, "mm"),
        barheight = grid::unit(18, "mm")
      )
    ) +
    labs(x = NULL, y = NULL) +
    nature_theme() +
    theme(
      axis.text.x = element_text(angle = 0),
      legend.position = "right",
      panel.border = element_rect(
        fill = NA, colour = "black", linewidth = 0.4
      )
    )
  list(
    plot = plot,
    source = list(
      marker_data = marker_rows,
      parent_domain = focal_domain,
      children = children,
      mapped_counts = mapped_counts,
      z_limit = limit,
      diverging_colors = colors,
      palette_family = "wesanderson::Zissou1"
    )
  )
}

# -----------------------------------------------------------------------------
# Composition tests for all candidates within each parent domain
# -----------------------------------------------------------------------------
composition_chisq_per_child <- function(
    focal_domain,
    children,
    B = MONTE_CARLO_B,
    min_cells = 5L) {
  selected <- codex[
    codex$hssc_cert == focal_domain &
      codex$candidate %in% children,
    ,
    drop = FALSE
  ]
  counts <- table(
    child = factor(selected$candidate, levels = children),
    cell_type = factor(selected$cell_type)
  )
  counts <- counts[, colSums(counts) > 0L, drop = FALSE]
  set.seed(1L + focal_domain)
  per_child <- do.call(rbind, lapply(children, function(candidate_id) {
    row_key <- as.character(candidate_id)
    row_candidate <- as.numeric(counts[row_key, , drop = TRUE])
    row_rest <- colSums(counts) - row_candidate
    table_two <- rbind(candidate = row_candidate, rest = row_rest)
    table_two <- table_two[, colSums(table_two) > 0L, drop = FALSE]
    n_child <- sum(row_candidate)
    n_rest <- sum(row_rest)
    if (n_child < min_cells || ncol(table_two) < 2L) {
      return(data.frame(
        parent = as.character(focal_domain),
        child = as.character(candidate_id),
        n_cells_child = n_child,
        n_cells_rest = n_rest,
        chisq = NA_real_,
        df = NA_integer_,
        p_value = NA_real_,
        cramers_v = NA_real_,
        stringsAsFactors = FALSE
      ))
    }
    test <- suppressWarnings(chisq.test(
      table_two, simulate.p.value = TRUE, B = B
    ))
    n_total <- sum(table_two)
    data.frame(
      parent = as.character(focal_domain),
      child = as.character(candidate_id),
      n_cells_child = n_child,
      n_cells_rest = n_rest,
      chisq = unname(test$statistic),
      df = (nrow(table_two) - 1L) * (ncol(table_two) - 1L),
      p_value = unname(test$p.value),
      cramers_v = sqrt(unname(test$statistic) / n_total),
      stringsAsFactors = FALSE
    )
  }))
  per_child$bh_q <- stats::p.adjust(per_child$p_value, method = "BH")

  overall_test <- suppressWarnings(chisq.test(
    counts, simulate.p.value = TRUE, B = B
  ))
  overall <- data.frame(
    parent = as.character(focal_domain),
    child = "ALL",
    n_cells_child = sum(counts),
    n_cells_rest = NA_integer_,
    chisq = unname(overall_test$statistic),
    df = (nrow(counts) - 1L) * (ncol(counts) - 1L),
    p_value = unname(overall_test$p.value),
    cramers_v = sqrt(
      unname(overall_test$statistic) /
        (
          sum(counts) *
            min(nrow(counts) - 1L, ncol(counts) - 1L)
        )
    ),
    bh_q = NA_real_,
    stringsAsFactors = FALSE
  )
  list(per_child = per_child, overall = overall, counts = counts)
}

load_composition_test_csv <- function(
    input_csv,
    focal_domain,
    children) {
  test_data <- read.csv(input_csv, stringsAsFactors = FALSE)
  required <- c(
    "parent", "child", "n_cells_child", "n_cells_rest",
    "chisq", "df", "p_value", "cramers_v", "bh_q"
  )
  if (!all(required %in% names(test_data))) {
    stop("The pinned D", focal_domain, " composition-test CSV is incomplete.")
  }
  test_data$parent <- sub("^D", "", as.character(test_data$parent))
  test_data$child <- sub("^BS", "", as.character(test_data$child))
  per_child <- test_data[test_data$child != "ALL", , drop = FALSE]
  overall <- test_data[test_data$child == "ALL", , drop = FALSE]
  expected <- as.character(children)
  per_child <- per_child[match(expected, per_child$child), , drop = FALSE]
  if (nrow(overall) != 1L || anyNA(per_child$child)) {
    stop(
      "The pinned D", focal_domain,
      " composition-test CSV lacks the expected candidate rows."
    )
  }
  expected_q <- stats::p.adjust(per_child$p_value, method = "BH")
  if (!isTRUE(all.equal(
    per_child$bh_q, expected_q,
    tolerance = sqrt(.Machine$double.eps)
  ))) {
    stop("The pinned D", focal_domain, " BH q-values are inconsistent.")
  }
  selected <- codex[
    codex$hssc_cert == focal_domain &
      codex$candidate %in% children,
    ,
    drop = FALSE
  ]
  counts <- table(
    child = factor(selected$candidate, levels = children),
    cell_type = factor(selected$cell_type)
  )
  counts <- counts[, colSums(counts) > 0L, drop = FALSE]
  list(per_child = per_child, overall = overall, counts = counts)
}

format_q_value <- function(q_value) {
  if (!is.finite(q_value)) return("NA")
  formatC(q_value, format = "fg", digits = 3, flag = "#")
}

make_composition_test_plot <- function(
    test_data,
    focal_domain,
    children,
    count_table,
    monte_carlo_seed,
    input_csv = NA_character_) {
  overall <- test_data[test_data$child == "ALL", , drop = FALSE]
  per_child <- test_data[test_data$child != "ALL", , drop = FALSE]
  expected <- as.character(children)
  per_child <- per_child[match(expected, per_child$child), , drop = FALSE]
  if (nrow(overall) != 1L || anyNA(per_child$child)) {
    stop(
      "Composition test results lack the expected D",
      focal_domain, " rows."
    )
  }
  per_child$display <- factor(
    per_child$child, levels = rev(as.character(children))
  )
  per_child$significant <- per_child$bh_q < ALPHA
  per_child$v_label <- sprintf("%.3f", per_child$cramers_v)
  per_child$q_label <- vapply(
    per_child$bh_q, format_q_value, character(1)
  )
  per_child$n_label <- sprintf(
    "%d vs %d", per_child$n_cells_child, per_child$n_cells_rest
  )
  max_v <- max(per_child$cramers_v, na.rm = TRUE)
  x_upper <- max(0.48, ceiling(max_v * 10) / 10 + 0.02)
  x_break_max <- floor(x_upper * 10) / 10

  effect_plot <- ggplot(
    per_child, aes(x = cramers_v, y = display)
  ) +
    geom_segment(
      aes(x = 0, xend = cramers_v, yend = display),
      linewidth = 0.5, colour = "grey45"
    ) +
    geom_point(
      aes(fill = significant),
      shape = 21, size = 2.6, stroke = 0.4, colour = "black"
    ) +
    scale_fill_manual(
      values = c(`TRUE` = "#D55E00", `FALSE` = "grey70"),
      guide = "none"
    ) +
    scale_x_continuous(
      limits = c(0, x_upper),
      breaks = seq(0, x_break_max, 0.1),
      expand = c(0, 0)
    ) +
    scale_y_discrete(drop = FALSE) +
    labs(x = "Cramér's V", y = NULL) +
    nature_theme() +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      axis.line.x = element_line(linewidth = 0.4, colour = "black"),
      axis.ticks.y = element_blank(),
      plot.margin = margin(1, 0, 1, 1, "mm")
    )

  v_plot <- ggplot(per_child, aes(x = 0, y = display)) +
    geom_text(
      aes(label = v_label),
      hjust = 0, size = BASE_PT / ggplot2::.pt
    ) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_discrete(limits = levels(per_child$display), drop = FALSE) +
    labs(title = "V") +
    theme_void(base_size = BASE_PT) +
    theme(
      plot.title = element_text(
        size = BASE_PT, face = "bold", hjust = 0,
        margin = margin(0, 0, 1, 0, "mm")
      ),
      plot.margin = margin(1, 0, 1, 1, "mm")
    )

  q_plot <- ggplot(per_child, aes(x = 0, y = display)) +
    geom_text(
      data = per_child[!per_child$significant, , drop = FALSE],
      aes(label = q_label),
      hjust = 0, size = BASE_PT / ggplot2::.pt
    ) +
    geom_text(
      data = per_child[per_child$significant, , drop = FALSE],
      aes(label = q_label),
      hjust = 0, fontface = "bold",
      size = BASE_PT / ggplot2::.pt
    ) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_discrete(limits = levels(per_child$display), drop = FALSE) +
    labs(title = "BH q") +
    theme_void(base_size = BASE_PT) +
    theme(
      plot.title = element_text(
        size = BASE_PT, face = "bold", hjust = 0,
        margin = margin(0, 0, 1, 0, "mm")
      ),
      plot.margin = margin(1, 0, 1, 1, "mm")
    )

  n_plot <- ggplot(per_child, aes(x = 0, y = display)) +
    geom_text(
      aes(label = n_label),
      hjust = 0, size = BASE_PT / ggplot2::.pt
    ) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_discrete(limits = levels(per_child$display), drop = FALSE) +
    labs(title = "n (child vs rest)") +
    theme_void(base_size = BASE_PT) +
    theme(
      plot.title = element_text(
        size = BASE_PT, face = "bold", hjust = 0,
        margin = margin(0, 0, 1, 0, "mm")
      ),
      plot.margin = margin(1, 1, 1, 1, "mm")
    )

  body <- effect_plot + v_plot + q_plot + n_plot +
    plot_layout(widths = c(0.43, 0.13, 0.16, 0.28))
  overall_expression <- bquote(
    "Overall cell-type composition: Cramér's " *
      italic(V) * " = " * .(sprintf("%.3f", overall$cramers_v)) *
      ", " * italic(p) * " = " * .(sprintf("%.4f", overall$p_value))
  )
  combined <- body +
    plot_annotation(
      title = "Cell-type composition tests",
      subtitle = overall_expression,
      caption = "Accent fill denotes BH q < 0.05.",
      theme = theme(
        plot.title = element_text(
          size = BASE_PT, face = "bold", hjust = 0,
          margin = margin(0, 0, 1, 0, "mm")
        ),
        plot.subtitle = element_text(
          size = BASE_PT, hjust = 0,
          margin = margin(0, 0, 1, 0, "mm")
        ),
        plot.caption = element_text(
          size = BASE_PT, hjust = 0,
          margin = margin(1, 0, 0, 0, "mm")
        )
      )
    )
  list(
    plot = combined,
    source = list(
      per_child = per_child,
      overall = overall,
      count_table = count_table,
      monte_carlo_B = MONTE_CARLO_B,
      monte_carlo_seed = monte_carlo_seed,
      input_csv = input_csv,
      accent_color = "#D55E00"
    )
  )
}

for (domain_name in names(DOMAIN_CHILDREN)) {
  focal_domain <- as.integer(domain_name)
  children <- DOMAIN_CHILDREN[[domain_name]]
  mapped_counts <- DOMAIN_CODEX_COUNTS[[domain_name]]

  composition_result <- make_codex_composition(
    focal_domain, children, mapped_counts
  )
  save_nature_plot(
    composition_result$plot,
    panel_output_base(focal_domain, "CODEX_composition"),
    composition_result$source,
    width_mm = 90,
    height_mm = COMPOSITION_HEIGHT_MM
  )

  marker_result <- make_marker_signature(
    focal_domain, children, mapped_counts
  )
  save_nature_plot(
    marker_result$plot,
    panel_output_base(focal_domain, "marker_signature"),
    marker_result$source,
    width_mm = 90,
    height_mm = MARKER_HEIGHT_MM
  )

  if (FALSE) {   # 21 Nov 2026: the published D7 CSV is for old D7 (2, 14, 13, 1); compute the test for new D7, D8
    composition_test <- load_composition_test_csv(
      D7_COMPOSITION_TEST_CSV, focal_domain, children
    )
    monte_carlo_seed <- NA_integer_
    input_csv <- D7_COMPOSITION_TEST_CSV
  } else {
    composition_test <- composition_chisq_per_child(
      focal_domain, children
    )
    monte_carlo_seed <- 1L + focal_domain
    input_csv <- NA_character_
  }
  composition_test_table <- rbind(
    composition_test$per_child, composition_test$overall
  )
  test_base <- panel_output_base(
    focal_domain, "composition_test"
  )
  write.csv(
    composition_test_table,
    paste0(test_base, ".csv"),
    row.names = FALSE
  )
  message("[COAD remake] wrote ", paste0(test_base, ".csv"))

  test_result <- make_composition_test_plot(
    composition_test_table,
    focal_domain,
    children,
    composition_test$counts,
    monte_carlo_seed,
    input_csv
  )
  save_nature_plot(
    test_result$plot,
    test_base,
    test_result$source,
    width_mm = 90,
    height_mm = TEST_HEIGHT_MM
  )
}

message("[COAD remake] completed the Sankey, hierarchy, and D6/D7 outputs.")

# nolint end
