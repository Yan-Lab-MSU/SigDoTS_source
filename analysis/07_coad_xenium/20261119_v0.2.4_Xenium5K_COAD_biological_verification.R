# 20261119_v0.2.4_Xenium5K_COAD_biological_verification.R
# Orthogonal validation for COAD Xenium 5K (plan sections 9.1--9.4).
# 19 Nov 2026 copy of scripts/20260625_v0.2.4_Xenium5K_COAD_biological_verification.R (md5 253762da, jsb1)
# for the valid-budget floor rerun figures (COAD 9 domains). Only change: optional --bv-dir (output folder); the
# result object is passed with --rds (results/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget/COAD/core_export/).

suppressPackageStartupMessages({
  library(jsonlite)
  library(reticulate)
  library(Matrix)
  library(ggplot2)
  library(reshape2)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

.cli <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- which(.cli == flag)
  if (length(i) == 0L) return(default)
  if (i + 1L > length(.cli)) return(default)
  .cli[i + 1L]
}

PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
DATE_CODE    <- format(Sys.Date(), "%Y%m%d")
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results")
H5AD_DEFAULT <- file.path(PROJECT_ROOT,
  "data/spatch/coad_xenium/xenium/transcriptome/transcriptome/adata.h5ad")
CODEX_H5AD   <- file.path(PROJECT_ROOT,
  "data/spatch/coad_xenium/codex/proteome/proteome/adata_codex.h5ad")
BV_ROOT <- get_arg("--bv-dir") %||% file.path(RESULTS_ROOT,
                     paste0(DATE_CODE, "_v0.2.4_Xenium5K_COAD_biological_verification"))
DIR_91 <- file.path(BV_ROOT, "91_CODEX")
DIR_92 <- file.path(BV_ROOT, "92_annotation")
DIR_93 <- file.path(BV_ROOT, "93_marker")
DIR_94 <- file.path(BV_ROOT, "94_immune_neighborhood")
for (d in c(BV_ROOT, DIR_91, DIR_92, DIR_93, DIR_94))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

CELL2LOC_PY <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"
SECTIONS <- strsplit(get_arg("--sections", "9.1,9.2,9.3,9.4"), ",")[[1L]]
SECTIONS <- trimws(SECTIONS)
K_NN_NB <- as.integer(get_arg("--k-nn-neighborhood", "15"))

# Module scores (diagnostic); keys differ from the Fig1-aligned panel below.
MARKERS_MODULE <- list(
  B_cell = c("MS4A1", "CD79A", "CD79B", "BANK1"),
  T_cell = c("CD3D", "CD3E", "CD4", "CD8A", "CD8B"),
  APC = c("LAMP3", "CCR7", "HLA-DRA", "HLA-DPB1"),
  Immune = c("PTPRC"),
  Epithelial = c("EPCAM", "KRT8", "KRT18", "KRT19"),
  Stromal = c("COL1A1", "COL1A2", "DCN", "LUM")
)

# Per-gene panel for MakeFigure2 Panel I (keys match CELLTYPE_GROUPS in Fig1/Fig2).
MARKERS_PANEL <- list(
  Tumor       = c("EPCAM", "MUC1", "PAX8"),
  Fibroblast  = c("COL1A1", "COL1A2", "DCN", "LUM"),
  SMC         = c("TAGLN", "ACTA2", "MCAM", "MYH11"),
  Endothelial = c("PECAM1", "VWF", "CDH5", "CLDN5"),
  Myeloid     = c("C1QA", "C1QB", "C1QC", "APOE", "CD68", "CD14"),
  BPlasma     = c("IGHG1", "MZB1", "JCHAIN", "CD79A")
)

# Curated 8-category block for MakeFigure2 Panel I (expanded).
MARKERS_PANEL_EXPANDED <- list(
  Proliferation         = c("MKI67", "TOP2A"),
  Plasma                = c("MZB1", "XBP1"),
  B_cell                = c("CD79A", "MS4A1"),
  Epithelial_intestinal = c("EPCAM", "KRT20"),
  Tumor_associated_epi  = c("MUC1", "MUC4"),
  Myeloid               = c("CD14", "CD68"),
  SMC                   = c("PDGFRB", "MCAM"),
  Endothelial           = c("CDH5", "CLDN5")
)

IMMUNE_TYPES <- c("B", "CD4T", "CD8T", "Plasma", "T", "Treg", "NK",
                  "mregDC", "cDC2", "pDC", "Monocyte", "Macrophage")
APC_TYPES <- c("mregDC", "cDC2", "pDC", "Macrophage", "Monocyte")
TLS_TYPES <- c("B", "CD4T", "CD8T", "Plasma", "T", "Treg")

locate_rds <- function() {
  pat <- "Xenium5K_COAD_v0\\.2\\.4_SpatialSHC_ROI_BANKSY"
  dirs <- list.files(RESULTS_ROOT, pattern = pat, full.names = TRUE)
  dirs <- sort(dirs, decreasing = TRUE)
  for (d in dirs) {
    f <- file.path(d, "coad_xenium5k_results.rds")
    if (file.exists(f)) return(f)
  }
  stop("No coad_xenium5k_results.rds found.")
}

setup_py <- function() {
  Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
  use_python(CELL2LOC_PY, required = TRUE)
}

RDS_PATH <- get_arg("--rds") %||% locate_rds()
core <- readRDS(RDS_PATH)
cell_index <- core$cell_index
cert_df <- cell_index[cell_index$hssc_cert > 0L, , drop = FALSE]
if (nrow(cert_df) == 0L) stop("No certified domains in RDS.")

message("[BV] RDS: ", RDS_PATH)
message("[BV] Certified cells: ", nrow(cert_df))

# ---- 9.1 annotation composition ----
if ("9.1" %in% SECTIONS) {
  message("[9.1] SPATCH annotation by domain")
  tab <- as.data.frame(table(
    domain = paste0("D", cert_df$hssc_cert),
    cell_type = cert_df$annotation), stringsAsFactors = FALSE)
  colnames(tab)[3] <- "n"
  tab <- tab[tab$n > 0, , drop = FALSE]
  totals <- aggregate(n ~ domain, tab, sum)
  tab <- merge(tab, totals, by = "domain", suffixes = c("", "_tot"))
  tab$frac <- tab$n / tab$n_tot
  expected <- tab$n_tot / length(unique(tab$cell_type))
  tab$log2OE <- log2((tab$n + 0.5) / (expected + 0.5))
  write.csv(tab, file.path(DIR_92, "annotation_by_domain_long.csv"), row.names = FALSE)
  write.csv(cert_df[, c("cell_id", "x_pxl", "y_pxl", "annotation", "hssc_cert")],
            file.path(DIR_92, "per_cell_annotation.csv"), row.names = FALSE)
  p <- ggplot(tab, aes(domain, cell_type, fill = log2OE)) +
    geom_tile() + scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
    theme_minimal() + labs(title = "SPATCH annotation log2 O/E by domain")
  ggsave(file.path(DIR_92, "annotation_heatmap.pdf"), p, width = 8, height = 6)
}

# Project each CODEX cell to the nearest certified Xenium cell in the shared
# micron/pixel coordinate frame (same as obsm['spatial'] / x_pxl).  Do NOT
# normalize cert and CODEX separately -- that mis-registers modalities and
# assigns every CODEX cell to some domain (see Fig2 G2 epithelial bleed).
assign_codex_domains_nn <- function(codex_xy, cert_xy, cert_domains,
                                    max_radius_px = 4) {
  codex_xy <- as.matrix(codex_xy)
  cert_xy  <- as.matrix(cert_xy)
  n <- nrow(codex_xy)
  dom_out <- rep(NA_character_, n)
  if (requireNamespace("RANN", quietly = TRUE)) {
    nn <- RANN::nn2(data = cert_xy, query = codex_xy, k = 1L)
    hit <- nn$nn.dists[, 1L] <= max_radius_px
    dom_out[hit] <- cert_domains[nn$nn.idx[hit, 1L]]
  } else {
    px_step <- max(max_radius_px, 1e-6)
    bx <- floor(cert_xy[, 1] / px_step)
    by <- floor(cert_xy[, 2] / px_step)
    bucket <- split(seq_len(nrow(cert_xy)), paste0(bx, "_", by))
    for (j in seq_len(n)) {
      cbx <- floor(codex_xy[j, 1] / px_step)
      cby <- floor(codex_xy[j, 2] / px_step)
      cand <- integer(0)
      for (dx in -1L:1L) for (dy in -1L:1L) {
        k <- paste0(cbx + dx, "_", cby + dy)
        if (!is.null(bucket[[k]])) cand <- c(cand, bucket[[k]])
      }
      if (!length(cand)) next
      d2 <- (cert_xy[cand, 1] - codex_xy[j, 1])^2 +
        (cert_xy[cand, 2] - codex_xy[j, 2])^2
      best <- cand[which.min(d2)]
      if (sqrt(d2[which.min(d2)]) <= max_radius_px)
        dom_out[j] <- cert_domains[best]
    }
  }
  dom_out
}

obsm_spatial <- function(adata) {
  obsm_keys <- tryCatch(unlist(reticulate::iterate(adata$obsm$keys())),
                         error = function(e) character(0))
  if (!"spatial" %in% obsm_keys)
    stop("obsm['spatial'] missing")
  out <- as.matrix(reticulate::py_to_r(adata$obsm[["spatial"]]))
  colnames(out) <- c("x", "y")
  out
}

# ---- 9.2 CODEX validation (ID join or normalized NN fallback) ----
if ("9.2" %in% SECTIONS) {
  message("[9.2] CODEX validation")
  codex_path <- get_arg("--codex-h5ad") %||% CODEX_H5AD
  max_radius_px <- as.numeric(get_arg("--max-radius-px",
    get_arg("--max-radius-norm", "4")))
  if (!file.exists(codex_path)) {
    warning("[9.2] CODEX h5ad missing; skipping.")
  } else {
    setup_py()
    ad <- import("anndata")$read_h5ad(codex_path)
    codex_obs <- py_to_r(ad$obs)
    codex_ids <- rownames(codex_obs)
    ctype <- as.character(codex_obs$annotation)
    codex_xy <- obsm_spatial(ad)
    py_run_string("
def _slice_x(X):
    import numpy as np, scipy.sparse as sp
    return sp.csr_matrix(X).toarray() if sp.issparse(X) else np.asarray(X)
")
    X_codex <- py_to_r(py$`_slice_x`(ad$X))
    marker_names <- tryCatch(
      as.character(unlist(reticulate::iterate(ad$var_names), use.names = FALSE)),
      error = function(e) character(0))
    if (length(marker_names) != ncol(X_codex))
      marker_names <- paste0("marker_", seq_len(ncol(X_codex)))
    colnames(X_codex) <- make.unique(marker_names)

    ct_spatial <- data.frame(
      x_um      = as.numeric(codex_xy[, 1]),
      y_um      = as.numeric(codex_xy[, 2]),
      cell_type = ctype,
      stringsAsFactors = FALSE)
    ct_spatial <- ct_spatial[!is.na(ct_spatial$cell_type) &
                              nzchar(ct_spatial$cell_type), , drop = FALSE]
    write.csv(ct_spatial,
              file.path(DIR_91, "codex_celltype_spatial.csv"),
              row.names = FALSE)
    message(sprintf("[9.2] wrote codex_celltype_spatial.csv (%d cells)",
                    nrow(ct_spatial)))

    cert_domains <- paste0("D", cert_df$hssc_cert)
    cert_xy <- as.matrix(cert_df[, c("x_pxl", "y_pxl")])

    m <- match(codex_ids, cert_df$cell_id)
    used_mode <- "cell_id_join"
    dom_all <- rep(NA_character_, length(codex_ids))
    if (sum(!is.na(m)) >= 100L) {
      dom_all[!is.na(m)] <- cert_domains[m[!is.na(m)]]
    } else {
      message(sprintf(
        "[9.2] Few ID matches; NN in shared pixel frame (radius=%.2f)",
        max_radius_px))
      used_mode <- "nearest_cell_px"
      dom_all <- assign_codex_domains_nn(codex_xy, cert_xy, cert_domains,
                                          max_radius_px)
    }

    hit <- !is.na(dom_all) & nzchar(dom_all)
    message(sprintf("[9.2] %s (slide-wide): %d / %d CODEX cells assigned to domains",
                    used_mode, sum(hit), length(codex_ids)))

    # ROI-restricted composition (Fig2 G2 / G3 aligned): reuse slide-wide domain
    # assignments (same normalized NN registration), then keep only CODEX cells
    # whose spatial coordinates fall inside the Xenium ROI bbox.
    roi <- core$roi
    in_roi <- codex_xy[, 1] >= roi$x_pxl_min & codex_xy[, 1] <= roi$x_pxl_max &
      codex_xy[, 2] >= roi$y_pxl_min & codex_xy[, 2] <= roi$y_pxl_max
    message(sprintf("[9.2] CODEX cells in ROI: %d / %d",
                    sum(in_roi), length(codex_ids)))

    roi_mode <- paste0("roi_", used_mode)
    hit_roi <- in_roi & hit
    message(sprintf("[9.2] %s: %d / %d ROI CODEX cells assigned to domains",
                    roi_mode, sum(hit_roi), sum(in_roi)))

    ct_spatial_roi <- data.frame(
      x_um = as.numeric(codex_xy[hit_roi, 1]),
      y_um = as.numeric(codex_xy[hit_roi, 2]),
      cell_type = ctype[hit_roi],
      domain = dom_all[hit_roi],
      stringsAsFactors = FALSE)
    write.csv(ct_spatial_roi,
              file.path(DIR_91, "codex_celltype_spatial_roi.csv"),
              row.names = FALSE)

    comp_list <- list()
    if (sum(hit_roi) > 10L) {
      comp_roi <- as.data.frame(table(
        domain = dom_all[hit_roi], cell_type = ctype[hit_roi]),
        stringsAsFactors = FALSE)
      names(comp_roi) <- c("domain", "cell_type", "n")
      comp_roi$source <- roi_mode
      comp_list[[length(comp_list) + 1L]] <- comp_roi

      dom_u <- sort(unique(dom_all[hit_roi]))
      mean_mat <- vapply(dom_u, function(d) {
        rows <- which(hit_roi & dom_all == d)
        colMeans(X_codex[rows, , drop = FALSE])
      }, numeric(ncol(X_codex)))
      colnames(mean_mat) <- dom_u
      rownames(mean_mat) <- marker_names
      long_int <- as.data.frame(as.table(mean_mat), stringsAsFactors = FALSE)
      colnames(long_int) <- c("marker", "domain", "mean_intensity")
      long_int$source <- roi_mode
      write.csv(long_int, file.path(DIR_91, "codex_marker_intensity_long.csv"),
                row.names = FALSE)
    }

    if (sum(hit) > 10L) {
      comp_slide <- as.data.frame(table(
        domain = dom_all[hit], cell_type = ctype[hit]), stringsAsFactors = FALSE)
      names(comp_slide) <- c("domain", "cell_type", "n")
      comp_slide$source <- used_mode
      comp_list[[length(comp_list) + 1L]] <- comp_slide
    }

    if (length(comp_list) > 0L) {
      comp <- do.call(rbind, comp_list)
      write.csv(comp, file.path(DIR_91, "codex_composition_by_domain.csv"),
                row.names = FALSE)
    }

    write_json(list(
      used_mode = used_mode,
      roi_mode = roi_mode,
      n_assigned = sum(hit),
      n_assigned_roi = sum(hit_roi),
      n_codex_in_roi = sum(in_roi),
      match_rate = sum(hit) / length(codex_ids),
      match_rate_roi = sum(hit_roi) / max(sum(in_roi), 1L),
      max_radius_px = max_radius_px,
      roi_box = roi),
      file.path(DIR_91, "codex_runmode.json"), auto_unbox = TRUE)
  }
}

# ---- 9.4 markers ----
if ("9.4" %in% SECTIONS) {
  message("[9.4] Marker panel")
  h5ad <- get_arg("--h5ad") %||% H5AD_DEFAULT
  setup_py()
  adata <- import("anndata")$read_h5ad(h5ad)
  genes <- tryCatch(
    as.character(unlist(reticulate::iterate(adata$var_names), use.names = FALSE)),
    error = function(e) {
      var_df <- py_to_r(adata$var)
      if ("gene_name" %in% colnames(var_df)) as.character(var_df$gene_name)
      else rownames(var_df)
    })
  idx <- cert_df$cell_idx_in_h5ad - 1L
  py_run_string("
import numpy as np, scipy.sparse as sp
def _rows(X, rows):
    X = sp.csr_matrix(X) if not sp.issparse(X) else X
    return X[rows, :].toarray()
")
  X <- py_to_r(py$`_rows`(adata$X, np_array(as.integer(idx))))
  colnames(X) <- make.unique(genes)
  storage.mode(X) <- "double"
  lib <- rowSums(X)
  lib[lib == 0] <- 1
  X_log <- log1p(1e4 * X / lib)
  cert <- cert_df$hssc_cert
  dom_levels <- sort(unique(cert))

  # Module scores (diagnostic).
  rows <- list()
  for (grp in names(MARKERS_MODULE)) {
    g <- intersect(MARKERS_MODULE[[grp]], colnames(X_log))
    if (length(g) == 0L) next
    score <- rowMeans(X_log[, g, drop = FALSE])
    rows[[length(rows) + 1L]] <- data.frame(
      domain = paste0("D", cert_df$hssc_cert),
      marker_group = grp,
      score = score, stringsAsFactors = FALSE)
  }
  mod <- do.call(rbind, rows)
  write.csv(mod, file.path(DIR_93, "marker_module_scores_per_cell.csv"),
            row.names = FALSE)
  agg_mod <- aggregate(score ~ domain + marker_group, mod, mean)
  write.csv(agg_mod, file.path(DIR_93, "marker_module_by_domain.csv"),
            row.names = FALSE)

  # Per-gene mean log1p CPM for MakeFigure2 Panel I (Fig1 schema).
  markers_all <- MARKERS_PANEL
  for (g in names(MARKERS_PANEL_EXPANDED)) {
    if (g %in% names(markers_all)) {
      markers_all[[g]] <- unique(c(markers_all[[g]],
                                   MARKERS_PANEL_EXPANDED[[g]]))
    } else {
      markers_all[[g]] <- MARKERS_PANEL_EXPANDED[[g]]
    }
  }
  panel_present <- unique(unlist(markers_all))
  panel_present <- intersect(panel_present, colnames(X_log))
  if (length(panel_present) > 0L) {
    dom_means <- vapply(dom_levels, function(d) {
      colMeans(X_log[cert == d, panel_present, drop = FALSE])
    }, numeric(length(panel_present)))
    if (length(dom_levels) == 1L)
      dom_means <- matrix(dom_means, ncol = 1,
                          dimnames = list(panel_present,
                                          paste0("D", dom_levels)))
    dom_means <- t(dom_means)
    rownames(dom_means) <- paste0("D", dom_levels)
    long <- do.call(rbind, lapply(names(markers_all), function(g) {
      markers <- intersect(markers_all[[g]], panel_present)
      if (length(markers) == 0L) return(NULL)
      sub <- dom_means[, markers, drop = FALSE]
      out <- reshape2::melt(sub, varnames = c("domain", "marker"),
                            value.name = "mean_log1p")
      out$group <- g
      out
    }))
    long$group <- factor(long$group, levels = names(markers_all))
    long$marker <- factor(as.character(long$marker), levels = panel_present)
    long$domain <- factor(long$domain, levels = paste0("D", dom_levels))
    write.csv(long, file.path(DIR_93, "marker_by_domain_long.csv"),
              row.names = FALSE)
    message(sprintf("[9.4] wrote marker_by_domain_long.csv (%d rows)",
                    nrow(long)))
  } else {
    warning("[9.4] no panel markers found in h5ad; skipping per-gene export")
  }

  p <- ggplot(agg_mod, aes(domain, marker_group, fill = score)) +
    geom_tile() + scale_fill_viridis_c() + theme_minimal() +
    labs(title = "Marker module scores by certified domain")
  ggsave(file.path(DIR_93, "marker_heatmap.pdf"), p, width = 8, height = 5)
}

# ---- 9.3 immune neighborhood ----
if ("9.3" %in% SECTIONS) {
  message("[9.3] Immune neighborhood composition")
  coords <- as.matrix(cert_df[, c("x_pxl", "y_pxl")])
  n <- nrow(coords)
  k <- min(K_NN_NB, n - 1L)
  dmat <- as.matrix(dist(coords))
  nb_frac <- matrix(0, n, 6)
  colnames(nb_frac) <- c("B_frac", "CD4T_frac", "CD8T_frac", "APC_frac",
                         "Epi_frac", "Strom_frac")
  ann <- cert_df$annotation
  for (i in seq_len(n)) {
    o <- order(dmat[i, ])[2:(k + 1L)]
    a <- ann[o]
    nb_frac[i, 1] <- mean(a %in% "B")
    nb_frac[i, 2] <- mean(a == "CD4T")
    nb_frac[i, 3] <- mean(a == "CD8T")
    nb_frac[i, 4] <- mean(a %in% APC_TYPES)
    nb_frac[i, 5] <- mean(a == "Epithelial")
    nb_frac[i, 6] <- mean(a == "Fibroblast")
  }
  nb_df <- data.frame(cell_id = cert_df$cell_id,
                      domain = paste0("D", cert_df$hssc_cert),
                      nb_frac, stringsAsFactors = FALSE)
  write.csv(nb_df, file.path(DIR_94, "immune_neighborhood_per_cell.csv"), row.names = FALSE)
  agg_nb <- aggregate(. ~ domain, nb_df[, c("domain", colnames(nb_frac))], mean)
  write.csv(agg_nb, file.path(DIR_94, "immune_neighborhood_by_domain.csv"), row.names = FALSE)

  # auto-pick TLS-like vs immune-rich comparator domains
  dom_lev <- unique(cert_df$hssc_cert)
  dom_score <- vapply(dom_lev, function(d) {
    w <- cert_df$annotation[cert_df$hssc_cert == d]
    mean(w %in% TLS_TYPES)
  }, numeric(1))
  names(dom_score) <- paste0("D", dom_lev)
  ord <- order(dom_score, decreasing = TRUE)
  tls_dom <- names(dom_score)[ord[1]]
  comp_dom <- if (length(ord) > 1L) names(dom_score)[ord[2]] else tls_dom
  focus <- data.frame(tls_like_domain = tls_dom,
                      immune_rich_comparator = comp_dom,
                      domain_B_T_score = dom_score)
  write.csv(focus, file.path(DIR_94, "focus_domains.csv"), row.names = FALSE)
  write.csv(dom_score, file.path(DIR_94, "domain_immune_scores.csv"), row.names = FALSE)

  cmp <- agg_nb[agg_nb$domain %in% c(tls_dom, comp_dom), , drop = FALSE]
  p <- ggplot(reshape2::melt(cmp, id.vars = "domain"),
              aes(domain, variable, fill = value)) +
    geom_tile() + scale_fill_viridis_c() + theme_minimal() +
    labs(title = sprintf("Neighborhood composition: %s vs %s", tls_dom, comp_dom))
  ggsave(file.path(DIR_94, "immune_neighborhood_heatmap.pdf"), p, width = 7, height = 5)
}

message("[BV] Done -> ", BV_ROOT)
