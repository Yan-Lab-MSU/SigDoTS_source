# 20260625_v0.2.4_VisiumHD_OV_biological_verification.R
# Consolidated orthogonal-validation script for the spaSigClust v0.2.4
# OV Visium HD 8 um demonstration.  Covers sections 8.1 / 8.2 / 8.3 of
# documentation/20260525_OV_VisiumHD_8um_SpatialSHC_Verification_Plan.md:
#
#   8.1  CODEX cell-label validation
#   8.2  scRNA-seq-style validation -- SPATCH per-bin cell-type annotation
#        (the bin h5ad obs$annotation column).  No cell2location required.
#   8.3  Pre-specified marker / signature validation
#
# Section 8.4 (registration robustness) is intentionally dropped from this
# demonstration.
#
# Inputs
# ------
#   - results/<date>_spaSigClustHC_VisiumHD_OV_v0.2.4_SpatialSHC_ROI_BANKSY_K=<K>/
#       ov_visiumhd_results.rds            (HSSC certified labels + bin index)
#   - data/spatch/ov_hd_ffpe/visium_hd/<...>.h5ad
#       The 8 um bin AnnData (counts + spatial coords + SPATCH per-bin
#       cell-type label in obs$annotation).  Drives 8.1 per_bin, 8.2, 8.3.
#   - data/spatch/ov_hd_ffpe/codex/<proteome>.h5ad
#       SPATCH CODEX proteome h5ad (cells x markers + obs$annotation).
#       Drives 8.1 nearest_cell + the new CODEX cell-type spatial CSV.
#
# Outputs (all under
#   results/{DATE_CODE}_v0.2.4_VisiumHD_OV_biological_verification/):
#   81_CODEX/
#     codex_composition_by_domain.csv      (long-form, source = per_bin /
#                                           nearest_cell)
#     codex_composition_stackedbar.pdf
#     codex_marker_intensity_long.csv      (nearest_cell)
#     codex_marker_enrichment_heatmap.pdf  (nearest_cell)
#     codex_enrichment_pvalues.csv
#     codex_celltype_spatial.csv           (NEW: CODEX cells in bin-aligned
#                                           um coords with cell-type label)
#     codex_runmode.json
#   82_scRNAseq/
#     F1_celltype_heatmap.csv              (SPATCH bin annotation: long form,
#                                           domain, cell_type, n, frac, log2OE)
#     F1_celltype_heatmap.pdf              (preview; superseded by Figure 1)
#   83_marker/
#     marker_by_domain_long.csv
#     marker_heatmap.pdf
#     marker_module_scores_per_bin.csv
#     marker_module_boxplots.pdf
#
# Usage
# -----
#   Rscript scripts/20260625_v0.2.4_VisiumHD_OV_biological_verification.R \
#     [--rds <ov_visiumhd_results.rds>] \
#     [--bin-h5ad <visium_hd.h5ad>] \
#     [--codex-h5ad <codex_proteome.h5ad>] \
#     [--codex-mode {per_bin,nearest_cell,auto}] \
#     [--max-radius-um <float>] \
#     [--sections 8.1,8.2,8.3]

suppressPackageStartupMessages({
  library(jsonlite)
  library(reticulate)
  library(Matrix)
  library(ggplot2)
  library(reshape2)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ----------------------------------------------------------------------------
# CLI parsing
# ----------------------------------------------------------------------------
.cli_args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- which(.cli_args == flag)
  if (length(i) == 0L) return(default)
  if (i + 1L > length(.cli_args)) return(default)
  .cli_args[i + 1L]
}

ARG_RDS         <- get_arg("--rds")
ARG_BIN_H5AD    <- get_arg("--bin-h5ad")
ARG_CODEX_H5AD  <- get_arg("--codex-h5ad")
ARG_CODEX_MODE  <- get_arg("--codex-mode", "auto")
ARG_MAX_RADIUS_UM <- as.numeric(get_arg("--max-radius-um", "12"))
ARG_SECTIONS    <- get_arg("--sections", "8.1,8.2,8.3")

SECTIONS_REQ <- strsplit(ARG_SECTIONS, ",", fixed = TRUE)[[1L]]
SECTIONS_REQ <- trimws(SECTIONS_REQ)

# ----------------------------------------------------------------------------
# Project constants
# ----------------------------------------------------------------------------
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results")
DATA_VISIUM  <- file.path(PROJECT_ROOT, "data", "spatch", "ov_hd_ffpe",
                          "visium_hd")
DATA_CODEX   <- file.path(PROJECT_ROOT, "data", "spatch", "ov_hd_ffpe",
                          "codex")

BV_ROOT <- file.path(RESULTS_ROOT,
                     paste0(format(Sys.Date(), "%Y%m%d"),
                            "_v0.2.4_VisiumHD_OV_biological_verification"))
DIR_81  <- file.path(BV_ROOT, "81_CODEX")
DIR_82  <- file.path(BV_ROOT, "82_scRNAseq")
DIR_83  <- file.path(BV_ROOT, "83_marker")
for (d in c(BV_ROOT, DIR_81, DIR_82, DIR_83))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

CELL2LOC_PY <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"

# Marker panel for 8.3.  Keys match `names(CELLTYPE_GROUPS)` in
# MakeFigure1.R so Panel I facets line up with the cross-panel semantic
# colour scheme.  This main-figure panel is intentionally focused on
# interpretable tissue programs rather than every annotated immune subtype.
# Section 8.3 intersects against the bin h5ad var_names, so absent symbols
# are silently dropped.
MARKERS <- list(
  Tumor       = c("EPCAM", "KRT8", "KRT19", "MUC1", "PAX8"),
  Fibroblast  = c("COL1A1", "COL1A2", "DCN", "LUM"),
  SMC         = c("TAGLN", "ACTA2", "MCAM", "MYH11"),
  Endothelial = c("PECAM1", "VWF", "CDH5", "CLDN5"),
  Myeloid     = c("C1QA", "C1QB", "C1QC", "APOE", "CD68", "CD14"),
  BPlasma     = c("IGHG1", "MZB1", "JCHAIN", "CD79A")
)

# SPATCH bin h5ad obs column that contains the categorical per-bin cell-type
# annotation (used by section 8.2 and as the per_bin path for section 8.1).
SPATCH_BIN_ANNOT_COL <- "annotation"

# ----------------------------------------------------------------------------
# 0. Common loaders (called once)
# ----------------------------------------------------------------------------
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

locate_h5ad <- function(arg, dir) {
  if (!is.null(arg)) {
    if (!file.exists(arg)) stop(sprintf("--h5ad %s not found", arg))
    return(normalizePath(arg))
  }
  cand <- list.files(dir, pattern = "\\.h5ad$",
                     recursive = TRUE, full.names = TRUE)
  if (length(cand) == 0L) return(NA_character_)
  preferred <- cand[grepl("(?:^|[^0-9])(8um|008um|8\\.0um)",
                           basename(cand), ignore.case = TRUE)]
  if (length(preferred) > 0L) cand <- preferred
  normalizePath(cand[1])
}

setup_reticulate <- function() {
  Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
  reticulate::use_python(CELL2LOC_PY, required = TRUE)
}

# Tiny Python helper for 2-D AnnData.X slicing (reticulate cannot do
# Python-style `[:, j]` indexing directly).
.ensure_slice_helper <- function() {
  reticulate::py_run_string(paste(
    "def _ov_slice(adata_X, rows, cols):",
    "    import scipy.sparse as _sp",
    "    X = _sp.csr_matrix(adata_X) if not _sp.issparse(adata_X) else adata_X",
    "    if rows is not None:",
    "        X = X[rows, :]",
    "    if cols is not None:",
    "        X = X[:, cols]",
    "    return X.toarray()",
    sep = "\n"))
}

# Use AnnData's read_h5ad lazily (some OV h5ads are large; we only need a
# subset of bins).
read_h5ad <- function(path) {
  ad <- reticulate::import("anndata")
  ad$read_h5ad(path)
}

obsm_spatial <- function(adata) {
  obsm_keys <- tryCatch(unlist(reticulate::iterate(adata$obsm$keys())),
                         error = function(e) character(0))
  if ("spatial" %in% obsm_keys) {
    out <- as.matrix(reticulate::py_to_r(adata$obsm[["spatial"]]))
    colnames(out) <- c("x_pxl", "y_pxl")
    return(out)
  }
  obs <- reticulate::py_to_r(adata$obs)
  if (all(c("pxl_col_in_fullres", "pxl_row_in_fullres") %in% colnames(obs))) {
    return(cbind(x_pxl = as.numeric(obs$pxl_col_in_fullres),
                 y_pxl = as.numeric(obs$pxl_row_in_fullres)))
  }
  if (all(c("array_col", "array_row") %in% colnames(obs))) {
    return(cbind(x_pxl = as.numeric(obs$array_col),
                 y_pxl = as.numeric(obs$array_row)))
  }
  stop("No usable spatial coordinates in h5ad")
}

# ----------------------------------------------------------------------------
# 1. Section 8.1 -- CODEX cell-label validation
# ----------------------------------------------------------------------------
detect_codex_per_bin_column <- function(obs_df) {
  pat <- "(?i)^(codex|spatch[._-]?codex)([._-]?cell)?[._-]?(type|label|celltype)?$"
  hits <- grep(pat, colnames(obs_df), value = TRUE)
  if (length(hits) == 0L) {
    return(NA_character_)
  }
  hits[1]
}

# Nearest-bin lookup for a set of CODEX cell coordinates against the certified
# bin coordinates.  Returns assigned bin_idx_in_h5ad (NA when no bin lies
# within max_radius_px).
nearest_bin_assignment <- function(cell_coords, bin_coords,
                                   bin_ids, max_radius_px) {
  if (nrow(cell_coords) == 0L)
    return(rep(NA_integer_, 0L))
  # Pick the nearest bin via a simple grid-bucketing heuristic so we don't
  # need a KD-tree for what's typically ~1e5 cells x ~1e5 bins in one ROI.
  # Bucket bins by integer cells, then for each query cell only consider
  # the bins within +-1 bucket.
  px_step <- max(max_radius_px, 1)
  bin_bx <- floor(bin_coords[, 1] / px_step)
  bin_by <- floor(bin_coords[, 2] / px_step)
  key <- paste0(bin_bx, "_", bin_by)
  bucket <- split(seq_len(nrow(bin_coords)), key)
  n_cells <- nrow(cell_coords)
  assigned <- rep(NA_integer_, n_cells)
  for (i in seq_len(n_cells)) {
    cbx <- floor(cell_coords[i, 1] / px_step)
    cby <- floor(cell_coords[i, 2] / px_step)
    candidates <- integer(0)
    for (dx in -1L:1L) for (dy in -1L:1L) {
      k <- paste0(cbx + dx, "_", cby + dy)
      if (!is.null(bucket[[k]]))
        candidates <- c(candidates, bucket[[k]])
    }
    if (length(candidates) == 0L) next
    dx <- bin_coords[candidates, 1] - cell_coords[i, 1]
    dy <- bin_coords[candidates, 2] - cell_coords[i, 2]
    d2 <- dx * dx + dy * dy
    best <- which.min(d2)
    if (sqrt(d2[best]) <= max_radius_px)
      assigned[i] <- bin_ids[candidates[best]]
  }
  assigned
}

section_81_codex <- function(bin_index, cert_df, codex_mode, max_radius_um,
                             bin_h5ad_path, codex_h5ad_path) {
  message("[8.1-CODEX] start (mode=", codex_mode, ")")
  used_mode <- "skipped"
  composition_rows <- list()
  intensity_long <- NULL
  pval_rows <- NULL
  meta <- list(requested_mode = codex_mode,
               max_radius_um = max_radius_um,
               max_radius_px = NA_real_,
               n_cells_projected = NA_integer_,
               n_bins_covered = NA_integer_)

  # ---- per_bin path: look for a CODEX label column in the bin obs ----
  did_per_bin <- FALSE
  if (codex_mode %in% c("per_bin", "auto") && !is.na(bin_h5ad_path)) {
    setup_reticulate()
    adata_bin <- read_h5ad(bin_h5ad_path)
    obs_bin <- reticulate::py_to_r(adata_bin$obs)
    label_col <- detect_codex_per_bin_column(obs_bin)
    if (!is.na(label_col)) {
      did_per_bin <- TRUE
      message("[8.1-CODEX] per_bin: reading column '", label_col, "'")
      idx <- cert_df$bin_idx_in_h5ad
      labels_all <- as.character(obs_bin[[label_col]])
      labels_cert <- labels_all[idx]
      ok <- !is.na(labels_cert) & nzchar(labels_cert)
      if (sum(ok) > 0L) {
        tab <- as.data.frame(table(
          domain = paste0("D", cert_df$hssc_cert[ok]),
          cell_type = labels_cert[ok]),
          stringsAsFactors = FALSE)
        tab <- tab[tab$Freq > 0L, , drop = FALSE]
        colnames(tab)[colnames(tab) == "Freq"] <- "n"
        tab$source <- "per_bin"
        composition_rows[[length(composition_rows) + 1L]] <- tab
      }
    } else {
      message("[8.1-CODEX] per_bin: no CODEX label column found in bin obs")
    }
  }

  # ---- nearest_cell path: project CODEX cells to nearest 8 um bin ----
  did_nearest <- FALSE
  if ((codex_mode == "nearest_cell") ||
      (codex_mode == "auto") ||
      (codex_mode == "per_bin" && !did_per_bin)) {
    if (is.na(codex_h5ad_path)) {
      message("[8.1-CODEX] nearest_cell: no CODEX h5ad found; skipping")
    } else {
      did_nearest <- TRUE
      setup_reticulate()
      message("[8.1-CODEX] nearest_cell: reading CODEX h5ad ", codex_h5ad_path)
      adata_codex <- read_h5ad(codex_h5ad_path)
      codex_obs <- reticulate::py_to_r(adata_codex$obs)
      codex_coords <- tryCatch(obsm_spatial(adata_codex),
                                error = function(e) NULL)
      if (is.null(codex_coords)) {
        message("[8.1-CODEX] nearest_cell: no spatial coords in CODEX h5ad; skipping")
        did_nearest <- FALSE
      } else {
        # Detect cell-type label column.
        candidate_cols <- c("cell_type", "celltype", "CellType", "Cell_Type",
                            "majortype", "annotation", "leiden_label", "label",
                            "spatch_celltype", "spatch_cell_type")
        ctype_col <- intersect(candidate_cols, colnames(codex_obs))
        if (length(ctype_col) == 0L) {
          # Pick the first categorical-looking string column.
          cat_cols <- vapply(codex_obs, function(x) {
            (is.factor(x) || is.character(x)) &&
              length(unique(x)) <= 50L && length(unique(x)) >= 2L
          }, logical(1))
          ctype_col <- colnames(codex_obs)[which(cat_cols)[1]]
        }
        if (length(ctype_col) == 0L || is.na(ctype_col[1])) {
          message("[8.1-CODEX] nearest_cell: could not detect CODEX label column; skipping")
          did_nearest <- FALSE
        } else {
          ctype_col <- ctype_col[1]
          message("[8.1-CODEX] nearest_cell: cell-type label column = '",
                  ctype_col, "'")
          # Both bin and CODEX coords live in the same physical frame
          # (micrometres for the SPATCH OV dataset), so the nearest-bin
          # radius is just max_radius_um.  We keep `max_radius_px` as the
          # name only to stay consistent with the runmode metadata.
          bin_coords_cert <- as.matrix(cert_df[, c("x_pxl", "y_pxl")])
          max_radius_px <- max_radius_um
          meta$max_radius_px <- as.numeric(max_radius_px)
          message(sprintf(
            "[8.1-CODEX] nearest_cell: radius=%.2f um (bin and CODEX coords share frame)",
            max_radius_px))

          # Project each CODEX cell to the nearest *certified* bin.
          bin_ids_cert <- cert_df$bin_idx_in_h5ad
          assigned_bin <- nearest_bin_assignment(
            cell_coords  = codex_coords,
            bin_coords   = bin_coords_cert,
            bin_ids      = bin_ids_cert,
            max_radius_px = max_radius_px)
          n_proj <- sum(!is.na(assigned_bin))
          meta$n_cells_projected <- n_proj
          meta$n_bins_covered <- length(unique(stats::na.omit(assigned_bin)))
          message(sprintf("[8.1-CODEX] nearest_cell: %d / %d cells projected, %d bins covered",
                          n_proj, nrow(codex_coords), meta$n_bins_covered))

          # ---- CODEX cell-type spatial CSV ----
          # Save all CODEX cells in the same coordinate space as the bin h5ad
          # (both are in micrometres for the SPATCH OV dataset).  The figure
          # script clips to the ROI bbox for Panel G3.
          ct_spatial <- data.frame(
            x_um      = as.numeric(codex_coords[, 1]),
            y_um      = as.numeric(codex_coords[, 2]),
            cell_type = as.character(codex_obs[[ctype_col]]),
            stringsAsFactors = FALSE)
          # Drop empties / NAs to keep the figure scatter clean.
          ct_spatial <- ct_spatial[!is.na(ct_spatial$cell_type) &
                                    nzchar(ct_spatial$cell_type), ,
                                    drop = FALSE]
          CT_SPATIAL_CSV <- file.path(DIR_81, "codex_celltype_spatial.csv")
          write.csv(ct_spatial, CT_SPATIAL_CSV, row.names = FALSE)
          message(sprintf("[8.1-CODEX] wrote %s (%d CODEX cells)",
                          CT_SPATIAL_CSV, nrow(ct_spatial)))
          if (n_proj > 0L) {
            cell_df <- data.frame(
              bin_id    = assigned_bin,
              cell_type = as.character(codex_obs[[ctype_col]]),
              stringsAsFactors = FALSE)
            cell_df <- cell_df[!is.na(cell_df$bin_id), , drop = FALSE]
            cert_map <- setNames(cert_df$hssc_cert, cert_df$bin_idx_in_h5ad)
            cell_df$domain <- paste0("D", cert_map[as.character(cell_df$bin_id)])
            tab <- as.data.frame(table(
              domain    = cell_df$domain,
              cell_type = cell_df$cell_type), stringsAsFactors = FALSE)
            tab <- tab[tab$Freq > 0L, , drop = FALSE]
            colnames(tab)[colnames(tab) == "Freq"] <- "n"
            tab$source <- "nearest_cell"
            composition_rows[[length(composition_rows) + 1L]] <- tab

            # Marker-intensity heatmap (mean per (domain, marker)).
            X_codex <- tryCatch({
              .ensure_slice_helper()
              .py_main <- reticulate::py
              reticulate::py_to_r(.py_main$`_ov_slice`(
                adata_codex$X, NULL, NULL))
            }, error = function(e) {
              message("[8.1-CODEX] nearest_cell: failed to densify CODEX X: ",
                      conditionMessage(e))
              NULL
            })
            if (!is.null(X_codex)) {
              storage.mode(X_codex) <- "double"
              var_df <- reticulate::py_to_r(adata_codex$var)
              marker_names <- if ("gene_name" %in% colnames(var_df))
                as.character(var_df$gene_name) else rownames(var_df)
              marker_names <- make.unique(marker_names)
              colnames(X_codex) <- marker_names
              proj_idx <- which(!is.na(assigned_bin))
              X_proj <- X_codex[proj_idx, , drop = FALSE]
              domain_proj <- paste0("D", cert_map[
                as.character(assigned_bin[proj_idx])])
              dom_levels <- sort(unique(domain_proj))
              mean_mat <- vapply(dom_levels, function(d) colMeans(
                X_proj[domain_proj == d, , drop = FALSE]),
                numeric(ncol(X_proj)))
              if (length(dom_levels) == 1L)
                mean_mat <- matrix(mean_mat, ncol = 1,
                                   dimnames = list(marker_names, dom_levels))
              long_int <- as.data.frame(as.table(t(mean_mat)),
                                        stringsAsFactors = FALSE)
              colnames(long_int) <- c("domain", "marker", "mean_intensity")
              intensity_long <- long_int
            }
          }
        }
      }
    }
  }

  if (did_per_bin && did_nearest) used_mode <- "per_bin+nearest_cell"
  else if (did_per_bin)            used_mode <- "per_bin"
  else if (did_nearest)            used_mode <- "nearest_cell"
  meta$used_mode <- used_mode

  if (length(composition_rows) == 0L) {
    message("[8.1-CODEX] no usable CODEX data; section produced nothing")
    write_json(meta, file.path(DIR_81, "codex_runmode.json"),
               pretty = TRUE, auto_unbox = TRUE)
    return(invisible(NULL))
  }

  comp <- do.call(rbind, composition_rows)
  comp$domain <- factor(comp$domain,
                        levels = sort(unique(comp$domain)))
  COMP_CSV <- file.path(DIR_81, "codex_composition_by_domain.csv")
  write.csv(comp, COMP_CSV, row.names = FALSE)
  message(sprintf("[8.1-CODEX] wrote %s", COMP_CSV))

  # Stacked bar (preferring per_bin if both sources present).
  preferred_source <- if (any(comp$source == "per_bin")) "per_bin" else "nearest_cell"
  comp_plot <- comp[comp$source == preferred_source, , drop = FALSE]
  comp_plot$cell_type <- factor(comp_plot$cell_type,
                                levels = sort(unique(comp_plot$cell_type)))
  totals <- aggregate(n ~ domain, comp_plot, sum)
  comp_plot <- merge(comp_plot, totals,
                     by = "domain", suffixes = c("", "_total"))
  comp_plot$frac <- comp_plot$n / comp_plot$n_total
  STACK_PDF <- file.path(DIR_81, "codex_composition_stackedbar.pdf")
  pal_n <- length(unique(comp_plot$cell_type))
  pal <- grDevices::hcl.colors(max(pal_n, 3L), "Set3")
  p_stack <- ggplot(comp_plot,
                    aes(x = domain, y = frac, fill = cell_type)) +
    geom_bar(stat = "identity", width = 0.85) +
    scale_fill_manual(values = pal[seq_len(pal_n)]) +
    theme_minimal(base_size = 9) +
    theme(panel.grid = element_blank(),
          legend.position = "right",
          legend.text = element_text(size = 6),
          legend.key.size = unit(3, "mm")) +
    labs(x = "HSSC certified domain",
         y = "fraction",
         fill = "CODEX cell type",
         title = sprintf(
           "OV Visium HD -- CODEX composition per certified domain (%s)",
           preferred_source))
  ggsave(STACK_PDF, p_stack, width = 150, height = 90, units = "mm")
  message(sprintf("[8.1-CODEX] wrote %s", STACK_PDF))

  # Marker-intensity heatmap (nearest_cell only).
  if (!is.null(intensity_long)) {
    HEAT_PDF <- file.path(DIR_81, "codex_marker_enrichment_heatmap.pdf")
    HEAT_CSV <- file.path(DIR_81, "codex_marker_intensity_long.csv")
    write.csv(intensity_long, HEAT_CSV, row.names = FALSE)
    intensity_long$domain <- factor(intensity_long$domain,
                                    levels = sort(unique(intensity_long$domain)))
    intensity_long$marker <- factor(intensity_long$marker,
                                    levels = sort(unique(intensity_long$marker)))
    p_heat <- ggplot(intensity_long,
                     aes(x = domain, y = marker, fill = mean_intensity)) +
      geom_tile() +
      scale_fill_viridis_c(option = "magma", name = "mean intensity") +
      theme_minimal(base_size = 9) +
      theme(panel.grid = element_blank(),
            axis.text.y = element_text(size = 7)) +
      labs(x = "HSSC certified domain", y = NULL,
           title = "OV CODEX marker-intensity per certified domain")
    ggsave(HEAT_PDF, p_heat,
           width = 110,
           height = max(80, 8 + 6 * nlevels(intensity_long$marker)),
           units = "mm", limitsize = FALSE)
    message(sprintf("[8.1-CODEX] wrote %s", HEAT_PDF))
    message(sprintf("[8.1-CODEX] wrote %s", HEAT_CSV))
  }

  # Chi-square / Fisher enrichment per cell-type (counts across domains).
  comp_pv <- comp[comp$source == preferred_source, , drop = FALSE]
  wide_counts <- reshape2::dcast(comp_pv, cell_type ~ domain,
                                 value.var = "n", fill = 0)
  rownames(wide_counts) <- wide_counts$cell_type
  wide_counts$cell_type <- NULL
  pval_rows <- do.call(rbind, lapply(rownames(wide_counts), function(ct) {
    x <- as.numeric(wide_counts[ct, , drop = FALSE])
    other <- colSums(wide_counts) - x
    m <- rbind(x, other)
    if (any(rowSums(m) == 0) || ncol(m) < 2L)
      return(data.frame(cell_type = ct, n_total = sum(x),
                        p_chisq = NA_real_, p_fisher = NA_real_,
                        stringsAsFactors = FALSE))
    chisq <- tryCatch(suppressWarnings(stats::chisq.test(m)$p.value),
                       error = function(e) NA_real_)
    fisher <- tryCatch(stats::fisher.test(m,
                                            simulate.p.value = TRUE,
                                            B = 5000L)$p.value,
                        error = function(e) NA_real_)
    data.frame(cell_type = ct, n_total = sum(x),
               p_chisq = chisq, p_fisher = fisher,
               stringsAsFactors = FALSE)
  }))
  PVAL_CSV <- file.path(DIR_81, "codex_enrichment_pvalues.csv")
  write.csv(pval_rows, PVAL_CSV, row.names = FALSE)
  message(sprintf("[8.1-CODEX] wrote %s", PVAL_CSV))

  RUN_JSON <- file.path(DIR_81, "codex_runmode.json")
  write_json(meta, RUN_JSON, pretty = TRUE, auto_unbox = TRUE,
             na = "null")
  message(sprintf("[8.1-CODEX] wrote %s", RUN_JSON))

  invisible(NULL)
}

# ----------------------------------------------------------------------------
# 2. Section 8.2 -- scRNA-seq-style validation via SPATCH per-bin annotation
# ----------------------------------------------------------------------------
# Instead of running cell2location, we consume the bin h5ad obs$annotation
# column (SPATCH already provides a per-bin cell-type label) and aggregate to
# certified domains.  Output is a long-form CSV used directly by the figure
# script.
section_82_scrnaseq <- function(bin_index, cert_df, bin_h5ad_path) {
  message("[8.2-scRNA] start (SPATCH per-bin annotation)")
  if (is.na(bin_h5ad_path) || !file.exists(bin_h5ad_path)) {
    message("[8.2-scRNA] no bin h5ad; skip section")
    return(invisible(NULL))
  }

  setup_reticulate()
  adata_bin <- read_h5ad(bin_h5ad_path)
  obs_bin <- reticulate::py_to_r(adata_bin$obs)
  if (!(SPATCH_BIN_ANNOT_COL %in% colnames(obs_bin))) {
    message(sprintf(
      "[8.2-scRNA] bin h5ad has no '%s' column; skip section",
      SPATCH_BIN_ANNOT_COL))
    return(invisible(NULL))
  }
  labels_all  <- as.character(obs_bin[[SPATCH_BIN_ANNOT_COL]])
  labels_cert <- labels_all[cert_df$bin_idx_in_h5ad]
  ok <- !is.na(labels_cert) & nzchar(labels_cert)
  if (sum(ok) == 0L) {
    message("[8.2-scRNA] no certified bins with SPATCH annotation; skip section")
    return(invisible(NULL))
  }
  message(sprintf("[8.2-scRNA] %d / %d certified bins have SPATCH annotation",
                  sum(ok), nrow(cert_df)))

  df_cert <- data.frame(
    domain    = paste0("D", cert_df$hssc_cert[ok]),
    cell_type = labels_cert[ok],
    stringsAsFactors = FALSE)

  # Per-bin annotation CSV (used by the figure script for the SPATCH
  # transcriptomic cell-type spatial scatter panel).  Includes coords +
  # HSSC domain + SPATCH cell type for every certified bin that has a
  # non-empty annotation.
  per_bin <- data.frame(
    bin_idx_in_h5ad = cert_df$bin_idx_in_h5ad[ok],
    x_um            = cert_df$x_pxl[ok],
    y_um            = cert_df$y_pxl[ok],
    hssc_cert       = cert_df$hssc_cert[ok],
    cell_type       = labels_cert[ok],
    stringsAsFactors = FALSE)
  PER_BIN_CSV <- file.path(DIR_82, "per_bin_annotation.csv")
  write.csv(per_bin, PER_BIN_CSV, row.names = FALSE)
  message(sprintf("[8.2-scRNA] wrote %s (%d bins)",
                  PER_BIN_CSV, nrow(per_bin)))

  # Contingency: domain x cell_type counts and fractions; log2 OE for
  # enrichment ((n_dc / n_d) / (n_c / n_total)).
  tab <- as.data.frame(table(domain    = df_cert$domain,
                              cell_type = df_cert$cell_type),
                       stringsAsFactors = FALSE)
  colnames(tab)[colnames(tab) == "Freq"] <- "n"
  n_total <- sum(tab$n)
  n_domain <- tapply(tab$n, tab$domain, sum)
  n_celltype <- tapply(tab$n, tab$cell_type, sum)
  tab$n_domain   <- as.numeric(n_domain[tab$domain])
  tab$n_celltype <- as.numeric(n_celltype[tab$cell_type])
  tab$frac       <- tab$n / tab$n_domain
  expected_frac  <- tab$n_celltype / n_total
  # Pseudocount avoids -Inf when n=0 or domain-level fraction is 0.
  eps <- 1e-3
  tab$log2OE <- log2((tab$frac + eps) / (expected_frac + eps))
  tab <- tab[order(tab$domain, tab$cell_type), , drop = FALSE]

  CSV <- file.path(DIR_82, "F1_celltype_heatmap.csv")
  write.csv(tab, CSV, row.names = FALSE)
  message(sprintf("[8.2-scRNA] wrote %s (%d rows, %d domains x %d cell types)",
                  CSV, nrow(tab), length(n_domain), length(n_celltype)))

  # Preview heatmap (the final figure is composed by MakeFigure1.R).
  long <- tab
  long$domain    <- factor(long$domain,    levels = sort(unique(tab$domain)))
  long$cell_type <- factor(long$cell_type,
                            levels = names(sort(n_celltype, decreasing = TRUE)))
  PDF <- file.path(DIR_82, "F1_celltype_heatmap.pdf")
  lim <- max(abs(long$log2OE), na.rm = TRUE)
  p_heat <- ggplot(long, aes(x = domain, y = cell_type, fill = log2OE)) +
    geom_tile() +
    scale_fill_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426",
                         midpoint = 0, limits = c(-lim, lim),
                         name = "log2 O/E") +
    theme_minimal(base_size = 9) +
    theme(panel.grid = element_blank(),
          axis.text.y = element_text(size = 7),
          axis.text.x = element_text(angle = 0)) +
    labs(x = "HSSC certified domain", y = NULL,
         title = "SPATCH cell-type enrichment per certified domain")
  ggsave(PDF, p_heat,
         width = 110,
         height = max(70, 8 + 6 * length(n_celltype)),
         units = "mm", limitsize = FALSE)
  message(sprintf("[8.2-scRNA] wrote %s", PDF))

  invisible(NULL)
}

# ----------------------------------------------------------------------------
# 3. Section 8.3 -- pre-specified marker / signature validation
# ----------------------------------------------------------------------------
section_83_marker <- function(bin_index, cert_df, bin_h5ad_path) {
  message("[8.3-marker] start")
  if (is.na(bin_h5ad_path) || !file.exists(bin_h5ad_path)) {
    message("[8.3-marker] no bin h5ad; skip section")
    return(invisible(NULL))
  }
  setup_reticulate()
  .ensure_slice_helper()
  adata <- read_h5ad(bin_h5ad_path)
  var_df <- reticulate::py_to_r(adata$var)
  gene_names <- if ("gene_name" %in% colnames(var_df))
    as.character(var_df$gene_name) else rownames(var_df)
  gene_names <- make.unique(gene_names)

  panel <- unique(unlist(MARKERS))
  panel_present <- intersect(panel, gene_names)
  panel_missing <- setdiff(panel, gene_names)
  if (length(panel_missing) > 0L)
    message(sprintf("[8.3-marker] %d markers absent: %s",
                    length(panel_missing),
                    paste(panel_missing, collapse = ", ")))
  if (length(panel_present) == 0L) {
    message("[8.3-marker] no panel genes present in h5ad; skip section")
    return(invisible(NULL))
  }
  message(sprintf("[8.3-marker] using %d / %d markers",
                  length(panel_present), length(panel)))

  gene_idx <- match(panel_present, gene_names) - 1L
  bin_idx <- bin_index$bin_idx_in_h5ad - 1L

  .py_main <- reticulate::py
  counts <- reticulate::py_to_r(.py_main$`_ov_slice`(
    adata$X,
    reticulate::np_array(as.integer(bin_idx)),
    reticulate::np_array(as.integer(gene_idx))
  ))
  storage.mode(counts) <- "double"
  colnames(counts) <- panel_present
  rownames(counts) <- as.character(bin_index$bin_idx_in_h5ad)

  lib <- rowSums(counts)
  lib[lib == 0] <- 1
  X_log <- log1p(1e4 * counts / lib)

  cert <- bin_index$hssc_cert
  mask <- cert > 0L
  if (sum(mask) == 0L) {
    message("[8.3-marker] no certified bins; skip section")
    return(invisible(NULL))
  }
  X_log_cert <- X_log[mask, , drop = FALSE]
  cert_cert <- cert[mask]
  dom_levels <- sort(unique(cert_cert))
  dom_means <- vapply(dom_levels, function(d) colMeans(
    X_log_cert[cert_cert == d, , drop = FALSE]),
    numeric(ncol(X_log_cert)))
  if (length(dom_levels) == 1L)
    dom_means <- matrix(dom_means, ncol = 1,
                        dimnames = list(colnames(X_log_cert),
                                        paste0("D", dom_levels)))
  dom_means <- t(dom_means)
  rownames(dom_means) <- paste0("D", dom_levels)

  long <- reshape2::melt(dom_means, varnames = c("domain", "marker"),
                         value.name = "mean_log1p")
  group_of_marker <- unlist(lapply(names(MARKERS), function(g)
    setNames(rep(g, length(MARKERS[[g]])), MARKERS[[g]])))
  long$group <- factor(unname(group_of_marker[as.character(long$marker)]),
                        levels = names(MARKERS))
  long$marker <- factor(long$marker, levels = panel_present)
  long$domain <- factor(long$domain, levels = paste0("D", dom_levels))

  CSV <- file.path(DIR_83, "marker_by_domain_long.csv")
  write.csv(long, CSV, row.names = FALSE)
  message(sprintf("[8.3-marker] wrote %s", CSV))

  PDF <- file.path(DIR_83, "marker_heatmap.pdf")
  p_heat <- ggplot(long, aes(x = domain, y = marker, fill = mean_log1p)) +
    geom_tile() +
    facet_grid(group ~ ., scales = "free_y", space = "free_y",
               switch = "y") +
    scale_fill_viridis_c(option = "viridis", name = "mean log1p\nCPM") +
    theme_minimal(base_size = 9) +
    theme(panel.grid = element_blank(),
          strip.placement = "outside",
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text.y.left = element_text(angle = 0, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7),
          axis.text.x = element_text(angle = 0)) +
    labs(x = "HSSC certified domain", y = NULL,
         title = "OV Visium HD -- pre-specified marker panel per certified domain")
  ggsave(PDF, p_heat,
         width = 110, height = max(80, 8 + 8 * length(panel_present)),
         units = "mm", limitsize = FALSE)
  message(sprintf("[8.3-marker] wrote %s", PDF))

  # Per-bin module scores (mean log1p across markers in each group).
  mod_scores <- vapply(names(MARKERS), function(g) {
    cols <- intersect(MARKERS[[g]], colnames(X_log))
    if (length(cols) == 0L) return(rep(NA_real_, nrow(X_log)))
    rowMeans(X_log[, cols, drop = FALSE])
  }, numeric(nrow(X_log)))
  colnames(mod_scores) <- names(MARKERS)
  bin_score_df <- data.frame(
    domain = ifelse(cert > 0L, paste0("D", cert), "uncertified"),
    mod_scores,
    stringsAsFactors = FALSE, check.names = FALSE)
  mod_long <- reshape2::melt(bin_score_df, id.vars = "domain",
                              variable.name = "module",
                              value.name = "score")
  mod_long <- mod_long[mod_long$domain != "uncertified", , drop = FALSE]
  mod_long$domain <- factor(mod_long$domain,
                            levels = paste0("D", dom_levels))
  BOX_PDF <- file.path(DIR_83, "marker_module_boxplots.pdf")
  p_box <- ggplot(mod_long, aes(x = domain, y = score, fill = domain)) +
    geom_boxplot(outlier.size = 0.3, lwd = 0.3) +
    facet_wrap(~ module, scales = "free_y", ncol = 2) +
    theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), legend.position = "none") +
    labs(x = "HSSC certified domain",
         y = "mean log1p CPM (module)")
  ggsave(BOX_PDF, p_box, width = 160, height = 110, units = "mm")
  message(sprintf("[8.3-marker] wrote %s", BOX_PDF))

  PER_BIN_CSV <- file.path(DIR_83, "marker_module_scores_per_bin.csv")
  out_per_bin <- cbind(
    bin_index[, c("bin_idx_in_h5ad", "x_pxl", "y_pxl",
                  "hssc_cert", "banksy_label")],
    mod_scores)
  write.csv(out_per_bin, PER_BIN_CSV, row.names = FALSE)
  message(sprintf("[8.3-marker] wrote %s", PER_BIN_CSV))
  invisible(NULL)
}

# ----------------------------------------------------------------------------
# main()
# ----------------------------------------------------------------------------
main <- function() {
  rds_path <- ARG_RDS %||% locate_core_rds()
  if (is.na(rds_path) || !file.exists(rds_path))
    stop("No HSSC results RDS found. Run the core OV demo first.")
  message(sprintf("[bio-verify] HSSC RDS: %s", rds_path))
  core <- readRDS(rds_path)
  bin_index <- core$bin_index
  cert_df <- bin_index[bin_index$hssc_cert > 0L, , drop = FALSE]
  if (nrow(cert_df) == 0L)
    stop("[bio-verify] No certified bins (all hssc_cert == 0).")
  message(sprintf("[bio-verify] %d certified bins across %d domains",
                  nrow(cert_df),
                  length(unique(cert_df$hssc_cert))))

  bin_h5ad_path <- ARG_BIN_H5AD %||% (core$h5ad_path %||%
                                       locate_h5ad(NULL, DATA_VISIUM))
  if (is.null(bin_h5ad_path) || is.na(bin_h5ad_path) ||
      !file.exists(bin_h5ad_path))
    bin_h5ad_path <- NA_character_
  message(sprintf("[bio-verify] bin h5ad: %s",
                  ifelse(is.na(bin_h5ad_path), "<missing>",
                         bin_h5ad_path)))

  codex_h5ad_path <- ARG_CODEX_H5AD %||% locate_h5ad(NULL, DATA_CODEX)
  message(sprintf("[bio-verify] CODEX h5ad: %s",
                  ifelse(is.na(codex_h5ad_path), "<missing>",
                         codex_h5ad_path)))

  if ("8.1" %in% SECTIONS_REQ)
    section_81_codex(bin_index, cert_df,
                     codex_mode = ARG_CODEX_MODE,
                     max_radius_um = ARG_MAX_RADIUS_UM,
                     bin_h5ad_path = bin_h5ad_path,
                     codex_h5ad_path = codex_h5ad_path)

  if ("8.2" %in% SECTIONS_REQ)
    section_82_scrnaseq(bin_index, cert_df, bin_h5ad_path)

  if ("8.3" %in% SECTIONS_REQ)
    section_83_marker(bin_index, cert_df, bin_h5ad_path)

  message("[bio-verify] done.")
  invisible(NULL)
}

main()
