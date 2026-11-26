# 20260625_v0.2.4_VisiumHD_OV_00_select_ROI.R
# Step 00 of the OV Visium HD 8 um spaSigClust v0.2.4 demonstration.
#
# Reads the SPATCH OV Visium HD 8 um bin AnnData, plots tissue + total UMI
# (optionally over an H&E backdrop), and records ONE fixed pixel bounding box
# covering a heterogeneous tumor / stroma / immune region.  The ROI box is
# persisted as JSON so that every downstream script (HSSC core,
# biological_verification, Figure 1) reads the SAME ROI without re-deriving it.
#
# Inputs
# ------
#   data/spatch/ov_hd_ffpe/visium_hd/<...>.h5ad   (from
#     scripts/20260525_v0.1.0_01_download_spatch_ov.py).
#
# Outputs
# -------
#   results/{DATE_CODE}_v0.2.4_ov_hd_ffpe/02_roi/
#     roi_box.json              (pixel bounding box + provenance)
#     tissue_overview.png       (full tissue, ROI overlaid)
#     roi_zoom.png              (zoom into ROI with total UMI per bin)
#     bin_metadata.csv          (n bins inside / outside ROI, summary stats)
#
# Usage
# -----
#   Rscript scripts/20260625_v0.2.4_VisiumHD_OV_00_select_ROI.R \
#     [--h5ad <path>] [--xmin <int> --xmax <int> --ymin <int> --ymax <int>] \
#     [--force]
#
# Defaults are idempotent: roi_box.json is kept if it already exists unless
# --force is passed.  If --xmin/... are omitted, the script writes a default
# centered bounding box covering the middle ~30% x 30% of the tissue extent,
# which the user is expected to refine after viewing tissue_overview.png and
# rerun with --force --xmin ... --xmax ... etc.

suppressPackageStartupMessages({
  library(jsonlite)
  library(reticulate)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# -- CLI parsing --
args        <- commandArgs(trailingOnly = TRUE)
FORCE       <- "--force" %in% args
get_arg <- function(flag) {
  i <- which(args == flag)
  if (length(i) == 0L) return(NULL)
  if (i + 1L > length(args)) return(NULL)
  args[i + 1L]
}

ARG_H5AD <- get_arg("--h5ad")
ARG_XMIN <- get_arg("--xmin"); ARG_XMAX <- get_arg("--xmax")
ARG_YMIN <- get_arg("--ymin"); ARG_YMAX <- get_arg("--ymax")

PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
DATA_VISIUM  <- file.path(PROJECT_ROOT, "data", "spatch", "ov_hd_ffpe",
                          "visium_hd")
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results",
                          paste0(format(Sys.Date(), "%Y%m%d"),
                                 "_v0.2.4_ov_hd_ffpe"), "02_roi")
dir.create(RESULTS_ROOT, recursive = TRUE, showWarnings = FALSE)

ROI_BOX_JSON     <- file.path(RESULTS_ROOT, "roi_box.json")
TISSUE_PNG       <- file.path(RESULTS_ROOT, "tissue_overview.png")
ROI_PNG          <- file.path(RESULTS_ROOT, "roi_zoom.png")
BIN_METADATA_CSV <- file.path(RESULTS_ROOT, "bin_metadata.csv")

if (file.exists(ROI_BOX_JSON) && !FORCE) {
  message(sprintf("[ROI] %s exists; nothing to do.", ROI_BOX_JSON))
  message("[ROI] Pass --force to regenerate.")
  quit(save = "no", status = 0L)
}

# ------------------------------------------------------------------
# 1. Locate the SPATCH OV 8 um bin h5ad
# ------------------------------------------------------------------
locate_h5ad <- function(arg_h5ad) {
  if (!is.null(arg_h5ad)) {
    if (!file.exists(arg_h5ad))
      stop(sprintf("--h5ad %s not found.", arg_h5ad))
    return(normalizePath(arg_h5ad))
  }
  candidates <- list.files(DATA_VISIUM, pattern = "\\.h5ad$",
                           recursive = TRUE, full.names = TRUE)
  if (length(candidates) == 0L)
    stop(sprintf(
      "No .h5ad under %s. Run scripts/20260525_v0.1.0_01_download_spatch_ov.py first.",
      DATA_VISIUM))
  # Prefer files with '8' in the name (8 um bins) over coarser bins.
  preferred <- candidates[grepl("(?:^|[^0-9])(8um|008um|8\\.0um)",
                                basename(candidates), ignore.case = TRUE)]
  if (length(preferred) > 0L) candidates <- preferred
  normalizePath(candidates[1])
}

H5AD_PATH <- locate_h5ad(ARG_H5AD)
message(sprintf("[ROI] Reading h5ad: %s", H5AD_PATH))

# ------------------------------------------------------------------
# 2. Read coordinates + per-bin total counts via reticulate (anndata)
# ------------------------------------------------------------------
CELL2LOC_PY <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"
Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
reticulate::use_python(CELL2LOC_PY, required = TRUE)
ad_py <- reticulate::import("anndata")
np_py <- reticulate::import("numpy")

adata <- ad_py$read_h5ad(H5AD_PATH)

# Coordinates: prefer obsm['spatial'] (scanpy / SPATCH convention).  Fallback
# to pxl_col_in_fullres / pxl_row_in_fullres / array_{col,row} in obs.
# Note: AnnData's obsm is an AxisArrays mapping, so names() returns char(0)
# through reticulate; iterate the dict keys() directly instead.
obsm_keys <- tryCatch(unlist(reticulate::iterate(adata$obsm$keys())),
                       error = function(e) character(0))
if ("spatial" %in% obsm_keys) {
  spat <- reticulate::py_to_r(adata$obsm[["spatial"]])
  coords <- as.matrix(spat)
  colnames(coords) <- c("x_pxl", "y_pxl")
} else {
  obs <- reticulate::py_to_r(adata$obs)
  if (all(c("pxl_col_in_fullres", "pxl_row_in_fullres") %in% colnames(obs))) {
    coords <- cbind(x_pxl = as.numeric(obs$pxl_col_in_fullres),
                    y_pxl = as.numeric(obs$pxl_row_in_fullres))
  } else if (all(c("array_col", "array_row") %in% colnames(obs))) {
    coords <- cbind(x_pxl = as.numeric(obs$array_col),
                    y_pxl = as.numeric(obs$array_row))
  } else {
    stop(sprintf(
      "No usable spatial coordinates found in obsm or obs (obsm keys: %s; obs cols: %s).",
      paste(obsm_keys, collapse = ","),
      paste(colnames(obs), collapse = ",")))
  }
}
n_bins <- nrow(coords)
message(sprintf("[ROI] Loaded %d bins.", n_bins))

# Per-bin total counts: compute row sums in Python (reticulate's S4 dispatch
# confuses scipy.sparse with R's Matrix package, so call out instead).
reticulate::py_run_string(paste(
  "import numpy as _np",
  "import scipy.sparse as _sp",
  "def _ov_row_sums(X):",
  "    if _sp.issparse(X):",
  "        return _np.asarray(X.sum(axis=1)).ravel()",
  "    return _np.asarray(X).sum(axis=1)",
  sep = "\n"))
.py_main <- reticulate::py
total_umi <- as.numeric(reticulate::py_to_r(.py_main$`_ov_row_sums`(adata$X)))
if (length(total_umi) != n_bins)
  stop("Row-sum length mismatch with number of bins.")

# in_tissue if available (10x convention); otherwise treat all bins as in
# tissue.
obs_keys <- names(adata$obs)
if ("in_tissue" %in% obs_keys) {
  in_tissue <- as.integer(reticulate::py_to_r(adata$obs[["in_tissue"]]))
} else {
  in_tissue <- rep(1L, n_bins)
}

bin_df <- data.frame(
  bin_idx   = seq_len(n_bins),
  x_pxl     = coords[, "x_pxl"],
  y_pxl     = coords[, "y_pxl"],
  total_umi = total_umi,
  in_tissue = in_tissue,
  stringsAsFactors = FALSE
)

message(sprintf("[ROI] Tissue bins: %d / %d.",
                sum(in_tissue == 1L), n_bins))

# ------------------------------------------------------------------
# 3. Determine ROI box (either user-supplied or centered default)
# ------------------------------------------------------------------
in_t <- bin_df[bin_df$in_tissue == 1L, , drop = FALSE]
x_range <- range(in_t$x_pxl)
y_range <- range(in_t$y_pxl)
ext_x <- diff(x_range); ext_y <- diff(y_range)

if (!is.null(ARG_XMIN) && !is.null(ARG_XMAX) &&
    !is.null(ARG_YMIN) && !is.null(ARG_YMAX)) {
  roi_xmin <- as.numeric(ARG_XMIN); roi_xmax <- as.numeric(ARG_XMAX)
  roi_ymin <- as.numeric(ARG_YMIN); roi_ymax <- as.numeric(ARG_YMAX)
  roi_source <- "user-supplied via CLI"
} else {
  # Recovered from the prior OV verification ROI:
  # results/20260525_v0.1.0_ov_hd_ffpe/02_roi/roi_box.json.
  roi_xmin <- 8123
  roi_xmax <- 9197
  roi_ymin <- 2042
  roi_ymax <- 3250
  roi_source <- "recovered 20260525 user-supplied ROI coordinates"
}

mask <- bin_df$in_tissue == 1L &
  bin_df$x_pxl >= roi_xmin & bin_df$x_pxl <= roi_xmax &
  bin_df$y_pxl >= roi_ymin & bin_df$y_pxl <= roi_ymax
n_roi <- sum(mask)
message(sprintf("[ROI] ROI box [x=(%.0f, %.0f), y=(%.0f, %.0f)] -> %d bins",
                roi_xmin, roi_xmax, roi_ymin, roi_ymax, n_roi))

# ------------------------------------------------------------------
# 4. Persist ROI box JSON + diagnostic plots + bin metadata
# ------------------------------------------------------------------
roi_obj <- list(
  description = paste("Pixel bounding box for the OV Visium HD",
                     "8 um spaSigClust v0.2.4 demonstration."),
  source = roi_source,
  h5ad_path = H5AD_PATH,
  coord_columns = c("x_pxl", "y_pxl"),
  x_pxl_min = as.numeric(roi_xmin),
  x_pxl_max = as.numeric(roi_xmax),
  y_pxl_min = as.numeric(roi_ymin),
  y_pxl_max = as.numeric(roi_ymax),
  tissue_x_range = as.numeric(x_range),
  tissue_y_range = as.numeric(y_range),
  n_bins_total = n_bins,
  n_bins_in_tissue = sum(in_tissue == 1L),
  n_bins_in_roi = n_roi,
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
)
write_json(roi_obj, ROI_BOX_JSON, pretty = TRUE, auto_unbox = TRUE)
message(sprintf("[ROI] Wrote %s", ROI_BOX_JSON))

write.csv(bin_df, BIN_METADATA_CSV, row.names = FALSE)
message(sprintf("[ROI] Wrote %s", BIN_METADATA_CSV))

# -- Tissue overview PNG --
grDevices::png(filename = TISSUE_PNG, width = 2200, height = 2000, res = 200)
graphics::par(mar = c(4, 4, 3, 1))
col_tissue <- ifelse(bin_df$in_tissue == 1L, "#67A9CF", "grey90")
plot(bin_df$x_pxl, -bin_df$y_pxl, pch = 16, cex = 0.18,
     col  = col_tissue, asp = 1,
     xlab = "x (pixel)", ylab = "-y (pixel)",
     main = "OV Visium HD 8 um -- tissue bins + selected ROI")
points(in_t$x_pxl[mask[bin_df$in_tissue == 1L]],
       -in_t$y_pxl[mask[bin_df$in_tissue == 1L]],
       pch = 16, cex = 0.25, col = "#D6604D")
graphics::rect(roi_xmin, -roi_ymax, roi_xmax, -roi_ymin,
               border = "black", lwd = 2)
graphics::legend("topright",
                 legend = c("in-tissue bin", "in-ROI bin", "out-of-tissue"),
                 col    = c("#67A9CF", "#D6604D", "grey90"),
                 pch = 16, bty = "n", cex = 0.8)
grDevices::dev.off()
message(sprintf("[ROI] Wrote %s", TISSUE_PNG))

# -- Zoom into ROI, color by log10(1 + total_umi) --
grDevices::png(filename = ROI_PNG, width = 2200, height = 2000, res = 200)
graphics::par(mar = c(4, 4, 3, 1))
roi_df <- bin_df[mask, , drop = FALSE]
if (nrow(roi_df) > 0L) {
  z <- log10(1 + roi_df$total_umi)
  z_clip <- pmin(z, quantile(z, 0.99, na.rm = TRUE))
  pal <- grDevices::hcl.colors(64, "viridis")
  cz <- as.integer(cut(z_clip, breaks = 64,
                       include.lowest = TRUE, labels = FALSE))
  plot(roi_df$x_pxl, -roi_df$y_pxl, pch = 16, cex = 0.5,
       col  = pal[cz], asp = 1,
       xlab = "x (pixel)", ylab = "-y (pixel)",
       main = sprintf("ROI zoom (n=%d bins, log10 total UMI)", nrow(roi_df)))
} else {
  plot.new()
  graphics::title(main = "ROI is empty -- adjust --xmin/--xmax/--ymin/--ymax")
}
grDevices::dev.off()
message(sprintf("[ROI] Wrote %s", ROI_PNG))

message("\n[ROI] -- Summary --")
message(sprintf("  ROI source : %s", roi_source))
message(sprintf("  ROI box    : x=[%.0f, %.0f]  y=[%.0f, %.0f]",
                roi_xmin, roi_xmax, roi_ymin, roi_ymax))
message(sprintf("  In-ROI bins: %d / %d in-tissue bins",
                n_roi, sum(in_tissue == 1L)))
message("\n[ROI] Inspect tissue_overview.png and refine the box by rerunning:")
message("  Rscript scripts/20260625_v0.2.4_VisiumHD_OV_00_select_ROI.R \\")
message("    --force --xmin <X1> --xmax <X2> --ymin <Y1> --ymax <Y2>")
