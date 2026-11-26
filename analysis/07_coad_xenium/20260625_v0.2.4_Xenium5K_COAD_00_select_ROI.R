# 20260625_v0.2.4_Xenium5K_COAD_00_select_ROI.R
# Step 00: fix one ROI for the COAD Xenium 5K cell-level Spatial-SHC demo.
#
# Default: middle-right ROI in tissue-fraction coordinates
#   x: 58%--75% (left=0%, right=100%), y: 30%--55% (top=0%, down=100%).
# Override with --xmin/--xmax/--ymin/--ymax (pixels) or --xfrac-* / --yfrac-*.
# Immune-density search: pass --immune-density.
#
# Outputs: results/{DATE_CODE}_v0.2.4_coad_xenium/02_roi/

suppressPackageStartupMessages({
  library(jsonlite)
  library(reticulate)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args  <- commandArgs(trailingOnly = TRUE)
FORCE <- "--force" %in% args
get_arg <- function(flag) {
  i <- which(args == flag)
  if (length(i) == 0L) return(NULL)
  if (i + 1L > length(args)) return(NULL)
  args[i + 1L]
}

ARG_H5AD        <- get_arg("--h5ad")
ARG_XMIN        <- get_arg("--xmin"); ARG_XMAX <- get_arg("--xmax")
ARG_YMIN        <- get_arg("--ymin"); ARG_YMAX <- get_arg("--ymax")
ARG_XFRAC_MIN   <- get_arg("--xfrac-min"); ARG_XFRAC_MAX <- get_arg("--xfrac-max")
ARG_YFRAC_MIN   <- get_arg("--yfrac-min"); ARG_YFRAC_MAX <- get_arg("--yfrac-max")
ARG_WINDOW_FRAC <- get_arg("--window-frac")
USE_IMMUNE_ROI  <- "--immune-density" %in% args

PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
DATE_CODE    <- format(Sys.Date(), "%Y%m%d")
DATA_XENIUM  <- file.path(PROJECT_ROOT, "data/spatch/coad_xenium/xenium")
H5AD_DEFAULT <- file.path(DATA_XENIUM, "transcriptome/transcriptome/adata.h5ad")
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results",
                          paste0(DATE_CODE, "_v0.2.4_coad_xenium"), "02_roi")
WINDOW_FRAC  <- as.numeric(ARG_WINDOW_FRAC %||% "0.18")
# Default middle-right ROI (image coords: x left->right, y top->down).
ROI_XFRAC <- c(
  as.numeric(ARG_XFRAC_MIN %||% "0.58"),
  as.numeric(ARG_XFRAC_MAX %||% "0.75")
)
ROI_YFRAC <- c(
  as.numeric(ARG_YFRAC_MIN %||% "0.30"),
  as.numeric(ARG_YFRAC_MAX %||% "0.55")
)

IMMUNE_TYPES <- c("B", "CD4T", "CD8T", "Plasma", "T", "Treg", "NK",
                  "mregDC", "cDC2", "pDC", "Monocyte", "Macrophage",
                  "Neutrophil", "Mast")

ROI_BOX_JSON      <- file.path(RESULTS_ROOT, "roi_box.json")
TISSUE_PNG        <- file.path(RESULTS_ROOT, "tissue_overview.png")
ROI_PNG           <- file.path(RESULTS_ROOT, "roi_zoom.png")
CELL_METADATA_CSV <- file.path(RESULTS_ROOT, "cell_metadata.csv")

dir.create(RESULTS_ROOT, recursive = TRUE, showWarnings = FALSE)

if (file.exists(ROI_BOX_JSON) && !FORCE) {
  message(sprintf("[ROI] %s exists; pass --force to regenerate.", ROI_BOX_JSON))
  quit(save = "no", status = 0L)
}

locate_h5ad <- function(arg) {
  if (!is.null(arg)) {
    if (!file.exists(arg)) stop(sprintf("--h5ad %s not found.", arg))
    return(normalizePath(arg))
  }
  if (!file.exists(H5AD_DEFAULT))
    stop(sprintf("Default h5ad missing: %s", H5AD_DEFAULT))
  normalizePath(H5AD_DEFAULT)
}

pick_immune_density_roi <- function(x, y, immune_flag, window_frac) {
  ok <- which(immune_flag)
  if (length(ok) < 100L)
    stop("Too few high-quality cells for immune-density ROI.")
  xo <- x[ok]; yo <- y[ok]; imm <- immune_flag[ok]
  xr <- range(xo); yr <- range(yo)
  wx <- diff(xr) * window_frac
  wy <- diff(yr) * window_frac
  nx <- max(20L, min(80L, floor(sqrt(length(ok) / 500))))
  ny <- nx
  xb <- seq(xr[1], xr[2], length.out = nx + 1L)
  yb <- seq(yr[1], yr[2], length.out = ny + 1L)
  best_score <- -1
  best_box <- NULL
  for (i in seq_len(nx)) {
    for (j in seq_len(ny)) {
      cx <- (xb[i] + xb[i + 1L]) / 2
      cy <- (yb[j] + yb[j + 1L]) / 2
      in_w <- xo >= cx - wx / 2 & xo <= cx + wx / 2 &
        yo >= cy - wy / 2 & yo <= cy + wy / 2
      if (sum(in_w) < 50L) next
      sc <- mean(imm[in_w])
      if (sc > best_score) {
        best_score <- sc
        best_box <- c(xmin = cx - wx / 2, xmax = cx + wx / 2,
                      ymin = cy - wy / 2, ymax = cy + wy / 2,
                      immune_frac = sc, n_cells = sum(in_w))
      }
    }
  }
  if (is.null(best_box)) stop("Immune-density ROI search failed.")
  best_box["xmin"] <- max(best_box["xmin"], xr[1])
  best_box["xmax"] <- min(best_box["xmax"], xr[2])
  best_box["ymin"] <- max(best_box["ymin"], yr[1])
  best_box["ymax"] <- min(best_box["ymax"], yr[2])
  best_box
}

# Map tissue-fraction box to pixel coords on high_quality cell extent.
# x: 0 = left, 1 = right; y: 0 = top, 1 = bottom (y increases downward).
pick_fraction_roi <- function(x_range, y_range, x_frac, y_frac) {
  if (length(x_frac) != 2L || length(y_frac) != 2L)
    stop("x_frac and y_frac must be length-2 c(min, max).")
  if (any(!is.finite(c(x_frac, y_frac))) || x_frac[1] >= x_frac[2] || y_frac[1] >= y_frac[2])
    stop("Invalid ROI fractions.")
  c(
    xmin = x_range[1] + x_frac[1] * diff(x_range),
    xmax = x_range[1] + x_frac[2] * diff(x_range),
    ymin = y_range[1] + y_frac[1] * diff(y_range),
    ymax = y_range[1] + y_frac[2] * diff(y_range)
  )
}

H5AD_PATH <- locate_h5ad(ARG_H5AD)
message(sprintf("[ROI] Reading h5ad: %s", H5AD_PATH))

CELL2LOC_PY <- "/home/guanao/miniconda3/envs/cell2loc_env/bin/python"
Sys.setenv(RETICULATE_PYTHON = CELL2LOC_PY)
reticulate::use_python(CELL2LOC_PY, required = TRUE)
ad_py <- reticulate::import("anndata")

adata <- ad_py$read_h5ad(H5AD_PATH)
obs   <- reticulate::py_to_r(adata$obs)
obsm_keys <- tryCatch(unlist(reticulate::iterate(adata$obsm$keys())),
                       error = function(e) character(0))
if (!"spatial" %in% obsm_keys)
  stop("obsm['spatial'] required in Xenium h5ad.")
coords <- as.matrix(reticulate::py_to_r(adata$obsm[["spatial"]]))
colnames(coords) <- c("x_pxl", "y_pxl")
n_cells <- nrow(coords)

reticulate::py_run_string(paste(
  "import numpy as _np",
  "import scipy.sparse as _sp",
  "def _xenium_row_sums(X):",
  "    if _sp.issparse(X):",
  "        return _np.asarray(X.sum(axis=1)).ravel()",
  "    return _np.asarray(X).sum(axis=1)",
  sep = "\n"))
total_umi <- as.numeric(reticulate::py_to_r(
  reticulate::py$`_xenium_row_sums`(adata$X)))

hq <- if ("high_quality" %in% colnames(obs))
  as.integer(obs$high_quality) == 1L else rep(TRUE, n_cells)
annot <- if ("annotation" %in% colnames(obs))
  as.character(obs$annotation) else rep(NA_character_, n_cells)
immune_flag <- hq & annot %in% IMMUNE_TYPES

cell_df <- data.frame(
  cell_idx   = seq_len(n_cells),
  x_pxl      = coords[, 1],
  y_pxl      = coords[, 2],
  total_umi  = total_umi,
  high_quality = as.integer(hq),
  annotation = annot,
  is_immune  = as.integer(immune_flag),
  stringsAsFactors = FALSE
)

in_t <- cell_df[cell_df$high_quality == 1L, , drop = FALSE]
x_range <- range(in_t$x_pxl)
y_range <- range(in_t$y_pxl)

if (!is.null(ARG_XMIN) && !is.null(ARG_XMAX) &&
    !is.null(ARG_YMIN) && !is.null(ARG_YMAX)) {
  roi_xmin <- as.numeric(ARG_XMIN); roi_xmax <- as.numeric(ARG_XMAX)
  roi_ymin <- as.numeric(ARG_YMIN); roi_ymax <- as.numeric(ARG_YMAX)
  roi_source <- "user-supplied pixel box via CLI"
  roi_x_frac <- (roi_xmin - x_range[1]) / diff(x_range)
  roi_x_frac_max <- (roi_xmax - x_range[1]) / diff(x_range)
  roi_y_frac <- (roi_ymin - y_range[1]) / diff(y_range)
  roi_y_frac_max <- (roi_ymax - y_range[1]) / diff(y_range)
  roi_x_frac <- c(roi_x_frac, roi_x_frac_max)
  roi_y_frac <- c(roi_y_frac, roi_y_frac_max)
} else if (USE_IMMUNE_ROI) {
  best <- pick_immune_density_roi(in_t$x_pxl, in_t$y_pxl,
                                  in_t$is_immune == 1L, WINDOW_FRAC)
  roi_xmin <- best["xmin"]; roi_xmax <- best["xmax"]
  roi_ymin <- best["ymin"]; roi_ymax <- best["ymax"]
  immune_frac_roi <- best["immune_frac"]
  roi_source <- sprintf(
    "immune-density sliding window (frac=%.2f, window_frac=%.2f)",
    immune_frac_roi, WINDOW_FRAC)
  roi_x_frac <- c((roi_xmin - x_range[1]) / diff(x_range),
                  (roi_xmax - x_range[1]) / diff(x_range))
  roi_y_frac <- c((roi_ymin - y_range[1]) / diff(y_range),
                  (roi_ymax - y_range[1]) / diff(y_range))
} else {
  box <- pick_fraction_roi(x_range, y_range, ROI_XFRAC, ROI_YFRAC)
  roi_xmin <- box["xmin"]; roi_xmax <- box["xmax"]
  roi_ymin <- box["ymin"]; roi_ymax <- box["ymax"]
  roi_x_frac <- ROI_XFRAC
  roi_y_frac <- ROI_YFRAC
  roi_source <- sprintf(
    "tissue fraction middle-right (x=%.0f%%-%.0f%%, y=%.0f%%-%.0f%%)",
    100 * ROI_XFRAC[1], 100 * ROI_XFRAC[2],
    100 * ROI_YFRAC[1], 100 * ROI_YFRAC[2])
}
if (!exists("immune_frac_roi", inherits = FALSE)) {
  immune_frac_roi <- mean(immune_flag[
    hq & coords[, 1] >= roi_xmin & coords[, 1] <= roi_xmax &
      coords[, 2] >= roi_ymin & coords[, 2] <= roi_ymax])
}

mask <- cell_df$high_quality == 1L &
  cell_df$x_pxl >= roi_xmin & cell_df$x_pxl <= roi_xmax &
  cell_df$y_pxl >= roi_ymin & cell_df$y_pxl <= roi_ymax
cell_df$in_roi <- as.integer(mask)
n_roi <- sum(mask)
message(sprintf("[ROI] Box [x=(%.0f,%.0f), y=(%.0f,%.0f)] -> %d cells",
                roi_xmin, roi_xmax, roi_ymin, roi_ymax, n_roi))

roi_obj <- list(
  description = "Pixel bounding box for COAD Xenium 5K cell-level Spatial-SHC demo.",
  source = roi_source,
  h5ad_path = H5AD_PATH,
  coord_columns = c("x_pxl", "y_pxl"),
  x_frac_min = roi_x_frac[1], x_frac_max = roi_x_frac[2],
  y_frac_min = roi_y_frac[1], y_frac_max = roi_y_frac[2],
  x_pxl_min = roi_xmin, x_pxl_max = roi_xmax,
  y_pxl_min = roi_ymin, y_pxl_max = roi_ymax,
  window_frac = WINDOW_FRAC,
  immune_frac_in_roi = immune_frac_roi,
  tissue_x_range = as.numeric(x_range),
  tissue_y_range = as.numeric(y_range),
  n_cells_total = n_cells,
  n_cells_high_quality = sum(hq),
  n_cells_in_roi = n_roi,
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
)
write_json(roi_obj, ROI_BOX_JSON, pretty = TRUE, auto_unbox = TRUE)
write.csv(cell_df, CELL_METADATA_CSV, row.names = FALSE)

# tissue overview
grDevices::png(TISSUE_PNG, width = 2200, height = 2000, res = 200)
par(mar = c(4, 4, 3, 1))
col_all <- ifelse(cell_df$high_quality == 0L, "grey90",
           ifelse(cell_df$in_roi == 1L, "#D6604D", "#67A9CF"))
plot(cell_df$x_pxl, -cell_df$y_pxl, pch = 16, cex = 0.05, col = col_all,
     asp = 1, xlab = "x (pixel)", ylab = "-y (pixel)",
     main = "COAD Xenium 5K -- cells + ROI")
rect(roi_xmin, -roi_ymax, roi_xmax, -roi_ymin, border = "black", lwd = 2)
legend("topright",
       legend = c("HQ cell", "in-ROI", "low quality"),
       col = c("#67A9CF", "#D6604D", "grey90"), pch = 16, bty = "n")
dev.off()

# ROI zoom: immune score
grDevices::png(ROI_PNG, width = 2200, height = 2000, res = 200)
par(mar = c(4, 4, 3, 1))
roi_df <- cell_df[mask, , drop = FALSE]
z <- log10(1 + roi_df$total_umi)
is_imm <- roi_df$is_immune == 1L
z[is_imm] <- z[is_imm] + 0.5
pal <- hcl.colors(64, "viridis")
cz <- cut(z, 64, labels = FALSE)
plot(roi_df$x_pxl, -roi_df$y_pxl, pch = 16, cex = 0.15,
     col = pal[cz], asp = 1,
     main = sprintf("ROI (n=%d HQ cells, viridis=log10 UMI)", nrow(roi_df)))
dev.off()

message(sprintf("[ROI] Wrote %s", ROI_BOX_JSON))
message(sprintf("[ROI] In-ROI cells: %d (immune frac %.3f)", n_roi, immune_frac_roi))
