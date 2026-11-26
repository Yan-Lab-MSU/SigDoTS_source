#!/usr/bin/env Rscript
# 20261119_LiverAPAP_Prepare.R
#
# Liver injury (acetaminophen) Visium time course (Ben-Moshe et al., Cell Stem Cell 2022; Zenodo 6035873).
# Plan fixed 19 Nov before any run: Dropbox Documentation/20261119_LiverAPAP_Plan.md (Notion "Optional new results" §8).
# Per section (24h_m1, 24h_m2, 48h_m4, 48h_m5, 72h_m1, 72h_m2):
#   spots   those in Visium_Meta_data.txt (the authors' analysed spots, edge spots removed); label Fibrogenic_spot
#   genes   detected in >= 10% of spots, excluding ^Col[1-9] (they define the 48/72 h label) and ^mt-; then the 2,000
#           genes with the largest analytic Pearson-residual variance (theta 100, clip +-sqrt(n))
#   input   PRsp exactly as #1: Pearson residuals of the 2,000 genes -> PCA (centred) -> of the top 30 PCs keep those
#           whose 6-NN neighbour correlation >= 0.8 x Matern 3/2 kernel correlation at one spacing (ell = median 5-NN
#           distance), in PC order, 2-15 PCs
# Input : data/20261119_LiverAPAP/raw/ (Visium_<t>_raw_feature_bc_matrix.h5, Visium_Meta_data.txt)
# Output: data/20261119_LiverAPAP/inputs/section_<t>.rds and sections.csv
# Usage : Rscript scripts/20261119_LiverAPAP_Prepare.R [root]

suppressPackageStartupMessages({ library(Matrix); library(hdf5r) })
args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1L) args[1] else "/mnt/research/Yan_Lab/Projects/SigDoTS"
.libPaths(c(file.path(ROOT, "software", "R-4.5.1_library"), .libPaths()))
RAW <- file.path(ROOT, "data", "20261119_LiverAPAP", "raw")
OUT <- file.path(ROOT, "data", "20261119_LiverAPAP", "inputs")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SECTIONS <- c("24h_m1", "24h_m2", "48h_m4", "48h_m5", "72h_m1", "72h_m2")
MIN_DET <- 0.10; N_GENES <- 2000L; THETA <- 100; N_TOP <- 30L; SMOOTH_FRAC <- 0.8; K_MIN <- 2L; K_MAX <- 15L

pearson_resid <- function(C, theta = THETA) {                     # as in #1 (spots x genes)
  C <- as.matrix(C); storage.mode(C) <- "double"
  mu <- outer(rowSums(C), colSums(C) / sum(C))
  R <- (C - mu) / sqrt(mu + mu^2 / theta)
  R[!is.finite(R)] <- 0
  lim <- sqrt(nrow(C)); R[R > lim] <- lim; R[R < -lim] <- -lim
  R
}
read10x <- function(f) {
  h <- H5File$new(f, mode = "r"); g <- h[["matrix"]]
  M <- sparseMatrix(i = g[["indices"]][] + 1L, p = g[["indptr"]][], x = as.numeric(g[["data"]][]),
                    dims = as.integer(g[["shape"]][]))
  rownames(M) <- make.unique(as.character(g[["features/name"]][])); colnames(M) <- as.character(g[["barcodes"]][])
  h$close_all(); M
}

meta_all <- read.csv(file.path(RAW, "Visium_Meta_data.txt"), stringsAsFactors = FALSE)
rows <- list()
for (s in SECTIONS) {
  f_h5 <- file.path(RAW, sprintf("Visium_%s_raw_feature_bc_matrix.h5", s))
  M <- read10x(f_h5)                                             # genes x barcodes
  m <- meta_all[meta_all$Mouse == paste0("t_", s), ]
  bc <- sub("_1$", "-1", sub(paste0("^t_", s, "_"), "", m$Spot_barcode))
  j <- match(bc, colnames(M)); stopifnot(!anyNA(j))
  C_all <- t(M[, j, drop = FALSE]); rownames(C_all) <- m$Spot_barcode    # spots x genes
  umi_total <- Matrix::rowSums(C_all)
  det <- Matrix::colSums(C_all > 0) / nrow(C_all)
  g_ok <- det >= MIN_DET & !grepl("^Col[1-9]", colnames(C_all)) & !grepl("^mt-", colnames(C_all))
  C_f <- C_all[, g_ok, drop = FALSE]
  rv <- apply(pearson_resid(C_f), 2, var)                         # residual variance on the filtered genes
  hv <- order(rv, decreasing = TRUE)[seq_len(min(N_GENES, length(rv)))]
  C <- C_f[, sort(hv), drop = FALSE]
  coords <- cbind(x = m$visium_coor_x, y = m$visium_coor_y); rownames(coords) <- m$Spot_barcode

  nn <- RANN::nn2(coords, k = 7)
  NN6 <- nn$nn.idx[, -1]; D1 <- median(nn$nn.dists[, 2]); ell <- median(nn$nn.dists[, 6])
  KD1 <- (1 + sqrt(3) * D1 / ell) * exp(-sqrt(3) * D1 / ell)
  pc <- prcomp(pearson_resid(C), center = TRUE, scale. = FALSE)
  nb <- apply(pc$x[, 1:N_TOP], 2, function(y) { y <- y - mean(y); sum(y * rowMeans(matrix(y[NN6], ncol = 6))) / sum(y^2) })
  kp <- which(nb >= SMOOTH_FRAC * KD1); fallback <- length(kp) < K_MIN
  if (fallback) kp <- sort(order(nb, decreasing = TRUE)[1:K_MIN])
  kp <- kp[seq_len(min(length(kp), K_MAX))]
  X <- pc$x[, kp, drop = FALSE]; colnames(X) <- paste0("PC", kp); rownames(X) <- m$Spot_barcode
  depth_cor <- max(abs(cor(X, log(umi_total))))

  saveRDS(list(section = s, time_h = as.integer(m$Time_point[1]), X = X, counts = C, coords = coords,
               spot_id = m$Spot_barcode, injured = as.integer(m$Fibrogenic_spot), umi_total = umi_total,
               genes_used = colnames(C), genes_excluded_col_mt = colnames(C_all)[grepl("^Col[1-9]|^mt-", colnames(C_all))],
               prsp = list(pcs_kept = kp, fallback = fallback, nb_top30 = nb, D1 = D1, ell = ell, KD1 = KD1,
                           threshold = SMOOTH_FRAC * KD1, var_share = sum(pc$sdev[kp]^2) / sum(pc$sdev^2),
                           depth_maxcor = depth_cor),
               settings = list(min_det = MIN_DET, n_genes = N_GENES, theta = THETA, n_top = N_TOP,
                               smooth_frac = SMOOTH_FRAC, k_min = K_MIN, k_max = K_MAX),
               source_md5 = unname(tools::md5sum(f_h5))),
          file.path(OUT, sprintf("section_%s.rds", s)))
  rows[[s]] <- data.frame(section = s, spots = nrow(C), injured = sum(m$Fibrogenic_spot),
                          median_umi = median(umi_total), genes_filtered = sum(g_ok), genes_used = ncol(C),
                          median_umi_used = median(Matrix::rowSums(C)), D1 = round(D1, 1), ell = round(ell, 1),
                          KD1 = round(KD1, 3), pcs_kept = paste(kp, collapse = " "), fallback = fallback,
                          var_share = round(sum(pc$sdev[kp]^2) / sum(pc$sdev^2), 3), depth_maxcor = round(depth_cor, 3))
  cat(s, "done\n")
}
tab <- do.call(rbind, rows); print(tab, row.names = FALSE)
write.csv(tab, file.path(OUT, "sections.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
