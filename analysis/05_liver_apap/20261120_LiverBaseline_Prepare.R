#!/usr/bin/env Rscript
# 20261120_LiverBaseline_Prepare.R
#
# Healthy mouse liver Visium baseline for the liver injury analysis (Guanao, 20 Nov: "Yes, both"). Plan fixed before any
# run (Notion "Optional new results" §8; Dropbox Documentation/20261119_LiverAPAP_Plan.md, baseline section).
# Sections:
#   GSE236424 (Milani et al., J Hepatol 2025): untreated adult livers Sample16A, Sample16B, Sample17, Sample18
#             (GSM7536081/82/84/85; matrix.mtx + barcodes + features + tissue_positions_list)
#   GSE192741 (Guilliams et al., Cell 2022): healthy mouse liver JBO001-JBO004 (one mouse, 4 sections) and JBO006
#             (standard diet, 36 weeks) (GSM5764414-17, GSM5764419; filtered_feature_bc_matrix.h5 + positions)
# Spots: in tissue; the two outer rings of spots removed (the injury study's authors removed spots up to 2 spots from
#   the tissue edge), using Visium array neighbours; spots with < 500 UMI removed.
# Genes and input exactly as the injury analysis (20261119_LiverAPAP_Prepare.R): detected in >= 10% of spots, excluding
#   ^Col[1-9] and ^mt-; the 2,000 genes with the largest Pearson-residual variance; PRsp (top 30 PCs, 6-NN neighbour
#   correlation >= 0.8 x Matern 3/2 kernel correlation at one spacing, ell = median 5-NN distance, 2-15 PCs).
# Zonation score eta per spot (paper landmark genes, Ben-Moshe 2022 Table S3A; two-step normalisation), stored for
#   the evaluation only.
# Input : data/20261120_LiverBaseline/raw/<GSE>/   Output: data/20261120_LiverBaseline/inputs/section_<id>.rds, sections.csv

suppressPackageStartupMessages({ library(Matrix); library(hdf5r) })
args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1L) args[1] else "/mnt/research/Yan_Lab/Projects/SigDoTS"
.libPaths(c(file.path(ROOT, "software", "R-4.5.1_library"), .libPaths()))
RAW <- file.path(ROOT, "data", "20261120_LiverBaseline", "raw")
OUT <- file.path(ROOT, "data", "20261120_LiverBaseline", "inputs"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SECS <- data.frame(id = c(paste0("GSE236424_", c("Sample16A", "Sample16B", "Sample17", "Sample18")),
                          paste0("GSE192741_", c("JBO001", "JBO002", "JBO003", "JBO004", "JBO006"))),
                   gse = rep(c("GSE236424", "GSE192741"), c(4, 5)),
                   tag = c("Sample16A", "Sample16B", "Sample17", "Sample18", "JBO001", "JBO002", "JBO003", "JBO004", "JBO006"),
                   group = c(rep("untreated adult (Milani 2025)", 4), rep("healthy (Guilliams 2022)", 4), "standard diet 36 wk (Guilliams 2022)"))
MIN_DET <- 0.10; N_GENES <- 2000L; THETA <- 100; N_TOP <- 30L; SMOOTH_FRAC <- 0.8; K_MIN <- 2L; K_MAX <- 15L
MIN_UMI <- 500; EDGE_RINGS <- 2L
PC_GENES <- strsplit("Abcb4 Abcb6 Abcc2 Adh1 Akr1c20 Aqp9 Avpr1a C130074G19Rik Ces2e Cyp2a5 Cyp2d40 Cyp2e1 Entpd5 Fam25c Gstm3 Gstm6 Gulo Hnf4a Igfbp1 Lect2 Lrg1 Pcsk6 Pdzk1 Pfkfb1 Slc19a2 Slc22a1 Slc22a18 Slc25a10 Spp2 Ugdh Ugt2b34 Ugt2b35 Vnn3", " ")[[1]]
PP_GENES <- strsplit("Abcb11 Agxt Aldh1b1 Aldh1l1 Aldh8a1 Aldob Amdhd1 Aox3 Arg1 Aspg Ass1 Bhmt C8a C8g C9 Car14 Cbs Ces3b Cps1 Cth Cyp2f2 Cyp2j5 Fbp1 Ftcd G6pc Gjb2 Gldc Gls2 Gm4952 Gnmt Gpt Gys2 Hal Hsd17b13 Hsd17b6 Igfals Igfbp2 Maob Mat1a Mug2 Pbld2 Pck1 Pecr Pxmp2 Sds Serpina1c Slc17a2 Slc22a7 Slc27a5 Slc30a10 Slc38a4 Slco2b1 Srd5a1 Tat Tdo2 Tmem86b Uox Uroc1", " ")[[1]]
stopifnot(length(PC_GENES) == 33, length(PP_GENES) == 58)

pearson_resid <- function(C, theta = THETA) {                     # as in #1 (spots x genes)
  C <- as.matrix(C); storage.mode(C) <- "double"
  mu <- outer(rowSums(C), colSums(C) / sum(C)); R <- (C - mu) / sqrt(mu + mu^2 / theta)
  R[!is.finite(R)] <- 0; lim <- sqrt(nrow(C)); R[R > lim] <- lim; R[R < -lim] <- -lim; R
}
load_section <- function(gse, tag) {
  d <- file.path(RAW, gse); f <- list.files(d)
  if (gse == "GSE236424") {
    pre <- sub("matrix\\.mtx\\.gz$", "", grep(paste0("_", tag, "_matrix\\.mtx\\.gz$"), f, value = TRUE))
    M <- as(Matrix::readMM(gzfile(file.path(d, paste0(pre, "matrix.mtx.gz")))), "CsparseMatrix")
    rownames(M) <- make.unique(read.delim(gzfile(file.path(d, paste0(pre, "features.tsv.gz"))), header = FALSE)[[2]])
    colnames(M) <- read.delim(gzfile(file.path(d, paste0(pre, "barcodes.tsv.gz"))), header = FALSE)[[1]]
    P <- read.csv(gzfile(file.path(d, paste0(pre, "tissue_positions_list.csv.gz"))), header = FALSE)
  } else {
    h <- H5File$new(file.path(d, grep(paste0("_", tag, "\\.h5$"), f, value = TRUE)), mode = "r"); g <- h[["matrix"]]
    M <- sparseMatrix(i = g[["indices"]][] + 1L, p = g[["indptr"]][], x = as.numeric(g[["data"]][]), dims = as.integer(g[["shape"]][]))
    rownames(M) <- make.unique(as.character(g[["features/name"]][])); colnames(M) <- as.character(g[["barcodes"]][]); h$close_all()
    P <- read.csv(gzfile(file.path(d, grep(paste0("tissue_positions_list_", tag), f, value = TRUE))), header = FALSE)
  }
  colnames(P) <- c("barcode", "in_tissue", "row", "col", "pxl_row", "pxl_col")
  P <- P[P$in_tissue == 1 & P$barcode %in% colnames(M), ]
  list(M = M, P = P)
}
drop_edge_rings <- function(P, rings) {                          # Visium hex neighbours: (r, c +- 2), (r +- 1, c +- 1)
  for (k in seq_len(rings)) {
    key <- paste(P$row, P$col)
    nb <- rowSums(sapply(list(c(0, -2), c(0, 2), c(-1, -1), c(-1, 1), c(1, -1), c(1, 1)),
                         function(o) paste(P$row + o[1], P$col + o[2]) %in% key))
    P <- P[nb == 6, ]
  }
  P
}

rows <- list()
for (i in seq_len(nrow(SECS))) {
  s <- SECS$id[i]; L <- load_section(SECS$gse[i], SECS$tag[i])
  n_tissue <- nrow(L$P)
  P <- drop_edge_rings(L$P, EDGE_RINGS); n_after_edge <- nrow(P)
  C_all <- t(L$M[, P$barcode, drop = FALSE]); umi <- Matrix::rowSums(C_all)
  ok <- umi >= MIN_UMI; P <- P[ok, ]; C_all <- C_all[ok, , drop = FALSE]; umi <- umi[ok]
  sid <- paste0(s, "_", P$barcode); rownames(C_all) <- sid
  det <- Matrix::colSums(C_all > 0) / nrow(C_all)
  g_ok <- det >= MIN_DET & !grepl("^Col[1-9]", colnames(C_all)) & !grepl("^mt-", colnames(C_all))
  C_f <- C_all[, g_ok, drop = FALSE]
  rv <- apply(pearson_resid(C_f), 2, var); hv <- order(rv, decreasing = TRUE)[seq_len(min(N_GENES, length(rv)))]
  C <- C_f[, sort(hv), drop = FALSE]
  coords <- cbind(x = P$pxl_col, y = P$pxl_row); rownames(coords) <- sid
  nn <- RANN::nn2(coords, k = 7); NN6 <- nn$nn.idx[, -1]; D1 <- median(nn$nn.dists[, 2]); ell <- median(nn$nn.dists[, 6])
  KD1 <- (1 + sqrt(3) * D1 / ell) * exp(-sqrt(3) * D1 / ell)
  pc <- prcomp(pearson_resid(C), center = TRUE, scale. = FALSE)
  nb <- apply(pc$x[, 1:N_TOP], 2, function(y) { y <- y - mean(y); sum(y * rowMeans(matrix(y[NN6], ncol = 6))) / sum(y^2) })
  kp <- which(nb >= SMOOTH_FRAC * KD1); fallback <- length(kp) < K_MIN
  if (fallback) kp <- sort(order(nb, decreasing = TRUE)[1:K_MIN])
  kp <- kp[seq_len(min(length(kp), K_MAX))]
  X <- pc$x[, kp, drop = FALSE]; colnames(X) <- paste0("PC", kp); rownames(X) <- sid
  score <- function(gl) {
    gi <- match(intersect(gl, colnames(C_all)), colnames(C_all))
    Fm <- as.matrix(C_all[, gi, drop = FALSE]) / umi; mx <- apply(Fm, 2, max); Fm <- sweep(Fm[, mx > 0, drop = FALSE], 2, mx[mx > 0], "/")
    rowSums(Fm)
  }
  pcs <- score(PC_GENES); pps <- score(PP_GENES); eta <- ifelse(pcs + pps > 0, pps / (pcs + pps), NA_real_)
  saveRDS(list(section = s, group = SECS$group[i], X = X, counts = C, coords = coords, spot_id = sid, umi_total = umi,
               eta = eta, genes_used = colnames(C),
               prsp = list(pcs_kept = kp, fallback = fallback, nb_top30 = nb, D1 = D1, ell = ell, KD1 = KD1,
                           threshold = SMOOTH_FRAC * KD1, var_share = sum(pc$sdev[kp]^2) / sum(pc$sdev^2),
                           depth_maxcor = max(abs(cor(X, log(umi))))),
               settings = list(min_det = MIN_DET, n_genes = N_GENES, theta = THETA, min_umi = MIN_UMI, edge_rings = EDGE_RINGS)),
          file.path(OUT, sprintf("section_%s.rds", s)))
  rows[[s]] <- data.frame(section = s, group = SECS$group[i], in_tissue = n_tissue, after_edge = n_after_edge, spots = nrow(C),
                          median_umi = median(umi), genes_filtered = sum(g_ok), D1 = round(D1, 1), ell = round(ell, 1),
                          KD1 = round(KD1, 3), pcs_kept = paste(kp, collapse = " "), fallback = fallback,
                          var_share = round(sum(pc$sdev[kp]^2) / sum(pc$sdev^2), 3), depth_maxcor = round(max(abs(cor(X, log(umi)))), 3),
                          eta_median = round(median(eta, na.rm = TRUE), 3))
  cat(s, "done\n")
}
tab <- do.call(rbind, rows); print(tab, row.names = FALSE)
write.csv(tab, file.path(OUT, "sections.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
