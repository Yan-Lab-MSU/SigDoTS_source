#!/usr/bin/env Rscript
# 20261119_v0.2.5.2_OVSemiSyn_FigData.R
#
# Ovarian semisynthetic study: small tables for Figure 2 j-l and the supplementary figures (19 Nov). Reads saved
# datasets, the real section and the saved PRsp domain labels; runs no method.
#   realism_spot.csv    UMI per spot over the 2,000 genes: real section and one dataset per scenario
#   realism_gene.csv    mean count and zero fraction per gene: same sources
#   gene_map.csv        log-normalised expression of one stromal gene per spot: same sources
#   gene_map_gene.csv   the gene and the fixed rule that chose it
#   region_recovery.csv per power dataset, method and true region: is the region recovered?
# Scenario datasets: gamma = 1, rep 1 of each scenario (fixed before looking at them):
#   Poisson log-normal, high depth   data/L1_g100/unit_001.rds
#   Poisson log-normal, Visium depth data/L1b_g100/unit_001.rds
#   Negative binomial, Visium depth  data/g100/unit_001.rds
# Gene rule (fixed before looking at maps): among genes whose real mean count is at least the median of the 2,000
#   genes, the one with the largest stroma log-rate minus the larger of the tumour and immune log-rates (setup beta).
# Region recovered (fixed before computing): some retained domain holds >= 50% of the region's spots and the
#   region makes up >= 50% of that domain's spots (mutual majority). Spots with label 0 belong to no domain.
# Usage: Rscript scripts/20261119_v0.2.5.2_OVSemiSyn_FigData.R   (plain R; module R 4.3.2 + project library)

.libPaths(c("/mnt/research/Yan_Lab/Projects/SigDoTS/software/R-4.3.2_library", .libPaths()))
PROJECT <- "/mnt/research/Yan_Lab/Projects/SigDoTS"
ROOT <- file.path(PROJECT, "results/20261118_v0.2.5.2_OVSemiSyn")
OUT <- file.path(ROOT, "summary/20261119_fig_inputs")
H5 <- file.path(PROJECT, "data/20261118_OVSemiSyn_inputs/Visium_FFPE_Human_Ovarian_Cancer_filtered_feature_bc_matrix.h5")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

st <- readRDS(file.path(ROOT, "setup/setup.rds"))
genes <- st$genes; bc <- st$barcodes; n <- length(bc); p <- length(genes)
region <- as.integer(st$region); region_names <- levels(st$region)
B <- st$beta; if (is.null(colnames(B))) colnames(B) <- region_names
stopifnot(identical(colnames(B), region_names))

# ---- real section, 2,000 genes (as in the setup script) ----
C_id <- Seurat::Read10X_h5(H5, use.names = FALSE)
C_sym <- Seurat::Read10X_h5(H5, use.names = TRUE)
stopifnot(identical(dim(C_id), dim(C_sym)), all(genes %in% rownames(C_id)), all(bc %in% colnames(C_id)))
symbol <- setNames(rownames(C_sym), rownames(C_id))[genes]
C_real <- t(as.matrix(C_id[genes, bc]))                       # spots x genes
storage.mode(C_real) <- "integer"

src <- list(
  `Real section` = C_real,
  `Poisson log-normal, high depth` = readRDS(file.path(ROOT, "data/L1_g100/unit_001.rds"))$C,
  `Poisson log-normal, Visium depth` = readRDS(file.path(ROOT, "data/L1b_g100/unit_001.rds"))$C,
  `Negative binomial, Visium depth` = readRDS(file.path(ROOT, "data/g100/unit_001.rds"))$C)
for (s in names(src)) stopifnot(identical(dim(src[[s]]), c(n, p)), identical(colnames(src[[s]]), genes) || is.null(colnames(src[[s]])))

spot <- do.call(rbind, lapply(names(src), function(s)
  data.frame(source = s, barcode = bc, umi = rowSums(src[[s]]), stringsAsFactors = FALSE)))
gene <- do.call(rbind, lapply(names(src), function(s)
  data.frame(source = s, gene = genes, symbol = unname(symbol), mean_count = colMeans(src[[s]]),
             zero_fraction = colMeans(src[[s]] == 0L), var_count = apply(src[[s]], 2, function(v) var(as.numeric(v))),
             stringsAsFactors = FALSE)))   # var_count added 20 Nov (mean-variance panel)
write.csv(spot, file.path(OUT, "realism_spot.csv"), row.names = FALSE)
write.csv(gene, file.path(OUT, "realism_gene.csv"), row.names = FALSE)

# ---- one stromal gene ----
real_mean <- colMeans(C_real)
contrast <- B[, "stroma"] - pmax(B[, "tumour"], B[, "immune"])
ok <- real_mean >= median(real_mean)
g <- which(ok)[which.max(contrast[ok])]
lognorm <- function(C, j) log1p(1e4 * C[, j] / pmax(rowSums(C), 1))   # log(1 + 10^4 x count / UMI over the 2,000 genes)
gm <- do.call(rbind, lapply(names(src), function(s)
  data.frame(source = s, barcode = bc, x = st$coords[, 1], y = st$coords[, 2], region = region_names[region],
             value = lognorm(src[[s]], g), stringsAsFactors = FALSE)))
write.csv(gm, file.path(OUT, "gene_map.csv"), row.names = FALSE)
write.csv(data.frame(gene = genes[g], symbol = unname(symbol[g]), real_mean = real_mean[g],
                     stroma_minus_other_lograte = contrast[g],
                     rule = "largest stroma log-rate minus max(tumour, immune) among genes with real mean >= median"),
          file.path(OUT, "gene_map_gene.csv"), row.names = FALSE)

# ---- region recovery in every PRsp power dataset ----
recovered <- function(lab, truth, r) {
  if (anyNA(lab)) return(NA)
  in_r <- truth == r
  for (d in setdiff(unique(lab), 0L)) {
    in_d <- lab == d; both <- sum(in_r & in_d)
    if (both >= 0.5 * sum(in_r) && both >= 0.5 * sum(in_d)) return(TRUE)
  }
  FALSE
}
sets <- c("L1_g025", "L1_g050", "L1_g100", "L1_g125", "L1b_g025", "L1b_g050", "L1b_g100", "L1b_g125",
          "g025", "g050", "g100", "g125")                   # 125% sets added 20 Nov (skipped while absent)
rr <- do.call(rbind, lapply(sets, function(s) {
  fs <- list.files(file.path(ROOT, "runs_prep/PRsp", s), "^rep_\\d+_labels\\.rds$", full.names = TRUE)
  do.call(rbind, lapply(fs, function(f) {
    lb <- readRDS(f); rep_id <- as.integer(sub("^rep_(\\d+)_labels\\.rds$", "\\1", basename(f)))
    do.call(rbind, lapply(c(sigdots = "sigdots", wald = "wald", scshc = "scshc"), function(m)
      data.frame(set = s, rep = rep_id, method = m, region = region_names,
                 recovered = vapply(seq_along(region_names), function(r) recovered(lb[[m]], region, r), logical(1)),
                 stringsAsFactors = FALSE)))
  }))
}))
write.csv(rr, file.path(OUT, "region_recovery.csv"), row.names = FALSE)
cat(sprintf("gene %s (%s); region recovery rows %d over %d datasets\n", genes[g], symbol[g], nrow(rr),
            nrow(unique(rr[c("set", "rep")]))))
print(aggregate(umi ~ source, spot, median))
print(aggregate(cbind(mean_count, zero_fraction) ~ source, gene, median))
