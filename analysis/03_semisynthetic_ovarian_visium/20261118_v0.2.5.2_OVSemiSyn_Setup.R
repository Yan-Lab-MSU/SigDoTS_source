#!/usr/bin/env Rscript
# 20261118_v0.2.5.2_OVSemiSyn_Setup.R
#
# Ovarian semisynthetic study, stage 0: build the template from the real ovarian Visium section and
# check that simulated data resemble it. No test is run here.
#
#   truth      tumour / stroma / immune-rich contour from cell-type abundances: argmax of the three group
#              shares, 3 passes of a 6-neighbour majority vote, then every piece under 20 spots is merged
#              into the region around it
#   genes      the 2,000 genes of the real-data input (task-20 OV_Visium_grid_v2/K15)
#   marginals  per-gene negative binomial, mean = library size x region rate, rate = region count total /
#              region library total (matches each gene's real mean exactly); one overdispersion per gene,
#              moment-matched to the gene's real variance. (The glmGamPoi MLE gave 2-3x the real variance
#              for 71 genes, mostly stromal genes with gradients inside regions; smoke run 18 Nov.)
#   gene corr. normal scores (randomised PIT) of the fitted counts -> correlation -> the eigen-directions
#              above the Marchenko-Pastur noise edge (at most 30) + a diagonal, unit diagonal overall
#   spatial    the SigDoTS assumption: Matern 3/2, eta = 1, ell = median 5th-NN distance on the real
#              coordinates (paper simulator functions); Cholesky factor, so draws do not depend on how
#              eigen() orders repeated eigenvalues
#   counts     C_ig = NB quantile of Phi(E_ig), E = L (Z1 Lambda^1/2 U' + Z2 D^1/2)  ->  E ~ MN(0, K_ell, R_g)
#   effect     log mu_gr(gamma) = b0_g + gamma (beta_gr - b0_g), b0_g = log sum_r w_r exp(beta_gr),
#              w_r = region share of spots; gamma = 0 is the null (same mean everywhere)
#   depth      library sizes resampled iid from the real ones
#
# HPCC version (MSU ICER), 18 Nov 2026: identical to the jsb1 setup script except the path block below. The template
# in results/20261118_v0.2.5.2_OVSemiSyn/setup/ was made by the jsb1 run (18 Nov 09:07-09:36) and copied here
# unchanged (md5 in documentation/20261118_OVSemiSyn_README.md); this script refuses to overwrite it.
# Inputs were copied from jsb1 into data/20261118_OVSemiSyn_inputs/ (same md5 as recorded in setup.rds).
# Usage:
#   module load R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2
#   OPENBLAS_NUM_THREADS=4 Rscript scripts/20261118_v0.2.5.2_OVSemiSyn_Setup.R [smoke]
# Output: results/20261118_v0.2.5.2_OVSemiSyn/setup/ (setup_smoke/ for the smoke run)

args <- commandArgs(trailingOnly = TRUE)
SMOKE <- length(args) >= 1L && args[1] == "smoke"
PROJECT <- "/mnt/research/Yan_Lab/Projects/SigDoTS"
setwd(file.path(PROJECT, "scripts/20261118_sigdots_v0.2.5.2_code"))
OUT <- file.path(PROJECT, "results", "20261118_v0.2.5.2_OVSemiSyn", if (SMOKE) "setup_smoke" else "setup")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
if (!SMOKE && file.exists(file.path(OUT, "setup.rds"))) stop("setup.rds already exists, not overwriting: ", OUT)

suppressPackageStartupMessages({ library(Matrix); library(igraph) })
t0 <- Sys.time()
tick <- function(msg) message(sprintf("[%6.1f s] %s", as.numeric(difftime(Sys.time(), t0, units = "secs")), msg))
md5 <- function(f) unname(tools::md5sum(f))

SIM  <- "simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R"
INPUTS <- file.path(PROJECT, "data/20261118_OVSemiSyn_inputs")
PREP <- file.path(INPUTS, "prepared_inputs.rds")
H5   <- file.path(INPUTS, "Visium_FFPE_Human_Ovarian_Cancer_filtered_feature_bc_matrix.h5")
ABUN <- file.path(INPUTS, "abundance_per_spot.csv")
stopifnot(md5(SIM) == "f937dc62d9f006b3d78129a7f218005d")
sim_env <- new.env()
invisible(capture.output(sys.source(SIM, envir = sim_env)))

MIN_PIECE <- 20L
MAX_SPIKES <- 30L
REGIONS <- c("tumour", "stroma", "immune")
FID_SEED <- 990000L                      # fidelity datasets only; the study uses its own seeds

# ---------------------------------------------------------------- inputs
prep <- readRDS(PREP)
genes <- colnames(prep$X); bc <- rownames(prep$X)
coords <- prep$coords
stopifnot(length(genes) == 2000L, length(bc) == 3455L, !is.null(genes), !is.null(bc), nrow(coords) == length(bc))
if (!is.null(rownames(coords))) stopifnot(identical(rownames(coords), bc))
C_all <- Seurat::Read10X_h5(H5, use.names = FALSE)   # Ensembl IDs, as in the real-data input
miss_g <- setdiff(genes, rownames(C_all)); miss_s <- setdiff(bc, colnames(C_all))
if (length(miss_g) || length(miss_s)) stop(sprintf("missing in h5: %d genes, %d spots", length(miss_g), length(miss_s)))
C_all <- C_all[, bc]
lib_real <- as.numeric(Matrix::colSums(C_all))
Y <- as.matrix(C_all[genes, ])           # genes x spots
storage.mode(Y) <- "double"
n <- ncol(Y); p <- nrow(Y)
tick(sprintf("inputs: %d spots, %d genes; library size median %.0f", n, p, median(lib_real)))

# ---------------------------------------------------------------- truth contour
ab <- read.csv(ABUN)
ab <- ab[match(bc, ab$barcode), ]
stopifnot(!anyNA(ab$barcode))
coord_gap <- max(abs(as.matrix(ab[, c("x_pxl", "y_pxl")]) - unname(coords)))
stopifnot(coord_gap < 1)
ct <- c("B.cell", "Dendritic.cell", "Endothelial.cell", "Fibroblast", "Mast.cell", "Monocyte", "Other",
        "Ovarian.cancer.cell", "Plasma.cell", "T.cell")
P <- as.matrix(ab[, ct]); P <- P / rowSums(P)
shares <- cbind(tumour = P[, "Ovarian.cancer.cell"],
                stroma = rowSums(P[, c("Fibroblast", "Endothelial.cell")]),
                immune = rowSums(P[, c("B.cell", "T.cell", "Plasma.cell", "Monocyte", "Dendritic.cell", "Mast.cell")]))
nn6 <- RANN::nn2(coords, k = 7)$nn.idx[, -1]
spacing <- median(RANN::nn2(coords, k = 2)$nn.dists[, 2])
vote <- function(lab) apply(cbind(lab, matrix(lab[nn6], ncol = 6)), 1,
                            function(v) as.integer(names(which.max(table(v)))))
rad <- RANN::nn2(coords, k = 7, searchtype = "radius", radius = 1.5 * spacing)$nn.idx
edges <- do.call(rbind, lapply(2:7, function(j) cbind(seq_len(n), rad[, j])))
edges <- edges[edges[, 2] > 0 & edges[, 1] < edges[, 2], , drop = FALSE]
pieces <- function(lab) {                 # connected pieces within each region
  same <- lab[edges[, 1]] == lab[edges[, 2]]
  g <- igraph::graph_from_edgelist(edges[same, , drop = FALSE], directed = FALSE)
  g <- igraph::add_vertices(g, n - igraph::vcount(g))
  igraph::components(g)$membership
}
lab_raw <- max.col(shares, ties.method = "first")
lab <- lab_raw
for (it in 1:3) lab <- vote(lab)
for (it in 1:20) {                        # merge pieces under MIN_PIECE spots into the surrounding region
  memb <- pieces(lab); sz <- tabulate(memb)
  small <- which(sz < MIN_PIECE)
  if (!length(small)) break
  for (cid in small) {
    idx <- which(memb == cid)
    nb <- lab[nn6[idx, ]]; nb <- nb[nb != lab[idx[1]]]
    if (length(nb)) lab[idx] <- as.integer(names(which.max(table(nb))))
  }
}
memb <- pieces(lab)
truth <- lab
region <- factor(REGIONS[truth], levels = REGIONS)
w <- as.numeric(table(region)) / n
spot_mm2 <- sqrt(3) / 2 * 0.1^2
region_table <- do.call(rbind, lapply(seq_along(REGIONS), function(r) {
  i <- which(truth == r); ps <- sort(tabulate(memb[i])[tabulate(memb[i]) > 0], decreasing = TRUE)
  data.frame(region = REGIONS[r], spots = length(i), pct = round(100 * length(i) / n, 1),
             area_mm2 = round(length(i) * spot_mm2, 1), pieces = length(ps),
             piece_sizes = paste(ps, collapse = "/"),
             median_tumour_share = round(median(shares[i, 1]), 2),
             median_stroma_share = round(median(shares[i, 2]), 2),
             median_immune_share = round(median(shares[i, 3]), 2))
}))
print(region_table, row.names = FALSE)
write.csv(region_table, file.path(OUT, "truth_regions.csv"), row.names = FALSE)
write.csv(data.frame(spot = bc, x = coords[, 1], y = coords[, 2], raw_argmax = REGIONS[lab_raw],
                     truth = REGIONS[truth], shares), file.path(OUT, "truth_labels.csv"), row.names = FALSE)
tick(sprintf("truth: %s spots; %d spots changed from raw argmax", paste(table(region), collapse = "/"),
             sum(truth != lab_raw)))

# ---------------------------------------------------------------- marginals
ri <- as.integer(region)
rate <- sapply(seq_along(REGIONS), function(r) rowSums(Y[, ri == r, drop = FALSE]) / sum(lib_real[ri == r]))
beta <- log(pmax(rate, 1e-12)); colnames(beta) <- REGIONS                  # log rate per UMI
n_floor <- sum(rate < 1e-12)
Mu <- exp(beta[, ri]) * rep(lib_real, each = p)                            # genes x spots
real_var <- apply(Y, 1, var)
phi <- (real_var - apply(Mu, 1, var) - rowMeans(Mu)) / rowMeans(Mu^2)
n_pois <- sum(phi < 1e-8); phi <- pmax(phi, 1e-8)
size <- 1 / phi
fit_check <- max(abs(rowMeans(Mu) - rowMeans(Y)) / pmax(rowMeans(Y), 1e-3))
imp_var <- rowMeans(Mu + phi * Mu^2) + apply(Mu, 1, var)
tick(sprintf("NB fit: overdispersion quantiles (10/50/90%%) %s; %d genes at the Poisson floor; %d zero rates; max rel. mean gap %.2g; implied/real variance 90%% range %s",
             paste(signif(quantile(phi, c(.1, .5, .9)), 3), collapse = "/"), n_pois, n_floor, fit_check,
             paste(round(quantile(imp_var / real_var, c(.05, .95)), 2), collapse = "-")))

# ---------------------------------------------------------------- gene correlation (copula)
set.seed(FID_SEED - 1L)
Fu <- pnbinom(Y, size = size, mu = Mu)
Fl <- pnbinom(Y - 1, size = size, mu = Mu)
U <- Fl + matrix(runif(length(Y)), p) * (Fu - Fl)
U <- pmin(pmax(U, 1e-10), 1 - 1e-10)
Zs <- qnorm(U); rm(Fu, Fl, U)
Rhat <- cor(t(Zs))
ev <- eigen(Rhat, symmetric = TRUE)
mp_edge <- (1 + sqrt(p / n))^2
k_spk <- min(MAX_SPIKES, sum(ev$values > mp_edge))
stopifnot(k_spk >= 1L)
Uk <- ev$vectors[, seq_len(k_spk), drop = FALSE]; lk <- ev$values[seq_len(k_spk)]
dg <- 1 - rowSums(Uk^2 * rep(lk, each = p))
stopifnot(all(dg >= -1e-8)); dg <- pmax(dg, 0)
tick(sprintf("gene correlation: %d directions above the noise edge %.2f (largest %s)", k_spk, mp_edge,
             paste(round(head(lk, 5), 1), collapse = "/")))

# ---------------------------------------------------------------- spatial kernel (SigDoTS assumption)
ell <- sim_env$median_5nn_lengthscale(coords)
Kmat <- sim_env$kernel_R(coords, ell, "matern32")
L <- t(chol(Kmat)); rm(Kmat)
tick(sprintf("spatial: ell = %.1f px = %.2f spot spacings; Matern 3/2 correlation at one spacing %.2f",
             ell, ell / spacing, (1 + sqrt(3) * spacing / ell) * exp(-sqrt(3) * spacing / ell)))

# ---------------------------------------------------------------- generator
b0 <- log(drop(exp(beta) %*% w))
gen_one <- function(seed, gamma) {
  set.seed(seed)
  s <- sample(lib_real, n, replace = TRUE)
  Z1 <- matrix(rnorm(n * k_spk), n, k_spk)
  Z2 <- matrix(rnorm(n * p), n, p)
  G <- Z1 %*% (sqrt(lk) * t(Uk)) + Z2 * rep(sqrt(dg), each = n)        # rows ~ N(0, R_g)
  E <- L %*% G                                                           # E ~ MN(0, K_ell, R_g)
  Ue <- pmin(pmax(pnorm(E), 1e-12), 1 - 1e-12)
  logmu <- b0 + gamma * (beta - b0)                                      # genes x regions
  M <- exp(t(logmu))[as.integer(region), , drop = FALSE] * s             # spots x genes
  C <- matrix(as.integer(qnbinom(Ue, size = rep(size, each = n), mu = M)), n, p,
              dimnames = list(bc, genes))
  list(C = C, X = sim_env$lognorm_cpm(C), lib_size = s, true_domain = as.integer(region),
       gamma = gamma, seed = seed)
}

# ---------------------------------------------------------------- fidelity checks
ari <- function(a, b) {
  tab <- table(a, b); sc2 <- function(x) sum(x * (x - 1) / 2)
  nij <- sc2(tab); ai <- sc2(rowSums(tab)); bj <- sc2(colSums(tab)); tp <- sc2(sum(tab))
  ex <- ai * bj / tp; (nij - ex) / (0.5 * (ai + bj) - ex)
}
pairs_in <- edges[truth[edges[, 1]] == truth[edges[, 2]], , drop = FALSE]
nb_corr <- function(Xm) {                 # lag-1 correlation of region-centred values, per column
  R <- Xm - apply(Xm, 2, function(x) ave(x, truth))
  colMeans(R[pairs_in[, 1], , drop = FALSE] * R[pairs_in[, 2], , drop = FALSE]) / pmax(colMeans(R^2), 1e-12)
}
describe <- function(Cm, label) {         # Cm: spots x genes counts
  X <- sim_env$lognorm_cpm(Cm)
  pc <- prcomp(X, center = TRUE, scale. = FALSE, rank. = 15)
  set.seed(1L); km15 <- kmeans(pc$x, centers = 15, nstart = 10, iter.max = 100)$cluster
  set.seed(1L); km3 <- kmeans(pc$x, centers = 3, nstart = 10, iter.max = 100)$cluster
  Rres <- X - apply(X, 2, function(x) ave(x, truth))
  pres <- prcomp(Rres, center = TRUE, scale. = FALSE, rank. = 15)
  list(label = label, gene_mean = colMeans(Cm), zero_frac = colMeans(Cm == 0),
       gene_var = apply(Cm, 2, var), lib2000 = rowSums(Cm),
       eig = head(eigen(cor(X), symmetric = TRUE, only.values = TRUE)$values, 30),
       nb_gene = mean(nb_corr(X)), nb_pc = nb_corr(pres$x),
       pc1 = pc$x[, 1], km15 = km15, ari_km3 = ari(truth, km3), ari_km15 = ari(truth, km15))
}
real <- describe(t(Y), "real")
gam_fid <- if (SMOKE) c(1, 0) else c(1, 1, 1, 0.5, 0.25, 0, 0, 0)
sims <- lapply(seq_along(gam_fid), function(j) {
  d <- gen_one(FID_SEED + j, gam_fid[j]); tick(sprintf("fidelity dataset %d (gamma %.2f) generated", j, gam_fid[j]))
  describe(d$C, sprintf("sim gamma %.2f #%d", gam_fid[j], j))
})
summ <- do.call(rbind, lapply(c(list(real), sims), function(s) data.frame(
  data = s$label,
  median_lib_2000genes = median(s$lib2000),
  median_gene_mean = median(s$gene_mean),
  median_zero_frac = round(median(s$zero_frac), 3),
  cor_with_real_gene_mean = round(cor(log1p(s$gene_mean), log1p(real$gene_mean)), 3),
  cor_with_real_zero_frac = round(cor(s$zero_frac, real$zero_frac), 3),
  var_ratio_to_real_q10_50_90 = paste(round(quantile(s$gene_var / real$gene_var, c(.1, .5, .9)), 2), collapse = "/"),
  eig1 = round(s$eig[1], 1), eig2 = round(s$eig[2], 1), eig10 = round(s$eig[10], 2),
  nb_corr_gene_avg = round(s$nb_gene, 3),
  nb_corr_pc1_3 = paste(round(s$nb_pc[1:3], 2), collapse = "/"),
  ari_kmeans3 = round(s$ari_km3, 3), ari_kmeans15 = round(s$ari_km15, 3))))
print(summ, row.names = FALSE)
write.csv(summ, file.path(OUT, "fidelity_summary.csv"), row.names = FALSE)

# ---------------------------------------------------------------- figures
reg_col <- c(tumour = "#C0392B", stroma = "#2E86C1", immune = "#F4D03F")
km_col <- grDevices::hcl.colors(15, "Dark 3")
xyp <- cbind(coords[, 1], -coords[, 2])
mapit <- function(v, main, cols = NULL) {
  if (is.null(cols)) { q <- quantile(v, c(.02, .98)); v <- pmin(pmax(v, q[1]), q[2])
    cols <- grDevices::hcl.colors(64, "Blue-Red 3")[cut(v, 64, labels = FALSE)] }
  plot(xyp, col = cols, pch = 16, cex = 0.45, asp = 1, axes = FALSE, xlab = "", ylab = "", main = main)
}
s1 <- sims[[1]]; s0 <- sims[[length(sims)]]
png(file.path(OUT, "fidelity_marginals.png"), width = 2400, height = 650, res = 160)
par(mfrow = c(1, 4), mar = c(4.5, 4.5, 3, 1))
plot(log10(real$gene_mean), log10(s1$gene_mean), pch = 16, cex = 0.4, col = "#00000055",
     xlab = "real log10 mean count", ylab = "simulated", main = "Gene mean (gamma 1)"); abline(0, 1, col = 2)
plot(real$zero_frac, s1$zero_frac, pch = 16, cex = 0.4, col = "#00000055",
     xlab = "real zero fraction", ylab = "simulated", main = "Gene zero fraction (gamma 1)"); abline(0, 1, col = 2)
plot(log10(real$gene_mean), log10(real$gene_var), pch = 16, cex = 0.4, col = "#00000040",
     xlab = "log10 mean", ylab = "log10 variance", main = "Mean-variance (black real, red sim)")
points(log10(s1$gene_mean), log10(s1$gene_var), pch = 16, cex = 0.4, col = "#C0392B40")
plot(density(log10(real$lib2000)), lwd = 2, main = "UMI per spot, 2,000 genes", xlab = "log10 count")
lines(density(log10(s1$lib2000)), col = 2, lwd = 2); lines(density(log10(s0$lib2000)), col = 4, lwd = 2, lty = 2)
legend("topleft", c("real", "gamma 1", "gamma 0"), col = c(1, 2, 4), lty = c(1, 1, 2), bty = "n")
dev.off()
png(file.path(OUT, "fidelity_structure.png"), width = 1600, height = 650, res = 160)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
matplot(cbind(real$eig, s1$eig, s0$eig), type = "b", pch = 16, cex = 0.6, lty = 1, col = c(1, 2, 4), log = "y",
        xlab = "eigenvalue rank", ylab = "eigenvalue of gene correlation", main = "Gene correlation spectrum")
legend("topright", c("real", "gamma 1", "gamma 0"), col = c(1, 2, 4), lty = 1, bty = "n")
barplot(rbind(real$nb_pc[1:10], s1$nb_pc[1:10], s0$nb_pc[1:10]), beside = TRUE, col = c("grey30", "#C0392B", "#2E86C1"),
        names.arg = 1:10, xlab = "within-region residual PC", ylab = "neighbour correlation",
        main = "Within-region spatial correlation")
legend("topright", c("real", "gamma 1", "gamma 0"), fill = c("grey30", "#C0392B", "#2E86C1"), bty = "n")
dev.off()
png(file.path(OUT, "fidelity_maps.png"), width = 2400, height = 1300, res = 160)
par(mfrow = c(2, 4), mar = c(0.5, 0.5, 3, 0.5))
mapit(NULL, "Truth (tumour red, stroma blue, immune-rich yellow)", reg_col[truth])
mapit(real$pc1, "Real: PC1"); mapit(s1$pc1, "Simulated gamma 1: PC1"); mapit(s0$pc1, "Simulated gamma 0: PC1")
plot.new()
mapit(NULL, sprintf("Real: k-means 15 (ARI %.2f)", real$ari_km15), km_col[real$km15])
mapit(NULL, sprintf("gamma 1: k-means 15 (ARI %.2f)", s1$ari_km15), km_col[s1$km15])
mapit(NULL, sprintf("gamma 0: k-means 15 (ARI %.2f)", s0$ari_km15), km_col[s0$km15])
dev.off()

# ---------------------------------------------------------------- save
if (!SMOKE) {
  saveRDS(list(genes = genes, barcodes = bc, coords = coords, spacing = spacing, truth = truth, region = region,
               regions = REGIONS, region_weights = w, region_table = region_table, lib_real = lib_real,
               beta = beta, b0 = b0, overdispersion = phi, size = size,
               spikes = list(U = Uk, lambda = lk, diag = dg, mp_edge = mp_edge),
               ell = ell, kernel = "matern32", eta = 1, min_piece = MIN_PIECE,
               inputs = list(prepared = PREP, prepared_md5 = md5(PREP), h5 = H5, h5_md5 = md5(H5),
                             abundance = ABUN, abundance_md5 = md5(ABUN), simulator = SIM, simulator_md5 = md5(SIM),
                             script_md5 = md5(file.path(PROJECT, "scripts", "20261118_v0.2.5.2_OVSemiSyn_Setup.R"))),
               versions = list(R = R.version.string, blas_threads = Sys.getenv("OPENBLAS_NUM_THREADS")),
               created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
          file.path(OUT, "setup.rds"))
  saveRDS(L, file.path(OUT, "spatial_chol.rds"))
  writeLines(deparse(gen_one), file.path(OUT, "gen_one_source.txt"))
}
tick("done")
