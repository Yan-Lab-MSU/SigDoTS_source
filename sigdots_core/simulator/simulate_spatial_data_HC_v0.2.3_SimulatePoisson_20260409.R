# simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R
# Poisson log-normal data generation for HC simulations (NULL + ALT).
#
# Generative model:
#   Latent:  Z ~ MN(M, Sigma_s, Sigma_f)          [matrix-normal]
#   Counts:  C_ig | Z_ig, s_i ~ Poisson(s_i * exp(Z_ig))
#   Observed (HSSC):  X = log1p(scale * C / lib_size)   [lognorm_cpm]
#   Observed (scSHC): C_raw                              [raw counts]
#
# Returns both raw counts and lognorm-normalized matrix, plus the
# underlying latent Z for sanity checks.

suppressPackageStartupMessages({
  require(MASS)
  require(Matrix)
  require(RANN)
})

# ================================================================
# Geometry and kernels (shared with Normal core)
# ================================================================
make_grid_coords <- function(nx = 12L, ny = 12L) {
  as.matrix(expand.grid(
    x = seq(0, 1, length.out = nx),
    y = seq(0, 1, length.out = ny)
  ))
}

kernel_R <- function(coords, ell, type = c("matern32", "rbf")) {
  type <- match.arg(type)
  D <- as.matrix(dist(coords))
  if (type == "matern32") {
    s3 <- sqrt(3)
    R <- (1 + s3 * D / ell) * exp(-s3 * D / ell)
  } else {
    R <- exp(-(D^2) / (2 * ell^2))
  }
  diag(R) <- 1
  R
}

median_5nn_lengthscale <- function(coords, k = 5L) {
  n <- nrow(coords)
  nn <- RANN::nn2(coords, k = min(as.integer(k) + 1L, n))
  d_med <- median(nn$nn.dists[, min(as.integer(k) + 1L, n)], na.rm = TRUE)
  if (!is.finite(d_med) || d_med <= 0) d_med <- sqrt(mean(dist(coords)^2))
  d_med
}

eigen_spatial_kernel <- function(coords, ell, kernel = c("matern32", "rbf"), rank_cap = NULL) {
  kernel <- match.arg(kernel)
  R <- kernel_R(coords, ell, type = kernel)
  if (is.null(rank_cap)) {
    ee <- eigen(R, symmetric = TRUE)
    Us <- ee$vectors
    Lambdas <- pmax(ee$values, 0)
  } else if (requireNamespace("RSpectra", quietly = TRUE)) {
    ee <- RSpectra::eigs_sym(R, k = rank_cap, which = "LM")
    Us <- ee$vectors
    Lambdas <- pmax(Re(ee$values), 0)
  } else {
    ee <- eigen(R, symmetric = TRUE)
    k_use <- min(as.integer(rank_cap), ncol(ee$vectors))
    Us <- ee$vectors[, seq_len(k_use), drop = FALSE]
    Lambdas <- pmax(ee$values[seq_len(k_use)], 0)
  }
  list(Us = Us, Lambdas = Lambdas, R = R)
}

# ================================================================
# Feature covariance
# ================================================================
random_spiked_feature_cov <- function(
  p = 80L, r_spikes = 10L, spike_var = 1.8, sigma2 = 0.7, seed = 123L
) {
  set.seed(seed)
  U_f <- qr.Q(qr(matrix(rnorm(p * r_spikes), p, r_spikes)))
  d_r <- rep(spike_var, r_spikes)
  list(U_f = U_f, d_r = d_r, sigma2 = sigma2, p = p, r = r_spikes)
}

# ================================================================
# Matrix-normal latent sampler
# Z = M + A_s W0 * sqrt(sigma2) + (A_s Wr) D^{1/2} U_f^T
# ================================================================
sample_latent_MN <- function(
  coords, ell_s, kernel = c("matern32", "rbf"),
  mu, U_f, d_r, sigma2, seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  kernel <- match.arg(kernel)
  n <- nrow(coords)
  p <- length(mu)
  es <- eigen_spatial_kernel(coords, ell = ell_s, kernel = kernel)
  A_s <- es$Us %*% diag(sqrt(pmax(es$Lambdas, 0)), nrow = n, ncol = n)

  W0 <- matrix(rnorm(n * p), n, p)
  Z0 <- (A_s %*% W0) * sqrt(sigma2)

  Wr <- matrix(rnorm(n * length(d_r)), n, length(d_r))
  Zr <- (A_s %*% Wr) %*% diag(sqrt(d_r), nrow = length(d_r)) %*% t(U_f)

  M <- matrix(mu, nrow = n, ncol = p, byrow = TRUE)
  Z <- M + Z0 + Zr
  list(Z = Z, M = M, Sigma_s = es$R, Sigma_f = list(U = U_f, d = d_r, sigma2 = sigma2))
}

pick_features_random <- function(p, q, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  sort(sample.int(p, q))
}

# ================================================================
# Poisson count layer and log-normalization
# ================================================================

#' Sample counts from latent log-rates.
#' C_ig ~ Poisson(s_i * exp(Z_ig)),  s_i ~ Gamma(lib_shape, lib_scale)
simulate_counts_from_latent <- function(
  Z, lib_shape = 10, lib_scale = 500, seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(Z); p <- ncol(Z)
  s   <- rgamma(n, shape = lib_shape, scale = lib_scale)
  lam <- exp(Z) * matrix(s, n, p)
  C   <- matrix(rpois(n * p, lam = as.vector(lam)), n, p)
  list(C = C, lib_size = s)
}

#' CP10K + log1p normalization (standard scRNA-seq normalization).
lognorm_cpm <- function(C, scale = 1e4) {
  lib <- rowSums(C)
  lib[lib == 0] <- 1
  log1p(scale * sweep(C, 1, lib, "/"))
}

# ================================================================
# HC domain helpers: 3 vertical bands and mean shift
# ================================================================
make_vertical_three_domain_labels <- function(coords) {
  x <- coords[, 1]
  q1 <- as.numeric(stats::quantile(x, probs = 1 / 3, type = 7))
  q2 <- as.numeric(stats::quantile(x, probs = 2 / 3, type = 7))
  ifelse(x <= q1, 1L, ifelse(x <= q2, 2L, 3L))
}

apply_three_domain_mean_shift <- function(Z, domain_labels, G, delta) {
  Z2 <- Z
  Z2[domain_labels == 1L, G] <- Z2[domain_labels == 1L, G] - delta / 2
  Z2[domain_labels == 2L, G] <- Z2[domain_labels == 2L, G] + delta / 2
  Z2[domain_labels == 3L, G] <- Z2[domain_labels == 3L, G] + 2 * delta
  Z2
}

# ================================================================
# Shared design generator
# ================================================================
generate_spatial_design <- function(
  nx = 12L, ny = 12L, p = 80L, q_signal = 20L,
  kernel = "matern32",
  seed_design = 123L, seed_latent = 1L
) {
  set.seed(seed_design)
  coords <- make_grid_coords(nx, ny)
  ell0   <- median_5nn_lengthscale(coords, k = 5L)

  sp <- random_spiked_feature_cov(
    p = p,
    r_spikes = min(20L, max(2L, floor(p / 8L))),
    spike_var = 1.8, sigma2 = 0.7,
    seed = seed_design
  )

  sim0 <- sample_latent_MN(
    coords = coords, ell_s = ell0, kernel = kernel,
    mu = rep(0, p),
    U_f = sp$U_f, d_r = sp$d_r, sigma2 = sp$sigma2,
    seed = seed_latent
  )
  G <- pick_features_random(p = p, q = q_signal, seed = seed_design)
  true_domain <- make_vertical_three_domain_labels(coords)

  list(
    coords = coords, ell0 = ell0, sim0 = sim0, G = G,
    p = p, q_signal = q_signal, kernel = kernel,
    true_domain = true_domain,
    root_structure = "((1,2),3)", domain_layout = "vertical_3band"
  )
}

# ================================================================
# Public simulators — Poisson log-normal observation model
# ================================================================

#' Simulate NULL data (no domain mean shift) with Poisson count layer.
#' Returns X (lognorm_cpm), C_raw, Z_latent, lib_size, coords, true_domain.
simulate_null_data <- function(
  design      = NULL,
  nx          = 12L,
  ny          = 12L,
  p           = 80L,
  q_signal    = 20L,
  kernel      = "matern32",
  seed_design = 123L,
  seed_latent = 1L,
  seed_counts = NULL,
  lib_shape   = 10,
  lib_scale   = 500
) {
  if (is.null(design)) {
    design <- generate_spatial_design(
      nx = nx, ny = ny, p = p, q_signal = q_signal, kernel = kernel,
      seed_design = seed_design, seed_latent = seed_latent
    )
  }

  Z <- design$sim0$Z
  cnt <- simulate_counts_from_latent(Z,
    lib_shape = lib_shape, lib_scale = lib_scale, seed = seed_counts)
  X <- lognorm_cpm(cnt$C)

  list(
    X          = X,
    C_raw      = cnt$C,
    Z_latent   = Z,
    lib_size   = cnt$lib_size,
    coords     = design$coords,
    true_domain = design$true_domain,
    scenario   = "null",
    design     = design
  )
}

#' Simulate ALT data (3-domain mean shift) with Poisson count layer.
#' Returns X (lognorm_cpm), C_raw, Z_latent, lib_size, coords, true_domain.
simulate_alt_data <- function(
  design      = NULL,
  nx          = 12L,
  ny          = 12L,
  p           = 80L,
  q_signal    = 20L,
  delta       = 1.0,
  kernel      = "matern32",
  seed_design = 123L,
  seed_latent = 1L,
  seed_counts = NULL,
  lib_shape   = 10,
  lib_scale   = 500
) {
  if (is.null(design)) {
    design <- generate_spatial_design(
      nx = nx, ny = ny, p = p, q_signal = q_signal, kernel = kernel,
      seed_design = seed_design, seed_latent = seed_latent
    )
  }

  Z_alt <- apply_three_domain_mean_shift(
    Z = design$sim0$Z,
    domain_labels = design$true_domain,
    G = design$G,
    delta = delta
  )

  cnt <- simulate_counts_from_latent(Z_alt,
    lib_shape = lib_shape, lib_scale = lib_scale, seed = seed_counts)
  X <- lognorm_cpm(cnt$C)

  list(
    X          = X,
    C_raw      = cnt$C,
    Z_latent   = Z_alt,
    lib_size   = cnt$lib_size,
    coords     = design$coords,
    true_domain = design$true_domain,
    scenario   = "alt",
    delta      = delta,
    design     = design
  )
}

if (sys.nframe() == 0) {
  cat("Poisson log-normal HC simulation core loaded.\n")
  cat("Functions: generate_spatial_design(), simulate_null_data(), simulate_alt_data().\n")
  cat("Outputs: X (lognorm_cpm), C_raw (counts), Z_latent (latent MN), lib_size.\n")
}
