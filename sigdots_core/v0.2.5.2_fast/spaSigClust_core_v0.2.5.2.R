
# spaSigClust v0.2.5.2 -- Core Functions
# Feature-agnostic spatial SigClust with Robust-HVG default

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OMP_THREAD_LIMIT = "1",
  OPENBLAS_NUM_THREADS = "1",
  GOTO_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  BLIS_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

suppressPackageStartupMessages({
  require(stats)
  require(Matrix)
  require(RANN)
  require(igraph)
})

# -------------------------------
# Fast path (2026-11-18). One switch, off by default:
#   options(sigdots.fast = TRUE)
# Off: every function below behaves exactly as v0.2.5.2.
# On:  Cholesky spatial backend (instead of eigendecomposition), partial SVD
#      in the spiked gene-covariance fit, truncated PCA when building candidate
#      trees, and one sparse triangular solve/multiply for the Vecchia backend.
#      The null model is unchanged; only the linear algebra differs.
# -------------------------------
.sigdots_fast <- function() isTRUE(getOption("sigdots.fast", FALSE))

# Deterministic starting vector for irlba, so the fast path never draws from
# the global RNG stream (null replicates are seeded per replicate).
# Evaluate expr under a fixed seed, then restore the caller's RNG state.
.with_local_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
  set.seed(seed)
  expr
}

.irlba_start <- function(p) {
  v <- cos(seq_len(p) * 0.7071) + 0.1
  v / sqrt(sum(v^2))
}

# -------------------------------
# Utility: Cluster Index (CI)
# -------------------------------
cluster_index <- function(Z, labels) {
  # Z: n x p feature matrix on which clustering was performed (e.g., PCA dims)
  # labels: integer or factor vector length n
  stopifnot(nrow(Z) == length(labels))
  labels <- as.factor(labels)
  n <- nrow(Z)
  mu <- colMeans(Z)
  tss <- sum(rowSums( (Z - matrix(mu, n, ncol(Z), byrow = TRUE))^2 ))
  wss <- 0
  for (lev in levels(labels)) {
    idx <- which(labels == lev)
    if (length(idx) > 0) {
      mu_k <- colMeans(Z[idx, , drop = FALSE])
      wss <- wss + sum(rowSums( (Z[idx, , drop = FALSE] - matrix(mu_k, length(idx), ncol(Z), byrow = TRUE))^2 ))
    }
  }
  ci <- wss / tss
  return(ci)
}

# -------------------------------
# PCA helper
# -------------------------------
pca_embed <- function(X, dims_use = 30, center = TRUE, scale. = FALSE) {
  # X: n x p (scaled HVG recommended); returns n x d matrix
  d <- min(dims_use, ncol(X), nrow(X)-1)
  if (d <= 0) stop("Not enough rank for PCA; increase samples or reduce dims_use.")
  pr <- prcomp(X, center = center, scale. = scale.)
  Z <- pr$x[, 1:d, drop = FALSE]
  attr(Z, "pca") <- pr
  return(Z)
}

# -------------------------------
# KNN graph & clustering
# -------------------------------
knn_graph <- function(Z, k = 30) {
  # Symmetric kNN graph (unweighted) from rows of Z
  n <- nrow(Z)
  k_eff <- min(k, n - 1)
  nn <- RANN::nn2(Z, k = k_eff + 1)  # includes self
  idx <- nn$nn.idx[, -1, drop = FALSE]
  edges <- cbind(
    rep(seq_len(n), each = k_eff),
    as.vector(idx)
  )
  # symmetrize
  edges_sorted <- t(apply(edges, 1, function(e) sort(e)))
  edges_unique <- unique(edges_sorted)
  g <- igraph::graph_from_edgelist(edges_unique, directed = FALSE)
  return(g)
}

cluster_louvain_on_knn <- function(Z, k = 30, seed = NULL) {
  # NOTE: Louvain can return K > 2 clusters, which requires hierarchical testing.
  # Current v0.2 focuses on K=2 testing. For production use with Louvain,
  # either: (1) post-process to merge into 2 groups, or (2) implement hierarchical
  # tree builder and test nodes sequentially. See documentation line 104.
  # seed: if provided, set.seed() for reproducibility; if NULL, use current RNG state
  if (!is.null(seed)) set.seed(seed)
  g <- knn_graph(Z, k = k)
  cl <- igraph::cluster_louvain(g)
  labs <- igraph::membership(cl)
  return(as.integer(labs))
}

cluster_kmeans_on_pca <- function(Z, k = 2, nstart = 10, seed = NULL) {
  # seed: if provided, set.seed() for reproducibility; if NULL, use current RNG state
  if (!is.null(seed)) set.seed(seed)
  km <- stats::kmeans(Z, centers = k, nstart = nstart, iter.max = 100)
  return(as.integer(km$cluster))
}

# -------------------------------
# Spatial kernel & length-scale
# -------------------------------
median_5nn_lengthscale <- function(coords, k = 5) {
  # coords: n x 2
  n <- nrow(coords)
  k_eff <- min(k, n - 1)
  nn <- RANN::nn2(coords, k = k_eff + 1)
  dists <- nn$nn.dists[, k_eff + 1] # farthest among k
  return(median(dists))
}

# Compute global Moran's I for a single feature vector
morans_i <- function(x, W) {
  # x: n-vector of feature values
  # W: n x n spatial weight matrix (e.g., adjacency or distance-based)
  # Returns Moran's I statistic
  n <- length(x)
  xbar <- mean(x)
  x_centered <- x - xbar
  numerator <- sum(W * outer(x_centered, x_centered))
  denominator <- sum(x_centered^2)
  W_sum <- sum(W)
  if (denominator == 0 || W_sum == 0) return(0)
  I <- (n / W_sum) * (numerator / denominator)
  return(I)
}

# Average Moran's I across a subset of features using first-order spatial neighbors
average_morans_i <- function(X, coords, k_neighbors = 5, n_features = 50) {
  # X: n x p feature matrix
  # coords: n x 2 spatial coordinates
  # k_neighbors: number of neighbors for spatial weight matrix (first-order neighbors)
  # n_features: number of features to average over (for speed)
  n <- nrow(X)
  p <- ncol(X)
  
  # Build binary adjacency matrix from k-nearest neighbors (symmetric)
  k_eff <- min(k_neighbors, n - 1)
  nn <- RANN::nn2(coords, k = k_eff + 1)
  idx <- nn$nn.idx[, -1, drop = FALSE]
  
  W <- Matrix::Matrix(0, n, n, sparse = TRUE)
  for (i in seq_len(n)) {
    W[i, idx[i, ]] <- 1
  }
  W <- (W + Matrix::t(W)) > 0  # symmetrize
  W <- as.matrix(W)
  diag(W) <- 0
  
  # Row-normalize
  row_sums <- rowSums(W)
  row_sums[row_sums == 0] <- 1
  W <- W / row_sums
  
  # Average Moran's I over a subset of features
  n_use <- min(n_features, p)
  feat_idx <- if (p <= n_features) seq_len(p) else sample(p, n_use)
  
  I_vals <- numeric(n_use)
  for (j in seq_along(feat_idx)) {
    I_vals[j] <- morans_i(X[, feat_idx[j]], W)
  }
  
  return(mean(I_vals, na.rm = TRUE))
}

# Select length-scale by matching empirical Moran's I
select_lengthscale_by_morans_i <- function(X, coords, kernel = c("matern32", "rbf"),
                                           ell_base = NULL, 
                                           grid_multipliers = c(0.7, 1.0, 1.4),
                                           k_neighbors = 5,
                                           n_features = 50,
                                           r_cap = 80,
                                           verbose = FALSE) {
  # X: n x p feature matrix (scaled HVG)
  # coords: n x 2 spatial coordinates
  # Returns selected ell that best matches empirical Moran's I
  
  kernel <- match.arg(kernel)
  if (is.null(ell_base)) ell_base <- median_5nn_lengthscale(coords, k = 5)
  
  # Compute empirical Moran's I on the data
  I_empirical <- average_morans_i(X, coords, k_neighbors = k_neighbors, n_features = n_features)
  
  if (verbose) {
    cat(sprintf("[Lengthscale Selection] Empirical Moran's I = %.4f\n", I_empirical))
  }
  
  # Grid search over length-scales
  ell_candidates <- ell_base * grid_multipliers
  I_null <- numeric(length(ell_candidates))
  
  for (i in seq_along(ell_candidates)) {
    ell <- ell_candidates[i]
    # Simulate one dataset from the null with this ell
    es <- eigen_spatial_kernel(coords, kernel = kernel, ell = ell)
    
    # Estimate feature covariance from data
    fc <- spiked_cov_est_whitened(X, spatial_eig = es, r_cap = r_cap, ridge = 1e-6, scale_mode = "none")
    mu <- fc$mu
    # fc <- spiked_cov_est(X, r_cap = 80, scale_mode = "none")
    
    # Simulate one replicate
    n <- nrow(X); p <- ncol(X)
    # mu <- colMeans(X)
    X_sim <- simulate_matrix_normal_spiked(
      n = n, p = p, mu = mu,
      Us = es$Us, Lambdas = es$Lambdas,
      U_r = fc$U_r, d_r = fc$d_r, sigma2 = fc$sigma2
    )
    
    # Compute Moran's I on simulated data
    I_null[i] <- average_morans_i(X_sim, coords, k_neighbors = k_neighbors, n_features = n_features)
    
    if (verbose) {
      cat(sprintf("  ell = %.4f (%.2fx base): Moran's I = %.4f\n", 
                  ell, grid_multipliers[i], I_null[i]))
    }
  }
  
  # Select ell with closest Moran's I
  best_idx <- which.min(abs(I_null - I_empirical))
  ell_selected <- ell_candidates[best_idx]
  
  if (verbose) {
    cat(sprintf("[Lengthscale Selection] Selected ell = %.4f (%.2fx base, I_null=%.4f vs I_emp=%.4f)\n", 
                ell_selected, grid_multipliers[best_idx], I_null[best_idx], I_empirical))
  }
  
  return(list(
    ell = ell_selected,
    ell_base = ell_base,
    multiplier = grid_multipliers[best_idx],
    I_empirical = I_empirical,
    I_null = I_null,
    ell_candidates = ell_candidates
  ))
}

rbf_kernel <- function(coords, ell) {
  # returns n x n correlation kernel (diag = 1)
  D2 <- as.matrix(dist(coords))^2
  K <- exp(- D2 / (2 * ell^2))
  diag(K) <- 1
  return(K)
}

matern32_kernel <- function(coords, ell) {
  # Matérn 3/2 with unit marginal variance
  D <- as.matrix(dist(coords))
  sqrt3 <- sqrt(3)
  R <- (1 + sqrt3 * D / ell) * exp(-sqrt3 * D / ell)
  diag(R) <- 1
  return(R)
}

# ---- Spatial covariance backends -------------------------------------------
# v0.2.5: exact dense backend when feasible; Vecchia backend otherwise.

estimate_exact_peak_gib <- function(n, dense_matrix_copies = 5) {
  n <- as.double(n)
  bytes_dist <- 8 * n * (n - 1) / 2
  bytes_dense <- as.double(dense_matrix_copies) * 8 * n * n
  (bytes_dist + bytes_dense) / 1024^3
}

is_known_dense_failure_warning <- function(message) {
  grepl(
    paste(
      c(
        "integer overflow",
        "cannot allocate",
        "allocation",
        "size \\* size",
        "must be a finite number",
        "long vectors not supported"
      ),
      collapse = "|"
    ),
    message,
    ignore.case = TRUE
  )
}

new_spatial_backend_failure <- function(message) {
  structure(
    list(message = message, call = NULL),
    class = c("spatial_backend_failure", "error", "condition")
  )
}

build_exact_spatial_backend <- function(coords, ell, nugget = 0,
                                        kernel = c("matern32", "rbf")) {
  coords <- as.matrix(coords)
  kernel <- match.arg(kernel)
  stopifnot(
    ncol(coords) >= 2L,
    all(is.finite(coords)),
    is.finite(ell),
    ell > 0,
    is.finite(nugget),
    nugget >= 0
  )

  K <- if (kernel == "matern32") {
    matern32_kernel(coords, ell)
  } else {
    rbf_kernel(coords, ell)
  }
  diag(K) <- diag(K) + nugget
  if (.sigdots_fast()) {
    # K = R'R with R upper triangular. Simulation uses R'E and whitening uses
    # R^{-T}X. R^{-T} = Q Sigma_s^{-1/2} for an orthogonal Q, so the whitened
    # matrix's singular values and right singular vectors (all the spiked fit
    # uses) equal those of the eigen path. Falls back to eigen if K is not
    # numerically positive definite.
    R <- tryCatch(chol(K), error = function(e) NULL)
    if (!is.null(R)) {
      n_k <- nrow(K)
      rm(K)
      Rtr <- Matrix::triu(Matrix::Matrix(R, sparse = FALSE))
      rm(R)
      return(structure(
        list(
          type = "dense_chol",
          n = n_k,
          ell = ell,
          nugget = nugget,
          kernel = kernel,
          R = Rtr,
          selection = list(
            requested = "exact",
            selected = "dense_chol",
            fallback = FALSE,
            reason = NULL,
            estimated_exact_peak_gib = estimate_exact_peak_gib(n_k)
          )
        ),
        class = "spatial_backend"
      ))
    }
  }
  ee <- eigen(K, symmetric = TRUE)
  tol <- max(dim(K)) * .Machine$double.eps * max(abs(ee$values), 1)
  if (any(!is.finite(ee$values)) || min(ee$values) < -tol) {
    stop("Exact spatial covariance is not numerically positive semidefinite.")
  }
  lambda <- pmax(ee$values, tol)
  structure(
    list(
      type = "dense_exact",
      n = nrow(coords),
      ell = ell,
      nugget = nugget,
      kernel = kernel,
      U = ee$vectors,
      lambda = lambda,
      selection = list(
        requested = "exact",
        selected = "dense_exact",
        fallback = FALSE,
        reason = NULL,
        estimated_exact_peak_gib = estimate_exact_peak_gib(nrow(coords))
      )
    ),
    class = "spatial_backend"
  )
}

build_vecchia_spatial_backend <- function(coords, ell, nugget = 0,
                                          n_neighbors = 60L,
                                          kernel = c("matern32")) {
  Sys.setenv(
    OMP_NUM_THREADS = "1",
    OMP_THREAD_LIMIT = "1",
    OPENBLAS_NUM_THREADS = "1",
    GOTO_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    BLIS_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1"
  )
  if (!requireNamespace("GpGp", quietly = TRUE)) {
    stop("Package 'GpGp' is required for the Vecchia spatial backend.")
  }
  coords <- as.matrix(coords)
  kernel <- match.arg(kernel)
  stopifnot(
    ncol(coords) >= 2L,
    all(is.finite(coords)),
    is.finite(ell),
    ell > 0,
    is.finite(nugget),
    nugget >= 0,
    length(n_neighbors) == 1L,
    is.finite(n_neighbors),
    n_neighbors >= 1L
  )

  n <- nrow(coords)
  if (n < 2L) stop("Vecchia backend requires at least two spatial locations.")
  n_neighbors <- min(as.integer(n_neighbors), n - 1L)

  covparms <- c(variance = 1, range = ell / sqrt(3), nugget = nugget)
  build_parts <- function() {
    ord <- GpGp::order_maxmin(coords)
    coords_ord <- coords[ord, , drop = FALSE]
    NNarray <- GpGp::find_ordered_nn(coords_ord, m = n_neighbors)
    Linv <- GpGp::vecchia_Linv(
      covparms = covparms,
      covfun_name = "matern15_isotropic",
      locs = coords_ord,
      NNarray = NNarray
    )
    list(ord = ord, coords_ord = coords_ord, NNarray = NNarray, Linv = Linv)
  }
  # GpGp's ordering and neighbour search draw from the global RNG, so in
  # v0.2.5.2 a node's Vecchia approximation depends on the RNG history before
  # its fit. Fast path: build it under a fixed local seed and restore the
  # caller's RNG state, so the same node always gets the same approximation.
  parts <- if (.sigdots_fast()) .with_local_seed(20261118L, build_parts()) else build_parts()
  ord <- parts$ord
  inv_ord <- order(ord)
  coords_ord <- parts$coords_ord
  NNarray <- parts$NNarray
  Linv <- parts$Linv
  if (any(!is.finite(Linv))) {
    stop("GpGp returned non-finite inverse-Cholesky entries.")
  }

  # Fast path: the same inverse Cholesky factor as one sparse lower-triangular
  # matrix (row i holds Linv[i, j] at column NNarray[i, j]), so whitening is one
  # sparse multiply and simulation one sparse triangular solve over all genes.
  Li <- NULL
  if (.sigdots_fast()) {
    ok <- !is.na(NNarray)
    Li <- Matrix::tril(Matrix::sparseMatrix(
      i = row(NNarray)[ok], j = NNarray[ok], x = Linv[ok], dims = c(n, n)
    ))
  }

  structure(
    list(
      type = "vecchia",
      n = n,
      ell = ell,
      nugget = nugget,
      kernel = kernel,
      n_neighbors = n_neighbors,
      order = ord,
      inverse_order = inv_ord,
      coords_ordered = coords_ord,
      NNarray = NNarray,
      Linv = Linv,
      Li = Li,
      covparms = covparms,
      covfun_name = "matern15_isotropic",
      GpGp_version = as.character(utils::packageVersion("GpGp")),
      selection = list(
        requested = "vecchia",
        selected = "vecchia",
        fallback = FALSE,
        reason = NULL,
        estimated_exact_peak_gib = estimate_exact_peak_gib(n)
      )
    ),
    class = "spatial_backend"
  )
}

build_spatial_backend_auto <- function(coords, ell, nugget = 0,
                                       kernel = c("matern32", "rbf"),
                                       max_exact_peak_gib = 16,
                                       vecchia_neighbors = 60L,
                                       force_method = c("auto", "exact", "vecchia")) {
  coords <- as.matrix(coords)
  kernel <- match.arg(kernel)
  force_method <- match.arg(force_method)
  n <- nrow(coords)
  preflight_reasons <- character(0)

  if (n > floor(sqrt(.Machine$integer.max))) {
    preflight_reasons <- c(
      preflight_reasons,
      "n exceeds the safe size for the current as.matrix(dist()) code path"
    )
  }

  estimated_gib <- estimate_exact_peak_gib(n)
  if (!is.finite(estimated_gib) || estimated_gib > max_exact_peak_gib) {
    preflight_reasons <- c(
      preflight_reasons,
      sprintf("estimated exact peak memory %.2f GiB exceeds limit %.2f GiB",
              estimated_gib, max_exact_peak_gib)
    )
  }

  if (force_method == "vecchia") {
    preflight_reasons <- c(preflight_reasons, "Vecchia backend explicitly requested")
  }

  exact_allowed <- force_method != "vecchia" && length(preflight_reasons) == 0L
  if (force_method == "exact" && !exact_allowed) {
    stop("Exact backend was forced but failed preflight: ",
         paste(preflight_reasons, collapse = "; "))
  }

  if (exact_allowed) {
    exact_result <- tryCatch(
      withCallingHandlers(
        build_exact_spatial_backend(
          coords = coords,
          ell = ell,
          nugget = nugget,
          kernel = kernel
        ),
        warning = function(w) {
          msg <- conditionMessage(w)
          if (is_known_dense_failure_warning(msg)) {
            stop(new_spatial_backend_failure(msg))
          }
        }
      ),
      error = function(e) e
    )
    if (!inherits(exact_result, "error")) {
      exact_result$selection <- list(
        requested = force_method,
        selected = exact_result$type,
        fallback = FALSE,
        reason = NULL,
        estimated_exact_peak_gib = estimated_gib
      )
      return(exact_result)
    }
    if (force_method == "exact") {
      stop("Exact backend failed and fallback was disabled: ",
           conditionMessage(exact_result))
    }
    preflight_reasons <- c(
      preflight_reasons,
      paste0("exact backend raised: ", conditionMessage(exact_result))
    )
  }

  if (kernel != "matern32") {
    stop("Vecchia backend currently supports only kernel = 'matern32'.")
  }
  vecchia_result <- build_vecchia_spatial_backend(
    coords = coords,
    ell = ell,
    nugget = nugget,
    n_neighbors = vecchia_neighbors,
    kernel = kernel
  )
  used_fallback <- identical(force_method, "auto")
  vecchia_result$selection <- list(
    requested = force_method,
    selected = "vecchia",
    fallback = used_fallback,
    reason = if (used_fallback) {
      paste(preflight_reasons, collapse = "; ")
    } else {
      NULL
    },
    estimated_exact_peak_gib = estimated_gib
  )
  vecchia_result
}

apply_by_column <- function(X, FUN) {
  X <- as.matrix(X)
  out <- matrix(NA_real_, nrow = nrow(X), ncol = ncol(X),
                dimnames = dimnames(X))
  for (j in seq_len(ncol(X))) {
    out[, j] <- FUN(X[, j])
  }
  out
}

spatial_whiten_dense <- function(backend, X) {
  stopifnot(nrow(X) == backend$n)
  UtX <- crossprod(backend$U, X)
  scaled <- sweep(UtX, MARGIN = 1L, STATS = sqrt(backend$lambda), FUN = "/")
  backend$U %*% scaled
}

spatial_correlate_dense <- function(backend, E) {
  stopifnot(nrow(E) == backend$n)
  scaled <- sweep(crossprod(backend$U, E),
                  MARGIN = 1L, STATS = sqrt(backend$lambda), FUN = "*")
  backend$U %*% scaled
}

spatial_whiten_chol <- function(backend, X) {
  stopifnot(nrow(X) == backend$n)
  # R' Y = X  ->  Y = R^{-T} X (one triangular solve over all columns)
  as.matrix(Matrix::solve(Matrix::t(backend$R), as.matrix(X)))
}

spatial_correlate_chol <- function(backend, E) {
  stopifnot(nrow(E) == backend$n)
  # R'E has covariance R'R = K for every column (one triangular multiply)
  as.matrix(Matrix::crossprod(backend$R, as.matrix(E)))
}

spatial_whiten_vecchia <- function(backend, X) {
  stopifnot(nrow(X) == backend$n)
  X_ord <- X[backend$order, , drop = FALSE]
  if (!is.null(backend$Li)) {
    Y_ord <- as.matrix(backend$Li %*% X_ord)
    dimnames(Y_ord) <- dimnames(X_ord)
    return(Y_ord[backend$inverse_order, , drop = FALSE])
  }
  Y_ord <- apply_by_column(
    X_ord,
    FUN = function(x) {
      GpGp::Linv_mult(Linv = backend$Linv, z = x, NNarray = backend$NNarray)
    }
  )
  Y_ord[backend$inverse_order, , drop = FALSE]
}

spatial_correlate_vecchia <- function(backend, E) {
  stopifnot(nrow(E) == backend$n)
  E_ord <- E[backend$order, , drop = FALSE]
  if (!is.null(backend$Li)) {
    Z_ord <- as.matrix(Matrix::solve(backend$Li, as.matrix(E_ord)))
    dimnames(Z_ord) <- dimnames(E_ord)
    return(Z_ord[backend$inverse_order, , drop = FALSE])
  }
  Z_ord <- apply_by_column(
    E_ord,
    FUN = function(z) {
      GpGp::fast_Gp_sim_Linv(
        Linv = backend$Linv,
        NNarray = backend$NNarray,
        z = z
      )
    }
  )
  Z_ord[backend$inverse_order, , drop = FALSE]
}

spatial_whiten <- function(backend, X) {
  switch(
    backend$type,
    dense_exact = spatial_whiten_dense(backend, X),
    dense_chol = spatial_whiten_chol(backend, X),
    vecchia = spatial_whiten_vecchia(backend, X),
    stop("Unknown spatial backend type: ", backend$type)
  )
}

spatial_correlate <- function(backend, E) {
  switch(
    backend$type,
    dense_exact = spatial_correlate_dense(backend, E),
    dense_chol = spatial_correlate_chol(backend, E),
    vecchia = spatial_correlate_vecchia(backend, E),
    stop("Unknown spatial backend type: ", backend$type)
  )
}

eigen_spatial_kernel <- function(coords, kernel = c("matern32", "rbf"), ell = NULL) {
  kernel <- match.arg(kernel)
  if (is.null(ell)) ell <- median_5nn_lengthscale(coords, k = 5)
  K <- if (kernel == "matern32") matern32_kernel(coords, ell) else rbf_kernel(coords, ell)
  ee <- eigen(K, symmetric = TRUE)
  # clip tiny negatives due to numerics
  vals <- pmax(ee$values, 0)
  return(list(Us = ee$vectors, Lambdas = vals, ell = ell, kernel = kernel))
}

# # -------------------------------
# # Effective sample size from spatial covariance
# # -------------------------------
# compute_neff_from_spatial <- function(Sigma_spatial = NULL, spatial_eig = NULL) {
#   # Computes n_eff = tr(Σ)^2 / tr(Σ^2) to account for spatial correlation
#   # Can provide either:
#   #   - Sigma_spatial: full covariance matrix (n x n)
#   #   - spatial_eig: eigendecomposition list with Us (vectors) and Lambdas (values)
  
#   if (!is.null(spatial_eig)) {
#     # Use eigendecomposition (more efficient)
#     lambdas <- spatial_eig$Lambdas
#     tr_S <- sum(lambdas)
#     tr_S2 <- sum(lambdas^2)
#   } else if (!is.null(Sigma_spatial)) {
#     # Compute from full matrix
#     tr_S <- sum(diag(Sigma_spatial))
#     tr_S2 <- sum(diag(Sigma_spatial %*% Sigma_spatial))
#   } else {
#     stop("Must provide either Sigma_spatial or spatial_eig")
#   }
  
#   n_eff <- tr_S^2 / tr_S2
#   return(n_eff)
# }


# -------------------------------
# SigClust-DE style spiked covariance (columns)
# -------------------------------
# spiked_cov_est <- function(X, r_cap = 80) {
#   # X: n x p (columns: features); assumes columns are scaled HVGs (roughly zero mean)
#   n <- nrow(X); p <- ncol(X)
#   if (p == 0) stop("No features in X.")
#   S <- stats::cov(X)  # p x p
#   ee <- eigen(S, symmetric = TRUE)
#   lam <- ee$values
#   U <- ee$vectors
#   gamma <- p / max(1, n)
#   # MP upper edge ~ sigma^2 (1 + sqrt(gamma))^2; estimate sigma2 via median trick
#   sigma2_hat <- median(lam) / ((1 + sqrt(gamma))^2)
#   sigma2_hat <- max(sigma2_hat, .Machine$double.eps)
#   thr <- sigma2_hat * (1 + sqrt(gamma))^2
#   r <- sum(lam > thr)
#   r <- min(r, r_cap, p)
#   if (r == 0) {
#     return(list(U_r = matrix(0, p, 0), d_r = numeric(0), sigma2 = mean(lam), r = 0))
#   }
#   d_spikes <- lam[1:r]
#   # simple positive-part shrink of excess variance over noise
#   d_r <- pmax(d_spikes - sigma2_hat, 0)
#   return(list(U_r = U[, 1:r, drop = FALSE], d_r = d_r, sigma2 = sigma2_hat, r = r))
# }

# version 0.2.2
# spiked_cov_est <- function(
#   X,
#   r_cap = 80,
#   n_eff = NULL,
#   scale_mode = c("none", "zscore"), # use none, zscore is returning correlation-space modelm which is not necessarty
#   eps = 1e-8
# ) {
#   X <- as.matrix(X)
#   n <- nrow(X); p <- ncol(X)
#   if (p == 0 || n < 2) stop("Bad X dimensions.")

#   scale_mode <- match.arg(scale_mode)

#   # Mean used to reconstruct null X with same mean as observed
#   mu <- colMeans(X)

#   # Center for covariance estimation (mean-zero assumption in SigClust(-DE))
#   Xc <- sweep(X, 2, mu, "-")

#   # Optional: z-score inside estimator (ONLY if you want correlation-space model)
#   if (scale_mode == "zscore") {
#     s <- apply(Xc, 2, stats::sd)
#     s[!is.finite(s) | s < eps] <- 1.0
#     Z <- sweep(Xc, 2, s, "/")
#     scale_vec <- s
#   } else {
#     Z <- Xc
#     scale_vec <- rep(1.0, p)
#   }

#   n_use <- if (is.null(n_eff)) n else max(2L, as.integer(round(n_eff)))
#   y <- p / n_use

#   # Eigenvalues of (1/n_use) Z^T Z via SVD
#   sv <- svd(Z, nu = 0)                 # Z = U D V^T
#   lam_nz <- (sv$d^2) / n_use           # nonzero eigenvalues, length <= min(n,p)
#   lam_nz <- sort(lam_nz, decreasing = TRUE)

#   # Initialize sigma^2_0 = Tr(S)/p  (zeros contribute 0 automatically)
#   trS <- sum(lam_nz)
#   sigma2_0 <- max(trS / p, eps)

#   # MP thresholding for m
#   mp_edge <- sigma2_0 * (1 + sqrt(y))^2
#   m_hat <- sum(lam_nz >= mp_edge)
#   m_hat <- min(m_hat, r_cap, length(lam_nz), p)

#   # Update sigma^2 with SigClust-DE debiasing denominator
#   sum_spikes <- if (m_hat > 0) sum(lam_nz[seq_len(m_hat)]) else 0
#   denom <- p - m_hat - (p * m_hat) / n_use
#   if (!is.finite(denom) || denom <= 1e-8) {
#     sigma2_hat <- (trS - sum_spikes) / max(p - m_hat, 1)
#   } else {
#     sigma2_hat <- (trS - sum_spikes) / denom
#   }
#   sigma2_hat <- max(sigma2_hat, eps)

#   if (m_hat == 0) {
#     return(list(
#       U_r = matrix(0, p, 0),
#       d_r = numeric(0),
#       sigma2 = sigma2_hat,
#       r = 0L,
#       mu = mu,
#       scale = scale_vec,
#       n_eff = n_use,
#       gamma = y,
#       scale_mode = scale_mode
#     ))
#   }

#   # Debias spikes (Wang & Fan shrinkage used in SigClust-DE)
#   d_r <- pmax(lam_nz[seq_len(m_hat)] - sigma2_hat * (p / n_use), 0)
#   U_r <- sv$v[, seq_len(m_hat), drop = FALSE]

#   list(
#     U_r = U_r,
#     d_r = d_r,
#     sigma2 = sigma2_hat,
#     r = m_hat,
#     mu = mu,
#     scale = scale_vec,
#     n_eff = n_use,
#     gamma = y,
#     scale_mode = scale_mode
#   )
# }

# version 0.2.3
spiked_cov_est_whitened <- function(
  X,
  spatial_eig,                 # list with Us (n x n), Lambdas (length n)
  r_cap = 80,
  ridge = 1e-6,                # stabilizes Σ_s^{-1/2}; acts like nugget in Σ_s
  scale_mode = c("none", "zscore"),
  max_iter = 50,
  tol = 1e-6,
  eps = 1e-12,
  return_whitened = FALSE
) {
  X <- as.matrix(X)
  n <- nrow(X); p <- ncol(X)
  if (n < 2 || p < 1) stop("Bad X dimensions.")
  if (is.null(spatial_eig$Us) || is.null(spatial_eig$Lambdas)) {
    stop("spatial_eig must contain Us and Lambdas.")
  }
  if (nrow(spatial_eig$Us) != n || length(spatial_eig$Lambdas) != n) {
    stop("spatial_eig dimensions do not match nrow(X).")
  }

  scale_mode <- match.arg(scale_mode)

  # 1) mean (kept for simulation); center for covariance estimation
  mu <- colMeans(X)
  Xc <- sweep(X, 2, mu, "-")

  # Optional: column z-score inside estimator (correlation-space feature model)
  if (scale_mode == "zscore") {
    s <- apply(Xc, 2, sd)
    s[!is.finite(s) | s < eps] <- 1.0
    Xc <- sweep(Xc, 2, s, "/")
    scale_vec <- s
  } else {
    scale_vec <- rep(1.0, p)
  }

  # 2) whiten rows: Xw = Σ_s^{-1/2} Xc via eigendecomposition
  U <- spatial_eig$Us
  lam <- spatial_eig$Lambdas
  lam <- pmax(lam, 0)  # clip numeric negatives
  inv_sqrt <- 1 / sqrt(lam + ridge)

  # Xw = diag(inv_sqrt) %*% t(U) %*% Xc   (do efficiently without forming diag)
  Xrot <- t(U) %*% Xc                    # n x p
  Xw <- Xrot * inv_sqrt                  # row-wise scaling

  # 3) spiked covariance estimation on whitened Xw (iid-row approx)
  sv <- svd(Xw, nu = 0)                  # Xw = Ux D V^T, D decreasing
  lam_feat <- (sv$d^2) / n               # eigenvalues of (1/n) Xw^T Xw (decreasing)
  trS <- sum(lam_feat)
  gamma <- p / n

  sigma2 <- max(trS / p, eps)
  m <- 0L

  for (it in seq_len(max_iter)) {
    mp_edge <- sigma2 * (1 + sqrt(gamma))^2
    m_new <- sum(lam_feat >= mp_edge)
    m_new <- min(m_new, r_cap, length(lam_feat))

    sum_spikes <- if (m_new > 0) sum(lam_feat[seq_len(m_new)]) else 0
    denom <- p - m_new - (p * m_new) / n
    if (!is.finite(denom) || denom <= eps) denom <- max(p - m_new, 1)

    sigma2_new <- max((trS - sum_spikes) / denom, eps)

    # convergence
    if (m_new == m && abs(sigma2_new - sigma2) / max(sigma2, eps) < tol) {
      m <- m_new; sigma2 <- sigma2_new
      break
    }
    m <- m_new; sigma2 <- sigma2_new
  }

  if (m == 0L) {
    out <- list(
      U_r = matrix(0, p, 0),
      d_r = numeric(0),
      sigma2 = sigma2,
      r = 0L,
      mu = mu,
      scale = scale_vec,
      ridge = ridge,
      gamma = gamma
    )
    if (return_whitened) out$Xw <- Xw
    return(out)
  }

  # Preserve SigClust-DE's debiased total eigenvalue, then convert to excess variance.
  lambda_total <- pmax(
    lam_feat[seq_len(m)] - sigma2 * (p / n),
    0
  )
  d_r <- pmax(lambda_total - sigma2, 0)
  U_r <- sv$v[, seq_len(m), drop = FALSE]

  out <- list(
    U_r = U_r,
    d_r = d_r,
    sigma2 = sigma2,
    r = m,
    mu = mu,
    scale = scale_vec,
    ridge = ridge,
    gamma = gamma
  )
  if (return_whitened) out$Xw <- Xw
  out
}

spiked_cov_est_from_whitened <- function(
  Xw,
  mu,
  r_cap = 80,
  ridge = 1e-6,
  scale_mode = c("none", "zscore"),
  max_iter = 50,
  tol = 1e-6,
  eps = 1e-12,
  return_whitened = FALSE
) {
  Xw <- as.matrix(Xw)
  n <- nrow(Xw); p <- ncol(Xw)
  if (n < 2 || p < 1) stop("Bad whitened matrix dimensions.")
  if (length(mu) != p) stop("mu length must match ncol(Xw).")
  scale_mode <- match.arg(scale_mode)

  scale_vec <- rep(1.0, p)
  if (scale_mode == "zscore") {
    s <- apply(Xw, 2, sd)
    s[!is.finite(s) | s < eps] <- 1.0
    Xw <- sweep(Xw, 2, s, "/")
    scale_vec <- s
  }

  k_part <- as.integer(r_cap) + 10L
  if (.sigdots_fast() && k_part < 0.5 * min(n, p)) {
    # Only the top r_cap eigenvalues and vectors are ever used (m <= r_cap),
    # and the total variance is the squared Frobenius norm, so a partial SVD
    # of the top r_cap + 10 triplets gives the same estimate.
    sv <- irlba::irlba(Xw, nv = k_part, nu = k_part, tol = 1e-10, maxit = 2000L,
                       v = .irlba_start(p))
    lam_feat <- (sv$d^2) / n
    trS <- sum(Xw * Xw) / n
  } else {
    sv <- svd(Xw, nu = 0)
    lam_feat <- (sv$d^2) / n
    trS <- sum(lam_feat)
  }
  gamma <- p / n
  sigma2 <- max(trS / p, eps)
  m <- 0L

  for (it in seq_len(max_iter)) {
    mp_edge <- sigma2 * (1 + sqrt(gamma))^2
    m_new <- sum(lam_feat >= mp_edge)
    m_new <- min(m_new, r_cap, length(lam_feat))
    sum_spikes <- if (m_new > 0) sum(lam_feat[seq_len(m_new)]) else 0
    denom <- p - m_new - (p * m_new) / n
    if (!is.finite(denom) || denom <= eps) denom <- max(p - m_new, 1)
    sigma2_new <- max((trS - sum_spikes) / denom, eps)
    if (m_new == m && abs(sigma2_new - sigma2) / max(sigma2, eps) < tol) {
      m <- m_new; sigma2 <- sigma2_new
      break
    }
    m <- m_new; sigma2 <- sigma2_new
  }

  if (m == 0L) {
    out <- list(
      U_r = matrix(0, p, 0),
      d_r = numeric(0),
      sigma2 = sigma2,
      r = 0L,
      mu = mu,
      scale = scale_vec,
      ridge = ridge,
      gamma = gamma
    )
    if (return_whitened) out$Xw <- Xw
    return(out)
  }

  # Preserve SigClust-DE's debiased total eigenvalue, then convert to excess variance.
  lambda_total <- pmax(
    lam_feat[seq_len(m)] - sigma2 * (p / n),
    0
  )
  d_r <- pmax(lambda_total - sigma2, 0)
  U_r <- sv$v[, seq_len(m), drop = FALSE]
  out <- list(
    U_r = U_r,
    d_r = d_r,
    sigma2 = sigma2,
    r = m,
    mu = mu,
    scale = scale_vec,
    ridge = ridge,
    gamma = gamma
  )
  if (return_whitened) out$Xw <- Xw
  out
}


# -------------------------------
# Matrix-normal simulation (separable Σ_s ⊗ Σ_f with spiked Σ_f)
# -------------------------------
simulate_matrix_normal_spiked <- function(n, p, mu, Us, Lambdas, U_r, d_r, sigma2) {
  # Returns one n x p draw with mean mu (length p)
  # Decompose Σ_f = U_r diag(d_r) U_r^T + sigma2 I
  # Σ_s eigendecomp provided as Us, Lambdas
  
  # Robust diag construction: handle edge case where length(Lambdas)==1
  n_eig <- length(Lambdas)
  if (n_eig == 1) {
    A_s <- Us * sqrt(Lambdas)  # column vector scaling
  } else {
    A_s <- Us %*% (sqrt(Lambdas) * diag(n_eig))
  }
  
  # noise term
  W0 <- matrix(rnorm(n * p), n, p)
  X0 <- (A_s %*% W0) * sqrt(sigma2)
  
  # spike term
  if (length(d_r) > 0) {
    Wr <- matrix(rnorm(n * length(d_r)), n, length(d_r))
    # Robust diag for spike term
    if (length(d_r) == 1) {
      Xr <- (A_s %*% Wr) * sqrt(d_r) %*% t(U_r)
    } else {
      Xr <- (A_s %*% Wr) %*% (sqrt(d_r) * diag(length(d_r))) %*% t(U_r)
    }
  } else {
    Xr <- matrix(0, n, p)
  }
  M <- matrix(mu, n, p, byrow = TRUE)
  X <- M + X0 + Xr
  return(X)
}

simulate_matrix_normal_spiked_backend <- function(n, p, mu, spatial_backend,
                                                  U_r, d_r, sigma2) {
  if (n != spatial_backend$n) stop("n does not match spatial backend.")
  W0 <- matrix(rnorm(n * p), n, p)
  X0 <- spatial_correlate(spatial_backend, W0) * sqrt(sigma2)

  if (length(d_r) > 0) {
    Wr <- matrix(rnorm(n * length(d_r)), n, length(d_r))
    spatial_spikes <- spatial_correlate(spatial_backend, Wr)
    spatial_spikes <- sweep(
      spatial_spikes,
      MARGIN = 2L,
      STATS = sqrt(d_r),
      FUN = "*"
    )
    Xr <- spatial_spikes %*% t(U_r)
  } else {
    Xr <- matrix(0, n, p)
  }
  M <- matrix(mu, n, p, byrow = TRUE)
  M + X0 + Xr
}

# -------------------------------
# Clustering pipeline (+ CI) used in MC loop
# -------------------------------
run_pipeline_and_CI <- function(X, pipeline = list(
  pca_dims = 30,
  cluster_method = c("kmeans", "louvain"),
  k = 2,
  knn_k = 30,
  seed = NULL  # NULL means use current RNG state (for MC replicates)
)) {
  cm <- match.arg(pipeline$cluster_method, c("kmeans", "louvain"))
  d <- if (is.null(pipeline$pca_dims)) min(30, ncol(X), nrow(X)-1) else pipeline$pca_dims
  # PCA on X
  Z <- pca_embed(X, dims_use = d, center = TRUE, scale. = FALSE)
  if (cm == "kmeans") {
    labs <- cluster_kmeans_on_pca(Z, k = pipeline$k %||% 2, nstart = 10, seed = pipeline$seed)
  } else {
    labs <- cluster_louvain_on_knn(Z, k = pipeline$knn_k %||% 30, seed = pipeline$seed)
  }
  CI <- cluster_index(Z, labs)
  return(list(labels = labs, CI = CI, Z = Z))
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

# -------------------------------
# Spatial SigClust v0.2 p-value
# -------------------------------
spa_sigclust_pval <- function(
  X, coords,
  pipeline = list(pca_dims = 30, cluster_method = "kmeans", k = 2, knn_k = 30, seed = 1),
  B = 200,
  kernel = c("matern32", "rbf"),
  ell = NULL,
  auto_select_ell = FALSE,
  r_cap = 80,
  verbose = TRUE,
  # ORACLE MODE: Provide true covariances for simulation (for testing calibration)
  # Can provide BOTH, ONE, or NEITHER for diagnostic purposes
  oracle_spatial_cov = NULL,   # List with Us, Lambdas from true Sigma_s
  oracle_feature_cov = NULL    # List with U_r, d_r, sigma2, mu from true Sigma_f
) {
  # X: n x p (scaled HVG matrix recommended)
  # auto_select_ell: if TRUE and ell=NULL, selects ell via Moran's I matching
  # oracle_*_cov: if provided, use these instead of estimating (for oracle/calibration tests)
  
  X <- as.matrix(X)
  coords <- as.matrix(coords)
  n <- nrow(X); p <- ncol(X)
  if (nrow(coords) != n) stop("coords and X must have the same number of rows.")
  
  oracle_mode <- !is.null(oracle_spatial_cov) || !is.null(oracle_feature_cov)
  # More specific labels for diagnostic purposes
  if (!is.null(oracle_spatial_cov) && !is.null(oracle_feature_cov)) {
    mode_label <- "[spaSigClust-ORACLE-BOTH]"
  } else if (!is.null(oracle_spatial_cov)) {
    mode_label <- "[spaSigClust-ORACLE-SPATIAL]"
  } else if (!is.null(oracle_feature_cov)) {
    mode_label <- "[spaSigClust-ORACLE-FEATURE]"
  } else {
    mode_label <- "[spaSigClust]"
  }
  
  if (verbose) cat(sprintf("%s n=%d, p=%d, B=%d\n", mode_label, n, p, B))

  # Observed pipeline & CI
  obs <- run_pipeline_and_CI(X, pipeline = pipeline)
  CI_obs <- obs$CI
  if (verbose) cat(sprintf("%s Observed CI = %.4f\n", mode_label, CI_obs))

  # STEP 1: Fit Σ_s (spatial) FIRST - needed to compute n_eff
  if (!is.null(oracle_spatial_cov)) {
    # ORACLE MODE: Use true spatial covariance
    es <- oracle_spatial_cov
    if (verbose) cat(sprintf("%s Using ORACLE spatial cov: kernel=%s, ell=%.4f\n", 
                            mode_label, es$kernel, es$ell))
  } else {
    # REGULAR MODE: Estimate from data
    ell_selection <- NULL
    if (is.null(ell) && auto_select_ell) {
      if (verbose) cat(sprintf("%s Auto-selecting length-scale via Moran's I...\n", mode_label))
      ell_selection <- select_lengthscale_by_morans_i(X, coords, kernel = match.arg(kernel), 
                                                       verbose = verbose)
      ell <- ell_selection$ell
    }
    
    es <- eigen_spatial_kernel(coords, kernel = match.arg(kernel), ell = ell)
    if (verbose) cat(sprintf("%s Spatial kernel = %s, ell = %.4f\n", 
                            mode_label, es$kernel, es$ell))
  }
  
  # STEP 2: Compute n_eff from spatial covariance to account for correlation
#   n_eff <- compute_neff_from_spatial(spatial_eig = es)
#   if (verbose) cat(sprintf("%s Effective sample size: n_eff = %.2f (n = %d)\n", 
#                           mode_label, n_eff, n))

  # STEP 3: Fit Σ_f (feature) using n_eff OR use oracle
  if (!is.null(oracle_feature_cov)) {
    # ORACLE MODE: Use true feature covariance
    fc <- oracle_feature_cov
    if (verbose) cat(sprintf("%s Using ORACLE feature cov: r=%d, sigma2=%.4f\n", 
                            mode_label, length(fc$d_r), fc$sigma2))
  } else {
    # REGULAR MODE: Estimate from data with n_eff correction
    fc <- spiked_cov_est_whitened(X, spatial_eig = es, r_cap = r_cap, ridge = 1e-6, scale_mode = "none")
    # fc <- spiked_cov_est(X, r_cap = r_cap, n_eff = n_eff, scale_mode = "none")
    if (verbose) cat(sprintf("%s Feature spikes r=%d, sigma2=%.4f\n", 
                            mode_label, fc$r, fc$sigma2))
  }

  mu <- fc$mu   # instead of mu <- colMeans(X)

  # Monte-Carlo loop
  # CRITICAL: Do NOT set.seed() here or inside the loop!
  # Let the RNG state evolve naturally across iterations.
  # Callers should set.seed() ONCE before calling this function if reproducibility is needed.
  count <- 0L
  CI_vals <- numeric(B)
  
  # Create pipeline config for null replicates (no seed to let RNG evolve)
  pipeline_null <- pipeline
  pipeline_null$seed <- NULL
  
  for (b in seq_len(B)) {
    Xb <- simulate_matrix_normal_spiked(
      n = n, p = p, mu = mu,
      Us = es$Us, Lambdas = es$Lambdas,
      U_r = fc$U_r, d_r = fc$d_r, sigma2 = fc$sigma2
    )
    res_b <- run_pipeline_and_CI(Xb, pipeline = pipeline_null)
    CI_vals[b] <- res_b$CI
    if (CI_vals[b] <= CI_obs) count <- count + 1L
    if (verbose && (b %% max(1, floor(B/10)) == 0)) {
      cat(sprintf("  %s %d/%d MC done...\n", mode_label, b, B))
    }
  }
  pval <- (1 + count) / (1 + B)
  if (verbose) cat(sprintf("%s p-value = %.4g (count=%d)\n", mode_label, pval, count))

  return(list(pval = pval, CI_obs = CI_obs, CI_null = CI_vals,
              pipeline = pipeline,
              feature_cov = fc, spatial_kernel = es,
              ell_selection = if (oracle_mode) NULL else ell_selection,
              oracle_mode = oracle_mode))
}
