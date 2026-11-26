# spaSigClust v0.2.4HC -- Clustering Utilities
# Thin adapters for deterministic clustering calls on spot-level matrices.
# Supported backends: "bayesspace", "kmeans" (more can be added).

suppressPackageStartupMessages({
  require(stats)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# Build a minimal SCE object with coordinate metadata and PCA embedding.
make_sce_for_bayesspace <- function(X, coords, pca_dims = 15L) {
  if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    stop("SingleCellExperiment is required for BayesSpace integration.")
  }
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("SummarizedExperiment is required for BayesSpace integration.")
  }
  X <- as.matrix(X)
  coords <- as.matrix(coords)
  n <- nrow(X)
  p <- ncol(X)
  if (n < 2L || p < 2L) stop("X must have at least 2 spots and 2 features.")
  if (nrow(coords) != n) stop("coords and X must have matching number of rows.")

  gene_names <- paste0("feature_", seq_len(p))
  spot_names <- paste0("spot_", seq_len(n))
  d <- min(as.integer(pca_dims), p, n - 1L)
  if (d < 1L) stop("Invalid PCA dimension.")

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(logcounts = t(X))
  )
  rownames(sce) <- gene_names
  colnames(sce) <- spot_names

  cd <- SummarizedExperiment::colData(sce)
  cd$row       <- as.numeric(coords[, 1])
  cd$col       <- as.numeric(coords[, 2])
  cd$imagerow  <- as.numeric(coords[, 1])
  cd$imagecol  <- as.numeric(coords[, 2])
  cd$array_row <- as.numeric(coords[, 1])
  cd$array_col <- as.numeric(coords[, 2])
  SummarizedExperiment::colData(sce) <- cd

  pr <- stats::prcomp(X, center = TRUE, scale. = FALSE)
  pca_mat <- pr$x[, seq_len(d), drop = FALSE]
  SingleCellExperiment::reducedDim(sce, "PCA") <- pca_mat
  attr(sce, "pca_dims") <- d
  sce
}

# Internal deterministic fallback if BayesSpace is unavailable or fails.
.fallback_kmeans_labels <- function(X, q, pca_dims, seed) {
  d <- min(as.integer(pca_dims), ncol(X), nrow(X) - 1L)
  Z <- stats::prcomp(X, center = TRUE, scale. = FALSE)$x[, seq_len(d), drop = FALSE]
  if (!is.null(seed)) set.seed(seed)
  km <- stats::kmeans(Z, centers = as.integer(q), nstart = 10, iter.max = 100)
  as.integer(km$cluster)
}

# Run BayesSpace with fixed q and deterministic seed behavior.
# Strict-by-default: fallback is opt-in via allow_fallback=TRUE.
# Returns stable integer labels with optional diagnostics.
run_bayesspace_labels <- function(
  X,
  coords,
  q,
  seed = 1L,
  pca_dims = 15L,
  bayesspace_args = list(),
  allow_fallback = FALSE
) {
  if (q < 2L) stop("BayesSpace target q must be >= 2.")

  have_bs <- requireNamespace("BayesSpace", quietly = TRUE)
  have_sce <- requireNamespace("SingleCellExperiment", quietly = TRUE)

  if (!have_bs || !have_sce) {
    if (!allow_fallback) {
      stop("BayesSpace and SingleCellExperiment are required (or set allow_fallback=TRUE).")
    }
    labs <- .fallback_kmeans_labels(X = X, q = q, pca_dims = pca_dims, seed = seed)
    return(list(
      labels = labs,
      method = "kmeans_fallback",
      diagnostics = list(reason = "missing_bayesspace_or_sce")
    ))
  }

  sce <- make_sce_for_bayesspace(X = X, coords = coords, pca_dims = pca_dims)
  d <- attr(sce, "pca_dims")

  args <- bayesspace_args
  platform <- args$platform %||% "Visium"
  init_method <- args$init.method %||% "mclust"
  model <- args$model %||% "t"
  nrep <- args$nrep %||% 5000L
  burn_in <- args$burn.in %||% 100L
  gamma <- args$gamma %||% 3
  save_chain <- isTRUE(args$save.chain)

  if (!is.null(seed)) set.seed(seed)
  out <- tryCatch(
    {
      BayesSpace::spatialCluster(
        sce,
        q = as.integer(q),
        d = as.integer(d),
        platform = platform,
        init.method = init_method,
        model = model,
        nrep = as.integer(nrep),
        burn.in = as.integer(burn_in),
        gamma = gamma,
        save.chain = save_chain
      )
    },
    error = function(e) e
  )

  if (inherits(out, "error")) {
    if (!allow_fallback) {
      stop(sprintf("BayesSpace::spatialCluster failed: %s", out$message))
    }
    labs <- .fallback_kmeans_labels(X = X, q = q, pca_dims = pca_dims, seed = seed)
    return(list(
      labels = labs,
      method = "kmeans_fallback",
      diagnostics = list(reason = "bayesspace_failure", message = out$message)
    ))
  }

  if (is.null(SummarizedExperiment::colData(out)$spatial.cluster)) {
    stop("BayesSpace output did not contain `spatial.cluster` labels.")
  }

  list(
    labels = as.integer(SummarizedExperiment::colData(out)$spatial.cluster),
    method = "bayesspace",
    diagnostics = list(
      platform = platform,
      init_method = init_method,
      model = model
    )
  )
}

# ============================================================
# BANKSY clustering backend
# ============================================================
run_banksy_labels <- function(
  X,
  coords,
  q,
  seed = 1L,
  pca_dims = 15L,
  banksy_args = list(),
  allow_fallback = FALSE
) {
  if (q < 2L) stop("BANKSY target q must be >= 2.")

  have_banksy <- requireNamespace("Banksy", quietly = TRUE)
  have_sce <- requireNamespace("SingleCellExperiment", quietly = TRUE)

  if (!have_banksy || !have_sce) {
    if (!allow_fallback) {
      stop("Banksy and SingleCellExperiment are required (or set allow_fallback=TRUE).")
    }
    message("  [Banksy] Package not available. Falling back to kmeans on PCA.")
    labs <- .fallback_kmeans_labels(X = X, q = q, pca_dims = pca_dims, seed = seed)
    return(list(labels = labs, method = "kmeans_fallback",
                diagnostics = list(reason = "missing_banksy_or_sce")))
  }

  lambda   <- banksy_args$lambda   %||% 0.2
  k_geom   <- banksy_args$k_geom   %||% 15L
  use_agf  <- isTRUE(banksy_args$use_agf)
  npcs     <- as.integer(banksy_args$npcs %||% min(pca_dims, 20L))

  X <- as.matrix(X)
  coords <- as.matrix(coords)
  n <- nrow(X); p <- ncol(X)
  spot_names <- paste0("spot_", seq_len(n))
  gene_names <- if (!is.null(colnames(X))) colnames(X) else paste0("feature_", seq_len(p))
  rownames(X) <- spot_names

  se <- SingleCellExperiment::SingleCellExperiment(
    assays = list(normcounts = t(X))
  )
  colnames(se) <- spot_names
  rownames(se) <- gene_names
  cd <- SummarizedExperiment::colData(se)
  cd$x <- as.numeric(coords[, 1])
  cd$y <- as.numeric(coords[, 2])
  SummarizedExperiment::colData(se) <- cd

  out <- tryCatch({
    se <- Banksy::computeBanksy(se, assay_name = "normcounts",
                                 coord_names = c("x", "y"),
                                 k_geom = as.integer(k_geom),
                                 compute_agf = use_agf, verbose = FALSE)
    se <- Banksy::runBanksyPCA(se, use_agf = use_agf, lambda = lambda,
                                npcs = npcs, assay_name = "normcounts",
                                seed = seed)
    se <- Banksy::clusterBanksy(se, use_agf = use_agf, lambda = lambda,
                                 use_pcs = TRUE, npcs = npcs,
                                 assay_name = "normcounts",
                                 algo = "kmeans",
                                 kmeans.centers = as.integer(q),
                                 seed = seed)
    cnames <- grep("^clust_", colnames(SummarizedExperiment::colData(se)), value = TRUE)
    if (length(cnames) == 0L) stop("No cluster column found in BANKSY output.")
    as.integer(SummarizedExperiment::colData(se)[[cnames[1]]])
  }, error = function(e) e)

  if (inherits(out, "error")) {
    message(sprintf("  [Banksy] clusterBanksy failed: %s", out$message))
    if (!allow_fallback) {
      stop(sprintf("Banksy clustering failed: %s", out$message))
    }
    message("  [Banksy] Falling back to kmeans on PCA.")
    labs <- .fallback_kmeans_labels(X = X, q = q, pca_dims = pca_dims, seed = seed)
    return(list(labels = labs, method = "kmeans_fallback",
                diagnostics = list(reason = "banksy_failure", message = out$message)))
  }

  list(
    labels = out,
    method = "banksy",
    diagnostics = list(lambda = lambda, k_geom = k_geom,
                       use_agf = use_agf, npcs = npcs)
  )
}

# ============================================================
# Unified clustering dispatcher
# ============================================================
# cluster_method: "bayesspace" (default), "kmeans", or "banksy".
# Returns list(labels, method, diagnostics) regardless of backend.
run_clustering <- function(
  X,
  coords,
  q,
  cluster_method = "bayesspace",
  seed = 1L,
  pca_dims = 15L,
  bayesspace_args = list(),
  allow_fallback = FALSE
) {
  cluster_method <- match.arg(cluster_method, choices = c("bayesspace", "kmeans", "banksy"))

  if (cluster_method == "kmeans") {
    labs <- .fallback_kmeans_labels(X = X, q = q, pca_dims = pca_dims, seed = seed)
    return(list(
      labels = labs,
      method = "kmeans",
      diagnostics = list(nstart = 10L, pca_dims = pca_dims)
    ))
  }

  if (cluster_method == "banksy") {
    return(run_banksy_labels(
      X = X, coords = coords, q = q, seed = seed,
      pca_dims = pca_dims,
      banksy_args = bayesspace_args,
      allow_fallback = allow_fallback
    ))
  }

  run_bayesspace_labels(
    X = X, coords = coords, q = q, seed = seed,
    pca_dims = pca_dims, bayesspace_args = bayesspace_args,
    allow_fallback = allow_fallback
  )
}
