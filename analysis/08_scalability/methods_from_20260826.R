# HC-Wald, scSHC and ARI helpers, as in the Fig. 2 simulation script
# analysis/01_simulations/20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_p2000_wBaselineandWald.R.
# run_scshc_on_counts also takes `parallel` and `cores`; the defaults are that script's values.

have_scshc <- requireNamespace("scSHC", quietly = TRUE)

adjusted_rand_index <- function(labels_true, labels_pred) {
  labels_true <- as.integer(factor(labels_true))
  labels_pred <- as.integer(factor(labels_pred))
  tab <- table(labels_true, labels_pred)
  n   <- sum(tab)
  if (n <= 1) return(1)
  sc2 <- function(x) sum(x * (x - 1) / 2)
  nij <- sc2(as.vector(tab)); ai <- sc2(rowSums(tab)); bj <- sc2(colSums(tab))
  tp <- n * (n - 1) / 2; ex <- ai * bj / tp
  denom <- 0.5 * (ai + bj) - ex
  if (denom == 0) return(0)
  (nij - ex) / denom
}

prepare_scshc_counts <- function(C_raw) {
  mat <- t(C_raw)
  rownames(mat) <- paste0("Gene", seq_len(nrow(mat)))
  colnames(mat) <- paste0("Spot", seq_len(ncol(mat)))
  mat
}

parse_scshc_node_pval <- function(node) {
  if (is.null(node)) return(NA_real_)
  m <- regmatches(node$name, regexpr("[0-9]+\\.?[0-9]*$", node$name))
  if (length(m) == 0L) return(NA_real_)
  val <- suppressWarnings(as.numeric(m))
  if (is.na(val)) NA_real_ else val
}

run_scshc_on_counts <- function(C_raw, bs_labels_char, alpha, num_pcs,
                                parallel = FALSE, cores = 1L) {
  n <- length(bs_labels_char)
  na_out <- list(certified = rep(NA_character_, n), root_p = NA_real_, tree = NULL)
  if (!have_scshc) return(na_out)
  data_mat  <- prepare_scshc_counts(C_raw)
  all_genes <- rownames(data_mat)
  result <- tryCatch(
    scSHC::testClusters(
      data = data_mat, cluster_ids = bs_labels_char,
      var.genes = all_genes, alpha = alpha,
      num_PCs = min(num_pcs, min(nrow(data_mat), ncol(data_mat)) - 1L),
      num_features = length(all_genes), parallel = parallel, cores = cores),
    error = function(e) { message("  [scSHC] error: ", conditionMessage(e)); NULL })
  if (is.null(result)) return(na_out)
  certified <- if (is.character(result[[1]]) && length(result[[1]]) == n)
    result[[1]] else rep(NA_character_, n)
  list(certified = certified, root_p = parse_scshc_node_pval(result[[2]]),
       tree = result[[2]])
}

build_certified_labels <- function(n, certified_regions) {
  out <- integer(n)
  for (i in seq_along(certified_regions))
    out[certified_regions[[i]]$spot_indices] <- i
  out
}

wald_node_pvalue <- function(Z_left, Z_right) {
  n_L <- nrow(Z_left);  n_R <- nrow(Z_right)
  d   <- ncol(Z_left)
  if (n_L < 2L || n_R < 2L || (n_L + n_R) <= d + 1L) return(NA_real_)
  bar_L <- colMeans(Z_left);  bar_R <- colMeans(Z_right)
  delta_hat <- bar_L - bar_R
  res_L <- sweep(Z_left,  2, bar_L)
  res_R <- sweep(Z_right, 2, bar_R)
  S_p <- (crossprod(res_L) + crossprod(res_R)) / (n_L + n_R - 2)
  V <- (1 / n_L + 1 / n_R) * S_p
  V_inv <- tryCatch(solve(V), error = function(e) NULL)
  if (is.null(V_inv)) return(NA_real_)
  W <- as.numeric(t(delta_hat) %*% V_inv %*% delta_hat)
  stats::pchisq(W, df = d, lower.tail = FALSE)
}

run_wald_on_tree <- function(X, observed_tree, alpha, d_pca, n_total) {
  nt       <- observed_tree$node_table
  node_ids <- nt$node_id

  # PCA on full data once
  pc <- stats::prcomp(X, center = TRUE, scale. = FALSE,
                       rank. = min(d_pca, ncol(X), nrow(X) - 1L))
  Z_all <- pc$x  # n x d

  wald_rows <- vector("list", nrow(nt))
  sig_map   <- rep(FALSE, max(node_ids))
  p_map     <- rep(NA_real_, max(node_ids))
  tested_map <- rep(FALSE, max(node_ids))

  # Top-down BFS
  queue <- observed_tree$root_id
  while (length(queue) > 0L) {
    nid <- queue[1L]; queue <- queue[-1L]
    row <- nt[nt$node_id == nid, , drop = FALSE]

    if (isTRUE(row$is_leaf)) {
      wald_rows[[which(node_ids == nid)]] <- data.frame(
        node_id = nid, wald_p = NA_real_, alpha_star = NA_real_,
        tested = FALSE, significant = FALSE, stringsAsFactors = FALSE)
      next
    }

    lid <- row$left_child_id;  rid <- row$right_child_id
    spots_L <- observed_tree$spot_indices[[lid]]
    spots_R <- observed_tree$spot_indices[[rid]]

    n_v <- length(spots_L) + length(spots_R)
    alpha_star <- alpha * (n_v - 1) / (n_total - 1)

    wp <- wald_node_pvalue(Z_all[spots_L, , drop = FALSE],
                           Z_all[spots_R, , drop = FALSE])
    is_sig <- !is.na(wp) && wp <= alpha_star

    p_map[nid]      <- wp
    tested_map[nid]  <- TRUE
    sig_map[nid]     <- is_sig

    wald_rows[[which(node_ids == nid)]] <- data.frame(
      node_id = nid, wald_p = wp, alpha_star = alpha_star,
      tested = TRUE, significant = is_sig, stringsAsFactors = FALSE)

    if (is_sig) { queue <- c(queue, lid, rid) }
  }

  for (i in seq_along(node_ids)) {
    if (is.null(wald_rows[[i]])) {
      wald_rows[[i]] <- data.frame(
        node_id = node_ids[i], wald_p = NA_real_, alpha_star = NA_real_,
        tested = FALSE, significant = FALSE, stringsAsFactors = FALSE)
    }
  }

  wald_table <- do.call(rbind, wald_rows)

  # Build certified regions from leaves of the pruned subtree
  certified <- build_wald_certified(observed_tree, sig_map, n_total)
  list(node_table = wald_table, certified = certified,
       root_p = p_map[observed_tree$root_id])
}

build_wald_certified <- function(observed_tree, sig_map, n) {
  nt <- observed_tree$node_table
  out <- integer(n)
  cluster_id <- 0L
  queue <- observed_tree$root_id
  while (length(queue) > 0L) {
    nid <- queue[1L]; queue <- queue[-1L]
    row <- nt[nt$node_id == nid, , drop = FALSE]
    if (isTRUE(row$is_leaf) || !isTRUE(sig_map[nid])) {
      cluster_id <- cluster_id + 1L
      spots <- observed_tree$spot_indices[[nid]]
      out[spots] <- cluster_id
    } else {
      queue <- c(queue, row$left_child_id, row$right_child_id)
    }
  }
  out
}
