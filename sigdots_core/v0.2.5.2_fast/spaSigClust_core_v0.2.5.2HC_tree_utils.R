# spaSigClust v0.2.5.2HC -- Tree Utilities (label-level)
# Multi-cluster SHC-style utilities:
# kNN spot graph, retained-component label adjacency, label-level constrained HC,
# and tree bookkeeping helpers.

suppressPackageStartupMessages({
  require(stats)
  require(Matrix)
  require(RANN)
  require(igraph)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# Build an undirected symmetric kNN graph on spatial coordinates.
build_knn_graph <- function(coords, k_nn = 6L) {
  coords <- as.matrix(coords)
  n <- nrow(coords)
  if (n < 2L) stop("Need at least 2 spots to build a kNN graph.")
  if (ncol(coords) < 2L) stop("coords must have at least 2 columns.")
  k_eff <- min(as.integer(k_nn), n - 1L)
  if (k_eff < 1L) stop("k_nn must be >= 1.")

  nn <- RANN::nn2(coords, k = k_eff + 1L)
  idx <- nn$nn.idx[, -1, drop = FALSE]
  i <- rep(seq_len(n), each = k_eff)
  j <- as.vector(t(idx))
  adj <- Matrix::sparseMatrix(i = i, j = j, x = 1L, dims = c(n, n))
  adj <- (adj + Matrix::t(adj)) > 0
  Matrix::diag(adj) <- FALSE

  g <- igraph::graph_from_adjacency_matrix(adj, mode = "undirected", diag = FALSE)
  list(adj = adj, graph = g, n = n, k_nn = k_eff)
}

# Build an induced subgraph object from selected global spot indices.
subset_spot_graph <- function(spot_graph, spot_indices) {
  idx <- sort(unique(as.integer(spot_indices)))
  if (length(idx) < 2L) stop("subset_spot_graph requires at least 2 spots.")
  adj_sub <- spot_graph$adj[idx, idx, drop = FALSE]
  g_sub <- igraph::graph_from_adjacency_matrix(adj_sub, mode = "undirected", diag = FALSE)
  list(
    adj = adj_sub,
    graph = g_sub,
    spot_indices_global = idx
  )
}

# Connected components per BayesSpace label and retained-component filtering.
split_labels_into_cc <- function(labels, spot_graph, n_comp_min = 0.05) {
  labels <- as.integer(labels)
  n <- length(labels)
  if (is.null(spot_graph$adj)) stop("spot_graph must contain sparse adjacency matrix `adj`.")
  if (n != nrow(spot_graph$adj)) stop("labels length must match spot graph size.")
  if (!is.finite(n_comp_min) || n_comp_min <= 0 || n_comp_min > 1) {
    stop("n_comp_min must be in (0, 1].")
  }

  label_values <- sort(unique(labels))
  component_members <- list()
  retained_members_by_label <- setNames(vector("list", length(label_values)), as.character(label_values))
  retained_spot_mask <- rep(FALSE, n)
  rows <- list()
  cc_global_id <- 0L

  for (lab in label_values) {
    lab_idx <- which(labels == lab)
    n_lab <- length(lab_idx)
    if (n_lab == 0L) next

    if (n_lab == 1L) {
      comp <- 1L
      cc_global_id <- cc_global_id + 1L
      comp_size <- 1L
      prop <- 1
      retained <- prop >= n_comp_min
      component_members[[cc_global_id]] <- lab_idx
      rows[[length(rows) + 1L]] <- data.frame(
        label = lab,
        cc_id_within_label = comp,
        cc_global_id = cc_global_id,
        size = comp_size,
        prop_within_label = prop,
        retained = retained,
        stringsAsFactors = FALSE
      )
      if (retained) {
        retained_members_by_label[[as.character(lab)]] <- list(lab_idx)
        retained_spot_mask[lab_idx] <- TRUE
      }
      next
    }

    adj_sub <- spot_graph$adj[lab_idx, lab_idx, drop = FALSE]
    g_sub <- igraph::graph_from_adjacency_matrix(adj_sub, mode = "undirected", diag = FALSE)
    comp_membership <- igraph::components(g_sub)$membership
    cc_ids <- sort(unique(comp_membership))
    retained_list <- list()

    for (cc in cc_ids) {
      local_idx <- which(comp_membership == cc)
      global_idx <- lab_idx[local_idx]
      comp_size <- length(global_idx)
      prop <- comp_size / n_lab
      retained <- prop >= n_comp_min
      cc_global_id <- cc_global_id + 1L

      component_members[[cc_global_id]] <- global_idx
      rows[[length(rows) + 1L]] <- data.frame(
        label = lab,
        cc_id_within_label = as.integer(cc),
        cc_global_id = cc_global_id,
        size = comp_size,
        prop_within_label = prop,
        retained = retained,
        stringsAsFactors = FALSE
      )
      if (retained) {
        retained_list[[length(retained_list) + 1L]] <- global_idx
        retained_spot_mask[global_idx] <- TRUE
      }
    }
    retained_members_by_label[[as.character(lab)]] <- retained_list
  }

  component_table <- if (length(rows) > 0L) do.call(rbind, rows) else data.frame()
  if (nrow(component_table) > 0L) {
    component_table$label <- as.integer(component_table$label)
    component_table$cc_id_within_label <- as.integer(component_table$cc_id_within_label)
    component_table$cc_global_id <- as.integer(component_table$cc_global_id)
    component_table$size <- as.integer(component_table$size)
    component_table$prop_within_label <- as.numeric(component_table$prop_within_label)
    component_table$retained <- as.logical(component_table$retained)
  }

  list(
    label_values = label_values,
    component_table = component_table,
    component_members = component_members,
    retained_members_by_label = retained_members_by_label,
    retained_spot_mask = retained_spot_mask
  )
}

# Label-wise spot membership using BayesSpace labels as leaves.
build_label_membership <- function(labels, K_expected = NULL) {
  labels <- as.integer(labels)
  label_values <- sort(unique(labels))
  if (!is.null(K_expected)) {
    exp_vals <- seq_len(as.integer(K_expected))
    if (length(label_values) != length(exp_vals) || any(label_values != exp_vals)) {
      stop(
        sprintf(
          "BayesSpace labels must be exactly 1..K_expected (expected %d labels; got: %s).",
          as.integer(K_expected),
          paste(label_values, collapse = ",")
        )
      )
    }
  }

  members <- lapply(label_values, function(lab) which(labels == lab))
  names(members) <- as.character(label_values)
  list(label_values = label_values, label_members = members)
}

# Build label-label adjacency using retained components.
build_label_adjacency_from_retained <- function(labels, spot_graph, cc_info) {
  labels <- as.integer(labels)
  label_values <- cc_info$label_values
  K <- length(label_values)
  label_to_pos <- setNames(seq_len(K), as.character(label_values))
  retained_mask <- cc_info$retained_spot_mask

  if (!any(retained_mask)) {
    return(Matrix::Matrix(FALSE, K, K, sparse = TRUE))
  }

  e <- Matrix::summary(Matrix::triu(spot_graph$adj, k = 1))
  keep <- retained_mask[e$i] & retained_mask[e$j] & (labels[e$i] != labels[e$j])
  if (!any(keep)) {
    return(Matrix::Matrix(FALSE, K, K, sparse = TRUE))
  }

  li <- label_to_pos[as.character(labels[e$i[keep]])]
  lj <- label_to_pos[as.character(labels[e$j[keep]])]
  adj <- Matrix::sparseMatrix(i = li, j = lj, x = 1L, dims = c(K, K))
  adj <- (adj + Matrix::t(adj)) > 0
  Matrix::diag(adj) <- FALSE
  adj
}

# Build label-label adjacency from every cross-label spatial contact, without
# applying the connected-component size filter.
build_label_adjacency_unfiltered <- function(
  labels,
  spot_graph,
  label_values = sort(unique(as.integer(labels)))
) {
  labels <- as.integer(labels)
  label_values <- as.integer(label_values)
  K <- length(label_values)
  if (length(labels) != nrow(spot_graph$adj)) {
    stop("labels length must match spot graph size.")
  }
  label_to_pos <- setNames(seq_len(K), as.character(label_values))
  e <- Matrix::summary(Matrix::triu(spot_graph$adj, k = 1))
  keep <- labels[e$i] != labels[e$j]
  if (!any(keep)) {
    return(Matrix::Matrix(FALSE, K, K, sparse = TRUE))
  }

  li <- label_to_pos[as.character(labels[e$i[keep]])]
  lj <- label_to_pos[as.character(labels[e$j[keep]])]
  if (anyNA(li) || anyNA(lj)) {
    stop("Encountered labels outside label_values while building adjacency.")
  }
  adj <- Matrix::sparseMatrix(i = li, j = lj, x = 1L, dims = c(K, K))
  adj <- (adj + Matrix::t(adj)) > 0
  Matrix::diag(adj) <- FALSE
  adj
}

is_label_adjacency_connected <- function(label_adjacency) {
  K <- nrow(label_adjacency)
  if (K != ncol(label_adjacency)) {
    stop("label_adjacency must be square.")
  }
  if (K <= 1L) return(TRUE)
  graph <- igraph::graph_from_adjacency_matrix(
    label_adjacency,
    mode = "undirected",
    diag = FALSE
  )
  igraph::is_connected(graph)
}

.label_adjacency_edge_count <- function(label_adjacency) {
  as.integer(sum(label_adjacency != 0) / 2)
}

# Compute group centroids in node-level PCA space (frozen representation).
compute_region_centroids_pca <- function(X, region_members, pca_dims = 30L) {
  X <- as.matrix(X)
  if (nrow(X) < 2L) stop("Need at least 2 rows in X.")
  d <- min(as.integer(pca_dims), ncol(X), nrow(X) - 1L)
  if (d < 1L) stop("Invalid PCA dimension; check node size and pca_dims.")

  fast <- isTRUE(getOption("sigdots.fast", FALSE))
  if (fast && d < 0.5 * min(dim(X))) {
    # Fast path: truncated PCA (top d components only). Scores match prcomp's
    # up to sign, which does not change centroid distances or Ward merges.
    # Deterministic start vector: no draws from the global RNG stream.
    v0 <- cos(seq_len(ncol(X)) * 0.7071) + 0.1
    # prcomp_irlba warns that `tol` goes to irlba (intended); muffle only that.
    pr <- withCallingHandlers(
      irlba::prcomp_irlba(X, n = d, center = TRUE, scale. = FALSE,
                          tol = 1e-10, maxit = 2000L, v = v0 / sqrt(sum(v0^2))),
      warning = function(w) {
        if (grepl("truncation argument", conditionMessage(w))) invokeRestart("muffleWarning")
      }
    )
  } else {
    pr <- stats::prcomp(X, center = TRUE, scale. = FALSE, rank. = d)
  }
  Z <- pr$x[, seq_len(d), drop = FALSE]

  R <- length(region_members)
  cent <- matrix(NA_real_, nrow = R, ncol = d)
  for (r in seq_len(R)) {
    idx <- region_members[[r]]
    cent[r, ] <- colMeans(Z[idx, , drop = FALSE])
  }
  rownames(cent) <- paste0("region_", seq_len(R))

  list(centroids = cent, Z = Z, pca = pr)
}

# Internal helper: compute constrained Ward merge score between two groups.
.ward_delta <- function(size_a, size_b, centroid_a, centroid_b) {
  size_a <- as.numeric(size_a)
  size_b <- as.numeric(size_b)
  w <- (size_a * size_b) / (size_a + size_b)
  d2 <- sum((centroid_a - centroid_b)^2)
  w * d2
}

# Build a contiguous binary tree from initial groups and adjacency.
adjacency_constrained_ward_tree <- function(region_members, region_adj, region_centroids, leaf_values = NULL) {
  R <- length(region_members)
  if (R < 2L) stop("Need at least two leaves to build a binary tree.")
  if (nrow(region_adj) != R || ncol(region_adj) != R) stop("region_adj shape mismatch.")
  if (nrow(region_centroids) != R) stop("region_centroids row count must equal number of groups.")

  max_nodes <- 2L * R - 1L
  members <- vector("list", max_nodes)
  sizes <- integer(max_nodes)
  centroids <- matrix(NA_real_, nrow = max_nodes, ncol = ncol(region_centroids))
  parent_id <- rep(NA_integer_, max_nodes)
  left_id <- rep(NA_integer_, max_nodes)
  right_id <- rep(NA_integer_, max_nodes)
  merge_score <- rep(NA_real_, max_nodes)
  is_leaf <- rep(FALSE, max_nodes)
  labels_under_node <- vector("list", max_nodes)

  neighbors <- vector("list", max_nodes)
  leaf_values <- leaf_values %||% seq_len(R)

  for (r in seq_len(R)) {
    members[[r]] <- sort(unique(as.integer(region_members[[r]])))
    sizes[r] <- length(members[[r]])
    centroids[r, ] <- region_centroids[r, ]
    is_leaf[r] <- TRUE
    neighbors[[r]] <- which(region_adj[r, ])
    labels_under_node[[r]] <- as.integer(leaf_values[r])
  }

  active <- seq_len(R)
  next_id <- R + 1L

  find_best_pair <- function(active_ids, neighbors_local) {
    pairs_i <- integer(0)
    pairs_j <- integer(0)
    for (a in active_ids) {
      nei <- neighbors_local[[a]]
      nei <- nei[nei %in% active_ids]
      nei <- nei[nei > a]
      if (length(nei) > 0L) {
        pairs_i <- c(pairs_i, rep(a, length(nei)))
        pairs_j <- c(pairs_j, nei)
      }
    }
    if (length(pairs_i) == 0L) return(NULL)

    deltas <- mapply(function(a, b) {
      .ward_delta(
        size_a = sizes[a], size_b = sizes[b],
        centroid_a = centroids[a, ], centroid_b = centroids[b, ]
      )
    }, pairs_i, pairs_j)

    ord <- order(deltas, pmin(pairs_i, pairs_j), pmax(pairs_i, pairs_j))
    list(a = pairs_i[ord[1]], b = pairs_j[ord[1]], delta = deltas[ord[1]])
  }

  while (length(active) > 1L) {
    best <- find_best_pair(active, neighbors)
    if (is.null(best)) {
      stop(
        "No adjacent mergeable groups remain. ",
        "The supplied label-adjacency graph is disconnected."
      )
    }
    a <- best$a
    b <- best$b
    m <- next_id
    next_id <- next_id + 1L

    left_id[m] <- a
    right_id[m] <- b
    parent_id[a] <- m
    parent_id[b] <- m
    merge_score[m] <- best$delta

    members[[m]] <- sort(c(members[[a]], members[[b]]))
    sizes[m] <- sizes[a] + sizes[b]
    wa <- sizes[a] / sizes[m]
    wb <- sizes[b] / sizes[m]
    centroids[m, ] <- wa * centroids[a, ] + wb * centroids[b, ]
    labels_under_node[[m]] <- sort(unique(c(labels_under_node[[a]], labels_under_node[[b]])))

    nei_m <- sort(unique(c(neighbors[[a]], neighbors[[b]])))
    nei_m <- setdiff(nei_m, c(a, b))
    nei_m <- nei_m[nei_m %in% active]
    neighbors[[m]] <- nei_m

    for (u in nei_m) {
      neigh_u <- neighbors[[u]]
      neigh_u <- setdiff(neigh_u, c(a, b))
      neighbors[[u]] <- sort(unique(c(neigh_u, m)))
    }

    active <- setdiff(active, c(a, b))
    active <- c(active, m)
  }

  root <- active[1]
  n_nodes <- root
  node_table <- data.frame(
    node_id = seq_len(n_nodes),
    parent_id = parent_id[seq_len(n_nodes)],
    left_child_id = left_id[seq_len(n_nodes)],
    right_child_id = right_id[seq_len(n_nodes)],
    is_leaf = seq_len(n_nodes) <= R,
    n_spots = sizes[seq_len(n_nodes)],
    merge_score = merge_score[seq_len(n_nodes)],
    stringsAsFactors = FALSE
  )

  list(
    root_id = root,
    n_leaves = R,
    node_table = node_table,
    spot_indices = members[seq_len(n_nodes)],
    labels_under_node = labels_under_node[seq_len(n_nodes)],
    region_centroids = centroids[seq_len(n_nodes), , drop = FALSE],
    leaf_values = as.integer(leaf_values)
  )
}

# Label-level observed/local tree. Retained connected components define
# adjacency when they connect all labels; otherwise all components are used.
build_label_level_tree_from_labels <- function(
  X,
  labels,
  spot_graph,
  ci_pca_dims = 30L,
  n_comp_min = 0.05,
  K_expected = NULL
) {
  labels <- as.integer(labels)
  memb <- build_label_membership(labels = labels, K_expected = K_expected)
  cc_info <- split_labels_into_cc(labels = labels, spot_graph = spot_graph, n_comp_min = n_comp_min)

  cobj <- compute_region_centroids_pca(
    X = X,
    region_members = memb$label_members,
    pca_dims = ci_pca_dims
  )
  retained_adjacency <- build_label_adjacency_from_retained(
    labels = labels,
    spot_graph = spot_graph,
    cc_info = cc_info
  )
  unfiltered_adjacency <- build_label_adjacency_unfiltered(
    labels = labels,
    spot_graph = spot_graph,
    label_values = memb$label_values
  )
  retained_connected <- is_label_adjacency_connected(retained_adjacency)
  unfiltered_connected <- is_label_adjacency_connected(unfiltered_adjacency)

  if (retained_connected) {
    ladj <- retained_adjacency
    adjacency_source <- "retained_components_after_filtering"
    component_filter_used_for_tree <- TRUE
    component_filter_reason <- NA_character_
    component_filter_message <- paste(
      "Component-size filtering retained a connected label-adjacency graph;",
      "the hierarchical tree used retained components."
    )
  } else {
    if (!unfiltered_connected) {
      stop(paste(
        "No connected adjacency among cluster labels remained after",
        "component-size filtering, and the label-adjacency graph built from",
        "all spatial components without filtering is also disconnected.",
        "A spatially constrained complete hierarchy cannot be constructed."
      ))
    }
    ladj <- unfiltered_adjacency
    adjacency_source <- "all_components_without_filtering"
    component_filter_used_for_tree <- FALSE
    component_filter_reason <- "no_connected_adjacency_after_filtering"
    component_filter_message <- paste(
      "No connected adjacency among cluster labels remained after",
      "component-size filtering. The hierarchical tree was constructed using",
      "all spatial components without filtering."
    )
  }

  tree <- adjacency_constrained_ward_tree(
    region_members = memb$label_members,
    region_adj = ladj,
    region_centroids = cobj$centroids,
    leaf_values = memb$label_values
  )
  tree <- compute_leaf_counts(tree)
  tree$label_values <- memb$label_values
  tree$label_members <- memb$label_members
  tree$cc_info <- cc_info
  tree$label_adjacency <- ladj
  tree$retained_label_adjacency <- retained_adjacency
  tree$unfiltered_label_adjacency <- unfiltered_adjacency
  tree$adjacency_source <- adjacency_source
  tree$component_filter_used_for_tree <- component_filter_used_for_tree
  tree$component_filter_reason <- component_filter_reason
  tree$component_filter_message <- component_filter_message
  tree$adjacency_diagnostics <- list(
    n_labels = length(memb$label_values),
    retained_edge_count = .label_adjacency_edge_count(retained_adjacency),
    retained_connected = retained_connected,
    unfiltered_edge_count = .label_adjacency_edge_count(unfiltered_adjacency),
    unfiltered_connected = unfiltered_connected
  )
  tree
}

# Compute descendant leaf counts (Kv) for every node.
compute_leaf_counts <- function(tree) {
  node_table <- tree$node_table
  n_nodes <- nrow(node_table)
  leaf_count <- integer(n_nodes)

  recurse <- function(node_id) {
    row <- node_table[node_id, , drop = FALSE]
    if (isTRUE(row$is_leaf)) {
      leaf_count[node_id] <<- 1L
      return(1L)
    }
    lc <- recurse(row$left_child_id)
    rc <- recurse(row$right_child_id)
    leaf_count[node_id] <<- lc + rc
    lc + rc
  }

  recurse(tree$root_id)
  tree$node_table$leaf_count <- leaf_count
  tree
}

# Extract observed split for an internal node.
extract_observed_node_split <- function(tree, node_id) {
  node <- tree$node_table[node_id, , drop = FALSE]
  if (isTRUE(node$is_leaf)) stop("Cannot extract split from a leaf node.")
  left <- node$left_child_id
  right <- node$right_child_id
  list(
    left_spots = tree$spot_indices[[left]],
    right_spots = tree$spot_indices[[right]],
    left_child_id = left,
    right_child_id = right
  )
}

# Extract root split from a local tree.
extract_root_split_from_tree <- function(tree) {
  extract_observed_node_split(tree, tree$root_id)
}

# Internal nodes in root-to-leaf traversal order.
get_internal_nodes_topdown <- function(tree) {
  node_table <- tree$node_table
  q <- tree$root_id
  out <- integer(0)
  while (length(q) > 0L) {
    nid <- q[1]
    q <- q[-1]
    node <- node_table[nid, , drop = FALSE]
    if (isTRUE(node$is_leaf)) next
    out <- c(out, nid)
    q <- c(q, node$left_child_id, node$right_child_id)
  }
  out
}

# Adjusted Rand index for two complete spot-level partitions.
.partition_adjusted_rand_index <- function(labels_1, labels_2) {
  if (length(labels_1) != length(labels_2)) {
    stop("The two label vectors must have the same length.")
  }
  if (anyNA(labels_1) || anyNA(labels_2)) {
    stop("Labels cannot contain NA values.")
  }
  n <- length(labels_1)
  if (n < 2L) return(1)

  contingency <- table(labels_1, labels_2)
  choose_two_sum <- function(x) sum(x * (x - 1) / 2)
  observed_index <- choose_two_sum(contingency)
  row_index <- choose_two_sum(rowSums(contingency))
  column_index <- choose_two_sum(colSums(contingency))
  total_pairs <- n * (n - 1) / 2
  expected_index <- row_index * column_index / total_pairs
  maximum_index <- 0.5 * (row_index + column_index)
  denominator <- maximum_index - expected_index

  if (abs(denominator) < .Machine$double.eps) {
    canonical <- function(x) match(x, unique(x))
    return(if (identical(canonical(labels_1), canonical(labels_2))) 1 else 0)
  }
  (observed_index - expected_index) / denominator
}

# Best ARI attainable by any hierarchy-respecting pruning of an observed tree.
# A valid pruning either certifies a node or independently prunes both children,
# matching the partition family produced by top-down spaSigClust certification.
oracle_ari_observed_tree <- function(
  observed_tree,
  truth_labels,
  exact_k = NULL,
  max_prunings = 1e6
) {
  required_fields <- c(
    "root_id", "n_leaves", "node_table", "spot_indices"
  )
  missing_fields <- setdiff(required_fields, names(observed_tree))
  if (length(missing_fields) > 0L) {
    stop(
      "observed_tree lacks required fields: ",
      paste(missing_fields, collapse = ", ")
    )
  }
  if (anyNA(truth_labels)) stop("truth_labels cannot contain NA values.")
  if (length(truth_labels) < 1L) stop("truth_labels cannot be empty.")
  if (!is.numeric(max_prunings) || length(max_prunings) != 1L ||
      !is.finite(max_prunings) || max_prunings < 1) {
    stop("max_prunings must be one positive finite number.")
  }

  node_table <- observed_tree$node_table
  required_columns <- c(
    "node_id", "left_child_id", "right_child_id", "is_leaf"
  )
  missing_columns <- setdiff(required_columns, names(node_table))
  if (length(missing_columns) > 0L) {
    stop(
      "observed_tree$node_table lacks required columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }
  if (anyDuplicated(node_table$node_id)) {
    stop("observed_tree node IDs must be unique.")
  }

  node_ids <- as.integer(node_table$node_id)
  root <- as.integer(observed_tree$root_id)
  if (!root %in% node_ids) stop("observed_tree root_id is absent from node_table.")
  max_node_id <- max(node_ids)
  is_leaf <- setNames(as.logical(node_table$is_leaf), node_ids)
  children <- vector("list", max_node_id)

  for (i in seq_len(nrow(node_table))) {
    node_id <- node_ids[i]
    if (!isTRUE(node_table$is_leaf[i])) {
      child_ids <- as.integer(c(
        node_table$left_child_id[i],
        node_table$right_child_id[i]
      ))
      if (length(child_ids) != 2L || anyNA(child_ids) ||
          !all(child_ids %in% node_ids)) {
        stop("Internal node ", node_id, " does not have two valid children.")
      }
      children[[node_id]] <- child_ids
    }
  }

  n_spots <- length(truth_labels)
  root_spots <- sort(as.integer(observed_tree$spot_indices[[root]]))
  if (!identical(root_spots, seq_len(n_spots))) {
    stop("Root spot indices do not cover truth_labels exactly once.")
  }
  leaf_rows <- which(node_table$is_leaf)
  if (length(leaf_rows) != as.integer(observed_tree$n_leaves)) {
    stop("Observed leaf count does not match observed_tree$n_leaves.")
  }

  if (!is.null(exact_k)) {
    if (length(exact_k) != 1L || is.na(exact_k) ||
        exact_k != as.integer(exact_k) ||
        exact_k < 1L || exact_k > observed_tree$n_leaves) {
      stop("exact_k must be an integer from 1 through observed_tree$n_leaves.")
    }
    exact_k <- as.integer(exact_k)
  }

  count_cache <- rep(NA_real_, max_node_id)
  count_prunings <- function(node_id) {
    if (!is.na(count_cache[node_id])) return(count_cache[node_id])
    result <- if (isTRUE(is_leaf[as.character(node_id)])) {
      1
    } else {
      child_counts <- vapply(
        children[[node_id]], count_prunings, numeric(1)
      )
      value <- 1 + prod(child_counts)
      if (!is.finite(value) || value > max_prunings) max_prunings + 1 else value
    }
    count_cache[node_id] <<- result
    result
  }
  n_possible_prunings <- count_prunings(root)
  if (n_possible_prunings > max_prunings) {
    stop(
      "The tree has more than max_prunings = ", max_prunings,
      " hierarchy-respecting prunings."
    )
  }

  pruning_cache <- vector("list", max_node_id)
  enumerate_prunings <- function(node_id) {
    if (!is.null(pruning_cache[[node_id]])) {
      return(pruning_cache[[node_id]])
    }
    result <- if (isTRUE(is_leaf[as.character(node_id)])) {
      list(node_id)
    } else {
      left_prunings <- Recall(children[[node_id]][1])
      right_prunings <- Recall(children[[node_id]][2])
      split_prunings <- unlist(
        lapply(left_prunings, function(left_nodes) {
          lapply(right_prunings, function(right_nodes) {
            c(left_nodes, right_nodes)
          })
        }),
        recursive = FALSE
      )
      c(list(node_id), split_prunings)
    }
    pruning_cache[[node_id]] <<- result
    result
  }
  prunings <- enumerate_prunings(root)
  if (length(prunings) != n_possible_prunings) {
    stop("Internal error: pruning count and enumeration disagree.")
  }
  if (!is.null(exact_k)) {
    prunings <- prunings[lengths(prunings) == exact_k]
    if (length(prunings) == 0L) {
      stop("No valid pruning has exactly ", exact_k, " terminal regions.")
    }
  }

  pruning_to_spot_labels <- function(selected_nodes) {
    output <- integer(n_spots)
    for (region_index in seq_along(selected_nodes)) {
      spots <- as.integer(observed_tree$spot_indices[[selected_nodes[region_index]]])
      if (any(spots < 1L | spots > n_spots)) {
        stop("A selected node contains out-of-range spot indices.")
      }
      if (any(output[spots] != 0L)) {
        stop("Selected pruning nodes overlap in spot membership.")
      }
      output[spots] <- region_index
    }
    if (any(output == 0L)) {
      stop("Selected pruning does not cover every spot.")
    }
    output
  }

  oracle_values <- vapply(prunings, function(selected_nodes) {
    candidate_labels <- pruning_to_spot_labels(selected_nodes)
    .partition_adjusted_rand_index(candidate_labels, truth_labels)
  }, numeric(1))
  pruning_k <- lengths(prunings)
  maximum_ari <- max(oracle_values)
  tied_indices <- which(abs(oracle_values - maximum_ari) < 1e-12)
  best_index <- tied_indices[which.min(pruning_k[tied_indices])]
  best_nodes <- as.integer(prunings[[best_index]])
  best_spot_labels <- pruning_to_spot_labels(best_nodes)

  best_groups <- lapply(best_nodes, function(node_id) {
    if (!is.null(observed_tree$labels_under_node)) {
      observed_tree$labels_under_node[[node_id]]
    } else {
      node_id
    }
  })
  names(best_groups) <- paste0("oracle_region_", seq_along(best_groups))

  ranking <- data.frame(
    pruning_id = seq_along(prunings),
    K = pruning_k,
    ARI = oracle_values,
    selected_nodes = vapply(
      prunings, paste, collapse = ",", FUN.VALUE = character(1)
    ),
    stringsAsFactors = FALSE
  )
  ranking <- ranking[
    order(-ranking$ARI, ranking$K, ranking$pruning_id),
    ,
    drop = FALSE
  ]
  rownames(ranking) <- NULL

  list(
    oracle_ari = maximum_ari,
    oracle_k = length(best_nodes),
    oracle_labels = best_spot_labels,
    oracle_groups = best_groups,
    oracle_nodes = best_nodes,
    number_of_prunings = length(prunings),
    number_of_oracle_ties = length(tied_indices),
    ranking = ranking
  )
}
