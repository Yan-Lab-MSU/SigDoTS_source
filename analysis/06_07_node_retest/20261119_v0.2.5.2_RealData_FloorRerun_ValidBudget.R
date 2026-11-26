#!/usr/bin/env Rscript
# 20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget.R
#
# Second partial rerun of the published SigDoTS analyses of ovarian cancer Visium HD (27 Jun 2026) and colorectal
# adenocarcinoma Xenium 5K (25 Jun 2026) at the floor-limited nodes (Guanao, 19 Nov: "go").
#
# Why a second rerun. The 18 Nov rerun (scripts/20261118_v0.2.5.2_RealData_FloorRerun.R,
# results/20261118_v0.2.5.2_RealData_FloorRerun/) ran the June engine v0.2.4 with the v0.2.5.2 replicate budget
# ceiling(1 / alpha*_v) - 1, but the June loop counts DRAWS: it stops after B draws and drops failed draws without
# replacing them. COAD node 24 lost 5 of 126 draws and node 25 lost 4 of 163, so p stayed just above alpha* although
# no valid null replicate was as extreme as the data. The failed draws are null replicates with no testable split
# (19 Nov diagnostic, results/20261119_v0.2.4_FloorRerun_FailedDraws/: 5 with no buildable candidate tree, 4 with a
# root child below min_child_size). v0.2.5.2 itself counts VALID replicates: it keeps drawing until B valid
# replicates or an attempt cap B + max(20, ceiling(0.25 B)) (spaSigClust_core_v0.2.5.2HC_wrapper.R lines 627-633,
# 918-923).
#
# Change, fixed 19 Nov before any result. Engine v024 = the June wrapper (md5 7ab988a1) with v0.2.5.2's replicate
# accounting copied into its bootstrap loop (three lines, in memory; the patched copy is saved with the results):
#   line 413  seeds for attempt_cap = B + max(20, ceiling(0.25 B)) draws (draws 1..B keep their seeds);
#   line 625  loop while draws <= attempt_cap and valid replicates < B;
#   line 626  batch end = next + min(batch, B - valid) - 1, capped at attempt_cap (as v0.2.5.2).
# A node with no failed draws runs exactly as before; early-stop rules and p = (1 + c) / (1 + valid) are unchanged.
# Engine v0252 = the reference implementation, unchanged (it already counts valid replicates).
# Check gate (Guanao, 19 Nov): the re-tested published node must give the SAME DECISION as published (one BLAS
# thread changed HD node 23 from 39/40 to 40/40 extreme replicates on 18 Nov). Exact reproduction is still recorded.
# Engine rule unchanged from 18 Nov: v0252 if its check reproduces the published p and valid count exactly,
# otherwise v024 (patched).
#
# Which decisions can change: only HD node 25 (D6), COAD nodes 24 (D6) and 25 (D7) and their never-tested
# descendants (see the 18 Nov script header).
#
# Modes
#   dryrun  : load inputs, build the engine, check the observed tree equals the published tree; no replicates.
#   check   : re-test the published check node (HD 23, COAD 16); writes same_decision and exact-match flags.
#   subtree : test the floor-limited nodes top-down and splice the result into the published certified regions.
#
# Usage: Rscript 20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget.R <HD|COAD> <dryrun|check|subtree> <v024|v0252>
# Run from the project root with OPENBLAS_NUM_THREADS=1 (launcher: 20261119_..._ValidBudget_launch.sh).
# Outputs: results/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget/<dataset>/.

`%||%` <- function(a, b) if (!is.null(a)) a else b
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) stop("Usage: <HD|COAD> <dryrun|check|subtree> <v024|v0252>")
DATASET <- match.arg(args[1], c("HD", "COAD"))
MODE    <- match.arg(args[2], c("dryrun", "check", "subtree"))
ENGINE  <- match.arg(args[3], c("v024", "v0252"))
if (Sys.getenv("OPENBLAS_NUM_THREADS") != "1") stop("Set OPENBLAS_NUM_THREADS=1 (jsb1 load rule).")

PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
SCRIPT_DIR   <- file.path(PROJECT_ROOT, "scripts")
OUT_ROOT     <- file.path(PROJECT_ROOT, "results", "20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget")

cfg <- switch(DATASET,
  HD = list(dir = "20260627_spaSigClustHC_VisiumHD_OV_v0.2.4_SpatialSHC_ROI_BANKSY_K=15",
            results = "ov_visiumhd_results.rds", node_table = "ov_visiumhd_hssc_node_table.csv",
            checkpoint = "banksy_checkpoint.rds", check_node = 23L, start_nodes = 25L),
  COAD = list(dir = "20260625_spaSigClustHC_Xenium5K_COAD_v0.2.4_SpatialSHC_ROI_BANKSY_K=15",
              results = "coad_xenium5k_results.rds", node_table = "coad_xenium5k_hssc_node_table.csv",
              checkpoint = NULL, check_node = 16L, start_nodes = c(24L, 25L)))

tag <- sprintf("%s %s %s", DATASET, MODE, ENGINE)
say <- function(fmt, ...) message(sprintf("[%s %s] %s", format(Sys.time(), "%H:%M:%S"), tag, sprintf(fmt, ...)))
pub_dir <- file.path(PROJECT_ROOT, "results", cfg$dir)
out_dir <- file.path(OUT_ROOT, DATASET)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Published objects and inputs (as in the 18 Nov script)
# ---------------------------------------------------------------------------
pub       <- readRDS(file.path(pub_dir, cfg$results))
pub_nodes <- read.csv(file.path(pub_dir, cfg$node_table))
S         <- pub$hssc$settings
pub_tree  <- pub$hssc$observed_tree
if (DATASET == "HD") {
  ck <- readRDS(file.path(pub_dir, cfg$checkpoint))
  X <- ck$X_scaled; coords <- ck$coords; labels <- ck$cl_labels
  if (!is.null(pub$cl_labels) && !identical(as.integer(labels), as.integer(pub$cl_labels))) {
    stop("BANKSY checkpoint labels differ from the published result labels.")
  }
} else {
  X <- pub$X_scaled; coords <- pub$coords_qc; labels <- pub$cl_labels
}
X <- as.matrix(X); coords <- as.matrix(coords); n_total <- nrow(X)
stopifnot(nrow(coords) == n_total, length(labels) == n_total)
pub_cert <- as.integer(sub("^node_", "", names(pub$hssc$certified_regions)))
say("inputs: %d units x %d genes, K0 %d; published domains %d (nodes %s)",
    n_total, ncol(X), S$K0, length(pub_cert), paste(pub_cert, collapse = " "))
say("settings: B %d-%d, alpha %.3f, k_nn %d, ci_pca_dims %d, min node/child %d/%d, n_cores %d, p-values %s",
    S$B_min, S$B_max, S$alpha, S$k_nn, S$ci_pca_dims, S$min_node_size, S$min_child_size, S$n_cores,
    S$pvalue_method)
for (s in cfg$start_nodes) {
  r <- pub_nodes[pub_nodes$node_id == s, ]
  c_b <- round(r$raw_p * (1 + r$b_valid) - 1)
  if (!(s %in% pub_cert) || isTRUE(r$significant) || c_b != 0L || r$alpha_star >= 1 / (1 + S$B_max)) {
    stop(sprintf("Node %d is not a floor-limited node in the published run.", s))
  }
}

# ---------------------------------------------------------------------------
# Engine
# ---------------------------------------------------------------------------
wrapper <- switch(ENGINE, v024 = "spaSigClust_core_v0.2.4HC_wrapper.R", v0252 = "spaSigClust_core_v0.2.5.2HC_wrapper.R")
utils_file <- switch(ENGINE, v024 = "spaSigClust_core_v0.2.4HC_bayesspace_utils.R",
                     v0252 = "spaSigClust_core_v0.2.5.2HC_bayesspace_utils.R")
wpath <- file.path(SCRIPT_DIR, wrapper)
if (ENGINE == "v024") {
  stopifnot(unname(tools::md5sum(wpath)) == "7ab988a172d2c58eff1f7cf20c05b228")
  src <- readLines(wpath)
  stopifnot(
    trimws(src[413]) == "rep_seeds <- as.integer(seed) + as.integer(node_id) * 100000L + seq_len(B_max_int)",
    trimws(src[625]) == "while (next_idx <= B_max_int) {",
    trimws(src[626]) == "batch_end <- min(next_idx + batch_size - 1L, B_max_int)")
  src[413] <- paste(
    "  max_failed_reps <- as.integer(null_args$max_failed_reps %||% max(20L, ceiling(0.25 * B_max_int)))",
    "  attempt_cap <- B_max_int + max_failed_reps",
    "  rep_seeds <- as.integer(seed) + as.integer(node_id) * 100000L + seq_len(attempt_cap)",
    sep = "\n")
  src[625] <- "  while (next_idx <= attempt_cap && length(CI_null) < B_max_int) {"
  src[626] <- "    batch_end <- min(next_idx + min(batch_size, B_max_int - length(CI_null)) - 1L, attempt_cap)"
  writeLines(src, file.path(OUT_ROOT, "engine_v0.2.4_wrapper_validbudget.R"))
  eval(parse(text = src), envir = globalenv())
  engine_note <- "June wrapper md5 7ab988a1 with v0.2.5.2 valid-replicate accounting (lines 413, 625, 626)"
} else {
  source(wpath)
  engine_note <- sprintf("reference wrapper md5 %s, unchanged", substr(unname(tools::md5sum(wpath)), 1, 8))
}
source(file.path(SCRIPT_DIR, utils_file))
ensure_spasigclust_hc_dependencies(script_dir = SCRIPT_DIR)
say("engine %s: %s", ENGINE, engine_note)

# ---------------------------------------------------------------------------
# Observed tree
# ---------------------------------------------------------------------------
same_tree <- function(a, b) {
  if (!identical(as.integer(a$root_id), as.integer(b$root_id))) return(FALSE)
  if (nrow(a$node_table) != nrow(b$node_table)) return(FALSE)
  cols <- c("node_id", "parent_id", "left_child_id", "right_child_id", "is_leaf", "leaf_count")
  ta <- a$node_table[, cols]; tb <- b$node_table[, cols]
  if (!isTRUE(all.equal(ta, tb, check.attributes = FALSE))) return(FALSE)
  all(vapply(seq_len(nrow(ta)), function(i) {
    identical(sort(as.integer(a$spot_indices[[i]])), sort(as.integer(b$spot_indices[[i]])))
  }, logical(1)))
}
if (ENGINE == "v024") {
  tree <- pub_tree
} else {
  tree <- build_observed_global_tree(
    X = X, coords = coords, K0 = as.integer(S$K0), k_nn = as.integer(S$k_nn),
    ci_pca_dims = as.integer(S$ci_pca_dims), n_comp_min = as.numeric(S$n_comp_min),
    seed = as.integer(S$seed), cluster_method = S$cluster_method, bayesspace_args = S$bayesspace_args,
    allow_fallback = isTRUE(S$null_args$allow_fallback),
    observed_clustering = .normalize_observed_clustering(
      list(labels = labels, method = "banksy"), n = n_total, K0 = as.integer(S$K0)))
}
if (!same_tree(tree, pub_tree)) stop("Observed tree differs from the published tree; stopping.")
say("observed tree identical to the published tree (%d nodes, root %d)", nrow(tree$node_table), tree$root_id)

budget <- function(nid) {
  n_v <- length(tree$spot_indices[[nid]])
  a_star <- S$alpha * (n_v - 1) / (n_total - 1)
  cap <- as.integer(max(S$B_max, ceiling(1 / a_star) - 1))
  list(n_v = n_v, alpha_star = a_star, cap = cap,
       attempt_cap = cap + as.integer(S$null_args$max_failed_reps %||% max(20L, ceiling(0.25 * cap))))
}

if (MODE == "dryrun") {
  sub_nodes <- function(nid) {
    if (isTRUE(tree$node_table$is_leaf[nid])) return(integer(0))
    c(nid, sub_nodes(tree$node_table$left_child_id[nid]), sub_nodes(tree$node_table$right_child_id[nid]))
  }
  for (s in cfg$start_nodes) for (nid in sub_nodes(s)) {
    b <- budget(nid)
    say("subtree of %d: node %d, n_v %d, Kv %d, alpha* %.5f, valid replicates %d, attempt cap %d",
        s, nid, b$n_v, tree$node_table$leaf_count[nid], b$alpha_star, b$cap, b$attempt_cap)
  }
  say("dry run complete")
  quit(save = "no", status = 0)
}

# ---------------------------------------------------------------------------
# Node test, with the published settings
# ---------------------------------------------------------------------------
test_node <- function(nid, B_cap) {
  a <- list(observed_tree = tree, node_id = nid, X = X, coords = coords,
            B_min = as.integer(S$B_min), B_max = as.integer(B_cap), alpha = S$alpha, n_total = n_total,
            ci_pca_dims = as.integer(S$ci_pca_dims), min_node_size = as.integer(S$min_node_size),
            min_child_size = as.integer(S$min_child_size), seed = as.integer(S$seed),
            n_comp_min = as.numeric(S$n_comp_min), cluster_method = S$cluster_method,
            bayesspace_args = S$bayesspace_args, null_args = S$null_args,
            verbose = TRUE, n_cores = as.integer(S$n_cores), pvalue_method = S$pvalue_method)
  if (ENGINE == "v0252") a$bootstrap_B_max_cap <- 5000L
  t0 <- proc.time()[3]
  res <- do.call(node_pvalue_multicluster, a)
  res$seconds <- unname(proc.time()[3] - t0)
  res
}

row_of <- function(nid, res, B_cap) {
  b <- budget(nid)
  tested <- isTRUE(res$tested)
  sig <- tested && if (!is.null(res$significant_decision)) isTRUE(res$significant_decision) else
    is.finite(res$raw_p %||% NA_real_) && res$raw_p <= b$alpha_star
  p <- res$raw_p %||% NA_real_
  bv <- res$b_valid %||% NA_integer_
  target <- as.integer(res$B_max_effective %||% B_cap)
  es <- res$early_stop_reason %||% NA_character_
  data.frame(
    dataset = DATASET, engine = ENGINE, node_id = nid, parent_id = tree$node_table$parent_id[nid],
    n_v = b$n_v, Kv = tree$node_table$leaf_count[nid], alpha_star = b$alpha_star,
    valid_target = target, attempt_cap = b$attempt_cap,
    tested = tested, reason_skipped = res$reason_skipped %||% NA_character_,
    raw_p = p, b_valid = bv, n_failed = as.integer(res$n_failed_reps %||% NA_integer_),
    exceedances = round(p * (1 + bv) - 1), early_stop_reason = es,
    attempt_cap_reached = tested && is.na(es) && isTRUE(bv < target),
    significant = sig, seconds = res$seconds %||% NA_real_, stringsAsFactors = FALSE)
}

if (MODE == "check") {
  nid <- cfg$check_node
  res <- test_node(nid, S$B_max)
  r <- row_of(nid, res, S$B_max)
  pr <- pub_nodes[pub_nodes$node_id == nid, ]
  r$published_raw_p <- pr$raw_p
  r$published_b_valid <- pr$b_valid
  r$published_significant <- isTRUE(pr$significant)
  r$pass <- isTRUE(all.equal(r$raw_p, pr$raw_p, tolerance = 1e-9)) &&
    identical(as.integer(r$b_valid), as.integer(pr$b_valid))
  r$same_decision <- identical(isTRUE(r$significant), isTRUE(pr$significant))
  write.csv(r, file.path(out_dir, sprintf("check_%s.csv", ENGINE)), row.names = FALSE)
  say("check node %d: p %.6f (published %.6f), b_valid %d (published %d), decision %s (published %s) -> exact %s, same decision %s",
      nid, r$raw_p, pr$raw_p, r$b_valid, pr$b_valid, if (r$significant) "split" else "one domain",
      if (isTRUE(pr$significant)) "split" else "one domain", r$pass, r$same_decision)
  quit(save = "no", status = 0)
}

# ---------------------------------------------------------------------------
# Subtrees, top-down
# ---------------------------------------------------------------------------
rows <- list(); new_cert <- integer(0)
visit <- function(nid) {
  if (isTRUE(tree$node_table$is_leaf[nid])) { new_cert <<- c(new_cert, nid); return(invisible(NULL)) }
  b <- budget(nid)
  B_cap <- if (ENGINE == "v024") b$cap else S$B_max      # v0252 computes the same cap itself
  say("node %d: n_v %d, Kv %d, alpha* %.5f, valid replicates %d, attempt cap %d",
      nid, b$n_v, tree$node_table$leaf_count[nid], b$alpha_star, b$cap, b$attempt_cap)
  res <- test_node(nid, B_cap)
  r <- row_of(nid, res, B_cap)
  rows[[length(rows) + 1L]] <<- r
  say("node %d: p %.5f (valid %d, failed %d, exceedances %d, stop %s%s) -> %s [%.0f s]",
      nid, r$raw_p, r$b_valid, r$n_failed, r$exceedances, r$early_stop_reason,
      if (r$attempt_cap_reached) ", ATTEMPT CAP REACHED" else "",
      if (r$significant) "split" else "one domain", r$seconds)
  if (r$significant) {
    visit(tree$node_table$left_child_id[nid]); visit(tree$node_table$right_child_id[nid])
  } else {
    new_cert <<- c(new_cert, nid)
  }
  invisible(NULL)
}
for (s in cfg$start_nodes) visit(s)

nodes_df   <- do.call(rbind, rows)
final_cert <- sort(c(setdiff(pub_cert, cfg$start_nodes), new_cert))
sizes      <- vapply(final_cert, function(i) length(tree$spot_indices[[i]]), integer(1))
labels_new <- integer(n_total)
for (k in seq_along(final_cert)) labels_new[tree$spot_indices[[final_cert[k]]]] <- k
stopifnot(all(labels_new > 0L))
write.csv(nodes_df, file.path(out_dir, sprintf("subtree_%s_nodes.csv", ENGINE)), row.names = FALSE)
saveRDS(list(nodes = nodes_df, start_nodes = cfg$start_nodes, published_certified_nodes = pub_cert,
             final_certified_nodes = final_cert, final_domain_sizes = setNames(sizes, paste0("node_", final_cert)),
             labels = labels_new, engine = ENGINE, engine_note = engine_note, settings = S),
        file.path(out_dir, sprintf("subtree_%s.rds", ENGINE)))
writeLines(c(
  sprintf("%s floor rerun with the valid-replicate budget, engine %s (%s), %s", DATASET, ENGINE, engine_note,
          format(Sys.time())),
  sprintf("published domains: %d (nodes %s)", length(pub_cert), paste(pub_cert, collapse = " ")),
  sprintf("rerun domains:     %d (nodes %s)", length(final_cert), paste(final_cert, collapse = " ")),
  sprintf("domain sizes: %s", paste(sprintf("node_%d=%d", final_cert, sizes), collapse = ", ")),
  "tested nodes:",
  utils::capture.output(print(nodes_df[, c("node_id", "parent_id", "n_v", "Kv", "alpha_star", "valid_target",
                                           "raw_p", "b_valid", "n_failed", "exceedances", "attempt_cap_reached",
                                           "significant", "seconds")], row.names = FALSE))),
  file.path(out_dir, sprintf("subtree_%s_summary.txt", ENGINE)))
say("published %d domains -> rerun %d domains", length(pub_cert), length(final_cert))
