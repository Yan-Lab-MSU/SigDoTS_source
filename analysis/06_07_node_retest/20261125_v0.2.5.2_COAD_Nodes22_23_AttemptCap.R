#!/usr/bin/env Rscript
# 20261125_v0.2.5.2_COAD_Nodes22_23_AttemptCap.R
#
# Re-tests COAD Xenium 5K nodes 22 (D7 = candidates 1+2+13) and 23 (D8 = candidates 6+8+10) with the valid-replicate
# budget completed (Guanao, 25 Nov 2026: "A rerun the two domains").
#
# Why. In the 19 Nov valid-budget rerun (scripts/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget.R; results/
# 20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget/COAD/subtree_v024_nodes.csv), both nodes stopped at the attempt
# cap B + max(20, ceiling(0.25 B)) before reaching the valid-replicate budget B = ceiling(1 / alpha*_v) - 1:
#   node 22: 74 of 260 draws failed, 186 of 208 valid, 0 extreme -> p 1/187 > alpha* 0.0048, kept as one domain;
#   node 23: 224 of 335 draws failed, 111 of 268 valid, 0 extreme -> p 1/112 > alpha* 0.0037, kept as one domain.
# Neither test could reject with the valid replicates it had, so the merges were set by the attempt cap.
# Failed draws are null replicates with no testable split under the rules the observed node passed (19 Nov
# diagnostic, results/20261119_v0.2.4_FloorRerun_FailedDraws/); p is conditional on a testable null split, and
# further draws sample the same conditional distribution.
#
# Rule, fixed 25 Nov before any result: same engine as 19 Nov (June wrapper md5 7ab988a1 with v0.2.5.2's
# valid-replicate accounting; COAD engine decision of 19 Nov), same settings, seeds and valid-replicate budget;
# only the attempt cap changes, to ATTEMPT_MULT x B draws for every node tested here (nodes 22, 23 and any
# descendant tested after a rejection). Draws 1..(19 Nov cap) keep their 19 Nov seeds. Results are reported as
# they come out; the cap is not changed again.
#
# Modes: dryrun (inputs, engine, tree and budgets; no replicates) | subtree (test 22 and 23 top-down).
# Usage: Rscript 20261125_v0.2.5.2_COAD_Nodes22_23_AttemptCap.R <dryrun|subtree>
# Run from the project root with OPENBLAS_NUM_THREADS=1 (launcher: 20261125_..._AttemptCap_launch.sh).
# Outputs: results/20261125_v0.2.5.2_COAD_Nodes22_23_AttemptCap/.

`%||%` <- function(a, b) if (!is.null(a)) a else b
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("Usage: <dryrun|subtree>")
MODE <- match.arg(args[1], c("dryrun", "subtree"))
if (Sys.getenv("OPENBLAS_NUM_THREADS") != "1") stop("Set OPENBLAS_NUM_THREADS=1 (jsb1 load rule).")

ATTEMPT_MULT <- 10L
START_NODES  <- c(22L, 23L)
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
SCRIPT_DIR   <- file.path(PROJECT_ROOT, "scripts")
OUT_ROOT     <- file.path(PROJECT_ROOT, "results", "20261125_v0.2.5.2_COAD_Nodes22_23_AttemptCap")
VB_DIR       <- file.path(PROJECT_ROOT, "results", "20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget")
dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
say <- function(fmt, ...) message(sprintf("[%s COAD %s] %s", format(Sys.time(), "%H:%M:%S"), MODE, sprintf(fmt, ...)))

# ---------------------------------------------------------------------------
# Published objects, inputs and the 19 Nov result
# ---------------------------------------------------------------------------
pub_dir   <- file.path(PROJECT_ROOT, "results", "20260625_spaSigClustHC_Xenium5K_COAD_v0.2.4_SpatialSHC_ROI_BANKSY_K=15")
pub       <- readRDS(file.path(pub_dir, "coad_xenium5k_results.rds"))
S         <- pub$hssc$settings
tree      <- pub$hssc$observed_tree
X <- as.matrix(pub$X_scaled); coords <- as.matrix(pub$coords_qc); n_total <- nrow(X)
stopifnot(nrow(coords) == n_total, length(pub$cl_labels) == n_total)
vb      <- readRDS(file.path(VB_DIR, "COAD", "subtree_v024.rds"))
vb_rows <- read.csv(file.path(VB_DIR, "COAD", "subtree_v024_nodes.csv"))
for (s in START_NODES) {
  r <- vb_rows[vb_rows$node_id == s, ]
  if (nrow(r) != 1L || !isTRUE(r$attempt_cap_reached) || r$exceedances != 0L || isTRUE(r$significant) ||
      !(s %in% vb$final_certified_nodes)) {
    stop(sprintf("Node %d is not an attempt-cap-limited node of the 19 Nov run.", s))
  }
}
say("inputs: %d cells x %d genes, K0 %d; 19 Nov domains %d (nodes %s)", n_total, ncol(X), S$K0,
    length(vb$final_certified_nodes), paste(vb$final_certified_nodes, collapse = " "))
say("settings: B_min %d, alpha %.3f, ci_pca_dims %d, min node/child %d/%d, n_cores %d, p-values %s, seed %d",
    S$B_min, S$alpha, S$ci_pca_dims, S$min_node_size, S$min_child_size, S$n_cores, S$pvalue_method, S$seed)

# ---------------------------------------------------------------------------
# Engine: identical to the 19 Nov patched June wrapper
# ---------------------------------------------------------------------------
wpath <- file.path(SCRIPT_DIR, "spaSigClust_core_v0.2.4HC_wrapper.R")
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
vb_engine <- readLines(file.path(VB_DIR, "engine_v0.2.4_wrapper_validbudget.R"))
if (!identical(unlist(strsplit(paste(src, collapse = "\n"), "\n", fixed = TRUE)), vb_engine)) {
  stop("Patched engine differs from the 19 Nov engine file.")
}
eval(parse(text = src), envir = globalenv())
source(file.path(SCRIPT_DIR, "spaSigClust_core_v0.2.4HC_bayesspace_utils.R"))
ensure_spasigclust_hc_dependencies(script_dir = SCRIPT_DIR)
say("engine: June wrapper md5 7ab988a1 + 19 Nov valid-replicate accounting (identical to the 19 Nov engine file)")

budget <- function(nid) {
  n_v <- length(tree$spot_indices[[nid]])
  a_star <- S$alpha * (n_v - 1) / (n_total - 1)
  cap <- as.integer(max(S$B_max, ceiling(1 / a_star) - 1))
  list(n_v = n_v, alpha_star = a_star, cap = cap, attempt_cap = ATTEMPT_MULT * cap)
}
sub_nodes <- function(nid) {
  if (isTRUE(tree$node_table$is_leaf[nid])) return(integer(0))
  c(nid, sub_nodes(tree$node_table$left_child_id[nid]), sub_nodes(tree$node_table$right_child_id[nid]))
}

if (MODE == "dryrun") {
  for (s in START_NODES) for (nid in sub_nodes(s)) {
    b <- budget(nid)
    say("subtree of %d: node %d, n_v %d, Kv %d, alpha* %.5f, valid replicates %d, attempt cap %d (19 Nov cap %d)",
        s, nid, b$n_v, tree$node_table$leaf_count[nid], b$alpha_star, b$cap, b$attempt_cap,
        b$cap + max(20L, ceiling(0.25 * b$cap)))
  }
  say("dry run complete")
  quit(save = "no", status = 0)
}

# ---------------------------------------------------------------------------
# Node test with the published settings; only the attempt cap differs from 19 Nov
# ---------------------------------------------------------------------------
test_node <- function(nid, B_cap) {
  na <- S$null_args %||% list()
  na$max_failed_reps <- as.integer((ATTEMPT_MULT - 1L) * B_cap)
  a <- list(observed_tree = tree, node_id = nid, X = X, coords = coords,
            B_min = as.integer(S$B_min), B_max = as.integer(B_cap), alpha = S$alpha, n_total = n_total,
            ci_pca_dims = as.integer(S$ci_pca_dims), min_node_size = as.integer(S$min_node_size),
            min_child_size = as.integer(S$min_child_size), seed = as.integer(S$seed),
            n_comp_min = as.numeric(S$n_comp_min), cluster_method = S$cluster_method,
            bayesspace_args = S$bayesspace_args, null_args = na,
            verbose = TRUE, n_cores = as.integer(S$n_cores), pvalue_method = S$pvalue_method)
  t0 <- proc.time()[3]
  res <- do.call(node_pvalue_multicluster, a)
  res$seconds <- unname(proc.time()[3] - t0)
  res
}

rows <- list(); new_cert <- integer(0)
visit <- function(nid) {
  if (isTRUE(tree$node_table$is_leaf[nid])) { new_cert <<- c(new_cert, nid); return(invisible(NULL)) }
  b <- budget(nid)
  say("node %d: n_v %d, Kv %d, alpha* %.5f, valid replicates %d, attempt cap %d",
      nid, b$n_v, tree$node_table$leaf_count[nid], b$alpha_star, b$cap, b$attempt_cap)
  res <- test_node(nid, b$cap)
  tested <- isTRUE(res$tested)
  sig <- tested && if (!is.null(res$significant_decision)) isTRUE(res$significant_decision) else
    is.finite(res$raw_p %||% NA_real_) && res$raw_p <= b$alpha_star
  p  <- res$raw_p %||% NA_real_
  bv <- res$b_valid %||% NA_integer_
  es <- res$early_stop_reason %||% NA_character_
  r <- data.frame(
    node_id = nid, parent_id = tree$node_table$parent_id[nid], n_v = b$n_v, Kv = tree$node_table$leaf_count[nid],
    alpha_star = b$alpha_star, valid_target = b$cap, attempt_cap = b$attempt_cap, tested = tested,
    reason_skipped = res$reason_skipped %||% NA_character_, raw_p = p, b_valid = bv,
    n_failed = as.integer(res$n_failed_reps %||% NA_integer_), exceedances = round(p * (1 + bv) - 1),
    early_stop_reason = es, attempt_cap_reached = tested && is.na(es) && isTRUE(bv < b$cap),
    significant = sig, seconds = res$seconds %||% NA_real_, stringsAsFactors = FALSE)
  rows[[length(rows) + 1L]] <<- r
  say("node %d: p %.5f (valid %d, failed %d, exceedances %d, stop %s%s) -> %s [%.0f s]",
      nid, r$raw_p, r$b_valid, r$n_failed, r$exceedances, r$early_stop_reason,
      if (r$attempt_cap_reached) ", ATTEMPT CAP REACHED" else "", if (r$significant) "split" else "one domain",
      r$seconds)
  if (r$significant) {
    visit(tree$node_table$left_child_id[nid]); visit(tree$node_table$right_child_id[nid])
  } else {
    new_cert <<- c(new_cert, nid)
  }
  invisible(NULL)
}
for (s in START_NODES) visit(s)

nodes_df   <- do.call(rbind, rows)
final_cert <- sort(c(setdiff(vb$final_certified_nodes, START_NODES), new_cert))
sizes      <- vapply(final_cert, function(i) length(tree$spot_indices[[i]]), integer(1))
labels_new <- integer(n_total)
for (k in seq_along(final_cert)) labels_new[tree$spot_indices[[final_cert[k]]]] <- k
stopifnot(all(labels_new > 0L))
write.csv(nodes_df, file.path(OUT_ROOT, "nodes.csv"), row.names = FALSE)
saveRDS(list(nodes = nodes_df, start_nodes = START_NODES, attempt_mult = ATTEMPT_MULT,
             nov19_certified_nodes = vb$final_certified_nodes, final_certified_nodes = final_cert,
             final_domain_sizes = setNames(sizes, paste0("node_", final_cert)), labels = labels_new,
             settings = S), file.path(OUT_ROOT, "result.rds"))
writeLines(c(
  sprintf("COAD nodes 22 and 23 with attempt cap %d x B (engine as 19 Nov), %s", ATTEMPT_MULT, format(Sys.time())),
  sprintf("19 Nov domains: %d (nodes %s)", length(vb$final_certified_nodes), paste(vb$final_certified_nodes, collapse = " ")),
  sprintf("this run:       %d (nodes %s)", length(final_cert), paste(final_cert, collapse = " ")),
  sprintf("domain sizes: %s", paste(sprintf("node_%d=%d", final_cert, sizes), collapse = ", ")),
  "tested nodes:",
  utils::capture.output(print(nodes_df[, c("node_id", "parent_id", "n_v", "Kv", "alpha_star", "valid_target",
                                           "attempt_cap", "raw_p", "b_valid", "n_failed", "exceedances",
                                           "attempt_cap_reached", "significant", "seconds")], row.names = FALSE))),
  file.path(OUT_ROOT, "summary.txt"))
say("19 Nov %d domains -> this run %d domains", length(vb$final_certified_nodes), length(final_cert))
