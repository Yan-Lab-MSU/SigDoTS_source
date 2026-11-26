#!/usr/bin/env Rscript
# 20261119_v0.2.5.2_FloorRerun_FigureInputs.R
#
# Inputs for remaking the COAD Xenium and ovarian Visium HD figures with the valid-budget floor rerun
# (results/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget/; Guanao, 19 Nov: "Update the figure first ... use the
# exact rscript's figure style"). Writes, per dataset, a copy of the published SigDoTS result object with ONLY the
# rerun's decisions changed, plus the same CSV exports the published result folder has, into
#   results/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget/<COAD|HD>/core_export/
# Published files are read only. The folder name does not match the figure scripts' search patterns, so other
# people's pattern-based runs cannot pick these files up.
#
# COAD (7 -> 9 domains). Domain numbering (Guanao, 19 Nov: "Keep D1-D7, add D8-D9"):
#   D1 node 3, D2 node 4, D3 node 5, D4 node 15, D5 node 16   (unchanged)
#   D6 node 17  candidates 7 + 9      (from old D6 = node 24)
#   D7 node 22  candidates 1 + 2 + 13 (from old D7 = node 25)
#   D8 node 23  candidates 6 + 8 + 10 (from old D6)
#   D9 node 14  candidate 14          (from old D7)
# HD (6 domains, unchanged): only node 25's test result changes.
# Node-table rows of the re-tested nodes take the rerun's raw_p, b_valid, failed draws, early-stop reason and
# decision; p_lower / p_upper are recomputed with the engine's formulas from the valid-replicate target.

`%||%` <- function(a, b) if (!is.null(a)) a else b
P  <- "/home/guanao/Projects/spaSigClust"
RR <- file.path(P, "results", "20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget")

cfgs <- list(
  COAD = list(pub_dir = "20260625_spaSigClustHC_Xenium5K_COAD_v0.2.4_SpatialSHC_ROI_BANKSY_K=15",
              rds = "coad_xenium5k_results.rds", index_csv = "coad_xenium5k_roi_cell_index.csv",
              nt_csv = "coad_xenium5k_hssc_node_table.csv", summary_csv = "coad_xenium5k_summary.csv",
              index_field = "cell_index", order = c(3L, 4L, 5L, 15L, 16L, 17L, 22L, 23L, 14L)),
  HD = list(pub_dir = "20260627_spaSigClustHC_VisiumHD_OV_v0.2.4_SpatialSHC_ROI_BANKSY_K=15",
            rds = "ov_visiumhd_results.rds", index_csv = "ov_visiumhd_roi_bin_index.csv",
            nt_csv = "ov_visiumhd_hssc_node_table.csv", summary_csv = "ov_visiumhd_summary.csv",
            index_field = NULL, order = NULL))

for (ds in names(cfgs)) {
  cf <- cfgs[[ds]]
  pub_dir <- file.path(P, "results", cf$pub_dir)
  core <- readRDS(file.path(pub_dir, cf$rds))
  sub  <- readRDS(file.path(RR, ds, "subtree_v024.rds"))
  nodes <- sub$nodes
  tr <- core$hssc$observed_tree
  pub_order <- as.integer(sub("^node_", "", names(core$hssc$certified_regions)))
  order_nodes <- cf$order %||% pub_order
  stopifnot(setequal(order_nodes, sub$final_certified_nodes))

  # certified regions in the chosen order; unchanged nodes must match the published regions exactly
  regs <- lapply(order_nodes, function(n) list(node_id = as.integer(n), spot_indices = tr$spot_indices[[n]]))
  names(regs) <- paste0("node_", order_nodes)
  for (n in intersect(order_nodes, pub_order)) {
    stopifnot(identical(regs[[paste0("node_", n)]]$spot_indices,
                        core$hssc$certified_regions[[paste0("node_", n)]]$spot_indices))
  }
  n_units <- length(tr$spot_indices[[tr$root_id]])
  lab <- integer(n_units)
  for (k in seq_along(regs)) lab[regs[[k]]$spot_indices] <- k
  stopifnot(all(lab > 0L), sum(lengths(lapply(regs, `[[`, "spot_indices"))) == n_units)

  # node table: rerun rows only
  nt <- core$hssc$node_table
  for (i in seq_len(nrow(nodes))) {
    r <- nodes[i, ]
    j <- which(nt$node_id == r$node_id)
    stopifnot(length(j) == 1L, abs(nt$alpha_star[j] - r$alpha_star) < 1e-12)
    B <- r$valid_target; cb <- r$exceedances; bv <- r$b_valid
    nt$raw_p[j] <- r$raw_p
    nt$p_lower[j] <- (1 + cb) / (1 + B)
    nt$p_upper[j] <- (1 + cb + (B - bv)) / (1 + B)
    nt$b_valid[j] <- bv
    nt$early_stop_reason[j] <- r$early_stop_reason
    nt$significant[j] <- isTRUE(r$significant)
    nt$tested[j] <- isTRUE(r$tested)
    nt$reason_skipped[j] <- r$reason_skipped
    nt$n_valid_reps[j] <- bv
    nt$n_failed_reps[j] <- r$n_failed
  }

  core$hssc$node_table <- nt
  core$hssc$certified_regions <- regs
  if (!is.null(cf$index_field)) {
    core$hssc_cert <- as.integer(lab)
    core[[cf$index_field]]$hssc_cert <- as.integer(lab)
  } else {
    stopifnot(identical(order_nodes, pub_order))        # HD: regions and labels unchanged
  }
  sizes <- vapply(regs, function(r) length(r$spot_indices), integer(1))
  if (!is.null(core$summary)) {
    core$summary$n_hssc_certified <- length(regs)
    core$summary$hssc_domain_sizes <- paste(sprintf("D%d=%d", seq_along(sizes), sizes), collapse = ", ")
  }
  core$floor_rerun <- list(
    note = paste("Published result with the valid-budget floor rerun's decisions",
                 "(results/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget); domain order",
                 paste(order_nodes, collapse = " ")),
    published_rds = file.path(pub_dir, cf$rds), rerun_nodes = nodes, order = order_nodes,
    created = format(Sys.time()))

  out <- file.path(RR, ds, "core_export")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(core, file.path(out, cf$rds))
  write.csv(nt, file.path(out, cf$nt_csv), row.names = FALSE)
  if (!is.null(cf$index_field)) {
    write.csv(core[[cf$index_field]], file.path(out, cf$index_csv), row.names = FALSE)
  } else {
    file.copy(file.path(pub_dir, cf$index_csv), file.path(out, cf$index_csv), copy.date = TRUE)
  }
  if (!is.null(core$summary)) write.csv(core$summary, file.path(out, cf$summary_csv), row.names = FALSE)
  cat(sprintf("%s: %d domains (%s); node rows updated: %s -> %s\n", ds, length(regs),
              paste(sprintf("D%d=node %d (%d)", seq_along(order_nodes), order_nodes, sizes), collapse = ", "),
              paste(nodes$node_id, collapse = " "), out))
}
