#!/usr/bin/env Rscript
# 20261125_v0.2.5.2_COAD12_FigureInputs.R
#
# Inputs for remaking the COAD Xenium figures after the 25 Nov attempt-cap rerun of nodes 22 and 23
# (results/20261125_v0.2.5.2_COAD_Nodes22_23_AttemptCap/; COAD 9 -> 12 domains). Adapted from
# scripts/20261119_v0.2.5.2_FloorRerun_FigureInputs.R (COAD part only). Writes a copy of the published SigDoTS result
# object with ONLY the rerun decisions changed (19 Nov valid-budget rerun, then the 25 Nov rerun on top), plus the
# same CSV exports as the published result folder, into
#   results/20261125_v0.2.5.2_COADFigures_12Domains/core_export/
# Published and earlier rerun files are read only.
#
# Domain numbering (Guanao, 25 Nov: "Keep D1-D9, add D10-D12"; the largest child keeps its parent's label):
#   D1 node 3, D2 node 4, D3 node 5, D4 node 15, D5 node 16, D6 node 17, D9 node 14   (unchanged)
#   D7  node 2   candidate 2            (from old D7 = node 22; largest child)
#   D8  node 21  candidates 6 + 8       (from old D8 = node 23; largest child; node 21 not tested, child too small)
#   D10 node 1   candidate 1            (from old D7)
#   D11 node 13  candidate 13           (from old D7)
#   D12 node 10  candidate 10           (from old D8)

`%||%` <- function(a, b) if (!is.null(a)) a else b
P   <- "/home/guanao/Projects/spaSigClust"
VB  <- file.path(P, "results", "20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget", "COAD", "subtree_v024.rds")
AC  <- file.path(P, "results", "20261125_v0.2.5.2_COAD_Nodes22_23_AttemptCap", "result.rds")
OUT <- file.path(P, "results", "20261125_v0.2.5.2_COADFigures_12Domains", "core_export")
pub_dir <- file.path(P, "results", "20260625_spaSigClustHC_Xenium5K_COAD_v0.2.4_SpatialSHC_ROI_BANKSY_K=15")
ORDER <- c(3L, 4L, 5L, 15L, 16L, 17L, 2L, 21L, 14L, 1L, 13L, 10L)

core <- readRDS(file.path(pub_dir, "coad_xenium5k_results.rds"))
vb <- readRDS(VB); ac <- readRDS(AC)
stopifnot(setequal(ORDER, ac$final_certified_nodes))
tr <- core$hssc$observed_tree
pub_order <- as.integer(sub("^node_", "", names(core$hssc$certified_regions)))

regs <- lapply(ORDER, function(n) list(node_id = as.integer(n), spot_indices = tr$spot_indices[[n]]))
names(regs) <- paste0("node_", ORDER)
for (n in intersect(ORDER, pub_order)) {
  stopifnot(identical(regs[[paste0("node_", n)]]$spot_indices,
                      core$hssc$certified_regions[[paste0("node_", n)]]$spot_indices))
}
n_units <- length(tr$spot_indices[[tr$root_id]])
lab <- integer(n_units)
for (k in seq_along(regs)) lab[regs[[k]]$spot_indices] <- k
stopifnot(all(lab > 0L), sum(lengths(lapply(regs, `[[`, "spot_indices"))) == n_units)

# node table: 19 Nov rerun rows, then the 25 Nov rows on top
cols <- c("node_id", "alpha_star", "valid_target", "exceedances", "b_valid", "raw_p", "early_stop_reason",
          "significant", "tested", "reason_skipped", "n_failed")
rows <- rbind(vb$nodes[, cols], ac$nodes[, cols])
rows <- rows[!duplicated(rows$node_id, fromLast = TRUE), ]
nt <- core$hssc$node_table
for (i in seq_len(nrow(rows))) {
  r <- rows[i, ]
  j <- which(nt$node_id == r$node_id)
  stopifnot(length(j) == 1L, abs(nt$alpha_star[j] - r$alpha_star) < 1e-12)
  nt$tested[j] <- isTRUE(r$tested)
  nt$reason_skipped[j] <- r$reason_skipped
  nt$significant[j] <- isTRUE(r$significant)
  if (isTRUE(r$tested)) {
    B <- r$valid_target; cb <- r$exceedances; bv <- r$b_valid
    nt$raw_p[j] <- r$raw_p
    nt$p_lower[j] <- (1 + cb) / (1 + B)
    nt$p_upper[j] <- (1 + cb + (B - bv)) / (1 + B)
    nt$b_valid[j] <- bv
    nt$early_stop_reason[j] <- r$early_stop_reason
    nt$n_valid_reps[j] <- bv
    nt$n_failed_reps[j] <- r$n_failed
  } else {
    nt$raw_p[j] <- NA_real_; nt$p_lower[j] <- NA_real_; nt$p_upper[j] <- NA_real_
    nt$b_valid[j] <- NA_integer_; nt$early_stop_reason[j] <- NA_character_
    nt$n_valid_reps[j] <- NA_integer_; nt$n_failed_reps[j] <- NA_integer_
  }
}

core$hssc$node_table <- nt
core$hssc$certified_regions <- regs
core$hssc_cert <- as.integer(lab)
core$cell_index$hssc_cert <- as.integer(lab)
sizes <- vapply(regs, function(r) length(r$spot_indices), integer(1))
if (!is.null(core$summary)) {
  core$summary$n_hssc_certified <- length(regs)
  core$summary$hssc_domain_sizes <- paste(sprintf("D%d=%d", seq_along(sizes), sizes), collapse = ", ")
}
core$floor_rerun <- list(
  note = paste("Published result with the 19 Nov valid-budget rerun and the 25 Nov attempt-cap rerun decisions;",
               "domain order", paste(ORDER, collapse = " ")),
  published_rds = file.path(pub_dir, "coad_xenium5k_results.rds"), rerun_nodes = rows, order = ORDER,
  created = format(Sys.time()))

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
saveRDS(core, file.path(OUT, "coad_xenium5k_results.rds"))
write.csv(nt, file.path(OUT, "coad_xenium5k_hssc_node_table.csv"), row.names = FALSE)
write.csv(core$cell_index, file.path(OUT, "coad_xenium5k_roi_cell_index.csv"), row.names = FALSE)
if (!is.null(core$summary)) write.csv(core$summary, file.path(OUT, "coad_xenium5k_summary.csv"), row.names = FALSE)
cat(sprintf("COAD: %d domains (%s); node rows updated: %s -> %s\n", length(regs),
            paste(sprintf("D%d=node %d (%d)", seq_along(ORDER), ORDER, sizes), collapse = ", "),
            paste(rows$node_id, collapse = " "), OUT))
