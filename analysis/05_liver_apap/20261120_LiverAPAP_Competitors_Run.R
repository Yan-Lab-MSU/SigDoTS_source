#!/usr/bin/env Rscript
# 20261120_LiverAPAP_Competitors_Run.R
#
# Liver injury Visium: competitors on the same sections as the SigDoTS runs (follow-up requested by Guanao, 20 Nov:
# "Yes, run competitors"). Design fixed here before any run; reported for K0 8 and 12 (K0 4 dropped, 20 Nov).
#   HC-Wald  the paper's run_wald_on_tree (26 Aug script) on SigDoTS's own input (PRsp scores) and candidate tree
#            (from <section>_K<K0>_result.rds), alpha 0.05, 15 PCs; as in the DLPFC12 runs
#   scSHC    the June script's run_scshc_on_counts on the raw counts of the same 2,000 genes, with SigDoTS's k-means
#            candidate labels, alpha 0.05, 15 PCs; as in the DLPFC12 runs
#   CHOIR    its own clustering (Petersen et al., Nat Genet 2025), once per section: raw counts of all detected genes of
#            the same spots, Seurat::NormalizeData defaults, CHOIR() defaults (alpha 0.05, random_seed 1), 8 cores;
#            clusters = the CHOIR_clusters_0.05 column; as in the DLPFC12 CHOIR runs
# Tasks (Slurm array 1-18): 1-12 HC-Wald + scSHC for 6 sections x K0 {8, 12}; 13-18 CHOIR for the 6 sections.
# Output: results/20261119_v0.2.5.2fast_LiverAPAP/competitors/<section>_K<K0>_wald_scshc.csv (labels per spot) and
#         <section>_CHOIR.csv; a finished task is skipped.

`%||%` <- function(a, b) if (!is.null(a)) a else b
suppressPackageStartupMessages({ library(Matrix) })
ROOT  <- "/mnt/research/Yan_Lab/Projects/SigDoTS"
FAST  <- file.path(ROOT, "scripts", "20261118_sigdots_v0.2.5.2fast_code")
PAPER <- file.path(ROOT, "scripts", "20261118_sigdots_v0.2.5.2_code")
JUNE  <- file.path(ROOT, "scripts", "20261118_DLPFC12_june_scripts")
INP   <- file.path(ROOT, "data", "20261119_LiverAPAP", "inputs")
RAW   <- file.path(ROOT, "data", "20261119_LiverAPAP", "raw")
RES   <- file.path(ROOT, "results", "20261119_v0.2.5.2fast_LiverAPAP")
OUT   <- file.path(RES, "competitors"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(file.path(ROOT, "software", "R-4.5.1_library"), .libPaths()))
SECTIONS <- c("24h_m1", "24h_m2", "48h_m4", "48h_m5", "72h_m1", "72h_m2")
tasks <- rbind(expand.grid(K0 = c(8L, 12L), section = SECTIONS, method = "wald_scshc", stringsAsFactors = FALSE)[, c(2, 1, 3)],
               data.frame(section = SECTIONS, K0 = NA_integer_, method = "CHOIR"))
args <- commandArgs(trailingOnly = TRUE)
tid <- if (length(args) >= 1L) as.integer(args[1]) else as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", NA))
stopifnot(is.finite(tid), tid >= 1L, tid <= nrow(tasks))
SEC <- tasks$section[tid]; K0 <- tasks$K0[tid]; METHOD <- tasks$method[tid]
say <- function(fmt, ...) message(sprintf("[%s %s %s] %s", format(Sys.time(), "%H:%M:%S"), METHOD, SEC, sprintf(fmt, ...)))
inp <- readRDS(file.path(INP, sprintf("section_%s.rds", SEC)))

if (METHOD == "wald_scshc") {
  f_out <- file.path(OUT, sprintf("%s_K%d_wald_scshc.csv", SEC, K0))
  if (file.exists(f_out)) { cat("done already, skipped\n"); quit(save = "no") }
  md5_ok <- function(f, h) identical(unname(tools::md5sum(f)), h)
  F_L6 <- file.path(JUNE, "20260625_v0.2.4_DLPFC_Task3_Discovery_LAYER6_BANKSY.R")
  F_AUG <- file.path(PAPER, "20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_p2000_wBaselineandWald.R")
  stopifnot(md5_ok(F_L6, "bfebc7d43f16e1974c44344929ce17df"), md5_ok(F_AUG, "9b20c9d823c0dd89e56f0ce64b75f18f"))
  eval_functions <- function(file, names) {
    for (e in parse(file, keep.source = FALSE))
      if (is.call(e) && identical(as.character(e[[1]]), "<-") && is.name(e[[2]]) && as.character(e[[2]]) %in% names)
        eval(e, envir = globalenv())
    miss <- names[!vapply(names, exists, logical(1), mode = "function")]
    if (length(miss)) stop("missing helpers: ", paste(miss, collapse = ", "))
  }
  # 20 Nov fix: the June scSHC helper reads the global flag have_scshc (defined at the top of the June script and of
  # 20261118_v0.2.5.2_DLPFC12_Run.R); the first submission (job 21446843) lacked it, so every scSHC call failed
  # ("object 'have_scshc' not found"). Those outputs were moved to competitors/failed_have_scshc_21446843/.
  have_scshc <- requireNamespace("scSHC", quietly = TRUE)
  if (!have_scshc) stop("scSHC is not installed in this library.")
  source(file.path(FAST, "spaSigClust_core_v0.2.5.2HC_wrapper.R"))
  ensure_spasigclust_hc_dependencies(script_dir = FAST)
  eval_functions(F_L6, c("prepare_scshc_counts", "parse_scshc_node_pval", "run_scshc_on_counts"))
  eval_functions(F_AUG, c("wald_node_pvalue", "run_wald_on_tree", "build_wald_certified"))
  r <- readRDS(file.path(RES, sprintf("%s_K%d_result.rds", SEC, K0)))
  X <- as.matrix(inp$X); tree <- r$result$observed_tree; cand <- r$candidate
  stopifnot(identical(as.integer(cand), as.integer(tree$bayesspace$labels)), nrow(X) == length(cand))
  t0 <- proc.time()[["elapsed"]]
  w <- tryCatch(run_wald_on_tree(X, tree, alpha = 0.05, d_pca = 15L, n_total = nrow(X)), error = function(e) e)
  t1 <- proc.time()[["elapsed"]]
  sc <- tryCatch(run_scshc_on_counts(as.matrix(inp$counts), as.character(cand), alpha = 0.05, num_pcs = 15L),
                 error = function(e) e)
  t2 <- proc.time()[["elapsed"]]
  if (inherits(w, "error")) say("HC-Wald error: %s", conditionMessage(w))
  if (inherits(sc, "error")) say("scSHC error: %s", conditionMessage(sc))
  out <- data.frame(spot_id = inp$spot_id, candidate = cand, sigdots = r$domain,
                    wald = if (inherits(w, "error")) NA_integer_ else as.integer(factor(w$certified)),
                    scshc = if (inherits(sc, "error")) NA_integer_ else as.integer(factor(sc$certified)))
  root <- tree$root_id
  attr_row <- data.frame(section = SEC, K0 = K0,
    wald_root_p = if (inherits(w, "error")) NA_real_ else w$node_table$wald_p[w$node_table$node_id == root][1],
    scshc_root_p = if (inherits(sc, "error")) NA_real_ else (sc$root_p %||% NA_real_),
    wald_error = if (inherits(w, "error")) conditionMessage(w) else NA_character_,
    scshc_error = if (inherits(sc, "error")) conditionMessage(sc) else NA_character_,
    wald_seconds = round(t1 - t0, 1), scshc_seconds = round(t2 - t1, 1))
  write.csv(attr_row, sub("\\.csv$", "_summary.csv", f_out), row.names = FALSE)
  write.csv(out, paste0(f_out, ".tmp"), row.names = FALSE); invisible(file.rename(paste0(f_out, ".tmp"), f_out))
  say("K0 %d: SigDoTS K %d | HC-Wald K %s | scSHC K %s", K0, length(unique(r$domain)),
      format(length(unique(out$wald))), format(length(unique(out$scshc))))
} else {
  suppressPackageStartupMessages({ library(Seurat); library(CHOIR); library(hdf5r) })
  f_out <- file.path(OUT, sprintf("%s_CHOIR.csv", SEC))
  if (file.exists(f_out)) { cat("done already, skipped\n"); quit(save = "no") }
  h <- H5File$new(file.path(RAW, sprintf("Visium_%s_raw_feature_bc_matrix.h5", SEC)), mode = "r"); g <- h[["matrix"]]
  M <- sparseMatrix(i = g[["indices"]][] + 1L, p = g[["indptr"]][], x = as.numeric(g[["data"]][]),
                    dims = as.integer(g[["shape"]][]))
  rownames(M) <- make.unique(as.character(g[["features/name"]][])); colnames(M) <- as.character(g[["barcodes"]][])
  h$close_all()
  bc <- sub("_1$", "-1", sub(paste0("^t_", SEC, "_"), "", inp$spot_id))
  j <- match(bc, colnames(M)); stopifnot(!anyNA(j))
  C <- M[, j, drop = FALSE]; colnames(C) <- inp$spot_id; C <- C[Matrix::rowSums(C) > 0, , drop = FALSE]   # genes x spots
  say("%d spots, %d detected genes", ncol(C), nrow(C))
  set.seed(1)
  so <- CreateSeuratObject(counts = C, project = SEC)
  so <- NormalizeData(so, verbose = FALSE)
  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch(CHOIR(so, n_cores = 8L, verbose = TRUE), error = function(e) e)
  secs <- proc.time()[["elapsed"]] - t0
  if (inherits(res, "error")) {
    write.csv(data.frame(spot_id = inp$spot_id, choir = NA_character_, error = conditionMessage(res)), f_out, row.names = FALSE)
    quit(save = "no", status = 1)
  }
  col <- grep("^CHOIR_clusters_", colnames(res@meta.data), value = TRUE); stopifnot(length(col) >= 1L)
  lab <- as.character(res@meta.data[inp$spot_id, col[1]])
  write.csv(data.frame(spot_id = inp$spot_id, choir = lab, choir_column = col[1], seconds = round(secs)),
            paste0(f_out, ".tmp"), row.names = FALSE); invisible(file.rename(paste0(f_out, ".tmp"), f_out))
  say("CHOIR K %d in %.0f s", length(unique(lab)), secs)
  writeLines(capture.output(sessionInfo()), file.path(OUT, sprintf("%s_CHOIR_sessionInfo.txt", SEC)))
}
