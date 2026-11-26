#!/usr/bin/env Rscript
# 20261120_LiverBaseline_Run.R
#
# Healthy mouse liver Visium baseline (GSE236424 untreated adult x4; GSE192741 healthy x4 + standard diet x1): SigDoTS on
# one section at one K0, settings identical to 20261119_LiverAPAP_Run.R. Plan fixed 20 Nov before any run (Notion §8;
# Dropbox Documentation/20261119_LiverAPAP_Plan.md, baseline section). Input from 20261120_LiverBaseline_Prepare.R.
# Settings: the fast version (options(sigdots.fast = TRUE), scripts/20261118_sigdots_v0.2.5.2fast_code/); PRsp input
#   from 20261119_LiverAPAP_Prepare.R; candidates and tree as in #1: k-means, tree k_nn 6, n_comp_min 0.05, 15 PCs,
#   minimum node/child 20/8 spots; bootstrap B 20-120 with the v0.2.5.2 node budget (cap 5000); alpha 0.05;
#   Matern 3/2 kNN5 kernel, r_cap 30; seed 1. K0 in {8, 12}. One round: no other variants.
# Tasks (Slurm array 1-18): 9 sections (sections.csv order) x K0 = 8, 12.
# Usage: Rscript 20261120_LiverBaseline_Run.R <section> <K0>   or as an array task.
# Output: results/20261120_v0.2.5.2fast_LiverBaseline/<section>_K<K0>_result.rds, _node_table.csv, _spots.csv,
#         _summary.txt (written last; a task whose summary exists is skipped, so a requeued task is safe).

ROOT  <- "/mnt/research/Yan_Lab/Projects/SigDoTS"
PAPER <- file.path(ROOT, "scripts", "20261118_sigdots_v0.2.5.2fast_code")   # fast version
INP   <- file.path(ROOT, "data", "20261120_LiverBaseline", "inputs")
OUT   <- file.path(ROOT, "results", "20261120_v0.2.5.2fast_LiverBaseline")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(file.path(ROOT, "software", "R-4.5.1_library"), .libPaths()))
thr <- Sys.getenv(c("FLEXIBLAS_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"))
if (any(thr != "1")) stop("Set FLEXIBLAS_NUM_THREADS, OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1.")

SECTIONS <- read.csv(file.path(INP, "sections.csv"))$section; stopifnot(length(SECTIONS) == 9L); K0S <- c(8L, 12L)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 2L) {
  SEC <- args[1]; K0 <- as.integer(args[2])
} else {
  t <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", NA)); stopifnot(is.finite(t), t >= 1L, t <= 18L)
  SEC <- SECTIONS[(t - 1L) %/% 2L + 1L]; K0 <- K0S[(t - 1L) %% 2L + 1L]
}
stopifnot(SEC %in% SECTIONS, K0 >= 2L)
B_MAX <- as.integer(Sys.getenv("SIGDOTS_B_MAX", "120"))           # smoke test only: smaller
N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8"))
tag <- sprintf("%s_K%d%s", SEC, K0, if (B_MAX != 120L) sprintf("_smokeB%d", B_MAX) else "")
f_sum <- file.path(OUT, paste0(tag, "_summary.txt"))
if (file.exists(f_sum)) { cat("done already, skipped\n"); quit(save = "no") }
say <- function(fmt, ...) message(sprintf("[%s %s] %s", format(Sys.time(), "%H:%M:%S"), tag, sprintf(fmt, ...)))

source(file.path(PAPER, "spaSigClust_core_v0.2.5.2HC_wrapper.R"))
ensure_spasigclust_hc_dependencies(script_dir = PAPER)
options(sigdots.fast = TRUE)

inp <- readRDS(file.path(INP, sprintf("section_%s.rds", SEC)))
X <- as.matrix(inp$X); coords <- as.matrix(inp$coords)
stopifnot(nrow(X) == nrow(coords), identical(rownames(X), inp$spot_id))
say("section %s: %d spots x %d PRsp PCs (%s); K0 %d; B 20-%d; %d workers", SEC, nrow(X), ncol(X),
    paste(inp$prsp$pcs_kept, collapse = " "), K0, B_MAX, N_CORES)

t0 <- proc.time()[["elapsed"]]
set.seed(1L)
res <- spa_sigtest_multicluster(
  X = X, coords = coords, K0 = K0, B_min = 20L, B_max = B_MAX, bootstrap_B_max_cap = 5000L,
  alpha = 0.05, k_nn = 6L, n_comp_min = 0.05, ci_pca_dims = 15L,
  min_node_size = 20L, min_child_size = 8L, seed = 1L,
  cluster_method = "kmeans", bayesspace_args = list(),
  null_args = list(kernel = "matern32", r_cap = 30L, strict = FALSE, allow_fallback = TRUE),
  verbose = TRUE, script_dir = PAPER, n_cores = N_CORES, pvalue_method = "bootstrap")
elapsed <- proc.time()[["elapsed"]] - t0

domain <- integer(nrow(X))
for (k in seq_along(res$certified_regions)) domain[res$certified_regions[[k]]$spot_indices] <- k
cand <- res$observed_tree$bayesspace$labels
nt <- res$node_table
saveRDS(list(result = res, domain = domain, candidate = cand, section = SEC, K0 = K0, B_max = B_MAX,
             elapsed_seconds = elapsed, n_cores = N_CORES, prsp = inp$prsp),
        file.path(OUT, paste0(tag, "_result.rds")))
write.csv(nt, file.path(OUT, paste0(tag, "_node_table.csv")), row.names = FALSE)
write.csv(data.frame(spot_id = inp$spot_id, x = coords[, 1], y = coords[, 2], umi_total = inp$umi_total,
                     eta = inp$eta, candidate = cand, domain = domain),
          file.path(OUT, paste0(tag, "_spots.csv")), row.names = FALSE)
sizes <- vapply(res$certified_regions, function(r) length(r$spot_indices), integer(1))
lines <- c(sprintf("finished %s on %s", format(Sys.time()), Sys.info()[["nodename"]]),
           sprintf("section %s, spots %d, PRsp PCs %d, K0 %d, B 20-%d, workers %d", SEC, nrow(X), ncol(X), K0,
                   B_MAX, N_CORES),
           sprintf("wall time %.2f h", elapsed / 3600),
           sprintf("retained domains %d: %s", length(sizes), paste(sort(sizes, decreasing = TRUE), collapse = " ")),
           sprintf("nodes tested %d; null replicates drawn %d", sum(nt$tested, na.rm = TRUE), sum(nt$b_valid, na.rm = TRUE)))
writeLines(lines, f_sum); cat(lines, sep = "\n")
say("done")
