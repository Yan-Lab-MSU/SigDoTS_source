# Settings for the runtime and peak-memory benchmark against lattice size.
# Every script runs from this folder. Paths are relative to the repository root.

TASK_DIR <- normalizePath(getwd(), mustWork = TRUE)
REPO_ROOT <- normalizePath(file.path(TASK_DIR, "..", ".."), mustWork = TRUE)
# Output folder; set SCALABILITY_OUT to write elsewhere.
OUT_DIR <- Sys.getenv("SCALABILITY_OUT", unset = file.path(TASK_DIR, "output"))

# SigDoTS v0.2.5.2 and the lattice simulator, checked by md5 before every run.
CORE_DIR <- file.path(REPO_ROOT, "sigdots_core", "v0.2.5.2")
SIM_DIR <- file.path(REPO_ROOT, "sigdots_core", "simulator")
CODE_MD5 <- c(
  "sigdots_core/v0.2.5.2/spaSigClust_core_v0.2.5.2.R" = "ecea007521048784f303734b3d549b25",
  "sigdots_core/v0.2.5.2/spaSigClust_core_v0.2.5.2HC_wrapper.R" = "54e1f691f8b7c19075ba3b2aa8df6beb",
  "sigdots_core/v0.2.5.2/spaSigClust_core_v0.2.5.2HC_tree_utils.R" = "98042a563be651c1b12774cb30d682f8",
  "sigdots_core/v0.2.5.2/spaSigClust_core_v0.2.5.2HC_bayesspace_utils.R" = "31bea832c06338a27688eb8b33bbce75",
  "sigdots_core/simulator/simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R" =
    "f937dc62d9f006b3d78129a7f218005d"
)

# R 4.5.1 with scSHC 0.1.0 and igraph >= 2. Set SIGDOTS_R_LIB to a library that is searched first.
EXPECTED_R <- "4.5.1"
R_LIB <- Sys.getenv("SIGDOTS_R_LIB", unset = "")
THREAD_VARS <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "FLEXIBLAS_NUM_THREADS", "MKL_NUM_THREADS")

# Three-domain alternative of the Fig. 2 simulations on six square lattices, two datasets per lattice.
SIDES <- c(20L, 30L, 40L, 50L, 71L, 100L)
N_TARGET <- c(400L, 900L, 1600L, 2500L, 5000L, 10000L)
N_REP <- 2L
SETS <- c(q200 = 200L)
P <- 2000L
DELTA <- 1.3
KERNEL <- "matern32"
SEED_BASE <- 240406L
# seed_design = SEED_BASE + 1000 * n_target + rep; latent, method, counts and scSHC use seed_design + 1, 2, 3, 4.

# Method settings, as in the Fig. 2 simulations; every method runs on one core.
K0 <- 5L
ALPHA <- 0.05
B_MIN <- 10L
B_MAX <- 50L
PVALUE_METHOD <- "bootstrap"
NORMAL_N_INITIAL <- 10L
NORMAL_N_REFINE <- 50L
KNN_GRAPH <- 6L
N_COMP_MIN <- 0.05
TREE_PCA_DIMS <- 15L
WALD_PCA_DIMS <- 15L
MIN_NODE_SIZE <- 20L
MIN_CHILD_SIZE <- 8L
CLUSTER_METHOD <- "kmeans"
NULL_ARGS <- list(kernel = KERNEL, r_cap = 30L, strict = FALSE, allow_fallback = TRUE)
N_CORES <- 1L

JOB_NAME <- "fig2i_onecore"  # must equal --job-name in run_timing.slurm
STAGES <- c("generate", "sigdots", "hcwald", "scshc")
METHOD_OF_STAGE <- c(sigdots = "SigDoTS", hcwald = "HC-Wald", scshc = "scSHC")
