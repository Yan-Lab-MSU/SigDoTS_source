# 20261118_install_R_packages_R451_DLPFC.R
# Adds to software/R-4.5.1_library what task #5 (DLPFC, 12 sections) needs on top of
# 20261118_install_R_packages_R451.R: spatialLIBD (data), scSHC (same commit as jsb1 and the
# R 4.3.2 library: igrabski/sc-SHC 2671f6ee), CHOIR (corceslab/CHOIR) and their dependencies.
# Run on a dev node (needs internet):
#   module --force purge; module load R-bundle-CRAN/2025.10-foss-2025a
#   Rscript scripts/20261118_install_R_packages_R451_DLPFC.R > software/20261118_install_R451_DLPFC.log 2>&1

lib <- "/mnt/research/Yan_Lab/Projects/SigDoTS/software/R-4.5.1_library"
.libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 8L)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", lib = lib)

bioc <- c("spatialLIBD", "ExperimentHub", "SpatialExperiment", "scran", "scuttle")
miss <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) BiocManager::install(miss, version = "3.22", ask = FALSE, update = FALSE, lib = lib)

if (!requireNamespace("scSHC", quietly = TRUE)) {
  remotes::install_github("igrabski/sc-SHC", ref = "2671f6ee", lib = lib, upgrade = "never",
                          dependencies = TRUE)
}
if (!requireNamespace("CHOIR", quietly = TRUE)) {
  remotes::install_github("corceslab/CHOIR", lib = lib, upgrade = "never", dependencies = TRUE)
}

for (p in c("spatialLIBD", "scSHC", "CHOIR", "Seurat", "Banksy", "irlba", "scran")) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) "MISSING")
  cat(sprintf("%-14s %s\n", p, v))
}
cat("install done\n")
