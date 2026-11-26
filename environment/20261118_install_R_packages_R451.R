# 20261118_install_R_packages_R451.R
# Installs the packages SigDoTS v0.2.5.2 needs on top of the HPCC module
# R-bundle-CRAN/2025.10-foss-2025a (R 4.5.1) into software/R-4.5.1_library.
#
# Bioconductor 3.21 (as on jsb1) cannot be selected here: BiocManager refuses
# because the module's CRAN packages are newer (it asks to downgrade 599).
# So the containers come from Bioconductor 3.22, and the two packages that set
# BANKSY's numerics match jsb1 exactly: Banksy 1.4.0 (from the 3.21 source
# tarball) and irlba 2.3.7 (CRAN).
# Run (dev node, needs internet):
#   module --force purge; module load R-bundle-CRAN/2025.10-foss-2025a
#   Rscript scripts/20261118_install_R_packages_R451.R > software/20261118_install_R451.log 2>&1

lib <- "/mnt/research/Yan_Lab/Projects/SigDoTS/software/R-4.5.1_library"
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 8L)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", lib = lib)
}

# Dependencies (Bioconductor 3.22 and CRAN).
deps <- c("SingleCellExperiment", "SummarizedExperiment", "SpatialExperiment",
          "S4Vectors", "scuttle", "scran", "GpGp", "RcppHNSW", "leidenAlg",
          "uwot", "sccore", "aricode", "dbscan", "mclust", "data.table",
          "RcppHungarian")
missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  BiocManager::install(missing, version = "3.22", ask = FALSE, update = FALSE, lib = lib)
}

# irlba 2.3.7 as on jsb1 (the module has 2.3.5.1; CRAN's current is newer).
if (!identical(as.character(packageVersion("irlba")), "2.3.7")) {
  install.packages("https://cran.r-project.org/src/contrib/Archive/irlba/irlba_2.3.7.tar.gz",
                   repos = NULL, type = "source", lib = lib)
}

# Banksy 1.4.0 as on jsb1, from the Bioconductor 3.21 source tarball.
tgz <- file.path(tempdir(), "Banksy_1.4.0.tar.gz")
download.file("https://bioconductor.org/packages/3.21/bioc/src/contrib/Banksy_1.4.0.tar.gz",
              tgz, mode = "wb")
install.packages(tgz, repos = NULL, type = "source", lib = lib)

check <- c("Banksy", "irlba", deps, "RANN", "igraph", "Matrix")
for (p in check) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) "MISSING")
  cat(sprintf("%-22s %s\n", p, v))
}
writeLines(capture.output(sessionInfo()),
           "/mnt/research/Yan_Lab/Projects/SigDoTS/software/20261118_R451_sessionInfo.txt")
cat("install done\n")
