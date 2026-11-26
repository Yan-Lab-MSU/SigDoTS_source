# Writes the design table, the source checksums and the package versions to <output>/manifests/.
# Run once before submit.sh; refuses to overwrite.
#   Rscript --vanilla prepare.R

source("config.R")
source("common.R")
setup_r_env()
check_code()

man_dir <- file.path(OUT_DIR, "manifests")
dir.create(man_dir, recursive = TRUE, showWarnings = FALSE)
design_path <- file.path(man_dir, "design.csv")
sums_path <- file.path(man_dir, "source_checksums.csv")
pkg_path <- file.path(man_dir, "package_versions.txt")
if (any(file.exists(c(design_path, sums_path, pkg_path)))) {
  stop("Declaration already written; not overwriting: ", man_dir, call. = FALSE)
}

design <- make_design()
write.csv(design, design_path, row.names = FALSE)

task_files <- c("config.R", "common.R", "run_step.R", "methods_from_20260826.R", "collect.R",
                "makeplot_panel_i.R", "run_timing.slurm", "run_summary.slurm", "submit.sh",
                "prepare.R", "step.sh", "memsampler.sh", "summarize_traces.R")
files <- c(file.path(TASK_DIR, task_files), file.path(REPO_ROOT, names(CODE_MD5)))
sums <- data.frame(file = c(task_files, names(CODE_MD5)),
                   md5 = unname(tools::md5sum(files)),
                   bytes = file.size(files), stringsAsFactors = FALSE)
write.csv(sums, sums_path, row.names = FALSE)

pk <- c("igraph", "Matrix", "RANN", "MASS", "irlba", "scSHC", "ggplot2", "parallel")
writeLines(c(sprintf("R %s", getRversion()), paste("libPaths:", paste(.libPaths(), collapse = " | ")),
             package_versions(pk),
             vapply(pk, function(p) {
               lib <- tryCatch(dirname(dirname(system.file(package = p))), error = function(e) "")
               paste0(p, " from ", lib)
             }, character(1))),
           pkg_path)
message("[prepare] wrote ", design_path, ", ", sums_path, ", ", pkg_path)
print(design[, c("index", "set", "side", "n", "rep", "seed_design", "resource_group")])
