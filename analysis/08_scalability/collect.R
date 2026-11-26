# Collects the per-stage records and the step memory peaks into tables, and checks the run.
#   Rscript --vanilla collect.R
# Writes tables/timing_per_dataset.csv, tables/timing_summary.csv, tables/accuracy_per_dataset.csv and
# validation/gates.csv. A missing or failed element marks the run PROVISIONAL; nothing is filled in.

source("config.R")
source("common.R")

design <- make_design()
tab_dir <- file.path(OUT_DIR, "tables")
val_dir <- file.path(OUT_DIR, "validation")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(val_dir, recursive = TRUE, showWarnings = FALSE)

read_mempeak <- function(array_job, task_id, stage) {
  if (is.na(array_job) || is.na(task_id)) return(list(bytes = NA_real_, cgroup = NA_character_))
  path <- file.path(TASK_DIR, "logs", sprintf("%s_%s_%s_%s.mempeak", JOB_NAME, array_job, task_id, stage))
  if (!file.exists(path)) return(list(bytes = NA_real_, cgroup = NA_character_))
  lines <- readLines(path, warn = FALSE)
  num <- suppressWarnings(as.numeric(lines[grepl("^[0-9]+$", lines)]))
  cg <- sub("^cgroup ", "", lines[grepl("^cgroup ", lines)])
  list(bytes = if (length(num)) max(num) else NA_real_, cgroup = if (length(cg)) cg[1] else NA_character_)
}

rows <- list()
for (i in seq_len(nrow(design))) {
  r <- design[i, ]
  ddir <- dataset_dir(r)
  for (stage in STAGES) {
    path <- file.path(ddir, sprintf("record_%s.csv", stage))
    if (!file.exists(path)) {
      rows[[length(rows) + 1L]] <- data.frame(index = r$index, set = r$set, q_signal = r$q_signal,
        side = r$side, n = r$n, rep = r$rep, stage = stage, status = "missing",
        stringsAsFactors = FALSE)
      next
    }
    rec <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    mp <- read_mempeak(rec$slurm_array_job_id, rec$slurm_array_task_id, stage)
    rec$step_peak_mib <- mp$bytes / 1024^2
    rec$step_cgroup <- mp$cgroup
    rows[[length(rows) + 1L]] <- rec
  }
}
all_cols <- unique(unlist(lapply(rows, names)))
per <- do.call(rbind, lapply(rows, function(x) {
  for (cc in setdiff(all_cols, names(x))) x[[cc]] <- NA
  x[all_cols]
}))
per$method <- unname(METHOD_OF_STAGE[per$stage])
per$method[per$stage == "generate"] <- "generate"
first_cols <- c("index", "set", "q_signal", "side", "n", "rep", "stage", "method", "status",
                "elapsed_sec", "step_peak_mib", "vmhwm_mib", "K", "ari", "host",
                "slurm_array_job_id", "slurm_array_task_id")
per <- per[order(per$index, match(per$stage, STAGES)),
           c(intersect(first_cols, names(per)), setdiff(names(per), first_cols))]
write.csv(per, file.path(tab_dir, "timing_per_dataset.csv"), row.names = FALSE)

meth <- per[per$stage != "generate" & per$status %in% "ok", , drop = FALSE]
summ <- do.call(rbind, lapply(split(meth, list(meth$set, meth$n, meth$method), drop = TRUE), function(d) {
  data.frame(set = d$set[1], q_signal = d$q_signal[1], n = d$n[1], side = d$side[1],
             method = d$method[1], n_datasets = nrow(d),
             mean_elapsed_sec = mean(d$elapsed_sec), sd_elapsed_sec = stats::sd(d$elapsed_sec),
             mean_step_peak_mib = mean(d$step_peak_mib), sd_step_peak_mib = stats::sd(d$step_peak_mib),
             mean_vmhwm_mib = mean(d$vmhwm_mib), sd_vmhwm_mib = stats::sd(d$vmhwm_mib),
             K_values = paste(d$K, collapse = "/"),
             ari_values = paste(sprintf("%.3f", d$ari), collapse = "/"),
             stringsAsFactors = FALSE)
}))
if (!is.null(summ)) {
  summ <- summ[order(summ$set, summ$n, match(summ$method, METHOD_OF_STAGE)), ]
  write.csv(summ, file.path(tab_dir, "timing_summary.csv"), row.names = FALSE)
}
acc_cols <- intersect(c("index", "set", "n", "rep", "method", "status", "K", "ari", "ari_candidates",
                        "root_p", "n_tested", "n_significant", "b_valid_tested",
                        "B_max_effective_tested", "early_stop_tested", "n_failed_reps_total",
                        "backends_tested", "backend_fallback"), names(meth))
write.csv(meth[, acc_cols], file.path(tab_dir, "accuracy_per_dataset.csv"), row.names = FALSE)

# Run checks.
judge <- per
sig <- judge[judge$stage == "sigdots", , drop = FALSE]
gates <- data.frame(
  gate = c("all_stages_ok", "sigdots_exact_backend_only", "no_failed_null_replicates",
           "sigdots_cores_and_pvalue_method", "step_peak_recorded", "step_cgroup_is_a_step"),
  pass = c(
    nrow(judge) > 0 && all(judge$status == "ok"),
    nrow(sig) > 0 && all(!is.na(sig$backends_tested) & !grepl("vecchia", sig$backends_tested, ignore.case = TRUE) &
                         (is.na(sig$backend_fallback) | sig$backend_fallback == "")),
    nrow(sig) > 0 && all(sig$n_failed_reps_total == 0),
    nrow(sig) > 0 && all(sig$n_cores == N_CORES & sig$pvalue_method == PVALUE_METHOD),
    all(is.finite(judge$step_peak_mib[judge$stage != "generate"])),
    all(grepl("step_", judge$step_cgroup[judge$stage != "generate"]))
  ),
  detail = c(
    sprintf("%d of %d stage records ok", sum(judge$status == "ok"), nrow(judge)),
    paste(unique(sig$backends_tested), collapse = ", "),
    sprintf("failed replicates over all tested nodes: %s", paste(sig$n_failed_reps_total, collapse = "/")),
    paste(unique(paste(sig$n_cores, sig$pvalue_method)), collapse = ", "),
    sprintf("%d method rows without a step peak", sum(!is.finite(judge$step_peak_mib[judge$stage != "generate"]))),
    paste(unique(sub("/[^/]*$", "", judge$step_cgroup[judge$stage != "generate"])), collapse = ", ")
  ),
  stringsAsFactors = FALSE
)
gates$status <- if (all(gates$pass)) "COMPLETE" else "PROVISIONAL"
write.csv(gates, file.path(val_dir, "gates.csv"), row.names = FALSE)
print(gates)
if (!is.null(summ)) print(summ[, c("set", "n", "method", "n_datasets", "mean_elapsed_sec",
                                   "sd_elapsed_sec", "mean_step_peak_mib", "mean_vmhwm_mib",
                                   "K_values", "ari_values")])
message(sprintf("[collect] %s; tables in %s", gates$status[1], tab_dir))
