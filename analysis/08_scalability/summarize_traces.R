# Summarises the 0.01-s memory trace of every method step and checks that the memory is held by one process.
#   Rscript --vanilla summarize_traces.R        (after collect.R)
# Writes tables/memtrace_summary.csv and validation/onecore_gates.csv.

source("config.R")
source("common.R")

trace_dir <- file.path(OUT_DIR, "accounting", "memtrace")
tab_dir <- file.path(OUT_DIR, "tables")
val_dir <- file.path(OUT_DIR, "validation")
per <- read.csv(file.path(tab_dir, "timing_per_dataset.csv"), stringsAsFactors = FALSE)
collect_gates <- read.csv(file.path(val_dir, "gates.csv"), stringsAsFactors = FALSE)

bind_fill <- function(lst) {
  cols <- unique(unlist(lapply(lst, names)))
  do.call(rbind, lapply(lst, function(x) { for (cc in setdiff(cols, names(x))) x[[cc]] <- NA; x[cols] }))
}
trace_path <- function(rec) {
  file.path(trace_dir, sprintf("%s_%s_%s_%s.memtrace.csv", JOB_NAME, rec$slurm_array_job_id,
                               rec$slurm_array_task_id, rec$stage))
}
summarise_trace <- function(path) {
  if (!file.exists(path)) return(NULL)
  tr <- utils::read.csv(path, colClasses = c("numeric", "numeric", "numeric"))
  tr <- tr[is.finite(tr$t_epoch_s) & is.finite(tr$bytes), , drop = FALSE]
  if (nrow(tr) < 2L) return(NULL)
  t <- tr$t_epoch_s - tr$t_epoch_s[1]
  gaps <- diff(t)
  data.frame(
    n_samples = nrow(tr), duration_s = max(t),
    median_interval_s = stats::median(gaps), max_interval_s = max(gaps),
    peak_mib = max(tr$bytes) / 1024^2,
    max_nprocs = max(tr$nprocs, na.rm = TRUE),
    share_samples_over_3_procs = mean(tr$nprocs > 3, na.rm = TRUE),
    stringsAsFactors = FALSE)
}

meth <- per[per$stage %in% names(METHOD_OF_STAGE) & per$status != "missing", , drop = FALSE]
ms <- bind_fill(lapply(seq_len(nrow(meth)), function(i) {
  rec <- meth[i, ]
  base <- data.frame(index = rec$index, set = rec$set, n = rec$n, rep = rec$rep, method = rec$method,
                     elapsed_sec = rec$elapsed_sec, step_peak_mib = rec$step_peak_mib, vmhwm_mib = rec$vmhwm_mib,
                     trace = basename(trace_path(rec)), stringsAsFactors = FALSE)
  s <- summarise_trace(trace_path(rec))
  if (is.null(s)) cbind(base, trace_found = FALSE) else cbind(base, trace_found = TRUE, s)
}))
write.csv(ms, file.path(tab_dir, "memtrace_summary.csv"), row.names = FALSE)

# A step holds the shell, the sampler and R (3 processes). R's short helper commands at start-up and exit may add
# more; the check requires that the step total stays within 50 MiB of the R process's own peak and that extra
# processes appear in at most 5% of readings.
found <- ms[ms$trace_found %in% TRUE, , drop = FALSE]
gates <- data.frame(
  gate = c("collect_gates_pass", "trace_for_every_method_step", "samples_every_0.01s",
           "trace_peak_equals_step_peak", "one_process_holds_the_memory"),
  pass = c(
    all(collect_gates$pass),
    nrow(ms) > 0 && all(ms$trace_found %in% TRUE),
    nrow(found) > 0 && all(found$median_interval_s <= 0.02 & found$max_interval_s <= 0.5),
    nrow(found) > 0 && all(abs(found$peak_mib - found$step_peak_mib) < 1e-6),
    nrow(found) > 0 && all(found$step_peak_mib <= found$vmhwm_mib + 50) &&
      all(found$share_samples_over_3_procs <= 0.05)
  ),
  detail = c(
    collect_gates$status[1],
    sprintf("%d of %d method steps with a trace", sum(ms$trace_found %in% TRUE), nrow(ms)),
    sprintf("median interval %.4f-%.4f s, longest gap %.3f s", min(found$median_interval_s),
            max(found$median_interval_s), max(found$max_interval_s)),
    sprintf("largest difference %.3g MiB", max(abs(found$peak_mib - found$step_peak_mib))),
    sprintf("step total minus the R process's peak: %+.0f to %+.0f MiB; extra processes in at most %.1f%% of readings (largest count %d)",
            min(found$step_peak_mib - found$vmhwm_mib), max(found$step_peak_mib - found$vmhwm_mib),
            100 * max(found$share_samples_over_3_procs), as.integer(max(found$max_nprocs)))
  ),
  stringsAsFactors = FALSE)
gates$status <- if (all(gates$pass)) "COMPLETE" else "PROVISIONAL"
write.csv(gates, file.path(val_dir, "onecore_gates.csv"), row.names = FALSE)
print(gates)
message(sprintf("[traces] %s; tables in %s", gates$status[1], tab_dir))
