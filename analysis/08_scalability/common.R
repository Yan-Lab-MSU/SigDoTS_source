# Helpers shared by the scripts; sourced after config.R.

`%||%` <- function(a, b) if (!is.null(a)) a else b

setup_r_env <- function() {
  if (as.character(getRversion()) != EXPECTED_R) {
    stop(sprintf("R %s expected (module R-bundle-CRAN/2025.10-foss-2025a); this is R %s",
                 EXPECTED_R, getRversion()), call. = FALSE)
  }
  # The personal library (~/R) is dropped so that nothing installed there is picked up.
  home_lib <- normalizePath(file.path(Sys.getenv("HOME"), "R"), mustWork = FALSE)
  keep <- .libPaths()[!startsWith(normalizePath(.libPaths(), mustWork = FALSE), home_lib)]
  if (nzchar(R_LIB)) {
    if (!dir.exists(R_LIB)) stop("Library not found: ", R_LIB, call. = FALSE)
    keep <- c(R_LIB, keep)
  }
  .libPaths(keep)
  invisible(.libPaths())
}

check_threads <- function() {
  vals <- Sys.getenv(THREAD_VARS, unset = NA)
  if (any(is.na(vals)) || any(vals != "1")) {
    stop("Thread variables must all be 1: ",
         paste(sprintf("%s=%s", THREAD_VARS, vals), collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

check_code <- function() {
  paths <- file.path(REPO_ROOT, names(CODE_MD5))
  if (!all(file.exists(paths))) {
    stop("Missing code files: ", paste(names(CODE_MD5)[!file.exists(paths)], collapse = ", "), call. = FALSE)
  }
  got <- unname(tools::md5sum(paths))
  bad <- got != unname(CODE_MD5)
  if (any(bad)) {
    stop("Code checksum mismatch: ", paste(names(CODE_MD5)[bad], collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

make_design <- function() {
  rows <- list()
  i <- 0L
  for (set in names(SETS)) {
    for (k in seq_along(SIDES)) {
      for (rep_id in seq_len(N_REP)) {
        i <- i + 1L
        seed_design <- SEED_BASE + 1000L * N_TARGET[k] + rep_id
        rows[[i]] <- data.frame(
          index = i, set = set, q_signal = unname(SETS[set]),
          side = SIDES[k], n = SIDES[k]^2, n_target = N_TARGET[k], rep = rep_id,
          seed_design = seed_design, seed_latent = seed_design + 1L,
          seed_method = seed_design + 2L, seed_counts = seed_design + 3L,
          seed_scshc = seed_design + 4L,
          resource_group = if (SIDES[k] >= 100L) "large" else "small",
          stringsAsFactors = FALSE
        )
      }
    }
  }
  do.call(rbind, rows)
}

design_row <- function(index) {
  d <- make_design()
  if (!(index %in% d$index)) stop("No design row ", index, call. = FALSE)
  d[d$index == index, , drop = FALSE]
}

dataset_dir <- function(row) {
  file.path(OUT_DIR, "replicates", row$set, sprintf("n%05d_rep%d", row$n, row$rep))
}

vmhwm_mib <- function() {
  st <- tryCatch(readLines("/proc/self/status"), error = function(e) character())
  line <- grep("^VmHWM:", st, value = TRUE)
  if (length(line) != 1L) return(NA_real_)
  as.numeric(gsub("[^0-9]", "", line)) / 1024
}

# Elapsed (wall-clock) seconds of evaluating expr in the caller's frame.
timed_eval <- function(expr, envir = parent.frame()) {
  start <- proc.time()
  value <- eval(expr, envir = envir)
  el <- proc.time() - start
  list(value = value, elapsed = unname(el[["elapsed"]]))
}

write_record <- function(row, stage, fields) {
  rec <- data.frame(
    index = row$index, set = row$set, q_signal = row$q_signal, side = row$side, n = row$n,
    rep = row$rep, stage = stage,
    host = Sys.info()[["nodename"]],
    slurm_job_id = Sys.getenv("SLURM_JOB_ID", NA),
    slurm_array_job_id = Sys.getenv("SLURM_ARRAY_JOB_ID", NA),
    slurm_array_task_id = Sys.getenv("SLURM_ARRAY_TASK_ID", NA),
    cpus_per_task = Sys.getenv("SLURM_CPUS_PER_TASK", NA),
    r_version = as.character(getRversion()),
    finished_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    stringsAsFactors = FALSE
  )
  for (nm in names(fields)) rec[[nm]] <- fields[[nm]]
  path <- file.path(dataset_dir(row), sprintf("record_%s.csv", stage))
  write.csv(rec, path, row.names = FALSE)
  message(sprintf("[record] %s", path))
  invisible(rec)
}

package_versions <- function(pkgs) {
  vapply(pkgs, function(p) {
    v <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
    paste0(p, "=", v)
  }, character(1))
}
