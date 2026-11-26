#!/usr/bin/env Rscript

# Figure 1a: fixed-K domain detection under two global nulls.
# The first null has Matérn-3/2 dependence among spots; the matched comparison
# has identity spatial covariance. BANKSY, BayesSpace, PCA k-means, and DR-SC
# are each required to return K = 2 candidate domains.

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OMP_THREAD_LIMIT = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

invisible(utils::globalVariables(c(
  "domain", "lognorm_cpm", "method", "run_banksy_labels",
  "run_bayesspace_labels", "run_clustering", "simulate_counts_from_latent",
  "x", "y"
)))

env_int <- function(name, default) {
  value <- Sys.getenv(name, unset = NA_character_)
  if (is.na(value) || !nzchar(value)) return(as.integer(default))
  as.integer(value)
}

env_num <- function(name, default) {
  value <- Sys.getenv(name, unset = NA_character_)
  if (is.na(value) || !nzchar(value)) return(as.numeric(default))
  as.numeric(value)
}

command_args <- commandArgs(FALSE)
file_arg <- command_args[startsWith(command_args, "--file=")]
if (length(file_arg) == 0L) {
  stop("Run this figure generator with Rscript so its project path is known.")
}
script_path <- normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)
script_dir <- dirname(script_path)
project_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)

source(file.path(
  script_dir,
  "simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R"
))
source(file.path(
  script_dir,
  "spaSigClust_core_v0.2.4.1HC_bayesspace_utils.R"
))

# Local aliases make sourced dependencies explicit to static analysis.
simulate_counts_local <- get("simulate_counts_from_latent", mode = "function")
lognorm_cpm_local <- get("lognorm_cpm", mode = "function")
run_banksy_local <- get("run_banksy_labels", mode = "function")
run_bayesspace_local <- get("run_bayesspace_labels", mode = "function")
run_clustering_local <- get("run_clustering", mode = "function")

if (!requireNamespace("DR.SC", quietly = TRUE)) {
  stop(
    "Package 'DR.SC' is required for the Figure 1a DR-SC panel. ",
    "Install it before running this script."
  )
}

run_drsc_labels <- function(
  X,
  coords,
  q,
  seed = 1L,
  pca_dims = 15L,
  drsc_args = list()
) {
  X <- as.matrix(X)
  coords <- as.matrix(coords)
  if (nrow(X) != nrow(coords)) {
    stop("DR-SC requires X and coords to have the same number of rows.")
  }
  if (any(!is.finite(X)) || any(!is.finite(coords))) {
    stop("DR-SC received non-finite values in X or coords.")
  }

  latent_dims <- min(
    as.integer(drsc_args$latent_dims %||% pca_dims),
    ncol(X) - 1L,
    nrow(X) - 1L
  )
  if (latent_dims < 1L) {
    stop("DR-SC requires at least two spots and features.")
  }

  adjacency_args <- drsc_args$adjacency_args %||% list()
  if (is.null(adjacency_args$radius.upper)) {
    adjacency_args$radius.upper <- max(stats::dist(coords))
  }
  adjacency <- do.call(
    DR.SC::getAdj_auto,
    c(list(pos = coords), adjacency_args)
  )

  set.seed(as.integer(seed))
  fit_start <- proc.time()[3]
  fit <- suppressMessages(
    DR.SC::DR.SC_fit(
      X = X,
      K = as.integer(q),
      Adj_sp = adjacency,
      q = latent_dims,
      error.heter = drsc_args$error_heter %||% TRUE,
      beta_grid = drsc_args$beta_grid %||% seq(0.5, 5, by = 0.5),
      maxIter = as.integer(drsc_args$max_iter %||% 25L),
      epsLogLik = drsc_args$eps_loglik %||% 1e-5,
      verbose = isTRUE(drsc_args$verbose),
      maxIter_ICM = as.integer(drsc_args$max_iter_icm %||% 6L),
      approxPCA = drsc_args$approx_pca %||% TRUE,
      coreNum = 1L
    )
  )

  if (length(fit$Objdrsc) != 1L ||
      is.null(fit$Objdrsc[[1L]]$cluster)) {
    stop("DR-SC did not return one clustering for the requested K.")
  }
  labels <- as.integer(factor(fit$Objdrsc[[1L]]$cluster))
  if (length(labels) != nrow(X) || anyNA(labels)) {
    stop("DR-SC returned invalid cluster labels.")
  }

  list(
    labels = labels,
    method = "drsc",
    diagnostics = list(
      K_requested = as.integer(q),
      K_observed = length(unique(labels)),
      latent_dims = latent_dims,
      adjacency_nnz = Matrix::nnzero(adjacency),
      elapsed_seconds = proc.time()[3] - fit_start
    )
  )
}

# -------------------------------------------------------------------------
# Reproducible data, method, and export settings
# -------------------------------------------------------------------------

NX <- env_int("FIG1_NULL_NX", 20L)
NY <- env_int("FIG1_NULL_NY", 20L)
P <- env_int("FIG1_NULL_P", 2000L)
Q_SIGNAL <- env_int("FIG1_NULL_Q_SIGNAL", 200L)
RUN_DATE <- Sys.getenv("SPASIGCLUST_RUN_DATE", unset = "20260727")
K_INPUT <- 2L
PCA_DIMS <- env_int("FIG1_NULL_PCA_DIMS", 15L)
KERNEL <- "matern32"

SEED_DESIGN <- env_int("FIG1_NULL_SEED_DESIGN", 240406L)
SEED_LATENT <- env_int("FIG1_NULL_SEED_LATENT", SEED_DESIGN + 1L)
SEED_COUNTS <- env_int("FIG1_NULL_SEED_COUNTS", SEED_DESIGN + 3L)
SEED_METHOD <- env_int("FIG1_NULL_SEED_METHOD", SEED_DESIGN + 100L)

BANKSY_ARGS <- list(
  lambda = env_num("FIG1_BANKSY_LAMBDA", 0.2),
  k_geom = env_int("FIG1_BANKSY_K_GEOM", 15L),
  use_agf = FALSE,
  npcs = PCA_DIMS
)
BAYESSPACE_ARGS <- list(
  platform = "ST",
  init.method = "mclust",
  model = "t",
  nrep = env_int("FIG1_BAYESSPACE_NREP", 5000L),
  burn.in = env_int("FIG1_BAYESSPACE_BURNIN", 100L)
)
DRSC_ARGS <- list(
  latent_dims = env_int("FIG1_DRSC_LATENT_DIMS", PCA_DIMS),
  max_iter = env_int("FIG1_DRSC_MAX_ITER", 25L),
  max_iter_icm = env_int("FIG1_DRSC_MAX_ITER_ICM", 6L),
  approx_pca = TRUE,
  verbose = FALSE
)

# Full Paloma palette supplied for Figure 1. Because K = 2 here, the teal and
# coral endpoints are used to maximize contrast at the final panel size.
PALOMA <- c(
  muted_teal = "#83AF9B",
  sage_beige = "#C8C8A9",
  pale_yellow = "#F8DA8A",
  soft_peach = "#F7BF95",
  coral_pink = "#FE8CA1"
)
DOMAIN_COLOURS <- c(
  "True domain" = "#C8C8C8",
  "Detected 1" = unname(PALOMA["muted_teal"]),
  "Detected 2" = unname(PALOMA["coral_pink"])
)

FIGURE_WIDTH_MM <- 90 * 5 / 4
FIGURE_HEIGHT_MM <- 42
default_output_dir <- file.path(
  project_dir,
  "results",
  sprintf(
    "%s_spaSigClustHC_PoissonNULL_Figure1A_K2_p%d_v0.2.4.1",
    RUN_DATE,
    P
  )
)
output_dir <- Sys.getenv("SPASIGCLUST_OUTPUT_DIR", unset = default_output_dir)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  NX >= 2L, NY >= 2L, P >= 2L,
  Q_SIGNAL >= 1L, Q_SIGNAL <= P,
  PCA_DIMS >= 1L
)

# -------------------------------------------------------------------------
# Matched null simulations
# -------------------------------------------------------------------------

# This recreates the latent sampler with A_s = I_n. It uses the exact same
# feature covariance and latent Gaussian draws as the spatial null; only the
# spatial covariance changes from Matérn-3/2 to identity.
simulate_independent_null <- function(spatial_sim, seed_latent, seed_counts) {
  coords <- spatial_sim$coords
  n <- nrow(coords)
  p <- ncol(spatial_sim$X)
  sigma_f <- spatial_sim$design$sim0$Sigma_f

  set.seed(seed_latent)
  W0 <- matrix(rnorm(n * p), n, p)
  Z0 <- W0 * sqrt(sigma_f$sigma2)

  Wr <- matrix(rnorm(n * length(sigma_f$d)), n, length(sigma_f$d))
  Zr <- Wr %*%
    diag(sqrt(sigma_f$d), nrow = length(sigma_f$d)) %*%
    t(sigma_f$U)
  Z <- Z0 + Zr

  counts <- simulate_counts_local(Z, seed = seed_counts)
  X <- lognorm_cpm_local(counts$C)

  list(
    X = X,
    C_raw = counts$C,
    Z_latent = Z,
    lib_size = counts$lib_size,
    coords = coords,
    true_domain = rep(1L, n),
    scenario = "null_no_spatial_dependency",
    design = list(
      coords = coords,
      p = p,
      q_signal = Q_SIGNAL,
      kernel = "independent",
      sim0 = list(
        Sigma_s = diag(n),
        Sigma_f = sigma_f
      )
    )
  )
}

spatial_covariance_summary <- function(sim, covariance_type) {
  grid_step <- min(diff(sort(unique(sim$coords[, 1]))))
  if (identical(covariance_type, "identity")) {
    sigma_s <- sim$design$sim0$Sigma_s
    stopifnot(
      nrow(sigma_s) == nrow(sim$coords),
      max(abs(sigma_s - diag(nrow(sigma_s)))) < .Machine$double.eps
    )
    return(list(
      type = "identity",
      kernel = "none",
      length_scale = NA_real_,
      grid_step = grid_step,
      correlations = c(
        horizontal_vertical_neighbor = 0,
        diagonal_neighbor = 0,
        two_grid_steps = 0,
        five_grid_steps = 0
      ),
      max_absolute_off_diagonal = 0
    ))
  }

  ell <- sim$design$ell0
  matern32_cor <- function(distance) {
    scaled_distance <- sqrt(3) * distance / ell
    (1 + scaled_distance) * exp(-scaled_distance)
  }
  list(
    type = "spatially_correlated",
    kernel = KERNEL,
    length_scale = ell,
    grid_step = grid_step,
    length_scale_in_grid_steps = ell / grid_step,
    correlations = c(
      horizontal_vertical_neighbor = matern32_cor(grid_step),
      diagonal_neighbor = matern32_cor(sqrt(2) * grid_step),
      two_grid_steps = matern32_cor(2 * grid_step),
      five_grid_steps = matern32_cor(5 * grid_step)
    ),
    max_absolute_off_diagonal = max(abs(
      sim$design$sim0$Sigma_s - diag(nrow(sim$coords))
    ))
  )
}

message(sprintf(
  "[Figure 1a] Simulating matched global nulls: n=%d, p=%d, K_input=%d",
  NX * NY, P, K_INPUT
))
spatial_sim <- simulate_null_data(
  nx = NX,
  ny = NY,
  p = P,
  q_signal = Q_SIGNAL,
  kernel = KERNEL,
  seed_design = SEED_DESIGN,
  seed_latent = SEED_LATENT,
  seed_counts = SEED_COUNTS
)
spatial_sim$true_domain <- rep(1L, nrow(spatial_sim$coords))

independent_sim <- simulate_independent_null(
  spatial_sim = spatial_sim,
  seed_latent = SEED_LATENT,
  seed_counts = SEED_COUNTS
)

spatial_covariance <- spatial_covariance_summary(
  spatial_sim,
  covariance_type = "matern32"
)
independent_covariance <- spatial_covariance_summary(
  independent_sim,
  covariance_type = "identity"
)

message(sprintf(
  paste0(
    "[Figure 1a] Matérn-3/2 ell=%.6f (%.3f grid steps); ",
    "neighbor rho=%.3f, diagonal rho=%.3f, two-step rho=%.3f"
  ),
  spatial_covariance$length_scale,
  spatial_covariance$length_scale_in_grid_steps,
  spatial_covariance$correlations["horizontal_vertical_neighbor"],
  spatial_covariance$correlations["diagonal_neighbor"],
  spatial_covariance$correlations["two_grid_steps"]
))
message("[Figure 1a] Independent null: Sigma_s = I; all off-diagonal rho = 0.")

# -------------------------------------------------------------------------
# Shared clustering, plotting, and export helpers
# -------------------------------------------------------------------------

make_bayesspace_coords <- function(coords) {
  # BayesSpace's ST neighborhood builder expects integer lattice row/column
  # indices; the simulation stores the same regular grid on a 0--1 scale.
  cbind(
    x = match(coords[, 1], sort(unique(coords[, 1]))),
    y = match(coords[, 2], sort(unique(coords[, 2])))
  )
}

run_domain_methods <- function(sim, scenario_label, require_all_k = TRUE) {
  bayesspace_coords <- make_bayesspace_coords(sim$coords)

  message(sprintf("[%s] Running BANKSY...", scenario_label))
  banksy <- run_banksy_local(
    X = sim$X,
    coords = sim$coords,
    q = K_INPUT,
    seed = SEED_METHOD,
    pca_dims = PCA_DIMS,
    banksy_args = BANKSY_ARGS,
    allow_fallback = FALSE
  )

  message(sprintf("[%s] Running BayesSpace...", scenario_label))
  bayesspace <- run_bayesspace_local(
    X = sim$X,
    coords = bayesspace_coords,
    q = K_INPUT,
    seed = SEED_METHOD,
    pca_dims = PCA_DIMS,
    bayesspace_args = BAYESSPACE_ARGS,
    allow_fallback = FALSE
  )

  message(sprintf("[%s] Running PCA k-means...", scenario_label))
  kmeans_result <- run_clustering_local(
    X = sim$X,
    coords = sim$coords,
    q = K_INPUT,
    cluster_method = "kmeans",
    seed = SEED_METHOD,
    pca_dims = PCA_DIMS,
    allow_fallback = FALSE
  )

  message(sprintf("[%s] Running DR-SC...", scenario_label))
  drsc <- run_drsc_labels(
    X = sim$X,
    coords = sim$coords,
    q = K_INPUT,
    seed = SEED_METHOD,
    pca_dims = PCA_DIMS,
    drsc_args = DRSC_ARGS
  )

  method_results <- list(
    BANKSY = banksy,
    BayesSpace = bayesspace,
    `k-means` = kmeans_result,
    `DR-SC` = drsc
  )
  expected_methods <- c(
    BANKSY = "banksy",
    BayesSpace = "bayesspace",
    `k-means` = "kmeans",
    `DR-SC` = "drsc"
  )
  returned_k <- setNames(integer(length(method_results)), names(method_results))

  for (method_name in names(method_results)) {
    result <- method_results[[method_name]]
    n_labels <- length(unique(result$labels))
    returned_k[method_name] <- n_labels
    if (!identical(result$method, unname(expected_methods[method_name]))) {
      stop(sprintf(
        "%s did not use its requested implementation (reported method: %s).",
        method_name, result$method
      ))
    }
    if (n_labels != K_INPUT) {
      mismatch_message <- sprintf(
        "%s returned %d domains, but K_input=%d.",
        method_name, n_labels, K_INPUT
      )
      if (require_all_k) stop(mismatch_message)
      warning(mismatch_message, call. = FALSE)
    }
    message(sprintf(
      "[%s] %s sizes: %s",
      scenario_label,
      method_name,
      paste(as.integer(table(result$labels)), collapse = ", ")
    ))
  }

  list(
    results = method_results,
    bayesspace_coords = bayesspace_coords,
    returned_k = returned_k
  )
}

# Cluster numbers are arbitrary. Reassign 1/2 by increasing x-centroid only
# to keep the same colours spatially oriented across maps.
relabel_left_to_right <- function(labels, coords) {
  labels <- as.character(labels)
  cluster_ids <- unique(labels)
  centres <- vapply(
    cluster_ids,
    function(cluster_id) mean(coords[labels == cluster_id, 1]),
    numeric(1)
  )
  ordered_ids <- cluster_ids[order(centres, cluster_ids)]
  label_map <- setNames(seq_along(ordered_ids), ordered_ids)
  as.integer(unname(label_map[labels]))
}

build_source_data <- function(sim, method_run) {
  data.frame(
    spot_id = seq_len(nrow(sim$coords)),
    x = sim$coords[, 1],
    y = sim$coords[, 2],
    true_domain = 1L,
    BANKSY = relabel_left_to_right(
      method_run$results$BANKSY$labels,
      sim$coords
    ),
    BayesSpace = relabel_left_to_right(
      method_run$results$BayesSpace$labels,
      sim$coords
    ),
    kmeans = relabel_left_to_right(
      method_run$results$`k-means`$labels,
      sim$coords
    ),
    DRSC = relabel_left_to_right(
      method_run$results$`DR-SC`$labels,
      sim$coords
    ),
    stringsAsFactors = FALSE
  )
}

build_plot_data <- function(source_df, returned_k, label_as_returned = FALSE) {
  method_label <- function(method_name) {
    k_value <- unname(returned_k[method_name])
    if (label_as_returned) {
      sprintf("%s\nreturned K = %d", method_name, k_value)
    } else {
      sprintf("%s\nK = %d", method_name, k_value)
    }
  }
  panel_specs <- list(
    list(
      method = "Ground truth\nK = 1",
      labels = rep("True domain", nrow(source_df))
    ),
    list(
      method = method_label("BANKSY"),
      labels = paste("Detected", source_df$BANKSY)
    ),
    list(
      method = method_label("BayesSpace"),
      labels = paste("Detected", source_df$BayesSpace)
    ),
    list(
      method = method_label("k-means"),
      labels = paste("Detected", source_df$kmeans)
    ),
    list(
      method = method_label("DR-SC"),
      labels = paste("Detected", source_df$DRSC)
    )
  )

  plot_df <- do.call(rbind, lapply(panel_specs, function(spec) {
    data.frame(
      spot_id = source_df$spot_id,
      x = source_df$x,
      y = source_df$y,
      method = spec$method,
      domain = spec$labels,
      stringsAsFactors = FALSE
    )
  }))
  plot_df$method <- factor(
    plot_df$method,
    levels = vapply(panel_specs, `[[`, character(1), "method")
  )
  plot_df$domain <- factor(
    plot_df$domain,
    levels = c("True domain", "Detected 1", "Detected 2")
  )
  plot_df
}

nature_theme <- function(base_size = 7) {
  theme_bw(base_size = base_size) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "grey35", linewidth = 0.3),
      strip.background = element_blank(),
      strip.text = element_text(
        size = base_size,
        face = "bold",
        lineheight = 0.92,
        margin = margin(b = 1.2)
      ),
      plot.title = element_text(
        size = base_size,
        face = "bold",
        hjust = 0,
        margin = margin(b = 2)
      ),
      plot.margin = margin(1.5, 1.5, 1.5, 1.5),
      panel.spacing.x = grid::unit(1.4, "mm"),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = base_size),
      legend.key = element_blank(),
      legend.key.width = grid::unit(2.8, "mm"),
      legend.key.height = grid::unit(2.8, "mm"),
      legend.spacing.x = grid::unit(0.8, "mm"),
      legend.margin = margin(t = 1)
    )
}

build_figure <- function(plot_df, title) {
  ggplot(
    plot_df,
    aes(x = .data$x, y = .data$y, fill = .data$domain)
  ) +
    geom_point(
      shape = 21,
      size = 0.78,
      stroke = 0.14,
      colour = "white"
    ) +
    facet_wrap(vars(.data$method), nrow = 1) +
    scale_fill_manual(
      values = DOMAIN_COLOURS,
      breaks = names(DOMAIN_COLOURS),
      drop = FALSE
    ) +
    scale_x_continuous(expand = expansion(mult = 0.025)) +
    scale_y_continuous(expand = expansion(mult = 0.025)) +
    coord_fixed(clip = "off") +
    labs(title = title) +
    guides(fill = guide_legend(
      nrow = 1,
      byrow = TRUE,
      override.aes = list(size = 2.1, colour = "grey70", stroke = 0.15)
    )) +
    nature_theme()
}

export_figure <- function(
  output_stem,
  figure,
  plot_df,
  source_df,
  sim,
  covariance,
  method_run
) {
  pdf_path <- paste0(output_stem, ".pdf")
  csv_path <- paste0(output_stem, ".csv")
  rds_path <- paste0(output_stem, ".rds")

  ggsave(
    filename = pdf_path,
    plot = figure,
    device = "pdf",
    width = FIGURE_WIDTH_MM / 25.4,
    height = FIGURE_HEIGHT_MM / 25.4,
    units = "in"
  )
  write.csv(source_df, csv_path, row.names = FALSE)
  saveRDS(
    list(
      source_format = "Figure 1a global-null domain maps v2",
      plotted_data = plot_df,
      source_data = source_df,
      simulation = list(
        scenario = sim$scenario,
        n = nrow(sim$X),
        p = ncol(sim$X),
        q_signal = Q_SIGNAL,
        spatial_covariance = covariance,
        bayesspace_lattice_coords = method_run$bayesspace_coords,
        seeds = list(
          design = SEED_DESIGN,
          latent = SEED_LATENT,
          counts = SEED_COUNTS,
          method = SEED_METHOD
        )
      ),
      methods = list(
        K_input = K_INPUT,
        returned_K = method_run$returned_k,
        pca_dims = PCA_DIMS,
        BANKSY = method_run$results$BANKSY$diagnostics,
        BayesSpace = method_run$results$BayesSpace$diagnostics,
        kmeans = method_run$results$`k-means`$diagnostics,
        DRSC = method_run$results$`DR-SC`$diagnostics
      ),
      palette = PALOMA,
      plotted_colours = DOMAIN_COLOURS,
      export = list(
        width_mm = FIGURE_WIDTH_MM,
        height_mm = FIGURE_HEIGHT_MM,
        device = "pdf"
      )
    ),
    rds_path
  )

  message(sprintf("[Figure 1a] PDF: %s", pdf_path))
  message(sprintf("[Figure 1a] Source CSV: %s", csv_path))
  message(sprintf("[Figure 1a] Source RDS: %s", rds_path))
  invisible(list(pdf = pdf_path, csv = csv_path, rds = rds_path))
}

# -------------------------------------------------------------------------
# Run both null scenarios
# -------------------------------------------------------------------------

spatial_methods <- run_domain_methods(
  sim = spatial_sim,
  scenario_label = "Spatial null",
  require_all_k = TRUE
)
spatial_source <- build_source_data(spatial_sim, spatial_methods)
spatial_plot_data <- build_plot_data(
  spatial_source,
  returned_k = spatial_methods$returned_k
)
spatial_figure <- build_figure(
  spatial_plot_data,
  title = "a  Domain-detection tools return K = 2 splits under a global null"
)
spatial_paths <- export_figure(
  output_stem = file.path(output_dir, "Figure1A_null_domain_detection"),
  figure = spatial_figure,
  plot_df = spatial_plot_data,
  source_df = spatial_source,
  sim = spatial_sim,
  covariance = spatial_covariance,
  method_run = spatial_methods
)

independent_methods <- run_domain_methods(
  sim = independent_sim,
  scenario_label = "Independent null",
  require_all_k = FALSE
)
independent_source <- build_source_data(independent_sim, independent_methods)
independent_plot_data <- build_plot_data(
  independent_source,
  returned_k = independent_methods$returned_k,
  label_as_returned = TRUE
)
independent_figure <- build_figure(
  independent_plot_data,
  title = "a  Requested K = 2 under an independent global null"
)
independent_paths <- export_figure(
  output_stem = file.path(
    output_dir,
    "Figure1A_null_domain_detection_no_spatial_dependency"
  ),
  figure = independent_figure,
  plot_df = independent_plot_data,
  source_df = independent_source,
  sim = independent_sim,
  covariance = independent_covariance,
  method_run = independent_methods
)

# -------------------------------------------------------------------------
# Figure 1b: why smooth null structure and naive testing create false evidence
# -------------------------------------------------------------------------

wald_fixed_labels <- function(scores, labels) {
  labels <- as.integer(factor(labels))
  if (length(unique(labels)) != 2L) {
    stop("The fixed-label Wald illustration requires exactly two groups.")
  }
  left <- scores[labels == 1L, , drop = FALSE]
  right <- scores[labels == 2L, , drop = FALSE]
  mean_left <- colMeans(left)
  mean_right <- colMeans(right)
  difference <- mean_left - mean_right
  residual_left <- sweep(left, 2, mean_left)
  residual_right <- sweep(right, 2, mean_right)
  pooled_covariance <- (
    crossprod(residual_left) + crossprod(residual_right)
  ) / (nrow(left) + nrow(right) - 2L)
  contrast_covariance <- (
    1 / nrow(left) + 1 / nrow(right)
  ) * pooled_covariance
  statistic <- as.numeric(
    t(difference) %*% solve(contrast_covariance, difference)
  )
  degrees_freedom <- ncol(scores)
  log_p <- stats::pchisq(
    statistic,
    df = degrees_freedom,
    lower.tail = FALSE,
    log.p = TRUE
  )
  list(
    statistic = statistic,
    degrees_freedom = degrees_freedom,
    log_p = log_p,
    minus_log10_p = -log_p / log(10),
    group_sizes = table(labels),
    mean_difference = difference,
    pooled_covariance = pooled_covariance
  )
}

select_spatially_patterned_genes <- function(X, nx, ny, n_select = 2L) {
  if (nrow(X) != nx * ny) {
    stop("The expression matrix does not match the configured spatial grid.")
  }
  grid_index <- matrix(seq_len(nrow(X)), nrow = nx, ncol = ny)
  edges <- rbind(
    cbind(c(grid_index[seq_len(nx - 1L), ]), c(grid_index[2:nx, ])),
    cbind(c(grid_index[, seq_len(ny - 1L)]), c(grid_index[, 2:ny]))
  )
  centered <- scale(X, center = TRUE, scale = FALSE)
  denominator <- colSums(centered^2)
  edge_products <- colSums(
    centered[edges[, 1], , drop = FALSE] *
      centered[edges[, 2], , drop = FALSE]
  )
  morans_i <- nrow(X) / nrow(edges) * edge_products / denominator
  morans_i[!is.finite(morans_i)] <- -Inf
  selected <- order(morans_i, decreasing = TRUE)[seq_len(n_select)]
  list(
    selected = selected,
    morans_i = morans_i,
    edges = edges,
    rule = "Top observed genes by four-neighbour Moran's I"
  )
}

panel_b_pca <- stats::prcomp(
  spatial_sim$X,
  center = TRUE,
  scale. = FALSE,
  rank. = PCA_DIMS
)
panel_b_scores <- panel_b_pca$x[, seq_len(PCA_DIMS), drop = FALSE]
panel_b_labels <- spatial_source$BANKSY
panel_b_wald <- wald_fixed_labels(panel_b_scores, panel_b_labels)
panel_b_gene_selection <- select_spatially_patterned_genes(
  X = spatial_sim$X,
  nx = NX,
  ny = NY,
  n_select = 2L
)
panel_b_gene_ids <- panel_b_gene_selection$selected
panel_b_gene_labels <- paste("Gene", panel_b_gene_ids)

panel_b_spots <- data.frame(
  spot_id = seq_len(nrow(spatial_sim$coords)),
  x = spatial_sim$coords[, 1],
  y = spatial_sim$coords[, 2],
  PC1 = panel_b_scores[, 1],
  PC2 = panel_b_scores[, 2],
  gene_1_id = panel_b_gene_ids[1],
  gene_1_expression = spatial_sim$X[, panel_b_gene_ids[1]],
  gene_2_id = panel_b_gene_ids[2],
  gene_2_expression = spatial_sim$X[, panel_b_gene_ids[2]],
  BANKSY = panel_b_labels,
  true_population_domain = 1L,
  stringsAsFactors = FALSE
)

panel_b_maps <- rbind(
  data.frame(
    panel_b_spots[, c("spot_id", "x", "y")],
    feature = panel_b_gene_labels[1],
    score = panel_b_spots$gene_1_expression -
      mean(panel_b_spots$gene_1_expression),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel_b_spots[, c("spot_id", "x", "y")],
    feature = panel_b_gene_labels[2],
    score = panel_b_spots$gene_2_expression -
      mean(panel_b_spots$gene_2_expression),
    stringsAsFactors = FALSE
  )
)
panel_b_maps$feature <- factor(
  panel_b_maps$feature,
  levels = panel_b_gene_labels
)
panel_b_map_limit <- max(abs(panel_b_maps$score))

panel_b_centroids <- aggregate(
  cbind(PC1, PC2) ~ BANKSY,
  data = panel_b_spots,
  FUN = mean
)
panel_b_centroids$domain <- paste("Detected", panel_b_centroids$BANKSY)

panel_b_null_x_max <- stats::qchisq(
  0.9995,
  df = panel_b_wald$degrees_freedom
)
panel_b_null_curve <- data.frame(
  statistic = seq(0, panel_b_null_x_max, length.out = 500L)
)
panel_b_null_curve$density <- stats::dchisq(
  panel_b_null_curve$statistic,
  df = panel_b_wald$degrees_freedom
)
panel_b_cutoff <- stats::qchisq(
  0.95,
  df = panel_b_wald$degrees_freedom
)

message(sprintf(
  paste0(
    "[Figure 1b] BANKSY fixed-label Wald: W=%.3f, df=%d, ",
    "-log10(p)=%.3f"
  ),
  panel_b_wald$statistic,
  panel_b_wald$degrees_freedom,
  panel_b_wald$minus_log10_p
))
message(sprintf(
  "[Figure 1b] Spatial maps use %s (Moran's I: %.3f, %.3f).",
  paste(panel_b_gene_labels, collapse = " and "),
  panel_b_gene_selection$morans_i[panel_b_gene_ids[1]],
  panel_b_gene_selection$morans_i[panel_b_gene_ids[2]]
))

panel_b_theme <- function(base_size = 7) {
  theme_bw(base_size = base_size) +
    theme(
      text = element_text(size = base_size, colour = "black"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size),
      plot.title = element_text(
        size = base_size,
        face = "bold",
        hjust = 0,
        margin = margin(b = 1.2, unit = "mm")
      ),
      plot.subtitle = element_text(
        size = base_size,
        hjust = 0,
        margin = margin(b = 1, unit = "mm")
      ),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size, face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey92", linewidth = 0.2),
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size),
      legend.key.height = grid::unit(2.5, "mm"),
      legend.key.width = grid::unit(4.5, "mm"),
      plot.margin = margin(1.2, 1.2, 1.2, 1.2, unit = "mm")
    )
}

build_panel_b_map <- function(feature, show_legend = FALSE) {
  map_plot <- ggplot(
    panel_b_maps[panel_b_maps$feature == feature, ],
    aes(x = .data$x, y = .data$y, colour = .data$score)
  ) +
    geom_point(size = 0.85) +
    facet_wrap(vars(.data$feature)) +
    scale_colour_distiller(
      palette = "RdBu",
      direction = 1,
      limits = c(-panel_b_map_limit, panel_b_map_limit),
      name = "Centered score"
    ) +
    scale_x_continuous(expand = expansion(mult = 0.025)) +
    scale_y_continuous(expand = expansion(mult = 0.025)) +
    coord_fixed() +
    labs(x = NULL, y = NULL) +
    panel_b_theme() +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank()
    )

  if (show_legend) {
    map_plot +
      guides(colour = guide_colourbar(
        title.position = "top",
        barwidth = grid::unit(22, "mm"),
        barheight = grid::unit(2.2, "mm")
      )) +
      theme(
        legend.position = "bottom",
        legend.title = element_text(hjust = 0.5)
      )
  } else {
    map_plot + theme(legend.position = "none")
  }
}

panel_b_map_1 <- build_panel_b_map(panel_b_gene_labels[1], show_legend = TRUE)
panel_b_map_2 <- build_panel_b_map(panel_b_gene_labels[2])

panel_b_scatter <- ggplot(
  panel_b_spots,
  aes(
    x = .data$PC1,
    y = .data$PC2,
    colour = factor(.data$BANKSY),
    shape = factor(.data$BANKSY)
  )
) +
  geom_point(size = 0.7, alpha = 0.55, stroke = 0.25) +
  geom_line(
    data = panel_b_centroids,
    aes(x = .data$PC1, y = .data$PC2, group = 1),
    inherit.aes = FALSE,
    colour = "black",
    linetype = "dashed",
    linewidth = 0.45
  ) +
  geom_point(
    data = panel_b_centroids,
    aes(
      x = .data$PC1,
      y = .data$PC2,
      fill = factor(.data$BANKSY)
    ),
    inherit.aes = FALSE,
    shape = 21,
    size = 2,
    stroke = 0.5,
    colour = "black"
  ) +
  scale_colour_manual(
    values = c(
      "1" = unname(PALOMA["muted_teal"]),
      "2" = unname(PALOMA["coral_pink"])
    ),
    labels = c("Detected 1", "Detected 2"),
    name = NULL
  ) +
  scale_fill_manual(
    values = c(
      "1" = unname(PALOMA["muted_teal"]),
      "2" = unname(PALOMA["coral_pink"])
    ),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c("1" = 16, "2" = 17),
    labels = c("Detected 1", "Detected 2"),
    name = NULL
  ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "PC1",
    y = "PC2"
  ) +
  guides(
    colour = guide_legend(nrow = 1, byrow = TRUE),
    shape = guide_legend(nrow = 1, byrow = TRUE)
  ) +
  panel_b_theme() +
  theme(
    aspect.ratio = 1,
    legend.position = "bottom",
    legend.spacing.x = grid::unit(1, "mm")
  )

panel_b_null_plot <- ggplot(
  panel_b_null_curve,
  aes(x = .data$statistic, y = .data$density)
) +
  geom_area(fill = unname(PALOMA["sage_beige"]), alpha = 0.75) +
  geom_line(linewidth = 0.55, colour = "black") +
  geom_vline(
    xintercept = panel_b_cutoff,
    linetype = "dashed",
    linewidth = 0.45,
    colour = "grey35"
  ) +
  annotate(
    "text",
    x = panel_b_cutoff,
    y = max(panel_b_null_curve$density) * 0.04,
    label = "5% cutoff",
    angle = 90,
    hjust = 0,
    vjust = -0.35,
    size = 7 / ggplot2::.pt
  ) +
  annotate(
    "segment",
    x = panel_b_null_x_max * 0.66,
    xend = panel_b_null_x_max * 0.98,
    y = max(panel_b_null_curve$density) * 0.72,
    yend = max(panel_b_null_curve$density) * 0.72,
    arrow = grid::arrow(length = grid::unit(1.3, "mm")),
    linewidth = 0.5,
    colour = unname(PALOMA["coral_pink"])
  ) +
  annotate(
    "text",
    x = panel_b_null_x_max * 0.98,
    y = max(panel_b_null_curve$density) * 0.96,
    label = sprintf(
      "Observed W = %.0f\n(off-scale)",
      panel_b_wald$statistic
    ),
    hjust = 1,
    vjust = 1,
    size = 7 / ggplot2::.pt,
    colour = "black"
  ) +
  scale_x_continuous(
    limits = c(0, panel_b_null_x_max),
    expand = expansion(mult = c(0, 0.015))
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.04))
  ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Wald statistic",
    y = "Density"
  ) +
  panel_b_theme() +
  theme(
    aspect.ratio = 1,
    legend.position = "none"
  )

panel_b_figure <- wrap_plots(
  panel_b_map_1,
  panel_b_map_2,
  panel_b_scatter,
  panel_b_null_plot,
  nrow = 1,
  widths = rep(1, 4)
)

panel_b_width_mm <- 180
panel_b_height_mm <- 55
panel_b_stem <- file.path(
  output_dir,
  "Figure1B_spatial_dependence_naive_testing"
)
panel_b_pdf <- paste0(panel_b_stem, ".pdf")
panel_b_csv <- paste0(panel_b_stem, ".csv")
panel_b_rds <- paste0(panel_b_stem, ".rds")

ggsave(
  filename = panel_b_pdf,
  plot = panel_b_figure,
  device = "pdf",
  width = panel_b_width_mm / 25.4,
  height = panel_b_height_mm / 25.4,
  units = "in",
  limitsize = FALSE
)
write.csv(panel_b_spots, panel_b_csv, row.names = FALSE)
saveRDS(
  list(
    source_format = "Figure 1b spatial-dependence mechanism v3",
    spots = panel_b_spots,
    maps = panel_b_maps,
    centroids = panel_b_centroids,
    fixed_label_null = panel_b_null_curve,
    fixed_label_wald = panel_b_wald,
    cutoff_0.05 = panel_b_cutoff,
    pca = list(
      dimensions = PCA_DIMS,
      rotation = panel_b_pca$rotation[, seq_len(PCA_DIMS), drop = FALSE],
      standard_deviations = panel_b_pca$sdev[seq_len(PCA_DIMS)]
    ),
    mapped_genes = list(
      ids = panel_b_gene_ids,
      labels = panel_b_gene_labels,
      morans_i = panel_b_gene_selection$morans_i[panel_b_gene_ids],
      selection_rule = panel_b_gene_selection$rule
    ),
    simulation = list(
      scenario = "spatially correlated global null",
      spatial_covariance = spatial_covariance,
      seeds = list(
        design = SEED_DESIGN,
        latent = SEED_LATENT,
        counts = SEED_COUNTS,
        method = SEED_METHOD
      )
    ),
    method = list(
      upstream = "BANKSY",
      K_input = K_INPUT,
      diagnostics = spatial_methods$results$BANKSY$diagnostics
    ),
    palette = list(
      paloma = PALOMA,
      map = "RColorBrewer RdBu"
    ),
    export = list(
      width_mm = panel_b_width_mm,
      height_mm = panel_b_height_mm,
      device = "pdf"
    )
  ),
  panel_b_rds
)

message(sprintf("[Figure 1b] PDF: %s", panel_b_pdf))
message(sprintf("[Figure 1b] Source CSV: %s", panel_b_csv))
message(sprintf("[Figure 1b] Source RDS: %s", panel_b_rds))
