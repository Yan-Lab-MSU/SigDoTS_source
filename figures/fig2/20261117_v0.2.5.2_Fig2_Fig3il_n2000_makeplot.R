#!/usr/bin/env Rscript

# Publication-level figures for the 20260826 n=2000 Poisson simulation results
# (v0.2.5.2).
#
# 20261117 copy for the revised main figures (Figure 2 a-h and Figure 3 i-l at 2,000 units, bootstrap):
# scripts/20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_makeplot.R (md5 c3c1a5ac...) with only these changes:
#   - output to results/figures/simulation/20261117/{Fig2,Fig3}/ instead of the 26 Aug figure folder;
#   - SigDoTS is the only SigDoTS variant in the main figures, so it is labelled "SigDoTS" (not "SigDoTS (MC
#     bootstrap)") in the main-figure colour (Darjeeling1, as the current main Figure 2), not the darkened one;
#   - the main section writes the Figure 2 panels to Fig2/ and the unbalanced-size panels (n1 = 18 example,
#     ARI / K by n1) to Fig3/; the plotting functions and inputs are unchanged.
# This script only reads exported CSV results and writes publication PDFs plus
# matching source-data files into one figure-tracking directory.
# nolint start: object_usage_linter

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(wesanderson)
})

invisible(utils::globalVariables(c(
  "ari_hssc_certified", "ari_observed", "ari_scshc_certified",
  "ari_wald_certified", "delta", "empirical", "label", "match_true_k_hssc",
  "match_true_k_scshc", "match_true_k_wald", "mean", "mean_v", "method",
  "mem_hssc_mb", "mem_scshc_mb", "mem_wald_mb", "metric", "n1_d1",
  "n_actual", "n_factor", "n_hssc_certified",
  "n_scshc_certified", "n_wald_certified", "ref", "rejection_rate", "rep",
  "sd", "sd_v", "theoretical", "time_hssc_sec", "time_scshc_sec",
  "time_wald_sec", "value", "y", "yint", "ymax", "ymin"
)))

`%||%` <- function(a, b) if (!is.null(a)) a else b

project_dir <- "/home/guanao/Projects/spaSigClust"
results_root <- file.path(project_dir, "results")
FIG_ROOT <- file.path(results_root, "figures", "simulation", "20261117")
FIG2_DIR <- file.path(FIG_ROOT, "Fig2")
FIG3_DIR <- file.path(FIG_ROOT, "Fig3")
for (d in c(FIG2_DIR, FIG3_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
figure_dir <- FIG2_DIR

input_dirs <- list(
  alt_baseline_k3 = file.path(
    results_root,
    "20260826_spaSigClustHC_PoissonALT_n2000_p2000q200_wBaselineWald_v0.2.5.2"
  ),
  alt_baseline_k5 = file.path(
    results_root,
    "20260826_spaSigClustHC_PoissonALT_n2000_p2000q200_wBaselineWald_v0.2.5.2_Kture=5"
  ),
  null_baseline = file.path(
    results_root,
    "20260826_spaSigClustHC_PoissonNULL_n2000_p2000_wBaselineWald_v0.2.5.2"
  ),
  alt_uneven_size = file.path(
    results_root,
    "20260826_spaSigClustHC_PoissonALT_n2000_p2000q200_wBaselineWald_UnevenSize_v0.2.5.2"
  ),
  alt_vary_delta = file.path(
    results_root,
    "20260826_spaSigClustHC_PoissonALT_n2000_p2000q200_wBaselineWald_v0.2.5.2_varyDelta"
  )
)

BASE_SIZE <- 7
TEXT_SIZE_MM <- BASE_SIZE / 2.845276
ALPHA_COLOUR <- "#666666"

SIG_BOOTSTRAP <- "SigDoTS"
legacy_method_levels <- c("Observed", "SigDoTS", "HC-Wald", "scSHC")
legacy_method_colours <- setNames(
  wes_palette("Darjeeling1", length(legacy_method_levels), type = "discrete"),
  legacy_method_levels
)
blend_colour <- function(colour, target, amount) {
  grDevices::colorRampPalette(c(colour, target), space = "Lab")(101L)[
    1L + round(100 * amount)
  ]
}
method_levels <- c("Observed", SIG_BOOTSTRAP, "HC-Wald", "scSHC")
null_method_levels <- c(SIG_BOOTSTRAP, "HC-Wald", "scSHC")
method_axis_labels <- setNames(method_levels, method_levels)
method_axis_labels[SIG_BOOTSTRAP] <- "SigDoTS"
method_colours <- c(
  Observed = unname(legacy_method_colours["Observed"]),
  setNames(unname(legacy_method_colours["SigDoTS"]), SIG_BOOTSTRAP),
  `HC-Wald` = unname(legacy_method_colours["HC-Wald"]),
  scSHC = unname(legacy_method_colours["scSHC"])
)
method_shapes <- setNames(
  c(16, 16, 15, 17),
  method_levels
)
method_linetypes <- setNames(
  c("solid", "solid", "dotdash", "twodash"),
  method_levels
)
TRUE_K_COLOUR <- wes_palette("Darjeeling1", 5, type = "discrete")[5]

nature_theme <- function(base_size = BASE_SIZE, aspect_ratio = 1) {
  theme_bw(base_size = base_size) +
    theme(
      aspect.ratio = aspect_ratio,
      text = element_text(size = base_size, colour = "black"),
      axis.text = element_text(size = base_size, colour = "black"),
      axis.title = element_text(size = base_size),
      strip.text = element_text(size = base_size),
      strip.background = element_rect(fill = "grey92", colour = NA),
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size),
      legend.key.size = unit(3, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.margin = margin(1, 1, 1, 1, "mm")
    )
}

matched_background_grid_theme <- function() {
  theme(
    panel.grid.major = element_line(colour = "grey86", linewidth = 0.2),
    panel.grid.minor = element_blank()
  )
}

read_required_csv <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Required input not found: %s", path), call. = FALSE)
  }
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

validate_single_input <- function(data, keys, context, input_dir,
                                  expected_method = "bootstrap") {
  required <- unique(c(keys, "pvalue_method", "experiment_version", "run_date"))
  missing_columns <- setdiff(required, names(data))
  if (length(missing_columns) > 0L) {
    stop(sprintf(
      "%s metadata/key columns missing: %s",
      context, paste(missing_columns, collapse = ", ")
    ), call. = FALSE)
  }

  observed <- unique(data$pvalue_method)
  observed <- observed[!is.na(observed)]
  if (length(observed) != 1L || !identical(observed, expected_method)) {
    stop(sprintf(
      "%s pvalue_method must be '%s'; found: %s",
      context, expected_method, paste(observed, collapse = ", ")
    ), call. = FALSE)
  }

  data <- data %>% mutate(input_dir = input_dir)
  if (nrow(source_metadata(data)) != 1L) {
    stop(sprintf("%s contains mixed source-version metadata.", context),
         call. = FALSE)
  }

  duplicate <- duplicated(data[keys]) | duplicated(data[keys], fromLast = TRUE)
  if (any(duplicate)) {
    stop(sprintf("%s has duplicate keys in %s", context,
                 paste(keys, collapse = " + ")), call. = FALSE)
  }

  data %>% arrange(across(all_of(keys)))
}

source_metadata <- function(data) {
  data %>%
    distinct(run_date, experiment_version, pvalue_method, input_dir)
}

write_source <- function(base_name, source_data) {
  out_base <- file.path(figure_dir, paste0(base_name, "_source"))
  if (is.data.frame(source_data)) {
    write.csv(source_data, paste0(out_base, ".csv"), row.names = FALSE)
  } else {
    saveRDS(source_data, paste0(out_base, ".rds"))
  }
}

save_pub_plot <- function(plot, base_name, width_mm, height_mm, source_data) {
  out_path <- file.path(figure_dir, paste0(base_name, ".pdf"))
  ggsave(
    filename = out_path,
    plot = plot,
    device = "pdf",
    width = width_mm,
    height = height_mm,
    units = "mm"
  )
  write_source(base_name, source_data)
  message(sprintf("[Fig] saved %s", out_path))
}

remove_pub_outputs <- function(base_names) {
  stale_paths <- unlist(lapply(base_names, function(base_name) {
    file.path(
      figure_dir,
      paste0(base_name, c(".pdf", "_source.csv", "_source.rds"))
    )
  }))
  stale_paths <- stale_paths[file.exists(stale_paths)]
  if (length(stale_paths) > 0L) {
    unlink(stale_paths)
    message(sprintf("[Fig] removed %d obsolete output file(s).", length(stale_paths)))
  }
}

violin_layers <- function(point_size = 0.35, line_width = 0.3) {
  list(
    geom_violin(
      trim = FALSE, scale = "width", alpha = 0.35,
      linewidth = line_width, na.rm = TRUE
    ),
    geom_jitter(
      width = 0.12, height = 0, size = point_size,
      alpha = 0.75, shape = 16, na.rm = TRUE
    ),
    stat_summary(
      fun = median, geom = "crossbar", width = 0.45,
      linewidth = line_width, colour = "black", na.rm = TRUE
    )
  )
}

boxplot_layers <- function(point_size = 0.35, line_width = 0.3) {
  list(
    geom_boxplot(
      width = 0.55, linewidth = line_width, outlier.shape = NA,
      alpha = 0.35, na.rm = TRUE
    ),
    geom_jitter(
      width = 0.12, height = 0, size = point_size,
      alpha = 0.75, shape = 16, na.rm = TRUE
    )
  )
}

observed_k_mark_layer <- function(data, width = 0.55) {
  geom_crossbar(
    data = data,
    aes(x = method, y = y, ymin = y, ymax = y),
    width = width,
    linewidth = 0.25,
    colour = "black",
    fill = NA,
    inherit.aes = FALSE
  )
}

true_k_line_layer <- function(data, show.legend = FALSE) {
  geom_hline(
    data = data,
    aes(yintercept = yint, linetype = ref),
    colour = TRUE_K_COLOUR,
    linewidth = 0.4,
    inherit.aes = FALSE,
    show.legend = show.legend
  )
}

true_k_linetype_scale <- function() {
  scale_linetype_manual(
    name = NULL,
    values = c("True K" = "dashed"),
    breaks = "True K",
    guide = guide_legend(
      override.aes = list(colour = TRUE_K_COLOUR, linewidth = 0.4)
    )
  )
}

comparison_linetype_scale <- function() {
  scale_linetype_manual(
    name = NULL,
    values = c(method_linetypes, "True K" = "longdash"),
    breaks = "True K",
    drop = FALSE,
    guide = guide_legend(
      override.aes = list(colour = TRUE_K_COLOUR, linewidth = 0.4)
    )
  )
}

comparison_shape_scale <- function(
  guide = guide_legend(nrow = 2, byrow = TRUE)
) {
  scale_shape_manual(
    name = NULL,
    values = method_shapes,
    breaks = method_levels,
    drop = FALSE,
    guide = guide
  )
}

base_discrete_layers <- function(axis_text_angle = 90) {
  list(
    scale_fill_manual(values = method_colours, drop = FALSE, guide = "none"),
    scale_colour_manual(values = method_colours, drop = FALSE, guide = "none"),
    scale_x_discrete(drop = FALSE, labels = method_axis_labels),
    labs(x = NULL, y = NULL),
    nature_theme(),
    theme(axis.text.x = element_text(angle = axis_text_angle, hjust = 1))
  )
}

prepare_alt_baseline_data <- function(per_run_bootstrap, bootstrap_dir,
                                      k0_observed) {
  bootstrap <- validate_single_input(
    per_run_bootstrap,
    keys = c("delta", "rep"),
    context = sprintf("ALT baseline (%s)", basename(bootstrap_dir)),
    input_dir = bootstrap_dir
  )
  n_true <- unique(bootstrap$n_true)
  delta_val <- unique(bootstrap$delta)
  stopifnot(length(n_true) == 1L, length(delta_val) == 1L)

  ari_long <- bootstrap %>%
    transmute(
      rep, run_date, experiment_version, pvalue_method, input_dir,
      Observed = ari_observed,
      !!SIG_BOOTSTRAP := ari_hssc_certified,
      `HC-Wald` = ari_wald_certified,
      scSHC = ari_scshc_certified
    ) %>%
    pivot_longer(
      cols = all_of(c("Observed", SIG_BOOTSTRAP, "HC-Wald", "scSHC")),
      names_to = "method", values_to = "value"
    ) %>%
    mutate(method = factor(method, levels = method_levels), metric = "ARI")

  k_long <- bootstrap %>%
    transmute(
      rep, run_date, experiment_version, pvalue_method, input_dir,
      !!SIG_BOOTSTRAP := n_hssc_certified,
      `HC-Wald` = n_wald_certified,
      scSHC = n_scshc_certified
    ) %>%
    pivot_longer(
      cols = all_of(c(SIG_BOOTSTRAP, "HC-Wald", "scSHC")),
      names_to = "method", values_to = "value"
    ) %>%
    mutate(
      method = factor(method, levels = method_levels),
      metric = "Number of domains (K)"
    )

  combined_long <- bind_rows(ari_long, k_long) %>%
    mutate(metric = factor(metric, levels = c("ARI", "Number of domains (K)")))

  k_observed_mark <- data.frame(
    method = factor("Observed", levels = method_levels),
    y = k0_observed,
    metric = factor("Number of domains (K)", levels = levels(combined_long$metric))
  )

  k_true_df <- data.frame(
    metric = factor("Number of domains (K)", levels = levels(combined_long$metric)),
    yint = n_true,
    ref = factor("True K", levels = "True K")
  )

  list(
    ari_long = ari_long,
    k_long = k_long,
    combined_long = combined_long,
    k_observed_mark = k_observed_mark,
    k_true_df = k_true_df,
    n_true = n_true,
    delta_val = delta_val,
    k0_observed = k0_observed,
    source_metadata = source_metadata(bootstrap)
  )
}

make_alt_baseline_figures <- function(bootstrap_dir, prefix, k0_observed) {
  per_run_bootstrap <- read_required_csv(
    file.path(bootstrap_dir, "alt_per_run_metrics.csv")
  )
  dat <- prepare_alt_baseline_data(
    per_run_bootstrap, bootstrap_dir, k0_observed
  )
  remove_pub_outputs(paste0(prefix, c("_violin_ari", "_violin_k")))

  make_combined_plot <- function(kind = c("violin", "boxplot")) {
    kind <- match.arg(kind)
    geom_stack <- if (kind == "violin") violin_layers() else boxplot_layers()

    ggplot(
      dat$combined_long,
      aes(x = method, y = value, fill = method, colour = method)
    ) +
      geom_stack +
      true_k_line_layer(dat$k_true_df, show.legend = TRUE) +
      observed_k_mark_layer(dat$k_observed_mark) +
      true_k_linetype_scale() +
      base_discrete_layers() +
      facet_wrap(~ metric, ncol = 2, scales = "free_y") +
      theme(
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.box.spacing = unit(1, "mm"),
        legend.key.width = unit(4, "mm")
      )
  }

  save_pub_plot(
    make_combined_plot("violin"),
    paste0(prefix, "_violin_ari_k"),
    90, 75,
    list(
      combined = dat$combined_long,
      observed_k = dat$k_observed_mark,
      true_k = dat$k_true_df,
      source_metadata = dat$source_metadata
    )
  )

  save_pub_plot(
    make_combined_plot("boxplot"),
    paste0(prefix, "_boxplot_ari_k"),
    90, 75,
    list(
      combined = dat$combined_long,
      observed_k = dat$k_observed_mark,
      true_k = dat$k_true_df,
      source_metadata = dat$source_metadata
    )
  )
}

make_alt_baseline_k3_k5_violin_figure <- function(
    k3_bootstrap_dir, k5_bootstrap_dir) {
  k3 <- prepare_alt_baseline_data(
    read_required_csv(file.path(k3_bootstrap_dir, "alt_per_run_metrics.csv")),
    k3_bootstrap_dir,
    k0_observed = 5L
  )
  k5 <- prepare_alt_baseline_data(
    read_required_csv(file.path(k5_bootstrap_dir, "alt_per_run_metrics.csv")),
    k5_bootstrap_dir,
    k0_observed = 8L
  )

  add_scenario <- function(dat, scenario_label) {
    list(
      combined = dat$combined_long %>%
        mutate(scenario = scenario_label),
      observed_k = dat$k_observed_mark %>%
        mutate(scenario = scenario_label),
      true_k = dat$k_true_df %>%
        mutate(scenario = scenario_label)
    )
  }

  k3_dat <- add_scenario(k3, "K = 3")
  k5_dat <- add_scenario(k5, "K = 5")

  combined_long <- bind_rows(k3_dat$combined, k5_dat$combined) %>%
    mutate(
      scenario = factor(scenario, levels = c("K = 3", "K = 5")),
      metric = factor(metric, levels = c("ARI", "Number of domains (K)"))
    )
  k_observed_mark <- bind_rows(k3_dat$observed_k, k5_dat$observed_k) %>%
    mutate(
      scenario = factor(scenario, levels = levels(combined_long$scenario)),
      metric = factor(metric, levels = levels(combined_long$metric))
    )
  k_true_df <- bind_rows(k3_dat$true_k, k5_dat$true_k) %>%
    mutate(
      scenario = factor(scenario, levels = levels(combined_long$scenario)),
      metric = factor(metric, levels = levels(combined_long$metric))
    )

  p <- ggplot(
    combined_long,
    aes(x = method, y = value, fill = method, colour = method)
  ) +
    violin_layers(point_size = 0.28, line_width = 0.25) +
    true_k_line_layer(k_true_df, show.legend = TRUE) +
    observed_k_mark_layer(k_observed_mark) +
    true_k_linetype_scale() +
    base_discrete_layers() +
    facet_grid(scenario ~ metric, scales = "free_y", switch = "y") +
    theme(
      strip.placement = "outside",
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box.spacing = unit(1, "mm"),
      legend.key.width = unit(4, "mm")
    )

  save_pub_plot(
    p,
    "PoissonALT_baseline_K3_K5_violin_ari_k",
    90, 108,
    list(
      combined = combined_long,
      observed_k = k_observed_mark,
      true_k = k_true_df,
      source_metadata = bind_rows(
        mutate(k3$source_metadata, scenario = "K = 3"),
        mutate(k5$source_metadata, scenario = "K = 5")
      )
    )
  )
}

make_null_figures <- function(bootstrap_dir) {
  per_run_bootstrap <- read_required_csv(
    file.path(bootstrap_dir, "null_per_run_metrics.csv")
  )
  bootstrap <- validate_single_input(
    per_run_bootstrap,
    keys = "rep",
    context = "NULL baseline",
    input_dir = bootstrap_dir
  )
  summary_bootstrap <- read_required_csv(
    file.path(bootstrap_dir, "null_summary.csv")
  )

  alpha <- summary_bootstrap$alpha[1]
  n_reps <- summary_bootstrap$N_reps[1]
  if (n_reps != length(unique(bootstrap$rep))) {
    stop("NULL summary metadata does not match per-run input.",
         call. = FALSE)
  }
  validate_summary_rates <- function(summary_data, per_run, label) {
    expected <- c(
      mean(per_run$hssc_root_reject, na.rm = TRUE),
      mean(per_run$wald_root_reject, na.rm = TRUE),
      mean(per_run$scshc_root_reject, na.rm = TRUE)
    )
    reported <- unlist(summary_data[
      1, c("rej_rate_hssc", "rej_rate_wald", "rej_rate_scshc")
    ], use.names = FALSE)
    if (!isTRUE(all.equal(expected, reported, tolerance = 1e-12))) {
      stop(sprintf("NULL %s summary rejection rates do not match per-run data.",
                   label), call. = FALSE)
    }
  }
  validate_summary_rates(summary_bootstrap, bootstrap, "MC-bootstrap")

  bootstrap_meta <- source_metadata(bootstrap)
  qq_one <- function(pvals, method_label, metadata) {
    pvals <- pvals[is.finite(pvals)]
    cbind(data.frame(
      method = method_label,
      theoretical = stats::qunif(stats::ppoints(length(pvals))),
      empirical = sort(pvals),
      stringsAsFactors = FALSE
    ), metadata[rep(1L, length(pvals)), , drop = FALSE])
  }

  qq_df <- bind_rows(
    qq_one(bootstrap$hssc_root_p, SIG_BOOTSTRAP, bootstrap_meta),
    qq_one(bootstrap$wald_root_p, "HC-Wald", bootstrap_meta),
    qq_one(bootstrap$scshc_root_p, "scSHC", bootstrap_meta)
  ) %>%
    mutate(method = factor(method, levels = null_method_levels))

  rej_df <- bind_rows(
    cbind(
      data.frame(
        method = c(SIG_BOOTSTRAP, "HC-Wald", "scSHC"),
        rejection_rate = c(
          mean(bootstrap$hssc_root_reject),
          mean(bootstrap$wald_root_reject),
          mean(bootstrap$scshc_root_reject)
        )
      ),
      bootstrap_meta[rep(1L, 3L), , drop = FALSE]
    )
  ) %>%
    mutate(method = factor(method, levels = null_method_levels)) %>%
    mutate(label = sprintf("Rej. = %.2f", rejection_rate))

  p_qq <- ggplot(
    qq_df,
    aes(x = theoretical, y = empirical, colour = method, shape = method)
  ) +
    geom_abline(
      slope = 1, intercept = 0,
      linetype = "dashed", colour = "grey40", linewidth = 0.3
    ) +
    geom_point(size = 0.7, alpha = 0.85) +
    geom_text(
      data = rej_df,
      aes(x = 0.02, y = 0.98, label = label),
      hjust = 0, vjust = 1, size = TEXT_SIZE_MM,
      colour = "black", inherit.aes = FALSE
    ) +
    scale_colour_manual(
      values = method_colours[null_method_levels],
      drop = FALSE,
      guide = "none"
    ) +
    comparison_shape_scale(guide = "none") +
    scale_x_continuous(
      limits = c(0, 1), breaks = c(0, 0.5, 1),
      expand = expansion(mult = 0.02)
    ) +
    scale_y_continuous(
      limits = c(0, 1), breaks = c(0, 0.5, 1),
      expand = expansion(mult = 0.02)
    ) +
    facet_wrap(
      ~ method,
      nrow = 1,
      labeller = labeller(method = method_axis_labels)
    ) +
    labs(
      x = "Theoretical quantile (Uniform)",
      y = "Empirical root p-value"
    ) +
    nature_theme() +
    matched_background_grid_theme()

  save_pub_plot(
    p_qq,
    "PoissonNULL_baseline_qq_root_pvalue",
    90, 60,
    list(qq = qq_df, rejection_rate = rej_df, n_reps = n_reps, alpha = alpha)
  )

  p_rej <- ggplot(
    rej_df,
    aes(
      x = method, y = rejection_rate,
      fill = method, colour = method, shape = method
    )
  ) +
    geom_hline(
      yintercept = alpha,
      linetype = "dashed",
      colour = ALPHA_COLOUR,
      linewidth = 0.35
    ) +
    geom_col(width = 0.65, alpha = 0.45, linewidth = 0.25) +
    geom_point(size = 0.9) +
    geom_text(
      aes(label = sprintf("%.2f", rejection_rate)),
      vjust = -0.35,
      size = TEXT_SIZE_MM,
      colour = "black",
      show.legend = FALSE
    ) +
    scale_fill_manual(values = method_colours[null_method_levels], guide = "none") +
    scale_colour_manual(values = method_colours[null_method_levels], guide = "none") +
    comparison_shape_scale(guide = "none") +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = c(0, 0.5, 1),
      expand = expansion(mult = c(0, 0.08))
    ) +
    labs(x = NULL, y = "Rejection rate") +
    nature_theme() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

  save_pub_plot(
    p_rej,
    "PoissonNULL_baseline_rejection_rate",
    30, 60,
    data.frame(
      rej_df,
      alpha = alpha,
      n_reps = n_reps
    )
  )
}

prepare_uneven_size_data <- function(per_run_bootstrap, bootstrap_dir,
                                     k0_observed = 5L) {
  bootstrap <- validate_single_input(
    per_run_bootstrap,
    keys = c("n1_d1", "delta", "rep"),
    context = "ALT uneven-size",
    input_dir = bootstrap_dir
  )
  n_true <- unique(bootstrap$n_true)
  delta_val <- unique(bootstrap$delta)
  stopifnot(length(n_true) == 1L, length(delta_val) == 1L)
  n1_levels <- sort(unique(bootstrap$n1_d1))

  ari_long <- bootstrap %>%
    transmute(
      n1_d1, rep, run_date, experiment_version, pvalue_method, input_dir,
      Observed = ari_observed,
      !!SIG_BOOTSTRAP := ari_hssc_certified,
      `HC-Wald` = ari_wald_certified,
      scSHC = ari_scshc_certified
    ) %>%
    pivot_longer(
      cols = all_of(c("Observed", SIG_BOOTSTRAP, "HC-Wald", "scSHC")),
      names_to = "method", values_to = "value"
    ) %>%
    mutate(method = factor(method, levels = method_levels), metric = "ARI")

  k_long <- bootstrap %>%
    transmute(
      n1_d1, rep, run_date, experiment_version, pvalue_method, input_dir,
      !!SIG_BOOTSTRAP := n_hssc_certified,
      `HC-Wald` = n_wald_certified,
      scSHC = n_scshc_certified
    ) %>%
    pivot_longer(
      cols = all_of(c(SIG_BOOTSTRAP, "HC-Wald", "scSHC")),
      names_to = "method", values_to = "value"
    ) %>%
    mutate(
      method = factor(method, levels = method_levels),
      metric = "Number of domains (K)"
    )

  combined_long <- bind_rows(ari_long, k_long) %>%
    mutate(
      metric = factor(metric, levels = c("ARI", "Number of domains (K)")),
      n1_d1 = factor(n1_d1, levels = n1_levels)
    )

  k_observed_mark <- expand.grid(
    method = factor("Observed", levels = method_levels),
    n1_d1 = factor(n1_levels, levels = n1_levels),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      y = k0_observed,
      metric = factor("Number of domains (K)", levels = levels(combined_long$metric))
    )

  k_true_df <- data.frame(
    metric = factor("Number of domains (K)", levels = levels(combined_long$metric)),
    yint = n_true,
    ref = factor("True K", levels = "True K")
  )

  list(
    combined_long = combined_long,
    k_observed_mark = k_observed_mark,
    k_true_df = k_true_df,
    n1_levels = n1_levels,
    n_true = n_true,
    delta_val = delta_val,
    k0_observed = k0_observed,
    source_metadata = source_metadata(bootstrap)
  )
}

make_uneven_size_figures <- function(bootstrap_dir) {
  per_run_bootstrap <- read_required_csv(
    file.path(bootstrap_dir, "alt_per_run_metrics.csv")
  )
  dat <- prepare_uneven_size_data(
    per_run_bootstrap, bootstrap_dir
  )

  summary_df <- dat$combined_long %>%
    mutate(n1_d1 = as.integer(as.character(n1_d1))) %>%
    group_by(
      n1_d1, metric, method,
      run_date, experiment_version, pvalue_method, input_dir
    ) %>%
    summarise(
      mean = mean(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      .groups = "drop"
    )

  p_line <- ggplot(
    summary_df,
    aes(
      x = n1_d1, y = mean, colour = method, group = method,
      linetype = method, shape = method
    )
  ) +
    true_k_line_layer(dat$k_true_df, show.legend = TRUE) +
    geom_hline(
      data = data.frame(
        metric = factor("Number of domains (K)", levels = levels(dat$combined_long$metric)),
        yint = dat$k0_observed
      ),
      aes(yintercept = yint),
      linetype = "dotted",
      colour = "#555555",
      linewidth = 0.3,
      inherit.aes = FALSE
    ) +
    geom_errorbar(
      aes(ymin = mean - sd, ymax = mean + sd),
      width = 0.6, linewidth = 0.3,
      position = position_dodge(width = 0.4)
    ) +
    geom_line(linewidth = 0.4, position = position_dodge(width = 0.4)) +
    geom_point(size = 0.9, position = position_dodge(width = 0.4)) +
    scale_x_continuous(breaks = dat$n1_levels) +
    scale_colour_manual(values = method_colours, drop = FALSE, name = NULL) +
    comparison_linetype_scale() +
    comparison_shape_scale() +
    facet_wrap(~ metric, ncol = 2, scales = "free_y") +
    labs(x = expression(paste("D1 columns (", n[1], ")")), y = NULL) +
    nature_theme() +
    theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box.spacing = unit(1, "mm"),
      legend.key.width = unit(4, "mm")
    ) +
    guides(
      colour = guide_legend(nrow = 3, byrow = TRUE),
      shape = guide_legend(nrow = 3, byrow = TRUE)
    )

  save_pub_plot(
    p_line,
    "PoissonALT_unevenSize_line_ari_k_vs_n1",
    90, 62,
    list(
      summary = summary_df,
      true_k = dat$k_true_df,
      observed_k = dat$k_observed_mark,
      source_metadata = dat$source_metadata
    )
  )

  make_grid_plot <- function(kind = c("violin", "boxplot")) {
    kind <- match.arg(kind)
    geom_stack <- if (kind == "violin") {
      violin_layers(point_size = 0.25, line_width = 0.25)
    } else {
      boxplot_layers(point_size = 0.25, line_width = 0.25)
    }

    ggplot(
      dat$combined_long,
      aes(x = method, y = value, fill = method, colour = method)
    ) +
      geom_stack +
      true_k_line_layer(dat$k_true_df, show.legend = TRUE) +
      observed_k_mark_layer(dat$k_observed_mark) +
      true_k_linetype_scale() +
      base_discrete_layers() +
      facet_grid(
        metric ~ n1_d1,
        scales = "free_y",
        switch = "y",
        labeller = labeller(
          metric = c(
            "ARI" = "ARI",
            "Number of domains (K)" = "Domains (K)"
          ),
          n1_d1 = function(x) paste0("n1 = ", x)
        )
      ) +
      theme(
        strip.placement = "outside",
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.box.spacing = unit(1, "mm"),
        legend.key.width = unit(4, "mm")
      )
  }

  save_pub_plot(
    make_grid_plot("violin"),
    "PoissonALT_unevenSize_violin_ari_k_by_n1",
    150, 110,
    list(
      combined = dat$combined_long,
      true_k = dat$k_true_df,
      observed_k = dat$k_observed_mark,
      source_metadata = dat$source_metadata
    )
  )

  save_pub_plot(
    make_grid_plot("boxplot"),
    "PoissonALT_unevenSize_boxplot_ari_k_by_n1",
    150, 110,
    list(
      combined = dat$combined_long,
      true_k = dat$k_true_df,
      observed_k = dat$k_observed_mark,
      source_metadata = dat$source_metadata
    )
  )
}

read_panel_source <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Required panel source not found: %s", path), call. = FALSE)
  }
  readRDS(path)
}

strong_spatial_palette <- function(n) {
  base <- unique(c(
    wes_palette("Darjeeling1", 5, type = "discrete"),
    wes_palette("Darjeeling2", 5, type = "discrete"),
    wes_palette("BottleRocket2", 5, type = "discrete"),
    wes_palette("Royal1", 4, type = "discrete"),
    wes_palette("Zissou1", 5, type = "discrete")
  ))
  lum <- vapply(base, function(col) max(grDevices::col2rgb(col) / 255), numeric(1))
  base <- base[lum < 0.92]
  if (n <= length(base)) base[seq_len(n)] else grDevices::colorRampPalette(base)(n)
}

certified_spatial_palette <- function(n) {
  high_contrast <- c(
    "#E69F00", "#0072B2", "#009E73", "#D55E00",
    "#CC79A7", "#56B4E9", "#6A3D9A", "#000000",
    "#C93312", "#00A08A", "#5BBCD6", "#F2AD00"
  )
  if (n <= length(high_contrast)) {
    high_contrast[seq_len(n)]
  } else {
    grDevices::colorRampPalette(high_contrast, space = "Lab")(n)
  }
}

overseg_spatial_palette <- function(n) {
  high_contrast <- c(
    "#E69F00", "#0072B2", "#009E73", "#CC79A7",
    "#D55E00", "#56B4E9", "#000000", "#F0E442",
    "#6A3D9A", "#00A08A", "#C93312", "#5BBCD6"
  )
  if (n <= length(high_contrast)) {
    high_contrast[seq_len(n)]
  } else {
    grDevices::colorRampPalette(high_contrast, space = "Lab")(n)
  }
}

spatial_map_theme <- function(base_size = BASE_SIZE) {
  nature_theme(base_size = base_size, aspect_ratio = 1) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      legend.position = "none",
      plot.title = element_text(
        size = base_size, face = "plain", hjust = 0.5,
        margin = margin(0, 0, 1, 0)
      )
    )
}

tree_theme <- function(base_size = BASE_SIZE) {
  theme_bw(base_size = base_size) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      panel.border = element_blank(),
      legend.position = "none",
      plot.title = element_text(
        size = base_size, face = "plain", hjust = 0.5,
        margin = margin(0, 0, 1, 0)
      ),
      plot.margin = margin(1, 1, 1, 1, "mm")
    )
}

domain_label_positions <- function(plot_df) {
  domain_df <- plot_df[grepl("^D", as.character(plot_df$domain)), , drop = FALSE]
  if (nrow(domain_df) == 0L) {
    return(data.frame(x = numeric(0), y = numeric(0), label = character(0)))
  }
  rows <- lapply(split(domain_df, domain_df$domain, drop = TRUE), function(dat) {
    med_x <- stats::median(dat$x)
    med_y <- stats::median(dat$y)
    idx <- which.min((dat$x - med_x)^2 + (dat$y - med_y)^2)
    data.frame(
      x = dat$x[idx],
      y = dat$y[idx],
      label = as.character(dat$domain[idx]),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

make_label_map <- function(src, label_col, title, palette = NULL,
                           label_domains = FALSE) {
  df <- src$labels
  raw <- df[[label_col]]
  lab <- ifelse(is.na(raw), "NA",
                ifelse(raw == 0L, "uncert", paste0("D", raw)))
  levels_use <- c(
    paste0("D", sort(unique(raw[!is.na(raw) & raw > 0L]))),
    if (any(raw == 0L, na.rm = TRUE)) "uncert",
    if (any(is.na(raw))) "NA"
  )
  pal <- palette
  if (is.null(pal)) {
    pal <- setNames(strong_spatial_palette(sum(grepl("^D", levels_use))),
                    levels_use[grepl("^D", levels_use)])
  }
  if ("uncert" %in% levels_use) pal <- c(pal, uncert = "#BDBDBD")
  if ("NA" %in% levels_use) pal <- c(pal, `NA` = "#D9D9D9")

  plot_df <- data.frame(
    x = df$x,
    y = df$y,
    domain = factor(lab, levels = levels_use)
  )
  p <- ggplot(plot_df, aes(x = x, y = y, colour = domain)) +
    geom_point(size = 0.85, stroke = 0, shape = 16, alpha = 1)
  if (isTRUE(label_domains)) {
    label_df <- domain_label_positions(plot_df)
    p <- p + geom_label(
      data = label_df,
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      size = (BASE_SIZE - 1L) / ggplot2::.pt,
      fontface = "bold",
      linewidth = 0.15,
      label.padding = unit(0.35, "mm"),
      fill = "white",
      colour = "grey10"
    )
  }
  p +
    scale_colour_manual(values = pal, drop = FALSE, name = NULL) +
    coord_cartesian(clip = "off") +
    labs(title = title) +
    spatial_map_theme()
}

make_true_overseg_figure <- function(src, title_prefix = NULL) {
  true_pal <- setNames(
    wes_palette("Darjeeling1", 3, type = "discrete"),
    paste0("D", seq_len(3L))
  )
  overseg_k <- length(unique(src$labels$oversegmentation))
  overseg_pal <- setNames(
    overseg_spatial_palette(overseg_k),
    paste0("D", sort(unique(src$labels$oversegmentation)))
  )
  subtitle <- if (is.null(title_prefix)) "" else paste0(title_prefix, ": ")
  make_label_map(src, "true_domain", paste0(subtitle, "true domain"), true_pal) +
    make_label_map(src, "oversegmentation", "oversegmentation", overseg_pal,
                   label_domains = TRUE) +
    plot_layout(ncol = 2)
}

tree_node_colours <- {
  cav <- wes_palette("Cavalcanti1", 5, type = "discrete")
  c(sig = as.character(cav[2]), nsig = as.character(cav[3]), leaf = "#D3DDDC")
}

make_hssc_tree_plot <- function(src, node_table, p_col, title) {
  if (is.null(src$hssc_tree) || is.null(node_table)) {
    return(ggplot() + annotate("text", 0, 0, label = "tree unavailable",
                               size = TEXT_SIZE_MM) + tree_theme() +
             labs(title = title))
  }
  if (!requireNamespace("ggraph", quietly = TRUE) ||
      !requireNamespace("igraph", quietly = TRUE)) {
    return(ggplot() + annotate("text", 0, 0, label = "install ggraph + igraph",
                               size = TEXT_SIZE_MM) + tree_theme() +
             labs(title = title))
  }

  nt <- src$hssc_tree$node_table
  internal <- nt[!nt$is_leaf, , drop = FALSE]
  edges <- rbind(
    data.frame(from = as.character(internal$node_id),
               to = as.character(internal$left_child_id)),
    data.frame(from = as.character(internal$node_id),
               to = as.character(internal$right_child_id))
  )
  p_map <- setNames(node_table[[p_col]], node_table$node_id)
  sig_map <- setNames(node_table$significant, node_table$node_id)
  nodes <- data.frame(
    name = as.character(nt$node_id),
    is_leaf = nt$is_leaf,
    p_value = unname(p_map[as.character(nt$node_id)]),
    sig = unname(sig_map[as.character(nt$node_id)]),
    stringsAsFactors = FALSE
  )
  nodes$status <- ifelse(nodes$is_leaf, "leaf",
                         ifelse(!is.na(nodes$sig) & nodes$sig, "sig", "nsig"))
  nodes$label <- ifelse(
    nodes$is_leaf, nodes$name,
    ifelse(is.na(nodes$p_value), nodes$name,
           sprintf("%s\np=%.3f", nodes$name, nodes$p_value))
  )
  g <- igraph::graph_from_data_frame(d = edges, vertices = nodes, directed = TRUE)
  ggraph::ggraph(g, layout = "tree") +
    ggraph::geom_edge_diagonal(edge_width = 0.25, colour = "grey55") +
    ggraph::geom_node_point(aes(fill = status),
                            shape = 21, size = 2.2, stroke = 0.25,
                            colour = "grey20") +
    ggraph::geom_node_text(aes(label = label),
                           size = BASE_SIZE / ggplot2::.pt,
                           lineheight = 0.85, colour = "grey10") +
    scale_fill_manual(values = tree_node_colours, drop = FALSE, name = NULL) +
    coord_cartesian(clip = "off") +
    labs(title = title) +
    tree_theme()
}

build_scshc_graph <- function(tree) {
  nodes_list <- list()
  edges_list <- list()
  counter <- 0L
  traverse <- function(node, parent_id = NA_integer_) {
    counter <<- counter + 1L
    my_id <- counter
    is_leaf <- isTRUE(node$isLeaf) ||
      is.null(node$children) || length(node$children) == 0L
    label <- as.character(node$name %||% my_id)
    label <- gsub("Node ([0-9]+): ", "\\1\np=", label)
    label <- gsub("Cluster ([0-9]+).*", "\\1", label)
    nodes_list[[my_id]] <<- data.frame(
      name = as.character(my_id),
      label = label,
      status = ifelse(is_leaf, "leaf", "nsig"),
      stringsAsFactors = FALSE
    )
    if (!is.na(parent_id)) {
      edges_list[[length(edges_list) + 1L]] <<- data.frame(
        from = as.character(parent_id),
        to = as.character(my_id),
        stringsAsFactors = FALSE
      )
    }
    if (!is_leaf) {
      for (ch in node$children) traverse(ch, my_id)
    }
  }
  traverse(tree)
  list(
    nodes = do.call(rbind, nodes_list),
    edges = if (length(edges_list) == 0L) {
      data.frame(from = character(0), to = character(0))
    } else {
      do.call(rbind, edges_list)
    }
  )
}

make_scshc_tree_plot <- function(src, title) {
  if (is.null(src$scshc_tree)) {
    return(ggplot() + annotate("text", 0, 0, label = "tree unavailable",
                               size = TEXT_SIZE_MM) + tree_theme() +
             labs(title = title))
  }
  if (!requireNamespace("ggraph", quietly = TRUE) ||
      !requireNamespace("igraph", quietly = TRUE)) {
    return(ggplot() + annotate("text", 0, 0, label = "install ggraph + igraph",
                               size = TEXT_SIZE_MM) + tree_theme() +
             labs(title = title))
  }
  ge <- build_scshc_graph(src$scshc_tree)
  g <- igraph::graph_from_data_frame(d = ge$edges, vertices = ge$nodes,
                                     directed = TRUE)
  ggraph::ggraph(g, layout = "tree") +
    ggraph::geom_edge_diagonal(edge_width = 0.25, colour = "grey55") +
    ggraph::geom_node_point(aes(fill = status),
                            shape = 21, size = 2.0, stroke = 0.25,
                            colour = "grey20") +
    ggraph::geom_node_text(aes(label = label),
                           size = BASE_SIZE / ggplot2::.pt,
                           lineheight = 0.85, colour = "grey10") +
    scale_fill_manual(values = tree_node_colours, drop = FALSE, name = NULL) +
    coord_cartesian(clip = "off") +
    labs(title = title) +
    tree_theme()
}

make_certified_tree_figure <- function(src) {
  map_cols <- c("SpaSigClust", "HC-Wald", "scSHC")
  map_titles <- c("SigDoTS", "HC-Wald", "scSHC")
  max_domain <- max(unlist(lapply(map_cols, function(col) {
    vals <- src$labels[[col]]
    vals[!is.na(vals) & vals > 0L]
  })), na.rm = TRUE)
  certified_pal <- setNames(
    certified_spatial_palette(max_domain),
    paste0("D", seq_len(max_domain))
  )
  maps <- Map(function(col, title) make_label_map(src, col, title, certified_pal),
              map_cols, map_titles)
  trees <- list(
    make_hssc_tree_plot(src, src$hssc_node_table, "raw_p", "tree"),
    make_hssc_tree_plot(src, src$wald_node_table, "wald_p", "tree"),
    make_scshc_tree_plot(src, "tree")
  )
  wrap_plots(c(maps, trees), ncol = 3, byrow = TRUE) +
    plot_layout(heights = c(1, 0.9))
}

make_poisson_repviz_figures <- function(even_dir, uneven_dir) {
  even_src_path <- file.path(even_dir, "panel_source_delta_1_30.rds")
  uneven_src_path <- file.path(uneven_dir, "panel_source_n1_18.rds")
  even_src <- read_panel_source(even_src_path)
  uneven_src <- read_panel_source(uneven_src_path)

  save_pub_plot(
    make_true_overseg_figure(even_src),
    "PoissonALT_even_true_overseg",
    60, 34,
    list(panel_source = even_src, input_path = even_src_path)
  )
  save_pub_plot(
    make_true_overseg_figure(uneven_src, title_prefix = "n1 = 18"),
    "PoissonALT_unevenSize_n1_18_true_overseg",
    60, 34,
    list(panel_source = uneven_src, input_path = uneven_src_path)
  )
  save_pub_plot(
    make_certified_tree_figure(even_src),
    "PoissonALT_even_certified_maps_trees",
    60, 58,
    list(panel_source = even_src, input_path = even_src_path)
  )
  save_pub_plot(
    make_certified_tree_figure(uneven_src),
    "PoissonALT_unevenSize_n1_18_certified_maps_trees",
    60, 58,
    list(panel_source = uneven_src, input_path = uneven_src_path)
  )
  invisible(TRUE)
}

make_null_repviz_figure <- function(null_dir) {
  null_src_path <- file.path(null_dir, "panel_source_null_rep1.rds")
  null_src <- read_panel_source(null_src_path)

  save_pub_plot(
    make_true_overseg_figure(null_src, title_prefix = "null"),
    "PoissonNULL_baseline_true_overseg",
    60, 34,
    list(panel_source = null_src, input_path = null_src_path)
  )
  invisible(TRUE)
}

make_vary_delta_figure <- function(bootstrap_dir) {
  per_run_bootstrap <- read_required_csv(
    file.path(bootstrap_dir, "alt_per_run_metrics.csv")
  )
  bootstrap <- validate_single_input(
    per_run_bootstrap,
    keys = c("delta", "rep"),
    context = "ALT varying-delta",
    input_dir = bootstrap_dir
  )

  k0_observed <- 5L
  n_true_k <- unique(bootstrap$n_true)
  stopifnot(length(n_true_k) == 1L)
  n_reps <- length(unique(bootstrap$rep))
  delta_levels <- sort(unique(bootstrap$delta))
  metric_levels <- c("Fraction K = K_true", "ARI", "Number of domains (K)")

  ari_long <- bootstrap %>%
    transmute(
      delta, rep, run_date, experiment_version, pvalue_method, input_dir,
      Observed = ari_observed,
      !!SIG_BOOTSTRAP := ari_hssc_certified,
      `HC-Wald` = ari_wald_certified,
      scSHC = ari_scshc_certified
    ) %>%
    pivot_longer(
      cols = all_of(c("Observed", SIG_BOOTSTRAP, "HC-Wald", "scSHC")),
      names_to = "method", values_to = "value"
    ) %>%
    mutate(metric = "ARI")

  k_long <- bootstrap %>%
    transmute(
      delta, rep, run_date, experiment_version, pvalue_method, input_dir,
      !!SIG_BOOTSTRAP := n_hssc_certified,
      `HC-Wald` = n_wald_certified,
      scSHC = n_scshc_certified
    ) %>%
    pivot_longer(
      cols = all_of(c(SIG_BOOTSTRAP, "HC-Wald", "scSHC")),
      names_to = "method", values_to = "value"
    ) %>%
    mutate(metric = "Number of domains (K)")

  hit_long <- bootstrap %>%
    transmute(
      delta, rep, run_date, experiment_version, pvalue_method, input_dir,
      !!SIG_BOOTSTRAP := match_true_k_hssc,
      `HC-Wald` = match_true_k_wald,
      scSHC = match_true_k_scshc
    ) %>%
    pivot_longer(
      cols = all_of(c(SIG_BOOTSTRAP, "HC-Wald", "scSHC")),
      names_to = "method", values_to = "value"
    ) %>%
    mutate(metric = "Fraction K = K_true")

  hit_summary <- hit_long %>%
    group_by(
      delta, method, metric,
      run_date, experiment_version, pvalue_method, input_dir
    ) %>%
    summarise(mean = mean(value, na.rm = TRUE), sd = NA_real_, .groups = "drop")

  ari_summary <- ari_long %>%
    group_by(
      delta, method, metric,
      run_date, experiment_version, pvalue_method, input_dir
    ) %>%
    summarise(
      mean = mean(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      .groups = "drop"
    )

  k_summary <- k_long %>%
    group_by(
      delta, method, metric,
      run_date, experiment_version, pvalue_method, input_dir
    ) %>%
    summarise(
      mean = mean(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      .groups = "drop"
    )

  summary_df <- bind_rows(hit_summary, ari_summary, k_summary) %>%
    mutate(
      metric = factor(metric, levels = metric_levels),
      method = factor(method, levels = method_levels)
    )

  k_ref_true <- data.frame(
    metric = factor("Number of domains (K)", levels = metric_levels),
    yint = n_true_k,
    ref = factor("True K", levels = "True K")
  )
  k_ref_k0 <- data.frame(
    metric = factor("Number of domains (K)", levels = metric_levels),
    yint = k0_observed
  )

  dodge_w <- 0.05
  p_line <- ggplot(
    summary_df,
    aes(
      x = delta, y = mean, colour = method, group = method,
      linetype = method, shape = method
    )
  ) +
    geom_hline(
      data = k_ref_true,
      aes(yintercept = yint, linetype = ref),
      colour = TRUE_K_COLOUR,
      linewidth = 0.4,
      inherit.aes = FALSE,
      show.legend = TRUE
    ) +
    geom_hline(
      data = k_ref_k0,
      aes(yintercept = yint),
      linetype = "dotted",
      colour = "#555555",
      linewidth = 0.3,
      inherit.aes = FALSE
    ) +
    geom_errorbar(
      aes(ymin = mean - sd, ymax = mean + sd),
      width = 0.04,
      linewidth = 0.3,
      position = position_dodge(width = dodge_w),
      na.rm = TRUE
    ) +
    geom_line(linewidth = 0.4, position = position_dodge(width = dodge_w)) +
    geom_point(size = 0.9, position = position_dodge(width = dodge_w)) +
    scale_x_continuous(breaks = delta_levels) +
    scale_colour_manual(values = method_colours, drop = FALSE, name = NULL) +
    comparison_linetype_scale() +
    comparison_shape_scale() +
    facet_wrap(
      ~ metric,
      ncol = 3,
      scales = "free_y",
      labeller = labeller(metric = c(
        "Fraction K = K_true" = "Fraction K =\nK_true",
        "ARI" = "ARI",
        "Number of domains (K)" = "Number of\ndomains (K)"
      ))
    ) +
    labs(x = expression(delta), y = NULL) +
    nature_theme() +
    matched_background_grid_theme() +
    theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box.spacing = unit(1, "mm"),
      legend.key.width = unit(4, "mm")
    ) +
    guides(
      colour = guide_legend(nrow = 2, byrow = TRUE),
      shape = guide_legend(nrow = 2, byrow = TRUE)
    )

  save_pub_plot(
    p_line,
    "PoissonALT_varyDelta_line_metrics_vs_delta",
    90, 60,
    list(
      summary = summary_df,
      ari = ari_long,
      k = k_long,
      hit = hit_long,
      true_k = k_ref_true,
      k0 = k_ref_k0,
      n_reps = n_reps,
      source_metadata = source_metadata(bootstrap)
    )
  )
}

message(sprintf("[makeplot] writing publication figures to %s", FIG_ROOT))

# ---- Figure 2 a-h ----
figure_dir <- FIG2_DIR
make_alt_baseline_figures(
  input_dirs$alt_baseline_k3,
  "PoissonALT_baseline_K3",
  k0_observed = 5L
)
make_alt_baseline_figures(
  input_dirs$alt_baseline_k5,
  "PoissonALT_baseline_K5",
  k0_observed = 8L
)
make_null_figures(input_dirs$null_baseline)
make_null_repviz_figure(input_dirs$null_baseline)
even_src_path <- file.path(input_dirs$alt_baseline_k3, "panel_source_delta_1_30.rds")
even_src <- read_panel_source(even_src_path)
save_pub_plot(
  make_true_overseg_figure(even_src),
  "PoissonALT_even_true_overseg",
  60, 34,
  list(panel_source = even_src, input_path = even_src_path)
)
save_pub_plot(
  make_certified_tree_figure(even_src),
  "PoissonALT_even_certified_maps_trees",
  60, 58,
  list(panel_source = even_src, input_path = even_src_path)
)
make_vary_delta_figure(input_dirs$alt_vary_delta)

# ---- Figure 3 i-l (unbalanced domain sizes, 40 rows) ----
figure_dir <- FIG3_DIR
make_uneven_size_figures(input_dirs$alt_uneven_size)
uneven_src_path <- file.path(input_dirs$alt_uneven_size, "panel_source_n1_18.rds")
uneven_src <- read_panel_source(uneven_src_path)
save_pub_plot(
  make_true_overseg_figure(uneven_src, title_prefix = "n1 = 18"),
  "PoissonALT_unevenSize_n1_18_true_overseg",
  60, 34,
  list(panel_source = uneven_src, input_path = uneven_src_path)
)
save_pub_plot(
  make_certified_tree_figure(uneven_src),
  "PoissonALT_unevenSize_n1_18_certified_maps_trees",
  60, 58,
  list(panel_source = uneven_src, input_path = uneven_src_path)
)

message("[makeplot] Done.")
# nolint end
