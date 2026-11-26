#!/usr/bin/env Rscript

# Plot-only regeneration for Poisson upstream-method benchmarks (v0.2.5.1).
# Reads the 20261019 n = 2000 NULL metrics and the 20260821 ALT metrics, never
# reruns clustering or null simulations, and writes every panel to panel_dir.
#
# 20261117 copy for the revised main Figure 3 a-e (2,000 units, bootstrap p-values, v0.2.5.2): Huairui's
# hw_edit/job/2_upstream_null_n2000/20261019_spaSigClustHC_v0.2.5.1_SimulationPoisson_DifferentUpstreamTools_Plot.R
# (md5 56e46c34...), which drew the current Figure 3 a-e panels (Fig3_*), with only the inputs and output changed:
#   NULL: hw_edit/output/2_upstream_null_n2000/20261019_..._Rep100_v0.2.5.2 (Huairui's 19 Oct bootstrap rerun);
#   ALT : results/20260824_spaSigClustHC_PoissonALT_n2000_p2000q300_DifferentUpstreamTools_v0.2.5.2 (bootstrap);
#   output: results/figures/simulation/20261117/Fig3/. Both inputs are checked to be bootstrap runs.
#
# 20261123 copy (Guanao, 23 Nov: Figure 3 layout): same data and plots as 20261117 (md5 51987608...), except
#   every plot panel is a 19 mm square (fix_panels; the subpanels of a are the same size), the canvas is fitted to
#   each plot, the legends of a, c and d are in one row, and the output is results/figures/simulation/20261123/Fig3/.

suppressPackageStartupMessages({
  library(ggplot2)
  library(wesanderson)
})

invisible(utils::globalVariables(c(
  ".data", "ARI", "boundary_f1", "ci_lower", "ci_upper", "method_plot",
  "partition", "reference", "rejection_rate"
)))

BASE_SIZE <- 7
FIG_WIDTH_MM <- 30
FIG_HEIGHT_MM <- 52
FIG_HEIGHT_LEGEND_MM <- 58
QQ_WIDTH_MM <- 90
QQ_HEIGHT_MM <- 40
POINT_SIZE <- 0.70
LINE_WIDTH <- 0.30

METHOD_LEVELS <- c("BANKSY", "DR-SC", "k-means")

palette_darjeeling <- unname(
  wesanderson::wes_palette("Darjeeling1", 5, type = "discrete")
)
partition_colours <- c(
  Raw = palette_darjeeling[5],
  SigDoTS = palette_darjeeling[4],
  Oracle = palette_darjeeling[2]
)
partition_shapes <- c(Raw = 21, SigDoTS = 22, Oracle = 24)
method_colours <- setNames(palette_darjeeling[c(1, 3, 5)], METHOD_LEVELS)
method_shapes <- setNames(c(21, 24, 23), METHOD_LEVELS)
reference_colours <- c("True K" = palette_darjeeling[2], "Raw K" = "#000000")
reference_linetypes <- c("True K" = "dashed", "Raw K" = "dotdash")

get_arg <- function(flag) {
  args <- commandArgs(trailingOnly = TRUE)
  index <- match(flag, args)
  if (is.na(index) || index == length(args)) return(NULL)
  args[index + 1L]
}

has_flag <- function(flag) {
  flag %in% commandArgs(trailingOnly = TRUE)
}

project_dir <- "/home/guanao/Projects/spaSigClust"
results_root <- file.path(project_dir, "results")
task_output_dir <- file.path(project_dir, "hw_edit/output/2_upstream_null_n2000")
panel_dir <- get_arg("--panel-dir") %||% file.path(results_root, "figures", "simulation", "20261123", "Fig3")
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
alt_configs <- list(
  K10 = list(
    K_input = 10L,
    directory = file.path(
      results_root,
      paste0(
        "20260824_spaSigClustHC_PoissonALT_n2000_p2000q300_",
        "DifferentUpstreamTools_v0.2.5.2"
      )
    )
  )
)
default_null_dir <- file.path(
  task_output_dir,
  paste0(
    "20261019_spaSigClustHC_PoissonNULL_n2000_p2000q300_",
    "DifferentUpstreamTools_Rep100_v0.2.5.2"
  )
)
null_dir_arg <- get_arg("--null-dir")
null_dir <- if (is.null(null_dir_arg)) {
  default_null_dir
} else {
  normalizePath(null_dir_arg, mustWork = TRUE)
}
plot_alt <- !has_flag("--null-only")

nature_theme <- function(show_legend = FALSE, rotate_x = TRUE) {
  theme_bw(base_size = BASE_SIZE) +
    theme(
      aspect.ratio = 1,
      text = element_text(size = BASE_SIZE, colour = "black"),
      axis.title = element_text(size = BASE_SIZE, colour = "black"),
      axis.text = element_text(size = BASE_SIZE, colour = "black"),
      axis.text.x = if (rotate_x) {
        element_text(angle = 45, hjust = 1, vjust = 1)
      } else {
        element_text()
      },
      legend.title = element_text(size = BASE_SIZE),
      legend.text = element_text(size = BASE_SIZE),
      legend.key.height = grid::unit(2.4, "mm"),
      legend.key.width = grid::unit(3.5, "mm"),
      legend.spacing.x = grid::unit(0.5, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.position = if (show_legend) "bottom" else "none",
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.18),
      plot.title = element_blank(),
      plot.caption = element_text(size = BASE_SIZE, hjust = 0),
      plot.margin = margin(1, 1, 1, 1, "mm")
    )
}


# 20261123: every plot panel in Figure 3 is a PANEL_MM square, so the subpanels of a (and of every other panel) have the
# same size; the canvas is the plot's own size, widened where a legend or the y title is longer than the plot.
PANEL_MM <- 19
fix_panels <- function(plot, panel_mm = PANEL_MM) {
  plot <- plot + ggplot2::theme(legend.location = "plot")   # legend centred under the whole plot, not the panel
  g <- ggplot2::ggplotGrob(plot)
  is_panel <- grepl("^panel", g$layout$name)
  g$widths[unique(g$layout$l[is_panel])] <- grid::unit(panel_mm, "mm")
  g$heights[unique(g$layout$t[is_panel])] <- grid::unit(panel_mm, "mm")
  g$respect <- FALSE
  g
}
canvas_mm <- function(g) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  w <- sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE))
  h <- sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE))
  c(w = w + 1, h = h + 1)
}
pad_to_fit <- function(g, y_label = NULL) {
  # 20261123: add margin columns/rows where the bottom legend (centred under the panels) or the rotated y title (centred
  # on the panel rows) is wider/longer than the plot, so nothing is cut at the canvas edge.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  mmw <- function(u) grid::convertWidth(u, "mm", valueOnly = TRUE)
  mmh <- function(u) grid::convertHeight(u, "mm", valueOnly = TRUE)
  w <- mmw(g$widths); h <- mmh(g$heights)
  pad <- c(l = 0, r = 0, t = 0, b = 0)
  for (i in which(grepl("^guide-box", g$layout$name))) {
    lw <- mmw(grid::grobWidth(g$grobs[[i]]))
    if (!is.finite(lw) || lw <= 0) next
    cell <- g$layout[i, ]
    centre <- (sum(w[seq_len(cell$l - 1L)]) + sum(w[seq_len(cell$r)])) / 2
    pad[["l"]] <- max(pad[["l"]], lw / 2 - centre + 0.5)
    pad[["r"]] <- max(pad[["r"]], centre + lw / 2 - sum(w) + 0.5)
  }
  i <- which(g$layout$name == "ylab-l")
  if (!is.null(y_label) && length(y_label) == 1L && nzchar(y_label) && length(i) == 1L) {
    len <- mmw(grid::grobWidth(grid::textGrob(y_label, gp = grid::gpar(fontsize = BASE_SIZE))))
    cell <- g$layout[i, ]
    centre <- (sum(h[seq_len(cell$t - 1L)]) + sum(h[seq_len(cell$b)])) / 2
    pad[["t"]] <- max(pad[["t"]], len / 2 - centre + 0.5)
    pad[["b"]] <- max(pad[["b"]], centre + len / 2 - sum(h) + 0.5)
  }
  if (pad[["l"]] > 0) g <- gtable::gtable_add_cols(g, grid::unit(pad[["l"]], "mm"), pos = 0)
  if (pad[["r"]] > 0) g <- gtable::gtable_add_cols(g, grid::unit(pad[["r"]], "mm"), pos = -1)
  if (pad[["t"]] > 0) g <- gtable::gtable_add_rows(g, grid::unit(pad[["t"]], "mm"), pos = 0)
  if (pad[["b"]] > 0) g <- gtable::gtable_add_rows(g, grid::unit(pad[["b"]], "mm"), pos = -1)
  g
}
y_label_of <- function(plot) {
  lab <- tryCatch(ggplot2::get_labs(plot)$y, error = function(e) NULL)
  if (is.null(lab)) lab <- tryCatch(plot$labels$y, error = function(e) NULL)
  if (is.character(lab)) lab else NULL
}

save_figure <- function(plot, output_dir, basename, source_data,
                        width_mm = FIG_WIDTH_MM,
                        height_mm = FIG_HEIGHT_MM) {
  pdf_path <- file.path(output_dir, paste0(basename, ".pdf"))
  source_path <- file.path(output_dir, paste0(basename, "_source.csv"))
  g <- pad_to_fit(fix_panels(plot), y_label_of(plot))   # 20261123: fixed panel size; width_mm/height_mm unused
  size <- canvas_mm(g)
  ggsave(
    filename = pdf_path,
    plot = g,
    device = "pdf",
    width = size[["w"]] / 25.4,
    height = size[["h"]] / 25.4,
    units = "in"
  )
  write.csv(source_data, source_path, row.names = FALSE, na = "")
  message("[figure] ", pdf_path)
  message("[source] ", source_path)
}

read_metrics <- function(path, label, required_columns, expected_reps = 10L) {
  if (!file.exists(path)) {
    stop("Missing ", label, " metrics: ", path, call. = FALSE)
  }
  metrics <- read.csv(path, stringsAsFactors = FALSE)
  missing_columns <- setdiff(required_columns, names(metrics))
  if (length(missing_columns) > 0L) {
    stop(
      label, " metrics lack required columns: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
  duplicate_keys <- duplicated(metrics[c("rep", "method")])
  if (any(duplicate_keys)) {
    stop(label, " metrics contain duplicate method-replicate keys.", call. = FALSE)
  }
  observed_counts <- table(metrics$method)
  if (any(observed_counts != expected_reps)) {
    stop(
      label, " must contain ", expected_reps,
      " rows per upstream method.",
      call. = FALSE
    )
  }
  metrics
}

completed_rows <- function(metrics) {
  is.na(metrics$failed) | !as.logical(metrics$failed)
}

method_factor <- function(x) {
  factor(x, levels = METHOD_LEVELS)
}

distribution_plot <- function(source_data, value_column, y_label, partitions,
                              y_limits = c(0, 1), y_breaks = c(0, 0.5, 1)) {
  plot_data <- source_data
  names(plot_data)[names(plot_data) == value_column] <- "plot_value"
  ggplot(
    plot_data,
    aes(
      x = .data$method_plot,
      y = .data$plot_value,
      fill = .data$partition,
      colour = .data$partition,
      group = interaction(.data$method_plot, .data$partition)
    )
  ) +
    geom_boxplot(
      width = 0.72,
      linewidth = LINE_WIDTH,
      outlier.shape = NA,
      alpha = 0.30,
      position = position_dodge2(width = 0.78, preserve = "single"),
      na.rm = TRUE
    ) +
    geom_point(
      aes(shape = .data$partition),
      size = POINT_SIZE,
      stroke = 0.18,
      alpha = 0.78,
      position = position_jitterdodge(
        jitter.width = 0.07,
        dodge.width = 0.78,
        seed = 20260627
      ),
      na.rm = TRUE
    ) +
    scale_fill_manual(
      name = NULL,
      values = partition_colours[partitions],
      breaks = partitions
    ) +
    scale_colour_manual(
      name = NULL,
      values = partition_colours[partitions],
      breaks = partitions
    ) +
    scale_shape_manual(
      name = NULL,
      values = partition_shapes[partitions],
      breaks = partitions
    ) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(breaks = y_breaks) +
    coord_cartesian(ylim = y_limits) +
    labs(x = NULL, y = y_label) +
    guides(
      fill = guide_legend(nrow = 1, byrow = TRUE),     # 20261123: legend in one row (was 3 rows)
      colour = guide_legend(nrow = 1, byrow = TRUE),
      shape = guide_legend(nrow = 1, byrow = TRUE)
    ) +
    nature_theme(show_legend = TRUE)
}

certified_k_plot <- function(source_data, true_k, raw_k) {
  reference_data <- data.frame(
    reference = factor(
      c("True K", "Raw K"),
      levels = c("True K", "Raw K")
    ),
    K = c(true_k, raw_k)
  )
  max_k <- max(c(source_data$K_certified, raw_k), na.rm = TRUE)
  plot <- ggplot(
    source_data,
    aes(x = .data$method_plot, y = .data$K_certified)
  ) +
    geom_hline(
      data = reference_data,
      aes(
        yintercept = .data$K,
        colour = .data$reference,
        linetype = .data$reference
      ),
      linewidth = LINE_WIDTH
    ) +
    geom_boxplot(
      width = 0.58,
      linewidth = LINE_WIDTH,
      outlier.shape = NA,
      fill = partition_colours["SigDoTS"],
      colour = "black",
      alpha = 0.30,
      na.rm = TRUE
    ) +
    geom_point(
      shape = 22,
      size = POINT_SIZE,
      stroke = 0.18,
      colour = "black",
      fill = partition_colours["SigDoTS"],
      alpha = 0.78,
      position = position_jitter(width = 0.09, height = 0, seed = 20260627),
      na.rm = TRUE
    ) +
    scale_colour_manual(
      name = NULL,
      values = reference_colours,
      breaks = c("True K", "Raw K")
    ) +
    scale_linetype_manual(
      name = NULL,
      values = reference_linetypes,
      breaks = c("True K", "Raw K")
    ) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(
      breaks = sort(unique(c(0, true_k, raw_k))),
      limits = c(0, max_k + 1)
    ) +
    labs(x = NULL, y = "SigDoTS domains") +
    guides(
      colour = guide_legend(nrow = 1, byrow = TRUE),   # 20261123: legend in one row (was 2 rows)
      linetype = guide_legend(nrow = 1, byrow = TRUE)
    ) +
    nature_theme(show_legend = TRUE)
  plot
}

alt_required <- c(
  "rep", "method", "method_label", "K_input", "K_raw", "K_certified",
  "K_true", "ari_raw", "ari_certified", "ari_oracle",
  "boundary_f1_raw", "boundary_f1_certified", "failed"
)

plot_alt_directory <- function(config_name, config) {
  metrics_path <- file.path(
    config$directory,
    "alt_per_run_metrics_with_oracle.csv"
  )
  metrics <- read_metrics(metrics_path, paste0("ALT ", config_name), alt_required)
  stopifnot(identical(unique(metrics$pvalue_method), "bootstrap"))   # 20261117: bootstrap runs only
  if (!all(unique(metrics$K_input) == config$K_input)) {
    stop("ALT ", config_name, " has an unexpected K_input.", call. = FALSE)
  }
  successful <- metrics[
    completed_rows(metrics) & metrics$method_label %in% METHOD_LEVELS,
    ,
    drop = FALSE
  ]
  if (nrow(successful) != 30L ||
      !setequal(successful$method_label, METHOD_LEVELS)) {
    stop(
      "ALT ", config_name,
      " must have ten successful runs for each plotted method.",
      call. = FALSE
    )
  }
  successful$method_plot <- method_factor(successful$method_label)

  ari_source <- rbind(
    data.frame(
      successful[c("rep", "method", "method_label", "K_input")],
      partition = "Raw",
      ARI = successful$ari_raw
    ),
    data.frame(
      successful[c("rep", "method", "method_label", "K_input")],
      partition = "SigDoTS",
      ARI = successful$ari_certified
    ),
    data.frame(
      successful[c("rep", "method", "method_label", "K_input")],
      partition = "Oracle",
      ARI = successful$ari_oracle
    )
  )
  ari_source$method_plot <- method_factor(ari_source$method_label)
  ari_source$partition <- factor(
    ari_source$partition,
    levels = c("Raw", "SigDoTS", "Oracle")
  )
  ari_plot <- distribution_plot(
    ari_source,
    value_column = "ARI",
    y_label = "Adjusted Rand index",
    partitions = c("Raw", "SigDoTS", "Oracle")
  )
  ari_output <- ari_source
  ari_output$method_plot <- NULL
  save_figure(
    ari_plot,
    panel_dir,
    "Fig3_alt_raw_certified_oracle_ari",
    ari_output,
    height_mm = FIG_HEIGHT_LEGEND_MM
  )

  f1_source <- rbind(
    data.frame(
      successful[c("rep", "method", "method_label", "K_input")],
      partition = "Raw",
      boundary_f1 = successful$boundary_f1_raw
    ),
    data.frame(
      successful[c("rep", "method", "method_label", "K_input")],
      partition = "SigDoTS",
      boundary_f1 = successful$boundary_f1_certified
    )
  )
  f1_source$method_plot <- method_factor(f1_source$method_label)
  f1_source$partition <- factor(
    f1_source$partition,
    levels = c("Raw", "SigDoTS")
  )
  f1_plot <- distribution_plot(
    f1_source,
    value_column = "boundary_f1",
    y_label = "Boundary F1",
    partitions = c("Raw", "SigDoTS")
  )
  f1_output <- f1_source
  f1_output$method_plot <- NULL
  save_figure(
    f1_plot,
    panel_dir,
    "Fig3_alt_raw_certified_boundary_f1",
    f1_output,
    height_mm = FIG_HEIGHT_LEGEND_MM
  )

  k_source <- successful[c(
    "rep", "method", "method_label", "K_input",
    "K_raw", "K_certified", "K_true"
  )]
  k_source$method_plot <- method_factor(k_source$method_label)
  true_k <- unique(k_source$K_true)
  raw_k <- unique(k_source$K_raw)
  if (length(true_k) != 1L || length(raw_k) != 1L) {
    stop("ALT ", config_name, " does not have unique true/raw K.", call. = FALSE)
  }
  k_plot <- certified_k_plot(k_source, true_k, raw_k)
  k_output <- k_source
  k_output$method_plot <- NULL
  save_figure(
    k_plot,
    panel_dir,
    "Fig3_alt_certified_domain_number",
    k_output,
    height_mm = FIG_HEIGHT_LEGEND_MM
  )

  invisible(list(ari = ari_source, boundary_f1 = f1_source, K = k_source))
}

binomial_summary <- function(metrics) {
  rows <- lapply(METHOD_LEVELS, function(method_label) {
    method_rows <- metrics[metrics$method_label == method_label, , drop = FALSE]
    valid <- completed_rows(method_rows) &
      is.finite(method_rows$n_certified_splits)
    n_valid <- sum(valid)
    n_reject <- if (n_valid > 0L) {
      sum(method_rows$n_certified_splits[valid] > 0L)
    } else {
      0L
    }
    rate <- if (n_valid > 0L) n_reject / n_valid else NA_real_
    if (n_valid > 0L) {
      z <- stats::qnorm(0.975)
      denominator <- 1 + z^2 / n_valid
      centre <- (rate + z^2 / (2 * n_valid)) / denominator
      half_width <- z * sqrt(
        rate * (1 - rate) / n_valid + z^2 / (4 * n_valid^2)
      ) / denominator
      ci_lower <- max(0, centre - half_width)
      ci_upper <- min(1, centre + half_width)
    } else {
      ci_lower <- NA_real_
      ci_upper <- NA_real_
    }
    data.frame(
      method = method_rows$method[1],
      method_label = method_label,
      n_total = nrow(method_rows),
      n_valid = n_valid,
      n_reject = n_reject,
      rejection_rate = rate,
      ci_lower = ci_lower,
      ci_upper = ci_upper,
      failure_rate = mean(!completed_rows(method_rows)),
      alpha = unique(method_rows$alpha)[1],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

null_required <- c(
  "rep", "method", "method_label", "K_input", "K_raw", "K_certified",
  "alpha", "root_p", "n_certified_splits", "failed"
)
null_metrics <- read_metrics(
  file.path(null_dir, "null_per_run_metrics.csv"),
  "NULL",
  null_required,
  expected_reps = 100L
)
stopifnot(identical(unique(null_metrics$pvalue_method), "bootstrap"))   # 20261117: bootstrap runs only
if (!all(unique(null_metrics$K_input) == 10L) ||
    !setequal(null_metrics$method_label, METHOD_LEVELS)) {
  stop("NULL metrics do not contain the expected three K=10 methods.", call. = FALSE)
}

null_summary <- binomial_summary(null_metrics)
null_summary$method_plot <- method_factor(null_summary$method_label)
valid_summary <- null_summary[is.finite(null_summary$rejection_rate), , drop = FALSE]
type1_max <- max(c(0.1, valid_summary$ci_upper), na.rm = TRUE) * 1.04
type1_plot <- ggplot(
  valid_summary,
  aes(x = .data$method_plot, y = .data$rejection_rate)
) +
  geom_hline(
    yintercept = unique(null_summary$alpha),
    colour = reference_colours["True K"],
    linetype = "dashed",
    linewidth = LINE_WIDTH
  ) +
  geom_col(
    width = 0.58,
    fill = partition_colours["SigDoTS"],
    colour = "black",
    linewidth = LINE_WIDTH,
    alpha = 0.75
  ) +
  geom_errorbar(
    aes(ymin = .data$ci_lower, ymax = .data$ci_upper),
    width = 0.16,
    linewidth = LINE_WIDTH
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(breaks = c(0, 0.05, 0.25, 0.5)) +
  coord_cartesian(ylim = c(0, type1_max)) +
  labs(x = NULL, y = "Type I error") +
  nature_theme()
type1_output <- null_summary
type1_output$method_plot <- NULL
save_figure(
  type1_plot,
  panel_dir,
  "Fig3_null_type1_error",
  type1_output,
  height_mm = FIG_HEIGHT_MM
)

null_successful <- null_metrics[
  completed_rows(null_metrics) &
    is.finite(null_metrics$root_p) &
    null_metrics$method_label %in% METHOD_LEVELS,
  ,
  drop = FALSE
]
qq_source <- do.call(
  rbind,
  lapply(split(null_successful, null_successful$method_label), function(rows) {
    rows <- rows[order(rows$root_p), , drop = FALSE]
    data.frame(
      rep = rows$rep,
      method = rows$method,
      method_label = rows$method_label,
      theoretical = stats::ppoints(nrow(rows)),
      empirical = rows$root_p,
      stringsAsFactors = FALSE
    )
  })
)
rownames(qq_source) <- NULL
qq_source$method_plot <- method_factor(qq_source$method_label)
qq_plot <- ggplot(
  qq_source,
  aes(
    x = .data$theoretical,
    y = .data$empirical,
    colour = .data$method_plot,
    shape = .data$method_plot,
    group = .data$method_plot
  )
) +
  geom_abline(
    intercept = 0,
    slope = 1,
    colour = "#4D4D4D",
    linetype = "dashed",
    linewidth = LINE_WIDTH
  ) +
  geom_line(linewidth = LINE_WIDTH, alpha = 0.70) +
  geom_point(
    size = 0.90,
    stroke = 0.18,
    fill = "white",
    alpha = 0.85
  ) +
  scale_colour_manual(
    name = NULL,
    values = method_colours,
    breaks = METHOD_LEVELS
  ) +
  scale_shape_manual(
    name = NULL,
    values = method_shapes,
    breaks = METHOD_LEVELS
  ) +
  scale_x_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1)) +
  scale_y_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1)) +
  facet_wrap(~ method_plot, nrow = 1) +
  labs(
    x = "Theoretical quantile",
    y = "Empirical root p-value"
  ) +
  nature_theme(rotate_x = FALSE) +
  theme(
    panel.spacing.x = grid::unit(2, "mm"),
    strip.background = element_rect(fill = "grey94", colour = "grey70"),
    strip.text = element_text(size = BASE_SIZE)
  )
qq_output <- qq_source
qq_output$method_plot <- NULL
save_figure(
  qq_plot,
  panel_dir,
  "Fig3_null_root_pvalue_qq",
  qq_output,
  width_mm = QQ_WIDTH_MM,
  height_mm = QQ_HEIGHT_MM
)

null_k_source <- null_metrics[
  completed_rows(null_metrics) &
    is.finite(null_metrics$K_certified) &
    null_metrics$method_label %in% METHOD_LEVELS,
  c("rep", "method", "method_label", "K_input", "K_raw", "K_certified"),
  drop = FALSE
]
null_k_source$method_plot <- method_factor(null_k_source$method_label)
null_raw_k <- unique(null_k_source$K_raw)
if (length(null_raw_k) != 1L) {
  stop("NULL successful runs do not have a unique raw K.", call. = FALSE)
}
null_k_plot <- certified_k_plot(
  null_k_source,
  true_k = 1L,
  raw_k = null_raw_k
)
null_k_output <- null_k_source
null_k_output$method_plot <- NULL
save_figure(
  null_k_plot,
  panel_dir,
  "Fig3_null_certified_domain_number",
  null_k_output,
  height_mm = FIG_HEIGHT_LEGEND_MM
)

alt_outputs <- if (plot_alt) {
  outputs <- lapply(
    names(alt_configs),
    function(config_name) {
      plot_alt_directory(config_name, alt_configs[[config_name]])
    }
  )
  names(outputs) <- names(alt_configs)
  outputs
} else {
  list()
}

message("Completed Nature-style upstream-method figure regeneration.")
