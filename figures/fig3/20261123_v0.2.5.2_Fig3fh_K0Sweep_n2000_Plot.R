#!/usr/bin/env Rscript

# Plot-only regeneration of the 20260821 Poisson over-segmentation results (v0.2.5.1).
# This script reads completed result objects and never runs simulations or fits.
#
# 20261117 copy for the revised main Figure 3 f-h (K0 sweep at 2,000 units, bootstrap, v0.2.5.2):
# scripts/20260821_spaSigClustHC_v0.2.5.1_SimulationPoisson_DifferentOverSegK_Plot.R (md5 357587a1...), which drew
# the current Figure 3 f-h panels, with only the inputs and outputs changed:
#   inputs : results/20261117_v0.2.5.2_Sim2000/k0sweep_plotinput/{null_per_run_metrics.csv,
#            alt_per_run_metrics_with_oracle.csv}, written by 20261117_v0.2.5.2_Sim2000_K0PlotInput.R from experiment 1
#            (global null, 100 datasets per K0) and its k0labels rerun (three domains, 10 datasets per K0, with boundary
#            F1 and oracle ARI as in the 144-unit K0 scripts);
#   outputs: results/figures/simulation/20261117/Fig3/K0sweep_{null,alt}_fig_*.pdf (the original wrote fig_*.pdf
#            into the two result folders, so null and alt share basenames there).
#
# 20261123 copy (Guanao, 23 Nov: Figure 3 layout): same data and plots as 20261117 (md5 9739dd32...), except
#   every plot panel is a fixed square (fix_panels; f 19 mm, g and h 26 mm from 24 Nov so that they fill their row),
#   the canvas is fitted to each plot, the legends of the K and
#   ARI/F1 panels are in one row, and the output is results/figures/simulation/20261123/Fig3/.

suppressPackageStartupMessages({
  library(ggplot2)
  library(wesanderson)
})

invisible(utils::globalVariables(c(
  ".data", "K_factor", "K_input", "K_raw", "K_true",
  "alpha", "ci_lower", "ci_upper", "partition", "reference",
  "rejection_rate", "value"
)))

BASE_SIZE <- 7
FIG_WIDTH_MM <- 30
FIG_HEIGHT_MM <- 45
FIG_HEIGHT_WITH_LEGEND_MM <- 52
FIG_WIDTH_ORACLE_MM <- 45
FIG_HEIGHT_ORACLE_MM <- 58
QQ_WIDTH_MM <- 120
QQ_HEIGHT_MM <- 34
POINT_SIZE <- 1.25
LINE_WIDTH <- 0.25

palette_darjeeling <- unname(
  wesanderson::wes_palette("Darjeeling1", 5, type = "discrete")
)
colours <- c(
  raw = palette_darjeeling[5],
  certified = palette_darjeeling[4],
  oracle = palette_darjeeling[2],
  rejection = palette_darjeeling[2],
  reference = "#4D4D4D"
)
k_reference_colours <- c(
  "True K" = palette_darjeeling[2],
  "Raw K" = "#000000"
)
k_reference_linetypes <- c("True K" = "dashed", "Raw K" = "dashed")

get_project_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) > 0L) {
    script_path <- normalizePath(
      sub("^--file=", "", file_arg[1]),
      mustWork = TRUE
    )
    return(normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE))
  }

  current_dir <- normalizePath(getwd(), mustWork = TRUE)
  if (basename(current_dir) == "scripts") {
    return(normalizePath(file.path(current_dir, ".."), mustWork = TRUE))
  }
  current_dir
}

project_dir <- get_project_dir()
results_root <- file.path(project_dir, "results")
null_dir <- file.path(results_root, "20261117_v0.2.5.2_Sim2000", "k0sweep_plotinput")
alt_dir <- null_dir
OUT_DIR <- file.path(results_root, "figures", "simulation", "20261123", "Fig3")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

nature_theme <- function(base_size = BASE_SIZE, show_legend = FALSE) {
  theme_bw(base_size = base_size) +
    theme(
      aspect.ratio = 1,
      text = element_text(size = base_size, colour = "black"),
      axis.title = element_text(size = base_size, colour = "black"),
      axis.text = element_text(size = base_size, colour = "black"),
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size),
      legend.key.height = grid::unit(2.5, "mm"),
      legend.key.width = grid::unit(5, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.position = if (show_legend) "bottom" else "none",
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.18),
      plot.title = element_blank(),
      plot.margin = margin(1, 1, 1, 1, "mm")
    )
}

read_result_object <- function(path, label, required_columns) {
  if (!file.exists(path)) {
    stop(sprintf("Missing stored %s result table: %s", label, path),
         call. = FALSE)
  }

  if (grepl("\\.csv$", path, ignore.case = TRUE)) {
    object <- list(
      per_run = read.csv(path, stringsAsFactors = FALSE),
      settings = list()
    )
  } else {
    object <- readRDS(path)
    if (!is.list(object) || !is.data.frame(object$per_run) ||
        !is.list(object$settings)) {
      stop(sprintf("Malformed %s result object: %s", label, path),
           call. = FALSE)
    }
  }

  missing_columns <- setdiff(required_columns, names(object$per_run))
  if (length(missing_columns) > 0L) {
    stop(sprintf(
      "%s result object lacks required columns: %s",
      label, paste(missing_columns, collapse = ", ")
    ), call. = FALSE)
  }

  duplicate_key <- duplicated(
    object$per_run[c(intersect("delta", names(object$per_run)),
                     "rep", "K_input")]
  )
  if (any(duplicate_key)) {
    stop(sprintf("%s result object contains duplicate run keys.", label),
         call. = FALSE)
  }

  failed <- !is.na(object$per_run$failed) & object$per_run$failed
  if (any(failed)) {
    warning(sprintf(
      "%s contains %d failed run(s); figures use completed runs only.",
      label, sum(failed)
    ), call. = FALSE)
  }
  object
}

completed_rows <- function(per_run) {
  is.na(per_run$failed) | !per_run$failed
}


# 20261123: every plot panel in Figure 3 is a PANEL_MM square, so the subpanels of a (and of every other panel) have the
# same size; the canvas is the plot's own size, widened where a legend or the y title is longer than the plot.
PANEL_MM <- 19
PANEL_GH_MM <- 26   # 24 Nov (Guanao: g and h fill their whole row): g and h panels; f stays at PANEL_MM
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

  panel_mm <- if (grepl("root_pvalue_qq", basename)) PANEL_MM else PANEL_GH_MM
  g <- pad_to_fit(fix_panels(plot, panel_mm), y_label_of(plot))   # 20261123: fixed panel size; width_mm/height_mm unused
  size <- canvas_mm(g)
  ggsave(
    filename = pdf_path,
    plot = g,
    device = "pdf",
    width = size[["w"]] / 25.4,
    height = size[["h"]] / 25.4,
    units = "in"
  )
  write.csv(source_data, source_path, row.names = FALSE)
  message(sprintf("[figure] %s", pdf_path))
  message(sprintf("[source] %s", source_path))
}

null_required <- c(
  "rep", "K_input", "K_raw", "K_certified", "alpha", "root_p", "root_reject",
  "n_certified_splits", "failed"
)
alt_required <- c(
  "delta", "rep", "K_input", "K_raw", "K_certified", "K_true",
  "ari_raw", "ari_certified", "ari_oracle", "boundary_f1_raw",
  "boundary_f1_certified", "failed"
)

null_results <- read_result_object(
  file.path(null_dir, "null_per_run_metrics.csv"),
  "NULL",
  null_required
)
expected_null_reps <- 100L
expected_k_grid <- c(4L, 6L, 9L, 12L, 18L)
observed_null_reps <- sort(unique(null_results$per_run$rep))
observed_k_grid <- sort(unique(null_results$per_run$K_input))
expected_null_rows <- expected_null_reps * length(expected_k_grid)
if (nrow(null_results$per_run) != expected_null_rows ||
    length(observed_null_reps) != expected_null_reps ||
    !identical(as.integer(observed_k_grid), expected_k_grid)) {
  stop(sprintf(
    paste0(
      "NULL Rep100 object must contain %d rows, %d replicates, ",
      "and K={%s}."
    ),
    expected_null_rows,
    expected_null_reps,
    paste(expected_k_grid, collapse = ",")
  ), call. = FALSE)
}
alt_results <- read_result_object(
  file.path(alt_dir, "alt_per_run_metrics_with_oracle.csv"),
  "ALT",
  alt_required
)

# -------------------------------------------------------------------------
# NULL: certified domain number versus specified/raw K
# -------------------------------------------------------------------------

null_per_run <- null_results$per_run
null_ok <- completed_rows(null_per_run)
agreement_rows <- null_ok & is.finite(null_per_run$root_reject) &
  is.finite(null_per_run$n_certified_splits)
root_reject <- as.logical(null_per_run$root_reject[agreement_rows])
any_certified <- null_per_run$n_certified_splits[agreement_rows] > 0
if (any(root_reject != any_certified)) {
  stop(
    "NULL root_reject disagrees with the any-certified-split indicator.",
    call. = FALSE
  )
}

null_k_source <- null_per_run[
  null_ok & is.finite(null_per_run$K_certified),
  c("rep", "K_input", "K_raw", "K_certified")
]
null_k_source <- null_k_source[
  order(null_k_source$K_input, null_k_source$rep),
]
null_k_source$K_true <- 1L

k_grid_null <- sort(unique(null_k_source$K_input))
max_k_null <- max(c(null_k_source$K_input, null_k_source$K_raw), na.rm = TRUE)
null_k_source$K_factor <- factor(
  null_k_source$K_input,
  levels = k_grid_null,
  labels = as.character(k_grid_null)
)
raw_k_reference <- unique(null_k_source[c("K_input", "K_raw")])
raw_k_reference <- raw_k_reference[order(raw_k_reference$K_input), ]
raw_k_reference$K_factor <- factor(
  raw_k_reference$K_input,
  levels = k_grid_null,
  labels = as.character(k_grid_null)
)
raw_k_reference$reference <- "Raw K"
true_k_reference_null <- data.frame(
  K_true = 1L,
  reference = "True K",
  stringsAsFactors = FALSE
)

p_null_k <- ggplot(
  null_k_source,
  aes(x = .data$K_factor, y = .data$K_certified)
) +
  geom_hline(
    data = true_k_reference_null,
    aes(
      yintercept = .data$K_true,
      colour = .data$reference,
      linetype = .data$reference
    ),
    linewidth = LINE_WIDTH
  ) +
  geom_line(
    data = raw_k_reference,
    aes(
      x = .data$K_factor,
      y = .data$K_raw,
      group = 1,
      colour = .data$reference,
      linetype = .data$reference
    ),
    linewidth = LINE_WIDTH,
    inherit.aes = FALSE
  ) +
  geom_boxplot(
    width = 0.55,
    linewidth = LINE_WIDTH,
    outlier.shape = NA,
    fill = colours["certified"],
    colour = "black",
    alpha = 0.28,
    na.rm = TRUE
  ) +
  geom_point(
    shape = 21,
    size = POINT_SIZE,
    stroke = 0.18,
    colour = "black",
    fill = colours["certified"],
    alpha = 0.82,
    position = position_jitter(width = 0.10, height = 0, seed = 20260627),
    na.rm = TRUE
  ) +
  scale_colour_manual(
    name = NULL,
    values = k_reference_colours,
    breaks = c("True K", "Raw K")
  ) +
  scale_linetype_manual(
    name = NULL,
    values = k_reference_linetypes,
    breaks = c("True K", "Raw K")
  ) +
  scale_y_continuous(
    breaks = sort(unique(c(0, 1, k_grid_null))),
    limits = c(0, max_k_null + 1)
  ) +
  labs(x = "Specified K", y = "SigDoTS K") +
  guides(
    colour = guide_legend(nrow = 1, byrow = TRUE),   # 20261123: legend in one row (was 2 rows)
    linetype = guide_legend(nrow = 1, byrow = TRUE)
  ) +
  nature_theme(show_legend = TRUE)

save_figure(
  p_null_k,
  OUT_DIR,
  "K0sweep_null_fig_certified_domain_number",
  transform(null_k_source, K_factor = NULL),
  height_mm = FIG_HEIGHT_WITH_LEGEND_MM
)

# -------------------------------------------------------------------------
# NULL: root rejection rate by specified K
# -------------------------------------------------------------------------

null_rejection_rows <- null_per_run[
  null_ok & is.finite(null_per_run$root_reject),
  c("rep", "K_input", "alpha", "root_reject", "n_certified_splits")
]

null_rejection_source <- do.call(
  rbind,
  lapply(split(null_rejection_rows, null_rejection_rows$K_input), function(df) {
    reject <- as.logical(df$root_reject)
    n_reps <- length(reject)
    n_rejections <- sum(reject)
    rejection_rate <- n_rejections / n_reps
    z <- stats::qnorm(0.975)
    denominator <- 1 + z^2 / n_reps
    centre <- (rejection_rate + z^2 / (2 * n_reps)) / denominator
    half_width <- z * sqrt(
      rejection_rate * (1 - rejection_rate) / n_reps +
        z^2 / (4 * n_reps^2)
    ) / denominator
    data.frame(
      K_input = df$K_input[1],
      n_reps = n_reps,
      n_rejections = n_rejections,
      rejection_rate = rejection_rate,
      ci_lower = max(0, centre - half_width),
      ci_upper = min(1, centre + half_width),
      alpha = df$alpha[1],
      stringsAsFactors = FALSE
    )
  })
)
rownames(null_rejection_source) <- NULL
null_rejection_source <- null_rejection_source[
  order(null_rejection_source$K_input),
]
null_rejection_source$K_factor <- factor(
  null_rejection_source$K_input,
  levels = sort(unique(null_rejection_source$K_input))
)
alpha_reference <- unique(null_rejection_source$alpha)
if (length(alpha_reference) != 1L || !is.finite(alpha_reference)) {
  stop("NULL runs do not contain one finite alpha value.", call. = FALSE)
}

p_null_rejection <- ggplot(
  null_rejection_source,
  aes(x = .data$K_factor, y = .data$rejection_rate)
) +
  geom_hline(
    yintercept = alpha_reference,
    colour = palette_darjeeling[2],
    linetype = "dashed",
    linewidth = LINE_WIDTH
  ) +
  geom_col(
    width = 0.58,
    fill = colours["rejection"],
    colour = "black",
    linewidth = LINE_WIDTH,
    alpha = 0.75
  ) +
  geom_errorbar(
    aes(ymin = .data$ci_lower, ymax = .data$ci_upper),
    width = 0.16,
    linewidth = LINE_WIDTH,
    colour = "black"
  ) +
  scale_y_continuous(
    limits = c(0, max(null_rejection_source$ci_upper) * 1.04),
    breaks = c(0, 0.05, 0.10, 0.15)
  ) +
  labs(x = "Specified K", y = "Type I error") +
  nature_theme()

null_rejection_output_source <- null_rejection_source
null_rejection_output_source$K_factor <- NULL
save_figure(
  p_null_rejection,
  OUT_DIR,
  "K0sweep_null_fig_type1_error",
  null_rejection_output_source,
  height_mm = FIG_HEIGHT_MM
)

# -------------------------------------------------------------------------
# NULL: root p-value QQ plot by specified K
# -------------------------------------------------------------------------

null_qq_rows <- null_per_run[
  null_ok & is.finite(null_per_run$root_p),
  c("rep", "K_input", "root_p")
]
null_qq_source <- do.call(
  rbind,
  lapply(split(null_qq_rows, null_qq_rows$K_input), function(df) {
    df <- df[order(df$root_p), , drop = FALSE]
    data.frame(
      rep = df$rep,
      K_input = df$K_input,
      theoretical = stats::qunif(stats::ppoints(nrow(df))),
      empirical = df$root_p,
      stringsAsFactors = FALSE
    )
  })
)
rownames(null_qq_source) <- NULL
null_qq_source$K_factor <- factor(
  null_qq_source$K_input,
  levels = k_grid_null,
  labels = paste0("K = ", k_grid_null)
)

p_null_qq <- ggplot(
  null_qq_source,
  aes(x = .data$theoretical, y = .data$empirical)
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = colours["reference"],
    linewidth = LINE_WIDTH
  ) +
  geom_point(
    shape = 21,
    size = 0.9,
    stroke = 0.18,
    colour = "black",
    fill = colours["raw"],
    alpha = 0.82
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.5, 1)
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.5, 1)
  ) +
  facet_wrap(~ K_factor, nrow = 1) +
  labs(
    x = "Theoretical quantile (Uniform)",
    y = "Empirical root p-value"
  ) +
  nature_theme() +
  theme(
    panel.spacing.x = grid::unit(3, "mm"),
    strip.background = element_rect(fill = "grey94", colour = "grey70"),
    strip.text = element_text(size = BASE_SIZE)
  )

null_qq_output_source <- null_qq_source
null_qq_output_source$K_factor <- NULL
save_figure(
  p_null_qq,
  OUT_DIR,
  "K0sweep_null_fig_root_pvalue_qq",
  null_qq_output_source,
  width_mm = QQ_WIDTH_MM,
  height_mm = QQ_HEIGHT_MM
)

# -------------------------------------------------------------------------
# ALT: raw versus certified ARI
# -------------------------------------------------------------------------

alt_per_run <- alt_results$per_run
alt_ok <- completed_rows(alt_per_run)
alt_per_run <- alt_per_run[alt_ok, ]
k_grid_alt <- sort(unique(alt_per_run$K_input))
k_levels_alt <- as.character(k_grid_alt)

alt_ari_source <- rbind(
  data.frame(
    delta = alt_per_run$delta,
    rep = alt_per_run$rep,
    K_input = alt_per_run$K_input,
    partition = "Raw",
    value = alt_per_run$ari_raw,
    stringsAsFactors = FALSE
  ),
  data.frame(
    delta = alt_per_run$delta,
    rep = alt_per_run$rep,
    K_input = alt_per_run$K_input,
    partition = "SigDoTS",
    value = alt_per_run$ari_certified,
    stringsAsFactors = FALSE
  )
)
alt_ari_source$K_factor <- factor(
  alt_ari_source$K_input,
  levels = k_grid_alt,
  labels = k_levels_alt
)
alt_ari_source$partition <- factor(
  alt_ari_source$partition,
  levels = c("Raw", "SigDoTS")
)

partition_colours <- c(
  "Raw" = unname(colours["raw"]),
  "SigDoTS" = unname(colours["certified"])
)
partition_shapes <- c("Raw" = 21, "SigDoTS" = 24)

p_alt_ari <- ggplot(
  alt_ari_source,
  aes(
    x = .data$K_factor,
    y = .data$value,
    fill = .data$partition,
    colour = .data$partition,
    group = interaction(.data$K_factor, .data$partition)
  )
) +
  geom_boxplot(
    width = 0.55,
    linewidth = LINE_WIDTH,
    outlier.shape = NA,
    alpha = 0.28,
    position = position_dodge(width = 0.68),
    na.rm = TRUE
  ) +
  geom_point(
    aes(shape = .data$partition),
    size = 0.8,
    stroke = 0.18,
    alpha = 0.75,
    position = position_jitterdodge(
      jitter.width = 0.08,
      dodge.width = 0.68,
      seed = 20260627
    ),
    na.rm = TRUE
  ) +
  scale_fill_manual(name = NULL, values = partition_colours) +
  scale_colour_manual(name = NULL, values = partition_colours) +
  scale_shape_manual(name = NULL, values = partition_shapes) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Specified K", y = "ARI") +
  guides(
    fill = guide_legend(nrow = 1, byrow = TRUE),     # 20261123: legend in one row (was 2 rows)
    colour = guide_legend(nrow = 1, byrow = TRUE),
    shape = guide_legend(nrow = 1, byrow = TRUE)
  ) +
  nature_theme(show_legend = TRUE)

alt_ari_output_source <- alt_ari_source
alt_ari_output_source$K_factor <- NULL
save_figure(
  p_alt_ari,
  OUT_DIR,
  "K0sweep_alt_fig_raw_certified_ari",
  alt_ari_output_source,
  height_mm = FIG_HEIGHT_WITH_LEGEND_MM
)

# -------------------------------------------------------------------------
# ALT: raw versus certified versus hierarchy-constrained oracle ARI
# -------------------------------------------------------------------------

alt_oracle_ari_source <- rbind(
  alt_ari_output_source,
  data.frame(
    delta = alt_per_run$delta,
    rep = alt_per_run$rep,
    K_input = alt_per_run$K_input,
    partition = "Oracle",
    value = alt_per_run$ari_oracle,
    stringsAsFactors = FALSE
  )
)
alt_oracle_ari_source$K_factor <- factor(
  alt_oracle_ari_source$K_input,
  levels = k_grid_alt,
  labels = k_levels_alt
)
alt_oracle_ari_source$partition <- factor(
  alt_oracle_ari_source$partition,
  levels = c("Raw", "SigDoTS", "Oracle")
)
oracle_partition_colours <- c(
  "Raw" = unname(colours["raw"]),
  "SigDoTS" = unname(colours["certified"]),
  "Oracle" = unname(colours["oracle"])
)
oracle_partition_shapes <- c("Raw" = 21, "SigDoTS" = 22, "Oracle" = 24)

p_alt_oracle_ari <- ggplot(
  alt_oracle_ari_source,
  aes(
    x = .data$K_factor,
    y = .data$value,
    fill = .data$partition,
    colour = .data$partition,
    group = interaction(.data$K_factor, .data$partition)
  )
) +
  geom_boxplot(
    width = 0.55,
    linewidth = LINE_WIDTH,
    outlier.shape = NA,
    alpha = 0.28,
    position = position_dodge(width = 0.72),
    na.rm = TRUE
  ) +
  geom_point(
    aes(shape = .data$partition),
    size = 0.8,
    stroke = 0.18,
    alpha = 0.75,
    position = position_jitterdodge(
      jitter.width = 0.08,
      dodge.width = 0.72,
      seed = 20260821
    ),
    na.rm = TRUE
  ) +
  scale_fill_manual(name = NULL, values = oracle_partition_colours) +
  scale_colour_manual(name = NULL, values = oracle_partition_colours) +
  scale_shape_manual(name = NULL, values = oracle_partition_shapes) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Specified K", y = "Adjusted Rand index") +
  guides(
    fill = guide_legend(ncol = 1, byrow = TRUE),
    colour = guide_legend(ncol = 1, byrow = TRUE),
    shape = guide_legend(ncol = 1, byrow = TRUE)
  ) +
  nature_theme(show_legend = TRUE) +
  theme(legend.direction = "vertical")

alt_oracle_ari_output_source <- alt_oracle_ari_source
alt_oracle_ari_output_source$K_factor <- NULL
save_figure(
  p_alt_oracle_ari,
  OUT_DIR,
  "K0sweep_alt_fig_raw_certified_oracle_ari",
  alt_oracle_ari_output_source,
  width_mm = FIG_WIDTH_ORACLE_MM,
  height_mm = FIG_HEIGHT_ORACLE_MM
)

# -------------------------------------------------------------------------
# ALT: certified domain number
# -------------------------------------------------------------------------

alt_k_source <- alt_per_run[
  is.finite(alt_per_run$K_certified),
  c("delta", "rep", "K_input", "K_raw", "K_certified", "K_true")
]
alt_k_source$K_factor <- factor(
  alt_k_source$K_input,
  levels = k_grid_alt,
  labels = k_levels_alt
)
true_k <- unique(alt_k_source$K_true)
if (length(true_k) != 1L || !is.finite(true_k)) {
  stop("ALT runs do not contain one finite true K value.", call. = FALSE)
}
true_k_reference <- data.frame(
  K_true = true_k,
  reference = "True K",
  stringsAsFactors = FALSE
)
raw_k_reference_alt <- unique(
  alt_k_source[c("K_input", "K_raw", "K_factor")]
)
raw_k_reference_alt <- raw_k_reference_alt[
  order(raw_k_reference_alt$K_input),
]
raw_k_reference_alt$reference <- "Raw K"

p_alt_k <- ggplot(
  alt_k_source,
  aes(x = .data$K_factor, y = .data$K_certified)
) +
  geom_hline(
    data = true_k_reference,
    aes(
      yintercept = .data$K_true,
      colour = .data$reference,
      linetype = .data$reference
    ),
    linewidth = LINE_WIDTH
  ) +
  geom_line(
    data = raw_k_reference_alt,
    aes(
      x = .data$K_factor,
      y = .data$K_raw,
      group = 1,
      colour = .data$reference,
      linetype = .data$reference
    ),
    linewidth = LINE_WIDTH,
    inherit.aes = FALSE
  ) +
  geom_boxplot(
    width = 0.55,
    linewidth = LINE_WIDTH,
    outlier.shape = NA,
    fill = colours["certified"],
    colour = "black",
    alpha = 0.28,
    na.rm = TRUE
  ) +
  geom_point(
    shape = 21,
    size = POINT_SIZE,
    stroke = 0.18,
    colour = "black",
    fill = colours["certified"],
    alpha = 0.78,
    position = position_jitter(width = 0.10, height = 0, seed = 20260627),
    na.rm = TRUE
  ) +
  scale_colour_manual(
    name = NULL,
    values = k_reference_colours,
    breaks = c("True K", "Raw K")
  ) +
  scale_linetype_manual(
    name = NULL,
    values = k_reference_linetypes,
    breaks = c("True K", "Raw K")
  ) +
  scale_y_continuous(
    breaks = sort(unique(c(0, true_k, k_grid_alt))),
    limits = c(0, max(alt_k_source$K_raw) + 1)
  ) +
  labs(x = "Specified K", y = "SigDoTS K") +
  guides(
    colour = guide_legend(nrow = 1, byrow = TRUE),   # 20261123: legend in one row (was 2 rows)
    linetype = guide_legend(nrow = 1, byrow = TRUE)
  ) +
  nature_theme(show_legend = TRUE)

alt_k_output_source <- alt_k_source
alt_k_output_source$K_factor <- NULL
save_figure(
  p_alt_k,
  OUT_DIR,
  "K0sweep_alt_fig_certified_domain_number",
  alt_k_output_source,
  height_mm = FIG_HEIGHT_WITH_LEGEND_MM
)

# -------------------------------------------------------------------------
# ALT: raw versus certified boundary F1
# -------------------------------------------------------------------------

alt_f1_source <- rbind(
  data.frame(
    delta = alt_per_run$delta,
    rep = alt_per_run$rep,
    K_input = alt_per_run$K_input,
    partition = "Raw",
    value = alt_per_run$boundary_f1_raw,
    stringsAsFactors = FALSE
  ),
  data.frame(
    delta = alt_per_run$delta,
    rep = alt_per_run$rep,
    K_input = alt_per_run$K_input,
    partition = "SigDoTS",
    value = alt_per_run$boundary_f1_certified,
    stringsAsFactors = FALSE
  )
)
alt_f1_source$K_factor <- factor(
  alt_f1_source$K_input,
  levels = k_grid_alt,
  labels = k_levels_alt
)
alt_f1_source$partition <- factor(
  alt_f1_source$partition,
  levels = c("Raw", "SigDoTS")
)

p_alt_f1 <- ggplot(
  alt_f1_source,
  aes(
    x = .data$K_factor,
    y = .data$value,
    fill = .data$partition,
    colour = .data$partition,
    group = interaction(.data$K_factor, .data$partition)
  )
) +
  geom_boxplot(
    width = 0.55,
    linewidth = LINE_WIDTH,
    outlier.shape = NA,
    alpha = 0.28,
    position = position_dodge(width = 0.68),
    na.rm = TRUE
  ) +
  geom_point(
    aes(shape = .data$partition),
    size = 0.8,
    stroke = 0.18,
    alpha = 0.75,
    position = position_jitterdodge(
      jitter.width = 0.08,
      dodge.width = 0.68,
      seed = 20260627
    ),
    na.rm = TRUE
  ) +
  scale_fill_manual(name = NULL, values = partition_colours) +
  scale_colour_manual(name = NULL, values = partition_colours) +
  scale_shape_manual(name = NULL, values = partition_shapes) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Specified K", y = "Boundary F1") +
  guides(
    fill = guide_legend(nrow = 1, byrow = TRUE),     # 20261123: legend in one row (was 2 rows)
    colour = guide_legend(nrow = 1, byrow = TRUE),
    shape = guide_legend(nrow = 1, byrow = TRUE)
  ) +
  nature_theme(show_legend = TRUE)

alt_f1_output_source <- alt_f1_source
alt_f1_output_source$K_factor <- NULL
save_figure(
  p_alt_f1,
  OUT_DIR,
  "K0sweep_alt_fig_raw_certified_boundary_f1",
  alt_f1_output_source,
  height_mm = FIG_HEIGHT_WITH_LEGEND_MM
)

message("Completed plot-only over-segmentation figure regeneration.")
