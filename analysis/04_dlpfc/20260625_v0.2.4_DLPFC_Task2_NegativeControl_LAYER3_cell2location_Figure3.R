# 20260625_v0.2.4_DLPFC_Task2_NegativeControl_LAYER3_cell2location_Figure3.R
#
# Figure 3 panels for the DLPFC 151673 Layer 3 negative-control result:
#   a. cell2location cell-type proportions as L3-interior spatial pie charts.
#   a_2. cell2location cell-type proportions as whole-slice spatial pie charts.
#   b-d. K = 2, 3, 4 BANKSY oversegmentation cell-type enrichment dot matrices.
#
# Inputs are cached outputs from:
#   - Full-resolution cell2location rerun using `cellType_hc`
#   - Task 2 DLPFC Layer 3 negative-control BANKSY K sweep
#
# Run:
#   Rscript scripts/20260625_v0.2.4_DLPFC_Task2_NegativeControl_LAYER3_cell2location_Figure3.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(wesanderson)
})

# -----------------------------------------------------------------------------
# Paths and constants
# -----------------------------------------------------------------------------
PROJECT_ROOT <- "/home/guanao/Projects/spaSigClust"
SAMPLE_ID <- "151673"
MIN_MEAN_SHARE <- 0.01
EPS <- 1e-3

K_SWEEP_DIR <- file.path(
  PROJECT_ROOT, "results",
  "20260625_spaSigClustHC_DLPFC_151673_v0.2.4_Task2_NegativeControl_LAYER3_BANKSY_K_sweep_depth0.25-0.75"
)
CELL2LOC_DIR <- file.path(K_SWEEP_DIR, "cell2location_full_celltype_cellType_hc")
ABUNDANCE_CSV <- file.path(CELL2LOC_DIR, SAMPLE_ID, "abundance_per_spot.csv")
K_SWEEP_RDS <- file.path(
  K_SWEEP_DIR,
  sprintf("dlpfc_%s_task2_K_sweep_results.rds", SAMPLE_ID)
)

OUT_DIR <- file.path(K_SWEEP_DIR, "figure3_l3_negative_control")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

BASE_PT <- 7
NATURE_WIDTH_MM <- 180
SPATIAL_WIDTH_MM <- NATURE_WIDTH_MM / 3
SPATIAL_HEIGHT_MM <- 68
L3_SPATIAL_WIDTH_MM <- NATURE_WIDTH_MM / 4
L3_SPATIAL_HEIGHT_MM <- 62
SPATIAL_PIE_RADIUS_SCALE <- 0.42
L3_PIE_RADIUS_SCALE <- 0.54
HEATMAP_WIDTH_MM <- 90

# -----------------------------------------------------------------------------
# Theme and palettes
# -----------------------------------------------------------------------------
theme_pub_base <- function() {
  theme_bw(base_size = BASE_PT) +
    theme(
      text = element_text(size = BASE_PT, colour = "black"),
      axis.text = element_text(size = BASE_PT, colour = "black"),
      axis.title = element_text(size = BASE_PT),
      legend.title = element_text(size = BASE_PT),
      legend.text = element_text(size = BASE_PT),
      legend.key.size = unit(2.5, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(1, "mm"),
      strip.text = element_text(size = BASE_PT),
      strip.background = element_rect(fill = "grey92", colour = NA),
      panel.grid = element_blank(),
      plot.title = element_blank(),
      plot.margin = margin(1, 1, 1, 1, "mm")
    )
}

theme_pub_spatial <- function() {
  theme_pub_base() +
    theme(
      aspect.ratio = 1,
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      legend.position = "bottom",
      legend.box = "horizontal",
      panel.border = element_blank()
    )
}

zissou_continuous <- function(n = 100L) {
  pal <- tryCatch(
    wesanderson::wes_palette("Zissou1", n = n, type = "continuous"),
    error = function(e) NULL
  )
  if (!is.null(pal)) return(as.character(pal))
  grDevices::colorRampPalette(c("#3B9AB2", "#EBCC2A", "#F21A00"))(n)
}

zissou1_continuous_name <- function(n = 100L) {
  pal <- tryCatch(
    wesanderson::wes_palette("Zissou1Continuous", n = n, type = "continuous"),
    error = function(e) NULL
  )
  if (!is.null(pal)) return(as.character(pal))
  zissou_continuous(n)
}

celltype_palette <- function(cell_types) {
  pal <- zissou_continuous(max(3L, length(cell_types)))
  setNames(pal[seq_along(cell_types)], cell_types)
}

mm_to_in <- function(x) x / 25.4

# -----------------------------------------------------------------------------
# Data preparation
# -----------------------------------------------------------------------------
load_inputs <- function() {
  if (!file.exists(ABUNDANCE_CSV))
    stop("Missing cell2location abundance CSV: ", ABUNDANCE_CSV)
  if (!file.exists(K_SWEEP_RDS))
    stop("Missing K-sweep RDS: ", K_SWEEP_RDS)

  abundance <- read.csv(ABUNDANCE_CSV, stringsAsFactors = FALSE,
                        check.names = FALSE)
  k_sweep <- readRDS(K_SWEEP_RDS)

  required <- c("sample_id", "barcode", "spot_idx_in_section", "x_pxl", "y_pxl")
  missing_required <- setdiff(required, names(abundance))
  if (length(missing_required) > 0L)
    stop("Abundance CSV missing required columns: ",
         paste(missing_required, collapse = ", "))

  list(abundance = abundance, k_sweep = k_sweep)
}

celltype_columns <- function(abundance) {
  meta <- c("sample_id", "barcode", "spot_idx_in_section", "hssc_label",
            "x_pxl", "y_pxl")
  setdiff(names(abundance), meta)
}

prepare_l3_interior <- function(abundance, k_sweep) {
  cts <- celltype_columns(abundance)
  idx <- as.integer(k_sweep$mask_global_idx)
  matched <- abundance[match(idx, abundance$spot_idx_in_section), , drop = FALSE]
  if (any(is.na(matched$spot_idx_in_section))) {
    stop("Could not match all L3 interior spot indices to abundance rows.")
  }

  coords <- as.data.frame(k_sweep$coords_sub)
  names(coords) <- c("x", "y")
  matched$x_l3 <- coords$x
  matched$y_l3 <- coords$y
  if (max(abs(matched$x_pxl - matched$x_l3), na.rm = TRUE) > 1e-6 ||
      max(abs(matched$y_pxl - matched$y_l3), na.rm = TRUE) > 1e-6) {
    warning("K-sweep coordinates differ from abundance CSV coordinates; ",
            "using K-sweep coords_sub for plotting.")
  }

  mean_abundance <- colMeans(matched[, cts, drop = FALSE], na.rm = TRUE)
  mean_share <- mean_abundance / sum(mean_abundance)
  keep_cts <- names(mean_share)[mean_share >= MIN_MEAN_SHARE]
  keep_cts <- keep_cts[order(mean_share[keep_cts], decreasing = TRUE)]
  if (length(keep_cts) == 0L)
    stop("No cell types passed MIN_MEAN_SHARE = ", MIN_MEAN_SHARE)

  prop <- as.matrix(matched[, keep_cts, drop = FALSE])
  row_sum <- rowSums(prop)
  row_sum[row_sum <= 0 | !is.finite(row_sum)] <- NA_real_
  prop <- sweep(prop, 1, row_sum, "/")
  prop[!is.finite(prop)] <- 0

  for (ct in keep_cts) matched[[paste0("prop_", ct)]] <- prop[, ct]

  list(
    spots = matched,
    cell_types = keep_cts,
    mean_share = mean_share,
    prop = prop
  )
}

prepare_whole_slice <- function(abundance, cell_types, selection_mean_share) {
  missing_cts <- setdiff(cell_types, names(abundance))
  if (length(missing_cts) > 0L)
    stop("Whole-slice abundance table missing selected cell types: ",
         paste(missing_cts, collapse = ", "))

  spots <- abundance
  spots$x_l3 <- spots$x_pxl
  spots$y_l3 <- spots$y_pxl

  prop <- as.matrix(spots[, cell_types, drop = FALSE])
  row_sum <- rowSums(prop)
  row_sum[row_sum <= 0 | !is.finite(row_sum)] <- NA_real_
  prop <- sweep(prop, 1, row_sum, "/")
  prop[!is.finite(prop)] <- 0

  for (ct in cell_types) spots[[paste0("prop_", ct)]] <- prop[, ct]

  list(
    spots = spots,
    cell_types = cell_types,
    mean_share = selection_mean_share,
    prop = prop
  )
}

# -----------------------------------------------------------------------------
# Jensen-Shannon homogeneity metrics
# -----------------------------------------------------------------------------
clamp01 <- function(x) {
  min(1, max(0, x))
}

js_divergence_base2 <- function(p, q) {
  stopifnot(
    length(p) == length(q),
    all(p >= 0),
    all(q >= 0)
  )

  p <- p / sum(p)
  q <- q / sum(q)
  m <- 0.5 * (p + q)

  kl_term <- function(x, y) {
    keep <- x > 0
    sum(x[keep] * log2(x[keep] / y[keep]))
  }

  0.5 * kl_term(p, m) + 0.5 * kl_term(q, m)
}

local_js_homogeneity <- function(P, edges) {
  stopifnot(
    is.matrix(P),
    is.matrix(edges),
    ncol(edges) == 2L
  )
  if (nrow(edges) == 0L)
    stop("Local homogeneity requires at least one spatial edge.")

  js <- vapply(seq_len(nrow(edges)), function(e) {
    js_divergence_base2(P[edges[e, 1], ], P[edges[e, 2], ])
  }, numeric(1))

  clamp01(1 - mean(js))
}

entropy_base2 <- function(p) {
  keep <- p > 0
  -sum(p[keep] * log2(p[keep]))
}

global_js_homogeneity <- function(P) {
  stopifnot(is.matrix(P))
  n <- nrow(P)
  K <- ncol(P)
  if (n <= 1L || K <= 1L)
    stop("Global homogeneity requires n > 1 and K > 1.")

  p_bar <- colMeans(P)
  gjsd <- entropy_base2(p_bar) - mean(apply(P, 1L, entropy_base2))
  upper_bound <- log2(min(n, K))

  clamp01(1 - gjsd / upper_bound)
}

build_knn_edges <- function(coords, k = 6L) {
  coords <- as.matrix(coords)
  stopifnot(ncol(coords) == 2L)
  n <- nrow(coords)
  if (n <= 1L)
    stop("KNN edge construction requires at least two spots.")

  k <- min(as.integer(k), n - 1L)
  d <- as.matrix(stats::dist(coords))
  diag(d) <- Inf

  edges <- do.call(rbind, lapply(seq_len(n), function(i) {
    nn <- order(d[i, ])[seq_len(k)]
    cbind(i, nn)
  }))
  edges <- t(apply(edges, 1L, sort))
  edges <- unique(edges)
  storage.mode(edges) <- "integer"
  colnames(edges) <- c("i", "j")
  edges
}

write_l3_homogeneity_metrics <- function(prepared, out_dir, k_nn = 6L) {
  P <- prepared$prop
  keep <- rowSums(P) > 0
  P <- P[keep, , drop = FALSE]
  spots <- prepared$spots[keep, , drop = FALSE]
  coords <- spots[, c("x_l3", "y_l3")]
  edges <- build_knn_edges(coords, k = k_nn)

  local_h <- local_js_homogeneity(P, edges)
  global_h <- global_js_homogeneity(P)

  metrics <- data.frame(
    sample_id = SAMPLE_ID,
    domain = "Layer3 interior",
    local_js_homogeneity = local_h,
    global_js_homogeneity = global_h,
    n_spots = nrow(P),
    n_cell_types = ncol(P),
    k_nn = as.integer(min(k_nn, nrow(P) - 1L)),
    n_edges = nrow(edges),
    cell_types = paste(colnames(P), collapse = ";"),
    stringsAsFactors = FALSE
  )

  out_csv <- file.path(out_dir, "Fig3_L3_cell2location_homogeneity_metrics.csv")
  out_rds <- file.path(out_dir, "Fig3_L3_cell2location_homogeneity_metrics_source.rds")
  write.csv(metrics, out_csv, row.names = FALSE)
  saveRDS(list(
    metrics = metrics,
    composition = P,
    spots = spots,
    edges = edges,
    selected_cell_types = colnames(P)
  ), out_rds)

  message(sprintf(
    "[Fig3] L3 homogeneity: local=%.4f, global=%.4f (n=%d, K=%d, k=%d, edges=%d)",
    local_h, global_h, nrow(P), ncol(P), metrics$k_nn, nrow(edges)
  ))

  invisible(metrics)
}

# -----------------------------------------------------------------------------
# Spatial pie panel
# -----------------------------------------------------------------------------
median_nn_distance <- function(coords) {
  d <- as.matrix(stats::dist(coords))
  diag(d) <- Inf
  stats::median(apply(d, 1, min), na.rm = TRUE)
}

make_pie_polygons <- function(spots, prop, cell_types, radius) {
  rows <- vector("list", nrow(spots) * length(cell_types))
  k <- 0L
  for (i in seq_len(nrow(spots))) {
    p <- as.numeric(prop[i, ])
    p[!is.finite(p)] <- 0
    if (sum(p) <= 0) next
    p <- p / sum(p)
    starts <- c(0, head(cumsum(p), -1))
    ends <- cumsum(p)
    for (j in seq_along(cell_types)) {
      if (p[j] <= 1e-6) next
      theta <- seq(starts[j] * 2 * pi, ends[j] * 2 * pi, length.out = 12L)
      k <- k + 1L
      rows[[k]] <- data.frame(
        pie_id = sprintf("%s_%s", spots$barcode[i], cell_types[j]),
        barcode = spots$barcode[i],
        spot_idx_in_section = spots$spot_idx_in_section[i],
        cell_type = cell_types[j],
        proportion = p[j],
        x = c(spots$x_l3[i], spots$x_l3[i] + radius * cos(theta)),
        y = c(-spots$y_l3[i], -spots$y_l3[i] + radius * sin(theta)),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows[seq_len(k)])
}

write_spatial_pies <- function(prepared, out_pdf, panel_name,
                               width_mm = SPATIAL_WIDTH_MM,
                               height_mm = SPATIAL_HEIGHT_MM,
                               radius_scale = SPATIAL_PIE_RADIUS_SCALE) {
  spots <- prepared$spots
  cell_types <- prepared$cell_types
  prop <- prepared$prop
  pal <- celltype_palette(cell_types)
  radius <- radius_scale * median_nn_distance(as.matrix(spots[, c("x_l3", "y_l3")]))
  pie_df <- make_pie_polygons(spots, prop, cell_types, radius)

  source_long <- reshape(
    spots[, c("sample_id", "barcode", "spot_idx_in_section", "x_l3", "y_l3",
              paste0("prop_", cell_types)), drop = FALSE],
    varying = paste0("prop_", cell_types),
    v.names = "proportion",
    timevar = "cell_type",
    times = cell_types,
    direction = "long"
  )
  rownames(source_long) <- NULL
  names(source_long)[names(source_long) == "x_l3"] <- "x"
  names(source_long)[names(source_long) == "y_l3"] <- "y"
  source_long <- source_long[order(source_long$spot_idx_in_section,
                                   source_long$cell_type), ]

  p <- ggplot(pie_df, aes(x = .data$x, y = .data$y,
                          group = .data$pie_id,
                          fill = .data$cell_type)) +
    geom_polygon(colour = NA) +
    coord_fixed(expand = FALSE, clip = "off") +
    scale_fill_manual(values = pal, name = NULL,
                      guide = guide_legend(
                        nrow = 2, byrow = TRUE,
                        override.aes = list(colour = NA))) +
    theme_pub_spatial() +
    labs(x = NULL, y = NULL)

  ggsave(out_pdf, p, device = "pdf",
         width = mm_to_in(width_mm),
         height = mm_to_in(height_mm),
         units = "in", limitsize = FALSE)

  out_csv <- sub("\\.pdf$", "_source.csv", out_pdf)
  out_rds <- sub("\\.pdf$", "_source.rds", out_pdf)
  write.csv(source_long, out_csv, row.names = FALSE)
  saveRDS(list(
    panel = panel_name,
    plot_data = source_long,
    polygon_data = pie_df,
    selected_cell_types = cell_types,
    mean_share = prepared$mean_share,
    palette = pal,
    radius_pixels = radius,
    radius_scale = radius_scale,
    dimensions_mm = c(width = width_mm, height = height_mm)
  ), out_rds)

  invisible(list(pdf = out_pdf, csv = out_csv, rds = out_rds))
}

# -----------------------------------------------------------------------------
# Enrichment dot-matrix panels
# -----------------------------------------------------------------------------
enrichment_table_for_K <- function(prepared, k_sweep, K) {
  r <- k_sweep$per_K_results[[as.character(K)]]
  if (is.null(r)) stop("K-sweep result missing K = ", K)

  cell_types <- prepared$cell_types
  prop <- prepared$prop
  cluster <- factor(paste0("Cluster ", r$cl_labels),
                    levels = paste0("Cluster ", seq_len(K)))
  global <- colMeans(prop[, cell_types, drop = FALSE], na.rm = TRUE)

  rows <- list()
  for (cl in levels(cluster)) {
    mask <- cluster == cl
    cl_prop <- colMeans(prop[mask, cell_types, drop = FALSE], na.rm = TRUE)
    for (ct in cell_types) {
      rows[[length(rows) + 1L]] <- data.frame(
        sample_id = SAMPLE_ID,
        K_overseg = K,
        cluster = cl,
        cell_type = ct,
        n_spots = sum(mask),
        cluster_proportion = cl_prop[[ct]],
        global_proportion = global[[ct]],
        log2OE = log2((cl_prop[[ct]] + EPS) / (global[[ct]] + EPS)),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

heatmap_dims <- function(n_ct, n_cluster, width_mm = HEATMAP_WIDTH_MM,
                         xlab_mm = 24, legend_mm = 10, margin_mm = 4) {
  panel_h <- width_mm * (n_cluster / n_ct)
  height_mm <- round(panel_h + xlab_mm + legend_mm + margin_mm, 1)
  c(width = width_mm, height = height_mm)
}

write_enrichment_panel <- function(enrich, cell_types, K, out_pdf) {
  ct_levels <- cell_types
  cluster_levels <- paste0("Cluster ", seq_len(K))
  enrich$cell_type <- factor(enrich$cell_type, levels = ct_levels)
  enrich$cluster <- factor(enrich$cluster, levels = cluster_levels)
  enrich$ct_idx <- as.integer(enrich$cell_type)
  enrich$cluster_idx <- as.integer(enrich$cluster)

  grid_df <- expand.grid(
    ct_idx = seq_along(ct_levels),
    cluster_idx = seq_along(cluster_levels),
    KEEP.OUT.ATTRS = FALSE
  )

  lim <- min(2, max(abs(enrich$log2OE), na.rm = TRUE))
  if (!is.finite(lim) || lim <= 0) lim <- 1
  size_breaks <- c(0, 0.5, 1, 1.5, 2)
  size_breaks <- size_breaks[size_breaks <= lim + 1e-9]
  dims <- heatmap_dims(length(ct_levels), length(cluster_levels))

  p <- ggplot(enrich, aes(x = .data$ct_idx, y = .data$cluster_idx,
                          colour = .data$log2OE,
                          size = abs(.data$log2OE))) +
    geom_tile(data = grid_df,
              aes(x = .data$ct_idx, y = .data$cluster_idx),
              inherit.aes = FALSE, fill = NA, colour = "grey40",
              linewidth = 0.25) +
    geom_point(shape = 16) +
    scale_x_continuous(breaks = seq_along(ct_levels), labels = ct_levels,
                       expand = expansion(mult = 0, add = 0)) +
    scale_y_continuous(breaks = seq_along(cluster_levels),
                       labels = cluster_levels,
                       trans = "reverse",
                       expand = expansion(mult = 0, add = 0)) +
    scale_colour_gradientn(colours = zissou1_continuous_name(64),
                           name = "log2 O/E",
                           limits = c(-lim, lim),
                           oob = scales::squish,
                           guide = guide_colorbar(
                             barwidth = unit(18, "mm"),
                             barheight = unit(1.5, "mm"),
                             title.theme = element_text(size = BASE_PT),
                             label.theme = element_text(size = BASE_PT))) +
    scale_size_continuous(name = "|log2 O/E|",
                          range = c(0.5, 3.5),
                          breaks = size_breaks,
                          guide = guide_legend(
                            title.theme = element_text(size = BASE_PT),
                            label.theme = element_text(size = BASE_PT),
                            override.aes = list(colour = "grey35"),
                            nrow = 1,
                            keyheight = unit(3, "mm"),
                            keywidth = unit(3, "mm"))) +
    coord_fixed(ratio = 1,
                xlim = c(0.5, length(ct_levels) + 0.5),
                ylim = c(0.5, length(cluster_levels) + 0.5),
                clip = "off") +
    theme_bw(base_size = BASE_PT) +
    theme(
      text = element_text(size = BASE_PT, colour = "black"),
      axis.title = element_blank(),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                 size = BASE_PT, colour = "black",
                                 face = "plain"),
      axis.text.y = element_text(size = BASE_PT, colour = "black",
                                 face = "plain"),
      panel.grid = element_blank(),
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.box.just = "center",
      legend.margin = margin(t = 0, b = 0, l = 0, r = 0),
      legend.key.width = unit(3, "mm"),
      legend.key.height = unit(1.5, "mm"),
      plot.title = element_blank(),
      plot.margin = margin(1, 1, 0.5, 1, "mm")
    ) +
    labs(x = NULL, y = NULL)

  ggsave(out_pdf, p, device = "pdf",
         width = mm_to_in(dims[["width"]]),
         height = mm_to_in(dims[["height"]]),
         units = "in", limitsize = FALSE)

  out_csv <- sub("\\.pdf$", "_source.csv", out_pdf)
  out_rds <- sub("\\.pdf$", "_source.rds", out_pdf)
  write.csv(enrich[, c("sample_id", "K_overseg", "cluster", "cell_type",
                       "n_spots", "cluster_proportion", "global_proportion",
                       "log2OE")],
            out_csv, row.names = FALSE)
  saveRDS(list(
    panel = sprintf("Fig3%s_DLPFC151673_L3_K%d_celltype_enrichment",
                    letters[K], K),
    plot_data = enrich,
    selected_cell_types = cell_types,
    colour_scale = zissou1_continuous_name(64),
    log2OE_limit = lim,
    dimensions_mm = dims
  ), out_rds)

  invisible(list(pdf = out_pdf, csv = out_csv, rds = out_rds))
}

# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------
main <- function() {
  message("[Fig3] Loading inputs ...")
  inputs <- load_inputs()
  prepared <- prepare_l3_interior(inputs$abundance, inputs$k_sweep)
  message(sprintf("[Fig3] L3 interior spots: %d", nrow(prepared$spots)))
  message(sprintf("[Fig3] Selected cell types (%d): %s",
                  length(prepared$cell_types),
                  paste(prepared$cell_types, collapse = ", ")))

  message("[Fig3] Calculating L3 cell2location homogeneity metrics ...")
  write_l3_homogeneity_metrics(prepared, OUT_DIR, k_nn = 6L)

  spatial_pdf <- file.path(
    OUT_DIR, "Fig3a_DLPFC151673_L3_cell2location_spatial_pies.pdf")
  message("[Fig3] Writing L3-interior spatial pie panel ...")
  write_spatial_pies(
    prepared, spatial_pdf,
    panel_name = "Fig3a_DLPFC151673_L3_cell2location_spatial_pies",
    width_mm = L3_SPATIAL_WIDTH_MM,
    height_mm = L3_SPATIAL_HEIGHT_MM,
    radius_scale = L3_PIE_RADIUS_SCALE
  )

  whole_slice <- prepare_whole_slice(
    inputs$abundance,
    cell_types = prepared$cell_types,
    selection_mean_share = prepared$mean_share
  )
  whole_slice_pdf <- file.path(
    OUT_DIR, "Fig3a_2_DLPFC151673_whole_slice_cell2location_spatial_pies.pdf")
  message("[Fig3] Writing whole-slice spatial pie panel ...")
  write_spatial_pies(
    whole_slice, whole_slice_pdf,
    panel_name = "Fig3a_2_DLPFC151673_whole_slice_cell2location_spatial_pies"
  )

  panel_letters <- setNames(c("b", "c", "d"), c("2", "3", "4"))
  for (K in c(2L, 3L, 4L)) {
    enrich <- enrichment_table_for_K(prepared, inputs$k_sweep, K)
    out_pdf <- file.path(
      OUT_DIR,
      sprintf("Fig3%s_DLPFC151673_L3_K%d_celltype_enrichment.pdf",
              panel_letters[[as.character(K)]], K)
    )
    message(sprintf("[Fig3] Writing K=%d enrichment panel ...", K))
    write_enrichment_panel(enrich, prepared$cell_types, K, out_pdf)
  }

  message("[Fig3] Done. Outputs in: ", OUT_DIR)
  invisible(TRUE)
}

main()
