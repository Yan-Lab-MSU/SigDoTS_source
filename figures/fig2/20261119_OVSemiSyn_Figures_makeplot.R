#!/usr/bin/env Rscript
# 20261119_OVSemiSyn_Figures_makeplot.R
#
# Ovarian semisynthetic study: Figure 2 lower panels (j-l) and four supplementary figures (19 Nov).
# Three scenarios on the ovarian Visium section (3,455 spots, 3 true regions, 2,000 genes, K0 = 15 k-means candidates):
#   Poisson log-normal, high depth    sets d1_bridge (null), L1_g025 / L1_g050 / L1_g100
#   Poisson log-normal, Visium depth  sets L1b_g000, L1b_g025 / 050 / 100
#   Negative binomial, Visium depth   sets g000, g025 / 050 / 100
# Methods: SigDoTS (v0.2.5.2) and HC-Wald on the PRsp input (spatially smooth principal components of Pearson
# residuals), scSHC on the raw counts; all three get the same k-means candidates. Supplementary Fig. 4 compares
# SigDoTS with log-CPM input.
#
# Inputs (folder inputs/, copied from HPCC results/20261118_v0.2.5.2_OVSemiSyn/summary/):
#   all_rows_PRsp.csv     20261118_OVSemiSyn_all_rows_runs_prep_PRsp.csv
#   all_rows_logCPM.csv   20261118_OVSemiSyn_all_rows.csv
#   spots.csv, PRsp_*_labels.rds, realism_*.csv, gene_map*.csv, region_recovery.csv  (20261119_fig_inputs/)
# Outputs: Fig2/ (panel PDFs + a preview of the lower strip with panel letters) and Supp/ (one supplementary figure:
#   panels a-g as separate PDFs named by letter and content, plus the assembled 180 x 170 mm PDF);
#   every PDF has a source-data .rds with the same basename.
# Example dataset (fixed rule): Figure 2j = negative binomial, Visium depth, 100% contrast, the replicate whose
#   SigDoTS ARI is closest to the median (ties: lowest replicate).
# Usage: Rscript 20261119_OVSemiSyn_Figures_makeplot.R   (run from this folder)

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
if (!interactive()) pdf(NULL)                           # no stray Rplots.pdf from legend extraction

IN <- "inputs"
ALPHA <- 0.05
BASE_SIZE <- 7
TAG_SIZE <- 12                                          # panel letters: 12 pt bold; all other text 7 pt (skill, 20 Nov)
TEXT_SIZE_MM <- BASE_SIZE / ggplot2::.pt
MAP_PT <- 0.32                                         # spot size on the maps

# ---- styles: as the paper's Figure 2 script (Darjeeling1 method colours, theme_bw at 7 pt) ----
method_levels <- c("SigDoTS", "HC-Wald", "scSHC")
method_cols <- c(SigDoTS = "sigdots", `HC-Wald` = "wald", scSHC = "scshc")
method_colours <- c(SigDoTS = "#00A08A", `HC-Wald` = "#F2AD00", scSHC = "#F98400")
method_shapes <- c(SigDoTS = 16, `HC-Wald` = 15, scSHC = 17)
method_linetypes <- c(SigDoTS = "solid", `HC-Wald` = "dotdash", scSHC = "twodash")

scen_of_set <- c(d1_bridge = "A", L1_g025 = "A", L1_g050 = "A", L1_g100 = "A",
                 L1b_g000 = "B", L1b_g025 = "B", L1b_g050 = "B", L1b_g100 = "B",
                 g000 = "C", g025 = "C", g050 = "C", g100 = "C")
scen_labels <- c(A = "Poisson log-normal\nhigh depth", B = "Poisson log-normal\nVisium depth",
                 C = "Negative binomial\nVisium depth")
scen_labels_1line <- gsub("\n", ", ", scen_labels)
scen_labels_3 <- c(A = "Poisson\nlog-normal\nhigh depth", B = "Poisson\nlog-normal\nVisium depth",
                   C = "Negative\nbinomial\nVisium depth")              # narrow facets
source_levels <- c("Real section", unname(scen_labels_1line))
source_colours <- setNames(c("#000000", "#5BBCD6", "#046C9A", "#C93312"), source_levels)

region_levels <- c("Tumour", "Stroma", "Immune-rich")
region_of_name <- c(tumour = "Tumour", stroma = "Stroma", immune = "Immune-rich")
region_colours <- c(Tumour = "#FF0000", Stroma = "#5BBCD6", `Immune-rich` = "#F2AD00")
extra_colours <- c("#0072B2", "#009E73", "#D55E00", "#CC79A7", "#6A3D9A", "#000000", "#C93312", "#00A08A",
                   "#E69F00", "#56B4E9", "#8C564B", "#7F7F7F", "#B15928", "#1B9E77")
k_levels <- c("1", "2", "3", "4-6", "7-14", "15")
k_colours <- setNames(c("#D9D9D9", "#78B7C5", "#3B9AB2", "#EBCC2A", "#E1AF00", "#F21A00"), k_levels)
contrast_lab <- function(g) factor(round(100 * g), levels = c(0, 25, 50, 100, 125))

nature_theme <- function(base_size = BASE_SIZE, aspect_ratio = 1) {
  theme_bw(base_size = base_size) +
    theme(aspect.ratio = aspect_ratio, text = element_text(size = base_size, colour = "black"),
          axis.text = element_text(size = base_size, colour = "black"), axis.title = element_text(size = base_size),
          strip.text = element_text(size = base_size), strip.background = element_rect(fill = "grey92", colour = NA),
          legend.title = element_text(size = base_size), legend.text = element_text(size = base_size),
          legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(0, 0, 0, 0), plot.title = element_blank(), plot.subtitle = element_blank(),
          panel.grid.minor = element_blank(), plot.margin = margin(1, 1, 1, 1, "mm"),
          plot.tag = element_text(size = TAG_SIZE, face = "bold"))
}
map_theme <- function(base_size = BASE_SIZE) {
  nature_theme(base_size) +
    theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
          panel.grid = element_blank(), legend.position = "none",
          plot.title = element_text(size = base_size, hjust = 0.5, margin = margin(0, 0, 1, 0)),
          plot.caption = element_text(size = base_size, hjust = 0.5, margin = margin(1, 0, 0, 0)))
}
save_pdf <- function(p, file, width_mm, height_mm, source, max_height = 170) {
  stopifnot(width_mm <= 180, height_mm <= max_height)              # main figures 170 mm; the supplement may be taller
  ggsave(paste0(file, ".pdf"), p, device = "pdf", width = width_mm / 25.4, height = height_mm / 25.4, units = "in")
  saveRDS(c(source, list(created_at = format(Sys.time()))), paste0(file, ".rds"))
  cat("wrote", paste0(file, ".pdf"), "\n")
}
has <- function(f) file.exists(file.path(IN, f))

# ---- data ----
long_rows <- function(x) {
  x <- x[x$set %in% names(scen_of_set), ]
  x$scenario <- factor(unname(scen_of_set[x$set]), levels = names(scen_labels))
  out <- do.call(rbind, lapply(method_levels, function(m) {
    pc <- c(SigDoTS = "root_p", `HC-Wald` = "wald_root_p", scSHC = "scshc_root_p")[[m]]
    data.frame(scenario = x$scenario, set = x$set, gamma = x$gamma, rep = x$rep, method = m,
               K = x[[paste0("K_", method_cols[[m]])]], ari = x[[paste0("ari_", method_cols[[m]])]],
               root_p = if (pc %in% names(x)) x[[pc]] else NA_real_, stringsAsFactors = FALSE)
  }))
  out$method <- factor(out$method, levels = method_levels)
  stopifnot(!anyDuplicated(out[c("set", "rep", "method")]))
  out
}
pr <- long_rows(read.csv(file.path(IN, "all_rows_PRsp.csv"), stringsAsFactors = FALSE))
lc <- long_rows(read.csv(file.path(IN, "all_rows_logCPM.csv"), stringsAsFactors = FALSE))
n_rows <- table(pr$scenario[pr$method == "SigDoTS"], pr$gamma[pr$method == "SigDoTS"])
cat("PRsp datasets per scenario and gamma:\n"); print(n_rows)
complete <- all(n_rows[, "0"] == 100) && all(n_rows[, c("0.25", "0.5", "1")] == 30)
if (!complete) warning("PRsp results incomplete: figures are interim")

null_rate <- function(d) do.call(rbind, lapply(split(d[d$gamma == 0 & !is.na(d$K), ], ~ scenario + method, drop = TRUE),
  function(a) { k <- sum(a$K > 1); n <- nrow(a); ci <- binom.test(k, n)$conf.int
    data.frame(scenario = a$scenario[1], method = a$method[1], false_splits = k, n = n, rate = k / n,
               ci_low = ci[1], ci_high = ci[2]) }))
power_mean <- function(d) do.call(rbind, lapply(split(d[d$gamma > 0 & !is.na(d$ari), ], ~ scenario + gamma + method, drop = TRUE),
  function(a) data.frame(scenario = a$scenario[1], gamma = a$gamma[1], method = a$method[1], n = nrow(a),
                         ari_mean = mean(a$ari), ari_sd = sd(a$ari), ari_median = median(a$ari),
                         K3 = sum(a$K == 3), K_over3 = sum(a$K > 3))))
nul <- null_rate(pr); pw <- power_mean(pr)
pw$contrast <- contrast_lab(pw$gamma); nul$label <- sprintf("%d/%d", nul$false_splits, nul$n)

spots <- read.csv(file.path(IN, "spots.csv"), stringsAsFactors = FALSE)
spots$region_label <- factor(unname(region_of_name[spots$region_name]), levels = region_levels)
truth <- as.integer(spots$region_label)

# domain colours: each true region's best-overlapping domain gets that region's colour; others get extra colours
domain_colours <- function(lab, tr = truth, pal = unname(region_colours)) {
  if (anyNA(lab)) return(rep("#D9D9D9", length(lab)))
  doms <- setdiff(sort(unique(lab)), 0L); nr <- length(pal)
  ov <- matrix(vapply(doms, function(d) tabulate(tr[lab == d], nbins = nr), integer(nr)), nrow = nr)
  best <- apply(ov, 2, which.max); col <- rep(NA_character_, length(doms))
  for (r in seq_len(nr)) { ds <- which(best == r); if (length(ds)) col[ds[which.max(ov[r, ds])]] <- pal[[r]] }
  rest <- which(is.na(col)); rest <- rest[order(-colSums(ov)[rest])]
  col[rest] <- extra_colours[(seq_along(rest) - 1L) %% length(extra_colours) + 1L]
  out <- col[match(lab, doms)]; out[lab == 0L] <- "#BDBDBD"; out
}
ari <- function(a, b) {
  tab <- table(a, b); cn2 <- function(v) sum(v * (v - 1) / 2)
  s <- cn2(tab); sa <- cn2(rowSums(tab)); sb <- cn2(colSums(tab)); e <- sa * sb / cn2(length(a))
  (s - e) / ((sa + sb) / 2 - e)
}
NULL_GREY <- "#BDBDBD"
truth_map <- function(title = "True regions", caption = "3 regions", one_region = FALSE) {
  d <- spots
  p <- if (one_region) ggplot(d, aes(x, -y)) + geom_point(size = MAP_PT, shape = 16, stroke = 0, colour = NULL_GREY) else
    ggplot(d, aes(x, -y, colour = region_label)) + geom_point(size = MAP_PT, shape = 16, stroke = 0) +
      scale_colour_manual(values = region_colours, name = NULL) +
      guides(colour = guide_legend(override.aes = list(size = 1.6)))
  p + coord_fixed() + labs(title = title, caption = caption) + map_theme()
}
domain_map <- function(lab, title, truth_for_ari = truth) {
  d <- spots
  d$col <- if (length(unique(truth_for_ari)) > 1L) domain_colours(lab) else domain_colours(lab, rep(1L, length(lab)), NULL_GREY)
  k <- length(setdiff(unique(lab), 0L))
  cap <- if (length(unique(truth_for_ari)) > 1L) sprintf("K = %d, ARI %.2f", k, ari(truth_for_ari, lab)) else sprintf("K = %d", k)
  ggplot(d, aes(x, -y, colour = I(col))) + geom_point(size = MAP_PT, shape = 16, stroke = 0) +
    coord_fixed() + labs(title = title, caption = cap) + map_theme()
}

# ============================== shared pieces ==============================
SUPP <- "Supp/SuppFig_OVSemiSyn"
tag_theme <- theme(plot.tag = element_text(size = TAG_SIZE, face = "bold"))
tagged <- function(p, letter) wrap_elements(full = p) + labs(tag = letter) + tag_theme
two_line <- function(v) sub(", ", ",\n", v)
stopifnot(has("gene_map.csv"), has("gene_map_gene.csv"), has("realism_spot.csv"), has("realism_gene.csv"))
gm <- read.csv(file.path(IN, "gene_map.csv"), stringsAsFactors = FALSE)
gg <- read.csv(file.path(IN, "gene_map_gene.csv"), stringsAsFactors = FALSE)
rs <- read.csv(file.path(IN, "realism_spot.csv"), stringsAsFactors = FALSE)
rg <- read.csv(file.path(IN, "realism_gene.csv"), stringsAsFactors = FALSE)
gm$source <- factor(gm$source, levels = source_levels); rs$source <- factor(rs$source, levels = rev(source_levels))
rg$source <- factor(rg$source, levels = source_levels)
stopifnot(!anyNA(gm$source), !anyNA(rs$source), !anyNA(rg$source))
scen_num <- c(A = "Scenario 1\nPLN, high depth", B = "Scenario 2\nPLN, Visium depth", C = "Scenario 3\nNB, Visium depth")   # PLN, Poisson log-normal; NB, negative binomial (caption)

# ============================== Figure 2 j-l ==============================
# Short names everywhere: Scenario 1 = Poisson log-normal, high depth; 2 = Poisson log-normal, Visium depth;
# 3 = negative binomial, Visium depth (defined in the caption).
scen_lab_main <- scen_num
src_short <- setNames(c("Real data", unname(scen_num)), source_levels)
# j (2 x 3): real data (C7), the 10x reference annotation used in the real-data analysis (graph clustering, 7 clusters;
#    identical to K15_results.rds ground_truth), ground truth used for the simulation, scenarios 1-3 (C7, 100% contrast, rep 1)
gm <- do.call(rbind, lapply(split(gm, gm$source), function(d) {
  q <- quantile(d$value, c(0.01, 0.99)); d$scaled <- pmin(pmax((d$value - q[1]) / max(q[2] - q[1], 1e-9), 0), 1); d }))
zis <- c("#3B9AB2", "#78B7C5", "#EBCC2A", "#E1AF00", "#F21A00")
gmap <- function(s) ggplot(gm[gm$source == s, ], aes(x, -y, colour = scaled)) +
  geom_point(size = MAP_PT, shape = 16, stroke = 0) +
  scale_colour_gradientn(colours = zis, limits = c(0, 1), breaks = c(0, 1), labels = c("low", "high"),
                         name = sprintf("%s", gg$symbol[1]),
                         guide = guide_colourbar(barwidth = unit(12, "mm"), barheight = unit(2.2, "mm"), title.vjust = 1)) +
  coord_fixed() + labs(title = src_short[[s]]) + map_theme()
# cell-type annotation: per-spot argmax of the three cell-type groups (tumour / stroma+endothelial / immune), before the
# smoothing that gave the ground truth (setup truth_labels.csv, raw_argmax)
tl <- read.csv(file.path(IN, "truth_labels.csv"), stringsAsFactors = FALSE)
spots$raw <- factor(unname(region_of_name[tl$raw_argmax[match(spots$barcode, tl$spot)]]), levels = region_levels)
stopifnot(!anyNA(spots$raw))
ref_map <- ggplot(spots, aes(x, -y, colour = raw)) + geom_point(size = MAP_PT, shape = 16, stroke = 0) +
  scale_colour_manual(values = region_colours, guide = "none") + coord_fixed() + labs(title = "Cell-type annotation") + map_theme()
# j titles: full names (scenario maps on three lines); k-n use "Scenario 1/2/3", defined in the caption (20 Nov)
scen_short <- c(A = "Scenario 1", B = "Scenario 2", C = "Scenario 3")
src_keep <- src_short
src_short <- setNames(c("Real data\n", "Scenario 1\nPLN\nhigh depth", "Scenario 2\nPLN\nVisium depth", "Scenario 3\nNB\nVisium depth"),
                      source_levels)
tight <- theme(plot.margin = margin(0.5, 0.5, 0.5, 0.5))
pj <- wrap_plots(list(gmap(source_levels[1]), ref_map + labs(title = "Cell-type\nannotation"),
                      truth_map(title = "Ground truth used\nfor simulation", caption = NULL),
                      gmap(source_levels[2]), gmap(source_levels[3]), gmap(source_levels[4])), nrow = 2) +
  plot_layout(guides = "collect") & tight &
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.5, "mm"), legend.margin = margin(0, 0, 0, 0))
src_short <- setNames(c("Real data", unname(scen_short)), source_levels)

pk <- ggplot(nul, aes(method, rate, colour = method, shape = method)) +
  geom_hline(yintercept = ALPHA, linetype = "dashed", linewidth = 0.4, colour = "#666666") +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.5) + geom_point(size = 1.5) +
  facet_wrap(~ scenario, nrow = 1, labeller = as_labeller(scen_short), drop = FALSE) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.5)) +
  scale_colour_manual(values = method_colours, name = NULL, drop = FALSE) +
  scale_shape_manual(values = method_shapes, name = NULL, drop = FALSE) +
  labs(x = NULL, y = "Null datasets\nsplit") +
  nature_theme(aspect_ratio = 1) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "none") + tight
dodge <- position_dodge(width = 0.35)
pl <- ggplot(pw, aes(contrast, ari_mean, colour = method, shape = method, linetype = method, group = method)) +
  geom_errorbar(aes(ymin = pmax(ari_mean - ari_sd, -0.05), ymax = pmin(ari_mean + ari_sd, 1)), width = 0, linewidth = 0.4,
                linetype = "solid", position = dodge) +
  geom_line(linewidth = 0.5, position = dodge) + geom_point(size = 1.5, position = dodge) +
  facet_wrap(~ scenario, nrow = 1, labeller = as_labeller(scen_short), drop = FALSE) +
  scale_x_discrete(drop = TRUE) + scale_y_continuous(limits = c(-0.05, 1), breaks = seq(0, 1, 0.5)) +
  scale_colour_manual(values = method_colours, name = NULL, drop = FALSE) +
  scale_shape_manual(values = method_shapes, name = NULL, drop = FALSE) +
  scale_linetype_manual(values = method_linetypes, name = NULL, drop = FALSE) +
  labs(x = "Region contrast (% of real)", y = "Mean ARI") +
  nature_theme(aspect_ratio = 1) + theme(legend.position = "bottom", legend.key.width = unit(7, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-2, 0, 0, 0, "mm")) + tight

# ============================== Supplementary figure (panels a-d), 180 mm wide ==============================
# a null example maps, b null root p-values, c alternative example maps, d domains found (20 Nov: realism panels moved
# to Figure 2 k-l; mean-variance panel dropped). Each panel also saved alone.
panel_mm <- list(a = c(76, 80), b = c(104, 80), c = c(76, 88), d = c(104, 88))
row_mm <- c(80, 88)
save_panel <- function(p, letter, name, source)
  { save_pdf(p, sprintf("%s_%s_%s", SUPP, letter, name), panel_mm[[letter]][1], panel_mm[[letter]][2], source); p }
scen_labels_4 <- c(A = "Scenario 1\nPLN,\nhigh depth", B = "Scenario 2\nPLN,\nVisium depth", C = "Scenario 3\nNB,\nVisium depth")

# Figure 2 k: UMI per spot (2,000 genes; caption)
pa <- ggplot(rs, aes(umi, source, fill = source)) +
  geom_violin(linewidth = 0.25, scale = "width", colour = "grey20") +
  geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.25, fill = "white") +
  scale_x_log10(breaks = 10^c(3, 5, 7), labels = c(expression(10^3), expression(10^5), expression(10^7))) +
  scale_y_discrete(labels = src_short) + scale_fill_manual(values = source_colours, guide = "none") +
  labs(x = "UMI per spot", y = NULL) + nature_theme(aspect_ratio = 1) + tight
# Figure 2 l: zero fraction against mean count
pb <- ggplot(rg, aes(mean_count, zero_fraction, colour = source)) +
  geom_point(size = 0.2, alpha = 0.5, shape = 16, stroke = 0) +
  scale_x_log10(breaks = 10^c(-1, 1, 3), labels = c(expression(10^-1), expression(10^1), expression(10^3))) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) + scale_colour_manual(values = source_colours, guide = "none") +
  labs(x = "Mean count per spot", y = "Zero fraction per gene") + nature_theme() + tight

# a: domains in one null dataset (scenario 3, null replicate 1)
null_lab_file <- "PRsp_g000_rep_001_labels.rds"; stopifnot(has(null_lab_file))
ln <- readRDS(file.path(IN, null_lab_file)); one <- rep(1L, nrow(spots))
pd <- tagged(wrap_plots(list(truth_map("Ground truth", "1 region (null)", one_region = TRUE),
                             domain_map(ln$sigdots, "SigDoTS", one), domain_map(ln$wald, "HC-Wald", one),
                             domain_map(ln$scshc, "scSHC", one)), nrow = 2), "a")
save_panel(pd, "a", "null_example_maps", list(labels = ln, dataset = "scenario 3, null replicate 1"))
# b: null root p-values
qq <- pr[pr$gamma == 0 & !is.na(pr$root_p), ]
qq <- do.call(rbind, lapply(split(qq, ~ scenario + method, drop = TRUE), function(a) {
  a <- a[order(a$root_p), ]; a$theoretical <- (seq_len(nrow(a)) - 0.5) / nrow(a); a }))
rej <- do.call(rbind, lapply(split(qq, ~ scenario + method, drop = TRUE), function(a)
  data.frame(scenario = a$scenario[1], method = a$method[1], rate = mean(a$root_p <= ALPHA))))
pe <- ggplot(qq, aes(theoretical, root_p, colour = method, shape = method)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3, colour = "#666666") +
  geom_point(size = 0.5) +
  geom_text(data = rej, aes(x = 0.05, y = 0.95, label = sprintf("Rej. = %.2f", rate)), inherit.aes = FALSE, hjust = 0, vjust = 1,
            size = TEXT_SIZE_MM) +
  facet_grid(method ~ scenario, labeller = labeller(scenario = as_labeller(scen_labels_4))) +
  scale_x_continuous(breaks = c(0, 1)) + scale_y_continuous(breaks = c(0, 1)) + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_colour_manual(values = method_colours, guide = "none") + scale_shape_manual(values = method_shapes, guide = "none") +
  labs(x = "Uniform quantile", y = "Root p-value (null)", tag = "b") + nature_theme(aspect_ratio = 1) + tag_theme +
  theme(panel.spacing = unit(1, "mm"))
save_panel(pe, "b", "null_root_pvalues", list(qq = qq, rejection_rate = rej))

# c: one scenario-1 dataset at 100% contrast in which SigDoTS recovers the three true regions (replicate 24, the
#    only one of 30 with exactly 3 domains, ARI 1.00; chosen to show recovery, stated in the caption)
a100 <- pr[pr$set == "L1_g100" & pr$method == "SigDoTS", ]
ex_rep <- a100$rep[a100$K == 3][1]; stopifnot(ex_rep == 24L)
lb <- readRDS(file.path(IN, sprintf("PRsp_L1_g100_rep_%03d_labels.rds", ex_rep)))
region_legend <- cowplot::get_plot_component(truth_map() + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0)),
                                              "guide-box-bottom")
pf <- tagged((truth_map("Ground truth") | domain_map(lb$sigdots, "SigDoTS")) / (domain_map(lb$wald, "HC-Wald") | domain_map(lb$scshc, "scSHC")) /
               wrap_elements(full = region_legend) + plot_layout(heights = c(1, 1, 0.1)), "c")
save_panel(pf, "c", "alt_example_maps", list(labels = lb, replicate = ex_rep, dataset = "scenario 1, 100% contrast",
                                              rule = "the only replicate of 30 with exactly 3 SigDoTS domains"))
# d: number of domains found
kd <- pr[!is.na(pr$K), ]
kd$Kc <- factor(ifelse(kd$K <= 3, as.character(kd$K), ifelse(kd$K <= 6, "4-6", ifelse(kd$K < 15, "7-14", "15"))), levels = k_levels)
kd$contrast <- contrast_lab(kd$gamma)
kt <- as.data.frame(table(scenario = kd$scenario, method = kd$method, contrast = kd$contrast, Kc = kd$Kc))
kt <- kt[ave(kt$Freq, kt$scenario, kt$method, kt$contrast, FUN = sum) > 0, ]
kt$share <- kt$Freq / ave(kt$Freq, kt$scenario, kt$method, kt$contrast, FUN = sum)
pg <- ggplot(kt, aes(contrast, share, fill = Kc)) + geom_col(width = 0.8, colour = NA) +
  facet_grid(method ~ scenario, labeller = labeller(scenario = as_labeller(scen_labels_4))) +
  scale_fill_manual(values = k_colours, name = "Domains found") + scale_y_continuous(breaks = c(0, 1)) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(x = "Region contrast (% of real; 0 = null)", y = "Share of datasets", tag = "d") + nature_theme(aspect_ratio = 1) + tag_theme +
  theme(legend.position = "bottom", panel.spacing = unit(1, "mm"), panel.grid = element_blank(),
        strip.text.y = element_text(angle = 270), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
save_panel(pg, "d", "domains_found", list(domains = kt))

supp <- wrap_plots(list(wrap_plots(list(pd, wrap_elements(full = pe)), nrow = 1, widths = c(76, 104)),
                        wrap_plots(list(pf, wrap_elements(full = pg)), nrow = 1, widths = c(76, 104))),
                   ncol = 1, heights = row_mm)
save_pdf(supp, SUPP, 180, sum(row_mm), list(panels = sprintf("%s_%s_*.pdf", SUPP, letters[1:4]), complete = complete), max_height = 250)

# ============================== Figure 2 lower part (j-n), 180 x 88 mm ==============================
# j maps | k UMI per spot, l zero fraction | m null split rate, n mean ARI; k-n share one grid so l and n align;
# method legend under n only (20 Nov)
save_pdf(pj, "Fig2/Fig2j_OVSemiSyn_scenarios", 70, 88, list(gene_map = gm, gene = gg, annotation = spots[c("barcode", "raw")],
         dataset = "100% contrast, replicate 1 of each scenario"))
save_pdf(pa, "Fig2/Fig2k_OVSemiSyn_umi_per_spot", 32, 44, list(umi = rs))
save_pdf(pb, "Fig2/Fig2l_OVSemiSyn_zero_fraction", 32, 44, list(genes = rg))
save_pdf(pk / pl, "Fig2/Fig2mn_OVSemiSyn_null_power", 78, 88, list(null = nul, power = pw, complete = complete))
kn <- wrap_plots(list(pa, pk, pb, pl), ncol = 2, widths = c(32, 78))
preview <- wrap_elements(full = pj) + kn + plot_layout(widths = c(70, 110)) +
  plot_annotation(tag_levels = list(c("j", "k", "m", "l", "n"))) & theme(plot.tag = element_text(size = TAG_SIZE, face = "bold"))
save_pdf(preview, "Fig2/Fig2jn_preview", 180, 88, list(note = "lower part of Figure 2 with panel letters"))

cat("\nnull (PRsp):\n"); print(nul[c("scenario", "method", "label", "rate", "ci_low", "ci_high")], row.names = FALSE, digits = 3)
cat("\npower (PRsp):\n"); print(pw, row.names = FALSE, digits = 3)
cat("\nexample replicate for Supplementary f:", ex_rep, "\n")
