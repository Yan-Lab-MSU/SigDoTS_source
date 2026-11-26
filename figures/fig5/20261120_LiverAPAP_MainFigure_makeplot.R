#!/usr/bin/env Rscript
# 20261120_LiverAPAP_MainFigure_makeplot.R
#
# Main figure, liver acetaminophen (APAP) injury (Ben-Moshe et al. 2022) with healthy livers (Guilliams et al. 2022,
# GSE192741; Milani et al. 2025, GSE236424). 180 mm wide, height set by panels d/e (< 170 mm); panel letters 12 pt bold, all other text 7 pt.
#   a  design: lobule zones (healthy, APAP) and a colour-coded sample table (sections, spots per section); the analysis
#      workflow is described in Methods (user, 20 Nov)
#   b  SigDoTS tree + map, K0 8: healthy JBO001, 24h_m2, 48h_m5, 72h_m1 (all sections in Extended Data)
#   c  marker genes per SigDoTS domain for the sections in b (gene list fixed in 20261120_LiverAPAP_MarkerGenes_extract.py
#      before any domain-level expression was computed): colour, log2 fold change of mean CP10k in the domain vs the
#      rest of the section (pseudocount 0.1 CP10k); size, % spots with >= 1 count. Hspa1a (in the fixed list; detected in
#      4.7% of all spots, 33% of the 24 h injury domain; an earlier note said 2%, true only for healthy and 72 h
#      sections) was dropped from the display after viewing (user, 20 Nov; kept dropped 23 Nov).
#   d  zonation score of the SigDoTS injury domain vs the other SigDoTS domains per APAP mouse (K0 8), healthy livers as
#      baseline; left bar = eta colour scale with the central vein / portal triad directions (user-approved 20 Nov after
#      the draft Draft_LiverAPAP_ZonationByDomain.pdf). The same-size healthy reference (median eta of the same share of
#      pooled healthy spots with the lowest eta) is computed and saved in the source data but not drawn (user, 20 Nov:
#      the arrow "does not help").
#   e  maps of the four methods on 48h_m5 (K0 8 candidates for SigDoTS, HC-Wald, scSHC; CHOIR its own clustering); above
#      each map only the method and its number of domains/clusters and best injury Dice (user, 20 Nov: as in v1)
# Earlier versions kept: v1 (c split scatter, d domain counts, e competitor scatter) Fig_LiverAPAP_main_v1.pdf;
# v2 (c marker genes, d methods) Fig_LiverAPAP_main_v2.pdf.
# Usage: Rscript 20261120_LiverAPAP_MainFigure_makeplot.R <injury result dir> <healthy result dir> <output dir> <marker csv>
#   <injury result dir> holds *_K*_spots.csv, *_node_table.csv, eval/, zonation/, competitors/ (+ competitors/eval/)
# Output: <output dir>/Fig_LiverAPAP_main.pdf and Fig_LiverAPAP_main_source.rds

args <- commandArgs(trailingOnly = TRUE)
RES <- args[1]; BRES <- args[2]; OUTD <- args[3]; MARK <- args[4]
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "20261120_LiverAPAP_fig_helpers.R"))
suppressPackageStartupMessages(library(patchwork))
W <- 180; H <- 170

eta_all <- read.csv(file.path(RES, "zonation", "eta_per_spot.csv"))
zn_all <- read.csv(file.path(RES, "zonation", "zonation_nodes.csv"))
ev_all <- read.csv(file.path(RES, "eval", "eval_nodes.csv"))
hn_all <- read.csv(file.path(BRES, "eval", "baseline_nodes.csv"))

# ---------------- b: tree + map examples ----------------
B_SECS <- c("GSE192741_JBO001", "24h_m2", "48h_m5", "72h_m1")
PB <- lapply(B_SECS, function(s) prep_section(s, 8L, if (s %in% SEC_INJ) RES else BRES, eta_all, zn_all, ev_all, hn_all))
names(PB) <- B_SECS
b_title <- function(d) {
  dt <- d$domains; k <- nrow(dt)
  l2 <- if (d$healthy) sprintf("%d domain%s", k, if (k > 1) "s" else "") else
    sprintf("%d domain%s; injury Dice %s", k, if (k > 1) "s" else "", fmt_dice(max(dt$dice_injury)))
  c(sec_title(d$section), l2)
}

# ---------------- c: marker genes per domain ----------------
GENE_GROUP <- c(Glul = "Pericentral", Cyp2e1 = "Pericentral", Oat = "Pericentral", Cyp2f2 = "Periportal", Hal = "Periportal",
                Sds = "Periportal", Hmox1 = "Stress", Mt2 = "Stress", Atf3 = "Stress", Cd68 = "Immune",
                Lyz2 = "Immune", Ccl2 = "Immune", Col1a1 = "Repair", Col3a1 = "Repair", Timp1 = "Repair")
CAT_ORDER <- c("Injury", "Pericentral incl. injury", "Pericentral", "Mid-lobule", "Periportal", "One domain")
MK <- read.csv(MARK)
sec_short <- function(s) if (s %in% SEC_INJ) sprintf("%s h, mouse %s", substr(s, 1, 2), substr(s, 6, 6)) else sub("^Healthy ", "Healthy\n", sec_title(s))
dot <- do.call(rbind, lapply(B_SECS, function(s) {
  d <- PB[[s]]; mk <- MK[MK$section == s, ]; stopifnot(identical(mk$spot_id, d$spots$spot_id))
  cp <- sweep(as.matrix(mk[, names(GENE_GROUP)]), 1, mk$umi_total, "/") * 1e4
  dt <- d$domains; dt <- dt[order(match(dt$category, CAT_ORDER), dt$eta_median), ]
  dup <- duplicated(dt$category) | duplicated(dt$category, fromLast = TRUE)
  dt$row_lab <- ifelse(dup, sprintf("%s (D%d)", dt$category, dt$domain), dt$category)
  do.call(rbind, lapply(seq_len(nrow(dt)), function(i) {
    inn <- d$spots$domain == dt$domain[i]
    data.frame(section = s, sec_lab = sec_short(s), domain = dt$domain[i], category = dt$category[i], colour = dt$colour[i],
               row_lab = dt$row_lab[i], row_rank = i, n_spots = sum(inn),
               gene = names(GENE_GROUP), group = unname(GENE_GROUP),
               mean_in = colMeans(cp[inn, , drop = FALSE]), mean_out = colMeans(cp[!inn, , drop = FALSE]),
               lfc = log2((colMeans(cp[inn, , drop = FALSE]) + 0.1) / (colMeans(cp[!inn, , drop = FALSE]) + 0.1)),
               pct = colMeans(mk[inn, names(GENE_GROUP)] > 0) * 100)
  }))
}))
dot$sec_lab <- factor(dot$sec_lab, levels = unique(dot$sec_lab))
dot$key <- paste(dot$section, dot$row_lab, sep = "|")
dot$key <- factor(dot$key, levels = rev(unique(dot$key[order(match(dot$section, B_SECS), dot$row_rank)])))
GROUPS <- c(" ", "Pericentral", "Periportal", "Stress", "Immune", "Repair")
dot$group <- factor(dot$group, levels = GROUPS); dot$gene <- factor(dot$gene, levels = c("dom", names(GENE_GROUP)))
domcol <- unique(dot[, c("section", "sec_lab", "key", "colour")]); domcol$group <- factor(" ", levels = GROUPS)
domcol$gene <- factor("dom", levels = levels(dot$gene))
# outlines: the pattern expected from liver biology in each condition (drawing aid chosen 20 Nov, not a test)
BOX_SPEC <- list(list(s = "GSE192741_JBO001", cat = "Pericentral", groups = "Pericentral"),
                 list(s = "GSE192741_JBO001", cat = "Periportal", groups = "Periportal"),
                 list(s = "24h_m2", cat = "Pericentral incl. injury", groups = c("Stress", "Immune")),
                 list(s = "48h_m5", cat = "Injury", groups = c("Immune", "Repair")),
                 list(s = "72h_m1", cat = "Injury", groups = c("Immune", "Repair")))
# one outline per spec; an outline over two gene groups is drawn as edges crossing the gap between their panels
OV <- 0.25                                                                     # overshoot into the panel gap (x units)
boxes <- do.call(rbind, lapply(BOX_SPEC, function(b) {
  keys <- levels(droplevels(dot$key[dot$section == b$s]))                      # facet rows, bottom to top
  yi <- match(as.character(unique(dot$key[dot$section == b$s & dot$category == b$cat])), keys); stopifnot(length(yi) == 1)
  k <- length(b$groups); sl <- as.character(dot$sec_lab[dot$section == b$s][1])
  do.call(rbind, lapply(seq_len(k), function(i) {
    g <- b$groups[i]; n <- sum(GENE_GROUP == g); x0 <- if (i == 1) 0.55 else 0.5 - OV; x1 <- if (i == k) n + 0.45 else n + 0.5 + OV
    y0 <- yi - 0.47; y1 <- yi + 0.47
    e <- data.frame(x = c(x0, x0), xend = c(x1, x1), y = c(y0, y1), yend = c(y0, y1))                 # bottom, top
    if (i == 1) e <- rbind(e, data.frame(x = 0.55, xend = 0.55, y = y0, yend = y1))                   # left edge
    if (i == k) e <- rbind(e, data.frame(x = n + 0.45, xend = n + 0.45, y = y0, yend = y1))           # right edge
    cbind(sec_lab = sl, group = g, e)
  }))
}))
boxes$group <- factor(boxes$group, levels = GROUPS); boxes$sec_lab <- factor(boxes$sec_lab, levels = levels(dot$sec_lab))
pdot <- ggplot(dot, aes(gene, key)) +
  geom_point(aes(size = pct, fill = lfc), shape = 21, stroke = 0.2, colour = "grey30") +
  geom_point(data = domcol, shape = 21, size = 2.1, fill = domcol$colour, stroke = 0.3) +
  geom_segment(data = boxes, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE, colour = "black",
               linewidth = 0.35, lineend = "square") +
  coord_cartesian(clip = "off") +
  scale_fill_gradientn(colours = c("#3B9AB2", "#9FCAD6", "#F2F2F2", "#F2A28F", "#F21A00"), limits = c(-3, 3),
                       oob = scales::squish, breaks = c(-3, 0, 3), labels = c("<= -3", "0", ">= 3"),
                       name = "log2 fold change\nvs rest of section") +
  scale_size_area(max_size = 2.3, limits = c(0, 100), breaks = c(25, 50, 100), name = "% spots\ndetected") +
  scale_x_discrete(labels = function(x) ifelse(x == "dom", "", x)) +
  scale_y_discrete(labels = function(x) sub("^.*\\|", "", x)) +
  facet_grid(sec_lab ~ group, scales = "free", space = "free", switch = "y") +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = FS) +
  theme(axis.text = element_text(size = FS, colour = "black"), axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks = element_line(linewidth = 0.25), panel.grid.major = element_line(linewidth = 0.2, colour = "grey92"),
        panel.border = element_rect(linewidth = 0.3, colour = "grey40"), panel.spacing = unit(0.6, "mm"),
        strip.background = element_blank(), strip.text.x = element_text(size = FS, margin = margin(b = 1)),
        strip.text.y.left = element_text(size = FS, angle = 0, hjust = 1, face = "bold"), strip.placement = "outside",
        legend.title = element_text(size = FS), legend.text = element_text(size = FS), legend.key.size = unit(2.6, "mm"),
        legend.spacing.y = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(1, 1, 1, 1)) +
  guides(fill = guide_colourbar(order = 1, barheight = unit(12, "mm"), barwidth = unit(2.2, "mm")), size = guide_legend(order = 2))

# ---------------- d: zonation score by SigDoTS domain, healthy baseline ----------------
h_eta <- unlist(lapply(SEC_HEALTHY, function(s) read.csv(file.path(BRES, sprintf("%s_K8_spots.csv", s)))$eta))
h_eta <- sort(h_eta[!is.na(h_eta)])
XPOS <- c(Healthy = 1, `24h_m1` = 2, `24h_m2` = 3, `48h_m4` = 4, `48h_m5` = 5, `72h_m1` = 6, `72h_m2` = 7)
XLABS <- c("", "m1", "m2", "m4", "m5", "m1", "m2")
zrows <- list(Healthy = data.frame(time = "Healthy", box = "Healthy", group = "Healthy", eta = h_eta, colour = "grey88", x = 1))
zref <- list()
for (s in SEC_INJ) {
  d <- prep_section(s, 8L, RES, eta_tab = eta_all, zn_tab = zn_all, ev_tab = ev_all)
  dt <- d$domains; sp <- d$spots[!is.na(d$spots$eta), ]; x0 <- XPOS[[s]]; tm <- paste(substr(s, 1, 2), "h")
  if (nrow(dt) == 1L) {
    zrows[[s]] <- data.frame(time = tm, box = s, group = "One domain", eta = sp$eta, colour = CAT_PAL[["One domain"]], x = x0)
  } else {
    b <- dt$domain[which.max(dt$dice_injury)]; ib <- sp$domain == b
    zrows[[s]] <- rbind(data.frame(time = tm, box = paste(s, "inj"), group = "Injury domain", eta = sp$eta[ib], colour = dt$colour[dt$domain == b], x = x0 - 0.2),
                        data.frame(time = tm, box = paste(s, "oth"), group = "Other domains", eta = sp$eta[!ib], colour = "grey65", x = x0 + 0.2))
    zref[[s]] <- data.frame(section = s, time = tm, x = x0 - 0.2, share = mean(ib), injury_median = median(sp$eta[ib]),
                            ref = median(h_eta[seq_len(round(mean(ib) * length(h_eta)))]))
  }
}
zz <- do.call(rbind, zrows); zr <- do.call(rbind, zref)
TL <- c("Healthy", "24 h", "48 h", "72 h"); zz$time <- factor(zz$time, levels = TL); zr$time <- factor(zr$time, levels = TL)
zfill <- unique(zz[, c("box", "colour")])
YL <- c(0.25, 1)
pz <- ggplot(zz, aes(x, eta)) +
  geom_hline(yintercept = median(h_eta), linetype = "22", linewidth = 0.3, colour = "grey40") +
  geom_boxplot(aes(group = box, fill = box), width = 0.34, outlier.size = 0.1, outlier.stroke = 0, linewidth = 0.3) +
  geom_blank(data = data.frame(x = c(0.35, 1.65), eta = 0.5, time = factor("Healthy", levels = TL))) +   # widen the healthy facet
  scale_fill_manual(values = setNames(zfill$colour, zfill$box), guide = "none") +
  scale_x_continuous(breaks = NULL, expand = expansion(add = 0.25)) +
  scale_y_continuous(breaks = c(0.4, 0.6, 0.8, 1.0)) + coord_cartesian(ylim = YL, expand = FALSE) +
  facet_grid(~time, scales = "free_x", space = "free_x", switch = "x") +
  labs(x = NULL, y = "Zonation score") + nature_theme() +
  theme(aspect.ratio = NULL, panel.grid.major.x = element_blank(), panel.spacing = unit(0.8, "mm"),
        strip.placement = "outside", strip.background = element_blank(), strip.text.x.bottom = element_text(size = FS, margin = margin(t = 0.5)),
        axis.ticks.x = element_blank(), axis.text.x = element_blank(), plot.margin = margin(1, 1, 1, 0))
zlim <- quantile(c(eta_all$eta, h_eta), c(0.01, 0.99), na.rm = TRUE)
yy_g <- seq(YL[2], YL[1], length.out = 400)
cols_g <- scales::gradient_n_pal(ZISSOU_REV)(scales::rescale(pmin(pmax(yy_g, zlim[1]), zlim[2]), from = zlim))
pzbar <- ggplot() +
  annotation_raster(matrix(cols_g, ncol = 1), xmin = 1.65, xmax = 2.35, ymin = YL[1], ymax = YL[2], interpolate = TRUE) +
  annotate("segment", x = 0.95, xend = 0.95, y = 0.655, yend = 0.94, linewidth = 0.4, arrow = arrow(length = unit(0.8, "mm"), type = "closed")) +
  annotate("segment", x = 0.95, xend = 0.95, y = 0.595, yend = 0.31, linewidth = 0.4, arrow = arrow(length = unit(0.8, "mm"), type = "closed")) +
  annotate("point", x = 0.95, y = 0.98, shape = 21, size = 1.4, fill = "grey20", colour = "grey20") +
  annotate("point", x = 0.95, y = 0.27, shape = 21, size = 1.7, fill = "white", stroke = 0.35) +
  annotate("text", x = 0.25, y = 0.80, label = "portal", angle = 90, size = FS / .pt) +
  annotate("text", x = 0.25, y = 0.45, label = "central", angle = 90, size = FS / .pt) +
  scale_x_continuous(limits = c(-0.2, 2.4), expand = c(0, 0)) +
  coord_cartesian(clip = "off", ylim = YL, expand = FALSE) + theme_void(base_size = FS) + theme(plot.margin = margin(1, 7, 1, 1))
pzc <- pzbar + pz + plot_layout(widths = c(0.12, 1))

# ---------------- competitors: all-section summary at K0 8 ----------------
cr <- read.csv(file.path(RES, "competitors", "eval", "competitors_runs.csv"))
cr8 <- cr[cr$K0 == 8 & !is.na(cr$K), ]
summ8 <- do.call(rbind, lapply(split(cr8, cr8$method), function(z)
  data.frame(method = z$method[1], n = nrow(z), median_K = median(z$K), recovered = sum(z$recovered %in% c(TRUE, "True")))))

# ---------------- f: method maps on 48h_m5 ----------------
F_SEC <- "48h_m5"
dF <- PB[[F_SEC]]
ws <- read.csv(file.path(RES, "competitors", sprintf("%s_K8_wald_scshc.csv", F_SEC)))
chf <- file.path(RES, "competitors", sprintf("%s_CHOIR.csv", F_SEC)); ch <- read.csv(chf)
stopifnot(identical(ws$spot_id, dF$spots$spot_id), identical(ch$spot_id, dF$spots$spot_id))
inj <- dF$spots$injured == 1
labsF <- list(SigDoTS = dF$spots$domain, `HC-Wald` = ws$wald, scSHC = ws$scshc, CHOIR = ch$choir)
catF <- lapply(labsF, function(l) assign_categories(l, dF$spots$eta, inj))
colF <- mapply(function(l, ct) ct$colour[match(l, ct$domain)], labsF, catF, SIMPLIFY = FALSE)
f_title <- function(m) sprintf("%d %s; Dice %s", nrow(catF[[m]]), if (m == "SigDoTS") "domains" else "clusters",
                               fmt_dice(max(catF[[m]]$dice_injury)))
f_summary <- function(m) { z <- summ8[summ8$method == m, ]
  c(sprintf("%d mice: median %s", z$n, format(z$median_K)), sprintf("injury found %d/%d", z$recovered, z$n)) }

# ---------------- a: schematic ----------------
hexpts <- function(cx, cy, r) { a <- seq(0, 2 * pi, length.out = 7)[-7] + pi / 6; data.frame(x = cx + r * cos(a), y = cy + r * sin(a)) }
lobule <- function(cx, cy, R, injured) {
  rings <- list(list(r = R, f = CAT_PAL[["Periportal"]]), list(r = R * 0.68, f = CAT_PAL[["Mid-lobule"]]),
                list(r = R * 0.4, f = if (injured) CAT_PAL[["Injury"]] else CAT_PAL[["Pericentral"]]))
  layers <- lapply(rings, function(z) geom_polygon(data = hexpts(cx, cy, z$r), aes(x, y), fill = z$f, colour = "grey30", linewidth = 0.2))
  v <- hexpts(cx, cy, R)
  c(layers, list(annotate("point", x = cx, y = cy, shape = 21, size = 1.6, fill = "white", stroke = 0.3),
                 geom_point(data = v, aes(x, y), shape = 21, size = 1.1, fill = "grey20", colour = "grey20")))
}
spot_n <- function(s) nrow(read.csv(file.path(if (s %in% SEC_INJ) RES else BRES, sprintf("%s_K8_spots.csv", s))))
TAB_GROUPS <- list(Healthy = SEC_HEALTHY, `APAP 24 h` = SEC_INJ[1:2], `APAP 48 h` = SEC_INJ[3:4], `APAP 72 h` = SEC_INJ[5:6])
tabd <- do.call(rbind, lapply(names(TAB_GROUPS), function(g) { n <- vapply(TAB_GROUPS[[g]], spot_n, 1)
  data.frame(label = g, n_sec = length(n), spots = sprintf("%.1f-%.1fk", min(n) / 1000, max(n) / 1000)) }))
tabd$y <- c(-37, -42, -47, -52); tabd$fill <- c("grey88", rep(CAT_PAL[["Injury"]], 3))
pa <- ggplot() + lobule(8.3, -13, 7, FALSE) + lobule(25.7, -13, 7, TRUE) +
  annotate("text", x = 8.3, y = -4.3, label = "Healthy", size = FS / .pt) +
  annotate("text", x = 25.7, y = -4.3, label = "APAP", size = FS / .pt) +
  annotate("segment", x = 8.3, xend = 8.3, y = -13, yend = -22.4, linewidth = 0.25) +
  annotate("text", x = 8.3, y = -23.2, label = "central vein", size = FS / .pt, vjust = 1) +
  annotate("segment", x = 25.7 + 7 * cos(-pi / 6), xend = 25.7 + 7 * cos(-pi / 6), y = -13 + 7 * sin(-pi / 6), yend = -22.4, linewidth = 0.25) +
  annotate("text", x = 34, y = -23.2, label = "portal triad", size = FS / .pt, vjust = 1, hjust = 1) +
  # sample table: zebra rows, rules, colour chip (grey healthy, red APAP), sections and spots per section
  annotate("rect", xmin = 0.2, xmax = 33.8, ymin = tabd$y[c(1, 3)] - 2.5, ymax = tabd$y[c(1, 3)] + 2.5, fill = "grey95") +
  annotate("segment", x = 0.2, xend = 33.8, y = c(-29.6, -34.4, -54.6), yend = c(-29.6, -34.4, -54.6), linewidth = c(0.4, 0.25, 0.4)) +
  annotate("text", x = c(0.8, 18.6, 29.2), y = -32, label = c("Visium", "Sections", "Spots"), hjust = c(0, 0.5, 0.5),
           size = FS / .pt, fontface = "bold") +
  annotate("rect", xmin = 0.8, xmax = 3.2, ymin = tabd$y - 1.2, ymax = tabd$y + 1.2, fill = tabd$fill, colour = "grey30", linewidth = 0.2) +
  annotate("text", x = 4.1, y = tabd$y, label = tabd$label, hjust = 0, size = FS / .pt) +
  annotate("text", x = 18.6, y = tabd$y, label = tabd$n_sec, size = FS / .pt) +
  annotate("text", x = 29.2, y = tabd$y, label = tabd$spots, size = FS / .pt) +
  coord_fixed(xlim = c(0, 34), ylim = c(-56, 0), expand = FALSE) + theme_blank

# ---------------- legend strip under b (drawn with grid) ----------------
draw_legend_row <- function(items, x0, y) {
  x <- x0
  for (it in items) {
    if (it$pch == 16) grid.points(unit(x + 1.2, "mm"), unit(H - y, "mm"), pch = 16, size = unit(0.9, "mm"), gp = gpar(col = "black"))
    else grid.points(unit(x + 1.2, "mm"), unit(H - y, "mm"), pch = it$pch, size = unit(2.1 * (it$cex %||% 1), "mm"),
                     gp = gpar(fill = it$fill, col = "black", lwd = 0.6))
    grid.text(it$lab, x = unit(x + 3.2, "mm"), y = unit(H - y, "mm"), just = c("left", "center"), gp = gpar(fontsize = FS))
    x <- x + 3.2 + convertWidth(stringWidth(it$lab), "mm", valueOnly = TRUE) * FS / get.gpar("fontsize")$fontsize + 4.5
  }
}
draw_legend <- function(y) {
  txt("Zone:", 1, y, H, just = c("left", "center"), face = "bold")   # zones in a; each domain's zone label in b, c, e
  draw_legend_row(list(list(pch = 21, fill = CAT_PAL[["Injury"]], lab = "Injury"),
                       list(pch = 21, fill = CAT_PAL[["Pericentral incl. injury"]], lab = "Pericentral incl. injury"),
                       list(pch = 21, fill = CAT_PAL[["Pericentral"]], lab = "Pericentral"),
                       list(pch = 21, fill = CAT_PAL[["Mid-lobule"]], lab = "Mid-lobule"),
                       list(pch = 21, fill = CAT_PAL[["Periportal"]], lab = "Periportal")), 22, y)
  txt("Tree split:", 1, y + 3.4, H, just = c("left", "center"), face = "bold")
  draw_legend_row(list(list(pch = 21, fill = NODE_PAL[["retained"]], lab = "Retained (null rejected)"),
                       list(pch = 22, fill = NODE_PAL[["merged"]], lab = "Merged (null not rejected)"),
                       list(pch = 23, fill = "white", lab = "Not tested", cex = 0.8)), 22, y + 3.4)
  txt("Map:", 112, y + 3.4, H, just = c("left", "center"), face = "bold")
  draw_legend_row(list(list(pch = 16, fill = "black", lab = paste0("Injured spot (Ben", HY, "Moshe et al.)"))), 120, y + 3.4)
}
`%||%` <- function(a, b) if (!is.null(a)) a else b
draw_key_row <- function(items, x0, y) {                                      # square keys for box fills (panel d)
  x <- x0
  for (it in items) {
    grid.rect(unit(x, "mm"), unit(H - y, "mm"), width = unit(2.4, "mm"), height = unit(2.4, "mm"), just = c("left", "center"),
              gp = gpar(fill = it$fill, lwd = 0.5))
    grid.text(it$lab, x = unit(x + 3.2, "mm"), y = unit(H - y, "mm"), just = c("left", "center"), gp = gpar(fontsize = FS))
    x <- x + 3.2 + convertWidth(stringWidth(it$lab), "mm", valueOnly = TRUE) * FS / get.gpar("fontsize")$fontsize + 3.5
  }
}

# ---------------- compose ----------------
e_mh <- (25.75 - 1) * (diff(range(dF$spots$y)) + dF$d1) / (diff(range(dF$spots$x)) + dF$d1)  # panel e map height
E_MAP_TOP <- 125.8; H <- ceiling(E_MAP_TOP + e_mh + 1.5)                          # figure height: bottom of e (d matched)
f_pdf <- file.path(OUTD, "Fig_LiverAPAP_main.pdf")
pdf(f_pdf, width = mm(W), height = mm(H))
grid.newpage()
put(pa, 1, 3, 34, 56, H)                                                       # a
bw <- 35.6                                                                     # b
for (i in seq_along(PB)) {
  x <- 38.5 + (i - 1) * bw; d <- PB[[i]]; tl <- b_title(d)
  txt(tl[1], x + 3, 1.2, H, face = "bold"); txt(tl[2], x + 3, 4.4, H)
  put(tree_plot(d, leaf_labels = FALSE, tags = FALSE, pt = 1.8, p_side = "auto", leaf_gap = 0.75), x, 7.5, bw - 0.6, 29, H)
  put(map_plot(d, w = bw - 1.6, h = 27), x + 0.5, 37, bw - 1.6, 27, H)
}
draw_legend(67.4)                                                              # shared legend
put(pdot, 1, 74.6, 178, 43, H)                                                 # c
# d: zonation by domain, with its own SigDoTS domain key
txt("SigDoTS domain:", 6, 120.2, H, just = c("left", "center"), face = "bold")
draw_key_row(list(list(fill = CAT_PAL[["Injury"]], lab = "Injury"), list(fill = CAT_PAL[["Pericentral incl. injury"]], lab = "Pericentral incl. injury")), 28.8, 120.2)
draw_key_row(list(list(fill = "grey65", lab = "Other domains"), list(fill = CAT_PAL[["One domain"]], lab = "One domain")), 28.8, 123.4)
put(pzc, 1, 125.4, 72, E_MAP_TOP + e_mh - 125.4, H)
# e: method maps on 48 h, mouse 5
fw <- 25.75
for (j in seq_along(labsF)) {
  m <- names(labsF)[j]; x <- 77 + (j - 1) * fw                                # as in v1: method, # domains; Dice
  mh <- (fw - 1) * (diff(range(dF$spots$y)) + dF$d1) / (diff(range(dF$spots$x)) + dF$d1)   # map height at this width
  txt(m, x + 1, 120.2, H, face = "bold"); txt(f_title(m), x + 1, 123.4, H)
  put(map_plot(dF, w = fw - 1, h = mh, colour = colF[[m]]), x + 0.5, E_MAP_TOP, fw - 1, mh, H)
}
for (L in list(c("a", 0, 0), c("b", 37, 0), c("c", 0, 74.2), c("d", 0, 118.6), c("e", 74, 118.6)))
  panel_letter(L[1], as.numeric(L[2]), as.numeric(L[3]), H)
invisible(dev.off())

saveRDS(list(b = lapply(PB, function(d) d[c("section", "K0", "domains", "nodes", "edges", "spots")]),
             c = dot, c_outlines = boxes, d = list(spots = zz, same_size_reference = zr, healthy_median = median(h_eta), bar_limits = zlim),
             e = list(section = F_SEC, labels = labsF, categories = catF, summary_K0_8 = summ8),
             palettes = list(category = CAT_PAL, node = NODE_PAL, method = METHOD_PAL),
             dimensions_mm = c(width = W, height = H), panel_a_table = tabd),
        file.path(OUTD, "Fig_LiverAPAP_main_source.rds"))
cat("written", f_pdf, sprintf("(%d x %d mm)", W, H), "\n")
print(summ8); print(zr, row.names = FALSE, digits = 3)
print(dot[dot$gene %in% c("Glul", "Cyp2f2", "Hmox1", "Col1a1", "Cd68"), c("section", "row_lab", "gene", "lfc", "pct")], row.names = FALSE, digits = 2)
print(lapply(catF, function(ct) ct[, c("domain", "n", "dice_injury", "eta_median", "category")]))
