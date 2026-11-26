# 20261120_LiverAPAP_fig_helpers.R
#
# Shared helpers for the liver main figure and Extended Data figures (sourced by the *_makeplot.R scripts here).
# Domain colours are descriptive labels from measured quantities (rule fixed when drawing, after the results):
#   - "Injury": the domain (or cluster) with the highest Dice overlap with the authors' injured spots, if that Dice is
#     >= 0.5 and exceeds its Dice with a size-matched pericentral set (the same number of spots with the lowest
#     zonation score eta); "Pericentral incl. injury" when the pericentral Dice is the higher one.
#   - every other domain: "Pericentral", "Mid-lobule" or "Periportal" by its median eta against the section's eta
#     tertiles (eta = PP / (PP + PC) from the paper's 33 pericentral and 58 periportal landmark genes; 0 pericentral).
#   - a section with one domain: "One domain".
#   - several domains in one category get lighter tints of the category colour (ordered by median eta).
# Healthy sections have no injury label, so only the zonation categories (or "One domain") apply.

suppressPackageStartupMessages({ library(ggplot2); library(grid); library(RANN) })
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # so that "\u00ad" prints as a true hyphen in the pdf device (plain "-" prints as a minus sign)
HY <- "\u00ad"                                         # hyphen for names in figure text, e.g. paste0("Ben", HY, "Moshe et al.")
FS <- 7; mm <- function(v) v / 25.4
# Wes Anderson colours (Darjeeling1/2, Zissou1, IsleofDogs1), hard-coded because wesanderson is not installed here.
CAT_PAL <- c(`Injury` = "#C93312", `Pericentral incl. injury` = "#EC7023", `Pericentral` = "#F1BB7B",
             `Mid-lobule` = "#ABDDDE", `Periportal` = "#3B9AB2", `One domain` = "#ADC397")
NODE_PAL <- c(retained = "#00A08A", merged = "#E1AF00", `not tested` = "white")
METHOD_PAL <- c(SigDoTS = "#00A08A", `HC-Wald` = "#F2AD00", scSHC = "#46ACC8", CHOIR = "#9986A5")
METHOD_SHAPE <- c(SigDoTS = 21, `HC-Wald` = 22, scSHC = 24, CHOIR = 23)
ZISSOU_REV <- rev(c("#3B9AB2", "#78B7C5", "#EBCC2A", "#E1AF00", "#F21A00"))   # low eta (pericentral) = red end
tint <- function(hex, a) { v <- grDevices::col2rgb(hex) / 255; grDevices::rgb(t(v + (1 - v) * a)) }
tint_levels <- function(n) if (n <= 4) c(0, 0.4, 0.65, 0.8)[seq_len(n)] else seq(0, 0.82, length.out = n)
theme_blank <- theme_void(base_size = FS) + theme(plot.margin = margin(0.5, 0.5, 0.5, 0.5))
nature_theme <- function(base_size = FS) {
  theme_bw(base_size = base_size) +
    theme(aspect.ratio = 1, plot.title = element_blank(), axis.title = element_text(size = base_size),
          axis.text = element_text(size = base_size, colour = "black"), legend.title = element_text(size = base_size),
          legend.text = element_text(size = base_size), strip.text = element_text(size = base_size),
          strip.background = element_rect(fill = "grey92", colour = "grey20", linewidth = 0.3),
          panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
          panel.border = element_rect(linewidth = 0.4, colour = "grey20"), axis.ticks = element_line(linewidth = 0.3),
          plot.margin = margin(1, 1, 1, 1))
}
SEC_INJ <- c("24h_m1", "24h_m2", "48h_m4", "48h_m5", "72h_m1", "72h_m2")
SEC_HEALTHY <- c("GSE192741_JBO001", "GSE192741_JBO002", "GSE192741_JBO003", "GSE192741_JBO004", "GSE192741_JBO006",
                 "GSE236424_Sample16A", "GSE236424_Sample16B", "GSE236424_Sample17", "GSE236424_Sample18")
sec_title <- function(s) {
  if (s %in% SEC_INJ) return(sprintf("%s h, mouse %s", substr(s, 1, 2), substr(s, 6, 6)))
  if (grepl("^GSE192741", s)) return(sprintf("Healthy %s%s", sub("GSE192741_", "", s), if (grepl("JBO006", s)) " (diet)" else ""))
  sprintf("Healthy %s", sub("GSE236424_", "", s))
}

# ---- categories for any labelling of a section's spots ----
assign_categories <- function(lab, eta, injured = NULL) {
  doms <- sort(unique(lab)); q <- quantile(eta, c(1, 2) / 3, na.rm = TRUE); ord <- order(eta, na.last = TRUE)
  dt <- do.call(rbind, lapply(doms, function(k) {
    d <- lab == k; pc <- rep(FALSE, length(lab)); pc[ord[seq_len(sum(d))]] <- TRUE
    data.frame(domain = k, n = sum(d), share = mean(d),
               injured_share = if (is.null(injured)) NA_real_ else mean(injured[d]),
               dice_injury = if (is.null(injured)) NA_real_ else 2 * sum(d & injured) / (sum(d) + sum(injured)),
               dice_pericentral = 2 * sum(d & pc) / (2 * sum(d)), eta_median = median(eta[d], na.rm = TRUE))
  }))
  dt$category <- ifelse(dt$eta_median <= q[1], "Pericentral", ifelse(dt$eta_median >= q[2], "Periportal", "Mid-lobule"))
  if (nrow(dt) == 1L) dt$category <- "One domain" else if (!is.null(injured)) {
    b <- which.max(dt$dice_injury)
    if (dt$dice_injury[b] >= 0.5) dt$category[b] <- if (dt$dice_injury[b] > dt$dice_pericentral[b]) "Injury" else "Pericentral incl. injury"
  }
  dt$colour <- NA_character_
  for (cc in unique(dt$category)) {
    i <- which(dt$category == cc); i <- i[order(dt$eta_median[i])]
    dt$colour[i] <- vapply(tint_levels(length(i)), function(a) tint(CAT_PAL[[cc]], a), "")
  }
  dt
}

# ---- one section: spots, categories, tree layout ----
prep_section <- function(s, K0, res_dir, eta_tab = NULL, zn_tab = NULL, ev_tab = NULL, healthy_nodes = NULL) {
  sp <- read.csv(file.path(res_dir, sprintf("%s_K%d_spots.csv", s, K0)))
  nt <- read.csv(file.path(res_dir, sprintf("%s_K%d_node_table.csv", s, K0)))
  healthy <- !("injured" %in% names(sp))
  if (!healthy) { e <- eta_tab[eta_tab$section == s, ]; stopifnot(identical(e$spot_id, sp$spot_id)); sp$eta <- e$eta }
  inj <- if (healthy) NULL else sp$injured == 1
  dt <- assign_categories(sp$domain, sp$eta, inj)
  dt$label <- sprintf("D%d", dt$domain)
  kids <- setNames(lapply(seq_len(nrow(nt)), function(i) c(nt$left_child_id[i], nt$right_child_id[i])), nt$node_id)
  root <- nt$node_id[is.na(nt$parent_id)]
  ypos <- c(); depth <- c(); cnt <- 0
  walk <- function(n, dpt) {
    depth[as.character(n)] <<- dpt
    if (n <= K0) { cnt <<- cnt + 1; ypos[as.character(n)] <<- cnt; return(invisible()) }
    ch <- kids[[as.character(n)]]; walk(ch[1], dpt + 1); walk(ch[2], dpt + 1)
    ypos[as.character(n)] <<- mean(ypos[as.character(ch)])
  }
  walk(root, 0)
  maxd <- max(depth[as.character(nt$node_id)]) + 1
  xpos <- ifelse(as.integer(names(depth)) <= K0, maxd, depth); names(xpos) <- names(depth)
  leaf_dom <- vapply(seq_len(K0), function(k) as.integer(names(which.max(table(sp$domain[sp$candidate == k])))), 1L)
  nodes <- data.frame(node = as.integer(names(ypos)), x = xpos[names(ypos)], y = -ypos)
  nodes$leaf <- nodes$node <= K0
  m <- match(nodes$node, nt$node_id)
  nodes$status <- ifelse(nodes$leaf, "leaf", ifelse(nt$significant[m] %in% TRUE, "retained",
                                                     ifelse(nt$tested[m] %in% TRUE, "merged", "not tested")))
  nodes$raw_p <- ifelse(nodes$leaf, NA, nt$raw_p[m])
  nodes$domain <- ifelse(nodes$leaf, leaf_dom[pmin(nodes$node, K0)], NA)
  nodes$colour <- dt$colour[match(nodes$domain, dt$domain)]
  nodes$tag <- NA_character_
  for (i in which(nodes$status %in% c("retained", "merged"))) {
    nd <- nodes$node[i]
    if (!healthy) {
      z <- zn_tab[zn_tab$section == s & zn_tab$K0 == K0 & zn_tab$node == nd, ]
      a <- ev_tab$AUC_depth[ev_tab$section == s & ev_tab$K0 == K0 & ev_tab$node == nd]
      tg <- c(if (nrow(z) && isTRUE(z$injury_beyond >= 0.25)) "I", if (nrow(z) && isTRUE(z$zonation_beyond >= 0.25)) "Z")
      tg <- paste(tg, collapse = "+")
    } else {
      h <- healthy_nodes[healthy_nodes$section == s & healthy_nodes$K0 == K0 & healthy_nodes$node == nd, ]
      a <- h$AUC_depth; tg <- if (nrow(h)) sprintf("%.2f", h$V_zonation) else ""
    }
    if (length(a) && isTRUE(a >= 0.75)) tg <- paste(c(if (nzchar(tg)) tg, "depth"), collapse = ", ")
    nodes$tag[i] <- tg
  }
  sig <- setNames(nodes$status == "retained", nodes$node)
  edges <- do.call(rbind, lapply(nt$node_id, function(n) {
    ch <- kids[[as.character(n)]]; px <- xpos[as.character(n)]
    dash <- !isTRUE(sig[as.character(n)])
    rbind(data.frame(x = px, xend = px, y = -ypos[as.character(ch[1])], yend = -ypos[as.character(ch[2])], dashed = dash),
          data.frame(x = px, xend = xpos[as.character(ch)], y = -ypos[as.character(ch)], yend = -ypos[as.character(ch)], dashed = dash))
  }))
  sp$colour <- dt$colour[match(sp$domain, dt$domain)]
  d1 <- median(RANN::nn2(sp[, c("x", "y")], k = 2)$nn.dists[, 2])
  list(section = s, K0 = K0, healthy = healthy, spots = sp, domains = dt, nodes = nodes, edges = edges, maxd = maxd, d1 = d1)
}

fmt_p <- function(p) ifelse(p < 0.01, sprintf("%.3f", p), sprintf("%.2f", p))
fmt_dice <- function(x) sprintf("%.2f", floor(x * 100 + 1e-9) / 100)   # truncated, so 0.498 is not shown as 0.50
# p_side "above": p above the incoming edge, tag below (wide trees); "auto": p on the side of the incoming edge away
# from the parent's vertical line (above for the upper child and the root, below for the lower child), no tags.
# leaf_gap: if set, leaves are drawn this many depth units right of the deepest internal node (compact trees).
tree_plot <- function(d, leaf_labels = TRUE, tags = TRUE, pt = 2.1, right_pad = NULL, p_side = "above", leaf_gap = NULL) {
  nd <- d$nodes; ed <- d$edges; maxd <- d$maxd
  if (!is.null(leaf_gap)) {
    xl <- max(nd$x[!nd$leaf]) + leaf_gap
    nd$x[nd$leaf] <- xl; ed$xend[ed$xend == d$maxd] <- xl; maxd <- xl
  }
  lv <- nd[nd$leaf, ]; inn <- nd[!nd$leaf, ]
  lv$lab <- sprintf("k%d / D%d", lv$node, lv$domain)
  tested <- inn[inn$status %in% c("retained", "merged"), ]; tested$plab <- fmt_p(tested$raw_p)
  if (p_side == "auto") {
    # upper child = the child with the larger y at its parent's vertical segment
    par_of <- function(n) { e <- ed[ed$xend > ed$x & abs(ed$xend - nd$x[nd$node == n]) < 1e-9 & abs(ed$y - nd$y[nd$node == n]) < 1e-9, ]; e }
    tested$above <- vapply(seq_len(nrow(tested)), function(i) {
      vy <- ed[ed$x == ed$xend & ed$x < tested$x[i] & pmin(ed$y, ed$yend) <= tested$y[i] + 1e-9 & pmax(ed$y, ed$yend) >= tested$y[i] - 1e-9, ]
      if (!nrow(vy)) return(TRUE)
      vy <- vy[which.max(vy$x), ]; abs(tested$y[i] - max(vy$y, vy$yend)) < 1e-9
    }, TRUE)
  } else tested$above <- TRUE
  if (is.null(right_pad)) right_pad <- if (leaf_labels) 1.9 else 0.5
  p <- ggplot() +
    geom_segment(data = ed, aes(x = x, xend = xend, y = y, yend = yend, linetype = dashed), linewidth = 0.3, colour = "grey25") +
    scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"), guide = "none") +
    geom_point(data = inn[inn$status == "retained", ], aes(x, y), shape = 21, size = pt, fill = NODE_PAL[["retained"]], stroke = 0.3) +
    geom_point(data = inn[inn$status == "merged", ], aes(x, y), shape = 22, size = pt, fill = NODE_PAL[["merged"]], stroke = 0.3) +
    geom_point(data = inn[inn$status == "not tested", ], aes(x, y), shape = 23, size = pt * 0.8, fill = "white", stroke = 0.3) +
    geom_text(data = tested[tested$above, ], aes(x - 0.07, y, label = plab), size = FS / .pt, hjust = 1, vjust = -0.45) +
    geom_text(data = tested[!tested$above, ], aes(x - 0.07, y, label = plab), size = FS / .pt, hjust = 1, vjust = 1.4) +
    geom_point(data = lv, aes(x, y), shape = 21, size = pt, fill = lv$colour, stroke = 0.3)
  if (tags) p <- p + geom_text(data = tested, aes(x - 0.12, y, label = tag), size = FS / .pt, hjust = 1, vjust = 1.35, colour = "grey30")
  if (leaf_labels) p <- p + geom_text(data = lv, aes(x, y, label = lab), size = FS / .pt, hjust = -0.2)
  p + scale_x_continuous(limits = c(-1.25, maxd + right_pad), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(add = 0.7)) + theme_blank
}
# Spot size: neighbouring spots just touch at the rendered scale of a w x h mm viewport (coord_equal).
spot_size <- function(x, y, d1, w, h, fill_factor = 1) {
  sc <- min(w / (diff(range(x)) + d1), h / (diff(range(y)) + d1))   # mm per coordinate unit
  fill_factor * d1 * sc / 0.9                                        # ggplot size ~ diameter (mm) / 0.9 for shape 16
}
map_plot <- function(d, w, h, colour = NULL, injured_dots = TRUE, fill_factor = 1.0) {
  sp <- d$spots; if (!is.null(colour)) sp$colour <- colour
  size <- spot_size(sp$x, sp$y, d$d1, w, h, fill_factor)
  p <- ggplot(sp, aes(x, -y)) + geom_point(colour = sp$colour, size = size, shape = 16, stroke = 0)
  if (injured_dots && !d$healthy) p <- p + geom_point(data = sp[sp$injured == 1, ], colour = "black", size = size * 0.42, shape = 16, stroke = 0)
  p + coord_equal() + theme_blank
}
panel_letter <- function(l, x, y, H) grid.text(l, x = unit(x, "mm"), y = unit(H - y, "mm"), just = c("left", "top"),
                                               gp = gpar(fontsize = 12, fontface = "bold"))
put <- function(p, x, y, w, h, H) print(p, vp = viewport(x = unit(x, "mm"), y = unit(H - y, "mm"), width = unit(w, "mm"),
                                                         height = unit(h, "mm"), just = c("left", "top")))
txt <- function(label, x, y, H, just = c("left", "top"), face = "plain", col = "black")
  grid.text(label, x = unit(x, "mm"), y = unit(H - y, "mm"), just = just, gp = gpar(fontsize = FS, fontface = face, col = col))
