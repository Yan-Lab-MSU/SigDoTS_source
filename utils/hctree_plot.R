# Reusable Nature-style hierarchical-tree plotting helpers.

build_hctree_layout <- function(nodes, root_id) {
  required <- c(
    "node_id", "left_child_id", "right_child_id", "is_leaf"
  )
  if (!all(required %in% names(nodes))) {
    stop("Node table is missing: ", paste(
      setdiff(required, names(nodes)), collapse = ", "
    ))
  }
  if (anyDuplicated(nodes$node_id)) stop("node_id values must be unique.")
  node_lookup <- setNames(seq_len(nrow(nodes)), as.character(nodes$node_id))
  if (!as.character(root_id) %in% names(node_lookup)) {
    stop("Root node is absent from the node table.")
  }
  internal <- !nodes$is_leaf
  child_ids <- c(
    nodes$left_child_id[internal], nodes$right_child_id[internal]
  )
  if (anyNA(child_ids) ||
        !all(as.character(child_ids) %in% names(node_lookup))) {
    stop("Every internal node must reference two existing children.")
  }

  leaf_order <- integer(0)
  collect_leaves <- function(node_id, active = character(0)) {
    node_key <- as.character(node_id)
    if (node_key %in% active) stop("Cycle detected in hierarchy.")
    row <- nodes[node_lookup[[node_key]], , drop = FALSE]
    if (row$is_leaf) {
      leaf_order <<- c(leaf_order, node_id)
    } else {
      collect_leaves(row$left_child_id, c(active, node_key))
      collect_leaves(row$right_child_id, c(active, node_key))
    }
    invisible(NULL)
  }
  collect_leaves(root_id)
  if (anyDuplicated(leaf_order)) stop("A leaf is referenced more than once.")
  leaf_y <- setNames(rev(seq_along(leaf_order)), leaf_order)
  layout_rows <- list()
  edge_rows <- list()

  layout_node <- function(node_id, depth = 0L) {
    row <- nodes[node_lookup[[as.character(node_id)]], , drop = FALSE]
    if (row$is_leaf) {
      y_value <- unname(leaf_y[as.character(node_id)])
    } else {
      left <- layout_node(row$left_child_id, depth + 1L)
      right <- layout_node(row$right_child_id, depth + 1L)
      y_value <- mean(c(left$y, right$y))
      edge_rows[[length(edge_rows) + 1L]] <<- data.frame(
        parent = node_id,
        child = c(row$left_child_id, row$right_child_id),
        parent_x = depth,
        parent_y = y_value,
        child_x = c(left$x, right$x),
        child_y = c(left$y, right$y)
      )
    }
    layout_rows[[as.character(node_id)]] <<- data.frame(
      node_id = node_id, x = depth, y = y_value
    )
    list(x = depth, y = y_value)
  }
  invisible(layout_node(root_id))
  layout <- do.call(rbind, layout_rows)
  rownames(layout) <- NULL
  layout <- cbind(
    layout,
    nodes[match(layout$node_id, nodes$node_id),
          setdiff(names(nodes), "node_id"), drop = FALSE]
  )
  edges <- do.call(rbind, edge_rows)
  list(nodes = layout, edges = edges, leaf_order = leaf_order)
}

normalize_candidate_domain_labels <- function(labels) {
  labels <- trimws(as.character(labels))
  missing <- is.na(labels)
  labels <- sub(
    "^(BS|[CD])(?=[0-9]+$)", "", labels,
    ignore.case = TRUE, perl = TRUE
  )
  if (any(!missing & !grepl("^[0-9]+$", labels))) {
    stop("Candidate domain labels must be numeric IDs without a prefix.")
  }
  labels
}

draw_key_hctree_node <- function(data, params, size) {
  raw_only <- identical(
    toupper(as.character(data$fill)), "#0072B3"
  )
  outer <- data
  outer$shape <- 21
  outer$colour <- if (raw_only) "#D55E00" else "black"
  outer$fill <- if (raw_only) NA else data$fill
  outer$size <- if (raw_only) 2.7 else 2
  outer$stroke <- if (raw_only) 0.6 else 0.3
  if (!raw_only) {
    return(ggplot2::draw_key_point(outer, params, size))
  }
  inner <- data
  inner$shape <- 21
  inner$colour <- "black"
  inner$fill <- "#0072B2"
  inner$size <- 1.7
  inner$stroke <- 0.3
  grid::grobTree(
    ggplot2::draw_key_point(outer, params, size),
    ggplot2::draw_key_point(inner, params, size)
  )
}

make_hctree_plot <- function(
    nodes,
    decisions,
    root_id,
    domain_palette,
    title = NULL,
    base_size = 7,
    node_mode = c("three type node", "four type node"),
    alpha = 0.05) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("The ggplot2 package is required.")
  }
  node_mode <- match.arg(node_mode)
  if (is.null(title)) {
    title <- if (identical(node_mode, "four type node")) {
      "HC hierarchy (raw and adjusted p)"
    } else {
      "HC hierarchy (adjusted p)"
    }
  }
  if (!is.numeric(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be one finite number between 0 and 1.")
  }
  x <- y <- xend <- yend <- decision <- p_label <- domain_label <- NULL
  required <- c("node_id", "tested", "significant", "adjusted_p")
  if (identical(node_mode, "four type node")) {
    required <- c(required, "raw_p")
  }
  if (!all(required %in% names(decisions))) {
    stop("Decision table is missing: ", paste(
      setdiff(required, names(decisions)), collapse = ", "
    ))
  }
  built <- build_hctree_layout(nodes, root_id)
  tree_nodes <- built$nodes
  decision_index <- match(tree_nodes$node_id, decisions$node_id)
  tree_nodes$tested <- decisions$tested[decision_index]
  tree_nodes$significant <- decisions$significant[decision_index]
  tree_nodes$adjusted_p <- decisions$adjusted_p[decision_index]
  if (identical(node_mode, "four type node")) {
    tree_nodes$raw_p <- decisions$raw_p[decision_index]
  } else {
    tree_nodes$raw_p <- NA_real_
  }
  tested <- tree_nodes$tested %in% TRUE
  if (any(tested & !is.finite(tree_nodes$adjusted_p))) {
    stop("Every tested internal node must have a finite adjusted_p.")
  }
  if (any(tested & is.na(tree_nodes$significant))) {
    stop("Every tested internal node must have a significance decision.")
  }
  adjusted_rejection <- tested & tree_nodes$adjusted_p < alpha
  if (any(
    tested &
      (tree_nodes$significant %in% TRUE) != adjusted_rejection
  )) {
    stop("significant must agree with adjusted_p < alpha.")
  }
  tree_nodes$decision <- "Not tested"
  tree_nodes$decision[tested &
                        tree_nodes$significant %in% TRUE] <- "Null rejected"
  tree_nodes$decision[tested &
                        tree_nodes$significant %in% FALSE] <-
    "Null not rejected"
  raw_only_label <- "Null not rejected (p < alpha and p_adj >= alpha)"
  if (identical(node_mode, "four type node")) {
    if (any(tested & !is.finite(tree_nodes$raw_p))) {
      stop("Every tested internal node must have a finite raw_p.")
    }
    if (any(
      tested & tree_nodes$raw_p >= alpha & tree_nodes$adjusted_p < alpha
    )) {
      stop("adjusted_p cannot reject when raw_p does not reject.")
    }
    raw_only <- tested &
      tree_nodes$raw_p < alpha &
      tree_nodes$adjusted_p >= alpha
    tree_nodes$decision[raw_only] <- raw_only_label
  }
  tree_nodes$decision[tree_nodes$is_leaf] <- "Candidate domain"

  if ("domain_label" %in% names(tree_nodes)) {
    tree_nodes$domain_label <- normalize_candidate_domain_labels(
      tree_nodes$domain_label
    )
  } else {
    tree_nodes$domain_label <- normalize_candidate_domain_labels(
      tree_nodes$node_id
    )
  }
  if (is.null(names(domain_palette))) {
    stop("domain_palette must be named with candidate domain IDs.")
  }
  names(domain_palette) <- normalize_candidate_domain_labels(
    names(domain_palette)
  )
  if (anyDuplicated(names(domain_palette))) {
    stop("domain_palette names are duplicated after removing prefixes.")
  }
  leaf_data <- tree_nodes[tree_nodes$is_leaf, , drop = FALSE]
  missing_colours <- setdiff(
    leaf_data$domain_label, names(domain_palette)
  )
  if (length(missing_colours)) {
    stop("Palette is missing domain(s): ", paste(
      missing_colours, collapse = ", "
    ))
  }
  internal_data <- tree_nodes[!tree_nodes$is_leaf, , drop = FALSE]
  tested_data <- internal_data[internal_data$tested %in% TRUE, , drop = FALSE]
  raw_only_data <- internal_data[
    internal_data$decision == raw_only_label, , drop = FALSE
  ]
  adjusted_labels <- formatC(
    tested_data$adjusted_p, digits = 2, format = "g"
  )
  if (identical(node_mode, "four type node")) {
    raw_labels <- formatC(
      tested_data$raw_p, digits = 2, format = "g"
    )
    tested_data$p_label <- sprintf(
      "raw=%s\nadj.=%s", raw_labels, adjusted_labels
    )
  } else {
    tested_data$p_label <- adjusted_labels
  }
  max_depth <- max(tree_nodes$x)
  edges <- built$edges
  horizontal_edges <- data.frame(
    x = edges$parent_x, xend = edges$child_x,
    y = edges$child_y, yend = edges$child_y
  )
  vertical_edges <- data.frame(
    x = edges$parent_x, xend = edges$parent_x,
    y = edges$parent_y, yend = edges$child_y
  )
  if (identical(node_mode, "four type node")) {
    decision_breaks <- c(
      "Null rejected",
      raw_only_label,
      "Null not rejected",
      "Not tested"
    )
    decision_labels <- expression(
      "Null rejected",
      atop(
        "Null not rejected",
        paste(
          "(", italic(p) < alpha, " and ",
          italic(p)[adj] >= alpha, ")"
        )
      ),
      "Null not rejected",
      "Not tested"
    )
    decision_colours <- c(
      "Null rejected" = "#D55E00",
      "Null not rejected (p < alpha and p_adj >= alpha)" = "#0072B3",
      "Null not rejected" = "#0072B2",
      "Not tested" = "grey70"
    )
  } else {
    decision_breaks <- c(
      "Null rejected", "Null not rejected", "Not tested"
    )
    decision_labels <- decision_breaks
    decision_colours <- c(
      "Null rejected" = "#D55E00",
      "Null not rejected" = "#0072B2",
      "Not tested" = "grey70"
    )
  }
  internal_data$decision <- factor(
    internal_data$decision, levels = decision_breaks
  )
  raw_only_data$decision <- factor(
    raw_only_data$decision, levels = decision_breaks
  )
  standard_internal_data <- internal_data
  if (identical(node_mode, "four type node")) {
    standard_internal_data <- internal_data[
      as.character(internal_data$decision) != raw_only_label,
      ,
      drop = FALSE
    ]
  }
  legend_data <- data.frame(
    x = NA_real_,
    y = NA_real_,
    decision = factor(decision_breaks, levels = decision_breaks)
  )
  text_size_mm <- base_size / 2.845276

  plot <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = horizontal_edges,
      ggplot2::aes(x, y, xend = xend, yend = yend),
      linewidth = 0.35, colour = "grey45"
    ) +
    ggplot2::geom_segment(
      data = vertical_edges,
      ggplot2::aes(x, y, xend = xend, yend = yend),
      linewidth = 0.35, colour = "grey45"
    )
  if (identical(node_mode, "four type node") &&
      nrow(raw_only_data) > 0L) {
    plot <- plot +
      ggplot2::geom_point(
        data = raw_only_data,
        ggplot2::aes(x, y),
        shape = 21, size = 2.7, stroke = 0.55,
        fill = NA, colour = "#D55E00"
      )
  }
  plot <- plot +
    ggplot2::geom_point(
      data = standard_internal_data,
      ggplot2::aes(x, y, fill = decision),
      shape = 21, size = 1.7, stroke = 0.3, colour = "black",
      show.legend = FALSE
    )
  if (identical(node_mode, "four type node") &&
      nrow(raw_only_data) > 0L) {
    plot <- plot +
      ggplot2::geom_point(
        data = raw_only_data,
        ggplot2::aes(x, y),
        shape = 21, size = 1.7, stroke = 0.3,
        fill = "#0072B2", colour = "black"
      )
  }
  if (identical(node_mode, "four type node")) {
    plot <- plot +
      ggplot2::geom_point(
        data = legend_data,
        ggplot2::aes(x, y, fill = decision),
        size = 1.7, stroke = 0.3, colour = "black",
        key_glyph = draw_key_hctree_node,
        show.legend = TRUE, na.rm = TRUE
      )
  }
  plot <- plot +
    ggplot2::geom_label(
      data = tested_data,
      ggplot2::aes(x = x + 0.12, y, label = p_label),
      size = text_size_mm, hjust = 0, colour = "black",
      fill = "white", linewidth = 0,
      label.padding = grid::unit(0.12, "mm")
    ) +
    ggplot2::geom_text(
      data = leaf_data,
      ggplot2::aes(
        x = max_depth + 0.35, y,
        label = domain_label, colour = domain_label
      ),
      size = text_size_mm, hjust = 0
    ) +
    ggplot2::scale_fill_manual(
      values = decision_colours,
      breaks = decision_breaks,
      labels = decision_labels,
      drop = FALSE,
      name = NULL,
      guide = if (identical(node_mode, "four type node")) {
        ggplot2::guide_legend(ncol = 2, byrow = TRUE)
      } else {
        "none"
      }
    ) +
    ggplot2::scale_colour_manual(
      values = domain_palette, guide = "none"
    ) +
    ggplot2::scale_x_continuous(
      limits = c(-0.15, max_depth + 1.4), expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0.4, nrow(leaf_data) + 0.6), expand = c(0, 0)
    ) +
    ggplot2::labs(
      title = title,
      subtitle = if (identical(node_mode, "three type node")) {
        "Orange: null rejected; blue: null not rejected"
      } else {
        NULL
      }
    ) +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(
        size = base_size, face = "bold", hjust = 0.5
      ),
      plot.subtitle = ggplot2::element_text(
        size = base_size, hjust = 0.5, colour = "grey25"
      ),
      legend.position = if (identical(node_mode, "four type node")) {
        "bottom"
      } else {
        "none"
      },
      legend.text = ggplot2::element_text(size = base_size),
      legend.key.height = grid::unit(4, "mm")
    )

  source_decision_colours <- decision_colours
  if (identical(node_mode, "four type node")) {
    source_decision_colours[raw_only_label] <- "#0072B2"
  }
  list(
    plot = plot,
    source = list(
      tree_nodes = tree_nodes,
      tree_edges = edges,
      tested_nodes = tested_data,
      decision_colours = source_decision_colours,
      domain_palette = domain_palette,
      root_id = root_id,
      node_mode = node_mode,
      alpha = alpha,
      raw_only_nodes = raw_only_data$node_id
    )
  )
}

save_hctree_plot <- function(
    tree_plot,
    output_base,
    width_mm = 90,
    height_mm = 65,
    dpi = 600) {
  if (width_mm > 180 || height_mm > 170) {
    stop("Nature figure dimensions cannot exceed 180 x 170 mm.")
  }
  dir.create(dirname(output_base), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    paste0(output_base, ".pdf"),
    tree_plot$plot,
    device = "pdf",
    width = width_mm / 25.4,
    height = height_mm / 25.4,
    units = "in",
    limitsize = FALSE
  )
  ggplot2::ggsave(
    paste0(output_base, ".png"),
    tree_plot$plot,
    device = "png",
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = dpi,
    limitsize = FALSE
  )
  source_data <- c(
    tree_plot$source,
    list(dimensions_mm = c(width = width_mm, height = height_mm))
  )
  saveRDS(source_data, paste0(output_base, ".rds"), compress = "xz")
  invisible(list(
    pdf = paste0(output_base, ".pdf"),
    png = paste0(output_base, ".png"),
    source = paste0(output_base, ".rds")
  ))
}
