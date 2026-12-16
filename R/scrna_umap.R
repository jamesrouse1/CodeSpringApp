if (!exists("%||%", mode = "function")) `%||%` <- function(x, y) if (is.null(x)) y else x

# Shared by the Shiny explorer and its Slurm figure worker.

scrna_embedding_auto_point_size <- function(n_cells) {
  n_cells <- suppressWarnings(as.numeric(n_cells))
  if (!is.finite(n_cells) || n_cells < 1) return(2.25)
  max(1.6, min(6, 2.8 * sqrt(50000 / n_cells)))
}

scrna_embedding_display_point_size <- function(n_cells, requested = 2) {
  requested <- suppressWarnings(as.numeric(requested))
  if (!is.finite(requested)) requested <- 2
  scrna_embedding_auto_point_size(n_cells) * max(1, min(8, requested)) / 2
}

scrna_embedding_publication_point_size <- function(n_cells, requested = 2) {
  scrna_embedding_display_point_size(n_cells, requested) * 0.25
}

scrna_figure_theme <- function() {
  ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = "#193545"),
      plot.title = ggplot2::element_text(face = "bold", size = 16),
      plot.subtitle = ggplot2::element_text(colour = "#4D6570", size = 11, margin = ggplot2::margin(t = 3, b = 10)),
      axis.title = ggplot2::element_text(size = 11),
      axis.text = ggplot2::element_text(colour = "#425966"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#E8EEEF", linewidth = 0.3),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(12, 16, 12, 12),
      legend.title = ggplot2::element_text(face = "bold", size = 10),
      legend.key.height = grid::unit(0.45, "cm")
    )
}

scrna_continuous_embedding_ggplot <- function(x, values, title, legend_title, point_size, opacity = 0.72, show_legend = TRUE, ranges = list(x = NULL, y = NULL), palette = "default") {
  x$.color_value <- suppressWarnings(as.numeric(values))
  x <- x[is.finite(x$.color_value), , drop = FALSE]
  if (!NROW(x)) return(NULL)
  # Low values are drawn first so the biologically strongest cells remain
  # visible without changing the embedding or separating it into panels.
  x <- x[order(x$.color_value), , drop = FALSE]
  ggplot2::ggplot(x, ggplot2::aes(x = .data$UMAP_1, y = .data$UMAP_2, color = .data$.color_value)) +
    ggplot2::geom_point(size = point_size, alpha = opacity, stroke = 0) +
    ggplot2::scale_colour_gradientn(name = legend_title, colours = scrna_expression_palette(palette)) +
    ggplot2::coord_fixed(xlim = ranges$x, ylim = ranges$y) +
    ggplot2::labs(title = title, x = "UMAP 1", y = "UMAP 2") +
    scrna_figure_theme() +
    ggplot2::theme(legend.position = if (isTRUE(show_legend)) "right" else "none")
}

# Figure colour choices. Category palettes never imply an order; score
# palettes run from low to high.
SCRNA_DISCRETE_PALETTES <- c("CodeSpring" = "default", "Okabe-Ito (colorblind safe)" = "Okabe-Ito",
  "Tableau" = "Tableau 10", "Bold" = "Dark 2", "Bright" = "Set 1", "Soft" = "Set 2", "Pastel" = "Pastel 1")
SCRNA_CONTINUOUS_PALETTES <- c("Blue to red" = "default", "Viridis" = "Viridis", "Magma" = "Inferno",
  "Mako" = "Mako", "Grey to red" = "grey-red", "Grey to blue" = "grey-blue")

scrna_discrete_palette <- function(n, palette = "default") {
  n <- suppressWarnings(as.integer(n))
  if (is.na(n) || n < 1L) return(character(0))
  palette <- palette %||% "default"
  if (!identical(palette, "default") && palette %in% grDevices::palette.pals()) {
    colors <- unname(grDevices::palette.colors(palette = palette))
    # Okabe-Ito starts with black; keep it for last so groups read as colours.
    if (identical(palette, "Okabe-Ito")) colors <- c(colors[-1L], colors[[1L]])
    if (n > length(colors)) colors <- c(colors, grDevices::hcl.colors(n - length(colors), palette = "Dynamic"))
    return(colors[seq_len(n)])
  }
  # Categorical metadata must not imply an ordering. This deliberately
  # shuffled qualitative palette keeps adjacent factor levels visually
  # distinct, while the jpplot gradient is reserved for numeric values.
  colors <- c(
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#6A3D9A",
    "#56B4E9", "#805433", "#AC384C", "#435466", "#7570B3", "#E7298A",
    "#66A61E", "#A6761D", "#1F78B4", "#FF7F00", "#33A02C", "#984EA3",
    "#A65628", "#F781BF", "#17BECF", "#BCBD22", "#8C564B", "#4D4D4D"
  )
  if (n > length(colors)) {
    extra <- grDevices::hcl.colors(n - length(colors), palette = "Dynamic")
    colors <- c(colors, extra)
  }
  colors[seq_len(n)]
}

scrna_group_colors <- function(displayed, choices, palette = "default") {
  groups <- sort(unique(c(as.character(displayed), unname(choices))))
  stats::setNames(scrna_discrete_palette(length(groups), palette), groups)
}

scrna_expression_palette <- function(palette = "default") {
  palette <- palette %||% "default"
  if (identical(palette, "grey-red")) return(c("#E3E3E3", "#FCC5A8", "#F4845F", "#D7301F", "#8C0000"))
  if (identical(palette, "grey-blue")) return(c("#E3E3E3", "#B5D3EA", "#6BAED6", "#2171B5", "#08306B"))
  if (palette %in% grDevices::hcl.pals()) return(grDevices::hcl.colors(9, palette = palette, rev = palette %in% c("Inferno", "Mako")))
  # Exact fixed anchors from jpplot.cmapjp(): the upper 75% of RdYlBu_r,
  # beginning at light blue and ending at deep red. Explicit hex values keep
  # the R/Plotly dashboard consistent with the Scanpy jpplot colormap.
  c("#90C3DD", "#C2E4EF", "#ECF7E1", "#FEF4AF", "#FDD484", "#FBA25B", "#F0653F", "#D42D26", "#A50026")
}

scrna_load_map_rows <- function(path, metadata_paths, keep, requested_cells = character(), filters = list()) {
  required <- c("cell", "UMAP_1", "UMAP_2")
  headers <- strsplit(readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
  path_keep <- intersect(keep, headers)
  classes <- stats::setNames(rep("NULL", length(headers)), headers)
  classes[path_keep] <- NA_character_
  if ("cell" %in% path_keep) classes["cell"] <- "character"
  x <- tryCatch(utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = classes), error = function(e) data.frame())
  if (!NROW(x) || !all(required %in% names(x))) return(data.frame())
  for (metadata_path in metadata_paths) {
    metadata_headers <- strsplit(readLines(metadata_path, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
    metadata_keep <- unique(c("cell", setdiff(intersect(keep, metadata_headers), required)))
    if (length(metadata_keep) <= 1L || !"cell" %in% metadata_headers) next
    metadata_classes <- stats::setNames(rep("NULL", length(metadata_headers)), metadata_headers)
    metadata_classes[metadata_keep] <- NA_character_
    metadata_classes["cell"] <- "character"
    metadata <- tryCatch(utils::read.delim(metadata_path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = metadata_classes), error = function(e) data.frame())
    if (!NROW(metadata) || !"cell" %in% names(metadata)) next
    index <- match(as.character(x$cell), as.character(metadata$cell))
    for (column in setdiff(metadata_keep, "cell")) x[[column]] <- metadata[[column]][index]
  }
  x$UMAP_1 <- suppressWarnings(as.numeric(x$UMAP_1)); x$UMAP_2 <- suppressWarnings(as.numeric(x$UMAP_2))
  x <- x[is.finite(x$UMAP_1) & is.finite(x$UMAP_2), , drop = FALSE]
  if (length(requested_cells)) x <- x[x$cell %in% requested_cells, , drop = FALSE]
  if (length(filters)) {
    for (column in names(filters)) {
      selected <- unique(as.character(filters[[column]]))
      if (!column %in% names(x) || !length(selected)) {
        x <- x[FALSE, , drop = FALSE]
        break
      }
      labels <- trimws(as.character(x[[column]]))
      labels[is.na(labels) | !nzchar(labels)] <- "Unassigned"
      x <- x[labels %in% selected, , drop = FALSE]
    }
  }
  x
}

scenic_activity_column <- function(path, regulon) {
  headers <- strsplit(readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1]]
  if (!all(c("cell", regulon) %in% headers) || anyDuplicated(headers)) stop("Choose a regulon from this SCENIC run.")
  classes <- rep("NULL", length(headers))
  classes[match(c("cell", regulon), headers)] <- c("character", "numeric")
  scores <- utils::read.delim(path, colClasses = classes, check.names = FALSE, quote = "")
  if (anyDuplicated(scores$cell)) stop("The SCENIC run contains duplicate cell IDs.")
  scores
}

scenic_map_values <- function(cells, scores, regulon) {
  idx <- match(cells, scores$cell)
  if (anyNA(idx)) stop("The selected SCENIC run does not cover all displayed cells.")
  scores[[regulon]][idx]
}

scrna_figure_width <- function(settings) {
  if (identical(settings$size, "square")) 7 else if (identical(settings$size, "wide")) 12 else 8.5
}

scrna_figure_pdf_device <- function(filename, width, height, ...) {
  if (isTRUE(capabilities("cairo"))) {
    # Embed the font so symbols in genes, conditions and custom titles survive export.
    grDevices::cairo_pdf(filename, width = width, height = height, ...)
  } else {
    grDevices::pdf(filename, width = width, height = height, useDingbats = FALSE, ...)
  }
}

scrna_zoomed_cells <- function(cells, zoom) {
  if (is.null(zoom)) return(cells)
  inside <- cells$UMAP_1 >= zoom$x[1] & cells$UMAP_1 <= zoom$x[2] &
    cells$UMAP_2 >= zoom$y[1] & cells$UMAP_2 <= zoom$y[2]
  cells[inside, , drop = FALSE]
}

scrna_score_labels <- function(fields) {
  signatures <- startsWith(fields, "signature__")
  labels <- gsub("_", " ", fields, fixed = TRUE)
  labels[signatures] <- paste(gsub("_", " ", sub("^signature__", "", fields[signatures])), "signature")
  labels[fields == "doublet_score"] <- "Doublet score"
  labels
}

scrna_export_plot <- function(x, settings, expression = NULL) {
  if (identical(settings$legend_position, "right") || identical(settings$legend_position, "bottom")) settings$legend <- TRUE
  plot <- scrna_export_base(x, settings, expression)
  if (length(settings$legend_position) && settings$legend_position %in% c("right", "bottom", "none"))
    plot <- plot + ggplot2::theme(legend.position = settings$legend_position)
  title_mode <- settings$title_mode %||% if (length(settings$title) && nzchar(settings$title)) "custom" else "auto"
  if (identical(title_mode, "custom") && length(settings$title) && nzchar(settings$title)) plot <- plot + ggplot2::labs(title = settings$title)
  if (identical(title_mode, "none")) plot <- plot + ggplot2::labs(title = NULL)
  if (isFALSE(settings$show_count)) plot <- plot + ggplot2::labs(subtitle = NULL)
  if (identical(settings$style, "plain")) plot <- plot + ggplot2::theme(axis.text = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(), axis.title = ggplot2::element_blank())
  if (length(settings$style) && settings$style %in% c("plain", "axes")) plot <- plot + ggplot2::theme(panel.grid = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank())
  plot
}

scrna_export_base <- function(x, settings, expression = NULL) {
  if (!NROW(x)) stop("No cells match this export.")
  point_size <- scrna_embedding_publication_point_size(NROW(x), settings$point_size)
  if (length(settings$point_scale)) point_size <- point_size * settings$point_scale
  opacity <- settings$opacity
  global_ranges <- settings$ranges
  field_label <- scrna_score_labels(settings$field)
  title <- if (identical(settings$view, "unintegrated")) "Initial UMAP" else "UMAP"
  if (nzchar(settings$gene)) title <- paste(title, "of", settings$gene, "expression")
  else if (nzchar(field_label)) title <- paste(title, "by", field_label)
  caption <- ggplot2::labs(subtitle = paste(format(NROW(x), big.mark = ","), "cells"))
  if (nzchar(settings$gene)) {
    index <- match(x$cell, expression$cell)
    if (anyNA(index) || is.null(expression)) stop("Marker-expression values are missing for cells in this embedding.")
    return(scrna_continuous_embedding_ggplot(x, expression$expression[index], title, settings$gene,
      point_size, opacity, settings$legend, global_ranges, settings$continuous_palette) + caption)
  }
  value <- if (nzchar(settings$field)) x[[settings$field]] else rep("All cells", NROW(x))
  if (is.null(value)) stop("The selected metadata column is missing from the embedding.")
  if (!settings$discrete && is.numeric(value)) {
    return(scrna_continuous_embedding_ggplot(x, value, title, field_label, point_size, opacity, settings$legend, global_ranges, settings$continuous_palette) + caption)
  }
  labels <- as.character(value)
  labels[is.na(labels) | !nzchar(labels)] <- "Unassigned"
  x$.color_value <- labels
  palette <- scrna_group_colors(labels, settings$groups, settings$discrete_palette)
  base <- ggplot2::ggplot(x, ggplot2::aes(x = .data$UMAP_1, y = .data$UMAP_2)) +
    ggplot2::coord_fixed(xlim = global_ranges$x, ylim = global_ranges$y, ratio = 1) +
    ggplot2::labs(title = title, x = "UMAP 1", y = "UMAP 2") +
    caption + scrna_figure_theme() +
    ggplot2::theme(legend.position = if (settings$legend) "right" else "none")
  base + ggplot2::geom_point(ggplot2::aes(color = .data$.color_value), size = point_size, alpha = opacity) +
    ggplot2::scale_color_manual(values = palette, name = tools::toTitleCase(field_label))
}

scrna_pin_marker_cache <- function(path, directory) {
  destination <- file.path(directory, "marker_expression.tsv.gz")
  if (!suppressWarnings(file.link(path, destination)) && !file.copy(path, destination)) {
    stop("Could not save the selected marker expression with the figure request.")
  }
  destination
}

scrna_map_fingerprint <- function(paths) {
  info <- file.info(paths)
  if (anyNA(info$size)) stop("A source table is missing. Reopen the map and request a new export.")
  data.frame(path = paths, bytes = info$size, modified = as.numeric(info$mtime))
}

scrna_run_figure_export <- function(directory) {
  request <- readRDS(file.path(directory, "request.rds"))
  .libPaths(unique(c(request$libraries, .libPaths())))
  current <- function() identical(scrna_map_fingerprint(request$files$path), request$files)
  if (!current()) stop("Source data changed after this request. Request a new export.")
  settings <- request$settings
  columns <- unique(c("cell", "UMAP_1", "UMAP_2", settings$field, names(settings$filters)))
  x <- scrna_load_map_rows(request$coordinates, request$metadata, columns, filters = settings$filters)
  if (NROW(x) != request$count) stop("The number of matching cells changed. Request a new export.")
  if (!is.null(request$activity_path)) {
    scores <- scenic_activity_column(request$activity_path, settings$field)
    x[[settings$field]] <- scenic_map_values(x$cell, scores, settings$field)
  }
  expression <- if (nzchar(settings$gene)) {
    utils::read.delim(request$expression, stringsAsFactors = FALSE, colClasses = c(cell = "character", expression = "numeric"))
  }
  if (!current()) stop("Source data changed while reading the figure. Request a new export.")
  figure <- scrna_export_plot(x, settings, expression)
  stage <- tempfile("render-", tmpdir = directory)
  if (!dir.create(stage)) stop("Could not create the figure output directory.")
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  ggplot2::ggsave(file.path(stage, "umap.png"), figure, width = scrna_figure_width(settings), height = 7, units = "in", dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(stage, "umap.pdf"), figure, width = scrna_figure_width(settings), height = 7, units = "in", device = scrna_figure_pdf_device)
  if (!file.rename(stage, file.path(directory, "figures"))) stop("Could not publish the exported figures.")
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) == 1L)
  tryCatch(scrna_run_figure_export(args[[1]]), error = function(e) {
    writeLines(conditionMessage(e), file.path(args[[1]], "failed.txt"))
    stop(e)
  })
}
