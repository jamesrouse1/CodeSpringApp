source(file.path("R", "scrna_umap.R"))

local({
  root <- tempfile("umap export ")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  coords <- file.path(root, "coordinates.tsv")
  metadata <- file.path(root, "metadata.tsv")
  expression <- file.path(root, "marker.tsv")
  writeLines(c("cell\tUMAP_1\tUMAP_2", "01\t0.1\t0.4", "1\t0.8\t0.2", "02\t0.4\t0.7"), coords)
  writeLines(c("cell\ttreatment", "1\tControl", "02\tTreated", "01\tTreated"), metadata)
  writeLines(c("cell\texpression", "02\t3.5", "01\t0"), expression)

  settings <- list(view = "integrated", field = "", gene = "CD3D",
    filters = list(treatment = "Treated"), legend = TRUE, point_size = 2,
    opacity = 0.72, ranges = list(x = NULL, y = NULL))
  rows <- scrna_load_map_rows(coords, metadata, c("cell", "UMAP_1", "UMAP_2", "treatment"), filters = settings$filters)
  stopifnot(identical(rows$cell, c("01", "02")))
  pinned <- scrna_pin_marker_cache(expression, root)
  request <- list(settings = settings, count = 2L, coordinates = coords, metadata = metadata,
    expression = pinned, files = scrna_map_fingerprint(c(coords, metadata, pinned)), libraries = .libPaths())
  saveRDS(request, file.path(root, "request.rds"))
  # An independent worker atomically replacing its cache cannot change this export.
  replacement <- file.path(root, "new-marker.tsv")
  writeLines(c("cell\texpression", "02\t99", "01\t99"), replacement)
  stopifnot(file.rename(replacement, expression), identical(readLines(pinned)[2L], "02\t3.5"))
  scrna_run_figure_export(root)
  png <- file.path(root, "figures", "umap.png")
  pdf <- file.path(root, "figures", "umap.pdf")
  stopifnot(identical(readBin(png, "raw", 8), as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))),
            rawToChar(readBin(pdf, "raw", 4)) == "%PDF")

  changed <- file.path(root, "second request")
  dir.create(changed)
  saveRDS(request, file.path(changed, "request.rds"))
  write("03\t0\t0", coords, append = TRUE)
  failure <- tryCatch(scrna_run_figure_export(changed), error = conditionMessage)
  stopifnot(grepl("Source data changed", failure), !dir.exists(file.path(changed, "figures")))
})
message("Filtered UMAP export and source-change detection passed.")

local({
  x <- data.frame(cell = letters[1:3], UMAP_1 = 1:3, UMAP_2 = 1:3, score = 1:3)
  settings <- list(view = "integrated", field = "score", gene = "", discrete = FALSE,
    point_size = 2, opacity = 0.6, legend = FALSE, ranges = list(x = NULL, y = NULL),
    title = "Example score", style = "plain", size = "wide", legend_position = "bottom", point_scale = 1.5)
  figure <- scrna_export_plot(x, settings)
  stopifnot(figure$labels$title == "Example score", scrna_figure_width(settings) == 12,
    figure$theme$legend.position == "bottom", inherits(figure$theme$axis.text, "element_blank"))
})
