# Exercise the app's example project and queued argument files without Slurm.
root <- tempfile("scrna-example-")
dir.create(root)
on.exit(unlink(root, recursive = TRUE))
shared <- file.path(root, "shared")
example_matrix <- file.path(shared, "pbmc3k", "filtered_gene_bc_matrices", "hg19")
dir.create(example_matrix, recursive = TRUE)
writeLines(c("%%MatrixMarket matrix coordinate integer general", "%", "2 2 2", "1 1 12", "2 2 10"), file.path(example_matrix, "matrix.mtx"))
writeLines(c("ENSG0001\tCD3D", "ENSG0002\tMS4A1"), file.path(example_matrix, "genes.tsv"))
writeLines(c("A-1", "B-1"), file.path(example_matrix, "barcodes.tsv"))
Sys.setenv(CSL_EXAMPLE_DATA_ROOT = shared, CSL_RESULTS_ROOT = file.path(root, "results"))
app <- new.env()
sys.source("app.R", app)
# Keep test projects, history and selection out of the user's app state.
app$APP_HOME <- root
app$JOBS_PATH <- file.path(root, "jobs.tsv")
app$LAST_PROJECT_PATH <- file.path(root, "last_project.txt")
app$LAST_ANALYSIS_PATH <- file.path(root, "last_analysis.txt")
app$PROJECT_CONFIG_ROOT <- file.path(root, "projects")
submission_args <- list()
app$submit_sbatch <- function(project, step, script, args, ..., sbatch_options, automatic_time) {
  expected <- if (args[[6L]] == "inspect") "--time=01:00:00" else "--time=04:00:00"
  stopifnot(isTRUE(automatic_time), identical(grep("^--time=", sbatch_options, value = TRUE), expected))
  submission_args[[length(submission_args) + 1L]] <<- args
  paste("Submitted batch job", length(submission_args))
}

shiny::testServer(app$MAIN_SERVER, {
  session$setInputs(analysis = "scRNA-seq", new_project_analysis = "scRNA-seq", project_id = "__new__", web_main_tabs = "Setup")
  session$setInputs(use_example_dataset = 1L)
  stopifnot(isTRUE(scrna_example_mode()), NROW(new_scrna_inputs()) == 1L)
  session$setInputs(new_project_name = "example_pbmc3k", new_scrna_engine = "seurat",
    new_results_root = app$DEFAULT_RESULTS_ROOT, create_project_config = 1L)
  stopifnot(grepl("Created project", output$create_project_status, fixed = TRUE))
  session$setInputs(project_id = "scrna/example_pbmc3k", web_main_tabs = "Run Pipeline")
  p <- current_project()
  saved_sheet <- p$scrna_input_manifest
  stopifnot(identical(p$scrna_engine, "seurat"), app$scrna_is_pbmc3k_example(p),
            identical(app$scrna_manifest(p)$input_path, normalizePath(example_matrix)))
  before <- readLines(saved_sheet)

  # Reopening a project restores its explicit edits. Late events from the
  # previously mounted form must not change the current project's choices.
  edit_setting <- function(field, value, id = p$id) {
    session$setInputs(scrna_setting_edit = list(project = id, field = field, value = value))
  }
  edit_setting("method", "mapping")
  edit_setting("marker_source", "upload")
  edit_setting("annotation_name", "broad_lineages")
  edit_setting("signature_source", "manual")
  edit_setting("method", "reference", "scrna/another_project")
  stopifnot(identical(scrna_annotation_ui_state(p)$method, "mapping"),
    identical(scrna_annotation_ui_state(p)$marker_source, "upload"),
    identical(scrna_annotation_ui_state(p)$annotation_name, "broad_lineages"),
    identical(scrna_annotation_ui_state(p)$signature_source, "manual"),
    length(scrna_annotation_ui_state(list(id = "scrna/another_project"))) == 0L)
  edit_setting("method", "markers")

  if (app$PLOTLY_AVAILABLE) {
    # Plotly delivers lasso events only after the embedding is mounted.
    stopifnot(!length(scrna_embedding_manual_selection()))
    session$userData$plotlyShinyEventIDs <- "plotly_selected-scrna_embedding"
    session$setInputs(`plotly_selected-scrna_embedding` = '[{"key":"A-1"},{"key":"B-1"}]')
    stopifnot(identical(scrna_embedding_manual_selection(), c("A-1", "B-1")))
    session$setInputs(`plotly_selected-scrna_embedding` = NULL)
    stopifnot(!length(scrna_embedding_manual_selection()))
    session$setInputs(`plotly_selected-scrna_embedding` = '[{"key":"C-1"}]')
    session$setInputs(`plotly_doubleclick-scrna_embedding` = '"scrna_embedding_plot"')
    stopifnot(!length(scrna_embedding_manual_selection()))
  }

  session$setInputs(run_scrna_inspect = 1L)
  stopifnot(length(submission_args) == 1L)
  inspect <- submission_args[[1L]]
  params <- function(args) {
    settings <- read.delim(args[[5L]], colClasses = "character")
    stats::setNames(settings$value, settings$key)
  }
  default <- params(inspect)
  stopifnot(identical(unname(default[c("normalization", "cluster_resolution", "max_features",
            "max_percent_mt", "n_pcs", "n_neighbors", "remove_doublets", "doublet_rate")]),
          c("lognormalize", "0.5", "2500", "5", "10", "20", "TRUE", "0")))
  stopifnot(identical(inspect[[6L]], "inspect"), !identical(inspect[[3L]], saved_sheet),
            identical(readLines(inspect[[3L]]), before))

  # An attempted QC job is rejected before inspection. It must not replace
  # the already queued settings or create a second snapshot.
  session$setInputs(scrna_max_percent_mt = 7, run_scrna_qc = 1L)
  stopifnot(length(submission_args) == 1L, identical(params(inspect), default),
    length(list.dirs(dirname(dirname(inspect[[5L]])), recursive = FALSE)) == 1L)

  # After a predecessor finishes it can be submitted with different settings.
  dir.create(inspect[[4L]], recursive = TRUE, showWarnings = FALSE)
  file.create(file.path(inspect[[4L]], "_STAGE_INSPECT_COMPLETE"))
  session$setInputs(run_scrna_qc = 2L)
  stopifnot(length(submission_args) == 2L)
  qc <- submission_args[[2L]]
  stopifnot(identical(qc[[6L]], "qc"), !identical(qc[[5L]], inspect[[5L]]),
            unname(params(qc)[["max_percent_mt"]]) == "7", identical(params(inspect), default),
            identical(readLines(saved_sheet), before))

  # Selecting every population as a reference leaves no possible comparator.
  # Keep the reference controls usable so the user can recover in place.
  tab_dir <- file.path(inspect[[4L]], "tables")
  dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
  groups <- c("B cells", "CD8 T", "NK cells")
  coords <- data.frame(cell = c("A-1", "B-1", "C-1"), UMAP_1 = 1:3, UMAP_2 = 3:1,
    cluster = 0:2, cell_type = groups, sample_id = "pbmc3k")
  write.table(coords, file.path(tab_dir, "umap_coordinates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  session$elapse(app$PROGRESS_REFRESH_MS + 1L)
  session$setInputs(scrna_de_group_column = "cluster")
  controls <- function() output$scrna_differential_settings_ui$html
  stopifnot(grepl("Reference cluster(s)", controls(), fixed = TRUE))
  session$setInputs(scrna_de_group_column = "cell_type", scrna_de_references = groups)
  stopifnot(grepl("Keep at least one group available", controls(), fixed = TRUE),
    grepl("scrna_de_references", controls(), fixed = TRUE))
  session$setInputs(scrna_de_references = groups[c(1L, 3L)], scrna_de_comparisons = "CD8 T")
  stopifnot(!grepl("Keep at least one group available", controls(), fixed = TRUE),
    grepl('value="CD8 T" checked', controls(), fixed = TRUE))

  # Rebinding another input can publish the old field. Keep the user's explicit choice.
  edit_setting("de_group_column", "cluster")
  session$setInputs(scrna_de_group_column = "cell_type")
  stopifnot(grepl('data-scrna-comparison-field="cluster"', controls(), fixed = TRUE))
  edit_setting("de_group_column", "cell_type")
  stopifnot(grepl('data-scrna-comparison-field="cell_type"', controls(), fixed = TRUE))

  # A failed rerun must not inherit the previous job's green completion badge.
  file.create(file.path(inspect[[4L]], "_STAGE_DIFFERENTIAL_COMPLETE"))
  runs <- data.frame(step = "Differential expression", slurm_state = c("COMPLETED", "FAILED"))
  current_status <- function() {
    status <- app$project_status(p, jobs = runs, active_states = character())
    status$status[status$step == "Differential expression"]
  }
  stopifnot(identical(current_status(), "Likely failed"))
  runs$slurm_state[2] <- "CANCELLED by user"
  stopifnot(identical(current_status(), "Cancelled"))
  runs$slurm_state[2] <- "COMPLETED"
  stopifnot(identical(current_status(), "Complete"))

  # Download every lassoed barcode even when the on-screen table is capped.
  coords <- data.frame(cell = sprintf("bc%04d", 1:2002), UMAP_1 = 1:2002, UMAP_2 = 1:2002,
    cluster = rep(c("0", "1"), 1001), seurat_clusters = rep(0:1, 1001),
    input_sample_id = rep(c("donor_A", "donor_B"), 1001), condition = NA_character_,
    signature__QA = seq(0, 1, length.out = 2002))
  write.table(coords, file.path(tab_dir, "umap_coordinates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  session$elapse(app$PROGRESS_REFRESH_MS + 1L)
  session$setInputs(scrna_embedding_filter_field = "cluster", scrna_embedding_filter_values = c("0", "1"))
  scrna_embedding_manual_selection(coords$cell[1:2001])
  session$flushReact()
  stopifnot(NROW(scrna_selection_table(head(scrna_embedding_manual_selection(), 2000L))) == 2000L,
    identical(utils::read.delim(output$download_scrna_selected_cells)$cell, coords$cell[1:2001]))
  session$setInputs(scrna_embedding_color_mode = "metadata", scrna_embedding_filter_field = "seurat_clusters")
  violin_controls <- output$scrna_violin_controls_ui$html
  stopifnot(isTRUE(scrna_figure_settings()$discrete),
    !grepl('value="condition"', violin_controls, fixed = TRUE),
    all(vapply(c("input_sample_id", "seurat_clusters"), function(field)
      grepl(paste0('value="', field, '"'), violin_controls, fixed = TRUE), logical(1))))
  session$setInputs(scrna_embedding_color_mode = "score", scrna_map_score = "seurat_clusters")
  stopifnot(identical(scrna_figure_settings()$discrete, FALSE))
  zoom <- list(context = scrna_zoom_context(), x = c(1, 10), y = c(2, 12))
  session$setInputs(scrna_map_zoom = zoom, scrna_export_scope = "view")
  stopifnot(identical(scrna_current_zoom(), zoom[c("x", "y")]),
    identical(scrna_export_zoom(), scrna_current_zoom()))
  session$setInputs(scrna_export_scope = "full", scrna_embedding_point_size = 4)
  stopifnot(is.null(scrna_export_zoom()), identical(scrna_current_zoom(), zoom[c("x", "y")]))
  session$setInputs(scrna_embedding_filter_values = "0", scrna_export_scope = "view")
  stopifnot(is.null(scrna_current_zoom()), is.null(scrna_export_zoom()))
  session$setInputs(scrna_embedding_color_mode = "marker", scrna_violin_value_mode = "gene")
  unavailable <- function(id) tryCatch({ output[[id]]; FALSE }, shiny.silent.error = function(e) TRUE)
  stopifnot(unavailable("scrna_export_actions"), unavailable("scrna_violin_download_ui"))
  session$setInputs(scrna_embedding_color_mode = "metadata", scrna_violin_value_mode = "signature",
    scrna_violin_signature = "signature__QA", scrna_violin_group = "input_sample_id")
  stopifnot(grepl("download_scrna_embedding_pdf", output$scrna_export_actions$html, fixed = TRUE),
    grepl("download_scrna_expression_violin", output$scrna_violin_download_ui$html, fixed = TRUE))
})

# Exercise the Scanpy alternative using the same public matrix layout. The
# shared container and scheduler are mocked, so no cluster access is needed.
submission_args <- list()
container_path <- file.path(root, "scanpy.sif")
file.create(container_path)
app$scanpy_container_check <- function() list(
  ready = TRUE, path = container_path, state = "Ready", detail = "Test container"
)
shiny::testServer(app$MAIN_SERVER, {
  session$setInputs(analysis = "scRNA-seq", new_project_analysis = "scRNA-seq", project_id = "__new__", web_main_tabs = "Setup")
  stopifnot(grepl("Load PBMC 3k example", output$new_project_ui$html, fixed = TRUE),
    grepl("example-launch-action", output$new_project_ui$html, fixed = TRUE))
  session$setInputs(use_example_dataset = 1L)
  stopifnot(isTRUE(scrna_example_mode()), NROW(new_scrna_inputs()) == 1L)
  session$setInputs(new_project_name = "example_pbmc3k_scanpy", new_scrna_engine = "scanpy",
    new_results_root = app$DEFAULT_RESULTS_ROOT, create_project_config = 1L)
  stopifnot(grepl("Created project", output$create_project_status, fixed = TRUE))
  session$setInputs(project_id = "scrna/example_pbmc3k_scanpy", web_main_tabs = "Run Pipeline")
  p <- current_project()
  stopifnot(identical(p$scrna_engine, "scanpy"), app$scrna_is_pbmc3k_example(p),
    identical(app$scrna_manifest(p)$input_path, normalizePath(example_matrix)))
  session$setInputs(run_scrna_inspect = 1L)
  stopifnot(length(submission_args) == 1L)
  for (stage in c("inspect", "qc", "pca_preview", "cluster", "annotate", "score")) {
    args <- tail(submission_args, 1L)[[1L]]
    stopifnot(identical(args[[2L]], "scanpy"), identical(args[[6L]], stage),
      identical(args[[7L]], container_path))
    params <- utils::read.delim(args[[5L]], colClasses = "character")
    values <- setNames(params$value, params$key)
    stopifnot(identical(values[["normalization"]], "lognormalize"),
      identical(values[["qc_preset"]], "pbmc3k"))
    if (identical(stage, "annotate")) stopifnot(file.exists(values[["marker_file"]]))
    if (identical(stage, "score")) stopifnot(file.exists(values[["signature_file"]]))
    dir.create(args[[4L]], recursive = TRUE, showWarnings = FALSE)
    file.create(file.path(args[[4L]], paste0("_STAGE_", toupper(stage), "_COMPLETE")))
    next_stage <- c(inspect = "qc", qc = "pca_preview", pca_preview = "cluster", cluster = "annotate", annotate = "score")[stage]
    if (!is.na(next_stage)) do.call(session$setInputs, setNames(list(1L), paste0("run_scrna_", next_stage)))
  }
  stopifnot(length(submission_args) == 6L)
})
cat("PBMC 3K Seurat and Scanpy example projects, tutorial defaults, and queued submission snapshots passed.\n")
