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
app$submit_sbatch <- function(project, step, script, args, ...) {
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

  if (app$PLOTLY_AVAILABLE) {
    # Plotly delivers lasso events only after the embedding is mounted.
    stopifnot(!length(scrna_embedding_manual_selection()))
    session$userData$plotlyShinyEventIDs <- "plotly_selected-scrna_embedding"
    session$setInputs(`plotly_selected-scrna_embedding` = '[{"key":"A-1"},{"key":"B-1"}]')
    stopifnot(identical(scrna_embedding_manual_selection(), c("A-1", "B-1")))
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
})
cat("PBMC 3K example project, tutorial defaults, and queued submission snapshots passed.\n")
