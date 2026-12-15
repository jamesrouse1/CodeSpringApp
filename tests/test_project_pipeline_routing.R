# Exercise the real Setup and Run Pipeline renderers without submitting jobs.
root <- tempfile("pipeline-routing-")
dir.create(root)
on.exit(unlink(root, recursive = TRUE))
Sys.setenv(CSL_RESULTS_ROOT = file.path(root, "results"))
app <- new.env()
sys.source("app.R", app)
app$APP_HOME <- root
app$JOBS_PATH <- file.path(root, "jobs.tsv")
app$LAST_PROJECT_PATH <- file.path(root, "last_project.txt")
app$LAST_ANALYSIS_PATH <- file.path(root, "last_analysis.txt")
app$PROJECT_CONFIG_ROOT <- file.path(root, "projects")
reads <- file.path(root, "fastqs")
dir.create(reads)
rna <- app$new_project_from_inputs(list(analysis = "RNA-seq", new_project_name = "example_dataset",
  new_fastq_dir = reads))
invisible(app$write_project_config(rna))
shiny::testServer(app$MAIN_SERVER, {
  session$setInputs(analysis = "RNA-seq", project_id = rna$id, web_main_tabs = "Run Pipeline")
  stopifnot(grepl('id="run_star"', output$run_step_cards$html, fixed = TRUE))

  # The browser can send the new pipeline before the old project selection clears.
  session$setInputs(analysis = "CUT&RUN")
  stopifnot(!existing_project_selected(), !rna$id %in% names(filtered_projects()),
    inherits(tryCatch(current_project(), error = identity), "shiny.silent.error"),
    grepl("Choose a project", output$run_step_cards$html),
    grepl("pipeline-welcome", output$pipeline_welcome$html))

  session$setInputs(project_id = "__new__", web_main_tabs = "Setup", new_project_analysis = "RNA-seq",
    new_project_name = "example_dataset", new_fastq_dir = reads)
  stopifnot(identical(current_project()$analysis_key, "cutrun"),
    grepl('id="new_cutrun_backend', output$new_project_ui$html, fixed = TRUE),
    !grepl('id="new_project_analysis"', output$new_project_ui$html, fixed = TRUE))
  session$setInputs(create_project_config = 1L)
  stopifnot(grepl("Created project", output$create_project_status, fixed = TRUE))
  cut_id <- "cutrun/example_dataset"
  stopifnot(identical(names(filtered_projects()), cut_id))

  session$setInputs(project_id = cut_id, web_main_tabs = "Run Pipeline")
  cut <- current_project()
  stopifnot(app$is_nfcore_cutrun_project(cut), cut$data_dir != rna$data_dir,
    grepl('data-run-project="cutrun/example_dataset"', output$run_step_cards$html, fixed = TRUE),
    grepl("tool_panel_nf_core_cutandrun", output$run_step_cards$html, fixed = TRUE),
    !grepl('id="run_star"', output$run_step_cards$html, fixed = TRUE))
  initial <- cutrun_nfcore_live_status()
  status_changes <- 0L
  watcher <- shiny::observe({ cutrun_nfcore_live_status(); status_changes <<- status_changes + 1L })
  session$flushReact()
  session$elapse(5100)
  stopifnot(identical(initial$state, "NOT_STARTED"), status_changes == 1L)
  watcher$destroy()
  session$setInputs(analysis = "RNA-seq")
  stopifnot(!existing_project_selected(), identical(names(filtered_projects()), rna$id))
})
# Idle display polls across views share a result. A changed controller record
# invalidates it immediately, and live jobs continue to check Slurm each time.
p <- list(id = "cutrun/idle", name = "idle", analysis = "CUT&RUN", analysis_key = "cutrun", data_dir = file.path(root, "idle", "data"))
dir.create(p$data_dir, recursive = TRUE)
paths <- app$cutrun_nfcore_controller_paths(p)
dir.create(paths$internal_dir, recursive = TRUE, showWarnings = FALSE)
checks <- 0L
state <- "COMPLETED"
app$cutrun_nfcore_run_status <- function(...) {
  checks <<- checks + 1L
  list(state = state, controller_alive = state == "RUNNING", active_children = as.integer(state == "RUNNING"))
}
read_status <- function() app$cutrun_nfcore_display_status(p)$state
stopifnot(identical(read_status(), "COMPLETED"), identical(read_status(), "COMPLETED"), checks == 1L)
writeLines("resumed", paths$controller_info)
state <- "RUNNING"
stopifnot(identical(read_status(), state), identical(read_status(), state), checks == 3L)
state <- "FAILED"
stopifnot(identical(read_status(), state), identical(read_status(), state), checks == 4L)
writeLines("new submission", paths$submission_record)
state <- "RUNNING"
stopifnot(identical(read_status(), state), checks == 5L)
p$data_dir <- file.path(root, "another", "data")
dir.create(p$data_dir, recursive = TRUE)
stopifnot(identical(read_status(), state), checks == 6L)
cat("Pipeline-specific project creation, gallery, Run Pipeline cards and unchanged CUT&RUN polling passed.\n")
