library(shiny)

# Exercise the file poll and the live table renderers in one open session.
# Use the production Shiny table fallback so this also works without DT.
definitions <- parse("app.R")
app <- new.env(parent = globalenv())
helpers <- c("%||%", "safe_read_table", "file_size_for", "scrna_output_dir", "analysis_key", "is_scrna_project",
  "scrna_de_result_file_choices", "scrna_de_display_label", "scrna_de_result_method_choices",
  "scrna_pathway_result_file_choices", "selected_choice", "render_csl_table",
  "normalize_csl_table_data", "format_pvalues_for_display", "pvalue_columns")
for (x in definitions) {
  if (is.call(x) && identical(x[[1]], quote(`<-`)) && is.symbol(x[[2]]) && as.character(x[[2]]) %in% helpers) eval(x, app)
}
app$DT_AVAILABLE <- FALSE
seurat_result <- data.frame(p_val = 5.4e-81, p_val_adj = 7.3e-77, avg_log2FC = 1.23)
stopifnot(identical(app$pvalue_columns(seurat_result), c("p_val", "p_val_adj")),
  all(as.numeric(app$format_pvalues_for_display(seurat_result)[1, 1:2]) > 0))
app$PROGRESS_REFRESH_MS <- 20000L
root <- tempfile("scrna_results_")
dir.create(file.path(root, "scrna", "differential_expression"), recursive = TRUE)
dir.create(file.path(root, "scrna", "tables"))
app$current_project <- function() list(data_dir = root, analysis_key = "scrna")
files <- file.path(root, "scrna", c(
  "differential_expression/pseudobulk_DESeq2__case_vs_control.tsv",
  "tables/differential_results_manifest.tsv", "tables/pathway_fgsea_ranked__case_vs_control.tsv",
  "tables/qc_summary_by_sample.tsv", "tables/doublet_summary_by_sample.tsv", "tables/doublet_calls.tsv"
))
outputs <- c("scrna_de_result_table", "scrna_de_manifest", "scrna_pathway_result_table",
  "scrna_qc_summary", "scrna_doublet_summary", "scrna_doublet_calls")
server_body <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
  identical(x[[2]], quote(server)), definitions)[[1L]][[3L]][[3L]]
wanted <- c("scrna_de_results_stamp", "scrna_qc_tables_stamp", paste0("output$", outputs))
handlers <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
  deparse1(x[[2]]) %in% wanted, as.list(server_body)[-1L])
stopifnot(length(handlers) == length(wanted))
server <- function(input, output, session) NULL
body(server) <- as.call(c(list(quote(`{`)), handlers))
environment(server) <- app
testServer(server, {
  session$setInputs(scrna_de_result_method = "pseudobulk",
    scrna_de_result_file = files[[1]], scrna_pathway_result_file = files[[3]])
  contents <- function() vapply(outputs, function(id) paste(output[[id]], collapse = ""), character(1))
  stopifnot(all(contents() == ""))
  written_at <- Sys.time() - 120
  for (i in 1:2) {
    # Identical file paths and sizes on both writes, just as when rerunning
    # an existing comparison or replacing a sample's QC summary.
    for (path in files) {
      writeLines(c("result", paste0("run", i)), path)
      Sys.setFileTime(path, written_at + i)
    }
    session$elapse(app$PROGRESS_REFRESH_MS + 1L)
    stopifnot(all(grepl(paste0("run", i), contents(), fixed = TRUE)))
  }
  unlink(files)
  session$elapse(app$PROGRESS_REFRESH_MS + 1L)
  stopifnot(all(contents() == ""))
})
unlink(root, recursive = TRUE)
cat("Single-cell comparison, pathway and QC tables follow file creation, replacement and deletion.\n")

# Watch a different session publish files while Run Pipeline stays open.
app$root_a <- tempfile("scrna_project_a_")
app$root_b <- tempfile("scrna_project_b_")
for (dir in c(app$root_a, app$root_b)) {
  dir.create(file.path(dir, "scrna", "figures"), recursive = TRUE)
  dir.create(file.path(dir, "scrna", "tables"))
}
app$JOBS_PATH <- tempfile("project_job_history_")
app$active_job_state_map_from_jobs <- function(...) character()
app$existing_project_selected <- function() TRUE
app$is_nfcore_cutrun_project <- function(project) identical(project$analysis_key, "cutrun")
app$scrna_pca_recommendation <- function(...) NA_integer_
app$scrna_is_pbmc3k_example <- function(...) FALSE
app$scrna_manifest <- function(...) data.frame(sample_id = "one")
app$image_or_file_ui <- function(path, ...) tags$span(readLines(path, warn = FALSE))
for (x in definitions) {
  if (is.call(x) && identical(x[[1]], quote(`<-`)) &&
      deparse1(x[[2]]) %in% c("scrna_result_file_choices", "job_history_file_signature",
        "job_history_cache_key", "project_job_rows", "project_job_records")) eval(x, app)
}
images <- c("scrna_pre_qc_plot_ui", "scrna_post_qc_plot_ui", "scrna_pca_output_ui",
  "scrna_pca_elbow_compact_ui", "scrna_preintegration_umap_ui", "scrna_umap_output_ui")
figs <- c("00_qc_pre_filter_violin.png", "01_qc_post_filter_violin.png", "03_pca_elbow_preview.png",
  "02_initial_umap_sample.png", "04_umap_clusters_pre_annotation.png")
wanted <- c("last_project_progress_files", "scrna_preview_stamp", paste0("output$", images))
handlers <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
  deparse1(x[[2]]) %in% wanted, as.list(server_body)[-1L])
progress_poll <- Filter(function(x) is.call(x) && identical(x[[1]], quote(observe)) &&
  grepl("last_project_progress_files", deparse1(x), fixed = TRUE), as.list(server_body)[-1L])
stopifnot(length(handlers) == length(wanted), length(progress_poll) == 1L)
server <- function(input, output, session) {
  current_project <- reactive({
    root <- if (identical(input$project_id, "other")) root_b else root_a
    key <- input$analysis %||% "scrna"
    list(id = paste(key, basename(root), sep = "/"), data_dir = root, analysis_key = key)
  })
  update_count <- reactiveVal(0L)
  job_history_state <- reactiveVal(data.frame())
  pending_step_runs <- reactiveVal(list())
  progress_refresh <- reactiveVal(NULL)
  cutrun_nfcore_status_refresh <- reactiveVal(NULL)
  safe_refresh_progress_now <- function(...) update_count(isolate(update_count()) + 1L)
}
body(server) <- as.call(c(as.list(body(server)), handlers, progress_poll))
environment(server) <- app
testServer(server, {
  session$setInputs(project_id = "first", web_main_tabs = "Run Pipeline")
  preview <- function() vapply(images, function(id) output[[id]]$html, character(1))
  poll <- function() session$elapse(app$PROGRESS_REFRESH_MS + 1L)
  root <- file.path(app$root_a, "scrna")
  marker <- file.path(root, "_STAGE_PCA_PREVIEW_COMPLETE")
  files <- file.path(root, "figures", figs)
  stopifnot(!any(grepl("rendition", preview())))
  baseline <- update_count()
  written_at <- Sys.time() - 120
  for (i in 1:2) {
    for (path in files) {
      writeLines(paste0("rendition", i), path)
      Sys.setFileTime(path, written_at + i)
    }
    writeLines("complete", marker)
    Sys.setFileTime(marker, written_at + i)
    poll()
    stopifnot(all(grepl(paste0("rendition", i), preview())), update_count() == baseline + i)
  }
  poll()
  stopifnot(update_count() == baseline + 2L)
  record <- function(project_id, step, output) data.frame(project_id, project = "", step, output)
  ledger <- function(rows) utils::write.table(rows, app$JOBS_PATH, sep = "\t", row.names = FALSE)
  unrelated <- record("rna/other", "STAR", "job_id: 123")
  ledger(unrelated)
  poll()
  stopifnot(update_count() == baseline + 2L)
  selected <- record(current_project()$id, "Annotate markers", "job_id: 456")
  ledger(rbind(unrelated, selected))
  poll()
  stopifnot(update_count() == baseline + 3L)
  ledger(selected) # Pruning an unrelated row must not invalidate this project.
  poll()
  stopifnot(update_count() == baseline + 3L)
  unlink(c(files, marker))
  poll()
  stopifnot(!any(grepl("rendition", preview())), update_count() == baseline + 4L)
  session$setInputs(project_id = "other")
  poll()
  stopifnot(update_count() == baseline + 5L)
  writeLines("complete", marker)
  poll()
  stopifnot(update_count() == baseline + 5L)
  # Scanpy saves its elbow curve as the variance-explained figure.
  writeLines("Scanpy variance curve", file.path(app$root_b, "scrna", "figures", "03_pca_variance_explained.png"))
  poll()
  stopifnot(grepl("Scanpy variance curve", output$scrna_pca_elbow_compact_ui$html))

  # The nf-core controller and downstream Slurm jobs are monitored separately.
  # Detect jobs submitted by another browser and output from a separate ledger.
  session$setInputs(analysis = "cutrun")
  poll()
  baseline <- update_count()
  ledger(rbind(selected, unrelated)); poll()
  stopifnot(update_count() == baseline)
  cutrun_job <- record(current_project()$id, "Differential Peaks", "job_id: 789")
  ledger(rbind(selected, unrelated, cutrun_job)); poll()
  stopifnot(update_count() == baseline + 1L, !is.null(cutrun_nfcore_status_refresh()))
  poll()
  stopifnot(update_count() == baseline + 1L)
  cutrun_job$output <- "job_id: 789 cancelled_by_codespringweb: true"
  ledger(rbind(selected, unrelated, cutrun_job)); poll()
  stopifnot(update_count() == baseline + 2L)
  marker <- file.path(app$root_b, "cutrun_diffbind", "comparison", "_COMPLETE")
  dir.create(dirname(marker), recursive = TRUE)
  writeLines("done", marker); poll()
  stopifnot(update_count() == baseline + 3L)
  unlink(marker); poll()
  stopifnot(update_count() == baseline + 4L)
})
unlink(c(app$root_a, app$root_b, app$JOBS_PATH), recursive = TRUE)
cat("Run Pipeline follows project-specific jobs, shared completion markers and scRNA previews across sessions.\n")
