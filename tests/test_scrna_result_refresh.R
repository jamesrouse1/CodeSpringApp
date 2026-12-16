library(shiny)

# Exercise the file poll and the live table renderers in one open session.
# Use the production Shiny table fallback so this also works without DT.
definitions <- parse("app.R")
app <- new.env(parent = globalenv())
helpers <- c("%||%", "scrna_embedding_field_label", "safe_read_table", "file_size_for", "scrna_output_dir", "analysis_key", "is_scrna_project",
  "scrna_de_result_file_choices", "scrna_de_display_label", "scrna_de_comparison_label", "scrna_de_result_label",
  "scrna_completed_de_comparison_catalog", "scrna_pathway_plot_for_result", "scrna_de_result_method_choices",
  "scrna_pathway_result_file_choices", "selected_choice", "render_csl_table",
  "normalize_csl_table_data", "format_pvalues_for_display", "pvalue_columns",
  "scrna_de_context", "scrna_de_file_slug", "scrna_de_job_rows", "SCRNA_DE_FIELD_CACHE",
  "scrna_de_infer_group_columns", "scrna_de_population_label")
for (x in definitions) {
  if (is.call(x) && identical(x[[1]], quote(`<-`)) && is.symbol(x[[2]]) && as.character(x[[2]]) %in% helpers) eval(x, app)
}
app$DT_AVAILABLE <- FALSE
seurat_result <- data.frame(p_val = 5.4e-81, p_val_adj = 7.3e-77, avg_log2FC = 1.23)
stopifnot(identical(app$pvalue_columns(seurat_result), c("p_val", "p_val_adj")),
  all(as.numeric(app$format_pvalues_for_display(seurat_result)[1, 1:2]) > 0))
scanpy_result <- data.frame(pvals = 2.61e-117, pvals_adj = 3.56e-113, scores = 23)
stopifnot(identical(app$pvalue_columns(scanpy_result), c("pvals", "pvals_adj")),
  all(grepl("e-", unlist(app$format_pvalues_for_display(scanpy_result)[1L, 1:2]))))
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
# Old installations refreshed only the jobs manifest for a cell-only rerun.
old <- files[[2]]
jobs <- file.path(dirname(old), "differential_jobs.tsv")
utils::write.table(data.frame(comparison = "previous condition"), old, sep = "\t", row.names = FALSE)
utils::write.table(data.frame(comparison = "new cluster contrast"), jobs, sep = "\t", row.names = FALSE)
Sys.setFileTime(old, Sys.time() - 10)
testServer(server, {
  stopifnot(grepl("new cluster contrast", output$scrna_de_manifest, fixed = TRUE))
})
unlink(c(old, jobs))
# A legacy unqualified result and two new analysis levels can coexist.
de_root <- file.path(root, "scrna", "differential_expression")
tabs <- file.path(root, "scrna", "tables")
figs <- file.path(root, "scrna", "figures")
dir.create(figs)
stem <- "CD8_T_vs_CD14_Monocytes__global"
legacy <- paste0(stem, "__Hallmark")
new_stems <- paste0(c("cell_level_Wilcoxon__", "pseudobulk_DESeq2__"), legacy)
de_files <- file.path(de_root, sub("__Hallmark$", ".tsv", new_stems))
for (path in de_files) writeLines(c("comparison\tpopulation\tgene", "CD8 T, NK cells_vs_B cells, CD14+ Monocytes\tglobal\tCD8A"), path)
for (i in 1:3) {
  name <- c(legacy, new_stems)[[i]]
  writeLines(c("pathway\tNES", "Example\t1.2"), file.path(tabs, paste0("pathway_fgsea_ranked__", name, ".tsv")))
  writeLines(c("pathway_library\tdifferential_expression_file", paste("Hallmark", de_files[[if (i == 3L) 2L else 1L]], sep = "\t")),
    file.path(tabs, paste0("pathway_source__", name, ".tsv")))
}
choices <- app$scrna_pathway_result_file_choices(app$current_project())
stopifnot(length(choices) == 2L, all(grepl("CD14+ Monocytes", names(choices), fixed = TRUE)),
  any(grepl("Pseudobulk DESeq2", names(choices))), any(grepl("Cell-level Wilcoxon", names(choices))))
writeLines("other result", file.path(figs, "pathway_fgsea_top20.png"))
stopifnot(identical(app$scrna_pathway_plot_for_result(app$current_project(), choices[[1]]), ""))
specific <- file.path(figs, sub("ranked", "top20", sub("[.]tsv$", ".png", basename(choices[[1]]))))
writeLines("selected result", specific)
stopifnot(identical(app$scrna_pathway_plot_for_result(app$current_project(), choices[[1]]), normalizePath(specific)))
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
images <- c("scrna_qc_plot_ui", "scrna_pre_qc_plot_ui", "scrna_post_qc_plot_ui", "scrna_pca_output_ui",
  "scrna_pca_elbow_compact_ui", "scrna_preintegration_umap_ui", "scrna_umap_output_ui")
figs <- c("00_qc_pre_filter_violin.png", "01_qc_post_filter_violin.png", "03_pca_elbow_preview.png",
  "02_initial_umap_sample.png", "04_umap_clusters_pre_annotation.png", "02b_doublet_scores.png")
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
    qc <- xml2::read_html(output$scrna_qc_plot_ui$html)
    options <- xml2::xml_find_all(qc, "//option")
    stopifnot(setequal(basename(xml2::xml_attr(options, "value")), figs[c(1L, 2L, 6L)]),
      basename(xml2::xml_attr(xml2::xml_find_first(qc, "//option[@selected]"), "value")) == figs[[1L]])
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

# Rebuilding the filter field also replaces its checkboxes in Chrome.
# Recoloring a subset must keep those controls mounted.
app$filter_renders <- 0L
app$scrna_selected_embedding_view <- function(...) "integrated"
app$scrna_embedding_filter_fields <- function(...) {
  app$filter_renders <- app$filter_renders + 1L
  c("cell_type", "cluster", app$added_group)
}
picker_parts <- c("scrna_filter_context", "output$scrna_embedding_filter_ui", "output$scrna_embedding_filter_values_ui")
picker <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
  deparse1(x[[2]]) %in% picker_parts, as.list(server_body)[-1L])
stopifnot(length(picker) == length(picker_parts))
server <- function(input, output, session) {
  current_project <- reactive(list(data_dir = input$project_id, analysis_key = "scrna"))
  scrna_annotation_metadata_stamp <- reactive(input$annotation_revision)
  scrna_filter_choices <- reactive({
    if (input$scrna_embedding_filter_field == "cluster") return(c("0", "1"))
    if (identical(input$scrna_embedding_view, "integrated")) c("B cells", "T cells") else c("B cells", "T cells", "Monocytes")
  })
}
body(server) <- as.call(c(as.list(body(server)), picker))
environment(server) <- app
testServer(server, {
  session$setInputs(project_id = "first", scrna_embedding_view = "integrated", scrna_embedding_color_mode = "metadata",
    scrna_embedding_filter_field = "cell_type", scrna_embedding_filter_values = "B cells")
  stopifnot(grepl("scrna_embedding_filter_field", output$scrna_embedding_filter_ui$html))
  initial <- app$filter_renders
  for (color in c("score", "marker", "metadata")) {
    session$setInputs(scrna_embedding_color_mode = color)
    stopifnot(app$filter_renders == initial)
  }
  app$added_group <- "new_reference_label"
  session$setInputs(annotation_revision = 1L)
  stopifnot(grepl("new_reference_label", output$scrna_embedding_filter_ui$html, fixed = TRUE))
  checked <- function() {
    html <- xml2::read_html(output$scrna_embedding_filter_values_ui$html)
    xml2::xml_attr(xml2::xml_find_all(html, "//input[@checked]"), "value")
  }
  session$setInputs(scrna_embedding_view = "unintegrated")
  stopifnot(identical(checked(), "B cells"))
  session$setInputs(scrna_embedding_filter_values = character(), scrna_embedding_view = "integrated")
  stopifnot(!length(checked()))
  session$setInputs(scrna_embedding_filter_values = c("B cells", "T cells"), scrna_embedding_view = "unintegrated")
  stopifnot(identical(checked(), c("B cells", "T cells", "Monocytes")))
  session$setInputs(project_id = "second", scrna_embedding_filter_values = "B cells")
  stopifnot(identical(checked(), c("B cells", "T cells", "Monocytes")))
  session$setInputs(scrna_embedding_filter_field = "cluster")
  stopifnot(identical(checked(), c("0", "1")))
})
cat("Recoloring an interactive UMAP preserves its mounted group filters.\n")
