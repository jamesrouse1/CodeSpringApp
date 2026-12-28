library(shiny)

app <- new.env(parent = globalenv())
helpers <- c("%||%", "first_scalar_string", "selected_choice", "pretty_tool_name",
  "canonical_log_tool", "log_label_from_path", "log_scope_from_job", "parse_log_filename",
  "log_entries", "filter_log_entries", "log_file_choices", "view_logs_button",
  "read_log_excerpt", "file_size_for", "status_class", "sample_progress_status_ui",
  "sample_progress_matrix_ui", "sample_progress_detail_table", "status_pill", "status_css_key", "status_label", "sample_progress_step_table", "sample_progress_step_ui",
  "sample_elapsed_html", "elapsed_to_seconds", "format_elapsed_seconds",
  "cutrun_nfcore_progress_paths", "cutrun_nfcore_read_trace", "cutrun_nfcore_progress_col",
  "cutrun_nfcore_progress_stage", "cutrun_nfcore_progress_status_class", "cutrun_nfcore_task_logs",
  "cutrun_nfcore_task_sample", "split_fastq_path_list", "cutrun_nfcore_sample_aliases", "cutrun_nfcore_normalized_key", "cutrun_nfcore_sample_progress_ui",
  "cutrun_nfcore_stage_state", "cutrun_nfcore_resolve_failed_attempts", "cutrun_nfcore_progress_snapshot",
  "cutrun_nfcore_active_child_tasks", "cutrun_nfcore_progress_stage_order", "cutrun_nfcore_progress_overview_ui",
  "cutrun_nfcore_workflow_label", "cutrun_nfcore_state_status", "cutrun_nfcore_stepper_ui", "cutrun_nfcore_app_status", "cutrun_nfcore_stage_detail")
definitions <- parse("app.R")
for (expr in definitions) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
      as.character(expr[[2]]) %in% helpers) eval(expr, app)
}

workspace <- tempfile("codespring_log_navigation_")
dir.create(file.path(workspace, "log"), recursive = TRUE)
log_file <- function(name, lines) {
  path <- file.path(workspace, "log", name)
  writeLines(lines, path)
  path
}

fastqc <- log_file("output_fastqc_control_1.txt", c("FastQC started", "FastQC complete"))
counts <- log_file("output_featurecounts_control_1.txt", c("Counting started", "Counting complete"))
submission <- log_file("submit_featurecounts_control_1.txt", "Submitted batch job 102")
older_attempt <- log_file("submit_featurecounts_previous.txt", "Submitted batch job 99")
untracked <- log_file("error_gseapy_pathways.txt", "GSEA error")

project <- list(id = "rna/navigation", data_dir = file.path(workspace, "data"))
job_rows <- data.frame(step = c("featureCounts", "FastQC", "featureCounts"), sample = "control_1",
  job_id = c("99", "101", "102"), stdout = c(counts, fastqc, counts), stderr = "",
  submit_log = c(older_attempt, "", submission))
app$job_history <- function(project) if (identical(project$id, "rna/navigation")) job_rows else data.frame()
app$safe_read_table <- function(path) data.frame(sample = "control_1")
app$is_atac_project <- app$is_chip_project <- app$is_nfcore_cutrun_project <- function(project) FALSE
app$PROGRESS_REFRESH_MS <- 20000L

entries <- app$log_entries(project)
stopifnot(identical(entries$job_id[entries$path == counts], "102"),
  identical(entries$path[entries$tool == "GSEA"], untracked),
  identical(app$filter_log_entries(entries, "featureCounts", "102")$path, c(counts, submission)),
  identical(app$filter_log_entries(entries, "featureCounts", "99")$path, older_attempt),
  NROW(app$filter_log_entries(entries, "FastQC", "102")) == 0L,
  any(grepl("control_1 · Output · Job 102", names(app$log_file_choices(entries)), fixed = TRUE)))
button <- as.character(app$view_logs_button("featureCounts", "102"))
stopifnot(grepl('data-csl-log-step="featureCounts"', button, fixed = TRUE),
  grepl('data-csl-log-job="102"', button, fixed = TRUE))

# Use the production log observers with a fixture project and job history.
server_def <- Filter(function(expr) is.call(expr) && identical(expr[[1]], as.name("<-")) &&
  identical(expr[[2]], as.name("server")), definitions)[[1L]][[3L]]
statements <- as.list(server_def[[3L]])[-1L]
first <- which(vapply(statements, function(expr) is.call(expr) && length(expr) >= 3L &&
  identical(expr[[2]], as.name("log_filter")), logical(1)))
last <- which(vapply(statements, function(expr) is.call(expr) && length(expr) >= 3L &&
  identical(expr[[2]], quote(output$selected_log_text)), logical(1)))
server_body <- as.call(c(list(quote(`{`), quote(current_project <- reactive({
  if (identical(input$test_project, "other")) list(id = "rna/other", data_dir = other_dir) else project
})), quote(existing_project_selected <- reactive(TRUE))), statements[first:last]))
server <- eval(as.call(list(quote(`function`), formals(function(input, output, session) NULL), server_body)), app)
app$project <- project
app$other_dir <- file.path(workspace, "other", "data")

testServer(server, {
  session$setInputs(web_main_tabs = "Logs", selected_log_file = fastqc)
  stopifnot(identical(selected_log_path(), fastqc))

  session$setInputs(view_submission_logs = list(step = "featureCounts", jobId = "102"))
  stopifnot(identical(active_log_filter()$step, "featureCounts"),
    identical(unname(filtered_log_choices()), c(counts, submission)),
    identical(selected_log_path(), counts), grepl("Counting complete", output$selected_log_text, fixed = TRUE))
  session$setInputs(log_find = "started")
  stopifnot(identical(output$selected_log_text, "Counting started"))

  session$setInputs(view_submission_logs = list(step = "featureCounts", jobId = "999"))
  stopifnot(length(filtered_log_choices()) == 0L,
    grepl("No log has been written for this job yet.", output$log_viewer_ui$html, fixed = TRUE))
  session$setInputs(clear_log_job = 1)
  stopifnot(identical(unname(filtered_log_choices()), c(counts, submission, older_attempt)))

  session$setInputs(log_tool_filter = "FastQC")
  stopifnot(identical(selected_log_path(), fastqc))
  session$setInputs(test_project = "other")
  stopifnot(length(filtered_log_choices()) == 0L, identical(active_log_filter()$step, "All"))
})
other_stdout <- log_file("output_featurecounts_treated_1.txt", "Count job started")
other_stderr <- log_file("error_featurecounts_treated_1.txt", "Count job failed")
legacy <- log_file("output_featurecounts_treated_10.txt", "Legacy sample log")
job_rows <- rbind(job_rows,
  data.frame(step = "featureCounts", sample = "treated_1", job_id = "103",
    stdout = other_stdout, stderr = other_stderr, submit_log = ""))
app$DT_AVAILABLE <- FALSE
app$step_order <- function(step) match(step, c("FastQC", "featureCounts"))
progress <- data.frame(sample = c("control_1", "treated_1", "treated_10", "untouched"),
  step = "featureCounts", job_id = c("102", "103", "", ""),
  status = c("Completed", "Likely failed", "Completed", "Not started"),
  output_bytes = 0L, target = "", note = "")
progress$display_status <- progress$status
matrix_html <- as.character(app$sample_progress_matrix_ui(progress))
compact <- app$sample_progress_detail_table(progress)
stopifnot(grepl('data-csl-log-sample="treated_1"', matrix_html, fixed = TRUE),
  grepl('data-csl-log-job="103"', matrix_html, fixed = TRUE),
  !grepl('data-csl-log-sample="untouched"', matrix_html, fixed = TRUE),
  grepl('data-csl-log-sample="treated_10"', compact$Status[compact$Sample == "treated_10"], fixed = TRUE))

testServer(server, {
  session$setInputs(web_main_tabs = "Logs", selected_log_file = counts)
  session$setInputs(view_submission_logs = list(step = "featureCounts", jobId = "103",
    sample = "treated_1", status = "Likely failed"))
  stopifnot(identical(selected_log_path(), other_stderr),
    setequal(unname(filtered_log_choices()), c(other_stdout, other_stderr)))
  session$setInputs(view_submission_logs = list(step = "featureCounts", sample = "treated_10"))
  stopifnot(identical(unname(filtered_log_choices()), legacy))
  session$setInputs(view_submission_logs = list(step = "featureCounts", jobId = "103", sample = "control_1"))
  stopifnot(length(filtered_log_choices()) == 0L)
})
# Some tools (including successful DiffBind) write progress to stderr while
# stdout exists but stays empty. Open the useful stream even from a step badge.
empty_output <- log_file("output_cutrun_diffbind_example.txt", character())
bulk_stderr <- log_file("error_cutrun_diffbind_example.txt", "Counting and fitting completed")
bulk_receipt <- log_file("submit_cutrun_diffbind_example.txt", "Submitted batch job 188")
job_rows <- rbind(job_rows, data.frame(step = "Differential Peaks", sample = "contrast", job_id = "188",
  stdout = empty_output, stderr = bulk_stderr, submit_log = bulk_receipt))
testServer(server, {
  session$setInputs(web_main_tabs = "Logs")
  session$setInputs(view_submission_logs = list(step = "Differential Peaks"))
  stopifnot(identical(selected_log_path(), bulk_stderr), grepl("Counting and fitting completed", output$selected_log_text),
    length(filtered_log_choices()) == 3L)
})
app$SAMPLE_PROGRESS_NICE_LIMIT <- 20L
progress$slurm_state <- ""
step_html <- as.character(app$sample_progress_step_ui(progress, "featureCounts"))
step_table <- app$sample_progress_step_table(progress, "featureCounts")
stopifnot(grepl('data-csl-log-sample="treated_1"', step_html, fixed = TRUE),
  grepl('data-csl-log-job="103"', step_table$Status[step_table$Sample == "treated_1"], fixed = TRUE),
  grepl('data-csl-log-step="FastQC"', as.character(app$status_pill("Completed", "FastQC")), fixed = TRUE))

# The elapsed value belongs to the scheduler snapshot, even if a user opens a
# panel later. Only running and completing jobs advance between snapshots.
timed <- progress[rep(1L, 5L), , drop = FALSE]
timed$sample <- letters[1:5]
timed$slurm_state <- c("RUNNING", "COMPLETING", "PENDING", "SUSPENDED", "COMPLETED")
timed$status <- timed$display_status <- c("Running", "Running", "Waiting", "Waiting", "Completed")
timed$time_running <- c("04:11", "1-00:00:01", "00:00", "01:22", "23:59:59")
timed$elapsed_captured <- as.numeric(Sys.time()) - 7
timed$elapsed_captured <- as.integer(timed$elapsed_captured)
for (view in list(app$sample_progress_step_table(timed, "featureCounts"), app$sample_progress_detail_table(timed))) {
  clock <- view[["Time running"]]
  stopifnot(identical(unname(grepl('class="elapsed-live"', clock, fixed = TRUE)), c(TRUE, TRUE, FALSE, FALSE, FALSE)),
    grepl('data-base="251"', clock[[1L]], fixed = TRUE),
    grepl('data-base="86401"', clock[[2L]], fixed = TRUE),
    all(grepl(sprintf('data-captured="%d"', timed$elapsed_captured[1L]), clock[1:2], fixed = TRUE)),
    identical(clock[5L], "23:59:59"))
}
timed_html <- as.character(app$sample_progress_step_ui(timed, "featureCounts"))
stopifnot(length(regmatches(timed_html, gregexpr('<span class="elapsed-live"', timed_html, fixed = TRUE))[[1L]]) == 2L)
testServer(server, {
  session$setInputs(web_main_tabs = "Logs")
  session$setInputs(view_submission_logs = list(step = "featureCounts", jobId = "103", sample = "treated_1"))
  stopifnot(grepl('selected>treated_1', output$log_sample_ui$html, fixed = TRUE))
  session$setInputs(log_sample_filter = "treated_10")
  stopifnot(identical(active_log_filter()$job_id, ""), identical(unname(filtered_log_choices()), legacy))
  session$setInputs(log_tool_filter = "FastQC")
  stopifnot(identical(active_log_filter()$sample, ""), identical(unname(filtered_log_choices()), fastqc),
    identical(unname(log_sample_choices()), "control_1"))
  session$setInputs(log_sample_filter = "")
  stopifnot(identical(unname(filtered_log_choices()), fastqc))
  session$setInputs(test_project = "other")
  stopifnot(identical(active_log_filter()$sample, ""), length(filtered_log_choices()) == 0L)
})
cutadapt_log <- log_file("output_cutadapt_control_1.txt", "Trimming complete")
rsem_matrix <- log_file("output_rsem_matrix_build.txt", "Matrix complete")
job_rows <- rbind(job_rows,
  data.frame(step = c("cutadapt", "RSEM"), sample = c("control_1", "matrix_build"),
    job_id = c("104", "105"), stdout = c(cutadapt_log, rsem_matrix), stderr = "", submit_log = ""))
testServer(server, {
  session$setInputs(web_main_tabs = "Logs")
  stopifnot("matrix_build" %in% unname(log_sample_choices()))
  session$setInputs(view_submission_logs = list(step = "Cutadapt"))
  stopifnot(identical(unname(log_sample_choices()), "control_1"),
    identical(unname(filtered_log_choices()), cutadapt_log),
    !grepl("matrix_build", output$log_sample_ui$html, fixed = TRUE))
  session$setInputs(log_sample_filter = "control_1")
  session$setInputs(log_tool_filter = "FastQC")
  stopifnot(identical(active_log_filter()$sample, "control_1"))
  session$setInputs(log_tool_filter = "RSEM")
  stopifnot(identical(active_log_filter()$sample, ""),
    identical(unname(log_sample_choices()), "matrix_build"))
  session$setInputs(log_tool_filter = "All")
  stopifnot(all(c("control_1", "matrix_build") %in% unname(log_sample_choices())))
  session$setInputs(view_submission_logs = list(step = "Cutadapt", sample = "pending_sample", jobId = "106"))
  stopifnot("pending_sample" %in% unname(log_sample_choices()), length(filtered_log_choices()) == 0L)
})
cutrun <- list(id = "cutrun/example", data_dir = file.path(workspace, "cutrun", "data"))
paths <- app$cutrun_nfcore_progress_paths(cutrun)
dir.create(paths$log_dir, recursive = TRUE)
samples <- c("Sample1", "Sample10")
app$project_design_df <- function(project) data.frame(sample = samples, filename = "")
dir.create(dirname(paths$samplesheet), recursive = TRUE, showWarnings = FALSE)
write.csv(data.frame(group = "group", replicate = c(1L, 10L),
  fastq_1 = file.path("/samples/Sample1", paste0(samples, "_R1.fastq.gz"))),
  paths$samplesheet, row.names = FALSE)
expected_aliases <- list(Sample1 = c("Sample1", "group_R1"), Sample10 = c("Sample10", "group_R10"))
stopifnot(identical(app$cutrun_nfcore_sample_aliases(cutrun), expected_aliases))
write.table(data.frame(sample = samples, nfcore_group = "group", replicate = c(1L, 10L)),
  paths$sample_mapping, sep = "\t", row.names = FALSE, quote = FALSE)
stopifnot(identical(app$cutrun_nfcore_sample_aliases(cutrun), expected_aliases))
# Imported projects can change sample labels while retaining instrument FASTQ names.
if (file.exists(paths$sample_mapping)) unlink(paths$sample_mapping)
old_design <- app$project_design_df
app$project_design_df <- function(project) data.frame(sample = c("Donor_A", "Donor_B"),
  filename = c("instrument_01_R1.fastq.gz,instrument_01_R2.fastq.gz;instrument_02_R1.fastq.gz,instrument_02_R2.fastq.gz",
               "instrument_03_R1.fastq.gz,instrument_03_R2.fastq.gz"))
write.csv(data.frame(group = c("broad", "broad", "control"), replicate = c(1L, 1L, 2L),
  fastq_1 = paste0("/reads/instrument_0", 1:3, "_R1.fastq.gz"),
  fastq_2 = paste0("/reads/instrument_0", 1:3, "_R2.fastq.gz")), paths$samplesheet, row.names = FALSE)
stopifnot(identical(app$cutrun_nfcore_sample_aliases(cutrun),
  list(Donor_A = c("Donor_A", "broad_R1"), Donor_B = c("Donor_B", "control_R2"))))
app$project_design_df <- function(project) data.frame(sample = c("Donor_A", "Donor_B"), filename = "instrument_01_R1.fastq.gz")
stopifnot(identical(app$cutrun_nfcore_sample_aliases(cutrun), list(Donor_A = "Donor_A", Donor_B = "Donor_B")))
app$project_design_df <- old_design
write.table(data.frame(sample = samples, nfcore_group = "group", replicate = c(1L, 10L)),
  paths$sample_mapping, sep = "\t", row.names = FALSE, quote = FALSE)
app$cutrun_nfcore_display_status <- function(...) list(state = "COMPLETED")
process <- c("BOWTIE2_TARGET_ALIGN (group_R1)", "BOWTIE2_TARGET_ALIGN (group_R10)",
  "PRESEQ (group_R1)", "MULTIQC (1)")
hashes <- c("ac/100001", "ac/100002", "da/000003", "db/abcd01")
trace <- data.frame(hash = hashes, native_id = 101:104, name = paste0("CUTANDRUN:", process),
  status = c("COMPLETED", "COMPLETED", "FAILED", "COMPLETED"), check.names = FALSE)
write_trace <- function(rows) write.table(rows, paths$trace, sep = "\t", row.names = FALSE, quote = FALSE)
write_trace(trace)
dirs <- file.path(paths$internal_dir, "work", paste0(hashes, "f001"))
for (i in seq_along(dirs)) {
  dir.create(dirs[i], recursive = TRUE)
  writeLines(process[i], file.path(dirs[i], ".command.log"))
}
logs <- app$cutrun_nfcore_task_logs(cutrun)
step <- "nf-core/cutandrun · Alignment"
stopifnot(NROW(logs) == 4L, identical(app$canonical_log_tool(step), step),
  identical(app$filter_log_entries(logs, step, sample = "Sample1")$path, file.path(dirs[1], ".command.log")),
  identical(app$filter_log_entries(logs, step, sample = "Sample10")$job_id, "102"),
  identical(logs$scope[logs$job_id == "104"], "Workflow"))
snapshot <- app$cutrun_nfcore_progress_snapshot(cutrun)
stage <- snapshot$stages[snapshot$stages$stage == "Preprocessing", ]
status <- as.character(app$cutrun_nfcore_sample_progress_ui(snapshot))
stopifnot(snapshot$failed_tasks == 0L, stage$failed == 0L, stage$ignored == 1L,
  identical(snapshot$current_stage, ""),
  grepl("1 ignored", as.character(app$cutrun_nfcore_progress_overview_ui(snapshot)), fixed = TRUE),
  grepl('data-csl-log-step="nf-core/cutandrun · Alignment"', status, fixed = TRUE),
  grepl('data-csl-log-sample="Sample10"', status, fixed = TRUE))
# Both nf-core progress views share a single trace/scheduler snapshot; the
# imported differential example can show completed downstream work on its own.
progress_parts <- Filter(function(expr) {
  is.call(expr) && length(expr) >= 3L && any(vapply(list(as.name("cutrun_progress_snapshot"),
    quote(output$pipeline_stepper), quote(output$sample_progress_matrix_ui)),
    function(target) identical(expr[[2]], target), logical(1)))
}, statements)
stopifnot(length(progress_parts) == 3L)
app$current_project <- function() cutrun
app$existing_project_selected <- app$is_nfcore_cutrun_project <- function(...) TRUE
app$progress_refresh <- reactiveVal(0L)
app$progress_status <- function() data.frame(step = c("nf-core/cutandrun", "Peak-Calling Summary",
  "Differential Peaks", "Differential Peak Summary"), status = c("Not started", rep("Complete", 3L)))
app$snapshot_calls <- 0L
app$cutrun_nfcore_progress_snapshot <- function(...) {
  app$snapshot_calls <- app$snapshot_calls + 1L
  snapshot
}
progress_server <- eval(as.call(list(quote(`function`), formals(function(input, output, session) NULL),
  as.call(c(list(quote(`{`)), progress_parts)))), app)
testServer(progress_server, {
  overview <- output$pipeline_stepper$html
  stopifnot(grepl('data-csl-log-step="nf-core/cutandrun"', overview, fixed = TRUE),
    grepl('data-csl-log-step="nf-core/cutandrun · Alignment"', overview, fixed = TRUE),
    grepl('data-csl-log-step="Differential Peaks"', overview, fixed = TRUE),
    grepl('data-csl-log-step="Peak Calling Summary"', overview, fixed = TRUE),
    grepl('data-csl-log-step="Differential Peak Summary"', overview, fixed = TRUE),
    grepl('data-csl-log-sample="Sample10"', output$sample_progress_matrix_ui$html, fixed = TRUE),
    app$snapshot_calls == 1L)
  app$progress_refresh(1L)
  session$flushReact()
  stopifnot(app$snapshot_calls == 2L)
})
# A failed stage can include successful setup tasks for the same sample.
# A click should choose the failed attempt while retaining the other task logs.
failed_task <- trace[1L, , drop = FALSE]
failed_task$hash <- "ad/df0003"
failed_task$native_id <- 109L
failed_task$status <- "FAILED"
failed_task$name <- "CUTANDRUN:BOWTIE2_TARGET_ALIGN_SECOND (group_R1)"
failed_dir <- file.path(paths$internal_dir, "work", paste0(failed_task$hash, "ab12"))
dir.create(failed_dir, recursive = TRUE)
writeLines("expected failing task output", file.path(failed_dir, ".command.log"))
write_trace(rbind(trace, failed_task))
failed_catalog <- app$cutrun_nfcore_task_logs(cutrun)
stopifnot(identical(failed_catalog$log_type[failed_catalog$job_id == "109"], "task_failure"),
  grepl("failed attempt", failed_catalog$label[failed_catalog$job_id == "109"], fixed = TRUE))
original_entries <- app$log_entries
app$log_entries <- function(...) failed_catalog
testServer(server, {
  session$setInputs(web_main_tabs = "Logs")
  session$setInputs(selected_log_file = file.path(dirs[1L], ".command.log"))
  session$setInputs(view_submission_logs = list(step = step, sample = "Sample1", status = "Failed"))
  stopifnot(identical(selected_log_path(), file.path(failed_dir, ".command.log")),
    grepl("expected failing task output", output$selected_log_text))
  session$setInputs(selected_log_file = file.path(dirs[1L], ".command.log"))
  stopifnot(identical(selected_log_path(), file.path(dirs[1L], ".command.log")))
})
# A completed trace can outlive its work directory, while controller logs remain.
app$log_entries <- function(...) failed_catalog[0, , drop = FALSE]
testServer(server, {
  session$setInputs(web_main_tabs = "Logs")
  session$setInputs(view_submission_logs = list(step = step, sample = "Sample1", status = "Complete"))
  stopifnot(!length(filtered_log_choices()),
    grepl("Nextflow work directory", output$log_viewer_ui$html, fixed = TRUE),
    grepl('data-csl-log-step="nf-core/cutandrun"', output$log_viewer_ui$html, fixed = TRUE))
})
app$log_entries <- original_entries
# Ignore ambiguous abbreviated hashes, removed working files and invalid paths.
dir.create(paste0(dirs[1], "b"))
unlink(file.path(dirs[2], ".command.log"))
trace$hash[3] <- "../data"
write_trace(trace)
stopifnot(identical(app$cutrun_nfcore_task_logs(cutrun)$job_id, "104"))
unlink(workspace, recursive = TRUE)
cat("Scoped project log navigation passed.\n")
