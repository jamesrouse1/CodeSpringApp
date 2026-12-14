library(shiny)

app <- new.env(parent = globalenv())
helpers <- c("%||%", "first_scalar_string", "selected_choice", "pretty_tool_name",
  "canonical_log_tool", "log_label_from_path", "log_scope_from_job", "parse_log_filename",
  "log_entries", "filter_log_entries", "log_file_choices", "view_logs_button",
  "read_log_excerpt", "file_size_for", "status_class", "sample_progress_status_ui",
  "sample_progress_matrix_ui", "sample_progress_detail_table", "status_pill", "status_css_key", "status_label", "sample_progress_step_table", "sample_progress_step_ui",
  "sample_elapsed_html", "elapsed_to_seconds", "format_elapsed_seconds")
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
unlink(workspace, recursive = TRUE)
cat("Scoped project log navigation passed.\n")
