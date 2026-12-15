source("R/run_step_completion.R")
submitted <- "Submitted Cutadapt - a\nJob ID: 501\nAfter jobs: 400, 401\nLogs are available in the Logs tab."
second <- "Submitted Cutadapt - b\nJob ID: 502\nLogs are available in the Logs tab."
stopifnot(identical(run_step_job_ids(paste(submitted, second, sep = "\n")), c("501", "502")),
  identical(run_step_job_ids("Submitted batch job 502"), "502"),
  !length(run_step_job_ids(paste(submitted, "ERROR: sbatch rejected sample b", sep = "\n"))),
  !length(run_step_job_ids("No jobs to submit; prior Job ID: 501")))
receipt <- structure(submitted, receipt = list(jobs = data.frame(job_id = c("501", "502"), followup = c(FALSE, TRUE))))
stopifnot(identical(run_step_job_ids(receipt), c("501", "502")))
attr(receipt, "receipt")$jobs$job_id[2] <- ""
stopifnot(!length(run_step_job_ids(receipt)))
ids <- c("501", "502")
check <- function(states, badge, job_ids = ids) {
  jobs <- data.frame(job_id = job_ids, slurm_state = states)
  run_step_completion("Cutadapt", ids, jobs, data.frame(step = "Cutadapt", status = badge))
}
stopifnot(check(c("COMPLETED", "PENDING"), "Complete") == "pending",
  check(c("COMPLETED", "Finished or not in queue"), "Complete") == "pending",
  check("COMPLETED", "Complete", "501") == "pending",
  check(c("COMPLETED", "CANCELLED by 123"), "Complete") == "failed",
  check(c("FAILED+", "COMPLETED"), "Partial") == "failed",
  check(rep("COMPLETED", 2), "Partial") == "pending",
  check(rep("COMPLETED", 2), "Completed, Deleted") == "failed",
  check(rep("COMPLETED", 2), "Complete") == "complete")

# Mock both scheduler commands while exercising the production history cache.
e <- new.env(parent = globalenv())
helpers <- c("%||%", "extract_job_id", "extract_output_field", "job_history", "job_history_file_signature",
             "job_history_cache_key", "project_job_rows", "project_job_records", "active_slurm_states", "recent_submission")
for (x in parse("app.R")) {
  if (is.call(x) && identical(x[[1]], as.name("<-")) && is.symbol(x[[2]]) && as.character(x[[2]]) %in% helpers) eval(x, e)
}
e$JOBS_PATH <- tempfile(); e$JOB_HISTORY_CACHE <- new.env(); e$MAX_SLURM_JOB_IDS_PER_REFRESH <- 50L
e$SLURM_QUERY_TIMEOUT_SECONDS <- 1L; e$CURRENT_USER <- "test"
project <- list(name = "demo", id = "rna/demo", data_dir = "/demo/data", analysis = "RNA-seq")
records <- data.frame(project = "demo", analysis = "RNA-seq", step = "Cutadapt", output = paste("job_id:", ids))
write.table(records, e$JOBS_PATH, sep = "\t", row.names = FALSE)
e$queue_available <- TRUE; e$queue <- "502|RUNNING|00:30|test"; e$acct <- "501|COMPLETED|01:20|start|end|test"
e$Sys.which <- function(cmd) if (cmd == "squeue" && !e$queue_available) "" else cmd
e$system2 <- function(cmd, ...) if (cmd == "squeue") e$queue else e$acct
e$clock <- Sys.time()
e$Sys.time <- function() e$clock
states <- function() unname(e$job_history(project, force_refresh = TRUE)$slurm_state)
stopifnot(identical(states(), c("COMPLETED", "RUNNING")))
# An empty duration in a later poll must retain the original clock anchor.
captured <- as.numeric(e$clock)
e$clock <- e$clock + 20
e$queue <- "502|RUNNING||test"
refresh <- e$job_history(project, force_refresh = TRUE)
stopifnot(identical(refresh$slurm_state, c("COMPLETED", "RUNNING")),
  identical(refresh$elapsed, c("01:20", "00:30")), all(refresh$elapsed_captured == captured))
# If squeue is unavailable, sacct can resolve a previously running job directly.
e$queue_available <- FALSE; e$acct <- "502|COMPLETED|01:21|start|end|test"
final <- e$job_history(project, force_refresh = TRUE)
stopifnot(identical(final$slurm_state, rep("COMPLETED", 2)),
  identical(final$elapsed, c("01:20", "01:21")),
  identical(final$elapsed_captured, c(captured, as.numeric(e$clock))))
# An empty queue response while another job is pending also retains old results.
records <- rbind(records, data.frame(project = "demo", analysis = "RNA-seq", step = "Cutadapt", output = "job_id: 503"))
write.table(records, e$JOBS_PATH, sep = "\t", row.names = FALSE)
e$queue_available <- TRUE; e$queue <- character(); e$acct <- "503|FAILED|00:01|start|end|test"
stopifnot(identical(states(), c("COMPLETED", "COMPLETED", "FAILED")))
unlink(e$JOBS_PATH)
cat("Verified multi-job completion, stale-output and failure guards, and scheduler history caching.\n")

# Exercise the actual submission and refresh handlers together in a Shiny
# session; replace only external work such as scheduler polling and display.
library(shiny)
definitions <- parse("app.R")
assignment <- function(x, name) is.call(x) && identical(x[[1]], quote(`<-`)) && identical(x[[2]], as.name(name))
server_def <- Filter(function(x) assignment(x, "server"), definitions)[[1]][[3]]
server_statements <- as.list(body(eval(server_def)))[-1]
selected <- c("pending_step_runs", "run_submission", "advance_completed_steps", "submission_step")
handlers <- Filter(function(x) any(vapply(selected, function(name) assignment(x, name), logical(1))), server_statements)
stopifnot(length(handlers) == length(selected))
# Keep the test independent of the current user's saved projects.
project <- list(id = "rna/demo", analysis_key = "rna", analysis = "RNA-seq", external_results = FALSE)
setup <- quote({
  current_project <- reactive(project)
  job_history_state <- reactiveVal(data.frame())
  run_message <- progress_refresh <- function(...) NULL
  set_tool_message <- mark_submission_active <- finish_submit_refresh <- function(...) NULL
  with_action_progress <- function(message, expr, ...) force(expr)
  job_history <- function(project, ...) data.frame()
  pipeline_order <- function(project) rna_pipeline_order()
  carry_forward_job_elapsed <- function(jobs, ...) jobs
  session$userData$events <- list()
  session$userData$accepted <- list()
  session$sendCustomMessage <- function(type, message) {
    if (identical(type, "codespring-step-complete")) session$userData$events <- c(session$userData$events, list(message))
    if (identical(type, "codespring-step-submitted")) session$userData$accepted <- c(session$userData$accepted, list(message))
  }
})
for (x in definitions) {
  if (any(vapply(c("%||%", "active_slurm_states", "rna_pipeline_order", "tool_panel_id", "clean_name"), function(name) assignment(x, name), logical(1)))) eval(x)
}
server_body <- as.call(c(list(quote(`{`), setup), handlers))
server <- eval(as.call(list(as.name("function"), formals(function(input, output, session) NULL), server_body)))
testServer(server, {
  session$setInputs(project_id = project$id, web_main_tabs = "Run Pipeline")
  msg <- paste(submitted, second, sep = "\n")
  run_submission("Cutadapt", msg)
  stopifnot(length(pending_step_runs()) == 1L,
    identical(session$userData$accepted, list(list(project = project$id, step = "Cutadapt", sourceId = "tool_panel_cutadapt"))))
  status <- data.frame(step = "Cutadapt", status = "Complete")
  jobs <- data.frame(job_id = ids, slurm_state = c("COMPLETED", "RUNNING"))
  advance_completed_steps(project, jobs, status)
  stopifnot(length(session$userData$events) == 0L)
  jobs$slurm_state[] <- "COMPLETED"
  advance_completed_steps(project, jobs, status)
  advance_completed_steps(project, jobs, status)
  stopifnot(length(session$userData$events) == 1L, identical(session$userData$events[[1]]$step, "Cutadapt"),
    identical(session$userData$events[[1]]$project, project$id),
    identical(unlist(session$userData$events[[1]]$order), rna_pipeline_order()), length(pending_step_runs()) == 0L)
  run_submission("Cutadapt", structure(paste(submitted, "ERROR: sample b submission failed", sep = "\n"),
    receipt = list(jobs = data.frame(sample = c("a", "b"), job_id = c("501", "")))))
  advance_completed_steps(project, jobs, status)
  run_submission("Cutadapt", "ERROR: could not submit")
  stopifnot(length(session$userData$events) == 1L, length(session$userData$accepted) == 1L, length(pending_step_runs()) == 0L)
  run_submission("Cutadapt", msg)
  jobs$slurm_state[2] <- "FAILED"
  advance_completed_steps(project, jobs, status)
  stopifnot(length(session$userData$events) == 1L, length(session$userData$accepted) == 2L, length(pending_step_runs()) == 0L)

  # A rejected retry from an alias cannot redirect or cancel earlier work.
  run_submission("Bowtie2", "Job ID: 610", panel_label = "Post-alignment Repair")
  run_submission("Bowtie2", "ERROR: rejected retry")
  watch <- pending_step_runs()[["Bowtie2"]]
  stopifnot(identical(watch$source_id, "tool_panel_post_alignment_repair"), identical(watch$ids, "610"),
    length(session$userData$accepted) == 3L)
  # Both accepted runs must finish, with one handoff from the last accepted panel.
  run_submission("Bowtie2", "Job ID: 611")
  run_submission("Bowtie2", "ERROR: rejected retry", panel_label = "Post-alignment Repair")
  both <- data.frame(job_id = c("610", "611"), slurm_state = c("RUNNING", "COMPLETED"))
  ready <- data.frame(step = "Bowtie2", status = "Complete")
  advance_completed_steps(project, both, ready)
  stopifnot(length(session$userData$events) == 1L)
  both$slurm_state[] <- "COMPLETED"
  advance_completed_steps(project, both, ready)
  advance_completed_steps(project, both, ready)
  stopifnot(length(session$userData$events) == 2L, identical(session$userData$events[[2]]$sourceId, "tool_panel_bowtie2"),
    length(pending_step_runs()) == 0L)
})
cat("Verified submission-to-refresh navigation and one-shot delivery in a Shiny session.\n")
