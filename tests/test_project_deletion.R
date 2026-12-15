helpers <- c("%||%", "project_config_roots", "is_managed_project_config", "delete_projects",
             "project_result_dir", "project_result_dir_is_safe", "other_project_uses_results", "delete_project_results",
             "cancel_active_project_jobs", "cancel_slurm_jobs")
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% helpers) eval(expr)
}

root <- tempfile("project-deletion-")
PROJECT_CONFIG_ROOT <- file.path(root, "configs")
DEFAULT_RESULTS_ROOT <- file.path(root, "results")
dir.create(PROJECT_CONFIG_ROOT, recursive = TRUE)
Sys.which <- function(command) "/test/scancel"
system2 <- function(...) structure("Cancellation denied by scheduler", status = 1L)
job_history <- function(project) data.frame(step = "STAR", job_id = "123", slurm_state = "RUNNING")
active_slurm_states <- function() "RUNNING"
active_squeue_project_jobs <- function(project) data.frame()
save_job <- function(...) stop("Failed cancellation must not be recorded as successful")
message <- cancel_active_project_jobs(list(name = "demo", label = "Demo"))
stopifnot(startsWith(message, "ERROR"), grepl("Cancellation denied by scheduler", message, fixed = TRUE))

config <- function(name, external = FALSE) {
  project <- list(id = paste0("rna/", name), name = name, label = name, source_config = file.path(PROJECT_CONFIG_ROOT, paste0(name, ".py")),
    results_root = DEFAULT_RESULTS_ROOT, data_dir = file.path(DEFAULT_RESULTS_ROOT, name, "data"),
    external_results = external)
  dir.create(project$data_dir, recursive = TRUE)
  writeLines("test project", project$source_config)
  project
}
jobs_cancelled <- character()
cancel_active_project_jobs <- function(project) {
  jobs_cancelled <<- c(jobs_cancelled, project$name)
  if (project$name == "busy") "ERROR: scheduler rejected cancellation" else paste("No active jobs for", project$name)
}
prune_project_job_history <- function(project) 0L
keep_data <- config("keep_data")
remove_data <- config("remove_data")
busy <- config("busy")
imported <- config("imported", external = TRUE)
discover_projects <- function() list(keep_data, remove_data, busy, imported)
ticks <- character()
track_progress <- function(index, project) ticks <<- c(ticks, paste(index, project$name))

status <- delete_projects(list(keep_data), on_progress = track_progress)
stopifnot(attr(status, "removed") == 1L, !file.exists(keep_data$source_config), dir.exists(keep_data$data_dir))
status <- delete_projects(list(busy, imported, remove_data), delete_data = TRUE, on_progress = track_progress)
stopifnot(attr(status, "removed") == 1L, attr(status, "requested") == 3L,
  identical(ticks, c("1 keep_data", "1 busy", "2 imported", "3 remove_data")),
  identical(jobs_cancelled, c("keep_data", "busy", "remove_data")),
  file.exists(busy$source_config), dir.exists(busy$data_dir),
  file.exists(imported$source_config), dir.exists(imported$data_dir),
  !file.exists(remove_data$source_config), !dir.exists(remove_data$data_dir))
unlink(root, recursive = TRUE)
cat("Project deletion progress and partial failure checks passed.\n")
