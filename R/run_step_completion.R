# A watch covers precisely the jobs accepted for this click, including any
# matrix-building follow-up. Dependencies belong to earlier pipeline steps.
run_step_job_ids <- function(message) {
  lines <- trimws(unlist(strsplit(as.character(message), "\n", fixed = TRUE), use.names = FALSE))
  if (anyNA(lines) || any(grepl("^ERROR\\b", lines, ignore.case = TRUE))) return(character())
  receipt <- attr(message, "receipt", exact = TRUE)
  if (!is.null(receipt)) {
    ids <- as.character(receipt$jobs$job_id)
    if (anyNA(ids) || any(!grepl("^[0-9]+$", ids))) return(character())
    return(unique(ids))
  }
  pattern <- "^(Job ID:|job_id:|Submitted batch job)[[:space:]]+([0-9]+)$"
  unique(sub(pattern, "\\2", grep(pattern, lines, value = TRUE)))
}

run_step_completion <- function(step, job_ids, jobs, status) {
  if (!length(job_ids) || !all(c("job_id", "slurm_state") %in% names(jobs))) return("pending")
  watched <- jobs[jobs$job_id %in% job_ids, , drop = FALSE]
  states <- toupper(trimws(as.character(watched$slurm_state)))
  # Slurm can append + or cancellation details such as "CANCELLED by 123".
  states <- sub("[+[:space:]].*$", "", states)
  failures <- c("BOOT_FAIL", "CANCELLED", "DEADLINE", "FAILED", "NODE_FAIL", "OUT_OF_MEMORY",
                "OOM", "PREEMPTED", "REVOKED", "SPECIAL_EXIT", "TIMEOUT")
  if (any(states %in% failures)) return("failed")
  if (!all(job_ids %in% watched$job_id) || anyNA(states) || !all(states == "COMPLETED")) return("pending")
  # Completion also requires the step's outputs and all required samples.
  if (!all(c("step", "status") %in% names(status))) return("pending")
  value <- as.character(status$status[match(step, status$step)])
  if (value %in% c("Cancelled", "Likely failed", "Likely failed, Deleted", "Cancelled, Deleted", "Completed, Deleted")) return("failed")
  if (identical(value, "Complete")) "complete" else "pending"
}
