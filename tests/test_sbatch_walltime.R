# Reproduce Slurm wall-time rejections and verify that only rejected jobs are retried.
app <- new.env(parent = globalenv())
helpers <- c("%||%", "clean_name", "parse_sbatch_job_id", "submit_screen_message", "submit_sbatch")
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% helpers)
    eval(expr, app)
}

root <- tempfile("sbatch_walltime_")
dir.create(root)
on.exit(unlink(root, recursive = TRUE), add = TRUE)
bin <- file.path(root, "bin")
dir.create(bin)
mock <- file.path(bin, "sbatch")
writeLines(c("#!/bin/bash", 'printf "%s\\n" "$*" >> "$MOCK_SBATCH_CALLS"',
  'limit=""', 'for arg in "$@"; do case "$arg" in --time=*) limit="${arg#--time=}";; esac; done',
  'if [[ "$MOCK_SBATCH_MODE" = immediate || "$limit" = "$MOCK_SBATCH_MODE" ]]; then',
  '  echo "Submitted batch job 31415"; exit 0', 'fi',
  'if [[ "$MOCK_SBATCH_MODE" = other_error ]]; then echo "sbatch: error: Invalid account" >&2; exit 1; fi',
  'echo "sbatch: error: QOSMaxWallDurationPerJobLimit" >&2; exit 1'), mock)
Sys.chmod(mock, "0755")
calls <- file.path(root, "calls.txt")
Sys.setenv(PATH = paste(bin, Sys.getenv("PATH"), sep = .Platform$path.sep), MOCK_SBATCH_CALLS = calls)
long_script <- file.path(root, "long.sh")
short_script <- file.path(root, "short.sh")
writeLines(c("#!/bin/bash", "#SBATCH --time=2-00:00:00", "true"), long_script)
writeLines(c("#!/bin/bash", "#SBATCH --time=12:00:00", "true"), short_script)

project <- list(name = "example", data_dir = file.path(root, "project", "data"))
app$job_name_for <- function(...) "example"
app$rna_workdir <- function(...) root
app$append_run_manifest <- function(project, step, sample, cmd, target, input_mode, reference, job_id) {
  app$manifest <- list(cmd = cmd, job_id = job_id)
  "manifest.tsv"
}
app$save_job <- function(...) app$records <- app$records + 1L

run <- function(mode, script = long_script, options = character()) {
  Sys.setenv(MOCK_SBATCH_MODE = mode)
  writeLines(character(), calls)
  app$records <- 0L
  message <- suppressWarnings(app$submit_sbatch(project, "Cutadapt", script, c("sample read", "adapter"),
    "cutadapt", sample = "treated_2", sbatch_options = options, quote_argv = TRUE))
  log <- readLines(file.path(dirname(project$data_dir), "log", "submit_cutadapt_treated_2.txt"))
  stopifnot(app$records == 1L, any(startsWith(log, "command:")), any(grepl("sbatch response:", log, fixed = TRUE)))
  list(message = message, commands = readLines(calls), log = log)
}

accepted <- run("24:00:00")
stopifnot(length(accepted$commands) == 2L, grepl("--time=24:00:00", accepted$commands[2], fixed = TRUE),
  grepl("Job ID: 31415", accepted$message, fixed = TRUE), app$manifest$job_id == "31415",
  "--time=24:00:00" %in% app$manifest$cmd, any(grepl("QOSMaxWallDurationPerJobLimit", accepted$log)))
shorter <- run("12:00:00")
stopifnot(length(shorter$commands) == 3L, grepl("--time=12:00:00", shorter$commands[3], fixed = TRUE))
stopifnot(length(run("immediate")$commands) == 1L,
  length(run("other_error")$commands) == 1L,
  length(run("12:00:00", short_script)$commands) == 1L,
  length(run("12:00:00", options = "--time=48:00:00")$commands) == 1L)
cat("Slurm wall-time retry, explicit time preservation, job recording and submit logs passed.\n")
