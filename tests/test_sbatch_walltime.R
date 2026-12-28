# Reproduce Slurm wall-time rejections and verify that only rejected jobs are retried.
app <- new.env(parent = globalenv())
helpers <- c("%||%", "clean_name", "parse_sbatch_job_id", "submit_screen_message", "submit_sbatch",
             "elapsed_to_seconds", "file_size_for", "scrna_path_input_bytes", "scrna_stage_input_bytes",
             "scrna_resource_tier", "scrna_stage_resource_options", "scrna_cellranger_resource_options",
             "scrna_object_query_resource_options")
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

run <- function(mode, script = long_script, options = character(), automatic_time = FALSE) {
  Sys.setenv(MOCK_SBATCH_MODE = mode)
  writeLines(character(), calls)
  app$records <- 0L
  message <- suppressWarnings(app$submit_sbatch(project, "Cutadapt", script, c("sample read", "adapter"),
    "cutadapt", sample = "treated_2", sbatch_options = options, quote_argv = TRUE, automatic_time = automatic_time))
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

stages <- c("inspect", "qc", "pca_preview", "preprocess", "cluster", "annotate", "score", "differential", "pathway")
dir.create(file.path(root, "checkpoints"))
dir.create(file.path(root, "objects"))
for (engine in c("seurat", "scanpy")) {
  for (stage in stages) {
    options <- app$scrna_stage_resource_options(stage, 30 * 1024^2, engine)
    expected <- if (stage == "inspect") "--time=01:00:00" else "--time=04:00:00"
    stopifnot(identical(grep("^--time=", options, value = TRUE), expected))
  }
  suffix <- if (engine == "scanpy") "scanpy.h5ad" else "seurat.rds"
  qc <- file.path(root, "checkpoints", paste0("02_qc_", suffix))
  clustered <- file.path(root, "checkpoints", paste0("04_clustered_", suffix))
  processed <- file.path(root, "objects", paste0("processed_", suffix))
  writeBin(raw(11), qc)
  writeBin(raw(12), clustered)
  size <- function(stage) app$scrna_stage_input_bytes(stage, engine, data.frame(), root)
  stopifnot(size("pca_preview") == 11, size("score") == 12)
  writeBin(raw(13), processed)
  stopifnot(size("score") == 13)
  Sys.setFileTime(processed, Sys.time() - 60)
  stopifnot(size("score") == 12)
}

check_retry <- function(options, accepted_time, attempts) {
  result <- run(accepted_time, options = options, automatic_time = TRUE)
  stopifnot(length(result$commands) == attempts, app$manifest$job_id == "31415",
    grepl(paste("Adjusted time limit:", accepted_time), result$message, fixed = TRUE),
    all(lengths(regmatches(result$commands, gregexpr("--time=", result$commands, fixed = TRUE))) == 1L),
    identical(grep("^--time=", app$manifest$cmd, value = TRUE), paste0("--time=", accepted_time)),
    all(options[!startsWith(options, "--time=")] %in% app$manifest$cmd),
    all(c("sample read", "adapter") %in% app$manifest$cmd))
}
inspect <- app$scrna_stage_resource_options("inspect", 0, "seurat")
cluster <- app$scrna_stage_resource_options("cluster", 10 * 1024^3, "scanpy")
check_retry(inspect, "00:30:00", 2L)
check_retry(cluster, "12:00:00", 3L)
check_retry(app$scrna_cellranger_resource_options(character()), "12:00:00", 3L)
check_retry(app$scrna_object_query_resource_options(short_script), "02:00:00", 2L)
check_retry("--time=02:00:00", "01:00:00", 2L)
stopifnot(length(run("immediate", options = cluster, automatic_time = TRUE)$commands) == 1L,
          length(run("other_error", options = cluster, automatic_time = TRUE)$commands) == 1L,
          length(run("12:00:00", options = cluster)$commands) == 1L)
rejected <- run("00:30:00", options = cluster, automatic_time = TRUE)
stopifnot(!nzchar(app$manifest$job_id), length(rejected$commands) == 5L,
          grepl("04:00:00. No job was queued", rejected$message, fixed = TRUE),
          any(grepl("QOSMaxWallDurationPerJobLimit", rejected$log, fixed = TRUE)))
cat("scRNA stage sizing, checkpoint selection and bounded automatic time retries passed.\n")
