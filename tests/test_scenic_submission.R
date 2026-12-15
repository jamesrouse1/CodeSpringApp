library(shiny)
# Use the production submitter, manifest writer, history writer and receipt parser.
# Only the scheduler and on-disk project/reference data are fixtures.
helpers <- c("%||%", "append_run_manifest", "save_job", "submit_sbatch", "submit_screen_message",
  "parse_sbatch_job_id", "clean_name", "job_name_for", "project_job_name_prefix", "analysis_key", "analysis_notebook_dir",
  "rna_workdir", "genome_species", "genome_reference_catalog", "genome_reference_key",
  "is_atac_project", "is_cutrun_project", "is_chip_project", "is_scrna_project", "gencode_label",
  "genome_resources", "fetchngs_job_is_terminal", "read_log_excerpt")
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% helpers) eval(expr)
}
source("R/scrna_advanced.R")
APP_ROOT <- getwd()
root <- tempfile("scenic project ")
dir.create(root)
root <- normalizePath(root)
CSL_ROOT <- root
JOBS_PATH <- file.path(root, "jobs.tsv")
p <- list(id = "scrna/test", name = "test", analysis = "scRNA-seq", analysis_key = "scrna",
          data_dir = file.path(root, "data"), genome = "auto")
scrna_output_dir <- function(project) file.path(project$data_dir, "scrna")
scrna_processed_object_info <- function(project) list(path = file.path(root, "counts.h5ad"))
scrna_embedding_filter_fields <- function(project) character()
dir.create(file.path(root, "bin"))
sbatch <- file.path(root, "bin", "sbatch")
writeLines(c("#!/bin/sh",
  'for arg do case "$arg" in --time=4320) echo "sbatch: error: QOSMaxWallDurationPerJobLimit" >&2; exit 1;; esac; done',
  'echo "Submitted batch job 4271"'), sbatch)
Sys.chmod(sbatch, "0755")
Sys.setenv(PATH = paste(file.path(root, "bin"), Sys.getenv("PATH"), sep = .Platform$path.sep),
           SCENIC_REFERENCE_ROOT = root)
refs <- file.path(root, "mouse", "mc_v10_clust")
dir.create(refs, recursive = TRUE)
file.create(file.path(refs, c("SHA256SUMS", "allTFs_mm.txt", "motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl")))
for (region in c("10kbp_up_10kbp_down", "500bp_up_100bp_down")) {
  writeBin(charToRaw("ARROW1"), file.path(refs, paste0("mm10_", region, "_full_tx_v10_clust.genes_vs_motifs.rankings.feather")))
}
# Other imported-object steps can also have no genome alignment reference.
manifest <- append_run_manifest(p, "Inspection")
stopifnot(identical(read.delim(manifest, colClasses = "character")$reference, ""))
state <- "PENDING"
slurm_scheduler_state <- function(id) { stopifnot(id == "4271"); state }
testServer(function(input, output, session) scenic_server(input, output, session, function() p), {
  session$flushReact()
  session$setInputs(scenic_profile = "mouse", submit_scenic = 1L)
  stopifnot(grepl("Job ID: 4271", output$scenic_receipt, fixed = TRUE),
    grepl("Queued", output$scenic_run_progress$html), grepl("Job 4271", output$scenic_progress$html),
    tail(read.delim(manifest)$reference, 1) == "SCENIC mm10 mc_v10_clust",
    read.delim(JOBS_PATH)$step == "SCENIC")
  run <- list.dirs(file.path(scrna_output_dir(p), "scenic"), recursive = FALSE)
  stopifnot(length(run) == 1)
  stopifnot(!grepl("--time=", tail(read.delim(manifest)$command, 1), fixed = TRUE),
    !any(grepl("^#SBATCH.*(--time|-t )", readLines("bin/run-scrna-scenic"))))
  # Simulate a previously accepted submission whose manifest write failed.
  unlink(file.path(run, "receipt"))
  stopifnot(identical(scenic_submission_id(p, run, ""), "4271"))
  state <<- "RUNNING"
  writeLines("GRNBoost2", file.path(run, "stage"))
  card <- function() xml2::read_html(as.character(scenic_progress_card(p, run)))
  stopifnot(length(xml2::xml_find_all(card(), "//*[@role='listitem' and @class='done']")) == 2,
    grepl("Infer network", xml2::xml_text(xml2::xml_find_first(card(), "//*[@role='listitem' and @class='current']"))))
  state <<- "OUT_OF_MEMORY"
  stopifnot(grepl("OUT_OF_MEMORY", xml2::xml_text(card())),
    length(xml2::xml_find_all(card(), "//*[@role='listitem' and @class='stopped']")) == 1)
  stderr_path <- file.path(dirname(p$data_dir), "log", paste0("error_scenic_", clean_name(basename(run)), ".txt"))
  stopifnot(grepl("No readable worker output", xml2::xml_text(card())))
  writeLines("pyscenic: error: unrecognized arguments: --version", stderr_path)
  stopifnot(grepl("unrecognized arguments", xml2::xml_text(card())), !grepl("No readable", xml2::xml_text(card())))
  writeLines(character(), stderr_path)
  writeLines("ValueError: invalid ranking database", file.path(run, "worker.log"))
  stopifnot(grepl("invalid ranking database", xml2::xml_text(card())))
  file.create(file.path(run, "activities.tsv.gz"))
  stopifnot(length(xml2::xml_find_all(card(), "//*[@role='listitem' and @class='done']")) == 5)
  session$setInputs(scenic_time_minutes = "4320", submit_scenic = 2L)
  stopifnot(grepl("Slurm rejected 4320 minutes", output$scenic_receipt, fixed = TRUE))
  session$setInputs(scenic_time_minutes = "240", submit_scenic = 3L)
  stopifnot(grepl("Job ID: 4271", output$scenic_receipt, fixed = TRUE),
    grepl("--time=240", tail(read.delim(manifest)$command, 1), fixed = TRUE))
  session$setInputs(scenic_time_minutes = "-1", submit_scenic = 4L)
  stopifnot(grepl("positive whole number", output$scenic_receipt, fixed = TRUE),
    length(list.dirs(file.path(scrna_output_dir(p), "scenic"), recursive = FALSE)) == 3L)
})
stopifnot(identical(unname(scenic_job_parameters("mouse", list())), c(20, 3, 5000, 0.05)),
          identical(unname(scenic_job_parameters("custom", list())), c(10, 2.5, 7500, 0.03)))
valid_input <- list(scenic_adjust_parameters = TRUE, scenic_min_genes = 10,
  scenic_nes_threshold = 2.5, scenic_rank_threshold = 5000, scenic_auc_threshold = 0.05)
for (bad in list(list(key="scenic_min_genes", value=1.5), list(key="scenic_nes_threshold", value=0),
                 list(key="scenic_rank_threshold", value=Inf), list(key="scenic_auc_threshold", value=1.1))) {
  x <- valid_input; x[[bad$key]] <- bad$value
  stopifnot(inherits(try(scenic_job_parameters("mouse", x), silent=TRUE), "try-error"))
}
testServer(function(input, output, session) scenic_server(input, output, session, function() p), {
  session$setInputs(scenic_profile = "mouse")
  session$flushReact()
  session$setInputs(scenic_adjust_parameters = TRUE, scenic_min_genes = 10,
    scenic_nes_threshold = 2.5, scenic_rank_threshold = 5000, scenic_auc_threshold = 0.05,
    submit_scenic = 1L)
  stopifnot(grepl("Job ID: 4271", output$scenic_receipt, fixed=TRUE))
  cmd <- tail(read.delim(manifest)$command, 1)
  stopifnot(grepl("10 2.5 5000 0.05", cmd, fixed=TRUE))
  dirs <- list.dirs(file.path(scrna_output_dir(p), "scenic"), recursive=FALSE)
  settings <- lapply(dirs, function(d) read.delim(file.path(d,"parameters.tsv")))
  stopifnot(any(vapply(settings, function(x) x$value[x$parameter=="min_genes"] == 10, TRUE)))
  n <- length(dirs)
  session$setInputs(scenic_min_genes = -1, submit_scenic = 2L)
  stopifnot(grepl("Minimum module size", output$scenic_receipt),
    length(list.dirs(file.path(scrna_output_dir(p), "scenic"), recursive=FALSE)) == n)
})

unlink(root, recursive = TRUE)
cat("SCENIC submission, recovery, and progress checks passed.\n")
