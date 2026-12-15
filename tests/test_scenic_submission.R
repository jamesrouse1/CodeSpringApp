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

writeLines(c("#!/bin/sh",
  'for arg do',
  '  case "$arg" in',
  '    consensus-baseline) echo "Submitted batch job 4301"; exit 0 ;;',
  '    consensus-seed) echo "Submitted batch job 4302"; exit 0 ;;',
  '    consensus-aggregate)',
  '      if [ "$CSL_SCENIC_AGGREGATE_FAIL" = "1" ]; then echo "sbatch: submit limit reached" >&2; exit 1; fi',
  '      echo "Submitted batch job 4303"; exit 0 ;;',
  '    coverage) echo "Submitted batch job 4304"; exit 0 ;;',
  '  esac',
  'done',
  'exit 1'), sbatch)
state <- "RUNNING"
slurm_scheduler_state <- function(id) state
newest_run <- function(mode) {
  dirs <- sort(list.dirs(file.path(scrna_output_dir(p), "scenic"), recursive = FALSE), decreasing = TRUE)
  dirs[vapply(file.path(dirs, "mode"), scenic_read_status, character(1)) == mode][[1]]
}
testServer(function(input, output, session) scenic_server(input, output, session, function() p), {
  session$flushReact()
  session$setInputs(scenic_profile = "mouse", scenic_mode = "coverage", submit_scenic = 1L)
  stopifnot(grepl("Job ID: 4304", output$scenic_receipt, fixed = TRUE))
  run <- newest_run("coverage")
  writeLines("Coverage complete", file.path(run, "stage"))
  writeLines(c("database\tinput_genes\tmapped_genes\tgene_fraction",
    "promoter.feather\t1000\t850\t0.85"), file.path(run, "coverage.tsv"))
  card <- function() as.character(scenic_progress_card(p, run))
  stopifnot(grepl("85.0% (850 of 1000)", card(), fixed = TRUE),
    grepl("Reference coverage is available below", card(), fixed = TRUE),
    !grepl("Infer network", card(), fixed = TRUE))

  session$setInputs(scenic_mode = "consensus", scenic_seed_count = 10L, scenic_recurrence = 80,
    scenic_focus_tf = "Grhl2", submit_scenic = 2L)
  stopifnot(grepl("baseline 4301 · seed array 4302 · aggregation 4303", output$scenic_receipt, fixed = TRUE))
  run <- newest_run("consensus")
  recorded <- tail(read.delim(manifest)$command, 3)
  stopifnot(grepl("consensus-baseline 10 0.8 Grhl2", recorded[[1]], fixed = TRUE),
    grepl("--array=1-9%2", recorded[[2]], fixed = TRUE),
    grepl("--dependency=afterok:4301", recorded[[2]], fixed = TRUE),
    grepl("_%A_%a.txt", recorded[[2]], fixed = TRUE),
    grepl("--dependency=afterok:4302", recorded[[3]], fixed = TRUE),
    all(grepl("--kill-on-invalid-dep=yes", recorded[-1], fixed = TRUE)),
    file.exists(file.path(run, "worker", "run-scrna-scenic")))
  for (seed in 777:779) {
    dir.create(file.path(run, "seeds", as.character(seed)), recursive = TRUE)
    writeLines("Complete", file.path(run, "seeds", as.character(seed), "stage"))
  }
  writeLines("Consensus seeds", file.path(run, "stage"))
  stopifnot(grepl("3 of 10 seeds complete", card(), fixed = TRUE),
    !grepl("Regulon scores are available", card(), fixed = TRUE))
  writeLines("No stable regulons", file.path(run, "stage"))
  stopifnot(grepl("No regulons met the configured recurrence cutoff", card(), fixed = TRUE),
    !grepl("Score consensus", card(), fixed = TRUE))

  Sys.setenv(CSL_SCENIC_AGGREGATE_FAIL = "1")
  session$setInputs(submit_scenic = 3L)
  stopifnot(grepl("aggregation job did not submit", output$scenic_receipt, fixed = TRUE),
    grepl("Accepted jobs: 4301, 4302", output$scenic_receipt, fixed = TRUE))
  Sys.unsetenv("CSL_SCENIC_AGGREGATE_FAIL")
  session$setInputs(scenic_seed_count = 15L, submit_scenic = 4L)
  stopifnot(grepl("between 2 and 14", output$scenic_receipt, fixed = TRUE))
})

unlink(root, recursive = TRUE)
cat("SCENIC submission, recovery, and progress checks passed.\n")
