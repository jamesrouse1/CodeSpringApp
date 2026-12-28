repo_root <- normalizePath(
  ".",
  winslash = "/",
  mustWork = TRUE
)

app_env <- new.env(parent = globalenv())

sys.source(
  file.path(repo_root, "app.R"),
  envir = app_env
)

# app.R sources runtime helpers globally. Re-source them into the isolated
# test environment so dependencies (and the mocks below) resolve locally.
for (helper in c("cutrun_nfcore_submission.R", "cutrun_nfcore_results.R")) {
  sys.source(
    file.path(repo_root, "R", helper),
    envir = app_env
  )
}

assert <- function(value, message) {
  if (!isTRUE(value)) {
    stop("ASSERTION FAILED: ", message, call. = FALSE)
  }
}

expect_error_matching <- function(expr, pattern, message) {
  result <- tryCatch(
    {
      force(expr)
      NULL
    },
    error = function(e) conditionMessage(e)
  )
  assert(
    !is.null(result) && grepl(pattern, result),
    paste0(message, " (got: ", result %||% "no error", ")")
  )
}

`%||%` <- function(x, y) if (is.null(x)) y else x

root <- tempfile("cutrun_nfcore_workshop_")
dir.create(root, recursive = TRUE)

on.exit(
  unlink(root, recursive = TRUE, force = TRUE),
  add = TRUE
)

# -------------------------------------------------------------------------
# Samplesheet: designs without IgG controls
# -------------------------------------------------------------------------

fastq_dir <- file.path(root, "fastq")
dir.create(fastq_dir)

fastqs <- c(
  "H3K4me3_rep1_R1.fastq.gz", "H3K4me3_rep1_R2.fastq.gz",
  "H3K4me3_rep2_R1.fastq.gz", "H3K4me3_rep2_R2.fastq.gz",
  "IgG_rep1_R1.fastq.gz", "IgG_rep1_R2.fastq.gz"
)
invisible(file.create(file.path(fastq_dir, fastqs)))

sheet_project <- list(
  id = "cutrun/no_igg",
  name = "no_igg",
  analysis = "CUT&RUN",
  analysis_key = "cutrun",
  cutrun_backend = "nfcore",
  paired_end = TRUE,
  fastq_dir = fastq_dir,
  fastq_dirs = fastq_dir,
  data_dir = root,
  design_matrix_path = file.path(fastq_dir, "design_matrix.txt")
)

no_igg_design <- data.frame(
  sample = c("H3K4me3_rep1", "H3K4me3_rep2"),
  cell_type = "Epithelial",
  mark = "H3K4me3",
  target_class = "histone_narrow",
  condition = "Vehicle",
  replicate = c(1, 2),
  control_sample = c("", ""),
  filename = c(
    "H3K4me3_rep1_R1.fastq.gz,H3K4me3_rep1_R2.fastq.gz",
    "H3K4me3_rep2_R1.fastq.gz,H3K4me3_rep2_R2.fastq.gz"
  ),
  stringsAsFactors = FALSE
)

no_igg <- app_env$cutrun_nfcore_samplesheet(sheet_project, no_igg_design)

assert(
  NROW(no_igg$samplesheet) == 2L &&
    all(!nzchar(no_igg$samplesheet$control)),
  "targets without IgG should produce an empty nf-core control column"
)

mixed_design <- rbind(
  no_igg_design,
  data.frame(
    sample = "IgG_rep1",
    cell_type = "Epithelial",
    mark = "IgG",
    target_class = "control",
    condition = "Vehicle",
    replicate = 1,
    control_sample = "",
    filename = "IgG_rep1_R1.fastq.gz,IgG_rep1_R2.fastq.gz",
    stringsAsFactors = FALSE
  )
)
mixed_design$control_sample[[1]] <- "IgG_rep1"

# Opening and saving an imported design must not quietly enroll excluded libraries.
excluded <- mixed_design
excluded$include <- c(TRUE, FALSE, TRUE)
source_design <- file.path(root, "included_flags.tsv")
write.table(excluded, source_design, sep = "\t", quote = FALSE, row.names = FALSE)
edited_project <- sheet_project
edited_project$data_dir <- file.path(root, "editor", "data")
edited_project$design_matrix_path <- source_design
edited <- app_env$design_editor_from_project(edited_project)
assert(identical(as.logical(edited$include), excluded$include), "the sample editor re-included an explicitly excluded library")
edited_project$design_matrix_path <- app_env$write_design_matrix(edited_project, edited, app_env$cutrun_design_required_metadata())
assert(identical(as.character(app_env$project_samples(edited_project)), as.character(excluded$sample[excluded$include])),
  "saving the unchanged form should keep exactly the previously included samples")


# Reading a manifest with a completely blank column can produce logical NA.
# Shared controls have no control of their own; required target fields still matter.
one_control <- mixed_design[3L, , drop = FALSE]
control_manifest <- file.path(root, "single_control.tsv")
write.table(one_control, control_manifest, sep = "\t", row.names = FALSE, quote = FALSE)
observed_control <- app_env$safe_read_table(control_manifest)
assert(is.na(observed_control$control_sample[[1L]]), "fixture must reproduce inferred missing control column")
control_validation <- app_env$cutrun_design_validation(observed_control)
assert(!"control_sample" %in% control_validation$issues$field, "a blank matched-control field must stay blank on reloading an IgG row")
missing_condition <- mixed_design[1L, , drop = FALSE]
missing_condition$condition <- NA_character_
assert("condition" %in% app_env$cutrun_design_validation(missing_condition)$issues$field,
       "a missing target condition must remain a validation error")

expect_error_matching(
  app_env$cutrun_nfcore_samplesheet(sheet_project, mixed_design),
  "every target, or for none.*H3K4me3_rep2",
  "a mix of controlled and uncontrolled targets should be rejected clearly"
)

# -------------------------------------------------------------------------
# Bundle: a rejected design must not leave a run directory behind
# -------------------------------------------------------------------------

bundle_root <- file.path(root, "bundle")
dir.create(bundle_root)

launcher <- file.path(bundle_root, "nextflow-sarek")
writeLines(c("#!/usr/bin/env bash", "exit 0"), launcher)
Sys.chmod(launcher, mode = "0700")

cluster_config <- file.path(bundle_root, "cshl_slurm.config")
writeLines("process { executor = 'slurm' }", cluster_config)

runtime <- list(
  launcher = launcher,
  config = cluster_config,
  nxf_home = file.path(bundle_root, "nextflow_home"),
  singularity_cache = file.path(bundle_root, "singularity_cache")
)

bundle_project <- list(
  id = "cutrun/bundle",
  name = "bundle",
  analysis = "CUT&RUN",
  analysis_key = "cutrun",
  cutrun_backend = "nfcore",
  data_dir = bundle_root
)

real_samplesheet <- app_env$cutrun_nfcore_samplesheet

app_env$cutrun_nfcore_samplesheet <- function(project, design = NULL) {
  stop("design rejected for test")
}

for (attempt in 1:2) {
  expect_error_matching(
    app_env$cutrun_nfcore_build_bundle(
      bundle_project,
      run_id = "rejected",
      runtime = runtime
    ),
    "design rejected for test",
    paste("attempt", attempt, "should report the design error, not 'run already exists'")
  )
}

assert(
  !dir.exists(file.path(bundle_root, "rejected")),
  "a rejected design left a run directory behind"
)

# A failure after directories exist must also clean up.
app_env$cutrun_nfcore_samplesheet <- function(project, design = NULL) {
  list(
    samplesheet = data.frame(group = "target__x", replicate = 1L, fastq_1 = "a", fastq_2 = "b", control = ""),
    mapping = data.frame(codespring_sample = "x", nfcore_group = "target__x", replicate = 1L)
  )
}
app_env$cutrun_nfcore_params <- function(...) list(input = "x")
app_env$cutrun_nfcore_launch_script <- function(...) stop("launch script failed for test")

expect_error_matching(
  app_env$cutrun_nfcore_build_bundle(
    bundle_project,
    run_id = "late_failure",
    runtime = runtime
  ),
  "launch script failed for test",
  "late bundle failure should surface its own error"
)

assert(
  !dir.exists(file.path(bundle_root, "late_failure")),
  "a late bundle failure left a partial run directory behind"
)

# A second click can finish validating after another session creates the run.
other_run <- file.path(bundle_root, "concurrent_start")
app_env$cutrun_nfcore_params <- function(...) {
  dir.create(other_run)
  writeLines("first run", file.path(other_run, "existing.txt"))
  list(input = "x")
}
expect_error_matching(
  app_env$cutrun_nfcore_build_bundle(bundle_project, run_id = "concurrent_start", runtime = runtime),
  "already exists", "the second start should yield to the run created during validation"
)
assert(identical(readLines(file.path(other_run, "existing.txt")), "first run"),
  "the other session's run must survive")

app_env$cutrun_nfcore_samplesheet <- real_samplesheet

# -------------------------------------------------------------------------
# Results: multi-lane samples and MACS2 peak selection
# -------------------------------------------------------------------------

results_root <- file.path(root, "results_project")
dir.create(results_root)

results_project <- list(
  id = "cutrun/results",
  name = "results",
  analysis = "CUT&RUN",
  analysis_key = "cutrun",
  cutrun_backend = "nfcore",
  data_dir = results_root
)

result_paths <- app_env$cutrun_nfcore_results_paths(results_project)
dir.create(dirname(result_paths$mapping_path), recursive = TRUE)

group <- "target__epithelial_h3k4me3_vehicle"

utils::write.table(
  data.frame(
    codespring_sample = c("H3K4me3_rep1", "H3K4me3_rep1", "H3K4me3_rep2"),
    nfcore_group = group,
    replicate = c(1L, 1L, 2L),
    lane = c(1L, 2L, 1L),
    role = "target",
    stringsAsFactors = FALSE
  ),
  result_paths$mapping_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

meta <- app_env$cutrun_nfcore_sample_meta(results_project, "H3K4me3_rep1")

assert(
  !is.null(meta) && identical(as.integer(meta$replicate), 1L),
  "a sample sequenced on two lanes should still resolve to one mapping row"
)

assert(
  NROW(app_env$cutrun_nfcore_result_mapping(results_project)) == 2L,
  "the results mapping should hold one row per sample, not per lane"
)

macs2_dir <- file.path(result_paths$called_peaks, "macs2")
seacr_dir <- file.path(result_paths$called_peaks, "seacr")
dir.create(macs2_dir, recursive = TRUE)
dir.create(seacr_dir, recursive = TRUE)

for (rep in c("R1", "R2", "R10")) {
  prefix <- paste0(group, "_", rep)
  invisible(file.create(file.path(
    macs2_dir,
    paste0(prefix, c(".macs2_peaks.narrowPeak", ".macs2_summits.bed", ".macs2.peaks.cut.bed", ".macs2_peaks.xls"))
  )))
  invisible(file.create(file.path(seacr_dir, paste0(prefix, ".seacr.peaks.stringent.bed"))))
}

macs2_peak <- app_env$cutrun_nfcore_peak_path(results_project, "H3K4me3_rep1", "MACS2")

assert(
  identical(basename(macs2_peak), paste0(group, "_R1.macs2_peaks.narrowPeak")),
  paste("MACS2 peaks should resolve to the narrowPeak file, got:", macs2_peak)
)

other_replicate <- file.path(macs2_dir, paste0(group, "_R10_1.macs2_peaks.narrowPeak"))
alternate_name <- file.path(macs2_dir, paste0(gsub("_", "-", group), "-rep1_1.macs2_peaks.narrowPeak"))
invisible(file.create(other_replicate, alternate_name))
assert(
  identical(app_env$cutrun_nfcore_match_sample_file(results_project, "H3K4me3_rep1", other_replicate), ""),
  "replicate 10 must not supply a missing replicate 1 output"
)
assert(
  identical(app_env$cutrun_nfcore_match_sample_file(results_project, "H3K4me3_rep1", c(other_replicate, alternate_name)), alternate_name),
  "punctuation-normalized replicate 1 must still match without using a read suffix"
)

seacr_peak <- app_env$cutrun_nfcore_peak_path(results_project, "H3K4me3_rep2", "SEACR")

assert(
  identical(basename(seacr_peak), paste0(group, "_R2.seacr.peaks.stringent.bed")),
  paste("SEACR peaks should still resolve, got:", seacr_peak)
)

results_project$design_matrix_path <- file.path(results_root, "design_matrix.txt")
utils::write.table(no_igg_design, results_project$design_matrix_path,
  sep = "\t", row.names = FALSE, quote = FALSE)
for (rep in 1:2) {
  writeLines("chr1\t10\t20", file.path(seacr_dir, paste0(group, "_R", rep, ".seacr.peaks.stringent.bed")))
}
sources <- app_env$cutrun_diffbind_peak_source_catalog(results_project)
assert(identical(sources$source_id, "nfcore_seacr_stringent"),
  "empty MACS2 files must not offer an unavailable peak source")
relaxed_peak <- file.path(seacr_dir, paste0(group, "_R1.seacr.peaks.relaxed.bed"))
writeLines(c("chr1\t10\t20", "chr1\t40\t50"), relaxed_peak)
writeLines("chr1\t10\t20", macs2_peak)
invisible(app_env$cutrun_nfcore_result_files(result_paths$called_peaks, "\\.(bed|narrowpeak|broadpeak)$", cache_seconds = 0))
sources <- app_env$cutrun_diffbind_peak_source_catalog(results_project)
assert(identical(sources$source_id, c("nfcore_seacr_stringent", "nfcore_seacr_relaxed", "nfcore_macs2_narrow")) &&
    identical(app_env$cutrun_peak_source_file(results_project, "nfcore_seacr_relaxed", "H3K4me3_rep1", sources), normalizePath(relaxed_peak)) &&
    identical(app_env$cutrun_peak_source_file(results_project, "nfcore_macs2_narrow", "H3K4me3_rep1", sources), macs2_peak) &&
    app_env$cutrun_peak_source_total(results_project, "nfcore_seacr_relaxed", "H3K4me3_rep1", sources) == 2L,
  "each nf-core source must use the matching per-sample caller and settings")
spike_dir <- file.path(result_paths$alignment, "spikein", "sorted")
dir.create(spike_dir, recursive = TRUE)
writeLines("spike-in fixture", file.path(spike_dir, paste0(group, "_R1.spikein.sorted.bam")))
assert(!nzchar(app_env$cutrun_nfcore_bam_path(results_project, "H3K4me3_rep1")),
  "a spike-in BAM with the same sample ID must never serve as the genomic BAM")
expect_error_matching(
  app_env$cutrun_diffbind_sample_sheet(results_project, "Vehicle",
    peak_source_id = "nfcore_seacr_stringent", min_peaks_per_sample = 1L),
  "H3K4me3_rep1: target BAM",
  "a missing nf-core BAM with no resolved path should fail before submitting DiffBind"
)
state <- app_env$project_status(results_project, jobs = data.frame(step = "Differential Peaks", slurm_state = "RUNNING"))
assert(identical(state$step, app_env$pipeline_order(results_project)) &&
  state$status[state$step == "Differential Peaks"] == "Active",
  "nf-core status must include the running downstream DiffBind job")
old_state <- state[1L, c("step", "status", "input", "detail")]
optimistic <- app_env$optimistic_status(old_state, "Differential Peaks", "one contrast")
assert(identical(names(optimistic), names(old_state)) &&
  optimistic$status[optimistic$step == "Differential Peaks"] == "Active",
  "the first downstream submission must update older nf-core status rows without a column mismatch")

# -------------------------------------------------------------------------
# Runtime: private NXF_HOME when the shared one is not writable
# -------------------------------------------------------------------------

shared_backend <- file.path(root, "backend")
shared_home <- file.path(shared_backend, "runtime", "nextflow", "cutandrun")
dir.create(shared_home, recursive = TRUE)

assert(
  identical(app_env$cutrun_nfcore_default_nxf_home(shared_backend), shared_home),
  "a writable shared NXF_HOME should be used as-is"
)

assert(
  identical(
    app_env$cutrun_nfcore_default_nxf_home(file.path(root, "missing_backend")),
    file.path(path.expand("~"), ".codespring", "nextflow", "cutandrun")
  ),
  "an unusable shared NXF_HOME should fall back to a private one"
)

# -------------------------------------------------------------------------
# Progress: tolerated or retried failures and per-replicate task attribution
# -------------------------------------------------------------------------

startup <- list(has_submission = TRUE, workflow_state = "RUNNING", current_stage = "",
  stages = data.frame(stage = "Preprocessing", status = "Waiting", observed = 0L,
    active = 0L, completed = 0L, failed = 0L, ignored = 0L))
progress_html <- htmltools::renderTags(app_env$cutrun_nfcore_stepper_ui(startup))$html
assert(
  grepl('class="pipeline-step[^"]*active"(?s:.*?)Nextflow workflow', progress_html, perl = TRUE),
  "the Nextflow controller must show active progress before the first traced task"
)
run_html <- htmltools::renderTags(app_env$cutrun_nfcore_actions(list(state = "NOT_STARTED")))$html
assert(grepl('id="run_cutrun_nfcore"', run_html, fixed = TRUE), "an unstarted CUT&RUN workflow needs a run button")
live_html <- htmltools::renderTags(app_env$cutrun_nfcore_actions(list(state = "RUNNING")))$html
assert(grepl('data-csl-log-step="nf-core/cutandrun"', live_html, fixed = TRUE),
  "the running controller must provide a clickable log button")
resume_html <- htmltools::renderTags(app_env$cutrun_nfcore_actions(list(state = "FAILED",
  has_submission = TRUE, controller_alive = FALSE, active_children = 0L)))$html
assert(grepl('id="resume_cutrun_nfcore"', resume_html, fixed = TRUE), "a failed idle controller must expose Resume")

trace <- data.frame(
  label = c(
    "NFCORE_CUTANDRUN:CUTANDRUN:PRESEQ_LCEXTRAP (target__K562_H3K27me3_Untreated_R2)",
    "NFCORE_CUTANDRUN:CUTANDRUN:BOWTIE2_ALIGN (target__K562_H3K27me3_Untreated_R1)",
    "NFCORE_CUTANDRUN:CUTANDRUN:BOWTIE2_ALIGN (target__K562_H3K27me3_Untreated_R1)"
  ),
  stage = c("Preprocessing", "Alignment", "Alignment"),
  task_status = c("FAILED", "FAILED", "COMPLETED"),
  status_class = c("failed", "failed", "complete"),
  stringsAsFactors = FALSE
)

running <- app_env$cutrun_nfcore_resolve_failed_attempts(trace, "RUNNING")
assert(
  identical(app_env$cutrun_nfcore_stage_state(running[running$stage == "Alignment", ]), "Complete"),
  "a failed attempt that a retry completed should not mark its stage Failed"
)
assert(
  identical(app_env$cutrun_nfcore_stage_state(running[running$stage == "Preprocessing", ]), "Failed"),
  "an unresolved failure in a running workflow should still show as Failed"
)

completed <- app_env$cutrun_nfcore_resolve_failed_attempts(trace, "COMPLETED")
assert(
  identical(app_env$cutrun_nfcore_stage_state(completed[completed$stage == "Preprocessing", ]), "Complete"),
  "a failure nf-core tolerated in a completed workflow should not mark its stage Failed"
)

aliases <- list(
  K562_H3K4me3_rep1 = c("K562_H3K4me3_rep1", "target__K562_H3K4me3_Untreated_R1"),
  K562_H3K4me3_rep2 = c("K562_H3K4me3_rep2", "target__K562_H3K4me3_Untreated_R2"),
  K562_IgG_rep1 = c("K562_IgG_rep1", "control__K562_IgG_Untreated_R1"),
  Sample_rep10 = c("Sample_rep10", "target__K562_H3K4me3_Untreated_R10")
)
task_sample <- function(label) app_env$cutrun_nfcore_task_sample(label, aliases)

assert(
  identical(task_sample("NFCORE_CUTANDRUN:CUTANDRUN:FASTQC (target__K562_H3K4me3_Untreated_R2)"), "K562_H3K4me3_rep2"),
  "replicate 2 tasks should be attributed to replicate 2"
)
assert(
  identical(task_sample("NFCORE_CUTANDRUN:CUTANDRUN:FASTQC (target__K562_H3K4me3_Untreated_R10)"), "Sample_rep10"),
  "_R1 must not claim a task labelled _R10"
)
assert(
  identical(task_sample("NFCORE_CUTANDRUN:CUTANDRUN:CONSENSUS_PEAKS:SORT (target__K562_H3K4me3_Untreated)"), ""),
  "group-level tasks should not be attributed to a single replicate"
)

# -------------------------------------------------------------------------
# Two bundled CUT&RUN examples: peak calling (default) and differential
# -------------------------------------------------------------------------

peaks_example <- app_env$example_dataset_paths("cutrun")
diff_example <- app_env$example_dataset_paths("cutrun", "differential")

assert(
  identical(peaks_example$design_dir, app_env$CUTRUN_EXAMPLE_DESIGN_DIR) &&
    identical(app_env$example_dataset_paths("cutrun", "peaks")$name, "example_cutrun"),
  "the default CUT&RUN example should stay the K562 peak-calling demo"
)
assert(
  identical(diff_example$name, "example_cutrun_diff") &&
    identical(diff_example$design_dir, app_env$CUTRUN_DIFF_EXAMPLE_DESIGN_DIR) &&
    identical(diff_example$species, "human"),
  "the differential variant should point at the two-condition example"
)
assert(
  is.null(app_env$example_dataset_paths("rna", "differential")$design_dir) ||
    identical(app_env$example_dataset_paths("rna", "differential")$design_dir, app_env$example_dataset_paths("rna")$design_dir),
  "the CUT&RUN variant must not change other analyses' examples"
)
assert(
  isTRUE(app_env$is_example_design(file.path(app_env$CUTRUN_DIFF_EXAMPLE_DESIGN_DIR, "design_matrix.txt"))),
  "the differential example design should be recognised as bundled"
)

diff_design_path <- file.path(app_env$CUTRUN_DIFF_EXAMPLE_DESIGN_DIR, "design_matrix.txt")
if (file.exists(diff_design_path)) {
  diff_design <- utils::read.delim(diff_design_path, check.names = FALSE, stringsAsFactors = FALSE)
  targets <- diff_design[diff_design$mark != "IgG", , drop = FALSE]
  assert(
    setequal(unique(targets$condition), c("DMSO", "Taz")) &&
      all(table(targets$condition) == 2L) &&
      all(targets$control_sample %in% diff_design$sample),
    "the differential example needs two conditions with two replicates and matched IgG"
  )
  assert(
    all(file.exists(file.path(app_env$CUTRUN_DIFF_EXAMPLE_FASTQ_DIR, unlist(strsplit(diff_design$filename, ","))))),
    "every FASTQ named in the differential example design should exist"
  )
}

# Both target and IgG libraries must use the same target-genome markdup stage.
qc_project <- results_project
qc_project$data_dir <- file.path(root, "paired_qc")
dir.create(qc_project$data_dir)
qc_paths <- app_env$cutrun_nfcore_results_paths(qc_project)
dir.create(dirname(qc_paths$mapping_path), recursive = TRUE)
qc_mapping <- data.frame(codespring_sample = c("target1", "target2", "target3", "igg1"),
  nfcore_group = c(rep("target__A", 3), "control__IgG"), replicate = c(1, 2, 3, 1))
write.table(qc_mapping, qc_paths$mapping_path, sep = "\t", row.names = FALSE, quote = FALSE)
markdup <- file.path(qc_paths$alignment, "target", "markdup")
dir.create(markdup, recursive = TRUE)
writeLines(c("10 + 0 paired in sequencing", "10 + 0 properly paired (100.00% : N/A)"),
  file.path(markdup, "target__A_R1.flagstat"))
writeLines("0 + 2 properly paired (N/A : 50.00%)", file.path(markdup, "target__A_R2.flagstat"))
writeLines("0 + 0 properly paired (0.00% : N/A)", file.path(markdup, "control__IgG_R1.flagstat"))
writeLines("10 + 0 properly paired (90.00% : N/A)", file.path(markdup, "target__A_R30.flagstat"))
multiqc_data <- file.path(qc_paths$multiqc, "multiqc_data")
dir.create(multiqc_data, recursive = TRUE)
writeLines(c("Sample\treads_properly_paired_percent", "control__IgG_R1\t95"), file.path(multiqc_data, "multiqc_general_stats.txt"))
qc <- app_env$cutrun_nfcore_alignment_summary_table(qc_project)
assert(identical(qc$properly_paired_percent, c(100, NA_real_, NA_real_, 0)),
  "properly paired percentage must use the named sample's markdup QC-passed flagstat percentage")

plots <- file.path(qc_paths$multiqc, "multiqc_plots")
pdf_plot <- file.path(plots, "pdf", "mqc_fragment_lengths-plot_1.pdf")
png_plot <- file.path(plots, "png", "mqc_fragment_lengths-plot_1.png")
dir.create(dirname(pdf_plot), recursive = TRUE)
dir.create(dirname(png_plot))
stopifnot(identical(app_env$cutrun_nfcore_multiqc_plot(qc_project, "fragment_lengths-plot"), ""))
writeLines("%PDF", pdf_plot)
invisible(file.create(png_plot))
stopifnot(identical(app_env$cutrun_nfcore_multiqc_plot(qc_project, "fragment_lengths-plot"), normalizePath(pdf_plot)))
writeBin(as.raw(c(137, 80, 78, 71)), png_plot)
stopifnot(identical(app_env$cutrun_nfcore_multiqc_plot(qc_project, "fragment_lengths-plot"), normalizePath(png_plot)))
nfcore_ui <- as.character(app_env$cutrun_results_explorer_ui(TRUE))
stopifnot(!grepl("R1 Screen", nfcore_ui, fixed = TRUE), grepl("R1 FastQC", nfcore_ui, fixed = TRUE),
  grepl("R1 Screen", as.character(app_env$cutrun_results_explorer_ui(FALSE)), fixed = TRUE))

cat("CUT&RUN nf-core workshop fixes: PASS\n")
