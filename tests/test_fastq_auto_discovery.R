# Test automatic FASTQ discovery while preserving saved sample designs.
app <- new.env(parent = globalenv())
helpers <- c("%||%", "clean_name", "design_editor_from_project", "scan_fastqs", "scan_fastq_dirs",
  "mate_name", "infer_sample", "pool_scanned_fastq_lanes", "canonical_job_step",
  "active_slurm_states", "rna_nextflow_active")
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% helpers)
    eval(expr, app)
}

root <- tempfile("fastq_auto_discovery_")
dir.create(root)
on.exit(unlink(root, recursive = TRUE), add = TRUE)
fastqs <- file.path(root, "reads")
dir.create(fastqs)
samples <- c("ctl1", "ctl2", "trt1", "trt2")
for (sample in samples) {
  for (mate in c("R1", "R2")) {
    writeLines(c("@read", "ACGT", "+", "IIII"), file.path(fastqs, paste0(sample, "_", mate, ".fastq")))
  }
}
app$project_fastq_dirs <- function(project) project$fastq_dir
app$fastq_files <- function(folder) list.files(folder, full.names = TRUE)
app$fastq_suffix_regex <- "\\.(fastq|fq)(\\.gz)?$"
app$parse_fastq_dirs <- identity
app$is_cutrun_project <- app$is_atac_project <- app$is_chip_project <- app$is_scrna_project <- function(project) FALSE
app$default_metadata_cols <- function(project) "treatment"
app$as_design_bool <- function(value) as.logical(value)
app$ensure_design_metadata_columns <- function(df, metadata_cols) df
app$safe_read_table <- function(path, col_classes) read.delim(path, colClasses = col_classes, check.names = FALSE)
project <- list(analysis_key = "rna", name = "RNA example", data_dir = file.path(root, "project", "data"),
  fastq_dir = fastqs, paired_end = TRUE, results_root = root, design_matrix_path = file.path(root, "design_matrix.txt"))
detected <- app$design_editor_from_project(project)
stopifnot(all(samples %in% detected$sample), !file.exists(project$design_matrix_path))
write.table(data.frame(sample = "saved_choice", treatment = "control", filename = "saved.fastq"),
  project$design_matrix_path, row.names = FALSE, sep = "\t", quote = FALSE)
stopifnot(identical(app$design_editor_from_project(project)$sample, "saved_choice"))

# Existing jobs remain protected from overlapping individual submissions.
stopifnot(app$rna_nextflow_active(data.frame(step = "RNA-seq Nextflow", slurm_state = "RUNNING")),
  !app$rna_nextflow_active(data.frame(step = "RNA-seq Nextflow", slurm_state = "COMPLETED")),
  !app$rna_nextflow_active(data.frame(step = "STAR", slurm_state = "RUNNING")))
cat("Automatic FASTQ discovery, saved design preservation, and legacy job protection passed.\n")
