# Exercise the native design resolver and Nextflow controller specification without a Slurm account.
app <- new.env(parent = globalenv())
helpers <- c("%||%", "sample_fastq_pairs", "split_fastq_path_list", "resolve_read_path", "parse_sbatch_job_id",
  "write_featurecounts_matrix_script", "write_gseapy_script", "deseq_validate_contrast", "clean_name", "canonical_job_step", "file_size_for",
  "design_editor_from_project", "scan_fastqs", "scan_fastq_dirs", "mate_name", "infer_sample", "pool_scanned_fastq_lanes")
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% helpers)
    eval(expr, app)
}
sys.source("R/rna_nextflow.R", envir = app)
root <- tempfile("rna_nextflow_")
dir.create(root)
on.exit(unlink(root, recursive = TRUE), add = TRUE)
app$APP_ROOT <- normalizePath(".")
app$SCRIPTS_DIR <- normalizePath("../CodeSpringLab/scripts_DoNotTouch")
app$SAREK_NEXTFLOW_VERSION <- "25.10.2"
app$SAREK_BACKEND_ROOT <- root
app$GSEAPY_GENESET_OPTIONS <- "MSigDB_Hallmark_2020"
launcher <- file.path(root, "nextflow")
writeLines(c("#!/usr/bin/env bash", "set -euo pipefail", "test \"$NXF_VER\" = '25.10.2'", "test -d \"$NXF_HOME\"", "test \"$1\" = '-log'", "test \"$3\" = 'run'", "printf 'status\\nCOMPLETED\\n' > trace.tsv"), launcher)
Sys.chmod(launcher, "0755")
app$SAREK_LAUNCHER <- launcher
Sys.setenv(CSL_RNA_NEXTFLOW_NXF_HOME = file.path(root, "nxf"))
fastqs <- file.path(root, "reads")
dir.create(fastqs)
make_fastq <- function(name) {
  path <- file.path(fastqs, name)
  writeLines(c("@read", "ACGT", "+", "IIII"), path)
  path
}
rows <- lapply(c("ctl1", "ctl2", "trt1", "trt2"), function(sample) {
  r1 <- make_fastq(paste0(sample, "_R1.fastq")); r2 <- make_fastq(paste0(sample, "_R2.fastq"))
  filename <- paste(r1, r2, sep = ",")
  if (sample == "trt2") filename <- paste(filename, paste(make_fastq("trt2_L2_R1.fastq"), make_fastq("trt2_L2_R2.fastq"), sep = ","), sep = ";")
  data.frame(sample = sample, treatment = if (startsWith(sample, "ctl")) "control" else "treated", filename = filename)
})
app$design <- do.call(rbind, rows)
app$included_design_table <- function(project) app$design
app$project_fastq_dirs <- function(project) project$fastq_dir
app$fastq_files <- function(folder) list.files(folder, full.names = TRUE)
app$fastq_suffix_regex <- "\\.(fastq|fq)(\\.gz)?$"
app$parse_fastq_dirs <- identity
app$is_cutrun_project <- app$is_atac_project <- app$is_chip_project <- app$is_scrna_project <- function(project) FALSE
app$default_metadata_cols <- function(project) "treatment"
app$as_design_bool <- function(value) as.logical(value)
app$ensure_design_metadata_columns <- function(df, metadata_cols) df
app$genome_species <- function(project) "human"
gtf <- file.path(root, "genes.gtf")
writeLines("gtf", gtf)
app$genome_resources <- function(project) list(star_index = root, gtf = gtf, strand_bed = "none")
app$deseq_design_for_column <- function(project, compare_col, model_cols, model_value, run_id) {
  path <- file.path(root, "de_design.tsv")
  write.table(app$design, path, row.names = FALSE, quote = FALSE, sep = "\t")
  path
}
app$safe_read_table <- function(path, col_classes) read.delim(path, colClasses = col_classes, check.names = FALSE)
app$deseq_result_scope <- function(...) "adjusted_batch__treatment"
app$job_history <- function(project) data.frame()
app$active_slurm_states <- function() c("RUNNING", "PENDING", "Submitted")
app$submit_sbatch <- function(project, step, script, args, log_name, input_mode, sample, target, reference, sbatch_options, quote_argv) {
  stopifnot(step == "RNA-seq Nextflow", file.exists(script), length(args) == 4L, "--partition=cpuq" %in% sbatch_options,
    "--cpus-per-task=2" %in% sbatch_options, quote_argv, basename(target) == "trace.tsv")
  status <- system2("bash", shQuote(c(script, args)))
  stopifnot(status == 0L, readLines(file.path(args[[2]], "exit_code")) == "0", file.exists(target))
  "Submitted batch job 12345"
}
project <- list(analysis_key = "rna", name = "RNA example", data_dir = file.path(root, "project", "data"), fastq_dir = fastqs, paired_end = TRUE, results_root = root)
project$design_matrix_path <- file.path(root, "design_matrix.txt")
detected <- app$design_editor_from_project(project)
stopifnot(all(c("ctl1", "ctl2", "trt1", "trt2") %in% detected$sample), !file.exists(project$design_matrix_path))
write.table(data.frame(sample = "saved_choice", treatment = "control", filename = "saved.fastq"), project$design_matrix_path, row.names = FALSE, sep = "\t", quote = FALSE)
stopifnot(identical(app$design_editor_from_project(project)$sample, "saved_choice"))
run <- app$submit_rna_nextflow(project, "AGAT", "AGAT", 20L, "gene_name", "treatment", "control", "treated", genesets = "MSigDB_Hallmark_2020")
stopifnot(run$job_id == "12345")
params <- jsonlite::read_json(file.path(run$path, "params.json"))
manifest <- read.delim(file.path(run$path, "samples.tsv"))
stopifnot(isTRUE(params$paired), identical(params$comparisons, list("treated")), length(params$genesets) == 1L,
  identical(params$scope, "adjusted_batch__treatment"), file.exists(params$design), file.exists(params$gsea_script),
  nrow(manifest) == 4L, grepl(",", manifest$r1[4], fixed = TRUE), manifest$trim1[4] == "trt2_R1.fastq.gz")
project$paired_end <- FALSE
app$design$filename <- sub(",.*$", "", app$design$filename)
se <- app$rna_nextflow_prepare(project, "AGAT", "", 20L, "gene_id")
stopifnot(!se$params$paired, length(se$params$comparisons) == 0L, all(read.delim(se$params$samples)$trim1 == read.delim(se$params$samples)$trim2))
project$counts_only <- TRUE
stopifnot(grepl("FASTQ inputs", tryCatch(app$rna_nextflow_prepare(project, "AGAT", "", 20L, "gene_id"), error = conditionMessage)))
project$counts_only <- FALSE
app$design$filename[1] <- file.path(root, "missing.fastq")
stopifnot(grepl("missing.fastq", tryCatch(app$rna_nextflow_prepare(project, "AGAT", "", 20L, "gene_id"), error = conditionMessage)))
stopifnot(app$rna_nextflow_active(data.frame(step = "RNA-seq Nextflow", slurm_state = "RUNNING")))
cat("RNA-seq Nextflow submission, staged PE/SE and pooled manifests, optional analyses, controller and validation passed.\n")
