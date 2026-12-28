# The app stages an immutable run specification for the cluster controller.
RNA_NEXTFLOW_STEP <- "RNA-seq Nextflow"

rna_nextflow_launcher <- function() {
  requested <- Sys.getenv("CSL_RNA_NEXTFLOW_BIN", unset = "")
  if (nzchar(requested)) return(requested)
  if (file.exists(SAREK_LAUNCHER)) return(SAREK_LAUNCHER)
  unname(Sys.which("nextflow"))
}

rna_nextflow_home <- function() {
  shared <- file.path(SAREK_BACKEND_ROOT, "runtime", "nextflow", "rnaseq")
  fallback <- if (dir.exists(shared) && file.access(shared, 2L) == 0L) shared else
    file.path(path.expand("~"), ".codespring", "nextflow", "rnaseq")
  Sys.getenv("CSL_RNA_NEXTFLOW_NXF_HOME", unset = fallback)
}

rna_nextflow_active <- function(jobs) {
  NROW(jobs) > 0L && all(c("step", "slurm_state") %in% names(jobs)) &&
    any(canonical_job_step(jobs$step) == RNA_NEXTFLOW_STEP & jobs$slurm_state %in% active_slurm_states())
}

rna_nextflow_prepare <- function(project, adapter1, adapter2, min_length, feature,
                                 compare_col = "", reference = "", comparisons = character(),
                                 model_cols = character(), model_value = "", genesets = character()) {
  if (!identical(project$analysis_key, "rna") || isTRUE(project$counts_only) || isTRUE(project$external_results))
    stop("A writable RNA-seq project with FASTQ inputs is required.")
  design <- included_design_table(project)
  pairs <- sample_fastq_pairs(project, design = design)
  if (!NROW(pairs) || NROW(pairs) != NROW(design)) stop("Save the sample design with FASTQ filenames for every included sample.")
  if (anyNA(pairs$sample) || any(!grepl("^[A-Za-z0-9_][A-Za-z0-9_.-]*$", pairs$sample)) || anyDuplicated(pairs$sample))
    stop("Sample names must be distinct and contain letters, numbers, underscores, hyphens or periods.")
  reads <- unique(unlist(lapply(c(pairs$r1, pairs$r2), split_fastq_path_list), use.names = FALSE))
  read_info <- file.info(reads)
  bad_reads <- is.na(read_info$size) | read_info$isdir | read_info$size <= 0 | file.access(reads, 4L) != 0L
  if (any(bad_reads)) stop("Missing, unreadable or empty FASTQ input: ", paste(reads[bad_reads], collapse = ", "))
  if (any(grepl("[\n\r\t]", reads))) stop("FASTQ paths cannot contain tabs or line breaks.")
  trim1 <- basename(pairs$trimmed_r1)
  trim2 <- basename(pairs$trimmed_r2)
  if (anyDuplicated(c(trim1, if (isTRUE(project$paired_end)) trim2)))
    stop("Trimmed FASTQ filenames would collide. Rename the input FASTQs so their basenames are unique across samples.")
  adapter1 <- trimws(adapter1 %||% "")
  adapter2 <- trimws(adapter2 %||% "")
  if (!nzchar(adapter1) || (isTRUE(project$paired_end) && !nzchar(adapter2))) stop("Enter both required adapter sequences.")
  min_length <- suppressWarnings(as.integer(min_length))
  if (length(min_length) != 1L || is.na(min_length) || min_length < 1L) stop("Set a positive minimum read length.")
  res <- genome_resources(project)
  allowed_features <- if (identical(genome_species(project), "maize")) "gene_id" else c("gene_name", "gene_id")
  if (!feature %in% allowed_features) stop("Select an available GTF attribute.")
  if (!dir.exists(res$star_index)) stop("STAR reference index is missing: ", res$star_index)
  if (!file.exists(res$gtf) || file_size_for(res$gtf) <= 0) stop("Reference GTF is missing or empty: ", res$gtf)
  strand_bed <- trimws(res$strand_bed %||% "")
  if (!nzchar(strand_bed)) strand_bed <- "none"
  if (!identical(strand_bed, "none") && (!file.exists(strand_bed) || file_size_for(strand_bed) <= 0))
    stop("The strandedness detection BED12 is missing or empty: ", strand_bed)
  layout <- if (isTRUE(project$paired_end)) "PE" else "SE"
  scripts <- file.path(SCRIPTS_DIR, c(paste0("cutadapt_", layout, "/cutadapt_", layout, ".sh"),
    "FastQC/fastqc.sh", paste0("STAR/star_", layout, ".sh"), paste0("featureCounts/featurecounts_", layout, ".sh")))
  if (length(comparisons)) scripts <- c(scripts, file.path(SCRIPTS_DIR, "DESeq2/DESeq2.R"))
  if (any(!file.exists(scripts))) stop("Required CodeSpringLab script is missing: ", paste(scripts[!file.exists(scripts)], collapse = ", "))
  launcher <- rna_nextflow_launcher()
  if (!nzchar(launcher) || file.access(launcher, 1L) != 0L) stop("Nextflow is unavailable on the cluster. Configure CSL_RNA_NEXTFLOW_BIN or install the shared Nextflow launcher.")
  comparisons <- unique(trimws(as.character(comparisons %||% character())))
  comparisons <- comparisons[nzchar(comparisons)]
  genesets <- unique(trimws(as.character(genesets %||% character())))
  if (any(!genesets %in% GSEAPY_GENESET_OPTIONS)) stop("Choose supported pathway databases.")
  if (length(genesets) && !length(comparisons)) stop("Select DESeq2 comparisons before adding GSEA.")
  if (length(comparisons) && (!nzchar(compare_col) || !nzchar(reference))) stop("Choose a DESeq2 design variable, reference group and comparisons.")
  runs_root <- file.path(dirname(project$data_dir), "log", "rna_nextflow")
  dir.create(runs_root, recursive = TRUE, showWarnings = FALSE)
  run_dir <- tempfile("run_", tmpdir = runs_root)
  if (!dir.create(run_dir)) stop("Cannot create the Nextflow run folder: ", run_dir)
  run_dir <- normalizePath(run_dir, mustWork = TRUE)
  run_id <- basename(run_dir)
  workflow <- file.path(APP_ROOT, "workflows", "rnaseq-nextflow")
  files <- c("main.nf", "nextflow.config", "run.sh", "run-r.sh", "run-gsea.sh")
  if (!all(file.copy(file.path(workflow, files), run_dir))) stop("Cannot stage Nextflow workflow files.")
  # Resolve raw input paths and keep lane order from the existing design parser.
  manifest <- data.frame(sample = pairs$sample, trim1 = trim1, trim2 = trim2, r1 = pairs$r1, r2 = pairs$r2, stringsAsFactors = FALSE)
  samples_path <- file.path(run_dir, "samples.tsv")
  utils::write.table(manifest, samples_path, sep = "\t", row.names = FALSE, quote = FALSE)
  matrix_script <- file.path(run_dir, "build_featurecounts_count_matrix.R")
  if (!file.copy(write_featurecounts_matrix_script(project), matrix_script)) stop("Cannot stage count matrix script.")
  scope <- ""
  design_path <- ""
  if (length(comparisons)) {
    source_design <- deseq_design_for_column(project, compare_col, model_cols, model_value, run_id)
    de_design <- safe_read_table(source_design, col_classes = "character")
    for (comparison in comparisons) deseq_validate_contrast(de_design, compare_col, reference, comparison)
    scope <- deseq_result_scope(compare_col, model_cols, model_value)
    design_path <- file.path(run_dir, "design_matrix.txt")
    if (!file.copy(source_design, design_path)) stop("Cannot stage DESeq2 model design.")
  }
  gsea_script <- ""
  if (length(genesets)) {
    gsea_script <- file.path(run_dir, "run_gseapy.py")
    if (!file.copy(write_gseapy_script(project, run_id), gsea_script)) stop("Cannot stage GSEA script.")
  }
  # Explicit lists remain JSON arrays even when only one comparison or library is selected.
  payload <- list(project = project$name, results_root = project$results_root %||% dirname(dirname(project$data_dir)),
    scripts = SCRIPTS_DIR, samples = samples_path, outdir = project$data_dir, paired = isTRUE(project$paired_end),
    adapter1 = adapter1, adapter2 = adapter2, min_length = min_length, feature = feature,
    star_index = res$star_index, gtf = res$gtf, strand_bed = strand_bed, genome = genome_species(project),
    matrix_script = matrix_script, r_runner = file.path(run_dir, "run-r.sh"), design = design_path,
    compare_col = compare_col, reference = reference, comparisons = as.list(comparisons), scope = scope,
    genesets = lapply(genesets, function(set) list(name = set, slug = clean_name(set, "geneset"))),
    gsea_runner = file.path(run_dir, "run-gsea.sh"), gsea_script = gsea_script,
    queue = Sys.getenv("CSL_RNA_NEXTFLOW_QUEUE", unset = "cpuq"),
    task_time = Sys.getenv("CSL_RNA_NEXTFLOW_TASK_TIME", unset = "12h"),
    star_time = Sys.getenv("CSL_RNA_NEXTFLOW_STAR_TIME", unset = "24h"))
  jsonlite::write_json(payload, file.path(run_dir, "params.json"), auto_unbox = TRUE, pretty = TRUE)
  list(path = run_dir, id = run_id, launcher = normalizePath(launcher, mustWork = TRUE), params = payload)
}

submit_rna_nextflow <- function(project, ...) {
  jobs <- job_history(project)
  if (rna_nextflow_active(jobs)) stop("This project already has an active RNA-seq Nextflow run.")
  native <- c("Cutadapt", "FastQC", "STAR", "featureCounts", "DESeq2", "GSEA")
  if (NROW(jobs) && all(c("step", "slurm_state") %in% names(jobs)) &&
      any(canonical_job_step(jobs$step) %in% native & jobs$slurm_state %in% active_slurm_states()))
    stop("Wait for the project's active RNA-seq jobs before submitting the full Nextflow run.")
  run <- rna_nextflow_prepare(project, ...)
  version <- Sys.getenv("CSL_RNA_NEXTFLOW_VERSION", unset = SAREK_NEXTFLOW_VERSION)
  controller_time <- Sys.getenv("CSL_RNA_NEXTFLOW_CONTROLLER_TIME", unset = "24:00:00")
  msg <- submit_sbatch(project, RNA_NEXTFLOW_STEP, file.path(run$path, "run.sh"),
    c(run$launcher, run$path, version, rna_nextflow_home()), "rna_nextflow", "Full RNA-seq workflow", sample = run$id,
    target = file.path(run$path, "trace.tsv"), reference = run$params$gtf,
    sbatch_options = c("--cpus-per-task=2", "--mem=4G", paste0("--time=", controller_time), paste0("--partition=", run$params$queue)), quote_argv = TRUE)
  list(message = msg, job_id = parse_sbatch_job_id(msg), path = run$path)
}
