app <- new.env(parent = globalenv())
sys.source("app.R", envir = app)

project <- list(analysis = "RNA-seq", analysis_key = "rna", counts_only = TRUE)
status <- data.frame(
  step = c("Design matrix", "DESeq2", "GSEA"),
  status = c("Complete", "Complete", "Active")
)
path <- tempfile(fileext = ".txt")
writeLines("A completed enrichment result", path)

manifest <- data.frame(
  step = c("DESeq2", "DESeq2", "GSEA", "GSEA", "GSEA", "GSEA"),
  job_id = c("100", "101", "102", "103", "104", ""),
  output_target = c("", "", path, path, path, path),
  time = format(Sys.time() - 60, "%Y-%m-%d %H:%M:%S"),
  input_mode = c(
    "treatment: treated vs control - model: ~ batch + treatment",
    "gene-name aggregated count matrix",
    "Hallmark; 1000 gene-set permutations",
    "Unfinished library",
    "Failed library",
    "Rejected library"
  )
)
jobs <- data.frame(
  job_id = c("100", "101", "102", "103", "104"),
  slurm_state = c("COMPLETED", "COMPLETED", "Finished or not in queue", "RUNNING", "FAILED")
)

draft <- app$project_methods_text(project, jobs, status, manifest)
stopifnot(
  grepl("supplied gene count matrix", draft, fixed = TRUE),
  grepl("model: ~ batch + treatment", draft, fixed = TRUE),
  grepl("Hallmark; 1000 gene-set permutations", draft, fixed = TRUE),
  !grepl("Unfinished library|Failed library|Rejected library|gene-name aggregated count matrix", draft),
  !nzchar(app$project_methods_text(project, data.frame(), status[1, ], data.frame()))
)

manifest$time[3] <- format(Sys.time() + 60, "%Y-%m-%d %H:%M:%S")
stale_draft <- app$project_methods_text(project, jobs, status, manifest)
stopifnot(!grepl("Hallmark", stale_draft, fixed = TRUE))

counts <- app$methods_sentence_for_step("featureCounts", data.frame(
  input_mode = c("STAR BAM; feature gene_name", "matrix build; feature gene_name"),
  reference = "/path/to/annotation.gtf"
), project)
stopped <- app$methods_sentence_for_step("Cutadapt", data.frame(
  command = "sbatch ./qsub_cutadapt_PE.sh 20 TAC GTG out"
), project)
stopifnot(
  grepl("GTF feature attribute was gene_name", counts, fixed = TRUE),
  grepl("annotation.gtf", counts, fixed = TRUE),
  !grepl("/path/to", counts, fixed = TRUE),
  grepl("20 bp minimum read length with adapter sequence TAC and GTG", stopped, fixed = TRUE)
)
unlink(path)

cat("Methods draft includes completed tools and recorded settings only.\n")
