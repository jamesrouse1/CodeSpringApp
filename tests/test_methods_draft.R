app <- new.env(parent = globalenv())
sys.source("app.R", envir = app)

project <- list(analysis = "RNA-seq", analysis_key = "rna", counts_only = TRUE)
status <- data.frame(
  step = c("Design matrix", "DESeq2", "GSEA"),
  status = c("Complete", "Complete", "Active")
)
path <- tempfile(fileext = ".txt")
writeLines("A completed enrichment result", path)
deseq_path <- tempfile(fileext = ".txt")
writeLines("gene\tlog2FoldChange\tMLE_log2FoldChange", deseq_path)


manifest <- data.frame(
  step = c("DESeq2", "DESeq2", "GSEA", "GSEA", "GSEA", "GSEA"),
  job_id = c("100", "101", "102", "103", "104", ""),
  output_target = c(deseq_path, "", path, path, path, path),
  command = c("", "", "bash run_gseapy_pathway_test.sh", "", "", ""),
  time = format(Sys.time() - 60, "%Y-%m-%d %H:%M:%S"),
  input_mode = c(
    "treatment: treated vs control - model: ~ batch + treatment",
    "gene-name aggregated count matrix",
    "treatment: treated vs control - MSigDB_Hallmark_2020",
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
  grepl("submitted model ~ batch + treatment", draft, fixed = TRUE),
  grepl("apeglm [2]", draft, fixed = TRUE),
  grepl("GSEApy [3, 4]", draft, fixed = TRUE),
  grepl("MSigDB_Hallmark_2020 [5] for treated versus control", draft, fixed = TRUE),
  grepl("https://doi.org/10.1186/s13059-014-0550-8", draft, fixed = TRUE),
  !grepl("apeglm", app$project_methods_text(project, data.frame(), status[1:2, ], data.frame()), fixed = TRUE),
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
  grepl("GTF attribute gene_name", counts, fixed = TRUE),
  grepl("annotation.gtf", counts, fixed = TRUE),
  !grepl("/path/to", counts, fixed = TRUE),
  grepl("minimum retained read length of 20 bp with R1 and R2 adapter sequences TAC and GTG", stopped, fixed = TRUE)
)
legacy_embedding <- data.frame(step = "Normalize, PCA & UMAP", status = "Complete")
app$scrna_source_is_processed_object <- function(project) TRUE
stopifnot(!nzchar(app$project_methods_text(list(analysis_key = "scrna"), data.frame(), legacy_embedding, data.frame())))
editor <- app$design_form_table_ui(data.frame(include = TRUE, sample = "sample_a", filename = "reads.fq.gz", status = "ready", treatment = "test"))
header <- editor$children[[1]]$children[[1]]$children[[1]]
stopifnot(identical(tail(header$children[[1]], 1)[[1]]$children[[1]], "Include"))
unlink(c(path, deseq_path))

cat("Methods draft includes completed tools and recorded settings only.\n")
