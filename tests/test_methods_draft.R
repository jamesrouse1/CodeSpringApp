app <- new.env(parent = globalenv())
sys.source("app.R", envir = app)

project <- list(analysis = "RNA-seq", analysis_key = "rna", counts_only = TRUE)
status <- data.frame(
  step = c("Design matrix", "DESeq2", "GSEA"),
  status = c("Complete", "Complete", "Active")
)
path <- tempfile(fileext = ".txt")
writeLines(c("Term,Ranking", "test,DESeq2 Wald statistic"), path)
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

# CUT&RUN settings must come from its saved run and comparison outputs.
cutrun <- list(analysis_key = "cutrun", data_dir = tempfile(), cutrun_backend = "nfcore")
dir.create(cutrun$data_dir)
cutrun_paths <- app$cutrun_nfcore_controller_paths(cutrun, "nfcore_cutandrun")
dir.create(dirname(cutrun_paths$params_path), recursive = TRUE)
jsonlite::write_json(list(fasta = "/reference/GRCm39.primary_assembly.genome.fa", peakcaller = "seacr,macs2",
  normalisation_mode = "Spikein", use_control = TRUE), cutrun_paths$params_path, auto_unbox = TRUE)
nf_text <- app$methods_sentence_for_step("nf-core/cutandrun", data.frame(), cutrun)
stopifnot(grepl("aligned to GRCm39", nf_text), grepl("normalized using spike-in", nf_text),
  grepl("SEACR and MACS2 using matched controls", nf_text), !grepl("/reference|GENCODE|per million", nf_text))
unlink(cutrun_paths$params_path)
stopifnot(!grepl("Coverage|aligned to|called with", app$methods_sentence_for_step("nf-core/cutandrun", data.frame(), cutrun)))
peak_rows <- data.frame(output_target = file.path(cutrun$data_dir, "_COMPLETE"))
writeLines(c("normalization", "genomic background bins"), file.path(cutrun$data_dir, "normalization_factors.tsv"))
peak_text <- app$methods_sentence_for_step("Differential Peaks", peak_rows, cutrun)
qc_text <- app$methods_sentence_for_step("Peak QC", data.frame(), cutrun)
stopifnot(grepl("genomic background bins", peak_text), grepl("peaks called in each sample", qc_text),
  grepl("10,000 divided by", app$methods_sentence_for_step("Bowtie2", data.frame(input_mode = "raw reads Spikein"), cutrun)))
unlink(cutrun$data_dir, recursive = TRUE)

# Historical expression-based GSEA used the same script name as the Wald worker.
writeLines(c("Term,NES", "test,1.5"), path)
stopifnot(!grepl("Wald statistic", app$methods_enrichment_paragraph(manifest[3L, ], function(key, label) label), fixed = TRUE))

# Use fitted parameters from this job only. This contrast dropped an invariant batch.
record <- data.frame(job_id = "100", comparison = "treated", reference = "control", n_comparison = 3,
  n_reference = 4, model = "~treatment", minimum_total = 10, fdr = 0.05, deseq2_version = "1.48.2", apeglm_version = "1.30.0")
record_path <- paste0(deseq_path, ".methods.tsv")
write.table(record, record_path, sep = "\t", row.names = FALSE)
Sys.setFileTime(record_path, Sys.time() - 120)
printed <- app$methods_deseq_paragraph(manifest[1L, ], project, function(key, label) label)
stopifnot(grepl("DESeq2 1.48.2", printed, fixed = TRUE), grepl("treated (n = 3) versus control (n = 4) with model ~treatment", printed, fixed = TRUE),
  grepl("fewer than 10 total counts", printed, fixed = TRUE), grepl("median-of-ratios", printed, fixed = TRUE),
  grepl("adjusted P < 0.05", printed, fixed = TRUE), !grepl("batch", printed, fixed = TRUE))
record$job_id <- "999"
write.table(record, record_path, sep = "\t", row.names = FALSE)
Sys.setFileTime(record_path, Sys.time() - 120)
stopifnot(!grepl("1.48.2", app$methods_deseq_paragraph(manifest[1L, ], project, function(key, label) label), fixed = TRUE))

gsea_record <- data.frame(job_id = "102", comparison = "treated", reference = "control", min_size = 15, max_size = 500,
  permutation_num = 1000, seed = 8, gseapy_version = "1.1.4", genome = "mouse")
write.table(gsea_record, paste0(path, ".methods.tsv"), sep = "\t", row.names = FALSE)
Sys.setFileTime(paste0(path, ".methods.tsv"), Sys.time() - 120)
enrichment <- app$methods_enrichment_paragraph(manifest[3L, ], function(key, label) label)
stopifnot(grepl("GSEApy 1.1.4", enrichment), grepl("15–500 overlapping genes", enrichment),
  grepl("1,000 gene-set permutations", enrichment), grepl("human orthologs", enrichment))

counts <- app$methods_sentence_for_step("featureCounts", data.frame(
  input_mode = c("STAR BAM; feature gene_name", "matrix build; feature gene_name"),
  reference = "/path/to/annotation.gtf"
), project)
stopped <- app$methods_sentence_for_step("Cutadapt", data.frame(
  command = "sbatch ./qsub_cutadapt_PE.sh 20 TAC GTG out"
), project)
tmp <- tempfile()
dir.create(tmp)
star_bam <- file.path(tmp, "AAligned.sortedByCoord.out.bam")
file.create(star_bam)
writeLines(c("STAR version=2.7.10a", "STAR --outFilterMultimapNmax 2 --outFilterMismatchNmax 2"), file.path(tmp, "ALog.out"))
alignment <- app$methods_sentence_for_step("STAR", data.frame(output_target = star_bam, input_mode = "trimmed reads",
  command = "qsub_star_PE.sh", reference = "GRCh38 / GENCODE v50"), project)
count_table <- file.path(tmp, "A_counts.txt")
writeLines('# Program:featureCounts v2.0.8; Command:"featureCounts" "-p" "--countReadPairs" "-Q" "12" "-t" "exon" "-g" "gene_id" "-s" "2"', count_table)
writeLines('Fraction of reads explained by "1++,1--,2+-,2-+": 0.20', file.path(tmp, "A_strand.txt"))
counting <- app$methods_sentence_for_step("featureCounts", data.frame(output_target = count_table), project)
qc_report <- file.path(tmp, "A_fastqc.html")
file.create(qc_report)
writeLines("#Fastq_screen version: 0.15.3\t#Aligner: bowtie2", file.path(tmp, "A_screen.txt"))
screen <- app$methods_sentence_for_step("FastQC", data.frame(output_target = qc_report, input_mode = "raw reads"), project)
stopifnot(
  grepl("STAR 2.7.10a", alignment, fixed = TRUE), grepl("trimmed paired-end reads", alignment, fixed = TRUE),
  grepl("2 mismatches and at most 2 mapping loci", alignment, fixed = TRUE),
  grepl("featureCounts 2.0.8", counting, fixed = TRUE), grepl("Read pairs were assigned to exons", counting, fixed = TRUE),
  grepl("minimum mapping quality of 12", counting, fixed = TRUE), grepl("reverse-stranded", counting), grepl("RSeQC", counting),
  grepl("FastQ Screen 0.15.3", screen, fixed = TRUE),
  grepl("GTF attribute gene_name", counts, fixed = TRUE),
  grepl("annotation.gtf", counts, fixed = TRUE),
  !grepl("/path/to", counts, fixed = TRUE),
  grepl("minimum retained read length of 20 bp with R1 and R2 adapter sequences TAC and GTG", stopped, fixed = TRUE)
)
legacy_embedding <- data.frame(step = "Normalize, PCA & UMAP", status = "Complete")
cluster_root <- tempfile("cluster_methods_")
dir.create(file.path(cluster_root, "tables"), recursive = TRUE)
cluster_table <- file.path(cluster_root, "tables", "cluster_methods.tsv")
cluster_marker <- file.path(cluster_root, "_STAGE_CLUSTER_COMPLETE")
rows <- data.frame(output_target = cluster_marker, time = format(Sys.time() - 60, "%Y-%m-%d %H:%M:%S"))
settings <- data.frame(engine = "Scanpy", engine_version = "1.11.5", normalization = "counts",
  integration = "scvi", batch_key = "capture_id", n_features = 8000, graph_dimensions = 15, n_neighbors = 10,
  algorithm = "Leiden", resolution = 0.4, umap_min_dist = 0.3, umap_spread = 1, umap_seed = 1234)
utils::write.table(settings, cluster_table, sep = "\t", quote = FALSE, row.names = FALSE)
writeLines("complete", cluster_marker)
cluster_text <- function() app$methods_sentence_for_step("Normalize, PCA & UMAP", rows, list(analysis_key = "scrna"))
text <- cluster_text()
stopifnot(all(vapply(c("Scanpy 1.11.5", "raw counts from 8000 genes", "scVI", "capture_id",
  "15 latent dimensions", "k = 10", "Leiden at resolution 0.4", "minimum distance of 0.3"),
  grepl, logical(1), x = text, fixed = TRUE)), !grepl("principal component|PCA", text))
settings$integration <- "none"
settings$normalization <- settings$batch_key <- ""
utils::write.table(settings, cluster_table, sep = "\t", quote = FALSE, row.names = FALSE)
writeLines("complete", cluster_marker)
text <- cluster_text()
stopifnot(grepl("15 uncorrected principal components", text), !grepl("normalized|scVI|capture_id", text))
Sys.setFileTime(cluster_table, Sys.time() - 3600)
stopifnot(!grepl("Leiden|0.3|1.11.5", cluster_text()))
unlink(cluster_root, recursive = TRUE)
app$scrna_source_is_processed_object <- function(project) TRUE
stopifnot(!nzchar(app$project_methods_text(list(analysis_key = "scrna"), data.frame(), legacy_embedding, data.frame())))
# Only report analyses and settings recorded by the completed stage.
root <- tempfile("scrna_methods_")
dir.create(file.path(root, "tables"), recursive = TRUE)
stage <- function(name, data = list(), summary = NULL) {
  marker <- file.path(root, paste0("_STAGE_", toupper(name), "_COMPLETE"))
  for (file in names(data)) {
    utils::write.table(data[[file]], file.path(root, "tables", file), sep = "\t", row.names = FALSE, quote = FALSE)
  }
  if (!is.null(summary)) writeLines(summary, file.path(root, "run_summary.txt"))
  writeLines("complete", marker)
  data.frame(output_target = marker, time = format(Sys.time() - 5, "%Y-%m-%d %H:%M:%S"),
    input_mode = paste(name, "scanpy lognormalize none"))
}
sc <- list(analysis_key = "scrna")
annotation <- stage("annotate", summary = "annotation_source: cluster ID (no annotation supplied)")
stopifnot(!nzchar(app$methods_sentence_for_step("Annotate & markers", annotation, sc)))
annotation <- stage("annotate", summary = "annotation_source: marker-list cluster scoring (cell_type)")
stopifnot(grepl("highest average expression", app$methods_sentence_for_step("Annotate & markers", annotation, sc)))
qc <- stage("qc", list(
  qc_cutoffs_applied.tsv = data.frame(min_features = 100, min_counts = 0, prefilter_min_counts = 200),
  doublet_summary_by_capture.tsv = data.frame(method = c("scrublet", "other"), note = c("", "skipped"), removed_doublets = c(2, 0)),
  qc_summary_by_sample.tsv = data.frame(cells_after_qc_and_doublets = c(120, 30))))
reported <- app$methods_sentence_for_step("QC & doublets", qc, sc)
stopifnot(all(vapply(c("Scrublet", "150 cells", "200 UMIs"), grepl, logical(1), x = reported)))
de <- stage("differential", list(differential_jobs.tsv =
  data.frame(status = "prepared", cell_result_file = "cell_level_Wilcoxon__a.tsv")))
reported <- app$methods_sentence_for_step("Differential expression", de, sc)
stopifnot(grepl("Wilcoxon rank-sum", reported), !grepl("DESeq2", reported))
de <- stage("differential", list(differential_results_manifest.tsv =
  data.frame(pseudobulk_status = "skipped", cell_result_file = "cell_level_Wilcoxon__a.tsv")))
reported <- app$methods_sentence_for_step("Differential expression", de, sc)
stopifnot(grepl("Wilcoxon", reported), !grepl("DESeq2", reported))
de <- stage("differential", list(differential_results_manifest.tsv =
  data.frame(pseudobulk_status = "complete", cell_result_file = "")))
reported <- app$methods_sentence_for_step("Differential expression", de, sc)
stopifnot(grepl("summed by sample", reported), !grepl("Wilcoxon", reported))
pathway <- stage("pathway", list(pathway_source__test.tsv = data.frame(rank_method = "DESeq2 Wald statistic",
  species = "mouse", pathway_library = "MSigDB_Hallmark_2020", source_url = "https://maayanlab.cloud/Enrichr/")))
reported <- app$methods_sentence_for_step("Pathway analysis", pathway, sc)
stopifnot(all(vapply(c("Hallmark", "Wald", "orthologs"), grepl, logical(1), x = reported)))
external <- list(analysis_key = "rna", analysis = "RNA-seq", external_results = TRUE)
stopifnot(!nzchar(app$project_methods_text(external, data.frame(), status, data.frame())))
unlink(root, recursive = TRUE)
editor <- app$design_form_table_ui(data.frame(include = TRUE, sample = "sample_a", filename = "reads.fq.gz", status = "ready", treatment = "test"))
header <- editor$children[[1]]$children[[1]]$children[[1]]
stopifnot(identical(tail(header$children[[1]], 1)[[1]]$children[[1]], "Include"))
unlink(c(path, deseq_path, paste0(path, ".methods.tsv"), record_path))
unlink(tmp, recursive = TRUE)

cat("Methods draft includes completed tools and recorded settings only.\n")
