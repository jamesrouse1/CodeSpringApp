methods_recorded_values <- function(rows, column) {
  values <- trimws(as.character(rows[[column]]))
  unique(values[!is.na(values) & nzchar(values)])
}

methods_completed_run_rows <- function(manifest, jobs) {
  if (!NROW(manifest) || !all(c("step", "job_id") %in% names(manifest))) return(data.frame())
  manifest$job_id <- trimws(as.character(manifest$job_id))
  manifest <- manifest[!is.na(manifest$job_id) & nzchar(manifest$job_id), , drop = FALSE]
  if (!NROW(manifest)) return(manifest)
  targets <- if ("output_target" %in% names(manifest)) as.character(manifest$output_target) else rep("", NROW(manifest))
  states <- rep("", NROW(manifest))
  if (all(c("job_id", "slurm_state") %in% names(jobs))) {
    jobs <- jobs[!duplicated(jobs$job_id, fromLast = TRUE), , drop = FALSE]
    states <- toupper(trimws(as.character(jobs$slurm_state[match(manifest$job_id, jobs$job_id)])))
    states[is.na(states)] <- ""
  }
  target_info <- file.info(targets)
  saved_output <- !is.na(target_info$size) & !target_info$isdir &
    (target_info$size > 0 | startsWith(basename(targets), "_STAGE_") | basename(targets) == "_COMPLETE")
  if ("time" %in% names(manifest)) {
    submitted <- suppressWarnings(as.POSIXct(manifest$time, format = "%Y-%m-%d %H:%M:%S"))
    saved_output <- saved_output & (is.na(submitted) | (!is.na(target_info$mtime) & target_info$mtime >= submitted))
  }
  # Confirm a run using either the scheduler or a result written since submission
  # when Slurm no longer has a state for that job.
  completed <- states %in% c("COMPLETED", "COMPLETED+", "CD") |
    (states %in% c("", "FINISHED OR NOT IN QUEUE") & saved_output)
  mode <- if ("input_mode" %in% names(manifest)) as.character(manifest$input_mode) else rep("", NROW(manifest))
  preparation <- canonical_job_step(manifest$step) == "DESeq2" & mode %in% "gene-name aggregated count matrix"
  completed <- manifest[which(completed & !preparation), , drop = FALSE]
  targets <- trimws(as.character(completed$output_target %||% rep("", NROW(completed))))
  # Reruns can replace the same file. Describe its last completed producer.
  completed[!(!is.na(targets) & nzchar(targets) & duplicated(targets, fromLast = TRUE)), , drop = FALSE]
}


methods_join <- function(values) {
  values <- unique(unname(values))
  if (length(values) < 2L) return(paste(values, collapse = ""))
  paste(paste(head(values, -1L), collapse = ", "), tail(values, 1L), sep = " and ")
}

methods_matches <- function(values, pattern) {
  Filter(length, regmatches(values, regexec(pattern, values, perl = TRUE)))
}

methods_references_from_runs <- function(rows) {
  refs <- methods_recorded_values(rows, "reference")
  # Local paths are implementation details. Preserve the useful file name.
  paths <- startsWith(refs, "/") | startsWith(refs, "~/")
  refs[paths] <- basename(refs[paths])
  unique(refs)
}

methods_deseq_paragraph <- function(rows, project, cite) {
  modes <- methods_recorded_values(rows, "input_mode")
  comparisons <- vapply(methods_matches(modes, "^(?:model subset: (.*?) — )?(.*?): (.+?) vs (.+?)(?: - gene-name aggregated counts)?(?: - model: (~ .+))?$"),
    function(hit) {
      paste0(hit[4], " versus ", hit[5], " (", hit[3], ")",
        if (nzchar(hit[2])) paste0(" in the ", hit[2], " subset"),
        if (nzchar(hit[6])) paste0(" with the submitted model ", hit[6]))
    }, character(1))
  if (!length(comparisons) && nzchar(project$data_dir %||% "")) {
    catalog <- completed_deseq_comparison_catalog(project)
    if (NROW(catalog)) comparisons <- paste(catalog$comparison, "versus", catalog$reference)
  }
  models <- vapply(methods_matches(modes, " - model: (~ .+)$"), function(hit) hit[2], character(1))
  files <- methods_recorded_values(rows, "output_target")
  shrunk <- any(vapply(files, function(path) {
    if (!file.exists(path) || dir.exists(path)) return(FALSE)
    header <- tryCatch(readLines(path, n = 1L, warn = FALSE), error = function(e) character())
    any(grepl("(^|\t)\"?MLE_log2FoldChange\"?(\t|$)", header, perl = TRUE))
  }, logical(1)))
  tested <- length(models) || shrunk
  paste0("Differential expression was assessed using ", cite("deseq2", "DESeq2"),
    if (length(comparisons)) paste0(" for ", methods_join(comparisons)), ".",
    if (tested) " Wald-test P values were adjusted for multiple testing using the Benjamini–Hochberg procedure.",
    if (shrunk) paste0(" Log₂ fold changes were shrunken using ", cite("apeglm", "apeglm"), " for effect-size estimation."))
}

methods_enrichment_paragraph <- function(rows, cite) {
  modes <- methods_recorded_values(rows, "input_mode")
  refs <- methods_references_from_runs(rows)
  contrasts <- methods_matches(modes, "^(?:(.*?) — )?(.*?): (.+?) vs (.+?) - (.+)$")
  rank_script <- grepl("run_gseapy_pathway_", methods_recorded_values(rows, "command"), fixed = TRUE)
  # The older output layout also contains Enrichr and legacy GSEA results.
  # Claim a Wald ranking only when the runner in the manifest identifies it.
  wald <- length(rank_script) > 0L && all(rank_script)
  intro <- if (wald) {
    paste0("Genes were ranked by their signed DESeq2 Wald statistics and analyzed by ",
      cite(c("gsea", "gseapy"), "preranked gene set enrichment in GSEApy"))
  } else {
    paste0("Gene set enrichment was performed with ", cite("gseapy", "GSEApy"))
  }
  databases <- unique(c(refs, vapply(contrasts, function(hit) hit[6], character(1))))
  database_text <- vapply(databases, function(database) {
    if (grepl("^(MSigDB_)?Hallmark(?:_|$)", database, ignore.case = TRUE, perl = TRUE)) {
      return(cite("msigdb", database))
    }
    if (database %in% GSEAPY_GENESET_OPTIONS) cite("enrichr", database) else database
  }, character(1))
  if (length(contrasts)) {
    labels <- vapply(contrasts, function(hit) {
      paste0(hit[4], " versus ", hit[5], if (nzchar(hit[2])) paste0(" in the ", hit[2], " subset"))
    }, character(1))
    library_by_contrast <- split(vapply(contrasts, function(hit) hit[6], character(1)), factor(labels, levels = unique(labels)))
  } else library_by_contrast <- list()
  settings <- if (length(library_by_contrast)) {
    vapply(names(library_by_contrast), function(comparison) {
      libs <- library_by_contrast[[comparison]]
      paste(methods_join(database_text[match(libs, databases)]), "for", comparison)
    }, character(1))
  } else database_text
  paste0(intro, ".", if (length(settings)) paste0(" The analysis used ", methods_join(settings), "."))
}

methods_single_cell_engine <- function(modes, cite) {
  engines <- vapply(methods_matches(modes, "^[a-z_]+ (seurat|scanpy)(?: |$)"),
    function(hit) hit[2], character(1))
  vapply(unique(engines), function(engine) {
    cite(engine, if (engine == "seurat") "Seurat" else "Scanpy")
  }, character(1))
}


methods_qc_sidecar <- function(rows, filename) {
  if (!all(c("output_target", "time") %in% names(rows))) return(data.frame())
  markers <- rows[which(basename(rows$output_target) == "_STAGE_QC_COMPLETE"), , drop = FALSE]
  if (NROW(markers) != 1L) return(data.frame())
  marker <- markers$output_target[[1]]
  path <- file.path(dirname(marker), "tables", filename)
  submitted <- suppressWarnings(as.POSIXct(markers$time[[1]], format = "%Y-%m-%d %H:%M:%S"))
  stamp <- file.mtime(path)
  completed <- file.mtime(marker)
  if (anyNA(c(submitted, stamp, completed)) || stamp < submitted || stamp > completed) return(data.frame())
  tryCatch(utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) data.frame())
}

methods_qc_details <- function(rows, cite) {
  filtered <- methods_qc_sidecar(rows, "feature_filtering_by_sample.tsv")
  cutoffs <- methods_qc_sidecar(rows, "qc_cutoffs_applied.tsv")
  if (NROW(cutoffs) != 1L) cutoffs <- data.frame()
  criterion <- function(column, label, unit) {
    value <- suppressWarnings(as.numeric(cutoffs[[column]]))
    if (length(value) == 1L && is.finite(value) && value > 0) paste(label, value, unit)
  }
  thresholds <- c(
    criterion("min_features", "a minimum of", "detected genes"),
    criterion("min_counts", "a minimum of", "UMIs"),
    criterion("max_features", "a maximum of", "detected genes"),
    criterion("max_percent_mt", "a maximum mitochondrial fraction of", "percent")
  )
  genes <- unique(suppressWarnings(as.numeric(filtered$min_cells_per_gene)))
  doublets <- methods_qc_sidecar(rows, "doublet_summary_by_capture.tsv")
  algorithms <- if (all(c("method", "note") %in% names(doublets))) {
    unique(doublets$method[is.na(doublets$note) | !nzchar(trimws(doublets$note))])
  } else character()
  methods <- c(
    if ("scDblFinder" %in% algorithms) cite("scdblfinder", "scDblFinder"),
    if ("Scrublet" %in% algorithms) cite("scrublet", "Scrublet")
  )
  paste0(
    if (length(thresholds)) paste0(" Cell-level filters used ", methods_join(thresholds), " per cell."),
    if (length(genes) == 1L && is.finite(genes) && genes > 0) paste0(" Genes detected in fewer than ", genes, " cells per sample were excluded."),
    if (length(methods)) paste0(" Doublets were identified using ", methods_join(methods), "."),
    if (length(methods) && any(doublets$removed_doublets > 0, na.rm = TRUE)) " Predicted doublets were removed."
  )
}

methods_sentence_for_step <- function(step, rows, project, cite = function(key, label) label) {
  refs <- methods_references_from_runs(rows)
  modes <- methods_recorded_values(rows, "input_mode")
  reads <- methods_join(unique(sub("^((?:raw|trimmed)(?: (?:paired-end|single-end))?).*$", "\\1",
    grep("^(raw|trimmed) ", modes, value = TRUE), perl = TRUE)))
  read_text <- if (nzchar(reads)) paste("using", reads, "reads") else ""
  reference <- function() {
    if (!length(refs)) return("")
    labels <- vapply(refs, function(ref) {
      if (grepl("GENCODE|^gencode[._]", ref, ignore.case = TRUE)) cite("gencode", ref) else ref
    }, character(1))
    paste0(" The reference was ", methods_join(labels), ".")
  }
  engines <- function() {
    labels <- methods_single_cell_engine(modes, cite)
    if (length(labels)) paste("using", methods_join(labels)) else ""
  }
  peak_thresholds <- function() {
    vals <- vapply(methods_matches(modes, "(?:^| )q(?:=| )([0-9.eE+-]+)(?: |$)"), function(hit) hit[2], character(1))
    if (length(vals)) paste0(" Peak calling used ", if (length(unique(vals)) == 1L) "a q-value threshold of " else "q-value thresholds of ",
      methods_join(vals), ".") else ""
  }
  with_period <- function(...) paste0(paste(Filter(nzchar, c(...)), collapse = " "), ".")

  switch(step,
    "Cutadapt" = {
      commands <- methods_recorded_values(rows, "command")
      args <- methods_matches(commands, "qsub_cutadapt_(PE|SE)\\.sh['\"]?[[:space:]]+['\"]?([0-9]+)['\"]?[[:space:]]+['\"]?([A-Za-z]+)['\"]?(?:[[:space:]]+['\"]?([A-Za-z]+)['\"]?)?")
      settings <- vapply(args, function(hit) {
        adapters <- c(hit[4], if (hit[2] == "PE" && nzchar(hit[5])) hit[5])
        paste0("a minimum retained read length of ", hit[3], " bp with ",
          if (length(adapters) > 1L) "R1 and R2 adapter sequences " else "adapter sequence ",
          methods_join(adapters))
      }, character(1))
      with_period("Adapter sequences were removed with", cite("cutadapt", "Cutadapt"),
        if (length(settings)) paste("using", methods_join(settings)) else "")
    },
    "FastQC" = with_period("Read quality was assessed with", cite("fastqc", "FastQC"), read_text),
    "STAR" = paste0(with_period("Splice-aware alignment was performed with", cite("star", "STAR"), read_text), reference()),
    "featureCounts" = {
      attrs <- unique(sub("^.*feature[[:space:]]+", "", grep("(^|;)[[:space:]]*feature[[:space:]]+", modes, value = TRUE)))
      paste0("Gene-level counts were obtained with ", cite("featurecounts", "featureCounts"), ".",
        if (length(attrs)) paste0(" Reads were assigned using the GTF attribute ", methods_join(attrs), "."),
        reference())
    },
    "RSEM (optional)" = paste0(with_period("Transcript and gene abundance were estimated with", cite("rsem", "RSEM"), read_text), reference()),
    "Kallisto (optional)" = paste0(with_period("Transcript abundance was estimated by pseudoalignment with", cite("kallisto", "kallisto"), read_text), reference()),
    "DESeq2" = methods_deseq_paragraph(rows, project, cite),
    "GSEA" = methods_enrichment_paragraph(rows, cite),
    "Bowtie2" = {
      tracks <- if (is_atac_project(project) || is_chip_project(project)) {
        " Duplicate fragments were removed, and coverage tracks were normalized to counts per million mapped reads."
      } else ""
      paste0(with_period("Reads were aligned with", cite("bowtie2", "Bowtie 2"), read_text), reference(), tracks)
    },
    "MACS2 Peaks" = {
      method <- cite("macs", "MACS2")
      if (is_chip_project(project)) paste0("ChIP–seq peaks were called with ", method, " using matched input controls.", peak_thresholds())
      else paste0("ATAC–seq peaks were called with ", method, " after Tn5-aware shifting. Peaks were annotated with ",
        cite("homer", "HOMER"), ".", peak_thresholds())
    },
    "MACS2 (optional)" = paste0("CUT&RUN peaks were called with ", cite("macs", "MACS2"), ".", peak_thresholds()),
    "Peak Annotation" = paste0("Peaks were annotated to nearby genomic features using ", cite("homer", "HOMER"), "."),
    "SEACR" = {
      settings <- vapply(methods_matches(modes, "^([^ ]+) (non|norm) (stringent|relaxed)$"),
        function(hit) paste0(hit[4], " stringency on ", hit[2], " tracks (", hit[3], " mode)"), character(1))
      paste0("Enriched CUT&RUN regions were identified from fragment bedGraphs with ", cite("seacr", "SEACR"), ".",
        if (length(settings)) paste0(" Peak calling used ", methods_join(settings), "."))
    },
    "Peak QC" = paste0("Consensus intervals were assembled with ", cite("bedtools", "BEDTools"),
      " and used to calculate the fraction of reads in peaks."),
    "Peak Overlap" = paste0("Shared peak intervals were obtained by intersecting peak sets with ", cite("bedtools", "BEDTools"), "."),
    "Differential Peaks" = {
      outcome <- if (is_atac_project(project)) "accessibility" else "binding"
      fit <- cite(c("diffbind", "deseq2"), "DiffBind with DESeq2")
      settings <- vapply(methods_matches(modes, "^.+?\\s*;\\s*(.+?)\\s*; minimum ([0-9]+) peaks/sample; consensus support ([0-9]+)$"),
        function(hit) paste0(hit[2], " peaks with at least ", hit[3],
          " peaks per sample and consensus support from at least ", hit[4],
          if (hit[4] == "1") " replicate" else " replicates"), character(1))
      paste0("Differential ", outcome, " was tested with ", fit, ".",
        if (length(settings)) paste0(" The analysis used ", methods_join(settings), "."))
    },
    "nf-core/cutandrun" = {
      paths <- tryCatch(cutrun_nfcore_controller_paths(project, "nfcore_cutandrun"), error = function(e) NULL)
      record <- if (!is.null(paths)) sarek_read_key_value_file(paths$submission_record) else character()
      version <- methods_recorded_values(list(version = unname(record["pipeline_version"])), "version")
      paste0("CUT&RUN reads were processed using the ", cite(c("cutandrun", "nfcore", "nextflow"), "nf-core/cutandrun workflow"),
        if (length(version)) paste(" version", version[[1]]), ".")
    },
    "Alignment & counting" = {
      versions <- vapply(methods_matches(modes, "CellRanger/([0-9.]+)"), function(hit) hit[2], character(1))
      tool <- paste0("Cell Ranger", if (length(versions)) paste(" version", methods_join(versions)))
      paste0("Reads were aligned and quantified independently for each library with ", cite("cellranger", tool),
        " to generate filtered feature-barcode count matrices.", reference())
    },
    "QC & doublets" = paste0(with_period("Cells and genes were filtered using expression-based quality control metrics", engines()),
      methods_qc_details(rows, cite)),
    "Normalize & PCA" = {
      selected <- sub("^preprocess (seurat|scanpy) ([^ ]+).*$", "\\2", grep("^preprocess (seurat|scanpy) ", modes, value = TRUE))
      normalization <- if (length(selected) && all(selected == "sct")) {
        paste("normalized with", cite("sct", "SCTransform"))
      } else if (length(selected) && all(selected == "lognormalize")) {
        "library-size normalized and log-transformed"
      } else "normalized"
      with_period(paste("Expression counts were", normalization,
        "and reduced by principal component analysis"), engines())
    },
    "Normalize, PCA & UMAP" =, "UMAP & clustering" = {
      paste0(with_period("Cells were grouped by graph-based clustering", engines()),
        " A two-dimensional embedding was generated with ", cite("umap", "UMAP"), ".")
    },
    "Annotate & markers" = with_period("Cell populations were annotated", engines()),
    "Signature scoring" = with_period("Gene signatures were scored from normalized expression at single-cell resolution", engines()),
    "Differential expression" = with_period("Differential expression was evaluated between the selected single-cell groups", engines()),
    "Pathway analysis" = paste0("Ranked pathway enrichment was computed using fgseaMultilevel in ", cite("fgsea", "fgsea"), "."),
    "SCENIC" = paste0("Transcription factor regulons were inferred with ", cite(c("scenic", "pyscenic"), "pySCENIC"),
      " and regulon activity was scored per cell with AUCell.",
      if (length(refs)) paste0(" Motif-ranking references included ", methods_join(refs), ".")),
    ""
  )
}

project_methods_document <- function(project, jobs = job_history(project), status = project_status(project, jobs = jobs),
                                     manifest = read_run_manifest(project)) {
  completed <- canonical_job_step(status$step[status$status %in% c("Complete", "Completed, Deleted")])
  runs <- methods_completed_run_rows(manifest, jobs)
  run_steps <- canonical_job_step(runs$step)
  single_cell <- is_scrna_project(project)
  if (single_cell && scrna_source_is_processed_object(project)) {
    # Existing embeddings and annotations can make these stages look ready.
    # Imported results are not evidence that the app performed these analyses.
    completed <- intersect(completed, run_steps)
  }
  inferred <- unique(c(completed, run_steps))
  order <- pipeline_order(project)
  if (single_cell) {
    order <- append(order, "Normalize & PCA", after = match("PCA preview", order))
    order <- c(order, "UMAP & clustering", "SCENIC")
  }
  if (is_atac_project(project)) order <- c(order, "Peak Annotation")
  steps <- intersect(order, inferred)

  citations <- character()
  cite <- function(key, label) {
    citations <<- unique(c(citations, key))
    paste0(label, " [", paste(match(key, citations), collapse = ", "), "]")
  }
  groups <- list(
    "Sequencing data processing" = c("Cutadapt", "FastQC", "STAR", "featureCounts", "Bowtie2", "RSEM (optional)", "Kallisto (optional)", "Alignment & counting", "nf-core/cutandrun"),
    "Peak calling and differential analysis" = c("SEACR", "Peak QC", "MACS2 Peaks", "MACS2 (optional)", "Peak Overlap", "Peak Annotation", "Differential Peaks"),
    "Single-cell quality control and clustering" = c("QC & doublets", "Normalize & PCA", "Normalize, PCA & UMAP", "UMAP & clustering"),
    "Cell annotation and signature scoring" = c("Annotate & markers", "Signature scoring"),
    "Differential gene expression" = c("DESeq2", "Differential expression"),
    "Pathway enrichment" = c("GSEA", "Pathway analysis"),
    "Regulon activity analysis" = "SCENIC"
  )
  # Number references in manuscript order, independently of the UI order.
  sections <- lapply(groups, function(known_steps) {
    prose <- vapply(intersect(known_steps, steps), function(step) {
      methods_sentence_for_step(step, runs[run_steps == step, , drop = FALSE], project, cite)
    }, character(1))
    paste(Filter(nzchar, prose), collapse = " ")
  })
  sections <- Filter(nzchar, sections)
  if (!length(sections)) return(list(sections = list(), references = list()))
  if (isTRUE(project$counts_only)) {
    sections <- c(list("Analysis inputs" = "The analysis started from a supplied gene count matrix."), sections)
  } else if (single_cell && !"Alignment & counting" %in% steps) {
    input <- if (scrna_source_is_processed_object(project)) "A previously processed single-cell object was supplied for downstream analysis."
      else "A single-cell feature-barcode matrix was supplied for downstream analysis."
    sections <- c(list("Analysis inputs" = input), sections)
  }
  list(sections = sections, references = methods_references[citations])
}

methods_document_text <- function(document) {
  if (!length(document$sections)) return("")
  sections <- paste(names(document$sections), unlist(document$sections, use.names = FALSE), sep = "\n")
  refs <- vapply(document$references, function(item) paste(item[["text"]], item[["url"]]), character(1))
  bibliography <- if (length(refs)) paste(c("References", paste0(seq_along(refs), ". ", refs)), collapse = "\n")
  paste(c("Computational methods", sections, bibliography), collapse = "\n\n")
}

project_methods_text <- function(project, jobs = job_history(project), status = project_status(project, jobs = jobs),
                                 manifest = read_run_manifest(project)) {
  methods_document_text(project_methods_document(project, jobs, status, manifest))
}
