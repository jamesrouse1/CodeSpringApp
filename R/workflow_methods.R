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

methods_read_result <- function(path, csv = FALSE, n = 1L) {
  if (length(path) != 1L || is.na(path) || !file_test("-f", path)) return(data.frame())
  tryCatch(utils::read.table(path, header = TRUE, nrows = n, sep = if (csv) "," else "\t",
    quote = "\"", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE,
    colClasses = "character"), error = function(e) data.frame())
}

methods_contrast_records <- function(rows, required) {
  lapply(seq_len(NROW(rows)), function(i) {
    target <- rows$output_target[i]
    if (!length(target) || is.na(target) || !nzchar(target) || !file_test("-f", target)) return(NULL)
    path <- paste0(target, ".methods.tsv")
    record <- methods_read_result(path)
    # Both the receipt and its result must belong to this completed job. A
    # failed or subsequent rerun can already have replaced one of the files.
    if (NROW(record) != 1L || !all(c("job_id", required) %in% names(record)) || anyNA(record[c("job_id", required)]) ||
        !nzchar(record$job_id) || !identical(record$job_id, as.character(rows$job_id[i])) ||
        !isTRUE(file.mtime(path) <= file.mtime(target))) return(NULL)
    record
  })
}

methods_versioned_name <- function(name, records, field) {
  versions <- vapply(records, function(x) x[[field]] %||% "", character(1))
  if (length(versions) && all(nzchar(versions)) && length(unique(versions)) == 1L) paste(name, versions[1L]) else name
}

methods_output_lines <- function(path, n = 1L) {
  if (!file_test("-f", path)) return("")
  tryCatch(paste(readLines(path, n = n, warn = FALSE), collapse = "\n"), error = function(e) "")
}

methods_common_match <- function(lines, pattern) {
  hits <- methods_matches(lines, pattern)
  if (!length(hits) || length(hits) != length(lines)) return("")
  values <- unique(vapply(hits, `[[`, character(1), 2L))
  if (length(values) == 1L) values[[1L]] else ""
}

methods_featurecounts_paragraph <- function(rows, modes, reference, cite) {
  paths <- grep("_counts\\.txt$", methods_recorded_values(rows, "output_target"), value = TRUE)
  headers <- vapply(paths, methods_output_lines, character(1))
  version <- methods_common_match(headers, "^# Program:featureCounts v([[:alnum:].-]+)")
  # Read the counting flags from featureCounts' own header to support both
  # historical runners and projects with customized alignment settings.
  tokens <- gsub('"', "", headers, fixed = TRUE)
  feature <- methods_common_match(tokens, "(?:^| )-t ([^ ]+)")
  attr <- methods_common_match(tokens, "(?:^| )-g ([^ ]+)")
  if (!nzchar(attr)) attr <- methods_join(sub("^.*feature[[:space:]]+", "",
    grep("(^|;)[[:space:]]*feature[[:space:]]+", modes, value = TRUE)))
  mapq <- methods_common_match(tokens, "(?:^| )-Q ([0-9]+)(?: |$)")
  strand <- methods_common_match(tokens, "(?:^| )-s ([012])(?: |$)")
  pairs <- length(tokens) && all(grepl("(?:^| )--countReadPairs(?: |$)", tokens, perl = TRUE))
  strandedness <- if (nzchar(strand)) c("unstranded", "forward-stranded", "reverse-stranded")[[as.integer(strand) + 1L]] else ""
  reports <- sub("_counts\\.txt$", "_strand.txt", paths)
  inferred <- length(reports) && all(vapply(reports, function(p)
    grepl("Fraction of reads explained by", methods_output_lines(p, 10L), fixed = TRUE), logical(1)))
  paste0("Gene-level counts were obtained with ", cite("featurecounts", trimws(paste("featureCounts", version))), ".",
    if (nzchar(attr)) paste0(if (pairs) " Read pairs" else " Alignments", " were assigned",
      if (identical(feature, "exon")) " to exons", " using the GTF attribute ", attr,
      if (nzchar(mapq)) paste0(" and a minimum mapping quality of ", mapq), "."),
    if (inferred) paste0(" Library strandedness was inferred with ", cite("rseqc", "RSeQC"), "."),
    if (nzchar(strandedness)) paste0(" Counting used ", strandedness, " mode."), reference())
}

methods_deseq_paragraph <- function(rows, project, cite) {
  records <- methods_contrast_records(rows, c("comparison", "reference", "n_comparison", "n_reference",
    "model", "minimum_total", "fdr", "deseq2_version", "apeglm_version"))
  modes <- as.character(rows$input_mode %||% rep("", NROW(rows)))
  pattern <- "^(?:model subset: (.*?) — )?(.*?): (.+?) vs (.+?)(?: - gene-name aggregated counts)?(?: - model: (~ .+))?$"
  comparisons <- vapply(seq_along(records), function(i) {
    hit <- regmatches(modes[i], regexec(pattern, modes[i], perl = TRUE))[[1L]]
    record <- records[[i]]
    if (NROW(record)) {
      return(paste0(record$comparison, " (n = ", record$n_comparison, ") versus ", record$reference,
        " (n = ", record$n_reference, ")", if (length(hit) && nzchar(hit[2])) paste0(" in the ", hit[2], " subset"),
        " with model ", record$model))
    }
    if (!length(hit)) return("")
    paste0(hit[4], " versus ", hit[5], " (", hit[3], ")",
      if (nzchar(hit[2])) paste0(" in the ", hit[2], " subset"),
      if (nzchar(hit[6])) paste0(" with the submitted model ", hit[6]))
  }, character(1))
  comparisons <- unique(comparisons[nzchar(comparisons)])
  if (!length(comparisons) && nzchar(project$data_dir %||% "")) {
    catalog <- completed_deseq_comparison_catalog(project)
    if (NROW(catalog)) comparisons <- paste(catalog$comparison, "versus", catalog$reference)
  }
  complete_records <- length(records) && all(lengths(records) > 0L)
  shrunk <- length(records) && all(vapply(seq_along(records), function(i) {
    NROW(records[[i]]) > 0L || "MLE_log2FoldChange" %in% names(methods_read_result(rows$output_target[i], n = 0L))
  }, logical(1)))
  tested <- shrunk || (length(modes) && all(grepl(" - model: ~ ", modes, fixed = TRUE)))
  settings <- if (complete_records) do.call(rbind, records) else data.frame()
  minimum <- unique(settings$minimum_total)
  fdr <- unique(settings$fdr)
  paste0("Differential expression was assessed using ", cite("deseq2", methods_versioned_name("DESeq2", records, "deseq2_version")),
    if (length(comparisons)) paste0(" for ", methods_join(comparisons)), ".",
    if (length(minimum) == 1L) paste0(" Genes with fewer than ", minimum, " total counts across the samples in each contrast were excluded."),
    if (complete_records) " Negative binomial models used median-of-ratios size factors.",
    if (tested) " Wald-test P values were adjusted for multiple testing using the Benjamini–Hochberg procedure.",
    if (length(fdr) == 1L) paste0(" Genes with adjusted P < ", fdr, " were considered differentially expressed."),
    if (shrunk) paste0(" Log₂ fold changes were shrunk with ", cite("apeglm", methods_versioned_name("apeglm", records, "apeglm_version")), "."))
}

methods_enrichment_paragraph <- function(rows, cite) {
  modes <- methods_recorded_values(rows, "input_mode")
  refs <- methods_references_from_runs(rows)
  contrasts <- methods_matches(modes, "^(?:(.*?) — )?(.*?): (.+?) vs (.+?) - (.+)$")
  records <- methods_contrast_records(rows, c("comparison", "reference", "min_size", "max_size",
    "permutation_num", "seed", "gseapy_version", "genome"))
  saved <- if (length(records) && all(lengths(records) > 0L)) do.call(rbind, records) else data.frame()
  # Older expression-based GSEA jobs used the same runner filename.
  wald <- length(records) && all(vapply(seq_along(records), function(i) {
    NROW(records[[i]]) > 0L ||
      identical(methods_read_result(rows$output_target[i], csv = TRUE)$Ranking, "DESeq2 Wald statistic")
  }, logical(1)))
  tool <- methods_versioned_name("GSEApy", records, "gseapy_version")
  intro <- if (wald) {
    paste0("Genes were ranked by their signed DESeq2 Wald statistics and analyzed by ",
      cite(c("gsea", "gseapy"), paste("preranked gene set enrichment in", tool)))
  } else {
    paste0("Gene set enrichment was performed with ", cite("gseapy", tool))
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
  sizes <- unique(saved[intersect(c("min_size", "max_size", "permutation_num", "seed"), names(saved))])
  paste0(intro, ".", if (length(settings)) paste0(" The analysis used ", methods_join(settings), "."),
    if (NROW(saved) && all(saved$genome == "mouse")) " Mouse genes were mapped to human orthologs before ranking.",
    if (NROW(sizes) == 1L) paste0(" Gene sets with ", sizes$min_size, "–", sizes$max_size,
      " overlapping genes were tested with ", format(as.numeric(sizes$permutation_num), big.mark = ",", trim = TRUE),
      " gene-set permutations (seed ", sizes$seed, ")."))
}

methods_single_cell_engine <- function(modes, cite) {
  engines <- vapply(methods_matches(modes, "^[a-z_]+ (seurat|scanpy)(?: |$)"),
    function(hit) hit[2], character(1))
  vapply(unique(engines), function(engine) {
    cite(engine, if (engine == "seurat") "Seurat" else "Scanpy")
  }, character(1))
}


methods_stage_files <- function(rows, stage, paths) {
  if (!all(c("output_target", "time") %in% names(rows))) return(character())
  marker_name <- paste0("_STAGE_", toupper(stage), "_COMPLETE")
  markers <- rows[which(basename(rows$output_target) == marker_name), , drop = FALSE]
  if (NROW(markers) != 1L) return(character())
  marker <- markers$output_target[[1]]
  paths <- paths(dirname(marker))
  submitted <- suppressWarnings(as.POSIXct(markers$time[[1]], format = "%Y-%m-%d %H:%M:%S"))
  stamp <- file.mtime(paths)
  completed <- file.mtime(marker)
  paths[which(stamp >= submitted & stamp <= completed)]
}

methods_stage_table <- function(rows, stage, filename) {
  path <- methods_stage_files(rows, stage, function(root) file.path(root, "tables", filename))
  if (length(path) != 1L) return(data.frame())
  tryCatch(utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) data.frame())
}

methods_qc_details <- function(rows, cite) {
  filtered <- methods_stage_table(rows, "qc", "feature_filtering_by_sample.tsv")
  cutoffs <- methods_stage_table(rows, "qc", "qc_cutoffs_applied.tsv")
  if (NROW(cutoffs) != 1L) cutoffs <- data.frame()
  if (NROW(cutoffs) && all(c("prefilter_min_counts", "min_counts") %in% names(cutoffs))) {
    cutoffs$min_counts <- max(cutoffs$prefilter_min_counts, cutoffs$min_counts)
  }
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
  qc <- methods_stage_table(rows, "qc", "qc_summary_by_sample.tsv")
  kept <- qc$cells_after_qc_and_doublets
  doublets <- methods_stage_table(rows, "qc", "doublet_summary_by_capture.tsv")
  algorithms <- if (all(c("method", "note") %in% names(doublets))) {
    unique(tolower(doublets$method[is.na(doublets$note) | !nzchar(trimws(doublets$note))]))
  } else character()
  methods <- c(
    if ("scdblfinder" %in% algorithms) cite("scdblfinder", "scDblFinder"),
    if ("scrublet" %in% algorithms) cite("scrublet", "Scrublet")
  )
  paste0(
    if (length(thresholds)) paste0(" Cell-level filters used ", methods_join(thresholds), " per cell."),
    if (length(genes) == 1L && is.finite(genes) && genes > 0) paste0(" Gene filtering used a minimum detection threshold of ", genes, " cells within a sample."),
    if (length(methods)) paste0(" Doublets were identified within individual captures using ", methods_join(methods), "."),
    if (length(methods) && any(doublets$removed_doublets > 0, na.rm = TRUE)) " Predicted doublets were removed.",
    if (length(kept) && is.numeric(kept) && all(is.finite(kept)))
      paste0(" After filtering, ", format(sum(kept), big.mark = ",", scientific = FALSE), " cells were retained.")
  )
}

methods_annotation_text <- function(rows, cite) {
  path <- methods_stage_files(rows, "annotate", function(root) file.path(root, "run_summary.txt"))
  if (!length(path)) return("")
  summary <- tryCatch(readLines(path, warn = FALSE), error = function(e) character())
  source <- sub("^annotation_source: *", "", grep("^annotation_source:", summary, value = TRUE))
  if (length(source) != 1L) return("")
  if (startsWith(source, "marker-list cluster scoring")) {
    return("Each cluster was assigned the cell type whose marker set had the highest average expression in that cluster.")
  }
  if (startsWith(source, "Seurat RNA anchor label transfer")) {
    return(paste0("Reference cell-type labels were transferred using ", cite("seurat_anchors", "Seurat anchors"), "."))
  }
  if (startsWith(source, "provided cell metadata")) return("Cell-type labels were assigned from a supplied cell-to-label mapping.")
  if (startsWith(source, "existing input metadata:")) return("Cell-type labels were taken from the input object’s metadata.")
  ""
}

methods_scrna_de_text <- function(rows, cite) {
  results <- methods_stage_table(rows, "differential", "differential_results_manifest.tsv")
  # Cell-only jobs publish the comparison manifest directly from Seurat or Scanpy.
  if (!NROW(results)) results <- methods_stage_table(rows, "differential", "differential_jobs.tsv")
  sentences <- character()
  if (any(results$pseudobulk_status == "complete", na.rm = TRUE)) {
    sentences <- paste0("Raw counts were summed by sample within each tested population. Differences between groups were tested across samples with ",
      cite("deseq2", "DESeq2"), " using Wald tests and Benjamini–Hochberg adjustment.")
  }
  if (length(methods_recorded_values(results, "cell_result_file"))) {
    sentences <- c(sentences, "Cell-level comparisons used the Wilcoxon rank-sum test, with individual cells as observations.")
  }
  if (length(sentences)) return(paste(sentences, collapse = " "))
  if (NROW(results)) "" else "Differential expression was evaluated between the selected groups."
}

methods_scrna_pathway_text <- function(rows, cite) {
  files <- methods_stage_files(rows, "pathway", function(root) {
    list.files(file.path(root, "tables"), pattern = "^pathway_source__.*[.]tsv$", full.names = TRUE)
  })
  info <- if (length(files) == 1L) tryCatch(utils::read.delim(files, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  text <- paste0("Preranked gene set enrichment was tested with fgseaMultilevel in ", cite("fgsea", "fgsea"), ".")
  if (NROW(info) != 1L) return(text)
  rank <- methods_recorded_values(info, "rank_method")
  library <- methods_recorded_values(info, "pathway_library")
  url <- methods_recorded_values(info, "source_url")
  if (!length(url)) library <- basename(methods_recorded_values(info, "cached_gmt"))
  if (length(library) && length(url)) {
    library <- gsub("_", " ", library, fixed = TRUE)
    library <- if (grepl("Hallmark", library, ignore.case = TRUE)) cite("msigdb", library) else cite("enrichr", library)
  }
  paste0(text,
    if (length(rank)) paste0(" Genes were ranked by ", rank, "."),
    if (length(library)) paste0(" Gene sets of 15–500 genes from ", library, " were tested."),
    if (identical(as.character(info$species), "mouse")) " Mouse gene symbols were mapped to human orthologs before testing.")
}

methods_cluster_paragraph <- function(rows, cite) {
  settings <- methods_stage_table(rows, "cluster", "cluster_methods.tsv")
  required <- c("engine", "engine_version", "normalization", "integration", "batch_key", "n_features",
                "graph_dimensions", "n_neighbors", "algorithm", "resolution", "umap_min_dist", "umap_spread", "umap_seed")
  if (NROW(settings) != 1L || !all(required %in% names(settings))) return("")
  x <- settings[1L, , drop = FALSE]
  if (!x$engine %in% c("Seurat", "Scanpy") || !x$integration %in% c("none", "harmony", "scvi", "cca", "rpca") ||
      !x$algorithm %in% c("Leiden", "Louvain")) return("")
  engine <- cite(tolower(x$engine), paste(x$engine, x$engine_version))
  genes_known <- !is.na(x$n_features) && nzchar(x$n_features)
  by_batch <- if (!is.na(x$batch_key) && nzchar(x$batch_key)) paste(" across batches defined by", x$batch_key) else ""
  preparation <- if (x$integration == "scvi") {
    paste0("A latent representation was fitted to raw counts", if (genes_known) paste(" from", x$n_features, "genes"),
      " with ", cite("scvi", "scVI"), by_batch, ".")
  } else {
    norm <- if (x$normalization %in% "lognormalize") " Counts were normalized to 10,000 per cell and log-transformed." else
      if (x$normalization %in% "sct") paste0(" Counts were normalized with ", cite("sct", "SCTransform"), ".") else ""
    anchors <- if (x$integration %in% c("cca", "rpca")) {
      paste0(" Batches were integrated using ",
        cite("seurat_anchors", if (x$integration == "cca") "canonical correlation anchors" else "reciprocal PCA anchors"),
        if (nzchar(by_batch)) paste0(" with groups defined by ", x$batch_key), ".")
    }
    trimws(paste0(norm, anchors, if (genes_known) paste0(" PCA used ", x$n_features, " genes."),
      if (x$integration == "harmony") paste0(" Principal component scores were corrected", by_batch, " with ", cite("harmony", "Harmony"), ".")))
  }
  coordinates <- switch(x$integration, scvi = "latent dimensions", harmony = "Harmony dimensions",
    none = "uncorrected principal components", "principal components")
  graph <- paste0("A ", if (x$engine == "Seurat") "shared ", "nearest-neighbor graph was built from ", x$graph_dimensions,
    " ", coordinates, " (k = ", x$n_neighbors, ") and clustered with ", cite(tolower(x$algorithm), x$algorithm), " at resolution ", x$resolution, ".")
  embedding <- paste0("The two-dimensional ", cite("umap", "UMAP"), " used a minimum distance of ", x$umap_min_dist,
    ", spread of ", x$umap_spread, ", and random seed ", x$umap_seed, ".")
  paste(Filter(nzchar, c(paste0("Cells were analyzed with ", engine, "."), preparation, graph, embedding)), collapse = " ")
}

methods_sentence_for_step <- function(step, rows, project, cite = function(key, label) label) {
  refs <- methods_references_from_runs(rows)
  modes <- methods_recorded_values(rows, "input_mode")
  reads <- unique(sub("^((?:raw|trimmed)(?: (?:paired-end|single-end))?).*$", "\\1",
    grep("^(raw|trimmed) ", modes, value = TRUE), perl = TRUE))
  if (identical(step, "STAR") && length(reads)) {
    commands <- methods_recorded_values(rows, "command")
    layout <- methods_common_match(commands, "qsub_star_(PE|SE)\\.sh")
    if (nzchar(layout)) reads <- paste(reads, if (layout == "PE") "paired-end" else "single-end")
  }
  reads <- methods_join(reads)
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
    "FastQC" = {
      targets <- grep("_fastqc\\.html$", methods_recorded_values(rows, "output_target"), value = TRUE)
      reports <- sub("_fastqc\\.html$", "_screen.txt", targets)
      version <- methods_common_match(vapply(reports, methods_output_lines, character(1)), "(?i)^#Fastq_screen version: ([0-9.]+)")
      paste0(with_period("Read quality was assessed with", cite("fastqc", "FastQC"), read_text),
        if (nzchar(version)) paste0(" Reads were screened against a panel of reference genomes with ",
          cite("fastqscreen", paste("FastQ Screen", version)), "."))
    },
    "STAR" = {
      paths <- grep("Aligned\\.sortedByCoord\\.out\\.bam$", methods_recorded_values(rows, "output_target"), value = TRUE)
      logs <- sub("Aligned\\.sortedByCoord\\.out\\.bam$", "Log.out", paths)
      text <- vapply(logs, methods_output_lines, character(1), n = 25L)
      version <- methods_common_match(text, "STAR version[= ]+([[:alnum:].-]+)")
      mismatches <- methods_common_match(text, "--outFilterMismatchNmax[[:space:]]+([0-9]+)")
      loci <- methods_common_match(text, "--outFilterMultimapNmax[[:space:]]+([0-9]+)")
      paste0(with_period("Splice-aware alignment was performed with", cite("star", trimws(paste("STAR", version))), read_text),
        reference(), if (nzchar(mismatches) && nzchar(loci)) paste0(" Alignments allowed at most ", mismatches,
          " mismatches and at most ", loci, " mapping loci."))
    },
    "featureCounts" = methods_featurecounts_paragraph(rows, modes, reference, cite),
    "RSEM (optional)" = paste0(with_period("Transcript and gene abundance were estimated with", cite("rsem", "RSEM"), read_text), reference()),
    "Kallisto (optional)" = paste0(with_period("Transcript abundance was estimated by pseudoalignment with", cite("kallisto", "kallisto"), read_text), reference()),
    "DESeq2" = methods_deseq_paragraph(rows, project, cite),
    "GSEA" = methods_enrichment_paragraph(rows, cite),
    "Bowtie2" = {
      tracks <- if (is_atac_project(project) || is_chip_project(project)) {
        " Duplicate fragments were removed, and coverage tracks were normalized to counts per million mapped reads."
      } else {
        mode <- methods_common_match(tolower(modes), "^(?:raw|trimmed) reads (cpm|spikein|none)$")
        switch(mode,
          cpm = " Fragment coverage was scaled to one million retained fragments.",
          spikein = " Fragment coverage was scaled by 10,000 divided by the number of mapped spike-in reads passing the mapping-quality filter.",
          none = " Unscaled fragment coverage was used.", "")
      }
      paste0(with_period("Reads were aligned with", cite("bowtie2", "Bowtie 2"), read_text), reference(), tracks)
    },
    "MACS2 Peaks" = {
      method <- cite("macs", "MACS2")
      if (is_chip_project(project)) {
        width <- methods_common_match(modes, "^matched input .+ (narrow|broad) q=")
        paste0("ChIP–seq peaks were called with ", method, " using matched input controls",
          if (nzchar(width)) paste0(" in ", width, "-peak mode"), ".", peak_thresholds())
      }
      else paste0("ATAC–seq peaks were called with ", method, " using a −100 bp shift and a 200 bp extension. Peaks were annotated with ",
        cite("homer", "HOMER"), ".", peak_thresholds())
    },
    "MACS2 (optional)" = {
      width <- methods_common_match(modes, "^(narrow|broad) q ")
      paste0("CUT&RUN peaks were called with ", cite("macs", "MACS2"),
        if (nzchar(width)) paste0(" in ", width, "-peak mode"), ".", peak_thresholds())
    },
    "Peak Annotation" = paste0("Peaks were annotated to nearby genomic features using ", cite("homer", "HOMER"), "."),
    "SEACR" = {
      settings <- vapply(methods_matches(modes, "^([^ ]+) (non|norm) (stringent|relaxed)$"),
        function(hit) paste0(hit[4], " stringency on ", hit[2], " tracks (", hit[3], " mode)"), character(1))
      paste0("Enriched CUT&RUN regions were identified from fragment bedGraphs with ", cite("seacr", "SEACR"), ".",
        if (length(settings)) paste0(" Peak calling used ", methods_join(settings), "."))
    },
    "Peak QC" = paste0("Overlapping sample peak intervals were merged with ", cite("bedtools", "BEDTools"),
      ". The fraction of fragments in peaks was calculated from the peaks called in each sample."),
    "Peak Overlap" = paste0("Shared peak intervals were obtained by intersecting peak sets with ", cite("bedtools", "BEDTools"), "."),
    "Differential Peaks" = {
      outcome <- if (is_atac_project(project)) "accessibility" else "binding"
      fit <- cite(c("diffbind", "deseq2"), "DiffBind with DESeq2")
      settings <- vapply(methods_matches(modes, "^.+?\\s*;\\s*(.+?)\\s*; minimum ([0-9]+) peaks/sample; consensus support ([0-9]+)$"),
        function(hit) paste0(hit[2], " peaks with at least ", hit[3],
          " peaks per sample and consensus support from at least ", hit[4],
          if (hit[4] == "1") " replicate" else " replicates"), character(1))
      normalization <- ""
      if (is_cutrun_project(project)) {
        targets <- methods_recorded_values(rows, "output_target")
        labels <- vapply(file.path(dirname(targets), "normalization_factors.tsv"), function(path) {
          info <- methods_read_result(path)
          if ("normalization" %in% names(info) && NROW(info)) info$normalization[[1]] else ""
        }, character(1))
        if (length(labels) && all(labels %in% c("E. coli spike-in", "genomic background bins")) && length(unique(labels)) == 1L) {
          normalization <- if (labels[[1]] == "E. coli spike-in") " Counts were normalized using E. coli spike-in alignments." else
            " Counts were normalized using genomic background bins."
        }
      }
      paste0("Differential ", outcome, " was tested with ", fit, ".",
        if (length(settings)) paste0(" The analysis used ", methods_join(settings), "."), normalization)
    },
    "nf-core/cutandrun" = {
      paths <- tryCatch(cutrun_nfcore_controller_paths(project, "nfcore_cutandrun"), error = function(e) NULL)
      record <- if (!is.null(paths)) sarek_read_key_value_file(paths$submission_record) else character()
      version <- methods_recorded_values(list(version = unname(record["pipeline_version"])), "version")
      params <- if (!is.null(paths) && file.exists(paths$params_path)) {
        tryCatch(jsonlite::read_json(paths$params_path), error = function(e) list())
      } else list()
      workflow <- cite(c("cutandrun", "nfcore", "nextflow"), "nf-core/cutandrun workflow")
      assembly <- methods_common_match(basename(methods_recorded_values(params, "fasta")), "^(GRCh38|GRCm39)\\.")
      alignment <- if (nzchar(assembly)) paste0(" Reads were aligned to ", assembly, " with ", cite("bowtie2", "Bowtie 2"), ".") else ""
      normalization <- switch(as.character(params$normalisation_mode %||% ""),
        CPM = " Coverage was normalized to counts per million.", Spikein = " Coverage was normalized using spike-in alignments.",
        RPKM = " Coverage was normalized to reads per kilobase per million mapped reads.",
        BPM = " Coverage was normalized to bins per million.", None = " Coverage was left unscaled.", "")
      callers <- trimws(strsplit(as.character(params$peakcaller %||% ""), ",", fixed = TRUE)[[1]])
      peak_methods <- c(if ("seacr" %in% callers) cite("seacr", "SEACR"), if ("macs2" %in% callers) cite("macs", "MACS2"))
      paste0("CUT&RUN reads were processed using the ", workflow,
        if (length(version)) paste(" version", version[[1]]), ".",
        alignment,
        normalization, if (length(peak_methods)) paste0(" Peaks were called with ", methods_join(peak_methods),
          if (isTRUE(params$use_control)) " using matched controls", "."))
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
      details <- methods_cluster_paragraph(rows, cite)
      if (nzchar(details)) return(details)
      paste0(with_period("Cells were grouped by graph-based clustering", engines()),
        " A two-dimensional embedding was generated with ", cite("umap", "UMAP"), ".")
    },
    "Annotate & markers" = methods_annotation_text(rows, cite),
    "Signature scoring" = {
      software <- engines()
      if (nzchar(software)) with_period("Per-cell signature scores were calculated as mean signature gene expression minus mean expression of abundance-matched control genes", software)
      else "Gene signatures were scored for individual cells."
    },
    "Differential expression" = methods_scrna_de_text(rows, cite),
    "Pathway analysis" = methods_scrna_pathway_text(rows, cite),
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
  single_cell <- is_scrna_project(project)
  if (single_cell && NROW(runs) && "output_target" %in% names(runs)) {
    # An upstream rerun invalidates downstream checkpoints even when Slurm
    # still lists the older jobs as completed.
    is_stage <- startsWith(basename(as.character(runs$output_target)), "_STAGE_")
    runs <- runs[which(!is_stage | file.exists(runs$output_target)), , drop = FALSE]
  }
  run_steps <- canonical_job_step(runs$step)
  if (isTRUE(project$external_results) || (single_cell && scrna_source_is_processed_object(project))) {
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
