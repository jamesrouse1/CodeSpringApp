scrna_available_tabs <- function(p, root = scrna_output_dir(p)) {
  figs <- list.files(file.path(root, "figures"))
  coords <- file.exists(file.path(root, "tables", c("input_umap_coordinates.tsv", "umap_coordinates.tsv", "initial_umap_coordinates.tsv", "preintegration_umap_coordinates.tsv")))
  has_map <- any(coords) || any(grepl("umap.*[.]png$", figs, ignore.case = TRUE))
  c(if (has_map) "Interactive UMAP", if (any(coords)) "Save UMAP",
    if (length(Sys.glob(file.path(root, "scenic", "*", c("activities.tsv.gz", "coverage.tsv", "regulon_recurrence.tsv"))))) "SCENIC",
    if (any(coords) && !is.null(scrna_processed_object_info(p))) "Violins",
    if (any(grepl("^07_marker_annotation_(dotplot|heatmap)", figs))) "Marker panels",
    if (length(scrna_de_result_method_choices(p))) "Differential expression",
    if (length(scrna_pathway_result_file_choices(p))) "Pathway analysis",
    if (any(grepl("qc", figs, ignore.case = TRUE)) || file.exists(file.path(root, "tables", "qc_pre_filter_cell_metrics.tsv"))) "QC")
}

# The inventory is written early in inspection. Publish downstream controls only
# after the worker finishes writing its checkpoint and reusable outputs.
scrna_import_workflow <- function(p) {
  if (!is_scrna_project(p) || isTRUE(p$external_results) || !scrna_source_is_processed_object(p)) return(NULL)
  root <- file.path(p$data_dir, "scrna")
  ready <- any(file.exists(file.path(root, c("_STAGE_INSPECT_COMPLETE", "_COMPLETE"))))
  tabs <- character()
  steps <- "Input inspection"
  if (ready) tabs <- scrna_available_tabs(p, root)
  if (ready) {
    stages <- list.files(root, pattern = "^_STAGE_.*_COMPLETE$")
    downstream <- "_STAGE_CLUSTER_COMPLETE" %in% stages || !is.null(scrna_processed_object_info(p))
    steps <- c(steps, "QC & doublets",
      if (downstream || "_STAGE_QC_COMPLETE" %in% stages) c("PCA preview", "Normalize, PCA & UMAP"),
      if (downstream) c("Annotate & markers", "Signature scoring", "Differential expression", "SCENIC"),
      if (any(c("Differential expression", "Pathway analysis") %in% tabs)) "Pathway analysis")
  }
  list(ready = ready, tabs = tabs, steps = steps)
}

scrna_import_badges <- function(p) {
  if (!scrna_source_is_processed_object(p)) return(NULL)
  state <- scrna_detected_input_state(p)
  if (!state$inspected) return(div(class = "read-source-note", strong("Imported object"),
    p("Run Input inspection to identify saved reductions, clusters, and annotations.")))
  features <- c("Input inspected", if (state$counts) "RNA counts", if (state$normalized) "Normalized expression", if (state$pca) "PCA", if (state$umap) "UMAP",
    if (state$clusters) "Clusters", if (length(state$annotations)) paste("Annotations ·", paste(state$annotations, collapse = ", ")))
  div(class = "read-source-note", strong("Available from your object"),
    div(class = "scrna-import-badges", lapply(features, function(x) span(icon("check"), x))))
}

scrna_numeric_fields <- function(project, view) {
  candidates <- setdiff(scrna_all_metadata_columns(project, view), c("cell", "UMAP_1", "UMAP_2", "source_barcode"))
  values <- scrna_embedding_table(project, columns = candidates, max_points = 75000L, view = view)
  fields <- intersect(candidates, names(values)[vapply(values, is.numeric, logical(1))])
  signatures <- grep("^signature__", fields, value = TRUE)
  preferred <- grep("signature|score|aucell|regulon", fields, ignore.case = TRUE, value = TRUE)
  unique(c(signatures, preferred, fields))
}

scenic_group_plot <- function(activities, metadata, field) {
  stopifnot(is.character(field), length(field) == 1L, field %in% names(metadata),
            !anyDuplicated(activities$cell), !anyDuplicated(metadata$cell))
  common <- match(metadata$cell, activities$cell)
  if (anyNA(common)) stop("Activity results and current embedding contain different cells. Select a matching run.")
  group <- as.character(metadata[[field]])
  group[is.na(group) | group == ""] <- "Unassigned"
  values <- activities[common, setdiff(names(activities), "cell"), drop = FALSE]
  means <- rowsum(as.matrix(values), group)
  means <- means / as.numeric(table(factor(group, levels = rownames(means))))
  spread <- apply(means, 2, function(x) diff(range(x)))
  keep <- head(order(spread, decreasing = TRUE), 25)
  d <- as.data.frame(as.table(means[, keep, drop = FALSE]))
  names(d) <- c("group", "regulon", "auc")
  ggplot2::ggplot(d, ggplot2::aes(group, regulon, fill = auc)) + ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(name = "Mean AUC") + scrna_figure_theme() +
    ggplot2::labs(x = field, y = NULL, title = "Regulon activity",
      subtitle = "Up to 25 regulons with the largest difference between group means") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

scenic_align_metadata <- function(activities, metadata, field) {
  if (!"cell" %in% names(activities) || !all(c("cell", field) %in% names(metadata)))
    stop("Cell identifiers or the selected metadata column are missing.")
  ids <- as.character(activities$cell)
  metadata_ids <- as.character(metadata$cell)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) ||
      anyNA(metadata_ids) || any(!nzchar(metadata_ids)) || anyDuplicated(metadata_ids))
    stop("The AUCell and metadata tables must have unique, nonempty cell identifiers.")
  index <- match(ids, metadata_ids)
  if (anyNA(index))
    stop("Some activity-scored cells are absent from the project metadata. Select a matching run.")
  metadata[index, c("cell", field), drop = FALSE]
}

scenic_rss_table <- function(activities, metadata, field) {
  metadata <- scenic_align_metadata(activities, metadata, field)
  labels <- trimws(as.character(metadata[[field]]))
  labelled <- !is.na(labels) & nzchar(labels)
  labels <- labels[labelled]
  groups <- unique(labels)
  if (length(groups) < 2L) stop("Choose a metadata column with at least two groups among scored cells.")
  if (length(groups) > 80L) stop("Choose a metadata column with at most 80 groups.")
  regulons <- setdiff(names(activities), "cell")
  if (!length(regulons) || anyDuplicated(names(activities)))
    stop("The AUCell table must contain uniquely named regulons.")
  auc <- as.matrix(activities[labelled, regulons, drop = FALSE])
  if (!is.numeric(auc) || any(!is.finite(auc)) || any(auc < 0))
    stop("RSS requires finite, nonnegative AUCell scores in the selected cells.")
  totals <- colSums(auc)
  keep <- totals > 0
  if (!any(keep)) stop("There are no regulons with measurable activity in the named groups.")
  auc <- auc[, keep, drop = FALSE]
  totals <- totals[keep]

  do.call(rbind, lapply(groups, function(group) {
    in_group <- labels == group
    n <- sum(in_group)
    probability <- sweep(auc[in_group, , drop = FALSE], 2, totals, "/")
    group_probability <- 1 / n
    mixed <- (probability + group_probability) / 2
    # The group distribution is zero outside the group, where the AUCell
    # contribution to twice JSD reduces to the remaining mass times log(2).
    p_term <- probability * log(ifelse(probability > 0, probability / mixed, 1))
    divergence <- (pmax(0, 1 - colSums(probability)) * log(2) +
      colSums(p_term) + group_probability * colSums(log(group_probability / mixed))) / 2
    score <- 1 - sqrt(pmax(0, divergence))
    order_index <- order(-score, colnames(auc))
    data.frame(group = group, regulon = colnames(auc)[order_index], rss = score[order_index],
      rank = as.integer(rank(-score, ties.method = "min")[order_index]), n_cells = n,
      row.names = NULL, stringsAsFactors = FALSE)
  }))
}

scenic_report_files <- function(run) {
  files <- c(coverage = "coverage.tsv", module_coverage = "module_coverage.tsv",
    regulon_recurrence = "regulon_recurrence.tsv", target_recurrence = "target_recurrence.tsv")
  if (!file.exists(file.path(run, files[["module_coverage"]])))
    files[["module_coverage"]] <- file.path("seeds", "777", "module_coverage.tsv")
  files[file.exists(file.path(run, files))]
}

scenic_read_cell_metadata <- function(project) {
  path <- file.path(scrna_output_dir(project), "tables", "cell_metadata.tsv")
  if (!file.exists(path)) return(data.frame())
  utils::read.delim(path, colClasses = "character", check.names = FALSE)
}

scenic_metadata_choices <- function(project) {
  choices <- scrna_embedding_filter_fields(project)
  if (length(choices)) return(choices)
  meta <- scenic_read_cell_metadata(project)
  if (!"cell" %in% names(meta)) return(character(0))
  candidates <- setdiff(names(meta), c("cell", "source_barcode", "UMAP_1", "UMAP_2", "input_path"))
  candidates[vapply(meta[candidates], function(values) {
    labels <- trimws(values)
    size <- length(unique(labels[!is.na(labels) & nzchar(labels)]))
    size >= 2L && size <= 80L
  }, logical(1))]
}

scenic_rss_rank_plot <- function(scores, highlighted = "") {
  picked <- nzchar(highlighted) & scores$regulon == highlighted
  ggplot2::ggplot(scores, ggplot2::aes(rank, rss)) +
    ggplot2::geom_point(color = "#536F89", size = 1.7, alpha = 0.65) +
    ggplot2::geom_point(data = scores[picked, , drop = FALSE],
      color = "#A23246", size = 3.2) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    scrna_figure_theme() +
    ggplot2::labs(x = "Regulon rank", y = "Regulon specificity score",
      title = scores$group[[1]],
      subtitle = if (any(picked)) {
        paste0(highlighted, " · Rank ", scores$rank[picked], " · RSS ", formatC(scores$rss[picked], digits = 3, format = "f"))
      } else NULL)
}

scenic_job_references <- function(profile, input) {
  refs <- if (profile %in% c("human", "mouse")) {
    paths <- suppressWarnings(system2(file.path(APP_ROOT, "bin", "scenic-standard"),
      c("paths", profile), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(paths, "status"))) stop(paste(paths, collapse = "\n"), call. = FALSE)
    if (length(paths) != 4L) stop("Could not resolve the four installed SCENIC reference files.")
    paths
  } else if (identical(profile, "custom")) {
    vapply(c("scenic_tf", "scenic_db", "scenic_motifs"), function(key)
      trimws(input[[key]] %||% ""), character(1), USE.NAMES = FALSE)
  } else {
    stop("Choose a species-matched SCENIC reference set.")
  }
  if (any(!startsWith(refs, "/") | file.access(refs, 4) != 0 | dir.exists(refs)))
    stop("Choose readable reference files using absolute server paths.")
  for (db in refs[intersect(c(2L, 4L), seq_along(refs))]) {
    if (!identical(readBin(db, "raw", 6L), charToRaw("ARROW1")))
      stop("Invalid Feather v2 ranking database: ", db)
  }
  refs
}

scenic_read_status <- function(path) {
  if (file.exists(path)) paste(readLines(path, warn = FALSE), collapse = "\n") else ""
}

scenic_submission_id <- function(project, run, receipt, suffix = "") {
  id <- parse_sbatch_job_id(receipt)
  if (nzchar(id)) return(id)
  # sbatch's response is logged before the shared manifest and job history.
  log <- file.path(dirname(project$data_dir), "log",
    paste0("submit_scenic_", clean_name(paste0(basename(run), suffix)), ".txt"))
  lines <- if (file.exists(log)) readLines(log, warn = FALSE) else character()
  parse_sbatch_job_id(paste(grep("^job_id:|^Submitted batch job ", lines, value = TRUE), collapse = "\n"))
}

scenic_run_log_ui <- function(project, run, job) {
  slug <- clean_name(basename(run))
  project_log <- file.path(dirname(project$data_dir), "log")
  paths <- c("Worker log" = file.path(run, "worker.log"),
    "Slurm error" = file.path(project_log, paste0("error_scenic_", slug, ".txt")),
    "Slurm output" = file.path(project_log, paste0("output_scenic_", slug, ".txt")))
  if (nzchar(job)) paths <- c(paths, "Batch log" = file.path(run, paste0("slurm-", job, ".log")))
  failed_seeds <- Sys.glob(file.path(run, "seeds", "*", "failed"))
  if (length(failed_seeds)) {
    seed_dir <- dirname(failed_seeds[[1]])
    paths <- c("Failed seed" = file.path(seed_dir, "worker.log"), paths)
  }
  if (identical(scenic_read_status(file.path(run, "mode")), "consensus")) {
    array_error <- Sys.glob(file.path(project_log, paste0("error_scenic_", slug, "_seeds_*.txt")))
    array_error <- array_error[which(file.info(array_error)$size > 0)]
    if (length(array_error)) paths <- c(paths, "Seed array error" = tail(array_error, 1))
    paths <- c(paths, "Aggregation error" = file.path(project_log, paste0("error_scenic_", slug, "_aggregate.txt")))
  }
  logs <- lapply(paths, function(path) {
    if (!file.exists(path) || file.access(path, 4L) != 0L) return("")
    read_log_excerpt(path, n = 40L)
  })
  logs <- logs[vapply(logs, function(x) nzchar(trimws(x)), logical(1))]
  if (!length(logs)) return(div(class = "scenic-run-detail",
    "No readable worker output is available for this run. Expected Slurm files:",
    tags$pre(paste(paths[c("Slurm error", "Slurm output")], collapse = "\n"))))
  # Prefer the traceback from stderr even when stdout contains progress messages.
  lines <- unlist(strsplit(unlist(logs[intersect(c("Failed seed", "Aggregation error", "Seed array error",
    "Slurm error", "Worker log", "Batch log", "Slurm output"), names(logs))]),
    "\n", fixed = TRUE), use.names = FALSE)
  errors <- grep("^[[:alnum:]_.]*(Error|Exception):|^pyscenic: error:|^slurmstepd: error:", lines, value = TRUE)
  tagList(if (length(errors)) tags$pre(class = "scenic-error-summary", errors[[1]]),
    tags$details(tags$summary("View run log"), lapply(names(logs), function(label)
      tagList(tags$strong(label), tags$pre(logs[[label]])))))
}

scenic_coverage_preview <- function(run) {
  read_report <- function(path, columns) {
    if (!file.exists(path)) return(NULL)
    data <- tryCatch(utils::read.delim(path, check.names = FALSE), error = function(e) NULL)
    if (all(columns %in% names(data))) data else NULL
  }
  summarize <- function(data, total, mapped) {
    fraction <- as.numeric(data$gene_fraction)
    good <- is.finite(fraction)
    result <- rep("Unavailable", length(fraction))
    result[good] <- sprintf("%.1f%% (%s of %s)", 100 * fraction[good], mapped[good], total[good])
    result
  }
  coverage <- read_report(file.path(run, "coverage.tsv"), c("database", "input_genes", "mapped_genes", "gene_fraction"))
  module_file <- c(file.path(run, "module_coverage.tsv"), file.path(run, "seeds", "777", "module_coverage.tsv"))
  module_file <- module_file[file.exists(module_file)]
  modules <- if (length(module_file)) read_report(module_file[[1]],
    c("tf", "context", "database", "module_genes", "mapped_genes", "gene_fraction", "passes")) else NULL
  if (is.null(coverage) && is.null(modules)) return(NULL)
  table <- function(data) div(class = "table-responsive",
    tags$table(class = "table table-condensed",
      tags$thead(tags$tr(lapply(names(data), tags$th))),
      tags$tbody(lapply(seq_len(nrow(data)), function(i) tags$tr(lapply(data[i, ], tags$td))))))
  tagList(
    if (NROW(coverage)) tags$details(tags$summary("Ranking database coverage"),
      table(data.frame(Database = basename(coverage$database),
        "Genes mapped" = summarize(coverage, coverage$input_genes, coverage$mapped_genes), check.names = FALSE))),
    if (!is.null(modules)) tags$details(tags$summary("Candidate module coverage"),
      if (nrow(modules)) table(data.frame(
        TF = modules$tf, Module = modules$context, Database = basename(modules$database),
        "Genes mapped" = summarize(modules, modules$module_genes, modules$mapped_genes),
        "cisTarget coverage" = ifelse(tolower(as.character(modules$passes)) %in% c("true", "pass", "yes", "1"),
                                      "Pass", "Below cutoff"), check.names = FALSE)) else
        tags$p("The selected transcription factor produced no candidate modules with these settings.")))
}

scenic_progress_card <- function(project, run) {
  mode <- scenic_read_status(file.path(run, "mode"))
  consensus <- identical(mode, "consensus")
  coverage_only <- identical(mode, "coverage")
  stage <- scenic_read_status(file.path(run, "stage"))
  receipt <- scenic_read_status(file.path(run, "receipt"))
  job <- scenic_read_status(file.path(run, "job-id"))
  if (!nzchar(job)) job <- scenic_submission_id(project, run, receipt)
  failure <- scenic_read_status(file.path(run, "failed"))
  scores_ready <- file.exists(file.path(run, "activities.tsv.gz"))
  no_stable <- identical(stage, "No stable regulons")
  no_regulons <- identical(stage, "No regulons")
  ready <- scores_ready || no_stable || no_regulons || (coverage_only && identical(stage, "Coverage complete"))
  rejected <- startsWith(receipt, "ERROR:") && !nzchar(job)
  partially_submitted <- startsWith(receipt, "ERROR:") && nzchar(job)
  current_job <- job
  seed_detail <- NULL
  steps <- c("Preparing counts" = "Prepare counts", "Checking reference compatibility" = "Check references")
  if (!coverage_only) {
    steps <- c(steps, "GRNBoost2" = "Infer network")
    if (nzchar(scenic_read_status(file.path(run, "focus-tf"))) || identical(stage, "Checking module coverage"))
      steps <- c(steps, "Checking module coverage" = "Check candidate modules")
    steps <- c(steps, "cisTarget" = "Prune targets")
    if (consensus) {
      array_job <- scenic_read_status(file.path(run, "array-job-id"))
      aggregate_job <- scenic_read_status(file.path(run, "aggregate-job-id"))
      seed_count <- suppressWarnings(as.integer(scenic_read_status(file.path(run, "seed-count"))))
      if (!length(seed_count) || is.na(seed_count) || seed_count < 2L || seed_count > 14L) seed_count <- 10L
      seed_dirs <- file.path(run, "seeds", 776L + seq_len(seed_count))
      stages <- vapply(file.path(seed_dirs, "stage"), scenic_read_status, character(1))
      completed_seeds <- sum(stages == "Complete")
      seed_failures <- file.path(seed_dirs, "failed")
      seed_failures <- seed_failures[file.exists(seed_failures)]
      if (!nzchar(failure) && length(seed_failures))
        failure <- scenic_read_status(seed_failures[[1]])
      steps <- c(steps, "Baseline AUCell" = "Score baseline", "Consensus seeds" = "Repeat across seeds",
        "Building consensus" = "Aggregate recurrent targets")
      if (!identical(stages[[1]], "Complete") && identical(stage, "AUCell"))
        stage <- "Baseline AUCell"
      if (identical(stages[[1]], "Complete") && nzchar(array_job)) current_job <- array_job
      if (completed_seeds == seed_count && nzchar(aggregate_job)) current_job <- aggregate_job
      seed_detail <- paste(completed_seeds, "of", seed_count, "seeds complete")
    }
    if (!no_stable && !no_regulons) steps <- c(steps, "AUCell" = if (consensus) "Score consensus" else "Score cells")
  }
  current <- match(stage, names(steps), nomatch = 0L)
  scheduler <- if (!ready && !nzchar(failure) && nzchar(current_job)) slurm_scheduler_state(current_job) else ""
  stopped <- fetchngs_job_is_terminal(scheduler)
  problem <- nzchar(failure) || stopped || rejected || partially_submitted
  completed <- if (ready) length(steps) else max(0L, current - 1L)
  status <- if (ready) "Complete" else if (rejected) "Submission failed" else if (partially_submitted) "Partial submission" else if (problem) "Stopped" else if (
    scheduler %in% c("PENDING", "CONFIGURING")) "Queued" else if (scheduler == "RUNNING") "Running" else if (
    nzchar(scheduler)) scheduler else if (current) "Last reported" else if (nzchar(job)) "Submitted" else "Submission unconfirmed"
  detail <- if (no_stable) "No regulons met the configured recurrence cutoff. Recurrence tables are available in SCENIC results." else if (
    no_regulons) "cisTarget completed without recovering a regulon. Reference coverage is available below." else if (
    ready && coverage_only) "Reference coverage is available below." else if (
    ready) "Regulon scores are available in Results Explorer." else if (
    nzchar(failure)) sub(" See Logs for the job output.", "", failure, fixed = TRUE) else if (
    partially_submitted) receipt else if (
    stopped) paste("Slurm reported", scheduler, "before results were available. See Logs for details.") else if (
    rejected || startsWith(receipt, "Submission unconfirmed")) receipt else if (current) names(steps)[current] else NULL
  timestamp <- as.POSIXct(substr(basename(run), 1, 15), format = "%Y%m%d-%H%M%S")
  title <- if (is.na(timestamp)) basename(run) else format(timestamp, "%b %d, %Y · %H:%M:%S")
  div(class = "scenic-run-card",
    div(class = "scenic-run-heading",
      div(strong(title), if (nzchar(job)) span(class = "scenic-job-id", paste("Job", job))),
      span(class = paste("scenic-status", if (ready) "done" else if (problem) "stopped" else "pending"), status)),
    div(class = "scenic-stage-list", role = "list", lapply(seq_along(steps), function(i) {
      state <- if (i <= completed) "done" else if (i == current && problem) "stopped" else if (i == current) "current" else "waiting"
      div(role = "listitem", class = state, tags$span(class = "scenic-stage-mark", `aria-hidden` = "true"),
        tags$span(class = "scenic-stage-label", unname(steps[i])),
        tags$span(class = "scenic-stage-state", switch(state, done = "Complete", current = "Active", stopped = "Stopped", waiting = "Pending")))
    })),
    if (!is.null(detail)) div(class = "scenic-run-detail", detail),
    if (!is.null(seed_detail)) div(class = "scenic-run-detail", seed_detail),
    scenic_coverage_preview(run),
    if (problem && !rejected) scenic_run_log_ui(project, run, job))
}

scenic_parameter_defaults <- function(profile) {
  if (identical(profile, "custom"))
    c(min_genes = 10, nes_threshold = 2.5, rank_threshold = 7500, auc_threshold = 0.03)
  else c(min_genes = 20, nes_threshold = 3, rank_threshold = 5000, auc_threshold = 0.05)
}

scenic_job_parameters <- function(profile, input) {
  values <- scenic_parameter_defaults(profile)
  if (isTRUE(input$scenic_adjust_parameters)) {
    for (key in names(values)) {
      value <- suppressWarnings(as.numeric(input[[paste0("scenic_", key)]]))
      if (length(value) != 1L || !is.finite(value)) stop("Enter a valid number for every advanced SCENIC setting.")
      values[[key]] <- value
    }
  }
  if (values[["min_genes"]] < 2 || values[["min_genes"]] != floor(values[["min_genes"]]))
    stop("Minimum module size must be a whole number of at least 2 genes.")
  if (values[["nes_threshold"]] <= 0) stop("Motif NES threshold must be greater than zero.")
  if (values[["rank_threshold"]] < 1 || values[["rank_threshold"]] != floor(values[["rank_threshold"]]))
    stop("Ranking cutoff must be a positive whole number.")
  if (values[["auc_threshold"]] <= 0 || values[["auc_threshold"]] > 1)
    stop("Motif AUC cutoff must be greater than zero and at most 1.")
  values
}

scenic_run_options <- function(input) {
  mode <- input$scenic_mode %||% "single"
  if (length(mode) != 1L || !mode %in% c("coverage", "single", "consensus"))
    stop("Choose a SCENIC analysis mode.")
  focus <- if (identical(mode, "coverage")) "" else trimws(input$scenic_focus_tf %||% "")
  if (nzchar(focus) && !grepl("^[A-Za-z0-9_.-]{1,80}$", focus))
    stop("Enter one transcription factor symbol for the candidate module check.")
  seeds <- 1
  recurrence <- 0.8
  if (identical(mode, "consensus")) {
    seeds <- suppressWarnings(as.numeric(input$scenic_seed_count %||% 10))
    minimum <- suppressWarnings(as.numeric(input$scenic_recurrence %||% 80))
    if (length(seeds) != 1L || !is.finite(seeds) || seeds < 2 || seeds > 14 || seeds != floor(seeds))
      stop("Choose a whole number of seeds between 2 and 14.")
    if (length(minimum) != 1L || !is.finite(minimum) || minimum <= 0 || minimum > 100)
      stop("Enter a recurrence percentage greater than zero and at most 100.")
    recurrence <- minimum / 100
  }
  list(mode = mode, focus = focus, seeds = seeds, recurrence = recurrence)
}

scenic_controls <- function() {
  tagList(h4("SCENIC regulon activity"),
    selectInput("scenic_profile", "Reference files", choices = c("Choose a reference set" = "",
      "Human (hg38)" = "human", "Mouse (mm10)" = "mouse", "Custom references" = "custom")),
    conditionalPanel("input.scenic_profile == 'custom'",
      textInput("scenic_tf", "Transcription factor list"),
      textInput("scenic_db", "Species-matched Feather v2 ranking database"),
      textInput("scenic_motifs", "Matching motif annotations")),
    selectInput("scenic_mode", "Analysis", choices = c("Single run" = "single",
      "Reference coverage only" = "coverage", "Multi-seed consensus" = "consensus")),
    conditionalPanel("input.scenic_mode == 'consensus'",
      numericInput("scenic_seed_count", "Number of seeds", 10, min = 2, max = 14, step = 1),
      numericInput("scenic_recurrence", "Minimum recurrence (%)", 80, min = 1, max = 100, step = 1),
      helpText("Each seed runs GRNBoost2 and cisTarget. Consensus activity uses recurrent regulons and targets.")),
    conditionalPanel("input.scenic_mode != 'coverage'",
      textInput("scenic_focus_tf", "Candidate module coverage (optional)", placeholder = "Transcription factor symbol"),
      helpText("Report how many genes in each candidate module for this factor map to each ranking database.")),
    tags$details(tags$summary("Advanced SCENIC settings"),
      checkboxInput("scenic_adjust_parameters", "Customize analysis thresholds", FALSE),
      conditionalPanel("input.scenic_adjust_parameters",
        numericInput("scenic_min_genes", "Minimum module size (genes)", 20, min = 2, step = 1),
        numericInput("scenic_nes_threshold", "Motif enrichment NES threshold", 3, min = 0.1, step = 0.1),
        numericInput("scenic_rank_threshold", "Ranking cutoff (genes)", 5000, min = 1, step = 100),
        numericInput("scenic_auc_threshold", "Motif AUC cutoff (fraction of ranked genes)", 0.05, min = 0.001, max = 1, step = 0.01),
        helpText("Lower module-size or NES thresholds retain more candidates with weaker support. These settings do not change the AUCell scoring cutoff."))),
    textInput("scenic_time_minutes", "Time limit per job in minutes (optional)", placeholder = "Use the partition default"),
    actionButton("submit_scenic", "Submit SCENIC job"), textOutput("scenic_receipt"),
    uiOutput("scenic_run_progress"), uiOutput("scenic_results"))
}

scenic_submit_run <- function(project, run, object, profile, refs, parameters, options, minutes) {
  worker_dir <- file.path(run, "worker")
  dir.create(worker_dir)
  source_files <- file.path(APP_ROOT, "bin", c("run-scrna-scenic", "scenic-loom.py", "scenic-consensus.py"))
  if (!all(file.copy(source_files, worker_dir))) stop("Could not copy the SCENIC worker files into the run directory.")
  reference <- switch(profile, human = "SCENIC hg38 mc_v10_clust", mouse = "SCENIC mm10 mc_v10_clust",
    custom = basename(refs[2]))
  if (profile != "custom") {
    manifest <- file.path(dirname(refs[[1]]), "SHA256SUMS")
    if (!file.copy(manifest, file.path(run, "SHA256SUMS")))
      stop("Could not copy the SCENIC reference manifest.")
  }
  writeLines(options$mode, file.path(run, "mode"))
  writeLines(as.character(options$seeds), file.path(run, "seed-count"))
  writeLines(options$focus, file.path(run, "focus-tf"))
  args <- c(object, refs[1:3], run, file.path(worker_dir, "scenic-loom.py"),
    file.path(R.home("bin"), "Rscript"), profile, if (length(refs) == 4L) refs[[4]] else "",
    as.character(unname(parameters)))
  time_option <- if (nzchar(minutes)) paste0("--time=", minutes) else character()
  phases <- if (identical(options$mode, "consensus"))
    c("consensus-baseline", "consensus-seed", "consensus-aggregate") else options$mode
  phase_labels <- if (length(phases) > 1L) c("baseline", "seed array", "aggregation") else options$mode
  suffixes <- if (length(phases) > 1L) c("", "_seeds", "_aggregate") else ""
  job_files <- if (length(phases) > 1L) c("job-id", "array-job-id", "aggregate-job-id") else "job-id"
  job_ids <- character()
  warnings <- character()
  for (i in seq_along(phases)) {
    phase <- phases[[i]]
    is_array <- identical(phase, "consensus-seed")
    target <- switch(phase, coverage = "coverage.tsv", "consensus-baseline" = "seeds/777/stage",
      "consensus-seed" = "seeds", "activities.tsv.gz")
    scheduler_options <- c(time_option, if (i > 1L) "--kill-on-invalid-dep=yes",
      if (is_array) paste0("--array=1-", options$seeds - 1L, "%2"),
      if (identical(phase, "coverage")) "--cpus-per-task=2",
      if (identical(phase, "consensus-aggregate")) "--cpus-per-task=10")
    ans <- tryCatch(submit_sbatch(project, "SCENIC", file.path(worker_dir, "run-scrna-scenic"),
      c(args, phase, as.character(options$seeds), as.character(options$recurrence), options$focus),
      "scenic", sample = paste0(basename(run), suffixes[[i]]), target = file.path(run, target), reference = reference,
      dependency_ids = tail(job_ids, 1L), sbatch_options = scheduler_options, quote_argv = TRUE,
      array_logs = is_array),
      error = function(e) paste("Submission unconfirmed.", conditionMessage(e)))
    job_id <- scenic_submission_id(project, run, ans, suffixes[[i]])
    if (!nzchar(job_id)) {
      if (grepl("QOSMaxWallDurationPerJobLimit", ans, fixed = TRUE)) {
        limit <- if (nzchar(minutes)) paste(minutes, "minutes") else "the default time limit"
        ans <- paste0("ERROR: Slurm rejected ", limit, " for this account on cpuq. ",
          "Enter a shorter job time limit in minutes and resubmit.")
      }
      if (!length(job_ids)) return(ans)
      return(paste0("ERROR: The ", phase_labels[[i]], " job did not submit. Accepted jobs: ",
        paste(job_ids, collapse = ", "), ".\n", ans))
    }
    writeLines(job_id, file.path(run, job_files[[i]]))
    job_ids <- c(job_ids, job_id)
    if (startsWith(ans, "Submission unconfirmed."))
      warnings <- c(warnings, paste0("Slurm accepted job ", job_id, ". Job history update failed. ",
        sub("^Submission unconfirmed\\. ", "", ans)))
  }
  summary <- if (length(phases) == 1L) paste("Submitted · Job ID:", job_ids) else
    paste0("Submitted consensus · ", paste(paste(phase_labels, job_ids), collapse = " · "))
  paste(c(summary, warnings), collapse = "\n")
}

scenic_server <- function(input, output, session, current_project) {
  receipt <- reactiveVal(NULL)
  observeEvent(input$scenic_profile, {
    defaults <- scenic_parameter_defaults(input$scenic_profile)
    for (key in names(defaults)) updateNumericInput(session, paste0("scenic_", key), value = defaults[[key]])
  }, ignoreInit = FALSE)
  observeEvent(input$submit_scenic, {
    p <- current_project()
    msg <- tryCatch({
      if (isTRUE(p$external_results)) stop("Create a writable analysis project to run SCENIC.")
      object <- scrna_processed_object_info(p)
      if (is.null(object)) stop("Complete input inspection or preprocessing to create a processed object.")
      profile <- input$scenic_profile %||% ""
      minutes <- trimws(input$scenic_time_minutes %||% "")
      if (nzchar(minutes) && (!grepl("^[1-9][0-9]*$", minutes) || is.na(suppressWarnings(as.integer(minutes)))))
        stop("Enter a positive whole number of minutes or leave the time limit blank.")
      parameters <- scenic_job_parameters(profile, input)
      options <- scenic_run_options(input)
      refs <- scenic_job_references(profile, input)
      parent <- file.path(scrna_output_dir(p), "scenic")
      dir.create(parent, recursive = TRUE, showWarnings = FALSE)
      run <- tempfile(format(Sys.time(), "%Y%m%d-%H%M%S-"), tmpdir = parent)
      if (!dir.create(run)) stop("Could not create the SCENIC output directory.")
      utils::write.table(data.frame(parameter = names(parameters), value = unname(parameters)),
        file.path(run, "parameters.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
      ans <- tryCatch(scenic_submit_run(p, run, object$path, profile, refs, parameters, options, minutes),
        error = function(e) paste0("ERROR: ", conditionMessage(e)))
      writeLines(ans, file.path(run, "receipt"))
      ans
    }, error = conditionMessage)
    receipt(list(project = p$id, message = msg))
  }, ignoreInit = TRUE)
  output$scenic_receipt <- renderText({ r <- receipt(); if (identical(r$project, current_project()$id)) r$message })
  runs <- reactivePoll(10000, session, checkFunc = function() {
    p <- current_project()
    if (!is_scrna_project(p)) return("")
    root <- file.path(scrna_output_dir(p), "scenic")
    files <- Sys.glob(file.path(root, "*", c("stage", "failed", "receipt", "activities.tsv.gz",
      "coverage.tsv", "module_coverage.tsv", "regulon_recurrence.tsv", "target_recurrence.tsv")))
    paste(c(root, files, as.numeric(file.info(files)$mtime)), collapse = "|")
  }, valueFunc = function() {
    sort(list.dirs(file.path(scrna_output_dir(current_project()), "scenic"), full.names = TRUE, recursive = FALSE), decreasing = TRUE)
  })
  progress <- reactive({
    p <- current_project()
    req(is_scrna_project(p))
    receipt()
    invalidateLater(15000, session)
    root <- file.path(scrna_output_dir(p), "scenic")
    dirs <- head(sort(list.dirs(root, recursive = FALSE), decreasing = TRUE), 5L)
    if (!length(dirs)) return(NULL)
    cards <- lapply(dirs, function(d) scenic_progress_card(p, d))
    tagList(h4("SCENIC progress"), cards[[1]],
      if (length(cards) > 1L) tags$details(class = "scenic-history",
        tags$summary(paste0("Previous runs (", length(cards) - 1L, ")")), cards[-1]))
  })
  output$scenic_progress <- renderUI(progress())
  output$scenic_run_progress <- renderUI(progress())
  for (view in c("scenic", "explorer_scenic")) local({
    prefix <- view
    run_id <- paste0(prefix, "_run")
    group_id <- paste0(prefix, "_group")
    rss_group_id <- paste0(prefix, "_rss_population")
    focus_id <- paste0(prefix, "_rss_focus")
    recurrence_focus_id <- paste0(prefix, "_recurrence_focus")
    tabs_id <- paste0(prefix, "_result_tab")
    selectable_runs <- reactive({
      dirs <- runs()
      dirs[vapply(dirs, function(dir) file.exists(file.path(dir, "activities.tsv.gz")) ||
        length(scenic_report_files(dir)) > 0L, logical(1))]
    })
    selected_run <- reactive({
      dirs <- selectable_runs()
      req(length(dirs))
      selected_choice(input[[run_id]], dirs, dirs[[1]])
    })
    read_recurrence <- reactive({
      path <- file.path(selected_run(), "regulon_recurrence.tsv")
      if (!file.exists(path)) return(NULL)
      result <- utils::read.delim(path, check.names = FALSE, colClasses = c(regulon = "character"))
      required <- c("regulon", "detected_runs", "total_runs", "recurrence", "stable_targets", "included")
      validate(need(all(required %in% names(result)), "The regulon recurrence report is missing required columns."))
      result[order(-result$recurrence, -result$stable_targets, result$regulon), required, drop = FALSE]
    })
    activity_data <- reactive({
      path <- file.path(selected_run(), "activities.tsv.gz")
      req(file.exists(path))
      utils::read.delim(path, check.names = FALSE, colClasses = c(cell = "character"))
    })
    aligned_metadata <- reactive({
      field <- req(input[[group_id]])
      meta <- scrna_embedding_table(current_project(), columns = field, max_points = Inf)
      if (!field %in% names(meta) || !all(activity_data()$cell %in% meta$cell))
        meta <- scenic_read_cell_metadata(current_project())
      tryCatch(scenic_align_metadata(activity_data(), meta, field),
        error = function(e) validate(need(FALSE, conditionMessage(e))))
    })
    rss_values <- reactive({
      field <- req(input[[group_id]])
      scores <- tryCatch(scenic_rss_table(activity_data(), aligned_metadata(), field),
        error = function(e) validate(need(FALSE, conditionMessage(e))))
      recurrence <- read_recurrence()
      if (!is.null(recurrence)) {
        association <- match(scores$regulon, recurrence$regulon)
        scores[c("detected_runs", "total_runs", "recurrence", "stable_targets")] <-
          recurrence[association, c("detected_runs", "total_runs", "recurrence", "stable_targets")]
      }
      scores
    })
    displayed_rss <- reactive({
      scores <- rss_values()
      groups <- unique(scores$group)
      group <- selected_choice(input[[rss_group_id]], groups, groups[[1]])
      scores[scores$group == group, , drop = FALSE]
    })
    output[[paste0(prefix, "_results")]] <- renderUI({
      dirs <- selectable_runs()
      if (!length(dirs)) return(NULL)
      run <- selected_run()
      scored <- file.exists(file.path(run, "activities.tsv.gz"))
      fields <- if (scored) scenic_metadata_choices(current_project()) else character(0)
      reports <- names(scenic_report_files(run))
      coverage <- intersect(c("coverage", "module_coverage"), reports)
      recurrence <- intersect(c("regulon_recurrence", "target_recurrence"), reports)
      panels <- list()
      if (length(fields)) {
        panels <- c(panels, list(
          tabPanel("Regulon specificity",
            uiOutput(paste0(prefix, "_rss_controls")),
            plotOutput(paste0(prefix, "_rss_plot"), height = "350px"),
            tableOutput(paste0(prefix, "_rss_top")),
            downloadButton(paste0(prefix, "_rss_tsv"), "Download RSS ranks", class = "btn-default btn-sm")),
          tabPanel("Mean AUCell", plotOutput(paste0(prefix, "_heatmap")),
            downloadButton(paste0(prefix, "_aucell_tsv"), "Download per-cell AUCell", class = "btn-default btn-sm"))))
      }
      if (length(recurrence)) {
        panels <- c(panels, list(tabPanel("Consensus stability",
          if ("regulon_recurrence" %in% recurrence) uiOutput(paste0(prefix, "_recurrence_control")),
          if ("regulon_recurrence" %in% recurrence) tableOutput(paste0(prefix, "_recurrence_table")),
          if ("regulon_recurrence" %in% recurrence)
            downloadButton(paste0(prefix, "_regulon_recurrence_tsv"), "Download regulon recurrence", class = "btn-default btn-sm"),
          if ("target_recurrence" %in% recurrence)
            downloadButton(paste0(prefix, "_target_recurrence_tsv"), "Download target recurrence", class = "btn-default btn-sm"))))
      }
      if (length(coverage)) {
        panels <- c(panels, list(tabPanel("Reference coverage",
          if ("coverage" %in% coverage)
            downloadButton(paste0(prefix, "_coverage_tsv"), "Download gene coverage", class = "btn-default btn-sm"),
          if ("module_coverage" %in% coverage)
            downloadButton(paste0(prefix, "_module_coverage_tsv"), "Download module coverage", class = "btn-default btn-sm"))))
      }
      field_default <- head(c(intersect(c("cell_type", "celltype", "CellType"), fields), fields), 1L)
      selected_tab <- if (length(panels)) {
        tabs <- vapply(panels, function(panel) panel$attribs[["data-value"]], character(1))
        selected_choice(isolate(input[[tabs_id]]), tabs, tabs[[1]])
      }
      tagList(
        selectInput(run_id, "Analysis run", choices = stats::setNames(dirs, basename(dirs)), selected = run),
        if (length(fields)) selectInput(group_id, "Group cells by", choices = fields,
          selected = selected_choice(isolate(input[[group_id]]), fields, field_default)),
        if (scored && !length(fields)) tags$p("This project has no categorical metadata field for grouping scored cells."),
        if (length(panels)) do.call(tabsetPanel, c(list(id = tabs_id, selected = selected_tab), panels)))
    })
    output[[paste0(prefix, "_rss_controls")]] <- renderUI({
      scores <- rss_values()
      groups <- unique(scores$group)
      regulons <- sort(unique(scores$regulon))
      fluidRow(
        column(6, selectInput(rss_group_id, "Population", choices = groups,
          selected = selected_choice(isolate(input[[rss_group_id]]), groups, groups[[1]]))),
        column(6, selectizeInput(focus_id, "Highlight a regulon", choices = c("None" = "", regulons),
          selected = selected_choice(isolate(input[[focus_id]]), c("", regulons), ""))))
    })
    output[[paste0(prefix, "_rss_plot")]] <- renderPlot({
      scenic_rss_rank_plot(displayed_rss(), input[[focus_id]] %||% "")
    })
    output[[paste0(prefix, "_rss_top")]] <- renderTable({
      scores <- displayed_rss()
      focus <- input[[focus_id]] %||% ""
      chosen <- seq_len(min(5L, nrow(scores)))
      display <- scores[sort(unique(c(chosen, which(scores$regulon == focus)))), , drop = FALSE]
      table <- data.frame(Rank = display$rank, Regulon = display$regulon, RSS = display$rss)
      if ("recurrence" %in% names(display)) {
        table[["Runs recovered"]] <- ifelse(is.na(display$detected_runs), "",
          paste0(display$detected_runs, " / ", display$total_runs))
        table[["Stable targets"]] <- display$stable_targets
      }
      table
    }, digits = 3, spacing = "s", rownames = FALSE)
    output[[paste0(prefix, "_heatmap")]] <- renderPlot({
      scenic_group_plot(activity_data(), aligned_metadata(), req(input[[group_id]]))
    })
    output[[paste0(prefix, "_recurrence_control")]] <- renderUI({
      report <- req(read_recurrence())
      regulons <- sort(unique(report$regulon))
      selectizeInput(recurrence_focus_id, "Find a regulon", choices = c("Most recurrent" = "", regulons),
        selected = selected_choice(isolate(input[[recurrence_focus_id]]), c("", regulons), ""))
    })
    output[[paste0(prefix, "_recurrence_table")]] <- renderTable({
      report <- req(read_recurrence())
      focus <- input[[recurrence_focus_id]] %||% ""
      rows <- if (focus %in% report$regulon) report[report$regulon == focus, , drop = FALSE] else utils::head(report, 12L)
      data.frame(Regulon = rows$regulon,
        "Runs recovered" = paste0(rows$detected_runs, " / ", rows$total_runs),
        Recurrence = sprintf("%.0f%%", 100 * rows$recurrence),
        "Stable targets" = rows$stable_targets,
        Included = ifelse(as.logical(rows$included), "Yes", "No"), check.names = FALSE)
    }, spacing = "s", rownames = FALSE)
    output[[paste0(prefix, "_rss_tsv")]] <- downloadHandler(
      filename = function() paste0("scenic_rss_", basename(selected_run()), ".tsv"),
      content = function(file) utils::write.table(rss_values(), file, sep = "\t", quote = TRUE, row.names = FALSE))
    output[[paste0(prefix, "_aucell_tsv")]] <- downloadHandler(
      filename = function() paste0("scenic_aucell_", basename(selected_run()), ".tsv.gz"),
      content = function(file) {
        path <- file.path(selected_run(), "activities.tsv.gz")
        req(file.exists(path))
        if (!file.copy(path, file, overwrite = TRUE)) stop("Could not copy the AUCell scores.")
      })
    for (report_name in c("coverage", "module_coverage", "regulon_recurrence", "target_recurrence")) local({
      kind <- report_name
      output[[paste0(prefix, "_", kind, "_tsv")]] <- downloadHandler(
        filename = function() paste0("scenic_", kind, "_", basename(selected_run()), ".tsv"),
        content = function(file) {
          run <- selected_run()
          reports <- scenic_report_files(run)
          req(kind %in% names(reports))
          source <- file.path(run, reports[[kind]])
          if (!file.copy(source, file, overwrite = TRUE)) stop("Could not copy the SCENIC report.")
        })
    })
  })
  runs
}
