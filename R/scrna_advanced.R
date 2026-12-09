scrna_available_tabs <- function(p, root = scrna_output_dir(p)) {
  figs <- list.files(file.path(root, "figures"))
  coords <- file.exists(file.path(root, "tables", c("input_umap_coordinates.tsv", "umap_coordinates.tsv", "initial_umap_coordinates.tsv", "preintegration_umap_coordinates.tsv")))
  has_map <- any(coords) || any(grepl("umap.*[.]png$", figs, ignore.case = TRUE))
  c(if (has_map) "Interactive UMAP", if (any(coords)) "Save UMAP",
    if (length(Sys.glob(file.path(root, "scenic", "*", "activities.tsv.gz")))) "SCENIC",
    if (any(coords) && !is.null(scrna_processed_object_info(p))) "Violins",
    if (any(grepl("^07_marker_annotation_(dotplot|heatmap)", figs))) "Marker panels",
    if ("08_cluster_marker_heatmap.png" %in% figs) "Cluster markers",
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
  preferred <- grep("signature|score|aucell|regulon", fields, ignore.case = TRUE, value = TRUE)
  unique(c(preferred, fields))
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

scenic_submission_id <- function(project, run, receipt) {
  id <- parse_sbatch_job_id(receipt)
  if (nzchar(id)) return(id)
  # sbatch's response is logged before the shared manifest and job history.
  log <- file.path(dirname(project$data_dir), "log",
    paste0("submit_scenic_", clean_name(basename(run)), ".txt"))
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
  logs <- lapply(paths, function(path) {
    if (!file.exists(path) || file.access(path, 4L) != 0L) return("")
    read_log_excerpt(path, n = 40L)
  })
  logs <- logs[vapply(logs, function(x) nzchar(trimws(x)), logical(1))]
  if (!length(logs)) return(div(class = "scenic-run-detail",
    "No readable worker output is available for this run. Expected Slurm files:",
    tags$pre(paste(paths[c("Slurm error", "Slurm output")], collapse = "\n"))))
  # Prefer the traceback from stderr even when stdout contains progress messages.
  lines <- unlist(strsplit(unlist(logs[intersect(c("Slurm error", "Worker log", "Batch log", "Slurm output"), names(logs))]),
    "\n", fixed = TRUE), use.names = FALSE)
  errors <- grep("^[[:alnum:]_.]*(Error|Exception):|^pyscenic: error:|^slurmstepd: error:", lines, value = TRUE)
  tagList(if (length(errors)) tags$pre(class = "scenic-error-summary", errors[[1]]),
    tags$details(tags$summary("View run log"), lapply(names(logs), function(label)
      tagList(tags$strong(label), tags$pre(logs[[label]])))))
}

scenic_progress_card <- function(project, run) {
  steps <- c("Preparing counts" = "Prepare counts", "Checking reference compatibility" = "Check references",
    "GRNBoost2" = "Infer network", "cisTarget" = "Prune targets", "AUCell" = "Score cells")
  stage <- scenic_read_status(file.path(run, "stage"))
  current <- match(stage, names(steps), nomatch = 0L)
  receipt <- scenic_read_status(file.path(run, "receipt"))
  job <- scenic_submission_id(project, run, receipt)
  failure <- scenic_read_status(file.path(run, "failed"))
  ready <- file.exists(file.path(run, "activities.tsv.gz"))
  scheduler <- if (!ready && !nzchar(failure) && nzchar(job)) slurm_scheduler_state(job) else ""
  stopped <- fetchngs_job_is_terminal(scheduler)
  rejected <- startsWith(receipt, "ERROR:") && !nzchar(job)
  problem <- nzchar(failure) || stopped || rejected
  completed <- if (ready) length(steps) else max(0L, current - 1L)
  status <- if (ready) "Complete" else if (rejected) "Submission failed" else if (problem) "Stopped" else if (
    scheduler %in% c("PENDING", "CONFIGURING")) "Queued" else if (scheduler == "RUNNING") "Running" else if (
    nzchar(scheduler)) scheduler else if (current) "Last reported" else if (nzchar(job)) "Submitted" else "Submission unconfirmed"
  detail <- if (ready) "Regulon scores are available in Results Explorer." else if (nzchar(failure)) sub(" See Logs for the job output.", "", failure, fixed = TRUE) else if (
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

scenic_controls <- function() {
  tagList(h4("SCENIC regulon activity"), p("Infer regulatory networks with GRNBoost2, prune targets with cisTarget, and score each cell with AUCell."),
    selectInput("scenic_profile", "Reference files", choices = c("Choose a reference set" = "",
      "Human (hg38)" = "human", "Mouse (mm10)" = "mouse", "Custom references" = "custom")),
    conditionalPanel("input.scenic_profile == 'custom'",
      textInput("scenic_tf", "Transcription factor list"),
      textInput("scenic_db", "Species-matched Feather v2 ranking database"),
      textInput("scenic_motifs", "Matching motif annotations")),
    tags$details(tags$summary("Advanced SCENIC settings"),
      checkboxInput("scenic_adjust_parameters", "Customize analysis thresholds", FALSE),
      conditionalPanel("input.scenic_adjust_parameters",
        numericInput("scenic_min_genes", "Minimum module size (genes)", 20, min = 2, step = 1),
        numericInput("scenic_nes_threshold", "Motif enrichment NES threshold", 3, min = 0.1, step = 0.1),
        numericInput("scenic_rank_threshold", "Ranking cutoff (genes)", 5000, min = 1, step = 100),
        numericInput("scenic_auc_threshold", "Motif AUC cutoff (fraction of ranked genes)", 0.05, min = 0.001, max = 1, step = 0.01),
        helpText("Lower module-size or NES thresholds retain more candidates with weaker support. These settings do not change the AUCell scoring cutoff."))),
    textInput("scenic_time_minutes", "Job time limit in minutes (optional)", placeholder = "Use the partition default"),
    actionButton("submit_scenic", "Submit SCENIC job"), textOutput("scenic_receipt"),
    uiOutput("scenic_run_progress"), uiOutput("scenic_results"))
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
      time_option <- if (nzchar(minutes)) paste0("--time=", minutes) else character()
      parameters <- scenic_job_parameters(profile, input)
      refs <- scenic_job_references(profile, input)
      parent <- file.path(scrna_output_dir(p), "scenic")
      dir.create(parent, recursive = TRUE, showWarnings = FALSE)
      run <- tempfile(format(Sys.time(), "%Y%m%d-%H%M%S-"), tmpdir = parent)
      if (!dir.create(run)) stop("Could not create the SCENIC output directory.")
      utils::write.table(data.frame(parameter = names(parameters), value = unname(parameters)),
        file.path(run, "parameters.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
      reference <- switch(profile, human = "SCENIC hg38 mc_v10_clust", mouse = "SCENIC mm10 mc_v10_clust",
        custom = basename(refs[2]))
      ans <- tryCatch(submit_sbatch(p, "SCENIC", file.path(APP_ROOT, "bin", "run-scrna-scenic"),
        c(object$path, refs[1:3], run, file.path(APP_ROOT, "bin", "scenic-loom.py"),
          file.path(R.home("bin"), "Rscript"), profile, if (length(refs) == 4L) refs[[4]] else "",
          as.character(unname(parameters))),
        "scenic", sample = basename(run), target = file.path(run, "activities.tsv.gz"), reference = reference,
        sbatch_options = time_option, quote_argv = TRUE),
        error = function(e) {
          job <- scenic_submission_id(p, run, "")
          if (nzchar(job)) return(paste0("Job ID: ", job, "\nSlurm accepted the job. Job history update failed: ", conditionMessage(e)))
          paste("Submission unconfirmed.", conditionMessage(e))
        })
      if (startsWith(ans, "ERROR:") && grepl("QOSMaxWallDurationPerJobLimit", ans, fixed = TRUE)) {
        limit <- if (nzchar(minutes)) paste(minutes, "minutes") else "the default time limit"
        ans <- paste0("ERROR: Slurm rejected ", limit, " for this account on cpuq. ",
          "Enter a shorter job time limit in minutes and resubmit. No job was created.")
      }
      writeLines(ans, file.path(run, "receipt"))
      if (startsWith(ans, "Submitted") && nzchar(parse_sbatch_job_id(ans)))
        paste("Submitted · Job ID:", parse_sbatch_job_id(ans)) else ans
    }, error = conditionMessage)
    receipt(list(project = p$id, message = msg))
  }, ignoreInit = TRUE)
  output$scenic_receipt <- renderText({ r <- receipt(); if (identical(r$project, current_project()$id)) r$message })
  runs <- reactivePoll(10000, session, checkFunc = function() {
    p <- current_project()
    if (!is_scrna_project(p)) return("")
    root <- file.path(scrna_output_dir(p), "scenic")
    files <- Sys.glob(file.path(root, "*", c("stage", "failed", "receipt", "activities.tsv.gz")))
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
  output[[paste0(prefix, "_results")]] <- renderUI({
    dirs <- runs()
    dirs <- dirs[file.exists(file.path(dirs, "activities.tsv.gz"))]
    if (!length(dirs)) return(NULL)
    selected <- selected_choice(isolate(input[[run_id]]), dirs, dirs[[1]])
    fields <- scrna_embedding_filter_fields(current_project())
    tagList(if (any(file.exists(file.path(dirs, "activities.tsv.gz"))))
        tags$p("For a per-cell UMAP, open Results Explorer and choose Color by → Regulon activity."),
      selectInput(run_id, "Analysis run", choices = stats::setNames(dirs, basename(dirs)), selected = selected),
      if (length(fields)) selectInput(group_id, "Group activity plot by", choices = fields,
        selected = selected_choice(isolate(input[[group_id]]), fields, fields[[1]])) else tags$p("No grouping column is available in this embedding."),
      if (prefix == "scenic" && length(fields)) plotOutput("scenic_heatmap"))
  })
  output[[paste0(prefix, "_heatmap")]] <- renderPlot({
    run <- input[[run_id]]
    req(length(run) == 1L, run %in% runs())
    path <- file.path(run, "activities.tsv.gz")
    log <- file.path(run, c("failed", "stage", "receipt"))
    log <- log[file.exists(log)]
    validate(need(file.exists(path), if (length(log)) paste(readLines(log[[1]], warn = FALSE), collapse = " ") else "Queued"))
    field <- req(input[[group_id]])
    meta <- scrna_embedding_table(current_project(), columns = field, max_points = Inf)
    scenic_group_plot(utils::read.delim(path, check.names = FALSE, colClasses = c(cell = "character")), meta, field)
  })
  })
  runs
}
