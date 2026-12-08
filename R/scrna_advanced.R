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

scenic_controls <- function() {
  tagList(h4("SCENIC regulon activity"), p("Infer regulatory networks with GRNBoost2, prune targets with cisTarget, and score each cell with AUCell."),
    selectInput("scenic_profile", "Reference files", choices = c("Choose a reference set" = "",
      "Human (hg38)" = "human", "Mouse (mm10)" = "mouse", "Custom references" = "custom")),
    conditionalPanel("input.scenic_profile == 'custom'",
      textInput("scenic_tf", "Transcription factor list"),
      textInput("scenic_db", "Species-matched Feather v2 ranking database"),
      textInput("scenic_motifs", "Matching motif annotations")),
    actionButton("submit_scenic", "Submit SCENIC job"), textOutput("scenic_receipt"),
    uiOutput("scenic_results"), plotOutput("scenic_heatmap"))
}

scenic_server <- function(input, output, session, current_project) {
  receipt <- reactiveVal(NULL)
  observeEvent(input$submit_scenic, {
    p <- current_project()
    msg <- tryCatch({
      if (isTRUE(p$external_results)) stop("Create a writable analysis project to run SCENIC.")
      object <- scrna_processed_object_info(p)
      if (is.null(object)) stop("Complete input inspection or preprocessing to create a processed object.")
      profile <- input$scenic_profile %||% ""
      refs <- scenic_job_references(profile, input)
      parent <- file.path(scrna_output_dir(p), "scenic")
      dir.create(parent, recursive = TRUE, showWarnings = FALSE)
      run <- tempfile(format(Sys.time(), "%Y%m%d-%H%M%S-"), tmpdir = parent)
      if (!dir.create(run)) stop("Could not create the SCENIC output directory.")
      ans <- submit_sbatch(p, "SCENIC", file.path(APP_ROOT, "bin", "run-scrna-scenic"),
        c(object$path, refs[1:3], run, file.path(APP_ROOT, "bin", "scenic-loom.py"),
          file.path(R.home("bin"), "Rscript"), profile, refs[-(1:3)]),
        "scenic", sample = basename(run), target = file.path(run, "activities.tsv.gz"), quote_argv = TRUE)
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
    files <- Sys.glob(file.path(root, "*", c("stage", "failed", "receipt", "activities.tsv.gz")))
    paste(c(root, files, as.numeric(file.info(files)$mtime)), collapse = "|")
  }, valueFunc = function() {
    sort(list.dirs(file.path(scrna_output_dir(current_project()), "scenic"), full.names = TRUE, recursive = FALSE), decreasing = TRUE)
  })
  output$scenic_progress <- renderUI({
    req(is_scrna_project(current_project()))
    dirs <- runs()
    if (!length(dirs)) return(NULL)
    tagList(h4("SCENIC runs"), lapply(head(dirs, 5L), function(d) {
      files <- file.path(d, c("failed", "stage", "receipt"))
      files <- files[file.exists(files)]
      div(class = "read-source-note", strong(basename(d)), " · ",
        if (length(files)) paste(readLines(files[[1]], warn = FALSE), collapse = " ") else "Queued")
    }))
  })
  for (view in c("scenic", "explorer_scenic")) local({
    prefix <- view
    run_id <- paste0(prefix, "_run")
    group_id <- paste0(prefix, "_group")
  output[[paste0(prefix, "_results")]] <- renderUI({
    dirs <- runs()
    if (prefix == "explorer_scenic") dirs <- dirs[file.exists(file.path(dirs, "activities.tsv.gz"))]
    if (!length(dirs)) return(NULL)
    selected <- selected_choice(isolate(input[[run_id]]), dirs, dirs[[1]])
    fields <- scrna_embedding_filter_fields(current_project())
    tagList(if (any(file.exists(file.path(dirs, "activities.tsv.gz"))))
        tags$p("For a per-cell UMAP, open Results Explorer and choose Color by → Regulon activity."),
      selectInput(run_id, "Analysis run", choices = stats::setNames(dirs, basename(dirs)), selected = selected),
      if (length(fields)) selectInput(group_id, "Group activity plot by", choices = fields,
        selected = selected_choice(isolate(input[[group_id]]), fields, fields[[1]])) else tags$p("No grouping column is available in this embedding."))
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
