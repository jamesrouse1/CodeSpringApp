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

scenic_controls <- function() {
  tagList(h4("SCENIC regulon activity"), p("Infer regulatory networks with GRNBoost2, prune targets with cisTarget, and score each cell with AUCell."),
    selectInput("scenic_profile", "Reference files", choices = c("Choose a reference set" = "", "Human · Yunus HGNC / hg38" = "human", "Mouse or other custom references" = "custom")),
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
      if (!profile %in% c("human", "custom")) stop("Choose a species-matched SCENIC reference set.")
      refs <- if (profile == "human") file.path("/grid/bsr/home/rouse/yunus/scenic/data/scenic_resources",
        c("hs_hgnc_tfs.txt", "hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather",
          "motifs-v9-nr.hgnc-m0.001-o0.0.tbl")) else vapply(c("scenic_tf", "scenic_db", "scenic_motifs"), function(key) trimws(input[[key]]), character(1))
      if (any(!startsWith(refs, "/") | file.access(refs, 4) != 0 | dir.exists(refs))) stop("Choose three readable reference files using absolute server paths.")
      if (!identical(readBin(refs[[2]], "raw", 6L), charToRaw("ARROW1")))
        stop("Choose a valid Feather v2 gene-versus-motif ranking database.")
      parent <- file.path(scrna_output_dir(p), "scenic")
      dir.create(parent, recursive = TRUE, showWarnings = FALSE)
      run <- tempfile(format(Sys.time(), "%Y%m%d-%H%M%S-"), tmpdir = parent)
      if (!dir.create(run)) stop("Could not create the SCENIC output directory.")
      ans <- submit_sbatch(p, "SCENIC", file.path(APP_ROOT, "bin", "run-scrna-scenic"),
        c(object$path, refs, run, file.path(APP_ROOT, "bin", "scenic-loom.py"), file.path(R.home("bin"), "Rscript"), profile),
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
  output$scenic_results <- renderUI({
    dirs <- runs()
    if (!length(dirs)) return(NULL)
    selected <- selected_choice(isolate(input$scenic_run), dirs, dirs[[1]])
    fields <- scrna_embedding_filter_fields(current_project())
    tagList(if (any(file.exists(file.path(dirs, "activities.tsv.gz"))))
        tags$p("For a per-cell UMAP, open Results Explorer and choose Color by → Regulon activity."),
      selectInput("scenic_run", "Analysis run", choices = stats::setNames(dirs, basename(dirs)), selected = selected),
      if (length(fields)) selectInput("scenic_group", "Group activity plot by", choices = fields,
        selected = selected_choice(isolate(input$scenic_group), fields, fields[[1]])) else tags$p("No grouping column is available in this embedding."))
  })
  output$scenic_heatmap <- renderPlot({
    run <- input$scenic_run
    req(length(run) == 1L, run %in% runs())
    path <- file.path(run, "activities.tsv.gz")
    log <- file.path(run, c("failed", "stage", "receipt"))
    log <- log[file.exists(log)]
    validate(need(file.exists(path), if (length(log)) paste(readLines(log[[1]], warn = FALSE), collapse = " ") else "Queued"))
    field <- req(input$scenic_group)
    meta <- scrna_embedding_table(current_project(), columns = field, max_points = Inf)
    scenic_group_plot(utils::read.delim(path, check.names = FALSE, colClasses = c(cell = "character")), meta, field)
  })
  runs
}
