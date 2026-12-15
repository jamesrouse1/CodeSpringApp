# Run the actual marker lookup and Shiny state transitions against tiny inputs.
# The small-object helper is an external Rscript, just as in a real session.
root <- tempfile("marker queries ")
dir.create(root)
root <- normalizePath(root)
app <- new.env()
sys.source("app.R", app)
app$APP_HOME <- root
app$JOBS_PATH <- file.path(root, "jobs.tsv")
app$LAST_PROJECT_PATH <- file.path(root, "last_project.txt")
app$LAST_ANALYSIS_PATH <- file.path(root, "last_analysis.txt")
app$PROJECT_CONFIG_ROOT <- file.path(root, "projects")
app$SCRIPTS_DIR <- file.path(root, "Lab's helper scripts")
scripts <- file.path(app$SCRIPTS_DIR, "singleCellRNAseq")
dir.create(scripts, recursive = TRUE)
writeLines(c(
  "a <- commandArgs(TRUE)",
  "stopifnot(length(a) == 4L, nzchar(a[4]))",
  "cat(a[2], '\\n', file = paste0(a[1], '.calls'), append = TRUE)",
  "if (startsWith(a[2], 'FAIL')) { writeLines('partial result', a[3]); quit(status = 1L) }",
  "stopifnot(identical(a[2], 'CD8A (test)'))",
  "out <- gzfile(a[3], 'wt'); writeLines(c('cell\\texpression','cell A\\t2','cell B\\t0'), out); close(out)"
), file.path(scripts, "extract_seurat_marker_expression.R"))
p <- list(id = "scrna/test", analysis = "scRNA-seq", analysis_key = "scrna",
  name = "test", data_dir = file.path(root, "sample's data"), scrna_engine = "seurat")
obj <- file.path(p$data_dir, "scrna", "objects", "processed_seurat.rds")
dir.create(dirname(obj), recursive = TRUE)
writeLines("simulated checkpoint", obj)
scheduler <- new.env()
scheduler$jobs <- data.frame(target = character(), job_id = character(), slurm_state = character())
app$job_history <- function(...) scheduler$jobs
submitted <- list()
scheduler$reject <- FALSE
app$submit_scrna_object_query_job <- function(project, engine, task, object_path, output_path, value, object_version) {
  submitted[[length(submitted) + 1L]] <<- list(engine = engine, gene = value, path = output_path, version = object_version)
  if (scheduler$reject) return("No job ID")
  paste("Submitted batch job", length(submitted))
}
write_cache <- function(path, value) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  out <- gzfile(path, "wt")
  writeLines(c("cell\texpression", paste("cell A", value, sep = "\t")), out)
  close(out)
}

shiny::testServer(app$MAIN_SERVER, {
  session$setInputs(analysis = "scRNA-seq", project_id = "__new__", web_main_tabs = "Setup")
  session$setInputs(scrna_embedding_gene_exact = "GAP", scrna_violin_gene_exact = "CD")
  stopifnot(!nzchar(scrna_embedding_selected_gene()), !nzchar(scrna_violin_selected_gene()))
  session$setInputs(scrna_embedding_gene_exact = "GAPDH", scrna_embedding_gene_apply = 1L,
    scrna_violin_gene_exact = "CD74", scrna_violin_gene_apply = 1L)
  stopifnot(identical(scrna_embedding_selected_gene(), "GAPDH"), identical(scrna_violin_selected_gene(), "CD74"))
  session$setInputs(scrna_embedding_gene_exact = "N", scrna_violin_gene_exact = "C")
  stopifnot(identical(scrna_embedding_selected_gene(), "GAPDH"), identical(scrna_violin_selected_gene(), "CD74"))
  gene <- "CD8A (test)"
  values <- scrna_dashboard_marker_values(p, gene)
  stopifnot(identical(values$expression, c(2, 0)), length(submitted) == 0L)
  stopifnot(identical(scrna_dashboard_marker_values(p, gene), values), length(readLines(paste0(obj, ".calls"))) == 1L)

  gene <- "FAIL side"
  query <- app$scrna_marker_query(p, gene)
  write_cache(query$cache, 99)
  Sys.setFileTime(query$cache, query$modified - 10)
  stopifnot(is.null(scrna_dashboard_marker_values(p, gene)), length(submitted) == 1L, identical(submitted[[1L]]$version, query$version))
  scheduler$jobs <- data.frame(target = c(query$cache, paste0(query$cache, "extra")), job_id = c("1", "other"),
    slurm_state = c("RUNNING", "RUNNING"))
  stopifnot(NROW(app$scrna_object_query_jobs(p, query$cache)) == 1L)
  for (i in 1:3) stopifnot(is.null(scrna_dashboard_marker_values(p, gene)))
  stopifnot(length(readLines(paste0(obj, ".calls"))) == 2L, length(submitted) == 1L)
  scheduler$jobs$slurm_state[1] <- "FAILED"
  stopifnot(is.null(scrna_dashboard_marker_values(p, gene)), length(submitted) == 1L,
    grepl("retry", scrna_marker_messages[[scrna_marker_message_key(p, gene)]]))
  retry_marker_query(p, gene)
  stopifnot(is.null(scrna_dashboard_marker_values(p, gene)), length(submitted) == 2L)
  write_cache(query$cache, 4)
  stopifnot(identical(scrna_dashboard_marker_values(p, gene)$expression, 4))

  # Enter the large-object branch with a sparse file (no real RAM/data load).
  h5 <- file.path(dirname(obj), "processed_scanpy.h5ad")
  con <- file(h5, "wb"); seek(con, app$scrna_marker_local_limit + 1, origin = "start"); writeBin(as.raw(0), con); close(con)
  q <- p; q$scrna_engine <- "scanpy"
  app$scanpy_container_check <- function(...) stop("A large object must never enter the local extractor")
  gene <- "CD8A/test"
  large <- app$scrna_marker_query(q, gene)
  stopifnot(large$size > app$scrna_marker_local_limit,
    large$cache != app$scrna_marker_query(q, "CD8A test")$cache)
  write_cache(file.path(dirname(large$cache), "CD8A_test.tsv.gz"), 88)
  scheduler$jobs <- data.frame(target = large$cache, job_id = "42", slurm_state = "PENDING")
  stopifnot(is.null(scrna_dashboard_marker_values(q, gene)), length(submitted) == 2L)
  scheduler$jobs$slurm_state <- "FAILED"
  stopifnot(is.null(scrna_dashboard_marker_values(q, gene)), length(submitted) == 2L)
  retry_marker_query(q, gene)
  scheduler$reject <- TRUE
  stopifnot(is.null(scrna_dashboard_marker_values(q, gene)), length(submitted) == 3L)
  for (i in 1:3) stopifnot(is.null(scrna_dashboard_marker_values(q, gene)))
  stopifnot(length(submitted) == 3L, grepl("could not be started",
    scrna_marker_messages[[scrna_marker_message_key(q, gene)]]))
  scheduler$reject <- FALSE
  retry_marker_query(q, gene)
  stopifnot(is.null(scrna_dashboard_marker_values(q, gene)), length(submitted) == 4L)
  write_cache(large$cache, 8)
  stopifnot(identical(scrna_dashboard_marker_values(q, gene)$expression, 8))
  Sys.setFileTime(h5, Sys.time() + 3)
  stopifnot(app$scrna_marker_query(q, gene)$cache != large$cache,
    is.null(scrna_dashboard_marker_values(q, gene)), length(submitted) == 5L)
})
app$scrna_dashboard_gene_choices <- function(project) {
  c("CD81", "CD82", "CD83", "CD84", "CD86", "CD8A", "CD8B", "XCD8")
}
suggestions <- as.character(app$scrna_gene_match_input(list(), "gene", "cd8"))
values <- regmatches(suggestions, gregexpr('value="[^"]+"', suggestions))[[1L]]
stopifnot(identical(values, paste0('value="', c("CD8A", "CD8B", "CD81", "CD82", "CD83"), '"')))
cat("Marker cache identity, quoted paths, small/large routing, failure, retry and plotting values passed.\n")
