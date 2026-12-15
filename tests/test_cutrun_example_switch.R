# Switching a loaded example and immediately pressing Create can send both
# events before the browser acknowledges the updated shared paths.
root <- tempfile("cutrun-example-switch-")
dir.create(root)
root <- normalizePath(root)
make_example <- function(name) {
  base <- file.path(root, name)
  dir.create(file.path(base, "manifest"), recursive = TRUE)
  dir.create(file.path(base, "fastq"))
  reads <- paste0(name, "_R", 1:2, ".fastq")
  for (read in reads) writeLines(c("@read", "A", "+", "I"), file.path(base, "fastq", read))
  design <- data.frame(sample = name, filename = paste(reads, collapse = ","))
  write.table(design, file.path(base, "manifest", "design_matrix.txt"),
    sep = "\t", row.names = FALSE, quote = FALSE)
  base
}
peaks <- make_example("K562")
diff <- make_example("NC1015")
custom <- make_example("Study")
Sys.setenv(CSL_CUTRUN_EXAMPLE_ROOT = peaks, CSL_CUTRUN_DIFF_EXAMPLE_ROOT = diff,
  CSL_RESULTS_ROOT = file.path(root, "results"))
app <- new.env()
sys.source("app.R", app)
app$APP_HOME <- root
app$PROJECT_CONFIG_ROOT <- file.path(root, "projects")
app$LAST_PROJECT_PATH <- file.path(root, "last_project.txt")
app$LAST_ANALYSIS_PATH <- file.path(root, "last_analysis.txt")
app$JOBS_PATH <- file.path(root, "jobs.tsv")

shiny::testServer(app$MAIN_SERVER, {
  session$setInputs(analysis = "CUT&RUN", project_id = "__new__", web_main_tabs = "Setup",
    new_project_mode = "new", example_cutrun_variant = "peaks", new_fastq_location_mode = "one",
    new_species = "human", new_genome_version = "human_gencode50", new_cutrun_backend = "native",
    new_results_root = file.path(root, "custom_results"))
  stopifnot(is.null(example_dataset_feedback()))
  session$setInputs(use_example_dataset = 1L)
  stopifnot(isTRUE(example_dataset_feedback()$loaded))
  session$setInputs(new_fastq_dir = file.path(peaks, "fastq"), new_design_matrix_path = file.path(peaks, "manifest"),
    new_project_name = "study_one", example_cutrun_variant = "differential", create_project_config = 1L)
  saved <- app$discover_projects()[["cutrun/study_one"]]
  stopifnot(!is.null(saved), saved$cutrun_backend == "native",
    saved$fastq_dir == normalizePath(file.path(diff, "fastq")),
    startsWith(saved$data_dir, normalizePath(file.path(root, "custom_results"))),
    identical(read.delim(saved$design_matrix_path)$sample, "NC1015"))

  session$setInputs(example_cutrun_variant = "peaks", new_project_name = "study_two", use_example_dataset = 2L)
  missing_input <- file.path(diff, "manifest", "design_matrix.txt")
  stopifnot(file.rename(missing_input, paste0(missing_input, ".unavailable")))
  session$setInputs(example_cutrun_variant = "differential", create_project_config = 2L)
  stopifnot(!isTRUE(example_dataset_feedback()$loaded),
    grepl("unavailable", output$create_project_status), is.null(app$discover_projects()[["cutrun/study_two"]]))
  session$setInputs(new_fastq_dir = file.path(custom, "fastq"), create_project_config = 3L)
  stopifnot(grepl("other CUT&RUN example", output$create_project_status))
  session$setInputs(new_design_matrix_path = file.path(custom, "manifest"), create_project_config = 4L)
  saved <- app$discover_projects()[["cutrun/study_two"]]
  stopifnot(!is.null(saved), identical(read.delim(saved$design_matrix_path)$sample, "Study"),
    saved$fastq_dir == normalizePath(file.path(custom, "fastq")))
})
cat("CUT&RUN example switching, unavailable data and custom input recovery passed.\n")
