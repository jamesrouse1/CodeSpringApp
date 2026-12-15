library(shiny)
app <- new.env(parent = globalenv())
definitions <- parse('app.R')
helpers <- c('%||%', 'clean_name', 'analysis_key', 'project_config_dir', 'project_result_dir',
  'project_result_dir_is_safe', 'other_project_uses_results', 'reserve_project_results', 'discard_empty_project_folder',
  'project_creation_conflict', 'delete_project_results', 'project_job_rows', 'prune_project_job_history',
  'project_job_name_prefix', 'job_name_for')
for (x in definitions) if (is.call(x) && identical(x[[1]], as.name('<-')) &&
  is.symbol(x[[2]]) && as.character(x[[2]]) %in% helpers) eval(x, app)
root <- tempfile('project-conflicts-'); dir.create(root); root <- normalizePath(root)
app$PROJECT_CONFIG_ROOT <- file.path(root, 'configs')
app$DEFAULT_RESULTS_ROOT <- file.path(root, 'results')
dir.create(file.path(app$PROJECT_CONFIG_ROOT, 'rna'), recursive = TRUE)
dir.create(app$DEFAULT_RESULTS_ROOT)
reads <- file.path(root, 'reads'); dir.create(reads)
app$make_project <- function(name, external = FALSE) list(name = name, label = name,
  id = paste0('rna/', name), analysis_key = 'rna', analysis = 'RNA-seq',
  external_results = external, counts_only = FALSE, results_root = app$DEFAULT_RESULTS_ROOT,
  data_dir = file.path(app$DEFAULT_RESULTS_ROOT, name, 'data'),
  design_matrix_path = file.path(app$DEFAULT_RESULTS_ROOT, name, 'data/manifest/design_matrix.txt'))
app$new_project_from_inputs <- function(x) app$make_project(app$clean_name(x$new_project_name, 'project'))
app$discover_projects <- function() {
  configs <- list.files(file.path(app$PROJECT_CONFIG_ROOT, 'rna'), full.names = TRUE)
  lapply(configs, function(path) { p <- app$make_project(sub('\\.py$', '', basename(path))); p$source_config <- path; p })
}
app$cancelled <- character(); app$cancel_error <- FALSE
app$cancel_active_project_jobs <- function(p) {
  app$cancelled <- c(app$cancelled, p$name)
  if (app$cancel_error) 'ERROR: cancellation failed' else 'Cancelled active jobs'
}
app$JOBS_PATH <- file.path(root, 'jobs.tsv')
app$is_scrna_project <- function(p) FALSE
app$project_fastq_dirs <- function(p) reads
app$is_example_design <- function(p) FALSE
app$write_project_config <- function(p, create_only = FALSE) {
  dir.create(p$data_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(app$project_config_dir(p$analysis_key), paste0(p$name, '.py'))
  stopifnot(!create_only || !file.exists(path)); writeLines('created', path); path
}
app$write_last_project_id <- function(...) NULL
app$project_select_choices <- function(...) character()
app$modal <- ''; app$showModal <- function(x, ...) { app$modal <- as.character(x) }
app$removeModal <- function(...) { app$modal <- '' }
app$showNotification <- function(...) NULL
server_def <- Filter(function(x) is.call(x) && identical(x[[1]], as.name('<-')) &&
  identical(x[[2]], as.name('server')), definitions)[[1]][[3]]
statements <- as.list(server_def[[3]])[-1]
first <- which(vapply(statements, function(x) is.call(x) && length(x) >= 3 &&
  identical(x[[2]], as.name('pending_project_replacement')), logical(1)))
last <- which(vapply(statements, function(x) is.call(x) && length(x) >= 3 &&
  identical(x[[2]], as.name('metadata_cols_from_input')), logical(1))) - 1L
setup <- quote({
  scrna_example_mode <- reactiveVal(FALSE)
  projects <- reactiveVal(list())
  new_fastq_folders <- reactiveVal(character())
  example_dataset_feedback <- reactiveVal(NULL)
  new_project_input_values <- function() reactiveValuesToList(input)
})
body <- as.call(c(list(quote(`{`), setup), statements[first:last]))
server <- eval(as.call(list(quote(`function`), formals(function(input, output, session) NULL), body)), app)
fixture <- function(name) {
  p <- app$make_project(name); dir.create(p$data_dir, recursive = TRUE)
  writeLines('KEEP', file.path(p$data_dir, 'old-results.txt'))
  writeLines('old config', file.path(app$project_config_dir('rna'), paste0(name, '.py')))
  file.path(p$data_dir, 'old-results.txt')
}
old <- fixture('existing')
testServer(server, {
  session$setInputs(new_project_name = 'existing', analysis = 'RNA-seq')
  session$setInputs(create_project_config = 1)
  stopifnot(file.exists(old), length(app$cancelled) == 0,
    grepl('Project already exists', app$modal), !is.null(pending_project_replacement()))
  # Cancel has no mutation; reopening also requires a fresh decision.
  removeModal(); stopifnot(file.exists(old))
  session$setInputs(create_project_config = 2)
  session$setInputs(replacement_project_name = 'renamed', rename_new_project = 1)
  stopifnot(file.exists(old), is.null(pending_project_replacement()), length(app$cancelled) == 0)
  session$setInputs(new_project_name = 'renamed', create_project_config = 3)
  stopifnot(file.exists(old), dir.exists(file.path(app$DEFAULT_RESULTS_ROOT, 'renamed/data')), length(app$cancelled) == 0L)
  session$setInputs(new_project_name = 'existing', create_project_config = 4)
  # Changing the form invalidates the confirmation and must not delete either target.
  session$setInputs(new_project_name = 'changed', confirm_replace_project = 1)
  stopifnot(file.exists(old), !dir.exists(file.path(app$DEFAULT_RESULTS_ROOT, 'changed')))
  session$setInputs(new_project_name = 'existing', create_project_config = 5)
  app$cancel_error <- TRUE
  session$setInputs(confirm_replace_project = 2)
  stopifnot(file.exists(old), grepl('cancellation failed', output$create_project_status))
  app$cancel_error <- FALSE
  session$setInputs(create_project_config = 6)
  session$setInputs(confirm_replace_project = 3)
  stopifnot(!file.exists(old), dir.exists(file.path(app$DEFAULT_RESULTS_ROOT, 'existing/data')),
    grepl('Created project', output$create_project_status))
})
# An empty results directory is still a name conflict.
p <- app$make_project('empty'); dir.create(app$project_result_dir(p))
stopifnot(!is.null(app$project_creation_conflict(p)), app$project_creation_conflict(p)$can_replace)
# A saved config alone also triggers the dialog.
p <- app$make_project('config_only'); cfg <- file.path(app$project_config_dir('rna'), 'config_only.py')
writeLines('old', cfg); saved <- p; saved$source_config <- cfg
stopifnot(app$project_creation_conflict(p, list(saved))$can_replace)
saved$external_results <- TRUE
stopifnot(!app$project_creation_conflict(p, list(saved))$can_replace)
saved$external_results <- FALSE; saved$data_dir <- file.path(root, 'other/config_only/data')
stopifnot(!app$project_creation_conflict(p, list(saved))$can_replace)
p$external_results <- TRUE
stopifnot(!app$project_creation_conflict(p, list(saved))$can_replace)

# A flat RNA project and a new CUT&RUN project may share a name. Only
# the original RNA folder is deletable on explicit replacement in RNA.
old_rna <- app$make_project('example_dataset')
old_rna$source_config <- file.path(app$project_config_dir('rna'), 'example_dataset.py')
writeLines('old config', old_rna$source_config)
dir.create(old_rna$data_dir, recursive = TRUE)
scoped <- function(key, analysis) {
  p <- old_rna
  p$id <- paste(key, p$name, sep = '/'); p$analysis_key <- key; p$analysis <- analysis
  p$results_root <- file.path(app$DEFAULT_RESULTS_ROOT, 'by-pipeline', key)
  p$data_dir <- file.path(p$results_root, p$name, 'data')
  p$source_config <- file.path(app$project_config_dir(key), paste0(p$name, '.py'))
  p
}
rna <- scoped('rna', 'RNA-seq')
cutrun <- scoped('cutrun', 'CUT&RUN')
stopifnot(is.null(app$project_creation_conflict(cutrun, list(old_rna))))
duplicate <- app$project_creation_conflict(rna, list(old_rna, cutrun))
stopifnot(duplicate$can_replace, identical(duplicate$path, dirname(old_rna$data_dir)))
app$reserve_project_results(cutrun)
stopifnot(inherits(try(app$reserve_project_results(cutrun), silent = TRUE), 'try-error'))
shared <- cutrun; shared$data_dir <- old_rna$data_dir
stopifnot(!app$project_creation_conflict(rna, list(old_rna, shared))$can_replace)

# Legacy scheduler records had a pipeline label and no project ID. New records
# also identify the physical directory. Ambiguous and conflicting rows survive.
jobs <- data.frame(project = 'example_dataset',
  analysis = c('RNA-seq', 'CUT&RUN', 'RNA-seq', 'CUT&RUN', '', 'CUT&RUN'),
  project_id = c(rna$id, cutrun$id, '', '', '', cutrun$id),
  data_dir = c(rna$data_dir, cutrun$data_dir, '', '', '', rna$data_dir))
utils::write.table(jobs, app$JOBS_PATH, sep = '\t', row.names = FALSE)
stopifnot(identical(which(app$project_job_rows(old_rna, jobs)), 3L),
  identical(which(app$project_job_rows(rna, jobs)), 1L),
  identical(which(app$project_job_rows(cutrun, jobs)), 2L),
  app$prune_project_job_history(cutrun) == 1L)
expected <- jobs[c(1,3,4,5,6), ]; rownames(expected) <- NULL
stopifnot(identical(read.delim(app$JOBS_PATH, colClasses = 'character'), expected))
stopifnot(!startsWith(app$job_name_for(rna, 'FastQC'), app$project_job_name_prefix(cutrun)),
  startsWith(app$job_name_for(cutrun, 'FastQC'), app$project_job_name_prefix(cutrun)),
  !startsWith(app$job_name_for(old_rna, 'FastQC'), app$project_job_name_prefix(rna)))
unlink(root, recursive = TRUE)
cat('Project collision, rename, cancellation failure, stale confirmation and explicit replacement checks passed.\n')
