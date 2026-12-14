library(shiny)

helpers <- c(
  "%||%", "GSEAPY_GENESET_OPTIONS", "clean_name", "first_scalar_string", "clean_run_label",
  "format_comparison_label", "parse_comparison_label", "completed_deseq_comparison_catalog",
  "completed_project_level_runs", "parse_sbatch_job_id", "submit_screen_message",
  "append_plan_message", "sample_submission_message", "sample_submission_ui", "view_logs_button", "canonical_log_tool",
  "write_gseapy_script", "write_gseapy_shell_script", "submit_gseapy_job", "submit_gseapy_jobs",
  "pipeline_stepper_ui", "tool_panel_id", "status_label", "status_css_key", "analysis_key", "is_scrna_project",
  "is_cutrun_project", "cutrun_backend", "is_nfcore_cutrun_project"
)
definitions <- parse("app.R")
for (expression in definitions) {
  if (is.call(expression) && identical(expression[[1]], as.name("<-")) &&
      is.symbol(expression[[2]]) && as.character(expression[[2]]) %in% helpers) eval(expression)
}

# Exercise actual comparison discovery and generated GSEA script paths, while
# substituting for the scheduler and the saved project design.
root <- tempfile("gsea_submission_")
project <- list(name = "fixture", data_dir = file.path(root, "data"), results_root = root)
design_compare_columns <- function(project) "treatment"
project_design_df <- function(project) data.frame(treatment = c("control", "treated"))
file_size_for <- file.size
genome_species <- function(project) "human"
active_upstream_message <- function(...) ""
SCRIPTS_DIR <- file.path(root, "scripts")
active <- data.frame()
active_jobs_for_step <- function(...) active
submitted <- list()
failed_database <- ""
submit_sbatch_wrap <- function(project, step, command, log_name, input_mode, target, reference) {
  submitted[[length(submitted) + 1L]] <<- list(step = step, mode = input_mode, target = target, database = reference)
  if (identical(reference, failed_database)) return("ERROR: Scheduler refused the job.")
  submit_screen_message(step, job_id = as.character(1000 + length(submitted)))
}

for (scope in c("male", "female")) {
  deseq_dir <- file.path(project$data_dir, "deseq2", scope)
  dir.create(deseq_dir, recursive = TRUE)
  writeLines("gene\ta\tb", file.path(deseq_dir, "normalized_counts_treated_vs_control(ref).txt"))
  writeLines("gene\tstat\tpvalue", file.path(deseq_dir, "DEG_treated_vs_control(ref).txt"))
}
catalog <- completed_deseq_comparison_catalog(project)
male <- catalog$key[catalog$scope == "male"]
female <- catalog$key[catalog$scope == "female"]
hallmark <- "MSigDB_Hallmark_2020"
encode <- "ENCODE_TF_ChIP-seq_2015"
reactome <- "Reactome_Pathways_2024"

result <- attr(submit_gseapy_jobs(project, male, c(hallmark, encode, hallmark)), "receipt")
stopifnot(identical(result$unit, "database"), identical(result$jobs$sample, c(hallmark, encode)),
          identical(result$jobs$job_id, c("1001", "1002")), length(submitted) == 2L,
          all(vapply(submitted, `[[`, character(1), "step") == "GSEA"),
          grepl("report.gseapy.ENCODE_TF_ChIP-seq_2015.csv", submitted[[2L]]$target, fixed = TRUE),
          grepl("GSEA submitted for 2 databases", as.character(sample_submission_ui(result)), fixed = TRUE))

active <- data.frame(target = submitted[[1L]]$target)
failed_database <- encode
result <- attr(submit_gseapy_jobs(project, male, c(hallmark, encode, reactome)), "receipt")
stopifnot(identical(result$jobs$sample, c(encode, reactome)), identical(result$jobs$job_id, c("", "1004")),
          grepl("Already active:", result$note, fixed = TRUE), length(submitted) == 4L)

invisible(submit_gseapy_jobs(project, female, hallmark))
scripts <- list.files(file.path(root, "log"), pattern = "hallmark.*\\.sh$", ignore.case = TRUE, full.names = TRUE)
stopifnot(length(scripts) == 2L, any(grepl("_female_", scripts, fixed = TRUE)), any(grepl("_male_", scripts, fixed = TRUE)),
          !identical(submitted[[1L]]$target, submitted[[5L]]$target))
# Two databases in one scope are one comparison. The same contrast in a
# different model scope must still be counted as its own comparison.
for (idx in c(1L, 2L, 5L)) writeLines("term,pvalue", submitted[[idx]]$target)
done <- completed_project_level_runs(project, "GSEA")
stopifnot(length(done) == 3L, length(unique(sub(" - .*$", "", done))) == 2L)

# Exercise both progress surfaces with a real output tree and raw status labels.
project$analysis_key <- "rna"
steps <- c("DESeq2", "GSEA")
run_step_meta <- function(project) data.frame(order = seq_along(steps), step = steps)
current_project <- function() project
existing_project_selected <- function() TRUE
import_layout <- function() NULL
progress_status <- function() data.frame(step = steps, status = "Complete",
  input = "treatment: treated vs control", detail = "Complete: treated vs control - Hallmark")
completed_rna_comparisons <- function() completed_deseq_comparison_catalog(project)
server_definition <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
  identical(x[[2]], quote(server)), definitions)[[1]][[3]]
outputs <- c("rna_comparison_summaries", "pipeline_progress_cards", "output$run_pipeline_stepper", "output$pipeline_stepper")
statements <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
  deparse1(x[[2]]) %in% outputs, as.list(server_definition[[3]])[-1])
stopifnot(length(statements) == length(outputs))
server <- function(input, output, session) NULL
body(server) <- as.call(c(list(quote(`{`), quote(progress_refresh <- reactiveVal(0L))), statements))
testServer(server, {
  check_counts <- function(counts) {
    for (html in list(output$pipeline_stepper$html, output$run_pipeline_stepper$html)) {
      stopifnot(!grepl("treated|control|Hallmark", html), all(vapply(unique(counts), function(count) {
        label <- sprintf("<em>%d completed comparison%s</em>", count, if (count == 1L) "" else "s")
        length(regmatches(html, gregexpr(label, html, fixed = TRUE))[[1]]) == sum(counts == count)
      }, logical(1))))
    }
  }
  check_counts(c(2L, 2L))
  unlink(submitted[[5L]]$target)
  progress_refresh(1L)
  session$flushReact()
  check_counts(c(2L, 1L))
  unlink(c(submitted[[1L]]$target, submitted[[2L]]$target))
  progress_refresh(2L)
  session$flushReact()
  check_counts(c(2L, 0L))
})

no_sets <- tryCatch(submit_gseapy_jobs(project, male, character(0)), error = conditionMessage)
unknown_set <- tryCatch(submit_gseapy_jobs(project, male, c(hallmark, "unknown")), error = conditionMessage)
no_comparison <- tryCatch(submit_gseapy_jobs(project, "missing", hallmark), error = conditionMessage)
stopifnot(grepl("Select at least one", no_sets, fixed = TRUE), grepl("available pathway databases", unknown_set, fixed = TRUE),
          grepl("completed DESeq2 comparison", no_comparison, fixed = TRUE), length(submitted) == 5L)
cat("Bulk RNA GSEA multi-database submission checks passed.\n")
