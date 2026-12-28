library(shiny)

helpers <- c("%||%", "clean_name", "first_scalar_string", "clean_run_label", "safe_read_table", "as_design_bool", "trim_design_text",
  "project_design_df", "design_compare_columns", "deseq_subset_design", "deseq_compare_values",
  "deseq_model_columns", "deseq_subset_values", "deseq_subset_slug", "deseq_result_scope",
  "deseq_design_for_column", "deseq_validate_contrast", "deseq_settings_controls", "selected_choice",
  "completed_deseq_comparison_catalog", "format_comparison_label", "submit_deseq2_job",
  "sample_submission_message", "sample_submission_ui", "submit_screen_message", "parse_sbatch_job_id",
  "append_plan_message", "view_logs_button", "canonical_log_tool", "canonical_job_step", "deseq_recent_jobs_ui")
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% helpers) eval(expr)
}

root <- tempfile("deseq_model_")
dir.create(root)
project <- list(name = "fixture", data_dir = root, design_matrix_path = file.path(root, "metadata.tsv"), counts_only = TRUE)
fixture <- data.frame(sample = paste0("sample", 1:12), model = rep(c("LineA", "LineB"), c(8, 4)),
  treatment = c(rep(c("Control", "Treated"), each = 4), rep(c("Other", "Treated"), each = 2)),
  batch = rep(c("B1", "B2"), 6), group = c(rep(c("Control", "Treated"), each = 4), rep(c("Other", "Treated"), each = 2)),
  include = c(rep(TRUE, 11), FALSE), filename = paste0("sample", 1:12))
write.table(fixture, project$design_matrix_path, sep = "\t", row.names = FALSE, quote = FALSE)
stopifnot(identical(deseq_compare_values(project, "treatment", "LineA"), c("Control", "Treated")),
          identical(deseq_model_columns(project, "treatment", "LineA"), c("batch", "group")),
          NROW(deseq_subset_design(project)) == 11L)

controls <- xml2::read_html(as.character(deseq_settings_controls(project, "treatment", "Control", "Treated", "batch", "LineA")))
stopifnot(length(xml2::xml_find_all(controls, "//a[@data-value='model' or @data-value='comparison']")) == 0L,
          identical(xml2::xml_attr(xml2::xml_find_all(controls, "//select"), "id"),
            c("deseq_compare_col", "deseq_reference", "deseq_comparisons", "deseq_model_subset")),
          is.na(xml2::xml_attr(xml2::xml_find_first(controls, "//select[@id='deseq_comparisons']"), "multiple")),
          length(xml2::xml_find_all(controls, "//script[@data-for='deseq_compare_col' or @data-for='deseq_comparisons']")) == 0L,
          identical(xml2::xml_attr(xml2::xml_find_all(controls, "//input[@name='deseq_model_cols'][@type='checkbox']"), "value"), c("batch", "group")),
          identical(xml2::xml_attr(xml2::xml_find_all(controls, "//select[@id='deseq_comparisons']/option"), "value"), "Treated"),
          identical(xml2::xml_attr(xml2::xml_find_all(controls, "//input[@name='deseq_model_cols'][@checked]"), "value"), "batch"))

multiple <- xml2::read_html(as.character(deseq_settings_controls(project, "treatment", "Control", "Treated",
  c("batch", "group", "treatment", "model"), "LineA")))
stopifnot(identical(xml2::xml_attr(xml2::xml_find_all(multiple, "//input[@name='deseq_model_cols'][@checked]"), "value"),
  c("batch", "group")))

example <- project
example$design_matrix_path <- file.path(root, "treatment_only.tsv")
write.table(fixture[, c("sample", "treatment", "filename")], example$design_matrix_path, sep = "\t", row.names = FALSE, quote = FALSE)
simple <- xml2::read_html(as.character(deseq_settings_controls(example, model_cols = "batch")))
stopifnot(length(xml2::xml_find_all(simple, "//*[@id='deseq_model_cols']//input")) == 0L,
          grepl("Design Matrix Builder", xml2::xml_text(simple), fixed = TRUE))

snapshot1 <- deseq_design_for_column(project, "treatment", "batch", "LineA", "run1")
snapshot2 <- deseq_design_for_column(project, "treatment", "batch", "LineA", "run2")
design <- safe_read_table(snapshot1, col_classes = "character")
stopifnot(!identical(snapshot1, snapshot2), file.exists(snapshot1), file.exists(snapshot2),
          identical(names(design), c("sample", "batch", "treatment", "filename")),
          NROW(design) == 8L, identical(deseq_validate_contrast(design, "treatment", "Control", "Treated"), c("batch", "treatment")))
stopifnot(identical(deseq_result_scope("treatment"), ""),
          identical(deseq_result_scope("treatment", model_value = "LineA"), "model_LineA"),
          !identical(deseq_result_scope("treatment", "batch", "LineA"), "model_LineA"))

dir.create(file.path(root, "counts"))
writeLines("gene\tsample1", file.path(root, "counts", "count_matrix.txt"))
active_upstream_message <- function(...) ""
active_jobs_for_step <- function(...) data.frame()
record_preflight_failure <- function(project, step, msg, ...) paste("ERROR:", msg)
file_size_for <- file.size
SCRIPTS_DIR <- file.path(root, "scripts")
submitted <- list()
submit_sbatch <- function(project, step, script, argv, log_name, input_mode, sample, target, dependency_ids, quote_argv) {
  submitted[[length(submitted) + 1L]] <<- list(step = step, argv = argv, input_mode = input_mode, sample = sample, target = target, quote_argv = quote_argv)
  submit_screen_message(step, job_id = as.character(100 + length(submitted)))
}
messages <- c(submit_deseq2_job(project, "treatment", "Control", "Treated", model_cols = "batch", model_value = "LineA"),
              submit_deseq2_job(project, "treatment", "Control", "Treated", model_value = "LineA"))
stopifnot(length(submitted) == 2L, !identical(submitted[[1]]$target, submitted[[2]]$target),
          !identical(submitted[[1]]$sample, submitted[[2]]$sample), submitted[[1]]$quote_argv,
          grepl("model: ~ batch + treatment", submitted[[1]]$input_mode, fixed = TRUE))
confounded <- submit_deseq2_job(project, "treatment", "Control", "Treated", model_cols = "group", model_value = "LineA")
too_few <- submit_deseq2_job(project, "treatment", "Other", "Treated", model_value = "LineB")
stopifnot(grepl("confounded", confounded, fixed = TRUE), grepl("two independent samples", too_few, fixed = TRUE), length(submitted) == 2L)

# Results remain attributable when metadata columns have overlapping levels.
target <- submitted[[1]]$target
writeLines("gene\tstat\tpvalue", target)
writeLines("gene\tsample1", file.path(dirname(target), "normalized_counts_Treated_vs_Control(ref).txt"))
catalog <- completed_deseq_comparison_catalog(project)
stopifnot(nrow(catalog) == 1L, identical(catalog$compare_col, "treatment"))

receipt <- attr(sample_submission_message("DESeq2", c("Treated vs Control (adjusted)", "Treated vs Control"),
  messages, list(message = ""), unit = "comparison"), "receipt")
page <- xml2::read_html(as.character(sample_submission_ui(receipt)))
stopifnot(length(xml2::xml_find_all(page, "//details[@open]")) == 1L,
          identical(xml2::xml_attr(xml2::xml_find_all(page, "//tbody/tr/td/button"), "data-csl-log-job"), c("101", "102")))
page <- xml2::read_html(as.character(deseq_recent_jobs_ui(data.frame(step = c("DESeq2", "DESeq2", "GSEA"),
  job_id = c("101", "102", "103"), input_mode = c("adjusted", "unadjusted", "pathways"), slurm_state = c("COMPLETED", "FAILED", "RUNNING")))))
stopifnot(identical(xml2::xml_attr(xml2::xml_find_all(page, "//tbody/tr/td/button"), "data-csl-log-job"), c("102", "101")))
cat("DESeq2 model selection, preflight, result scope, and exact job log checks passed.\n")
