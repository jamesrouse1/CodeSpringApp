library(shiny)

# Exercise the file poll and the live table renderers in one open session.
# Use the production Shiny table fallback so this also works without DT.
definitions <- parse("app.R")
app <- new.env(parent = globalenv())
helpers <- c("%||%", "safe_read_table", "file_size_for", "scrna_output_dir", "analysis_key", "is_scrna_project",
  "scrna_de_result_file_choices", "scrna_de_display_label", "scrna_de_result_method_choices",
  "scrna_pathway_result_file_choices", "selected_choice", "render_csl_table",
  "normalize_csl_table_data", "format_pvalues_for_display", "pvalue_columns")
for (x in definitions) {
  if (is.call(x) && identical(x[[1]], quote(`<-`)) && is.symbol(x[[2]]) && as.character(x[[2]]) %in% helpers) eval(x, app)
}
app$DT_AVAILABLE <- FALSE
app$PROGRESS_REFRESH_MS <- 20000L
root <- tempfile("scrna_results_")
dir.create(file.path(root, "scrna", "differential_expression"), recursive = TRUE)
dir.create(file.path(root, "scrna", "tables"))
app$current_project <- function() list(data_dir = root, analysis_key = "scrna")
files <- file.path(root, "scrna", c(
  "differential_expression/pseudobulk_DESeq2__case_vs_control.tsv",
  "tables/differential_results_manifest.tsv", "tables/pathway_fgsea_ranked__case_vs_control.tsv",
  "tables/qc_summary_by_sample.tsv", "tables/doublet_summary_by_sample.tsv", "tables/doublet_calls.tsv"
))
outputs <- c("scrna_de_result_table", "scrna_de_manifest", "scrna_pathway_result_table",
  "scrna_qc_summary", "scrna_doublet_summary", "scrna_doublet_calls")
server_body <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
  identical(x[[2]], quote(server)), definitions)[[1L]][[3L]][[3L]]
wanted <- c("scrna_de_results_stamp", "scrna_qc_tables_stamp", paste0("output$", outputs))
handlers <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
  deparse1(x[[2]]) %in% wanted, as.list(server_body)[-1L])
stopifnot(length(handlers) == length(wanted))
server <- function(input, output, session) NULL
body(server) <- as.call(c(list(quote(`{`)), handlers))
environment(server) <- app
testServer(server, {
  session$setInputs(scrna_de_result_method = "pseudobulk",
    scrna_de_result_file = files[[1]], scrna_pathway_result_file = files[[3]])
  contents <- function() vapply(outputs, function(id) paste(output[[id]], collapse = ""), character(1))
  stopifnot(all(contents() == ""))
  written_at <- Sys.time() - 120
  for (i in 1:2) {
    # Identical file paths and sizes on both writes, just as when rerunning
    # an existing comparison or replacing a sample's QC summary.
    for (path in files) {
      writeLines(c("result", paste0("run", i)), path)
      Sys.setFileTime(path, written_at + i)
    }
    session$elapse(app$PROGRESS_REFRESH_MS + 1L)
    stopifnot(all(grepl(paste0("run", i), contents(), fixed = TRUE)))
  }
  unlink(files)
  session$elapse(app$PROGRESS_REFRESH_MS + 1L)
  stopifnot(all(contents() == ""))
})
unlink(root, recursive = TRUE)
cat("Single-cell comparison, pathway and QC tables follow file creation, replacement and deletion.\n")
