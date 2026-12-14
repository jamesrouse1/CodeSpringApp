library(shiny)

# Use the production file selectors with two project directories. A previous
# tool, sample or file can still be present while Shiny replaces the controls.
definitions <- parse("app.R")
app <- new.env(parent = globalenv())
helpers <- c("%||%", "analysis_key", "is_chip_project", "is_cutrun_project", "normalize_cutrun_backend", "cutrun_backend", "is_nfcore_cutrun_project",
  "atac_file_tool_label", "selected_choice", "chromatin_tool_files", "chromatin_file_tool_choices",
  "cutrun_file_sample_choices", "result_file_sample", "filter_result_files_by_sample", "validated_project_result_path", "path_is_within")
for (x in definitions) {
  if (is.call(x) && identical(x[[1]], quote(`<-`)) && is.symbol(x[[2]]) && as.character(x[[2]]) %in% helpers) eval(x, app)
}
app$project_samples <- function(p) c("S1", "S2")
workspace <- tempfile()
dir.create(workspace)
workspace <- normalizePath(workspace)
fixture <- function(project, relative) {
  path <- file.path(workspace, project, relative)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines("fixture", path)
  path
}
chip_qc <- fixture("chip", "fastqc/S1/S1_fastqc.html")
chip_screen <- fixture("chip", "fastqc_cutadapt/S2/S2_screen.txt")
chip_peak <- fixture("chip", "macs2/S1/sample.narrowPeak")
run_peak <- fixture("cutrun", "seacr/S2/calls.bed")
dir.create(file.path(workspace, "empty"))
source("R/cutrun_nfcore_results.R", local = app)
source("R/cutrun_nfcore_submission.R", local = app)
nf_report <- fixture("nf", "nfcore_cutandrun/results/04_reporting/multiqc/multiqc_report.html")
nf_private <- fixture("nf", "nfcore_cutandrun/.codespring/work/temp.tsv")
nf_files <- app$chromatin_tool_files(list(analysis_key = "cutrun", cutrun_backend = "nfcore", data_dir = file.path(workspace, "nf")))
stopifnot(identical(unname(nf_files$MultiQC), nf_report), !nf_private %in% unlist(nf_files))

app$workspace <- workspace
app$progress_refresh <- function() NULL
app$current_project_data <- function(id) list(analysis_key = if (identical(id, "cutrun")) "cutrun" else "chip",
  data_dir = file.path(workspace, id))
server_definition <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
  identical(x[[2]], quote(server)), definitions)[[1]][[3]]
handlers <- as.list(server_definition[[3]])[-1]
names_to_keep <- c("chromatin_files_by_tool", "chromatin_files_for_tool", "chip_files_preview", "cutrun_files_for_sample",
  "cutrun_files_preview", "atac_files_for_tool", "atac_files_filtered", "output$chromatin_file_tool_ui", "output$atac_file_ui")
handlers <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) && deparse1(x[[2]]) %in% names_to_keep, handlers)
stopifnot(length(handlers) == length(names_to_keep))
setup <- quote({
  current_project <- reactive(current_project_data(input$project %||% "chip"))
  atac_result_files <- reactive({
    files <- chromatin_tool_files(current_project())
    paths <- unlist(files, use.names = FALSE)
    data.frame(Tool = rep(names(files), lengths(files)), File = basename(as.character(paths)),
      Sample = vapply(as.character(paths), function(p) result_file_sample(current_project(), p), character(1)))
  })
})
server <- function(input, output, session) NULL
body(server) <- as.call(c(list(quote(`{`), setup), handlers))
environment(server) <- app
testServer(server, {
  stopifnot(identical(chip_files_preview(), chip_qc), identical(atac_files_filtered()$Tool, "FastQC"))
  session$setInputs(chromatin_file_tool = "FastQ Screen", atac_file = chip_qc,
    atac_file_tool = "FastQ Screen", atac_file_sample = "S1")
  stopifnot(identical(chip_files_preview(), chip_screen), identical(atac_files_filtered()$Sample, "S2"))
  session$setInputs(chromatin_file_tool = "MACS2")
  stopifnot(identical(chip_files_preview(), chip_peak), grepl("sample.narrowPeak", output$atac_file_ui$html, fixed = TRUE))
  session$setInputs(project = "cutrun", cutrun_file = chip_peak, cutrun_file_sample = "S1")
  stopifnot(identical(cutrun_files_preview(), run_peak), identical(atac_files_filtered()$Tool, "SEACR"))
  session$setInputs(project = "empty")
  stopifnot(identical(cutrun_files_preview(), ""), !length(chromatin_files_for_tool()), !NROW(atac_files_filtered()),
    grepl("No result files", output$chromatin_file_tool_ui$html, fixed = TRUE))
})
unlink(workspace, recursive = TRUE)
cat("Tool-scoped result lists and previews passed.\n")
