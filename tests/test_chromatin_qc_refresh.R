library(shiny)

# Exercise the actual Results Explorer controls with an idle scheduler and files
# arriving after the viewer opens. Track checkbox re-renders, which can otherwise
# silently replace a manual raw selection.
app <- new.env(parent = globalenv())
helpers <- c("%||%", "fastq_suffix_regex", "resolve_read_path", "sample_fastq_pairs",
  "cutrun_qc_samples", "cutrun_qc_report_path", "chromatin_qc_snapshot", "bind_chromatin_qc",
  "is_nfcore_cutrun_project", "cutrun_backend", "normalize_cutrun_backend", "is_cutrun_project",
  "analysis_key", "selected_choice", "image_or_file_ui", "PROGRESS_REFRESH_MS")
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], quote(`<-`)) && is.symbol(expr[[2]]) &&
      as.character(expr[[2]]) %in% helpers) eval(expr, app)
}
app$project_design_df <- function(project) project$design
mode_renders <- 0L
app$checkboxInput <- function(...) {
  mode_renders <<- mode_renders + 1L
  shiny::checkboxInput(...)
}

test_project <- function(type, root) {
  for (folder in c("cutadapt", "fastqc", "fastqc_cutadapt")) dir.create(file.path(root, folder), recursive = TRUE)
  list(id = type, data_dir = root, analysis_key = type, paired_end = TRUE,
       design = data.frame(sample = c("sample1", "sample10"),
         filename = c("aliasedA_R1.fq.gz,aliasedA_R2.fq.gz;aliasedB_R1.fq.gz,aliasedB_R2.fq.gz",
                      "aliased10_R1.fq.gz,aliased10_R2.fq.gz")))
}

for (type in c("atac", "chip", "cutrun")) {
  p <- test_project(type, tempfile(type))
  other <- test_project(type, tempfile(type))
  on_project <- list(first = p, second = other)
  prefix <- if (type == "cutrun") "cutrun" else "atac"
  data_file <- function(folder, name) file.path(p$data_dir, folder, name)
  raw <- data_file("fastqc", "aliasedA_R1_fastqc.html")
  trimmed <- data_file("fastqc_cutadapt", "sample1_R1_fastqc.html")
  r1 <- data_file("cutadapt", "sample1_R1.fastq.gz")
  r2 <- data_file("cutadapt", "sample1_R2.fastq.gz")
  writeLines("raw report for first sample", raw)
  writeLines("report for another sample", data_file("fastqc_cutadapt", "sample10_R1_fastqc.html"))
  server <- function(input, output, session) {
    app$bind_chromatin_qc(input, output, reactive(on_project[[req(input$project_id)]]), reactiveVal(0), prefix)
  }
  testServer(server, {
    set <- function(id, value) do.call(session$setInputs, setNames(list(value), id))
    set(paste0(type, "_results_tabs"), "QC")
    set(paste0(type, "_qc_tabs"), "Initial QC")
    session$setInputs(web_main_tabs = "Results Explorer", project_id = "first")
    set(paste0(prefix, "_qc_sample"), "sample1")
    trimmed_id <- paste0(prefix, "_qc_show_trimmed")
    mode <- function() grepl("checked=", output[[paste0(prefix, "_qc_mode_control")]]$html, fixed = TRUE)
    report <- function() output[[paste0(prefix, "_r1_fastqc_ui")]]$html
    poll <- function() session$elapse(app$PROGRESS_REFRESH_MS + 1L)
    set(trimmed_id, FALSE)
    stopifnot(!mode(), grepl("raw report for first sample", report()))
    writeLines("first mate", r1)
    invisible(file.create(r2))
    poll()
    stopifnot(!mode())
    writeLines("second mate", r2)
    poll()
    stopifnot(mode())
    set(trimmed_id, TRUE)
    stopifnot(grepl("Run FastQC on trimmed reads", output[[paste0(prefix, "_qc_status_ui")]]$html))
    writeLines("trimmed report published", trimmed)
    poll()
    stopifnot(grepl("trimmed report published", report()))
    writeLines("trimmed report replaced", trimmed)
    poll()
    stopifnot(grepl("trimmed report replaced", report()))
    set(trimmed_id, FALSE)
    checkpoint <- mode_renders
    writeLines("later screen report", data_file("fastqc_cutadapt", "sample1_R2_screen.html"))
    poll()
    stopifnot(mode_renders == checkpoint, grepl("raw report for first sample", report()))
    set(paste0(prefix, "_qc_sample"), "sample10")
    stopifnot(mode())
    set(trimmed_id, TRUE)
    stopifnot(grepl("report for another sample", report()))
    writeLines("raw report for another sample", data_file("fastqc", "aliased10_R1_fastqc.html"))
    poll()
    set(trimmed_id, FALSE)
    checkpoint <- mode_renders
    set(paste0(prefix, "_qc_sample"), "sample1")
    stopifnot(mode_renders == checkpoint, grepl("raw report for first sample", report()))
    session$setInputs(project_id = "second")
    stopifnot(!mode(), !grepl("report for another sample", report()))
  })
  unlink(c(p$data_dir, other$data_dir), recursive = TRUE)
}
# Reports-only imports need no usable FASTQ design. A near match from a
# different sample must never satisfy discovery, including legacy names.
imported <- test_project("atac", tempfile("qc_import"))
legacy <- file.path(imported$data_dir, "fastqc_cutadapt", "sample1-R1-001_fastqc.html")
writeLines("legacy report", legacy)
writeLines("similar sample", sub("sample1-", "sample10-", legacy, fixed = TRUE))
for (filename in c(NA_character_, "", "sample1")) {
  imported$design <- data.frame(sample = "sample1", filename = filename)
  state <- app$chromatin_qc_snapshot(imported, "sample1")
  stopifnot(!state$reads_ready, identical(state$reports$path, legacy))
}
imported$design <- data.frame()
stopifnot("sample1" %in% app$cutrun_qc_samples(imported))
stopifnot(identical(app$chromatin_qc_snapshot(imported, "sample1")$reports$path, legacy))
unlink(legacy)
stopifnot(!NROW(app$chromatin_qc_snapshot(imported, "sample1")$reports))
unlink(imported$data_dir, recursive = TRUE)

# nf-core uses its own report resolver, including in projects that happen
# to contain an old native Cutadapt folder.
nfcore <- test_project("cutrun", tempfile("qc_nfcore"))
nfcore$cutrun_backend <- "nfcore"
writeLines("native", file.path(nfcore$data_dir, "cutadapt", "sample1_R1.fastq.gz"))
writeLines("native", file.path(nfcore$data_dir, "cutadapt", "sample1_R2.fastq.gz"))
nfcore_report <- file.path(nfcore$data_dir, "nfcore_fastqc.html")
app$cutrun_nfcore_fastqc_path <- function(project, sample, read, trimmed) {
  if (trimmed && read == "R1") nfcore_report else ""
}
stopifnot(!app$chromatin_qc_snapshot(nfcore, "sample1")$reads_ready)
writeLines("nf-core", nfcore_report)
stopifnot(identical(app$chromatin_qc_snapshot(nfcore, "sample1")$reports$path, nfcore_report))
unlink(nfcore$data_dir, recursive = TRUE)
cat("Native chromatin QC follows the selected sample's Cutadapt files and delayed reports.\n")
