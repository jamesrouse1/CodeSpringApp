# Keep one explorer session open as nf-core publishes and replaces real files.
library(shiny)
app <- new.env(parent = globalenv())
sys.source('app.R', app)
for (name in c('cutrun_nfcore_submission.R', 'cutrun_nfcore_results.R')) sys.source(file.path('R', name), app)
app$DT_AVAILABLE <- FALSE
root <- tempfile('cutrun-explorer-')
dir.create(root)
p <- list(id = 'cutrun/live', data_dir = root, analysis_key = 'cutrun', cutrun_backend = 'nfcore')
paths <- app$cutrun_nfcore_results_paths(p)
app$current_project <- function() p
app$existing_project_selected <- function() TRUE
app$progress_refresh <- function() 0L
renders <- new.env(parent = emptyenv())
for (fn in c('image_or_file_ui', 'cutrun_alignment_summary_table', 'cutrun_nfcore_output_inventory')) {
  local({
    name <- fn
    renders[[name]] <- 0L
    original <- app[[name]]
    app[[name]] <- function(...) { renders[[name]] <- renders[[name]] + 1L; original(...) }
  })
}
server_body <- as.list(body(app$MAIN_SERVER))[-1]
outputs <- c('cutrun_signal_qc_ui', 'cutrun_alignment_summary', 'cutrun_alignment_sample_table', 'cutrun_signal_tracks',
             'cutrun_nfcore_peak_qc_ui', 'cutrun_fragment_size_ui', 'cutrun_peak_counts', 'cutrun_macs2_peak_ui',
             'cutrun_macs2_peak_table')
wanted <- c('cutrun_peak_qc_plot_ids', 'cutrun_nfcore_visible_files', 'cutrun_alignment_results', paste0('output$', outputs))
handlers <- Filter(function(x) is.call(x) && (
  (identical(x[[1]], quote(`<-`)) && deparse1(x[[2]]) %in% wanted) ||
  (identical(x[[1]], quote(observe)) && 'cutrun_nfcore_visible_files' %in% all.names(x))), server_body)
stopifnot(all(paste0('output$', outputs) %in% vapply(Filter(function(x) identical(x[[1]],quote(`<-`)), handlers), function(x) deparse1(x[[2]]), character(1))))
server <- function(input, output, session) NULL
body(server) <- as.call(c(list(quote(`{`)), handlers))
environment(server) <- app
put <- function(path, lines, version = 1L) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, path)
  Sys.setFileTime(path, as.POSIXct('2024-06-01', tz = 'UTC') + version)
}
testServer(server, {
  session$setInputs(web_main_tabs = 'Results Explorer', cutrun_results_tabs = 'QC', cutrun_qc_tabs = 'Signal QC')
  poll <- function() session$elapse(app$PROGRESS_REFRESH_MS + 1L)
  text <- function(id) paste(output[[id]], collapse = '')
  contains <- function(id, needle) grepl(needle, text(id), fixed = TRUE)
  report <- file.path(paths$multiqc, 'multiqc_report.html')
  stopifnot(contains('cutrun_signal_qc_ui', 'not available yet'))
  for (v in 1:2) {
    put(report, paste0('<p>Report revision ', v, '</p>'), v); poll()
    stopifnot(contains('cutrun_signal_qc_ui', paste('Report revision', v)))
  }
  count <- renders$image_or_file_ui; poll()
  stopifnot(contains('cutrun_signal_qc_ui', 'Report revision 2'), renders$image_or_file_ui == count)
  unlink(report); poll(); stopifnot(contains('cutrun_signal_qc_ui', 'not available yet'))

  session$setInputs(cutrun_qc_tabs = 'Fragment Size')
  stopifnot(contains('cutrun_fragment_size_ui', 'will appear'))
  plot_dir <- file.path(paths$multiqc, 'multiqc_plots', 'png')
  dir.create(plot_dir, recursive = TRUE)
  png_plot <- file.path(plot_dir, 'mqc_fragment_lengths-plot_1.png')
  # The viewer needs a published image; a static two-pixel PNG also works headlessly.
  writeBin(base64enc::base64decode(
    "iVBORw0KGgoAAAANSUhEUgAAAAIAAAABCAIAAAB7QOjdAAAADUlEQVR4nGNgKNoERAAGnwJJ82THZgAAAABJRU5ErkJggg=="
  ), png_plot)
  poll()
  stopifnot(contains('cutrun_fragment_size_ui', 'data:image/png;base64,'))
  session$setInputs(cutrun_qc_tabs = 'Peak QC')
  stopifnot(contains('cutrun_nfcore_peak_qc_ui', 'will appear'))
  file.copy(png_plot, file.path(plot_dir, 'mqc_primary_peakrepro_plot_1.png'))
  poll()
  stopifnot(contains('cutrun_nfcore_peak_qc_ui', 'Peak reproducibility across replicates'),
            !contains('cutrun_nfcore_peak_qc_ui', 'Peaks per library'))

  session$setInputs(cutrun_qc_tabs = 'Alignment', cutrun_alignment_sample = 'K562_A')
  stopifnot(!contains('cutrun_alignment_summary', 'K562_A'))
  put(paths$mapping_path, c('codespring_sample\tnfcore_group\treplicate', 'K562_A\ttarget__A\t1'))
  bowtie <- file.path(paths$multiqc, 'multiqc_data', 'multiqc_bowtie2.txt')
  for (v in 1:2) {
    put(bowtie, c('Sample\tpaired_total\tpaired_aligned_none', paste0('target__A_R1\t700\t',100 + v)), v); poll()
    mapped <- as.character(2 * (700 - 100 - v))
    stopifnot(contains('cutrun_alignment_summary', mapped), contains('cutrun_alignment_sample_table', mapped))
  }
  count <- renders$cutrun_alignment_summary_table; poll(); stopifnot(renders$cutrun_alignment_summary_table == count)
  unlink(bowtie); poll(); stopifnot(!contains('cutrun_alignment_summary', mapped))

  session$setInputs(cutrun_results_tabs = 'Signal & Peaks', cutrun_peak_tabs = 'Signal Tracks')
  basename1 <- 'target__A_R1.CPM.bigWig'
  track <- file.path(paths$bigwig, 'published', basename1)
  dir.create(dirname(track), recursive = TRUE, showWarnings = FALSE)
  stopifnot(!contains('cutrun_signal_tracks', basename1))
  put(track, 'track'); poll(); stopifnot(contains('cutrun_signal_tracks', basename1))
  count <- renders$cutrun_nfcore_output_inventory; poll(); stopifnot(renders$cutrun_nfcore_output_inventory == count)
  unlink(track); poll(); stopifnot(!contains('cutrun_signal_tracks', basename1))

  session$setInputs(cutrun_peak_tabs = 'MACS2 (optional)')
  stopifnot(contains('cutrun_macs2_peak_ui', 'No MACS2 peak files'))
  macs <- file.path(paths$called_peaks, 'macs2', 'target__A_R1.macs2_peaks.narrowPeak')
  put(macs, 'chr1\t10\t245\tpeak\t500\t.\t10\t5\t4\t11')
  put(sub('_peaks.narrowPeak', '_summits.bed', macs, fixed = TRUE), 'chr1\t100\t101')
  poll(); stopifnot(contains('cutrun_macs2_peak_ui','K562_A'), !contains('cutrun_macs2_peak_ui','summits'))
  session$setInputs(cutrun_macs2_peak_file = macs)
  stopifnot(contains('cutrun_macs2_peak_table','chr1'), contains('cutrun_macs2_peak_table','245'))
  put(macs, 'chr2\t11\t188\tpeak\t500\t.\t10\t5\t4\t11', 2L)
  poll(); stopifnot(contains('cutrun_macs2_peak_table','chr2'))
  seacr <- file.path(paths$called_peaks, 'seacr', 'target__A_R1.seacr.peaks.stringent.bed')
  put(seacr, 'chr1\t50\t100')
  widths_file <- file.path(root, 'test_widths.bed')
  put(widths_file, c(rep('chr1\t10\t20\t9\t4\tchr1:15-17', 5000), rep('chr2\t20\t85', 5001)))
  stopifnot(identical(app$cutrun_seacr_region_stats(widths_file), list(total = 10001L, median_width = 65)))
  put(track, 'track')
  params <- app$cutrun_nfcore_submission_paths(p)$params_path
  put(params, '{"normalisation_mode":"BPM"}')
  session$setInputs(cutrun_peak_tabs = 'Signal Tracks')
  poll()
  stopifnot(contains('cutrun_signal_tracks', basename1))
  catalog <- app$genome_browser_track_catalog(p)
  stopifnot(identical(app$cutrun_browser_signal_modes(catalog, 'K562_A'), 'bpm'),
            nrow(app$cutrun_browser_signal_rows(catalog, 'K562_A', 'bpm')) == 1L,
            'nf-core SEACR stringent' %in% app$cutrun_browser_peak_rows(p, catalog, 'K562_A')$parameters)

  session$setInputs(cutrun_peak_tabs = 'Peak Counts')
  counts <- app$cutrun_nfcore_peak_count_paths(p)
  missing_counts <- function() tryCatch(text('cutrun_peak_counts'), validation = conditionMessage)
  stopifnot(grepl('No nf-core peak counts', missing_counts(), fixed = TRUE))
  put(counts[1], c('Sample\tPeak Count', 'target__A_R1\t18523.0', 'new_library_R10\t0.0', 'partial\t'))
  poll(); stopifnot(contains('cutrun_peak_counts','K562_A'), contains('cutrun_peak_counts','18523'),
    contains('cutrun_peak_counts','new_library_R10'), !contains('cutrun_peak_counts','partial'), !contains('cutrun_peak_counts','Consensus group'))
  put(counts[2], c('Sample\tPeak Count', 'target__A\t27031.0'))
  poll(); stopifnot(contains('cutrun_peak_counts','Consensus group'), contains('cutrun_peak_counts','27031'),
    contains('cutrun_peak_counts','target__A'))
  unlink(counts[1]); poll(); stopifnot(!contains('cutrun_peak_counts','K562_A'), contains('cutrun_peak_counts','27031'))
})
stopifnot(!grepl('>Shared Peaks<', as.character(app$cutrun_results_explorer_ui(TRUE)), fixed = TRUE),
  grepl('>Shared Peaks<', as.character(app$cutrun_results_explorer_ui(FALSE)), fixed = TRUE),
  grepl('>Shared Peaks<', as.character(app$cutrun_results_explorer_ui(TRUE, shared_peaks = TRUE)), fixed = TRUE))

# Filters and download handlers must see rows beyond the former 20,000-row preview.
# Exercise the comparison handoff during a real Shiny flush as well.
diff_dir <- file.path(root, 'cutrun_diffbind', 'A_vs_B')
dir.create(diff_dir, recursive = TRUE)
diff_dir <- normalizePath(diff_dir)
stopifnot(identical(app$peak_annotation_result_files(p), character(0)))
peaks <- data.frame(PeakID = seq_len(20002), Fold = 1, FDR = 0.1)
peaks$Fold[20002] <- 4
peaks$FDR[20002] <- 0.001
write.table(peaks, file.path(diff_dir, 'all_differential_peaks.tsv'), sep = '\t', row.names = FALSE)
write.table(peaks, file.path(diff_dir, 'significant_differential_peaks.tsv'), sep = '\t', row.names = FALSE)
annotation_file <- file.path(diff_dir, 'differential_peaks_annotated.tsv')
put(annotation_file, c('PeakID\tFold', 'chr1:10-100\t2'))
stopifnot(!annotation_file %in% normalizePath(unname(app$peak_annotation_result_files(p))))
annotated <- peaks
annotated$HOMER_Annotation <- 'promoter'
annotated[['HOMER_Gene Name']] <- 'TEST_GENE'
write.table(annotated, annotation_file, sep = '\t', row.names = FALSE, quote = FALSE)
stopifnot(annotation_file %in% normalizePath(unname(app$peak_annotation_result_files(p))))
stopifnot('TEST_GENE' %in% unname(app$genome_browser_comparison_navigation(diff_dir, project = p)$genes))
app$genome_browser_comparison_catalog <- function(project) data.frame(id = diff_dir)
app$browser_sent <- FALSE
wanted <- c("selected_cutrun_diffbind_dir", "cutrun_diffbind_all_results", "cutrun_diffbind_significant_results", "cutrun_diffbind_filtered_results")
diff_handlers <- Filter(function(x) is.call(x) && (
  (identical(x[[1]], quote(`<-`)) && deparse1(x[[2]]) %in% wanted) ||
  (identical(x[[1]], quote(observeEvent)) && identical(x[[2]], quote(input$open_cutrun_diffbind_browser)))), server_body)
stopifnot(length(diff_handlers) == length(wanted) + 1L)
diff_server <- function(input, output, session) NULL
setup <- quote({
  genome_browser_mode_state <- reactiveVal("")
  send_genome_browser <- function(comparison_override, mode_override) {
    stopifnot(identical(genome_browser_mode_state(), "comparison"), identical(comparison_override, selected_cutrun_diffbind_dir()))
    app$browser_sent <- TRUE
  }
})
body(diff_server) <- as.call(c(list(quote(`{`), setup), diff_handlers))
environment(diff_server) <- app
testServer(diff_server, {
  session$setInputs(cutrun_diffbind_result_dir = diff_dir, cutrun_diffbind_fdr = 1, cutrun_diffbind_fold = 0)
  stopifnot(nrow(cutrun_diffbind_all_results()) == 20002L, nrow(cutrun_diffbind_filtered_results()) == 20002L,
    nrow(cutrun_diffbind_significant_results()) == 20002L)
  session$setInputs(cutrun_diffbind_fdr = 0.05, cutrun_diffbind_fold = 2)
  stopifnot(identical(cutrun_diffbind_filtered_results()$PeakID, 20002L))
  session$setInputs(open_cutrun_diffbind_browser = 1L)
  stopifnot(app$browser_sent)
})

# A second project in the same browser must never inherit a completed comparison.
scoped_handlers <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
  deparse1(x[[2]]) %in% c("cutrun_comparison_dirs", "output$cutrun_comparison_available", "cutrun_explorer_layout", "output$native_results_ui") ||
  is.call(x) && identical(x[[1]], quote(observe)) && "cutrun_explorer_layout" %in% all.names(x), server_body)
scoped_server <- function(input, output, session) NULL
scoped_setup <- quote({
  renders <- new.env()
  renders$count <- 0L
  cutrun_results_explorer_ui <- function(nfcore, shared_peaks) {
    renders$count <- renders$count + 1L
    tags$div(paste(nfcore, shared_peaks))
  }
  current_project <- reactive(if (identical(input$selected_project, "second"))
    list(id = "cutrun/second", analysis_key = "cutrun", cutrun_backend = "nfcore", data_dir = file.path(root, "second")) else p)
})
body(scoped_server) <- as.call(c(list(quote(`{`), scoped_setup), scoped_handlers))
environment(scoped_server) <- app
testServer(scoped_server, {
  session$setInputs(analysis = "CUT&RUN", web_main_tabs = "Results Explorer", cutrun_results_tabs = "Differential Peak Results & Summary",
    selected_project = "first")
  stopifnot(identical(normalizePath(cutrun_comparison_dirs()), diff_dir))
  layout <- output$native_results_ui$html
  first_renders <- renders$count
  session$setInputs(selected_project = "second")
  stopifnot(!length(cutrun_comparison_dirs()), identical(output$native_results_ui$html, layout), renders$count == first_renders)
  session$setInputs(selected_project = "first")
  stopifnot(identical(normalizePath(cutrun_comparison_dirs()), diff_dir))
})

# Display-only choices must not replace the controls while a user is editing them.
control_handler <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
  identical(deparse1(x[[2]]), "output$genome_browser_controls_ui"), server_body)
control_setup <- quote({
  genome_browser_mode_state <- reactiveVal("comparison")
  genome_browser_catalog <- function() data.frame(kind = "signal", sample = "A")
  genome_browser_comparison_catalog <- function(project)
    data.frame(id = diff_dir, label = "A vs B", differential_bed = "comparison.bed",
      samples = I(list("A")), sample_metadata = I(list(data.frame(condition = "A"))))
  project_samples <- function(project) "A"
  genome_browser_comparison_navigation <- function(...) list(genes = c(TEST = "TEST"), peaks = c(peak = "chr1:1-10"))
})
control_server <- function(input, output, session) NULL
body(control_server) <- as.call(c(list(quote(`{`), control_setup), control_handler))
environment(control_server) <- app
testServer(control_server, {
  session$setInputs(genome_browser_comparison = diff_dir, genome_browser_samples = "A")
  rendered <- output$genome_browser_controls_ui$html
  stopifnot(grepl("genome_browser_show_differential_peaks", rendered))
  session$setInputs(genome_browser_show_differential_peaks = FALSE, genome_browser_comparison_show_peaks = TRUE,
    genome_browser_shared_scale = FALSE)
  stopifnot(identical(output$genome_browser_controls_ui$html, rendered))
})
unlink(root, recursive = TRUE)
cat('Open nf-core CUT&RUN result views follow published reports, tracks and alignment statistics.\n')
