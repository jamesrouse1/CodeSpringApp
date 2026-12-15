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
  grDevices::png(png_plot, width = 200, height = 200)
  graphics::plot(1:3)
  grDevices::dev.off()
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
unlink(root, recursive = TRUE)
cat('Open nf-core CUT&RUN result views follow published reports, tracks and alignment statistics.\n')
