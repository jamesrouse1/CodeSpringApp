library(shiny)
e <- new.env(parent=globalenv())
defs <- parse('app.R')
for(x in defs) if(is.call(x) && identical(x[[1]],as.name('<-')) && is.symbol(x[[2]]) && as.character(x[[2]]) %in% c('%||%','ANALYSIS_CATALOG','analysis_key','analysis_label','analysis_choices','project_analysis_choices','analysis_type_input','is_standalone_analysis','is_fetchngs_analysis','is_sarek_analysis','project_select_choices','pipeline_welcome_ui')) eval(x,e)
menu <- as.character(e$analysis_type_input("analysis", e$analysis_choices(), "FetchNGS"))
project_menu <- as.character(e$analysis_type_input("new_project_analysis", e$project_analysis_choices(), "RNA-seq"))
stopifnot(
  grepl('<optgroup label="Whole genome sequencing">\\s*<option value="Sarek WGS">Sarek WGS</option>\\s*</optgroup>', menu, perl = TRUE),
  grepl('<optgroup label="Download public data">\\s*<option value="FetchNGS" selected>FetchNGS</option>\\s*</optgroup>', menu, perl = TRUE),
  !grepl('FetchNGS|Sarek|Whole genome sequencing|Download public data', project_menu),
  grepl('optgroup label="Gene expression"', project_menu),
  grepl('optgroup label="Chromatin profiling"', project_menu))
expected_tools <- c(fetchngs = "nf-core/fetchngs", sarek = "Mutect2", rna = "featureCounts",
  scrna = "Seurat or Scanpy", atac = "HOMER", cutrun = "SEACR", chip = "MACS2")
for (label in e$ANALYSIS_CATALOG$label) {
  key <- e$analysis_key(label)
  html <- as.character(e$pipeline_welcome_ui(label))
  heading <- paste(htmltools::htmlEscape(label), "pipeline</span>")
  stopifnot(grepl("Welcome to BSR's CodeSpringApp", html, fixed = TRUE), grepl(heading, html, fixed = TRUE),
    grepl(paste0("<p>[^<]*", expected_tools[[key]]), html),
    grepl("welcome-workflow", html), !grepl("Create new project|Select existing project", html))
  for (email in c("rouse@cshl.edu", "gajri@cshl.edu", "utama@cshl.edu")) {
    stopifnot(grepl(paste0('href="mailto:', email, '"'), html, fixed = TRUE))
  }
}
srv <- Filter(function(x) is.call(x) && identical(x[[1]],as.name('<-')) && identical(x[[2]],as.name('server')),defs)[[1]][[3]]
stmts <- as.list(srv[[3]])[-1]
outputs <- Filter(function(x) is.call(x) && identical(x[[1]],as.name('<-')) && paste(deparse(x[[2]]),collapse='') %in% c('output$project_ui','output$pipeline_welcome','output$project_selected_summary'),stmts)
e$read_last_project_id <- function() stop('Must not restore a project at startup')
setup <- quote(filtered_projects <- reactive(if (identical(input$analysis,'RNA-seq')) list('rna/demo'=list(label='Demo',analysis='RNA-seq')) else list()))
body <- as.call(c(list(quote(`{`),setup), outputs))
server <- eval(as.call(list(quote(`function`),formals(function(input,output,session) NULL),body)),e)
testServer(server, {
 session$setInputs(analysis='RNA-seq',project_id='')
 stopifnot(is.null(output$project_selected_summary),grepl('pipeline-welcome',output$pipeline_welcome$html))
 session$setInputs(project_id='rna/demo')
 stopifnot(grepl('Selected project',output$project_selected_summary$html),is.null(output$pipeline_welcome))
 session$setInputs(analysis='ATAC-seq')
 stopifnot(is.null(output$project_selected_summary))
 session$setInputs(project_id='__new__')
 stopifnot(grepl('New project',output$project_selected_summary$html),is.null(output$pipeline_welcome))
})
cat('Welcome content and unselected startup passed.\n')
