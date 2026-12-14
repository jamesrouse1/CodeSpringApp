library(shiny)
e <- new.env(parent=globalenv())
defs <- parse('app.R')
for(x in defs) if(is.call(x) && identical(x[[1]],as.name('<-')) && is.symbol(x[[2]]) && as.character(x[[2]]) %in% c('%||%','ANALYSIS_CATALOG','analysis_key','analysis_label','is_standalone_analysis','is_fetchngs_analysis','is_sarek_analysis','project_select_choices','pipeline_welcome_ui')) eval(x,e)
expected_tools <- c(fetchngs = "nf-core/fetchngs", sarek = "Mutect2", rna = "featureCounts",
  scrna = "Seurat or Scanpy", atac = "HOMER", cutrun = "SEACR", chip = "MACS2")
for (label in e$ANALYSIS_CATALOG$label) {
  key <- e$analysis_key(label)
  has_projects <- !e$is_standalone_analysis(label)
  html <- as.character(e$pipeline_welcome_ui(label, actions = has_projects))
  heading <- paste0("<h1>Welcome to BSR's CodeSpringApp ", htmltools::htmlEscape(label), " pipeline!</h1>")
  stopifnot(grepl(heading, html, fixed = TRUE), grepl(expected_tools[[key]], html, fixed = TRUE),
    grepl("welcome-workflow", html), grepl("data-project-action", html) == has_projects)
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
 stopifnot(grepl('No project selected',output$project_selected_summary$html),grepl('pipeline-welcome',output$pipeline_welcome$html))
 session$setInputs(project_id='rna/demo')
 stopifnot(grepl('Selected project',output$project_selected_summary$html),is.null(output$pipeline_welcome))
 session$setInputs(analysis='ATAC-seq')
 stopifnot(grepl('No project selected',output$project_selected_summary$html))
 session$setInputs(project_id='__new__')
 stopifnot(grepl('New project',output$project_selected_summary$html),is.null(output$pipeline_welcome))
})
cat('Welcome content and unselected startup passed.\n')
