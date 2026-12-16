library(shiny)
app <- new.env(parent = globalenv())
defs <- parse('app.R')
for (x in defs) if (is.call(x) && identical(x[[1]], as.name('<-')) && is.symbol(x[[2]]) && as.character(x[[2]]) %in% c('%||%', 'selected_choice', 'project_select_choices', 'project_gallery_ui', 'project_time', 'project_time_label')) eval(x, app)
srv <- Filter(function(x) is.call(x) && identical(x[[1]], as.name('<-')) && identical(x[[2]], as.name('server')), defs)[[1]][[3]]
stmts <- as.list(srv[[3]])[-1]
observers <- Filter(function(x) is.call(x) && identical(x[[1]], as.name('observeEvent')) && paste(deparse(x[[2]]), collapse='') %in% c('input$start_new_project','input$choose_existing_project','input$open_existing_project'), stmts)
stopifnot(length(observers) == 3)
app$modal <- ''; app$chosen <- ''; app$tab <- ''; app$warning <- ''
app$showModal <- function(ui) app$modal <- as.character(ui)
app$removeModal <- function() app$modal <- ''
app$showNotification <- function(text, ...) app$warning <- text
app$updateSelectInput <- function(session, inputId, selected, ...) app$chosen <- selected
app$updateTabsetPanel <- function(session, inputId, selected, ...) app$tab <- selected
setup <- quote(filtered_projects <- reactive({
 if (isTRUE(input$empty)) list() else list('rna/demo' = list(analysis='RNA-seq', label='Demo'))
}))
body <- as.call(c(list(quote(`{`), setup), observers))
server <- eval(as.call(list(quote(`function`), formals(function(input,output,session) NULL), body)), app)
testServer(server, {
 session$setInputs(analysis='RNA-seq', project_id='rna/demo')
 session$setInputs(start_new_project=1)
 stopifnot(identical(app$chosen,'__new__'), identical(app$tab,'Setup'))
 session$setInputs(choose_existing_project=1)
 stopifnot(grepl('RNA-seq projects', app$modal), grepl('Demo',app$modal), grepl('data-project-id="rna/demo"', app$modal), !grepl('<select', app$modal, fixed=TRUE))
 session$setInputs(open_existing_project='rna/demo')
 stopifnot(identical(app$chosen,'rna/demo'), identical(app$modal,''))
 session$setInputs(empty=TRUE, choose_existing_project=2)
 stopifnot(grepl('No saved RNA-seq projects yet',app$modal))
 session$setInputs(open_existing_project='rna/deleted')
 stopifnot(grepl('no longer available',app$warning))
})
cat('Project chooser and new-project navigation passed.\n')
