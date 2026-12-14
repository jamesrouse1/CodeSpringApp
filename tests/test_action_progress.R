library(shiny)
app <- new.env(parent = globalenv())
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) && identical(expr[[2]], as.name("with_action_progress"))) eval(expr, app)
}
events <- character()
app$withProgress <- function(message, detail, value, expr) {
  events <<- c(events, "open")
  on.exit(events <<- c(events, "close"))
  force(expr)
}
app$setProgress <- function(value, detail) events <<- c(events, detail)
result <- app$with_action_progress("Deleting", { events <- c(events, "work"); "result" },
  refresh = function() events <<- c(events, "refresh"))
stopifnot(identical(result, "result"), identical(events, c("open", "work", "Refreshing status…", "refresh", "Finished", "close")))
events <- character()
error <- tryCatch(app$with_action_progress("Canceling", stop("scheduler unavailable"), refresh = function() stop("must not refresh")), error = identity)
stopifnot(inherits(error, "error"), identical(conditionMessage(error), "scheduler unavailable"), identical(events, c("open", "close")))
events <- character()
receipt <- structure("Submitted", receipt = list(job = "123"))
stopifnot(identical(app$with_action_progress("Submitting", receipt), receipt), identical(events, c("open", "Finished", "close")))
cat("Action progress lifecycle passed.\n")
