# Saved projects list newest first and show when each was created.
app <- new.env(parent = globalenv())
helpers <- c("%||%", "project_created_stamp", "project_time", "project_time_label")
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
      as.character(expr[[2]]) %in% helpers) eval(expr, app)
}
recorded <- list(created_at = "2026-11-02T09:15:00-0500", saved_at = "2026-12-10T09:00:00-0500")
legacy <- list(created_at = "", saved_at = "2026-12-10T09:00:00-0500", source_config = "/state/old.py")
fresh <- list(created_at = "", source_config = "")
stopifnot(
  startsWith(app$project_time_label(recorded), "Created Nov 2, 2026"),
  startsWith(app$project_time_label(legacy), "Saved Dec 10, 2026"),
  identical(app$project_created_stamp(recorded), recorded$created_at),
  # An existing project with no recorded time is never stamped with today's date.
  identical(app$project_created_stamp(legacy), ""),
  !is.na(as.POSIXct(app$project_created_stamp(fresh), format = "%Y-%m-%dT%H:%M:%S%z")),
  identical(app$project_time_label(list()), "")
)
cat("Project creation times are recorded once and labelled honestly.\n")
