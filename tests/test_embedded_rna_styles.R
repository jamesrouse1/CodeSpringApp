# The standalone RNA viewer contributes head styles when its hidden tab mounts.
# Check the Shiny-rendered head and body, including attached widget dependencies.
library(shiny)
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% c("embedded_rna_results_ui", "results_explorer_hero")) eval(expr)
}
viewer_css <- "body { background: blue; } @media (max-width: 900px) { p { color: red; } }"
viewer <- fluidPage(tags$head(tags$style(HTML(viewer_css)), tags$script("void 0;")),
                    tags$div(class = "app-shell", tags$div(class = "hero", "Standalone banner"), "RNA results"))
rendered <- htmltools::renderTags(embedded_rna_results_ui(viewer))
stopifnot(
  grepl(paste(":where(.rna-results-scope) {", viewer_css, "}", sep = "\n"), rendered$head, fixed = TRUE),
  grepl("void 0;", rendered$head, fixed = TRUE),
  grepl('class="native-results-host rna-results-scope"', rendered$html, fixed = TRUE),
  grepl("RNA results", rendered$html, fixed = TRUE),
  grepl("RNA-seq Results Explorer", rendered$html, fixed = TRUE),
  !grepl("Standalone banner", rendered$html, fixed = TRUE),
  grepl("Standalone banner", htmltools::renderTags(viewer)$html, fixed = TRUE),
  any(vapply(rendered$dependencies, function(x) identical(x$name, "bootstrap"), logical(1))),
  !grepl("rna-results-scope", htmltools::renderTags(viewer)$head, fixed = TRUE)
)
message("Embedded RNA theme is isolated. Standalone styles and Shiny dependencies are preserved.")
