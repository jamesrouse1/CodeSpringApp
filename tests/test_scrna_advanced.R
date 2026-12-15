source("R/scrna_umap.R")
source("R/scrna_advanced.R")
activities <- data.frame(cell = c("c", "a", "b"), FOXA1 = c(0.9, 0.2, 0.4), SOX2 = c(0.8, 0.1, 0.1))
meta <- data.frame(cell = c("a", "b", "c"), celltype = c("A", "A", "B"), donor = c("1", "2", "2"))
plot <- scenic_group_plot(activities, meta, "celltype")
means <- with(plot$data, auc[regulon == "FOXA1"])
stopifnot(isTRUE(all.equal(means, c(0.3, 0.9))))
plot <- scenic_group_plot(activities, meta, "donor")
stopifnot(isTRUE(all.equal(with(plot$data, auc[regulon == "FOXA1"]), c(0.2, 0.65))))
meta$cell[1] <- "missing"
stopifnot(inherits(try(scenic_group_plot(activities, meta, "donor"), silent = TRUE), "try-error"))
cat("SCENIC metadata grouping and cell matching passed.\n")

local({
  auc <- data.frame(cell = c("001", "1", "2", "3", "4", "5"),
    "GrpA(+)" = c(2, 2, 0, 0, 9, 9), "GrpB(+)" = c(0, 0, 1, 1, 0, 0),
    "Mixed(+)" = c(1, 3, 2, 7, 0, 0), "Inactive(+)" = c(0, 0, 0, 0, 3, 2),
    check.names = FALSE)
  meta <- data.frame(cell = c("2", "3", "001", "1", "4", "5", "unused"),
    celltype = c(" B ", "B", "A", "A", NA, "", "C"))
  rss <- scenic_rss_table(auc, meta, "celltype")
  stopifnot(identical(unique(rss$group), c("A", "B")),
    all(rss$n_cells == 2), !("Inactive(+)" %in% rss$regulon),
    identical(rss$regulon[rss$rank == 1L], c("GrpA(+)", "GrpB(+)")),
    all(rss$rss[rss$rank == 1L] == 1))
  p <- auc[1:4, "Mixed(+)"] / sum(auc[1:4, "Mixed(+)"])
  q <- c(1 / 2, 1 / 2, 0, 0)
  m <- (p + q) / 2
  divergence <- (sum(p * log(p / m)) + sum(q[q > 0] * log(q[q > 0] / m[q > 0]))) / 2
  stopifnot(isTRUE(all.equal(rss$rss[rss$group == "A" & rss$regulon == "Mixed(+)"], 1 - sqrt(divergence))),
    isTRUE(all.equal(rss$rss[rss$group == "A" & rss$regulon == "GrpB(+)"], 1 - sqrt(log(2)))),
    inherits(try(scenic_rss_table(auc, meta[-1L, ], "celltype"), silent = TRUE), "try-error"),
    inherits(try(scenic_rss_table(auc, rbind(meta, meta[1L, ]), "celltype"), silent = TRUE), "try-error"))
  auc[["GrpB(+)"]][1L] <- -1
  stopifnot(inherits(try(scenic_rss_table(auc, meta, "celltype"), silent = TRUE), "try-error"))
})
cat("SCENIC RSS normalization, alignment, and missing-label handling passed.\n")

local({
  path <- tempfile(fileext = ".gz")
  on.exit(unlink(path))
  con <- gzfile(path, "wt")
  writeLines(c("cell\tFos(+)\tJun(-)", "001\t0.2\t0.8", "1\t0.5\t0.3"), con)
  close(con)
  scores <- scenic_activity_column(path, "Fos(+)")
  stopifnot(identical(names(scores), c("cell", "Fos(+)")),
            identical(scenic_map_values(c("1", "001"), scores, "Fos(+)"), c(0.5, 0.2)),
            inherits(try(scenic_map_values("missing", scores, "Fos(+)"), silent = TRUE), "try-error"))
})

local({
  library(shiny)
  for (expr in parse("app.R")) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% c("%||%", "selected_choice")) eval(expr)
  }
  source("R/scrna_advanced.R", local = TRUE)
  root <- tempfile("scenic-results-")
  run <- file.path(root, "scenic", "20261209-130000-fixture")
  report_only <- file.path(root, "scenic", "20261209-140000-fixture")
  dir.create(run, recursive = TRUE)
  dir.create(report_only)
  dir.create(file.path(root, "tables"))
  on.exit(unlink(root, recursive = TRUE))
  project <- list(id = "scenic-results-fixture")
  is_scrna_project <- function(project) TRUE
  scrna_output_dir <- function(project) root
  # A processed input can expose metadata and SCENIC without UMAP coordinates.
  scrna_embedding_filter_fields <- function(project) character(0)
  scrna_embedding_table <- function(project, columns, max_points) data.frame()
  scenic_progress_card <- function(project, run) tags$div(basename(run))
  writeLines(c("cell\tcelltype", "001\tA", "1\tB"), file.path(root, "tables", "cell_metadata.tsv"))
  con <- gzfile(file.path(run, "activities.tsv.gz"), "wt")
  writeLines(c("cell\tFos(+)\tJun(+)", "1\t0\t0.8", "001\t0.9\t0"), con)
  close(con)
  recurrence <- c("regulon\tdetected_runs\ttotal_runs\trecurrence\tstable_targets\tincluded",
    "Fos(+)\t9\t10\t0.9\t3\t1", "Jun(+)\t10\t10\t1\t2\t1")
  writeLines(recurrence, file.path(run, "regulon_recurrence.tsv"))
  writeLines(recurrence, file.path(report_only, "regulon_recurrence.tsv"))
  writeLines("reference\tcoverage", file.path(report_only, "coverage.tsv"))
  testServer(function(input, output, session) scenic_server(input, output, session, function() project), {
    session$setInputs(scenic_run = run, scenic_group = "celltype", scenic_rss_population = "A")
    stopifnot(grepl("Regulon specificity", output$scenic_results$html, fixed = TRUE),
      grepl("Fos(+)", output$scenic_rss_top, fixed = TRUE),
      grepl("9 / 10", output$scenic_rss_top, fixed = TRUE),
      grepl("90%", output$scenic_recurrence_table, fixed = TRUE))
    download <- utils::read.delim(output$scenic_rss_tsv)
    auc_download <- utils::read.delim(output$scenic_aucell_tsv, colClasses = c(cell = "character"))
    stopifnot(nrow(download) == 4L, names(download)[[6]] == "detected_runs",
      identical(auc_download$cell, c("1", "001")))
    session$setInputs(scenic_run = report_only)
    stopifnot(grepl("Consensus stability", output$scenic_results$html, fixed = TRUE),
      grepl("Download gene coverage", output$scenic_results$html, fixed = TRUE),
      !grepl("Regulon specificity", output$scenic_results$html, fixed = TRUE))
    session$setInputs(scenic_recurrence_focus = "Fos(+)")
    stopifnot(grepl("Fos(+)", output$scenic_recurrence_table, fixed = TRUE),
      !grepl("Jun(+)", output$scenic_recurrence_table, fixed = TRUE))
  })
})
cat("SCENIC results and downloads work with metadata-only and report-only runs.\n")
