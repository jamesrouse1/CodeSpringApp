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
