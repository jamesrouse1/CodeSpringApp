# A marker review belongs to a single named annotation and project.
root <- tempfile("annotation-review-")
dir.create(root)
Sys.setenv(CSL_RESULTS_ROOT = file.path(root, "results"))
app <- new.env(parent = globalenv())
sys.source("app.R", app)
project <- list(data_dir = root, analysis_key = "scrna", genome = "auto", genome_version = "mouse_gencodeM29")
directory <- file.path(root, "scrna", "tables")
dir.create(directory, recursive = TRUE)
table <- function(name, label) {
  writeLines(c(paste0("cluster\t", label), "0\t1"), file.path(directory, name))
}
table("marker_annotation_cluster_scores.tsv", "B cells")
stopifnot(app$scrna_marker_suggestion_table(project)$top_suggestion == "B cells",
  !nrow(app$scrna_marker_suggestion_table(project, "new_annotation")),
  identical(app$genome_reference_key(project), ""), identical(app$project_reference_label(project), ""),
  identical(app$scrna_input_labels(data.frame(input_type = "seurat_rds")), "Seurat object"))
table("marker_annotation_cluster_scores__annotation_2_lineages.tsv", "T cells")
stopifnot(app$scrna_marker_suggestion_table(project, "2 lineages")$top_suggestion == "T cells",
  !nrow(app$scrna_marker_suggestion_table(project, "another_annotation")))
table("marker_annotation_cluster_scores__cell_type.tsv", "DC")
stopifnot(app$scrna_marker_suggestion_table(project)$top_suggestion == "DC")
# A single imported file may carry several biological sample IDs. Multiple
# files keep the manifest's own sample identity, even if internal IDs repeat.
manifest <- file.path(root, "samples.tsv")
project$scrna_input_manifest <- manifest
writeLines(c("sample_id\tinput_path", "file1\t/fixture/test.rds"), manifest)
embedding <- file.path(directory, "input_umap_coordinates.tsv")
cells <- data.frame(cell = paste0("c", 1:12), UMAP_1 = 1:12, UMAP_2 = 12:1, sample_id = "file1",
  input_sample_id = rep(paste0("s", 1:6), each = 2), condition = rep(c("A", "B"), each = 6),
  cell_type = rep(c("T cell", "B cell"), 6))
utils::write.table(cells, embedding, sep = "\t", quote = FALSE, row.names = FALSE)
stopifnot(identical(app$scrna_replicate_column(project), "input_sample_id"),
  length(app$scrna_biological_sample_ids(project)) == 6L,
  identical(app$scrna_de_group_values(project, "condition"), c("A", "B")),
  !any(c("A", "B") %in% app$scrna_de_group_values(project, "cell_type")),
  identical(app$scrna_de_sample_fields(project, c("condition", "cell_type")), "condition"))
writeLines(c("sample_id\tinput_path", "file1\t/fixture/test.rds", "file2\t/fixture/second.rds"), manifest)
stopifnot(identical(app$scrna_replicate_column(project), "sample_id"))
unlink(root, recursive = TRUE)
cat("Named marker reviews, legacy score tables and inherited matrix reference passed.\n")
