app <- new.env(parent = globalenv())
root_settings <- c("EXAMPLE_DATA_ROOT", "CUTRUN_EXAMPLES_DIR", "CUTRUN_EXAMPLE_ROOT", "CUTRUN_DIFF_EXAMPLE_ROOT",
  "CUTRUN_EXAMPLE_FASTQ_DIR", "CUTRUN_EXAMPLE_DESIGN_DIR", "CUTRUN_DIFF_EXAMPLE_FASTQ_DIR", "CUTRUN_DIFF_EXAMPLE_DESIGN_DIR",
  "SCRNA_PBMC3K_SHARED_EXAMPLE_DIR")
helpers <- c("%||%", "FASTQ_EXAMPLE_LAYOUT", "fastq_suffix_regex", "fastq_files", "safe_read_table", "split_fastq_path_list",
  "analysis_key", "shared_example_fastq_paths", "example_fastqs_readable", "resolve_legacy_example_fastq", "example_dataset_paths",
  "is_example_design", "shared_pbmc3k_readable", "example_pbmc3k_path", "scrna_manifest", "scrna_is_pbmc3k_example")
expressions <- parse("app.R")
load_definitions <- function(names) {
  for (expr in expressions) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
        as.character(expr[[2]]) %in% names) eval(expr, app)
  }
}
load_definitions(helpers)

Sys.unsetenv(c("CSL_EXAMPLE_DATA_ROOT", "CSL_CUTRUN_EXAMPLE_ROOT", "CSL_CUTRUN_DIFF_EXAMPLE_ROOT"))
load_definitions(root_settings)
shared_default <- "/grid/bsr/data/data/bsr_readable_data/example_data"
cutrun_default <- "/grid/bsr/data/data/bsr_readable_data/CodeSpringFlow/examples"
stopifnot(identical(app$EXAMPLE_DATA_ROOT, shared_default),
          identical(app$SCRNA_PBMC3K_SHARED_EXAMPLE_DIR, file.path(shared_default, "pbmc3k/filtered_gene_bc_matrices/hg19")),
          identical(app$CUTRUN_EXAMPLE_ROOT, file.path(cutrun_default, "cutrun_nfcore_GSE145187")),
          identical(app$CUTRUN_DIFF_EXAMPLE_ROOT, file.path(cutrun_default, "cutrun_nfcore_GSE228533")))

root <- tempfile("shared-examples-")
dir.create(root)
root <- normalizePath(root)
app$CURRENT_HOME <- file.path(root, "home")
app$SCRIPTS_DIR <- file.path(root, "Lab", "scripts_DoNotTouch")
Sys.setenv(CSL_EXAMPLE_DATA_ROOT = file.path(root, "examples"), CSL_CUTRUN_DIFF_EXAMPLE_ROOT = file.path(root, "cutrun_diff"))
load_definitions(root_settings)
stopifnot(identical(app$EXAMPLE_DATA_ROOT, file.path(root, "examples")),
          identical(app$CUTRUN_EXAMPLE_ROOT, file.path(cutrun_default, "cutrun_nfcore_GSE145187")),
          identical(app$CUTRUN_DIFF_EXAMPLE_FASTQ_DIR, file.path(root, "cutrun_diff", "fastq")))
app$SCRNA_PBMC3K_LEGACY_EXAMPLE_DIR <- file.path(root, "old_pbmc3k")
app$SCRNA_PBMC3K_EXAMPLE_OVERRIDE <- ""

fixture <- function(paths, complete = TRUE) {
  dir.create(paths$fastq_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(paths$design_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(c("sample\tfilename", "sample_1\tsample_1_R1.fastq,sample_1_R2.fastq"), file.path(paths$design_dir, "design_matrix.txt"))
  for (name in c("sample_1_R1.fastq", if (complete) "sample_1_R2.fastq")) {
    writeLines(c("@test", "ACGT", "+", "IIII"), file.path(paths$fastq_dir, name))
  }
}

for (key in c("rna", "atac", "chip")) {
  shared <- app$shared_example_fastq_paths(key)
  layout <- app$FASTQ_EXAMPLE_LAYOUT[[key]]
  bundled <- list(fastq_dir = file.path(app$SCRIPTS_DIR, "test", layout[["fastq"]]),
                  design_dir = file.path(app$SCRIPTS_DIR, "test", layout[["manifest"]]))
  fixture(bundled)
  fixture(shared, complete = FALSE)
  missing_mate <- app$example_dataset_paths(key)
  stopifnot(identical(missing_mate$fastq_dir, shared$fastq_dir),
            !app$example_fastqs_readable(missing_mate),
            identical(app$resolve_legacy_example_fastq(bundled$fastq_dir, key), normalizePath(shared$fastq_dir)))
  fixture(shared)
  selected <- app$example_dataset_paths(key)
  stopifnot(identical(selected$fastq_dir, shared$fastq_dir),
            identical(selected$design_dir, shared$design_dir),
            app$example_fastqs_readable(selected),
            app$is_example_design(file.path(selected$design_dir, "design_matrix.txt")),
            app$is_example_design(file.path(bundled$design_dir, "design_matrix.txt")))
  leaf <- layout[["fastq"]]
  old <- file.path(app$CURRENT_HOME, ".codespring/runtime/releases/CodeSpringLab", strrep("a", 40), "scripts_DoNotTouch/test", leaf)
  dir.create(old, recursive = TRUE)
  local_checkout <- file.path(app$CURRENT_HOME, "CodeSpringLab/scripts_DoNotTouch/test", leaf)
  other <- file.path(app$CURRENT_HOME, "work/test", leaf)
  stopifnot(identical(app$resolve_legacy_example_fastq(old, key), normalizePath(shared$fastq_dir)),
            identical(app$resolve_legacy_example_fastq(local_checkout, key), normalizePath(shared$fastq_dir)),
            identical(app$resolve_legacy_example_fastq(other, key), other),
            identical(app$resolve_legacy_example_fastq(old, "cutrun"), old))
}

stopifnot(identical(app$example_dataset_paths("cutrun", "differential")$fastq_dir, app$CUTRUN_DIFF_EXAMPLE_FASTQ_DIR),
          identical(app$example_pbmc3k_path(), app$SCRNA_PBMC3K_LEGACY_EXAMPLE_DIR))
Sys.setenv(CSL_CUTRUN_EXAMPLE_ROOT = file.path(root, "cutrun_basic"))
load_definitions(root_settings)
for (variant in c("peaks", "differential")) {
  example <- app$example_dataset_paths("cutrun", variant)
  fixture(example, complete = FALSE)
  stopifnot(!app$example_fastqs_readable(example))
  fixture(example)
  stopifnot(app$example_fastqs_readable(example))
}
pbmc <- app$SCRNA_PBMC3K_SHARED_EXAMPLE_DIR
dir.create(pbmc, recursive = TRUE)
writeLines("%%MatrixMarket matrix coordinate integer general", file.path(pbmc, "matrix.mtx"))
writeLines("Cell-1", file.path(pbmc, "barcodes.tsv"))
stopifnot(identical(app$example_pbmc3k_path(), app$SCRNA_PBMC3K_LEGACY_EXAMPLE_DIR))
writeLines("gene_1\tGENE1", file.path(pbmc, "genes.tsv"))
stopifnot(identical(app$example_pbmc3k_path(), pbmc))
manifest <- file.path(root, "samples.tsv")
old_column <- c(app$SCRNA_PBMC3K_LEGACY_EXAMPLE_DIR, file.path(root, "user_matrix"))
write.table(data.frame(sample_id = c("pbmc3k", "user"), input_path = old_column), manifest,
  sep = "\t", quote = FALSE, row.names = FALSE)
project <- list(scrna_input_manifest = manifest)
stopifnot(identical(app$scrna_manifest(project)$input_path, c(pbmc, old_column[[2]])),
          identical(read.delim(manifest)$input_path, old_column), app$scrna_is_pbmc3k_example(project))
app$SCRNA_PBMC3K_EXAMPLE_OVERRIDE <- file.path(root, "override")
override <- app$example_pbmc3k_path()
stopifnot(identical(override, app$SCRNA_PBMC3K_EXAMPLE_OVERRIDE), !app$shared_pbmc3k_readable(override))
dir.create(override)
file.copy(list.files(pbmc, full.names = TRUE), override)
stopifnot(app$shared_pbmc3k_readable(override))
cat("", file = file.path(override, "genes.tsv"))
stopifnot(!app$shared_pbmc3k_readable(override))
unlink(root, recursive = TRUE)
cat("Shared-only FASTQ examples and saved path checks passed.\n")
