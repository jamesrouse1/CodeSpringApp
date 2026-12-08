# Isolate setup helpers so this check also runs before installing Shiny.
env <- new.env(parent = globalenv())
needed <- c("%||%", "clean_name", "scrna_fastq_pairs", "scrna_raw_matrix_path", "scrna_detect_input_type",
            "scrna_fastq_input_rows", "scrna_fastq_prefix", "scrna_is_10x_h5", "scrna_discover_inputs",
            "scrna_source_key", "scrna_merge_discovered", "scrna_filtered_matrix_dirs", "scrna_matrix_input_rows", "validate_scrna_manifest")
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) && as.character(expr[[2L]])[1] %in% needed) eval(expr, env)
}
local({
  root <- tempfile("scrna-inputs-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  make_mex <- function(path) {
    dir.create(path, recursive = TRUE)
    file.create(file.path(path, c("matrix.mtx.gz", "features.tsv", "barcodes.tsv.gz")))
  }
  mex <- file.path(root, "donor_a", "outs", "filtered_feature_bc_matrix")
  make_mex(mex)
  file.create(paste0(mex, ".h5"))
  raw <- file.path(root, "donor_b", "outs", "raw_feature_bc_matrix")
  make_mex(raw)
  h5 <- file.path(dirname(raw), "filtered_feature_bc_matrix.h5")
  file.create(h5, paste0(raw, ".h5"))
  make_mex(file.path(root, "donor_c"))
  legacy_folder <- file.path(root, "donor_d", "outs")
  dir.create(legacy_folder, recursive = TRUE)
  legacy_h5 <- file.path(legacy_folder, "filtered_gene_bc_matrices_h5.h5")
  file.create(legacy_h5, file.path(legacy_folder, "raw_gene_bc_matrices_h5.h5"))
  stopifnot(identical(env$scrna_matrix_input_rows(legacy_h5)$sample_id, "donor_d"))
  rows <- env$validate_scrna_manifest(env$scrna_matrix_input_rows(root))
  stopifnot(identical(sort(rows$sample_id), c("donor_a", "donor_b", "donor_c", "donor_d")),
            all(rows$input_type == "filtered_10x_matrix"),
            normalizePath(h5) %in% rows$input_path,
            identical(env$scrna_matrix_input_rows(dirname(dirname(mex)), discover_children = FALSE)$input_path, normalizePath(mex)),
            identical(env$scrna_matrix_input_rows(h5, "custom")$sample_id, "custom"),
            !length(env$scrna_filtered_matrix_dirs(raw)),
            inherits(try(env$validate_scrna_manifest(data.frame(sample_id = "raw", input_path = raw)), silent = TRUE), "try-error"))
  reads <- file.path(root, "reads", "batch one")
  dir.create(reads, recursive = TRUE)
  fq <- function(sample, lane, end) file.path(reads, paste0(sample, "_S1_L", lane, "_R", end, "_001.fastq.gz"))
  for (sample in c("Pool_A", "Pool_B")) for (lane in c("001", "002")) for (end in 1:2) writeBin(as.raw(1:4), fq(sample, lane, end))
  paths <- paste(c(root, dirname(mex), fq("Pool_A", "002", 2), file.path(mex, "matrix.mtx.gz")), collapse = "\n")
  discovered <- env$scrna_discover_inputs(paths)
  empty <- discovered[0, , drop = FALSE]
  merged <- env$validate_scrna_manifest(env$scrna_merge_discovered(empty, discovered))
  stopifnot(NROW(merged) == 6L, sum(merged$input_type == "fastq_folder") == 2L,
            identical(env$scrna_discover_inputs(fq("Pool_B", "002", 1))$fastq_sample, "Pool_B"))
  merged$donor <- paste0("D", seq_len(NROW(merged)))
  stopifnot(identical(env$scrna_merge_discovered(merged, discovered), merged))
  filtered <- env$scrna_discover_inputs(paste(mex, paste0(mex, ".h5"), sep = "\n"))
  stopifnot(NROW(env$scrna_merge_discovered(empty, filtered)) == 1L)
  unlink(fq("Pool_B", "002", 2))
  stopifnot(inherits(try(env$scrna_discover_inputs(reads), silent = TRUE), "try-error"),
            NROW(env$validate_scrna_manifest(env$scrna_discover_inputs(fq("Pool_A","001",1)))) == 1L)

})
message("scRNA matrix discovery and manifest validation passed.")
