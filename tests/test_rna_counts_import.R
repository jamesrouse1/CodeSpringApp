# Optional arguments are downloaded public NCBI raw-count TSV files.
# Run from the CodeSpringApp checkout.
env <- new.env(parent = globalenv())
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      as.character(expr[[2]])[1] %in% c("%||%", "clean_name", "read_uploaded_table",
        "standardize_uploaded_count_matrix", "write_counts_only_design", "trim_design_text",
        "parse_metadata_cols", "is_atac_project", "is_cutrun_project", "is_chip_project", "analysis_key")) eval(expr, env)
}
out <- tempfile()
dir.create(out)
matrix_path <- file.path(out, "counts.txt")
design_path <- file.path(out, "design.txt")
txt <- file.path(out, "input")
import <- function(lines, ...) {
  writeLines(lines, txt)
  env$standardize_uploaded_count_matrix(txt, matrix_path, ...)
}
bad <- function(lines) stopifnot(inherits(try(import(lines), silent = TRUE), "try-error"))
for (row in c("g,2,x", "g,,3", "g,2,-1", "g,2,Inf", "g,1.5,3", ",1,2", "g,2,0", "g,1,2,3")) bad(c("id,A,B", row))
bad(c("id,A,A", "g,1,2"))
bad(c("id,A-B,A B", "g,1,2"))
x <- import(c("# Program:featureCounts", "Geneid\tChr\tLength\tA-1\tB", "001\tchr1\t60\t2\t1", "001\tchr1\t60\t2\t3"))
stopifnot(x$genes == 1, x$duplicates == 1, x$preview$Geneid == "001", x$preview$A_1 == 4)
writeLines(c("sample,treatment", "B,case", "A-1,control"), txt)
env$write_counts_only_design(x$samples, design_path, txt)
stopifnot(identical(read.delim(design_path)$treatment, c("control", "case")))
writeLines(c("sample,treatment", "B,case", "B,case", "A-1,control"), txt)
stopifnot(inherits(try(env$write_counts_only_design(x$samples, design_path, txt), silent = TRUE), "try-error"))
paths <- commandArgs(trailingOnly = TRUE)
pasilla <- system.file("extdata", "pasilla_gene_counts.tsv.gz", package = "DESeq2")
for (path in c(paths, pasilla[nzchar(pasilla)])) {
  src <- read.delim(path, check.names = FALSE, colClasses = "character")
  x <- env$standardize_uploaded_count_matrix(path, matrix_path)
  saved <- read.delim(matrix_path, check.names = FALSE, colClasses = "character")
  stopifnot(x$genes == nrow(src), identical(src[[1]], saved[[1]]),
            identical(src[-1], saved[-1]), identical(x$samples, names(src)[-1]))
  env$write_counts_only_design(x$samples, design_path, metadata_cols = "treatment")
  stopifnot(identical(read.delim(design_path)$sample, x$samples))
  cat(sprintf("%s: verified all %d genes x %d samples\n", basename(path), x$genes, length(x$samples)))
}
