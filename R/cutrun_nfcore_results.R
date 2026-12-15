
# -------------------------------------------------------------------------
# nf-core/cutandrun Results Explorer adapters
# -------------------------------------------------------------------------
#
# Keep the existing native CUT&RUN Results Explorer and downstream tools.
# These helpers only translate CodeSpring sample names to nf-core output
# names/locations when the selected project uses nf-core/cutandrun.


cutrun_nfcore_results_paths <- function(project) {
  paths <- cutrun_nfcore_submission_paths(project)

  list(
    run_dir = paths$run_dir,
    output_dir = paths$output_dir,
    mapping_path = paths$mapping_path,

    raw_fastqc = file.path(
      paths$output_dir,
      "01_prealign",
      "pretrim_fastqc"
    ),

    trimmed_fastqc = file.path(
      paths$output_dir,
      "01_prealign",
      "trimgalore",
      "fastqc"
    ),

    alignment = file.path(
      paths$output_dir,
      "02_alignment",
      "bowtie2"
    ),

    bedgraph = file.path(
      paths$output_dir,
      "03_peak_calling",
      "01_bam_to_bedgraph"
    ),

    bigwig = file.path(
      paths$output_dir,
      "03_peak_calling",
      "03_bed_to_bigwig"
    ),

    called_peaks = file.path(
      paths$output_dir,
      "03_peak_calling",
      "04_called_peaks"
    ),

    multiqc = file.path(
      paths$output_dir,
      "04_reporting",
      "multiqc"
    )
  )
}



.cutrun_nfcore_mapping_cache <- new.env(
  parent = emptyenv()
)

cutrun_nfcore_result_mapping <- function(
  project,
  cache_seconds = 15
) {
  path <- cutrun_nfcore_results_paths(
    project
  )$mapping_path

  empty <- data.frame(
    stringsAsFactors = FALSE
  )

  if (
    !file.exists(path) ||
    dir.exists(path)
  ) {
    return(empty)
  }

  key <- normalizePath(
    path,
    winslash = "/",
    mustWork = FALSE
  )

  now <- as.numeric(
    Sys.time()
  )

  if (
    exists(
      key,
      envir = .cutrun_nfcore_mapping_cache,
      inherits = FALSE
    )
  ) {
    cached <- get(
      key,
      envir = .cutrun_nfcore_mapping_cache,
      inherits = FALSE
    )

    age <- now - cached$time

    if (
      is.finite(age) &&
      age >= 0 &&
      age < cache_seconds
    ) {
      return(
        cached$data
      )
    }
  }

  x <- tryCatch(
    utils::read.delim(
      path,
      header = TRUE,
      sep = "\t",
      quote = "",
      comment.char = "",
      stringsAsFactors = FALSE,
      check.names = FALSE
    ),
    error = function(e) empty
  )

  required <- c(
    "codespring_sample",
    "nfcore_group",
    "replicate"
  )

  if (
    !NROW(x) ||
    !all(
      required %in% names(x)
    )
  ) {
    x <- empty
  }

  # sample_mapping.tsv has one row per sequencing lane; results are
  # per sample, so keep a single row for each CodeSpring sample.
  if (NROW(x)) {
    x <- x[
      !duplicated(
        as.character(
          x$codespring_sample
        )
      ),
      ,
      drop = FALSE
    ]
  }

  assign(
    key,
    list(
      time = now,
      data = x
    ),
    envir = .cutrun_nfcore_mapping_cache
  )

  x
}

cutrun_nfcore_sample_meta <- function(
  project,
  sample
) {
  mapping <- cutrun_nfcore_result_mapping(
    project
  )

  if (!NROW(mapping)) {
    return(NULL)
  }

  sample <- trimws(
    as.character(
      sample %||% ""
    )
  )

  hit <- mapping[
    trimws(
      as.character(
        mapping$codespring_sample
      )
    ) == sample,
    ,
    drop = FALSE
  ]

  if (NROW(hit) != 1L) {
    return(NULL)
  }

  hit[1, , drop = FALSE]
}


cutrun_nfcore_result_key <- function(x) {
  gsub(
    "[^a-z0-9]+",
    "",
    tolower(
      as.character(
        x %||% ""
      )
    )
  )
}



.cutrun_nfcore_result_file_cache <- new.env(
  parent = emptyenv()
)

cutrun_nfcore_result_files <- function(
  directory,
  pattern = NULL,
  cache_seconds = 15
) {
  if (
    !dir.exists(directory)
  ) {
    return(character(0))
  }

  directory <- normalizePath(
    directory,
    winslash = "/",
    mustWork = FALSE
  )

  pattern_key <- if (
    is.null(pattern)
  ) {
    ""
  } else {
    as.character(pattern)[[1]]
  }

  key <- paste(
    directory,
    pattern_key,
    sep = "\r"
  )

  now <- as.numeric(
    Sys.time()
  )

  if (
    exists(
      key,
      envir = .cutrun_nfcore_result_file_cache,
      inherits = FALSE
    )
  ) {
    cached <- get(
      key,
      envir = .cutrun_nfcore_result_file_cache,
      inherits = FALSE
    )

    age <- now - cached$time

    if (
      is.finite(age) &&
      age >= 0 &&
      age < cache_seconds
    ) {
      return(
        cached$files
      )
    }
  }

  files <- tryCatch(
    list.files(
      directory,
      pattern = pattern,
      full.names = TRUE,
      recursive = TRUE,
      ignore.case = TRUE
    ),
    error = function(e) character(0)
  )

  if (length(files)) {
    exists_file <- file.exists(
      files
    )

    is_directory <- rep(
      FALSE,
      length(files)
    )

    if (any(exists_file)) {
      is_directory[exists_file] <-
        dir.exists(
          files[exists_file]
        )
    }

    files <- files[
      exists_file &
        !is_directory
    ]
  }

  assign(
    key,
    list(
      time = now,
      files = files
    ),
    envir = .cutrun_nfcore_result_file_cache
  )

  files
}

cutrun_nfcore_match_sample_file <- function(
  project,
  sample,
  files,
  read = "",
  prefer = character(0)
) {
  files <- as.character(files %||% character(0))

  files <- files[
    nzchar(files) &
      file.exists(files) &
      !dir.exists(files)
  ]

  if (!length(files)) {
    return("")
  }

  meta <- cutrun_nfcore_sample_meta(
    project,
    sample
  )

  if (!NROW(meta)) {
    return("")
  }

  group <- trimws(
    as.character(
      meta$nfcore_group[[1]]
    )
  )

  replicate <- trimws(
    as.character(
      meta$replicate[[1]]
    )
  )

  if (
    !nzchar(group) ||
    !grepl("^[0-9]+$", replicate)
  ) {
    return("")
  }

  # nf-core/cutandrun uses:
  #
  #   <group>_R<replicate>
  #
  # as the canonical per-sample ID.
  #
  # Example:
  #   target__IR_Creb_2wks_R1
  #
  nfcore_id <- paste0(
    group,
    "_R",
    replicate
  )

  basenames <- basename(
    files
  )

  lower_names <- tolower(
    basenames
  )

  lower_id <- tolower(
    nfcore_id
  )

  # Require the complete replicate number. A plain substring match for R1
  # also matches R10, which can tie with or stand in for the R1 output.
  id_matches <- function(needle, names) {
    likely <- grepl(needle, names, fixed = TRUE)
    matched <- rep(FALSE, length(names))
    matched[likely] <- vapply(names[likely], function(name) {
      pos <- gregexpr(needle, name, fixed = TRUE)[[1L]]
      ends <- pos + attr(pos, "match.length")
      any(!grepl("^[0-9]", substring(name, ends)))
    }, logical(1L), USE.NAMES = FALSE)
    matched
  }
  literal_hit <- id_matches(lower_id, lower_names)
  hit <- literal_hit

  # Conservative fallback for any punctuation-normalized filenames.
  if (!any(hit)) {
    group_key <- cutrun_nfcore_result_key(group)
    # Older outputs can spell the token as rep1 or replicate1. Match the
    # token adjacent to its group so a read suffix cannot supply the match.
    group_pattern <- paste(strsplit(group_key, "", fixed = TRUE)[[1L]], collapse = "[^a-z0-9]*")
    hit <- grepl(
      paste0(group_pattern, "[^a-z0-9]*(?:r|rep|replicate)", replicate, "(?![0-9])"),
      lower_names,
      perl = TRUE
    )
  }

  candidates <- files[
    hit
  ]

  if (!length(candidates)) {
    return("")
  }

  candidate_names <- tolower(
    basename(candidates)
  )

  score <- rep(
    0,
    length(candidates)
  )

  # Strong preference for filenames beginning with the exact nf-core ID.
  score[
    startsWith(
      candidate_names,
      lower_id
    )
  ] <- score[
    startsWith(
      candidate_names,
      lower_id
    )
  ] + 1000

  score[literal_hit[hit]] <- score[literal_hit[hit]] + 500

  # Read-specific scoring is applied only to the filename portion AFTER
  # <group>_R<replicate>, so replicate R1 is never confused with read R1.
  read <- toupper(
    trimws(
      as.character(read %||% "")
    )
  )

  if (
    read %in% c("R1", "R2")
  ) {
    wanted_read <- if (
      identical(read, "R2")
    ) {
      "2"
    } else {
      "1"
    }

    suffix <- vapply(
      candidate_names,
      function(x) {
        pos <- regexpr(
          lower_id,
          x,
          fixed = TRUE
        )

        if (
          pos[[1]] < 0
        ) {
          return(x)
        }

        substring(
          x,
          pos[[1]] +
            attr(pos, "match.length")
        )
      },
      character(1)
    )

    read_patterns <- if (
      identical(wanted_read, "1")
    ) {
      c(
        "_1_fastqc",
        "_1_val_1_fastqc",
        "_1_val_1",
        "_1."
      )
    } else {
      c(
        "_2_fastqc",
        "_2_val_2_fastqc",
        "_2_val_2",
        "_2."
      )
    }

    read_hit <- Reduce(
      `|`,
      lapply(
        read_patterns,
        function(pattern) {
          grepl(
            pattern,
            suffix,
            fixed = TRUE
          )
        }
      )
    )

    score[read_hit] <-
      score[read_hit] + 250
  }

  prefer <- trimws(
    tolower(
      as.character(
        prefer %||% character(0)
      )
    )
  )

  prefer <- prefer[
    nzchar(prefer)
  ]

  if (length(prefer)) {
    for (term in prefer) {
      score[
        grepl(
          term,
          candidate_names,
          fixed = TRUE
        )
      ] <- score[
        grepl(
          term,
          candidate_names,
          fixed = TRUE
        )
      ] + 50
    }
  }

  best <- which(
    score == max(
      score
    )
  )

  # Never silently choose between equally plausible files.
  if (length(best) != 1L) {
    return("")
  }

  candidates[[best]]
}

cutrun_nfcore_fastqc_path <- function(
  project,
  sample,
  read = c(
    "R1",
    "R2"
  ),
  trimmed = TRUE
) {
  read <- match.arg(read)

  paths <- cutrun_nfcore_results_paths(
    project
  )

  directory <- if (
    isTRUE(trimmed)
  ) {
    paths$trimmed_fastqc
  } else {
    paths$raw_fastqc
  }

  files <- cutrun_nfcore_result_files(
    directory,
    "_fastqc\\.html$"
  )

  cutrun_nfcore_match_sample_file(
    project,
    sample,
    files,
    read = read,
    prefer = c(
      "fastqc"
    )
  )
}


cutrun_nfcore_bam_path <- function(
  project,
  sample
) {
  paths <- cutrun_nfcore_results_paths(
    project
  )

  directories <- c(
    file.path(
      paths$alignment,
      "target",
      "la_duplicates"
    ),
    file.path(
      paths$alignment,
      "target",
      "markdup"
    ),
    file.path(
      paths$alignment,
      "target"
    ),
    paths$alignment
  )

  for (directory in directories) {
    files <- cutrun_nfcore_result_files(
      directory,
      "\\.bam$"
    )
    # A spike-in alignment uses the same sample ID as its genomic BAM.
    # Keep it out of the legacy alignment-directory fallback.
    files <- files[!grepl("(/spikein/|[.]spikein[.])", files, ignore.case = TRUE)]

    if (!length(files)) {
      next
    }

    path <- cutrun_nfcore_match_sample_file(
      project,
      sample,
      files,
      prefer = c(
        "la_dedup",
        "markdup"
      )
    )

    if (nzchar(path)) {
      return(path)
    }
  }

  ""
}


# Sorted E. coli BAM from a spike-in run (kept via save_spikein_aligned).
# DiffBind uses it to normalise counts to the spike-in.
cutrun_nfcore_spikein_bam_path <- function(
  project,
  sample
) {
  paths <- cutrun_nfcore_results_paths(project)
  files <- cutrun_nfcore_result_files(
    file.path(paths$alignment, "spikein"),
    "\\.spikein\\.sorted\\.bam$"
  )

  if (!length(files)) {
    return("")
  }

  cutrun_nfcore_match_sample_file(project, sample, files)
}

cutrun_nfcore_project_normalisation <- function(project) {
  cutrun_nfcore_run_normalisation(
    cutrun_nfcore_submission_paths(project)$params_path
  )$mode
}

cutrun_nfcore_bigwig_path <- function(
  project,
  sample
) {
  paths <- cutrun_nfcore_results_paths(
    project
  )

  files <- cutrun_nfcore_result_files(
    paths$bigwig,
    "\\.(bigwig|bw)$"
  )

  cutrun_nfcore_match_sample_file(
    project,
    sample,
    files
  )
}


cutrun_nfcore_bedgraph_path <- function(
  project,
  sample
) {
  paths <- cutrun_nfcore_results_paths(
    project
  )

  files <- cutrun_nfcore_result_files(
    paths$bedgraph,
    "\\.bedgraph$"
  )

  cutrun_nfcore_match_sample_file(
    project,
    sample,
    files
  )
}


cutrun_nfcore_peak_files <- function(
  project,
  tool = c(
    "SEACR",
    "MACS2"
  )
) {
  tool <- match.arg(tool)

  directory <- cutrun_nfcore_results_paths(
    project
  )$called_peaks

  files <- cutrun_nfcore_result_files(
    directory,
    "\\.(bed|narrowpeak|broadpeak)$"
  )

  if (!length(files)) {
    return(character(0))
  }

  paths_lower <- tolower(files)

  # Consensus peaks are group-level outputs and must never be passed
  # to DiffBind as per-sample peak files.
  files <- files[
    !grepl(
      "consensus",
      paths_lower,
      fixed = TRUE
    )
  ]

  paths_lower <- tolower(files)

  if (
    identical(
      tool,
      "MACS2"
    )
  ) {
    # Only MACS2 peak calls count. MACS2 also writes *_summits.bed and
    # *.peaks.cut.bed beside each narrowPeak, which would otherwise tie
    # with it during sample matching and hide the peaks entirely.
    return(
      files[
        grepl(
          "\\.(narrowpeak|broadpeak)$",
          paths_lower
        )
      ]
    )
  }

  seacr <- files[
    grepl(
      "seacr",
      paths_lower,
      fixed = TRUE
    ) |
      grepl(
        "stringent",
        paths_lower,
        fixed = TRUE
      ) |
      grepl(
        "relaxed",
        paths_lower,
        fixed = TRUE
      )
  ]

  if (length(seacr)) {
    return(seacr)
  }

  # nf-core/cutandrun uses SEACR as the primary caller by default.
  # If there are ordinary BED files that clearly are not MACS2,
  # retain them as a conservative SEACR fallback.
  files[
    !grepl(
      "macs",
      paths_lower,
      fixed = TRUE
    ) &
      !grepl(
        "narrowpeak",
        paths_lower,
        fixed = TRUE
      ) &
      !grepl(
        "broadpeak",
        paths_lower,
        fixed = TRUE
      )
  ]
}


cutrun_nfcore_peak_path <- function(
  project,
  sample,
  tool = c(
    "SEACR",
    "MACS2"
  )
) {
  tool <- match.arg(tool)

  files <- cutrun_nfcore_peak_files(
    project,
    tool
  )

  prefer <- if (
    identical(
      tool,
      "SEACR"
    )
  ) {
    c(
      "stringent",
      "seacr"
    )
  } else {
    c(
      "macs"
    )
  }

  cutrun_nfcore_match_sample_file(
    project,
    sample,
    files,
    prefer = prefer
  )
}


cutrun_nfcore_multiqc_plot <- function(project, plot_id) {
  root <- file.path(cutrun_nfcore_results_paths(project)$multiqc, "multiqc_plots")
  formats <- c("png", "pdf")
  paths <- file.path(root, formats, paste0("mqc_", plot_id, "_1.", formats))
  sizes <- file.size(paths)
  present <- paths[!is.na(sizes) & sizes > 0]
  if (length(present)) present[[1L]] else ""
}

cutrun_nfcore_peak_count_paths <- function(project) {
  file.path(cutrun_nfcore_results_paths(project)$multiqc, "multiqc_data",
    c("multiqc_primary_peakcounts_plot.txt", "multiqc_consensus_peakcounts_plot.txt"))
}

cutrun_nfcore_peak_counts <- function(project) {
  mapping <- cutrun_nfcore_result_mapping(project, cache_seconds = 0)
  per_sample <- if (NROW(mapping)) paste0(mapping$nfcore_group, "_R", mapping$replicate) else character()
  paths <- cutrun_nfcore_peak_count_paths(project)
  tables <- lapply(seq_along(paths), function(i) {
    counts <- safe_read_table(paths[[i]], col_classes = "character")
    if (!NROW(counts) || !all(c("Sample", "Peak Count") %in% names(counts))) return(NULL)
    id <- trimws(counts$Sample)
    n <- suppressWarnings(as.numeric(counts[["Peak Count"]]))
    keep <- !is.na(id) & nzchar(id) & is.finite(n) & n >= 0 & n == floor(n)
    if (!any(keep)) return(NULL)
    label <- id[keep]
    if (i == 1L && NROW(mapping)) {
      match_id <- match(label, per_sample)
      mapped <- !is.na(match_id)
      label[mapped] <- as.character(mapping$codespring_sample[match_id[mapped]])
    }
    data.frame(Level = if (i == 1L) "Sample" else "Consensus group",
      `Sample or group` = label, `Peak count` = n[keep], check.names = FALSE)
  })
  do.call(rbind, tables)
}

cutrun_nfcore_macs2_choices <- function(project) {
  files <- cutrun_nfcore_peak_files(project, "MACS2")
  if (!length(files)) return(character())
  # The canonical nf-core names carry the complete sample ID, including the
  # replicate. Keep the published ID for imported results without a mapping.
  id <- sub("[.]macs2_peaks[.](narrowPeak|broadPeak)$", "", basename(files), ignore.case = TRUE)
  mapping <- cutrun_nfcore_result_mapping(project, cache_seconds = 0)
  if (NROW(mapping)) {
    index <- match(id, paste0(mapping$nfcore_group, "_R", mapping$replicate))
    id[!is.na(index)] <- as.character(mapping$codespring_sample[index[!is.na(index)]])
  }
  stats::setNames(files, paste(id, tools::file_ext(files), sep = " — "))
}

cutrun_nfcore_multiqc_path <- function(
  project
) {
  directory <- cutrun_nfcore_results_paths(
    project
  )$multiqc

  expected <- file.path(
    directory,
    "multiqc_report.html"
  )

  if (file.exists(expected)) {
    return(
      normalizePath(
        expected,
        winslash = "/",
        mustWork = FALSE
      )
    )
  }

  files <- cutrun_nfcore_result_files(
    directory,
    "multiqc.*\\.html$"
  )

  if (length(files) == 1L) {
    return(
      normalizePath(
        files[[1]],
        winslash = "/",
        mustWork = FALSE
      )
    )
  }

  ""
}



.cutrun_nfcore_inventory_cache <- new.env(
  parent = emptyenv()
)

cutrun_nfcore_output_inventory <- function(
  project,
  cache_seconds = 15
) {
  paths <- cutrun_nfcore_results_paths(
    project
  )

  key <- normalizePath(
    paths$output_dir,
    winslash = "/",
    mustWork = FALSE
  )

  now <- as.numeric(
    Sys.time()
  )

  if (
    exists(
      key,
      envir = .cutrun_nfcore_inventory_cache,
      inherits = FALSE
    )
  ) {
    cached <- get(
      key,
      envir = .cutrun_nfcore_inventory_cache,
      inherits = FALSE
    )

    age <- now - cached$time

    if (
      is.finite(age) &&
      age >= 0 &&
      age < cache_seconds
    ) {
      return(
        cached$data
      )
    }
  }

  mapping <- cutrun_nfcore_result_mapping(
    project
  )

  if (!NROW(mapping)) {
    empty <- data.frame(
      stringsAsFactors = FALSE
    )

    assign(
      key,
      list(
        time = now,
        data = empty
      ),
      envir = .cutrun_nfcore_inventory_cache
    )

    return(empty)
  }

  rows <- lapply(
    seq_len(
      NROW(mapping)
    ),
    function(i) {
      sample <- as.character(
        mapping$codespring_sample[[i]]
      )

      data.frame(
        sample = sample,

        nfcore_group = as.character(
          mapping$nfcore_group[[i]]
        ),

        replicate = as.character(
          mapping$replicate[[i]]
        ),

        bam = cutrun_nfcore_bam_path(
          project,
          sample
        ),

        bigwig = cutrun_nfcore_bigwig_path(
          project,
          sample
        ),

        bedgraph = cutrun_nfcore_bedgraph_path(
          project,
          sample
        ),

        seacr_peaks = cutrun_nfcore_peak_path(
          project,
          sample,
          "SEACR"
        ),

        macs2_peaks = cutrun_nfcore_peak_path(
          project,
          sample,
          "MACS2"
        ),

        stringsAsFactors = FALSE,
        check.names = FALSE
      )
    }
  )

  result <- do.call(
    rbind,
    rows
  )

  assign(
    key,
    list(
      time = now,
      data = result
    ),
    envir = .cutrun_nfcore_inventory_cache
  )

  result
}

# The normalisation a run was submitted with, from its params.json.
# Runs from before the option existed were always CPM.
cutrun_nfcore_run_normalisation <- function(params_path) {
  params <- if (file.exists(params_path)) {
    tryCatch(
      jsonlite::read_json(params_path),
      error = function(e) list()
    )
  } else {
    list()
  }

  mode <- trimws(as.character(params$normalisation_mode %||% "CPM")[1])
  constant <- suppressWarnings(
    as.numeric(params$normalisation_c %||% 10000)[1]
  )

  list(
    mode = if (nzchar(mode)) mode else "CPM",
    constant = if (is.finite(constant)) constant else 10000
  )
}

# Spike-in reads and the scale factor nf-core applied to one sample. nf-core
# divides normalisation_c by the concordantly aligned spike-in pairs, and
# leaves a sample unscaled (factor 1) when none aligned.
cutrun_nfcore_spikein_summary <- function(
  output_dir,
  nfcore_sample,
  normalisation
) {
  empty <- list(mapped_reads = "", scale_factor = "")

  if (!identical(normalisation$mode, "Spikein")) {
    return(empty)
  }

  log_path <- file.path(
    output_dir,
    "02_alignment",
    "bowtie2",
    "spikein",
    "log",
    paste0(nfcore_sample, ".spikein.bowtie2.log")
  )

  if (!file.exists(log_path)) {
    return(empty)
  }

  lines <- readLines(log_path, warn = FALSE)
  count <- function(pattern) {
    hit <- grep(pattern, lines, value = TRUE, fixed = TRUE)
    if (!length(hit)) {
      return(0)
    }
    value <- suppressWarnings(
      as.numeric(strsplit(trimws(hit[[1]]), " ", fixed = TRUE)[[1]][[1]])
    )
    if (is.finite(value)) value else 0
  }

  pairs <- count("aligned concordantly exactly 1 time") +
    count("aligned concordantly >1 times")
  factor <- if (pairs > 0) normalisation$constant / pairs else 1

  list(
    mapped_reads = format(2 * pairs, scientific = FALSE, trim = TRUE),
    scale_factor = format(signif(factor, 6), scientific = FALSE, trim = TRUE)
  )
}

cutrun_nfcore_alignment_summary_table <- function(project) {
  paths <- cutrun_nfcore_submission_paths(project)

  multiqc_dir <- file.path(
    paths$output_dir,
    "04_reporting",
    "multiqc",
    "multiqc_data"
  )

  read_multiqc <- function(filename) {
    path <- file.path(multiqc_dir, filename)

    if (!file.exists(path) || isTRUE(file.info(path)$size <= 0)) {
      return(data.frame(stringsAsFactors = FALSE))
    }

    tryCatch(
      utils::read.delim(
        path,
        header = TRUE,
        sep = "\t",
        quote = "",
        comment.char = "",
        check.names = FALSE,
        stringsAsFactors = FALSE
      ),
      error = function(e) data.frame(stringsAsFactors = FALSE)
    )
  }

  if (!file.exists(paths$mapping_path)) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  mapping <- tryCatch(
    utils::read.delim(
      paths$mapping_path,
      header = TRUE,
      sep = "\t",
      quote = "",
      comment.char = "",
      check.names = FALSE,
      stringsAsFactors = FALSE
    ),
    error = function(e) data.frame(stringsAsFactors = FALSE)
  )

  required <- c(
    "codespring_sample",
    "nfcore_group",
    "replicate"
  )

  if (!NROW(mapping) || !all(required %in% names(mapping))) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  # One row per sample, not per sequencing lane.
  mapping <- mapping[!duplicated(as.character(mapping$codespring_sample)), , drop = FALSE]

  normalisation <- cutrun_nfcore_run_normalisation(paths$params_path)
  bowtie2 <- read_multiqc("multiqc_bowtie2.txt")
  general <- read_multiqc("multiqc_general_stats.txt")
  picard <- read_multiqc("multiqc_picard_dups.txt")

  # MultiQC can combine several BAM stages under a single sample name.
  # Use the target-genome markdup BAM for every library, including IgG.
  markdup_dir <- file.path(paths$output_dir, "02_alignment", "bowtie2", "target", "markdup")
  properly_paired_percent <- function(sample_id) {
    path <- file.path(markdup_dir, paste0(sample_id, ".flagstat"))
    if (!file.exists(path) || file.access(path, 4L) != 0L) return(NA_real_)
    lines <- tryCatch(readLines(path, warn = FALSE), error = function(e) character())
    # samtools reports QC-passed and QC-failed percentages in that order.
    # A zero denominator appears as N/A; a measured zero appears as 0.00%.
    pattern <- "^\\s*[0-9]+\\s*\\+\\s*[0-9]+\\s+properly paired\\s*\\(\\s*([0-9]+(?:\\.[0-9]+)?)%\\s*:"
    matches <- regmatches(lines, regexec(pattern, lines, perl = TRUE))
    found <- Filter(length, matches)
    if (length(found) == 1L) as.numeric(found[[1L]][[2L]]) else NA_real_
  }

  exact_sample_row <- function(df, sample_id) {
    if (!NROW(df) || !"Sample" %in% names(df)) {
      return(data.frame(stringsAsFactors = FALSE))
    }

    hit <- which(as.character(df$Sample) == sample_id)

    if (!length(hit)) {
      return(df[0, , drop = FALSE])
    }

    df[hit[[1]], , drop = FALSE]
  }

  number_from <- function(row, column) {
    if (!NROW(row) || !column %in% names(row)) {
      return(NA_real_)
    }

    suppressWarnings(as.numeric(row[[column]][[1]]))
  }

  number_matching <- function(row, pattern) {
    if (!NROW(row)) {
      return(NA_real_)
    }

    columns <- grep(
      pattern,
      names(row),
      value = TRUE
    )

    if (!length(columns)) {
      return(NA_real_)
    }

    suppressWarnings(as.numeric(row[[columns[[1]]]][[1]]))
  }

  rows <- lapply(seq_len(NROW(mapping)), function(i) {
    codespring_sample <- trimws(
      as.character(mapping$codespring_sample[[i]])
    )
    nfcore_group <- trimws(
      as.character(mapping$nfcore_group[[i]])
    )
    replicate <- trimws(
      as.character(mapping$replicate[[i]])
    )

    if (
      !nzchar(codespring_sample) ||
      !nzchar(nfcore_group) ||
      !nzchar(replicate)
    ) {
      return(NULL)
    }

    # Exact nf-core sample identifier, e.g.
    # target__IR_Creb_2wks_R1
    nfcore_sample <- paste0(
      nfcore_group,
      "_R",
      replicate
    )

    spikein <- cutrun_nfcore_spikein_summary(
      paths$output_dir,
      nfcore_sample,
      normalisation
    )

    bt <- exact_sample_row(bowtie2, nfcore_sample)
    gs <- exact_sample_row(general, nfcore_sample)
    pc <- exact_sample_row(picard, nfcore_sample)

    overall_rate <- number_from(
      bt,
      "overall_alignment_rate"
    )

    paired_total <- number_from(
      bt,
      "paired_total"
    )
    paired_none <- number_from(
      bt,
      "paired_aligned_none"
    )
    total_reads <- number_from(
      bt,
      "total_reads"
    )

    # Bowtie2's paired-end count represents read pairs.
    # Convert aligned pairs to mapped reads so this stays compatible
    # with the native mapped_reads field.
    mapped_reads <- NA_real_

    if (
      is.finite(paired_total) &&
      is.finite(paired_none)
    ) {
      mapped_reads <- 2 * max(
        0,
        paired_total - paired_none
      )
    } else if (
      is.finite(total_reads) &&
      is.finite(overall_rate)
    ) {
      mapped_reads <- total_reads *
        overall_rate / 100
    }

    read_pairs_examined <- number_from(
      pc,
      "READ_PAIRS_EXAMINED"
    )

    read_pair_duplicates <- number_from(
      pc,
      "READ_PAIR_DUPLICATES"
    )

    unpaired_examined <- number_from(
      pc,
      "UNPAIRED_READS_EXAMINED"
    )

    unpaired_duplicates <- number_from(
      pc,
      "UNPAIRED_READ_DUPLICATES"
    )

    nonduplicate_pairs <- if (
      is.finite(read_pairs_examined) &&
      is.finite(read_pair_duplicates)
    ) {
      max(
        0,
        read_pairs_examined - read_pair_duplicates
      )
    } else {
      NA_real_
    }

    nonduplicate_unpaired <- if (
      is.finite(unpaired_examined) &&
      is.finite(unpaired_duplicates)
    ) {
      max(
        0,
        unpaired_examined - unpaired_duplicates
      )
    } else {
      0
    }

    fragments_used <- if (
      is.finite(nonduplicate_pairs)
    ) {
      nonduplicate_pairs + nonduplicate_unpaired
    } else {
      NA_real_
    }

    processed_mapped_reads <- if (
      is.finite(nonduplicate_pairs)
    ) {
      (2 * nonduplicate_pairs) +
        nonduplicate_unpaired
    } else {
      NA_real_
    }

    duplicate_fraction <- number_matching(
      gs,
      "PERCENT_DUPLICATION$"
    )

    bedgraph <- tryCatch(
      cutrun_nfcore_bedgraph_path(
        project,
        codespring_sample
      ),
      error = function(e) ""
    )

    if (!length(bedgraph) || is.na(bedgraph[[1]])) {
      bedgraph <- ""
    } else {
      bedgraph <- as.character(bedgraph[[1]])
    }

    data.frame(
      sample = codespring_sample,
      mapped_reads = mapped_reads,
      deduplicated_reads = processed_mapped_reads,
      fragments_used_for_signal = fragments_used,
      duplicate_fraction = duplicate_fraction,
      normalization_mode = normalisation$mode,
      spikein_mapped_reads = spikein$mapped_reads,
      spikein_scale_factor = spikein$scale_factor,
      normalized_bedgraph = bedgraph,
      overall_alignment_rate = overall_rate,
      properly_paired_percent = properly_paired_percent(nfcore_sample),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })

  rows <- Filter(
    Negate(is.null),
    rows
  )

  if (!length(rows)) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  do.call(rbind, rows)
}

