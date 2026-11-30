# Shared helpers for s5_pca_plot.R and s6_dge_heatmap.R (sourced, not run directly).

# Directory of the running script, so helpers can be sourced from anywhere.
script_dir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 0) return(getwd())
  dirname(normalizePath(f[1]))
}

# Minimal "--name value" parser. `defaults` is a named list (NA = unset),
# `required` is a character vector of option names that must be provided.
parse_args <- function(defaults, required, usage) {
  argv <- commandArgs(trailingOnly = TRUE)
  if (length(argv) == 0 || any(argv %in% c("-h", "--help"))) {
    cat(usage, "\n")
    quit(status = 0)
  }
  opts <- defaults
  i <- 1
  while (i <= length(argv)) {
    key <- argv[i]
    if (!startsWith(key, "--")) stop("Unexpected argument: ", key)
    name <- sub("^--", "", key)
    if (!name %in% names(defaults)) stop("Unknown option: ", key)
    if (i == length(argv)) stop("Missing value for ", key)
    opts[[name]] <- argv[i + 1]
    i <- i + 2
  }
  missing <- required[vapply(required, function(r) is.na(opts[[r]]), logical(1))]
  if (length(missing) > 0) {
    stop("Missing required option(s): ", paste0("--", missing, collapse = ", "),
         "\nRun with --help for usage.")
  }
  opts
}

split_list <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character(0))
  trimws(strsplit(x, ",")[[1]])
}

as_flag <- function(x) tolower(x) %in% c("true", "t", "yes", "y", "1")

# Turn featureCounts BAM-path column names into sample names, e.g.
# "aligned_output/treated1_Aligned.sortedByCoord.out.bam" -> "treated1"
clean_sample_names <- function(x) {
  x <- sub(".*/", "", x)
  x <- sub("_?Aligned\\.sortedByCoord\\.out\\.bam$", "", x)
  sub("\\.bam$", "", x)
}

read_delim_auto <- function(path, ...) {
  if (!file.exists(path)) stop("File not found: ", path)
  sep <- if (grepl("\\.csv$", path, ignore.case = TRUE)) "," else "\t"
  read.table(path, header = TRUE, sep = sep, quote = "\"", comment.char = "#",
             check.names = FALSE, stringsAsFactors = FALSE, ...)
}

# Read a counts table into an integer matrix (genes x samples).
# Accepts raw featureCounts output (annotation columns are dropped and BAM-path
# column names are cleaned) or a plain gene-ID + sample columns table (.csv/.tsv).
read_counts <- function(path) {
  df <- read_delim_auto(path)
  ids <- df[[1]]
  if (anyDuplicated(ids)) stop("Duplicate gene IDs in first column of ", path)
  df <- df[, -1, drop = FALSE]

  anno <- c("Chr", "Start", "End", "Strand", "Length")
  if (all(anno %in% colnames(df))) df <- df[, !colnames(df) %in% anno, drop = FALSE]

  colnames(df) <- clean_sample_names(colnames(df))
  if (anyDuplicated(colnames(df))) stop("Duplicate sample names after cleaning column names")

  mat <- as.matrix(df)
  if (!is.numeric(mat)) stop("Counts table has non-numeric sample columns")
  if (any(!is.finite(mat)) || any(mat != round(mat))) stop("Counts must be whole numbers")
  rownames(mat) <- ids
  storage.mode(mat) <- "integer"
  mat
}

# Read sample metadata and align it with the counts matrix.
# The sample column is the one named "sample" (or the first column if absent).
# Returns list(counts, coldata) with identical sample order.
load_experiment <- function(counts_path, metadata_path) {
  counts <- read_counts(counts_path)
  meta <- read_delim_auto(metadata_path)

  sample_col <- if ("sample" %in% colnames(meta)) "sample" else colnames(meta)[1]
  samples <- as.character(meta[[sample_col]])
  if (anyDuplicated(samples)) stop("Duplicate sample names in metadata")

  absent <- setdiff(samples, colnames(counts))
  if (length(absent) > 0) {
    stop("Samples in metadata but not in counts: ", paste(absent, collapse = ", "),
         "\nCounts columns are: ", paste(colnames(counts), collapse = ", "))
  }
  unused <- setdiff(colnames(counts), samples)
  if (length(unused) > 0) {
    message("Ignoring counts columns not in metadata: ", paste(unused, collapse = ", "))
  }

  coldata <- meta[, setdiff(colnames(meta), sample_col), drop = FALSE]
  rownames(coldata) <- samples
  counts <- counts[, samples, drop = FALSE]
  stopifnot(identical(colnames(counts), rownames(coldata)))
  list(counts = counts, coldata = coldata)
}

require_columns <- function(coldata, cols) {
  bad <- setdiff(cols, colnames(coldata))
  if (length(bad) > 0) {
    stop("Column(s) not in metadata: ", paste(bad, collapse = ", "),
         "\nAvailable: ", paste(colnames(coldata), collapse = ", "))
  }
}

# Drop genes whose total count across samples is below `min_count`.
filter_low_counts <- function(dds, min_count) {
  before <- nrow(dds)
  dds <- dds[rowSums(counts(dds)) >= min_count, ]
  message("Kept ", nrow(dds), " of ", before, " genes (total count >= ", min_count, ")")
  if (nrow(dds) == 0) stop("No genes left after filtering")
  dds
}
