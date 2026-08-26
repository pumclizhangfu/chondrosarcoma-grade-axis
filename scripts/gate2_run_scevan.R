#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
  library(SCEVAN)
})

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1) normalizePath(args[[1]]) else normalizePath(".")
input_path <- file.path(
  project_root, "data", "interim", "GSE184118", "GSE184118_gate2_scevan_input.h5"
)
results_dir <- file.path(project_root, "results", "gate2")
scevan_root <- file.path(results_dir, "scevan")
dir.create(scevan_root, recursive = TRUE, showWarnings = FALSE)
output_calls <- file.path(results_dir, "gse184118_scevan_calls.tsv.gz")
output_summary <- file.path(results_dir, "gse184118_scevan_summary.tsv")
output_session <- file.path(results_dir, "gate2_scevan_session_info.txt")

if (!file.exists(input_path)) stop("Missing input: ", input_path)
listing <- h5ls(input_path)
sample_ids <- sort(listing$name[listing$group == "/samples"])
if (length(sample_ids) != 6L) stop("Expected six strict-central samples, found ", length(sample_ids))

all_calls <- vector("list", length(sample_ids))
all_summaries <- vector("list", length(sample_ids))
scevan_cores <- 1L

for (sample_index in seq_along(sample_ids)) {
  sample_id <- sample_ids[[sample_index]]
  prefix <- paste0("/samples/", sample_id)
  data <- h5read(input_path, paste0(prefix, "/data"))
  indices <- h5read(input_path, paste0(prefix, "/indices"))
  indptr <- h5read(input_path, paste0(prefix, "/indptr"))
  shape <- as.integer(h5read(input_path, paste0(prefix, "/shape")))
  cell_names <- as.character(h5read(input_path, paste0(prefix, "/cell_names")))
  gene_names <- as.character(h5read(input_path, paste0(prefix, "/gene_names")))
  normal_reference_cells <- as.character(
    h5read(input_path, paste0(prefix, "/normal_reference_cells"))
  )
  if (length(normal_reference_cells) < 10L) {
    stop("Fewer than ten canonical normal reference cells for ", sample_id)
  }
  counts <- sparseMatrix(
    i = as.integer(indices) + 1L,
    p = as.integer(indptr),
    x = as.numeric(data),
    dims = shape,
    dimnames = list(gene_names, cell_names),
    giveCsparse = TRUE
  )
  sample_label <- as.character(h5readAttributes(input_path, prefix)$sample_label)
  sample_output <- file.path(scevan_root, sample_id)
  dir.create(sample_output, recursive = TRUE, showWarnings = FALSE)
  sample_calls_path <- file.path(
    sample_output, paste0(sample_label, "_scevan_reference_guided_calls.tsv.gz")
  )
  sample_summary_path <- file.path(
    sample_output, paste0(sample_label, "_scevan_reference_guided_summary.tsv")
  )
  if (file.exists(sample_calls_path) && file.exists(sample_summary_path)) {
    cached_calls <- read.delim(sample_calls_path, stringsAsFactors = FALSE, check.names = FALSE)
    cached_summary <- read.delim(sample_summary_path, stringsAsFactors = FALSE, check.names = FALSE)
    if (
      nrow(cached_calls) == length(cell_names) &&
      setequal(cached_calls$cell_id, cell_names) &&
      nrow(cached_summary) == 1L
    ) {
      all_calls[[sample_index]] <- cached_calls
      all_summaries[[sample_index]] <- cached_summary
      message(sample_id, ": using validated patient-level cached calls")
      next
    }
    stop("Invalid patient-level SCEVAN cache for ", sample_id)
  }
  set.seed(20260817L + sample_index - 1L)
  # SCEVAN 1.0.6 has two plotting helpers that internally assume ./output.
  # Run each patient in an isolated working directory so those helpers resolve
  # the correct files while all outputs remain patient-specific.
  old_wd <- getwd()
  classification <- tryCatch(
    {
      setwd(sample_output)
      dir.create("output", recursive = TRUE, showWarnings = FALSE)
      pipelineCNA(
        count_mtx = counts,
        sample = sample_label,
        par_cores = scevan_cores,
        norm_cell = normal_reference_cells,
        SUBCLONES = FALSE,
        ClonalCN = TRUE,
        plotTree = FALSE,
        organism = "human",
        output_dir = "./output"
      )
    },
    finally = {
      setwd(old_wd)
    }
  )
  confident_normal <- rep(FALSE, nrow(classification))
  if ("confidentNormal" %in% colnames(classification)) {
    confident_normal <- ifelse(
      is.na(classification$confidentNormal), FALSE, classification$confidentNormal == "yes"
    )
  }
  result <- data.frame(
    cell_id = rownames(classification),
    sample_id = sample_id,
    sample_label = sample_label,
    SCEVAN_class = as.character(classification$class),
    SCEVAN_confident_normal = confident_normal,
    SCEVAN_reference_mode = "annotation_guided_myeloid_endothelial_pericyte",
    stringsAsFactors = FALSE
  )
  all_calls[[sample_index]] <- result
  all_summaries[[sample_index]] <- data.frame(
    sample_id = sample_id,
    sample_label = sample_label,
    input_cells = ncol(counts),
    classified_cells = nrow(result),
    normal_reference_cells = length(normal_reference_cells),
    tumor_cells = sum(result$SCEVAN_class == "tumor"),
    normal_cells = sum(result$SCEVAN_class == "normal"),
    filtered_cells = sum(result$SCEVAN_class == "filtered"),
    tumor_fraction_of_input = mean(result$SCEVAN_class == "tumor"),
    stringsAsFactors = FALSE
  )
  sample_gz <- gzfile(sample_calls_path, open = "wt", encoding = "UTF-8")
  write.table(result, sample_gz, sep = "\t", row.names = FALSE, quote = FALSE)
  close(sample_gz)
  write.table(
    all_summaries[[sample_index]], sample_summary_path,
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  message(
    sample_id, ": ", all_summaries[[sample_index]]$tumor_cells,
    " tumor, ", all_summaries[[sample_index]]$normal_cells, " normal, ",
    all_summaries[[sample_index]]$filtered_cells, " filtered"
  )
  rm(counts, classification)
  invisible(gc())
}

calls <- do.call(rbind, all_calls)
summaries <- do.call(rbind, all_summaries)
gz <- gzfile(output_calls, open = "wt", encoding = "UTF-8")
write.table(calls, gz, sep = "\t", row.names = FALSE, quote = FALSE)
close(gz)
write.table(summaries, output_summary, sep = "\t", row.names = FALSE, quote = FALSE)
capture.output(sessionInfo(), file = output_session)
if (anyDuplicated(calls$cell_id)) stop("Duplicate cell identifiers in SCEVAN output")
if (nrow(calls) != 22863L) stop("Expected 22,863 strict-central cells, found ", nrow(calls))
message("PASS: SCEVAN completed for six strict-central samples")
