#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(BiocParallel)
})

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1) normalizePath(args[[1]]) else normalizePath(".")
input_path <- file.path(
  project_root, "data", "interim", "GSE184118", "GSE184118_gate2_scdblfinder_input.h5"
)
results_dir <- file.path(project_root, "results", "gate2")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
output_calls <- file.path(results_dir, "gse184118_scdblfinder_calls.tsv.gz")
output_summary <- file.path(results_dir, "gse184118_scdblfinder_summary.tsv")
output_session <- file.path(results_dir, "gate2_r_session_info.txt")

if (!file.exists(input_path)) stop("Missing input: ", input_path)
sample_ids <- sort(h5ls(input_path)$name[h5ls(input_path)$group == "/samples"])
if (length(sample_ids) != 11L) stop("Expected 11 sample groups, found ", length(sample_ids))

all_calls <- vector("list", length(sample_ids))
all_summaries <- vector("list", length(sample_ids))

for (sample_index in seq_along(sample_ids)) {
  sample_id <- sample_ids[[sample_index]]
  prefix <- paste0("/samples/", sample_id)
  data <- h5read(input_path, paste0(prefix, "/data"))
  indices <- h5read(input_path, paste0(prefix, "/indices"))
  indptr <- h5read(input_path, paste0(prefix, "/indptr"))
  shape <- as.integer(h5read(input_path, paste0(prefix, "/shape")))
  cell_names <- as.character(h5read(input_path, paste0(prefix, "/cell_names")))
  gene_names <- as.character(h5read(input_path, paste0(prefix, "/gene_names")))

  counts <- sparseMatrix(
    i = as.integer(indices) + 1L,
    p = as.integer(indptr),
    x = as.numeric(data),
    dims = shape,
    dimnames = list(gene_names, cell_names),
    giveCsparse = TRUE
  )
  if (ncol(counts) != length(cell_names)) stop("Cell-name mismatch for ", sample_id)
  if (nrow(counts) != length(gene_names)) stop("Gene-name mismatch for ", sample_id)
  if (any(counts@x < 0) || any(counts@x != floor(counts@x))) {
    stop("Non-integer or negative counts for ", sample_id)
  }

  sce <- SingleCellExperiment(list(counts = counts))
  set.seed(20260817L + sample_index - 1L)
  sce <- scDblFinder(
    sce,
    clusters = TRUE,
    dbr.per1k = 0.008,
    BPPARAM = SerialParam(progressbar = FALSE),
    verbose = TRUE
  )
  calls <- as.data.frame(colData(sce))
  required <- c("scDblFinder.score", "scDblFinder.class")
  if (!all(required %in% colnames(calls))) {
    stop("Missing scDblFinder output columns for ", sample_id)
  }
  result <- data.frame(
    cell_id = colnames(sce),
    sample_id = sample_id,
    scDblFinder_score = as.numeric(calls$scDblFinder.score),
    scDblFinder_class = as.character(calls$scDblFinder.class),
    stringsAsFactors = FALSE
  )
  all_calls[[sample_index]] <- result
  all_summaries[[sample_index]] <- data.frame(
    sample_id = sample_id,
    cells_tested = nrow(result),
    scDblFinder_doublets = sum(result$scDblFinder_class == "doublet"),
    scDblFinder_doublet_rate = mean(result$scDblFinder_class == "doublet"),
    score_median = median(result$scDblFinder_score),
    score_q95 = unname(quantile(result$scDblFinder_score, 0.95)),
    stringsAsFactors = FALSE
  )
  message(
    sample_id, ": ", all_summaries[[sample_index]]$scDblFinder_doublets,
    "/", nrow(result), " doublets"
  )
  rm(counts, sce, calls)
  invisible(gc())
}

calls <- do.call(rbind, all_calls)
summaries <- do.call(rbind, all_summaries)
gz <- gzfile(output_calls, open = "wt", encoding = "UTF-8")
write.table(calls, gz, sep = "\t", row.names = FALSE, quote = FALSE)
close(gz)
write.table(summaries, output_summary, sep = "\t", row.names = FALSE, quote = FALSE)
capture.output(sessionInfo(), file = output_session)

if (anyDuplicated(calls$cell_id)) stop("Duplicate cell identifiers in scDblFinder output")
if (nrow(calls) != sum(summaries$cells_tested)) stop("Output row-count mismatch")
message("PASS: scDblFinder completed for ", length(sample_ids), " samples and ", nrow(calls), " cells")
