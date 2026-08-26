#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: gate4_rma_core.R <sample_map.tsv> <cel_dir> <output_dir> <runtime_library>")
}

sample_map_path <- normalizePath(args[[1]], mustWork = TRUE)
cel_dir <- normalizePath(args[[2]], mustWork = TRUE)
output_dir <- args[[3]]
runtime_library <- normalizePath(args[[4]], mustWork = TRUE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(runtime_library, .libPaths()))

suppressPackageStartupMessages({
  library(oligo)
  library(pd.hugene.2.0.st)
  library(hugene20sttranscriptcluster.db)
  library(AnnotationDbi)
  library(Biobase)
})

set.seed(20260818)
message("Reading locked sample map")
sample_map <- read.delim(
  sample_map_path,
  sep = "\t",
  quote = "",
  check.names = FALSE,
  na.strings = character(0)
)
if (nrow(sample_map) != 102L) stop("The normalization cohort must contain exactly 102 samples")
if (sum(sample_map[["Characteristics[tumor grading]"]] == "G2") != 39L) stop("G2 count mismatch")
if (sum(sample_map[["Characteristics[tumor grading]"]] == "G3") != 17L) stop("G3 count mismatch")
if (anyDuplicated(sample_map$sample_id)) stop("Duplicate sample_id values")

cel_paths <- file.path(cel_dir, sample_map[["Array Data File"]])
if (!all(file.exists(cel_paths))) {
  stop("Missing CEL files: ", paste(basename(cel_paths[!file.exists(cel_paths)]), collapse = ", "))
}

message("Reading 102 CEL files")
raw <- read.celfiles(cel_paths, verbose = TRUE)
sampleNames(raw) <- sample_map$sample_id
if (!identical(sampleNames(raw), sample_map$sample_id)) stop("CEL/sample order mismatch")

message("Sampling raw probe intensities for label-blind QC")
n_raw_features <- nrow(raw)
sample_n <- min(20000L, n_raw_features)
sampled_indices <- sort(sample.int(n_raw_features, sample_n, replace = FALSE))
raw_sampled <- log2(Biobase::exprs(raw)[sampled_indices, , drop = FALSE] + 1)
colnames(raw_sampled) <- sample_map$sample_id
raw_summary <- data.frame(
  sample_id = sample_map$sample_id,
  raw_log2_median = apply(raw_sampled, 2L, median, na.rm = TRUE),
  raw_log2_iqr = apply(raw_sampled, 2L, IQR, na.rm = TRUE),
  raw_log2_mean = colMeans(raw_sampled, na.rm = TRUE),
  raw_log2_sd = apply(raw_sampled, 2L, sd, na.rm = TRUE),
  sampled_probe_features = sample_n,
  stringsAsFactors = FALSE
)
write.table(
  raw_summary,
  file.path(output_dir, "emtab7264_raw_sampled_intensity_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
raw_connection <- gzfile(file.path(output_dir, "emtab7264_raw_sampled_log2_intensity.tsv.gz"), "wt")
write.table(
  data.frame(probe_index = sampled_indices, raw_sampled, check.names = FALSE),
  raw_connection,
  sep = "\t", quote = FALSE, row.names = FALSE
)
close(raw_connection)
rm(raw_sampled)
invisible(gc())

message("Running core-level RMA")
normalized <- oligo::rma(raw, background = TRUE, normalize = TRUE, target = "core")
transcript_expression <- Biobase::exprs(normalized)
colnames(transcript_expression) <- sample_map$sample_id
if (!identical(colnames(transcript_expression), sample_map$sample_id)) stop("RMA/sample order mismatch")

post_summary <- data.frame(
  sample_id = sample_map$sample_id,
  rma_median = apply(transcript_expression, 2L, median, na.rm = TRUE),
  rma_iqr = apply(transcript_expression, 2L, IQR, na.rm = TRUE),
  rma_mean = colMeans(transcript_expression, na.rm = TRUE),
  rma_sd = apply(transcript_expression, 2L, sd, na.rm = TRUE),
  transcript_clusters = nrow(transcript_expression),
  stringsAsFactors = FALSE
)
write.table(
  post_summary,
  file.path(output_dir, "emtab7264_rma_sample_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

message("Writing transcript-cluster RMA matrix")
transcript_connection <- gzfile(file.path(output_dir, "emtab7264_rma_core_transcript_matrix.tsv.gz"), "wt")
write.table(
  data.frame(transcript_cluster_id = rownames(transcript_expression), transcript_expression, check.names = FALSE),
  transcript_connection,
  sep = "\t", quote = FALSE, row.names = FALSE
)
close(transcript_connection)

message("Mapping transcript clusters to unambiguous HGNC symbols")
database_keys <- AnnotationDbi::keys(hugene20sttranscriptcluster.db, keytype = "PROBEID")
query_keys <- intersect(rownames(transcript_expression), database_keys)
annotation_long <- suppressMessages(
  AnnotationDbi::select(
    hugene20sttranscriptcluster.db,
    keys = query_keys,
    keytype = "PROBEID",
    columns = c("SYMBOL", "ENTREZID", "ENSEMBL", "GENENAME")
  )
)
annotation_long$SYMBOL <- trimws(as.character(annotation_long$SYMBOL))
annotation_valid <- annotation_long[!is.na(annotation_long$SYMBOL) & nzchar(annotation_long$SYMBOL), , drop = FALSE]
symbol_counts <- vapply(split(annotation_valid$SYMBOL, annotation_valid$PROBEID), function(x) length(unique(x)), integer(1))
unambiguous_ids <- names(symbol_counts)[symbol_counts == 1L]
probe_symbol <- unique(annotation_valid[annotation_valid$PROBEID %in% unambiguous_ids, c("PROBEID", "SYMBOL")])
probe_symbol <- probe_symbol[order(probe_symbol$PROBEID), , drop = FALSE]
if (anyDuplicated(probe_symbol$PROBEID)) stop("Unambiguous PROBEID table unexpectedly contains duplicates")

probe_rows <- match(probe_symbol$PROBEID, rownames(transcript_expression))
if (anyNA(probe_rows)) stop("Annotation/RMA transcript-cluster mismatch")
mapped_expression <- transcript_expression[probe_rows, , drop = FALSE]
symbol_groups <- split(seq_len(nrow(probe_symbol)), probe_symbol$SYMBOL)
gene_expression_samples_by_gene <- vapply(
  symbol_groups,
  function(indices) {
    if (length(indices) == 1L) {
      as.numeric(mapped_expression[indices, ])
    } else {
      apply(mapped_expression[indices, , drop = FALSE], 2L, median, na.rm = TRUE)
    }
  },
  numeric(ncol(mapped_expression))
)
gene_expression <- t(gene_expression_samples_by_gene)
colnames(gene_expression) <- sample_map$sample_id
rownames(gene_expression) <- names(symbol_groups)
gene_expression <- gene_expression[order(rownames(gene_expression)), , drop = FALSE]

probe_symbol$transcript_clusters_per_symbol <- lengths(symbol_groups)[probe_symbol$SYMBOL]
write.table(
  probe_symbol,
  file.path(output_dir, "emtab7264_transcript_to_unambiguous_symbol.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
annotation_connection <- gzfile(file.path(output_dir, "emtab7264_annotation_long.tsv.gz"), "wt")
write.table(annotation_long, annotation_connection, sep = "\t", quote = FALSE, row.names = FALSE)
close(annotation_connection)

message("Writing median-aggregated HGNC gene matrix")
gene_connection <- gzfile(file.path(output_dir, "emtab7264_rma_unambiguous_gene_matrix.tsv.gz"), "wt")
write.table(
  data.frame(gene_symbol = rownames(gene_expression), gene_expression, check.names = FALSE),
  gene_connection,
  sep = "\t", quote = FALSE, row.names = FALSE
)
close(gene_connection)
saveRDS(gene_expression, file.path(output_dir, "emtab7264_rma_unambiguous_gene_matrix.rds"), compress = "xz")

mapping_summary <- data.frame(
  metric = c(
    "raw_probe_features",
    "rma_core_transcript_clusters",
    "annotation_database_keys",
    "rma_transcript_clusters_with_database_key",
    "transcript_clusters_with_nonempty_symbol",
    "transcript_clusters_with_exactly_one_symbol",
    "unique_hgnc_symbols",
    "symbols_represented_by_multiple_transcript_clusters"
  ),
  value = c(
    n_raw_features,
    nrow(transcript_expression),
    length(database_keys),
    length(query_keys),
    length(unique(annotation_valid$PROBEID)),
    nrow(probe_symbol),
    nrow(gene_expression),
    sum(lengths(symbol_groups) > 1L)
  ),
  stringsAsFactors = FALSE
)
write.table(
  mapping_summary,
  file.path(output_dir, "emtab7264_gene_mapping_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

writeLines(capture.output(sessionInfo()), file.path(output_dir, "gate4_r_session_info.txt"))
writeLines(
  c(
    paste0("completed_utc\t", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    paste0("oligo\t", as.character(packageVersion("oligo"))),
    paste0("pd.hugene.2.0.st\t", as.character(packageVersion("pd.hugene.2.0.st"))),
    paste0("hugene20sttranscriptcluster.db\t", as.character(packageVersion("hugene20sttranscriptcluster.db"))),
    paste0("normalization_samples\t", ncol(transcript_expression)),
    paste0("gene_matrix_rows\t", nrow(gene_expression))
  ),
  file.path(output_dir, "gate4_rma_completion.tsv")
)
message("Gate 4 RMA reconstruction complete")
