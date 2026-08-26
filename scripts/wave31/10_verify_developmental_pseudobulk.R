#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(Matrix))

args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
if (length(script_arg) != 1L) stop("Cannot resolve script path")
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)
out <- file.path(root, "results", "wave31_reference_cartilage")
matrix_dir <- file.path(root, "data", "raw", "GSE267139", "matrices")

read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
samples <- read_tsv(file.path(out, "wave31_gse267139_sample_audit.tsv"))
stored <- read_tsv(file.path(out, "wave31_gse267139_pseudobulk_rank_scores.tsv"))
stored_cor <- read_tsv(file.path(out, "wave31_gse267139_pseudobulk_score_correlations.tsv"))
membership <- read_tsv(gzfile(file.path(out, "wave31_gse267139_matched_null_membership.tsv.gz")))
stored_null <- read_tsv(file.path(out, "wave31_gse267139_pseudobulk_matched_null_adjudication.tsv"))
cell_cor <- read_tsv(file.path(out, "wave31_gse267139_score_correlations.tsv"))

core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")
p7_table <- read_tsv(file.path(root, "results", "gate3", "gse184118_cnmf_program_top_genes.tsv"))
p7 <- p7_table$gene[p7_table$program == "P7" & p7_table$rank <= 30]
weights <- read_tsv(file.path(root, "results", "gate20", "gate20_frozen_rank_score_weights.tsv"))

gmt_lines <- readLines(file.path(root, "config", "msigdb_hallmark_v2026.1.Hs.symbols.gmt"))
gmt <- strsplit(gmt_lines, "\t", fixed = TRUE)
names(gmt) <- vapply(gmt, `[[`, character(1), 1)
e2f <- setdiff(gmt[["HALLMARK_E2F_TARGETS"]][-c(1, 2)], weights$gene_symbol)
g2m <- setdiff(gmt[["HALLMARK_G2M_CHECKPOINT"]][-c(1, 2)], weights$gene_symbol)
cartilage <- c("COL2A1", "ACAN", "SOX9", "COMP", "MATN3", "COL9A1", "COL9A2")

feature_files <- vapply(samples$sample_accession, function(accession) {
  paths <- Sys.glob(file.path(matrix_dir, paste0(accession, "_*features.tsv.gz")))
  if (length(paths) != 1L) stop(paste("Feature lookup failed", accession))
  paths
}, character(1))
feature_symbols <- lapply(feature_files, function(path) {
  feature <- read.delim(gzfile(path), header = FALSE, stringsAsFactors = FALSE)
  unique(feature$V2[feature$V3 == "Gene Expression"])
})
universe <- sort(Reduce(intersect, feature_symbols))
if (length(universe) != 36591L) stop("Unexpected common universe")

module_list <- list(
  core12_score = core12,
  p7_top30_score = p7,
  overlapfree_e2f_score = intersect(e2f, universe),
  overlapfree_g2m_score = intersect(g2m, universe),
  cartilage_context_score = cartilage
)

recomputed_rows <- list()
ranks_by_sample <- list()
for (sample_index in seq_len(nrow(samples))) {
  accession <- samples$sample_accession[sample_index]
  matrix_file <- Sys.glob(file.path(matrix_dir, paste0(accession, "_*matrix.mtx.gz")))
  feature_file <- feature_files[sample_index]
  if (length(matrix_file) != 1L) stop(paste("Matrix lookup failed", accession))
  feature <- read.delim(gzfile(feature_file), header = FALSE, stringsAsFactors = FALSE)
  matrix <- readMM(gzfile(matrix_file))
  counts_raw <- as.numeric(rowSums(matrix))
  keep <- feature$V3 == "Gene Expression" & feature$V2 %in% universe
  counts <- rowsum(counts_raw[keep], group = feature$V2[keep], reorder = TRUE)[universe, 1]
  centered <- (rank(counts, ties.method = "average") - 0.5) / length(universe) - 0.5
  names(centered) <- universe
  ranks_by_sample[[accession]] <- centered
  row <- list(sample_accession = accession)
  for (score_name in names(module_list)) {
    row[[score_name]] <- mean(centered[module_list[[score_name]]])
  }
  model_ranks <- centered[weights$gene_symbol]
  row[["model30_rank_score"]] <- sum(weights$standardized_logit_weight * model_ranks) /
    sum(abs(weights$standardized_logit_weight))
  recomputed_rows[[sample_index]] <- as.data.frame(row, stringsAsFactors = FALSE)
}
recomputed <- do.call(rbind, recomputed_rows)

checks <- list()
add_check <- function(check, observed, expected, tolerance = 0) {
  if (is.numeric(observed) && is.numeric(expected)) {
    passed <- length(observed) == length(expected) && all(abs(observed - expected) <= tolerance)
  } else {
    passed <- identical(as.character(observed), as.character(expected))
  }
  checks[[length(checks) + 1L]] <<- data.frame(
    check = check,
    observed = paste(format(observed, digits = 16), collapse = ";"),
    expected = paste(format(expected, digits = 16), collapse = ";"),
    tolerance = tolerance,
    pass = passed,
    stringsAsFactors = FALSE
  )
}

add_check("pseudobulk_sample_rows", nrow(recomputed), 25)
for (score_name in c(names(module_list), "model30_rank_score")) {
  expected <- stored[[score_name]][match(recomputed$sample_accession, stored$sample_accession)]
  add_check(
    paste0("raw_matrix_pseudobulk_score_", score_name),
    max(abs(recomputed[[score_name]] - expected)),
    0,
    tolerance = 1e-14
  )
}

for (row_index in seq_len(nrow(stored_cor))) {
  row <- stored_cor[row_index, ]
  frame <- if (row$scope == "all_25_samples") stored else stored[stored$source_class == "hPSC_derived", ]
  estimate <- suppressWarnings(cor(frame[[row$score_x]], frame[[row$score_y]], method = row$method))
  add_check(paste0("pseudobulk_correlation_", row_index), estimate, row$estimate, tolerance = 1e-12)
}

target_lookup <- c(Core12 = "core12_score", P7_top30 = "p7_top30_score")
for (row_index in seq_len(nrow(stored_null))) {
  row <- stored_null[row_index, ]
  centered <- ranks_by_sample[[row$sample_accession]]
  target_membership <- membership[membership$target_set == row$target_set, ]
  null_values <- vapply(split(target_membership$matched_gene, target_membership$null_id), function(genes) {
    mean(centered[genes])
  }, numeric(1))
  observed <- stored[
    stored$sample_accession == row$sample_accession,
    unname(target_lookup[row$target_set])
  ]
  equality_tolerance <- 1e-14
  less <- sum(null_values < observed - equality_tolerance)
  equal <- sum(abs(null_values - observed) <= equality_tolerance)
  greater <- sum(null_values > observed + equality_tolerance)
  percentile_low <- less / length(null_values)
  percentile_high <- (less + equal) / length(null_values)
  upper_tail_low <- (1 + greater) / (length(null_values) + 1)
  upper_tail_high <- (1 + greater + equal) / (length(null_values) + 1)
  add_check(
    paste0("pseudobulk_null_percentile_", row_index),
    row$midrank_null_percentile >= percentile_low - 1e-14 &&
      row$midrank_null_percentile <= percentile_high + 1e-14,
    TRUE
  )
  add_check(
    paste0("pseudobulk_null_upper_", row_index),
    row$empirical_upper_tail_probability >= upper_tail_low - 1e-14 &&
      row$empirical_upper_tail_probability <= upper_tail_high + 1e-14,
    TRUE
  )
}

required_pb <- stored_cor[
  stored_cor$scope == "hpsc_23_preparations" & stored_cor$method == "spearman" &
    stored_cor$score_x %in% c("core12_score", "p7_top30_score") &
    stored_cor$score_y %in% c("overlapfree_e2f_score", "overlapfree_g2m_score"),
]
required_cell <- cell_cor[
  cell_cor$scope == "hpsc_23_preparations" & cell_cor$method == "spearman" &
    cell_cor$score_x %in% c("core12_score", "p7_top30_score") &
    cell_cor$score_y %in% c("overlapfree_e2f_score", "overlapfree_g2m_score"),
]
add_check("pseudobulk_fourway_convergent", nrow(required_pb) == 4L && all(required_pb$estimate > 0) && all(required_pb$bootstrap_ci_low > 0), TRUE)
add_check("cellmedian_fourway_convergent", nrow(required_cell) == 4L && all(required_cell$estimate > 0) && all(required_cell$bootstrap_ci_low > 0), FALSE)

verification <- do.call(rbind, checks)
write.table(
  verification,
  file.path(out, "wave31_gse267139_pseudobulk_independent_verification.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
if (!all(verification$pass)) {
  stop(paste("Pseudobulk verification failed:", paste(verification$check[!verification$pass], collapse = ", ")))
}
cat(sprintf("WAVE31_DEVELOPMENTAL_PSEUDOBULK_INDEPENDENT_VERIFICATION_PASS checks=%d\n", nrow(verification)))
