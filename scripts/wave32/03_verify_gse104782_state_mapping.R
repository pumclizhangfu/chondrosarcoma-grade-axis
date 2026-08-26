#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
if (length(script_arg) != 1L) stop("Cannot resolve script path")
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)
out <- file.path(root, "results", "wave32_gse104782")
counts_path <- file.path(root, "data", "raw", "GSE104782", "GSE104782_allcells_UMI_count.txt.gz")

read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
cell_audit <- read_tsv(gzfile(file.path(out, "wave32_cell_join_audit.tsv.gz")))
stored_scores <- read_tsv(file.path(out, "wave32_patient_state_pseudobulk_scores.tsv"))
stored_primary <- read_tsv(file.path(out, "wave32_primary_state_mapping_tests.tsv"))
stored_cycle <- read_tsv(file.path(out, "wave32_cycle_control_localization.tsv"))
stored_null <- read_tsv(gzfile(file.path(out, "wave32_matched_null_localization.tsv.gz")))
membership <- read_tsv(gzfile(file.path(out, "wave32_matched_null_membership.tsv.gz")))
evaluability <- read_tsv(file.path(out, "wave32_primary_patient_evaluability.tsv"))

filtered <- cell_audit[tolower(as.character(cell_audit$author_filtered)) == "true", ]
count_table <- fread(counts_path, select = c("gene", filtered$matrix_cell), showProgress = FALSE)
genes <- count_table$gene
count_matrix <- as.matrix(count_table[, -1, with = FALSE])
rownames(count_matrix) <- genes
if (!identical(colnames(count_matrix), filtered$matrix_cell)) stop("Filtered cell order mismatch in R verifier")

core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")
cartilage <- c("COL2A1", "ACAN", "SOX9", "COMP", "MATN3", "COL9A1", "COL9A2")
p7_table <- read_tsv(file.path(root, "results", "gate3", "gse184118_cnmf_program_top_genes.tsv"))
p7 <- p7_table$gene[p7_table$program == "P7" & p7_table$rank <= 30]
weights <- read_tsv(file.path(root, "results", "gate20", "gate20_frozen_rank_score_weights.tsv"))
gmt_lines <- readLines(file.path(root, "config", "msigdb_hallmark_v2026.1.Hs.symbols.gmt"))
gmt <- strsplit(gmt_lines, "\t", fixed = TRUE)
names(gmt) <- vapply(gmt, `[[`, character(1), 1)
e2f <- setdiff(gmt[["HALLMARK_E2F_TARGETS"]][-c(1, 2)], weights$gene_symbol)
g2m <- setdiff(gmt[["HALLMARK_G2M_CHECKPOINT"]][-c(1, 2)], weights$gene_symbol)
modules <- list(
  core12_score = intersect(core12, genes),
  p7_top30_score = intersect(p7, genes),
  overlapfree_e2f_score = intersect(e2f, genes),
  overlapfree_g2m_score = intersect(g2m, genes),
  cartilage_context_score = intersect(cartilage, genes)
)
effective_weights <- weights[weights$gene_symbol %in% genes, ]

group_counts <- matrix(0, nrow = length(genes), ncol = nrow(stored_scores))
for (group_index in seq_len(nrow(stored_scores))) {
  row <- stored_scores[group_index, ]
  cell_index <- which(filtered$patient == row$patient & filtered$author_cluster == row$author_cluster)
  group_counts[, group_index] <- rowSums(count_matrix[, cell_index, drop = FALSE])
}
rownames(group_counts) <- genes
colnames(group_counts) <- paste(stored_scores$patient, stored_scores$author_cluster, sep = "|")
centered_ranks <- apply(group_counts, 2, function(values) {
  (rank(values, ties.method = "average") - 0.5) / length(values) - 0.5
})
rownames(centered_ranks) <- genes

recomputed_scores <- stored_scores[c("patient", "author_cluster", "n_cells")]
for (score_name in names(modules)) {
  recomputed_scores[[score_name]] <- colMeans(centered_ranks[modules[[score_name]], , drop = FALSE])
}
recomputed_scores$model30_rank_score <- colSums(
  centered_ranks[effective_weights$gene_symbol, , drop = FALSE] * effective_weights$standardized_logit_weight
) / sum(abs(effective_weights$standardized_logit_weight))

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

add_check("raw_filtered_cell_columns", ncol(count_matrix), 1464)
add_check("raw_gene_rows", nrow(count_matrix), 24153)
for (score_name in c(names(modules), "model30_rank_score")) {
  add_check(
    paste0("raw_matrix_score_", score_name),
    max(abs(recomputed_scores[[score_name]] - stored_scores[[score_name]])),
    0,
    tolerance = 1e-14
  )
}

eligible <- sort(evaluability$patient[tolower(as.character(evaluability$primary_evaluable)) == "true"])
patient_delta <- function(score_name) {
  values <- numeric(length(eligible))
  names(values) <- eligible
  for (patient in eligible) {
    frame <- recomputed_scores[recomputed_scores$patient == patient & recomputed_scores$n_cells >= 10, ]
    proc <- frame[[score_name]][frame$author_cluster == "ProC"]
    other <- frame[[score_name]][frame$author_cluster != "ProC"]
    values[patient] <- proc - median(other)
  }
  values
}
exact_signflip <- function(values) {
  signs <- expand.grid(rep(list(c(-1, 1)), length(values)))
  permuted <- rowMeans(sweep(as.matrix(signs), 2, values, `*`))
  mean(permuted >= mean(values) - 1e-15)
}

primary_scores <- c("core12_score", "p7_top30_score")
recomputed_p <- vapply(primary_scores, function(score_name) exact_signflip(patient_delta(score_name)), numeric(1))
recomputed_q <- p.adjust(recomputed_p, method = "BH")
for (score_name in primary_scores) {
  row <- stored_primary[stored_primary$score == score_name, ]
  add_check(paste0("primary_mean_delta_", score_name), mean(patient_delta(score_name)), row$mean_patient_delta, tolerance = 1e-14)
  add_check(paste0("primary_signflip_p_", score_name), recomputed_p[score_name], row$exact_one_sided_signflip_p, tolerance = 1e-14)
  add_check(paste0("primary_bh_q_", score_name), recomputed_q[score_name], row$bh_q_two_targets, tolerance = 1e-14)
}
for (score_name in c("overlapfree_e2f_score", "overlapfree_g2m_score")) {
  row <- stored_cycle[stored_cycle$score == score_name, ]
  add_check(paste0("cycle_mean_delta_", score_name), mean(patient_delta(score_name)), row$mean_patient_delta, tolerance = 1e-14)
}

mean_count <- rowMeans(count_matrix)
detection_fraction <- rowMeans(count_matrix > 0)
mean_bin <- pmin(as.integer(rank(mean_count, ties.method = "average") / length(genes) * 10), 9)
detection_bin <- pmin(as.integer(rank(detection_fraction, ties.method = "average") / length(genes) * 10), 9)
names(mean_bin) <- genes
names(detection_bin) <- genes
add_check(
  "matched_membership_exact_mean_bins",
  all(mean_bin[membership$target_gene] == membership$mean_bin & mean_bin[membership$matched_gene] == membership$mean_bin),
  TRUE
)
add_check(
  "matched_membership_exact_detection_bins",
  all(detection_bin[membership$target_gene] == membership$detection_bin & detection_bin[membership$matched_gene] == membership$detection_bin),
  TRUE
)
all_frozen <- unique(c(unlist(modules), effective_weights$gene_symbol))
add_check("matched_membership_excludes_frozen_genes", !any(membership$matched_gene %in% all_frozen), TRUE)
within_set_unique <- vapply(split(membership$matched_gene, interaction(membership$target_set, membership$null_id, drop = TRUE)), function(x) length(unique(x)) == length(x), logical(1))
add_check("matched_membership_within_set_unique", all(within_set_unique), TRUE)

recomputed_null_rows <- list()
for (target_set in unique(membership$target_set)) {
  target_membership <- membership[membership$target_set == target_set, ]
  sets <- split(target_membership$matched_gene, target_membership$null_id)
  null_scores <- vapply(sets, function(module_genes) {
    colMeans(centered_ranks[module_genes, , drop = FALSE])
  }, numeric(ncol(centered_ranks)))
  mean_deltas <- numeric(length(sets))
  for (null_index in seq_along(sets)) {
    patient_values <- numeric(length(eligible))
    for (patient_index in seq_along(eligible)) {
      patient <- eligible[patient_index]
      rows <- which(stored_scores$patient == patient & stored_scores$n_cells >= 10)
      proc_row <- rows[stored_scores$author_cluster[rows] == "ProC"]
      other_rows <- setdiff(rows, proc_row)
      patient_values[patient_index] <- null_scores[proc_row, null_index] - median(null_scores[other_rows, null_index])
    }
    mean_deltas[null_index] <- mean(patient_values)
  }
  recomputed_null_rows[[target_set]] <- data.frame(
    target_set = target_set,
    null_id = as.integer(names(sets)),
    mean_patient_localization_delta = mean_deltas,
    stringsAsFactors = FALSE
  )
}
recomputed_null <- do.call(rbind, recomputed_null_rows)
recomputed_null <- recomputed_null[order(recomputed_null$target_set, recomputed_null$null_id), ]
stored_null_sorted <- stored_null[order(stored_null$target_set, stored_null$null_id), ]
add_check(
  "all_2000_null_localization_values",
  max(abs(recomputed_null$mean_patient_localization_delta - stored_null_sorted$mean_patient_localization_delta)),
  0,
  tolerance = 1e-14
)

verification <- do.call(rbind, checks)
write.table(
  verification,
  file.path(out, "wave32_state_mapping_independent_verification.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
if (!all(verification$pass)) {
  stop(paste("Wave32 verification failed:", paste(verification$check[!verification$pass], collapse = ", ")))
}
cat(sprintf("WAVE32_STATE_MAPPING_INDEPENDENT_VERIFICATION_PASS checks=%d\n", nrow(verification)))
