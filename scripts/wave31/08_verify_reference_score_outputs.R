#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
if (length(script_arg) != 1L) stop("Cannot resolve script path")
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)
out <- file.path(root, "results", "wave31_reference_cartilage")

read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
}

cells <- read_tsv(gzfile(file.path(out, "wave31_gse267139_cell_scores.tsv.gz")))
sample_scores <- read_tsv(file.path(out, "wave31_gse267139_sample_score_summary.tsv"))
correlations <- read_tsv(file.path(out, "wave31_gse267139_score_correlations.tsv"))
nulls <- read_tsv(gzfile(file.path(out, "wave31_gse267139_matched_null_summaries.tsv.gz")))
null_adjudication <- read_tsv(file.path(out, "wave31_gse267139_matched_null_adjudication.tsv"))
adult_gate <- read_tsv(file.path(out, "wave31_gse255460_count_version_sensitivity_gate.tsv"))
observability <- read_tsv(file.path(out, "wave31_gse267139_module_observability_by_sample.tsv"))

score_columns <- c(
  "core12_score", "p7_top30_score", "overlapfree_e2f_score",
  "overlapfree_g2m_score", "cartilage_context_score", "model30_rank_score"
)

checks <- list()
add_check <- function(check, observed, expected, tolerance = 0) {
  if (is.numeric(observed) && is.numeric(expected)) {
    passed <- length(observed) == length(expected) && all(is.na(observed) == is.na(expected)) &&
      all(abs(observed[!is.na(observed)] - expected[!is.na(expected)]) <= tolerance)
    observed_text <- paste(format(observed, digits = 16), collapse = ";")
    expected_text <- paste(format(expected, digits = 16), collapse = ";")
  } else {
    passed <- identical(as.character(observed), as.character(expected))
    observed_text <- paste(observed, collapse = ";")
    expected_text <- paste(expected, collapse = ";")
  }
  checks[[length(checks) + 1L]] <<- data.frame(
    check = check,
    observed = observed_text,
    expected = expected_text,
    tolerance = tolerance,
    pass = passed,
    stringsAsFactors = FALSE
  )
}

add_check("developmental_cell_rows", nrow(cells), 108539)
add_check("developmental_sample_count", length(unique(cells$sample_accession)), 25)
add_check("developmental_null_rows", nrow(nulls), 50000)
add_check("developmental_null_groups", nrow(unique(nulls[c("sample_accession", "target_set")])), 50)
adult_pass <- tolower(adult_gate$all_gates_pass) == "true"
add_check("adult_sensitivity_all_scores_pass", all(adult_pass), FALSE)
add_check(
  "adult_cartilage_context_only_full_pass",
  paste(adult_gate$score[adult_pass], collapse = ";"),
  "cartilage_context_score"
)

split_cells <- split(cells, cells$sample_accession)
for (score in score_columns) {
  recomputed <- vapply(split_cells, function(frame) median(frame[[score]]), numeric(1))
  stored <- sample_scores[[score]][match(names(recomputed), sample_scores$sample_accession)]
  add_check(paste0("sample_medians_", score), max(abs(recomputed - stored)), 0, tolerance = 1e-14)
}

for (row_index in seq_len(nrow(correlations))) {
  row <- correlations[row_index, ]
  if (row$scope == "all_25_samples") {
    frame <- sample_scores
  } else if (row$scope == "hpsc_23_preparations") {
    frame <- sample_scores[sample_scores$source_class == "hPSC_derived", ]
  } else {
    stop("Unexpected correlation scope")
  }
  recomputed <- suppressWarnings(cor(frame[[row$score_x]], frame[[row$score_y]], method = row$method))
  add_check(
    paste0("correlation_", row_index, "_", row$scope, "_", row$score_x, "_", row$score_y, "_", row$method),
    recomputed,
    row$estimate,
    tolerance = 1e-12
  )
}

target_lookup <- c(Core12 = "core12_score", P7_top30 = "p7_top30_score")
for (row_index in seq_len(nrow(null_adjudication))) {
  row <- null_adjudication[row_index, ]
  frame <- nulls[nulls$sample_accession == row$sample_accession & nulls$target_set == row$target_set, ]
  observed <- sample_scores[
    sample_scores$sample_accession == row$sample_accession,
    unname(target_lookup[row$target_set])
  ]
  equality_tolerance <- 1e-14
  less <- sum(frame$null_median_score < observed - equality_tolerance)
  equal <- sum(abs(frame$null_median_score - observed) <= equality_tolerance)
  greater <- sum(frame$null_median_score > observed + equality_tolerance)
  percentile_low <- less / nrow(frame)
  percentile_high <- (less + equal) / nrow(frame)
  upper_tail_low <- (1 + greater) / (nrow(frame) + 1)
  upper_tail_high <- (1 + greater + equal) / (nrow(frame) + 1)
  add_check(
    paste0("null_percentile_", row_index),
    row$midrank_null_percentile >= percentile_low - 1e-14 &&
      row$midrank_null_percentile <= percentile_high + 1e-14,
    TRUE
  )
  add_check(
    paste0("null_upper_tail_", row_index),
    row$empirical_upper_tail_probability >= upper_tail_low - 1e-14 &&
      row$empirical_upper_tail_probability <= upper_tail_high + 1e-14,
    TRUE
  )
}

core_hpsc <- observability[
  observability$source_class == "hPSC_derived" & observability$module == "Core12",
]
add_check("core12_hpsc_observability_rows", nrow(core_hpsc), 23)
add_check(
  "core12_hpsc_samples_with_zero_median_detected_members",
  sum(core_hpsc$median_module_genes_detected_per_cell == 0),
  23
)
add_check("hpsc_preparations", sum(sample_scores$source_class == "hPSC_derived"), 23)
add_check("fetal_compartments", sum(sample_scores$source_class == "fetal_E59"), 2)

verification <- do.call(rbind, checks)
write.table(
  verification,
  file.path(out, "wave31_reference_score_independent_verification.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
if (!all(verification$pass)) {
  failed <- verification$check[!verification$pass]
  stop(paste("Independent verification failed:", paste(failed, collapse = ", ")))
}
cat(sprintf("WAVE31_REFERENCE_SCORE_INDEPENDENT_VERIFICATION_PASS checks=%d\n", nrow(verification)))
