#!/usr/bin/env Rscript

script_arg <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])
root <- normalizePath(file.path(dirname(script_arg), "..", ".."))
res <- file.path(root, "results", "wave31_transportability")

paired <- read.delim(file.path(res, "wave31_paired_external_scores.tsv"), check.names = FALSE)
metrics <- read.delim(file.path(res, "wave31_transport_metrics.tsv"), check.names = FALSE)
diffs <- read.delim(file.path(res, "wave31_paired_metric_differences.tsv"), check.names = FALSE)
concord <- read.delim(file.path(res, "wave31_rank_concordance.tsv"), check.names = FALSE)
boot <- read.delim(gzfile(file.path(res, "wave31_paired_bootstrap_distribution.tsv.gz")), check.names = FALSE)

manual_auc <- function(y, score) {
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  (sum(rank(score, ties.method = "average")[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

manual_auprc <- function(y, score) {
  ord <- order(score, decreasing = TRUE, method = "radix")
  sorted_y <- y[ord]
  precision <- cumsum(sorted_y) / seq_along(sorted_y)
  mean(precision[sorted_y == 1])
}

lookup_metric <- function(score_name, metric_name) {
  metrics$estimate[metrics$score == score_name & metrics$metric == metric_name]
}

lookup_concord <- function(measure_name) concord$estimate[concord$measure == measure_name]

y <- paired$outcome_G3
trans <- paired$calibrated_probability_G3
rank_score <- paired$single_sample_rank_score

checks <- data.frame(check = character(), observed = character(), expected = character(), pass = logical())
add <- function(check, observed, expected, pass) {
  checks <<- rbind(checks, data.frame(check = check, observed = as.character(observed), expected = as.character(expected), pass = isTRUE(pass)))
}

add("paired_rows", nrow(paired), 47, nrow(paired) == 47)
add("unique_ids", length(unique(paired$sample_id)), 47, length(unique(paired$sample_id)) == 47)
add("grade_counts", paste(sum(y == 0), sum(y == 1), sep = "/"), "29/18", sum(y == 0) == 29 && sum(y == 1) == 18)
grade_match <- tolower(as.character(paired$grade_match)) == "true"
add("grade_match", sum(grade_match), 47, all(grade_match))
add("manual_transductive_auc", manual_auc(y, trans), lookup_metric("transductive_probability", "AUROC"), abs(manual_auc(y, trans) - lookup_metric("transductive_probability", "AUROC")) < 1e-12)
add("manual_rank_auc", manual_auc(y, rank_score), lookup_metric("within_sample_rank_score", "AUROC"), abs(manual_auc(y, rank_score) - lookup_metric("within_sample_rank_score", "AUROC")) < 1e-12)
add("manual_transductive_auprc", manual_auprc(y, trans), lookup_metric("transductive_probability", "AUPRC"), abs(manual_auprc(y, trans) - lookup_metric("transductive_probability", "AUPRC")) < 1e-12)
add("manual_rank_auprc", manual_auprc(y, rank_score), lookup_metric("within_sample_rank_score", "AUPRC"), abs(manual_auprc(y, rank_score) - lookup_metric("within_sample_rank_score", "AUPRC")) < 1e-12)
add("paired_auc_difference", manual_auc(y, rank_score) - manual_auc(y, trans), diffs$paired_difference[diffs$metric == "AUROC"], abs((manual_auc(y, rank_score) - manual_auc(y, trans)) - diffs$paired_difference[diffs$metric == "AUROC"]) < 1e-12)
add("paired_auprc_difference", manual_auprc(y, rank_score) - manual_auprc(y, trans), diffs$paired_difference[diffs$metric == "AUPRC"], abs((manual_auprc(y, rank_score) - manual_auprc(y, trans)) - diffs$paired_difference[diffs$metric == "AUPRC"]) < 1e-12)
add("spearman", cor(trans, rank_score, method = "spearman"), lookup_concord("Spearman rho"), abs(cor(trans, rank_score, method = "spearman") - lookup_concord("Spearman rho")) < 1e-12)
add("kendall", cor(trans, rank_score, method = "kendall"), lookup_concord("Kendall tau-b"), abs(cor(trans, rank_score, method = "kendall") - lookup_concord("Kendall tau-b")) < 1e-12)
add("median_absolute_rank_shift", median(paired$absolute_rank_shift), lookup_concord("Median absolute patient-rank shift"), median(paired$absolute_rank_shift) == lookup_concord("Median absolute patient-rank shift"))
add("maximum_absolute_rank_shift", max(paired$absolute_rank_shift), lookup_concord("Maximum absolute patient-rank shift"), max(paired$absolute_rank_shift) == lookup_concord("Maximum absolute patient-rank shift"))
rank_shift_ge10 <- tolower(as.character(paired$absolute_rank_shift_ge10)) == "true"
add("rank_shift_ge10_count", sum(rank_shift_ge10), 3, sum(rank_shift_ge10) == 3)
add("bootstrap_rows", nrow(boot), 10000, nrow(boot) == 10000)
add("bootstrap_finite", all(is.finite(as.matrix(boot[, setdiff(names(boot), "iteration")]))), TRUE, all(is.finite(as.matrix(boot[, setdiff(names(boot), "iteration")]))) )

write.table(checks, file.path(res, "wave31_transport_independent_replay_audit.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
if (!all(checks$pass)) stop("Wave31 transport independent verification failed")
writeLines("VERIFIED_COMPLETE_PAIRED_TRANSPORTABILITY_AUDIT", file.path(res, "wave31_transport_verified_status.txt"))
cat("VERIFIED_COMPLETE_PAIRED_TRANSPORTABILITY_AUDIT\n")
cat(sprintf("%d/%d checks passed\n", sum(checks$pass), nrow(checks)))
