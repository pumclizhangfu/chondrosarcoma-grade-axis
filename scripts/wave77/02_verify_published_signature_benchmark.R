#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(digest); library(jsonlite)})
options(stringsAsFactors = FALSE, scipen = 999)

root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root, "results", "wave77_published_signature_benchmark")
required <- file.path(res_dir, c(
  "wave77_input_fingerprints.tsv", "wave77_signature_coverage.tsv",
  "wave77_patient_signature_scores.tsv", "wave77_binary_signature_metrics.tsv",
  "wave77_binary_AUROC_bootstrap_wide.tsv.gz", "wave77_paired_AUROC_differences.tsv",
  "wave77_paired_AUROC_bootstrap_long.tsv.gz", "wave77_signature_spearman_correlations.tsv",
  "wave77_gene_set_overlap_matrix.tsv", "wave77_GSE303334_ordinal_metrics.tsv",
  "wave77_GSE303334_ordinal_bootstrap.tsv.gz", "wave77_Core12_residual_grade_models.tsv",
  "wave77_Core12_residual_bootstrap.tsv.gz", "wave77_decision_gate.json", "wave77_status.txt"
))
stopifnot(all(file.exists(required)), all(file.info(required)$size > 0))

coverage <- read.delim(file.path(res_dir, "wave77_signature_coverage.tsv"), check.names = FALSE)
scores <- read.delim(file.path(res_dir, "wave77_patient_signature_scores.tsv"), check.names = FALSE)
binary <- read.delim(file.path(res_dir, "wave77_binary_signature_metrics.tsv"), check.names = FALSE)
paired <- read.delim(file.path(res_dir, "wave77_paired_AUROC_differences.tsv"), check.names = FALSE)
ordinal <- read.delim(file.path(res_dir, "wave77_GSE303334_ordinal_metrics.tsv"), check.names = FALSE)
residual <- read.delim(file.path(res_dir, "wave77_Core12_residual_grade_models.tsv"), check.names = FALSE)
decision <- fromJSON(file.path(res_dir, "wave77_decision_gate.json"))

checks <- data.frame(
  check = c("coverage_rows", "coverage_all_pass", "score_rows", "development_rows",
            "external_rows", "third_rows", "binary_metric_rows", "paired_rows",
            "ordinal_rows", "residual_rows", "decision_status", "no_provisional_marker"),
  observed = c(nrow(coverage), all(coverage$gate_pass), nrow(scores),
               sum(scores$cohort == "E-MTAB-7264"), sum(scores$cohort == "GSE299759"),
               sum(scores$cohort == "GSE303334"), nrow(binary), nrow(paired),
               nrow(ordinal), nrow(residual), decision$status,
               !any(grepl("provisional", unlist(decision), ignore.case = TRUE))),
  expected = c(24L, TRUE, 125L, 56L, 47L, 22L, 20L, 48L, 9L, 12L,
               "WAVE77_COMPLETE_POST_EXTERNAL_BENCHMARK", TRUE)
)
checks$status <- ifelse(as.character(checks$observed) == as.character(checks$expected), "PASS", "FAIL")
write.table(checks, file.path(res_dir, "wave77_verification.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
stopifnot(all(checks$status == "PASS"))

cat("WAVE77_VERIFIED\n")
