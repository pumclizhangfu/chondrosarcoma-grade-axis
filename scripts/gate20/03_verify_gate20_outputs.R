#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(digest); library(jsonlite)})
options(stringsAsFactors = FALSE, scipen = 999)

root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root, "results", "gate20")
audit_rows <- list(); k <- 1L
add_audit <- function(check, pass, observed, expected) {
  audit_rows[[k]] <<- data.frame(check = check, pass = isTRUE(pass),
                                 observed = as.character(observed), expected = as.character(expected))
  k <<- k + 1L
}

score_file <- file.path(res_dir, "gate20_label_blind_sample_scores.tsv")
integrity <- read_json(file.path(res_dir, "gate20_label_blind_integrity.json"), simplifyVector = TRUE)
scores <- read.delim(score_file, check.names = FALSE)
add_audit("label_blind_row_count", nrow(scores) == 103L, nrow(scores), 103L)
forbidden <- intersect(names(scores), c("grade", "outcome", "center", "grade_binary", "grade_canonical"))
add_audit("label_blind_has_no_outcome_fields", length(forbidden) == 0L,
          paste(forbidden, collapse = ";"), "none")
score_sha <- digest(score_file, algo = "sha256", file = TRUE)
add_audit("label_blind_hash_replay", identical(score_sha, integrity$score_file_sha256),
          score_sha, integrity$score_file_sha256)

ext_expr_file <- file.path(root, "results", "gate17", "gate17_external_full_gene_log2cpm.tsv.gz")
model_file <- file.path(root, "results", "gate5_final_model_freeze", "gate5_frozen_pca5_ridge_gene_parameters.tsv")
x <- read.delim(gzfile(ext_expr_file), check.names = FALSE)
rownames(x) <- x[[1]]
sample_id <- names(x)[2]
values <- as.numeric(x[[2]])
names(values) <- rownames(x)
model <- read.delim(model_file, check.names = FALSE)
weights <- setNames(model$standardized_logit_coefficient, model$gene_symbol)
r <- rank(values, ties.method = "average")
centered <- (r - 0.5) / length(r) - 0.5
recomputed_rank_score <- sum(weights * centered[names(weights)]) / sum(abs(weights))
stored_rank_score <- scores$single_sample_rank_score[scores$sample_id == sample_id]
rank_score_diff <- abs(recomputed_rank_score - stored_rank_score)
add_audit("independent_external_rank_score_replay", rank_score_diff < 1e-12,
          format(rank_score_diff, scientific = TRUE), "<1e-12")

overlap <- read.delim(file.path(res_dir, "gate20_overlap_gene_set_audit.tsv"), check.names = FALSE)
add_audit("overlap_free_sets_have_zero_forbidden_overlap",
          all(overlap$forbidden_overlap_remaining == 0L),
          max(overlap$forbidden_overlap_remaining), 0L)
expected_excluded <- c(5L, 6L, 7L, 9L)
observed_excluded <- unique(overlap$excluded_count[overlap$specification != "original"])
add_audit("locked_overlap_counts", setequal(observed_excluded, expected_excluded),
          paste(sort(observed_excluded), collapse = ","), paste(expected_excluded, collapse = ","))

gate18 <- read.delim(file.path(root, "results", "gate18", "gate18_sample_scores.tsv"), check.names = FALSE)
replay <- merge(scores, gate18[, c("sample_id", "core12_score", "composite_cell_cycle", "residual_core12")],
                by = "sample_id", suffixes = c("_g20", "_g18"))
replay_diff <- max(abs(c(replay$core12_score_g20 - replay$core12_score_g18,
                         replay$original_cell_cycle - replay$composite_cell_cycle,
                         replay$original_residual_core12 - replay$residual_core12)))
add_audit("gate18_original_score_replay", replay_diff < 1e-10,
          format(replay_diff, scientific = TRUE), "<1e-10")

evaluated <- read.delim(file.path(res_dir, "gate20_evaluated_rank_scores.tsv"), check.names = FALSE)
external <- evaluated[evaluated$cohort == "GSE299759", ]
y <- as.integer(external$grade == "G3")
n1 <- sum(y == 1); n0 <- sum(y == 0)
auc <- (sum(rank(external$single_sample_rank_score, ties.method = "average")[y == 1]) -
          n1 * (n1 + 1) / 2) / (n1 * n0)
metrics <- read.delim(file.path(res_dir, "gate20_single_sample_rank_metrics.tsv"), check.names = FALSE)
stored_auc <- metrics$estimate[metrics$cohort == "GSE299759" & metrics$metric == "AUROC"]
add_audit("external_AUROC_independent_replay", abs(auc - stored_auc) < 1e-14,
          sprintf("%.15f", auc), sprintf("%.15f", stored_auc))

attenuation <- read.delim(file.path(res_dir, "gate20_overlapfree_attenuation_summary.tsv"), check.names = FALSE)
overlap_free <- attenuation[attenuation$specification %in% c("leave_core12_out", "leave_model30_out"), ]
add_audit("four_overlap_free_attenuations_ge_50pct",
          nrow(overlap_free) == 4L && all(overlap_free$relative_attenuation >= .50),
          paste(sprintf("%.4f", overlap_free$relative_attenuation), collapse = ","), "all >=0.50")

availability <- read.delim(file.path(res_dir, "gate20_molecular_covariate_availability.tsv"), check.names = FALSE)
external_ne <- availability$cohort == "GSE299759" & grepl("NOT_EVALUABLE", availability$status)
add_audit("external_IDH_gwLOH_not_fabricated", sum(external_ne) == 2L,
          paste(availability$status[availability$cohort == "GSE299759"], collapse = ";"),
          "two NOT_EVALUABLE records")

id_audit <- read.delim(file.path(res_dir, "gate20_cohort_identifier_intersection_audit.tsv"), check.names = FALSE)
exact_rows <- id_audit$comparison %in% c("exact_sample_id", "exact_patient_token")
add_audit("cohort_exact_identifier_intersections_zero",
          all(id_audit$exact_intersection_count[exact_rows] == 0L),
          paste(id_audit$exact_intersection_count[exact_rows], collapse = ","), "0,0")

manifest <- read.delim(file.path(res_dir, "gate20_figure_provenance_manifest.tsv"), check.names = FALSE)
figure_paths <- file.path(root, manifest$file)
figure_ok <- nrow(manifest) == 4L && all(file.exists(figure_paths)) && all(file.info(figure_paths)$size > 1000)
add_audit("published_contract_figures_exist", figure_ok,
          paste(basename(figure_paths), collapse = ";"), "four nonempty PNG/PDF files")

status <- trimws(readLines(file.path(res_dir, "gate20_status.txt"), warn = FALSE)[1])
add_audit("gate_status_matches_frozen_rule",
          identical(status, "COMPLETE_OVERLAP_ROBUST_PROLIFERATION_DOMINANT"),
          status, "COMPLETE_OVERLAP_ROBUST_PROLIFERATION_DOMINANT")

audit <- do.call(rbind, audit_rows)
write.table(audit, file.path(res_dir, "gate20_independent_replay_audit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
if (!all(audit$pass)) {
  writeLines("FAILED_INDEPENDENT_REPLAY", file.path(res_dir, "gate20_verified_status.txt"))
  print(audit[!audit$pass, ])
  quit(status = 1)
}
writeLines("VERIFIED_COMPLETE_OVERLAP_ROBUST_PROLIFERATION_DOMINANT",
           file.path(res_dir, "gate20_verified_status.txt"))
cat("VERIFIED", nrow(audit), "OF", nrow(audit), "CHECKS\n")
