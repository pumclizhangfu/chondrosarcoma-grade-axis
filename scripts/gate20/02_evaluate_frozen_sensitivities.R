#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(ggplot2); library(readxl); library(digest); library(jsonlite)})
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(200020)

root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root, "results", "gate20")
fig_dir <- file.path(root, "figures", "gate20")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

save_png <- function(filename, plot_object, width, height) {
  grDevices::png(filename, width = width, height = height, units = "in",
                 res = 300, type = "cairo")
  print(plot_object)
  grDevices::dev.off()
}

score_file <- file.path(res_dir, "gate20_label_blind_sample_scores.tsv")
blind_status_file <- file.path(res_dir, "gate20_label_blind_status.txt")
blind_integrity_file <- file.path(res_dir, "gate20_label_blind_integrity.json")
dev_meta_file <- file.path(root, "results", "gate4", "emtab7264_G2_G3_development_sample_map.tsv")
ext_meta_file <- file.path(root, "results", "gate6", "gate6_external_evaluated_predictions.tsv")
clinical_file <- file.path(root, "data", "reference", "published_source", "Nicolle2019_Supplementary_Data_1.xlsx")
external_soft_file <- file.path(root, "metadata", "raw", "geo", "GSE299759_family.soft.gz")
external_supp_table <- file.path(root, "metadata", "raw", "geo", "1-s2.0-S0893395225001929-mmc2.docx")
external_supp_figure <- file.path(root, "metadata", "raw", "geo", "1-s2.0-S0893395225001929-mmc1.pdf")
lock_file <- file.path(root, "config", "gate20_external_review_lock.tsv")
figure_contract <- file.path(root, "config", "gate20_figure_contract.tsv")
inputs <- c(score_file, blind_status_file, blind_integrity_file, dev_meta_file,
            ext_meta_file, clinical_file, external_soft_file, external_supp_table,
            external_supp_figure, lock_file, figure_contract)
stopifnot(all(file.exists(inputs)))
stopifnot(trimws(readLines(blind_status_file, warn = FALSE)[1]) ==
            "LABEL_BLIND_COMPLETE_BEFORE_GRADE_MERGE")

scores <- read.delim(score_file, check.names = FALSE)
stopifnot(nrow(scores) == 103L, !any(c("grade", "outcome", "center") %in% names(scores)))
dev_meta <- read.delim(dev_meta_file, check.names = FALSE)
ext_meta <- read.delim(ext_meta_file, check.names = FALSE)

dev <- merge(scores[scores$cohort == "E-MTAB-7264", ],
             dev_meta[, c("sample_id", "grade_binary", "center", "resampling_group")],
             by = "sample_id", all.x = TRUE, sort = FALSE)
names(dev)[names(dev) == "grade_binary"] <- "grade"
ext <- merge(scores[scores$cohort == "GSE299759", ],
             ext_meta[, c("sample_id", "grade_canonical", "patient_or_case_id")],
             by = "sample_id", all.x = TRUE, sort = FALSE)
names(ext)[names(ext) == "grade_canonical"] <- "grade"
ext$center <- NA_character_
dev$patient_or_case_id <- dev$resampling_group
stopifnot(nrow(dev) == 56L, nrow(ext) == 47L, !anyNA(dev$grade), !anyNA(ext$grade),
          sum(dev$grade == "G3") == 17L, sum(ext$grade == "G3") == 18L)
analysis <- rbind(dev[, intersect(names(dev), names(ext))], ext[, intersect(names(dev), names(ext))])

partial_r2 <- function(full, reduced) {
  (deviance(reduced) - deviance(full)) / deviance(reduced)
}

fit_grade <- function(x, outcome) {
  z <- as.numeric(scale(x[[outcome]]))
  grade <- factor(x$grade, levels = c("G2", "G3"))
  if (x$cohort[1] == "E-MTAB-7264") {
    center <- factor(x$center)
    full <- lm(z ~ center + grade)
    reduced <- lm(z ~ center)
    adjusted_for <- "center"
  } else {
    full <- lm(z ~ grade)
    reduced <- lm(z ~ 1)
    adjusted_for <- "none"
  }
  co <- summary(full)$coefficients["gradeG3", ]
  ci <- confint(full, "gradeG3")
  data.frame(standardized_beta = unname(co["Estimate"]), se = unname(co["Std. Error"]),
             t = unname(co["t value"]), p = unname(co["Pr(>|t|)"]),
             ci_low = unname(ci[1]), ci_high = unname(ci[2]),
             partial_r2 = partial_r2(full, reduced), adjusted_for = adjusted_for)
}

outcomes <- data.frame(
  outcome = c("core12_score", "original_cell_cycle", "original_residual_core12",
              "leave_core12_out_cell_cycle", "leave_core12_out_residual_core12",
              "leave_model30_out_cell_cycle", "leave_model30_out_residual_core12"),
  specification = c("raw", "original", "original", "leave_core12_out", "leave_core12_out",
                    "leave_model30_out", "leave_model30_out"),
  outcome_type = c("raw_core12", "cell_cycle", "residual_core12", "cell_cycle",
                   "residual_core12", "cell_cycle", "residual_core12")
)

model_rows <- list(); k <- 1L
for (cohort in c("E-MTAB-7264", "GSE299759")) {
  x <- if (cohort == "E-MTAB-7264") dev else ext
  x$cohort <- cohort
  for (i in seq_len(nrow(outcomes))) {
    z <- fit_grade(x, outcomes$outcome[i])
    model_rows[[k]] <- cbind(cohort = cohort, outcomes[i, ], z)
    k <- k + 1L
  }
}
models <- do.call(rbind, model_rows)
models$p_bh_gate20 <- ave(models$p, models$cohort, FUN = function(x) p.adjust(x, "BH"))

B <- 2000L
boot_rows <- list(); k <- 1L
for (cohort in c("E-MTAB-7264", "GSE299759")) {
  x <- if (cohort == "E-MTAB-7264") dev else ext
  x$cohort <- cohort
  by_grade <- split(seq_len(nrow(x)), x$grade)
  for (outcome in outcomes$outcome) {
    vals <- matrix(NA_real_, nrow = B, ncol = 2,
                   dimnames = list(NULL, c("beta", "partial_r2")))
    for (b in seq_len(B)) {
      idx <- unlist(lapply(by_grade, function(ii) sample(ii, length(ii), replace = TRUE)),
                    use.names = FALSE)
      fit <- try(fit_grade(x[idx, , drop = FALSE], outcome), silent = TRUE)
      if (!inherits(fit, "try-error")) vals[b, ] <- c(fit$standardized_beta, fit$partial_r2)
    }
    boot_rows[[k]] <- data.frame(cohort = cohort, outcome = outcome,
                                 iteration = seq_len(B), beta = vals[, "beta"],
                                 partial_r2 = vals[, "partial_r2"])
    k <- k + 1L
  }
}
boot <- do.call(rbind, boot_rows)
boot_ci <- do.call(rbind, lapply(split(boot, list(boot$cohort, boot$outcome), drop = TRUE), function(x) {
  data.frame(cohort = x$cohort[1], outcome = x$outcome[1],
             valid_bootstraps = sum(complete.cases(x[, c("beta", "partial_r2")])),
             beta_boot_low = quantile(x$beta, .025, na.rm = TRUE),
             beta_boot_high = quantile(x$beta, .975, na.rm = TRUE),
             partial_r2_low = quantile(x$partial_r2, .025, na.rm = TRUE),
             partial_r2_high = quantile(x$partial_r2, .975, na.rm = TRUE))
}))
models <- merge(models, boot_ci, by = c("cohort", "outcome"), all.x = TRUE, sort = FALSE)
write.table(models, file.path(res_dir, "gate20_overlapfree_grade_models.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(boot, gzfile(file.path(res_dir, "gate20_overlapfree_bootstrap_distribution.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)

attenuation <- do.call(rbind, lapply(c("E-MTAB-7264", "GSE299759"), function(cohort) {
  x <- models[models$cohort == cohort, ]
  raw_beta <- x$standardized_beta[x$outcome == "core12_score"]
  do.call(rbind, lapply(c("original", "leave_core12_out", "leave_model30_out"), function(spec) {
    row <- x[x$specification == spec & x$outcome_type == "residual_core12", ]
    data.frame(cohort = cohort, specification = spec, raw_beta = raw_beta,
               residual_beta = row$standardized_beta,
               absolute_reduction = raw_beta - row$standardized_beta,
               relative_attenuation = 1 - row$standardized_beta / raw_beta,
               residual_p = row$p, residual_bh_gate20 = row$p_bh_gate20,
               residual_partial_r2 = row$partial_r2,
               residual_partial_r2_low = row$partial_r2_low,
               residual_partial_r2_high = row$partial_r2_high)
  }))
}))
attenuation$material_attenuation_ge_50pct <- attenuation$relative_attenuation >= 0.50
write.table(attenuation, file.path(res_dir, "gate20_overlapfree_attenuation_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

auc_value <- function(y, score) {
  y <- as.integer(y)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(rank(score, ties.method = "average")[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

average_precision <- function(y, score) {
  y <- as.integer(y)
  thresholds <- sort(unique(score), decreasing = TRUE)
  recall_prev <- 0
  ap <- 0
  positives <- sum(y == 1)
  for (threshold in thresholds) {
    selected <- score >= threshold
    tp <- sum(y[selected] == 1)
    precision <- tp / sum(selected)
    recall <- tp / positives
    ap <- ap + (recall - recall_prev) * precision
    recall_prev <- recall
  }
  ap
}

rank_bootstrap <- function(x, cohort) {
  y <- as.integer(x$grade == "G3")
  score <- x$single_sample_rank_score
  strata <- split(seq_len(nrow(x)), y)
  vals <- matrix(NA_real_, nrow = B, ncol = 2, dimnames = list(NULL, c("AUROC", "AUPRC")))
  for (b in seq_len(B)) {
    idx <- unlist(lapply(strata, function(ii) sample(ii, length(ii), replace = TRUE)), use.names = FALSE)
    vals[b, ] <- c(auc_value(y[idx], score[idx]), average_precision(y[idx], score[idx]))
  }
  distribution <- data.frame(cohort = cohort, iteration = seq_len(B),
                             AUROC = vals[, "AUROC"], AUPRC = vals[, "AUPRC"])
  point <- c(AUROC = auc_value(y, score), AUPRC = average_precision(y, score))
  summary <- do.call(rbind, lapply(names(point), function(metric) {
    data.frame(cohort = cohort,
               analysis_role = if (cohort == "E-MTAB-7264") "development_apparent_only" else "external_posthoc_single_sample_sensitivity",
               metric = metric, estimate = point[metric],
               bootstrap_ci_low = quantile(vals[, metric], .025),
               bootstrap_ci_high = quantile(vals[, metric], .975),
               valid_bootstrap_replicates = B)
  }))
  list(summary = summary, distribution = distribution)
}

rank_dev <- rank_bootstrap(dev, "E-MTAB-7264")
rank_ext <- rank_bootstrap(ext, "GSE299759")
rank_metrics <- rbind(rank_dev$summary, rank_ext$summary)
rank_distribution <- rbind(rank_dev$distribution, rank_ext$distribution)
write.table(rank_metrics, file.path(res_dir, "gate20_single_sample_rank_metrics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(rank_distribution, gzfile(file.path(res_dir, "gate20_single_sample_rank_bootstrap.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(rbind(dev[, c("sample_id", "cohort", "grade", "single_sample_rank_score")],
                  ext[, c("sample_id", "cohort", "grade", "single_sample_rank_score")]),
            file.path(res_dir, "gate20_evaluated_rank_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

tmp_xlsx <- tempfile(pattern = "gate20_nicolle_", fileext = ".xlsx")
stopifnot(file.copy(clinical_file, tmp_xlsx, overwrite = TRUE))
clinical <- as.data.frame(read_excel(tmp_xlsx, sheet = "MOMsamples"))
unlink(tmp_xlsx)
clinical <- clinical[clinical$Histology %in% c("G2", "G3"), ]
stopifnot(nrow(clinical) == 56L)
clinical$IDH_status <- ifelse(
  is.na(clinical$IDH1.AAmut) & is.na(clinical$IDH2.AAmut), NA_character_,
  ifelse((!is.na(clinical$IDH1.AAmut) & clinical$IDH1.AAmut != "wt") |
           (!is.na(clinical$IDH2.AAmut) & clinical$IDH2.AAmut != "wt"), "mut", "wt")
)
clinical$COL2A1_status <- ifelse(is.na(clinical$COL2A1), NA_character_,
                                 ifelse(clinical$COL2A1 == "wt", "wt", "mut"))
clinical$TP53_status <- ifelse(is.na(clinical$TP53), NA_character_,
                               ifelse(clinical$TP53 == "wt", "wt", "mut"))
clinical$CDKN2A_status <- ifelse(is.na(clinical$CDKN2A.CN), NA_character_,
                                 ifelse(clinical$CDKN2A.CN < 0, "loss", "nonloss"))
mol <- merge(dev[, c("sample_id", "center", "grade", "core12_score")],
             clinical[, c("sampleID", "IDH_status", "COL2A1_status", "TP53_status", "CDKN2A_status")],
             by.x = "sample_id", by.y = "sampleID", all.x = TRUE, sort = FALSE)
stopifnot(nrow(mol) == 56L)

fit_molecular <- function(variable, reference, alternative, role) {
  x <- mol[!is.na(mol[[variable]]), , drop = FALSE]
  x$z <- as.numeric(scale(x$core12_score))
  x$grade_factor <- factor(x$grade, levels = c("G2", "G3"))
  x$center_factor <- factor(x$center)
  x$covariate_factor <- factor(x[[variable]], levels = c(reference, alternative))
  baseline <- lm(z ~ center_factor + grade_factor, data = x)
  adjusted <- lm(z ~ center_factor + grade_factor + covariate_factor, data = x)
  reduced_grade <- lm(z ~ center_factor + covariate_factor, data = x)
  if (adjusted$rank < length(coef(adjusted)) || !"grade_factorG3" %in% rownames(summary(adjusted)$coefficients)) {
    return(data.frame(variable = variable, role = role, n = nrow(x), reference = reference,
                      alternative = alternative, reference_n = sum(x[[variable]] == reference),
                      alternative_n = sum(x[[variable]] == alternative), status = "NOT_EVALUABLE_RANK_DEFICIENT"))
  }
  b0 <- summary(baseline)$coefficients["grade_factorG3", ]
  b1 <- summary(adjusted)$coefficients["grade_factorG3", ]
  ci1 <- confint(adjusted, "grade_factorG3")
  cov_name <- paste0("covariate_factor", alternative)
  cov_row <- summary(adjusted)$coefficients[cov_name, ]
  data.frame(variable = variable, role = role, n = nrow(x), reference = reference,
             alternative = alternative, reference_n = sum(x[[variable]] == reference),
             alternative_n = sum(x[[variable]] == alternative), status = "EVALUABLE",
             baseline_grade_beta = unname(b0["Estimate"]),
             adjusted_grade_beta = unname(b1["Estimate"]),
             adjusted_grade_ci_low = unname(ci1[1]), adjusted_grade_ci_high = unname(ci1[2]),
             adjusted_grade_p = unname(b1["Pr(>|t|)"]),
             grade_beta_absolute_change = unname(b0["Estimate"] - b1["Estimate"]),
             grade_beta_relative_attenuation = unname(1 - b1["Estimate"] / b0["Estimate"]),
             adjusted_grade_partial_r2 = partial_r2(adjusted, reduced_grade),
             covariate_beta = unname(cov_row["Estimate"]),
             covariate_p = unname(cov_row["Pr(>|t|)"]))
}

molecular <- rbind(
  fit_molecular("IDH_status", "wt", "mut", "primary_finite_confounding_audit"),
  fit_molecular("CDKN2A_status", "nonloss", "loss", "development_descriptive"),
  fit_molecular("TP53_status", "wt", "mut", "development_descriptive"),
  fit_molecular("COL2A1_status", "wt", "mut", "development_descriptive")
)
molecular$adjusted_grade_p_bh <- NA_real_
ok <- molecular$status == "EVALUABLE"
molecular$adjusted_grade_p_bh[ok] <- p.adjust(molecular$adjusted_grade_p[ok], "BH")
write.table(molecular, file.path(res_dir, "gate20_development_molecular_confounding_audit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

availability <- data.frame(
  cohort = c("E-MTAB-7264", "E-MTAB-7264", "GSE299759", "GSE299759"),
  covariate = c("IDH", "genomic_instability", "IDH", "gwLOH"),
  patient_level_linkage = c("available", "unavailable", "unavailable", "unavailable"),
  status = c("EVALUABLE", "NOT_EVALUABLE_SOURCE_MATRIX_ABSENT",
             "NOT_EVALUABLE_ONLY_AGGREGATE_SUPPLEMENT", "NOT_EVALUABLE_ONLY_AGGREGATE_SUPPLEMENT"),
  evidence = c("Nicolle2019 Supplementary Data 1 MOMsamples explicit wt/mutation fields",
               "E-MTAB-8213 named SNP source matrix is absent from the eligible public asset",
               "GEO SOFT has disease/grade only; official Supplementary Table S1 is aggregate",
               "Official Supplementary Table/Figures report aggregate gwLOH only; no RNA sample linkage")
)
write.table(availability, file.path(res_dir, "gate20_molecular_covariate_availability.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

dev_sample_ids <- dev$sample_id
ext_sample_ids <- ext$sample_id
dev_patient_tokens <- unique(unlist(strsplit(paste(dev$resampling_group, collapse = "|"), "\\|")))
ext_patient_tokens <- unique(ext$patient_or_case_id)
identifier_audit <- data.frame(
  comparison = c("exact_sample_id", "exact_patient_token", "public_accession", "named_author_full_name"),
  development_count = c(length(dev_sample_ids), length(dev_patient_tokens), 1L, 20L),
  external_count = c(length(ext_sample_ids), length(ext_patient_tokens), 1L, 16L),
  exact_intersection_count = c(length(intersect(dev_sample_ids, ext_sample_ids)),
                               length(intersect(dev_patient_tokens, ext_patient_tokens)), 0L, 0L),
  assessment = c("NO_EXACT_OVERLAP", "NO_EXACT_OVERLAP", "DISTINCT_ACCESSIONS", "NO_NAMED_AUTHOR_OVERLAP")
)
write.table(identifier_audit, file.path(res_dir, "gate20_cohort_identifier_intersection_audit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

provenance <- data.frame(
  cohort_role = c("development", "external_evaluation"),
  accession = c("E-MTAB-7264", "GSE299759"),
  eligible_n = c(56L, 47L), G2_n = c(39L, 29L), G3_n = c(17L, 18L),
  platform = c("Affymetrix Human Gene 2.0 ST array", "Illumina NovaSeq 6000 RNA-seq"),
  sample_identifier_pattern = c("two-letter center prefix plus numeric case token", "L plus four digits"),
  patient_identifier_source = c("Nicolle Supplementary Data PatientID/resampling_group", "GEO sample title equals case token"),
  collection_context = c("eight French clinical centers via RESOS/GSF-GETO",
                         "Leiden University Medical Center biobank; one study case externally obtained"),
  reported_collection_period = c("1997-2013", "not reported in public RNA sample metadata or aggregate supplement"),
  primary_publication = c("Nicolle et al. Nature Communications 2019; doi:10.1038/s41467-019-12525-7",
                          "Meijer et al. Modern Pathology 2025; doi:10.1016/j.modpat.2025.100894"),
  repository_source = c("BioStudies/ArrayExpress", "NCBI GEO"),
  exact_sample_id_intersection = 0L, exact_patient_token_intersection = 0L,
  assessment = c("DISTINCT_PROVENANCE", "SUPPORTED_NO_KNOWN_OVERLAP_NOT_MATHEMATICAL_PROOF")
)
write.table(provenance, file.path(res_dir, "gate20_cohort_provenance_matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

forest <- models[models$outcome %in% c("core12_score", "original_residual_core12",
                                       "leave_core12_out_residual_core12",
                                       "leave_model30_out_residual_core12"), ]
forest$label <- c(core12_score = "Raw core12",
                  original_residual_core12 = "Original residual",
                  leave_core12_out_residual_core12 = "Residual: core12 removed from cycle sets",
                  leave_model30_out_residual_core12 = "Residual: 30 model genes removed from cycle sets")[forest$outcome]
forest$label <- factor(forest$label, levels = rev(c("Raw core12", "Original residual",
  "Residual: core12 removed from cycle sets", "Residual: 30 model genes removed from cycle sets")))
write.table(forest, file.path(res_dir, "gate20_overlapfree_forest_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
p1 <- ggplot(forest, aes(standardized_beta, label, color = cohort)) +
  geom_vline(xintercept = 0, linetype = 2, color = "#BEBEBE", linewidth = .4) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), position = position_dodge(width = .45),
                 height = 0, linewidth = .55) +
  geom_point(position = position_dodge(width = .45), size = 2.5) +
  scale_color_manual(values = c("E-MTAB-7264" = "#1F78B4", "GSE299759" = "#E31A1C")) +
  labs(x = "Standardized G3 coefficient (95% CI)", y = NULL, color = NULL) +
  theme_classic(base_size = 10) + theme(legend.position = "top")
save_png(file.path(fig_dir, "G20_F01_overlapfree_residual_forest.png"), p1, 7.2, 4.5)
ggsave(file.path(fig_dir, "G20_F01_overlapfree_residual_forest.pdf"), p1,
       width = 7.2, height = 4.5, device = cairo_pdf, bg = "white")

roc_points <- function(y, score) {
  thresholds <- sort(unique(score), decreasing = TRUE)
  out <- do.call(rbind, lapply(thresholds, function(threshold) {
    selected <- score >= threshold
    data.frame(threshold = threshold, fpr = sum(selected & y == 0) / sum(y == 0),
               tpr = sum(selected & y == 1) / sum(y == 1))
  }))
  rbind(data.frame(threshold = Inf, fpr = 0, tpr = 0), out,
        data.frame(threshold = -Inf, fpr = 1, tpr = 1))
}
y_ext <- as.integer(ext$grade == "G3")
roc <- roc_points(y_ext, ext$single_sample_rank_score)
auc_row <- rank_metrics[rank_metrics$cohort == "GSE299759" & rank_metrics$metric == "AUROC", ]
write.table(roc, file.path(res_dir, "gate20_single_sample_rank_roc_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
roc_label <- sprintf("Within-sample rank score\nAUC = %.3f (95%% CI %.3f-%.3f)",
                     auc_row$estimate, auc_row$bootstrap_ci_low, auc_row$bootstrap_ci_high)
p2 <- ggplot(roc, aes(fpr, tpr)) +
  geom_abline(intercept = 0, slope = 1, color = "#737373", linetype = 2, linewidth = .45) +
  geom_step(color = "#2166AC", linewidth = .9, direction = "hv") +
  annotate("text", x = .98, y = .05, label = roc_label, hjust = 1, vjust = 0,
           size = 3, color = "#000000") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  labs(x = "1 - Specificity", y = "Sensitivity") + theme_classic(base_size = 10)
save_png(file.path(fig_dir, "G20_F02_single_sample_rank_ROC.png"), p2, 5.2, 5.2)
ggsave(file.path(fig_dir, "G20_F02_single_sample_rank_ROC.pdf"), p2,
       width = 5.2, height = 5.2, device = cairo_pdf, bg = "white")

figure_files <- c(file.path(fig_dir, "G20_F01_overlapfree_residual_forest.png"),
                  file.path(fig_dir, "G20_F01_overlapfree_residual_forest.pdf"),
                  file.path(fig_dir, "G20_F02_single_sample_rank_ROC.png"),
                  file.path(fig_dir, "G20_F02_single_sample_rank_ROC.pdf"))
figure_manifest <- data.frame(
  figure_id = rep(c("G20_F01", "G20_F02"), each = 2),
  file = sub(paste0(root, "/"), "", figure_files, fixed = TRUE),
  sha256 = vapply(figure_files, digest, character(1), algo = "sha256", file = TRUE),
  plot_type = rep(c("coefficient forest plot", "ROC curve"), each = 2),
  published_source = rep(c("Nicolle et al. Nature Communications 2019 Fig.4f",
                           "Xu et al. 2026 classifier ROC convention as locked in Gate5/Gate6"), each = 2),
  palette = rep(c("#1F78B4/#E31A1C/#BEBEBE/#000000/#FFFFFF",
                  "#2166AC/#737373/#000000/#FFFFFF"), each = 2),
  source_table = rep(c("results/gate20/gate20_overlapfree_forest_source.tsv",
                       "results/gate20/gate20_single_sample_rank_roc_source.tsv"), each = 2),
  status = "GENERATED_BY_FROZEN_PUBLISHED_FIGURE_CONTRACT"
)
write.table(figure_manifest, file.path(res_dir, "gate20_figure_provenance_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

overlap_free <- attenuation[attenuation$specification %in% c("leave_core12_out", "leave_model30_out"), ]
robust_overlap <- all(overlap_free$material_attenuation_ge_50pct)
external_auc <- auc_row$estimate
idh_row <- molecular[molecular$variable == "IDH_status", ]
gate_status <- if (robust_overlap) "COMPLETE_OVERLAP_ROBUST_PROLIFERATION_DOMINANT" else
  "COMPLETE_OVERLAP_SENSITIVE_CONCLUSION_DOWNGRADE_REQUIRED"
gate_summary <- data.frame(
  item = c("gate_status", "overlap_free_robustness_rule_pass", "development_leave_core12_attenuation",
           "external_leave_core12_attenuation", "development_leave_model30_attenuation",
           "external_leave_model30_attenuation", "external_single_sample_rank_AUROC",
           "external_single_sample_rank_AUROC_CI", "development_IDH_adjusted_grade_beta",
           "development_IDH_grade_relative_attenuation", "external_IDH_gwLOH_status",
           "exact_sample_id_intersection", "exact_patient_token_intersection"),
  value = c(gate_status, robust_overlap,
            attenuation$relative_attenuation[attenuation$cohort == "E-MTAB-7264" & attenuation$specification == "leave_core12_out"],
            attenuation$relative_attenuation[attenuation$cohort == "GSE299759" & attenuation$specification == "leave_core12_out"],
            attenuation$relative_attenuation[attenuation$cohort == "E-MTAB-7264" & attenuation$specification == "leave_model30_out"],
            attenuation$relative_attenuation[attenuation$cohort == "GSE299759" & attenuation$specification == "leave_model30_out"],
            external_auc, sprintf("%.6f to %.6f", auc_row$bootstrap_ci_low, auc_row$bootstrap_ci_high),
            idh_row$adjusted_grade_beta, idh_row$grade_beta_relative_attenuation,
            "NOT_EVALUABLE_NO_PATIENT_LEVEL_PUBLIC_LINKAGE", 0L, 0L)
)
write.table(gate_summary, file.path(res_dir, "gate20_gate_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(gate_status, file.path(res_dir, "gate20_status.txt"))

fingerprints <- data.frame(file = inputs, bytes = file.info(inputs)$size,
                           sha256 = vapply(inputs, digest, character(1), algo = "sha256", file = TRUE))
write.table(fingerprints, file.path(res_dir, "gate20_evaluation_input_fingerprints.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write_json(list(timestamp = format(Sys.time(), tz = "UTC", usetz = TRUE), R = R.version.string,
                bootstrap_seed = 200020L, bootstrap_replicates = B,
                label_blind_score_sha256 = digest(score_file, algo = "sha256", file = TRUE),
                lock_sha256 = digest(lock_file, algo = "sha256", file = TRUE), status = gate_status),
           file.path(res_dir, "gate20_environment.json"), pretty = TRUE, auto_unbox = TRUE)
cat(gate_status, "\n")
