#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(digest)
  library(jsonlite)
})
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(760026)

root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root, "results", "wave77_published_signature_benchmark")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

paths <- list(
  lock = file.path(root, "config", "wave77_published_signature_benchmark_lock.tsv"),
  genes = file.path(root, "config", "wave77_published_signature_genes.tsv"),
  hallmark = file.path(root, "config", "msigdb_hallmark_v2026.1.Hs.symbols.gmt"),
  p7 = file.path(root, "results", "gate3", "gse184118_cnmf_program_top_genes.tsv"),
  model = file.path(root, "results", "gate5_final_model_freeze", "gate5_frozen_pca5_ridge_gene_parameters.tsv"),
  model_summary = file.path(root, "results", "gate5_final_model_freeze", "gate5_frozen_model_summary.json"),
  dev_expr = file.path(root, "results", "gate4", "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz"),
  dev_meta = file.path(root, "results", "gate4", "emtab7264_G2_G3_development_sample_map.tsv"),
  dev_oof = file.path(root, "results", "gate5_final_model_freeze", "gate5_final_c_patient_mean_oof_predictions.tsv"),
  ext_expr = file.path(root, "results", "gate17", "gate17_external_full_gene_log2cpm.tsv.gz"),
  ext_meta = file.path(root, "results", "gate6", "gate6_external_evaluated_predictions.tsv"),
  third_expr = file.path(root, "results", "gate21", "gate21_gse303334_log2cpm_gene_matrix.tsv.gz"),
  third_meta = file.path(root, "config", "gate21_sample_lock.tsv"),
  cinsarc_pdf = file.path(root, "data", "reference", "published_source", "Brunac2022_CINSARC_Supplement.pdf"),
  cin70_pdf = file.path(root, "data", "reference", "published_source", "Trakala2023_CIN_measures_preprint.pdf")
)
stopifnot(all(file.exists(unlist(paths))))

fingerprints <- data.frame(
  role = names(paths),
  file = unname(unlist(paths)),
  bytes = file.info(unname(unlist(paths)))$size,
  sha256 = vapply(unname(unlist(paths)), digest, character(1), algo = "sha256", file = TRUE)
)
write.table(fingerprints, file.path(res_dir, "wave77_input_fingerprints.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

read_matrix <- function(path) {
  x <- read.delim(gzfile(path), check.names = FALSE)
  stopifnot(ncol(x) > 2L, !anyDuplicated(x[[1]]))
  rownames(x) <- x[[1]]
  m <- as.matrix(x[, -1, drop = FALSE])
  storage.mode(m) <- "double"
  stopifnot(!anyNA(m), all(is.finite(m)))
  m
}

dev_expr <- read_matrix(paths$dev_expr)
ext_expr <- read_matrix(paths$ext_expr)
third_expr <- read_matrix(paths$third_expr)
stopifnot(ncol(dev_expr) == 56L, ncol(ext_expr) == 47L, ncol(third_expr) == 29L)

gene_lock <- read.delim(paths$genes, check.names = FALSE)
stopifnot(sum(gene_lock$signature == "CINSARC67") == 67L,
          sum(gene_lock$signature == "CIN70") == 70L)
cinsarc <- gene_lock$gene_symbol[gene_lock$signature == "CINSARC67"]
cin70 <- gene_lock$gene_symbol[gene_lock$signature == "CIN70"]
stopifnot(!anyDuplicated(cinsarc), !anyDuplicated(cin70))

core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
            "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")
p7_tab <- read.delim(paths$p7, check.names = FALSE)
p7 <- p7_tab$gene[p7_tab$program == "P7" & p7_tab$rank <= 30]
stopifnot(length(p7) == 30L, !anyDuplicated(p7))

model <- read.delim(paths$model, check.names = FALSE)
stopifnot(nrow(model) == 30L, !anyDuplicated(model$gene_symbol))
model30 <- model$gene_symbol
model_weights <- setNames(model$standardized_logit_coefficient, model$gene_symbol)
stopifnot(all(is.finite(model_weights)), sum(abs(model_weights)) > 0)

gmt_lines <- strsplit(readLines(paths$hallmark, warn = FALSE), "\t", fixed = TRUE)
gmt <- setNames(lapply(gmt_lines, function(x) x[-c(1, 2)]),
                vapply(gmt_lines, `[`, character(1), 1))
e2f <- unique(gmt[["HALLMARK_E2F_TARGETS"]])
g2m <- unique(gmt[["HALLMARK_G2M_CHECKPOINT"]])
stopifnot(length(e2f) == 200L, length(g2m) == 200L)

sets <- list(
  Model30_weighted = model30,
  Core12 = core12,
  P7_top30 = p7,
  CINSARC67 = cinsarc,
  CIN70 = cin70,
  HALLMARK_E2F_TARGETS = e2f,
  HALLMARK_G2M_CHECKPOINT = g2m,
  MKI67 = "MKI67"
)

coverage_threshold <- c(Model30_weighted = 1, Core12 = 1, P7_top30 = 0.8,
                        CINSARC67 = 0.9, CIN70 = 0.9,
                        HALLMARK_E2F_TARGETS = 0.9,
                        HALLMARK_G2M_CHECKPOINT = 0.9, MKI67 = 1)

coverage_rows <- list(); k <- 1L
for (cohort in c("E-MTAB-7264", "GSE299759", "GSE303334")) {
  expr <- switch(cohort, "E-MTAB-7264" = dev_expr,
                 "GSE299759" = ext_expr, "GSE303334" = third_expr)
  for (sig in names(sets)) {
    requested <- sets[[sig]]
    present <- intersect(requested, rownames(expr))
    variable <- present[apply(expr[present, , drop = FALSE], 1, sd) > 0]
    fraction <- length(present) / length(requested)
    coverage_rows[[k]] <- data.frame(
      cohort = cohort, signature = sig, requested = length(requested),
      covered = length(present), coverage_fraction = fraction,
      variable_across_samples = length(variable),
      missing_genes = paste(setdiff(requested, rownames(expr)), collapse = ";"),
      threshold = coverage_threshold[sig], gate_pass = fraction >= coverage_threshold[sig]
    )
    k <- k + 1L
  }
}
coverage <- do.call(rbind, coverage_rows)
write.table(coverage, file.path(res_dir, "wave77_signature_coverage.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
stopifnot(all(coverage$gate_pass))

fractional_ranks <- function(expr) {
  r <- apply(expr, 2, rank, ties.method = "average")
  if (is.null(dim(r))) r <- matrix(r, ncol = 1L, dimnames = list(rownames(expr), colnames(expr)))
  rownames(r) <- rownames(expr)
  colnames(r) <- colnames(expr)
  (r - 0.5) / nrow(expr) - 0.5
}

score_cohort <- function(expr, cohort) {
  fr <- fractional_ranks(expr)
  score_mean <- function(genes) {
    present <- intersect(genes, rownames(fr))
    colMeans(fr[present, , drop = FALSE])
  }
  idx <- match(names(model_weights), rownames(fr))
  stopifnot(!anyNA(idx))
  model_score <- vapply(seq_len(ncol(fr)), function(j) {
    sum(model_weights * fr[idx, j]) / sum(abs(model_weights))
  }, numeric(1))
  e2f_score <- score_mean(e2f)
  g2m_score <- score_mean(g2m)
  data.frame(
    sample_id = colnames(expr), cohort = cohort,
    Model30_weighted = unname(model_score),
    Core12 = unname(score_mean(core12)),
    P7_top30 = unname(score_mean(p7)),
    CINSARC67 = unname(score_mean(cinsarc)),
    CIN70 = unname(score_mean(cin70)),
    HALLMARK_E2F_TARGETS = unname(e2f_score),
    HALLMARK_G2M_CHECKPOINT = unname(g2m_score),
    E2F_G2M_composite = unname((e2f_score + g2m_score) / 2),
    MKI67 = unname(score_mean("MKI67")), check.names = FALSE
  )
}

dev_scores <- score_cohort(dev_expr, "E-MTAB-7264")
ext_scores <- score_cohort(ext_expr, "GSE299759")
third_scores <- score_cohort(third_expr, "GSE303334")

dev_meta <- read.delim(paths$dev_meta, check.names = FALSE)
dev_meta <- dev_meta[, c("sample_id", "grade_binary", "center", "resampling_group")]
names(dev_meta)[names(dev_meta) == "grade_binary"] <- "grade"
dev <- merge(dev_scores, dev_meta, by = "sample_id", all.x = TRUE, sort = FALSE)
dev <- dev[match(dev_scores$sample_id, dev$sample_id), ]

ext_meta <- read.delim(paths$ext_meta, check.names = FALSE)
ext_meta <- ext_meta[, c("sample_id", "grade_canonical", "patient_or_case_id", "raw_probability_G3")]
names(ext_meta)[names(ext_meta) == "grade_canonical"] <- "grade"
ext <- merge(ext_scores, ext_meta, by = "sample_id", all.x = TRUE, sort = FALSE)
ext <- ext[match(ext_scores$sample_id, ext$sample_id), ]

model_summary <- fromJSON(paths$model_summary)
selected_C <- as.numeric(model_summary$selected_C)
dev_oof <- read.delim(paths$dev_oof, check.names = FALSE)
dev_oof <- dev_oof[abs(dev_oof$C - selected_C) < 1e-12,
                   c("sample_id", "raw_probability_G3", "outcome_G3", "prediction_repeats")]
stopifnot(nrow(dev_oof) == 56L, all(dev_oof$prediction_repeats == 20L))
dev <- merge(dev, dev_oof[, c("sample_id", "raw_probability_G3")],
             by = "sample_id", all.x = TRUE, sort = FALSE)
dev <- dev[match(dev_scores$sample_id, dev$sample_id), ]
names(dev)[names(dev) == "raw_probability_G3"] <- "Model30_prediction"
names(ext)[names(ext) == "raw_probability_G3"] <- "Model30_prediction"

third_meta <- read.delim(paths$third_meta, check.names = FALSE, na.strings = c("NA", ""))
third_meta$primary_ordinal <- as.logical(third_meta$primary_ordinal)
third <- merge(third_scores, third_meta, by = "sample_id", all.x = TRUE, sort = FALSE)
third <- third[match(third_scores$sample_id, third$sample_id), ]

stopifnot(!anyNA(dev$grade), !anyNA(ext$grade),
          sum(dev$grade == "G3") == 17L, sum(ext$grade == "G3") == 18L,
          sum(third$primary_ordinal) == 22L)

rank_signature_names <- c("Model30_weighted", "Core12", "P7_top30", "CINSARC67", "CIN70",
                          "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT",
                          "E2F_G2M_composite", "MKI67")
all_score_names <- c(rank_signature_names, "Model30_prediction")

dev_export <- data.frame(
  sample_id = dev$sample_id, cohort = dev$cohort, grade = dev$grade,
  grade_numeric = ifelse(dev$grade == "G3", 3, 2), center = dev$center,
  analysis_role = "development_G2_G3",
  dev[, rank_signature_names, drop = FALSE], Model30_prediction = dev$Model30_prediction,
  check.names = FALSE
)
ext_export <- data.frame(
  sample_id = ext$sample_id, cohort = ext$cohort, grade = ext$grade,
  grade_numeric = ifelse(ext$grade == "G3", 3, 2), center = NA_character_,
  analysis_role = "external_G2_G3",
  ext[, rank_signature_names, drop = FALSE], Model30_prediction = ext$Model30_prediction,
  check.names = FALSE
)
third_primary <- third[third$primary_ordinal, ]
third_export <- data.frame(
  sample_id = third_primary$sample_id, cohort = third_primary$cohort,
  grade = third_primary$grade_label, grade_numeric = third_primary$grade_numeric,
  center = NA_character_, analysis_role = "contextual_ordinal_G1_G3",
  third_primary[, rank_signature_names, drop = FALSE], Model30_prediction = NA_real_,
  check.names = FALSE
)
score_export <- rbind(dev_export, ext_export, third_export)
write.table(score_export, file.path(res_dir, "wave77_patient_signature_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

auc_value <- function(y, score) {
  y <- as.integer(y)
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  (sum(rank(score, ties.method = "average")[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

average_precision <- function(y, score) {
  ord <- order(score, decreasing = TRUE)
  yy <- as.integer(y)[ord]
  if (sum(yy) == 0L) return(NA_real_)
  mean(cumsum(yy)[yy == 1L] / which(yy == 1L))
}

hedges_g <- function(y, score) {
  low <- score[y == 0L]; high <- score[y == 1L]
  n0 <- length(low); n1 <- length(high); df <- n0 + n1 - 2
  sp <- sqrt(((n0 - 1) * var(low) + (n1 - 1) * var(high)) / df)
  d <- (mean(high) - mean(low)) / sp
  (1 - 3 / (4 * df - 1)) * d
}

make_stratified_indices <- function(y, B) {
  strata <- split(seq_along(y), y)
  lapply(seq_len(B), function(i) {
    unlist(lapply(strata, function(ii) sample(ii, length(ii), replace = TRUE)), use.names = FALSE)
  })
}

B <- 5000L
binary_metric_rows <- list()
binary_boot_wide <- list()
paired_rows <- list()
paired_boot_rows <- list()
mb <- 1L; pb <- 1L

for (cohort in c("E-MTAB-7264", "GSE299759")) {
  x <- if (cohort == "E-MTAB-7264") dev else ext
  y <- as.integer(x$grade == "G3")
  boot_idx <- make_stratified_indices(y, B)
  auc_boot <- matrix(NA_real_, nrow = B, ncol = length(all_score_names),
                     dimnames = list(NULL, all_score_names))
  ap_boot <- auc_boot
  g_boot <- auc_boot
  for (s in all_score_names) {
    score <- x[[s]]
    auc_boot[, s] <- vapply(boot_idx, function(ii) auc_value(y[ii], score[ii]), numeric(1))
    ap_boot[, s] <- vapply(boot_idx, function(ii) average_precision(y[ii], score[ii]), numeric(1))
    g_boot[, s] <- vapply(boot_idx, function(ii) hedges_g(y[ii], score[ii]), numeric(1))
    wt <- suppressWarnings(wilcox.test(score[y == 1L], score[y == 0L],
                                       alternative = "two.sided", exact = FALSE))
    binary_metric_rows[[mb]] <- data.frame(
      cohort = cohort, signature = s,
      analysis_role = ifelse(s == "Model30_prediction" & cohort == "E-MTAB-7264",
                             "repeated_OOF_prediction", ifelse(s == "Model30_prediction",
                             "frozen_external_prediction", "post_external_activity_benchmark")),
      n = length(y), G2_n = sum(y == 0L), G3_n = sum(y == 1L),
      AUROC = auc_value(y, score),
      AUROC_ci_low = unname(quantile(auc_boot[, s], 0.025)),
      AUROC_ci_high = unname(quantile(auc_boot[, s], 0.975)),
      AUPRC = average_precision(y, score),
      AUPRC_ci_low = unname(quantile(ap_boot[, s], 0.025)),
      AUPRC_ci_high = unname(quantile(ap_boot[, s], 0.975)),
      Hedges_g = hedges_g(y, score),
      Hedges_g_ci_low = unname(quantile(g_boot[, s], 0.025)),
      Hedges_g_ci_high = unname(quantile(g_boot[, s], 0.975)),
      wilcoxon_p_two_sided = wt$p.value, bootstraps = B
    )
    mb <- mb + 1L
  }
  binary_boot_wide[[cohort]] <- data.frame(
    cohort = cohort, iteration = seq_len(B), metric = "AUROC", auc_boot, check.names = FALSE)

  references <- c("Core12", "P7_top30", "Model30_weighted", "Model30_prediction")
  comparators <- c("CINSARC67", "CIN70", "HALLMARK_E2F_TARGETS",
                   "HALLMARK_G2M_CHECKPOINT", "E2F_G2M_composite", "MKI67")
  for (ref in references) {
    for (comp in comparators) {
      delta <- auc_boot[, ref] - auc_boot[, comp]
      paired_rows[[pb]] <- data.frame(
        cohort = cohort, reference = ref, comparator = comp,
        reference_AUROC = auc_value(y, x[[ref]]),
        comparator_AUROC = auc_value(y, x[[comp]]),
        delta_AUROC_reference_minus_comparator = auc_value(y, x[[ref]]) - auc_value(y, x[[comp]]),
        ci_low = unname(quantile(delta, 0.025)),
        ci_high = unname(quantile(delta, 0.975)),
        probability_delta_gt_zero = mean(delta > 0), bootstraps = B
      )
      paired_boot_rows[[pb]] <- data.frame(
        cohort = cohort, reference = ref, comparator = comp,
        iteration = seq_len(B), delta_AUROC = delta
      )
      pb <- pb + 1L
    }
  }
}

binary_metrics <- do.call(rbind, binary_metric_rows)
binary_metrics$wilcoxon_p_BH_within_cohort <- ave(
  binary_metrics$wilcoxon_p_two_sided, binary_metrics$cohort,
  FUN = function(x) p.adjust(x, "BH"))
write.table(binary_metrics, file.path(res_dir, "wave77_binary_signature_metrics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, binary_boot_wide),
            gzfile(file.path(res_dir, "wave77_binary_AUROC_bootstrap_wide.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)

paired <- do.call(rbind, paired_rows)
write.table(paired, file.path(res_dir, "wave77_paired_AUROC_differences.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, paired_boot_rows),
            gzfile(file.path(res_dir, "wave77_paired_AUROC_bootstrap_long.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)

cor_rows <- list(); cr <- 1L
for (cohort in c("E-MTAB-7264", "GSE299759", "GSE303334")) {
  x <- switch(cohort, "E-MTAB-7264" = dev, "GSE299759" = ext,
              "GSE303334" = third[third$primary_ordinal, ])
  vars <- if (cohort == "GSE303334") rank_signature_names else all_score_names
  cm <- cor(x[, vars, drop = FALSE], method = "spearman", use = "pairwise.complete.obs")
  for (i in seq_along(vars)) for (j in seq_along(vars)) {
    cor_rows[[cr]] <- data.frame(cohort = cohort, signature_1 = vars[i],
                                 signature_2 = vars[j], spearman_rho = cm[i, j])
    cr <- cr + 1L
  }
}
correlations <- do.call(rbind, cor_rows)
write.table(correlations, file.path(res_dir, "wave77_signature_spearman_correlations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

overlap_sets <- c(sets, list(E2F_G2M_union = unique(c(e2f, g2m))))
overlap_rows <- list(); ov <- 1L
for (a in names(overlap_sets)) for (b in names(overlap_sets)) {
  aa <- unique(overlap_sets[[a]]); bb <- unique(overlap_sets[[b]])
  overlap_rows[[ov]] <- data.frame(
    signature_1 = a, signature_2 = b, size_1 = length(aa), size_2 = length(bb),
    intersection = length(intersect(aa, bb)), union = length(union(aa, bb)),
    jaccard = length(intersect(aa, bb)) / length(union(aa, bb))
  )
  ov <- ov + 1L
}
write.table(do.call(rbind, overlap_rows), file.path(res_dir, "wave77_gene_set_overlap_matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

tau_b <- function(score, grade) suppressWarnings(cor(score, grade, method = "kendall"))
ordinal <- third[third$primary_ordinal, ]
ordinal_rows <- list(); orow <- 1L
ordinal_boot <- list()
grade_groups <- split(seq_len(nrow(ordinal)), ordinal$grade_label)
ordinal_boot_idx <- lapply(seq_len(B), function(i) {
  unlist(lapply(grade_groups, function(ii) sample(ii, length(ii), replace = TRUE)), use.names = FALSE)
})
P <- 20000L
permuted_grade <- replicate(P, sample(ordinal$grade_numeric, replace = FALSE))
for (s in rank_signature_names) {
  score <- ordinal[[s]]
  observed <- tau_b(score, ordinal$grade_numeric)
  boot_vals <- vapply(ordinal_boot_idx,
                      function(ii) tau_b(score[ii], ordinal$grade_numeric[ii]), numeric(1))
  perm_vals <- apply(permuted_grade, 2, function(g) tau_b(score, g))
  ordinal_rows[[orow]] <- data.frame(
    signature = s, n = nrow(ordinal), G1_n = sum(ordinal$grade_label == "G1"),
    G2_n = sum(ordinal$grade_label == "G2"), G3_n = sum(ordinal$grade_label == "G3"),
    kendall_tau_b = observed,
    ci_low = unname(quantile(boot_vals, 0.025, na.rm = TRUE)),
    ci_high = unname(quantile(boot_vals, 0.975, na.rm = TRUE)),
    permutation_p_two_sided = (1 + sum(abs(perm_vals) >= abs(observed) - 1e-15)) / (P + 1),
    permutations = P, bootstraps = B,
    analysis_role = "contextual_ordinal_post_external_benchmark"
  )
  ordinal_boot[[orow]] <- data.frame(signature = s, iteration = seq_len(B), tau_b = boot_vals)
  orow <- orow + 1L
}
ordinal_metrics <- do.call(rbind, ordinal_rows)
ordinal_metrics$permutation_p_BH <- p.adjust(ordinal_metrics$permutation_p_two_sided, "BH")
write.table(ordinal_metrics, file.path(res_dir, "wave77_GSE303334_ordinal_metrics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, ordinal_boot),
            gzfile(file.path(res_dir, "wave77_GSE303334_ordinal_bootstrap.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)

partial_r2 <- function(full, reduced) {
  (deviance(reduced) - deviance(full)) / deviance(reduced)
}

fit_residual_grade <- function(x, comparator, cohort) {
  residual <- residuals(lm(x$Core12 ~ x[[comparator]]))
  z <- as.numeric(scale(residual))
  grade <- factor(x$grade, levels = c("G2", "G3"))
  if (cohort == "E-MTAB-7264") {
    center <- factor(x$center)
    full <- lm(z ~ center + grade)
    reduced <- lm(z ~ center)
  } else {
    full <- lm(z ~ grade)
    reduced <- lm(z ~ 1)
  }
  co <- summary(full)$coefficients["gradeG3", ]
  c(beta = unname(co["Estimate"]), se = unname(co["Std. Error"]),
    p = unname(co["Pr(>|t|)"]), partial_r2 = partial_r2(full, reduced))
}

residual_comparators <- c("CINSARC67", "CIN70", "HALLMARK_E2F_TARGETS",
                          "HALLMARK_G2M_CHECKPOINT", "E2F_G2M_composite", "MKI67")
residual_rows <- list(); residual_boot_rows <- list(); rr <- 1L
for (cohort in c("E-MTAB-7264", "GSE299759")) {
  x <- if (cohort == "E-MTAB-7264") dev else ext
  y <- as.integer(x$grade == "G3")
  boot_idx <- make_stratified_indices(y, B)
  for (comp in residual_comparators) {
    point <- fit_residual_grade(x, comp, cohort)
    vals <- vapply(boot_idx, function(ii) {
      tryCatch(fit_residual_grade(x[ii, , drop = FALSE], comp, cohort)["beta"],
               error = function(e) NA_real_)
    }, numeric(1))
    residual_rows[[rr]] <- data.frame(
      cohort = cohort, outcome = "Core12_rank_residual", comparator = comp,
      n = nrow(x), standardized_grade_beta = point["beta"], se = point["se"],
      ci_low_boot = unname(quantile(vals, 0.025, na.rm = TRUE)),
      ci_high_boot = unname(quantile(vals, 0.975, na.rm = TRUE)),
      p_two_sided = point["p"], partial_r2_grade = point["partial_r2"],
      valid_bootstraps = sum(is.finite(vals)), adjusted_for = ifelse(
        cohort == "E-MTAB-7264", "center", "none")
    )
    residual_boot_rows[[rr]] <- data.frame(
      cohort = cohort, comparator = comp, iteration = seq_len(B), grade_beta = vals)
    rr <- rr + 1L
  }
}
residual_models <- do.call(rbind, residual_rows)
residual_models$p_BH_within_cohort <- ave(
  residual_models$p_two_sided, residual_models$cohort,
  FUN = function(x) p.adjust(x, "BH"))
write.table(residual_models, file.path(res_dir, "wave77_Core12_residual_grade_models.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, residual_boot_rows),
            gzfile(file.path(res_dir, "wave77_Core12_residual_bootstrap.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)

external_core <- paired[paired$cohort == "GSE299759" & paired$reference == "Core12", ]
baseline_order <- residual_comparators
external_core <- external_core[match(baseline_order, external_core$comparator), ]
stopifnot(nrow(external_core) == 6L, !anyNA(external_core$comparator))
external_corr <- correlations[
  correlations$cohort == "GSE299759" & correlations$signature_1 == "Core12" &
    correlations$signature_2 %in% baseline_order, ]
median_baseline_correlation <- median(external_corr$spearman_rho)
external_residual <- residual_models[residual_models$cohort == "GSE299759", ]
residual_BH_count <- sum(external_residual$p_BH_within_cohort < 0.05)

inferior <- any(external_core$ci_high < 0)
specific <- all(external_core$ci_low[external_core$comparator %in% c("CINSARC67", "CIN70")] > 0) &&
  residual_BH_count >= 4L
all_equivalent <- all(external_core$ci_low <= 0 & external_core$ci_high >= 0)
decision <- if (inferior) {
  "CORE12_INFERIOR_TO_AT_LEAST_ONE_PUBLISHED_BASELINE"
} else if (specific) {
  "SPECIFIC_INCREMENT_SUPPORTED"
} else if (all_equivalent && median_baseline_correlation >= 0.75 && residual_BH_count < 4L) {
  "GENERIC_PROLIFERATION_EQUIVALENCE"
} else {
  "MIXED_NO_SPECIFICITY_CLAIM"
}

ext_metrics <- binary_metrics[binary_metrics$cohort == "GSE299759", ]
published_metrics <- ext_metrics[ext_metrics$signature %in% baseline_order, ]
best_comp <- published_metrics$signature[which.max(published_metrics$AUROC)]
model_delta <- paired[paired$cohort == "GSE299759" &
                        paired$reference == "Model30_prediction" & paired$comparator == best_comp, ]
model_gain <- if (model_delta$ci_low > 0) "DEMONSTRATED_GAIN_OVER_BEST_PUBLISHED_BASELINE" else
  if (model_delta$ci_high < 0) "INFERIOR_TO_BEST_PUBLISHED_BASELINE" else "NO_DEMONSTRATED_GAIN"

decision_record <- list(
  status = "WAVE77_COMPLETE_POST_EXTERNAL_BENCHMARK",
  specificity_decision = decision,
  external_median_Core12_baseline_spearman = median_baseline_correlation,
  external_Core12_residual_BH_lt_0_05_count = residual_BH_count,
  external_Core12_paired_CI_all_include_zero = all_equivalent,
  external_Core12_inferior_to_any_baseline = inferior,
  best_external_published_baseline = best_comp,
  best_external_published_baseline_AUROC = max(published_metrics$AUROC),
  external_Model30_prediction_AUROC = ext_metrics$AUROC[ext_metrics$signature == "Model30_prediction"],
  external_Model30_minus_best_baseline_delta_AUROC = model_delta$delta_AUROC_reference_minus_comparator,
  external_Model30_minus_best_baseline_CI = c(model_delta$ci_low, model_delta$ci_high),
  model_gain_decision = model_gain,
  claim_limit = "All comparisons are post-external specificity audits; CINSARC/CIN70 are activity proxies, not clinical classifiers or direct CIN measurements."
)
write_json(decision_record, file.path(res_dir, "wave77_decision_gate.json"),
           pretty = TRUE, auto_unbox = TRUE, digits = 10)
writeLines(paste("WAVE77_COMPLETE", decision, model_gain, sep = "\t"),
           file.path(res_dir, "wave77_status.txt"))

output_files <- list.files(res_dir, full.names = TRUE)
output_manifest <- data.frame(
  file = output_files,
  bytes = file.info(output_files)$size,
  sha256 = vapply(output_files, digest, character(1), algo = "sha256", file = TRUE)
)
write.table(output_manifest, file.path(res_dir, "wave77_output_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("WAVE77_COMPLETE\n")
cat("Specificity decision:", decision, "\n")
cat("Model gain decision:", model_gain, "\n")
