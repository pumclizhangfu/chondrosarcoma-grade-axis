#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(digest)
  library(jsonlite)
})
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(170017)

root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root, "results", "gate17")
fig_dir <- file.path(root, "figures", "gate17")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
save_png <- function(filename, plot_object, width, height) {
  grDevices::png(filename, width = width, height = height, units = "in", res = 300, type = "cairo")
  print(plot_object)
  grDevices::dev.off()
}

dev_expr_file <- file.path(root, "results/gate4/emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz")
dev_meta_file <- file.path(root, "results/gate4/emtab7264_G2_G3_development_sample_map.tsv")
ext_expr_file <- file.path(root, "results/gate6/gate6_external_30gene_log2cpm.tsv.gz")
ext_meta_file <- file.path(root, "results/gate6/gate6_external_evaluated_predictions.tsv")
ext_raw_file <- file.path(root, "data/raw/GSE299759/GSE299759_raw_counts.tsv.gz")
mapping_file <- file.path(root, "data/reference/ensembl_release116_hsapiens_gene_hgnc.tsv")
p7_file <- file.path(root, "results/gate3/gse184118_cnmf_program_top_genes.tsv")
lock_file <- file.path(root, "config/gate17_bulk_meta_lock.tsv")
palette_file <- file.path(root, "config/gate17_published_palette.tsv")
inputs <- c(dev_expr_file, dev_meta_file, ext_expr_file, ext_meta_file, ext_raw_file, mapping_file,
            p7_file, lock_file, palette_file)
stopifnot(all(file.exists(inputs)))

core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
            "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")
p7 <- read.delim(p7_file, check.names = FALSE)
p7_top30 <- p7$gene[p7$program == "P7" & p7$rank <= 30]
stopifnot(length(p7_top30) == 30L, length(unique(p7_top30)) == 30L)

read_matrix <- function(path, first_col) {
  x <- read.delim(gzfile(path), check.names = FALSE)
  rownames(x) <- x[[first_col]]
  m <- as.matrix(x[, setdiff(names(x), first_col), drop = FALSE])
  storage.mode(m) <- "double"
  m
}
dev_expr <- read_matrix(dev_expr_file, "gene_symbol")
ext_expr_gate6 <- read_matrix(ext_expr_file, "sample_id")
dev_meta <- read.delim(dev_meta_file, check.names = FALSE)
ext_meta <- read.delim(ext_meta_file, check.names = FALSE)

# Reconstruct the complete external log2(CPM+1) matrix with the exact Gate 6
# Ensembl->HGNC rule so fixed pathway scores are not restricted to the 30 model
# genes.  Equality of the shared 30 genes is audited below.
map_lines <- readLines(mapping_file, warn = FALSE)
stopifnot(tail(map_lines, 1) == "[success]")
mapping <- read.delim(textConnection(map_lines[-length(map_lines)]), check.names = FALSE, colClasses = "character")
mapping <- unique(mapping[mapping$`HGNC symbol` != "", c("Gene stable ID", "HGNC symbol")])
symbol_n <- tapply(mapping$`HGNC symbol`, mapping$`Gene stable ID`, function(x) length(unique(x)))
mapping <- mapping[mapping$`Gene stable ID` %in% names(symbol_n)[symbol_n == 1], ]
mapping <- mapping[!duplicated(mapping$`Gene stable ID`), ]
symbol_by_id <- setNames(mapping$`HGNC symbol`, mapping$`Gene stable ID`)
counts <- read.delim(gzfile(ext_raw_file), row.names = 1, check.names = FALSE)
locked_samples <- ext_meta$sample_id
keep_ids <- intersect(rownames(counts), names(symbol_by_id))
gene_counts <- rowsum(as.matrix(counts[keep_ids, locked_samples, drop = FALSE]),
                      group = unname(symbol_by_id[keep_ids]), reorder = TRUE)
lib_size <- colSums(gene_counts)
ext_expr <- log2(t(t(gene_counts) / lib_size) * 1e6 + 1)
write.table(ext_expr, gzfile(file.path(res_dir, "gate17_external_full_gene_log2cpm.tsv.gz")),
            sep = "\t", quote = FALSE, col.names = NA)
shared30 <- intersect(rownames(ext_expr_gate6), rownames(ext_expr))
gate6_replay_max_abs_difference <- max(abs(ext_expr[shared30, colnames(ext_expr_gate6)] - ext_expr_gate6[shared30, ]))
stopifnot(length(shared30) == 30L, gate6_replay_max_abs_difference < 1e-12)
stopifnot(nrow(dev_meta) == 56L, nrow(ext_meta) == 47L,
          all(core12 %in% rownames(dev_expr)), all(core12 %in% rownames(ext_expr)),
          all(p7_top30 %in% rownames(dev_expr)), all(p7_top30 %in% rownames(ext_expr)),
          all(dev_meta$sample_id %in% colnames(dev_expr)), all(ext_meta$sample_id %in% colnames(ext_expr)))

score_genes <- function(expr, genes, samples) {
  m <- expr[genes, samples, drop = FALSE]
  z <- t(scale(t(m)))
  stopifnot(all(is.finite(z)))
  colMeans(z)
}
make_features <- function(expr, meta, grade_col) {
  samples <- meta$sample_id
  out <- data.frame(sample_id = samples, grade = meta[[grade_col]], stringsAsFactors = FALSE)
  out$core12_score <- score_genes(expr, core12, samples)
  out$P7_top30_score <- score_genes(expr, p7_top30, samples)
  for (g in core12) out[[g]] <- as.numeric(scale(expr[g, samples]))
  out
}
dev_feat <- make_features(dev_expr, dev_meta, "grade_binary")
dev_feat$center <- dev_meta$center
ext_feat <- make_features(ext_expr, ext_meta, "grade_canonical")
ext_feat$center <- NA_character_
write.table(dev_feat, file.path(res_dir, "gate17_development_feature_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(ext_feat, file.path(res_dir, "gate17_external_feature_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

hedges_g <- function(x, grade) {
  x3 <- x[grade == "G3"]; x2 <- x[grade == "G2"]
  n3 <- length(x3); n2 <- length(x2); df <- n3 + n2 - 2
  sp <- sqrt(((n3 - 1) * var(x3) + (n2 - 1) * var(x2)) / df)
  d <- (mean(x3) - mean(x2)) / sp
  J <- 1 - 3 / (4 * df - 1)
  g <- J * d
  v <- (n3 + n2) / (n3 * n2) + g^2 / (2 * df)
  data.frame(n_G2 = n2, n_G3 = n3, mean_G2 = mean(x2), mean_G3 = mean(x3),
             hedges_g = g, variance = v, se = sqrt(v), ci_low = g - 1.96 * sqrt(v), ci_high = g + 1.96 * sqrt(v))
}

features <- c("core12_score", "P7_top30_score", core12)
labels <- c(core12_score = "Core12 score", P7_top30_score = "P7 top30 score", setNames(core12, core12))
cohort_rows <- do.call(rbind, lapply(features, function(f) {
  a <- hedges_g(dev_feat[[f]], dev_feat$grade); a$cohort <- "E-MTAB-7264"; a$feature <- f
  b <- hedges_g(ext_feat[[f]], ext_feat$grade); b$cohort <- "GSE299759"; b$feature <- f
  rbind(a, b)
}))
cohort_rows$feature_label <- unname(labels[cohort_rows$feature])
write.table(cohort_rows, file.path(res_dir, "gate17_cohort_hedges_g.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cohort_model <- function(df, feature, adjusted) {
  d <- data.frame(y = as.numeric(scale(df[[feature]])), grade = factor(df$grade, levels = c("G2", "G3")), center = factor(df$center))
  fit <- if (adjusted) lm(y ~ center + grade, data = d) else lm(y ~ grade, data = d)
  co <- summary(fit)$coefficients["gradeG3", ]
  ci <- confint(fit, "gradeG3", level = 0.95)
  data.frame(feature = feature, standardized_beta = co["Estimate"], se = co["Std. Error"],
             t = co["t value"], p = co["Pr(>|t|)"], ci_low = ci[1], ci_high = ci[2],
             adjusted_for = if (adjusted) "center" else "none")
}
models <- do.call(rbind, lapply(features, function(f) {
  x <- cohort_model(dev_feat, f, TRUE); x$cohort <- "E-MTAB-7264"
  y <- cohort_model(ext_feat, f, FALSE); y$cohort <- "GSE299759"
  rbind(x, y)
}))
models$p_bh_by_cohort <- ave(models$p, models$cohort, FUN = function(x) p.adjust(x, "BH"))
models$feature_label <- unname(labels[models$feature])
write.table(models, file.path(res_dir, "gate17_cohort_grade_models.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

meta_two <- function(y, v) {
  objective <- function(tau2) {
    w <- 1 / (v + tau2); mu <- sum(w * y) / sum(w)
    0.5 * (sum(log(v + tau2)) + log(sum(w)) + sum(w * (y - mu)^2))
  }
  upper <- max(10, var(y) * 100 + max(v) * 10)
  tau2 <- optimize(objective, c(0, upper))$minimum
  if (objective(0) <= objective(tau2) + 1e-10) tau2 <- 0
  w <- 1 / (v + tau2); mu <- sum(w * y) / sum(w)
  q_hk <- sum(w * (y - mu)^2) / (length(y) - 1)
  se_hk <- sqrt(q_hk / sum(w)); crit <- qt(0.975, df = length(y) - 1)
  wf <- 1 / v; fixed <- sum(wf * y) / sum(wf); fixed_se <- sqrt(1 / sum(wf))
  Q <- sum(wf * (y - fixed)^2); I2 <- if (Q > 0) max(0, (Q - (length(y) - 1)) / Q) * 100 else 0
  data.frame(k = length(y), reml = mu, reml_se_hk = se_hk, reml_ci_low_hk = mu - crit * se_hk,
             reml_ci_high_hk = mu + crit * se_hk, tau2_reml = tau2,
             fixed = fixed, fixed_se = fixed_se, fixed_ci_low = fixed - 1.96 * fixed_se,
             fixed_ci_high = fixed + 1.96 * fixed_se, Q = Q, Q_df = length(y) - 1,
             Q_p = pchisq(Q, df = length(y) - 1, lower.tail = FALSE), I2_percent = I2)
}
meta_rows <- do.call(rbind, lapply(features, function(f) {
  z <- cohort_rows[cohort_rows$feature == f, ]
  m <- meta_two(z$hedges_g, z$variance)
  m$feature <- f; m$feature_label <- unname(labels[f])
  m$both_positive <- all(z$hedges_g > 0)
  m$both_negative <- all(z$hedges_g < 0)
  m$direction_concordant <- m$both_positive | m$both_negative
  m$hk_excludes_zero <- m$reml_ci_low_hk > 0 | m$reml_ci_high_hk < 0
  m$supported <- m$direction_concordant & m$hk_excludes_zero
  m
}))
meta_rows <- meta_rows[, c("feature", "feature_label", setdiff(names(meta_rows), c("feature", "feature_label")))]
write.table(meta_rows, file.path(res_dir, "gate17_two_cohort_meta_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Cochrane forest grammar: black CI lines, blue study squares and pooled diamonds.
forest_study <- cohort_rows[, c("feature", "feature_label", "cohort", "hedges_g", "ci_low", "ci_high", "variance")]
forest_study$row_type <- "study"
forest_study$weight <- ave(1 / forest_study$variance, forest_study$feature, FUN = function(x) x / sum(x))
forest_meta <- data.frame(feature = meta_rows$feature, feature_label = meta_rows$feature_label, cohort = "REML (HK)",
                          hedges_g = meta_rows$reml, ci_low = meta_rows$reml_ci_low_hk,
                          ci_high = meta_rows$reml_ci_high_hk, variance = NA, row_type = "pooled", weight = NA)
forest <- rbind(forest_study, forest_meta)
forest$cohort <- factor(forest$cohort, levels = c("REML (HK)", "GSE299759", "E-MTAB-7264"))
forest$feature_label <- factor(forest$feature_label, levels = rev(unname(labels[features])))
write.table(forest, file.path(res_dir, "gate17_forest_plot_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p_forest <- ggplot(forest, aes(hedges_g, cohort)) +
  geom_vline(xintercept = 0, color = "#808080", linetype = 2, linewidth = 0.35) +
  geom_errorbarh(data = subset(forest, row_type == "study"), aes(xmin = ci_low, xmax = ci_high), height = 0, color = "#231F20", linewidth = 0.35) +
  geom_point(data = subset(forest, row_type == "study"), shape = 15, color = "#333399", aes(size = weight)) +
  geom_errorbarh(data = subset(forest, row_type == "pooled"), aes(xmin = ci_low, xmax = ci_high), height = 0, color = "#333399", linewidth = 0.7) +
  geom_point(data = subset(forest, row_type == "pooled"), shape = 23, fill = "#333399", color = "#333399", size = 2.7) +
  facet_wrap(~ feature_label, scales = "free_y", ncol = 3) +
  scale_size(range = c(1.8, 4.2), guide = "none") +
  labs(x = "Hedges g (G3 minus G2)", y = NULL) + theme_bw(base_size = 8) +
  theme(strip.background = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
save_png(file.path(fig_dir, "G17_F01_two_cohort_meta_forest.png"), p_forest, 11, 10)
ggsave(file.path(fig_dir, "G17_F01_two_cohort_meta_forest.pdf"), p_forest, width = 11, height = 10, device = cairo_pdf, bg = "white")

# Nicolle Fig.4b heatmap grammar, with all frozen features retained.
heat <- rbind(data.frame(feature = cohort_rows$feature, feature_label = cohort_rows$feature_label,
                         estimate_set = cohort_rows$cohort, effect = cohort_rows$hedges_g),
              data.frame(feature = meta_rows$feature, feature_label = meta_rows$feature_label,
                         estimate_set = "REML meta", effect = meta_rows$reml))
heat$feature_label <- factor(heat$feature_label, levels = rev(unname(labels[features])))
heat$estimate_set <- factor(heat$estimate_set, levels = c("E-MTAB-7264", "GSE299759", "REML meta"))
write.table(heat, file.path(res_dir, "gate17_effect_heatmap_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p_heat <- ggplot(heat, aes(estimate_set, feature_label, fill = effect)) + geom_tile(color = "#FFFFFF", linewidth = 0.6) +
  scale_fill_gradient2(low = "#1F78B4", mid = "#FFFFFF", high = "#E31A1C", midpoint = 0, name = "Hedges g") +
  labs(x = NULL, y = NULL) + theme_classic(base_size = 9) +
  theme(axis.line = element_blank(), axis.ticks = element_blank())
save_png(file.path(fig_dir, "G17_F02_cohort_feature_effect_heatmap.png"), p_heat, 5.4, 6.3)
ggsave(file.path(fig_dir, "G17_F02_cohort_feature_effect_heatmap.pdf"), p_heat, width = 5.4, height = 6.3, device = cairo_pdf, bg = "white")

primary <- meta_rows[meta_rows$feature == "core12_score", ]
status <- if (primary$supported) "PASS_PRIMARY_TWO_COHORT_META_SUPPORT" else "COMPLETE_PRIMARY_META_NOT_SUPPORTED"
summary_tab <- data.frame(item = c("gate_status", "development_n", "external_n", "features_tested",
                                   "primary_dev_g", "primary_external_g", "primary_reml_g",
                                   "primary_hk_ci_low", "primary_hk_ci_high", "primary_I2_percent", "primary_supported"),
                          value = c(status, nrow(dev_feat), nrow(ext_feat), length(features),
                                    cohort_rows$hedges_g[cohort_rows$feature == "core12_score" & cohort_rows$cohort == "E-MTAB-7264"],
                                    cohort_rows$hedges_g[cohort_rows$feature == "core12_score" & cohort_rows$cohort == "GSE299759"],
                                    primary$reml, primary$reml_ci_low_hk, primary$reml_ci_high_hk,
                                    primary$I2_percent, primary$supported))
write.table(summary_tab, file.path(res_dir, "gate17_gate_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(status, file.path(res_dir, "gate17_status.txt"))

manifest <- data.frame(figure_id = rep(c("G17_F01", "G17_F02"), each = 2),
                       file = c("G17_F01_two_cohort_meta_forest.png", "G17_F01_two_cohort_meta_forest.pdf",
                                "G17_F02_cohort_feature_effect_heatmap.png", "G17_F02_cohort_feature_effect_heatmap.pdf"),
                       plot_type = rep(c("Cochrane forest plot", "published annotated heatmap"), each = 2),
                       published_source = rep(c("Cochrane Review Manager standard forest layout", "Nicolle et al. Nature Communications 2019 Fig.4b"), each = 2),
                       palette_file = "config/gate17_published_palette.tsv",
                       source_table = rep(c("results/gate17/gate17_forest_plot_source.tsv", "results/gate17/gate17_effect_heatmap_source.tsv"), each = 2),
                       status = "GENERATED_BY_LOCKED_CONTRACT")
write.table(manifest, file.path(res_dir, "gate17_figure_provenance_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
fingerprints <- data.frame(file = inputs, bytes = file.info(inputs)$size,
                           sha256 = vapply(inputs, digest, character(1), algo = "sha256", file = TRUE))
write.table(fingerprints, file.path(res_dir, "gate17_input_fingerprints.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
env <- list(timestamp = format(Sys.time(), tz = "UTC", usetz = TRUE), R = R.version.string,
            packages = list(ggplot2 = as.character(packageVersion("ggplot2"))), seed = 170017L)
write_json(env, file.path(res_dir, "gate17_environment.json"), pretty = TRUE, auto_unbox = TRUE)
cat(status, "\n")
